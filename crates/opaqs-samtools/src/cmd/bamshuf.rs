//! `samtools collate` / `bamshuf` (bamshuf.c, the whole file): records spread over
//! temporary files by a hash of their name, then each file read back and ordered with
//! `ks_introsort` (literal port: ties are not stable); `-f` pairs mates in a ring of `-r`
//! records first.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored.
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d).
//! * Temporary files: C's names (`PREFIX.NNNN.bam`, exclusive create, BAM level 1). C leaves
//!   them behind when it fails after making them; the port removes them on every path.
//! * Without `-T` / a prefix, the prefix is `collate` and the process id in hex, as on Linux,
//!   in `$TMPDIR`, else `/tmp`, else (Windows) the system's temporary folder: see
//!   `crate::util::tmp_dir` (ledger D5).
//! * The `-f` ring of `-r` records is grown as it is used, not allocated up front: a ring
//!   size whose `calloc` fails in C (machine-dependent) works here.
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv, tmp_fmt_of};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::khash::{NameMap, wang_hash, x31_hash_string};
use opaqs_hts::ksort::ks_introsort;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{BAM_FREAD1, BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, Bam1};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

/// `DEF_CLEVEL`.
const DEF_CLEVEL: i32 = 1;

/// How many files the Windows C runtime lets a process hold open at once (the size of its
/// low-level file table; from knowledge of the UCRT, and measured on the reference build:
/// `collate -n 9000 -O in.sam` opens 8,188 temporary files next to stdin, stdout, stderr and
/// the input, then fails with "Too many open files"). On Linux the system enforces
/// `ulimit -n` by itself. Rust on Windows opens files past that table, so without this
/// limit a mistyped `-n` would go on creating temporary files without end; the port stops
/// where the C program on Windows stops, with the same two lines.
const WINDOWS_OPEN_MAX: usize = 8192;

/// `hash_X31_Wang(s)`: 0 for an empty name.
fn hash_x31_wang(s: &[u8]) -> u32 {
    let h = x31_hash_string(s);
    if s.first().is_some_and(|&c| c != 0) {
        wang_hash(h)
    } else {
        0
    }
}

/// C `strcmp` of two names (without their NUL).
fn c_strcmp(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    a.cmp(b)
}

/// `elem_lt(x, y)`.
fn elem_lt(xk: u32, x: &Bam1, yk: u32, y: &Bam1) -> bool {
    if xk < yk {
        return true;
    }
    if xk == yk {
        let t = c_strcmp(x.qname(), y.qname());
        if t == std::cmp::Ordering::Less {
            return true;
        }
        return t == std::cmp::Ordering::Equal
            && ((x.core.flag >> 6) & 3) < ((y.core.flag >> 6) & 3);
    }
    false
}

fn usage(fp: &mut dyn Write, n_files: i32, reads_store: i32) -> i32 {
    let _ = fp.write_all(
        format!(
            "Usage: samtools collate [options...] <in.bam> [<prefix>]\n\n\
Options:\n\
\x20     -O       Output to stdout\n\
\x20     -o       Output file name (use prefix if not set)\n\
\x20     -u       Uncompressed BAM output\n\
\x20     -f       Fast (only primary alignments)\n\
\x20     -r       Working reads stored (with -f) [{reads_store}]\n\
\x20     -l INT   Compression level [{DEF_CLEVEL}]\n\
\x20     -n INT   Number of temporary files [{n_files}]\n\
\x20     -T PREFIX\n\
\x20              Write temporary files to PREFIX.nnnn.bam\n\
\x20     --no-PG  do not add a PG line\n"
        )
        .as_bytes(),
    );
    sam_global_opt_help(fp, "-....@-.");
    let _ = fp.write_all(b"  <prefix> is required unless the -o or -O options are used.\n");
    1
}

/// `atoi(s)`: `(int) strtol(s, NULL, 10)`.
fn atoi(s: &str) -> i32 {
    opaqs_hts::record::strtol(s.as_bytes(), 10).0 as i32
}

/// `generate_prefix(out_fn)`: the name as on Linux (`collate` and the process id in hex),
/// in the temporary folder of the platform (`crate::util::tmp_dir`).
/// `Err` when the temporary folder is a `$TMPDIR` that is not valid Unicode (ledger D18).
fn generate_prefix(out_fn: Option<&str>) -> Result<String, ()> {
    let pid = std::process::id();
    Ok(match out_fn {
        Some(o) if o != "-" => format!("{o}.collate{pid:x}"),
        _ => format!("{}/collate{pid:x}", crate::util::tmp_dir()?),
    })
}

/// `hts_format_file_extension(&ga->out)` for a format given by `--output-fmt`.
fn format_extension(kw: &str) -> &'static str {
    match kw {
        "sam" | "sam.gz" => "sam",
        "bam" => "bam",
        "cram" => "cram",
        "vcf" => "vcf",
        "bcf" => "bcf",
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => "fq",
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => "fa",
        _ => "?",
    }
}

/// The parameters of `bamshuf`.
#[allow(clippy::struct_excessive_bools)]
struct Args<'a> {
    fn_in: &'a str,
    n_files: i32,
    pre: &'a str,
    clevel: i32,
    is_stdout: bool,
    output_file: Option<&'a str>,
    fast: bool,
    store_max: i32,
    ga: &'a GlobalArgs,
    arg_list: Option<&'a str>,
    no_pg: bool,
}

/// `write_to_bin_file`: false (after the message) when the write failed.
fn write_to_bin(
    cx: &mut Cx<'_, '_, '_>,
    b: &Bam1,
    cnt: &mut [i64],
    fpt: &mut [SamOut<'_>],
    fnt: &[String],
    h: &SamHdr,
) -> bool {
    let x = (hash_x31_wang(b.qname()) % fpt.len() as u32) as usize;
    if let Err(e) = fpt[x].write1(h, b, &mut cx.log) {
        let e = e.or(cx.errno);
        cx.perr_errno(
            "collate",
            format!("Couldn't write to intermediate file \"{}\"", fnt[x]).as_bytes(),
            e,
        );
        return false;
    }
    cnt[x] += 1;
    true
}

/// `bamshuf(...)`: 0 or 1. `temps` collects the temporary files on disk (the caller
/// removes what is left).
fn bamshuf(
    cx: &mut Cx<'_, '_, '_>,
    a: &Args<'_>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
    temps: &mut Vec<String>,
) -> i32 {
    let mut fp = match sam_open_in(a.fn_in, a.ga, stdin, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "collate",
                format!("Cannot open input file \"{}\"", a.fn_in).as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let Ok(mut h) = fp.hdr_read(&mut cx.log) else {
        cx.eprint(format!("Couldn't read header for '{}'\n", a.fn_in).as_bytes());
        let _ = fp.close();
        return 1;
    };
    if h.update_hd(&[(b"SO", b"unsorted"), (b"GO", b"query")], &mut cx.log)
        .is_err()
        && h.add_line(
            *b"HD",
            &[(b"VN", b"1.6"), (b"SO", b"unsorted"), (b"GO", b"query")],
            &mut cx.log,
        )
        .is_err()
    {
        cx.perr("collate", b"failed to update HD line\n");
        let _ = fp.close();
        return 1;
    }
    let lvl = if (0..=9).contains(&a.clevel) {
        a.clevel
    } else {
        DEF_CLEVEL
    };
    let ofmt = out_fmt_of(a.ga);
    let (oname, omode) = if !a.is_stdout && a.output_file.is_none() {
        let n = if a.ga.out.format.is_empty() {
            format!("{}.bam", a.pre)
        } else {
            format!("{}.{}", a.pre, format_extension(&a.ga.out.format))
        };
        (n, format!("wb{lvl}"))
    } else if let Some(o) = a.output_file {
        let mut m = "w".to_string();
        if let Some(x) = sam_open_mode(o) {
            m.push_str(x);
        }
        m.push_str(&lvl.to_string());
        (o.to_string(), m)
    } else {
        ("-".to_string(), format!("wb{lvl}"))
    };
    // ledger D17: an output that is the input (`-o in.bam`, or a prefix that makes the
    // input's name) would be truncated while the input is still being read
    if let Some(i) = crate::util::output_is_an_input(&oname, [a.fn_in]) {
        cx.perr(
            "collate",
            &crate::util::output_is_an_input_message(&oname, i),
        );
        let _ = fp.close();
        return 1;
    }
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let cap = crate::util::stdout_hfile_capacity();
    let mut fpw = match SamOut::open(&oname, &omode, &ofmt, Some(&mut sh), cap, &mut cx.log) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            if a.is_stdout {
                cx.perr_errno("collate", b"Cannot open standard output", e);
            } else {
                cx.perr_errno(
                    "collate",
                    format!("Cannot open output file \"{}.bam\"", a.pre).as_bytes(),
                    e,
                );
            }
            let _ = fp.close();
            return 1;
        }
    };
    let r = (|| -> Result<(), ()> {
        if add_pg_line(&mut h, a.arg_list, a.no_pg, &mut cx.log).is_err() {
            cx.perr(
                "collate",
                format!(
                    "failed to add PG line to header of \"{}\"",
                    a.output_file.unwrap_or("(null)")
                )
                .as_bytes(),
            );
            return Err(());
        }
        if let Err(e) = fpw.hdr_write_log(&h, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno("collate", b"Couldn't write header", e);
            return Err(());
        }
        let n_files = usize::try_from(a.n_files).unwrap_or(1);
        // C allocates three arrays of `n_files` entries here, and its `calloc` commits no
        // memory before the entries are used. The port's lists grow with the files that
        // open: `-n 2000000000` must end at the file the system refuses to open, as in C,
        // not in an allocation of tens of gigabytes
        let mut fnt: Vec<String> = Vec::new();
        let mut fpt: Vec<SamOut<'_>> = Vec::new();
        let mut cnt: Vec<i64> = Vec::new();
        let mut counter: i32 = 0;
        // What the process holds open before the first temporary file: the three standard
        // streams, the input unless it is standard input, the output unless it is standard
        // output.
        let open_before = 3 + usize::from(a.fn_in != "-") + usize::from(oname != "-");
        for _ in 0..n_files {
            if cfg!(windows) && open_before + fpt.len() >= WINDOWS_OPEN_MAX {
                // see WINDOWS_OPEN_MAX: the two lines C prints when `open` gives EMFILE
                let name = format!("{}.{:04}.bam", a.pre, counter);
                cx.log.error(
                    "hts_open_format",
                    format!("Failed to open file \"{name}\" : Too many open files"),
                );
                cx.perr_errno(
                    "collate",
                    format!("Cannot open intermediate file \"{name}\"").as_bytes(),
                    Some(Errno::MFile),
                );
                return Err(());
            }
            loop {
                let name = format!("{}.{:04}.bam", a.pre, counter);
                counter = counter.wrapping_add(1);
                match SamOut::open(&name, "wxb1", &tmp_fmt_of(a.ga), None, 0, &mut cx.log) {
                    Ok(o) => {
                        temps.push(name.clone());
                        fnt.push(name);
                        fpt.push(o);
                        cnt.push(0);
                        break;
                    }
                    Err(OpenOutError::Errno(Some(Errno::Exist))) => {}
                    Err(e) => {
                        let OpenOutError::Errno(e) = e;
                        cx.perr_errno(
                            "collate",
                            format!("Cannot open intermediate file \"{name}\"").as_bytes(),
                            e,
                        );
                        return Err(());
                    }
                }
            }
            let k = fpt.len() - 1;
            if let Err(e) = fpt[k].hdr_write_log(&h, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno(
                    "collate",
                    format!("Couldn't write header to intermediate file \"{}\"", fnt[k]).as_bytes(),
                    e,
                );
                return Err(());
            }
        }
        let mut r = -1;
        if a.fast {
            let store_max = usize::try_from(a.store_max.max(2)).unwrap_or(2);
            // the ring of bam_list_t, grown as it is reached (a slot never reached is
            // `written` and empty, as create_bam_list leaves it)
            let mut slots: Vec<(bool, Bam1)> = Vec::new();
            let mut index = 0usize;
            let mut stored: NameMap<usize> = NameMap::default();
            let mut err = false;
            let ensure = |slots: &mut Vec<(bool, Bam1)>, i: usize| {
                while slots.len() <= i {
                    slots.push((true, Bam1::default()));
                }
            };
            loop {
                ensure(&mut slots, index);
                let rr = fp.read1(&mut h, &mut slots[index].1, &mut cx.log);
                cx.note_read(&mut fp);
                if rr < 0 {
                    r = rr;
                    break;
                }
                let flag = slots[index].1.core.flag;
                let readflag = flag & (BAM_FREAD1 | BAM_FREAD2);
                // strictly paired reads only
                if flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0
                    || (readflag != BAM_FREAD1 && readflag != BAM_FREAD2)
                {
                    continue;
                }
                let name = slots[index].1.qname().to_vec();
                if let Some(&mate) = stored.get(&name) {
                    // write out the reads in R1 R2 order
                    let (r1, r2) = if flag & BAM_FREAD1 != 0 {
                        (index, mate)
                    } else {
                        (mate, index)
                    };
                    if fpw.write1(&h, &slots[r1].1, &mut cx.log).is_err() {
                        cx.eprint(b"[collate] ERROR: could not write r1 alignment.\n");
                        err = true;
                        break;
                    }
                    if fpw.write1(&h, &slots[r2].1, &mut cx.log).is_err() {
                        cx.eprint(b"[collate] ERROR: could not write r2 alignment.\n");
                        err = true;
                        break;
                    }
                    slots[index].0 = true;
                    slots[mate].0 = true;
                    stored.remove(&name);
                } else {
                    // new read: store_bam
                    stored.insert(name, index);
                    slots[index].0 = false;
                    index += 1;
                    if index >= store_max {
                        index = 0;
                    }
                    ensure(&mut slots, index);
                    if !slots[index].0 {
                        // the next one on the list goes to a temporary file. Ledger D17: C
                        // tests write_to_bin_file's 1 with `< 0`, so a record that cannot be
                        // written is dropped and the run ends with exit 0. The port takes
                        // the branch C means: "could not write line", fast_fail, exit 1.
                        if !write_to_bin(cx, &slots[index].1, &mut cnt, &mut fpt, &fnt, &h) {
                            cx.eprint(b"[collate] ERROR: could not write line.\n");
                            err = true;
                            break;
                        }
                        slots[index].0 = true;
                        let ename = slots[index].1.qname().to_vec();
                        if stored.remove(&ename).is_none() {
                            cx.eprint(b"[collate] ERROR: stored value not in hash.\n");
                            err = true;
                            break;
                        }
                    }
                }
            }
            if !err {
                for slot in slots.iter().take(store_max) {
                    if !slot.0 {
                        if !write_to_bin(cx, &slot.1, &mut cnt, &mut fpt, &fnt, &h) {
                            err = true;
                            break;
                        }
                        stored.remove(slot.1.qname());
                    }
                }
            }
            if err {
                return Err(());
            }
        } else {
            let mut b = Bam1::default();
            loop {
                let rr = fp.read1(&mut h, &mut b, &mut cx.log);
                cx.note_read(&mut fp);
                if rr < 0 {
                    r = rr;
                    break;
                }
                if !write_to_bin(cx, &b, &mut cnt, &mut fpt, &fnt, &h) {
                    return Err(());
                }
            }
        }
        if r < -1 {
            cx.eprint(b"Error reading input file\n");
            return Err(());
        }
        let mut max_cnt: i64 = 0;
        for (i, o) in fpt.drain(..).enumerate() {
            if o.close_log(&mut cx.log) < 0 {
                cx.eprint(format!("Error on closing '{}'\n", fnt[i]).as_bytes());
                return Err(());
            }
            max_cnt = max_cnt.max(cnt[i]);
        }
        let _ = max_cnt;
        // merge (the records of one file take over the memory of those before)
        let mut recs: Vec<Bam1> = Vec::new();
        for (i, name) in fnt.iter().enumerate() {
            let c = usize::try_from(cnt[i]).unwrap_or(0);
            let mut tf = match crate::cmd::sam_open_in(
                name,
                a.ga,
                opaqs_hts::hfile::StdinSource::Closed,
                &mut cx.log,
            ) {
                Ok(f) => f,
                Err(e) => {
                    cx.perr_errno(
                        "collate",
                        format!("Couldn't open \"{name}\"").as_bytes(),
                        Some(e),
                    );
                    return Err(());
                }
            };
            let _ = tf.hdr_read(&mut cx.log); // skip over header
            let mut order: Vec<(u32, usize)> = Vec::with_capacity(c);
            for k in 0..c {
                if k == recs.len() {
                    recs.push(Bam1::default());
                }
                let b = &mut recs[k];
                if tf.read1(&mut h, b, &mut cx.log) < 0 {
                    cx.eprint(format!("Error reading '{name}'\n").as_bytes());
                    return Err(());
                }
                order.push((hash_x31_wang(b.qname()), k));
            }
            let _ = tf.close();
            let _ = std::fs::remove_file(name);
            temps.retain(|t| t != name);
            // shuffle all the reads
            ks_introsort(&mut order, |x, y| elem_lt(x.0, &recs[x.1], y.0, &recs[y.1]));
            for &(_, k) in &order {
                if let Err(e) = fpw.write1(&h, &recs[k], &mut cx.log) {
                    let e = e.or(cx.errno);
                    cx.perr_errno("collate", b"Error writing to output", e);
                    return Err(());
                }
            }
        }
        Ok(())
    })();
    let _ = fp.close();
    if r.is_err() {
        let _ = fpw.close_log(&mut cx.log);
        return 1;
    }
    if fpw.close_log(&mut cx.log) < 0 {
        cx.eprint(b"Error on closing output\n");
        return 1;
    }
    0
}

/// `main_bamshuf`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, 0, 0, 0, b'@']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let (mut n_files, mut clevel, mut reads_store) = (64, DEF_CLEVEL, 10000);
    let (mut is_stdout, mut is_un, mut fast, mut no_pg) = (false, false, false, false);
    let mut output_file: Option<String> = None;
    let mut prefix: Option<String> = None;
    let mut g = Getopt::new(argv, "n:l:uOo:@:fr:T:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x6e => n_files = atoi(&oa),
            0x6c => clevel = atoi(&oa),
            0x75 => is_un = true,
            0x4f => is_stdout = true,
            0x6f => output_file = Some(oa),
            0x66 => fast = true,
            0x72 => reads_store = atoi(&oa),
            0x54 => prefix = Some(oa),
            1 => no_pg = true,
            0x3f => return usage(cx.log.err(), n_files, reads_store),
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    return usage(cx.log.err(), n_files, reads_store);
                }
            }
        }
    }
    if is_un {
        clevel = 0;
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() >= 2 {
        prefix = Some(operands[1].clone());
    }
    if operands.is_empty() {
        if argv.len() > 1 || !io.stdin_is_tty {
            cx.eprint(b"collate: no input filename specified.\n");
            return usage(cx.log.err(), n_files, reads_store);
        }
        let mut sh = Sh(&stdout_cell);
        return usage(&mut sh, n_files, reads_store);
    }
    if !(prefix.is_some() || is_stdout || output_file.is_some()) {
        return usage(cx.log.err(), n_files, reads_store);
    }
    if is_stdout && output_file.is_some() {
        cx.eprint(b"collate: -o and -O options cannot be used together.\n");
        return usage(cx.log.err(), n_files, reads_store);
    }
    if n_files < 1 {
        cx.eprint(b"collate: -n number of files must be greater than 0.\n");
        return usage(cx.log.err(), n_files, reads_store);
    }
    let prefix = match prefix {
        Some(p) => p,
        None => {
            let Ok(p) = generate_prefix(output_file.as_deref()) else {
                cx.perr("collate", crate::util::TMPDIR_NOT_UNICODE);
                return 1;
            };
            p
        }
    };
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], g.argv()));
    let a = Args {
        fn_in: &operands[0],
        n_files,
        pre: &prefix,
        clevel,
        is_stdout,
        output_file: output_file.as_deref(),
        fast,
        store_max: reads_store,
        ga: &ga,
        arg_list: arg_list.as_deref(),
        no_pg,
    };
    let mut temps = Vec::new();
    let ret = bamshuf(&mut cx, &a, io.stdin.reborrow(), &mut temps);
    for t in &temps {
        let _ = std::fs::remove_file(t);
    }
    ret
}
