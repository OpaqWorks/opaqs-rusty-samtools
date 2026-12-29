//! `samtools bedcov` (bedcov.c): read depth summed over BED regions, through the pileup.
use crate::Io;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::index::Index;
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_queryi_fp};
use opaqs_hts::kseq::{GzFile, KLines};
use opaqs_hts::log::Log;
use opaqs_hts::pileup::{Mplp, PlpSource};
use opaqs_hts::record::{
    BAM_FDUP, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, str2flag,
};
use std::io::{Read, Write};

/// `aux_t`.
struct Aux<'a> {
    fp: HtsFile<'a>,
    header: SamHdr,
    iter: Option<HtsItr>,
    min_map_q: i32,
    flags: u32,
    rcnt: i64,
}

#[allow(clippy::ignored_unit_patterns)]
impl PlpSource for Aux<'_> {
    type Ctx = ();
    type Cd = ();

    /// `read_bam`.
    fn read(&mut self, _: &mut (), b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        loop {
            let ret = match self.iter.as_mut() {
                Some(it) => sam_itr_next(&mut self.fp, it, &mut self.header, b, log),
                None => self.fp.read1(&mut self.header, b, log),
            };
            if ret < 0 {
                return ret;
            }
            if u32::from(b.core.flag) & self.flags != 0 {
                continue;
            }
            if i32::from(b.core.qual) < self.min_map_q {
                continue;
            }
            return ret;
        }
    }

    /// `incr_rcnt` (installed with `-c`; counting always is not observable without it).
    fn construct(&mut self, _: &mut (), _: &Bam1, _: &mut ()) -> i32 {
        self.rcnt += 1;
        0
    }
}

/// A directory "opened" as Linux opens it: the first read fails with `EISDIR`.
struct DirReader;

impl Read for DirReader {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        Err(std::io::Error::other("Is a directory"))
    }
}

/// `sscanf(s, "%" SCNd64, &v)` as glibc reads one number: white space, a sign, decimal
/// digits (at least one), saturating at the `int64_t` limits.
fn scan_i64(s: &[u8], i: &mut usize) -> Option<i64> {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    while matches!(at(*i), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        *i += 1;
    }
    let mut k = *i;
    let neg = at(k) == b'-';
    if at(k) == b'-' || at(k) == b'+' {
        k += 1;
    }
    if !at(k).is_ascii_digit() {
        return None;
    }
    let mut v: i128 = 0;
    while at(k).is_ascii_digit() {
        v = (v * 10 + i128::from(at(k) - b'0')).min(i128::from(i64::MAX) + 1);
        k += 1;
    }
    *i = k;
    let v = if neg { -v } else { v };
    Some(v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64)
}

/// `output_header(fp, hdr, fields, filecount, argv, depth, rcount)`.
fn output_header(
    out: &mut dyn Write,
    hdr: Option<&[u8]>,
    fields: i32,
    names: &[String],
    depth: i32,
    rcount: bool,
) {
    if let Some(h) = hdr {
        let _ = out.write_all(&h[..h.iter().position(|&c| c == 0).unwrap_or(h.len())]);
    } else {
        const COLS: [&str; 12] = [
            "chrom",
            "chromStart",
            "chromEnd",
            "name",
            "score",
            "strand",
            "thickStart",
            "thickEnd",
            "itemRgb",
            "blockCount",
            "blockSizes",
            "blockStarts",
        ];
        for i in 0..fields.max(0) as usize {
            let _ = write!(
                out,
                "{}{}",
                if i > 0 { "\t" } else { "#" },
                COLS.get(i).copied().unwrap_or(".")
            );
        }
    }
    for n in names {
        let _ = write!(out, "\t{n}_cov");
    }
    if depth >= 0 {
        for n in names {
            let _ = write!(out, "\t{n}_depth");
        }
    }
    if rcount {
        for n in names {
            let _ = write!(out, "\t{n}_count");
        }
    }
    let _ = out.write_all(b"\n");
}

fn usage(err: &mut dyn Write) {
    let _ = err.write_all(
        b"Usage: samtools bedcov [options] <in.bed> <in1.bam> [...]\n\
\n\
Options:\n\
\x20     -Q, --min-MQ <int>  mapping quality threshold [0]\n\
\x20     -X                  use customized index files\n\
\x20     -g <flags>          remove the specified flags from the set used to filter out reads\n\
\x20     -G <flags>          add the specified flags to the set used to filter out reads\n\
\x20                         The default set is UNMAP,SECONDARY,QCFAIL,DUP or 0x704\n\
\x20     -j                  do not include deletions (D) and ref skips (N) in bedcov computation\n\
\x20     --max-depth <int>   sets the maximum depth used in the mpileup algorithm\n\
\x20     -d <int>            depth threshold. Number of reference bases with coverage above and\n\
\x20                         including this value will be displayed in a separate column\n\
\x20     -c                  add an additional column showing read count\n\
\x20     -H                  print a comment/header line with column information.\n",
    );
    sam_global_opt_help(err, "-.--.--.");
}

/// `main_bedcov`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut min_map_q = 0;
    let mut has_index_file = false;
    let mut do_rcount = false;
    let mut print_header = false;
    let mut skip_dn = false;
    let mut flags: u32 = u32::from(BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP);
    let (mut min_depth, mut max_depth) = (-1i32, i32::MAX);
    let mut lopts = vec![
        LongOpt::new("min-MQ", HasArg::Required, i32::from(b'Q')),
        LongOpt::new("min-mq", HasArg::Required, i32::from(b'Q')),
        LongOpt::new("max-depth", HasArg::Required, i32::from(b'd') + 1000),
    ];
    lopts.extend(global_lopts([b'-', 0, b'-', b'-', 0, b'-']));
    let mut g = Getopt::new(args, "Q:Xg:G:jd:Hc", &lopts, io.posixly_correct);
    let atoi = |s: &str| opaqs_hts::cnum::atoi(s.as_bytes());
    let max_flag = i32::from(BAM_FSUPPLEMENTARY) << 1;
    let mut bad_usage = false;
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match c {
            0x51 => min_map_q = atoi(&oas), // 'Q'
            0x58 => has_index_file = true,  // 'X'
            0x63 => do_rcount = true,       // 'c'
            0x48 => print_header = true,    // 'H'
            0x67 | 0x47 => {
                // 'g' / 'G'
                let t = str2flag(&oas);
                if t < 0 || t > max_flag - 1 {
                    print_error(
                        io.stdout,
                        log.err(),
                        "bedcov",
                        format!("Flag value \"{oas}\" is not supported").as_bytes(),
                    );
                    return 1;
                }
                if c == 0x67 {
                    flags &= !(t as u32);
                } else {
                    flags |= t as u32;
                }
            }
            0x6a => skip_dn = true,         // 'j'
            0x64 => min_depth = atoi(&oas), // 'd'
            1100 => max_depth = atoi(&oas), // 'd'+1000
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    bad_usage = true;
                    break;
                }
            }
        }
    }
    let ops = g.operands().to_vec();
    if bad_usage || ops.len() < 2 {
        usage(log.err());
        return 1;
    }
    let n = if has_index_file {
        if !(ops.len() - 1).is_multiple_of(2) {
            let _ = log.err().write_all(
                b"ERROR: odd number of filenames detected! Each BAM file should have an index file\n",
            );
            return 1;
        }
        (ops.len() - 1) / 2
    } else {
        ops.len() - 1
    };
    let names: Vec<String> = ops[1..=n].to_vec();
    let mut hdr = !print_header;
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let mut dups: Vec<std::fs::File> = Vec::new();
    let n_dash = names.iter().filter(|f| *f == "-").count();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = io.stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(io.stdin.reborrow());
    let mut auxs: Vec<Aux<'_>> = Vec::with_capacity(n);
    let mut idxs: Vec<Index> = Vec::with_capacity(n);
    for i in 0..n {
        let name = &names[i];
        let src = if name == "-" {
            match stdin_first.take() {
                Some(s) => s,
                None => dup_iter
                    .next()
                    .map_or(StdinSource::Closed, StdinSource::File),
            }
        } else {
            StdinSource::Closed
        };
        let mut fp = sam_open_in(name, &ga, src, &mut log).ok();
        let idx = fp.as_mut().and_then(|f| {
            // CRAM: "EOF marker is absent" comes from sam_close, by the reader's last state
            // (every BED line seeks again)
            f.defer_eof_warning();
            let fnidx = has_index_file.then(|| ops[i + n + 1].as_str());
            opaqs_hts::index::sam_index_load_fp(f, name, fnidx, false, &mut log).0
        });
        let (Some(mut fp), Some(idx)) = (fp, idx) else {
            let _ = writeln!(log.err(), "ERROR: fail to open index BAM file '{name}'");
            return 2;
        };
        let Ok(header) = fp.hdr_read(&mut log) else {
            let _ = writeln!(log.err(), "ERROR: failed to read header for '{name}'");
            return 2;
        };
        auxs.push(Aux {
            fp,
            header,
            iter: None,
            min_map_q,
            flags,
            rcnt: 0,
        });
        idxs.push(idx);
    }
    let bed_name = &ops[0];
    // gzopen(argv[optind], "rb"): "-" is a file of that name
    let src: Box<dyn Read> = if std::fs::metadata(bed_name).is_ok_and(|m| m.is_dir()) {
        Box::new(DirReader)
    } else {
        match opaqs_hts::hfile::open_file(std::path::Path::new(bed_name)) {
            Ok(f) => Box::new(f),
            Err(e) => {
                print_error_errno(
                    io.stdout,
                    log.err(),
                    "bedcov",
                    format!("can't open BED file '{bed_name}'").as_bytes(),
                    Some(e),
                );
                return 2;
            }
        }
    };
    let mut ks = KLines::new(GzFile::new(src), 16384);
    let mut status = 0;
    let mut cnt = vec![0i64; n];
    let mut pcov = vec![0i64; n];
    let mut s: Vec<u8> = Vec::new();
    while ks.getline(&mut s) >= 0 {
        if s.is_empty() {
            continue; // empty
        }
        // the line as a C string
        let cl = s.iter().position(|&c| c == 0).unwrap_or(s.len());
        let line = &s[..cl];
        if line.first() == Some(&b'#') {
            // header or comment
            if !hdr && line.starts_with(b"#chrom\t") {
                output_header(io.stdout, Some(line), -1, &names, min_depth, do_rcount);
                hdr = true;
            }
            continue;
        }
        // track and browser lines
        if line.starts_with(b"track ") || line.starts_with(b"browser ") {
            continue;
        }
        if !hdr {
            #[allow(clippy::naive_bytecount)]
            let fields = line.iter().filter(|&&c| c == b'\t').count() as i32;
            output_header(io.stdout, None, fields + 1, &names, min_depth, do_rcount);
            hdr = true;
        }
        let bed_error = |io_out: &mut dyn Write, err: &mut dyn Write| {
            let _ = io_out;
            let _ = err.write_all(b"Errors in BED line '");
            let _ = err.write_all(line);
            let _ = err.write_all(b"'\n");
        };
        let p = line
            .iter()
            .position(|&c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
            .unwrap_or(line.len());
        if p == line.len() {
            bed_error(io.stdout, log.err());
            status = 2;
            continue;
        }
        let tid = auxs[0].header.name2tid(&line[..p], &mut log);
        if tid < 0 {
            bed_error(io.stdout, log.err());
            status = 2;
            continue;
        }
        let mut k = p + 1;
        let beg = scan_i64(line, &mut k);
        let end = beg.and_then(|_| scan_i64(line, &mut k));
        let (Some(beg), Some(end)) = (beg, end) else {
            bed_error(io.stdout, log.err());
            status = 2;
            continue;
        };
        if end < beg {
            bed_error(io.stdout, log.err());
            status = 2;
            continue;
        }
        for (a, idx) in auxs.iter_mut().zip(&idxs) {
            a.iter = sam_itr_queryi_fp(Some(idx), &mut a.fp, tid, beg, end, &mut log);
            a.rcnt = 0;
        }
        let mut mplp = Mplp::new(std::mem::take(&mut auxs));
        mplp.set_maxcnt(if min_depth > max_depth {
            min_depth
        } else {
            max_depth
        });
        cnt.fill(0);
        pcov.fill(0);
        let ret = loop {
            let (ret, _tid, pos) = mplp.auto32(&mut (), &mut log);
            if ret <= 0 {
                break ret;
            }
            let pos = i64::from(pos);
            if pos >= beg && pos < end {
                for i in 0..n {
                    let ents = mplp.plp(i);
                    let mut m = 0i32;
                    if skip_dn || min_depth >= 0 {
                        m = ents.iter().filter(|e| e.is_del || e.is_refskip).count() as i32;
                    }
                    let pd = mplp.n_plp(i) - m;
                    cnt[i] += i64::from(pd);
                    if min_depth >= 0 && pd >= min_depth {
                        pcov[i] += 1;
                    }
                }
            }
        };
        auxs = mplp.destroy(&mut ());
        if ret < 0 {
            print_error(
                io.stdout,
                log.err(),
                "bedcov",
                b"error reading from input file",
            );
            status = 2;
            break;
        }
        let mut out = line.to_vec();
        // kputl: a C long (64 bits on Linux)
        for c in &cnt {
            out.push(b'\t');
            out.extend_from_slice(c.to_string().as_bytes());
        }
        if min_depth >= 0 {
            for c in &pcov {
                out.push(b'\t');
                out.extend_from_slice(c.to_string().as_bytes());
            }
        }
        if do_rcount {
            for a in &auxs {
                out.push(b'\t');
                out.extend_from_slice(a.rcnt.to_string().as_bytes());
            }
        }
        // puts(str.s): the string, then the newline
        let _ = io.stdout.write_all(&out);
        let _ = io.stdout.write_all(b"\n");
    }
    // ledger D17: C (bedcov.c:252) takes a damaged or cut .bed.gz for a shorter list, exit 0
    if ks.file().damaged() {
        print_error_errno(
            io.stdout,
            log.err(),
            "bedcov",
            format!("error reading BED file '{bed_name}': truncated or damaged").as_bytes(),
            ks.file().errno,
        );
        status = 2;
    }
    for (a, idx) in auxs.iter_mut().zip(idxs) {
        opaqs_hts::index::hts_idx_destroy(&mut a.fp, idx);
        a.fp.close_eof_warning(&mut log);
    }
    status
}
