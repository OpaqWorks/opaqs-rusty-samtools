//! `samtools cram-size` (cram_size.c, the whole file): the compressed and uncompressed
//! sizes of a CRAM file's data blocks by content id, with the data series that use each
//! content id and the compression methods met, then the container, slice, sequence and
//! base counts and the file's own overhead.
//!
//! Copied from C (not deviations): a file without a data container (header only) ends in
//! "Failed in decoding CRAM file" with exit status 1 (no content-id map was made, so the
//! report refuses); SAM/BAM input ends the same way after "Input is not a CRAM file";
//! every negative content id prints as `CORE`; the `BYTE_ARRAY_LEN` description has no
//! closing parenthesis; a method byte 0 to 8 is the only kind the block reader takes (C's
//! table holds no other); `-o` is opened while the options are read; usage on standard
//! output, with exit status 0 when there are no arguments.
//!
//! Ledger: D5 `-o` is written with LF line ends (the Windows build writes it in text mode,
//! CRLF). D11: a write error on the `-o` file is reported (C ignores `fclose`'s result).
//! D17 (f): `-o` naming the input. The rows are ordered by signed content id: C's
//! comparator subtracts unsigned keys and is no order for ids 2^31 or more apart.

use crate::Io;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cram::SizeEvent;
use opaqs_hts::cram::external::{Cid2Ds, MethodDetails, describe_encodings, expand_method};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::htsfile::{HtsFile, OpenError};
use opaqs_hts::kstring::put_f;
use opaqs_hts::log::{Errno, Log};
use std::collections::HashMap;
use std::io::Write;

/// `COMP_MAX`: the expanded method kinds.
const COMP_MAX: usize = 53;
const COMP_GZIP_1: usize = 9;
const COMP_BZIP2_1: usize = 11;
const COMP_RANS4X8_O0: usize = 20;
const COMP_RANS4X16_O0: usize = 22;
const COMP_RANSNX16_STRIPE: usize = 38;
const COMP_ARITH_O0: usize = 40;
const COMP_ARITH_STRIPE: usize = 48;
const COMP_TOK3_RANS: usize = 51;

/// `comp_method2char`.
const METHOD_CHAR: &[u8; COMP_MAX] = b".gblr0afn_GbbbbbbbbBrR010101014545454582aAaAaAaAaaanN";

/// `comp_method2str`.
const METHOD_STR: [&str; COMP_MAX] = [
    "raw",
    "gzip",
    "bzip2",
    "lzma",
    "r4x8",
    "rNx16",
    "arith",
    "fqzcomp",
    "tok3",
    "gzip-min",
    "gzip-max",
    "bzip2-1",
    "bzip2-2",
    "bzip2-3",
    "bzip2-4",
    "bzip2-5",
    "bzip2-6",
    "bzip2-7",
    "bzip2-8",
    "bzip2-9",
    "r4x8-o0",
    "r4x8-o1",
    "r4x16-o0",
    "r4x16-o1",
    "r4x16-o0R",
    "r4x16-o1R",
    "r4x16-o0P",
    "r4x16-o1P",
    "r4x16-o0PR",
    "r4x16-o1PR",
    "r32x16-o0",
    "r32x16-o1",
    "r32x16-o0R",
    "r32x16-o1R",
    "r32x16-o0P",
    "r32x16-o1P",
    "r32x16-o0PR",
    "r32x16-o1PR",
    "rNx16-xo0",
    "rNx16-cat",
    "arith-o0",
    "arith-o1",
    "arith-o0R",
    "arith-o1R",
    "arith-o0P",
    "arith-o1P",
    "arith-o0PR",
    "arith-o1PR",
    "arith-stripe",
    "arith-cat",
    "arith-ext",
    "tok3-rans",
    "tok3-arith",
];

/// `comp_method2expanded(cm)`.
fn expanded(cm: &MethodDetails) -> usize {
    let b = usize::from;
    match cm.method {
        1 => match cm.level {
            1 => COMP_GZIP_1,
            9 => COMP_GZIP_1 + 1,
            _ => 1,
        },
        2 if (1..=9).contains(&cm.level) => COMP_BZIP2_1 + cm.level as usize - 1,
        2 => 2,
        4 => COMP_RANS4X8_O0 + usize::from(cm.order != 0),
        5 if cm.stripe => COMP_RANSNX16_STRIPE,
        5 if cm.cat => COMP_RANSNX16_STRIPE + 1,
        5 => {
            COMP_RANS4X16_O0
                + cm.order as usize
                + 2 * b(cm.rle)
                + 4 * b(cm.pack)
                + 8 * b(cm.nway == 32)
        }
        6 if cm.stripe => COMP_ARITH_STRIPE,
        6 if cm.cat => COMP_ARITH_STRIPE + 1,
        6 if cm.ext => COMP_ARITH_STRIPE + 2,
        6 => COMP_ARITH_O0 + cm.order as usize + 2 * b(cm.rle) + 4 * b(cm.pack),
        8 => COMP_TOK3_RANS + usize::from(cm.level >= 10),
        // raw, lzma, fqzcomp (the block reader takes no other method)
        m => m as usize,
    }
}

/// `cusize_t`.
#[derive(Clone)]
struct CuSize {
    csize: [i64; COMP_MAX],
    usize: [i64; COMP_MAX],
}

impl CuSize {
    /// `sort_cusize`: the method indices by compressed size, largest first, ties by index.
    fn sorted(&self) -> [usize; COMP_MAX] {
        let mut idx: [usize; COMP_MAX] = std::array::from_fn(|i| i);
        idx.sort_by(|&a, &b| self.csize[b].cmp(&self.csize[a]).then(a.cmp(&b)));
        idx
    }
}

/// `" %6.2f%% %-Ns"` or `"   >999%% %-Ns"` of the ratio and a method name.
fn ratio(csize: i64, usize: i64, name: &[u8], width: usize, out: &mut Vec<u8>) {
    let f = (100.0 * (csize as f64 + 0.0001)) / (usize as f64 + 0.0001);
    if f > 999.0 {
        out.extend_from_slice(b"   >999%");
    } else {
        let mut v = Vec::new();
        put_f(f, 2, &mut v);
        out.push(b' ');
        out.resize(out.len() + 6usize.saturating_sub(v.len()), b' ');
        out.extend_from_slice(&v);
        out.push(b'%');
    }
    out.push(b' ');
    out.extend_from_slice(name);
    out.resize(out.len() + width.saturating_sub(name.len()), b' ');
}

/// The data series of a content id, as `" %c%c"` / `" %c%c%c"` print them.
fn data_series(cid2ds: &Cid2Ds, key: i32, out: &mut Vec<u8>) {
    for d in cid2ds.query(key) {
        out.push(b' ');
        if d > 65535 {
            out.push((d >> 16) as u8);
        }
        out.push((d >> 8) as u8);
        out.push(d as u8);
    }
}

/// `report_size`: the table; `None` for C's -1 (no map made).
fn report_size(
    out: &mut Vec<u8>,
    verbose: bool,
    ref_seq_blk: i32,
    cu_size: &HashMap<i32, CuSize>,
    cid2ds: Option<&Cid2Ds>,
) -> Option<i64> {
    let cid2ds = cid2ds?;
    out.extend_from_slice(
        format!(
            "#   Content_ID  Uncomp.size    Comp.size   Ratio Method{}  Data_series\n",
            if verbose { "    " } else { "" }
        )
        .as_bytes(),
    );
    let mut keys: Vec<i32> = cu_size.keys().copied().collect();
    keys.sort_unstable();
    let mut tot_size = 0i64;
    for key in keys {
        let cu = &cu_size[&key];
        let block = |out: &mut Vec<u8>| {
            if key < 0 {
                out.extend_from_slice(format!("BLOCK {:>8}", "CORE").as_bytes());
            } else {
                out.extend_from_slice(format!("BLOCK {key:>8}").as_bytes());
            }
        };
        let comp_idx = cu.sorted();
        if verbose {
            for (c, &comp) in comp_idx.iter().enumerate() {
                if cu.csize[comp] == 0 && c > 0 {
                    break;
                }
                if c > 0 {
                    out.push(b'\n');
                }
                block(out);
                out.extend_from_slice(
                    format!(" {:>12} {:>12}", cu.usize[comp], cu.csize[comp]).as_bytes(),
                );
                ratio(
                    cu.csize[comp],
                    cu.usize[comp],
                    METHOD_STR[comp].as_bytes(),
                    11,
                    out,
                );
                data_series(cid2ds, key, out);
            }
        } else {
            let csize: i64 = cu.csize.iter().sum();
            let usize: i64 = cu.usize.iter().sum();
            let mut cstr: Vec<u8> = comp_idx
                .iter()
                .take_while(|&&c| cu.csize[c] != 0)
                .map(|&c| METHOD_CHAR[c])
                .collect();
            if cstr.is_empty() {
                cstr.push(b'.');
            }
            block(out);
            out.extend_from_slice(format!(" {usize:>12} {csize:>12}").as_bytes());
            ratio(csize, usize, &cstr, 7, out);
            data_series(cid2ds, key, out);
        }
        if key >= 0 && key == ref_seq_blk {
            out.extend_from_slice(b" embedded_ref");
        }
        out.push(b'\n');
        tot_size += cu.csize.iter().sum::<i64>();
    }
    Some(tot_size)
}

/// The running state of `cram_size`.
struct Walk {
    verbose: bool,
    encodings: bool,
    cu_size: HashMap<i32, CuSize>,
    cid2ds: Option<Cid2Ds>,
    ref_seq_blk_used: i32,
    nseqs: i64,
    nbases: i64,
    ncont: i64,
    nslice: i64,
}

impl Walk {
    fn event(&mut self, ev: SizeEvent<'_>, out: &mut Vec<u8>, log: &mut Log<'_>) {
        match ev {
            SizeEvent::Container(c) => {
                self.nseqs += i64::from(c.num_records);
                self.nbases += c.num_bases;
                self.ncont += 1;
                self.nslice += i64::from(c.num_landmarks);
            }
            SizeEvent::CompHdr(h) => {
                if self.encodings {
                    out.extend_from_slice(b"Container encodings\n");
                    out.extend_from_slice(&describe_encodings(h));
                    out.push(b'\n');
                }
                self.cid2ds.get_or_insert_with(Cid2Ds::default).update(h);
            }
            SizeEvent::Slice(h) => {
                let r = h.ref_base_id;
                if r >= 0 {
                    if self.ref_seq_blk_used == -1 {
                        self.ref_seq_blk_used = r;
                    } else if self.ref_seq_blk_used != r {
                        let _ = log.err().write_all(
                            b"Embedded reference is not consistently using the same Content-Id.\n\
                              Reported figures for reference will be invalid.\n",
                        );
                    }
                }
            }
            SizeEvent::Block(b) => {
                let cid = if b.content_type == opaqs_hts::cram::io::CORE {
                    -1
                } else {
                    b.content_id
                };
                let cm = expand_method(&b.data, b.comp_size, b.orig_method);
                let comp = expanded(&cm);
                let e = self.cu_size.entry(cid).or_insert_with(|| CuSize {
                    csize: [0; COMP_MAX],
                    usize: [0; COMP_MAX],
                });
                e.csize[comp] += i64::from(b.comp_size);
                e.usize[comp] += i64::from(b.uncomp_size);
            }
        }
    }
}

/// Standard output or the `-o` file (its first write error kept, ledger D11).
enum OutFp<'a> {
    Stdout(&'a mut dyn Write),
    File(std::io::BufWriter<std::fs::File>, Option<Errno>),
}

impl OutFp<'_> {
    /// `print_error("cram_size", msg)`: standard output flushed first.
    fn perr(&mut self, log: &mut Log<'_>, msg: &[u8]) {
        let mut sink = std::io::sink();
        let so: &mut dyn Write = match self {
            OutFp::Stdout(w) => &mut **w,
            OutFp::File(..) => &mut sink,
        };
        print_error(so, log.err(), "cram_size", msg);
    }

    fn put(&mut self, b: &[u8]) {
        match self {
            OutFp::Stdout(w) => {
                let _ = w.write_all(b);
            }
            OutFp::File(w, e) => {
                if e.is_none()
                    && let Err(x) = w.write_all(b)
                {
                    *e = Some(Errno::from_io(&x));
                }
            }
        }
    }
}

/// `cram_size(hf_in, in, h, outfp, verbose, encodings)`: 0, or -1 after its message.
fn cram_size(
    fp: &mut HtsFile<'_>,
    outfp: &mut OutFp<'_>,
    verbose: bool,
    encodings: bool,
    log: &mut Log<'_>,
) -> i32 {
    let mut w = Walk {
        verbose,
        encodings,
        cu_size: HashMap::new(),
        cid2ds: None,
        ref_seq_blk_used: -1,
        nseqs: 0,
        nbases: 0,
        ncont: 0,
        nslice: 0,
    };
    let mut out = Vec::new();
    let walked = match fp.cram_mut() {
        None => {
            outfp.perr(log, b"Input is not a CRAM file");
            None
        }
        Some(cram) => {
            let r = cram.size_walk(log, |ev, log| {
                w.event(ev, &mut out, log);
                Ok(())
            });
            Some((r, cram.htell()))
        }
    };
    let ok = match walked {
        Some((Ok(()), end)) => {
            match report_size(
                &mut out,
                w.verbose,
                w.ref_seq_blk_used,
                &w.cu_size,
                w.cid2ds.as_ref(),
            ) {
                Some(tot_size) => {
                    let end = i64::try_from(end).unwrap_or(i64::MAX);
                    out.extend_from_slice(
                        format!(
                            "\nNumber of containers  {:>18}\nNumber of slices      {:>18}\n\
                             Number of sequences   {:>18}\nNumber of bases       {:>18}\n\
                             Total file size       {end:>18}\nFormat overhead size  {:>18}\n",
                            w.ncont,
                            w.nslice,
                            w.nseqs,
                            w.nbases,
                            end - tot_size
                        )
                        .as_bytes(),
                    );
                    true
                }
                None => false,
            }
        }
        _ => false,
    };
    if ok {
        outfp.put(&out);
        return 0;
    }
    // report anyway (partial files), then the error
    let _ = report_size(
        &mut out,
        w.verbose,
        w.ref_seq_blk_used,
        &w.cu_size,
        w.cid2ds.as_ref(),
    );
    outfp.put(&out);
    if let OutFp::File(f, e) = outfp
        && e.is_none()
        && let Err(x) = f.flush()
    {
        *e = Some(Errno::from_io(&x));
    }
    outfp.perr(log, b"Failed in decoding CRAM file");
    -1
}

/// `main_cram_size`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut lopts = vec![
        LongOpt::new("output", HasArg::Required, i32::from(b'o')),
        LongOpt::new("verbose", HasArg::No, i32::from(b'v')),
        LongOpt::new("encodings", HasArg::No, i32::from(b'e')),
    ];
    lopts.extend(global_lopts([b'-', 0, b'-', b'-', b'-', b'-']));
    let mut ga = GlobalArgs::default();
    let (mut usage, mut verbose, mut encodings) = (false, false, false);
    // every -o, created as C opens it (fopen "w"); cut once the input is known (D17 (f))
    let mut outputs: Vec<String> = Vec::new();
    let mut g = Getopt::new(args, "vo:e", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let arg = g.optarg.clone().unwrap_or_default();
        match u8::try_from(c).unwrap_or(0) {
            b'o' => {
                let p = std::path::Path::new(&arg);
                let r = if std::fs::metadata(p).is_ok_and(|m| m.is_dir()) {
                    Err(Errno::IsDir)
                } else {
                    std::fs::OpenOptions::new()
                        .write(true)
                        .create(true)
                        .truncate(false)
                        .open(p)
                        .map(drop)
                        .map_err(|e| Errno::from_io(&e))
                };
                if let Err(e) = r {
                    // perror(optarg), then `goto err` with nothing open
                    let _ = log
                        .err()
                        .write_all(format!("{arg}: {}\n", e.strerror()).as_bytes());
                    return 1;
                }
                outputs.push(arg);
            }
            b'v' => verbose = true,
            b'e' => encodings = true,
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    usage = true;
                }
            }
        }
    }
    let ops: Vec<String> = g.operands().to_vec();
    let fname = ops.first().cloned().unwrap_or_else(|| "-".to_string());
    // ledger D17 (f): an output naming the input is refused before it is cut
    for of in &outputs {
        if let Some(i) = crate::util::output_is_an_input(of, [fname.as_str()]) {
            print_error(
                io.stdout,
                log.err(),
                "cram_size",
                &crate::util::output_is_an_input_message(of, i),
            );
            return 1;
        }
    }
    let mut file_out = None;
    for of in &outputs {
        match opaqs_hts::hfile::create_file(std::path::Path::new(of)) {
            Ok(f) => file_out = Some(std::io::BufWriter::new(f)),
            Err(e) => {
                let _ = log
                    .err()
                    .write_all(format!("{of}: {}\n", e.strerror()).as_bytes());
                return 1;
            }
        }
    }
    if (ops.is_empty() && io.stdin_is_tty) || usage {
        let _ = io
            .stdout
            .write_all(b"Usage: samtools cram_size [-ve] [-o out.size] [in.cram]\n");
        // ledger D17: 0 only for the call without arguments; C also gives it after a bad option,
        // with the -o file cut and nothing written
        return i32::from(usage && !crate::util::asks_for_help(args));
    }
    // hopen(fn, "r") then hts_hopen(hf_in, fn, "r"): no global input options
    let mut fp = match HtsFile::hopen_open(&fname, Some(io.stdin.reborrow()), &mut log) {
        Ok(f) => f,
        Err(OpenError(e)) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "cram_size",
                format!("failed to open file '{fname}'").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    // CRAM: "EOF marker is absent" comes from sam_close, after the report
    fp.defer_eof_warning();
    if fp.hdr_read(&mut log).is_err() {
        fp.close_eof_warning(&mut log);
        return 1;
    }
    let mut outfp = match file_out {
        Some(f) => OutFp::File(f, None),
        None => OutFp::Stdout(&mut *io.stdout),
    };
    let ret = cram_size(&mut fp, &mut outfp, verbose, encodings, &mut log);
    let mut ret = i32::from(ret != 0);
    // fclose(outfp): C ignores its result; lost output is still reported (ledger D11)
    if let OutFp::File(mut f, mut e) = outfp {
        if e.is_none()
            && let Err(x) = f.flush()
        {
            e = Some(Errno::from_io(&x));
        }
        if let Some(e) = e {
            let of = outputs.last().cloned().unwrap_or_default();
            print_error_errno(
                io.stdout,
                log.err(),
                "cram_size",
                format!("writing to \"{of}\" failed").as_bytes(),
                Some(e),
            );
            ret = 1;
        }
    }
    fp.close_eof_warning(&mut log);
    ret
}
