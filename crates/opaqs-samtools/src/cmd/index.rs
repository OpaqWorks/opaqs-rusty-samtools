//! `samtools index` (bam_index.c: `bam_index`, `nonexistent_or_index`, `index_usage`) over
//! htslib's `sam_index_build3` ([`opaqs_hts::idxbuild`]).
use crate::Io;
use crate::sam_opts::{global_lopts, parse_int_value};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::htsfile::{Category, detect_format};
use opaqs_hts::idxbuild::sam_index_build3;
use opaqs_hts::log::{Errno, Log};
use std::io::Write;

/// `BAM_LIDX_SHIFT`.
const BAM_LIDX_SHIFT: i32 = 14;

fn index_usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        format!(
            "Usage: samtools index -M [-bc] [-m INT] <in1.bam> <in2.bam>...\n\
             \x20  or: samtools index [-bc] [-m INT] <in.bam> [out.index]\n\
             Options:\n\
             \x20 -b, --bai            Generate BAI-format index for BAM files [default]\n\
             \x20 -c, --csi            Generate CSI-format index for BAM files\n\
             \x20 -m, --min-shift INT  Set minimum interval size for CSI indices to 2^INT [{BAM_LIDX_SHIFT}]\n\
             \x20 -M                   Interpret all filename arguments as files to be indexed\n\
             \x20 -o, --output FILE    Write index to FILE [alternative to <out.index> in args]\n\
             \x20 -@, --threads INT    Sets the number of additional threads [0]\n"
        )
        .as_bytes(),
    );
}

/// `nonexistent_or_index(fn)`: true when the file cannot be opened, or can be positively
/// identified as an index file; and the `errno` a failed `open` or read leaves behind
/// (C's global `errno`, which a later `print_error_errno` prints).
fn nonexistent_or_index(fname: &str, io: &mut Io<'_>) -> (bool, Option<Errno>) {
    // hopen(fn, "r"): URL schemes, "-", a local file (Linux opens a directory; the first
    // read in hts_detect_format2 fails)
    let mut log = Log::new(&mut *io.stderr);
    let mut hf = match opaqs_hts::hfile::hopen(fname, Some(io.stdin.reborrow()), &mut log) {
        Ok(h) => h,
        Err(e) => return (true, Some(e)),
    };
    match detect_format(&mut hf, Some(fname)) {
        // hclose fails when the hFILE recorded an error
        Ok(f) => (
            hf.err.is_none() && f.category == Category::IndexFile,
            hf.err,
        ),
        // Errno::Other(0): the detection failed without an errno (an xz peek)
        Err(e) => (false, (e != Errno::Other(0)).then_some(e)),
    }
}

/// `bam_index`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut csi = false;
    let mut min_shift = BAM_LIDX_SHIFT;
    let mut multiple = false;
    let mut n_threads = crate::sam_opts::default_threads();
    let mut fn_idx: Option<String> = None;
    let mut lopts = global_lopts(*b"-----@");
    lopts.extend([
        LongOpt::new("output", HasArg::Required, i32::from(b'o')),
        LongOpt::new("bai", HasArg::No, i32::from(b'b')),
        LongOpt::new("csi", HasArg::No, i32::from(b'c')),
        LongOpt::new("min-shift", HasArg::Required, i32::from(b'm')),
    ]);
    let mut g = Getopt::new(args, "bcm:Mo:@:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(io.stderr);
        if c == END {
            break;
        }
        match u8::try_from(c).unwrap_or(0) {
            b'b' => csi = false,
            b'c' => csi = true,
            b'm' => {
                csi = true;
                match parse_int_value(g.optarg.as_deref().unwrap_or("")) {
                    Some(v) => min_shift = v,
                    None => {
                        print_error(io.stdout, io.stderr, "index", b"invalid min_shift");
                        index_usage(io.stderr);
                        return 1;
                    }
                }
            }
            b'M' => multiple = true,
            b'o' => fn_idx.clone_from(&g.optarg),
            b'@' => match parse_int_value(g.optarg.as_deref().unwrap_or("")) {
                Some(v) => n_threads = v,
                None => {
                    print_error(io.stdout, io.stderr, "index", b"invalid thread count");
                    index_usage(io.stderr);
                    return 1;
                }
            },
            _ => {
                index_usage(io.stderr);
                return 1;
            }
        }
    }
    let ops = g.operands().to_vec();
    let mut n_files = ops.len();
    if n_files == 0 {
        index_usage(io.stdout);
        return 0;
    }
    // C's errno as the calls below leave it (None = never set)
    let mut errno: Option<Errno> = None;
    // Handle legacy synopsis
    if n_files == 2 && fn_idx.is_none() {
        let (yes, e) = nonexistent_or_index(&ops[1], io);
        errno = e.or(errno);
        if yes {
            n_files = 1;
            fn_idx = Some(ops[1].clone());
        }
    }
    if n_files > 1 && !multiple {
        print_error(
            io.stdout,
            io.stderr,
            "index",
            b"use -M to enable indexing more than one alignment file",
        );
        return 1;
    }
    if fn_idx.is_some() && n_files > 1 {
        print_error(
            io.stdout,
            io.stderr,
            "index",
            b"can't use -o with multiple input alignment files",
        );
        return 1;
    }
    // ledger D17: `-o` naming the input; C truncates a CRAM before it reads its containers
    // (bgzf_open of the index comes first) and writes a BAM's index over the BAM
    if let Some(o) = &fn_idx
        && let Some(i) =
            crate::util::output_is_an_input(o, ops[..n_files].iter().map(String::as_str))
    {
        print_error(
            io.stdout,
            io.stderr,
            "index",
            &crate::util::output_is_an_input_message(o, i),
        );
        return 1;
    }
    for f in &ops[..n_files] {
        let out = {
            let mut log = Log::new(&mut *io.stderr);
            sam_index_build3(
                f,
                fn_idx.as_deref(),
                if csi { min_shift } else { 0 },
                n_threads,
                errno,
                io.stdin.reborrow(),
                &mut *io.stdout,
                &mut log,
            )
        };
        errno = out.errno.or(errno);
        if out.ret < 0 {
            match out.ret {
                -2 => print_error_errno(
                    io.stdout,
                    io.stderr,
                    "index",
                    format!("failed to open \"{f}\"").as_bytes(),
                    errno,
                ),
                -3 => print_error(
                    io.stdout,
                    io.stderr,
                    "index",
                    format!("\"{f}\" is in a format that cannot be usefully indexed").as_bytes(),
                ),
                -4 => match &fn_idx {
                    Some(x) => print_error(
                        io.stdout,
                        io.stderr,
                        "index",
                        format!("failed to create or write index \"{x}\"").as_bytes(),
                    ),
                    None => print_error(
                        io.stdout,
                        io.stderr,
                        "index",
                        b"failed to create or write index",
                    ),
                },
                _ => print_error_errno(
                    io.stdout,
                    io.stderr,
                    "index",
                    format!("failed to create index for \"{f}\"").as_bytes(),
                    errno,
                ),
            }
            return 1;
        }
    }
    0
}
