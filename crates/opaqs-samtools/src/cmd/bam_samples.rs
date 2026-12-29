//! `samtools samples` (bam_samples.c, the whole file): the samples (`@RG SM`, or the tag of
//! `-T`) of SAM/BAM files, optionally whether each is indexed and which `-f`/`-F` reference
//! matches its `@SQ` lines.
//!
//! * The samples of one file are printed in the bucket order of C's khash string set
//!   (`KHASH_MAP_INIT_STR`, FNV-1a), ported in `opaqs_hts::khash`.
//! * CRAM input is read through `opaqs_hts::cram` as in `view`.
//! * `-o FILE` is written with LF line ends (ledger D5: the Windows build opens it in text
//!   mode, CR LF).
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh};
use opaqs_hts::faidx::{FaiFormat, Faidx, fai_load3_format};
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::khash::KhStr;
use opaqs_hts::log::Errno;
use std::cell::RefCell;
use std::io::Write;

/// The refusal of a file name, read from a list, that is not valid UTF-8 (ledger D18).
const NOT_UTF8_NAME: &[u8] =
    b"a file name that is not valid UTF-8 is not supported in OpaqsRustySamtools";

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools samples [options] <input> [...]\n\
\x20      samtools samples [options] -X f1.bam f2.bam f1.bam.bai f2.bai \n\
\x20      find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.cram\" \\) | samtools samples [options]\n\
\x20      find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.bai\" \\) | sort | paste - - | samtools samples -X [options]\n\
\n\
Options:\n\
\x20 -?              print help and exit\n\
\x20 -h              add the columns header before printing the results\n\
\x20 -i              test if the file is indexed.\n\
\x20 -T <tag>        provide the sample tag name from the @RG line [SM].\n\
\x20 -o <file>       output file [stdout].\n\
\x20 -f <file.fa>    load an indexed fasta file in the collection of references. Can be used multiple times.\n\
\x20 -F <file.txt>   read a file containing the paths to indexed fasta files. One path per line.\n\
\x20 -X              use a custom index file.\n\
\n\
\x20Using -f or -F will add a column containing the path to the reference or \".\" if the reference was not found.\n\
\n",
    );
}

/// `Params` (the references in C's list order: the last loaded first).
struct Params<'r> {
    tag: Vec<u8>,
    faidx: Vec<(String, Faidx<'r>)>,
    test_index: bool,
}

/// Where the lines go: standard output (each C call one write) or a file.
enum Out<'s, 'o> {
    Stdout(Sh<'s, 'o>),
    /// The text, the file it goes to at the end, and the file's name.
    File(Vec<u8>, std::fs::File, String),
    /// An input is the output file (ledger D17 (f)): it stays as it is.
    Refused,
}

impl Out<'_, '_> {
    fn put(&mut self, b: &[u8]) {
        match self {
            Out::Stdout(s) => {
                let _ = s.write_all(b);
            }
            Out::File(v, ..) => v.extend_from_slice(b),
            Out::Refused => {}
        }
    }

    /// False, after the message, when the output file is one of `inputs`: C has emptied it
    /// before it reads the first of them (ledger D17 (f)).
    fn is_no_input(&mut self, cx: &mut Cx<'_, '_, '_>, inputs: &[&str]) -> bool {
        let Out::File(_, _, name) = self else {
            return true;
        };
        let Some(m) = crate::util::refuse_output(name, false, inputs) else {
            return true;
        };
        cx.perr("samples", &m);
        *self = Out::Refused;
        false
    }
}

/// `load_dictionary`: false after the message.
fn load_dictionary(cx: &mut Cx<'_, '_, '_>, p: &mut Params<'_>, filename: &str) -> bool {
    let mut en: Option<Errno> = None;
    match fai_load3_format(
        filename,
        None,
        None,
        true,
        FaiFormat::Fasta,
        None,
        None,
        &mut cx.log,
        &mut en,
    ) {
        Some(f) => {
            // insert at the beginning of the linked list
            p.faidx.insert(0, (filename.to_string(), f));
            true
        }
        None => {
            cx.perr_errno(
                "samples",
                format!("Cannot load index from \"{filename}\"").as_bytes(),
                en,
            );
            false
        }
    }
}

/// `load_dictionaries`: one path per line of FILE.
fn load_dictionaries(
    cx: &mut Cx<'_, '_, '_>,
    p: &mut Params<'_>,
    filename: &str,
    stdin: StdinSource<'_>,
) -> bool {
    let mut f = match HtsFile::open(filename, Some(stdin), None, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "samples",
                format!("Cannot open \"{filename}\"").as_bytes(),
                Some(e.0),
            );
            return false;
        }
    };
    let mut ks = Vec::new();
    let mut ok = true;
    while f.hts_getline(&mut ks, &mut cx.log) >= 0 {
        // ledger D18: a file name that is not UTF-8 is refused, never rewritten
        let Ok(line) = std::str::from_utf8(cut_nul(&ks)) else {
            cx.perr("samples", NOT_UTF8_NAME);
            ok = false;
            break;
        };
        if !load_dictionary(cx, p, line) {
            ok = false;
            break;
        }
    }
    let _ = f.close();
    ok
}

fn cut_nul(s: &[u8]) -> &[u8] {
    &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]
}

/// `print_sample`.
fn print_sample(
    p: &Params<'_>,
    out: &mut Out<'_, '_>,
    h: &SamHdr,
    has_index: bool,
    sample: &[u8],
    fname: &str,
) {
    out.put(sample);
    out.put(b"\t");
    out.put(fname.as_bytes());
    if p.test_index {
        out.put(if has_index { b"\tY" } else { b"\tN" });
    }
    if !p.faidx.is_empty() {
        let mut found: Option<&str> = None;
        for (name, f) in &p.faidx {
            // names and lengths the same, in the same order
            let n = f.nseq();
            if n == h.n_targets() {
                let mut i = 0;
                while i < n {
                    let seq = &f.idx.names[i];
                    if cut_nul(seq) != cut_nul(&h.target_name[i]) {
                        break;
                    }
                    // faidx_seq_len: int, at most INT_MAX, compared as unsigned
                    let len = f
                        .idx
                        .hash
                        .get(seq)
                        .map_or(-1i64, |x| x.len.min(i32::MAX as u64) as i64);
                    if (len as i32) as u32 != h.target_len[i] {
                        break;
                    }
                    i += 1;
                }
                if i == n {
                    found = Some(name);
                    break;
                }
            }
        }
        out.put(b"\t");
        match found {
            None => out.put(b"."),
            Some(n) => out.put(n.as_bytes()),
        }
    }
    out.put(b"\n");
}

/// `print_samples`: false after the message.
fn print_samples(
    cx: &mut Cx<'_, '_, '_>,
    p: &Params<'_>,
    out: &mut Out<'_, '_>,
    fname: &str,
    bai: Option<&str>,
    stdin: StdinSource<'_>,
) -> bool {
    let named: Vec<&str> = std::iter::once(fname).chain(bai).collect();
    if !out.is_no_input(cx, &named) {
        return false;
    }
    let mut inp = match HtsFile::open(fname, Some(stdin), None, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "samples",
                format!("Failed to open \"{fname}\" for reading").as_bytes(),
                Some(e.0),
            );
            return false;
        }
    };
    let Ok(mut h) = inp.hdr_read(&mut cx.log) else {
        cx.perr(
            "samples",
            format!("Failed to read the header from \"{fname}\"").as_bytes(),
        );
        let _ = inp.close();
        return false;
    };
    let mut has_index = false;
    if p.test_index {
        // sam_index_load3(..., HTS_IDX_SILENT_FAIL): CRAM's loader is not silent
        let (idx, _) = opaqs_hts::index::sam_index_load_fp(&mut inp, fname, bai, true, &mut cx.log);
        if let Some(i) = idx {
            has_index = true;
            opaqs_hts::index::hts_idx_destroy(&mut inp, i);
        }
    }
    let mut set: KhStr<i32> = KhStr::new();
    let mut count_samples = 0;
    // sam_hdr_count_lines: -1 for a header that does not parse
    let n_rg = h.count_lines(b"RG", &mut cx.log).unwrap_or(0);
    for i in 0..n_rg {
        let Ok(Some(v)) = h.find_tag_pos(b"RG", i as i32, &p.tag, &mut cx.log) else {
            continue;
        };
        let key = cut_nul(&v).to_vec();
        if set.get_key(&key) != set.end() {
            continue;
        }
        if set.put_key(key).is_err() {
            cx.perr("samples", b"Failed to insert key into sample_set");
            let _ = inp.close();
            return false;
        }
        count_samples += 1;
    }
    if count_samples == 0 {
        print_sample(p, out, &h, has_index, b".", fname);
    } else {
        for k in 0..set.end() {
            if set.exist(k) {
                let s = set.key_ref(k).clone();
                print_sample(p, out, &h, has_index, &s, fname);
            }
        }
    }
    let _ = inp.close();
    true
}

/// `main_samples`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut p = Params {
        tag: b"SM".to_vec(),
        faidx: Vec::new(),
        test_index: false,
    };
    let (mut print_header, mut has_index_file) = (false, false);
    let mut out_filename: Option<String> = None;
    let mut g = Getopt::new(argv, "?hiXo:f:F:T:", &[], io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x68 => print_header = true,
            0x6f => out_filename = Some(oa),
            0x69 => p.test_index = true,
            0x66 => {
                if !load_dictionary(&mut cx, &mut p, &oa) {
                    return 1;
                }
            }
            0x46 => {
                if !load_dictionaries(&mut cx, &mut p, &oa, io.stdin.reborrow()) {
                    return 1;
                }
            }
            0x54 => {
                if oa.len() != 2 {
                    cx.perr(
                        "samples",
                        format!("Length of tag \"{oa}\" is not 2.").as_bytes(),
                    );
                    return 1;
                }
                p.tag = oa.into_bytes();
            }
            0x3f => {
                let mut sh = Sh(&stdout_cell);
                usage(&mut sh);
                return 0;
            }
            0x58 => has_index_file = true,
            _ => {
                usage(cx.log.err());
                return 1;
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.is_empty() && io.stdin_is_tty {
        usage(cx.log.err());
        return 1;
    }
    let mut out = match &out_filename {
        Some(f) => match opaqs_hts::hfile::open_to_write(std::path::Path::new(f)) {
            Ok(file) => Out::File(Vec::new(), file, f.clone()),
            Err(e) => {
                cx.perr_errno(
                    "samples",
                    format!("Cannot open \"{f}\" for writing").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        },
        None => Out::Stdout(Sh(&stdout_cell)),
    };
    let fastas: Vec<&str> = p.faidx.iter().map(|(n, _)| n.as_str()).collect();
    if !out.is_no_input(&mut cx, &fastas) {
        return 1;
    }
    if print_header {
        let mut l = b"#".to_vec();
        l.extend_from_slice(&p.tag);
        l.extend_from_slice(b"\tPATH");
        out.put(&l);
        if p.test_index {
            out.put(b"\tINDEX");
        }
        if !p.faidx.is_empty() {
            out.put(b"\tREFERENCE");
        }
        out.put(b"\n");
    }
    let mut status = 0;
    if operands.is_empty() {
        // each line of standard input names a file (and with -X its index after a tab). As
        // in C a line is served when it is read: what a later read of the list would print
        // (a damaged or unfinished compressed list) comes after it, or never when a line
        // has ended the run
        match HtsFile::open("-", Some(io.stdin.reborrow()), None, &mut cx.log) {
            Ok(mut fp) => {
                let mut ks = Vec::new();
                while fp.hts_getline(&mut ks, &mut cx.log) >= 0 {
                    let l = cut_nul(&ks);
                    let (path, bai) = if has_index_file {
                        match l.iter().position(|&c| c == b'\t') {
                            Some(t) if t + 1 < l.len() => (&l[..t], Some(&l[t + 1..])),
                            _ => {
                                // errno is what isatty(STDIN_FILENO) left (Linux: ENOTTY)
                                cx.perr_errno(
                                    "samples",
                                    format!(
                                        "Expected path-to-bam(tab)path-to-index but got \"{}\"",
                                        String::from_utf8_lossy(l)
                                    )
                                    .as_bytes(),
                                    Some(Errno::NoTty),
                                );
                                status = 1;
                                break;
                            }
                        }
                    } else {
                        (l, None)
                    };
                    // ledger D18: a file name that is not UTF-8 is refused, never rewritten
                    let (Ok(path), Ok(bai)) = (
                        std::str::from_utf8(path),
                        bai.map(std::str::from_utf8).transpose(),
                    ) else {
                        cx.perr("samples", NOT_UTF8_NAME);
                        status = 1;
                        break;
                    };
                    let path = path.to_string();
                    let bai = bai.map(str::to_string);
                    if !print_samples(
                        &mut cx,
                        &p,
                        &mut out,
                        &path,
                        bai.as_deref(),
                        StdinSource::Closed,
                    ) {
                        status = 1;
                        break;
                    }
                }
                let _ = fp.close();
            }
            Err(e) => {
                cx.perr_errno("samples", b"Cannot read from stdin", Some(e.0));
                status = 1;
            }
        }
    } else if has_index_file {
        if operands.len().is_multiple_of(2) {
            let n = operands.len() / 2;
            for i in 0..n {
                if !print_samples(
                    &mut cx,
                    &p,
                    &mut out,
                    &operands[i],
                    Some(&operands[i + n]),
                    io.stdin.reborrow(),
                ) {
                    status = 1;
                    break;
                }
            }
        } else {
            cx.perr(
                "samples",
                b"Odd number of filenames detected! Each BAM file should have an index file",
            );
            status = 1;
        }
    } else {
        for f in &operands {
            if !print_samples(&mut cx, &p, &mut out, f, None, io.stdin.reborrow()) {
                status = 1;
                break;
            }
        }
    }
    match out {
        Out::Stdout(mut s) => {
            if let Err(e) = s.flush() {
                cx.perr_errno("samples", b"Cannot flush output", Some(Errno::from_io(&e)));
                status = 1;
            }
        }
        Out::Refused => status = 1,
        Out::File(v, mut f, _) => {
            if let Err(e) = crate::util::cut(&f).and_then(|()| f.write_all(&v)) {
                cx.perr_errno("samples", b"Cannot flush output", Some(Errno::from_io(&e)));
                status = 1;
            }
        }
    }
    status
}
