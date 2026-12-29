//! Differential tests of `fixmate`, `calmd`, `depad`, `rmdup`,
//! `markdup`, `ampliconclip` and `ampliconstats` against the reference
//! samtools binary, through the built EXE.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_edit -- --ignored --nocapture --test-threads 1`.
//!
//! Every input file (SAM, BAM, FASTA, `.fai`) that samtools would make is made by the
//! reference binary, so both programs read the same bytes. Compared for every run: exit
//! status, stdout, the whole stderr (getopt lines translated to glibc's, ledger D3; strerror
//! wordings to glibc's, D5) and every output file. BGZF streams are compared after inflating
//! their whole blocks (D1); the `@PG` line each program adds is taken out of SAM and BAM
//! headers and counted (D2). CRAM output is compared byte for byte but for `@PG`, or by its
//! records and a run with SAM output (`diff_harness::cram::settle`, stages `cram output: ...`).
//! Differences the ledger names are mapped by name, each a stage:
//! * `d17-output-is-an-input`: `fixmate`, `rmdup`, `depad -o` with an output that is the
//!   input are refused (the reference is not run on these: it destroys its input);
//! * `d17-depad-equal`: `depad` on reads with `=` in SEQ, a test of its own
//!   ([`depad_takes_an_equal_sign_for_a_base`]);
//! * `d4-*`: refusals where samtools 1.25 reads or writes outside a buffer or fails an
//!   assertion, each accepted only when the input has the fact that makes it possible;
//! * `threads-change-reference` (D13): with `-@` the reference's own run without it decides;
//! * `d5-long-32-bit`: an `atoi`/`strtol` value beyond 32 bits, where the Windows reference
//!   saturates (D5 (e)); the model build (`model-win32-long`) compares these in full;
//! * `win32-directory-as-output`: an output name that is a directory (D5);
//! * markdup: the program's path in the statistics' `COMMAND` (each program prints its
//!   own `argv[0]`) and the PID and clock part of a temporary file's name are put in words
//!   before the comparison; a statistics file is compared with its line ends made LF
//!   (`d5-stats-file-crlf`: the Windows reference writes it in text mode); `regcomp`'s
//!   error text (`d5-regex-wording`: the Windows build links TRE); no temporary file may be
//!   left behind by the port (`markdup-temp-left`);
//! * ampliconclip / ampliconstats: the program's path in the statistics' `COMMAND` and the
//!   report's `Samtools version` line put in words (D2); text written through C stdio in
//!   text mode (the report on stdout, `-o`, `-f`, `--primer-counts`) compared with LF line
//!   ends (`d5-text-mode`); the reference's unsigned `nan` (MinGW-w64's printf) as glibc's
//!   `-nan` (`win32-nan-sign`); the UCRT's `-nan(ind)` is not mapped (never met, counted
//!   by `win32-nan-ind`);
//!   `qsort` ties (`d5-qsort-ties`): the default build sorts as glibc,
//!   the model build as the reference's UCRT and compares them in full; isatty's ENOTTY
//!   (`win32-isatty-errno`).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::format_push_string,
    clippy::too_many_arguments,
    clippy::many_single_char_names,
    clippy::fn_params_excessive_bools,
    clippy::struct_excessive_bools,
    clippy::format_collect,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::map_unwrap_or,
    clippy::single_match_else,
    clippy::naive_bytecount,
    clippy::decimal_bitwise_operands,
    clippy::manual_contains
)]

mod diff_harness;
use diff_harness::*;
use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

/// The long options of the four commands (bam_mate.c, bam_md.c, padding.c, bam_rmdup.c).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    let mut v = match cmd {
        "fixmate" => global_lopts(*b"-\0O\0\0@"),
        "calmd" | "fillmd" => global_lopts(*b"-\0\0\0\0@"),
        "depad" | "pad2unpad" => global_lopts(*b"-\0\0\0T-"),
        "rmdup" => global_lopts(*b"-\0\0\0\0-"),
        "ampliconclip" => {
            let mut v = global_lopts(*b"-\0O\0\0@");
            v.extend([
                ("no-PG", 0, 1002),
                ("soft-clip", 0, 1003),
                ("hard-clip", 0, 1004),
                ("strand", 0, 1005),
                ("clipped", 0, 1006),
                ("fail", 0, 1007),
                ("both-ends", 0, 1008),
                ("filter-len", 1, 1009),
                ("fail-len", 1, 1010),
                ("no-excluded", 0, 1011),
                ("rejects-file", 1, 1012),
                ("primer-counts", 1, 1013),
                ("original", 0, 1014),
                ("keep-tag", 0, 1015),
                ("tolerance", 1, 1016),
                ("unmap-len", 1, 1017),
            ]);
            return Some(v);
        }
        "ampliconstats" => {
            let mut v = global_lopts(*b"I\0--\0@");
            v.extend([
                ("help", 0, i32::from(b'h')),
                ("flag-require", 1, i32::from(b'f')),
                ("flag-filter", 1, i32::from(b'F')),
                ("min-depth", 1, i32::from(b'd')),
                ("output", 1, i32::from(b'o')),
                ("pos-margin", 1, i32::from(b'm')),
                ("use-sample-name", 0, i32::from(b's')),
                ("max-amplicons", 1, i32::from(b'a')),
                ("max-amplicon-length", 1, i32::from(b'l')),
                ("tlen-adjust", 1, i32::from(b't')),
                ("tcoord-min-count", 1, i32::from(b'c')),
                ("tcoord-bin", 1, i32::from(b'b')),
                ("depth-bin", 1, i32::from(b'D')),
                ("single-ref", 0, i32::from(b'S')),
            ]);
            return Some(v);
        }
        "markdup" => {
            let mut v = global_lopts(*b"-\0O\0\0@");
            v.extend([
                ("include-fails", 0, 1001),
                ("no-PG", 0, 1002),
                ("mode", 1, i32::from(b'm')),
                ("no-multi-dup", 0, 1003),
                ("read-coords", 1, 1004),
                ("coords-order", 1, 1005),
                ("barcode-tag", 1, 1006),
                ("barcode-name", 0, 1007),
                ("barcode-rgx", 1, 1008),
                ("use-read-groups", 0, 1009),
                ("json", 0, 1010),
                ("duplicate-count", 0, 1011),
                ("move-umi-to-tag", 0, 1012),
                ("umi-separator", 1, 1013),
            ]);
            return Some(v);
        }
        _ => return None,
    };
    v.push(("no-PG", 0, 1));
    Some(v)
}

fn cmp_err(r: &[u8], o: &[u8], args: &[&str]) -> Result<(), String> {
    compare_stderr(r, o, args, long_options)
}

// ---------------------------------------------------------------- normalisation

/// The bytes of a stream with every whole BGZF block that inflates to the size and CRC it
/// states replaced by its content (ledger D1); everything else as it is.
fn inflate_bgzf(v: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 3);
    let mut i = 0;
    while i + 18 <= v.len() {
        let h = &v[i..];
        if !(h[0] == 0x1f && h[1] == 0x8b && h[2] == 8 && h[3] & 4 != 0) {
            break;
        }
        let xlen = usize::from(u16::from_le_bytes([h[10], h[11]]));
        // the BC subfield
        let mut bsize: Option<usize> = None;
        let mut k = 12;
        while k + 4 <= 12 + xlen && i + k + 4 <= v.len() {
            let slen = usize::from(u16::from_le_bytes([h[k + 2], h[k + 3]]));
            if h[k] == b'B' && h[k + 1] == b'C' && slen == 2 && i + k + 6 <= v.len() {
                bsize = Some(usize::from(u16::from_le_bytes([h[k + 4], h[k + 5]])) + 1);
            }
            k += 4 + slen;
        }
        let Some(bs) = bsize else { break };
        if i + bs > v.len() || bs < 12 + xlen + 8 {
            break;
        }
        let blk = &v[i..i + bs];
        let payload = &blk[12 + xlen..bs - 8];
        let crc = u32::from_le_bytes([blk[bs - 8], blk[bs - 7], blk[bs - 6], blk[bs - 5]]);
        let isize = u32::from_le_bytes([blk[bs - 4], blk[bs - 3], blk[bs - 2], blk[bs - 1]]);
        let mut d = Vec::new();
        if flate2::read::DeflateDecoder::new(payload)
            .read_to_end(&mut d)
            .is_err()
            || d.len() as u32 != isize
        {
            break;
        }
        let mut c = flate2::Crc::new();
        c.update(&d);
        if c.sum() != crc {
            break;
        }
        out.extend_from_slice(&d);
        i += bs;
    }
    out.extend_from_slice(&v[i..]);
    out
}

/// Whether a header line is the `@PG` line one of the two programs adds (ledger D2).
fn tool_pg(l: &[u8]) -> bool {
    l.starts_with(b"@PG\tID:samtools") || l.starts_with(b"@PG\tID:OpaqsRustySamtools")
}

/// SAM header text without the programs' own `@PG` lines; the number taken out.
fn strip_pg_text(t: &[u8]) -> (Vec<u8>, usize) {
    let mut o = Vec::with_capacity(t.len());
    let mut n = 0;
    let mut in_hdr = true;
    for l in t.split_inclusive(|&c| c == b'\n') {
        if in_hdr && !l.starts_with(b"@") {
            in_hdr = false;
        }
        if in_hdr && tool_pg(l) {
            n += 1;
        } else {
            o.extend_from_slice(l);
        }
    }
    (o, n)
}

/// An output as compared: BGZF inflated, the added `@PG` taken out of a SAM or BAM header.
/// A BGZF output with no `@PG` taken out also ends in its raw-bytes token (CRC-32 and
/// length): the compressed bytes are the reference's (ledger D1 ended for
/// libdeflate outputs); with `@PG` taken out they differ by design (D2), content only.
fn norm(v: &[u8]) -> (Vec<u8>, usize) {
    let (mut o, n) = norm_content(v);
    if n == 0 && v.starts_with(&[0x1f, 0x8b, 8, 4]) {
        o.extend_from_slice(
            format!(
                "\nraw {:08x} {}\n",
                opaqs_hts::deflate::crc32(0, v),
                v.len()
            )
            .as_bytes(),
        );
    }
    (o, n)
}

fn norm_content(v: &[u8]) -> (Vec<u8>, usize) {
    let d = inflate_bgzf(v);
    if d.starts_with(b"BAM\x01") && d.len() >= 8 {
        let lt = u32::from_le_bytes([d[4], d[5], d[6], d[7]]) as usize;
        if 8 + lt <= d.len() {
            let (t, n) = strip_pg_text(&d[8..8 + lt]);
            let mut o = b"BAM\x01".to_vec();
            o.extend_from_slice(&(t.len() as u32).to_le_bytes());
            o.extend_from_slice(&t);
            o.extend_from_slice(&d[8 + lt..]);
            return (o, n);
        }
        return (d, 0);
    }
    if d.starts_with(b"@") {
        return strip_pg_text(&d);
    }
    (d, 0)
}

// ---------------------------------------------------------------- the case runner

/// Facts about a case's input that make a refusal of the port possible.
#[derive(Default, Clone)]
struct Facts {
    /// the output names the input (D17 (f))
    same_file: bool,
    /// base modification tags whose trimming C may take outside the record (fixmate D4)
    mods_broken: bool,
    /// a read flagged as mapped without a reference (fixmate's assert, D4)
    mapped_no_ref: bool,
    /// a SEQ-* read with a CIGAR (BAQ / depad D4)
    seq_star: bool,
    /// a read past the end of its reference or FASTA sequence (BAQ / depad D4)
    past_end: bool,
    /// a read with both BQ and ZQ, ZQ first (BAQ D4)
    bq_zq: bool,
    /// a read with only clips in its CIGAR (depad D4)
    soft_only: bool,
    /// an unsorted input or keys colliding in 32 bits (rmdup D4)
    rmdup_freed: bool,
    /// an RG tag of a type bam_aux.c sizes differently (calmd -d D4)
    rg_odd: bool,
    /// a number beyond 32 bits (D5 (e)) in an option or a tag
    long: bool,
    /// markdup: single reads next to pairs at the same 5' end with a small window, where a
    /// chain of duplicates can name a read already written (D4)
    md_stale: bool,
    /// ampliconclip: a read without SEQ (hard clipping takes more than it holds, D4)
    ac_noseq: bool,
    /// ampliconclip: a read whose CIGAR ends in D or N (the right clip drops operations, D17)
    ac_lostops: bool,
    /// ampliconstats: a read outside its reference or an unmapped read let through (D4)
    as_outside: bool,
    /// ampliconstats: -a / -l values whose product wraps or cannot be allocated (D4)
    as_wrap: bool,
    /// a sort with equal elements whose order reaches the output (D5: glibc / UCRT qsort)
    sort_ties: bool,
    /// ampliconclip: a statistics or primer-counts file that cannot be made (C writes to
    /// a NULL FILE, D4)
    ac_badfile: bool,
}

fn has_threads(args: &[&str]) -> bool {
    args.iter().enumerate().any(|(i, a)| {
        let v = if *a == "-@" || *a == "--threads" {
            args.get(i + 1).copied()
        } else {
            a.strip_prefix("--threads=")
                .or_else(|| a.strip_prefix("-@").filter(|v| !v.is_empty()))
        };
        v.is_some_and(|v| v.trim() != "0" && !v.is_empty())
    })
}

fn without_threads(args: &[&str]) -> Vec<String> {
    let mut o = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = args[i];
        if a == "-@" || a == "--threads" {
            i += 2;
            continue;
        }
        if a.starts_with("--threads=") || (a.starts_with("-@") && a.len() > 2) {
            i += 1;
            continue;
        }
        o.push(a.to_string());
        i += 1;
    }
    o
}

/// The refusals of the port (ledger D4), the fact each needs and its stage.
fn refusals(f: &Facts) -> [(&'static str, bool, &'static str); 21] {
    [
        (
            "reads or writes outside the record here); refused",
            f.mods_broken,
            "d4-fixmate-mods-outside",
        ),
        (
            "with the failed assertion `a->core.tid >= 0`",
            f.mapped_no_ref,
            "d4-fixmate-assert",
        ),
        (
            "samtools 1.25 reads outside the record here",
            f.seq_star,
            "d4-outside-record",
        ),
        (
            "computes BAQ from memory it never set",
            f.past_end,
            "d4-no-reference-base",
        ),
        ("ZQ first", f.bq_zq, "d4-bq-zq"),
        (
            "has no reference length",
            f.soft_only,
            "d4-depad-no-reference-length",
        ),
        (
            "lies outside the reference sequence loaded",
            f.past_end,
            "d4-depad-outside",
        ),
        (
            "lies outside the mate's reference sequence",
            f.past_end,
            "d4-depad-outside",
        ),
        (
            "uses that read's freed memory here",
            f.rmdup_freed,
            "d4-rmdup-freed",
        ),
        (
            "sized outside the record by samtools 1.25's tag dropping",
            f.rg_odd,
            "d4-calmd-rg-drop",
        ),
        (
            "names a read already written (samtools 1.25 follows a pointer",
            f.md_stale,
            "d4-markdup-stale-chain",
        ),
        (
            "loops (samtools 1.25 never ends here)",
            f.md_stale,
            "d4-markdup-chain-loop",
        ),
        (
            "hard clipping removes more bases than it holds",
            f.ac_noseq,
            "d4-ampliconclip-no-seq",
        ),
        (
            "would take an operation before the CIGAR",
            f.ac_noseq,
            "d4-ampliconclip-before-cigar",
        ),
        (
            "would drop CIGAR operations",
            f.ac_lostops,
            "d17-ampliconclip-lost-operations",
        ),
        (
            "outside its reference (samtools 1.25 reads its primer lookup",
            f.as_outside,
            "d4-ampliconstats-outside",
        ),
        (
            "before its reference (samtools 1.25 writes before",
            f.as_outside,
            "d4-ampliconstats-outside",
        ),
        (
            "reaches outside its reference (samtools 1.25 writes outside",
            f.as_outside,
            "d4-ampliconstats-outside",
        ),
        (
            "-a and -l product wraps",
            f.as_wrap,
            "d4-ampliconstats-wrapped-array",
        ),
        (
            "samtools 1.25 writes to a NULL FILE",
            f.ac_badfile,
            "d4-ampliconclip-null-file",
        ),
        (
            "cannot succeed (samtools 1.25 crashes when it fails)",
            f.as_wrap,
            "d4-ampliconstats-allocation",
        ),
    ]
}

/// ampliconclip / ampliconstats as compared: the program's own path and the report's
/// version line put in words, text files and the report with LF line ends, the
/// reference's unsigned NaN as glibc's. (CRLF seen, the UCRT's `-nan(ind)` seen, not
/// mapped, an unsigned `nan` of the reference seen.)
fn ac_fix(
    o: &mut Out,
    files: &mut BTreeMap<String, Vec<u8>>,
    exe: &Path,
    report_out: bool,
) -> (bool, bool, bool) {
    let me = exe.to_string_lossy().into_owned().into_bytes();
    // the reference binary (not the port): its own NaN wording below
    let is_ref = !exe.to_string_lossy().contains("OpaqsRustySamtools");
    let mut crlf = false;
    let mut nan = (false, false);
    let text = |v: &[u8], crlf: &mut bool, nan: &mut (bool, bool)| -> Vec<u8> {
        if v.windows(2).any(|w| w == b"\r\n") {
            *crlf = true;
        }
        let mut t = replace_all(&crlf_to_lf(v), &me, b"SAMTOOLS");
        // (no mapping of the UCRT's `-nan(ind)`: the reference's float output does not go
        // through the UCRT's printf, see below, and the one it had until the last fixmate -M
        // round was never met by a seed; its stage `win32-nan-ind` stays at 0)
        if t.windows(9).any(|w| w == b"-nan(ind)") {
            nan.0 = true;
        }
        // the reference's 0/0 of a zero-length amplicon (`100.0 * covered / alen`,
        // `nbases / (double)alen`, computed at run time: the x86 default NaN, sign bit set)
        // prints `nan`: samtools.exe has MinGW-w64's own printf linked in (the exe holds
        // its `(null)`/`NaN`/`Inf` string table, and its only UCRT printf import is
        // `__stdio_common_vfprintf`), and that printf writes every NaN without its sign.
        // glibc writes the sign (`-nan`), as the port does: put in the port's words in the
        // reference's output only (seed 20270913 of the model build, an amplicon whose left
        // primer ends where its right one starts). Phase 4's coverage `nan` (D5 a) has the
        // same cause
        // (a whole field only: `nan` between a tab and a tab or the line's end)
        if is_ref {
            let mut out = Vec::with_capacity(t.len());
            let mut i = 0;
            while i < t.len() {
                if t[i..].starts_with(b"\tnan")
                    && matches!(t.get(i + 4), None | Some(b'\t' | b'\n'))
                {
                    nan.1 = true;
                    out.extend_from_slice(b"\t-nan");
                    i += 4;
                } else {
                    out.push(t[i]);
                    i += 1;
                }
            }
            t = out;
        }
        // the report's version line names the program (D2)
        let mut out = Vec::with_capacity(t.len());
        for l in t.split_inclusive(|&c| c == b'\n') {
            if l.starts_with(b"SS\tSamtools version: ") {
                out.extend_from_slice(b"SS\tSamtools version: X\n");
            } else {
                out.extend_from_slice(l);
            }
        }
        out
    };
    o.2 = replace_all(&o.2, &me, b"SAMTOOLS");
    if report_out {
        o.1 = text(&o.1, &mut crlf, &mut nan);
    }
    for (k, v) in files.iter_mut() {
        // the text files C writes through stdio (statistics, primer counts, the report)
        let data = k.ends_with(".txt") || k.ends_with(".tsv");
        if data {
            *v = text(v, &mut crlf, &mut nan);
        }
    }
    (crlf, nan.0, nan.1)
}

/// The temporary files `markdup -S` makes (`PREFIX` + `samtools.PID.N.tmp.K`) in a case
/// folder and its `adir`: their names; each is removed.
fn md_temp_files(dir: &Path) -> Vec<String> {
    let mut v = Vec::new();
    for d in [dir.to_path_buf(), dir.join("adir")] {
        for e in std::fs::read_dir(&d).into_iter().flatten().flatten() {
            let n = e.file_name().to_string_lossy().into_owned();
            if n.contains("samtools.") && n.contains(".tmp.") && e.path().is_file() {
                let _ = std::fs::remove_file(e.path());
                v.push(n);
            }
        }
    }
    v
}

/// `samtools.<digits>.<digits>.tmp` as `samtools.PID.N.tmp`.
fn md_temp_names(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    let pat = b"samtools.";
    while i < v.len() {
        if v[i..].starts_with(pat) {
            let mut j = i + pat.len();
            let d1 = j;
            while j < v.len() && v[j].is_ascii_digit() {
                j += 1;
            }
            if j > d1 && v.get(j) == Some(&b'.') {
                let d2 = j + 1;
                let mut k = d2;
                while k < v.len() && v[k].is_ascii_digit() {
                    k += 1;
                }
                if k > d2 && v[k..].starts_with(b".tmp") {
                    o.extend_from_slice(b"samtools.PID.N.tmp");
                    i = k + 4;
                    continue;
                }
            }
        }
        o.push(v[i]);
        i += 1;
    }
    o
}

fn replace_all(v: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    if from.is_empty() {
        return v.to_vec();
    }
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(from) {
            o.extend_from_slice(to);
            i += from.len();
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

/// A markdup run as compared: the program's own path (the statistics' `COMMAND`) put in
/// words, temporary file names too, and a statistics file's line ends made LF. True when
/// a statistics file had CRLF line ends.
fn md_fix(o: &mut Out, files: &mut BTreeMap<String, Vec<u8>>, exe: &Path) -> bool {
    let me = exe.to_string_lossy().into_owned().into_bytes();
    o.2 = md_temp_names(&replace_all(&o.2, &me, b"SAMTOOLS"));
    let mut crlf = false;
    for (k, v) in files.iter_mut() {
        let data = !(k.ends_with(".bam")
            || k.ends_with(".sam")
            || k.ends_with(".gz")
            || k.ends_with(".csi")
            || k.ends_with(".bai"));
        if data {
            if v.windows(2).any(|w| w == b"\r\n") {
                crlf = true;
            }
            *v = md_temp_names(&replace_all(&crlf_to_lf(v), &me, b"SAMTOOLS"));
        }
    }
    crlf
}

/// What a successful markdup run of the reference reached (for the stage counts).
fn md_coverage(c: &mut Check, out: &[u8], err: &[u8], files: &BTreeMap<String, Vec<u8>>) {
    let mut all: Vec<Vec<u8>> = vec![inflate_bgzf(out), err.to_vec()];
    all.extend(files.values().map(|v| inflate_bgzf(v)));
    let has = |n: &[u8]| all.iter().any(|v| v.windows(n.len()).any(|w| w == n));
    for (n, st) in [
        (&b"\tdt:Z:SQ"[..], "md-optical-marked-sam"),
        (b"RXZ", "md-umi-moved-bam"),
        (b"dtZSQ\0", "md-optical-marked-bam"),
        (b"\tdt:Z:LB", "md-library-dup-sam"),
        (b"\tdo:Z:", "md-do-tag"),
        (b"\tdc:", "md-dc-tag"),
        (b"\tRX:Z:", "md-umi-moved"),
        (b"DUPLICATE NON PRIMARY: 0", "md-stats-text"),
        (b"\"DUPLICATE PAIR\": ", "md-stats-json"),
        (b"READ GROUP: ", "md-stats-groups"),
        (
            b"failed attempts to get coordinates",
            "md-coordinate-warnings",
        ),
        (b"failed attempts to get barcodes", "md-barcode-warnings"),
        (b"ESTIMATED_LIBRARY_SIZE: 0", "md-els-zero"),
    ] {
        if has(n) {
            c.hit(st);
        }
    }
    let mut dups = 0;
    let mut supp_dup = false;
    let mut count = |fl: u32| {
        if fl & 1024 != 0 {
            dups += 1;
            if fl & (2048 | 256) != 0 {
                supp_dup = true;
            }
        }
    };
    for v in &all {
        if v.starts_with(b"BAM\x01") && v.len() >= 12 {
            // the flags of every record
            let lt = u32::from_le_bytes([v[4], v[5], v[6], v[7]]) as usize;
            let mut i = 8 + lt;
            let nref = v
                .get(i..i + 4)
                .map_or(0, |b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize);
            i += 4;
            for _ in 0..nref {
                let Some(b) = v.get(i..i + 4) else { break };
                let l = u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize;
                i += 4 + l + 4;
            }
            while let Some(b) = v.get(i..i + 4) {
                let bs = u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize;
                let Some(fb) = v.get(i + 18..i + 20) else {
                    break;
                };
                count(u32::from(u16::from_le_bytes([fb[0], fb[1]])));
                i += 4 + bs;
            }
        } else if v.starts_with(b"@") {
            for l in String::from_utf8_lossy(v)
                .lines()
                .filter(|l| !l.starts_with('@'))
            {
                count(
                    l.split('\t')
                        .nth(1)
                        .and_then(|x| x.parse().ok())
                        .unwrap_or(0),
                );
            }
        }
    }
    if dups > 0 {
        c.hit("md-dup-marked");
    }
    if dups >= 3 {
        c.hit("md-three-dups");
    }
    if supp_dup {
        c.hit("md-secondary-or-supplementary-dup");
    }
    for l in String::from_utf8_lossy(err).lines().chain(
        files
            .values()
            .flat_map(|v| {
                String::from_utf8_lossy(v)
                    .lines()
                    .map(str::to_string)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
            .iter()
            .map(String::as_str),
    ) {
        if let Some(v) = l.strip_prefix("DUPLICATE PAIR OPTICAL: ")
            && v != "0"
        {
            c.hit("md-stats-pair-optical");
        }
        if let Some(v) = l.strip_prefix("ESTIMATED_LIBRARY_SIZE: ")
            && v != "0"
        {
            c.hit("md-els-nonzero");
        }
    }
}

/// regcomp's error text (between the quotes of `regex fail "..."`) put in words (D5: TRE
/// on the Windows reference, glibc in the port).
fn md_regex_wording(v: &[u8]) -> (Vec<u8>, bool) {
    let s = String::from_utf8_lossy(v).into_owned();
    let mut hit = false;
    let out: Vec<String> = s
        .split_inclusive('\n')
        .map(|l| {
            for key in ["regex fail \"", "barcode regex fail \""] {
                if let Some(a) = l.find(key) {
                    let b = a + key.len();
                    if let Some(e) = l[b..].rfind('"') {
                        hit = true;
                        return format!("{}REGERROR{}", &l[..b], &l[b + e..]);
                    }
                }
            }
            l.to_string()
        })
        .collect();
    (out.concat().into_bytes(), hit)
}

// ---------------------------------------------------------------- narrow excuses (review)

/// An exit status that is a Windows exception status (0xC0000005 and the like, or a
/// 0x8000000x warning status), not a value given to `exit()` (`exit(-1)` is 0xFFFFFFFF).
fn crashed(code: i32) -> bool {
    matches!((code as u32) >> 28, 0xC | 0x8)
}

/// The options that C reads with `atoi` (an `int` from glibc's 64-bit or the UCRT's 32-bit
/// `strtol`), per command.
fn atoi_options(cmd: &str) -> &'static [&'static str] {
    match cmd {
        "calmd" | "fillmd" => &["-n", "-C"],
        "markdup" => &["-l", "-d"],
        "ampliconclip" => &["--filter-len", "--fail-len", "--unmap-len", "--tolerance"],
        _ => &[],
    }
}

/// The arguments with every `atoi` option value beyond 32 bits replaced by the `int` glibc's
/// `atoi` makes of it (its 64-bit `strtol`, saturated, cut to 32 bits): run with these, the
/// Windows reference reads what Linux (the port) reads. `None` when there is no such value.
fn linux_atoi_args(args: &[&str]) -> Option<Vec<String>> {
    let opts = atoi_options(args.first()?);
    let mut out: Vec<String> = args.iter().map(|a| (*a).to_string()).collect();
    let mut changed = false;
    for i in 1..args.len() {
        if !opts.contains(&args[i - 1]) {
            continue;
        }
        let v = args[i];
        let digits = v.strip_prefix('-').unwrap_or(v);
        if digits.len() > 9 && digits.bytes().all(|b| b.is_ascii_digit()) {
            let n: i128 = v.parse().unwrap_or(if v.starts_with('-') {
                i128::MIN
            } else {
                i128::MAX
            });
            let l = n.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64;
            out[i] = (l as i32).to_string();
            changed = true;
        }
    }
    changed.then_some(out)
}

/// Lines naming the command line (`@PG CL:`, markdup's `COMMAND:`, ampliconstats'
/// `Command line:`) with the substituted values put back to what the case typed.
fn unsubstitute(v: &[u8], typed: &[&str], used: &[String]) -> Vec<u8> {
    // binary outputs (BGZF) as they are: their @PG lines are taken out when compared
    let Ok(s) = std::str::from_utf8(v) else {
        return v.to_vec();
    };
    // the arguments as a run of words: the run the reference was given, put back as typed
    let given = used.join(" ");
    let wanted = typed.join(" ");
    let mut o = String::with_capacity(s.len());
    for l in s.split_inclusive('\n') {
        if l.starts_with("@PG")
            || l.starts_with("COMMAND:")
            || l.contains("\"COMMAND\":")
            || l.contains("\tCommand line:")
        {
            let mut l2 = l.replacen(&given, &wanted, 1);
            if l2 == l {
                // the program prints the arguments in getopt's order: each substituted value
                // put back after its option
                for i in 1..typed.len().min(used.len()) {
                    if typed[i] != used[i].as_str() {
                        l2 = l2.replacen(
                            &format!(" {} {} ", typed[i - 1], used[i]),
                            &format!(" {} {} ", typed[i - 1], typed[i]),
                            1,
                        );
                    }
                }
            }
            o.push_str(&l2);
        } else {
            o.push_str(l);
        }
    }
    o.into_bytes()
}

/// A program output as SAM text when it is SAM or BAM (BAM decoded by the reference's
/// `view -h`), the added `@PG` lines taken out; any other bytes as they are.
fn sam_text(c: &Check, v: &[u8]) -> Vec<u8> {
    // the records only: no raw-bytes token (the D17 oracles edit the content)
    let (d, _) = norm_content(v);
    if d.starts_with(b"BAM\x01") {
        let t = tempfile::tempdir().expect("tmp");
        std::fs::write(t.path().join("x.bam"), v).expect("w");
        let r = run_in(
            &c.reference,
            t.path(),
            &["view", "-h", "--no-PG", "x.bam"],
            None,
        );
        return strip_pg_text(&crlf_to_lf(&r.1)).0;
    }
    crlf_to_lf(&d)
}

/// The records of the case's SAM/BAM inputs (the operands that are files, and standard
/// input), by QNAME (each record as its fields), and the `@SQ` lengths.
type Records = (BTreeMap<String, Vec<Vec<String>>>, BTreeMap<String, i64>);
fn input_records(c: &Check, dir: &Path, args: &[&str], stdin: Option<(&Path, bool)>) -> Records {
    let mut recs: BTreeMap<String, Vec<Vec<String>>> = BTreeMap::new();
    let mut ln = BTreeMap::new();
    let mut files: Vec<std::path::PathBuf> = args
        .iter()
        .filter(|a| a.ends_with(".sam") || a.ends_with(".bam"))
        .map(|a| dir.join(a))
        .filter(|p| p.is_file())
        .collect();
    if let Some((p, _)) = stdin {
        files.push(p.to_path_buf());
    }
    for p in files {
        let v = std::fs::read(&p).unwrap_or_default();
        let t = sam_text(c, &v);
        for l in String::from_utf8_lossy(&t).lines() {
            let w: Vec<String> = l.split('\t').map(str::to_string).collect();
            if l.starts_with("@SQ") {
                let sn = w.iter().find_map(|x| x.strip_prefix("SN:"));
                let n = w.iter().find_map(|x| x.strip_prefix("LN:"));
                if let (Some(sn), Some(n)) = (sn, n.and_then(|n| n.parse().ok())) {
                    ln.insert(sn.to_string(), n);
                }
            } else if !l.starts_with('@') && w.len() >= 11 {
                recs.entry(w[0].clone()).or_default().push(w);
            }
        }
    }
    (recs, ln)
}

/// The FASTA sequence lengths of the case's plain-text FASTA operands.
fn fasta_lens(dir: &Path, args: &[&str]) -> BTreeMap<String, i64> {
    let mut m = BTreeMap::new();
    for a in args
        .iter()
        .filter(|a| a.ends_with(".fa") || a.ends_with(".fasta"))
    {
        let t = std::fs::read(dir.join(a)).unwrap_or_default();
        let mut name: Option<String> = None;
        for l in String::from_utf8_lossy(&t).lines() {
            if let Some(n) = l.strip_prefix('>') {
                let n = n.split_whitespace().next().unwrap_or("").to_string();
                m.insert(n.clone(), 0);
                name = Some(n);
            } else if let Some(n) = &name {
                *m.get_mut(n).expect("n") += l.trim_end().len() as i64;
            }
        }
    }
    m
}

/// The read a refusal names: `Read 'NAME'`, `read NAME:` or `read NAME starts/reaches`.
fn named_read(msg: &str) -> Option<String> {
    for l in msg.lines().filter(|l| l.contains("refused")) {
        for (key, ends) in [
            ("Read '", &['\''][..]),
            ("read '", &['\''][..]),
            ("] Read ", &[':'][..]),
            ("error: read ", &[':', ' '][..]),
            ("chain of read ", &[' '][..]),
        ] {
            if let Some(a) = l.find(key) {
                let s = &l[a + key.len()..];
                return s.find(ends).map(|e| s[..e].to_string());
            }
        }
    }
    None
}

/// The reference length a CIGAR covers, and the query bases it consumes.
fn cigar_spans(cigar: &str) -> (i64, i64) {
    let (mut n, mut rl, mut q) = (0i64, 0i64, 0i64);
    for ch in cigar.chars() {
        if let Some(d) = ch.to_digit(10) {
            n = n * 10 + i64::from(d);
            continue;
        }
        if "MDN=X".contains(ch) {
            rl += n;
        }
        if "MIS=X".contains(ch) {
            q += n;
        }
        n = 0;
    }
    (rl, q)
}

/// For a D4 stage whose refusal names a read: whether that record carries the property the
/// refusal is about (`None`: the stage is about the file or the options, not one read).
fn read_has(
    stage: &str,
    w: &[String],
    ln: &BTreeMap<String, i64>,
    fa: &BTreeMap<String, i64>,
) -> Option<bool> {
    let flag: u32 = w[1].parse().unwrap_or(0);
    let pos: i64 = w[3].parse().unwrap_or(0);
    let pnext: i64 = w[7].parse().unwrap_or(0);
    let tlen: i64 = w[8].parse().unwrap_or(0);
    let (rl, q) = cigar_spans(&w[5]);
    let tag = |t: &str| w[11..].iter().position(|x| x.starts_with(t));
    let len_of = |r: &str, m: &BTreeMap<String, i64>| m.get(r).copied();
    let beyond = |r: &str, p: i64, m: &BTreeMap<String, i64>| {
        len_of(if r == "=" { &w[2] } else { r }, m).is_none_or(|l| p > l)
    };
    Some(match stage {
        "d4-fixmate-mods-outside" => tag("MM:").or(tag("Mm:")).is_some(),
        "d4-fixmate-assert" => flag & 4 == 0 && w[2] == "*",
        "d4-outside-record" => {
            let held = if w[9] == "*" { 0 } else { w[9].len() as i64 };
            w[5] != "*" && q > held
        }
        "d4-no-reference-base" => beyond(&w[2], pos, fa),
        "d4-bq-zq" => matches!((tag("ZQ:"), tag("BQ:")), (Some(z), Some(b)) if z < b),
        "d4-depad-no-reference-length" => w[5] != "*" && rl == 0,
        "d4-depad-outside" => {
            beyond(&w[2], pos - 1 + rl, ln)
                || (w[6] != "*" && pnext > 0 && beyond(&w[6], pnext, ln))
                || beyond(&w[2], pos, fa)
        }
        "d4-calmd-rg-drop" => tag("RG:").is_some_and(|i| !w[11 + i].starts_with("RG:Z:")),
        "d4-ampliconclip-no-seq" => w[9] == "*",
        "d4-ampliconclip-before-cigar" => w[9] == "*" || !w[5].contains('M'),
        "d17-ampliconclip-lost-operations" => w[5].contains('D') || w[5].contains('N'),
        "d4-ampliconstats-outside" => {
            flag & 4 != 0
                || pos <= 0
                || beyond(&w[2], pos - 1 + rl, ln)
                || (flag & 1 != 0 && (beyond(&w[2], pos - 1 + tlen.abs(), ln) || pnext <= 0))
        }
        _ => return None,
    })
}

/// Stages whose samtools 1.25 defect is a crash every time: the refusal is accepted only
/// when the reference crashed.
fn crash_required(stage: &str) -> bool {
    matches!(
        stage,
        "d4-ampliconclip-null-file" | "d4-ampliconstats-allocation" | "d4-fixmate-assert"
    )
}

/// What a ledger difference may change, per kind (ledger D5: glibc / UCRT ties; D5 (e):
/// a value beyond 32 bits read into Windows' 32-bit `long`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Excuse {
    /// ampliconclip, BED lines with equal ends: which primer clips a read (its POS, CIGAR,
    /// SEQ, QUAL, tags, the unmapped and QC-fail bits it gets) and the primer counts; the
    /// statistics' numbers except TOTAL READS
    Ties,
    /// fixmate, an MM delta beyond 32 bits (strtol into a 32-bit `long`): MM/ML/MN
    /// (Mm/Ml/Mn) of the records
    LongFixmate,
    /// rmdup, a TLEN beyond 32 bits: which records at that read's or its mate's position
    /// are kept
    LongRmdup,
    /// markdup, an optical coordinate beyond 32 bits in a read name (strtol): the duplicate
    /// bit, dt/do/dc, the statistics' numbers and the library-size warning
    LongMarkdup,
    /// ampliconclip, a BED coordinate beyond 32 bits (sscanf into a 32-bit `long`): as
    /// `Ties`, and the primer counts' numbers
    LongAmplicon,
}

/// The excuse for a value beyond 32 bits in the data (options are compared exactly through
/// `linux_atoi_args`), per command.
fn excuse_kind(args: &[&str], ties: bool) -> Option<Excuse> {
    if ties {
        return (args.first() == Some(&"ampliconclip")).then_some(Excuse::Ties);
    }
    Some(match args.first().copied()? {
        "fixmate" => Excuse::LongFixmate,
        "rmdup" => Excuse::LongRmdup,
        "markdup" => Excuse::LongMarkdup,
        "ampliconclip" => Excuse::LongAmplicon,
        _ => return None,
    })
}

/// A text output with what `k` may change blanked: SAM record fields, primer-count lines
/// (sorted, count blanked), statistics numbers.
fn mask(k: Excuse, name: &str, t: &[u8]) -> Vec<String> {
    let s = String::from_utf8_lossy(t).into_owned();
    let digits = |l: &str| -> String {
        l.chars()
            .map(|ch| if ch.is_ascii_digit() { '#' } else { ch })
            .collect()
    };
    if name.ends_with(".tsv") {
        let mut v: Vec<String> = s
            .lines()
            .map(|l| {
                let mut w: Vec<&str> = l.split('\t').collect();
                if w.len() >= 7 {
                    w[6] = "#";
                    if k == Excuse::LongAmplicon {
                        w[1] = "#";
                        w[2] = "#";
                    }
                }
                w.join("\t")
            })
            .collect();
        v.sort();
        return v;
    }
    if name.ends_with(".txt") || name == "stderr" {
        return s
            .lines()
            .filter(|l| {
                !(k == Excuse::LongMarkdup && l.contains("unable to calculate estimated library"))
            })
            .map(|l| {
                // ampliconclip: only the numbers of its statistics lines, TOTAL READS kept
                const AC_STATS: &[&str] = &[
                    "TOTAL CLIPPED:",
                    "FORWARD CLIPPED:",
                    "REVERSE CLIPPED:",
                    "BOTH CLIPPED:",
                    "NOT CLIPPED:",
                    "EXCLUDED:",
                    "FILTERED:",
                    "FAILED:",
                    "WRITTEN:",
                ];
                if matches!(k, Excuse::Ties | Excuse::LongAmplicon) {
                    // the label alone: a number of another width (NOT CLIPPED 9 against 10,
                    // seed 20271614) is the same excuse
                    if let Some(p) = AC_STATS.iter().find(|p| l.starts_with(**p)) {
                        (*p).to_string()
                    } else {
                        l.to_string()
                    }
                } else {
                    digits(l)
                }
            })
            .collect();
    }
    s.lines()
        .map(|l| {
            if l.starts_with('@') {
                return l.to_string();
            }
            let mut w: Vec<String> = l.split('\t').map(str::to_string).collect();
            if w.len() < 11 {
                return l.to_string();
            }
            let flag: u32 = w[1].parse().unwrap_or(0);
            let drop_tags = |w: &mut Vec<String>, names: &[&str]| {
                let mut keep: Vec<String> = w[..11].to_vec();
                keep.extend(
                    w[11..]
                        .iter()
                        .filter(|t| !names.iter().any(|n| t.starts_with(n)))
                        .cloned(),
                );
                *w = keep;
            };
            match k {
                Excuse::Ties | Excuse::LongAmplicon => {
                    w[1] = (flag & !(0x4 | 0x200)).to_string();
                    for i in [3, 4, 5, 9, 10] {
                        w[i] = "_".into();
                    }
                    w.truncate(11);
                }
                Excuse::LongFixmate => {
                    drop_tags(&mut w, &["MM:", "ML:", "MN:", "Mm:", "Ml:", "Mn:"]);
                }
                Excuse::LongMarkdup => {
                    w[1] = (flag & !0x400).to_string();
                    drop_tags(&mut w, &["dt:", "do:", "dc:"]);
                }
                Excuse::LongRmdup => {}
            }
            w.join("\t")
        })
        .collect()
}

/// Whether the difference between the reference's result `r`/`rf` and ours `o`/`of` is one
/// the excuse `k` stands for: the same exit status, no panic, the same output names, and
/// every output equal once what `k` may change is blanked (`Err`: what else differs).
#[allow(clippy::too_many_arguments)]
fn explained(
    c: &Check,
    k: Excuse,
    args: &[&str],
    input: &Records,
    r: &Out,
    rf: &BTreeMap<String, Vec<u8>>,
    o: &Out,
    of: &BTreeMap<String, Vec<u8>>,
) -> Result<(), String> {
    if o.0 == 101 || String::from_utf8_lossy(&o.2).contains("panicked") {
        return Err("the port panicked".into());
    }
    if r.0 != o.0 {
        return Err(format!("exit ref {} ours {}", r.0, o.0));
    }
    if !rf.keys().eq(of.keys()) {
        return Err("other output files".into());
    }
    // stderr: equal, but for the excuses of 32-bit values the errno reasons and numbers
    let (re, oe) = (crlf_to_lf(&r.2), o.2.clone());
    if k == Excuse::Ties && cmp_err(&re, &oe, args).is_ok() {
        // the same stderr
    } else if k == Excuse::Ties {
        // the statistics on stderr: only their numbers may differ
        if mask(k, "stderr", &re) != mask(k, "stderr", &oe) {
            cmp_err(&re, &oe, args)?;
        }
    } else {
        let (a, b) = (
            mask(k, "stderr", &strip_reason(&re)),
            mask(k, "stderr", &strip_reason(&oe)),
        );
        if a != b {
            let i = a
                .iter()
                .zip(&b)
                .position(|(x, y)| x != y)
                .unwrap_or(a.len().min(b.len()));
            return Err(format!(
                "stderr differs beyond errno reasons and numbers at line {}: ref {:?} ours {:?}",
                i + 1,
                a.get(i),
                b.get(i)
            ));
        }
    }
    // the positions where rmdup may keep other records
    let mut rmdup_pos = std::collections::BTreeSet::new();
    for w in input.0.values().flatten() {
        if w[8].parse::<i64>().is_ok_and(|t| t.abs() >= 1 << 31) {
            rmdup_pos.insert((w[2].clone(), w[3].clone()));
            let rn = if w[6] == "=" {
                w[2].clone()
            } else {
                w[6].clone()
            };
            rmdup_pos.insert((rn, w[7].clone()));
        }
    }
    let mut outs = vec![("stdout".to_string(), r.1.clone(), o.1.clone())];
    for (n, v) in rf {
        if n.ends_with(".bai") || n.ends_with(".csi") {
            continue;
        }
        outs.push((n.clone(), v.clone(), of[n].clone()));
    }
    for (n, a, b) in outs {
        let (ta, tb) = (sam_text(c, &a), sam_text(c, &b));
        let (mut ma, mut mb) = (mask(k, &n, &ta), mask(k, &n, &tb));
        if k == Excuse::LongRmdup {
            let movable = |l: &String| {
                let w: Vec<&str> = l.split('\t').collect();
                w.len() >= 11 && rmdup_pos.contains(&(w[2].to_string(), w[3].to_string()))
            };
            ma.retain(|l| !movable(l));
            mb.retain(|l| !movable(l));
        }
        if k == Excuse::Ties && args.contains(&"--clipped") {
            // ampliconclip --clipped writes only the reads it clipped, and a tie decides
            // whether a read is clipped: the records written by both are
            // compared (the model build sorts the ties as the reference and compares all)
            let key = |l: &String| {
                let w: Vec<&str> = l.split('\t').collect();
                (
                    w.first().copied().unwrap_or("").to_string(),
                    w.get(1).copied().unwrap_or("").to_string(),
                )
            };
            let (ka, kb): (std::collections::BTreeSet<_>, std::collections::BTreeSet<_>) = (
                ma.iter().filter(|l| !l.starts_with('@')).map(key).collect(),
                mb.iter().filter(|l| !l.starts_with('@')).map(key).collect(),
            );
            ma.retain(|l| l.starts_with('@') || kb.contains(&key(l)));
            mb.retain(|l| l.starts_with('@') || ka.contains(&key(l)));
        }
        if ma != mb {
            let i = ma
                .iter()
                .zip(&mb)
                .position(|(x, y)| x != y)
                .unwrap_or(ma.len().min(mb.len()));
            return Err(format!(
                "{n} differs beyond the excuse at line {}: ref {:?} ours {:?}",
                i + 1,
                ma.get(i),
                mb.get(i)
            ));
        }
    }
    Ok(())
}

/// stderr with the reason after the last ": " of each line taken out when it is an errno
/// text.
fn strip_reason(v: &[u8]) -> Vec<u8> {
    const REASONS: &[&str] = &[
        "Result too large",
        "Numerical result out of range",
        "No such file or directory",
        "Invalid argument",
        "Inappropriate ioctl for device",
        "Illegal seek",
    ];
    let s = String::from_utf8_lossy(v);
    let mut o = String::new();
    for l in s.lines() {
        let l2 = REASONS
            .iter()
            .find_map(|r| l.strip_suffix(&format!(": {r}")))
            .unwrap_or(l);
        o.push_str(l2);
        o.push('\n');
    }
    o.into_bytes()
}

/// Fix B: whether a command line asks for FASTQ / FASTA output (an `-O` / `--output-fmt`
/// value of that kind, or an output named `.fq` / `.fa`).
fn names_fastx(args: &[&str]) -> bool {
    let kind = |v: &str| {
        let l = v.to_ascii_lowercase();
        l.starts_with("fq") || l.starts_with("fa")
    };
    args.iter().enumerate().any(|(i, a)| {
        ((*a == "-O" || *a == "--output-fmt") && args.get(i + 1).is_some_and(|v| kind(v)))
            || a.strip_prefix("--output-fmt=").is_some_and(kind)
            || (*a == "-o"
                && args
                    .get(i + 1)
                    .is_some_and(|v| v.ends_with(".fq") || v.ends_with(".fa")))
    })
}

/// Whether ampliconstats' `kh_exist(bed_hash, kh_end)` reads past its table on this input:
/// a BED of 7 references or more (16 buckets: khash's table grows to 4, 8 and 16 at 3 and
/// 6 entries) and a header reference that is not in it.
fn as_hash_read_past(c: &Check, dir: &Path, args: &[&str], stdin: Option<(&Path, bool)>) -> bool {
    let Some(bed) = args.iter().find(|a| a.ends_with(".bed")) else {
        return false;
    };
    let Ok(bt) = std::fs::read(dir.join(bed)) else {
        return false;
    };
    let in_bed: std::collections::BTreeSet<String> = String::from_utf8_lossy(&bt)
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("track") && !l.starts_with("browser"))
        .filter_map(|l| l.split_whitespace().next().map(str::to_string))
        .collect();
    if in_bed.len() < 7 {
        return false;
    }
    let mut files: Vec<PathBuf> = args
        .iter()
        .filter(|a| a.ends_with(".sam") || a.ends_with(".bam"))
        .map(|a| dir.join(a))
        .collect();
    if let Some((p, _)) = stdin {
        files.push(p.to_path_buf());
    }
    files.iter().any(|p| {
        std::fs::read(p).is_ok_and(|v| {
            String::from_utf8_lossy(&sam_text(c, &v))
                .lines()
                .filter_map(|l| l.strip_prefix("@SQ\t"))
                .filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")))
                .any(|sn| !in_bed.contains(sn))
        })
    })
}

/// ampliconstats' inputs rewritten into `to` with the header references that are not in
/// the BED file taken out, and the reference run there on the same arguments. `None` when
/// no such reference exists or a record lies on one (then the rewrite would change data).
fn as_without_missing_refs(
    c: &Check,
    dir: &Path,
    to: &Path,
    args: &[&str],
    stdin: Option<(&Path, bool)>,
) -> Option<Out> {
    let bed = args.iter().find(|a| a.ends_with(".bed"))?;
    let bt = std::fs::read(dir.join(bed)).ok()?;
    let in_bed: std::collections::BTreeSet<String> = String::from_utf8_lossy(&bt)
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with("track") && !l.starts_with("browser"))
        .filter_map(|l| l.split_whitespace().next().map(str::to_string))
        .collect();
    for e in std::fs::read_dir(dir).ok()?.flatten() {
        if e.path().is_file() {
            std::fs::copy(e.path(), to.join(e.file_name())).ok()?;
        } else if e.path().is_dir() {
            std::fs::create_dir_all(to.join(e.file_name())).ok()?;
        }
    }
    // the files' headers must be the same: taking references out of headers that differ
    // could change ampliconstats' check that they are consistent
    let mut sqs: Vec<Vec<String>> = Vec::new();
    for a in args
        .iter()
        .filter(|a| a.ends_with(".sam") || a.ends_with(".bam"))
    {
        if let Ok(v) = std::fs::read(dir.join(a)) {
            let t = sam_text(c, &v);
            sqs.push(
                String::from_utf8_lossy(&t)
                    .lines()
                    .filter(|l| l.starts_with("@SQ"))
                    .map(str::to_string)
                    .collect(),
            );
        }
    }
    if sqs.windows(2).any(|w| w[0] != w[1]) {
        return None;
    }
    let mut dropped = false;
    let mut first_dropped = false;
    let rewrite = |v: &[u8], dropped: &mut bool, first: &mut bool| -> Option<Vec<u8>> {
        let t = sam_text(c, v);
        let s = String::from_utf8_lossy(&t).into_owned();
        if !s.starts_with('@') {
            return Some(v.to_vec());
        }
        let mut gone = std::collections::BTreeSet::new();
        let mut out = String::new();
        let mut nsq = 0;
        for l in s.lines() {
            if let Some(sn) = l
                .strip_prefix("@SQ\t")
                .and_then(|x| x.split('\t').find_map(|f| f.strip_prefix("SN:")))
            {
                nsq += 1;
                if !in_bed.contains(sn) {
                    gone.insert(sn.to_string());
                    *dropped = true;
                    *first |= nsq == 1;
                    continue;
                }
            }
            if !l.starts_with('@') {
                let w: Vec<&str> = l.split('\t').collect();
                if w.len() > 6 && (gone.contains(w[2]) || gone.contains(w[6])) {
                    return None;
                }
            }
            out.push_str(l);
            out.push('\n');
        }
        Some(out.into_bytes())
    };
    for a in args
        .iter()
        .filter(|a| a.ends_with(".sam") || a.ends_with(".bam"))
    {
        let p = dir.join(a);
        if p.is_file() {
            let v = rewrite(&std::fs::read(&p).ok()?, &mut dropped, &mut first_dropped)?;
            std::fs::write(to.join(a), v).ok()?;
        }
    }
    let new_stdin = match stdin {
        Some((p, pipe)) => {
            let v = rewrite(&std::fs::read(p).ok()?, &mut dropped, &mut first_dropped)?;
            let q = to.join("stdin.as-rewritten");
            std::fs::write(&q, v).ok()?;
            Some((q, pipe))
        }
        None => None,
    };
    if !dropped {
        return None;
    }
    let mut r = run_in_stdin(
        &c.reference,
        to,
        args,
        new_stdin.as_ref().map(|(p, b)| (p.as_path(), *b)),
    );
    // C prints the BED's title block with header reference 0 (`do_title = i == 0`): with
    // that reference not in the BED there is none, which the rewritten header cannot show
    if first_dropped {
        r.1 = drop_title(&r.1);
        if let Some(i) = args.iter().position(|a| *a == "-o")
            && let Some(name) = args.get(i + 1)
            && let Ok(v) = std::fs::read(to.join(name))
        {
            std::fs::write(to.join(name), drop_title(&v)).ok()?;
        }
    }
    Some(r)
}

/// ampliconstats' report without its first "Amplicon locations from BED file" block.
fn drop_title(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut state = 0; // 0 before the block, 1 inside, 2 after
    for l in v.split_inclusive(|&b| b == b'\n') {
        if state == 0 && l.starts_with(b"# Amplicon locations from BED file.") {
            state = 1;
            continue;
        }
        if state == 1 {
            if l.starts_with(b"# AMPLICON") {
                state = 2;
            }
            continue;
        }
        o.extend_from_slice(l);
    }
    o
}

// ---------------------------------------------------------------- the MM trimming oracle

/// One MM entry as the SAM tags specification writes it (the harness's own reading).
#[derive(Clone, Debug)]
struct HMm {
    base: char,
    strand: char,
    codes: Vec<String>,
    mode: String,
    deltas: Vec<String>,
}

impl HMm {
    fn head(&self) -> String {
        format!(
            "{}{}{}{}",
            self.base,
            self.strand,
            self.codes.concat(),
            self.mode
        )
    }
    fn text(&self) -> String {
        let mut s = self.head();
        for d in &self.deltas {
            s.push(',');
            s.push_str(d);
        }
        s.push(';');
        s
    }
}

/// MM text into entries; `None` when it is not what the specification allows. (An `N`
/// entry counts every base, as htslib and the port count it; samtools 1.25 counts the N
/// bases of the primary's SEQ, see `NMode`.)
fn h_parse_mm(s: &str) -> Option<Vec<HMm>> {
    let mut out = Vec::new();
    let mut ncodes = 0usize;
    for part in s.split_inclusive(';') {
        let body = part.strip_suffix(';')?;
        let mut it = body.split(',');
        let head = it.next()?;
        let ch: Vec<char> = head.chars().collect();
        if ch.len() < 3 || !"ACGTUN".contains(ch[0]) || !"+-".contains(ch[1]) {
            return None;
        }
        let mut rest: String = ch[2..].iter().collect();
        let mode = if rest.ends_with('.') || rest.ends_with('?') {
            rest.pop().map(String::from).unwrap_or_default()
        } else {
            String::new()
        };
        // (htslib: a ChEBI code and each skip in 31 bits, sam_mods.c 299 and 341/540)
        let codes: Vec<String> = if rest.chars().all(|c| c.is_ascii_digit()) && !rest.is_empty() {
            h_uint31(&rest)?;
            vec![rest]
        } else if !rest.is_empty() && rest.chars().all(|c| c.is_ascii_lowercase()) {
            rest.chars().map(String::from).collect()
        } else {
            return None;
        };
        let deltas: Vec<String> = it.map(str::to_string).collect();
        if deltas.iter().any(|d| h_uint31(d).is_none()) {
            return None;
        }
        // fewer than 256 codes over the whole tag (sam_mods.c 400)
        ncodes += codes.len();
        if ncodes >= 256 {
            return None;
        }
        out.push(HMm {
            base: ch[0],
            strand: ch[1],
            codes,
            mode,
            deltas,
        });
    }
    Some(out)
}

/// Digits as htslib's `hts_str2uint(.., 31, ..)` takes them (at least one, at most
/// 2^31-1), or `None`.
fn h_uint31(d: &str) -> Option<u64> {
    if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let mut v: u64 = 0;
    for b in d.bytes() {
        v = v * 10 + u64::from(b - b'0');
        if v > 0x7fff_ffff {
            return None;
        }
    }
    Some(v)
}

/// htslib's 4-bit code of a SEQ letter (C counts bases by it).
fn nt16_of(c: char) -> usize {
    match c.to_ascii_uppercase() {
        '=' => 0,
        'A' => 1,
        'C' => 2,
        'M' => 3,
        'G' => 4,
        'R' => 5,
        'S' => 6,
        'V' => 7,
        'T' | 'U' => 8,
        'W' => 9,
        'Y' => 10,
        'H' => 11,
        'K' => 12,
        'D' => 13,
        'B' => 14,
        _ => 15,
    }
}

/// How one original entry is found again in the oracle's output.
#[derive(Clone, Debug)]
enum Back {
    /// taken out (no positions, or none left inside the kept bases): its head comes back
    Gone(String),
    /// one entry of the oracle input
    One(usize),
    /// split into this many one-code entries from this index; the original head comes back
    Split(usize, usize, String),
    /// an N entry that samtools 1.25 counts wrong: trimmed in the N run (the next item of
    /// that run's plan)
    FromN,
}

/// What the oracle does with the N entries of a record.
#[derive(Clone, Copy, PartialEq, Eq)]
enum NMode {
    /// the main run: an N entry that samtools 1.25 counts wrong (it counts the N bases of
    /// the primary, htslib every base) goes to the N run
    Main,
    /// the N run: the primary's SEQ is all N there, so C's N count is every base, and the
    /// record carries its N entries only
    OnlyN,
}

/// A supplementary or secondary record rewritten for the oracle: its line, and the plan.
#[derive(Clone)]
struct Rewritten {
    line: String,
    back: Vec<Back>,
    /// every entry taken out: samtools 1.25 mishandles an empty MM too (its tag walk), so
    /// the oracle input carries a placeholder entry instead (one position of a base inside
    /// the kept bases, one ML value), which C trims right; the heads (and an ML without
    /// values) take its place in the result, subject to the validation probe
    all_gone: bool,
    /// the MM is left to C's own trimming (an MM the specification does not allow, or one
    /// with a position past the bases of its kind: the port trims it as C does, its tag
    /// walk included): the record is left as it is, and its tags are the rest run's
    keep_mm: bool,
    /// the N run's record and plan, when an N entry goes there
    n: Option<Box<Rewritten>>,
    /// the primary is on the reverse strand and samtools 1.25's counts over its stored
    /// SEQ differ from the counts in the read's original orientation: the main run needs
    /// the primary's SEQ turned (`h_flip`; no plan is made on this view)
    wants_flip: bool,
}

/// The base codes of a SEQ in the read's original orientation (reverse-complemented on
/// the reverse strand, htslib's `seqi_rc`), or as stored.
fn h_codes(seq: &str, rev: bool) -> Vec<usize> {
    const COMP: [usize; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];
    if seq == "*" {
        return Vec::new();
    }
    let v: Vec<usize> = seq.chars().map(nt16_of).collect();
    if rev {
        v.iter().rev().map(|&b| COMP[b]).collect()
    } else {
        v
    }
}

/// The counts of each base code in [0, e5), [0, l - e3) and all of `codes`.
fn h_counts(codes: &[usize], e5: usize, e3: usize) -> [[u64; 16]; 3] {
    let mut c = [[0u64; 16]; 3];
    for (i, &b) in codes.iter().enumerate() {
        if i < e5 {
            c[0][b] += 1;
        }
        if i < codes.len() - e3 {
            c[1][b] += 1;
        }
        c[2][b] += 1;
    }
    c
}

/// The primary turned for C's counting: its SEQ in the read's original orientation (the
/// stored SEQ reverse-complemented), so that C, which counts the stored SEQ from its start,
/// counts as htslib does. Only the SEQ changes: C's trimming reads nothing else of the
/// primary but its length, and turning the strand, CIGAR or QUAL as well would change how
/// fixmate treats the pair.
fn h_flip(w: &[String]) -> Vec<String> {
    const LET: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut v = w.to_vec();
    if w[9] != "*" {
        v[9] = h_codes(&w[9], true)
            .iter()
            .map(|&b| char::from(LET[b]))
            .collect();
    }
    v
}

/// Whether a tag is one of the base-modification tags (fixmate -M renames the draft names
/// `Mm`/`Ml`/`Mn` and deletes them together).
fn is_mod_tag(t: &str) -> bool {
    ["MM:", "Mm:", "ML:", "Ml:", "MN:", "Mn:"]
        .iter()
        .any(|p| t.starts_with(p))
}

/// A record's columns without its MN tags (`MN`, and the draft `Mn` that fixmate -M renames).
fn drop_mn(v: &mut Vec<String>) {
    let mut i = 0;
    v.retain(|t| {
        i += 1;
        i <= 11 || !(t.starts_with("MN:") || t.starts_with("Mn:"))
    });
}

/// The record without its base-modification tags (fixmate -M then leaves it untrimmed).
fn strip_mod_tags(w: &[String]) -> String {
    let mut v: Vec<&str> = w[..11].iter().map(String::as_str).collect();
    v.extend(
        w[11..]
            .iter()
            .map(String::as_str)
            .filter(|t| !is_mod_tag(t)),
    );
    v.join("\t")
}

/// The equivalent record that samtools 1.25 trims right, when this one carries a shape it
/// trims wrong and is trimmed (`None` otherwise). `view` is the primary as the oracle run
/// gives it to C (the last primary of the template with the same READ2 bit, maybe with its
/// SEQ turned), `real` the primary of the input; `force` makes a plan even when C
/// trims the record right (its primary is turned in the main run).
fn mm_rewrite(
    w: &[String],
    view: &[String],
    real: &[String],
    appends: bool,
    mode: NMode,
    force: bool,
) -> Option<Rewritten> {
    let flag: u32 = w[1].parse().ok()?;
    if flag & 0x900 == 0 {
        return None;
    }
    let tags = &w[11..];
    // the tags by name, of any type (C's find_tags finds them so)
    let mm_i = tags
        .iter()
        .position(|t| t.starts_with("MM:") || t.starts_with("Mm:"))?;
    let ml_i = tags
        .iter()
        .position(|t| t.starts_with("ML:") || t.starts_with("Ml:"));
    let named = |a: &str, b: &str| {
        tags.iter()
            .filter(|t| t.starts_with(a) || t.starts_with(b))
            .count()
    };
    //
    let is_mn = |t: &String| t.starts_with("MN:") || t.starts_with("Mn:");
    let mn_i = tags.iter().rposition(is_mn);
    let mn_first = tags.iter().position(is_mn);
    // C's walk after an MN that is not the last tag when trim_MM runs writes the record
    // damaged (the port skips it for a valid MM/ML, ledger D17): the oracle input goes
    // without that MN, which C then trims as if it were absent. fixmate appends MQ and MC
    // to a paired supplementary before it trims (`appends`), so such an MN is not the last
    // tag then either
    let mn_moves = mn_first.is_some_and(|i| i + 1 < tags.len() || appends);
    // hard clips, swapped on the reverse strand (C's hard_clips)
    let cig = &w[5];
    let num = |s: &str| s.parse::<usize>().ok();
    let lead = cig
        .find('H')
        .filter(|&i| cig[..i].bytes().all(|b| b.is_ascii_digit()));
    let l = lead.and_then(|i| num(&cig[..i])).unwrap_or(0);
    let trail = if cig.ends_with('H') && cig.len() > lead.map_or(0, |i| i + 1) {
        let body = &cig[..cig.len() - 1];
        let st = body
            .rfind(|c: char| !c.is_ascii_digit())
            .map_or(0, |i| i + 1);
        num(&body[st..]).unwrap_or(0)
    } else {
        0
    };
    let (e5, e3) = if flag & 16 != 0 {
        (trail, l)
    } else {
        (l, trail)
    };
    let rflag: u32 = real[1].parse().unwrap_or(0);
    let spec = h_codes(&real[9], rflag & 16 != 0);
    let clen = if w[9] == "*" { 0 } else { w[9].len() };
    if e5 + e3 == 0 || spec.len() != clen + e5 + e3 {
        return None;
    }
    // MN: an integer must be the primary's length; an MN of another type counts as -1 in
    // C (`bam_aux2i` gives EINVAL), as an absent one: trimmed
    if let Some(i) = mn_i
        && tags[i][2..].starts_with(":i:")
    {
        let v: i64 = tags[i].rsplit(':').next()?.parse().ok()?;
        if v != spec.len() as i64 {
            return None;
        }
    }
    // from here fixmate trims the record
    // (every MN goes: a second one would be the next to have tags after it)
    let without_mn = |mut nw: Vec<String>| -> String {
        if mn_moves {
            drop_mn(&mut nw);
        }
        nw.join("\t")
    };
    // C's own trimming, in the port too (its tag walk included): left as it is, planned only
    // so that its tags come from the rest run when its primary is turned in the main run
    let keep = || -> Option<Rewritten> {
        force.then(|| Rewritten {
            line: w.join("\t"),
            back: Vec::new(),
            all_gone: false,
            keep_mm: true,
            n: None,
            wants_flip: false,
        })
    };
    // valid as the port defines it: each of MM/Mm, ML/Ml and MN/Mn at most
    // once, MM of type Z, an ML that is absent or B:C (an ML of another type is not absent:
    // htslib rejects it), MM as the specification writes it and htslib accepts it
    if named("MM:", "Mm:") > 1
        || named("ML:", "Ml:") > 1
        || named("MN:", "Mn:") > 1
        || !tags[mm_i][2..].starts_with(":Z:")
        || ml_i.is_some_and(|i| !tags[i][2..].starts_with(":B:C"))
    {
        return keep();
    }
    let Some(entries) = h_parse_mm(&tags[mm_i][5..]) else {
        return keep();
    };
    let ml: Option<Vec<String>> = match ml_i {
        Some(i) => {
            let t = &tags[i][5..];
            let mut p = t.split(',');
            if p.next()? != "C" {
                return keep();
            }
            Some(p.map(str::to_string).collect())
        }
        None => None,
    };
    let need: usize = entries.iter().map(|e| e.deltas.len() * e.codes.len()).sum();
    if ml.as_ref().is_some_and(|v| v.len() != need) {
        return keep();
    }
    // the counts as the specification means them (the read's original orientation, every
    // base for N), and as C counts them on the view (its stored SEQ, N bases for N)
    let [mut c5, mut c3, mut all] = h_counts(&spec, e5, e3);
    let n_len = spec.len();
    c5[15] = e5 as u64;
    c3[15] = (n_len - e3) as u64;
    all[15] = n_len as u64;
    let [v5, v3, _] = h_counts(&h_codes(&view[9], false), e5, e3);
    // positions, and the shapes samtools 1.25 trims wrong
    let mut positions = Vec::new();
    for e in &entries {
        let f = nt16_of(e.base);
        let mut pos = Vec::new();
        let mut p: u64 = 0;
        for (k, d) in e.deltas.iter().enumerate() {
            let v: u64 = d.parse().ok()?;
            p = if k == 0 { v } else { p + v + 1 };
            if p >= all[f] {
                return keep(); // inconsistent: C's trimming in the port too
            }
            pos.push(p);
        }
        positions.push(pos);
    }
    if mode == NMode::Main
        && entries.iter().any(|e| {
            let f = nt16_of(e.base);
            f != 15 && (v5[f], v3[f]) != (c5[f], c3[f])
        })
    {
        return Some(Rewritten {
            line: String::new(),
            back: Vec::new(),
            all_gone: false,
            keep_mm: false,
            n: None,
            wants_flip: true,
        });
    }
    let mut broken = false;
    let mut out_e: Vec<HMm> = Vec::new();
    let mut out_ml: Vec<String> = Vec::new();
    let mut back = Vec::new();
    let mut n_e: Vec<HMm> = Vec::new();
    let mut n_ml: Vec<String> = Vec::new();
    let mut off = 0usize;
    for (e, pos) in entries.iter().zip(&positions) {
        let f = nt16_of(e.base);
        let (lo, hi) = (c5[f], c3[f]);
        let nc = e.codes.len();
        if f == 15 && mode == NMode::Main && (v5[15], v3[15]) != (lo, hi) {
            // to the N run, whole
            back.push(Back::FromN);
            n_e.push(e.clone());
            if let Some(v) = &ml {
                n_ml.extend(v[off..off + e.deltas.len() * nc].iter().cloned());
            }
            off += e.deltas.len() * nc;
            broken = true;
            continue;
        }
        if e.deltas.is_empty() {
            broken = true;
        }
        if nc > 1 && ml.is_some() {
            broken = true;
        }
        if lo > 0 && hi > lo && pos.iter().find(|&&q| q >= lo).is_some_and(|&q| q >= hi) {
            broken = true;
        }
        // the positions in the 3' clip go (they are the last ones): an entry left without
        // positions comes back by its head
        let kept = pos.iter().take_while(|&&q| q < hi).count();
        if kept == 0 || pos.iter().filter(|&&q| q >= lo && q < hi).count() == 0 {
            back.push(Back::Gone(e.head()));
            off += e.deltas.len() * nc;
            continue;
        }
        let deltas: Vec<String> = e.deltas[..kept].to_vec();
        let vals = |j: usize| -> Vec<String> {
            ml.as_ref().map_or_else(Vec::new, |v| {
                (0..kept).map(|k| v[off + k * nc + j].clone()).collect()
            })
        };
        if nc > 1 && ml.is_some() {
            back.push(Back::Split(out_e.len(), nc, e.head()));
            for j in 0..nc {
                out_e.push(HMm {
                    base: e.base,
                    strand: e.strand,
                    codes: vec![e.codes[j].clone()],
                    mode: e.mode.clone(),
                    deltas: deltas.clone(),
                });
                out_ml.extend(vals(j));
            }
        } else {
            back.push(Back::One(out_e.len()));
            out_e.push(HMm {
                deltas: deltas.clone(),
                ..e.clone()
            });
            if let Some(v) = &ml {
                out_ml.extend(v[off..off + kept * nc].iter().cloned());
            }
        }
        off += e.deltas.len() * nc;
    }
    if !broken && !mn_moves && !force {
        return None;
    }
    let name = &tags[mm_i][..2];
    let mut nw: Vec<String> = w.to_vec();
    let all_gone = out_e.is_empty();
    if all_gone {
        // the placeholder `N+m,0;`: C counts N entries by the N bases of SEQ, so it trims it
        // without its head bug (the head ends at the ','), and `N+m;` (or a kept N) passes
        // htslib's validation on either strand (measured on the reference), so the tags stay
        // where C's walk put them
        nw[11 + mm_i] = format!("{name}:Z:N+m,0;");
        if let Some(j) = ml_i {
            nw[11 + j] = format!("{}:B:C,0", &tags[j][..2]);
        }
    } else {
        nw[11 + mm_i] = format!(
            "{name}:Z:{}",
            out_e.iter().map(HMm::text).collect::<String>()
        );
        if let Some(i) = ml_i {
            let mlname = &tags[i][..2];
            nw[11 + i] = if out_ml.is_empty() {
                format!("{mlname}:B:C")
            } else {
                format!("{mlname}:B:C,{}", out_ml.join(","))
            };
        }
    }
    // the N run: the same record with its N entries only, against a primary of all N
    let n = if n_e.is_empty() {
        None
    } else {
        let mut wn: Vec<String> = w.to_vec();
        wn[11 + mm_i] = format!("{name}:Z:{}", n_e.iter().map(HMm::text).collect::<String>());
        if let Some(i) = ml_i {
            let mlname = &tags[i][..2];
            wn[11 + i] = if n_ml.is_empty() {
                format!("{mlname}:B:C")
            } else {
                format!("{mlname}:B:C,{}", n_ml.join(","))
            };
        }
        if mn_moves {
            drop_mn(&mut wn);
        }
        let mut pn = real.to_vec();
        pn[9] = "N".repeat(n_len);
        Some(Box::new(mm_rewrite(
            &wn,
            &pn,
            &pn,
            false,
            NMode::OnlyN,
            true,
        )?))
    };
    Some(Rewritten {
        line: without_mn(nw),
        back,
        all_gone,
        keep_mm: false,
        n,
        wants_flip: false,
    })
}

/// C's `strtol` as the Windows reference has it (32-bit `long`, saturating): the value and
/// the index after the number (`p` itself when there is none).
fn c_strtol(s: &[u8], p: usize) -> (i64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = p;
    while matches!(at(i), b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c) {
        i += 1;
    }
    let neg = at(i) == b'-';
    if matches!(at(i), b'+' | b'-') {
        i += 1;
    }
    let d0 = i;
    let mut v: i64 = 0;
    while at(i).is_ascii_digit() {
        v = (v * 10 + i64::from(at(i) - b'0')).min(1 << 40);
        i += 1;
    }
    if i == d0 {
        return (0, p);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)), i)
}

/// Whether samtools 1.25's trim_MM (bam_mate.c 619-708) writes this record's MM past the
/// record: its loops on entries without positions copy the NUL as a skip and then write
/// another NUL behind it, one byte past the tag (seen as heap corruption, 0xC0000374, on
/// `mmnp4.sam`); past the record when MM is its last tag (fixmate appends nothing after it).
/// Decided by the input alone: the trimming conditions of fix_MM, C's counts over the
/// primary's stored SEQ, and its pointer steps.
fn c_trim_writes_past_record(w: &[String], prim: &[String], appends: bool) -> bool {
    let flag: u32 = w[1].parse().unwrap_or(0);
    if flag & 0x900 == 0 || appends {
        return false;
    }
    let tags = &w[11..];
    let Some(mm_i) = tags
        .iter()
        .rposition(|t| t.starts_with("MM:") || t.starts_with("Mm:"))
    else {
        return false;
    };
    if mm_i + 1 != tags.len() || !tags[mm_i][2..].starts_with(":Z:") {
        return false;
    }
    // hard clips, swapped on the reverse strand
    let cig = &w[5];
    let mut ops: Vec<(usize, char)> = Vec::new();
    let mut num = String::new();
    for ch in cig.chars() {
        if ch.is_ascii_digit() {
            num.push(ch);
        } else {
            ops.push((num.parse().unwrap_or(0), ch));
            num.clear();
        }
    }
    let lead = ops.first().filter(|o| o.1 == 'H').map_or(0, |o| o.0);
    let trail = if ops.len() > 1 {
        ops.last().filter(|o| o.1 == 'H').map_or(0, |o| o.0)
    } else {
        0
    };
    let (e5, e3) = if flag & 16 != 0 {
        (trail, lead)
    } else {
        (lead, trail)
    };
    let pseq: Vec<usize> = if prim[9] == "*" {
        Vec::new()
    } else {
        prim[9].chars().map(nt16_of).collect()
    };
    let clen = if w[9] == "*" { 0 } else { w[9].len() };
    if e5 + e3 == 0 || pseq.len() != clen + e5 + e3 {
        return false;
    }
    let mn = tags
        .iter()
        .rfind(|t| t.starts_with("MN:") || t.starts_with("Mn:"));
    if let Some(t) = mn
        && t[2..].starts_with(":i:")
        && t[5..].parse::<usize>() != Ok(pseq.len())
    {
        return false;
    }
    let (mut c5, mut c3) = ([0i64; 16], [0i64; 16]);
    for (i, &b) in pseq.iter().enumerate() {
        if i < e5 {
            c5[b] += 1;
        }
        if i < pseq.len() - e3 {
            c3[b] += 1;
        }
    }
    let mut s = tags[mm_i].as_bytes()[5..].to_vec();
    let nul = s.len();
    s.push(0);
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let (mut p, mut q) = (0usize, 0usize);
    while at(p) != 0 {
        let f = nt16_of(char::from(at(p)));
        while at(p) != 0 && at(p) != b',' {
            p += 1;
            q += 1;
        }
        if at(p) != 0 {
            p += 1;
            q += 1;
        }
        let mut n: i64 = 0;
        while at(p) != b';' && n < c5[f] {
            let (delta, end) = c_strtol(&s, p);
            if c5[f] - n > delta {
                n += delta + 1;
            } else if c3[f] > c5[f] {
                q += (delta - (c5[f] - n)).to_string().len() + 1;
                n += delta + 1;
            } else {
                break;
            }
            p = end;
            if at(p) != b',' {
                break;
            }
            p += 1;
        }
        while at(p) != b';' && n < c3[f] {
            let (delta, end) = c_strtol(&s, p);
            if c3[f] - n > delta {
                q += end - p + 1;
                n += delta + 1;
            } else {
                n = c3[f];
            }
            p = end;
            if at(p) != b',' {
                break;
            }
            p += 1;
        }
        while at(p) != 0 && at(p) != b';' {
            while at(p) != 0 && at(p) != b',' && at(p) != b';' {
                p += 1;
            }
            if at(p) == b',' {
                p += 1;
            }
        }
        if at(p) != 0 {
            p += 1;
        }
    }
    // the closing NUL goes to index q of the tag's text
    q > nul
}

/// One original entry as it comes back: its MM text and its ML values.
type Piece = (String, Vec<String>);

/// The pieces of one oracle record's MM/ML, one per item of `back` (`None` for an item of
/// the N run); `Ok(None)` when that run's validation deleted the tags.
fn mm_pieces(
    line: &str,
    back: &[Back],
    all_gone: bool,
) -> Result<Option<Vec<Option<Piece>>>, String> {
    let w: Vec<&str> = line.split('\t').collect();
    if w.len() < 11 {
        return Err("an oracle record without its columns".into());
    }
    let Some(mm) = w[11..]
        .iter()
        .find(|t| t.starts_with("MM:Z:") || t.starts_with("Mm:Z:"))
    else {
        return Ok(None);
    };
    let ml_i = w[11..]
        .iter()
        .position(|t| t.starts_with("ML:B:C") || t.starts_with("Ml:B:C"))
        .map(|i| i + 11);
    if all_gone {
        return back
            .iter()
            .map(|b| match b {
                Back::Gone(h) => Ok(Some((format!("{h};"), Vec::new()))),
                Back::FromN => Ok(None),
                _ => Err("a kept entry in a record whose entries all went".to_string()),
            })
            .collect::<Result<Vec<_>, _>>()
            .map(Some);
    }
    let es = h_parse_mm(&mm[5..]).ok_or("the oracle's MM cannot be read")?;
    let mlv: Vec<String> = ml_i.map_or_else(Vec::new, |i| {
        w[i][5..].split(',').skip(1).map(str::to_string).collect()
    });
    // the ML values of each oracle entry (one code each, or the codes of an entry kept whole)
    let mut starts = Vec::new();
    let mut o = 0;
    for e in &es {
        starts.push(o);
        o += e.deltas.len() * e.codes.len();
    }
    if ml_i.is_some() && o != mlv.len() {
        return Err("the oracle's ML does not fit its MM".into());
    }
    let lost = || "the oracle's MM lacks an entry".to_string();
    let mut out = Vec::new();
    for b in back {
        out.push(match b {
            Back::Gone(h) => Some((format!("{h};"), Vec::new())),
            Back::FromN => None,
            Back::One(i) => {
                let e = es.get(*i).ok_or_else(lost)?;
                let v = if ml_i.is_some() {
                    mlv[starts[*i]..starts[*i] + e.deltas.len() * e.codes.len()].to_vec()
                } else {
                    Vec::new()
                };
                Some((e.text(), v))
            }
            Back::Split(i, n, h) => {
                let e = es.get(*i).ok_or_else(lost)?;
                for j in 1..*n {
                    if es.get(i + j).ok_or_else(lost)?.deltas != e.deltas {
                        return Err("the split entries came back apart".into());
                    }
                }
                let mut t = h.clone();
                for d in &e.deltas {
                    t.push(',');
                    t.push_str(d);
                }
                t.push(';');
                let mut v = Vec::new();
                if ml_i.is_some() {
                    for k in 0..e.deltas.len() {
                        for j in 0..*n {
                            v.push(mlv.get(starts[i + j] + k).ok_or_else(lost)?.clone());
                        }
                    }
                }
                Some((t, v))
            }
        });
    }
    Ok(Some(out))
}

/// The main run's record with the original entries put back (the N run's in their places;
/// none without an N run); without the base-modification tags when either run's validation
/// deleted them (`None`).
fn mm_compose(
    line: &str,
    main: Option<Vec<Option<Piece>>>,
    n: Option<Vec<Option<Piece>>>,
) -> Result<String, String> {
    let w: Vec<String> = line.split('\t').map(str::to_string).collect();
    let (Some(main), Some(n)) = (main, n) else {
        return Ok(strip_mod_tags(&w));
    };
    let mut from_n = n.into_iter();
    let mut mm = String::new();
    let mut ml: Vec<String> = Vec::new();
    for p in main {
        let (t, v) = match p {
            Some(p) => p,
            None => from_n.next().flatten().ok_or("the N run lacks an entry")?,
        };
        mm.push_str(&t);
        ml.extend(v);
    }
    if from_n.next().is_some() {
        return Err("the N run has an entry too many".into());
    }
    let out: Vec<String> = w
        .iter()
        .enumerate()
        .map(|(i, t)| {
            if i >= 11 && (t.starts_with("MM:Z:") || t.starts_with("Mm:Z:")) {
                format!("{}:Z:{mm}", &t[..2])
            } else if i >= 11 && (t.starts_with("ML:B:C") || t.starts_with("Ml:B:C")) {
                if ml.is_empty() {
                    format!("{}:B:C", &t[..2])
                } else {
                    format!("{}:B:C,{}", &t[..2], ml.join(","))
                }
            } else {
                t.clone()
            }
        })
        .collect();
    Ok(out.join("\t"))
}

/// The record of the main run (`main`, its base-modification tags right) with every other
/// column and tag from the run that leaves the primaries as they are (`rest`): the tags
/// keep the main run's order, the others must be the same names in the same order (the
/// rest run's first ones).
fn mm_overlay(main: &str, rest: &str) -> Result<String, String> {
    let m: Vec<&str> = main.split('\t').collect();
    let r: Vec<&str> = rest.split('\t').collect();
    if m.len() < 11 || r.len() < 11 {
        return Err("a record without its columns".into());
    }
    let mut others = r[11..].iter().filter(|t| !is_mod_tag(t));
    let mut out: Vec<&str> = r[..11].to_vec();
    for t in &m[11..] {
        if is_mod_tag(t) {
            out.push(t);
        } else {
            let o = others
                .next()
                .ok_or("the run without turned primaries lacks a tag")?;
            if o.get(..2) != t.get(..2) {
                return Err(format!("the runs' tags differ: {t} and {o}"));
            }
            out.push(o);
        }
    }
    // (the rest run may have more tags at the end: C's tag walk ends at an ML that is not
    // `B:C` and drops the tags after it, in the main run and in the port alike, while the
    // rest run does not trim the record)
    Ok(out.join("\t"))
}

/// A BAM stream as text lines without htslib's checks: the header text, then one line per
/// record in SAM's columns (references by number), its tags as SAM writes them, or the raw
/// aux bytes in hex when they cannot be read (a record samtools 1.25 wrote damaged still
/// compares, and the records after it too). Other bytes: as `sam_text` reads them.
fn records_text(c: &Check, v: &[u8]) -> Vec<String> {
    let d = inflate_bgzf(v);
    if !d.starts_with(b"BAM\x01") {
        return String::from_utf8_lossy(&sam_text(c, v))
            .lines()
            .map(str::to_string)
            .collect();
    }
    let u32_at = |i: usize| -> Option<u32> {
        d.get(i..i + 4)
            .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    };
    let mut out = Vec::new();
    let Some(lt) = u32_at(4) else { return out };
    let mut i = 8 + lt as usize;
    let (t, _) = strip_pg_text(d.get(8..i).unwrap_or_default());
    out.extend(String::from_utf8_lossy(&t).lines().map(str::to_string));
    let Some(nref) = u32_at(i) else { return out };
    i += 4;
    for _ in 0..nref {
        let Some(l) = u32_at(i) else { return out };
        i += 4 + l as usize + 4;
    }
    while let Some(bs) = u32_at(i) {
        let r = i + 4;
        let end = r + bs as usize;
        let Some(b) = d.get(r..end) else {
            out.push("TRUNCATED".into());
            break;
        };
        i = end;
        if b.len() < 32 {
            out.push(format!("SHORT\t{}", hex(b)));
            continue;
        }
        let g32 = |o: usize| i32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]]);
        let (tid, pos, lrn, mapq) = (g32(0), g32(4), usize::from(b[8]), b[9]);
        let ncig = usize::from(u16::from_le_bytes([b[12], b[13]]));
        let flag = u16::from_le_bytes([b[14], b[15]]);
        let lseq = g32(16).max(0) as usize;
        let (mtid, mpos, tlen) = (g32(20), g32(24), g32(28));
        let mut o = 32;
        let name = String::from_utf8_lossy(b.get(o..o + lrn.saturating_sub(1)).unwrap_or_default())
            .into_owned();
        o += lrn;
        let mut cig = String::new();
        for k in 0..ncig {
            let Some(x) = b.get(o + 4 * k..o + 4 * k + 4) else {
                break;
            };
            let x = u32::from_le_bytes([x[0], x[1], x[2], x[3]]);
            cig.push_str(&format!(
                "{}{}",
                x >> 4,
                b"MIDNSHP=XBBBBBBB"[(x & 15) as usize] as char
            ));
        }
        o += 4 * ncig;
        let seq: String = (0..lseq)
            .map(|k| {
                let byte = b.get(o + k / 2).copied().unwrap_or(0);
                let v = if k % 2 == 0 { byte >> 4 } else { byte & 15 };
                b"=ACMGRSVTWYHKDBN"[usize::from(v)] as char
            })
            .collect();
        o += lseq.div_ceil(2);
        let qual: String = b
            .get(o..o + lseq)
            .unwrap_or_default()
            .iter()
            .map(|&q| {
                if q == 0xff {
                    '*'
                } else {
                    char::from(q.saturating_add(33))
                }
            })
            .collect();
        o += lseq;
        let aux = b.get(o..).unwrap_or_default();
        let tags = aux_text(aux).unwrap_or_else(|| vec![format!("AUXHEX:{}", hex(aux))]);
        let mut cols = vec![
            name,
            flag.to_string(),
            tid.to_string(),
            (i64::from(pos) + 1).to_string(),
            mapq.to_string(),
            if cig.is_empty() { "*".into() } else { cig },
            mtid.to_string(),
            (i64::from(mpos) + 1).to_string(),
            tlen.to_string(),
            if seq.is_empty() { "*".into() } else { seq },
            if qual.is_empty() || qual.chars().all(|ch| ch == '*') {
                "*".into()
            } else {
                qual
            },
        ];
        cols.extend(tags);
        out.push(cols.join("\t"));
    }
    out
}

fn hex(v: &[u8]) -> String {
    v.iter().map(|b| format!("{b:02x}")).collect()
}

/// BAM aux bytes as SAM's tag texts, or `None` when they cannot be read.
fn aux_text(a: &[u8]) -> Option<Vec<String>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < a.len() {
        let name = std::str::from_utf8(a.get(i..i + 2)?).ok()?.to_string();
        let t = *a.get(i + 2)?;
        i += 3;
        let num = |w: usize, i: usize| -> Option<i64> {
            let b = a.get(i..i + w)?;
            Some(match (t, w) {
                (b'c', 1) => i64::from(b[0] as i8),
                (b'C', 1) => i64::from(b[0]),
                (b's', 2) => i64::from(i16::from_le_bytes([b[0], b[1]])),
                (b'S', 2) => i64::from(u16::from_le_bytes([b[0], b[1]])),
                (b'i', 4) => i64::from(i32::from_le_bytes([b[0], b[1], b[2], b[3]])),
                _ => i64::from(u32::from_le_bytes([b[0], b[1], b[2], b[3]])),
            })
        };
        match t {
            b'A' => {
                out.push(format!("{name}:A:{}", char::from(*a.get(i)?)));
                i += 1;
            }
            b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
                let w = match t {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                out.push(format!("{name}:i:{}", num(w, i)?));
                i += w;
            }
            b'f' => {
                let b = a.get(i..i + 4)?;
                out.push(format!(
                    "{name}:f:{}",
                    f32::from_le_bytes([b[0], b[1], b[2], b[3]])
                ));
                i += 4;
            }
            b'Z' | b'H' => {
                let e = a.get(i..)?.iter().position(|&c| c == 0)?;
                out.push(format!(
                    "{name}:{}:{}",
                    char::from(t),
                    String::from_utf8_lossy(&a[i..i + e])
                ));
                i += e + 1;
            }
            b'B' => {
                let sub = *a.get(i)?;
                let n = u32::from_le_bytes(a.get(i + 1..i + 5)?.try_into().ok()?) as usize;
                let w = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                let mut s = format!("{name}:B:{}", char::from(sub));
                for k in 0..n {
                    let b = a.get(i + 5 + k * w..i + 5 + (k + 1) * w)?;
                    let v = match sub {
                        b'c' => i64::from(b[0] as i8),
                        b'C' => i64::from(b[0]),
                        b's' => i64::from(i16::from_le_bytes([b[0], b[1]])),
                        b'S' => i64::from(u16::from_le_bytes([b[0], b[1]])),
                        b'i' => i64::from(i32::from_le_bytes([b[0], b[1], b[2], b[3]])),
                        _ => i64::from(u32::from_le_bytes([b[0], b[1], b[2], b[3]])),
                    };
                    s.push_str(&format!(",{v}"));
                }
                out.push(s);
                i += 5 + n * w;
            }
            _ => return None,
        }
    }
    Some(out)
}

/// The key a fixmate output record is matched by (fixmate keeps QNAME, POS, CIGAR and the
/// secondary/supplementary/read bits).
type Key = (String, String, String, u32);

/// See `Key`.
fn fm_key(w: &[String]) -> Key {
    let flag: u32 = w[1].parse().unwrap_or(0);
    // fixmate tidies the CIGAR of what it writes (`3M4M` becomes `7M`, an operation of
    // length 0 goes): the input's is taken tidied too, or the record is not found again and
    // the oracle expects none of its tags
    let mut ops: Vec<(u64, char)> = Vec::new();
    let mut n = 0u64;
    for ch in w[5].chars() {
        if let Some(d) = ch.to_digit(10) {
            n = n.saturating_mul(10).saturating_add(u64::from(d));
            continue;
        }
        match ops.last_mut() {
            Some(l) if l.1 == ch => l.0 += n,
            _ if n > 0 || ch == '*' => ops.push((n, ch)),
            _ => {}
        }
        n = 0;
    }
    let cigar = ops.iter().map(|(n, c)| format!("{n}{c}")).collect();
    (w[0].clone(), w[3].clone(), cigar, flag & 0x9C0)
}

/// Ledger D17 (MM trimming fixed): `fixmate -M` where samtools 1.25 trims MM/ML wrong. The
/// reference runs on an equivalent input that it trims right, and the original entries are
/// put back into its result:
///
/// - the main run: entries without positions taken out, an entry of k codes split into k
///   entries of one code, the positions in the 3' clip taken out, an MN with tags after it
///   taken out, and a reverse primary whose stored SEQ C would count wrong given its SEQ
///   in the read's original orientation (reverse-complemented; nothing else changes);
/// - the N run, when an N entry is counted wrong by C (it counts N bases, htslib every
///   base): the templates concerned only, the primary's SEQ all N, the record with its N
///   entries only (the other records without base-modification tags);
/// - the rest run, when a primary was turned: the input with the planned records'
///   base-modification tags taken out (an MM left to C's trimming keeps its own); every
///   column and tag that is not a base-modification tag of a planned record, the exit
///   status and stderr come from it.
///
/// The port must give exactly that: every record, every tag, the exit status and stderr.
/// The direct run may differ only in the rewritten records, by samtools 1.25's "Corrupted
/// aux data" lines and by its failed write.
#[allow(clippy::too_many_arguments)]
fn fixmate_mm_oracle(
    c: &Check,
    dir: &Path,
    args: &[&str],
    stdin: Option<(&Path, bool)>,
    r: &Out,
    rf: &BTreeMap<String, Vec<u8>>,
    o: &Out,
    of: &BTreeMap<String, Vec<u8>>,
) -> Result<bool, String> {
    if args.len() < 3 {
        return Err("no operands".into());
    }
    let (inp, outp) = (args[args.len() - 2], args[args.len() - 1]);
    let in_path = if inp == "-" {
        stdin.map(|(p, _)| p.to_path_buf()).ok_or("no stdin")?
    } else {
        dir.join(inp)
    };
    let text = String::from_utf8_lossy(&sam_text(
        c,
        &std::fs::read(&in_path).map_err(|e| e.to_string())?,
    ))
    .into_owned();
    let lines: Vec<&str> = text.lines().collect();
    let recs: Vec<Vec<String>> = lines
        .iter()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    if recs.iter().any(|w| w.len() < 11) {
        return Err("a record the oracle cannot read".into());
    }
    // each supplementary or secondary record: its primary (the last one of the template
    // with the same READ2 bit), whether fixmate appends MQ/MC to it from its mate's primary,
    // and its template
    let mut guided: Vec<(usize, usize, bool, (usize, usize))> = Vec::new();
    let mut i = 0;
    while i < recs.len() {
        let mut j = i;
        while j < recs.len() && recs[j][0] == recs[i][0] {
            j += 1;
        }
        for k in i..j {
            let flag: u32 = recs[k][1].parse().unwrap_or(0);
            if flag & 0x900 == 0 {
                continue;
            }
            let r2 = flag & 0x80;
            let prim = (i..j).rev().find(|&q| {
                let f: u32 = recs[q][1].parse().unwrap_or(0);
                f & 0x900 == 0 && f & 0x80 == r2
            });
            // fixmate deletes and appends MQ (the mate mapped) and MC (either mapped) on a
            // paired supplementary whose mate's primary is there, before it trims
            let mate = (i..j).rev().find(|&q| {
                let f: u32 = recs[q][1].parse().unwrap_or(0);
                f & 0x900 == 0 && f & 0x80 != r2
            });
            let appends = flag & 0x801 == 0x801
                && mate.is_some_and(|q| {
                    let f: u32 = recs[q][1].parse().unwrap_or(0);
                    f & 4 == 0 || flag & 4 == 0
                });
            if let Some(p) = prim {
                guided.push((k, p, appends, (i, j)));
            }
        }
        i = j;
    }
    // whether the direct run is undefined (see the direct checks at the end)
    let direct_undefined = guided
        .iter()
        .any(|&(k, p, ap, _)| c_trim_writes_past_record(&recs[k], &recs[p], ap));
    // the primaries to turn, then the plans on the primaries as the main run gives them
    let mut flips: std::collections::BTreeSet<usize> = std::collections::BTreeSet::new();
    for &(k, p, mp, _) in &guided {
        if mm_rewrite(&recs[k], &recs[p], &recs[p], mp, NMode::Main, false)
            .is_some_and(|rw| rw.wants_flip)
        {
            flips.insert(p);
        }
    }
    let mut plans: BTreeMap<usize, Rewritten> = BTreeMap::new();
    let mut n_templates: Vec<(usize, usize)> = Vec::new();
    for &(k, p, mp, t) in &guided {
        let turned = flips.contains(&p);
        let view = if turned {
            h_flip(&recs[p])
        } else {
            recs[p].clone()
        };
        if let Some(rw) = mm_rewrite(&recs[k], &view, &recs[p], mp, NMode::Main, turned) {
            if rw.wants_flip {
                return Err("a turned primary is still counted wrong".into());
            }
            if rw.n.is_some() && !n_templates.contains(&t) {
                n_templates.push(t);
            }
            plans.insert(k, rw);
        }
    }
    if plans.is_empty() {
        return Err("no record with an MM shape that samtools 1.25 trims wrong".into());
    }
    // ledger D5 (e): an MM value beyond 32 bits is read by C's 32-bit `long` on Windows and
    // by the port as Linux reads it; in the default build such a record (by its key) is
    // compared without its MM/ML/MN tags below, which is all the D5 excuse covers
    //; the model build (32-bit `long`)
    // compares them too
    let beyond_32 = |w: &Vec<String>| {
        w[11..]
            .iter()
            .filter(|t| t.starts_with("MM:") || t.starts_with("Mm:"))
            .any(|t| {
                t.split(|ch: char| !ch.is_ascii_digit())
                    .any(|d| d.len() > 9 && d.parse::<u64>().map_or(true, |v| v > 0x7fff_ffff))
            })
    };
    let long_keys: std::collections::BTreeSet<Key> = if cfg!(feature = "model-win32-long") {
        std::collections::BTreeSet::new()
    } else {
        recs.iter()
            .filter(|w| beyond_32(w))
            .map(|w| fm_key(w))
            .collect()
    };
    // such a record compared without its MM/ML/MN tags, since the width decides whether they
    // stay at all: a forward read's first skip trimmed to 4294967296 on Linux fails htslib's
    // own 31-bit parse (sam_mods.c:364) and bam_mate.c:904 deletes every base-modification
    // tag, where Windows' clamped 2147483646 parses and keeps them (seed 20271632, read t013;
    // the model build gives the reference's bytes); a record that samtools 1.25 writes
    // damaged, shown as AUXHEX, has its runs of digit bytes blanked; every other column and
    // tag is compared
    let blank_long = |l: &String| -> String {
        let w: Vec<String> = l.split('\t').map(str::to_string).collect();
        if l.starts_with('@') || w.len() < 11 || !long_keys.contains(&fm_key(&w)) {
            return l.clone();
        }
        let mut v: Vec<String> = w[..11].to_vec();
        for t in w[11..].iter().filter(|t| !is_mod_tag(t)) {
            if let Some(h) = t.strip_prefix("AUXHEX:") {
                let bytes: Vec<u8> = (0..h.len() / 2)
                    .filter_map(|i| u8::from_str_radix(&h[2 * i..2 * i + 2], 16).ok())
                    .collect();
                let mut out = Vec::new();
                for b in bytes {
                    if b.is_ascii_digit() {
                        if out.last() != Some(&b'#') {
                            out.push(b'#');
                        }
                    } else {
                        out.push(b);
                    }
                }
                v.push(format!("AUXHEX:{}", hex(&out)));
            } else {
                v.push(t.clone());
            }
        }
        v.join("\t")
    };
    let n_prims: std::collections::BTreeSet<usize> = guided
        .iter()
        .filter(|(k, ..)| plans.get(k).is_some_and(|p| p.n.is_some()))
        .map(|&(_, p, ..)| p)
        .collect();
    // the runs' inputs: record index -> its line (`None`: left out)
    let build = |f: &dyn Fn(usize) -> Option<String>| -> String {
        let mut ri = 0;
        let mut out = String::new();
        for l in &lines {
            if l.starts_with('@') {
                out.push_str(l);
                out.push('\n');
            } else {
                if let Some(x) = f(ri) {
                    out.push_str(&x);
                    out.push('\n');
                }
                ri += 1;
            }
        }
        out
    };
    let turned = !flips.is_empty();
    let main_text = build(&|ri| {
        Some(match plans.get(&ri) {
            // (with a turned primary its records left to C take their tags from the rest run)
            Some(p) if p.keep_mm && turned => strip_mod_tags(&recs[ri]),
            Some(p) => p.line.clone(),
            None if flips.contains(&ri) => h_flip(&recs[ri]).join("\t"),
            None => lines_of(&recs[ri]),
        })
    });
    let rest_text = turned.then(|| {
        build(&|ri| {
            Some(match plans.get(&ri) {
                Some(p) if p.keep_mm => p.line.clone(),
                Some(_) => strip_mod_tags(&recs[ri]),
                None => lines_of(&recs[ri]),
            })
        })
    });
    let n_text = (!n_templates.is_empty()).then(|| {
        build(&|ri| {
            if !n_templates.iter().any(|&(a, b)| (a..b).contains(&ri)) {
                return None;
            }
            Some(match plans.get(&ri).and_then(|p| p.n.as_ref()) {
                Some(n) => n.line.clone(),
                None if n_prims.contains(&ri) => {
                    let mut w = recs[ri].clone();
                    if w[9] != "*" {
                        w[9] = "N".repeat(w[9].len());
                    }
                    strip_mod_tags(&w)
                }
                None => strip_mod_tags(&recs[ri]),
            })
        })
    });
    // ledger D13: with threads the reference's run without them decides (a record it writes
    // damaged loses the whole threaded output, seed 777001)
    // (only for a thread count that is a number: a value such as `x` gets its own messages
    // from both programs, compared as they are)
    let numeric_threads = args.iter().enumerate().any(|(i, a)| {
        let v = if *a == "-@" || *a == "--threads" {
            args.get(i + 1).copied()
        } else {
            a.strip_prefix("--threads=")
                .or_else(|| a.strip_prefix("-@").filter(|v| !v.is_empty()))
        };
        v.is_some_and(|v| v.parse::<i64>().is_ok_and(|n| n != 0))
    });
    let unthreaded = without_threads(args);
    let oargs: Vec<&str> = if numeric_threads {
        unthreaded.iter().map(String::as_str).collect()
    } else {
        args.to_vec()
    };
    // one run of the reference on an oracle input: its result and its output's records
    let run_on = |otext: &str| -> Result<(Out, Vec<String>), String> {
        let od = tempfile::tempdir().map_err(|e| e.to_string())?;
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            if e.path().is_file() {
                let _ = std::fs::copy(e.path(), od.path().join(e.file_name()));
            } else if e.path().is_dir() {
                let _ = std::fs::create_dir_all(od.path().join(e.file_name()));
            }
        }
        let new_stdin = if inp == "-" {
            let q = od.path().join("oracle.stdin.sam");
            std::fs::write(&q, otext).map_err(|e| e.to_string())?;
            Some(q)
        } else {
            std::fs::write(od.path().join(inp), otext).map_err(|e| e.to_string())?;
            None
        };
        let _ = std::fs::remove_file(od.path().join(outp));
        let ro = run_in_stdin(
            &c.reference,
            od.path(),
            &oargs,
            new_stdin
                .as_ref()
                .map(|p| (p.as_path(), stdin.is_some_and(|(_, b)| b))),
        );
        let out: Vec<u8> = if outp == "-" {
            ro.1.clone()
        } else {
            std::fs::read(od.path().join(outp)).unwrap_or_default()
        };
        // BAM read without htslib's checks: a damaged record does not hide the ones after it
        let l = records_text(c, &out);
        Ok((ro, l))
    };
    let (ro_main, main_l) = run_on(&main_text)?;
    let rest = match &rest_text {
        Some(t) => Some(run_on(t)?),
        None => None,
    };
    let n_run = match &n_text {
        Some(t) => Some(run_on(t)?),
        None => None,
    };
    let (ro, rest_l) = match &rest {
        Some((x, l)) => (x, l),
        None => (&ro_main, &main_l),
    };
    let port_out: Vec<u8> = if outp == "-" {
        o.1.clone()
    } else {
        of.get(outp).cloned().unwrap_or_default()
    };
    let direct_out: Vec<u8> = if outp == "-" {
        r.1.clone()
    } else {
        rf.get(outp).cloned().unwrap_or_default()
    };
    // the input records by their key, in order: the j-th output record of a key is the j-th
    // input record of that key in every run (fixmate keeps the order; records that share a
    // key, e.g. two supplementaries at one place, are told apart by it)
    let mut inputs: BTreeMap<Key, Vec<usize>> = BTreeMap::new();
    for (k, w) in recs.iter().enumerate() {
        inputs.entry(fm_key(w)).or_default().push(k);
    }
    let keys: std::collections::BTreeSet<Key> = plans.keys().map(|k| fm_key(&recs[*k])).collect();
    let by_key = |v: &[String]| -> BTreeMap<Key, Vec<String>> {
        let mut m: BTreeMap<Key, Vec<String>> = BTreeMap::new();
        for l in v {
            let w: Vec<String> = l.split('\t').map(str::to_string).collect();
            if !l.starts_with('@') && w.len() >= 11 {
                m.entry(fm_key(&w)).or_default().push(l.clone());
            }
        }
        m
    };
    let in_n = |k: usize| n_templates.iter().any(|&(a, b)| (a..b).contains(&k));
    let main_k = by_key(&main_l);
    let n_k = n_run.as_ref().map(|(_, l)| by_key(l)).unwrap_or_default();
    let port_l = records_text(c, &port_out);
    // the direct run: with threads the reference's run of the same input without them (D13:
    // its threaded reader parses records past the one it cannot write and warns about them,
    // seed 20271102)
    let unthreaded_direct = if numeric_threads {
        Some(run_on(&text)?)
    } else {
        None
    };
    let (r, direct_l) = match &unthreaded_direct {
        Some((x, l)) => (x, l.clone()),
        None => (r, records_text(c, &direct_out)),
    };
    let mut probes: Vec<usize> = Vec::new();
    // OPAQS_MM_DEBUG: every run's input and output, the expected and the port's records
    let dump = |expect: &[String]| {
        let Some(p) = std::env::var_os("OPAQS_MM_DEBUG") else {
            return;
        };
        let tag = args
            .join("_")
            .replace(['/', '\\', ':', '*', '?', '"', '<', '>', '|'], "-");
        let w = |s: &str, v: &str| {
            let _ = std::fs::write(Path::new(&p).join(format!("{tag}.{s}.sam")), v);
        };
        w("orig", &text);
        w("in", &main_text);
        w("out", &main_l.join("\n"));
        if let (Some(t), Some((_, l))) = (&rest_text, &rest) {
            w("rest_in", t);
            w("rest_out", &l.join("\n"));
        }
        if let (Some(t), Some((_, l))) = (&n_text, &n_run) {
            w("n_in", t);
            w("n_out", &l.join("\n"));
        }
        w("expect", &expect.join("\n"));
        w("port", &port_l.join("\n"));
    };
    let built = (|| -> Result<Vec<String>, String> {
        let mut expect = Vec::new();
        let mut seen: BTreeMap<Key, usize> = BTreeMap::new();
        for l in rest_l {
            let w: Vec<String> = l.split('\t').map(str::to_string).collect();
            let mut at = None;
            if !l.starts_with('@') && w.len() >= 11 {
                let key = fm_key(&w);
                let j = seen.entry(key.clone()).or_insert(0);
                at = inputs
                    .get(&key)
                    .and_then(|v| v.get(*j))
                    .map(|&k| (key, *j, k));
                *j += 1;
            }
            let plan = at
                .as_ref()
                .and_then(|(_, _, k)| plans.get(k).map(|p| (p, *k)));
            match plan {
                Some((p, k)) if !p.keep_mm => {
                    let (key, j, _) = at.as_ref().ok_or("no key")?;
                    let ml = main_k
                        .get(key)
                        .and_then(|v| v.get(*j))
                        .ok_or("the main run lost a planned record")?;
                    let main = mm_pieces(ml, &p.back, p.all_gone)?;
                    let n = match &p.n {
                        Some(n) => {
                            // its place among the records of its key in the N run's templates
                            let jn = inputs[key].iter().filter(|&&q| q < k && in_n(q)).count();
                            let nl = n_k
                                .get(key)
                                .and_then(|v| v.get(jn))
                                .ok_or("the N run lost a planned record")?;
                            mm_pieces(nl, &n.back, n.all_gone)?
                        }
                        None => Some(Vec::new()),
                    };
                    let composed = mm_compose(ml, main, n)?;
                    expect.push(mm_overlay(&composed, l)?);
                    probes.push(expect.len() - 1);
                }
                _ => expect.push(l.clone()),
            }
        }
        Ok(expect)
    })();
    let mut expect = match built {
        Ok(e) => e,
        Err(e) => {
            dump(&[]);
            return Err(e);
        }
    };
    // the put-back entries go through samtools 1.25's own validation as well (it deletes
    // MM/ML/MN when htslib rejects them, e.g. an entry without positions of a ChEBI code on
    // a reverse read): each put-back record is run by the reference as a primary of its
    // length with MN set, which fixmate -M only validates
    let sq = lines
        .iter()
        .find(|l| l.starts_with("@SQ"))
        .and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")))
        .unwrap_or("c1")
        .to_string();
    let mut probe = format!("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:{sq}\tLN:1000000\n");
    let mut probed = Vec::new();
    for &k in &probes {
        let w: Vec<&str> = expect[k].split('\t').collect();
        let flag: u32 = w[1].parse().unwrap_or(0);
        let mm = w[11..]
            .iter()
            .find(|t| t.starts_with("MM:Z:") || t.starts_with("Mm:Z:"));
        let (Some(mm), false) = (mm, w[9] == "*") else {
            continue;
        };
        let ml = w[11..]
            .iter()
            .find(|t| t.starts_with("ML:B:") || t.starts_with("Ml:B:"));
        let n = w[9].len();
        probe.push_str(&format!(
            "probe{k}\t{}\t{sq}\t1\t0\t{n}M\t*\t0\t0\t{}\t{}\t{mm}{}\tMN:i:{n}\n",
            flag & 0x10,
            w[9],
            w[10],
            ml.map(|m| format!("\t{m}")).unwrap_or_default()
        ));
        probed.push(k);
    }
    if !probed.is_empty() {
        let pd = tempfile::tempdir().map_err(|e| e.to_string())?;
        std::fs::write(pd.path().join("probe.sam"), &probe).map_err(|e| e.to_string())?;
        let pr = run_in(
            &c.reference,
            pd.path(),
            &["fixmate", "--no-PG", "-M", "-O", "sam", "probe.sam", "-"],
            None,
        );
        let kept: std::collections::BTreeSet<String> = String::from_utf8_lossy(&pr.1)
            .lines()
            .filter(|l| l.contains("\tMM:Z:") || l.contains("\tMm:Z:"))
            .filter_map(|l| l.split('\t').next().map(str::to_string))
            .collect();
        for k in probed {
            if !kept.contains(&format!("probe{k}")) {
                // validation deletes MM/Mm/ML/Ml/MN (delete_mod_tags)
                let w: Vec<String> = expect[k].split('\t').map(str::to_string).collect();
                expect[k] = strip_mod_tags(&w);
            }
        }
    }
    if expect != port_l || ro.2 != o.2 {
        dump(&expect);
    }
    // (records with an MM value beyond 32 bits: compared without their MM/ML/MN tags in the
    // default build, see above)
    let expect: Vec<String> = expect.iter().map(blank_long).collect();
    let port_l: Vec<String> = port_l.iter().map(blank_long).collect();
    if expect != port_l {
        let i = expect
            .iter()
            .zip(&port_l)
            .position(|(a, b)| a != b)
            .unwrap_or(expect.len().min(port_l.len()));
        return Err(format!(
            "the port's output is not the oracle's at line {}: oracle {:?} ours {:?}",
            i + 1,
            expect.get(i),
            port_l.get(i)
        ));
    }
    if ro.0 != o.0 {
        return Err(format!("exit: oracle {} ours {}", ro.0, o.0));
    }
    cmp_err(&crlf_to_lf(&ro.2), &o.2, args)?;
    // a record whose samtools 1.25 trimming writes past the record (decided by the input,
    // `c_trim_writes_past_record`): the direct run is undefined (it ran clean in every run
    // of mine, and died with heap corruption, 0xC0000374, in the main session's chain on
    // `mmnp4.sam`); its exit status and stderr are not compared (the oracle's runs gave
    // them above), and its records only when it ended normally
    if direct_undefined {
        if !(crashed(r.0) || r.0 < 0) {
            for l in &direct_l {
                let w: Vec<String> = l.split('\t').map(str::to_string).collect();
                if l.starts_with('@') || w.len() < 11 || keys.contains(&fm_key(&w)) {
                    continue;
                }
                if !port_l.contains(&blank_long(l)) {
                    return Err(format!(
                        "the direct run differs in a record not rewritten: {l}"
                    ));
                }
            }
        }
        return Ok(true);
    }
    // the direct run: only the rewritten records, the "Corrupted aux data" lines and the
    // failed write may differ
    for l in &direct_l {
        let w: Vec<String> = l.split('\t').map(str::to_string).collect();
        if l.starts_with('@') || w.len() < 11 || keys.contains(&fm_key(&w)) {
            continue;
        }
        if !port_l.contains(&blank_long(l)) {
            return Err(format!(
                "the direct run differs in a record not rewritten: {l}"
            ));
        }
    }
    let excused = |l: &str| {
        l.contains("Corrupted aux data for read")
            || l.contains("Couldn't write to output file")
            || l.contains("error while closing output file")
    };
    let de: String = String::from_utf8_lossy(&crlf_to_lf(&r.2))
        .lines()
        .filter(|l| !excused(l))
        .map(|l| format!("{l}\n"))
        .collect();
    // (the port's own stderr is compared with the oracle's above, its "Corrupted aux data"
    // lines of records left to C included; here both sides without those lines)
    let oe_f: String = String::from_utf8_lossy(&o.2)
        .lines()
        .filter(|l| !excused(l))
        .map(|l| format!("{l}\n"))
        .collect();
    let failed_write = {
        let s = String::from_utf8_lossy(&r.2);
        // (with threads the failed write shows when the output is closed)
        s.contains("Couldn't write to output file") || s.contains("error while closing output file")
    };
    if failed_write {
        // the direct run stopped at the record it could not write: the port's messages
        // up to that point must be its messages, the later ones it never reached
        let n = de.lines().count();
        let head: String = oe_f.lines().take(n).map(|l| format!("{l}\n")).collect();
        cmp_err(de.as_bytes(), head.as_bytes(), args)?;
    } else {
        cmp_err(de.as_bytes(), oe_f.as_bytes(), args)?;
    }
    if r.0 != o.0 && !(failed_write && r.0 == 1) {
        return Err(format!("exit: direct {} ours {}", r.0, o.0));
    }
    Ok(false)
}

/// A record's columns as its line.
fn lines_of(w: &[String]) -> String {
    w.join("\t")
}

/// One case: both programs on `args` in `dir`; outputs `outs` collected after each run.
fn case(
    c: &mut Check,
    dir: &Path,
    args: &[&str],
    stdin: Option<(&Path, bool)>,
    outs: &[&str],
    f: &Facts,
) {
    // ledger D13: with threads C's CRAM writer moves containers, and how it words a failure is
    // up to chance. The same case without them is compared; that threads change nothing in
    // the port is what the second run of the harness is for
    if has_threads(args) && cram::as_sam_args(args).is_some() {
        c.hit("cram output: compared without threads");
        let a2 = without_threads(args);
        let a2: Vec<&str> = a2.iter().map(String::as_str).collect();
        case(c, dir, &a2, stdin, outs, f);
        return;
    }
    let collect = |dir: &Path| -> BTreeMap<String, Vec<u8>> {
        let mut m = BTreeMap::new();
        for o in outs {
            let p = dir.join(o);
            if p.is_file() {
                m.insert((*o).to_string(), std::fs::read(&p).unwrap_or_default());
                let _ = std::fs::remove_file(&p);
            }
        }
        m
    };
    c.hit(match args.first().copied().unwrap_or("") {
        "fixmate" => "fixmate-cases",
        "calmd" | "fillmd" => "calmd-cases",
        "depad" | "pad2unpad" => "depad-cases",
        "markdup" => "markdup-cases",
        "ampliconclip" => "ampliconclip-cases",
        "ampliconstats" => "ampliconstats-cases",
        _ => "rmdup-cases",
    });
    let is_md = args.first() == Some(&"markdup");
    let is_ac = matches!(args.first(), Some(&"ampliconclip" | &"ampliconstats"));
    let report_out = args.first() == Some(&"ampliconstats");
    // ledger D17 (f): the port runs first; unless it refuses (inputs untouched), the
    // reference runs on a copy of the folder made before the port ran, and everything is
    // compared: the exit status, stdout, stderr, the outputs and the named files after the
    // run (an earlier error stops both; or the name is no input after all, because an
    // option took the word as its argument)
    if f.same_file {
        let names: Vec<&&str> = args.iter().filter(|a| dir.join(a).is_file()).collect();
        let before: Vec<Vec<u8>> = names
            .iter()
            .map(|a| std::fs::read(dir.join(a)).unwrap_or_default())
            .collect();
        let pre = tempfile::tempdir().expect("tmp");
        for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
            if e.path().is_file() {
                let _ = std::fs::copy(e.path(), pre.path().join(e.file_name()));
            } else if e.path().is_dir() {
                // the folders too (an output named as one fails to open)
                let _ = std::fs::create_dir_all(pre.path().join(e.file_name()));
            }
        }
        let mut o = run_in_stdin(&c.ours.clone(), dir, args, stdin);
        if is_md && !md_temp_files(dir).is_empty() {
            c.fail(format!("{args:?}: a temporary file left behind"));
            c.hit("markdup-temp-left");
        }
        let after: Vec<Vec<u8>> = names
            .iter()
            .map(|a| std::fs::read(dir.join(a)).unwrap_or_default())
            .collect();
        let oe = String::from_utf8_lossy(&o.2).into_owned();
        if o.0 == 1
            && (oe.contains("is the same file as the")
                || oe.contains("is named as the")
                || oe.contains("are both standard output"))
            && before == after
        {
            c.hit("d17-output-is-an-input");
            let _ = collect(dir);
            return;
        }
        let mut of = collect(dir);
        let stdin_pre = stdin.map(|(p, b)| (pre.path().join(p.file_name().unwrap_or_default()), b));
        let mut r = run_in_stdin(
            &c.reference.clone(),
            pre.path(),
            args,
            stdin_pre.as_ref().map(|(p, b)| (p.as_path(), *b)),
        );
        let mut rf = collect(pre.path());
        let mut theirs = (std::mem::take(&mut r.1), std::mem::take(&mut rf));
        let _ = cram::settle(
            &c.reference,
            &mut theirs,
            &(o.1.clone(), of.clone()),
            || None,
        );
        (r.1, rf) = theirs;
        let ra: Vec<Vec<u8>> = names
            .iter()
            .map(|a| std::fs::read(pre.path().join(a)).unwrap_or_default())
            .collect();
        if is_ac {
            ac_fix(&mut r, &mut rf, &c.reference, report_out);
            ac_fix(&mut o, &mut of, &c.ours, report_out);
        }
        if is_md {
            md_fix(&mut r, &mut rf, &c.reference);
            md_fix(&mut o, &mut of, &c.ours);
            let _ = md_temp_files(pre.path());
            let (a, ha) = md_regex_wording(&crlf_to_lf(&r.2));
            let (b, hb) = md_regex_wording(&o.2);
            if ha && hb {
                r.2 = a;
                o.2 = b;
            }
        }
        // ledger D5: a directory as an output
        // the bytes as they are (a getopt message can hold a byte that is no UTF-8); the
        // text only where a wording is put in the port's words
        let mut rbytes = crlf_to_lf(&r.2);
        let mut rerr = String::from_utf8_lossy(&rbytes).into_owned();
        if rerr.contains(": Permission denied") && oe.contains(": Is a directory") {
            c.hit("win32-directory-as-output");
            rerr = rerr.replace(": Permission denied", ": Is a directory");
            rbytes = rerr.clone().into_bytes();
        }
        // isatty(STDIN_FILENO)'s ENOTTY (Linux) where the Windows reference has none
        let oe2 = String::from_utf8_lossy(&o.2).into_owned();
        // the Windows CRT calls the null device a terminal (ledger D5), as in the main path
        if report_out
            && stdin.is_none()
            && r.0 == 1
            && rerr.matches("Usage: samtools ampliconstats").count()
                > oe2.matches("Usage: samtools ampliconstats").count()
            && ra.iter().zip(&after).all(|(x, y)| x == y)
        {
            c.hit("win32-nul-is-a-tty");
            return;
        }
        if oe2.contains(": Inappropriate ioctl for device")
            && rerr == oe2.replace(": Inappropriate ioctl for device", "")
        {
            c.hit("win32-isatty-errno");
            rbytes.clone_from(&o.2);
        }
        let files_same = rf.keys().eq(of.keys())
            && rf
                .iter()
                .all(|(k, v)| of.get(k).map(|w| norm(w).0) == Some(norm(v).0))
            && ra.iter().zip(&after).all(|(x, y)| norm(x).0 == norm(y).0);
        // a named file the port changed must be no input as getopt reads the line: every
        // word of its name is taken by an option as its argument (else D17 (f) is broken,
        // however the reference behaves)
        let takes_arg = |cmd: &str, opt: &str| -> bool {
            let short: &str = match cmd {
                "ampliconstats" => "fF@pmdaltocbDI",
                "ampliconclip" => "b@oOf",
                _ => "",
            };
            let long = [
                "--rejects-file",
                "--primer-counts",
                "--filter-len",
                "--fail-len",
                "--unmap-len",
                "--tolerance",
                "--output-fmt",
                "--input-fmt-option",
                "--output",
                "--flag-require",
                "--flag-filter",
                "--min-depth",
                "--pos-margin",
                "--max-amplicons",
                "--max-amplicon-length",
                "--tlen-adjust",
                "--tcoord-min-count",
                "--tcoord-bin",
                "--depth-bin",
                "--threads",
            ];
            (opt.len() == 2 && opt.starts_with('-') && short.contains(&opt[1..]))
                || long.contains(&opt)
        };
        let changed_ok = names
            .iter()
            .zip(before.iter().zip(&after))
            .all(|(n, (b, a))| {
                b == a
                    || args
                        .iter()
                        .enumerate()
                        .all(|(i, x)| x != *n || (i > 0 && takes_arg(args[0], args[i - 1])))
            });
        if !changed_ok {
            c.fail(format!(
                "{args:?}: an output that is the input not refused\n{oe}"
            ));
            kept(dir);
            return;
        }
        if r.0 == o.0
            && files_same
            && norm(&r.1).0 == norm(&o.1).0
            && cmp_err(&rbytes, &o.2, args).is_ok()
        {
            c.hit(if o.0 != 0 {
                "same-file-earlier-error"
            } else {
                "same-file-no-input-after-all"
            });
        } else {
            c.fail(format!(
                "{args:?}: an output that names an input: not refused, and not what the \
                 reference does on a copy (exit ref {} ours {}, files same {files_same})\n{oe}",
                r.0, o.0
            ));
            kept(dir);
        }
        return;
    }
    let mut r = run_in_stdin(&c.reference.clone(), dir, args, stdin);
    let mut rf = collect(dir);
    if is_md {
        let _ = md_temp_files(dir);
    }
    let mut o = run_in_stdin(&c.ours.clone(), dir, args, stdin);
    let mut of = collect(dir);
    // ampliconstats, a header reference that is not in the BED file: from 16 buckets the
    // reference's `kh_exist(kh_end)` reads past its table and crashes; the port skips the
    // reference as the code means. The port is compared in full
    // with the reference's run on the same input with those references taken out of the
    // header.
    // The same read past the table can also send C down its silent error exit (-1, nothing
    // on stderr: the bucket past the end taken as a reference with garbage sites; seen on
    // `kh8.bed kh8a.sam kh8a.sam` with `-o`, three runs of three) or let it pass by chance.
    // Decided by the input (review round 3; seed 20270451 met a fourth outcome: exit -1
    // with "bed file does not end on a reverse strand primer" and `(null)` in the report):
    // a header reference that is not in a BED whose reference hash has 16 buckets or more
    // (7 references or more: khash grows 4, 8, 16 at 3 and 6 entries). Then any reference
    // outcome is accepted and the port is compared in full with the equivalent run.
    if report_out && as_hash_read_past(c, dir, args, stdin) {
        let copy = tempfile::tempdir().expect("tmp");
        if let Some(rr) = as_without_missing_refs(c, dir, copy.path(), args, stdin) {
            c.hit("d4-ampliconstats-ref-not-in-bed");
            r = rr;
            rf = collect(copy.path());
        }
    }
    if is_md {
        if md_fix(&mut r, &mut rf, &c.reference) {
            c.hit("d5-stats-file-crlf");
        }
        md_fix(&mut o, &mut of, &c.ours);
        let left = md_temp_files(dir);
        if !left.is_empty() {
            c.hit("markdup-temp-left");
            c.fail(format!("{args:?}: temporary files left behind: {left:?}"));
        }
        if r.0 == 1 && o.0 == 1 {
            let (a, ha) = md_regex_wording(&crlf_to_lf(&r.2));
            let (b, hb) = md_regex_wording(&o.2);
            if ha && hb {
                if a != crlf_to_lf(&r.2) {
                    c.hit("d5-regex-wording");
                }
                r.2 = a;
                o.2 = b;
            }
        }
    }
    // the Windows CRT calls the null device a terminal (ledger D5): with no data on standard
    // input the reference prints ampliconstats' usage where the port reads the empty input
    if report_out
        && stdin.is_none()
        && r.0 == 1
        && String::from_utf8_lossy(&r.2)
            .matches("Usage: samtools ampliconstats")
            .count()
            > String::from_utf8_lossy(&o.2)
                .matches("Usage: samtools ampliconstats")
                .count()
    {
        c.hit("win32-nul-is-a-tty");
        return;
    }
    if is_ac {
        let (crlf, nan_ind, nan) = ac_fix(&mut r, &mut rf, &c.reference, report_out);
        ac_fix(&mut o, &mut of, &c.ours, report_out);
        if crlf {
            c.hit("d5-text-mode");
        }
        if nan_ind {
            c.hit("win32-nan-ind");
        }
        if nan {
            c.hit("win32-nan-sign");
        }
        // a BED file that is a folder: the Windows reference fails to open it (EACCES),
        // Linux (the port) opens it and reads no line
        let re0 = String::from_utf8_lossy(&crlf_to_lf(&r.2)).into_owned();
        if re0.contains("samtools amplicon: unable to open file ")
            && re0.contains(": Permission denied")
        {
            let kept: String = re0
                .lines()
                .filter(|l| {
                    !(l.starts_with("samtools amplicon: unable to open file ")
                        && l.ends_with(": Permission denied"))
                })
                .map(|l| format!("{l}\n"))
                .collect();
            if kept.as_bytes() == o.2.as_slice() {
                c.hit("win32-directory-as-bed");
                r.2.clone_from(&o.2);
            }
        }
        // isatty(STDIN_FILENO)'s ENOTTY (Linux) where the Windows reference has none
        let re = String::from_utf8_lossy(&crlf_to_lf(&r.2)).into_owned();
        let oe2 = String::from_utf8_lossy(&o.2).into_owned();
        if oe2.contains(": Inappropriate ioctl for device")
            && re.replace('\r', "") == oe2.replace(": Inappropriate ioctl for device", "")
        {
            c.hit("win32-isatty-errno");
            r.2.clone_from(&o.2);
        }
    }
    // CRAM output: the reference's file but for `@PG`, or else the
    // reference decodes it to the records the port writes as SAM, and that run is compared
    // with the reference's as a case of its own, with every rule of this function
    if let Some(a2) = cram::as_sam_args(args) {
        let sam_args: Vec<&str> = a2.iter().map(String::as_str).collect();
        let sam_outs: Vec<String> = outs.iter().map(|x| x.replace(".cram", ".sam")).collect();
        let so: Vec<&str> = sam_outs.iter().map(String::as_str).collect();
        let as_sam = |exe: &Path| {
            let s = run_in_stdin(exe, dir, &sam_args, stdin);
            let _ = md_temp_files(dir);
            let mut m = BTreeMap::new();
            for n in &sam_outs {
                if let Ok(d) = std::fs::read(dir.join(n)) {
                    m.insert(n.clone(), d);
                    let _ = std::fs::remove_file(dir.join(n));
                }
            }
            (s.1, m)
        };
        // a record whose invalid MM/ML both programs damage as samtools 1.25 does (ledger D17
        // (l)): the port's CRAM writer refuses it where C stores the damage, exit 0. C must
        // complain of the same read, and the SAM output must be the same
        if o.0 == 1
            && args.contains(&"-M")
            && let Some(q) = cram::refused_tags(&o.2)
        {
            let theirs = cram::show(&r.2);
            if theirs.contains(&format!("Corrupted aux data for read {q} flag "))
                || theirs.contains("[E::cram_encode_aux] Unsupported SAM aux type ")
                || cram::nul_in_record(&as_sam(&c.reference), &q)
            {
                c.hit("d17-damaged-tags-refused-by-the-cram-writer");
                case(c, dir, &sam_args, stdin, &so, f);
            } else {
                c.fail(format!(
                    "{args:?}: the CRAM writer refuses the tags of {q}, C does not complain\n{}",
                    cram::show(&r.2)
                ));
                kept(dir);
            }
            return;
        }
        if o.0 == 1
            && let Some(why) = cram::refused_record(&o.2, &as_sam(&c.reference))
        {
            match why {
                Ok(stage) => {
                    c.hit(stage);
                    case(c, dir, &sam_args, stdin, &so, f);
                }
                Err(e) => {
                    c.fail(format!("{args:?}: {e}"));
                    kept(dir);
                }
            }
            return;
        }
        let with_pg = !args.contains(&"--no-PG");
        r.2 = cram::info_lines(&crlf_to_lf(&r.2), with_pg);
        o.2 = cram::info_lines(&o.2, with_pg);
        // ledger D17 (l): `fixmate -M` of 1.25 damages base-modification tags, and its CRAM
        // writer complains of them or gives up. The port's CRAM is then compared with its own
        // SAM output, and that with the reference by the oracle of the trimming (`case` below)
        let sound = (args.contains(&"-M") && o.0 == 0)
            .then(|| {
                // (at verbosity 0 C does not say so: it is asked again without the option)
                match args.windows(2).position(|w| w == ["--verbosity", "0"]) {
                    Some(i) if r.0 != 0 => {
                        let loud: Vec<&str> = [&args[..i], &args[i + 2..]].concat();
                        let e = run_in_stdin(&c.reference, dir, &loud, stdin).2;
                        let _ = collect(dir);
                        cram::without_mm_damage(&crlf_to_lf(&e)).map(|_| r.2.clone())
                    }
                    _ => cram::without_mm_damage(&r.2),
                }
            })
            .flatten();
        // both fail over damaged tags, C maybe over those it damaged itself and so earlier or
        // later: what the two leave is no output of anything, the SAM output is compared
        if args.contains(&"-M")
            && o.0 == 1
            // (or C crashes over them, in some runs of the same command)
            && (crashed(r.0) || (r.0 == 1 && cram::complains_of_tags(&r.2)))
            && (cram::complains_of_tags(&o.2) || cram::show(&o.2).contains("[E::cram_encode_"))
        {
            c.hit("d17-mm-damage-meets-the-cram-writer");
            case(c, dir, &sam_args, stdin, &so, f);
            return;
        }
        let mut theirs = (std::mem::take(&mut r.1), std::mem::take(&mut rf));
        let ours = (o.1.clone(), of.clone());
        let got = if o.0 == 0 && (r.0 == 0 || sound.is_some()) {
            cram::settle(&c.reference, &mut theirs, &ours, || Some(as_sam(&c.ours)))
        } else {
            // what a failed run leaves: a refusal of the port is looked at below
            let same = cram::settle(&c.reference, &mut theirs, &ours, || None);
            if same.is_err() && o.0 != 0 && o.0 == r.0 {
                match cram::settle_cut(&c.reference, &mut theirs, &ours, &as_sam(&c.ours)) {
                    Ok(()) => c.hit("cram output: cut by a failure, the records of the SAM output"),
                    Err(e) => println!("{args:?}: cut short: {e}"),
                }
            }
            Ok(same.unwrap_or_default())
        };
        (r.1, rf) = theirs;
        match got {
            Ok(stages) => {
                for s in &stages {
                    c.hit(s);
                }
                if !stages.is_empty()
                    && let Some(e) = sound
                {
                    c.hit("d17-mm-damage-meets-the-cram-writer");
                    r.2 = e;
                    if r.0 != 0 {
                        // C gave up there: what it said before is the start of the port's
                        let said: Vec<u8> =
                            r.2.split_inclusive(|&b| b == b'\n')
                                .filter(|l| !l.starts_with(b"samtools fixmate: Couldn't write to "))
                                .collect::<Vec<_>>()
                                .concat();
                        if o.2.starts_with(&said) {
                            c.hit("d17-mm-damage: C gives up, the port writes every record");
                            r.2.clone_from(&o.2);
                        }
                    }
                    r.0 = 0;
                }
                if stages.contains(&cram::BY_RECORDS) {
                    // (other blocks, so other sizes in the encoder's info messages)
                    let plain = |e: &[u8]| -> Vec<u8> {
                        e.split_inclusive(|&b| b == b'\n')
                            .filter(|l| !l.starts_with(b"[I::cram_"))
                            .collect::<Vec<_>>()
                            .concat()
                    };
                    r.2 = plain(&r.2);
                    o.2 = plain(&cram::off_ref_warnings(&o.2).0);
                    case(c, dir, &sam_args, stdin, &so, f);
                    // a number beyond 32 bits (ledger D5 (e)) gives other records: the port's
                    // CRAM holds those of its SAM output, which was judged just now
                    if f.long && !cfg!(feature = "model-win32-long") {
                        c.hit("d5-long-32-bit in cram output");
                        return;
                    }
                } else if !stages.is_empty() && args.contains(&"-M") {
                    // (the oracle of the MM trimming below reads SAM and BAM only)
                    case(c, dir, &sam_args, stdin, &so, f);
                }
            }
            Err(e) => {
                c.fail(format!("{args:?}: {e}"));
                kept(dir);
                return;
            }
        }
    }
    let of = of;
    let o = o;
    if is_ac && r.0 == 0 {
        // what the reference's run reached
        let mut texts: Vec<String> = vec![String::from_utf8_lossy(&r.1).into_owned()];
        texts.extend(
            rf.iter()
                .filter(|(k, _)| k.ends_with(".txt") || k.ends_with(".tsv"))
                .map(|(_, v)| String::from_utf8_lossy(v).into_owned()),
        );
        for t in &texts {
            for l in t.lines() {
                let w: Vec<&str> = l.split('\t').collect();
                let nz = |from: usize| {
                    w.iter()
                        .skip(from)
                        .any(|x| x.parse::<f64>().is_ok_and(|v| v != 0.0))
                };
                match w.first().copied() {
                    Some("FREADS") if nz(2) => c.hit("as-reads-counted"),
                    Some("FTCOORD" | "CTCOORD") if w.len() > 3 => c.hit("as-tcoord-listed"),
                    Some("FAMP") if nz(3) => c.hit("as-amp-status"),
                    Some("CREADS") if w.get(1) == Some(&"STDDEV") && nz(2) => {
                        c.hit("as-stddev-nonzero");
                    }
                    _ => {}
                }
                if w.len() >= 7 && w[6].parse::<u64>().is_ok_and(|v| v > 0) {
                    c.hit("ac-primer-counted");
                }
            }
        }
    }
    if is_md && r.0 == 0 {
        md_coverage(c, &r.1, &r.2, &rf);
    }
    if names_fastx(args) {
        c.hit("fastx-output-cases");
        c.hit(if r.0 == 0 {
            "fastx-output"
        } else {
            "fastx-output-failed"
        });
    }
    let oe = String::from_utf8_lossy(&o.2).into_owned();
    if o.0 == 0 && oe.contains("not yet ported") {
        c.fail(format!("{args:?}: 'not yet ported' with exit status 0"));
        kept(dir);
        return;
    }
    for (text, fact, stage) in refusals(f) {
        if o.0 == 1 && oe.contains(text) {
            // the read the refusal names must carry the property (where the stage is
            // about one read), and a defect that is a crash must have crashed
            let input = input_records(c, dir, args, stdin);
            let fa = fasta_lens(dir, args);
            let read_ok = match named_read(&oe) {
                Some(q) => match input.0.get(&q) {
                    Some(ws) => ws
                        .iter()
                        .map(|w| read_has(stage, w, &input.1, &fa))
                        .collect::<Option<Vec<bool>>>()
                        .is_none_or(|v| v.contains(&true)),
                    None => read_has(stage, &vec![String::new(); 11], &input.1, &fa).is_none(),
                },
                None => read_has(stage, &vec![String::new(); 11], &input.1, &fa).is_none(),
            };
            let crash_ok = !crash_required(stage) || crashed(r.0);
            if fact && read_ok && crash_ok && (r.0 != o.0 || r.1 != o.1 || r.2 != o.2) {
                c.hit(stage);
                let why = oe.lines().find(|l| l.contains("refused")).unwrap_or("");
                println!("{stage}: {args:?} (reference exit {}): {why}", r.0);
            } else {
                c.fail(format!(
                    "{args:?}: {stage} not explained (input fact {fact}, the named read has \
                     the property {read_ok}, crash as required {crash_ok}; reference exit {})\n{oe}",
                    r.0
                ));
                kept(dir);
            }
            return;
        }
    }
    if o.0 == 1 && oe.contains("; refused") && !oe.contains("not yet ported") {
        let known = oe.contains("cannot follow -u or -1");
        if known {
            c.hit("d4-depad-assert");
            return;
        }
        c.fail(format!(
            "{args:?}: a refusal the harness does not know\n{oe}"
        ));
        kept(dir);
        return;
    }
    // ledger D5 (e): a value beyond 32 bits; the model build compares it
    let same_now = |r: &Out, rf: &BTreeMap<String, Vec<u8>>| {
        r.0 == o.0
            && norm(&r.1).0 == norm(&o.1).0
            && cmp_err(&crlf_to_lf(&r.2), &o.2, args).is_ok()
            && rf.keys().eq(of.keys())
            && rf.iter().all(|(k, v)| {
                // an index of our own output differs in its offsets (D1, checked below)
                k.ends_with(".csi")
                    || k.ends_with(".bai")
                    || of.get(k).map(|w| norm(w)) == Some(norm(v))
            })
    };
    // ledger D5: a directory as an output, EACCES on Windows where Linux says EISDIR; put in
    // the port's words before any excuse looks at stderr
    let dir_d5 = |c: &mut Check, r: &mut Out| {
        let rs = String::from_utf8_lossy(&crlf_to_lf(&r.2)).into_owned();
        if rs.contains(": Permission denied") && oe.contains(": Is a directory") {
            c.hit("win32-directory-as-output");
            r.2 = rs
                .replace(": Permission denied", ": Is a directory")
                .into_bytes();
        }
    };
    dir_d5(c, &mut r);
    // the reference run again on other arguments, with every wording the first run got:
    // the program's own words, markdup's regex texts, the D5 directory texts, and the
    // command-line lines put back to what the case typed
    let rerun = |c: &mut Check, a: &[String]| -> (Out, BTreeMap<String, Vec<u8>>) {
        let ar: Vec<&str> = a.iter().map(String::as_str).collect();
        let mut r2 = run_in_stdin(&c.reference.clone(), dir, &ar, stdin);
        let mut rf2 = collect(dir);
        if is_md {
            md_fix(&mut r2, &mut rf2, &c.reference);
            let _ = md_temp_files(dir);
            if r2.0 == 1 && o.0 == 1 {
                let (x, hx) = md_regex_wording(&crlf_to_lf(&r2.2));
                if hx && md_regex_wording(&o.2).1 {
                    r2.2 = x;
                }
            }
        }
        if is_ac {
            ac_fix(&mut r2, &mut rf2, &c.reference, report_out);
        }
        r2.2 = unsubstitute(&crlf_to_lf(&r2.2), args, a);
        let mut theirs = (std::mem::take(&mut r2.1), std::mem::take(&mut rf2));
        let ours = (o.1.clone(), of.clone());
        let _ = cram::settle(&c.reference, &mut theirs, &ours, || None);
        (r2.1, rf2) = theirs;
        // (the text outputs; a CRAM holds the command line compressed, in its header)
        let text = |v: &[u8]| {
            if v.starts_with(b"CRAM") {
                v.to_vec()
            } else {
                unsubstitute(v, args, a)
            }
        };
        r2.1 = text(&r2.1);
        for v in rf2.values_mut() {
            *v = text(v);
        }
        dir_d5(c, &mut r2);
        let re0 = String::from_utf8_lossy(&r2.2).into_owned();
        let kept_lines: String = re0
            .lines()
            .filter(|l| {
                !(l.starts_with("samtools amplicon: unable to open file ")
                    && l.ends_with(": Permission denied"))
            })
            .map(|l| format!("{l}\n"))
            .collect();
        if is_ac && kept_lines.len() != re0.len() && kept_lines.as_bytes() == o.2.as_slice() {
            c.hit("win32-directory-as-bed");
            r2.2.clone_from(&o.2);
        }
        (r2, rf2)
    };
    // an option read by atoi beyond 32 bits: the reference run again with the value glibc's
    // atoi reads must give exactly what the port gives; always,
    // not only when the results differ: a port that read the value as Windows does would
    // otherwise pass the default build
    let mut used: Vec<String> = args.iter().map(|a| (*a).to_string()).collect();
    if !cfg!(feature = "model-win32-long")
        && let Some(a2) = linux_atoi_args(args)
    {
        (r, rf) = rerun(c, &a2);
        used = a2;
        if same_now(&r, &rf) {
            c.hit("d5-long-option-as-linux-reads-it");
        }
    }
    // ledger D13: with threads the reference's own run without them decides
    let mut unthreaded: Option<(Out, BTreeMap<String, Vec<u8>>)> = None;
    if has_threads(args) && !same_now(&r, &rf) {
        let ur: Vec<&str> = used.iter().map(String::as_str).collect();
        let a3 = without_threads(&ur);
        let (r3, rf3) = rerun(c, &a3);
        if same_now(&r3, &rf3) {
            c.hit("threads-change-reference");
            r = r3;
            rf = rf3;
        } else {
            unthreaded = Some((r3, rf3));
        }
    }
    // ledger D17 (MM trimming fixed): checked against the reference's own result on an
    // equivalent input that samtools 1.25 trims right, also when the port gives 1.25's
    // bytes
    if args.first() == Some(&"fixmate")
        && args.contains(&"-M")
        && cram::as_sam_args(args).is_none()
        && (!same_now(&r, &rf) || (r.0 == 0 && o.0 == 0))
    {
        match fixmate_mm_oracle(c, dir, args, stdin, &r, &rf, &o, &of) {
            Ok(undefined) => {
                c.hit("d17-fixmate-mm-trim-fixed");
                if undefined {
                    c.hit("d17-direct-run-undefined");
                }
                return;
            }
            Err(e) if e.starts_with("no record with an MM shape") => {}
            Err(e) => {
                c.fail(format!("{args:?}: d17-fixmate-mm-trim-fixed: {e}"));
                kept(dir);
                return;
            }
        }
    }
    // only what the difference can change may differ
    for (fact, ties, stage) in [
        (f.long, false, "d5-long-32-bit"),
        (f.sort_ties, true, "d5-qsort-ties"),
    ] {
        if fact && !cfg!(feature = "model-win32-long") && !same_now(&r, &rf) {
            // fix B: the excuses blank SAM fields and statistics; FASTQ / FASTA text has no
            // fields to blank, so such a case is counted, not compared (the same command
            // with SAM output is compared under the excuse in the other cases)
            if names_fastx(args) {
                c.hit("d5-excuse-on-fastx-output");
                return;
            }
            let input = input_records(c, dir, args, stdin);
            let mut res = match excuse_kind(args, ties) {
                Some(k) => explained(c, k, args, &input, &r, &rf, &o, &of),
                None => Err("no excuse of this kind for the command".into()),
            };
            // with threads: the reference's run without them (D13) under the same excuse
            if res.is_err()
                && let (Some((r3, rf3)), Some(k)) = (&unthreaded, excuse_kind(args, ties))
                && explained(c, k, args, &input, r3, rf3, &o, &of).is_ok()
            {
                c.hit("threads-change-reference");
                res = Ok(());
            }
            match res {
                Ok(()) => c.hit(stage),
                Err(e) => {
                    c.fail(format!(
                        "{args:?}: {stage} does not explain the difference: {e}"
                    ));
                    kept(dir);
                }
            }
            return;
        }
    }
    let mut ok = true;
    let mut why = String::new();
    if r.0 != o.0 {
        ok = false;
        why.push_str(&format!("exit ref {} ours {}\n", r.0, o.0));
    }
    let ((ro, rn), (oo, on)) = (norm(&r.1), norm(&o.1));
    if rn != on {
        ok = false;
        why.push_str(&format!("added @PG lines: ref {rn} ours {on}\n"));
    } else if rn > 0 {
        c.hit("d2-pg-line");
    }
    if ro != oo {
        ok = false;
        let (a, b) = (lines(&ro), lines(&oo));
        let k = a
            .iter()
            .zip(&b)
            .position(|(x, y)| x != y)
            .unwrap_or(a.len().min(b.len()));
        why.push_str(&format!(
            "stdout differs at line {} (ref {} lines, ours {})\n ref : {}\n ours: {}\n",
            k + 1,
            a.len(),
            b.len(),
            String::from_utf8_lossy(a.get(k).copied().unwrap_or(b"")),
            String::from_utf8_lossy(b.get(k).copied().unwrap_or(b""))
        ));
    }
    // (a directory as an output: put in the port's words above, `dir_d5`)
    let rerr = crlf_to_lf(&r.2);
    if let Err(e) = cmp_err(&rerr, &o.2, args) {
        ok = false;
        why.push_str(&e);
    }
    let keys: std::collections::BTreeSet<&String> = rf.keys().chain(of.keys()).collect();
    for k in keys {
        let (a, b) = (rf.get(k), of.get(k));
        match (a, b) {
            (Some(x), Some(y)) => {
                if k.ends_with(".csi") || k.ends_with(".bai") {
                    // our index of our own BGZF file differs in its compressed offsets (D1):
                    // it must be the index the reference builds from our output file
                    let base = &k[..k.len() - 4];
                    // (D1 ended for libdeflate outputs): with the data file
                    // the reference's byte for byte, the index must be its index too
                    if o.0 == 0 && rf.contains_key(base) && rf.get(base) == of.get(base) {
                        if x == y {
                            c.hit("index-same-as-reference");
                        } else {
                            ok = false;
                            why.push_str(&format!("index {k} differs from the reference's\n"));
                        }
                        continue;
                    }
                    if o.0 != 0 {
                        // a failed run saves the index of what it wrote (an unsorted output
                        // the reference cannot index either): both must have saved one
                        c.hit("index-of-a-failed-run-saved-by-both");
                        continue;
                    }
                    match of.get(base) {
                        Some(ours) => {
                            let chk = tempfile::tempdir().expect("tmp");
                            std::fs::write(chk.path().join("o.bam"), ours).expect("o");
                            let flag = if k.ends_with(".bai") { "-b" } else { "-c" };
                            let ix = run_in(
                                &c.reference,
                                chk.path(),
                                &["index", flag, "-o", "o.idx", "o.bam"],
                                None,
                            );
                            let want = std::fs::read(chk.path().join("o.idx")).unwrap_or_default();
                            if ix.0 == 0 && inflate_bgzf(&want) == inflate_bgzf(y) {
                                c.hit("index-equals-the-references-of-our-output");
                            } else {
                                ok = false;
                                why.push_str(&format!(
                                    "index {k} is not the reference's index of our output\n"
                                ));
                            }
                        }
                        None => {
                            ok = false;
                            why.push_str(&format!("index {k} without its file\n"));
                        }
                    }
                    let _ = x;
                    continue;
                }
                let (xn, xc) = norm(x);
                let (yn, yc) = norm(y);
                if xn != yn || xc != yc {
                    ok = false;
                    why.push_str(&format!("output file {k} differs\n"));
                }
            }
            _ => {
                ok = false;
                why.push_str(&format!(
                    "output file {k}: ref {} ours {}\n",
                    a.is_some(),
                    b.is_some()
                ));
            }
        }
    }
    if ok {
        if r.0 == 0 {
            c.hit("ran-to-the-end");
        }
    } else {
        c.fail(format!("{args:?}\n{why}"));
        kept(dir);
    }
}

// ---------------------------------------------------------------- inputs

const ACGT: &[u8] = b"ACGT";

fn rand_seq(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| ACGT[r.below(4) as usize]).collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// A reference: names and sequences.
struct Genome {
    names: Vec<String>,
    seqs: Vec<Vec<u8>>,
}

fn rand_genome(r: &mut Rng) -> Genome {
    let n = 1 + r.below(3) as usize;
    let names: Vec<String> = (0..n).map(|i| format!("c{}", i + 1)).collect();
    let seqs = names
        .iter()
        .map(|_| {
            let l = 120 + r.below(300) as usize;
            let mut s = rand_seq(r, l);
            for _ in 0..r.below(3) {
                let p = r.below(s.len() as u64) as usize;
                s[p] = b'N';
            }
            if r.chance(20) {
                // a lower-case stretch
                let p = r.below(s.len() as u64) as usize;
                for c in s.iter_mut().skip(p).take(15) {
                    c.make_ascii_lowercase();
                }
            }
            s
        })
        .collect();
    Genome { names, seqs }
}

fn fasta_text(g: &Genome, skip: Option<usize>, width: usize) -> String {
    let mut s = String::new();
    for (i, (n, q)) in g.names.iter().zip(&g.seqs).enumerate() {
        if Some(i) == skip {
            continue;
        }
        s.push('>');
        s.push_str(n);
        s.push('\n');
        for ch in q.chunks(width) {
            s.push_str(&String::from_utf8_lossy(ch));
            s.push('\n');
        }
    }
    s
}

fn sq_lines(g: &Genome) -> String {
    g.names
        .iter()
        .zip(&g.seqs)
        .map(|(n, s)| format!("@SQ\tSN:{n}\tLN:{}\n", s.len()))
        .collect()
}

/// A SAM record.
#[derive(Clone)]
struct Rec {
    qname: String,
    flag: u32,
    rname: String,
    pos: i64,
    mapq: u32,
    cigar: String,
    rnext: String,
    pnext: i64,
    tlen: i64,
    seq: Vec<u8>,
    qual: Vec<u8>,
    tags: Vec<String>,
}

impl Rec {
    fn line(&self) -> String {
        let mut s = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.qname,
            self.flag,
            self.rname,
            self.pos,
            self.mapq,
            if self.cigar.is_empty() {
                "*"
            } else {
                &self.cigar
            },
            self.rnext,
            self.pnext,
            self.tlen,
            if self.seq.is_empty() {
                "*".to_string()
            } else {
                String::from_utf8_lossy(&self.seq).into_owned()
            },
            if self.qual.is_empty() || self.seq.is_empty() {
                "*".to_string()
            } else {
                String::from_utf8_lossy(&self.qual).into_owned()
            }
        );
        for t in &self.tags {
            s.push('\t');
            s.push_str(t);
        }
        s.push('\n');
        s
    }
}

fn quals(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b'!' + r.below(45) as u8).collect()
}

/// A CIGAR over `qlen` query bases: (CIGAR, reference length). `ops` are the operations
/// that may appear between matches.
fn rand_cigar(r: &mut Rng, qlen: usize, ops: &[u8], clips: bool) -> (String, usize) {
    let mut s = String::new();
    let mut rlen = 0;
    let mut left = qlen;
    if clips && r.chance(25) {
        s.push_str(&format!("{}H", 1 + r.below(5)));
    }
    if clips && r.chance(25) && left > 4 {
        let k = 1 + r.below(3) as usize;
        s.push_str(&format!("{k}S"));
        left -= k;
    }
    let tail_s = if clips && r.chance(25) && left > 4 {
        let k = 1 + r.below(3) as usize;
        left -= k;
        k
    } else {
        0
    };
    while left > 0 {
        let m = (1 + r.below(left as u64 + 1) as usize).min(left);
        s.push_str(&format!("{m}M"));
        rlen += m;
        left -= m;
        if left > 1 && !ops.is_empty() && r.chance(40) {
            let op = ops[r.below(ops.len() as u64) as usize];
            let k = 1 + r.below(3) as usize;
            match op {
                b'I' => {
                    let k = k.min(left - 1);
                    s.push_str(&format!("{k}I"));
                    left -= k;
                }
                b'D' | b'N' => {
                    s.push_str(&format!("{k}{}", op as char));
                    rlen += k;
                }
                b'P' => s.push_str(&format!("{k}P")),
                b'=' | b'X' => {
                    let k = k.min(left - 1);
                    s.push_str(&format!("{k}{}", op as char));
                    rlen += k;
                    left -= k;
                }
                _ => {}
            }
        }
    }
    if tail_s > 0 {
        s.push_str(&format!("{tail_s}S"));
    }
    if clips && r.chance(20) {
        s.push_str(&format!("{}H", 1 + r.below(5)));
    }
    (s, rlen)
}

/// Base modification tags for a read: (MM, ML values, facts: whether they are broken).
fn mod_tags(r: &mut Rng, seq: &[u8], rev: bool) -> (String, Vec<u8>, bool, bool) {
    let orig = if rev { revcomp(seq) } else { seq.to_vec() };
    let mut mm = String::from("MM:Z:");
    let mut ml = Vec::new();
    let mut broken = false;
    // modifications without positions (first, middle or last group; review,
    // item 1: C copies ML values from behind the array for them)
    let groups = 1 + r.below(3);
    for _ in 0..groups {
        let no_positions = r.chance(25);
        let base = r.pick(&["C", "C", "A", "T", "G", "N", "U"]).as_bytes()[0];
        let count = match base {
            b'N' => orig.len(),
            // U counts the T bases (seq_nt16_table)
            b'U' => orig.iter().filter(|&&c| c == b'T').count(),
            _ => orig.iter().filter(|&&c| c == base).count(),
        };
        // ChEBI codes, some beyond the 31 bits htslib reads (then not valid: C's trimming)
        let codes = r.pick(&[
            "m",
            "h",
            "mh",
            "17596",
            "a",
            "o",
            "m",
            "2147483647",
            "2147483648",
            "99999999999",
        ]);
        if codes.len() > 9 && codes > "2147483647" {
            broken = true;
        }
        let stride = if codes.starts_with(|c: char| c.is_ascii_digit()) {
            1
        } else {
            codes.len()
        };
        let marker = r.pick(&["", "", ".", "?"]);
        let strand = if r.chance(85) { '+' } else { '-' };
        // deltas within the count of the base, or beyond it now and then
        let mut deltas = Vec::new();
        let mut used = 0usize;
        let over = !no_positions && r.chance(10);
        while !no_positions && (used < count || over) && deltas.len() < 6 && r.chance(80) {
            // (multi-digit skips now and then)
            let d = if r.chance(15) {
                r.below(14) as usize
            } else {
                r.below(4) as usize
            };
            if !over && used + d + 1 > count {
                break;
            }
            used += d + 1;
            deltas.push(d);
        }
        if over && used > count {
            broken = true;
        }
        // valid: trimmed as the specification means since the MM trimming fix (checked by
        // the oracle `fixmate_mm_oracle`, not excused as broken)
        let _ = no_positions;
        mm.push(base as char);
        mm.push(strand);
        mm.push_str(codes);
        mm.push_str(marker);
        for d in &deltas {
            mm.push(',');
            if r.chance(3) {
                // strtol takes a sign and white space; htslib does not
                mm.push(r.pick(&["+", " ", "-"]).as_bytes()[0] as char);
                broken = true;
            }
            if r.chance(6) {
                // leading zeros: valid; C keeps the text where it copies the skip
                mm.push_str(r.pick(&["0", "00"]));
            }
            mm.push_str(&d.to_string());
        }
        if r.chance(95) {
            mm.push(';');
        } else {
            broken = true;
        }
        for _ in 0..deltas.len() * stride {
            ml.push(r.below(256) as u8);
        }
    }
    if r.chance(8) {
        // ML entries short or long
        if r.chance(50) {
            ml.pop();
        } else {
            ml.push(7);
        }
        broken = true;
    }
    let mut long = false;
    if r.chance(2) {
        // a value beyond 32 bits
        mm = "MM:Z:C+m,4294967297;".to_string();
        broken = true;
        long = true;
    }
    (mm, ml, broken, long)
}

fn ml_tag(ml: &[u8], typ: &str) -> String {
    let mut s = format!("ML:B:{typ}");
    for v in ml {
        s.push_str(&format!(",{v}"));
    }
    s
}

/// A name-grouped input for `fixmate` (with its facts).
fn fixmate_sam(r: &mut Rng, g: &Genome, f: &mut Facts, big: bool) -> String {
    let mut s = String::new();
    let so = r.pick(&["queryname", "unsorted", "", "", "coordinate"]);
    if !so.is_empty() {
        s.push_str(&format!("@HD\tVN:1.6\tSO:{so}\n"));
    }
    s.push_str(&sq_lines(g));
    if big {
        s.push_str("@SQ\tSN:big\tLN:3000000000\n");
    }
    if r.chance(30) {
        s.push_str("@RG\tID:rg1\tSM:x\tLB:l1\n");
    }
    if r.chance(15) {
        s.push_str("@PG\tID:bwa\tPN:bwa\n");
    }
    let n = 4 + r.below(30);
    let mut recs: Vec<Vec<Rec>> = Vec::new();
    for t in 0..n {
        let name = format!("t{t:03}");
        let nprim = match r.below(100) {
            0..=19 => 1,
            20..=92 => 2,
            _ => 3,
        };
        let mut tmpl: Vec<Rec> = Vec::new();
        let mods = r.chance(25);
        for p in 0..nprim {
            let mapped = r.chance(85);
            let ti = r.below(g.names.len() as u64) as usize;
            let qlen = 8 + r.below(30) as usize;
            let (mut cigar, rlen) = rand_cigar(r, qlen, b"IDN", true);
            let past = r.chance(5);
            let mut pos = if past {
                g.seqs[ti].len() as i64 - r.below(10) as i64
            } else {
                1 + r.below(g.seqs[ti].len().saturating_sub(rlen).max(1) as u64) as i64
            };
            let mut rname = g.names[ti].clone();
            if big && r.chance(30) {
                rname = "big".into();
                pos = 2_500_000_000 + r.below(1000) as i64;
            }
            let mut flag: u32 = 0;
            if nprim > 1 || r.chance(30) {
                flag |= 1;
            }
            flag |= match p {
                0 => 64,
                1 => 128,
                _ => *[0u32, 64, 128, 192].get(r.below(4) as usize).expect("f"),
            };
            if r.chance(5) {
                flag ^= 192;
            }
            if r.chance(45) {
                flag |= 16;
            }
            for (bit, pct) in [(2u32, 40), (32, 30), (8, 10), (1024, 5), (512, 5)] {
                if r.chance(pct) {
                    flag |= bit;
                }
            }
            if !mapped {
                flag |= 4;
                if r.chance(60) {
                    cigar.clear();
                }
                if r.chance(50) {
                    rname = "*".into();
                    pos = 0;
                }
            } else if r.chance(2) {
                // mapped, but no reference: C asserts in plausibly_properly_paired
                rname = "*".into();
                f.mapped_no_ref = true;
            }
            let seq_star = r.chance(4);
            let mut seq = if seq_star {
                Vec::new()
            } else {
                rand_seq(r, qlen)
            };
            if mods && !seq.is_empty() && r.chance(15) {
                // N bases (an N entry counts every base, samtools 1.25 the N bases only)
                for _ in 0..=r.below(3) {
                    let i = r.below(seq.len() as u64) as usize;
                    seq[i] = b'N';
                }
            }
            if seq_star && !cigar.is_empty() {
                f.seq_star = true;
            }
            let mut tags = Vec::new();
            for (t, pct) in [
                ("MQ:i:7", 15),
                ("MC:Z:3M", 15),
                ("ct:Z:old", 10),
                ("ms:i:1", 10),
                ("XX:Z:keep", 20),
                ("NM:i:0", 10),
            ] {
                if r.chance(pct) {
                    tags.push(t.to_string());
                }
            }
            let qual = quals(r, qlen);
            let mut rec = Rec {
                qname: name.clone(),
                flag,
                rname: rname.clone(),
                pos,
                mapq: if r.chance(5) { 255 } else { r.below(61) as u32 },
                cigar,
                rnext: r.pick(&["*", "=", "c1"]).to_string(),
                pnext: r.below(200) as i64,
                tlen: r.below(400) as i64 - 200,
                seq: seq.clone(),
                qual,
                tags,
            };
            if !g.names.iter().any(|n| *n == rec.rnext) && rec.rnext != "*" && rec.rnext != "=" {
                rec.rnext = "*".into();
            }
            if mods && !seq.is_empty() {
                let (mm, ml, broken, long) = mod_tags(r, &seq, flag & 16 != 0);
                f.long |= long;
                rec.tags.push(if r.chance(10) {
                    mm.replacen("MM", "Mm", 1)
                } else {
                    mm
                });
                if !ml.is_empty() || r.chance(50) {
                    let t = if r.chance(5) { "S" } else { "C" };
                    rec.tags.push(ml_tag(&ml, t));
                }
                if r.chance(30) {
                    rec.tags.push(format!("MN:i:{}", seq.len()));
                }
                if broken {
                    f.mods_broken = true;
                }
            }
            // supplementary / secondary alignments of this read
            if mapped && r.chance(30) {
                let mut sup = rec.clone();
                let supp = r.chance(70);
                // the supplementary's strand independent of the primary's
                let srev = if r.chance(50) { 16 } else { 0 };
                sup.flag = (flag & (1 | 64 | 128)) | srev | if supp { 2048 } else { 256 };
                let sl = rec.seq.len();
                if sl > 6 && supp {
                    // clips at the 5' and 3' ends of the original read, up to 12 bases (so
                    // that a reprinted skip reaches two digits)
                    let lim = (sl / 3).clamp(1, 13) as u64;
                    let a = r.below(lim) as usize;
                    let b = r.below(lim) as usize;
                    let keep = sl - a - b;
                    // hard clips (SEQ cut) or soft clips (SEQ kept) at each end
                    let (ha, hb) = (r.chance(80), r.chance(80));
                    let prev = flag & 16 != 0;
                    let o_seq = if prev {
                        revcomp(&rec.seq)
                    } else {
                        rec.seq.clone()
                    };
                    let mut o_qual = rec.qual.clone();
                    if prev {
                        o_qual.reverse();
                    }
                    let from = if ha { a } else { 0 };
                    let to = if hb { sl - b } else { sl };
                    let (mut s, mut q) = (o_seq[from..to].to_vec(), o_qual[from..to].to_vec());
                    // CIGAR in stored order: the 5' end first on the forward strand
                    let ends = if srev != 0 {
                        s = revcomp(&s);
                        q.reverse();
                        [(b, hb), (a, ha)]
                    } else {
                        [(a, ha), (b, hb)]
                    };
                    let mut cg = String::new();
                    if ends[0].0 > 0 {
                        cg.push_str(&format!(
                            "{}{}",
                            ends[0].0,
                            if ends[0].1 { 'H' } else { 'S' }
                        ));
                    }
                    cg.push_str(&format!("{keep}M"));
                    if ends[1].0 > 0 {
                        cg.push_str(&format!(
                            "{}{}",
                            ends[1].0,
                            if ends[1].1 { 'H' } else { 'S' }
                        ));
                    }
                    sup.cigar = cg;
                    sup.seq = s;
                    sup.qual = q;
                    // MN as it was, the primary's length, or none
                    sup.tags.retain(|t| !t.starts_with("MN"));
                    match r.below(4) {
                        0 => sup.tags.push(format!("MN:i:{sl}")),
                        1 => sup.tags.push(format!("MN:i:{}", sup.seq.len())),
                        2 => {
                            // MN first or anywhere before the last tag, others after it
                            // (samtools 1.25 writes the record damaged; fixed, ledger D17)
                            let at = if r.chance(50) {
                                0
                            } else {
                                r.below(sup.tags.len() as u64 + 1) as usize
                            };
                            sup.tags.insert(at, format!("MN:i:{sl}"));
                            sup.tags.push("YY:Z:after".into());
                        }
                        _ => {}
                    }
                    if r.chance(10) {
                        sup.tags.push("MN:Z:x".into());
                    }
                } else if sl == 0 {
                    sup.cigar = String::new();
                } else if (srev != 0) != (flag & 16 != 0) {
                    // the other strand: SEQ and QUAL turned
                    sup.seq = revcomp(&sup.seq);
                    sup.qual.reverse();
                }
                // a base-modification tag twice (not valid: SAM allows a tag once; C's
                // trimming, compared directly)
                if mods
                    && r.chance(5)
                    && let Some(t) = sup
                        .tags
                        .iter()
                        .find(|t| {
                            t.starts_with("MM:") || t.starts_with("Mm:") || t.starts_with("ML:")
                        })
                        .cloned()
                {
                    let at = r.below(sup.tags.len() as u64 + 1) as usize;
                    sup.tags.insert(at, t);
                    f.mods_broken = true;
                }
                sup.pos = 1 + r.below(50) as i64;
                if sup.rname == "*" || sup.rname == "big" {
                    sup.rname.clone_from(&g.names[0]);
                }
                tmpl.push(sup);
            }
            tmpl.push(rec);
        }
        // the order inside a template
        for i in (1..tmpl.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            tmpl.swap(i, j);
        }
        recs.push(tmpl);
    }
    if r.chance(10) && recs.len() > 2 {
        // a template split in two (the input is not grouped)
        let last = recs.len() - 1;
        if let Some(x) = recs[0].pop() {
            recs[last].push(x);
        }
    }
    for t in &recs {
        for x in t {
            s.push_str(&x.line());
        }
    }
    s
}

/// An input for `calmd`, mostly in position order.
fn calmd_sam(r: &mut Rng, g: &Genome, f: &mut Facts) -> String {
    let mut s = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    s.push_str(&sq_lines(g));
    s.push_str("@RG\tID:g1\tSM:s\n");
    let n = 5 + r.below(40);
    let mut recs: Vec<(usize, i64, Rec)> = Vec::new();
    for i in 0..n {
        let ti = r.below(g.names.len() as u64) as usize;
        let rs = &g.seqs[ti];
        let qlen = 6 + r.below(30) as usize;
        let (cigar, rlen) = rand_cigar(r, qlen, b"IDN=XP", true);
        let past = r.chance(6);
        let pos0 = if past {
            f.past_end = true;
            rs.len().saturating_sub(r.below(8) as usize)
        } else {
            r.below(rs.len().saturating_sub(rlen).max(1) as u64) as usize
        };
        // the read's bases from the reference, with mismatches, Ns and '='
        let mut seq = Vec::new();
        for k in 0..qlen {
            let b = rs
                .get(pos0 + k)
                .copied()
                .unwrap_or(b'A')
                .to_ascii_uppercase();
            let b = match r.below(100) {
                0..=7 => ACGT[r.below(4) as usize],
                8 => b'N',
                9 => b'=',
                _ => b,
            };
            seq.push(if b == b'N' && r.chance(50) { b'A' } else { b });
        }
        let mut flag = if r.chance(40) { 16 } else { 0 };
        if r.chance(8) {
            flag |= 4;
        }
        let seq_star = r.chance(5);
        if seq_star {
            f.seq_star = true;
        }
        let mut tags = Vec::new();
        match r.below(8) {
            0 => tags.push("MD:Z:0A0".into()),
            1 => tags.push(format!("MD:Z:{qlen}")),
            2 => tags.push("MD:i:5".into()),
            3 => tags.push("MD:Z:3a1".into()),
            _ => {}
        }
        match r.below(8) {
            0 => tags.push("NM:i:0".into()),
            1 => tags.push("NM:i:3".into()),
            2 => tags.push("NM:Z:3".into()),
            3 => tags.push("NM:f:1.5".into()),
            _ => {}
        }
        if r.chance(15) {
            tags.push("RG:Z:g1".into());
        } else if r.chance(5) {
            tags.push(
                r.pick(&["RG:i:1", "RG:A:x", "RG:B:c,1,2", "RG:f:2.5", "RG:H:1F"])
                    .to_string(),
            );
            f.rg_odd = true;
        }
        if r.chance(10) && !seq_star {
            let l = if r.chance(80) { qlen } else { qlen + 1 };
            let v: String = (0..l).map(|_| (b'@' + r.below(20) as u8) as char).collect();
            let zq_first = r.chance(30);
            if zq_first {
                tags.push(format!("ZQ:Z:{v}"));
                tags.push(format!("BQ:Z:{v}"));
                f.bq_zq = true;
            } else {
                tags.push(format!("BQ:Z:{v}"));
                if r.chance(30) {
                    tags.push(format!("ZQ:Z:{v}"));
                }
            }
        }
        if r.chance(20) {
            tags.push("XA:Z:last".into());
        }
        let rec = Rec {
            qname: format!("r{i:03}"),
            flag,
            rname: g.names[ti].clone(),
            pos: pos0 as i64 + 1,
            mapq: r.below(61) as u32,
            cigar: if flag & 4 != 0 && r.chance(50) {
                String::new()
            } else {
                cigar
            },
            rnext: "*".into(),
            pnext: 0,
            tlen: 0,
            seq: if seq_star { Vec::new() } else { seq },
            qual: if r.chance(5) {
                Vec::new()
            } else {
                quals(r, qlen)
            },
            tags,
        };
        recs.push((ti, pos0 as i64, rec));
    }
    if r.chance(80) {
        recs.sort_by_key(|(t, p, _)| (*t, *p));
    }
    for (_, _, x) in &recs {
        s.push_str(&x.line());
    }
    s
}

/// A padded reference and padded reads for `depad`: (SAM, FASTA of the padded references).
fn depad_inputs(r: &mut Rng, f: &mut Facts) -> (String, String) {
    let nref = 1 + r.below(2) as usize;
    let mut s = String::from("@HD\tVN:1.4\tSO:unsorted\n");
    let mut fa = String::new();
    let mut refs: Vec<(String, Vec<u8>)> = Vec::new();
    for i in 0..nref {
        let mut p = Vec::new();
        let len = 30 + r.below(60) as usize;
        while p.len() < len {
            if r.chance(15) && !p.is_empty() {
                for _ in 0..=r.below(3) {
                    p.push(if r.chance(70) { b'*' } else { b'-' });
                }
            } else {
                p.push(ACGT[r.below(4) as usize]);
            }
        }
        let name = format!("p{}", i + 1);
        s.push_str(&format!("@SQ\tSN:{name}\tLN:{}\n", p.len()));
        let mut ftxt = p.clone();
        if r.chance(3) {
            // an invalid character in the FASTA
            let k = r.below(ftxt.len() as u64) as usize;
            ftxt[k] = b'=';
        }
        fa.push_str(&format!(">{name}\n{}\n", String::from_utf8_lossy(&ftxt)));
        refs.push((name, p));
    }
    // at most one kind of read samtools 1.25 has no defined result for, in a quarter of
    // the files: 1 past the end, 2 clips only, 3 SEQ *, 4 a mate past the end
    let bad = if r.chance(25) { 1 + r.below(4) } else { 0 };
    let mut lines = Vec::new();
    for (ri, (name, p)) in refs.iter().enumerate() {
        if r.chance(50) {
            // the embedded reference: bases as M, pads as D
            let mut cg = String::new();
            let mut run = (b' ', 0usize);
            let mut seq = Vec::new();
            for &c in p {
                let op = if c == b'*' || c == b'-' { b'D' } else { b'M' };
                if op == b'M' {
                    seq.push(c);
                }
                if op == run.0 {
                    run.1 += 1;
                } else {
                    if run.1 > 0 {
                        cg.push_str(&format!("{}{}", run.1, run.0 as char));
                    }
                    run = (op, 1);
                }
            }
            cg.push_str(&format!("{}{}", run.1, run.0 as char));
            lines.push(
                Rec {
                    qname: name.clone(),
                    flag: 0,
                    rname: name.clone(),
                    pos: 1,
                    mapq: 0,
                    cigar: cg,
                    rnext: "*".into(),
                    pnext: 0,
                    tlen: 0,
                    seq: seq.clone(),
                    qual: Vec::new(),
                    tags: vec![],
                }
                .line(),
            );
        }
        for k in 0..2 + r.below(8) {
            let start = r.below(p.len() as u64 - 3) as usize;
            let mut len = 3 + r.below(25) as usize;
            if start + len > p.len() {
                if bad == 1 && r.chance(30) {
                    f.past_end = true;
                } else {
                    len = p.len() - start;
                }
            }
            let mut cols = Vec::new();
            for c in start..start + len {
                let pad = p.get(c).is_none_or(|&x| x == b'*' || x == b'-');
                let base = if pad { r.chance(50) } else { r.chance(90) };
                cols.push(base);
            }
            cols[0] = true;
            let l = cols.len();
            cols[l - 1] = true;
            let mut cg = String::new();
            let mut seq = Vec::new();
            let mut i = 0;
            if r.chance(10) {
                cg.push_str("2H");
            }
            let sclip = if r.chance(15) { 2 } else { 0 };
            if sclip > 0 {
                cg.push_str("2S");
                seq.extend_from_slice(b"GG");
            }
            while i < l {
                let b = cols[i];
                let mut j = i;
                while j < l && cols[j] == b {
                    j += 1;
                }
                cg.push_str(&format!("{}{}", j - i, if b { 'M' } else { 'D' }));
                if b {
                    seq.extend((i..j).map(|_| ACGT[r.below(4) as usize]));
                }
                i = j;
            }
            if r.chance(10) {
                cg.push_str("3S");
                seq.extend_from_slice(b"TTT");
            }
            if r.chance(4) {
                cg = cg.replacen('D', "N", 1);
            }
            if r.chance(3) {
                cg.push_str("1I");
                seq.push(b'A');
            }
            if bad == 2 && r.chance(20) {
                // only clips
                cg = "4S".into();
                seq = b"ACGT".to_vec();
                f.soft_only = true;
            }
            let mut flag = 0u32;
            let (mut rnext, mut pnext) = ("*".to_string(), 0i64);
            if r.chance(50) {
                flag |= 1 | 64;
                let other = r.below(refs.len() as u64) as usize;
                let ol = refs[other].1.len();
                rnext = if other == ri {
                    "=".into()
                } else {
                    refs[other].0.clone()
                };
                pnext = 1 + r.below(ol as u64) as i64;
                if bad == 4 && r.chance(30) {
                    pnext = ol as i64 + 1 + r.below(3) as i64;
                    f.past_end = true;
                }
            }
            if r.chance(10) {
                flag |= 4;
            }
            let seq_star = bad == 3 && r.chance(20);
            if seq_star {
                f.seq_star = true;
            }
            lines.push(
                Rec {
                    qname: format!("{name}r{k}"),
                    flag,
                    rname: name.clone(),
                    pos: start as i64 + 1,
                    mapq: 30,
                    cigar: cg,
                    rnext,
                    pnext,
                    tlen: 0,
                    seq: if seq_star { Vec::new() } else { seq },
                    qual: Vec::new(),
                    tags: if r.chance(20) {
                        vec!["XT:Z:x".into()]
                    } else {
                        vec![]
                    },
                }
                .line(),
            );
        }
    }
    if r.chance(50) {
        // in position order (the embedded reference, at POS 1, stays first): the depadded
        // output can then be indexed (--write-index)
        lines.sort_by_key(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[2].to_string(), f[3].parse::<i64>().unwrap_or(0))
        });
    } else if r.chance(10) && lines.len() > 1 {
        // the embedded reference after the reads
        let x = lines.remove(0);
        lines.push(x);
    }
    for l in lines {
        s.push_str(&l);
    }
    (s, fa)
}

/// A coordinate-ordered input with duplicates for `rmdup`.
fn rmdup_sam(r: &mut Rng, g: &Genome, f: &mut Facts) -> String {
    let mut s = String::new();
    s.push_str(&sq_lines(g));
    s.push_str("@RG\tID:g1\tLB:libA\n@RG\tID:g2\tLB:libB\n@RG\tID:g3\tLB:libA\n@RG\tID:g4\tSM:x\n");
    let rg = |r: &mut Rng| -> Option<&'static str> {
        match r.below(10) {
            0..=2 => Some("RG:Z:g1"),
            3 => Some("RG:Z:g2"),
            4 => Some("RG:Z:g3"),
            5 => Some("RG:Z:g4"),
            6 => Some(r.pick(&["RG:Z:none", "RG:i:1"])),
            _ => None,
        }
    };
    let mut recs: Vec<Rec> = Vec::new();
    let mut n = 0;
    for _ in 0..3 + r.below(15) {
        let ti = r.below(g.names.len() as u64) as usize;
        let len = g.seqs[ti].len() as i64;
        let pos = 1 + r.below(len as u64 - 40) as i64;
        let rl = 10 + r.below(15) as i64;
        let mut isize = 20 + r.below(80) as i64;
        if r.chance(2) {
            isize += 1 << 32;
            f.long = true;
        }
        let copies = 1 + r.below(4);
        let paired = r.chance(70);
        let rev = r.chance(40);
        for _ in 0..copies {
            n += 1;
            let name = format!("q{n:03}");
            let mut tags = Vec::new();
            if let Some(t) = rg(r) {
                tags.push(t.to_string());
            }
            let seq = rand_seq(r, rl as usize);
            if paired {
                let mpos = pos + isize - rl;
                let mate_unmapped = r.chance(8);
                let other_chrom = g.names.len() > 1 && r.chance(8);
                let mut fl = 1 | 2 | 64 | if rev { 16 } else { 32 };
                if mate_unmapped {
                    fl |= 8;
                }
                recs.push(Rec {
                    qname: name.clone(),
                    flag: fl,
                    rname: g.names[ti].clone(),
                    pos,
                    mapq: 40,
                    cigar: format!("{rl}M"),
                    rnext: if other_chrom {
                        g.names[(ti + 1) % g.names.len()].clone()
                    } else {
                        "=".into()
                    },
                    pnext: mpos.max(1),
                    tlen: isize,
                    seq: seq.clone(),
                    qual: quals(r, rl as usize),
                    tags: tags.clone(),
                });
                if !mate_unmapped && !other_chrom && mpos >= 1 && r.chance(95) {
                    recs.push(Rec {
                        qname: name,
                        flag: 1 | 2 | 128 | if rev { 32 } else { 16 },
                        rname: g.names[ti].clone(),
                        pos: mpos,
                        mapq: 40,
                        cigar: format!("{rl}M"),
                        rnext: "=".into(),
                        pnext: pos,
                        tlen: -isize,
                        seq: rand_seq(r, rl as usize),
                        qual: quals(r, rl as usize),
                        tags,
                    });
                }
            } else {
                // single reads: reverse duplicates share their end, not their start
                let (p2, cg) = if rev && r.chance(50) {
                    (pos + 2, format!("2S{}M", rl - 2))
                } else {
                    (pos, format!("{rl}M"))
                };
                recs.push(Rec {
                    qname: name,
                    flag: if rev { 16 } else { 0 },
                    rname: g.names[ti].clone(),
                    pos: p2,
                    mapq: 30,
                    cigar: cg,
                    rnext: "*".into(),
                    pnext: 0,
                    tlen: 0,
                    seq,
                    qual: quals(r, rl as usize),
                    tags,
                });
            }
        }
    }
    for k in 0..r.below(4) {
        // unmapped reads, placed and at the end
        let placed = r.chance(50);
        recs.push(Rec {
            qname: format!("u{k}"),
            flag: 4 | if r.chance(50) { 1 | 8 } else { 0 },
            rname: if placed {
                g.names[0].clone()
            } else {
                "*".into()
            },
            pos: if placed { 5 } else { 0 },
            mapq: 0,
            cigar: String::new(),
            rnext: "*".into(),
            pnext: 0,
            tlen: 0,
            seq: rand_seq(r, 8),
            qual: Vec::new(),
            tags: vec![],
        });
    }
    if r.chance(30) {
        // shuffled: out of order, C can use freed memory then
        for i in (1..recs.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            recs.swap(i, j);
        }
    }
    for x in &recs {
        s.push_str(&x.line());
    }
    s
}

/// A case folder.
fn tmp(c: &Check, r: &mut Rng) -> tempfile::TempDir {
    let _ = c;
    tempfile::Builder::new()
        .prefix(&format!("p5a_{:x}_", r.next() & 0xffff))
        .tempdir()
        .expect("tmp")
}

/// Write a SAM and let the reference make a BAM of it (`None` when it cannot).
fn sam_and_bam(c: &Check, dir: &Path, sam: &str, name: &str) -> bool {
    std::fs::write(dir.join(format!("{name}.sam")), sam).expect("sam");
    let o = run_in(
        &c.reference,
        dir,
        &[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &format!("{name}.bam"),
            &format!("{name}.sam"),
        ],
        None,
    );
    o.0 == 0
}

fn pick_input<'a>(r: &mut Rng, have_bam: bool, names: &[&'a str]) -> (&'a str, bool) {
    let n = names[r.below(names.len() as u64) as usize];
    let _ = have_bam;
    match r.below(10) {
        0 => (n, true), // standard input
        _ => (n, false),
    }
}

// ---------------------------------------------------------------- the tests

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fixmate_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        let g = rand_genome(&mut r);
        let mut f = Facts::default();
        let big = r.chance(10);
        let sam = fixmate_sam(&mut r, &g, &mut f, big);
        let have_bam = sam_and_bam(&c, d, &sam, "in");
        let mut inputs = vec!["in.sam"];
        if have_bam {
            inputs.push("in.bam");
            if r.chance(30)
                && run_in(
                    &c.reference,
                    d,
                    &["sort", "-n", "--no-PG", "-o", "ns.bam", "in.bam"],
                    None,
                )
                .0 == 0
            {
                inputs.push("ns.bam");
                c.hit("fixmate-name-sorted-by-reference");
            }
        }
        std::fs::create_dir_all(d.join("adir")).expect("dir");
        for _ in 0..6 {
            let mut a: Vec<String> = vec!["fixmate".into()];
            for (o, pct) in [
                ("-r", 25),
                ("-p", 20),
                ("-c", 30),
                ("-m", 30),
                ("-M", 50),
                ("-u", 15),
            ] {
                if r.chance(pct) {
                    a.push(o.into());
                    c.hit(match o {
                        "-r" => "fixmate-opt-r",
                        "-p" => "fixmate-opt-p",
                        "-c" => "fixmate-opt-c",
                        "-m" => "fixmate-opt-m",
                        "-M" => "fixmate-opt-M",
                        _ => "fixmate-opt-u",
                    });
                }
            }
            if r.chance(35) {
                a.push("-z".into());
                a.push(
                    r.pick(&[
                        "off",
                        "all",
                        "on",
                        "pos",
                        "mqual,unmap",
                        "cigar",
                        "aux",
                        "cigarx",
                        "cigdup",
                        "*",
                        "none,pos",
                        ",,all",
                        "bogus",
                        "pos,unmap,cigar",
                    ])
                    .into(),
                );
                c.hit("fixmate-opt-z");
            }
            let mut out = r
                .pick(&[
                    "-",
                    "-",
                    "out.bam",
                    "out.sam",
                    "out.sam.gz",
                    "out.xyz",
                    "out.fq",
                ])
                .to_string();
            if r.chance(35) {
                a.push("-O".into());
                a.push(
                    r.pick(&[
                        "sam",
                        "SAM",
                        "bam",
                        "sam.gz",
                        "cram",
                        "fastq",
                        "vcf",
                        "bogus",
                        "fasta",
                        "fq,fastq_rnum",
                        "fastq,fastq_aux=MC",
                    ])
                    .into(),
                );
            }
            if r.chance(10) {
                a.push("--output-fmt-option".into());
                a.push(r.pick(&["level=1", "level=0", "nope=1", "fast"]).into());
            }
            if r.chance(15) {
                a.push("-@".into());
                a.push(r.pick(&["0", "2", "-1", "x"]).into());
            }
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            if r.chance(5) {
                a.push("--write-index".into());
            }
            if r.chance(5) {
                a.push("--verbosity".into());
                a.push(r.pick(&["0", "4", "x"]).into());
            }
            if r.chance(5) {
                a.push("--input-fmt-option".into());
                a.push(
                    r.pick(&["filter=flag.unmap", "filter=bogus(", "nope"])
                        .into(),
                );
            }
            if r.chance(3) {
                a.push(r.pick(&["-x", "--sanitize", "-z"]).into());
            }
            let (input, use_stdin) = pick_input(&mut r, have_bam, &inputs);
            let mut cf = f.clone();
            if r.chance(3) {
                out = "adir".into();
            } else if r.chance(3) && !use_stdin {
                out = input.to_string();
                cf.same_file = true;
            }
            let stdin_path = d.join(input);
            if r.chance(97) {
                a.push(if use_stdin {
                    "-".into()
                } else {
                    input.to_string()
                });
                a.push(out.clone());
            } else if r.chance(50) {
                a.push(input.to_string());
            }
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            let outs = [
                "out.bam",
                "out.sam",
                "out.sam.gz",
                "out.xyz",
                "out.bam.csi",
                "out.fq",
            ];
            let pipe = r.chance(50);
            let stdin = use_stdin.then_some((stdin_path.as_path(), pipe));
            // ledger D17 (a clip counts bases): the port gives the same for the input as it
            // is and for the input clipped beforehand, and the case is run on the second
            let was = std::fs::read(&stdin_path).unwrap_or_default();
            let clipped = if clips(&a2, true) && !cf.same_file {
                clipped_files(&c.reference, &BTreeMap::from([(input.into(), was.clone())]))
            } else {
                None
            };
            if let Some(m) = &clipped {
                let ours = |c: &Check| {
                    let o = run_in_stdin(&c.ours, d, &a2, stdin);
                    let mut files = BTreeMap::new();
                    for x in outs {
                        if let Ok(v) = std::fs::read(d.join(x)) {
                            files.insert(x, v);
                            let _ = std::fs::remove_file(d.join(x));
                        }
                    }
                    (o, files)
                };
                let first = ours(&c);
                std::fs::write(&stdin_path, &m[input]).expect("write");
                if first == ours(&c) {
                    c.hit("d17-clip-counts-bases");
                } else {
                    c.fail(format!("{a2:?}: another result with {input} clipped"));
                    kept(d);
                }
            }
            case(&mut c, d, &a2, stdin, &outs, &cf);
            if clipped.is_some() {
                std::fs::write(&stdin_path, was).expect("write");
            }
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "fixmate",
        s0,
        &[
            ("fixmate-cases", m(1100)),
            ("ran-to-the-end", m(400)),
            ("fixmate-opt-M", m(500)),
            ("fixmate-opt-c", m(300)),
            ("fixmate-opt-m", m(300)),
            ("fixmate-opt-r", m(250)),
            ("fixmate-opt-z", m(350)),
            ("fixmate-name-sorted-by-reference", m(50)),
            ("fastx-output", m(40)),
            ("d17-output-is-an-input", m(20)),
            // 84-96 a seed before FASTQ output was compared, 87 and 63 since (no header, so
            // no @PG line, on FASTQ/FASTA output; seed 20271632): floor 50
            ("d2-pg-line", m(150)),
        ],
    );
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn calmd_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        let g = rand_genome(&mut r);
        let mut f = Facts::default();
        let sam = calmd_sam(&mut r, &g, &mut f);
        let have_bam = sam_and_bam(&c, d, &sam, "in");
        // the FASTA: with an index made by the reference, a fresh copy without one, and
        // one that lacks a contig
        let skip =
            (g.names.len() > 1 && r.chance(30)).then(|| r.below(g.names.len() as u64) as usize);
        std::fs::write(d.join("ref.fa"), fasta_text(&g, None, 60)).expect("fa");
        let _ = run_in(&c.reference, d, &["faidx", "ref.fa"], None);
        std::fs::write(d.join("fresh.fa"), fasta_text(&g, skip, 50)).expect("fa");
        if skip.is_some() {
            f.past_end = true; // no reference base under the reads of the missing contig
        }
        let mut inputs = vec!["in.sam"];
        if have_bam {
            inputs.push("in.bam");
        }
        for _ in 0..6 {
            let mut a: Vec<String> = vec![if r.chance(5) { "fillmd" } else { "calmd" }.into()];
            let mut cf = f.clone();
            for (o, pct) in [
                ("-e", 25),
                ("-u", 15),
                ("-b", 15),
                ("-S", 5),
                ("-A", 25),
                ("-Q", 30),
                ("-r", 25),
                ("-E", 15),
                ("-d", 10),
                ("-q", 10),
                ("-N", 10),
                ("-h", 5),
            ] {
                if r.chance(pct) {
                    a.push(o.into());
                }
            }
            if a.iter().any(|x| x == "-r") {
                c.hit("calmd-baq");
            }
            if r.chance(20) {
                a.push("-C".into());
                let v = r.pick(&["0", "10", "11", "40", "50", "255", "-1", "4294967297", "x"]);
                if v == "4294967297" {
                    cf.long = true;
                }
                a.push(v.into());
                c.hit("calmd-cap");
            }
            if r.chance(20) {
                a.push("-n".into());
                let v = r.pick(&["0", "1", "2", "5", "-1", "4294967297"]);
                if v == "4294967297" {
                    cf.long = true;
                }
                a.push(v.into());
                c.hit("calmd-max-nm");
            }
            if r.chance(30) {
                a.push("--no-PG".into());
            }
            if r.chance(10) {
                a.push("-@".into());
                a.push(r.pick(&["0", "2", "x"]).into());
            }
            if r.chance(8) {
                a.push("--output-fmt".into());
                a.push(
                    r.pick(&[
                        "sam",
                        "bam",
                        "cram",
                        "fastq",
                        "bogus",
                        "fasta",
                        "fastq,fastq_aux=MD",
                    ])
                    .into(),
                );
            }
            if r.chance(5) {
                a.push("--input-fmt-option".into());
                a.push("filter=flag.reverse".into());
            }
            if r.chance(2) {
                a.push("-x".into());
            }
            let (input, use_stdin) = pick_input(&mut r, have_bam, &inputs);
            let fa = r.pick(&["ref.fa", "ref.fa", "fresh.fa", "nosuch.fa"]);
            if fa == "fresh.fa" {
                c.hit("calmd-fresh-fasta");
            }
            let in_arg = if use_stdin { "-" } else { input };
            if r.chance(10) {
                a.push("--reference".into());
                a.push(fa.into());
                a.push(in_arg.into());
            } else if r.chance(97) {
                a.push(in_arg.into());
                a.push(fa.into());
            } else {
                a.push(in_arg.into());
            }
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            let stdin_path = d.join(input);
            let pipe = r.chance(50);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), pipe)),
                &["fresh.fa.fai"],
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "calmd",
        s0,
        &[
            ("calmd-cases", m(1100)),
            ("fastx-output", m(15)),
            ("ran-to-the-end", m(600)),
            ("calmd-baq", m(250)),
            ("calmd-cap", m(200)),
            ("calmd-max-nm", m(200)),
            ("calmd-fresh-fasta", m(250)),
        ],
    );
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn depad_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        let mut f = Facts::default();
        let (sam, fa) = depad_inputs(&mut r, &mut f);
        let have_bam = sam_and_bam(&c, d, &sam, "in");
        std::fs::write(d.join("pad.fa"), &fa).expect("fa");
        let _ = run_in(&c.reference, d, &["faidx", "pad.fa"], None);
        std::fs::write(d.join("fresh.fa"), &fa).expect("fa");
        let mut inputs = vec!["in.sam"];
        if have_bam {
            inputs.push("in.bam");
        }
        for _ in 0..6 {
            let mut a: Vec<String> = vec![if r.chance(5) { "pad2unpad" } else { "depad" }.into()];
            let mut cf = f.clone();
            if r.chance(70) {
                a.push("-T".into());
                let x = r.pick(&["pad.fa", "pad.fa", "fresh.fa", "nosuch.fa"]);
                a.push(x.into());
                c.hit("depad-with-fasta");
            }
            for (o, pct) in [
                ("-s", 40),
                ("-S", 5),
                ("-u", 15),
                ("-1", 10),
                ("-?", 5),
                ("-C", 3),
            ] {
                if r.chance(pct) {
                    a.push(o.into());
                }
            }
            if r.chance(5) {
                a.push(r.pick(&["-x", "--threads", "--output-fmt"]).into());
                a.push("2".into());
            }
            let mut outs: Vec<&str> = vec!["fresh.fa.fai"];
            if r.chance(40) {
                a.push("-o".into());
                let o = r.pick(&["out.bam", "out.sam", "out.sam.gz", "adir"]);
                a.push(o.into());
                outs.extend([
                    "out.bam",
                    "out.sam",
                    "out.sam.gz",
                    "out.bam.csi",
                    "out.sam.gz.csi",
                ]);
            }
            if r.chance(8) {
                a.push("--output-fmt".into());
                a.push(r.pick(&["fastq", "fasta", "fastq,fastq_rnum"]).into());
            }
            if r.chance(10) {
                a.push("--write-index".into());
                c.hit("depad-write-index");
            }
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            let (input, use_stdin) = pick_input(&mut r, have_bam, &inputs);
            if r.chance(3) && !use_stdin {
                a.push("-o".into());
                a.push(input.into());
                cf.same_file = true;
            }
            a.push(if use_stdin { "-".into() } else { input.into() });
            std::fs::create_dir_all(d.join("adir")).expect("dir");
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            let stdin_path = d.join(input);
            let pipe = r.chance(50);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), pipe)),
                &outs,
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "depad",
        s0,
        &[
            ("depad-cases", m(1100)),
            ("fastx-output", m(15)),
            ("ran-to-the-end", m(250)),
            ("depad-with-fasta", m(700)),
            ("depad-write-index", m(100)),
        ],
    );
}

/// The oracle of `fixmate -M` on the template of seed 20273168: a secondary read with an
/// entry without positions that is put back, and with a CIGAR that fixmate writes tidied.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fixmate_oracle_puts_an_entry_back() {
    let mut c = Check::new();
    let dir = tempfile::tempdir().expect("tmp");
    let d = dir.path();
    let sam = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:c1\tLN:388\n@SQ\tSN:c2\tLN:290\n\
        t004\t147\tc1\t356\t44\t3M2I3M4M3D3M2D1M1M1H\t=\t102\t-92\tTAAAGCCAATCTATCCC\t3%>%BI@!I/,6<3G$.\tMM:Z:G-17596,1;C+2147483647;\tML:B:C,248\n\
        t004\t385\tc1\t6\t44\t3M2I3M4M3D3M2D1M1M1H\t=\t102\t-92\tGGGATAGATTGGCTTTA\t.$G3<6,/I!@IB%>%3\tMM:Z:G-17596,1;C+2147483647;\tML:B:C,248\n\
        t004\t209\tc2\t204\t36\t2H10M5M1M1D2M\t=\t10\t-134\tCGTTTCATGGGCTCGGTT\tGC2K'CGEA/+BB.615K\tct:Z:old\tMM:Z:C+17596?;T-h.;\tML:B:C,7\n";
    std::fs::write(d.join("in.sam"), sam).expect("sam");
    let a = ["fixmate", "-c", "-m", "-M", "--no-PG", "in.sam", "out.sam"];
    case(&mut c, d, &a, None, &["out.sam"], &Facts::default());
    assert!(c.fails.is_empty(), "{:?}", c.fails);
    assert!(c.stages.keys().any(|s| s.starts_with("d17-")));
}

/// Ledger D17: `depad` takes a base stored as `=` for a gap (padding.c has 0 for both). The
/// port must give what samtools gives for the same reads with N in these places, but for
/// SEQ itself, which it must leave as it is; and the reference must be able to read it.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn depad_takes_an_equal_sign_for_a_base() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0 ^ 0x3d3d);
    let n = iters();
    let seqs = |sam: &str| -> Vec<String> {
        (sam.lines().filter(|l| !l.starts_with('@')))
            .map(|l| l.split('\t').nth(9).unwrap_or("").to_string())
            .collect()
    };
    let with_seqs = |sam: &str, new: &dyn Fn(usize, &str) -> String| -> String {
        let mut k = 0;
        let mut o = String::new();
        for l in sam.lines() {
            let mut w: Vec<String> = l.split('\t').map(str::to_string).collect();
            if !l.starts_with('@') && w.len() > 9 {
                w[9] = new(k, &w[9]);
                k += 1;
            }
            o.push_str(&w.join("\t"));
            o.push('\n');
        }
        o
    };
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        let (sam, fa) = depad_inputs(&mut r, &mut Facts::default());
        std::fs::write(d.join("pad.fa"), &fa).expect("fa");
        let _ = run_in(&c.reference, d, &["faidx", "pad.fa"], None);
        let fasta = r.chance(50);
        // an embedded reference is compared with the FASTA, which has no `=`
        let marked: Vec<String> = (sam.lines().filter(|l| !l.starts_with('@')))
            .map(|l| {
                let w: Vec<&str> = l.split('\t').collect();
                let mut q = w[9].to_string();
                if q != "*" && !(fasta && w[0] == w[2]) && r.chance(60) {
                    for _ in 0..=r.below(3) {
                        let at = r.below(q.len() as u64) as usize;
                        q.replace_range(at..=at, "=");
                    }
                }
                q
            })
            .collect();
        let equals = with_seqs(&sam, &|k, _| marked[k].clone());
        let ns = with_seqs(&sam, &|k, _| marked[k].replace('=', "N"));
        let mut a = vec!["depad", "--no-PG", "-s"];
        if fasta {
            a.extend(["-T", "pad.fa"]);
        }
        a.push("x.sam");
        std::fs::write(d.join("x.sam"), &ns).expect("sam");
        let want = run_in(&c.reference, d, &a, None);
        std::fs::write(d.join("x.sam"), &equals).expect("sam");
        let direct = run_in(&c.reference, d, &a, None);
        let ours = run_in(&c.ours, d, &a, None);
        c.hit("depad-equal-cases");
        if want.0 != 0 && want.0 != 1 {
            continue; // D4: the reference dies on such a read
        }
        let text = |o: &Out| String::from_utf8_lossy(&o.1).into_owned();
        let (got, want_text) = (text(&ours), text(&want));
        if ours.0 == 1 && String::from_utf8_lossy(&ours.2).contains("; refused") {
            c.hit("depad-equal-refused"); // D4, for `depad_matches_the_reference`
            continue;
        }
        let as_n = with_seqs(&got, &|_, q| q.replace('=', "N"));
        let said = cmp_err(&crlf_to_lf(&want.2), &ours.2, &a);
        let same = ours.0 == want.0 && said.is_ok() && as_n == want_text;
        let kept = seqs(&got).iter().zip(&marked).all(|(x, y)| x == y);
        std::fs::write(d.join("got.sam"), &got).expect("sam");
        std::fs::write(d.join("want.sam"), &want_text).expect("sam");
        let reference = c.reference.clone();
        let readable = |f: &str| run_in(&reference, d, &["view", "-c", f], None).0 == 0;
        if !same || !kept || (ours.0 == 0 && readable("want.sam") && !readable("got.sam")) {
            c.fail(format!(
                "{a:?} on\n{equals}\nsame {same} kept {kept} {said:?}\nours:\n{got}\nwant:\n{want_text}"
            ));
        }
        if ours.0 == 0 && equals != ns {
            c.hit("depad-equal-compared");
            if direct.0 == 0 && direct.1 != ours.1 {
                c.hit("d17-depad-equal");
                std::fs::write(d.join("direct.sam"), &direct.1).expect("sam");
                if !readable("direct.sam") {
                    c.hit("d17-depad-equal-unreadable-in-c");
                }
            }
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "depad with =",
        s0,
        &[
            ("depad-equal-cases", m(190)),
            ("depad-equal-compared", m(40)),
            ("d17-depad-equal", m(40)),
            ("d17-depad-equal-unreadable-in-c", m(30)),
        ],
    );
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn rmdup_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        let g = rand_genome(&mut r);
        let mut f = Facts::default();
        let sam = rmdup_sam(&mut r, &g, &mut f);
        std::fs::write(d.join("raw.sam"), &sam).expect("sam");
        // sorted by the reference; the generator's order (raw.sam) is mostly not sorted
        let mut inputs = vec!["raw.sam"];
        if run_in(
            &c.reference,
            d,
            &["sort", "--no-PG", "-O", "sam", "-o", "in.sam", "raw.sam"],
            None,
        )
        .0 == 0
            && run_in(
                &c.reference,
                d,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
                None,
            )
            .0 == 0
        {
            inputs.extend(["in.sam", "in.bam", "in.bam"]);
        }
        for _ in 0..5 {
            let mut a: Vec<String> = vec!["rmdup".into()];
            match r.below(10) {
                0..=2 => {
                    a.push("-s".into());
                    c.hit("rmdup-se");
                }
                3 => {
                    a.push("-S".into());
                    c.hit("rmdup-force-se");
                }
                _ => c.hit("rmdup-pe"),
            }
            if r.chance(60) {
                a.push("--no-PG".into());
            }
            if r.chance(10) {
                a.push("--output-fmt".into());
                a.push(
                    r.pick(&["sam", "bam", "cram", "bogus", "fastq", "fasta"])
                        .into(),
                );
            }
            if r.chance(5) {
                a.push(r.pick(&["-O", "--threads", "-x", "--write-index"]).into());
            }
            let (input, use_stdin) = pick_input(&mut r, true, &inputs);
            let mut cf = f.clone();
            // keys that collide in 32 bits, or an input that is not in position order
            cf.rmdup_freed = f.long || input == "raw.sam";
            cf.long = false;
            let mut out = r.pick(&["-", "-", "out.bam", "out.sam"]).to_string();
            if r.chance(3) && !use_stdin {
                out = input.into();
                cf.same_file = true;
            }
            if input == "raw.sam" {
                c.hit("rmdup-generator-order");
            }
            a.push(if use_stdin { "-".into() } else { input.into() });
            a.push(out);
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            let stdin_path = d.join(input);
            let pipe = r.chance(50);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), pipe)),
                &["out.bam", "out.sam"],
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "rmdup",
        s0,
        &[
            ("rmdup-cases", m(1000)),
            ("fastx-output", m(15)),
            ("ran-to-the-end", m(600)),
            ("rmdup-se", m(250)),
            ("rmdup-pe", m(500)),
        ],
    );
}

// ---------------------------------------------------------------- markdup

/// A read name for markdup's optical check: the forms its colon parser reads (7 fields,
/// 8 with a UMI, HiSeq's 5, the old 4), forms only a `--read-coords` pattern reads, and
/// names it cannot read.
fn md_name(r: &mut Rng, style: u64, n: u32, tile: u32, x: i64, y: i64, umi: &str) -> String {
    match style {
        0 => format!("M{n}:7:FC:1:{tile}:{x}:{y}"),
        1 => format!("M{n}:7:FC:1:{tile}:{x}:{y}:{umi}"),
        2 => format!("M{n}:1:{tile}:{x}:{y}"),
        3 => format!("M{n}:{tile}:{x}:{y}"),
        4 => format!("T{tile}_{x}_{y}_q{n}"),
        5 => format!("q{n:04}"),
        6 => format!("{umi}:{x}:{y}:r{n}"),
        7 => format!("M{n}:7:FC:1:{tile}:x{x}:{y}"),
        _ => {
            if r.chance(50) {
                format!("M{n}:7:FC:1:{tile}:{x}9999999999999999999999:{y}")
            } else {
                format!("{x:04}{y:04}_{umi}_q{n}")
            }
        }
    }
}

/// Raw templates for markdup (an aligner's output: the records of a template together,
/// templates in no order): sets of duplicates of every size with ties in their scores,
/// optical clusters (names close in x and y on one tile), barcodes in the name and in a
/// tag, several read groups, single reads next to pairs, orphans, unmapped mates,
/// secondary and supplementary records, QC failures, clips, long reads.
fn markdup_raw(r: &mut Rng, g: &Genome, f: &mut Facts) -> String {
    let mut s = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    s.push_str(&sq_lines(g));
    let nrg = r.below(4);
    for i in 0..nrg {
        s.push_str(&format!("@RG\tID:g{}\tLB:lib{}\n", i + 1, i % 2));
    }
    let umis = ["ACGTA", "ACGTA", "TTGCA", "GGNNA", "AC+GT"];
    let style_set: Vec<u64> = (0..=r.below(3))
        .map(|_| if r.chance(30) { 1 } else { r.below(9) })
        .collect();
    let mut templates: Vec<Vec<Rec>> = Vec::new();
    let mut n = 0u32;
    let small_window = r.chance(30);
    for _ in 0..2 + r.below(10) {
        let ti = r.below(g.names.len() as u64) as usize;
        let len = g.seqs[ti].len() as i64;
        let long = r.chance(8);
        let rl = if long {
            60 + r.below(90) as i64
        } else {
            10 + r.below(25) as i64
        };
        let span = (len - rl - 5).max(1) as u64;
        let pos = 1 + r.below(span) as i64;
        let paired = r.chance(65);
        let rev = r.chance(40);
        let mrev = if r.chance(70) { !rev } else { rev };
        let isize = (rl + r.below(120) as i64).min(len - pos - 1).max(rl);
        let mpos = (pos + isize - rl).clamp(1, (len - rl).max(1));
        let copies = match r.below(10) {
            0..=3 => 1,
            4..=6 => 2,
            7 | 8 => 3,
            _ => 4 + r.below(4),
        };
        let tie = r.chance(40);
        let base_q = quals(r, rl as usize);
        let tile = 1101 + r.below(2) as u32;
        let (cx0, cy0) = (1000 + r.below(20000) as i64, 1000 + r.below(20000) as i64);
        let style = style_set[r.below(style_set.len() as u64) as usize];
        let site_umi = umis[r.below(umis.len() as u64) as usize];
        for _ in 0..copies {
            n += 1;
            // optical cluster or far
            let (x, y) = if r.chance(60) {
                (cx0 + r.below(120) as i64, cy0 + r.below(120) as i64)
            } else {
                (1000 + r.below(30000) as i64, 1000 + r.below(30000) as i64)
            };
            let umi = if r.chance(80) {
                site_umi
            } else {
                umis[r.below(umis.len() as u64) as usize]
            };
            let tl = if r.chance(85) { tile } else { 1201 };
            let name = md_name(r, style, n, tl, x, y, umi);
            let mut tags: Vec<String> = Vec::new();
            if nrg > 0 || r.chance(10) {
                match r.below(10) {
                    0..=5 => tags.push(format!("RG:Z:g{}", 1 + r.below(nrg.max(1)))),
                    6 => tags.push("RG:Z:nosuch".into()),
                    7 => tags.push("RG:i:1".into()),
                    _ => {}
                }
            }
            match r.below(12) {
                0..=4 => tags.push(format!("BX:Z:{umi}")),
                5 => tags.push("BX:i:7".into()),
                6 => tags.push(format!("BC:Z:{umi}")),
                _ => {}
            }
            if r.chance(5) {
                tags.push(
                    r.pick(&["dt:Z:SQ", "do:Z:old", "dt:i:3", "dc:i:9", "ms:i:5"])
                        .into(),
                );
            }
            let q = if tie {
                base_q.clone()
            } else {
                quals(r, rl as usize)
            };
            let qc = if r.chance(8) { 512 } else { 0 };
            let dupflag = if r.chance(6) { 1024 } else { 0 };
            // a clip that keeps the unclipped 5' end
            let (p1, cg1) = if !rev && r.chance(20) {
                let k = 1 + r.below(4) as i64;
                if small_window && r.chance(50) {
                    f.md_stale = true;
                }
                (pos + k, format!("{k}S{}M", rl - k))
            } else if r.chance(10) {
                (pos, format!("2H{rl}M"))
            } else {
                (pos, format!("{rl}M"))
            };
            let seq = rand_seq(r, rl as usize);
            let mut t: Vec<Rec> = Vec::new();
            if paired {
                let unmapped_mate = r.chance(8);
                let other_chrom = g.names.len() > 1 && r.chance(8);
                let mut fl = 1 | 64 | qc | dupflag | if rev { 16 } else { 0 };
                if mrev {
                    fl |= 32;
                }
                if unmapped_mate {
                    fl |= 8;
                    fl &= !32;
                }
                let (rnext, pnext) = if unmapped_mate {
                    ("=".to_string(), p1)
                } else if other_chrom {
                    (g.names[(ti + 1) % g.names.len()].clone(), mpos.min(100))
                } else {
                    ("=".to_string(), mpos)
                };
                let mut t1 = tags.clone();
                let supp = r.chance(12);
                if supp {
                    t1.push(format!("SA:Z:{},{},+,{}M,30,0;", g.names[ti], pos, rl));
                }
                t.push(Rec {
                    qname: name.clone(),
                    flag: fl,
                    rname: g.names[ti].clone(),
                    pos: p1,
                    mapq: 40,
                    cigar: cg1.clone(),
                    rnext: rnext.clone(),
                    pnext,
                    tlen: 0,
                    seq: seq.clone(),
                    qual: q.clone(),
                    tags: t1,
                });
                let orphan = !unmapped_mate && r.chance(4);
                if unmapped_mate {
                    t.push(Rec {
                        qname: name.clone(),
                        flag: 1 | 128 | 4 | qc | if rev { 32 } else { 0 },
                        rname: g.names[ti].clone(),
                        pos: p1,
                        mapq: 0,
                        cigar: String::new(),
                        rnext: "=".into(),
                        pnext: p1,
                        tlen: 0,
                        seq: rand_seq(r, rl as usize),
                        qual: quals(r, rl as usize),
                        tags: tags.clone(),
                    });
                } else if !orphan {
                    let mut fl2 = 1 | 128 | qc | dupflag | if mrev { 16 } else { 0 };
                    if rev {
                        fl2 |= 32;
                    }
                    let mti = if other_chrom {
                        (ti + 1) % g.names.len()
                    } else {
                        ti
                    };
                    t.push(Rec {
                        qname: name.clone(),
                        flag: fl2,
                        rname: g.names[mti].clone(),
                        pos: pnext,
                        mapq: 40,
                        cigar: format!("{rl}M"),
                        rnext: if other_chrom {
                            g.names[ti].clone()
                        } else {
                            "=".into()
                        },
                        pnext: p1,
                        tlen: 0,
                        seq: rand_seq(r, rl as usize),
                        qual: if tie {
                            q.clone()
                        } else {
                            quals(r, rl as usize)
                        },
                        tags: tags.clone(),
                    });
                }
                if supp {
                    let sp = 1 + r.below((len - 12).max(1) as u64) as i64;
                    t.push(Rec {
                        qname: name.clone(),
                        flag: 2048 | 1 | 64 | if r.chance(50) { 16 } else { 0 },
                        rname: g.names[ti].clone(),
                        pos: sp,
                        mapq: 20,
                        cigar: "5M".into(),
                        rnext: "=".into(),
                        pnext: mpos,
                        tlen: 0,
                        seq: rand_seq(r, 5),
                        qual: quals(r, 5),
                        tags: vec![format!("SA:Z:{},{},+,{}M,40,0;", g.names[ti], pos, rl)],
                    });
                }
                if r.chance(6) {
                    let sp = 1 + r.below((len - 12).max(1) as u64) as i64;
                    t.push(Rec {
                        qname: name.clone(),
                        flag: 256 | 1 | 64 | (fl & 32),
                        rname: g.names[ti].clone(),
                        pos: sp,
                        mapq: 0,
                        cigar: format!("{rl}M"),
                        rnext: "=".into(),
                        pnext: mpos,
                        tlen: 0,
                        seq: seq.clone(),
                        qual: q.clone(),
                        tags: vec!["XA:Z:x".into()],
                    });
                }
            } else {
                let mut t1 = tags.clone();
                if r.chance(10) {
                    t1.push(format!("SA:Z:{},1,+,5M,30,0;", g.names[ti]));
                    t.push(Rec {
                        qname: name.clone(),
                        flag: 2048,
                        rname: g.names[ti].clone(),
                        pos: 1 + r.below((len - 12).max(1) as u64) as i64,
                        mapq: 20,
                        cigar: "5M".into(),
                        rnext: "*".into(),
                        pnext: 0,
                        tlen: 0,
                        seq: rand_seq(r, 5),
                        qual: quals(r, 5),
                        tags: vec![],
                    });
                }
                t.insert(
                    0,
                    Rec {
                        qname: name.clone(),
                        flag: qc | dupflag | if rev { 16 } else { 0 },
                        rname: g.names[ti].clone(),
                        pos: p1,
                        mapq: 30,
                        cigar: cg1,
                        rnext: "*".into(),
                        pnext: 0,
                        tlen: 0,
                        seq,
                        qual: q,
                        tags: t1,
                    },
                );
            }
            templates.push(t);
        }
    }
    for k in 0..r.below(3) {
        templates.push(vec![Rec {
            qname: format!("u{k}"),
            flag: 4,
            rname: "*".into(),
            pos: 0,
            mapq: 0,
            cigar: String::new(),
            rnext: "*".into(),
            pnext: 0,
            tlen: 0,
            seq: rand_seq(r, 8),
            qual: Vec::new(),
            tags: vec![],
        }]);
    }
    for i in (1..templates.len()).rev() {
        let j = r.below(i as u64 + 1) as usize;
        templates.swap(i, j);
    }
    for t in &templates {
        for x in t {
            s.push_str(&x.line());
        }
    }
    s
}

/// The options of one markdup run (the input and output come last).
fn markdup_args(r: &mut Rng, f: &mut Facts) -> Vec<String> {
    let mut a: Vec<String> = vec!["markdup".into()];
    let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|x| (*x).to_string()));
    if r.chance(30) {
        push(&mut a, &["-r"]);
    }
    if r.chance(35) {
        push(&mut a, &["-s"]);
    }
    if r.chance(12) {
        push(
            &mut a,
            &[
                "-f",
                r.pick(&["stats.txt", "stats.txt", "adir", "nosuchdir/s.txt"]),
            ],
        );
    }
    if r.chance(10) {
        push(&mut a, &["--json"]);
    }
    if r.chance(25) {
        let v = r.pick(&[
            "0",
            "5",
            "10",
            "20",
            "50",
            "300",
            "-3",
            "abc",
            "4294967306",
            "99999999999999999999",
        ]);
        if v.len() > 9 {
            f.long = true;
        }
        push(&mut a, &["-l", v]);
    }
    if r.chance(35) {
        push(&mut a, &["-S"]);
    }
    if r.chance(35) {
        push(&mut a, &["-t"]);
    }
    if r.chance(12) {
        push(
            &mut a,
            &[
                "-T",
                r.pick(&["adir", "adir/", "adir/pre", "pre", "nosuchdir/x"]),
            ],
        );
    }
    if r.chance(40) {
        let v = r.pick(&[
            "100",
            "100",
            "2500",
            "0",
            "1",
            "50",
            "-7",
            "x",
            "4294967396",
        ]);
        if v.len() > 9 {
            f.long = true;
        }
        push(&mut a, &["-d", v]);
    }
    if r.chance(10) {
        push(&mut a, &["-c"]);
    }
    if r.chance(25) {
        push(
            &mut a,
            &[r.pick(&["-m", "--mode"]), r.pick(&["t", "s", "s", "x", ""])],
        );
    }
    if r.chance(8) {
        push(&mut a, &["-u"]);
    }
    if r.chance(15) {
        push(&mut a, &["--include-fails"]);
    }
    if r.chance(60) {
        push(&mut a, &["--no-PG"]);
    }
    if r.chance(15) {
        push(&mut a, &["--no-multi-dup"]);
    }
    if r.chance(12) {
        push(
            &mut a,
            &[
                "--read-coords",
                r.pick(&[
                    "([[:digit:]]+):([[:digit:]]+):([[:digit:]]+)$",
                    "([0-9]+):([0-9]+)$",
                    "^T([0-9]+)_([0-9]+)_([0-9]+)_",
                    "^([0-9]{4})([0-9]{4})_",
                    ":([0-9]+):([0-9]+):r",
                    "abc",
                    "(",
                    "[[:nosuch:]]",
                ]),
            ],
        );
    }
    if r.chance(10) {
        push(
            &mut a,
            &[
                "--coords-order",
                r.pick(&[
                    "txy", "tyx", "xyt", "yxt", "xty", "ytx", "xy", "yx", "zz", "x", "txyz",
                ]),
            ],
        );
    }
    match r.below(14) {
        0 | 1 => push(
            &mut a,
            &["--barcode-tag", r.pick(&["BX", "BC", "B", "BXX", "RG"])],
        ),
        2 => push(&mut a, &["--barcode-name"]),
        3 => push(
            &mut a,
            &[
                "--barcode-rgx",
                r.pick(&[
                    "^([!-9;-?A-~]+):[0-9]+:",
                    ":([ACGTN+]+)$",
                    "_([A-Z+]{5})_",
                    "(x)?",
                    "[",
                    "q",
                ]),
            ],
        ),
        _ => {}
    }
    if r.chance(10) {
        push(&mut a, &["--use-read-groups"]);
    }
    if r.chance(12) {
        push(&mut a, &["--duplicate-count"]);
    }
    if r.chance(8) {
        if !a.iter().any(|x| x.starts_with("--barcode")) && r.chance(70) {
            push(&mut a, &["--barcode-name"]);
        }
        push(&mut a, &["--move-umi-to-tag"]);
        if r.chance(50) {
            push(
                &mut a,
                &["--umi-separator", r.pick(&[":", "_", "", "ab", "+"])],
            );
        }
    }
    if r.chance(12) {
        push(
            &mut a,
            &[
                r.pick(&["-O", "--output-fmt"]),
                r.pick(&[
                    "sam",
                    "bam",
                    "sam.gz",
                    "cram",
                    "bogus",
                    "fastq",
                    "fasta,fastq_aux",
                ]),
            ],
        );
    }
    if r.chance(6) {
        push(&mut a, &["-@", r.pick(&["2", "0"])]);
    }
    if r.chance(6) {
        push(&mut a, &["--write-index"]);
    }
    if r.chance(3) {
        push(&mut a, &[r.pick(&["-x", "--nosuch", "-l"])]);
    }
    // getopt permutes: an option may come after the operands
    a
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn markdup_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        std::fs::create_dir_all(d.join("adir")).expect("adir");
        let g = rand_genome(&mut r);
        let mut f = Facts::default();
        let sam = markdup_raw(&mut r, &g, &mut f);
        std::fs::write(d.join("raw.sam"), &sam).expect("sam");
        // the reference's pipeline: name groups, fixmate -m, coordinate sort
        let group = if r.chance(50) {
            c.make(
                d,
                &[
                    "sort", "-n", "--no-PG", "-O", "sam", "-o", "ns.sam", "raw.sam",
                ],
            );
            "ns.sam"
        } else {
            c.make(
                d,
                &[
                    "collate",
                    "--no-PG",
                    "--output-fmt",
                    "sam",
                    "-o",
                    "ns.sam",
                    "raw.sam",
                ],
            );
            "ns.sam"
        };
        let mut inputs: Vec<&str> = Vec::new();
        let fm_ok = run_in(
            &c.reference,
            d,
            &["fixmate", "-m", "--no-PG", "-O", "sam", group, "fm.sam"],
            None,
        )
        .0 == 0;
        if fm_ok
            && run_in(
                &c.reference,
                d,
                &["sort", "--no-PG", "-O", "sam", "-o", "in.sam", "fm.sam"],
                None,
            )
            .0 == 0
        {
            inputs.extend(["in.sam", "in.sam", "in.sam"]);
            if run_in(
                &c.reference,
                d,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
                None,
            )
            .0 == 0
            {
                inputs.extend(["in.bam", "in.bam"]);
            }
            // a marked file, for -c
            if run_in(
                &c.reference,
                d,
                &[
                    "markdup", "-t", "-d", "100", "--no-PG", "-O", "sam", "in.sam", "md.sam",
                ],
                None,
            )
            .0 == 0
            {
                inputs.push("md.sam");
            }
        }
        // inputs without fixmate's tags, name-sorted, in no order
        if run_in(
            &c.reference,
            d,
            &["sort", "--no-PG", "-O", "sam", "-o", "nofm.sam", "raw.sam"],
            None,
        )
        .0 == 0
        {
            inputs.push("nofm.sam");
        }
        if run_in(
            &c.reference,
            d,
            &["fixmate", "--no-PG", "-O", "sam", group, "noms.sam"],
            None,
        )
        .0 == 0
            && run_in(
                &c.reference,
                d,
                &["sort", "--no-PG", "-O", "sam", "-o", "noms.sam", "noms.sam"],
                None,
            )
            .0 == 0
        {
            inputs.push("noms.sam");
        }
        if inputs.contains(&"in.sam") {
            inputs.extend(["in.sam", "in.sam", "in.bam"]);
        }
        inputs.extend([group, "fm.sam", "raw.sam"]);
        inputs.retain(|i| d.join(i).is_file());
        if inputs.is_empty() {
            continue;
        }
        for _ in 0..6 {
            let mut cf = f.clone();
            let mut a = markdup_args(&mut r, &mut cf);
            let (input, use_stdin) = pick_input(&mut r, true, &inputs);
            if input == "md.sam" && r.chance(60) && !a.iter().any(|x| x == "-c") {
                // markdup -c on markdup's own output
                a.push("-c".into());
                c.hit("markdup-clear-own-output");
            }
            let mut out = r
                .pick(&[
                    "-",
                    "-",
                    "-",
                    "out.bam",
                    "out.sam",
                    "out.sam",
                    "out.sam.gz",
                    "adir",
                ])
                .to_string();
            if r.chance(3) && !use_stdin {
                out = input.into();
                cf.same_file = true;
            }
            // a statistics file that names the input or the output
            if r.chance(3) {
                a.push("-f".into());
                if r.chance(50) && !use_stdin {
                    a.push(input.into());
                    cf.same_file = true;
                } else if out != "-" && out != "adir" {
                    a.push(out.clone());
                    cf.same_file = true;
                } else {
                    a.push("stats.txt".into());
                }
            }
            if cf.long {
                c.hit("markdup-long-values");
            }
            a.push(if use_stdin { "-".into() } else { input.into() });
            a.push(out);
            if r.chance(5) {
                // an option after the operands
                a.push("-s".into());
            }
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            for (k, st) in [
                ("-S", "markdup-supplementary"),
                ("-d", "markdup-optical"),
                ("--read-coords", "markdup-regex"),
                ("--barcode-name", "markdup-barcode-name"),
                ("--barcode-rgx", "markdup-barcode-rgx"),
                ("--barcode-tag", "markdup-barcode-tag"),
                ("--json", "markdup-json"),
                ("--move-umi-to-tag", "markdup-move-umi"),
                ("--use-read-groups", "markdup-read-groups"),
            ] {
                if a2.contains(&k) {
                    c.hit(st);
                }
            }
            let stdin_path = d.join(input);
            let pipe = r.chance(50);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), pipe)),
                &[
                    "out.bam",
                    "out.sam",
                    "out.sam.gz",
                    "out.bam.csi",
                    "out.sam.gz.csi",
                    "stats.txt",
                ],
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "markdup",
        s0,
        &[
            ("markdup-cases", m(1100)),
            ("fastx-output-cases", m(20)),
            ("ran-to-the-end", m(300)),
            ("markdup-supplementary", m(300)),
            ("markdup-optical", m(350)),
            ("markdup-regex", m(80)),
            ("markdup-json", m(80)),
        ],
    );
}

// ---------------------------------------------------------------- ampliconclip / ampliconstats

/// An amplicon scheme: per reference, (left primer start, left end, right start, right end).
/// (left primer start, left end, right start, right end)
type Primers = (i64, i64, i64, i64);

struct Scheme {
    amps: Vec<(usize, Vec<Primers>)>,
}

fn amp_scheme(r: &mut Rng, g: &Genome) -> Scheme {
    let mut amps = Vec::new();
    for (ti, sq) in g.seqs.iter().enumerate() {
        if ti > 0 && r.chance(30) {
            continue;
        }
        let len = sq.len() as i64;
        let mut v = Vec::new();
        let mut pos = r.below(10) as i64;
        loop {
            let pl = 4 + r.below(8) as i64;
            let alen = 40 + r.below(70) as i64;
            if pos + alen + 1 >= len {
                break;
            }
            v.push((pos, pos + pl, pos + alen - pl, pos + alen));
            // tiling with an overlap, or a gap
            pos += alen - (r.below(30) as i64) + 5;
            if v.len() >= 6 {
                break;
            }
        }
        if !v.is_empty() {
            amps.push((ti, v));
        }
    }
    if amps.is_empty() {
        let len = g.seqs[0].len() as i64;
        amps.push((0, vec![(2, 8, len.min(60) - 8, len.min(60))]));
    }
    Scheme { amps }
}

/// The BED text of a scheme, with the damage a BED file can have.
fn amp_bed(r: &mut Rng, g: &Genome, sc: &Scheme, f: &mut Facts) -> String {
    let mut lines: Vec<String> = Vec::new();
    let damaged = r.chance(25);
    for (ti, v) in &sc.amps {
        let name = &g.names[*ti];
        for (k, &(ls, le, rs, re)) in v.iter().enumerate() {
            let sep = if r.chance(90) { "\t" } else { " " };
            let cols = if damaged && r.chance(20) {
                3 + r.below(3) as usize
            } else {
                6
            };
            let mk = |r: &mut Rng, a: i64, b: i64, side: &str, strand: &str| {
                let fields = [
                    name.clone(),
                    a.to_string(),
                    b.to_string(),
                    format!("amp{}_{side}", k + 1),
                    if r.chance(50) {
                        "60".into()
                    } else {
                        format!("p{}", k % 3)
                    },
                    strand.to_string(),
                ];
                fields[..cols].join(sep)
            };
            lines.push(mk(r, ls, le, "LEFT", "+"));
            if r.chance(10) {
                // an alternative left primer
                lines.push(mk(r, ls + 1, le + 1, "LEFT_alt", "+"));
                f.sort_ties = true;
            }
            lines.push(mk(r, rs, re, "RIGHT", "-"));
        }
    }
    // primers sharing an end: the sort's ties reach the primer counts
    if r.chance(30) && !lines.is_empty() {
        let i = r.below(lines.len() as u64) as usize;
        lines.insert(i, lines[i].clone());
        f.sort_ties = true;
    }
    if r.chance(10) {
        let i = r.below(lines.len() as u64) as usize;
        let j = r.below(lines.len() as u64) as usize;
        lines.swap(i, j);
        f.sort_ties = true;
    }
    if damaged {
        match r.below(9) {
            0 => lines.insert(0, "# a comment".into()),
            1 => lines.insert(0, "track name=primers".into()),
            2 => lines.insert(1.min(lines.len()), "browser position c1".into()),
            3 => lines.push(String::new()),
            4 => lines.push("nosuchref\t10\t20\tx\t1\t+".into()),
            5 => lines.push(format!("{}\t1x\t20\tbad\t1\t+", g.names[0])),
            6 => lines.push(format!("{}\t5\t9\tbad\t1\t*", g.names[0])),
            7 => lines.push("   ".into()),
            _ => lines.push(format!("{}\t99999999999999999999\t5", g.names[0])),
        }
    }
    // entries of one reference with the same end: qsort's ties
    let mut ends = std::collections::HashSet::new();
    for l in &lines {
        let w: Vec<&str> = l.split_whitespace().collect();
        if w.len() >= 3 && !ends.insert((w[0].to_string(), w[2].to_string())) {
            f.sort_ties = true;
        }
    }
    let nl = if r.chance(15) { "\r\n" } else { "\n" };
    let mut t = lines.join(nl);
    t.push_str(nl);
    t
}

/// Reads over a scheme: pairs and singles starting in a left primer or ending in a right
/// one, reads across and outside amplicons, clipped reads, short reads, unmapped reads.
fn amp_sam(r: &mut Rng, g: &Genome, sc: &Scheme, f: &mut Facts) -> String {
    let mut s = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    s.push_str(&sq_lines(g));
    let sm = r.chance(50);
    if r.chance(60) {
        s.push_str(if sm {
            "@RG\tID:g1\tSM:sampleA\n"
        } else {
            "@RG\tID:g1\tLB:x\n"
        });
    }
    let mut recs: Vec<Rec> = Vec::new();
    let mut n = 0;
    let tags = |r: &mut Rng| -> Vec<String> {
        let mut t = Vec::new();
        if r.chance(40) {
            t.push(format!("NM:i:{}", r.below(4)));
        }
        if r.chance(30) {
            t.push("MD:Z:10A5".into());
        }
        if r.chance(10) {
            t.push("OA:Z:c1,5,+,10M,60,1;".into());
        }
        if r.chance(10) {
            t.push("RG:Z:g1".into());
        }
        t
    };
    for (ti, v) in &sc.amps {
        let len = g.seqs[*ti].len() as i64;
        for &(ls, le, rs, re) in v {
            for _ in 0..=r.below(5) {
                n += 1;
                let name = format!("r{n:03}");
                let j = |r: &mut Rng| r.below(5) as i64 - 2;
                let start = (ls + j(r)).clamp(0, len - 2);
                let end = (re + j(r)).clamp(start + 2, len);
                let rl = (end - start).min(30 + r.below(60) as i64).max(1);
                let paired = r.chance(65);
                let mk_cigar = |r: &mut Rng, q: usize| -> (String, usize, bool) {
                    if r.chance(8) {
                        let k = 1 + r.below(3) as usize;
                        if q > k + 2 {
                            return (format!("{q}M{k}D"), q + k, true);
                        }
                    }
                    if r.chance(15) && q > 6 {
                        let k = 1 + r.below(3) as usize;
                        return (format!("{k}S{}M", q - k), q - k, false);
                    }
                    if r.chance(10) && q > 6 {
                        return (format!("2H{q}M"), q, false);
                    }
                    if r.chance(10) && q > 8 {
                        return (format!("{}M2I{}M", q / 2, q - q / 2 - 2), q - 2, false);
                    }
                    if r.chance(6) && q > 8 {
                        return (format!("{}M3D{}M", q / 2, q - q / 2), q + 3, false);
                    }
                    (format!("{q}M"), q, false)
                };
                let q = rl as usize;
                let (cg, rlen, trailing_d) = mk_cigar(r, q);
                if trailing_d {
                    f.ac_lostops = true;
                }
                let no_seq = r.chance(4);
                if no_seq {
                    f.ac_noseq = true;
                }
                let seq = if no_seq { Vec::new() } else { rand_seq(r, q) };
                let qual = quals(r, q);
                let rev = r.chance(40);
                let p1 = start + 1;
                if paired {
                    let mpos = (rs + 1 - rl / 2).clamp(1, (len - rl).max(1));
                    let tlen = (mpos + rl) - p1;
                    let fl = 1 | 2 | 64 | if rev { 16 } else { 32 };
                    recs.push(Rec {
                        qname: name.clone(),
                        flag: fl,
                        rname: g.names[*ti].clone(),
                        pos: p1,
                        mapq: 40,
                        cigar: cg.clone(),
                        rnext: "=".into(),
                        pnext: mpos,
                        tlen,
                        seq: seq.clone(),
                        qual: qual.clone(),
                        tags: tags(r),
                    });
                    if r.chance(90) {
                        recs.push(Rec {
                            qname: name,
                            flag: 1 | 2 | 128 | if rev { 32 } else { 16 },
                            rname: g.names[*ti].clone(),
                            pos: mpos,
                            mapq: 40,
                            cigar: format!("{rl}M"),
                            rnext: "=".into(),
                            pnext: p1,
                            tlen: -tlen,
                            seq: rand_seq(r, q),
                            qual: quals(r, q),
                            tags: tags(r),
                        });
                    }
                } else {
                    // a single read: forward from the left primer or reverse into the right one
                    let (pos, fl) = if rev {
                        ((re - rlen as i64 + 1).max(1), 16)
                    } else {
                        (p1, 0)
                    };
                    if pos + rlen as i64 > len + 1 {
                        f.as_outside = true;
                    }
                    recs.push(Rec {
                        qname: name,
                        flag: fl | if r.chance(5) { 512 } else { 0 },
                        rname: g.names[*ti].clone(),
                        pos,
                        mapq: 40,
                        cigar: cg,
                        rnext: "*".into(),
                        pnext: 0,
                        tlen: 0,
                        seq,
                        qual,
                        tags: tags(r),
                    });
                }
                if rlen as i64 + start > len {
                    f.as_outside = true;
                }
                let _ = le;
            }
        }
    }
    // reads outside the amplicons, short reads, unmapped reads
    for k in 0..r.below(6) {
        let ti = r.below(g.names.len() as u64) as usize;
        let len = g.seqs[ti].len() as i64;
        let q = 3 + r.below(25) as usize;
        let pos = 1 + r.below((len - q as i64).max(1) as u64) as i64;
        recs.push(Rec {
            qname: format!("o{k}"),
            flag: if r.chance(30) { 16 } else { 0 },
            rname: g.names[ti].clone(),
            pos,
            mapq: 20,
            cigar: format!("{q}M"),
            rnext: "*".into(),
            pnext: 0,
            tlen: 0,
            seq: rand_seq(r, q),
            qual: quals(r, q),
            tags: vec![],
        });
    }
    for k in 0..r.below(3) {
        recs.push(Rec {
            qname: format!("u{k}"),
            flag: 4,
            rname: if r.chance(50) {
                g.names[0].clone()
            } else {
                "*".into()
            },
            pos: if r.chance(50) { 5 } else { 0 },
            mapq: 0,
            cigar: String::new(),
            rnext: "*".into(),
            pnext: 0,
            tlen: 0,
            seq: rand_seq(r, 6),
            qual: Vec::new(),
            tags: vec![],
        });
        f.as_outside = true;
    }
    for i in (1..recs.len()).rev() {
        let j = r.below(i as u64 + 1) as usize;
        recs.swap(i, j);
    }
    for x in &recs {
        s.push_str(&x.line());
    }
    s
}

/// Inputs of one case folder: a.bed, raw.sam, in.sam (sorted), in.bam, ns.sam (name order).
fn amp_inputs(c: &mut Check, r: &mut Rng, d: &Path) -> (Facts, Vec<&'static str>) {
    let g = rand_genome(r);
    let sc = amp_scheme(r, &g);
    let mut f = Facts::default();
    let bed = amp_bed(r, &g, &sc, &mut f);
    std::fs::write(d.join("a.bed"), &bed).expect("bed");
    let sam = amp_sam(r, &g, &sc, &mut f);
    std::fs::write(d.join("raw.sam"), &sam).expect("sam");
    let mut inputs = vec!["raw.sam"];
    if run_in(
        &c.reference,
        d,
        &["sort", "--no-PG", "-O", "sam", "-o", "in.sam", "raw.sam"],
        None,
    )
    .0 == 0
    {
        inputs.extend(["in.sam", "in.sam", "in.sam"]);
        if run_in(
            &c.reference,
            d,
            &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            None,
        )
        .0 == 0
        {
            inputs.extend(["in.bam", "in.bam"]);
        }
        if run_in(
            &c.reference,
            d,
            &[
                "sort", "-n", "--no-PG", "-O", "sam", "-o", "ns.sam", "in.sam",
            ],
            None,
        )
        .0 == 0
        {
            inputs.push("ns.sam");
        }
    }
    let _ = c;
    (f, inputs)
}

fn ac_args(r: &mut Rng, f: &mut Facts) -> Vec<String> {
    let mut a: Vec<String> = vec!["ampliconclip".into()];
    let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|x| (*x).to_string()));
    if r.chance(95) {
        push(
            &mut a,
            &[
                "-b",
                r.pick(&[
                    "a.bed",
                    "a.bed",
                    "a.bed",
                    "a.bed",
                    "a.bed",
                    "a.bed",
                    "a.bed",
                    "nosuch.bed",
                    "adir",
                ]),
            ],
        );
    }
    if r.chance(30) {
        push(&mut a, &["--hard-clip"]);
    }
    if r.chance(10) {
        push(&mut a, &["--soft-clip"]);
    }
    if r.chance(30) {
        push(&mut a, &["--both-ends"]);
    }
    if r.chance(35) {
        push(&mut a, &["--strand"]);
    }
    if r.chance(15) {
        push(&mut a, &["--clipped"]);
    }
    if r.chance(15) {
        push(&mut a, &["--fail"]);
    }
    for o in ["--filter-len", "--fail-len", "--unmap-len"] {
        if r.chance(15) {
            push(
                &mut a,
                &[o, r.pick(&["0", "10", "30", "-1", "x", "4294967306"])],
            );
        }
    }
    if r.chance(12) {
        push(&mut a, &["--no-excluded"]);
    }
    if r.chance(20) {
        push(
            &mut a,
            &["--rejects-file", r.pick(&["rej.sam", "rej.bam", "rej"])],
        );
    }
    if r.chance(30) {
        push(&mut a, &["--primer-counts", "counts.tsv"]);
    }
    if r.chance(20) {
        push(&mut a, &["--original"]);
    }
    if r.chance(40) {
        push(&mut a, &["--keep-tag"]);
    }
    if r.chance(30) {
        push(
            &mut a,
            &[
                "--tolerance",
                r.pick(&["0", "1", "5", "10", "-3", "x", "100"]),
            ],
        );
    }
    if r.chance(25) {
        push(&mut a, &["-f", r.pick(&["stats.txt", "stats.txt", "adir"])]);
    }
    if r.chance(50) {
        push(&mut a, &["--no-PG"]);
    }
    if r.chance(10) {
        push(&mut a, &["-u"]);
    }
    if r.chance(40) {
        push(
            &mut a,
            &[
                r.pick(&["-O", "--output-fmt"]),
                r.pick(&[
                    "sam",
                    "sam",
                    "bam",
                    "cram",
                    "bogus",
                    "fastq",
                    "fasta,fastq_rnum",
                ]),
            ],
        );
    }
    if r.chance(40) {
        push(
            &mut a,
            &[
                "-o",
                r.pick(&["out.sam", "out.bam", "out.sam", "-", "adir", "out.xyz"]),
            ],
        );
    }
    if r.chance(5) {
        push(&mut a, &["-@", "2"]);
    }
    if r.chance(3) {
        push(&mut a, &[r.pick(&["-x", "--nosuch"])]);
    }
    if a.iter().any(|x| x == "4294967306") {
        f.long = true;
    }
    a
}

fn as_args(r: &mut Rng, f: &mut Facts) -> Vec<String> {
    let mut a: Vec<String> = vec!["ampliconstats".into()];
    let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|x| (*x).to_string()));
    if r.chance(10) {
        push(&mut a, &["-f", r.pick(&["PAIRED", "0x2", "bogus", "1"])]);
    }
    if r.chance(15) {
        push(
            &mut a,
            &[
                "-F",
                r.pick(&["0", "UNMAP", "0x904", "bogus", "QCFAIL,DUP"]),
            ],
        );
    }
    if r.chance(10) {
        let v = r.pick(&["3", "1", "0", "-1", "-5", "70000", "100"]);
        push(&mut a, &["-a", v]);
        if v == "-5" || v == "70000" {
            f.as_wrap = true;
        }
    }
    if r.chance(10) {
        let v = r.pick(&["50", "200", "1000", "0", "-5", "70000"]);
        push(&mut a, &["-l", v]);
        if v == "-5" || v == "70000" {
            f.as_wrap = true;
        }
    }
    if r.chance(25) {
        push(
            &mut a,
            &[
                "-d",
                r.pick(&["1", "1,5,10", "0", "1,2,3,4,5,6", "2,x", "-1,3"]),
            ],
        );
    }
    if r.chance(15) {
        push(&mut a, &["-m", r.pick(&["0", "5", "30", "-2", "200"])]);
    }
    if r.chance(15) {
        push(&mut a, &["-s"]);
    }
    if r.chance(15) {
        push(&mut a, &["-t", r.pick(&["0", "10", "50", "-20"])]);
    }
    if r.chance(30) {
        let v = r.pick(&["1", "2", "5", "20", "0", "-1"]);
        push(&mut a, &["-b", v]);
        if v != "1" && v != "0" && v != "-1" {
            f.sort_ties = true;
        }
    }
    if r.chance(35) {
        push(&mut a, &["-c", r.pick(&["0", "1", "2", "-1", "10"])]);
    }
    if r.chance(15) {
        push(
            &mut a,
            &["-D", r.pick(&["0", "0.1", "0.5", "-0.5", "nan", "x"])],
        );
    }
    if r.chance(15) {
        push(&mut a, &["-S"]);
    }
    if r.chance(15) {
        push(&mut a, &["-o", r.pick(&["as.txt", "as.txt", "adir"])]);
    }
    if r.chance(5) {
        push(&mut a, &["-@", "2"]);
    }
    if r.chance(3) {
        push(
            &mut a,
            &[r.pick(&["-x", "--nosuch", "-h", "-I", "-p", "1"])],
        );
    }
    a
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn ampliconclip_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        std::fs::create_dir_all(d.join("adir")).expect("adir");
        let (f, inputs) = amp_inputs(&mut c, &mut r, d);
        for _ in 0..6 {
            let mut cf = f.clone();
            let mut a = ac_args(&mut r, &mut cf);
            let (input, use_stdin) = pick_input(&mut r, true, &inputs);
            // an output that names the input, the BED file or another output
            let bed_is_a = a.windows(2).any(|w| w[0] == "-b" && w[1] == "a.bed")
                && !a
                    .windows(2)
                    .skip_while(|w| !(w[0] == "-b" && w[1] == "a.bed"))
                    .skip(1)
                    .any(|w| w[0] == "-b");
            if r.chance(4) && bed_is_a {
                let target = r.pick(&["in", "bed", "stats"]);
                let opt = r.pick(&["-o", "--rejects-file", "-f", "--primer-counts"]);
                let name: String = match target {
                    "in" if !use_stdin => input.into(),
                    "bed" => "a.bed".into(),
                    _ => "stats.txt".into(),
                };
                // the fact follows the name that was pushed, not the one that was meant: with
                // the input on standard input the name is stats.txt, and `-f stats.txt` alone
                // names nothing twice
                let collides = name != "stats.txt" || opt != "-f";
                a.push(opt.into());
                a.push(name);
                if collides {
                    cf.same_file = true;
                    if opt != "-f" {
                        a.push("-f".into());
                        a.push("stats.txt".into());
                    }
                }
            }
            if a.iter().any(|x| x == "adir")
                && a.windows(2)
                    .any(|w| (w[0] == "-f" || w[0] == "--primer-counts") && w[1] == "adir")
            {
                cf.ac_badfile = true;
            }
            a.push(if use_stdin { "-".into() } else { input.into() });
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            for (k, st) in [
                ("--hard-clip", "ac-hard"),
                ("--both-ends", "ac-both"),
                ("--strand", "ac-strand"),
                ("--primer-counts", "ac-counts"),
                ("--rejects-file", "ac-rejects"),
                ("--original", "ac-original"),
            ] {
                if a2.contains(&k) {
                    c.hit(st);
                }
            }
            let stdin_path = d.join(input);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), r.chance(50))),
                &[
                    "out.sam",
                    "out.bam",
                    "out.xyz",
                    "rej.sam",
                    "rej.bam",
                    "rej",
                    "counts.tsv",
                    "stats.txt",
                ],
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "ampliconclip",
        s0,
        &[
            ("ampliconclip-cases", m(1100)),
            ("fastx-output", m(40)),
            ("ran-to-the-end", m(300)),
            ("ac-hard", m(250)),
            ("ac-both", m(250)),
            ("ac-counts", m(250)),
        ],
    );
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn ampliconstats_matches_the_reference() {
    let mut c = Check::new();
    let s0 = seed();
    let mut r = Rng(s0);
    let n = iters();
    for _ in 0..n {
        let dir = tmp(&c, &mut r);
        let d = dir.path();
        std::fs::create_dir_all(d.join("adir")).expect("adir");
        let (f, mut inputs) = amp_inputs(&mut c, &mut r, d);
        // its own input made by ampliconclip (the reference)
        if inputs.contains(&"in.sam") {
            for (out, extra) in [("clip1.sam", "--strand"), ("clip2.sam", "--both-ends")] {
                if run_in(
                    &c.reference,
                    d,
                    &[
                        "ampliconclip",
                        "--no-PG",
                        extra,
                        "-O",
                        "sam",
                        "-o",
                        out,
                        "-b",
                        "a.bed",
                        "in.sam",
                    ],
                    None,
                )
                .0 == 0
                {
                    inputs.push(if out == "clip1.sam" {
                        "clip1.sam"
                    } else {
                        "clip2.sam"
                    });
                }
            }
        }
        for _ in 0..6 {
            let mut cf = f.clone();
            // ampliconstats reads the BED with strands: the BED's damage decides too
            let mut a = as_args(&mut r, &mut cf);
            // it never sorts the BED, and tcoord_freq_sort has no equal elements: no ties
            cf.sort_ties = false;
            a.push(
                r.pick(&["a.bed", "a.bed", "a.bed", "a.bed", "nosuch.bed"])
                    .into(),
            );
            let k = 1 + r.below(3);
            let mut use_stdin = false;
            let mut input = "in.sam";
            for i in 0..k {
                let (inp, st) = pick_input(&mut r, true, &inputs);
                input = inp;
                if st && i == 0 && k == 1 && r.chance(50) {
                    // only the BED: the data from standard input
                    use_stdin = true;
                } else {
                    a.push(inp.into());
                }
            }
            if r.chance(3) {
                // an -o that names the BED file or an input of this run
                let named: Vec<String> = a
                    .iter()
                    .filter(|x| {
                        (x.ends_with(".bed") || x.ends_with(".sam") || x.ends_with(".bam"))
                            && d.join(x).is_file()
                    })
                    .cloned()
                    .collect();
                if !named.is_empty() {
                    let t = named[r.below(named.len() as u64) as usize].clone();
                    a.push("-o".into());
                    a.push(t);
                    cf.same_file = true;
                }
            }
            let a2: Vec<&str> = a.iter().map(String::as_str).collect();
            for (k, st) in [
                ("-b", "as-tcoord-bin"),
                ("-d", "as-depths"),
                ("-S", "as-single-ref"),
                ("-s", "as-sample-names"),
            ] {
                if a2.contains(&k) {
                    c.hit(st);
                }
            }
            if k > 1 {
                c.hit("as-several-files");
            }
            let stdin_path = d.join(input);
            case(
                &mut c,
                d,
                &a2,
                use_stdin.then_some((stdin_path.as_path(), r.chance(50))),
                &["as.txt"],
                &cf,
            );
        }
    }
    let m = |x: u64| by_chance(x * n / 200);
    c.finish(
        "ampliconstats",
        s0,
        &[
            ("ampliconstats-cases", m(1100)),
            ("ran-to-the-end", m(300)),
            ("as-several-files", m(200)),
            ("as-tcoord-bin", m(200)),
        ],
    );
}

/// The fixed edge cases of `tests/data/edit5a_edge_cases.txt` on the fixtures of
/// `tests/data/edit5a_fixtures.txt` (every BAM and `.fai` made by the reference).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn edit5a_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let dir = tempfile::Builder::new()
        .prefix("p5a_edge_")
        .tempdir()
        .expect("tmp");
    let d = dir.path();
    let fx = std::fs::read_to_string(data.join("edit5a_fixtures.txt")).expect("fixtures");
    let mut files: Vec<(String, String)> = Vec::new();
    for l in fx.lines() {
        if let Some(n) = l.strip_prefix("=== ") {
            files.push((n.to_string(), String::new()));
        } else if let Some(f) = files.last_mut() {
            f.1.push_str(&l.replace("\\t", "\t"));
            f.1.push('\n');
        }
    }
    for (n, t) in &files {
        std::fs::write(d.join(n), t).expect("fixture");
    }
    for (n, _) in &files {
        if let Some(stem) = n.strip_suffix(".sam") {
            let o = run_in(
                &c.reference,
                d,
                &["view", "-b", "--no-PG", "-o", &format!("{stem}.bam"), n],
                None,
            );
            if o.0 != 0 {
                println!("no BAM of {n}: {}", String::from_utf8_lossy(&o.2));
            }
        }
        if n.ends_with(".fa") && !n.ends_with("_nofai.fa") {
            c.make(d, &["faidx", n]);
        }
    }
    std::fs::create_dir_all(d.join("adir")).expect("dir");
    let cases = std::fs::read_to_string(data.join("edit5a_edge_cases.txt")).expect("cases");
    let mut n = 0;
    for l in cases.lines() {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        let mut w: Vec<&str> = l.split(' ').collect();
        let facts = w.remove(0);
        let mut f = Facts::default();
        for x in facts.split(',') {
            match x {
                // asmany: a BED of many references, no refusal any more (review item 2)
                "-" | "asmany" => {}
                "same" => f.same_file = true,
                "mods" => f.mods_broken = true,
                "noref" => f.mapped_no_ref = true,
                "seqstar" => f.seq_star = true,
                "pastend" => f.past_end = true,
                "softonly" => f.soft_only = true,
                "freed" => f.rmdup_freed = true,
                "long" => f.long = true,
                "mdstale" => f.md_stale = true,
                "ties" => f.sort_ties = true,
                "acnoseq" => f.ac_noseq = true,
                "aclost" => f.ac_lostops = true,
                "acbad" => f.ac_badfile = true,
                "aswrap" => f.as_wrap = true,
                "asout" => f.as_outside = true,
                other => panic!("unknown fact {other}"),
            }
        }
        let mut stdin: Option<(std::path::PathBuf, bool)> = None;
        if let Some(x) = w.first().and_then(|a| a.strip_prefix('<')) {
            stdin = Some((d.join(x), false));
            w.remove(0);
        } else if let Some(x) = w.first().and_then(|a| a.strip_prefix('|')) {
            stdin = Some((d.join(x), true));
            w.remove(0);
        }
        let outs = [
            "out.bam",
            "out.sam",
            "out.sam.gz",
            "out.cram",
            "out.bam.csi",
            "out.sam.csi",
            "out.sam.gz.csi",
            "stats.txt",
            "counts.tsv",
            "rej",
            "rej.sam",
            "rej.bam",
            "out.xyz",
            "as.txt",
            "c_nofai.fa.fai",
        ];
        case(
            &mut c,
            d,
            &w,
            stdin.as_ref().map(|(p, b)| (p.as_path(), *b)),
            &outs,
            &f,
        );
        n += 1;
    }
    println!("{n} edge cases");
    c.finish("edit5a edge cases", 0, &[("ran-to-the-end", 40)]);
}
