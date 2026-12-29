//! Differential tests of `mpileup`, `depth`, `bedcov` and `coverage` against the reference
//! samtools binary, through the built EXE.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_pileup -- --ignored --nocapture --test-threads 1`.
//!
//! Every input file of a case (SAM, BAM, `.bai`, FASTA, `.fai`, BED, lists) is made by the
//! reference binary where samtools makes it, so both programs read the same bytes. Compared
//! for every run: exit status, stdout, the whole stderr (the reference's getopt lines
//! translated to glibc's, ledger D3; its strerror wordings to glibc's, D5) and every output
//! file. Differences the ledger names are mapped by name, each counted as a stage:
//! * `win32-nan-sign`: glibc prints the x86 default NaN as `-nan`, the reference `nan` (D5);
//! * `win32-text-mode-output-file`: the reference writes `-o` files in text mode (CR/LF, D5);
//! * `win32-directory-as-output`: an output name that is a directory (D5);
//! * `d17-depth-unsorted-refused`: `depth` refuses a read that starts before the previous one
//!   on its reference, where C loses bases with exit status 0 (D17, proposed);
//! * `d17-depth-zero-length-match`: `depth` adds nothing for a 0-length M/=/X operation,
//!   where C adds 1 to the rest of its ring buffer; compared with the reference's run on the
//!   input with those operations removed (D17, proposed);
//! * `d4-outside-record`: a read whose CIGAR covers more bases than SEQ/QUAL hold, where C
//!   reads outside the record (D4, proposed).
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
    clippy::case_sensitive_file_extension_comparisons,
    clippy::fn_params_excessive_bools,
    clippy::map_unwrap_or,
    clippy::format_collect,
    clippy::struct_excessive_bools,
    clippy::naive_bytecount,
    clippy::range_plus_one
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

mod diff_harness;
#[allow(unused_imports)]
use diff_harness::*;

/// The stderr comparison with this file's option table.
fn compare_stderr(r: &[u8], o: &[u8], args: &[&str]) -> Result<(), String> {
    diff_harness::compare_stderr(r, o, args, long_options)
}

/// The long options of the four commands (bam_plcmd.c, bam2depth.c, bedcov.c, coverage.c).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    let c = |ch: u8| i32::from(ch);
    match cmd {
        "mpileup" => {
            let mut v = global_lopts(*b"-\0--\0-");
            v.extend([
                ("rf", 1, 1),
                ("ff", 1, 2),
                ("incl-flags", 1, 1),
                ("excl-flags", 1, 2),
                ("output", 1, 3),
                ("output-QNAME", 0, 5),
                ("output-qname", 0, 5),
                ("illumina1.3+", 0, c(b'6')),
                ("count-orphans", 0, c(b'A')),
                ("bam-list", 1, c(b'b')),
                ("no-BAQ", 0, c(b'B')),
                ("no-baq", 0, c(b'B')),
                ("adjust-MQ", 1, c(b'C')),
                ("adjust-mq", 1, c(b'C')),
                ("max-depth", 1, c(b'd')),
                ("redo-BAQ", 0, c(b'E')),
                ("redo-baq", 0, c(b'E')),
                ("fasta-ref", 1, c(b'f')),
                ("exclude-RG", 1, c(b'G')),
                ("exclude-rg", 1, c(b'G')),
                ("positions", 1, c(b'l')),
                ("region", 1, c(b'r')),
                ("ignore-RG", 0, c(b'R')),
                ("ignore-rg", 0, c(b'R')),
                ("min-MQ", 1, c(b'q')),
                ("min-mq", 1, c(b'q')),
                ("min-BQ", 1, c(b'Q')),
                ("min-bq", 1, c(b'Q')),
                ("ignore-overlaps-removal", 0, c(b'x')),
                ("disable-overlap-removal", 0, c(b'x')),
                ("output-mods", 0, c(b'M')),
                ("output-BP", 0, c(b'O')),
                ("output-bp", 0, c(b'O')),
                ("output-BP-5", 0, 14),
                ("output-bp-5", 0, 14),
                ("output-MQ", 0, c(b's')),
                ("output-mq", 0, c(b's')),
                ("customized-index", 0, c(b'X')),
                ("reverse-del", 0, 6),
                ("output-extra", 1, 7),
                ("output-sep", 1, 8),
                ("output-empty", 1, 9),
                ("no-output-ins", 0, 10),
                ("no-output-ins-mods", 0, 11),
                ("no-output-del", 0, 12),
                ("no-output-ends", 0, 13),
            ]);
            Some(v)
        }
        "depth" => {
            let mut v = vec![
                ("min-MQ", 1, c(b'Q')),
                ("min-mq", 1, c(b'Q')),
                ("min-BQ", 1, c(b'q')),
                ("min-bq", 1, c(b'q')),
                ("excl-flags", 1, c(b'G')),
                ("incl-flags", 1, 1),
                ("require-flags", 1, 2),
            ];
            v.extend(global_lopts(*b"-\0--\0@"));
            Some(v)
        }
        "bedcov" => {
            let mut v = vec![
                ("min-MQ", 1, c(b'Q')),
                ("min-mq", 1, c(b'Q')),
                ("max-depth", 1, c(b'd') + 1000),
            ];
            v.extend(global_lopts(*b"-\0--\0-"));
            Some(v)
        }
        "coverage" => {
            let mut v = global_lopts(*b"-\0--\0-");
            v.extend([
                ("rf", 1, 1),
                ("ff", 1, 2),
                ("incl-flags", 1, 1),
                ("excl-flags", 1, 2),
                ("bam-list", 1, c(b'b')),
                ("min-read-len", 1, c(b'l')),
                ("min-MQ", 1, c(b'q')),
                ("min-mq", 1, c(b'q')),
                ("min-BQ", 1, c(b'Q')),
                ("min-bq", 1, c(b'Q')),
                ("histogram", 0, c(b'm')),
                ("ascii", 0, c(b'A')),
                ("plot-depth", 0, c(b'D')),
                ("output", 1, c(b'o')),
                ("no-header", 0, c(b'H')),
                ("n-bins", 1, c(b'w')),
                ("region", 1, c(b'r')),
                ("help", 0, c(b'h')),
                ("depth", 1, c(b'd')),
                ("min-depth", 1, 3),
            ]);
            Some(v)
        }
        "targetcut" => Some(global_lopts(*b"-\0--f-")),
        "phase" => {
            let mut v = global_lopts(*b"-\0\0\0\0-");
            v.extend([
                ("min-BQ", 1, c(b'Q')),
                ("min-bq", 1, c(b'Q')),
                ("no-PG", 0, 1),
            ]);
            Some(v)
        }
        "consensus" => {
            let mut v = global_lopts(*b"-\0O-T@");
            v.extend([
                ("use-qual", 0, c(b'q')),
                ("no-use-qual", 0, c(b'q') + 1000),
                ("adj-qual", 0, c(b'q') + 100),
                ("no-adj-qual", 0, c(b'q') + 101),
                ("use-MQ", 0, c(b'm') + 1000),
                ("no-use-MQ", 0, c(b'm') + 1001),
                ("adj-MQ", 0, c(b'm') + 100),
                ("no-adj-MQ", 0, c(b'm') + 101),
                ("NM-halo", 1, c(b'h') + 100),
                ("SC-cost", 1, c(b'h') + 101),
                ("scale-MQ", 1, 14),
                ("low-MQ", 1, 9),
                ("high-MQ", 1, 10),
                ("min-depth", 1, c(b'd')),
                ("call-fract", 1, c(b'c')),
                ("het-fract", 1, c(b'H')),
                ("region", 1, c(b'r')),
                ("regions-file", 1, c(b'r') + 1000),
                ("format", 1, c(b'f')),
                ("cutoff", 1, c(b'C')),
                ("ambig", 0, c(b'A')),
                ("line-len", 1, c(b'l')),
                ("default-qual", 1, 1),
                ("het-only", 0, 6),
                ("show-del", 1, 7),
                ("show-ins", 1, 8),
                ("mark-ins", 0, 18),
                ("output", 1, c(b'o')),
                ("incl-flags", 1, 11),
                ("rf", 1, 11),
                ("excl-flags", 1, 12),
                ("ff", 1, 12),
                ("min-MQ", 1, 13),
                ("min-BQ", 1, 16),
                ("P-het", 1, 15),
                ("P-indel", 1, 17),
                ("het-scale", 1, 19),
                ("mode", 1, c(b'm')),
                ("homopoly-fix", 0, c(b'p')),
                ("homopoly-score", 1, c(b'p') + 100),
                ("homopoly-redux", 1, c(b'p') + 200),
                ("qual-calibration", 1, c(b't')),
                ("config", 1, c(b'X')),
                ("ref-qual", 1, 20),
                ("block-size", 1, c(b'Z')),
            ]);
            Some(v)
        }
        _ => None,
    }
}

/// glibc's `-nan` where the reference printed `nan` (ledger D5): `ours` with the sign
/// dropped, when that is the only difference.
fn nan_sign(ours: &[u8], reference: &[u8]) -> Option<Vec<u8>> {
    let s = String::from_utf8_lossy(ours);
    if !s.contains("-nan") {
        return None;
    }
    let v = s.replace("-nan", "nan").into_bytes();
    (v == reference).then_some(v)
}

/// The rows of a consensus pileup without the empty ones (`N 0 * *`) that name a position its
/// contig has already passed (with `--show-del no` a whole contig again, after the first row of
/// the next one).
fn rows_once(v: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len());
    let mut passed: BTreeMap<&[u8], i64> = BTreeMap::new();
    for l in v.split_inclusive(|&c| c == b'\n') {
        let f: Vec<&[u8]> = l.trim_ascii_end().split(|&c| c == b'\t').collect();
        let pos = f
            .get(1)
            .and_then(|p| std::str::from_utf8(p).ok())
            .and_then(|p| p.parse::<i64>().ok());
        let Some(pos) = pos.filter(|_| f.len() == 8) else {
            return v.to_vec();
        };
        let last = passed.entry(f[0]).or_insert(0);
        if pos <= *last && f[2] == b"0" && f[3] == b"0" && f[6] == b"*" && f[7] == b"*" {
            continue;
        }
        *last = (*last).max(pos);
        out.extend_from_slice(l);
    }
    out
}

/// Facts about a case's inputs the mappings need.
#[derive(Default, Clone)]
struct Facts {
    /// some record has SEQ `*` and a CIGAR that consumes query bases (D4 candidates)
    seq_star_query: bool,
    /// the records are not in coordinate order (no BAM is made of them)
    unsorted: bool,
    /// a record starts before the previous one of its reference (depth D17)
    pos_decrease: bool,
    /// the SAM inputs with their 0-length M/=/X operations removed (depth D17), by name
    zero_m: Vec<(String, String)>,
    /// a mapped read ends past the length of its reference (consensus D4 candidates)
    past_end: bool,
    /// a read lies past the end of its FASTA sequence (BAQ D4 candidates)
    no_ref_base: bool,
    /// `phase -k` outside 1-31 (D4 candidates)
    bad_block_length: bool,
    /// a read on which samtools 1.25's consensus never ends (a CIGAR operation 9-15, a D or
    /// N of length 0 its pileup steps into): only the port runs (D4, proposed)
    unknown_op: bool,
    /// an MD tag with a number above 2^31-1 (consensus' strtol, D5 (e))
    md_long: bool,
}

/// One case: both programs on `args` in `dir`, outputs `outs` collected after each run.
fn case(c: &mut Check, dir: &Path, args: &[&str], stdin: Option<&Path>, outs: &[&str], f: &Facts) {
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
    // ledger D4 (proposed): consensus on a CIGAR operation 9-15 never ends in samtools
    // 1.25; the reference is not run, the port must refuse and end
    if f.unknown_op {
        let o = run_in(&c.ours.clone(), dir, args, stdin);
        let oe = String::from_utf8_lossy(&o.2).into_owned();
        if o.0 == 1 && oe.contains("(samtools 1.25 never ends here); refused") {
            c.hit("d4-unknown-cigar-op");
        } else {
            c.fail(format!(
                "{args:?}: no refusal of an unknown CIGAR operation\n{oe}"
            ));
            kept(dir);
        }
        return;
    }
    // ledger D13: with threads C's consensus looks for an index, says that there is none, and
    // keeps its pileup lines in a buffer it never writes (D17): the port does with threads
    // what it does without, so the reference runs without them
    let mut ref_args = args.to_vec();
    if args.first() == Some(&"consensus")
        && let Some(i) = args
            .iter()
            .position(|a| a.starts_with("--thr") || *a == "-@")
    {
        let words = if args[i].contains('=') { 1 } else { 2 };
        ref_args.drain(i..(i + words).min(args.len()));
        c.hit("d13-consensus-threads");
    }
    // ledger D17: the region `.` is the whole file, where the reference writes a line of zeros
    if args.first() == Some(&"coverage")
        && let Some(i) = args.windows(2).position(|w| w == ["-r", "."])
    {
        ref_args.drain(i..i + 2);
        c.hit("d17-region-dot");
    }
    let mut r = run_in(&c.reference.clone(), dir, &ref_args, stdin);
    // how many runs of the phase 4b commands the reference completed with output
    if r.0 == 0 && !r.1.is_empty() {
        match args.first().copied() {
            Some("targetcut") => c.hit("targetcut-ref-output"),
            Some("consensus") => c.hit("consensus-ref-output"),
            _ => {}
        }
    }
    let mut rf = collect(dir);
    let o = run_in(&c.ours.clone(), dir, args, stdin);
    let of = collect(dir);
    let cmd = args.first().copied().unwrap_or("");
    let d4 = |e: &[u8]| {
        let s = String::from_utf8_lossy(e);
        s.contains("samtools 1.25 reads outside the record")
            || s.contains("reads and writes outside the record")
            || s.contains("samtools 1.25 then reads the BQ values")
            || s.contains("samtools 1.25 takes the bytes behind it for a base")
    };
    // ledger D4: refusals where C reads or writes outside a buffer;
    // each needs the input fact that makes it possible
    let refusals: [(&str, bool, &'static str); 5] = [
        // a SEQ-* read: the quality of a deletion is the aux byte behind the record's
        // empty QUAL, and C indexes its tables of 101 values with it
        (
            "indexes the probability tables",
            f.seq_star_query,
            "d4-quality-table",
        ),
        (
            "indexes the table of 101 error probabilities",
            f.seq_star_query,
            "d4-quality-table",
        ),
        (
            "lies outside the reference sequence",
            f.past_end,
            "d4-past-reference-end",
        ),
        (
            "computes BAQ from memory it never set",
            f.no_ref_base,
            "d4-no-reference-base",
        ),
        (
            "shifts a number by more",
            f.bad_block_length,
            "d4-phase-block-length",
        ),
    ];
    let oe = String::from_utf8_lossy(&o.2).into_owned();
    for (text, fact, stage) in refusals {
        if o.0 == 1 && oe.contains(text) {
            if fact && r != o {
                c.hit(stage);
            } else {
                c.fail(format!("{args:?}: {stage} without its input\n{oe}"));
                kept(dir);
            }
            return;
        }
    }
    if o.0 == 1 && oe.contains("never ends here") {
        c.fail(format!(
            "{args:?}: unknown-operation refusal without its input\n{oe}"
        ));
        kept(dir);
        return;
    }
    // ledger D5 (e): the reference's 32-bit long saturates the MD strtol at 2^31-1; the
    // model build computes it and must be equal
    if f.md_long && !cfg!(feature = "model-win32-long") && r != o {
        c.hit("d5-md-strtol-long");
        return;
    }
    // ledger D4: refused where C reads outside the record
    if o.0 == 1 && d4(&o.2) {
        if f.seq_star_query && r != o {
            c.hit("d4-outside-record");
            return;
        }
        if !f.seq_star_query {
            c.fail(format!(
                "{args:?}: D4 refusal without a SEQ-* read\n{}",
                String::from_utf8_lossy(&o.2)
            ));
            kept(dir);
            return;
        }
    }
    // ledger D17 (proposed): depth refuses unsorted reads. Checked against the reference's
    // own run on an equivalent input where C refuses at the same read (see
    // `depth_unsorted_oracle`): stdout, stderr, exit and files exactly.
    // Only where no such input can be built (more than one input, a region or list, a read
    // that cannot be moved before the last position written) the old rule: the port's
    // output a start of the reference's, on a stage of its own
    // (a refusal that the reference gives too, e.g. at a reference that comes back, is for
    // the comparison below)
    if cmd == "depth"
        && o.0 == 1
        && String::from_utf8_lossy(&o.2).contains("Data is not position sorted")
        && !(r.0 == o.0 && crlf_to_lf(&r.1) == o.1)
    {
        if !f.pos_decrease {
            c.fail(format!("{args:?}: unsorted refusal on a sorted input"));
            kept(dir);
            return;
        }
        if let Some((r2, rf2)) = depth_unsorted_oracle(c, dir, args, stdin, outs) {
            let files2: BTreeMap<String, Vec<u8>> = rf2
                .iter()
                .map(|(k, v)| (k.clone(), crlf_to_lf(v)))
                .collect();
            let ok = r2.0 == o.0
                && crlf_to_lf(&r2.1) == o.1
                && files2 == of
                && compare_stderr(&crlf_to_lf(&r2.2), &o.2, args).is_ok();
            if ok {
                c.hit("d17-depth-unsorted-refused");
                if !f.zero_m.is_empty() {
                    c.hit("d17-depth-zero-length-match");
                }
                return;
            }
            c.fail(format!(
                "{args:?}: d17-depth-unsorted-refused: the port is not the equivalent run \
                 (exit {} vs {}; stdout {} vs {} bytes; stderr {:?} vs {:?})",
                r2.0,
                o.0,
                r2.1.len(),
                o.1.len(),
                String::from_utf8_lossy(&r2.2),
                String::from_utf8_lossy(&o.2)
            ));
            kept(dir);
            return;
        }
        if r.0 == 0
            || (r.0 == 1
                && String::from_utf8_lossy(&r.2).contains("Data is not position sorted")
                && crlf_to_lf(&r.1).starts_with(&o.1)
                && r.1 != o.1)
        {
            c.hit("d17-depth-unsorted-fallback");
            return;
        }
    }
    // ledger D17 (proposed): depth and 0-length matches
    let files_differ = rf
        .iter()
        .map(|(k, v)| (k.clone(), crlf_to_lf(v)))
        .collect::<BTreeMap<_, _>>()
        != of;
    if cmd == "depth" && !f.zero_m.is_empty() && (r != o || files_differ) {
        let mut a2: Vec<String> = args.iter().map(|s| (*s).to_string()).collect();
        let mut map = f.zero_m.clone();
        // a file list names the inputs inside it
        if let Ok(list) = std::fs::read_to_string(dir.join("bam.list")) {
            let mut l2 = list.clone();
            for (from, to) in &f.zero_m {
                l2 = l2
                    .lines()
                    .map(|x| {
                        if x == from {
                            format!("{to}\n")
                        } else {
                            format!("{x}\n")
                        }
                    })
                    .collect();
            }
            std::fs::write(dir.join("bam0.list"), l2).expect("list");
            map.push(("bam.list".into(), "bam0.list".into()));
        }
        for (from, to) in &map {
            for x in &mut a2 {
                if x == from {
                    x.clone_from(to);
                }
            }
        }
        let a2r: Vec<&str> = a2.iter().map(String::as_str).collect();
        let mut r2 = run_in(&c.reference.clone(), dir, &a2r, stdin);
        let mut rf2 = collect(dir);
        // the -H line names the inputs: the names of the run without 0-length matches back
        let rename = |v: &mut Vec<u8>| {
            if v.starts_with(b"#CHROM") {
                let end = v.iter().position(|&b| b == b'\n').unwrap_or(v.len());
                let mut head = String::from_utf8_lossy(&v[..end]).into_owned();
                for (from, to) in &f.zero_m {
                    head = head.replace(&format!("\t{to}"), &format!("\t{from}"));
                }
                let mut n = head.into_bytes();
                n.extend_from_slice(&v[end..]);
                *v = n;
            }
        };
        rename(&mut r2.1);
        for v in rf2.values_mut() {
            rename(v);
        }
        let o_file = of.values().next().cloned();
        let rf2_file = rf2.values().next().map(|v| crlf_to_lf(v));
        if r2.0 == o.0 && r2.1 == o.1 && o_file == rf2_file {
            c.hit("d17-depth-zero-length-match");
            r = (r2.0, r2.1, r.2);
            rf = rf2;
        }
    }
    // ledger D17 (2026-12-23): `consensus -f pileup -a` of samtools 1.25 writes the gap in front
    // of every position of a deletion again
    if cmd == "consensus" {
        let once = |v: &mut Vec<u8>, ours: Option<&Vec<u8>>| {
            let u = rows_once(&crlf_to_lf(v));
            if ours.is_some_and(|w| *w != *v && *w == u) {
                *v = u;
                return true;
            }
            false
        };
        let mut hit = once(&mut r.1, Some(&o.1));
        for (k, v) in &mut rf {
            let text = v.windows(2).any(|w| w == b"\r\n");
            if once(v, of.get(k)) {
                hit = true;
                if text {
                    c.hit("win32-text-mode-output-file");
                }
            }
        }
        if hit {
            c.hit("d17-consensus-rows-once");
        }
    }
    let mut ok = true;
    let mut why = String::new();
    if r.0 != o.0 {
        ok = false;
        why.push_str(&format!("exit ref {} ours {}\n", r.0, o.0));
    }
    let mut ours_out = o.1.clone();
    if ours_out != r.1
        && let Some(v) = nan_sign(&ours_out, &r.1)
    {
        c.hit("win32-nan-sign");
        ours_out = v;
    }
    if ours_out != r.1 {
        ok = false;
        let (a, b) = (lines(&r.1), lines(&ours_out));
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
    // stderr: an output that is a directory (D5)
    let mut rerr = r.2.clone();
    let rerr_s = String::from_utf8_lossy(&crlf_to_lf(&rerr)).into_owned();
    if rerr_s.contains(": Permission denied")
        && String::from_utf8_lossy(&o.2).contains(": Is a directory")
    {
        c.hit("win32-directory-as-output");
        rerr = rerr_s
            .replace(": Permission denied", ": Is a directory")
            .into_bytes();
    }
    let rerr = crlf_to_lf(&rerr);
    if let Err(e) = compare_stderr(&rerr, &o.2, args) {
        ok = false;
        why.push_str(&e);
    }
    let keys: std::collections::BTreeSet<&String> = rf.keys().chain(of.keys()).collect();
    for k in keys {
        let (a, b) = (rf.get(k), of.get(k));
        let a2 = a.map(|v| {
            let l = crlf_to_lf(v);
            if &l != v {
                c.hit("win32-text-mode-output-file");
            }
            l
        });
        let mut b2 = b.cloned();
        if let (Some(x), Some(y)) = (&a2, &b2)
            && x != y
            && let Some(v) = nan_sign(y, x)
        {
            c.hit("win32-nan-sign");
            b2 = Some(v);
        }
        if a2 != b2 {
            ok = false;
            why.push_str(&format!("output file {k} differs\n"));
        }
    }
    if !ok {
        c.fail(format!("{args:?}\n{why}"));
        kept(dir);
    }
}

// ---------------------------------------------------------------- inputs

const ACGT: &[u8] = b"ACGT";

fn rand_ref_seq(r: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| {
            let x = r.below(100);
            let c = if x < 2 {
                b'N'
            } else if x < 3 {
                b"RYKMSWBDHV"[r.below(10) as usize]
            } else {
                ACGT[r.below(4) as usize]
            };
            (if r.chance(8) {
                c.to_ascii_lowercase()
            } else {
                c
            }) as char
        })
        .collect()
}

/// A genome: reference names and sequences.
struct Genome {
    refs: Vec<(String, String)>,
}

fn rand_genome(r: &mut Rng) -> Genome {
    let n = 1 + r.below(3) as usize;
    let refs = (0..n)
        .map(|i| {
            let len = 40 + r.below(260) as usize;
            (format!("chr{}", i + 1), rand_ref_seq(r, len))
        })
        .collect();
    Genome { refs }
}

fn fasta(g: &Genome, r: &mut Rng) -> String {
    let w = 10 + r.below(60) as usize;
    let mut s = String::new();
    for (n, q) in &g.refs {
        s.push_str(&format!(">{n} desc\n"));
        for ch in q.as_bytes().chunks(w) {
            s.push_str(&String::from_utf8_lossy(ch));
            s.push('\n');
        }
    }
    s
}

/// A random CIGAR for a read of about `len` query bases: (cigar, query length, ref length).
fn rand_cigar(r: &mut Rng, len: usize, zero_ops: bool) -> (String, usize, usize) {
    let mut ops: Vec<(usize, char)> = Vec::new();
    if r.chance(15) {
        ops.push((1 + r.below(5) as usize, 'S'));
    }
    if r.chance(5) {
        ops.push((1 + r.below(5) as usize, 'H'));
    }
    let mut q = 0;
    let parts = 1 + r.below(4);
    for k in 0..parts {
        let m = 1 + r.below((len / parts as usize).max(1) as u64) as usize;
        ops.push((
            m,
            *['M', 'M', 'M', '=', 'X']
                .get(r.below(5) as usize)
                .unwrap_or(&'M'),
        ));
        q += m;
        if k + 1 < parts {
            let x = r.below(100);
            if x < 30 {
                ops.push((1 + r.below(4) as usize, 'I'));
            } else if x < 60 {
                ops.push((1 + r.below(4) as usize, 'D'));
            } else if x < 68 {
                ops.push((1 + r.below(30) as usize, 'N'));
            } else if x < 74 {
                ops.push((1 + r.below(3) as usize, 'P'));
                ops.push((1 + r.below(3) as usize, 'I'));
            } else if x < 78 {
                ops.push((1 + r.below(2) as usize, 'D'));
                ops.push((1 + r.below(2) as usize, 'D'));
            } else if x < 82 {
                ops.push((1 + r.below(3) as usize, 'I'));
                ops.push((1 + r.below(3) as usize, 'D'));
            } else if zero_ops && x < 86 {
                ops.push((0, 'M'));
            }
        }
    }
    let _ = q;
    if r.chance(15) {
        ops.push((1 + r.below(5) as usize, 'S'));
    }
    if r.chance(4) {
        ops.push((1 + r.below(5) as usize, 'H'));
    }
    let ql: usize = ops
        .iter()
        .filter(|o| "MIS=X".contains(o.1))
        .map(|o| o.0)
        .sum();
    let rl: usize = ops
        .iter()
        .filter(|o| "MDN=X".contains(o.1))
        .map(|o| o.0)
        .sum();
    let s = ops.iter().map(|(n, o)| format!("{n}{o}")).collect();
    (s, ql, rl)
}

struct Rec {
    tid: usize,
    pos: i64,
    line: String,
}

/// The options of the generator.
#[derive(Clone, Copy)]
struct GenOpt {
    seq_star: bool,
    mods: bool,
    zero_ops: bool,
    unsorted: bool,
}

fn qual_string(r: &mut Rng, n: usize) -> String {
    let hi = if r.chance(30) { 94 } else { 42 };
    (0..n).map(|_| (33 + r.below(hi) as u8) as char).collect()
}

/// `MM`/`ML` for a sequence: valid most of the time.
fn rand_mods(r: &mut Rng, seq: &str, rev: bool) -> String {
    let comp = |c: u8| match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    };
    let orig: Vec<u8> = if rev {
        seq.bytes().rev().map(comp).collect()
    } else {
        seq.bytes().collect()
    };
    let base = *b"CANG".get(r.below(4) as usize).unwrap_or(&b'C');
    let count = if base == b'N' {
        orig.len()
    } else {
        orig.iter().filter(|&&c| c == base).count()
    };
    let codes = r.pick(&["m", "h", "mh", "a", "76792", "m"]);
    let ncodes = if codes.bytes().all(|c| c.is_ascii_digit()) {
        1
    } else {
        codes.len()
    };
    let mut deltas = Vec::new();
    let mut used = 0;
    while used < count && deltas.len() < 6 && r.chance(70) {
        let d = r.below(3) as usize;
        if used + d + 1 > count && !r.chance(3) {
            break;
        }
        deltas.push(d);
        used += d + 1;
    }
    let mark = r.pick(&["", "", ".", "?"]);
    let strand = if r.chance(85) { '+' } else { '-' };
    let mut mm = format!("MM:Z:{}{strand}{codes}{mark}", base as char);
    for d in &deltas {
        mm.push_str(&format!(",{d}"));
    }
    if !r.chance(3) {
        mm.push(';');
    }
    let mut n_ml = deltas.len() * ncodes;
    if r.chance(3) {
        n_ml += 1;
    }
    let mut ml = String::from("ML:B:C");
    for _ in 0..n_ml {
        ml.push_str(&format!(",{}", r.below(256)));
    }
    if r.chance(10) {
        mm
    } else {
        format!("{mm}\t{ml}")
    }
}

fn rand_aux(r: &mut Rng, rgs: &[String]) -> String {
    let mut v = Vec::new();
    if r.chance(60) {
        v.push(format!("NM:i:{}", r.below(10)));
    }
    if !rgs.is_empty() && r.chance(80) {
        v.push(format!("RG:Z:{}", rgs[r.below(rgs.len() as u64) as usize]));
    }
    if r.chance(20) {
        v.push(format!("XS:i:-{}", r.below(300)));
    }
    if r.chance(15) {
        v.push(format!("XA:A:{}", (b'a' + r.below(26) as u8) as char));
    }
    if r.chance(15) {
        v.push(format!(
            "XF:f:{}",
            r.pick(&["1.5", "-0.25", "3e-7", "123456789", "0", "1e+30"])
        ));
    }
    if r.chance(10) {
        v.push("XB:B:i,1,-2,3".to_string());
    }
    if r.chance(10) {
        v.push(format!("XH:H:{}", r.pick(&["1AE3", "00"])));
    }
    if r.chance(8) {
        v.push(format!("BQ:Z:{}", r.pick(&["@@@", "ABC"])));
    }
    v.join("\t")
}

/// SAM text (header + records) over a genome.
fn rand_sam(r: &mut Rng, g: &Genome, n: usize, o: GenOpt, rgs: &[String]) -> String {
    let mut h = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (name, s) in &g.refs {
        h.push_str(&format!("@SQ\tSN:{name}\tLN:{}\n", s.len()));
    }
    for (i, rg) in rgs.iter().enumerate() {
        h.push_str(&format!("@RG\tID:{rg}\tSM:s{}\n", i % 2));
    }
    let mut recs: Vec<Rec> = Vec::new();
    let mut k = 0;
    while recs.len() < n {
        k += 1;
        let tid = r.below(g.refs.len() as u64) as usize;
        let rlen = g.refs[tid].1.len() as i64;
        let len = 4 + r.below(36) as usize;
        let (cig, ql, rl) = rand_cigar(r, len, o.zero_ops);
        let pos = 1 + r.below(rlen as u64) as i64;
        let mut flag: u32 = 0;
        let pair = r.chance(45);
        let rev = r.chance(40);
        if rev {
            flag |= 16;
        }
        if r.chance(4) {
            flag |= 256;
        }
        if r.chance(4) {
            flag |= 512;
        }
        if r.chance(4) {
            flag |= 1024;
        }
        if r.chance(3) {
            flag |= 2048;
        }
        if r.chance(3) {
            flag |= 4;
        }
        let star = o.seq_star && r.chance(15);
        let seq: String = if star {
            "*".into()
        } else {
            (0..ql)
                .map(|_| {
                    if r.chance(3) {
                        'N'
                    } else {
                        ACGT[r.below(4) as usize] as char
                    }
                })
                .collect()
        };
        let qual = if star || r.chance(4) {
            "*".to_string()
        } else {
            qual_string(r, ql)
        };
        let mapq = if r.chance(5) { 255 } else { r.below(70) };
        let mut aux = rand_aux(r, rgs);
        if o.mods && !star && r.chance(40) {
            let m = rand_mods(r, &seq, rev);
            aux = if aux.is_empty() {
                m
            } else {
                format!("{aux}\t{m}")
            };
        }
        let tab_aux = if aux.is_empty() {
            String::new()
        } else {
            format!("\t{aux}")
        };
        let rname = &g.refs[tid].0;
        let qn = format!("q{k}");
        if pair {
            // a pair; the mate overlaps when it starts within the read
            let mpos = (pos + r.below((rl as u64).max(1) + 5) as i64).min(rlen);
            let proper = if r.chance(80) { 2 } else { 0 };
            let f1 = flag | 1 | proper | 64 | if r.chance(50) { 32 } else { 0 };
            let f2 = (flag & !16 & !4)
                | 1
                | proper
                | 128
                | if f1 & 32 != 0 { 16 } else { 0 }
                | if flag & 16 != 0 { 32 } else { 0 };
            let tlen = mpos + len as i64 - pos;
            let (cig2, ql2, _) = rand_cigar(r, len, o.zero_ops);
            let seq2: String = (0..ql2)
                .map(|_| ACGT[r.below(4) as usize] as char)
                .collect();
            let qual2 = qual_string(r, ql2);
            recs.push(Rec {
                tid,
                pos,
                line: format!("{qn}\t{f1}\t{rname}\t{pos}\t{mapq}\t{cig}\t=\t{mpos}\t{tlen}\t{seq}\t{qual}{tab_aux}\n"),
            });
            recs.push(Rec {
                tid,
                pos: mpos,
                line: format!("{qn}\t{f2}\t{rname}\t{mpos}\t{}\t{cig2}\t=\t{pos}\t{}\t{seq2}\t{qual2}{tab_aux}\n", r.below(70), -tlen),
            });
        } else {
            recs.push(Rec {
                tid,
                pos,
                line: format!(
                    "{qn}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cig}\t*\t0\t0\t{seq}\t{qual}{tab_aux}\n"
                ),
            });
        }
    }
    recs.sort_by_key(|x| (x.tid, x.pos));
    if o.unsorted {
        let n = recs.len();
        if n > 2 {
            let i = r.below(n as u64 - 1) as usize;
            recs.swap(i, i + 1);
        }
    }
    let mut s = h;
    // a few unmapped reads at the end
    for x in recs {
        s.push_str(&x.line);
    }
    if r.chance(20) {
        s.push_str("u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n");
    }
    s
}

/// `bam_str2flag` for the names and numbers the harness passes (`-1` when unknown).
fn str2flag(s: &str) -> i64 {
    if let Some(h) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        return i64::from_str_radix(h, 16).unwrap_or(-1);
    }
    if s.bytes().all(|b| b.is_ascii_digit()) && !s.is_empty() {
        return s.parse().unwrap_or(-1);
    }
    let mut f = 0;
    for n in s.split(',') {
        f |= match n {
            "PAIRED" => 1,
            "PROPER_PAIR" => 2,
            "UNMAP" => 4,
            "MUNMAP" => 8,
            "REVERSE" => 16,
            "MREVERSE" => 32,
            "READ1" => 64,
            "READ2" => 128,
            "SECONDARY" => 256,
            "QCFAIL" => 512,
            "DUP" => 1024,
            "SUPPLEMENTARY" => 2048,
            _ => return -1,
        };
    }
    f
}

/// The reference span of a CIGAR text and its query bases (M I = X, and S).
fn cigar_spans(cig: &str) -> Option<(Vec<(u64, char)>, i64)> {
    if cig == "*" {
        return Some((Vec::new(), 0));
    }
    let mut ops = Vec::new();
    let mut num = String::new();
    let mut rlen = 0i64;
    for ch in cig.chars() {
        if ch.is_ascii_digit() {
            num.push(ch);
        } else {
            let n: u64 = num.parse().ok()?;
            num.clear();
            if "MDN=X".contains(ch) {
                rlen += i64::try_from(n).ok()?;
            }
            ops.push((n, ch));
        }
    }
    Some((ops, rlen))
}

/// C's `qlen_used` (bam2depth.c 124-157): SEQ's length less its outer soft clips, or with
/// SEQ `*` the M I = X operations.
fn qlen_used(ops: &[(u64, char)], seq: &str) -> u64 {
    if seq == "*" {
        return ops
            .iter()
            .filter(|(_, c)| "MI=X".contains(*c))
            .map(|(n, _)| *n)
            .sum();
    }
    let mut l = seq.len() as u64;
    let mut kl = 0;
    while kl < ops.len() && ops[kl].1 == 'S' {
        l = l.wrapping_sub(ops[kl].0);
        kl += 1;
    }
    let mut kr = ops.len();
    while kr > kl + 1 && ops[kr - 1].1 == 'S' {
        l = l.wrapping_sub(ops[kr - 1].0);
        kr -= 1;
    }
    l
}

/// Ledger D17 (g): the reference's own run on an equivalent input where C refuses at the
/// read the port refuses. The input (one SAM file, no region, no list) is cut before the
/// first read that `depth` takes and that starts before the previous one on its reference,
/// and that read is appended moved to position 1, so that it ends before the last position
/// written: C refuses it at once with its own message, as the port refuses the read itself
/// (neither flushes anything for it). The 0-length matches are taken out as well (D17 h:
/// the port adds nothing for them). `None` when no such input can be built.
fn depth_unsorted_oracle(
    c: &Check,
    dir: &Path,
    args: &[&str],
    stdin: Option<&Path>,
    outs: &[&str],
) -> Option<(Out, BTreeMap<String, Vec<u8>>)> {
    if stdin.is_some() {
        return None;
    }
    let mut skip: i64 = 4 | 256 | 512 | 1024;
    let (mut incl, mut req, mut minq, mut minl) = (0i64, 0i64, 0i64, 0u64);
    let mut inputs = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = args[i];
        let v = args.get(i + 1).copied().unwrap_or("");
        match a {
            "-g" | "-G" | "--incl-flags" | "--require-flags" => {
                let f = str2flag(v);
                if f < 0 {
                    return None;
                }
                match a {
                    "-g" => skip &= !f,
                    "-G" => skip |= f,
                    "--incl-flags" => incl |= f,
                    _ => req |= f,
                }
                i += 2;
            }
            "-Q" => {
                minq = v.parse().ok()?;
                i += 2;
            }
            "-l" => {
                minl = v.parse().ok()?;
                i += 2;
            }
            "-q" | "-o" | "-b" => i += 2,
            "-r" | "-f" | "--reference" | "-X" => return None,
            _ if a.starts_with('-') && a != "-" => i += 1,
            _ => {
                inputs.push(a);
                i += 1;
            }
        }
    }
    let [inp] = inputs.as_slice() else {
        return None;
    };
    if !inp.ends_with(".sam") {
        return None;
    }
    let text = std::fs::read_to_string(dir.join(inp)).ok()?;
    let tids: Vec<String> = text
        .lines()
        .filter_map(|l| l.strip_prefix("@SQ\t"))
        .filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")))
        .map(str::to_string)
        .collect();
    let lines: Vec<&str> = text.lines().collect();
    let (mut last_ref, mut prev_pos, mut last_output) = (-99i64, i64::MIN, 0i64);
    let mut cut = None;
    for (k, l) in lines.iter().enumerate() {
        if l.starts_with('@') {
            continue;
        }
        let w: Vec<&str> = l.split('\t').collect();
        if w.len() < 11 {
            return None;
        }
        let Some(tid) = tids.iter().position(|t| t == w[2]) else {
            if w[2] == "*" {
                continue;
            }
            return None;
        };
        let tid = tid as i64;
        let flag: i64 = w[1].parse().ok()?;
        let mapq: i64 = w[4].parse().ok()?;
        let (ops, rlen) = cigar_spans(w[5])?;
        if flag & skip != 0
            || (incl != 0 && flag & incl == 0)
            || flag & req != req
            || mapq < minq
            || (minl > 0 && qlen_used(&ops, w[9]) < minl)
        {
            continue;
        }
        let pos0: i64 = w[3].parse::<i64>().ok()? - 1;
        if tid < last_ref {
            return None;
        }
        if tid == last_ref && pos0 < prev_pos {
            // the read moved to position 1: bam_endpos is its reference length (one past
            // the end), or 1 without reference bases; it must end before the last position
            // written for C to refuse it at once
            let end = if rlen > 0 { rlen } else { 1 };
            if end < last_output {
                cut = Some((k, w));
            }
            break;
        }
        // (a new reference starts the output at the read; later reads move it forward)
        if tid != last_ref || last_output < pos0 {
            last_output = pos0;
        }
        last_ref = tid;
        prev_pos = pos0;
    }
    let (k, w) = cut?;
    let mut x: Vec<String> = w.iter().map(|s| (*s).to_string()).collect();
    x[3] = "1".into();
    let mut o = lines[..k].join("\n");
    o.push('\n');
    o.push_str(&x.join("\t"));
    o.push('\n');
    let o = without_zero_matches(&o);
    let td = tempfile::tempdir().ok()?;
    for e in std::fs::read_dir(dir).ok()?.flatten() {
        if e.path().is_file() {
            std::fs::copy(e.path(), td.path().join(e.file_name())).ok()?;
        }
    }
    std::fs::write(td.path().join(inp), o).ok()?;
    for n in outs {
        let _ = std::fs::remove_file(td.path().join(n));
    }
    let r = run_in(&c.reference.clone(), td.path(), args, None);
    let mut rf = BTreeMap::new();
    for n in outs {
        if let Ok(v) = std::fs::read(td.path().join(n)) {
            rf.insert((*n).to_string(), v);
        }
    }
    Some((r, rf))
}

/// The SAM text with its 0-length M/=/X operations removed (`5M0M5M` -> `5M5M`).
fn without_zero_matches(sam: &str) -> String {
    let mut out = String::new();
    for l in sam.split_inclusive('\n') {
        if l.starts_with('@') {
            out.push_str(l);
            continue;
        }
        let mut f: Vec<String> = l
            .trim_end_matches('\n')
            .split('\t')
            .map(str::to_string)
            .collect();
        if f.len() > 5 {
            let c = f[5].clone();
            let mut n = String::new();
            let mut num = String::new();
            for ch in c.chars() {
                if ch.is_ascii_digit() {
                    num.push(ch);
                } else {
                    if !(num == "0" && "M=X".contains(ch)) {
                        n.push_str(&num);
                        n.push(ch);
                    }
                    num.clear();
                }
            }
            f[5] = n;
        }
        out.push_str(&f.join("\t"));
        out.push('\n');
    }
    out
}

fn facts_of(sam: &str) -> Facts {
    let mut f = Facts::default();
    let mut last: BTreeMap<String, i64> = BTreeMap::new();
    let mut order: Vec<String> = Vec::new();
    for l in sam.lines().filter(|l| !l.starts_with('@')) {
        let x: Vec<&str> = l.split('\t').collect();
        if x.len() < 11 {
            continue;
        }
        let cig = x[5];
        if x[9] == "*" && cig.contains(['M', '=', 'X', 'I', 'S']) {
            f.seq_star_query = true;
        }
        if x[10] == "*" && cig.contains(['M', '=', 'X']) {
            // QUAL * is stored as 0xff bytes: inside the record, nothing to map
        }
        let pos: i64 = x[3].parse().unwrap_or(0);
        if let Some(&p) = last.get(x[2])
            && pos < p
        {
            f.unsorted = true;
            f.pos_decrease = true;
        }
        // a reference that comes back after another one started
        if x[2] != "*" && last.contains_key(x[2]) && order.last().map(String::as_str) != Some(x[2])
        {
            f.unsorted = true;
        }
        if order.last().map(String::as_str) != Some(x[2]) {
            order.push(x[2].to_string());
        }
        last.insert(x[2].to_string(), pos);
    }
    f
}

/// One random input set in `dir`: `ref.fa(.fai)`, `a.sam`, `a.bam(.bai)`, `b.bam(.bai)`,
/// `regions.bed`, `bam.list`, `rg.txt`.
fn make_inputs(c: &Check, r: &mut Rng, dir: &Path, o: GenOpt) -> (Genome, Facts) {
    let g = rand_genome(r);
    std::fs::write(dir.join("ref.fa"), fasta(&g, r)).expect("fa");
    c.make(dir, &["faidx", "ref.fa"]);
    let rgs: Vec<String> = (0..r.below(3)).map(|i| format!("rg{i}")).collect();
    let mut facts = Facts::default();
    for name in ["a", "b"] {
        let big = r.chance(10);
        let n = 1 + r.below(if big { 300 } else { 40 }) as usize;
        let sam = rand_sam(r, &g, n, o, &rgs);
        let f = facts_of(&sam);
        facts.seq_star_query |= f.seq_star_query;
        facts.unsorted |= f.unsorted;
        facts.pos_decrease |= f.pos_decrease;
        std::fs::write(dir.join(format!("{name}.sam")), &sam).expect("sam");
        if without_zero_matches(&sam) != sam {
            std::fs::write(dir.join(format!("{name}0.sam")), without_zero_matches(&sam))
                .expect("sam0");
            facts
                .zero_m
                .push((format!("{name}.sam"), format!("{name}0.sam")));
        }
        if !f.unsorted {
            c.make(
                dir,
                &[
                    "view",
                    "-b",
                    "-o",
                    &format!("{name}.bam"),
                    &format!("{name}.sam"),
                ],
            );
            c.make(dir, &["index", &format!("{name}.bam")]);
            if facts
                .zero_m
                .iter()
                .any(|(a, _)| a == &format!("{name}.sam"))
            {
                c.make(
                    dir,
                    &[
                        "view",
                        "-b",
                        "-o",
                        &format!("{name}0.bam"),
                        &format!("{name}0.sam"),
                    ],
                );
                c.make(dir, &["index", &format!("{name}0.bam")]);
                facts
                    .zero_m
                    .push((format!("{name}.bam"), format!("{name}0.bam")));
            }
        }
    }
    let mut bed = String::new();
    for _ in 0..1 + r.below(4) {
        let (n, s) = &g.refs[r.below(g.refs.len() as u64) as usize];
        let b = r.below(s.len() as u64);
        let e = b + r.below(60);
        bed.push_str(&format!("{n}\t{b}\t{e}\n"));
    }
    if r.chance(10) {
        bed.push_str("chrX\t1\t5\n");
    }
    std::fs::write(dir.join("regions.bed"), bed).expect("bed");
    std::fs::write(
        dir.join("rg.txt"),
        rgs.iter()
            .take(1)
            .map(|s| format!("{s}\n"))
            .collect::<String>(),
    )
    .expect("rg");
    (g, facts)
}

fn rand_region(r: &mut Rng, g: &Genome) -> String {
    let (n, s) = &g.refs[r.below(g.refs.len() as u64) as usize];
    let l = s.len() as u64;
    match r.below(10) {
        0 => n.clone(),
        1 => format!("{n}:{}", 1 + r.below(l)),
        2 => "chrNone:1-10".into(),
        _ => {
            let b = 1 + r.below(l);
            format!("{n}:{b}-{}", b + r.below(80))
        }
    }
}

fn input_names(r: &mut Rng, facts: &Facts, indexed: bool) -> Vec<&'static str> {
    let bam_ok = !facts.unsorted;
    let mut v = Vec::new();
    let many = r.chance(30);
    for _ in 0..1 + r.below(if many { 3 } else { 1 }) {
        v.push(if bam_ok && (indexed || r.chance(60)) {
            if r.chance(50) { "a.bam" } else { "b.bam" }
        } else if r.chance(50) {
            "a.sam"
        } else {
            "b.sam"
        });
    }
    v
}

// ---------------------------------------------------------------- mpileup

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn mpileup_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("mp{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let go = GenOpt {
            seq_star: r.chance(15),
            mods: r.chance(30),
            zero_ops: r.chance(10),
            unsorted: r.chance(5),
        };
        let (g, facts) = make_inputs(&c, &mut r, &dir, go);
        let mut a: Vec<String> = vec!["mpileup".into()];
        let with_ref = r.chance(55);
        if with_ref {
            a.push("-f".into());
            a.push("ref.fa".into());
            c.hit("mpileup-ref");
            if r.chance(25) {
                a.push("-B".into());
            } else {
                c.hit("mpileup-baq");
                if r.chance(20) {
                    a.push("-E".into());
                    c.hit("mpileup-redo-baq");
                }
            }
            if r.chance(15) {
                a.push("-C".into());
                a.push("50".into());
                c.hit("mpileup-capq");
            }
        } else if r.chance(50) {
            a.push("-B".into());
        }
        let mut region = false;
        if r.chance(25) && !facts.unsorted {
            a.push("-r".into());
            a.push(rand_region(&mut r, &g));
            region = true;
            c.hit("mpileup-region");
        }
        if r.chance(15) {
            a.push("-l".into());
            a.push("regions.bed".into());
            c.hit("mpileup-bed");
        }
        if r.chance(20) {
            let aa = if r.chance(50) { "-a" } else { "-aa" };
            a.push(aa.into());
            c.hit(if aa == "-a" {
                "mpileup-a"
            } else {
                "mpileup-aa"
            });
        }
        if r.chance(30) {
            a.push("-x".into());
        } else {
            c.hit("mpileup-overlaps");
        }
        for (p, opt) in [
            (15, "-A"),
            (5, "-6"),
            (10, "-R"),
            (15, "-s"),
            (15, "-O"),
            (8, "--output-BP-5"),
            (8, "--output-QNAME"),
            (10, "--reverse-del"),
            (8, "--no-output-ends"),
            (5, "--no-output-ins-mods"),
        ] {
            if r.chance(p) {
                a.push(opt.into());
            }
        }
        for _ in 0..r.below(3) {
            if r.chance(30) {
                a.push("--no-output-ins".into());
            }
            if r.chance(30) {
                a.push("--no-output-del".into());
            }
        }
        if go.mods && r.chance(60) {
            a.push("-M".into());
            c.hit("mpileup-mods");
        }
        if r.chance(20) {
            a.push("--output-extra".into());
            a.push(
                r.pick(&[
                    "NM,RG",
                    "FLAG,POS,MAPQ,QNAME",
                    "XS,XA,XF,XB,XH,ZZ",
                    "RNAME,RNEXT,PNEXT,RLEN,ENDPOS,MM,ML",
                    "BQ,ZQ,NM",
                    "CIGAR,NM,TOOLONG",
                ])
                .into(),
            );
            if r.chance(30) {
                a.push("--output-sep".into());
                a.push(r.pick(&[";", "|", ":"]).into());
            }
            if r.chance(30) {
                a.push("--output-empty".into());
                a.push(r.pick(&["-", "."]).into());
            }
            c.hit("mpileup-extra");
        }
        if r.chance(15) {
            a.push("-q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(30) {
            a.push("-Q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(15) {
            a.push("-d".into());
            a.push(r.pick(&["1", "2", "5", "0", "50"]).into());
            c.hit("mpileup-max-depth");
        }
        if r.chance(10) {
            a.push("--ff".into());
            a.push(r.pick(&["0", "UNMAP", "0x704", "SECONDARY,DUP"]).into());
        }
        if r.chance(8) {
            a.push("--rf".into());
            a.push(r.pick(&["PAIRED", "0x10", "READ1"]).into());
        }
        if r.chance(8) {
            a.push("-G".into());
            a.push("rg.txt".into());
        }
        let mut outs = Vec::new();
        if r.chance(10) {
            a.push("-o".into());
            a.push("out.txt".into());
            outs.push("out.txt");
            c.hit("mpileup-output-file");
        }
        let names = input_names(&mut r, &facts, region);
        if r.chance(10) && !facts.unsorted {
            std::fs::write(
                dir.join("bam.list"),
                names.iter().map(|n| format!("{n}\n")).collect::<String>(),
            )
            .expect("list");
            a.push("-b".into());
            a.push("bam.list".into());
            c.hit("mpileup-bam-list");
        } else {
            for nm in &names {
                a.push((*nm).into());
            }
        }
        if names.len() > 1 {
            c.hit("mpileup-multi");
        }
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &outs, &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "mpileup",
        seed,
        &[
            ("mpileup-ref", m(55)),
            ("mpileup-baq", m(40)),
            ("mpileup-region", m(20)),
            ("mpileup-bed", m(15)),
            ("mpileup-a", m(10)),
            ("mpileup-aa", m(10)),
            ("mpileup-overlaps", m(70)),
            ("mpileup-extra", m(20)),
            ("mpileup-max-depth", m(15)),
            ("mpileup-multi", m(10)),
            ("mpileup-capq", m(8)),
            ("mpileup-redo-baq", m(8)),
            ("mpileup-output-file", m(10)),
            ("mpileup-bam-list", m(9)),
        ],
    );
}

// ---------------------------------------------------------------- depth

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn depth_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0xde97);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("dp{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let go = GenOpt {
            seq_star: r.chance(10),
            mods: false,
            zero_ops: r.chance(15),
            unsorted: r.chance(8),
        };
        let (g, facts) = make_inputs(&c, &mut r, &dir, go);
        let mut a: Vec<String> = vec!["depth".into()];
        let mut region = false;
        if r.chance(25) && !facts.unsorted {
            a.push("-r".into());
            a.push(rand_region(&mut r, &g));
            region = true;
            c.hit("depth-region");
        }
        if r.chance(15) {
            a.push("-b".into());
            a.push("regions.bed".into());
            c.hit("depth-bed");
        }
        if r.chance(30) {
            a.push(r.pick(&["-a", "-aa", "-a"]).into());
            c.hit("depth-all");
        }
        for (p, opt) in [(20, "-J"), (25, "-s"), (15, "-H")] {
            if r.chance(p) {
                a.push(opt.into());
                if opt == "-s" {
                    c.hit("depth-overlaps");
                }
            }
        }
        if r.chance(20) {
            a.push("-q".into());
            a.push(r.below(40).to_string());
            c.hit("depth-min-bq");
        }
        if r.chance(15) {
            a.push("-Q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(10) {
            a.push("-l".into());
            a.push(r.below(30).to_string());
        }
        if r.chance(10) {
            a.push(
                r.pick(&["-g", "-G", "--incl-flags", "--require-flags"])
                    .into(),
            );
            a.push(
                r.pick(&["QCFAIL", "0x100", "PAIRED,PROPER_PAIR", "2048", "READ1"])
                    .into(),
            );
            c.hit("depth-flags");
        }
        let mut outs = Vec::new();
        if r.chance(8) {
            a.push("-o".into());
            a.push("out.txt".into());
            outs.push("out.txt");
        }
        let names = input_names(&mut r, &facts, region);
        if names.len() > 1 {
            c.hit("depth-multi");
        }
        if r.chance(8) && !facts.unsorted {
            std::fs::write(
                dir.join("bam.list"),
                names.iter().map(|n| format!("{n}\n")).collect::<String>(),
            )
            .expect("list");
            a.push("-f".into());
            a.push("bam.list".into());
        } else {
            for nm in &names {
                a.push((*nm).into());
            }
        }
        if facts.unsorted {
            c.hit("depth-unsorted-input");
        }
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &outs, &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "depth",
        seed,
        &[
            ("depth-region", m(23)),
            ("depth-bed", m(15)),
            ("depth-all", m(30)),
            ("depth-overlaps", m(25)),
            ("depth-min-bq", m(20)),
            ("depth-flags", m(10)),
            ("depth-multi", m(10)),
            ("depth-unsorted-input", m(8)),
        ],
    );
}

// ---------------------------------------------------------------- bedcov

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn bedcov_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0xbedc);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("bc{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let go = GenOpt {
            seq_star: r.chance(10),
            mods: false,
            zero_ops: false,
            unsorted: false,
        };
        let (g, facts) = make_inputs(&c, &mut r, &dir, go);
        // a BED with comments, headers, track lines, bad lines
        let mut bed = String::new();
        if r.chance(20) {
            bed.push_str(r.pick(&[
                "#chrom\tchromStart\tchromEnd\tname\n",
                "# a comment\n",
                "#chrom\tbeg\n",
            ]));
        }
        for _ in 0..1 + r.below(6) {
            let (nm, s) = &g.refs[r.below(g.refs.len() as u64) as usize];
            let b = r.below(s.len() as u64 + 5);
            let e = b + r.below(80);
            match r.below(30) {
                0 => bed.push_str("track name=x\n"),
                1 => bed.push_str("browser position x\n"),
                2 => bed.push_str("chrX\t1\t5\n"),
                3 => bed.push_str(&format!("{nm}\t{e}\t{b}\n")),
                4 => bed.push_str(&format!("{nm}\n")),
                5 => bed.push('\n'),
                6 => bed.push_str(&format!("{nm} {b} {e} name\n")),
                7 => bed.push_str(&format!("{nm}\t{b}\tx\n")),
                _ => bed.push_str(&format!("{nm}\t{b}\t{e}\tn{it}\t0\t+\r\n")),
            }
        }
        std::fs::write(dir.join("cov.bed"), bed).expect("bed");
        let mut a: Vec<String> = vec!["bedcov".into()];
        for (p, opt) in [(20, "-j"), (25, "-c"), (25, "-H")] {
            if r.chance(p) {
                a.push(opt.into());
            }
        }
        if r.chance(30) {
            a.push("-d".into());
            a.push(r.below(4).to_string());
            c.hit("bedcov-depth");
        }
        if r.chance(15) {
            a.push("-Q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(10) {
            a.push("--max-depth".into());
            a.push(r.pick(&["1", "3", "100"]).into());
            c.hit("bedcov-max-depth");
        }
        if r.chance(15) {
            a.push(r.pick(&["-g", "-G"]).into());
            a.push(r.pick(&["QCFAIL", "1024", "SECONDARY", "0x800"]).into());
            c.hit("bedcov-flags");
        }
        a.push("cov.bed".into());
        let many = r.chance(30);
        let k = 1 + r.below(if many { 3 } else { 1 });
        let x = r.chance(10);
        let mut names = Vec::new();
        for _ in 0..k {
            names.push(r.pick(&["a.bam", "b.bam"]).to_string());
        }
        if k > 1 {
            c.hit("bedcov-multi");
        }
        if x {
            a.insert(1, "-X".into());
            let idx: Vec<String> = names.iter().map(|n| format!("{n}.bai")).collect();
            a.extend(names);
            a.extend(idx);
        } else {
            a.extend(names);
        }
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &[], &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "bedcov",
        seed,
        &[
            ("bedcov-depth", m(30)),
            ("bedcov-max-depth", m(10)),
            ("bedcov-flags", m(15)),
            ("bedcov-multi", m(20)),
        ],
    );
}

// ---------------------------------------------------------------- coverage

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn coverage_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0xc0fe);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("cv{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let go = GenOpt {
            seq_star: r.chance(15),
            mods: false,
            zero_ops: r.chance(5),
            unsorted: r.chance(4),
        };
        let (g, facts) = make_inputs(&c, &mut r, &dir, go);
        let mut a: Vec<String> = vec!["coverage".into()];
        let mut region = false;
        if r.chance(25) && !facts.unsorted {
            a.push("-r".into());
            a.push(rand_region(&mut r, &g));
            region = true;
            c.hit("coverage-region");
        }
        match r.below(10) {
            0 | 1 => {
                a.push("-m".into());
                c.hit("coverage-histogram");
            }
            2 => {
                a.push("-A".into());
                c.hit("coverage-histogram");
            }
            3 => {
                a.push("-D".into());
                c.hit("coverage-histogram");
            }
            4 => {
                a.push("-w".into());
                a.push(r.pick(&["7", "13", "30", "0", "-3"]).into());
                c.hit("coverage-histogram");
            }
            _ => c.hit("coverage-table"),
        }
        if r.chance(15) {
            a.push("-H".into());
        }
        if r.chance(20) {
            a.push("-q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(20) {
            a.push("-Q".into());
            a.push(r.below(40).to_string());
        }
        if r.chance(10) {
            a.push("-l".into());
            a.push(r.below(30).to_string());
        }
        if r.chance(10) {
            a.push("--min-depth".into());
            a.push(r.pick(&["0", "2", "3"]).into());
        }
        if r.chance(10) {
            a.push("-d".into());
            a.push(r.pick(&["0", "1", "2", "-1"]).into());
        }
        if r.chance(10) {
            a.push(r.pick(&["--rf", "--ff"]).into());
            a.push(r.pick(&["0", "PAIRED", "0x904"]).into());
        }
        let mut outs = Vec::new();
        if r.chance(10) {
            a.push("-o".into());
            a.push("out.txt".into());
            outs.push("out.txt");
        }
        let names = input_names(&mut r, &facts, region);
        if names.len() > 1 {
            c.hit("coverage-multi");
        }
        for nm in &names {
            a.push((*nm).into());
        }
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &outs, &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "coverage",
        seed,
        &[
            ("coverage-region", m(23)),
            ("coverage-histogram", m(50)),
            ("coverage-table", m(50)),
            ("coverage-multi", m(10)),
        ],
    );
}

// ---------------------------------------------------------------- fixed cases

fn src_test_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC")
        .map_or_else(
            || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
            PathBuf::from,
        )
        .join("test")
}

/// Fixed cases for everything rare: the upstream fixtures through both programs, error
/// paths, every mapped difference of the ledger, damaged inputs.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn pileup_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    let d = tmp.path().join("mp");
    std::fs::create_dir(&d).expect("mkdir");
    let src = src_test_dir();
    for sub in ["mpileup", "bedcov"] {
        for e in std::fs::read_dir(src.join(sub))
            .expect("fixtures")
            .flatten()
        {
            if e.path().is_file() {
                std::fs::copy(e.path(), d.join(e.file_name())).expect("copy");
            }
        }
    }
    std::fs::copy(src.join("dat/sample.sam"), d.join("sample.sam")).expect("copy");
    std::fs::copy(src.join("dat/view.001.sam"), d.join("view.001.sam")).expect("copy");
    c.make(&d, &["view", "-h", "mpileup.1.bam", "-o", "mpileup.1.sam"]);
    c.make(&d, &["view", "-b", "-o", "overlap50.bam", "overlap50.sam"]);
    c.make(&d, &["view", "-b", "-o", "anomalous.bam", "anomalous.sam"]);
    for k in 1..=3 {
        c.make(
            &d,
            &[
                "view",
                "-b",
                "-o",
                &format!("xx#depth{k}.bam"),
                &format!("xx#depth{k}.sam"),
            ],
        );
        c.make(&d, &["index", &format!("xx#depth{k}.bam")]);
    }
    c.make(
        &d,
        &[
            "view",
            "-H",
            "-b",
            "-o",
            "xx#depth-noreads.bam",
            "xx#depth1.sam",
        ],
    );
    c.make(&d, &["index", "mpileup.2.bam"]);
    c.make(&d, &["index", "mpileup.3.bam"]);
    let h = "@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n";
    let w = |n: &str, s: String| std::fs::write(d.join(n), s).expect("write");
    w(
        "unsorted.sam",
        format!(
            "{h}r1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\nr2\t0\tc1\t20\t60\t40M\t*\t0\t0\t{}\t{}\n",
            "A".repeat(40),
            "I".repeat(40)
        ),
    );
    w(
        "unsorted2.sam",
        format!(
            "{h}r1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\nr3\t0\tc1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n"
        ),
    );
    w(
        "unsorted3.sam",
        format!(
            "{h}r4\t0\tc2\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\nr1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n"
        ),
    );
    w(
        "zerom.sam",
        format!(
            "{h}z1\t0\tc1\t10\t60\t5M0M5M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\nz2\t0\tc1\t12\t60\t3M\t*\t0\t0\tAAA\tIII\n"
        ),
    );
    w(
        "zerom0.sam",
        format!(
            "{h}z1\t0\tc1\t10\t60\t5M5M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\nz2\t0\tc1\t12\t60\t3M\t*\t0\t0\tAAA\tIII\n"
        ),
    );
    for (n, q2) in [("ovmm.sam", "55I55I"), ("ovmm2.sam", "555555")] {
        w(
            n,
            format!(
                "@SQ\tSN:c1\tLN:100\np1\t99\tc1\t10\t60\t6M\t=\t12\t8\tACGTAC\tIIIIII\n\
                 p1\t147\tc1\t12\t60\t6M\t=\t10\t-8\tGTTCGT\t{q2}\n"
            ),
        );
    }
    w(
        "seqstar.sam",
        format!("{h}s1\t0\tc1\t10\t60\t10M\t*\t0\t0\t*\t*\tNM:i:0\n"),
    );
    w(
        "pairstar.sam",
        format!(
            "{h}p1\t99\tc1\t10\t60\t10M\t=\t12\t12\t*\t*\np1\t147\tc1\t12\t60\t10M\t=\t10\t-12\tAAAAAAAAAA\tIIIIIIIIII\n"
        ),
    );
    w(
        "bqzq.sam",
        format!(
            "{h}b1\t0\tc1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tZQ:Z:@@@@@\tBQ:Z:AAAAA\nb2\t0\tc1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tBQ:Z:AAAAA\tZQ:Z:@@@@@\n"
        ),
    );
    w(
        "c.fa",
        format!(">c1\n{}\n>c2\n{}\n", "ACGT".repeat(25), "TTGCA".repeat(20)),
    );
    c.make(&d, &["faidx", "c.fa"]);
    w("list_ok.txt", "mpileup.1.bam\nmpileup.2.bam   \n\n".into());
    w("list_bad.txt", "mpileup.1.bam\nnosuch.bam\n".into());
    w("list_empty.txt", "\n  \n".into());
    w("rg.txt", "ERR013140 ERR013140\nSRR065390\n".into());
    // a truncated BAM
    let full = std::fs::read(d.join("mpileup.1.bam")).expect("bam");
    std::fs::write(d.join("cut.bam"), &full[..full.len() * 2 / 3]).expect("cut");
    std::fs::write(
        d.join("cut.bam.bai"),
        std::fs::read(d.join("mpileup.1.bam.bai")).expect("bai"),
    )
    .expect("bai");
    let mut f = Facts::default();
    let lines_of = |s: &str| -> Vec<String> { s.lines().map(str::to_string).collect() };
    let cases = lines_of(include_str!("data/pileup_edge_cases.txt"));
    for l in cases {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let (stage, rest) = l.split_once(' ').unwrap_or(("", l));
        f.seq_star_query = stage == "d4";
        f.unsorted = stage == "unsorted";
        f.pos_decrease = f.unsorted;
        f.zero_m = if stage == "zerom" {
            vec![("zerom.sam".into(), "zerom0.sam".into())]
        } else {
            Vec::new()
        };
        let mut args: Vec<&str> = rest.split_whitespace().collect();
        // "<FILE" first: FILE (of the case folder) on standard input
        let stdin = args
            .first()
            .and_then(|a| a.strip_prefix('<'))
            .map(|n| d.join(n));
        if stdin.is_some() {
            args.remove(0);
        }
        let outs: &[&str] = if args.contains(&"-o") {
            &["out.txt"]
        } else {
            &[]
        };
        case(&mut c, &d, &args, stdin.as_deref(), outs, &f);
    }
    c.finish(
        "pileup edge cases",
        0,
        &[
            ("d4-outside-record", 3),
            ("d17-depth-unsorted-refused", 1),
            ("d17-depth-zero-length-match", 1),
            ("win32-nan-sign", 2),
            ("win32-directory-as-output", 3),
            ("win32-text-mode-output-file", 3),
        ],
    );
}

/// `mpileup -f -`: the FASTA on standard input, from a redirected file (C builds `-.fai` in
/// the current folder and reads the bases through fd 0) and from a pipe (every fetch fails,
/// the reference column is N, exit 0). stdout, stderr, exit status and `-.fai` compared.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn mpileup_fasta_from_standard_input_matches_the_reference() {
    use std::io::Write as _;
    let mut c = Check::new();
    let src = src_test_dir().join("mpileup");
    let fa = std::fs::read(src.join("mpileup.ref.fa")).expect("fa");
    let tmp = tempfile::tempdir().expect("tmp");
    let bam = src.join("mpileup.1.bam");
    let bam = bam.to_string_lossy().into_owned();
    for pipe in [false, true] {
        let mut res = Vec::new();
        for (k, exe) in [c.reference.clone(), c.ours.clone()].iter().enumerate() {
            let d = tmp
                .path()
                .join(format!("{}{k}", if pipe { "p" } else { "f" }));
            std::fs::create_dir(&d).expect("mkdir");
            std::fs::write(d.join("in.fa"), &fa).expect("fa");
            let mut cmd = Command::new(exe);
            cmd.args(["mpileup", "-f", "-", "-r", "17:100-130", &bam])
                .current_dir(&d)
                .stdout(Stdio::piped())
                .stderr(Stdio::piped());
            let o = if pipe {
                cmd.stdin(Stdio::piped());
                let mut child = cmd.spawn().expect("run");
                let mut w = child.stdin.take().expect("stdin");
                let data = fa.clone();
                let t = std::thread::spawn(move || {
                    let _ = w.write_all(&data);
                });
                let o = child.wait_with_output().expect("wait");
                let _ = t.join();
                o
            } else {
                cmd.stdin(std::fs::File::open(d.join("in.fa")).expect("fa"));
                cmd.output().expect("run")
            };
            let fai = std::fs::read(d.join("-.fai")).ok().map(|v| crlf_to_lf(&v));
            res.push((o.status.code(), o.stdout, crlf_to_lf(&o.stderr), fai));
        }
        let stage = if pipe {
            "fasta-from-a-pipe"
        } else {
            "fasta-from-a-redirected-file"
        };
        // ledger D17: the sequences of a FASTA that came through a pipe cannot be read again; the
        // reference then has REF `N` in every row, exit status 0, ours refuses
        let lost = pipe
            && (res[0].0, res[1].0) == (Some(0), Some(1))
            && res[0]
                .1
                .split(|&b| b == b'\n')
                .filter(|l| !l.is_empty())
                .all(|l| l.split(|&b| b == b'\t').nth(2) == Some(&b"N"[..]))
            && res[1].2.strip_prefix(&res[0].2[..]).is_some_and(|m| {
                m.starts_with(b"[E::mpileup] cannot read the reference sequence \"17\"")
            })
            && res[0].3 == res[1].3;
        if res[0] == res[1] || lost {
            c.hit(stage);
        } else {
            c.fail(format!(
                "mpileup -f - ({stage}): ref {:?} / ours {:?}",
                (res[0].0, String::from_utf8_lossy(&res[0].2)),
                (res[1].0, String::from_utf8_lossy(&res[1].2))
            ));
        }
    }
    c.finish(
        "mpileup -f -",
        0,
        &[
            ("fasta-from-a-pipe", 1),
            ("fasta-from-a-redirected-file", 1),
        ],
    );
}

// ---------------------------------------------------------------- phase 4b

mod differential_4b;
