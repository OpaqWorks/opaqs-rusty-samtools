//! Differential tests against the reference samtools binary, through the built
//! EXE: `checksum` (every option, the merge of reports `-m`, biobambam2's layout `-B`) and
//! `reference` (whole input, `-r` regions through the index, `-o`, `-q`).
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_checksum -- --ignored --nocapture --test-threads 1`.
//!
//! Inputs are SAM texts written here (unmapped, secondary, supplementary and QC-failed
//! records, aux tags of every type, read groups, MD:Z present, absent or wrong, insertions,
//! deletions, skips, clips and pads), the BAM the reference makes of them (indexed for
//! `-r`), damaged BAM (records changed after the header, rewrapped in BGZF blocks with valid
//! CRCs, so that the records themselves are damaged), empty files, and reports of the
//! reference's own `checksum` runs (also per read group after its `split`), changed line by
//! line for the merge. Each program runs in its own copy of the case folder. Compared for
//! every run: exit status, stdout, the whole stderr (getopt lines translated to glibc's, D3;
//! Windows strerror wordings to glibc's, D5) and every file the run made (`-o` files with
//! the reference's CR LF as LF, D5 text mode). Mapped by name:
//! * `d5-nan`: the coverage of an empty dump is `-nan` on Linux, `nan` in the Windows build;
//!   the default build is compared with the reference's line written `-nan` (the model
//!   build as it is);
//! * `refused-damaged` (D4): on a damaged BAM the port may refuse where C reads outside the
//!   record or loops forever; the reference is not run then (it may not end);
//! * `threads-change-reference` (D13): with `-@` the reference's run without it decides.
//!
//! Not generated at random (they are in the edge list with their oracles): numbers beyond
//! 32 bits in reports and MD:Z (D5), regions after the end of a reference and `-e` (D4),
//! names outside ASCII, a folder given to `-m` (D5), no operand with no standard input (the
//! Windows C runtime calls the null device a terminal).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::many_single_char_names,
    clippy::cast_possible_wrap,
    clippy::similar_names,
    clippy::fn_params_excessive_bools
)]

mod diff_harness;
use diff_harness::*;
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

type Files = BTreeMap<String, Vec<u8>>;

/// The long options of bam_checksum.c and reference.c (for the getopt translation, D3).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    match cmd {
        "checksum" => {
            let mut v = global_lopts(*b"-I--.@");
            for (n, h, c) in [
                ("exclude-flags", 1, b'F'),
                ("require-flags", 1, b'f'),
                ("flag-mask", 1, b'b'),
                ("tags", 1, b't'),
                ("no-rev-comp", 0, b'c'),
                ("in-order", 0, b'O'),
                ("check-pos", 0, b'P'),
                ("check-cigar", 0, b'C'),
                ("check-mate", 0, b'M'),
                ("count", 1, b'N'),
                ("sanitize", 1, b'z'),
                ("output", 1, b'o'),
                ("show-qc", 0, b'q'),
                ("verbose", 0, b'v'),
                ("all", 0, b'a'),
                ("tabs", 0, b'T'),
                ("merge", 0, b'm'),
                ("bamseqchksum", 0, b'B'),
                ("version-1", 0, b'V'),
            ] {
                v.push((n, h, i32::from(c)));
            }
            Some(v)
        }
        "reference" => {
            let mut v = vec![
                ("output", 1, i32::from(b'o')),
                ("quiet", 0, i32::from(b'q')),
                ("embedded", 0, i32::from(b'e')),
                ("region", 1, i32::from(b'r')),
            ];
            v.extend(global_lopts(*b"-----@"));
            Some(v)
        }
        _ => None,
    }
}

// ---------------------------------------------------------------- running

/// `run_in` with a time limit (the reference loops forever on some inputs, ledger D4):
/// `None` when the limit was reached (the child is killed).
fn run_limited(exe: &Path, dir: &Path, args: &[String], stdin: Option<&Path>) -> Option<Out> {
    let once = |args: &[&str], t| run_limited_once(exe, dir, args, stdin, t);
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    threads::twice(exe, Some(dir), &a, &once)
}

fn run_limited_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: Option<&Path>,
    threads: Option<u32>,
) -> Option<Out> {
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .env_remove("COLUMNS")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    match stdin {
        Some(f) => c.stdin(
            std::fs::File::open(f).unwrap_or_else(|e| panic!("stdin file {}: {e}", f.display())),
        ),
        None => c.stdin(Stdio::null()),
    };
    let mut ch = c.spawn().expect("spawn");
    let mut so = ch.stdout.take().expect("stdout");
    let mut se = ch.stderr.take().expect("stderr");
    let to = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = so.read_to_end(&mut v);
        v
    });
    let te = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = se.read_to_end(&mut v);
        v
    });
    let start = Instant::now();
    let status = loop {
        if let Some(s) = ch.try_wait().expect("wait") {
            break Some(s);
        }
        if start.elapsed() > Duration::from_secs(60) {
            let _ = ch.kill();
            let _ = ch.wait();
            break None;
        }
        std::thread::sleep(Duration::from_millis(5));
    };
    let out = to.join().unwrap_or_default();
    let err = te.join().unwrap_or_default();
    status.map(|s| (s.code().unwrap_or(-1), out, err))
}

/// One program's run in its own folder: the inputs written, the run, the files it made.
fn run_side(
    exe: &Path,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    stdin: Option<&str>,
) -> Option<(Out, Files)> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("side dir");
    for (n, d) in inputs {
        // "NAME/": a folder
        match n.strip_suffix('/') {
            Some(f) => std::fs::create_dir_all(dir.join(f)).expect("input folder"),
            None => std::fs::write(dir.join(n), d).expect("input"),
        }
    }
    let st = stdin.map(|n| dir.join(n));
    let o = run_limited(exe, dir, args, st.as_deref())?;
    let mut files = Files::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let n = e.file_name().to_string_lossy().into_owned();
        if inputs.iter().any(|(i, _)| i.trim_end_matches('/') == n) || !e.path().is_file() {
            continue;
        }
        files.insert(n, std::fs::read(e.path()).unwrap_or_default());
    }
    Some((o, files))
}

/// The reference's stderr with glibc's text for an errno of 0 and, in the default build,
/// Linux's `-nan` for the coverage of an empty dump (D5).
fn fix_ref_err(v: &[u8], nan: &mut bool) -> Vec<u8> {
    let s = crlf_to_lf(v);
    let mut o = Vec::with_capacity(s.len());
    for l in s.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        if let Some(h) = body.strip_suffix(b": No error") {
            o.extend_from_slice(h);
            o.extend_from_slice(b": Success");
            o.extend_from_slice(&l[body.len()..]);
        } else if !cfg!(feature = "model-win32-long")
            && body.starts_with(b"Dump ref ")
            && let Some(h) = body.strip_suffix(b", coverage nan%")
        {
            *nan = true;
            o.extend_from_slice(h);
            o.extend_from_slice(b", coverage -nan%");
            o.extend_from_slice(&l[body.len()..]);
        } else {
            o.extend_from_slice(l);
        }
    }
    o
}

fn same(r: &(Out, Files), o: &(Out, Files), args: &[String], nan: &mut bool) -> Result<(), String> {
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    let ((rc, rout, rerr), rf) = r;
    let ((oc, oout, oerr), of) = o;
    if rc != oc {
        return Err(format!(
            "exit {rc} vs {oc}\n--- ref\n{}--- ours\n{}",
            String::from_utf8_lossy(rerr),
            String::from_utf8_lossy(oerr)
        ));
    }
    if rout != oout {
        return Err(format!(
            "stdout differs\n--- ref\n{}\n--- ours\n{}",
            String::from_utf8_lossy(rout),
            String::from_utf8_lossy(oout)
        ));
    }
    compare_stderr(&fix_ref_err(rerr, nan), oerr, &a, long_options)?;
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("output files {rk:?} vs {ok:?}"));
    }
    for (n, rd) in rf {
        // the reference writes -o files in text mode (D5); the port writes no CR at all
        if crlf_to_lf(rd) != of[n] {
            return Err(format!(
                "file {n} differs\n--- ref\n{}\n--- ours\n{}",
                String::from_utf8_lossy(&crlf_to_lf(rd)),
                String::from_utf8_lossy(&of[n])
            ));
        }
    }
    Ok(())
}

fn without_threads(args: &[String]) -> Vec<String> {
    let mut o = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if args[i] == "-@" {
            i += 2;
            continue;
        }
        o.push(args[i].clone());
        i += 1;
    }
    o
}

/// What a case needs to know about itself.
#[derive(Default, Clone, Copy)]
struct Facts {
    threads: bool,
    damaged: bool,
    /// D5: a folder opened for writing is "Permission denied" in the Windows build
    isdir: bool,
}

/// One case: the port's run against the reference's (`oracle`: other arguments for the
/// reference, D5).
fn case(
    c: &mut Check,
    base: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    oracle: Option<&[String]>,
    oracle_inputs: Option<&[(String, Vec<u8>)]>,
    stdin: Option<&str>,
    f: Facts,
) {
    let (ours, reference) = (c.ours.clone(), c.reference.clone());
    let Some(o) = run_side(&ours, &base.join("o"), inputs, args, stdin) else {
        kept(base);
        c.fail(format!("{args:?}: the port did not end"));
        return;
    };
    let oerr = String::from_utf8_lossy(&o.0.2).into_owned();
    if oerr.contains("refused") {
        if f.damaged && o.0.0 == 1 {
            c.hit("refused-damaged");
        } else {
            kept(base);
            c.fail(format!(
                "{args:?}: a refusal the random runs never call for\n{oerr}"
            ));
        }
        return;
    }
    let ra = oracle.unwrap_or(args);
    // ledger D17: the region `.` is the whole file, where samtools 1.25 writes no bases: the
    // reference runs without it (the port still asks for an index: that failure is compared as it
    // is; an MD:Z that does not fit ends both runs after the same bases)
    let dot = args.windows(2).position(|w| w[0] == "-r" && w[1] == ".");
    let whole: Option<Vec<String>> = dot
        .filter(|_| args[0] == "reference" && !oerr.contains("Failed to load the index"))
        .map(|i| [&args[..i], &args[i + 2..]].concat());
    if whole.is_some() {
        c.hit("d17-region-dot");
    }
    let ra = whole.as_deref().unwrap_or(ra);
    let ri = oracle_inputs.unwrap_or(inputs);
    // ledger D17: `-z` clips a read at its contig's end by its bases, where samtools 1.25
    // counts deleted and skipped positions too; the reference gets those reads clipped
    let av: Vec<&str> = args.iter().map(String::as_str).collect();
    // (`-a` is `-z all,cigarx` and more; the last of the two counts)
    let last = |x: &str| av.iter().rposition(|a| *a == x);
    let clipped: Option<Vec<(String, Vec<u8>)>> = (last("-a") > last("-z") || clips(&av, false))
        .then(|| clipped_files(&reference, &ri.iter().cloned().collect()))
        .flatten()
        .map(|m| m.into_iter().collect());
    if clipped.is_some() {
        c.hit("d17-clip-counts-bases");
    }
    let ri = clipped.as_deref().unwrap_or(ri);
    let Some(r) = run_side(&reference, &base.join("r"), ri, ra, stdin) else {
        kept(base);
        c.fail(format!("{args:?}: the reference did not end, the port did"));
        return;
    };
    // ledger D17: a bad option ends with 1, where the reference has 0 after the same words (they
    // are compared below)
    let words = ["option", "Invalid threads value."];
    // (also after an option of other commands, for which both print the usage alone)
    let bad =
        o.0.1.starts_with(b"Usage: samtools reference") || words.iter().any(|w| oerr.contains(w));
    let r = if args[0] == "reference" && (r.0.0, o.0.0) == (0, 1) && bad {
        c.hit("d17-bad-option");
        ((1, r.0.1, r.0.2), r.1)
    } else {
        r
    };
    let mut nan = false;
    let r = if f.isdir {
        let ((rc, rout, rerr), rf) = r;
        let e = String::from_utf8_lossy(&rerr).replace(": Permission denied", ": Is a directory");
        ((rc, rout, e.into_bytes()), rf)
    } else {
        r
    };
    match same(&r, &o, args, &mut nan) {
        Ok(()) => {
            c.hit(if oracle.is_some() || oracle_inputs.is_some() {
                "oracle-same"
            } else {
                "same"
            });
            if nan {
                c.hit("d5-nan");
            }
            if o.0.0 == 0 {
                c.hit("ran-to-the-end");
            }
        }
        Err(m) => {
            if f.threads
                && let Some(r1) = run_side(
                    &reference,
                    &base.join("r1"),
                    ri,
                    &without_threads(ra),
                    stdin,
                )
                && same(&r1, &o, args, &mut nan).is_ok()
            {
                c.hit("threads-change-reference");
                return;
            }
            // the clipped copy went through SAM text, which prints a float with six digits: a
            // damaged one can come back changed. Both programs must agree on the copy, and on
            // the input itself in all but the columns the clip changes
            if f.damaged
                && clipped.is_some()
                && let Some(o2) = run_side(&ours, &base.join("o2"), ri, args, stdin)
                && same(&r, &o2, args, &mut nan).is_ok()
                && let Some(r0) = run_side(&reference, &base.join("r0"), inputs, ra, stdin)
                && same(&without_clip(&r0), &without_clip(&o), args, &mut nan).is_ok()
            {
                c.hit("d17-clip-damaged-float");
                return;
            }
            kept(base);
            c.fail(format!("{args:?}: {m}"));
        }
    }
}

/// A run with the report columns `+cigar` and `combined` left out (those a clip changes).
fn without_clip(r: &(Out, Files)) -> (Out, Files) {
    let cut = |v: &[u8]| -> Vec<u8> {
        let text = String::from_utf8_lossy(&crlf_to_lf(v)).into_owned();
        let mut drop: Vec<usize> = Vec::new();
        let mut o = String::new();
        for l in text.split_inclusive('\n') {
            if l.starts_with("# Group") {
                // the names stand one word further right than the values, after the `#`
                drop = (l.split_whitespace().skip(1).enumerate())
                    .filter(|(_, n)| matches!(*n, "+cigar" | "combined"))
                    .map(|(i, _)| i)
                    .collect();
            }
            if l.starts_with('#') || drop.is_empty() {
                o.push_str(l);
                continue;
            }
            for (i, w) in l.split_whitespace().enumerate() {
                if !drop.contains(&i) {
                    o.push_str(w);
                    o.push(' ');
                }
            }
            o.push('\n');
        }
        o.into_bytes()
    };
    let ((rc, out, err), files) = r;
    (
        (*rc, cut(out), err.clone()),
        files.iter().map(|(n, v)| (n.clone(), cut(v))).collect(),
    )
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir()
        .expect("tmp")
}

// ---------------------------------------------------------------- inputs

/// A reference sequence of each contig (for MD:Z that fits).
struct Contig {
    name: String,
    len: usize,
    seq: Vec<u8>,
}

fn rand_contigs(r: &mut Rng) -> Vec<Contig> {
    let n = 1 + r.below(3) as usize;
    (0..n)
        .map(|i| {
            let len = 20 + r.below(300) as usize;
            let seq = (0..len).map(|_| b"ACGT"[r.below(4) as usize]).collect();
            Contig {
                name: ["c1", "chr2", "c_3", "M"][i].to_string(),
                len,
                seq,
            }
        })
        .collect()
}

/// A random aux field; `wild`: tag names outside `[A-Za-z][A-Za-z0-9]` too.
fn rand_tag(r: &mut Rng, wild: bool) -> String {
    let fixed = [
        "XA:A:x",
        "XC:i:-5",
        "XC:i:200",
        "XS:i:70000",
        "XS:i:-129",
        "XI:i:-70000",
        "XI:i:3000000000",
        "XJ:i:-40000",
        "XK:i:0",
        "XF:f:1.5",
        "XZ:Z:hello",
        "XH:H:1AE3",
        "XB:B:c,1,-2",
        "XB:B:S,1,600",
        "XB:B:f,1.5",
        "XB:B:I,7",
        "BC:Z:ACGT",
        "BC:Z:",
        "FI:i:1",
        "QT:Z:IIII",
        "RT:Z:x",
        "TC:i:3",
        "TC:i:-3",
        "AM:i:37",
        "NM:i:2",
        "cF:i:1",
        "MD:Z:4",
        "_x:i:1",
        "zz:i:256",
        "0A:Z:q",
    ];
    if wild && r.chance(20) {
        return r
            .pick(&["#A:i:1", "{x:i:2", "~~:Z:a", "!!:A:b"])
            .to_string();
    }
    r.pick(&fixed).to_string()
}

/// A CIGAR (ops and lengths) and its query length; N only with `allow_n`, and then between
/// two bases on the reference (C ends a part that ends in a deletion before writing the
/// deletion, so the oracle of D17 (s) could not split there).
fn rand_cigar(r: &mut Rng, allow_n: bool) -> (Vec<(u8, usize)>, usize) {
    let mut ops = Vec::new();
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(4) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(4) as usize));
    }
    let k = 1 + r.below(4);
    for i in 0..k {
        let op = if i == 0 {
            b"MM=X"[r.below(4) as usize]
        } else {
            b"MMIDNP=X"[r.below(8) as usize]
        };
        let op = if op == b'N' && !allow_n { b'D' } else { op };
        if op == b'N' && !matches!(ops.last(), Some((b'M' | b'=' | b'X', _))) {
            ops.push((b'M', 1 + r.below(5) as usize));
        }
        ops.push((op, 1 + r.below(8) as usize));
        if op == b'N' {
            // an N between two bases on the reference (the oracle of D17 (s) splits there)
            ops.push((b'M', 1 + r.below(5) as usize));
        }
    }
    if !matches!(ops.last(), Some((b'M' | b'=' | b'X', _))) {
        ops.push((b'M', 1 + r.below(5) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(4) as usize));
    }
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(4) as usize));
    }
    let q = ops
        .iter()
        .filter(|(o, _)| matches!(o, b'M' | b'I' | b'S' | b'=' | b'X'))
        .map(|(_, l)| *l)
        .sum();
    (ops, q)
}

/// The MD:Z of a read against its contig (`'N'` past the contig's end).
fn md_of(seq: &[u8], cig: &[(u8, usize)], refseq: &[u8], pos: usize) -> String {
    let mut md = String::new();
    let (mut qi, mut ri, mut run) = (0usize, pos, 0usize);
    let rb = |i: usize| refseq.get(i).copied().unwrap_or(b'N');
    for &(op, l) in cig {
        match op {
            b'M' | b'=' | b'X' => {
                for _ in 0..l {
                    let q = seq.get(qi).copied().unwrap_or(b'N');
                    if q == rb(ri) {
                        run += 1;
                    } else {
                        md.push_str(&run.to_string());
                        md.push(rb(ri) as char);
                        run = 0;
                    }
                    qi += 1;
                    ri += 1;
                }
            }
            b'I' | b'S' => qi += l,
            b'D' => {
                md.push_str(&run.to_string());
                md.push('^');
                for _ in 0..l {
                    md.push(rb(ri) as char);
                    ri += 1;
                }
                run = 0;
            }
            b'N' => ri += l,
            _ => {}
        }
    }
    md.push_str(&run.to_string());
    md
}

/// A changed MD:Z (lower case, other numbers, stray characters, deletions out of place).
fn spoil_md(r: &mut Rng, md: &str) -> String {
    match r.below(8) {
        0 => md.to_ascii_lowercase(),
        1 => format!("{md}5"),
        2 => format!("^AC{md}"),
        3 => md.replacen('0', "?", 1),
        4 => format!("{}", r.below(40)),
        5 => md.replace('^', ""),
        6 => format!("{md}^GG3"),
        _ => format!("1-{md}"),
    }
}

struct SamGen {
    contigs: Vec<Contig>,
    rgs: Vec<String>,
    wild: bool,
    /// N in CIGARs (with MD:Z: compared through the D17 (s) oracle, whole inputs only)
    allow_n: bool,
}

/// A SAM text and its oracle for `reference` (ledger D17 (s), [`split_at_n`]); `n_md` is
/// set when they differ.
fn rand_sam(r: &mut Rng, g: &SamGen, nrec: usize, n_md: &mut bool) -> (Vec<u8>, Vec<u8>) {
    let mut s = String::new();
    if r.chance(80) {
        s.push_str("@HD\tVN:1.6\tSO:unsorted\n");
    }
    for c in &g.contigs {
        s.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.len));
    }
    for rg in &g.rgs {
        s.push_str(&format!("@RG\tID:{rg}\tSM:s\n"));
    }
    let mut recs: Vec<(usize, usize, String, String)> = Vec::new();
    for k in 0..nrec {
        let mut flag: u32 = 0;
        for bit in [1u32, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048] {
            if r.chance(if bit == 4 { 15 } else { 12 }) {
                flag |= bit;
            }
        }
        let name = if r.chance(10) {
            "dup".to_string()
        } else {
            format!("r{k}{}", ["", "/1", "_x"][r.below(3) as usize])
        };
        let mapped = flag & 4 == 0 || r.chance(30);
        let (tid, pos) = if mapped || r.chance(50) {
            let t = r.below(g.contigs.len() as u64) as usize;
            (t, 1 + r.below(g.contigs[t].len as u64 + 5) as usize)
        } else {
            (usize::MAX, 0)
        };
        let (cig, qlen) = rand_cigar(r, g.allow_n);
        let has_cigar = tid != usize::MAX && (flag & 4 == 0 || r.chance(40));
        let seq: Vec<u8> = (0..qlen)
            .map(|_| {
                if r.chance(5) {
                    b"=NRYKMSWBDHV"[r.below(12) as usize]
                } else {
                    b"ACGT"[r.below(4) as usize]
                }
            })
            .collect();
        let (cigar_s, seq_s, qual_s, real_len) = if has_cigar {
            let mut cs = String::new();
            for (o, l) in &cig {
                cs.push_str(&l.to_string());
                cs.push(*o as char);
            }
            if r.chance(8) {
                (cs, "*".to_string(), "*".to_string(), 0)
            } else {
                let q: String = (0..qlen)
                    .map(|_| (b'!' + r.below(42) as u8) as char)
                    .collect();
                (
                    cs,
                    String::from_utf8(seq.clone()).expect("ascii"),
                    if r.chance(10) { "*".to_string() } else { q },
                    qlen,
                )
            }
        } else {
            let n = r.below(12) as usize;
            let sq: String = (0..n)
                .map(|_| b"ACGTN"[r.below(5) as usize] as char)
                .collect();
            let q: String = (0..n).map(|_| (b'!' + r.below(42) as u8) as char).collect();
            let q = if n == 0 || r.chance(10) {
                "*".to_string()
            } else {
                q
            };
            let sq = if n == 0 { "*".to_string() } else { sq };
            ("*".to_string(), sq, q, 0)
        };
        let (rname, posf) = if tid == usize::MAX {
            ("*".to_string(), 0)
        } else {
            (g.contigs[tid].name.clone(), pos)
        };
        let rnext = match r.below(4) {
            0 => "*".to_string(),
            1 => "=".to_string(),
            _ => g.contigs[r.below(g.contigs.len() as u64) as usize]
                .name
                .clone(),
        };
        let pnext = if rnext == "*" { 0 } else { r.below(300) };
        let tlen = r.below(600) as i64 - 300;
        let mut line = format!(
            "{name}\t{flag}\t{rname}\t{posf}\t{}\t{cigar_s}\t{rnext}\t{pnext}\t{tlen}\t{seq_s}\t{qual_s}",
            r.below(256)
        );
        for _ in 0..r.below(5) {
            line.push('\t');
            line.push_str(&rand_tag(r, g.wild));
        }
        if !g.rgs.is_empty() && r.chance(70) {
            line.push_str(&format!(
                "\tRG:Z:{}",
                g.rgs[r.below(g.rgs.len() as u64) as usize]
            ));
        } else if r.chance(5) {
            line.push_str("\tRG:Z:zz");
        }
        let has_n = cig.iter().any(|(o, _)| *o == b'N');
        if has_n {
            // a random MD:Z would come first and count: the parts of the oracle have fitting ones
            line = line.replace("\tMD:Z:4", "");
        }
        let mut oracle = line.clone();
        if has_cigar && real_len > 0 && r.chance(80) {
            let md = md_of(&seq, &cig, &g.contigs[tid].seq, pos - 1);
            let md = if !has_n && r.chance(20) {
                spoil_md(r, &md)
            } else {
                md
            };
            line.push_str(&format!("\tMD:Z:{md}"));
            oracle = if has_n {
                *n_md = true;
                split_at_n(&line, &cig, &seq, &qual_s, &g.contigs[tid].seq, pos - 1)
            } else {
                line.clone()
            };
        }
        recs.push((tid, posf, line, oracle));
    }
    if r.chance(60) {
        recs.sort_by_key(|(t, p, _, _)| (*t, *p));
    }
    let mut o = s.clone();
    for (_, _, l, ol) in recs {
        s.push_str(&l);
        s.push('\n');
        o.push_str(&ol);
        o.push('\n');
    }
    (s.into_bytes(), o.into_bytes())
}

/// The oracle of ledger D17 (s): a record with an N in its CIGAR (and an MD:Z that fits) as
/// one record per part between the Ns, each at its own position with its own MD:Z. C writes
/// each part where the port writes it in the whole record.
fn split_at_n(
    line: &str,
    cig: &[(u8, usize)],
    seq: &[u8],
    qual: &str,
    refseq: &[u8],
    pos0: usize,
) -> String {
    let mut segs: Vec<(usize, Vec<(u8, usize)>, usize, usize)> = Vec::new();
    let (mut cur, mut q, mut rp, mut start, mut q0) = (Vec::new(), 0, pos0, pos0, 0);
    for &(op, l) in cig {
        if op == b'N' {
            segs.push((start, std::mem::take(&mut cur), q0, q));
            rp += l;
            start = rp;
            q0 = q;
            continue;
        }
        cur.push((op, l));
        if matches!(op, b'M' | b'I' | b'S' | b'=' | b'X') {
            q += l;
        }
        if matches!(op, b'M' | b'D' | b'=' | b'X') {
            rp += l;
        }
    }
    segs.push((start, cur, q0, q));
    let f: Vec<&str> = line.split('\t').collect();
    let mut out = Vec::new();
    for (st, ops, a, b) in segs {
        let mut g: Vec<String> = f.iter().map(|x| (*x).to_string()).collect();
        g[3] = (st + 1).to_string();
        let mut cs = String::new();
        for (o, l) in &ops {
            cs.push_str(&l.to_string());
            cs.push(*o as char);
        }
        g[5] = cs;
        g[9] = String::from_utf8_lossy(&seq[a..b]).into_owned();
        g[10] = if qual == "*" {
            "*".to_string()
        } else {
            qual[a..b].to_string()
        };
        let md = md_of(&seq[a..b], &ops, refseq, st);
        for x in g.iter_mut().skip(11) {
            if x.starts_with("MD:Z:") {
                *x = format!("MD:Z:{md}");
            }
        }
        out.push(g.join("\t"));
    }
    out.join("\n")
}

/// All gzip members of a stream inflated (BGZF too).
fn inflate(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::new();
    let mut d = flate2::read::MultiGzDecoder::new(v);
    match d.read_to_end(&mut o) {
        Ok(_) => o,
        Err(_) => v.to_vec(),
    }
}

/// BGZF of stored (level 0) deflate blocks with valid CRCs, and the EOF block.
fn bgzf_stored(d: &[u8]) -> Vec<u8> {
    let mut o = Vec::new();
    for ch in d.chunks(60_000) {
        let bsize = (ch.len() + 31 - 1) as u16;
        o.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
        ]);
        o.extend_from_slice(&bsize.to_le_bytes());
        o.push(1);
        let n = ch.len() as u16;
        o.extend_from_slice(&n.to_le_bytes());
        o.extend_from_slice(&(!n).to_le_bytes());
        o.extend_from_slice(ch);
        let mut crc = flate2::Crc::new();
        crc.update(ch);
        o.extend_from_slice(&crc.sum().to_le_bytes());
        o.extend_from_slice(&(ch.len() as u32).to_le_bytes());
    }
    o.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    o
}

/// The offset of the first record of an uncompressed BAM (after its header).
fn bam_records_start(u: &[u8]) -> Option<usize> {
    let rd = |o: usize| -> Option<usize> {
        Some(u32::from_le_bytes(u.get(o..o + 4)?.try_into().ok()?) as usize)
    };
    let l_text = rd(4)?;
    let mut o = 8 + l_text;
    let n_ref = rd(o)?;
    o += 4;
    for _ in 0..n_ref {
        let l = rd(o)?;
        o += 4 + l + 4;
    }
    (o <= u.len()).then_some(o)
}

/// A BAM whose records are damaged: cut, bytes changed, a tag name changed, the last NUL
/// dropped.
fn damage_bam(r: &mut Rng, bam: &[u8]) -> Vec<u8> {
    let mut u = inflate(bam);
    let Some(st) = bam_records_start(&u) else {
        return bam.to_vec();
    };
    if u.len() <= st + 8 {
        return bam.to_vec();
    }
    match r.below(5) {
        0 => {
            let cut = st + r.below((u.len() - st) as u64) as usize;
            u.truncate(cut);
        }
        1 => {
            for _ in 0..=r.below(3) {
                let i = st + r.below((u.len() - st) as u64) as usize;
                u[i] = r.below(256) as u8;
            }
        }
        2 => {
            // a byte of the last record's tail (where its aux data is)
            let i = u.len() - 1 - r.below(12.min(u.len() - st) as u64) as usize;
            u[i] = [b'!', b'#', 0x80, b'{', 0, b'Z', b'i'][r.below(7) as usize];
        }
        3 => {
            u.pop();
        }
        _ => {
            let i = st + r.below((u.len() - st) as u64) as usize;
            u.insert(i, r.below(256) as u8);
        }
    }
    bgzf_stored(&u)
}

/// A report changed line by line.
fn spoil_report(r: &mut Rng, rep: &[u8]) -> Vec<u8> {
    let mut lines: Vec<Vec<u8>> = rep.split(|&c| c == b'\n').map(<[u8]>::to_vec).collect();
    if lines.last().is_some_and(Vec::is_empty) {
        lines.pop();
    }
    if lines.is_empty() {
        return rep.to_vec();
    }
    for _ in 0..=r.below(2) {
        let k = r.below(lines.len() as u64) as usize;
        match r.below(11) {
            0 => {
                lines.remove(k);
            }
            1 => {
                let l = lines[k].clone();
                lines.insert(k, l);
            }
            2 => lines.insert(k, b"# a comment".to_vec()),
            3 => lines.insert(k, Vec::new()),
            4 => lines[k].push(b'\r'),
            5 => {
                let p = r.below(lines[k].len() as u64 + 1) as usize;
                lines[k].insert(p, 0);
            }
            6 => {
                let s = String::from_utf8_lossy(&lines[k]).replace("all", "fail");
                lines[k] = s.into_bytes();
            }
            7 => {
                let s = String::from_utf8_lossy(&lines[k]).replacen(
                    "  ",
                    r.pick(&[" 7 ", "  ffffffff  ", "  0x1f  ", "  -1  ", "\t"]),
                    1,
                );
                lines[k] = s.into_bytes();
            }
            8 => lines.insert(k, b"rgX       all            2  1  2  3  4  5".to_vec()),
            9 => {
                let s = String::from_utf8_lossy(&lines[k]).replace("2.0", "1.0");
                lines[k] = s.into_bytes();
            }
            _ => {
                let s = String::from_utf8_lossy(&lines[k]).replace("BC,FI", "BC,XX");
                lines[k] = s.into_bytes();
            }
        }
    }
    let mut o = lines.join(&b'\n');
    if r.chance(90) {
        o.push(b'\n');
    }
    o
}

// ---------------------------------------------------------------- options

fn rand_checksum_opts(r: &mut Rng, wild_ok: bool) -> (Vec<String>, bool) {
    let mut a: Vec<String> = Vec::new();
    let mut star = false;
    let push = |a: &mut Vec<String>, s: &[&str]| a.extend(s.iter().map(|x| (*x).to_string()));
    for _ in 0..r.below(5) {
        match r.below(22) {
            0 => push(
                &mut a,
                &["-F", r.pick(&["0", "0x900", "4", "UNMAP,QCFAIL", "bogus"])],
            ),
            1 => push(
                &mut a,
                &["-f", r.pick(&["0", "1", "0x40", "READ2", "PAIRED,DUP"])],
            ),
            2 => push(
                &mut a,
                &["-b", r.pick(&["0xfff", "0", "0x10", "REVERSE", "0x3ff"])],
            ),
            3 => push(&mut a, &["-c"]),
            4 => {
                let t = r.pick(&[
                    "*",
                    "*,RG",
                    "*,cF,MD,NM",
                    "BC,XA",
                    "XA,XA",
                    "XZ,XB,XC,XS,XI,XJ,XK,XF,XH",
                    "X",
                    "",
                    "AM",
                    "BC,,FI",
                    "!!",
                    "*X",
                    "RG,BC",
                    "_x,zz,0A",
                ]);
                star = t.starts_with('*');
                push(&mut a, &["-t", t]);
            }
            5 => push(&mut a, &["-O"]),
            6 => push(&mut a, &["-OO"]),
            7 => push(&mut a, &["-P"]),
            8 => push(&mut a, &["-C"]),
            9 => push(&mut a, &["-M"]),
            10 => push(
                &mut a,
                &[
                    "-z",
                    r.pick(&[
                        "all",
                        "all,cigarx",
                        "pos",
                        "mqual,unmap",
                        "cigar",
                        "aux",
                        "off",
                        "bogus",
                    ]),
                ],
            ),
            11 => push(&mut a, &["-N", r.pick(&["0", "1", "3", "-1", "0x2", "x"])]),
            12 => push(&mut a, &["-q"]),
            13 => push(&mut a, &["-v"]),
            14 => {
                push(&mut a, &["-a"]);
                star = true;
            }
            15 => push(&mut a, &["-T"]),
            16 => push(&mut a, &["-B"]),
            17 => push(&mut a, &["-V"]),
            18 => push(&mut a, &["-o", "out.chk"]),
            19 => push(&mut a, &["-@", "2"]),
            20 => push(
                &mut a,
                &[
                    "--input-fmt-option",
                    r.pick(&["filter=flag==0", "filter=mapq>20"]),
                ],
            ),
            _ => push(
                &mut a,
                &[r.pick(&[
                    "--count=2",
                    "--tabs",
                    "--show-qc",
                    "--verbose",
                    "--in-order",
                ])],
            ),
        }
    }
    // a later -t decides; -a sets "*,..." (only the last of them counts)
    let mut last_star = false;
    for (i, x) in a.iter().enumerate() {
        if x == "-t" {
            last_star = a[i + 1].starts_with('*');
        } else if x == "-a" {
            last_star = true;
        }
    }
    let _ = star;
    (a, last_star || !wild_ok)
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn checksum_and_reference_match_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p6c_");
    let d = dir.path();
    let mk = d.join("mk");
    std::fs::create_dir_all(&mk).expect("mk");
    for it in 0..iters() {
        let base = d.join(format!("i{it}"));
        let contigs = rand_contigs(&mut r);
        let rgs: Vec<String> = (0..r.below(4))
            .map(|i| ["g1", "grpB", "x", "-", "all"][i as usize].to_string())
            .collect();
        let kind = r.below(10);
        // tag names outside 0..z only where the tag list will start with '*'
        let (copts, star) = rand_checksum_opts(&mut r, true);
        let g = SamGen {
            contigs,
            rgs,
            wild: kind < 5 && star && r.chance(30),
            allow_n: r.chance(30),
        };
        let nrec = r.below(25) as usize;
        let mut n_md = false;
        let (sam, split_sam) = rand_sam(&mut r, &g, nrec, &mut n_md);
        std::fs::write(mk.join("in.sam"), &sam).expect("sam");
        let o = run_in(
            &c.reference,
            &mk,
            &["view", "--no-PG", "-b", "-o", "in.bam", "in.sam"],
            None,
        );
        if o.0 != 0 {
            c.hit("sam-refused-by-view");
            continue;
        }
        let bam = std::fs::read(mk.join("in.bam")).expect("bam");
        let mut inputs: Vec<(String, Vec<u8>)> = vec![
            ("in.sam".into(), sam.clone()),
            ("in.bam".into(), bam.clone()),
            ("empty.sam".into(), Vec::new()),
        ];
        let mut f = Facts::default();
        match kind {
            0..=4 => {
                // checksum of SAM, BAM, standard input, a damaged BAM, several files
                c.hit("checksum");
                let mut args: Vec<String> = vec!["checksum".into()];
                args.extend(copts.iter().cloned());
                f.threads = copts.iter().any(|x| x == "-@");
                let mut stdin = None;
                match r.below(6) {
                    0 => {
                        args.push("in.sam".into());
                        c.hit("sam");
                    }
                    1 | 2 => {
                        args.push("in.bam".into());
                        c.hit("bam");
                    }
                    3 => {
                        stdin = Some("in.sam");
                        if r.chance(50) {
                            args.push("-".into());
                        }
                        c.hit("stdin");
                    }
                    4 => {
                        inputs.push(("bad.bam".into(), damage_bam(&mut r, &bam)));
                        args.push("bad.bam".into());
                        f.damaged = true;
                        c.hit("damaged");
                    }
                    _ => {
                        args.extend(["in.bam".into(), "empty.sam".into(), "in.sam".into()]);
                        c.hit("several");
                    }
                }
                if args.iter().any(|a| a == "-o") {
                    c.hit("output-file");
                }
                case(&mut c, &base, &inputs, &args, None, None, stdin, f);
            }
            5..=6 => {
                // merge of reports the reference made (also per read group after split)
                c.hit("merge");
                let (gen_opts, _) = rand_checksum_opts(&mut r, false);
                let gen_opts: Vec<String> = gen_opts
                    .into_iter()
                    .filter(|x| x != "-o" && x != "out.chk")
                    .collect();
                let mut reports = Vec::new();
                let split = r.chance(50);
                if split {
                    c.hit("split-merge");
                    let _ = std::fs::remove_dir_all(mk.join("sp"));
                    std::fs::create_dir_all(mk.join("sp")).expect("sp");
                    std::fs::copy(mk.join("in.bam"), mk.join("sp/in.bam")).expect("cp");
                    let o = run_in(
                        &c.reference,
                        &mk.join("sp"),
                        &[
                            "split", "--no-PG", "-u", "noRG.bam", "-f", "p-%!.bam", "in.bam",
                        ],
                        None,
                    );
                    if o.0 == 0 {
                        for e in std::fs::read_dir(mk.join("sp"))
                            .into_iter()
                            .flatten()
                            .flatten()
                        {
                            let n = e.file_name().to_string_lossy().into_owned();
                            if n == "in.bam" {
                                continue;
                            }
                            reports.push(n);
                        }
                        reports.sort();
                    }
                } else {
                    reports.push("in.bam".into());
                    reports.push("in.sam".into());
                }
                let mut margs: Vec<String> = vec!["checksum".into(), "-m".into()];
                for x in ["-q", "-v", "-T", "-B", "-P", "-C", "-M", "-V"] {
                    if r.chance(15) {
                        margs.push(x.into());
                    }
                }
                if r.chance(15) {
                    margs.extend(["-o".into(), "out.chk".into()]);
                    c.hit("output-file");
                }
                for (k, src) in reports.iter().enumerate() {
                    let dir_src = if split { mk.join("sp") } else { mk.clone() };
                    let mut a: Vec<&str> = vec!["checksum"];
                    a.extend(gen_opts.iter().map(String::as_str));
                    a.push(src);
                    let o = run_in(&c.reference, &dir_src, &a, None);
                    if o.0 != 0 {
                        continue;
                    }
                    let rep = if r.chance(25) {
                        c.hit("spoiled-report");
                        spoil_report(&mut r, &o.1)
                    } else {
                        o.1
                    };
                    let n = format!("r{k}.chk");
                    inputs.push((n.clone(), rep));
                    margs.push(n);
                }
                if r.chance(5) {
                    margs.push("nonexist.chk".into());
                }
                case(&mut c, &base, &inputs, &margs, None, None, None, f);
            }
            _ => {
                // reference: whole, -q, -o, a region through the index, standard input
                c.hit("reference");
                let mut args: Vec<String> = vec!["reference".into()];
                if r.chance(30) {
                    args.push("-q".into());
                }
                if r.chance(20) {
                    args.extend(["-o".into(), "out.fa".into()]);
                    c.hit("output-file");
                }
                if r.chance(10) {
                    args.extend(["-@".into(), "2".into()]);
                    f.threads = true;
                }
                let mut stdin = None;
                // ledger D17 (s): records with an N and MD:Z are compared with the
                // reference's run on them split at their Ns, whole inputs only
                let mut oracle_inputs = None;
                if n_md {
                    std::fs::write(mk.join("split.sam"), &split_sam).expect("split");
                    let o = run_in(
                        &c.reference,
                        &mk,
                        &["view", "--no-PG", "-b", "-o", "split.bam", "split.sam"],
                        None,
                    );
                    assert_eq!(o.0, 0, "{}", String::from_utf8_lossy(&o.2));
                    let mut oi = inputs.clone();
                    oi[0].1.clone_from(&split_sam);
                    oi[1].1 = std::fs::read(mk.join("split.bam")).expect("split.bam");
                    oracle_inputs = Some(oi);
                    c.hit("d17-n-skip");
                }
                if !n_md && r.chance(40) {
                    // only regions that start inside their reference (D4 otherwise)
                    let o = run_in(&c.reference, &mk, &["index", "in.bam"], None);
                    if o.0 == 0 {
                        inputs.push((
                            "in.bam.bai".into(),
                            std::fs::read(mk.join("in.bam.bai")).expect("bai"),
                        ));
                    }
                    let ct = &g.contigs[r.below(g.contigs.len() as u64) as usize];
                    let b = 1 + r.below(ct.len as u64) as usize;
                    let e = b + r.below(80) as usize;
                    let reg = match r.below(7) {
                        0 => ct.name.clone(),
                        1 => format!("{}:{b}", ct.name),
                        2 | 3 => format!("{}:{b}-{e}", ct.name),
                        4 => r.pick(&[".", "*"]).to_string(),
                        5 => "nosuch".to_string(),
                        _ => format!("{}:1-{}", ct.name, ct.len),
                    };
                    args.extend(["-r".into(), reg]);
                    args.push(if r.chance(85) { "in.bam" } else { "in.sam" }.into());
                    c.hit("region");
                } else {
                    match r.below(if n_md { 4 } else { 5 }) {
                        0 => args.push("in.sam".into()),
                        1 | 2 => args.push("in.bam".into()),
                        3 => {
                            stdin = Some("in.bam");
                            c.hit("stdin");
                        }
                        _ => {
                            inputs.push(("bad.bam".into(), damage_bam(&mut r, &bam)));
                            args.push("bad.bam".into());
                            f.damaged = true;
                            c.hit("damaged");
                        }
                    }
                }
                case(
                    &mut c,
                    &base,
                    &inputs,
                    &args,
                    None,
                    oracle_inputs.as_deref(),
                    stdin,
                    f,
                );
            }
        }
    }
    let n = iters();
    c.finish(
        "checksum/reference differential",
        seed,
        &[
            ("same", by_chance(n * 8 / 10)),
            ("ran-to-the-end", by_chance(n / 2)),
            ("checksum", by_chance(n / 2)),
            ("merge", by_chance(n / 5)),
            ("split-merge", by_chance(n / 10)),
            ("reference", by_chance(n * 3 / 10)),
            ("region", by_chance(n * 12 / 100)),
            ("damaged", by_chance(n * 12 / 100)),
            ("stdin", by_chance(n / 10)),
            ("bam", by_chance(n / 7)),
            ("output-file", by_chance(n / 10)),
            ("d17-n-skip", by_chance(n / 20)),
        ],
    );
}

// ---------------------------------------------------------------- the edge list

fn unescape(l: &str) -> Vec<u8> {
    let b = l.as_bytes();
    let mut o = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'\\' && i + 1 < b.len() {
            match b[i + 1] {
                b't' => o.push(b'\t'),
                b'r' => o.push(b'\r'),
                b'0' => o.push(0),
                b'n' => o.push(b'\n'),
                b'\\' => o.push(b'\\'),
                b'x' if i + 3 < b.len() => {
                    o.push(u8::from_str_radix(&l[i + 2..i + 4], 16).expect("hex"));
                    i += 2;
                }
                b'L' => {
                    // \LNNN: NNN letters A
                    let d: String = l[i + 2..]
                        .chars()
                        .take_while(char::is_ascii_digit)
                        .collect();
                    o.extend(std::iter::repeat_n(
                        b'A',
                        d.parse::<usize>().expect("count"),
                    ));
                    i += d.len();
                }
                c => {
                    o.push(b'\\');
                    o.push(c);
                }
            }
            i += 2;
        } else {
            o.push(b[i]);
            i += 1;
        }
    }
    o
}

/// The fixed cases: `tests/data/checksum6c_edge_cases.txt` ("FACTS ARGS... [== ORACLE
/// ARGS...]", then the fixtures).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn checksum6c_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/checksum6c_edge_cases.txt");
    let text = std::fs::read_to_string(data).expect("edge cases");
    let dir = tmpdir("p6c_edge_");
    let d = dir.path();
    let mut fixtures: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur: Option<(String, Vec<u8>)> = None;
    let mut cases: Vec<String> = Vec::new();
    for l in text.lines() {
        if let Some(n) = l.strip_prefix("=== ") {
            if let Some(x) = cur.take() {
                fixtures.push(x);
            }
            cur = Some((n.to_string(), Vec::new()));
        } else if let Some((_, t)) = &mut cur {
            if l != "\\EOF" {
                t.extend_from_slice(&unescape(l));
                t.push(b'\n');
            }
        } else if !l.starts_with('#') && !l.trim().is_empty() {
            cases.push(l.to_string());
        }
    }
    if let Some(x) = cur.take() {
        fixtures.push(x);
    }
    // ".noeol": without the last newline; every ".sam" also as ".bam" (made by the
    // reference) with its ".bam.bai"; ".dmg.sam": its BAM with the last record's last byte
    // dropped (its RG:Z without NUL), rewrapped in BGZF
    let mk = d.join("mk");
    std::fs::create_dir_all(&mk).expect("mk");
    let mut inputs: Vec<(String, Vec<u8>)> = Vec::new();
    for (n, t) in &fixtures {
        let mut t = t.clone();
        if n.contains(".noeol") {
            t.pop();
        }
        inputs.push((n.clone(), t.clone()));
        if let Some(stem) = n.strip_suffix(".sam") {
            std::fs::write(mk.join(n), &t).expect("sam");
            let bam = format!("{stem}.bam");
            let o = run_in(
                &c.reference,
                &mk,
                &["view", "--no-PG", "-b", "-o", &bam, n],
                None,
            );
            if o.0 != 0 {
                continue;
            }
            let b = std::fs::read(mk.join(&bam)).expect("bam");
            if stem.to_ascii_lowercase().ends_with(".dmg") {
                let mut u = inflate(&b);
                u.pop();
                inputs.push((bam, bgzf_stored(&u)));
                continue;
            }
            let _ = run_in(&c.reference, &mk, &["index", &bam], None);
            // The BAM is written before its index: htslib warns "The index file is older
            // than the data file" when the index's mtime second is below the BAM's, so an
            // index written first and a second boundary between the two writes made one
            // side warn at random.
            let bai = std::fs::read(mk.join(format!("{bam}.bai"))).ok();
            inputs.push((bam.clone(), b));
            if let Some(bai) = bai {
                inputs.push((format!("{bam}.bai"), bai));
            }
        }
    }
    inputs.extend(hand_bams());
    // an illegal tag name in a BAM: the SAM parser takes "#A", the byte is changed after
    for (n, b) in inputs.clone() {
        if n == "tagname.bam" {
            let mut u = inflate(&b);
            if let Some(p) = u.windows(3).position(|w| w == b"#AC") {
                u[p] = 0x80;
            }
            inputs.push(("tagname80.bam".into(), bgzf_stored(&u)));
        }
    }
    let mut n = 0;
    for (k, l) in cases.iter().enumerate() {
        let (main, oracle) = match l.split_once(" == ") {
            Some((a, b)) => (a, Some(b)),
            None => (l.as_str(), None),
        };
        let mut w: Vec<&str> = main.split(' ').collect();
        let facts = w.remove(0);
        let (mut refuse, mut thr, mut long, mut linux, mut isdir) =
            (false, false, false, false, false);
        for x in facts.split(',') {
            match x {
                "-" => {}
                "refuse" => refuse = true,
                "thr" => thr = true,
                "long" => long = true,
                "linux" => linux = true,
                "isdir" => isdir = true,
                other => panic!("unknown fact {other}"),
            }
        }
        let mut stdin: Option<&str> = None;
        if let Some(x) = w.first().and_then(|a| a.strip_prefix('<')) {
            stdin = Some(x);
            w.remove(0);
        }
        let conv = |s: &&str| String::from_utf8(unescape(&s.replace("''", ""))).expect("utf8");
        let args: Vec<String> = w.iter().map(conv).collect();
        let base = d.join(format!("e{k}"));
        // D5: a case the Windows run cannot model (it crashes there): the default build only
        if linux && cfg!(feature = "model-win32-long") {
            c.hit("linux-only");
            n += 1;
            continue;
        }
        if refuse {
            // ledger D4 / D17 (f): a refusal, exit status 1; the reference is not run
            let Some(o) = run_side(&c.ours.clone(), &base.join("o"), &inputs, &args, stdin) else {
                c.fail(format!("{l}: the port did not end"));
                continue;
            };
            let e = String::from_utf8_lossy(&o.0.2);
            if o.0.0 == 1 && e.contains("refused") {
                c.hit("refusal");
            } else {
                kept(&base);
                c.fail(format!("{l}: expected a refusal, got exit {}\n{e}", o.0.0));
            }
            n += 1;
            continue;
        }
        // D5: the model build is compared with the reference as it is; the default build
        // with the reference's run of ORACLE (the Linux value)
        let oracle = oracle.filter(|_| !(long && cfg!(feature = "model-win32-long")));
        let ow: Option<Vec<String>> = oracle.map(|or| or.split(' ').map(|s| conv(&s)).collect());
        let f = Facts {
            threads: thr,
            damaged: false,
            isdir,
        };
        let before = c.fails.len();
        case(&mut c, &base, &inputs, &args, ow.as_deref(), None, stdin, f);
        if c.fails.len() > before {
            println!("edge case {k}: {l}");
        }
        n += 1;
    }
    println!("{n} edge cases");
    c.finish(
        "checksum6c edge cases",
        0,
        &[
            ("same", 150),
            // the D5 (long) oracles compare with the reference itself in the model build
            (
                "oracle-same",
                if cfg!(feature = "model-win32-long") {
                    2
                } else {
                    5
                },
            ),
            ("refusal", 15),
        ],
    );
}

/// An unmapped record of `l_seq` 4 (ACGT) named `name` with the aux bytes `aux`, as BAM.
fn hand_record(name: &[u8], aux: &[u8]) -> Vec<u8> {
    let mut b = Vec::new();
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.push((name.len() + 1) as u8);
    b.push(0);
    b.extend_from_slice(&4680u16.to_le_bytes());
    b.extend_from_slice(&0u16.to_le_bytes());
    b.extend_from_slice(&4u16.to_le_bytes());
    b.extend_from_slice(&4u32.to_le_bytes());
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.extend_from_slice(&0i32.to_le_bytes());
    b.extend_from_slice(name);
    b.push(0);
    b.extend_from_slice(&[0x12, 0x48, 30, 31, 32, 33]);
    b.extend_from_slice(aux);
    let mut r = (b.len() as u32).to_le_bytes().to_vec();
    r.extend_from_slice(&b);
    r
}

/// A BAM (BGZF of stored blocks) with an `@RG` line and the given records.
fn hand_bam(recs: &[Vec<u8>]) -> Vec<u8> {
    let text = b"@HD\tVN:1.6\n@RG\tID:g\n";
    let mut u = b"BAM\x01".to_vec();
    u.extend_from_slice(&(text.len() as u32).to_le_bytes());
    u.extend_from_slice(text);
    u.extend_from_slice(&0u32.to_le_bytes());
    for r in recs {
        u.extend_from_slice(r);
    }
    bgzf_stored(&u)
}

/// Hand-made BAM inputs: integer tags in types wider than they need (C's `canonical_tag`
/// rewrites them), and the damaged records of ledger D4.
fn hand_bams() -> Vec<(String, Vec<u8>)> {
    let mut wide = Vec::new();
    wide.extend_from_slice(b"XAi\x01\x00\x00\x00");
    wide.extend_from_slice(b"XBs\xfb\xff");
    wide.extend_from_slice(b"XCS\x46\x00");
    wide.extend_from_slice(b"XDI\xff\xff\xff\xff");
    wide.extend_from_slice(b"XEc\x05");
    wide.extend_from_slice(b"XFi\x90\xee\xfe\xff");
    wide.extend_from_slice(b"XGi\x00\x80\xff\xff");
    wide.extend_from_slice(b"XHI\x10\x27\x00\x00");
    wide.extend_from_slice(b"XIs\x80\xff");
    wide.extend_from_slice(b"RGZg\x00");
    let r1 = hand_record(b"w1", &wide);
    let r2 = hand_record(b"w2", b"XAC\x01RGZg\x00XBc\xfb");
    let r3 = hand_record(b"w3", b"RGZg\x00XAi\x01\x00\x00\x00\x07");
    vec![
        ("hand.bam".into(), hand_bam(&[r1.clone(), r2.clone(), r3])),
        // the RG:Z value is the last byte and has no NUL
        (
            "hand_rgnonul.bam".into(),
            hand_bam(&[r1, hand_record(b"n", b"XAC\x01RGZg")]),
        ),
        // an integer tag cut by the end of the record (C's bam_aux2i reads past it)
        (
            "hand_intcut.bam".into(),
            hand_bam(&[r2.clone(), hand_record(b"c", b"XAC\x01XBi\x01\x02")]),
        ),
        // a tag named outside '0'..'z'
        (
            "hand_badname.bam".into(),
            hand_bam(&[r2, hand_record(b"b", b"\x7f\x7fC\x01XAC\x02")]),
        ),
        // an unknown type, a B array cut short, aux data of 1 and 2 stray bytes
        (
            "hand_odd.bam".into(),
            hand_bam(&[
                hand_record(b"u", b"XAC\x01XQq\x05\x06"),
                hand_record(b"v", b"XAC\x01XBBc\x09\x00\x00\x00\x01"),
                hand_record(b"x", b"X"),
                hand_record(b"y", b"XA"),
            ]),
        ),
    ]
}

#[test]
fn the_damaged_bam_keeps_its_header_and_valid_blocks() {
    // a BAM of one empty-name record, uncompressed: magic, l_text 0, n_ref 0, one record
    let mut u = b"BAM\x01".to_vec();
    u.extend_from_slice(&0u32.to_le_bytes());
    u.extend_from_slice(&0u32.to_le_bytes());
    assert_eq!(bam_records_start(&u), Some(12));
    u.extend_from_slice(&[1, 2, 3]);
    let z = bgzf_stored(&u);
    assert_eq!(inflate(&z), u);
    let mut w = Vec::new();
    w.write_all(&z).expect("w");
    assert_eq!(&w[w.len() - 28..w.len() - 24], &[0x1f, 0x8b, 8, 4]);
}
