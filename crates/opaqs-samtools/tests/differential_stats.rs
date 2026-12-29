//! Differential tests against the reference samtools binary, through the built
//! EXE: `stats` with every option (filters, `-r` with GC-depth and mismatches, `-t` targets,
//! regions through the index and `-X`, coverage bins, `-g`, `-l -m -q -i -x -p`, `-S` with
//! `-P`, `-I`, `--GC-depth`, `--ref-stats` and its chunk size, `-@`).
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_stats -- --ignored --nocapture --test-threads 1`.
//!
//! Inputs are SAM texts written here (mapped and unmapped reads, mate pairs that overlap,
//! insert sizes of every sign and size, secondary, supplementary, duplicate and QC-failed
//! records, insertions, deletions, skips, pads, soft and hard clips, `=` and IUPAC bases,
//! missing SEQ or QUAL, NM of several types, read groups, barcode tags), the BAM the
//! reference makes of them (indexed for regions), damaged BAM, empty files, a random
//! reference FASTA (sometimes missing a sequence) and random target files. Each program
//! runs in its own copy of the case folder. Compared for every run: exit status, stdout, the
//! whole stderr (getopt lines translated to glibc's, D3; Windows strerror wordings to
//! glibc's, D5) and every file the run made (split files and `.fai` with the reference's
//! CR LF as LF, D5 text mode). Mapped by name:
//! * `d5-nan`: a NaN is `-nan` on Linux (computed NaNs carry the sign bit), `nan` in the
//!   Windows build; the default build is compared with the reference's output written
//!   `-nan` (the model build as it is);
//! * `refused-damaged` (D4): on a damaged BAM the port may refuse where C reads outside the
//!   record; the reference is not run then;
//! * `threads-change-reference` (D13): with `-@` the reference's run without it decides;
//! * `d17-split-oracle` (D17 (t), (u)): when the reference's `-S` run differs, the port's
//!   stdout, stderr and status are compared with the reference's run without `-S`/`-P`
//!   (the command line patched), and each split file with the reference's run on the
//!   records of its group alone (without `-I` and `--ref-stats`, which C applies to the
//!   overall statistics only; the first three lines checked by hand).
//!
//! Not generated at random (they are in the edge list with their oracles): the D4 cases
//! (`-c` steps that trap, coverage tables of zero size, `-S ''`, insert size -2^31), numbers
//! beyond 32 bits (D5), a folder given to `-t` (D5), no operand with no standard input (the
//! Windows C runtime calls the null device a terminal), split groups whose files collide.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::fn_params_excessive_bools,
    clippy::too_many_arguments,
    clippy::struct_excessive_bools,
    clippy::case_sensitive_file_extension_comparisons
)]

mod diff_harness;
use diff_harness::*;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

type Files = BTreeMap<String, Vec<u8>>;

/// The long options of stats.c (for the getopt translation, D3).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    if cmd != "stats" {
        return None;
    }
    let mut v = global_lopts(*b"-\0--\0@");
    for (n, h, c) in [
        ("help", 0, i32::from(b'h')),
        ("remove-dups", 0, i32::from(b'd')),
        ("sam", 0, i32::from(b's')),
        ("customized-index", 0, i32::from(b'X')),
        ("ref-seq", 1, i32::from(b'r')),
        ("coverage", 1, i32::from(b'c')),
        ("read-length", 1, i32::from(b'l')),
        ("insert-size", 1, i32::from(b'i')),
        ("most-inserts", 1, i32::from(b'm')),
        ("trim-quality", 1, i32::from(b'q')),
        ("target-regions", 1, i32::from(b't')),
        ("required-flag", 1, i32::from(b'f')),
        ("filtering-flag", 1, i32::from(b'F')),
        ("id", 1, i32::from(b'I')),
        ("GC-depth", 1, 1),
        ("sparse", 0, i32::from(b'x')),
        ("split", 1, i32::from(b'S')),
        ("split-prefix", 1, i32::from(b'P')),
        ("remove-overlaps", 0, i32::from(b'p')),
        ("cov-threshold", 1, i32::from(b'g')),
        ("ref-stats", 0, 2),
        ("ref-stats-chunk", 1, 3),
    ] {
        v.push((n, h, c));
    }
    Some(v)
}

// ---------------------------------------------------------------- running

/// `run_in` with a time limit: `None` when the limit was reached (the child is killed).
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

/// One program's run in its own folder: the inputs written, the run, the files it made
/// (in the folder and one level down).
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
    let mut walk = vec![(dir.to_path_buf(), String::new())];
    while let Some((d, pre)) = walk.pop() {
        for e in std::fs::read_dir(&d).into_iter().flatten().flatten() {
            let n = format!("{pre}{}", e.file_name().to_string_lossy());
            if inputs.iter().any(|(i, _)| i.trim_end_matches('/') == n) {
                continue;
            }
            if e.path().is_dir() {
                if pre.is_empty() {
                    walk.push((e.path(), format!("{n}/")));
                }
                continue;
            }
            files.insert(n, std::fs::read(e.path()).unwrap_or_default());
        }
    }
    Some((o, files))
}

/// The reference's stdout in the default build: a NaN is `-nan` on Linux (D5).
fn fix_ref_out(v: &[u8], nan: &mut bool) -> Vec<u8> {
    if cfg!(feature = "model-win32-long") {
        return v.to_vec();
    }
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(b"nan")
            && (i == 0 || matches!(v[i - 1], b'\t' | b' ' | b'\n'))
            && v.get(i + 3)
                .is_none_or(|c| matches!(c, b'\t' | b'\n' | b'%' | b' '))
        {
            *nan = true;
            o.extend_from_slice(b"-nan");
            i += 3;
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

/// The reference's stderr with glibc's text for an errno of 0.
fn fix_ref_err(v: &[u8]) -> Vec<u8> {
    let s = crlf_to_lf(v);
    let mut o = Vec::with_capacity(s.len());
    for l in s.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        if let Some(h) = body.strip_suffix(b": No error") {
            o.extend_from_slice(h);
            o.extend_from_slice(b": Success");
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
    let rout = fix_ref_out(rout, nan);
    if &rout != oout {
        return Err(first_diff("stdout", &rout, oout));
    }
    compare_stderr(&fix_ref_err(rerr), oerr, &a, long_options)?;
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("output files {rk:?} vs {ok:?}"));
    }
    for (n, rd) in rf {
        // the reference writes split files in text mode (D5); the port writes no CR at all
        let rd = fix_ref_out(&crlf_to_lf(rd), nan);
        if rd != of[n] {
            return Err(first_diff(&format!("file {n}"), &rd, &of[n]));
        }
    }
    Ok(())
}

/// The first differing line of two outputs.
fn first_diff(what: &str, r: &[u8], o: &[u8]) -> String {
    let (rl, ol) = (lines(r), lines(o));
    for (i, (a, b)) in rl.iter().zip(ol.iter()).enumerate() {
        if a != b {
            return format!(
                "{what} differs at line {}\n--- ref\n{}\n--- ours\n{}",
                i + 1,
                String::from_utf8_lossy(a),
                String::from_utf8_lossy(b)
            );
        }
    }
    format!(
        "{what} differs in length: {} vs {} lines\n--- ref tail\n{}\n--- ours tail\n{}",
        rl.len(),
        ol.len(),
        String::from_utf8_lossy(&r[r.len().saturating_sub(300)..]),
        String::from_utf8_lossy(&o[o.len().saturating_sub(300)..])
    )
}

fn without_threads(args: &[String]) -> Vec<String> {
    drop_opts(args, &["-@"])
}

/// The arguments without the options named (each with its value).
fn drop_opts(args: &[String], opts: &[&str]) -> Vec<String> {
    let mut o = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if opts.contains(&args[i].as_str()) {
            i += 2;
            continue;
        }
        o.push(args[i].clone());
        i += 1;
    }
    o
}

/// What a case needs to know about itself.
#[derive(Default, Clone)]
struct Facts {
    threads: bool,
    damaged: bool,
    /// `-S`: the tag, the file prefix, the SAM text of the input and the input operand
    /// (`None`: standard input)
    split: Option<Split>,
}

#[derive(Clone)]
struct Split {
    tag: String,
    prefix: String,
    sam: Vec<u8>,
    operand: Option<String>,
}

/// The value of `tag` (Z or H) on a SAM record line.
fn tag_value<'a>(line: &'a str, tag: &str) -> Option<&'a str> {
    line.split('\t').skip(11).find_map(|f| {
        f.strip_prefix(&format!("{tag}:Z:"))
            .or_else(|| f.strip_prefix(&format!("{tag}:H:")))
    })
}

/// Line `n` (0-based) of an output.
fn line_of(v: &[u8], n: usize) -> &[u8] {
    lines(v).get(n).copied().unwrap_or_default()
}

/// The output from its fourth line on.
fn from_line4(v: &[u8]) -> &[u8] {
    let mut n = 0;
    for (i, &b) in v.iter().enumerate() {
        if b == b'\n' {
            n += 1;
            if n == 3 {
                return &v[i + 1..];
            }
        }
    }
    &[]
}

/// Ledger D17 (t), (u): the port's `-S` run against the reference's runs without `-S` and
/// on each group alone.
fn split_oracle(
    c: &Check,
    base: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    stdin: Option<&str>,
    s: &Split,
    direct: &(Out, Files),
    o: &(Out, Files),
    nan: &mut bool,
) -> Result<(), String> {
    let a0 = drop_opts(args, &["-S", "-P"]);
    let Some(r0) = run_side(&c.reference, &base.join("r0"), inputs, &a0, stdin) else {
        return Err("the reference without -S did not end".into());
    };
    let ((oc, oout, oerr), of) = o;
    // the command line (line 3) as the reference's own -S run wrote it
    let want3 = line_of(&direct.0.1, 2);
    if !direct.0.1.is_empty() && line_of(oout, 2) != want3 {
        return Err(first_diff("command line", want3, line_of(oout, 2)));
    }
    let mut r0out = Vec::new();
    for (i, l) in lines(&r0.0.1).iter().enumerate() {
        r0out.extend_from_slice(if i == 2 { line_of(oout, 2) } else { l });
        r0out.push(b'\n');
    }
    if r0.0.1.is_empty() {
        r0out.clear();
    }
    let ofiles: Files = of
        .iter()
        .filter(|(n, _)| !n.ends_with(".bamstat"))
        .map(|(n, d)| (n.clone(), d.clone()))
        .collect();
    same(
        &((r0.0.0, r0out, r0.0.2.clone()), r0.1.clone()),
        &((*oc, oout.clone(), oerr.clone()), ofiles),
        args,
        nan,
    )?;
    if *oc != 0 {
        return Ok(());
    }
    // the groups: every value of the tag, in the records
    let text = String::from_utf8_lossy(&s.sam).into_owned();
    let (hdr, recs): (Vec<&str>, Vec<&str>) = text.lines().partition(|l| l.starts_with('@'));
    let groups: BTreeSet<&str> = recs.iter().filter_map(|l| tag_value(l, &s.tag)).collect();
    let names: BTreeSet<String> = of
        .keys()
        .filter(|n| n.ends_with(".bamstat"))
        .cloned()
        .collect();
    let want: BTreeSet<String> = groups
        .iter()
        .map(|g| format!("{}_{g}.bamstat", s.prefix))
        .collect();
    if names != want {
        return Err(format!("split files {names:?}, wanted {want:?}"));
    }
    for g in groups {
        let mut sub = String::new();
        for l in &hdr {
            sub.push_str(l);
            sub.push('\n');
        }
        for l in recs.iter().filter(|l| tag_value(l, &s.tag) == Some(g)) {
            sub.push_str(l);
            sub.push('\n');
        }
        // C collects reference statistics for the overall object only (stats.c:2970-2971)
        let mut a1: Vec<String> = drop_opts(&a0, &["-I", "--ref-stats-chunk"])
            .into_iter()
            .filter(|x| x != "--ref-stats")
            .collect();
        match &s.operand {
            Some(op) => {
                for x in &mut a1 {
                    if x == op {
                        *x = "sub.sam".into();
                    }
                }
            }
            None => a1.push("sub.sam".into()),
        }
        let mut si = inputs.to_vec();
        si.push(("sub.sam".into(), sub.into_bytes()));
        let Some(r1) = run_side(&c.reference, &base.join("r1"), &si, &a1, None) else {
            return Err(format!("the reference on group {g} did not end"));
        };
        if r1.0.0 != 0 {
            return Err(format!(
                "the reference on group {g} failed: {}",
                String::from_utf8_lossy(&r1.0.2)
            ));
        }
        let f = &of[&format!("{}_{g}.bamstat", s.prefix)];
        let l2 = format!(
            "# This file contains statistics only for reads with tag: {}={g}",
            s.tag
        );
        if line_of(f, 0) != line_of(&r1.0.1, 0)
            || line_of(f, 1) != l2.as_bytes()
            || line_of(f, 2) != line_of(oout, 2)
        {
            return Err(format!(
                "split file of {g}: header\n{}",
                String::from_utf8_lossy(&f[..f.len().min(400)])
            ));
        }
        let want = fix_ref_out(from_line4(&r1.0.1), nan);
        if from_line4(f) != want.as_slice() {
            return Err(first_diff(
                &format!("split file of {g}"),
                &want,
                from_line4(f),
            ));
        }
    }
    Ok(())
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
    f: &Facts,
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
    let ri = oracle_inputs.unwrap_or(inputs);
    let Some(r) = run_side(&reference, &base.join("r"), ri, ra, stdin) else {
        kept(base);
        c.fail(format!("{args:?}: the reference did not end, the port did"));
        return;
    };
    let mut nan = false;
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
            if let Some(s) = &f.split {
                match split_oracle(c, base, ri, ra, stdin, s, &r, &o, &mut nan) {
                    Ok(()) => {
                        c.hit("d17-split-oracle");
                        return;
                    }
                    Err(e) => {
                        kept(base);
                        c.fail(format!("{args:?}: {m}\n(split oracle: {e})"));
                        return;
                    }
                }
            }
            kept(base);
            c.fail(format!("{args:?}: {m}"));
        }
    }
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir()
        .expect("tmp")
}

// ---------------------------------------------------------------- inputs

struct Contig {
    name: String,
    seq: Vec<u8>,
}

fn rand_contigs(r: &mut Rng) -> Vec<Contig> {
    let n = 1 + r.below(3) as usize;
    (0..n)
        .map(|i| {
            let top = if r.chance(20) { 3000 } else { 400 };
            let len = 30 + r.below(top) as usize;
            let seq = (0..len)
                .map(|_| {
                    if r.chance(3) {
                        b"NnacgtRY"[r.below(8) as usize]
                    } else {
                        b"ACGT"[r.below(4) as usize]
                    }
                })
                .collect();
            Contig {
                name: ["c1", "chr2", "c_3"][i].to_string(),
                seq,
            }
        })
        .collect()
}

/// A FASTA of the contigs (`drop`: one left out), lines of a random width.
fn fasta(r: &mut Rng, contigs: &[Contig], drop: Option<usize>) -> Vec<u8> {
    let w = [10usize, 60, 70, 100_000][r.below(4) as usize];
    let mut o = Vec::new();
    for (i, c) in contigs.iter().enumerate() {
        if drop == Some(i) {
            continue;
        }
        o.extend_from_slice(format!(">{} desc\n", c.name).as_bytes());
        for ch in c.seq.chunks(w) {
            o.extend_from_slice(ch);
            o.push(b'\n');
        }
    }
    o
}

/// A target file: per contig a few intervals (1-based, inclusive), in order unless `bad`,
/// with comments and (`unknown`) a sequence the header does not name.
fn targets(r: &mut Rng, contigs: &[Contig], unknown: bool, bad: bool) -> Vec<u8> {
    let mut o = String::new();
    if r.chance(30) {
        o.push_str("# targets\n");
    }
    let mut idx: Vec<usize> = (0..contigs.len()).collect();
    if r.chance(30) {
        idx.reverse();
    }
    for i in idx {
        if r.chance(15) {
            continue;
        }
        let len = contigs[i].seq.len() as u64;
        let mut b = 1 + r.below(len / 2 + 1);
        for _ in 0..=r.below(4) {
            let e = b + r.below(len / 3 + 2);
            let sep = if r.chance(20) { " " } else { "\t" };
            o.push_str(&format!("{}\t{b}{sep}{e}\n", contigs[i].name));
            b += r.below(len / 3 + 1);
            if b > len + 10 {
                break;
            }
        }
    }
    if unknown {
        o.push_str("nosuch\t1\t10\n");
    }
    if bad {
        match r.below(3) {
            0 => o.push_str(&format!(
                "{}\t50\t60\n{}\t10\t20\n",
                contigs[0].name, contigs[0].name
            )),
            1 => o.push_str(&format!("{}\tx\t20\n", contigs[0].name)),
            _ => o.push_str("lonely\n"),
        }
    }
    o.into_bytes()
}

/// A CIGAR (ops and lengths) and its query length; `long`: a read of hundreds of bases.
fn rand_cigar(r: &mut Rng, long: bool) -> (Vec<(u8, usize)>, usize) {
    let mut ops = Vec::new();
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(4) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(6) as usize));
    }
    let k = 1 + r.below(4);
    for i in 0..k {
        let op = if i == 0 {
            b"MM=X"[r.below(4) as usize]
        } else {
            b"MMIDNP=X"[r.below(8) as usize]
        };
        let l = if long && i == 0 {
            250 + r.below(120) as usize
        } else {
            1 + r.below(12) as usize
        };
        ops.push((op, l));
        if matches!(op, b'N' | b'D' | b'I' | b'P') {
            ops.push((b'M', 1 + r.below(8) as usize));
        }
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(6) as usize));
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

fn ref_len(cig: &[(u8, usize)]) -> usize {
    cig.iter()
        .filter(|(o, _)| matches!(o, b'M' | b'D' | b'N' | b'=' | b'X'))
        .map(|(_, l)| *l)
        .sum()
}

struct SamGen {
    contigs: Vec<Contig>,
    rgs: Vec<String>,
    /// every record carries RG:Z (for `-S RG`)
    all_rg: bool,
    barcodes: bool,
    sorted: bool,
    /// reads may pass the end of their contig
    overhang: bool,
}

/// A barcode tag pair (sequence, quality), mostly well formed.
fn barcode(r: &mut Rng, s: &mut String) {
    let (t, q) = [("BC", "QT"), ("CR", "CY"), ("OX", "BZ"), ("RX", "QX")][r.below(4) as usize];
    let n1 = 2 + r.below(4) as usize;
    let mut bc: String = (0..n1)
        .map(|_| b"ACGTN"[r.below(5) as usize] as char)
        .collect();
    let mut ql: String = (0..n1)
        .map(|_| (b'!' + r.below(40) as u8) as char)
        .collect();
    if r.chance(40) {
        let n2 = 2 + r.below(4) as usize;
        bc.push(if r.chance(90) { '-' } else { '+' });
        bc.extend((0..n2).map(|_| b"ACGT"[r.below(4) as usize] as char));
        ql.push(' ');
        ql.extend((0..n2).map(|_| (b'!' + r.below(40) as u8) as char));
    }
    if r.chance(10) {
        bc.push('A');
    }
    s.push_str(&format!("\t{t}:Z:{bc}"));
    if r.chance(80) {
        s.push_str(&format!("\t{q}:Z:{ql}"));
    }
}

fn rand_seq(r: &mut Rng, n: usize, cref: Option<&[u8]>) -> String {
    (0..n)
        .map(|i| {
            if r.chance(4) {
                b"=NRYKMSWBDHV"[r.below(12) as usize] as char
            } else if let Some(c) = cref.filter(|_| r.chance(85)) {
                // mostly the reference's base (a few mismatches)
                let b = c.get(i).copied().unwrap_or(b'A').to_ascii_uppercase();
                if b"ACGT".contains(&b) { b as char } else { 'A' }
            } else {
                b"ACGT"[r.below(4) as usize] as char
            }
        })
        .collect()
}

fn rand_qual(r: &mut Rng, n: usize) -> String {
    if n == 0 || r.chance(8) {
        return "*".into();
    }
    let hi = if r.chance(20) { 93 } else { 42 };
    (0..n).map(|_| (b'!' + r.below(hi) as u8) as char).collect()
}

fn tlen(r: &mut Rng) -> i64 {
    match r.below(12) {
        0 => 0,
        1 => 2_147_483_647,
        2 => -2_147_483_647,
        3 => r.below(20_000) as i64 - 10_000,
        4 => 8000 + r.below(3) as i64 - 1,
        _ => r.below(1200) as i64 - 600,
    }
}

/// One SAM record line (tid usize::MAX: unplaced).
fn record(
    r: &mut Rng,
    g: &SamGen,
    name: &str,
    flag: u32,
    tid: usize,
    pos: usize,
    cig: Option<&[(u8, usize)]>,
    qlen: usize,
    mate: (&str, usize, i64),
) -> String {
    let (rname, cs, seq, qual) = if tid == usize::MAX {
        let n = r.below(15) as usize;
        let seq = if n == 0 {
            "*".to_string()
        } else {
            rand_seq(r, n, None)
        };
        ("*".to_string(), "*".to_string(), seq, rand_qual(r, n))
    } else {
        let c = &g.contigs[tid];
        let cs = match cig {
            Some(ops) => ops.iter().fold(String::new(), |mut s, (o, l)| {
                s.push_str(&l.to_string());
                s.push(*o as char);
                s
            }),
            None => "*".to_string(),
        };
        let n = if cig.is_some() {
            qlen
        } else {
            r.below(15) as usize
        };
        let seq = if n == 0 || r.chance(5) {
            "*".to_string()
        } else {
            rand_seq(r, n, c.seq.get(pos.saturating_sub(1)..))
        };
        let qual = if seq == "*" {
            "*".to_string()
        } else {
            rand_qual(r, n)
        };
        (c.name.clone(), cs, seq, qual)
    };
    let mut l = format!(
        "{name}\t{flag}\t{rname}\t{pos}\t{}\t{cs}\t{}\t{}\t{}\t{seq}\t{qual}",
        if r.chance(10) { 255 } else { r.below(61) },
        mate.0,
        mate.1,
        mate.2
    );
    if r.chance(50) {
        l.push_str(&format!(
            "\tNM:{}",
            r.pick(&[
                "i:0", "i:2", "i:7", "i:-3", "Z:x", "f:2.5", "C:200", "i:65535"
            ])
        ));
    }
    if r.chance(15) {
        l.push_str(&format!("\tMD:Z:{}", r.below(30)));
    }
    if g.barcodes && r.chance(40) {
        barcode(r, &mut l);
    }
    if r.chance(10) {
        l.push_str("\tXI:i:5\tXZ:Z:a b");
    }
    if !g.rgs.is_empty() && (g.all_rg || r.chance(75)) {
        l.push_str(&format!(
            "\tRG:Z:{}",
            g.rgs[r.below(g.rgs.len() as u64) as usize]
        ));
    } else if g.all_rg || r.chance(5) {
        l.push_str("\tRG:Z:zz");
    }
    l
}

/// A SAM text: random records and mate pairs (some overlapping).
fn rand_sam(r: &mut Rng, g: &SamGen, nrec: usize) -> Vec<u8> {
    let mut s = String::new();
    if r.chance(80) {
        s.push_str(if g.sorted && r.chance(70) {
            "@HD\tVN:1.6\tSO:coordinate\n"
        } else {
            "@HD\tVN:1.6\tSO:unsorted\n"
        });
    }
    for c in &g.contigs {
        s.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.seq.len()));
    }
    for (i, rg) in g.rgs.iter().enumerate() {
        s.push_str(&format!("@RG\tID:{rg}\tSM:{}\n", ["s", "t"][i % 2]));
    }
    // (tid, pos, line); unplaced records last when sorted
    let mut recs: Vec<(usize, usize, String)> = Vec::new();
    let mut k = 0;
    while recs.len() < nrec {
        k += 1;
        let long = r.chance(4);
        let (cig, qlen) = rand_cigar(r, long);
        let rl = ref_len(&cig);
        let t = r.below(g.contigs.len() as u64) as usize;
        let clen = g.contigs[t].seq.len();
        let span = if g.overhang {
            clen + 5
        } else {
            clen.saturating_sub(rl).max(1)
        };
        let pos = 1 + r.below(span as u64) as usize;
        if r.chance(25) {
            // a mate pair: proper, facing each other, often overlapping
            let (cig2, q2) = rand_cigar(r, false);
            let rl2 = ref_len(&cig2);
            let pos2 = (pos + r.below(rl as u64 + 10) as usize)
                .min(if g.overhang {
                    usize::MAX
                } else {
                    clen.saturating_sub(rl2).max(1)
                })
                .max(pos);
            let name = format!("p{k}");
            let tl = (pos2 + rl2) as i64 - pos as i64;
            let extra = if r.chance(15) { 1024 } else { 0 } | if r.chance(5) { 512 } else { 0 };
            let a = record(
                r,
                g,
                &name,
                0x63 | extra,
                t,
                pos,
                Some(&cig),
                qlen,
                ("=", pos2, tl),
            );
            let b = record(r, g, &name, 147, t, pos2, Some(&cig2), q2, ("=", pos, -tl));
            recs.push((t, pos, a));
            recs.push((t, pos2, b));
            continue;
        }
        let mut flag: u32 = 0;
        for bit in [1u32, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048] {
            if r.chance(if bit == 1 { 40 } else { 10 }) {
                flag |= bit;
            }
        }
        let name = if r.chance(5) {
            "dup".to_string()
        } else {
            format!("r{k}")
        };
        let placed = flag & 4 == 0 || r.chance(50);
        let (tid, p) = if placed { (t, pos) } else { (usize::MAX, 0) };
        let has_cigar = placed && (flag & 4 == 0 || r.chance(30));
        let mate = match r.below(4) {
            0 => ("*", 0, 0),
            1 => ("=", 1 + r.below(clen as u64) as usize, tlen(r)),
            _ => {
                let m = &g.contigs[r.below(g.contigs.len() as u64) as usize].name;
                let m: &str = if m == &g.contigs[t].name { "=" } else { m };
                (m, 1 + r.below(200) as usize, tlen(r))
            }
        };
        let mate = if placed { mate } else { ("*", 0, 0) };
        let mate = (mate.0.to_string(), mate.1, mate.2);
        let l = record(
            r,
            g,
            &name,
            flag,
            tid,
            p,
            has_cigar.then_some(&cig[..]),
            qlen,
            (&mate.0, mate.1, mate.2),
        );
        recs.push((tid, p, l));
    }
    if g.sorted {
        recs.sort_by_key(|(t, p, _)| (*t, *p));
    } else {
        for i in (1..recs.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            recs.swap(i, j);
        }
    }
    for (_, _, l) in recs {
        s.push_str(&l);
        s.push('\n');
    }
    s.into_bytes()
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

/// A BAM whose records are damaged: cut, bytes changed or inserted, the last byte dropped.
fn damage_bam(r: &mut Rng, bam: &[u8]) -> Vec<u8> {
    let mut u = inflate(bam);
    let Some(st) = bam_records_start(&u) else {
        return bam.to_vec();
    };
    if u.len() <= st + 8 {
        return bam.to_vec();
    }
    match r.below(4) {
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
            u.pop();
        }
        _ => {
            let i = st + r.below((u.len() - st) as u64) as usize;
            u.insert(i, r.below(256) as u8);
        }
    }
    bgzf_stored(&u)
}

// ---------------------------------------------------------------- options

/// What the options of a case need from its inputs.
#[derive(Default)]
struct Want {
    fasta: bool,
    targets: bool,
    many: bool,
}

fn rand_opts(r: &mut Rng, c: &mut Check, rgs: &[String], split: bool, w: &mut Want) -> Vec<String> {
    let mut a: Vec<String> = Vec::new();
    let add = |a: &mut Vec<String>, x: &[&str]| a.extend(x.iter().map(|s| (*s).to_string()));
    if r.chance(45) {
        add(&mut a, &["-r", "ref.fa"]);
        w.fasta = true;
        c.hit("ref-seq");
    }
    if r.chance(25) {
        let mn = r.below(6) as i64 - 1;
        let mx = if r.chance(10) {
            mn - 2 + r.below(3) as i64
        } else {
            mn + r.below(300) as i64
        };
        let st = 1 + r.below(10);
        let v = if r.chance(8) {
            r.pick(&["1,2", "x", "5,,1", "1,100,2,9"]).to_string()
        } else {
            format!("{mn},{mx},{st}")
        };
        add(&mut a, &["-c", &v]);
        c.hit("coverage");
    }
    if r.chance(15) {
        add(&mut a, &["-d"]);
    }
    for o in ["-f", "-F"] {
        if r.chance(12) {
            let v = r.pick(&[
                "PAIRED",
                "0x400",
                "UNMAP,SECONDARY",
                "2",
                "0",
                "1040",
                "READ1",
                "bogus",
            ]);
            add(&mut a, &[o, v]);
            c.hit("flags");
        }
    }
    if r.chance(15) {
        let v = r.pick(&["0", "10", "50", "100", "-1", "-5", "300", "1000"]);
        add(&mut a, &["-i", v]);
        c.hit("insert-size");
    }
    if r.chance(10) && !rgs.is_empty() {
        let v = match r.below(4) {
            0 => "s".to_string(),
            1 => "nosuch".to_string(),
            _ => rgs[r.below(rgs.len() as u64) as usize].clone(),
        };
        add(&mut a, &["-I", &v]);
        c.hit("id");
    }
    if r.chance(10) {
        let v = r.pick(&["5", "10", "12", "20", "300", "x"]);
        add(&mut a, &["-l", v]);
    }
    if r.chance(15) {
        let v = r.pick(&["0.5", "0.9", "1", "0", "1.5", "0.65", "x"]);
        add(&mut a, &["-m", v]);
        c.hit("most-inserts");
    }
    if r.chance(15) {
        let v = r.pick(&["5", "20", "30", "0", "-3"]);
        add(&mut a, &["-q", v]);
        c.hit("trim-quality");
    }
    if r.chance(if split { 10 } else { 20 }) {
        add(&mut a, &["-t", "t.bed"]);
        w.targets = true;
        c.hit("targets");
    }
    if r.chance(15) {
        let v = r.pick(&["0", "1", "3", "-1", "x"]);
        add(&mut a, &["-g", v]);
        c.hit("cov-threshold");
    }
    for o in ["-x", "-p", "-s"] {
        if r.chance(15) {
            add(&mut a, &[o]);
            if o == "-p" {
                c.hit("remove-overlaps");
            }
        }
    }
    if r.chance(20) {
        let v = r.pick(&["10", "50", "100", "37.5", "1000", "20000", "x"]);
        add(&mut a, &["--GC-depth", v]);
        // many reads: GC-depth rows with enough bins for the percentiles to differ
        w.many = matches!(v, "10" | "50" | "37.5") && r.chance(60);
        c.hit("gc-depth");
    }
    if r.chance(12) {
        add(&mut a, &["--ref-stats"]);
        if r.chance(40) {
            let v = r.pick(&["1", "-1", "2", "x"]);
            add(&mut a, &["--ref-stats-chunk", v]);
        }
        c.hit("ref-stats");
    }
    if r.chance(8) {
        add(&mut a, &["-@", "2"]);
    }
    // getopt permutes: some options after the operand
    a
}

// ---------------------------------------------------------------- the random runs

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn stats_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p6d_");
    let d = dir.path();
    let mk = d.join("mk");
    std::fs::create_dir_all(&mk).expect("mk");
    for it in 0..iters() {
        let base = d.join(format!("i{it}"));
        let contigs = rand_contigs(&mut r);
        let rgs: Vec<String> = (0..r.below(4))
            .map(|i| ["g1", "grpB", "x", "-"][i as usize].to_string())
            .collect();
        let split = r.chance(15);
        let mut w = Want::default();
        let opts = rand_opts(&mut r, &mut c, &rgs, split, &mut w);
        let g = SamGen {
            contigs,
            rgs,
            all_rg: split && r.chance(90),
            barcodes: !split && r.chance(30),
            sorted: r.chance(75),
            overhang: r.chance(10),
        };
        let top = if w.many || r.chance(10) { 400 } else { 40 };
        let nrec = r.below(top) as usize;
        let sam = rand_sam(&mut r, &g, nrec);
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
        ];
        if w.fasta {
            let drop = (r.chance(8)).then(|| r.below(g.contigs.len() as u64) as usize);
            inputs.push(("ref.fa".into(), fasta(&mut r, &g.contigs, drop)));
        }
        if w.targets {
            let unknown = !split && r.chance(20);
            let bad = !split && r.chance(10);
            inputs.push(("t.bed".into(), targets(&mut r, &g.contigs, unknown, bad)));
        }
        let mut f = Facts {
            threads: opts.iter().any(|x| x == "-@"),
            ..Facts::default()
        };
        let mut args: Vec<String> = vec!["stats".into()];
        let mut stdin = None;
        let mut operand = None;
        // the input: SAM, BAM, standard input, a damaged BAM, an empty file, regions
        let regions = !split && g.sorted && r.chance(20);
        if regions {
            let o = run_in(&c.reference, &mk, &["index", "in.bam"], None);
            if o.0 == 0 {
                let bai = std::fs::read(mk.join("in.bam.bai")).expect("bai");
                inputs.push(("in.bam.bai".into(), bai.clone()));
                inputs.push(("other.bai".into(), bai));
            }
            let x = r.chance(20);
            if x {
                args.push("-X".into());
                c.hit("customized-index");
            }
            args.extend(opts.iter().cloned());
            args.push("in.bam".into());
            if x {
                args.push("other.bai".into());
            }
            for _ in 0..=r.below(3) {
                let ct = &g.contigs[r.below(g.contigs.len() as u64) as usize];
                let len = ct.seq.len() as u64;
                let b = 1 + r.below(len);
                let e = b + r.below(len / 2 + 2);
                args.push(match r.below(8) {
                    0 => ct.name.clone(),
                    1 => format!("{}:{b}", ct.name),
                    2 => format!("{}:{b}-", ct.name),
                    3 => "nosuch".into(),
                    _ => format!("{}:{b}-{e}", ct.name),
                });
            }
            c.hit("regions");
        } else {
            args.extend(opts.iter().cloned());
            match r.below(10) {
                0..=2 => {
                    args.push("in.sam".into());
                    operand = Some("in.sam".to_string());
                    c.hit("sam");
                }
                3..=5 => {
                    args.push("in.bam".into());
                    operand = Some("in.bam".to_string());
                    c.hit("bam");
                }
                6 | 7 => {
                    stdin = Some(if r.chance(50) { "in.sam" } else { "in.bam" });
                    if r.chance(50) {
                        args.push("-".into());
                        operand = Some("-".to_string());
                    }
                    c.hit("stdin");
                }
                8 if !split => {
                    inputs.push(("bad.bam".into(), damage_bam(&mut r, &bam)));
                    args.push("bad.bam".into());
                    f.damaged = true;
                    c.hit("damaged");
                }
                _ => {
                    if r.chance(50) && !split {
                        inputs.push(("empty.sam".into(), Vec::new()));
                        args.push("empty.sam".into());
                        c.hit("empty");
                    } else {
                        args.push("in.bam".into());
                        operand = Some("in.bam".to_string());
                    }
                }
            }
        }
        if split {
            let prefix = r.chance(40).then(|| "pre".to_string());
            let mut sa = vec!["-S".to_string(), "RG".to_string()];
            if let Some(p) = &prefix {
                sa.extend(["-P".to_string(), p.clone()]);
            }
            // options before the operand
            let at = 1 + r.below(opts.len() as u64 + 1) as usize;
            for (k, x) in sa.into_iter().enumerate() {
                args.insert(at + k, x);
            }
            f.split = Some(Split {
                tag: "RG".into(),
                prefix: prefix.unwrap_or_else(|| operand.clone().unwrap_or_else(|| "-".into())),
                sam: sam.clone(),
                operand: operand.clone(),
            });
            c.hit("split");
        }
        let before = c.fails.len();
        case(&mut c, &base, &inputs, &args, None, None, stdin, &f);
        if c.fails.len() > before {
            println!("iteration {it}");
        }
    }
    let n = iters();
    c.finish(
        "stats differential",
        seed,
        &[
            ("same", by_chance(n * 7 / 10)),
            ("ran-to-the-end", by_chance(n / 2)),
            ("sam", by_chance(n / 5)),
            ("bam", by_chance(n / 5)),
            ("stdin", by_chance(n / 8)),
            ("damaged", by_chance(n / 25)),
            ("regions", by_chance(n / 10)),
            ("ref-seq", by_chance(n * 4 / 10)),
            ("targets", by_chance(n / 6)),
            ("coverage", by_chance(n / 5)),
            ("flags", by_chance(n / 5)),
            ("split", by_chance(n / 8)),
            ("remove-overlaps", by_chance(n / 8)),
            ("gc-depth", by_chance(n / 6)),
            ("ref-stats", by_chance(n / 10)),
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

/// The fixed cases: `tests/data/stats6d_edge_cases.txt` ("FACTS ARGS... [== ORACLE
/// ARGS...]", then the fixtures).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn stats6d_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/stats6d_edge_cases.txt");
    let text = std::fs::read_to_string(data).expect("edge cases");
    let dir = tmpdir("p6d_edge_");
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
    // reference) with its ".bam.bai"; ".dmg.sam": its BAM with the last byte dropped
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
    let mut n = 0;
    for (k, l) in cases.iter().enumerate() {
        let (main, oracle) = match l.split_once(" == ") {
            Some((a, b)) => (a, Some(b)),
            None => (l.as_str(), None),
        };
        let mut w: Vec<&str> = main.split(' ').collect();
        let facts = w.remove(0);
        let (mut refuse, mut thr, mut long, mut linux, mut always, mut model) =
            (false, false, false, false, false, false);
        let mut split: Option<String> = None;
        for x in facts.split(',') {
            match x {
                "-" => {}
                "refuse" => refuse = true,
                "thr" => thr = true,
                "long" => long = true,
                "linux" => linux = true,
                "always" => always = true,
                "model" => model = true,
                s if s.starts_with("split=") => split = Some(s[6..].to_string()),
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
        // D5: a case the Windows run cannot model: the default build only
        if model && !cfg!(feature = "model-win32-long") {
            c.hit("model-only");
            n += 1;
            continue;
        }
        if linux && cfg!(feature = "model-win32-long") {
            c.hit("linux-only");
            n += 1;
            continue;
        }
        if refuse {
            // ledger D4 / D17: a refusal, exit status 1; the reference is not run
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
        // with the reference's run of ORACLE (the Linux value); `always`: ORACLE in both
        let oracle = oracle.filter(|_| always || !(long && cfg!(feature = "model-win32-long")));
        let ow: Option<Vec<String>> = oracle.map(|or| or.split(' ').map(|s| conv(&s)).collect());
        let mut f = Facts {
            threads: thr,
            ..Facts::default()
        };
        if let Some(file) = split {
            // "split=FILE": -S RG on FILE (the D17 (t) oracle)
            let sam = inputs
                .iter()
                .find(|(n, _)| *n == file)
                .map(|(_, d)| d.clone())
                .expect("split fixture");
            let pos = args.iter().position(|x| x == "-P");
            let operand = args
                .iter()
                .find(|x| x.ends_with(".sam") || x.ends_with(".bam"))
                .cloned();
            f.split = Some(Split {
                tag: "RG".into(),
                prefix: pos.map_or_else(
                    || operand.clone().unwrap_or_else(|| "-".into()),
                    |p| args[p + 1].clone(),
                ),
                sam,
                operand,
            });
        }
        let before = c.fails.len();
        case(
            &mut c,
            &base,
            &inputs,
            &args,
            ow.as_deref(),
            None,
            stdin,
            &f,
        );
        if c.fails.len() > before {
            println!("edge case {k}: {l}");
        }
        n += 1;
    }
    println!("{n} edge cases");
    c.finish(
        "stats6d edge cases",
        0,
        &[
            ("same", 150),
            ("oracle-same", 1),
            ("refusal", 6),
            ("d17-split-oracle", 6),
        ],
    );
}
