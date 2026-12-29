//! Differential tests of `sort` and `merge` against the reference samtools binary (gate 2
//!), through the built EXE.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED` and
//! `OPAQS_DIFF_ITERS`, then `cargo test -p opaqs-samtools --test differential_sort --
//! --ignored --nocapture --test-threads 1`.
//!
//! Compared for every run: exit status, stdout, the whole stderr (the reference's getopt
//! lines translated to glibc's, ledger D3; its strerror wordings to glibc's, D5), and every
//! file written, BGZF ones after inflating with their block sizes (D1). `@PG` lines are
//! compared without `VN`/`CL` and with this program's name (D2); a written index is checked
//! against the reference's index of our output. After every run, on success and failure, no
//! temporary file may be left. The harness functions marked "copied" are those of
//! `differential.rs`, unchanged but for the option tables of `sort` and `merge`.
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
    clippy::collapsible_else_if,
    clippy::needless_late_init,
    clippy::format_collect
)]

mod diff_harness;

use diff_harness::{cram, threads};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

// ---------------------------------------------------------------- harness (copied)

fn samtools() -> PathBuf {
    let dir = std::env::var_os("OPAQS_SAMTOOLS")
        .map(PathBuf::from)
        .expect("set OPAQS_SAMTOOLS to the folder holding the reference samtools.exe");
    let p = dir.join(format!("samtools{}", std::env::consts::EXE_SUFFIX));
    assert!(p.is_file(), "{} not found", p.display());
    let o = Command::new(&p)
        .arg("--version")
        .output()
        .expect("samtools --version");
    let v = String::from_utf8_lossy(&o.stdout);
    let first = v.lines().next().unwrap_or("").trim().to_string();
    assert_eq!(
        first, "samtools 1.25",
        "the reference must be samtools 1.25"
    );
    p
}

/// (exit code, stdout, stderr).
type Out = (i32, Vec<u8>, Vec<u8>);

fn crlf_to_lf(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i] == b'\r' && v.get(i + 1) == Some(&b'\n') {
            i += 1;
        }
        o.push(v[i]);
        i += 1;
    }
    o
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StdinMode {
    File,
    Pipe,
}

fn run_in(exe: &Path, dir: &Path, args: &[&str], stdin: &Path, mode: StdinMode) -> Out {
    run_in_env(exe, dir, args, stdin, mode, &[])
}

/// [`run_in`] with environment variables set for the child (phase 3b: the temporary
/// folder of `collate` and `reheader -c`).
fn run_in_env(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: &Path,
    mode: StdinMode,
    env: &[(&str, &str)],
) -> Out {
    let once = |args: &[&str], t| Some(run_in_env_once(exe, dir, args, stdin, mode, env, t));
    threads::twice(exe, Some(dir), args, &once).expect("a result")
}

fn run_in_env_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: &Path,
    mode: StdinMode,
    env: &[(&str, &str)],
    threads: Option<u32>,
) -> Out {
    use std::io::Write as _;
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    diff_harness::no_references(&mut c);
    for (k, v) in env {
        c.env(k, v);
    }
    let o = match mode {
        StdinMode::File => {
            c.stdin(std::fs::File::open(stdin).expect("stdin file"));
            c.output().expect("run")
        }
        StdinMode::Pipe => {
            c.stdin(Stdio::piped());
            let mut child = c.spawn().expect("run");
            let data = std::fs::read(stdin).expect("stdin file");
            let mut w = child.stdin.take().expect("stdin pipe");
            let t = std::thread::spawn(move || {
                let _ = w.write_all(&data);
            });
            let o = child.wait_with_output().expect("wait");
            let _ = t.join();
            o
        }
    };
    (o.status.code().unwrap_or(-1), o.stdout, o.stderr)
}

fn our_exe() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
}

fn lines(v: &[u8]) -> Vec<&[u8]> {
    let mut l: Vec<&[u8]> = v.split(|&c| c == b'\n').collect();
    if l.last().is_some_and(|x| x.is_empty()) {
        l.pop();
    }
    l
}

type LongOpt = (&'static str, u8, i32);

fn global_lopts(o: [u8; 6]) -> Vec<LongOpt> {
    let val = |v: u8, d: i32| match v {
        b'-' => i32::from(b'?'),
        0 => d,
        v => i32::from(v),
    };
    vec![
        ("input-fmt", 1, val(o[0], 128)),
        ("input-fmt-option", 1, val(o[1], 129)),
        ("output-fmt", 1, val(o[2], 130)),
        ("output-fmt-option", 1, val(o[3], 131)),
        ("reference", 1, val(o[4], 132)),
        ("threads", 1, val(o[5], 133)),
        ("write-index", 0, 134),
        ("verbosity", 1, 135),
    ]
}

/// The long options of `sort` and `merge` (bam_sort.c: `SAM_OPT_GLOBAL_OPTIONS('-', 0,
/// 'O', 0, 0, '@')`, then `threads`, `no-PG`, `template-coordinate`).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    match cmd {
        "sort" | "merge" => {
            let mut v = global_lopts(*b"-\0O\0\0@");
            v.extend([
                ("threads", 1, i32::from(b'@')),
                ("no-PG", 0, 1),
                ("template-coordinate", 0, 2),
            ]);
            Some(v)
        }
        // phase 3b (the option tables of bam_cat.c, bamshuf.c, bam_split.c, bam_reheader.c,
        // bam_addrprg.c, bam_samples.c, reset.c)
        "cat" => {
            let mut v = global_lopts(*b"---\0--");
            v.push(("no-PG", 0, 1));
            Some(v)
        }
        "collate" => {
            let mut v = global_lopts(*b"-\0\0\0\0@");
            v.push(("no-PG", 0, 1));
            Some(v)
        }
        "split" => {
            let mut v = global_lopts(*b"-\0\0\0\0@");
            v.extend([
                ("no-PG", 0, 1),
                ("max-split", 1, i32::from(b'M')),
                ("zero-pad", 1, i32::from(b'p')),
            ]);
            Some(v)
        }
        "reheader" => Some(vec![
            ("help", 0, i32::from(b'h')),
            ("in-place", 0, i32::from(b'i')),
            ("no-PG", 0, i32::from(b'P')),
            ("command", 1, i32::from(b'c')),
        ]),
        "addreplacerg" => {
            let mut v = global_lopts(*b"\0\0O\0\0@");
            v.push(("no-PG", 0, 1));
            Some(v)
        }
        "samples" => Some(Vec::new()),
        "reset" => {
            let mut v = global_lopts(*b"-\0O\0T@");
            v.extend([
                ("keep-tag", 1, 128 + i32::from(b'x')),
                ("remove-tag", 1, i32::from(b'x')),
                ("no-RG", 0, 1),
                ("reject-PG", 1, i32::from(b'p')),
                ("no-PG", 0, 2),
                ("dupflag", 0, 3),
            ]);
            Some(v)
        }
        _ => None,
    }
}

fn glibc_lookup(t: &[LongOpt], typed: &str) -> Result<Option<&'static str>, Vec<&'static str>> {
    if let Some(e) = t.iter().find(|o| o.0 == typed) {
        return Ok(Some(e.0));
    }
    let mut first: Option<&LongOpt> = None;
    let mut ambig: Vec<&'static str> = Vec::new();
    for o in t.iter().filter(|o| o.0.starts_with(typed)) {
        match first {
            None => first = Some(o),
            Some(f) if f.1 != o.1 || f.2 != o.2 => {
                if ambig.is_empty() {
                    ambig.push(f.0);
                }
                ambig.push(o.0);
            }
            Some(_) => {}
        }
    }
    if ambig.is_empty() {
        Ok(first.map(|f| f.0))
    } else {
        Err(ambig)
    }
}

fn glibc_for_mingw(line: &[u8], args: &[&str]) -> Option<Result<String, String>> {
    let s = String::from_utf8_lossy(line).into_owned();
    if s.starts_with("samtools ") {
        return None;
    }
    let (prog, msg) = s.split_once(": ")?;
    let forms = [
        "unknown option -- ",
        "option requires an argument -- ",
        "ambiguous option -- ",
        "option doesn't take an argument -- ",
    ];
    let (k, x) = forms
        .iter()
        .enumerate()
        .find_map(|(k, f)| msg.strip_prefix(f).map(|x| (k, x.to_string())))?;
    Some(translate_getopt(prog, k, &x, args).map_err(|e| format!("{s:?}: {e}")))
}

fn translate_getopt(prog: &str, k: usize, x: &str, args: &[&str]) -> Result<String, String> {
    let cmd = args.first().copied().unwrap_or("");
    let table = long_options(cmd);
    let long_cmd = table.as_ref().is_none_or(|t| !t.is_empty());
    let long_arg = |name: &str| -> Vec<&str> {
        args.iter()
            .copied()
            .filter(|a| {
                a.strip_prefix("--")
                    .is_some_and(|r| r == name || r.starts_with(&format!("{name}=")))
            })
            .collect()
    };
    let short_arg = |ch: char| {
        args.iter().skip(1).any(|a| {
            a.starts_with('-') && (!long_cmd || !a.starts_with("--")) && a[1..].contains(ch)
        })
    };
    let one = |x: &str| -> Option<char> {
        let mut c = x.chars();
        c.next().filter(|_| c.next().is_none())
    };
    let resolve = |typed: &str| -> Result<&'static str, String> {
        let t = table
            .as_ref()
            .ok_or(format!("no option table for {cmd:?}"))?;
        match glibc_lookup(t, typed) {
            Ok(Some(n)) => Ok(n),
            Ok(None) => Err(format!("--{typed} is not an option of {cmd}")),
            Err(_) => Err(format!("--{typed} is ambiguous for {cmd}")),
        }
    };
    let pick = |name: &str| -> Result<String, String> {
        let v = long_arg(name);
        match v.as_slice() {
            [a] => Ok((*a).to_string()),
            [a, rest @ ..] if rest.iter().all(|b| b == a) => Ok((*a).to_string()),
            [] => Err(format!("no argument --{name}")),
            _ => Err(format!("several arguments --{name}: {v:?}")),
        }
    };
    match k {
        0 => {
            let long = long_cmd && args.iter().any(|a| a.strip_prefix("--") == Some(x));
            let short = one(x).is_some_and(short_arg);
            match (long, short) {
                (true, false) => Ok(format!("{prog}: unrecognized option '--{x}'")),
                (false, true) => Ok(format!("{prog}: invalid option -- '{x}'")),
                _ => Err(format!(
                    "cannot tell a short from a long option ({long}, {short})"
                )),
            }
        }
        1 => {
            let long = !long_arg(x).is_empty();
            let short = one(x).is_some_and(short_arg);
            match (long, short) {
                (true, false) => Ok(format!(
                    "{prog}: option '--{}' requires an argument",
                    resolve(x)?
                )),
                (false, true) => Ok(format!("{prog}: option requires an argument -- '{x}'")),
                _ => Err(format!(
                    "cannot tell a short from a long option ({long}, {short})"
                )),
            }
        }
        2 => {
            let t = table
                .as_ref()
                .ok_or(format!("no option table for {cmd:?}"))?;
            let Err(poss) = glibc_lookup(t, x) else {
                return Err(format!("--{x} is not ambiguous for {cmd}"));
            };
            let mut l = format!("{prog}: option '{}' is ambiguous; possibilities:", pick(x)?);
            for p in poss {
                l.push_str(&format!(" '--{p}'"));
            }
            Ok(l)
        }
        _ => Ok(format!(
            "{prog}: option '--{}' doesn't allow an argument",
            resolve(x)?
        )),
    }
}

fn compare_stderr(r: &[u8], o: &[u8], args: &[&str]) -> Result<(), String> {
    let (rl, ol) = (lines(r), lines(o));
    let mut want: Vec<Vec<u8>> = Vec::with_capacity(rl.len());
    let mut untranslated = Vec::new();
    let mut ng = 0;
    for l in rl {
        match glibc_for_mingw(l, args) {
            None => want.push(l.to_vec()),
            Some(Ok(g)) => {
                ng += 1;
                want.push(g.into_bytes());
            }
            Some(Err(e)) => {
                untranslated.push(e);
                want.push(l.to_vec());
            }
        }
    }
    let ends = |v: &[u8]| v.is_empty() || v.ends_with(b"\n");
    if !untranslated.is_empty() || want.iter().map(Vec::as_slice).ne(ol) || ends(r) != ends(o) {
        return Err(format!(
            "stderr differs ({ng} getopt lines translated; untranslatable: {untranslated:?})\n\
             --- ref (getopt lines translated)\n{}--- ours\n{}",
            want.iter().fold(String::new(), |mut s, l| {
                s.push_str(&String::from_utf8_lossy(l));
                s.push('\n');
                s
            }),
            String::from_utf8_lossy(o)
        ));
    }
    Ok(())
}

fn bgzf_blocks(b: &[u8]) -> Option<(Vec<u8>, Vec<u32>)> {
    let mut out = Vec::new();
    let mut sizes = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b.len() - i < 26
            || b[i..i + 4] != [0x1f, 0x8b, 8, 4]
            || &b[i + 12..i + 16] != b"BC\x02\x00"
        {
            return None;
        }
        let bsize = usize::from(u16::from_le_bytes([b[i + 16], b[i + 17]])) + 1;
        if i + bsize > b.len() || bsize < 26 {
            return None;
        }
        let mut d = flate2::Decompress::new(false);
        let mut buf = vec![0u8; 0x10000];
        let _ = d.decompress(
            &b[i + 18..i + bsize - 8],
            &mut buf,
            flate2::FlushDecompress::Finish,
        );
        let n = d.total_out() as usize;
        out.extend_from_slice(&buf[..n]);
        sizes.push(n as u32);
        i += bsize;
    }
    Some((out, sizes))
}

fn normalise(b: &[u8]) -> Vec<u8> {
    match bgzf_blocks(b) {
        Some((data, sizes)) if !b.is_empty() => {
            let mut v = b"BGZF blocks ".to_vec();
            for s in sizes {
                v.extend_from_slice(format!("{s} ").as_bytes());
            }
            // the raw bytes too: they are the reference's (ledger D1 ended
            // for libdeflate outputs); `pg_normalise` drops this where @PG is edited (D2)
            v.extend_from_slice(
                format!("raw {:08x} {}", opaqs_hts::deflate::crc32(0, b), b.len()).as_bytes(),
            );
            v.extend_from_slice(b"\n");
            v.extend_from_slice(&data);
            v
        }
        _ => b.to_vec(),
    }
}

/// The strerror texts of the Windows reference that glibc words differently (ledger D5).
fn linux_strerror(e: &[u8]) -> (Vec<u8>, usize) {
    const WORDING: [(&[u8], &[u8]); 2] = [
        (b": Result too large", b": Numerical result out of range"),
        (b": Invalid seek", b": Illegal seek"),
    ];
    let mut out = Vec::with_capacity(e.len());
    let mut n = 0;
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let hit = WORDING.iter().find_map(|&(win, linux)| {
            body.strip_suffix(win)
                .filter(|head| head.starts_with(b"samtools ") || head.starts_with(b"[E::"))
                .map(|head| (head, linux))
        });
        match hit {
            Some((head, linux)) => {
                out.extend_from_slice(head);
                out.extend_from_slice(linux);
                out.extend_from_slice(&l[body.len()..]);
                n += 1;
            }
            None => out.extend_from_slice(l),
        }
    }
    (out, n)
}

/// `@PG` lines without `VN`/`CL`, this program's name as samtools' (ledger D2).
fn pg_normalise(v: &[u8], ours: bool) -> Vec<u8> {
    let s = String::from_utf8_lossy(v).into_owned();
    let mut o = String::new();
    for l in s.split_inclusive('\n') {
        if l.starts_with("BGZF blocks ")
            && let Some(at) = l.find(" raw ")
        {
            o.push_str(&l[..at]);
            o.push('\n');
            continue;
        }
        if !l.starts_with("@PG\t") {
            o.push_str(l);
            continue;
        }
        let l = if ours {
            l.replace("OpaqsRustySamtools", "samtools")
        } else {
            l.to_string()
        };
        let nl = l.ends_with('\n');
        let body = l.trim_end_matches('\n');
        let kept: Vec<&str> = body
            .split('\t')
            .filter(|f| !f.starts_with("VN:") && !f.starts_with("CL:"))
            .collect();
        o.push_str(&kept.join("\t"));
        if nl {
            o.push('\n');
        }
    }
    o.into_bytes()
}

/// SplitMix64 (copied).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    fn chance(&mut self, pct: u64) -> bool {
        self.below(100) < pct
    }
    fn pick<'a>(&mut self, v: &[&'a str]) -> &'a str {
        v[self.below(v.len() as u64) as usize]
    }
}

fn seed() -> u64 {
    std::env::var("OPAQS_DIFF_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| {
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_nanos() as u64)
                .unwrap_or(1)
        })
}

fn iters() -> u64 {
    std::env::var("OPAQS_DIFF_ITERS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(300)
}

/// The minimum for a stage reached by chance (copied): a third of the expectation, but not
/// more than four standard deviations below it, and at least once. A count of rare cases
/// scatters like a Poisson variable: with 10 expected, 2 or fewer come about once in 360
/// runs, and seed 20270112 met exactly that (`large-reference` 2, minimum 3, no mismatch).
fn by_chance(expected: u64) -> u64 {
    if expected == 0 {
        0
    } else {
        (expected / 3)
            .min(expected.saturating_sub(4 * expected.isqrt()))
            .max(1)
    }
}

fn assert_stages(
    name: &str,
    seed: u64,
    stages: &BTreeMap<&'static str, u64>,
    mins: &[(&str, u64)],
) {
    println!("{name} (seed {seed}) stages reached: {stages:?}");
    for (stage, min) in mins {
        let got = stages.get(stage).copied().unwrap_or(0);
        if got < min * 2 {
            println!("{name} (seed {seed}) margin: stage '{stage}' reached {got}, minimum {min}");
        }
        assert!(
            got >= *min,
            "{name} (seed {seed}): stage '{stage}' reached {got} times, expected at least {min} ({stages:?})"
        );
    }
}

// ---------------------------------------------------------------- the case runner

struct Check {
    exe: PathBuf,
    empty: PathBuf,
    fails: Vec<String>,
    stages: BTreeMap<&'static str, u64>,
    flip: bool,
    /// phase 3b, `split`: the number of records of the case's input (ledger D17 check).
    expect_records: Option<u64>,
    /// phase 3b, `cat`: the leading inputs (in C's order, as named) with no byte after
    /// their header (ledger D4 mapping); empty when the first input has bytes after it.
    d4_cat_first: Vec<String>,
}

impl Check {
    fn new(exe: &Path, dir: &Path) -> Self {
        let empty = dir.join("empty-stdin");
        std::fs::write(&empty, b"").expect("empty stdin");
        Self {
            exe: exe.to_path_buf(),
            empty,
            fails: Vec::new(),
            stages: BTreeMap::new(),
            flip: false,
            expect_records: None,
            d4_cat_first: Vec::new(),
        }
    }
    fn hit(&mut self, s: &'static str) {
        *self.stages.entry(s).or_insert(0) += 1;
    }
    fn fail(&mut self, m: String) {
        println!("FAIL: {m}");
        self.fails.push(m);
    }
}

/// One side of a case: the result, the files left in the run folder (normalised), and
/// what of them are temporary files.
struct Side {
    out: Out,
    files: BTreeMap<String, Vec<u8>>,
    leftovers: Vec<String>,
}

/// A temporary file of sort: `PREFIX.NNNN.bam`, `PREFIX.NNNN-TTT.bam`, or anything inside
/// a `samtools.PID.T.tmp` name.
/// The folder of a failing case goes away with the test's temporary folder. With
/// `OPAQS_DIFF_KEEP_DIR` set, a copy of it is put there first so that the case can be run
/// again by hand.
fn kept(dir: &Path) {
    fn copy(from: &Path, to: &Path) {
        let _ = std::fs::create_dir_all(to);
        for e in std::fs::read_dir(from).into_iter().flatten().flatten() {
            let dest = to.join(e.file_name());
            if e.path().is_dir() {
                copy(&e.path(), &dest);
            } else {
                let _ = std::fs::copy(e.path(), dest);
            }
        }
    }
    match std::env::var_os("OPAQS_DIFF_KEEP_DIR") {
        Some(base) => {
            let dest = Path::new(&base).join(dir.file_name().unwrap_or_default());
            copy(dir, &dest);
            println!("kept {}", dest.display());
        }
        None => println!(
            "failing case folder {} (set OPAQS_DIFF_KEEP_DIR to keep a copy)",
            dir.display()
        ),
    }
}

fn is_temp_name(n: &str) -> bool {
    if n.contains("samtools.") && n.contains(".tmp.") {
        return true;
    }
    let Some(stem) = n.strip_suffix(".bam") else {
        return false;
    };
    let tail: &str = match stem.rfind('.') {
        Some(p) => &stem[p + 1..],
        None => return false,
    };
    let (num, tries) = tail
        .split_once('-')
        .map_or((tail, None), |(a, b)| (a, Some(b)));
    num.len() >= 4
        && num.bytes().all(|c| c.is_ascii_digit())
        && tries.is_none_or(|t| t.len() == 3 && t.bytes().all(|c| c.is_ascii_digit()))
}

fn run_side(
    c: &mut Check,
    exe: &Path,
    base: &Path,
    sub: &str,
    inputs: &[String],
    dirs: &[&str],
    args: &[&str],
    stdin: Option<&str>,
    mode: StdinMode,
) -> Side {
    let d = base.join(sub);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("dir");
    for i in inputs {
        std::fs::copy(base.join(i), d.join(i)).expect("copy input");
    }
    for x in dirs {
        std::fs::create_dir_all(d.join(x)).expect("tmp dir");
    }
    let stdin_path = stdin.map_or_else(|| c.empty.clone(), |s| base.join(s));
    // phase 3b: a run that makes the folder TMPD gets it as its temporary folder (TMPDIR as
    // Linux reads it; TMP/TEMP for the Windows reference's GetTempPath)
    let env: &[(&str, &str)] = if dirs.contains(&TMPD) {
        &[("TMPDIR", TMPD), ("TMP", TMPD), ("TEMP", TMPD)]
    } else {
        &[]
    };
    let (code, out, err) = run_in_env(exe, &d, args, &stdin_path, mode, env);
    let err = if exe == c.exe {
        let (e, n) = linux_strerror(&crlf_to_lf(&err));
        for _ in 0..n {
            c.hit("win32-strerror");
        }
        e
    } else {
        err
    };
    // phase 3b: the name mkstemp made for `reheader -c` is never compared
    let mut err = if args.first() == Some(&"reheader") {
        blank_mkstemp(&err)
    } else {
        err
    };
    // phase 3b, ledger D5: the errno that `samples -X` prints for a list line
    // without a tab is what isatty(STDIN_FILENO) left: ENOTTY on Linux, nothing on Windows
    if exe == c.exe && args.first() == Some(&"samples") {
        let (e, n) = isatty_errno(&err);
        err = e;
        for _ in 0..n {
            c.hit("win32-isatty-errno");
        }
    }
    // phase 3b, ledger D4: the first input of `cat` has no byte after its header,
    // so C checks its uninitialised `ebuf`, and again for every following input with no byte
    // after its header until one has: the Windows reference warns and writes the 28 bytes it
    // finds there (zeros, or other stack bytes: seed 20270742 of `cat`, `- in1.h.bam` with a
    // header-only standard input, warned once and wrote non-zero bytes); the port checks
    // nothing there. Taken out of the reference's result, one 28-byte run per warning.
    let mut out = out;
    if exe == c.exe && args.first() == Some(&"cat") && !c.d4_cat_first.is_empty() {
        let mut k = 0;
        for name in c.d4_cat_first.clone() {
            let line = format!(
                "[bam_cat] WARNING: Unexpected block structure in file '{name}'. Possible output corruption.\n"
            );
            let s = String::from_utf8_lossy(&err).into_owned();
            if let Some(p) = s.find(&line) {
                err = format!("{}{}", &s[..p], &s[p + line.len()..]).into_bytes();
                c.hit("d4-cat-uninitialised-ebuf");
                k += 1;
            }
        }
        out = drop_raw_runs(&out, k);
        if let Ok(v) = std::fs::read(d.join("out.bam")) {
            std::fs::write(d.join("out.bam"), drop_raw_runs(&v, k)).expect("w");
        }
    }
    // phase 3b: `cat` and `reheader` copy damaged or EOF-less inputs as they are; their
    // output is BGZF around the bytes that are not a block
    let norm: fn(&[u8]) -> Vec<u8> = if matches!(args.first(), Some(&"cat" | &"reheader")) {
        normalise_lenient
    } else {
        normalise
    };
    let mut files = BTreeMap::new();
    let mut leftovers = Vec::new();
    for e in std::fs::read_dir(&d).expect("dir").flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if inputs.contains(&name) {
            continue;
        }
        if e.path().is_dir() {
            for f in std::fs::read_dir(e.path()).expect("sub").flatten() {
                leftovers.push(format!("{name}/{}", f.file_name().to_string_lossy()));
            }
            continue;
        }
        if is_temp_name(&name) {
            leftovers.push(name.clone());
        }
        let mut v = std::fs::read(e.path()).expect("read");
        // ledger D5: `samples -o` is opened in text mode by the Windows build (CR LF)
        if exe == c.exe && args.first() == Some(&"samples") && v.contains(&b'\r') {
            v = crlf_to_lf(&v);
            c.hit("win32-text-mode-output");
        }
        files.insert(name, norm(&v));
    }
    Side {
        out: (code, norm(&out), err),
        files,
        leftovers,
    }
}

/// The temporary folder of the phase 3b cases (a relative name: the messages that show it
/// are the same on both sides).
const TMPD: &str = "tmpd3b";

/// The reference's "Expected path-to-bam(tab)..." lines with the errno Linux prints after
/// them (ENOTTY, left by isatty); how many were changed.
fn isatty_errno(e: &[u8]) -> (Vec<u8>, usize) {
    let mut o = Vec::with_capacity(e.len());
    let mut n = 0;
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        if body.starts_with(b"samtools samples: Expected path-to-bam(tab)path-to-index but got \"")
            && body.ends_with(b"\"")
        {
            o.extend_from_slice(body);
            o.extend_from_slice(b": Inappropriate ioctl for device");
            o.extend_from_slice(&l[body.len()..]);
            n += 1;
        } else {
            o.extend_from_slice(l);
        }
    }
    (o, n)
}

/// The first run of `k` times 28 bytes that is no BGZF block, comes after one and before the
/// next one (or the end), taken out (ledger D4 of `cat`, see `run_side`).
fn drop_raw_runs(v: &[u8], k: usize) -> Vec<u8> {
    const MAGIC: [u8; 4] = [0x1f, 0x8b, 8, 4];
    let n = 28 * k;
    let mut i = 0;
    while n > 0 && i + 18 <= v.len() {
        if v[i..i + 4] != MAGIC {
            break;
        }
        let bsize = usize::from(u16::from_le_bytes([v[i + 16], v[i + 17]])) + 1;
        let j = i + bsize;
        if j + n <= v.len()
            && !v[j..].starts_with(&MAGIC)
            && (j + n == v.len() || v[j + n..].starts_with(&MAGIC))
        {
            let mut o = v[..j].to_vec();
            o.extend_from_slice(&v[j + n..]);
            return o;
        }
        i = j;
    }
    v.to_vec()
}

/// `reheaderXXXXXX` as `mkstemp` fills it in: blanked.
fn blank_mkstemp(e: &[u8]) -> Vec<u8> {
    let pat = b"reheader";
    let mut o = Vec::with_capacity(e.len());
    let mut i = 0;
    while i < e.len() {
        if e[i..].starts_with(pat)
            && e.len() >= i + pat.len() + 6
            && e[i + pat.len()..i + pat.len() + 6]
                .iter()
                .all(u8::is_ascii_alphanumeric)
            && i > 0
            && (e[i - 1] == b'/' || e[i - 1] == b'\\')
        {
            o.extend_from_slice(b"reheaderXXXXXX");
            i += pat.len() + 6;
            continue;
        }
        o.push(e[i]);
        i += 1;
    }
    o
}

/// A whole BGZF block at `i` that inflates to the size and the CRC it states: its length in
/// the file and its data.
fn bgzf_block_at(b: &[u8], i: usize) -> Option<(usize, Vec<u8>)> {
    if b.len() - i < 26 || b[i..i + 4] != [0x1f, 0x8b, 8, 4] || &b[i + 12..i + 16] != b"BC\x02\x00"
    {
        return None;
    }
    let bsize = usize::from(u16::from_le_bytes([b[i + 16], b[i + 17]])) + 1;
    if bsize < 26 || i + bsize > b.len() {
        return None;
    }
    let end = i + bsize;
    let crc = u32::from_le_bytes(b[end - 8..end - 4].try_into().ok()?);
    let isize = u32::from_le_bytes(b[end - 4..end].try_into().ok()?) as usize;
    if isize > 0x10000 {
        return None;
    }
    let mut d = flate2::Decompress::new(false);
    let mut buf = vec![0u8; 0x10000];
    let status = d
        .decompress(
            &b[i + 18..end - 8],
            &mut buf,
            flate2::FlushDecompress::Finish,
        )
        .ok()?;
    if status != flate2::Status::StreamEnd || d.total_out() as usize != isize {
        return None;
    }
    buf.truncate(isize);
    let mut c = flate2::Crc::new();
    c.update(&buf);
    (c.sum() == crc).then_some((bsize, buf))
}

/// As [`normalise`], but bytes that are not a whole BGZF block are kept as they are and the
/// blocks after them inflated again (`cat` copies an input without its EOF block, or with a
/// damaged or cut block, as it is; the blocks it compresses itself come after such bytes).
///
/// A block counts only when it is whole and sound ([`bgzf_block_at`]). The header of a block
/// that was cut off still names its full size, and taken at its word it swallows the start
/// of what follows, so that nothing after it can be read (seen on seed 20261226: `cat` after
/// a cut input; the block the program compressed itself held the same data on both sides).
fn normalise_lenient(b: &[u8]) -> Vec<u8> {
    let mut i = 0;
    let mut layout = String::new();
    let mut data = Vec::new();
    let mut junk = 0usize;
    let mut any_junk = false;
    while i < b.len() {
        if let Some((bsize, block)) = bgzf_block_at(b, i) {
            if junk > 0 {
                layout.push_str(&format!("J{junk} "));
                data.extend_from_slice(b"\n--raw--\n");
                junk = 0;
            }
            layout.push_str(&format!("{} ", block.len()));
            data.extend_from_slice(&block);
            i += bsize;
        } else {
            if junk == 0 {
                data.extend_from_slice(b"\n--raw--\n");
            }
            any_junk = true;
            data.push(b[i]);
            junk += 1;
            i += 1;
        }
    }
    if !any_junk {
        return normalise(b);
    }
    if junk > 0 {
        layout.push_str(&format!("J{junk} "));
    }
    let mut v = format!("BGZF blocks with raw bytes {layout}\n").into_bytes();
    v.extend_from_slice(&data);
    v
}

/// The lines of `sort` that say how many files and blocks it merges, and the other lines.
fn merging_lines(e: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let (a, b): (Vec<&[u8]>, Vec<&[u8]>) = e
        .split_inclusive(|&c| c == b'\n')
        .partition(|l| l.starts_with(b"[bam_sort_core] merging from "));
    (a.concat(), b.concat())
}

/// Run `args` on both sides (each in its own copy of `inputs`, with the folders `dirs`
/// made) and compare everything. With `-@ N` the reference is also run without it; when
/// its results differ, ours is compared with the run without (ledger D13). Returns the
/// reference's result.
fn sm_case(
    c: &mut Check,
    base: &Path,
    what: &str,
    inputs: &[String],
    dirs: &[&str],
    args: &[&str],
    stdin: Option<&str>,
    keep_pg: bool,
) -> Out {
    c.flip = !c.flip;
    let mode = if c.flip {
        StdinMode::Pipe
    } else {
        StdinMode::File
    };
    let exe = c.exe.clone();
    let mut r = run_side(c, &exe, base, "ref", inputs, dirs, args, stdin, mode);
    // the arguments of the reference run that `r` holds (without threads after D13)
    let mut ref_args: Vec<&str> = args.to_vec();
    // `-@ N` and the long form, abbreviated as the generator writes it (`--thre N`)
    // (every one of them is removed for the run without threads)
    let is_thr = |a: &str| a == "-@" || (a.len() >= 5 && "--threads".starts_with(a));
    // the exit status of the reference with the same `-@`, what it says it merges, and the
    // rest of its stderr
    let mut with_threads: Option<(i32, (Vec<u8>, Vec<u8>))> = None;
    if args.iter().any(|a| is_thr(a)) {
        let mut un: Vec<&str> = Vec::new();
        let mut k = 0;
        while k < args.len() {
            if is_thr(args[k]) {
                k += 2;
                continue;
            }
            un.push(args[k]);
            k += 1;
        }
        let r0 = run_side(c, &exe, base, "ref0", inputs, dirs, &un, stdin, mode);
        let pg = |v: &[u8]| pg_normalise(v, false);
        let same = r.out.0 == r0.out.0
            && pg(&r.out.1) == pg(&r0.out.1)
            && r.out.2 == r0.out.2
            && r.files.len() == r0.files.len()
            && r.files
                .iter()
                .zip(&r0.files)
                .all(|((k, v), (k0, v0))| k == k0 && pg(v) == pg(v0));
        if same {
            c.hit("threads-same-reference");
        } else {
            c.hit("threads-change-reference");
            if args.first() == Some(&"sort") {
                with_threads = Some((r.out.0, merging_lines(&r.out.2)));
            }
            r = r0;
            ref_args = un;
        }
    }
    // Ledger D17: a temporary name of `sort` that is taken. The reference retries under the
    // next name, but its failed attempt has already consumed the first record of the block
    // in memory: its output lacks one record for every retry, with exit status 0. Ours must
    // hold what the reference writes when no name is taken (stdout and files); the exit
    // status and stderr (the "File exists" lines) stay those of the run with the names taken.
    if args.first() == Some(&"sort")
        && String::from_utf8_lossy(&r.out.2).contains("\": File exists")
    {
        let clean: Vec<String> = inputs
            .iter()
            .filter(|i| !is_temp_name(i))
            .cloned()
            .collect();
        let r1 = run_side(c, &exe, base, "ref1", &clean, dirs, &ref_args, stdin, mode);
        if r1.out.1 == r.out.1 && r1.files == r.files {
            c.hit("d17-reference-kept-its-records");
        } else {
            c.hit("d17-reference-lost-records");
        }
        r.out.1 = r1.out.1;
        r.files = r1.files;
    }
    // Ledger D17: the final merge of `sort` reopens its temporary files
    // with the input options, so `filter=` runs a second time, in a minimiser order on
    // records whose pos / mpos / isize hold the cached hash: the reference drops records
    // that passed the filter, exit status 0. Ours reads its temporary files back without the
    // filter; stdout and files must be what the reference writes with everything in memory
    // (no `-m`), exit status and stderr ("merging from N files") those of the run as given.
    if sort_filter_through_temp_files(&ref_args, &r.out.2) {
        let mut un: Vec<&str> = Vec::new();
        let mut k = 0;
        while k < ref_args.len() {
            if ref_args[k] == "-m" {
                k += 2;
                continue;
            }
            un.push(ref_args[k]);
            k += 1;
        }
        let r2 = run_side(c, &exe, base, "ref2", inputs, dirs, &un, stdin, mode);
        c.hit("d17-sort-filter-applied-to-temp-files");
        if r2.out.1 != r.out.1 || r2.files != r.files {
            c.hit("d17-sort-filter-reference-lost-records");
        }
        r.out.1 = r2.out.1;
        r.files = r2.files;
    }
    let mut o = run_side(c, &our_exe(), base, "ours", inputs, dirs, args, stdin, mode);
    c.hit("command");
    // Ledger D13: `-m` counts for each thread, and by a tag whose values do not compare in one
    // order (numbers, letters and texts mixed) the order of `sort` depends on where the memory
    // cuts the input: ours must be what the reference writes with that much memory at once
    if with_threads.is_some()
        && args.contains(&"-t")
        && (o.out.1 != r.out.1 || o.files != r.files)
        && let Some(i) = ref_args.iter().position(|a| *a == "-m")
        && let Some(n) =
            (args.iter().position(|a| is_thr(a))).and_then(|k| args.get(k + 1)?.parse::<u64>().ok())
        && let Some(m) = ref_args.get(i + 1)
        && let digits = m.len() - m.trim_start_matches(|c: char| c.is_ascii_digit()).len()
        && let Ok(v) = m[..digits].parse::<u64>()
    {
        let all = format!("{}{}", v * n.max(1), &m[digits..]);
        let mut a = ref_args.clone();
        a[i + 1] = &all;
        let r3 = run_side(c, &exe, base, "ref3", inputs, dirs, &a, stdin, mode);
        if r3.out.0 == r.out.0 && r3.out.1 == o.out.1 && r3.files == o.files {
            c.hit("d13-order-of-that-much-memory");
            (r.out.1, r.files) = (r3.out.1, r3.files);
        }
    }
    let name = format!("{what} [{}] (stdin {mode:?})", args.join(" "));
    // Ledger D17: `cat` and `reheader` refuse a BAM whose blocks are cut short or are none,
    // where the reference copies them, exit status 0: one of the inputs is then a file the
    // reference itself cannot read to its end
    if matches!(args.first(), Some(&"cat" | &"reheader"))
        && (r.out.0, o.out.0) == (0, 1)
        && String::from_utf8_lossy(&o.out.2).contains("is damaged: a BGZF block")
    {
        let unreadable = inputs.iter().filter(|i| i.ends_with(".bam")).any(|i| {
            let a = ["view", "-c", i.as_str()];
            run_in(&exe, base, &a, &c.empty, StdinMode::File).0 != 0
        }) || stdin.is_some_and(|i| {
            let a = ["view", "-c", "-"];
            run_in(&exe, base, &a, &base.join(i), StdinMode::File).0 != 0
        });
        if unreadable {
            c.hit("d17-damaged-bam-not-copied");
        } else {
            c.fail(format!(
                "{name}: refused, but the reference reads every input"
            ));
        }
        return r.out;
    }
    // Ledger D13: the one line in which `-@` shows, how many files and in-memory blocks are
    // merged, is the reference's with the same `-@`; everything else the reference's without
    if let Some((exit, (said, other))) = with_threads {
        let (ours, rest) = merging_lines(&o.out.2);
        if exit == o.out.0 {
            c.hit("threads-merging-line");
            if ours != said {
                c.fail(format!(
                    "{name}: says {:?}, the reference {:?}",
                    String::from_utf8_lossy(&ours),
                    String::from_utf8_lossy(&said)
                ));
            }
        }
        r.out.2 = merging_lines(&r.out.2).1;
        if exit == o.out.0 && rest == other && rest != r.out.2 {
            // N times the memory: fewer temporary files, or none, and so no word about
            // their names (`-T` with a name that is taken)
            c.hit("threads-fewer-temporary-files");
            r.out.2 = other;
        }
        o.out.2 = rest;
    }
    // Ledger D3: an option that takes an argument, given as the last word and without one,
    // after at least one word that is no option. glibc, which the port follows, looks at the
    // end of the line and says "option requires an argument". The reference's getopt (the
    // BSD code of mingw) has by then moved the earlier non-options behind the option, and
    // takes the first of them as the argument: `collate 2 in.bam pre -@` runs with `-@ 2`
    // there, and with "option requires an argument -- '@'" on Linux (seeds 20261225/6).
    if let Some(last) = args.last()
        && args.len() > 2
        && last.len() == 2
        && last.starts_with('-')
        && args[1..args.len() - 1].iter().any(|a| !a.starts_with('-'))
        && String::from_utf8_lossy(&o.out.2).starts_with(&format!(
            "{}: option requires an argument -- '{}'\n",
            args[0],
            &last[1..]
        ))
    {
        c.hit("d3-mingw-getopt-takes-a-non-option-as-argument");
        if o.out.0 != 1 {
            c.fail(format!(
                "{name}: an option without its argument must end in exit status 1, not {}",
                o.out.0
            ));
        }
        return r.out;
    }
    if !o.leftovers.is_empty() {
        c.fail(format!(
            "{name}: temporary files left by ours: {:?}",
            o.leftovers
        ));
    }
    if !r.leftovers.is_empty() {
        // phase 3b, proposed ledger entry: `collate` never removes its temporary files when
        // it fails after making them (bamshuf.c `fail:`); the port removes them
        if args.first() == Some(&"collate") && r.out.0 != 0 && o.out.0 != 0 {
            for f in &r.leftovers {
                r.files.remove(f);
            }
            c.hit("collate-temporary-files-kept-by-the-reference");
        } else if r.out.0 != 0 && o.out.0 != 0 {
            // ledger D5: when the final output cannot be created, bam_merge_simple returns
            // with the temporary files still open; Linux unlinks an open file, Windows
            // refuses (sharing violation), so the Windows reference leaves them behind
            for f in &r.leftovers {
                r.files.remove(f);
            }
            c.hit("win32-open-temporary-file-kept");
        } else {
            c.fail(format!(
                "{what}: the reference left temporary files on success: {:?}",
                r.leftovers
            ));
        }
    }
    // CRAM output: the reference's file but for `@PG`, or else the
    // reference decodes it to the records the port writes as SAM, and that run is compared
    // with the reference's as a case of its own
    if r.out.0 == o.out.0
        && let Some(a2) = cram::as_sam_args(args)
    {
        let sam_args: Vec<&str> = a2.iter().map(String::as_str).collect();
        let mut theirs = (std::mem::take(&mut r.out.1), std::mem::take(&mut r.files));
        let ours = (std::mem::take(&mut o.out.1), std::mem::take(&mut o.files));
        let got = cram::settle(&exe, &mut theirs, &ours, || {
            let s = run_side(
                c,
                &our_exe(),
                base,
                "ours_sam",
                inputs,
                dirs,
                &sam_args,
                stdin,
                mode,
            );
            Some((s.out.1, s.files))
        });
        (r.out.1, r.files) = theirs;
        (o.out.1, o.files) = ours;
        match got {
            Ok(stages) => {
                for s in &stages {
                    c.hit(s);
                }
                if stages.contains(&cram::BY_RECORDS) {
                    o.out.2 = cram::off_ref_warnings(&o.out.2).0;
                    sm_case(c, base, what, inputs, dirs, &sam_args, stdin, keep_pg);
                }
            }
            Err(e) => {
                c.fail(format!("{name}: {e}"));
                return r.out;
            }
        }
    }
    // Ledger D17: an output that is the same file as an input is refused
    // before it is opened (`cat`, `merge`, `addreplacerg`, `reset`, `collate`). Accepted only
    // when the command line really names one file as both, checked here by file identity in
    // our run folder, with exit status 1 and the input left as it was.
    if let Some((out_name, in_name)) = output_is_an_input_refusal(&o.out.2) {
        c.hit("d17-output-is-an-input");
        let od = base.join("ours");
        let id = |n: &str| file_identity(&od.join(n));
        let named_out = args.windows(2).any(|w| w[0] == "-o" && w[1] == out_name)
            || (args.first() == Some(&"collate")
                && args.iter().any(|w| {
                    ["bam", "sam", "cram"]
                        .iter()
                        .any(|ext| format!("{w}.{ext}") == out_name)
                }));
        let named_in = args.contains(&in_name.as_str()) || listed_in_a_list(args, &od, &in_name);
        let same = id(&out_name).is_some() && id(&out_name) == id(&in_name);
        let untouched =
            std::fs::read(od.join(&in_name)).ok() == std::fs::read(base.join(&in_name)).ok();
        // `sort -o X X` works in C (its output is opened after the input is read) and must
        // never be refused; `split` has its own refusal
        let command = matches!(
            args.first(),
            Some(&("cat" | "merge" | "addreplacerg" | "reset" | "collate"))
        );
        if !(command && named_out && named_in && same && untouched && o.out.0 == 1) {
            c.fail(format!(
                "{name}: D17 output-is-an-input refusal not explained by the command line \
                 (a refusing command {command}, output named {named_out}, input named \
                 {named_in}, same file {same}, input untouched {untouched}, exit {})",
                o.out.0
            ));
        }
        return r.out;
    }
    // phase 3b, ledger D4: where samtools 1.25 dereferences a NULL pointer, the
    // port refuses with a message that says so; the reference must have crashed
    if String::from_utf8_lossy(&o.out.2).contains("(samtools 1.25 crashes here); refused") {
        c.hit("d4-reference-crash");
        // a crash is no exit status 0..255 (Windows: an NTSTATUS such as 0xC0000005)
        if o.out.0 != 1 || (0..=255).contains(&r.out.0) {
            c.fail(format!(
                "{name}: D4 refusal: ours exit {} (want 1), the reference exit {} (want a crash)",
                o.out.0, r.out.0
            ));
        }
        return r.out;
    }
    // phase 3b, ledger D17: `split` opens an output a second time over the input or
    // another output; the port refuses, the reference loses records (or fails for another
    // reason)
    if String::from_utf8_lossy(&o.out.2).contains("overwrites it and loses records); refused") {
        c.hit("d17-split-same-file");
        let why = split_refusal_explained(c, base, inputs, args, stdin, &o.out.2);
        if let Ok(stage) = why {
            c.hit(stage);
        }
        if o.out.0 == 0 {
            c.fail(format!("{name}: D17 refusal with exit status 0"));
        } else if let Err(e) = why {
            c.fail(format!(
                "{name}: D17 refusal of split not explained by the command: {e}"
            ));
        } else if r.out.0 != 0 {
            c.hit("d17-split-same-file-reference-failed-too");
        } else {
            let want = c.expect_records.unwrap_or(0);
            let mut got = 0u64;
            let mut unreadable = false;
            let rd = base.join("ref");
            for k in r.files.keys() {
                if k.ends_with(".csi") || k.ends_with(".bai") {
                    continue;
                }
                let v = run_in(&exe, &rd, &["view", "-c", k], &c.empty, StdinMode::File);
                match String::from_utf8_lossy(&v.1).trim().parse::<u64>() {
                    Ok(n) if v.0 == 0 => got += n,
                    _ => unreadable = true,
                }
            }
            if unreadable || got < want {
                c.hit("d17-reference-lost-records-in-split");
            } else {
                // The refusal is a property of the command (a name opened twice, or the
                // input itself opened for writing), not of what one run happens to lose:
                // here the reference's outputs still hold every record (all of them in the
                // `-u` file, the read-group outputs empty), and its input is gone when the
                // name was the input's.
                c.hit("d17-split-refused-though-the-reference-kept-its-records");
            }
        }
        return r.out;
    }
    // ledger D5: the k-mer mask `(1L << (2*kmer)) - 1` with the Windows build's 32-bit long.
    // Built with the test-only feature `model-win32-long` the port computes that mask as
    // the Windows build does, and these cases are compared in full like every other.
    if kmer_d5(args) && cfg!(feature = "model-win32-long") {
        c.hit("d5-kmer-mask-compared-in-the-model");
    } else if kmer_d5(args) {
        c.hit("d5-kmer-mask");
        if r.out.0 != o.out.0 {
            c.fail(format!(
                "{name}: exit ref={} ours={} (D5 k-mer case)",
                r.out.0, o.out.0
            ));
        }
        return r.out;
    }
    // --write-index: our index against the reference's index of our output
    let idx_names: Vec<String> = o
        .files
        .keys()
        .filter(|k| (k.ends_with(".csi") || k.ends_with(".bai")) && !inputs.contains(k))
        .cloned()
        .collect();
    if o.out.0 == 0 {
        for k in &idx_names {
            r.files.remove(k);
            let ours_idx = o.files.remove(k).unwrap_or_default();
            let data = if k == "out.bai" {
                "out.bam".to_string()
            } else {
                k.strip_suffix(".csi")
                    .or_else(|| k.strip_suffix(".bai"))
                    .unwrap_or(k)
                    .to_string()
            };
            let d = base.join("ours");
            let csi = k.ends_with(".csi");
            let mut a: Vec<&str> = vec!["index"];
            if csi {
                a.push("-c");
            }
            a.extend([data.as_str(), "check.idx"]);
            let rr = run_in(&exe, &d, &a, &c.empty, StdinMode::File);
            let built = std::fs::read(d.join("check.idx")).unwrap_or_default();
            let _ = std::fs::remove_file(d.join("check.idx"));
            if rr.0 != 0 {
                c.fail(format!(
                    "{name}: the reference cannot index our {data}: {}",
                    String::from_utf8_lossy(&rr.2)
                ));
            } else if normalise(&built) != ours_idx {
                c.fail(format!(
                    "{name}: our {k} differs from the reference's index of our output"
                ));
            } else {
                c.hit(if csi {
                    "write-index-csi-same"
                } else {
                    "write-index-bai-same"
                });
            }
        }
    } else {
        // A run that fails can leave the indexes of the outputs it had finished (seed
        // 20270303: `split --write-index` fails on its unsorted `-u` file, five read-group
        // files and their .csi stay behind in both programs). The same D1 rule applies to
        // them: when the reference left that index too and its index of our file is ours,
        // the pair is equal; anything else stays in the maps and is compared as bytes.
        for k in &idx_names {
            if !r.files.contains_key(k) {
                continue;
            }
            let data = k
                .strip_suffix(".csi")
                .or_else(|| k.strip_suffix(".bai"))
                .unwrap_or(k)
                .to_string();
            let d = base.join("ours");
            let mut a: Vec<&str> = vec!["index"];
            if k.ends_with(".csi") {
                a.push("-c");
            }
            a.extend([data.as_str(), "check.idx"]);
            let rr = run_in(&exe, &d, &a, &c.empty, StdinMode::File);
            let built = std::fs::read(d.join("check.idx")).unwrap_or_default();
            let _ = std::fs::remove_file(d.join("check.idx"));
            if rr.0 == 0 && o.files.get(k) == Some(&normalise(&built)) {
                r.files.remove(k);
                o.files.remove(k);
                c.hit("write-index-left-by-a-failed-run-same");
            }
        }
    }
    // Ledger D5 (gate g30, seed 20272008: `sort -m 0x100000 -T taken --write-index` to
    // standard output): `bam_merge_simple` returns at its failed `auto_index` without closing
    // the temporary files it opened (bam_sort.c:1481-1483), then `bam_sort_core_ext` unlinks
    // them at `err:` (3701-3708). glibc removes an open file; the Windows build cannot, so
    // the reference leaves them behind. The port removes them, as on Linux: a temporary name
    // that only the failed reference left is not compared.
    if r.out.0 != 0 && r.out.0 == o.out.0 {
        let gone: Vec<String> = r
            .files
            .keys()
            .filter(|k| is_temp_name(k) && !o.files.contains_key(*k))
            .cloned()
            .collect();
        for k in gone {
            r.files.remove(&k);
            c.hit("d5-windows-could-not-unlink-open-temp-files");
        }
    }
    if keep_pg {
        r.out.1 = pg_normalise(&r.out.1, false);
        o.out.1 = pg_normalise(&o.out.1, true);
        for v in r.files.values_mut() {
            *v = pg_normalise(v, false);
        }
        for v in o.files.values_mut() {
            *v = pg_normalise(v, true);
        }
        c.hit("pg-kept");
    }
    let mut bad = String::new();
    // phase 3b, ledger D4: `split` failing in `init` on a header that says it is
    // sorted by the tag: C's cleanup_state reads `index_file_name[0]` of an array not made
    // yet and crashes after its messages; the port ends with exit status 1 (the messages,
    // stdout and files are still compared)
    if args.first() == Some(&"split") && !(0..=255).contains(&r.out.0) && o.out.0 == 1 {
        c.hit("d4-split-reference-crashed-in-cleanup");
    } else if r.out.0 != o.out.0 {
        let _ = writeln!(bad, "exit ref={} ours={}", r.out.0, o.out.0);
    }
    if r.out.1 != o.out.1 {
        let _ = writeln!(
            bad,
            "stdout differs\n--- ref\n{}\n--- ours\n{}",
            String::from_utf8_lossy(&r.out.1[..r.out.1.len().min(3000)]),
            String::from_utf8_lossy(&o.out.1[..o.out.1.len().min(3000)])
        );
    }
    if let Err(e) = compare_stderr(&r.out.2, &o.out.2, args) {
        bad.push_str(&e);
    }
    if r.files != o.files {
        let _ = write!(
            bad,
            "files differ: ref {:?} ours {:?}",
            r.files.keys(),
            o.files.keys()
        );
        for (k, v) in &r.files {
            if let Some(w) = o.files.get(k)
                && v != w
            {
                let at = v
                    .iter()
                    .zip(w)
                    .position(|(a, b)| a != b)
                    .unwrap_or(v.len().min(w.len()));
                let _ = write!(
                    bad,
                    "\n  {k}: {} vs {} bytes, first difference at {at}:\n  ref {:?}\n  ours {:?}",
                    v.len(),
                    w.len(),
                    String::from_utf8_lossy(&v[at.saturating_sub(60)..(at + 100).min(v.len())]),
                    String::from_utf8_lossy(&w[at.saturating_sub(60)..(at + 100).min(w.len())])
                );
            }
        }
    }
    if !bad.is_empty() {
        c.fail(format!("{name}: {bad}"));
    }
    c.hit(if r.out.0 == 0 {
        "exit-0"
    } else {
        "exit-nonzero"
    });
    let e = String::from_utf8_lossy(&r.out.2).into_owned();
    if let Some(p) = e.find("merging from ") {
        c.hit("merged-temporary-data");
        let n: u64 = e[p + 13..]
            .split(' ')
            .next()
            .and_then(|x| x.parse().ok())
            .unwrap_or(0);
        if n > 0 {
            c.hit("temporary-files");
        }
    }
    for (needle, stage) in [
        ("File exists", "tmp-name-taken"),
        ("truncated", "truncated"),
        ("Usage:", "usage"),
        ("is less than the minimum required", "min-mem"),
        ("no MC tag", "tc-no-mc"),
        ("Ignoring --write-index", "write-index-ignored"),
        (
            "not compatible with very large references",
            "large-pos-refused",
        ),
        ("encountered with no corresponding entry", "unknown-rg-pg"),
        ("caused coordinate sort to be lost", "lost-coord-sort"),
        ("Please apply '-f'", "exists-no-force"),
        ("failed to load index", "no-index"),
        ("fail to open", "missing-input"),
        ("Invalid file list", "bad-list"),
        ("not found in @PG records", "pg-link-missing"),
    ] {
        if e.contains(needle) {
            c.hit(stage);
        }
    }
    r.out
}

/// The identity of a file (device/volume and inode/index), `None` when it cannot be opened.
fn file_identity(p: &Path) -> Option<(u64, u64)> {
    opaqs_hts::hfile::file_identity(p)
}

/// Ledger D17: the two names of our refusal `output file "X" is the same
/// file as the input "Y" (samtools 1.25 overwrites ...`.
fn output_is_an_input_refusal(err: &[u8]) -> Option<(String, String)> {
    const A: &str = "output file \"";
    const B: &str = "\" is the same file as the input \"";
    const C: &str = "\" (samtools 1.25 overwrites the input";
    let e = String::from_utf8_lossy(err);
    let rest = &e[e.find(A)? + A.len()..];
    let q = rest.find(B)?;
    let out = rest[..q].to_string();
    let rest = &rest[q + B.len()..];
    let r = rest.find(C)?;
    Some((out, rest[..r].to_string()))
}

/// Is `name` a line of a `-b LIST` file of the command (read in the run folder `dir`)?
fn listed_in_a_list(args: &[&str], dir: &Path, name: &str) -> bool {
    args.windows(2).any(|w| {
        w[0] == "-b"
            && std::fs::read_to_string(dir.join(w[1]))
                .is_ok_and(|t| t.lines().any(|l| l.trim_end_matches('\r') == name))
    })
}

/// Ledger D17, `split`: does the command line explain our
/// refusal of the output named in `err`? The port refuses an output name when it is the same
/// file as the input, or as a file this run has opened already (bam_split.c opens every
/// output with "w"). From the command and the case folder (`base`, our run in `ours`):
/// - the name is the input (by file identity; standard input never is);
/// - the name is the `-u` file;
/// - the name was made before in this run: the format (`-f`; default `%*_%#.%.`, with `-d`
///   `%*_%!.%.`) has no
///   `%#` (the counter `prep_sam_file` increments on every file), and either no `%!` (every
///   output gets one name), or a header that claims to be sorted by the tag (`@HD SS:
///   unsorted:TAG:`, files then made one after the other, a value that comes back gets its
///   name again), or (Windows) two values that differ only in letter case.
///
/// Anything else is a refusal of a legitimate command: `Err`.
fn split_refusal_explained(
    c: &Check,
    base: &Path,
    inputs: &[String],
    args: &[&str],
    stdin: Option<&str>,
    err: &[u8],
) -> Result<&'static str, String> {
    let e = String::from_utf8_lossy(err);
    let n = {
        const A: &str = "output file \"";
        let rest = &e[e.find(A).ok_or("no name in the refusal")? + A.len()..];
        rest[..rest.find('"').ok_or("no name in the refusal")?].to_string()
    };
    // the words of the command, as getopt("vf:h:u:d:M:p:@:") and the long options take them
    let (mut u, mut f, mut d) = (None::<&str>, None::<&str>, None::<&str>);
    let mut operands: Vec<&str> = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = args[i];
        if a == "--" {
            operands.extend(&args[i + 1..]);
            break;
        }
        if let Some(l) = a.strip_prefix("--") {
            if !(l == "no-PG" || l == "write-index" || l.contains('=')) {
                i += 1;
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let b = a.as_bytes();
            for k in 1..b.len() {
                if b"fhudMp@".contains(&b[k]) {
                    let v = if k + 1 < b.len() {
                        &a[k + 1..]
                    } else {
                        i += 1;
                        args.get(i).copied().unwrap_or("")
                    };
                    match b[k] {
                        b'u' => u = Some(v),
                        b'f' => f = Some(v),
                        b'd' => d = Some(v),
                        _ => {}
                    }
                    break;
                }
            }
        } else {
            operands.push(a);
        }
        i += 1;
    }
    let input = operands.first().copied().ok_or("no input")?;
    let od = base.join("ours");
    let same = |a: &str, b: &str| {
        let x = file_identity(&od.join(a));
        x.is_some() && x == file_identity(&od.join(b))
    };
    if input != "-" && same(&n, input) {
        return Ok("d17-split-refused-output-is-the-input");
    }
    if u.is_some_and(|u| u == n || same(u, &n)) {
        return Ok("d17-split-refused-output-is-the-u-file");
    }
    // made by this run: there now, and either new or no longer what the case folder holds
    // (an output may overwrite a file of the case that is not the command's input)
    let made = od.join(&n).exists()
        && (!inputs.contains(&n)
            || std::fs::read(od.join(&n)).ok() != std::fs::read(base.join(&n)).ok());
    if !made {
        return Err(format!("\"{n}\" was not made by this run"));
    }
    // bam_split.c:119, 152: the default format is `%*_%#.%.`, with `-d TAG` it is `%*_%!.%.`
    // (seeds 20270106 and 20261225: `-d` without `-f` on a header with the sorted claim)
    let default_fmt = if d.is_some() { "%*_%!.%." } else { "%*_%#.%." };
    let fmt = f.unwrap_or(default_fmt).as_bytes();
    let (mut count, mut bang) = (false, false);
    let mut k = 0;
    while k + 1 < fmt.len() {
        if fmt[k] == b'%' {
            match fmt[k + 1] {
                b'#' => count = true,
                b'!' => bang = true,
                _ => {}
            }
            k += 2;
        } else {
            k += 1;
        }
    }
    if count {
        return Err(format!(
            "the format {:?} numbers every output",
            f.unwrap_or(default_fmt)
        ));
    }
    if !bang {
        return Ok("d17-split-refused-format-gives-one-name");
    }
    let stdin_path = match (input, stdin) {
        ("-", Some(s)) => base.join(s),
        _ => c.empty.clone(),
    };
    let h = run_in(
        &c.exe,
        &od,
        &["view", "-H", input],
        &stdin_path,
        StdinMode::File,
    );
    let mut req = format!("unsorted:{}:", d.unwrap_or("RG")).into_bytes();
    req.truncate(31);
    let claim = String::from_utf8_lossy(&h.1).lines().any(|l| {
        l.starts_with("@HD\t")
            && l.split('\t').any(|t| {
                t.strip_prefix("SS:")
                    .is_some_and(|v| v.as_bytes().starts_with(&req))
            })
    });
    if claim {
        return Ok("d17-split-refused-sorted-claim-reopens-a-name");
    }
    let case_twin = cfg!(windows)
        && std::fs::read_dir(&od)
            .into_iter()
            .flatten()
            .flatten()
            .any(|x| {
                let m = x.file_name().to_string_lossy().into_owned();
                m != n && m.eq_ignore_ascii_case(&n)
            });
    if case_twin {
        return Ok("d17-split-refused-names-differ-only-in-case");
    }
    Err(format!(
        "\"{n}\": the format has %! and nothing makes two outputs share a name"
    ))
}

/// Ledger D17: `sort` in a minimiser order (`-M`, or `-I FILE`) with an
/// input filter (`filter=` / `FILTER=`), whose run went through temporary files (the
/// reference's "merging from N files" with N > 0). `-m` must be given as its own word.
fn sort_filter_through_temp_files(args: &[&str], ref_stderr: &[u8]) -> bool {
    if args.first() != Some(&"sort") || !args.contains(&"-m") {
        return false;
    }
    let minhash = args.iter().any(|a| {
        a.starts_with('-') && !a.starts_with("--") && (a.contains('M') || a.contains('I'))
    });
    let filter = args.windows(2).any(|w| {
        w[0] == "--input-fmt-option" && (w[1].starts_with("filter=") || w[1].starts_with("FILTER="))
    });
    let e = String::from_utf8_lossy(ref_stderr);
    let temp = e.find("merging from ").is_some_and(|p| {
        e[p + 13..]
            .split(' ')
            .next()
            .and_then(|x| x.parse::<u64>().ok())
            .is_some_and(|n| n > 0)
    });
    minhash && filter && temp
}

/// Ledger D5: `-M` with a k-mer of 16 or more (the default is 20) makes another mask in
/// the Windows build (`1L << 32..62` with a 32-bit `long`). Only the exit status is
/// compared then.
fn kmer_d5(args: &[&str]) -> bool {
    if args.first() != Some(&"sort") {
        return false;
    }
    let minhash = args.iter().any(|a| {
        a.starts_with('-') && !a.starts_with("--") && (a.contains('M') || a.contains('I'))
    });
    if !minhash {
        return false;
    }
    let k = args
        .iter()
        .position(|a| *a == "-K")
        .and_then(|i| args.get(i + 1))
        .and_then(|v| v.parse::<i64>().ok())
        .unwrap_or(20)
        .clamp(1, 31);
    k >= 16
}

// ---------------------------------------------------------------- inputs

/// A read name with natural-order traps: digit runs, leading zeros, mixed case, suffixes.
fn rand_qname(r: &mut Rng) -> String {
    let p = r.pick(&["r", "R", "read", "q_", "x:", "r0", "a"]);
    let n = r.pick(&["", "1", "01", "001", "9", "10", "0", "00", "2", "12", "007"]);
    let s = r.pick(&["", "", "a", "b", "/1", "/2", ".1", "x9", "10"]);
    format!("{p}{n}{s}")
}

fn rand_seq(r: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| {
            if r.chance(3) {
                'N'
            } else {
                ['A', 'C', 'G', 'T'][r.below(4) as usize]
            }
        })
        .collect()
}

/// A CIGAR of query length `len` with clips now and then; also the MC form of one.
fn rand_cigar(r: &mut Rng, len: usize) -> String {
    if len < 4 {
        return format!("{len}M");
    }
    let mut c = String::new();
    if r.chance(15) {
        c.push_str(&format!("{}H", 1 + r.below(5)));
    }
    let s1 = if r.chance(30) {
        1 + r.below((len / 4) as u64) as usize
    } else {
        0
    };
    let s2 = if r.chance(30) {
        1 + r.below((len / 4) as u64) as usize
    } else {
        0
    };
    if s1 > 0 {
        c.push_str(&format!("{s1}S"));
    }
    let m = len - s1 - s2;
    if m > 6 && r.chance(25) {
        let a = m / 2;
        c.push_str(&format!("{a}M{}D{}M", 1 + r.below(3), m - a));
    } else {
        c.push_str(&format!("{m}M"));
    }
    if s2 > 0 {
        c.push_str(&format!("{s2}S"));
    }
    if r.chance(15) {
        c.push_str(&format!("{}H", 1 + r.below(5)));
    }
    c
}

/// A value of the sort tag `XT` in any type, or none.
fn rand_xt(r: &mut Rng) -> Option<String> {
    Some(match r.below(12) {
        0 => return None,
        1 => format!("XT:A:{}", r.pick(&["a", "B", "z", "0"])),
        2 => format!(
            "XT:i:{}",
            r.pick(&[
                "0",
                "1",
                "-1",
                "127",
                "128",
                "255",
                "256",
                "-129",
                "40000",
                "-40000",
                "70000",
                "3000000000",
                "-2147483648"
            ])
        ),
        3 => format!("XT:i:{}", r.below(5)),
        4 => format!(
            "XT:f:{}",
            r.pick(&[
                "0.5", "1", "-0", "0", "nan", "inf", "-inf", "1e10", "-2.5", "3"
            ])
        ),
        5 => format!(
            "XT:Z:{}",
            r.pick(&["", "a", "ab", "b", "A", "a1", "a01", "10", "9"])
        ),
        6 => format!("XT:H:{}", r.pick(&["", "00", "AB", "ab", "0F"])),
        7 => format!("XT:B:c,{},{}", r.below(3), r.below(3)),
        8 => format!("XT:Z:{}", r.below(3)),
        9 => format!("XT:f:{}", r.below(4)),
        10 => format!("XT:i:{}", r.below(3)),
        _ => "XT:A:x".to_string(),
    })
}

struct SamGen {
    refs: Vec<(String, u64)>,
    rgs: Vec<(String, Option<String>)>,
    pgs: Vec<String>,
}

/// A header: @HD (sometimes with SO/GO/SS), @SQ from `refs`, @RG with libraries, @PG
/// chains, @CO.
fn header_text(r: &mut Rng, g: &SamGen) -> String {
    let mut t = String::new();
    if r.chance(80) {
        t.push_str("@HD\tVN:1.6");
        match r.below(5) {
            0 => t.push_str("\tSO:coordinate"),
            1 => t.push_str("\tSO:queryname\tSS:queryname:natural"),
            2 => t.push_str("\tSO:unsorted\tGO:query"),
            3 => t.push_str("\tSO:unknown\tSS:x\tGO:reference"),
            _ => {}
        }
        t.push('\n');
    }
    for (n, l) in &g.refs {
        t.push_str(&format!("@SQ\tSN:{n}\tLN:{l}\n"));
    }
    for (id, lb) in &g.rgs {
        t.push_str(&format!("@RG\tID:{id}"));
        if let Some(lb) = lb {
            t.push_str(&format!("\tLB:{lb}"));
        }
        if r.chance(30) {
            t.push_str(&format!(
                "\tPG:{}",
                g.pgs.first().map_or("nopg", String::as_str)
            ));
        }
        t.push_str("\tSM:s\n");
    }
    for (k, p) in g.pgs.iter().enumerate() {
        t.push_str(&format!("@PG\tID:{p}\tPN:{p}"));
        if k > 0 && r.chance(60) {
            t.push_str(&format!("\tPP:{}", g.pgs[k - 1]));
        }
        t.push('\n');
    }
    if r.chance(30) {
        t.push_str("@CO\tsome comment\n");
    }
    t
}

fn rand_gen(r: &mut Rng, large: bool) -> SamGen {
    let pool = ["chr1", "chr2", "chr10", "c01", "c1x", "ref", "r2", "MT"];
    let mut refs: Vec<(String, u64)> = Vec::new();
    for _ in 0..r.below(5) {
        let n = r.pick(&pool).to_string();
        if refs.iter().any(|x| x.0 == n) {
            continue;
        }
        let l = if large && r.chance(50) {
            3_000_000_000
        } else {
            200 + r.below(5000)
        };
        refs.push((n, l));
    }
    let mut rgs = Vec::new();
    for id in ["g1", "g2", "grp"] {
        if r.chance(45) {
            rgs.push((
                id.to_string(),
                r.chance(70)
                    .then(|| r.pick(&["L1", "L2", "L1"]).to_string()),
            ));
        }
    }
    let mut pgs = Vec::new();
    for id in ["bwa", "p1", "pq"] {
        if r.chance(35) {
            pgs.push(id.to_string());
        }
    }
    SamGen { refs, rgs, pgs }
}

/// Records over `g`: ties of position, name and flags, both strands, unmapped placed and
/// unplaced reads, pairs with `MC`, tags of every kind for the orders.
/// `clean`: every pair with a mapped mate has its `MC`, no `MI` of the wrong type (the
/// template-coordinate order then succeeds).
fn rand_records_ext(r: &mut Rng, g: &SamGen, n: usize, broken: bool, clean: bool) -> String {
    let mut t = String::new();
    let mut positions: Vec<u64> = (0..3).map(|_| 1 + r.below(150)).collect();
    positions.push(1);
    for k in 0..n {
        if broken && k == n / 2 {
            t.push_str("broken\tline\n");
        }
        let q = rand_qname(r);
        let len = 5 + r.below(40) as usize;
        let mut flag: u32 = 0;
        let paired = r.chance(50);
        if paired {
            flag |= 1;
            flag |= if r.chance(50) { 0x40 } else { 0x80 };
            if r.chance(20) {
                flag |= 8;
            }
            if r.chance(40) {
                flag |= 0x20;
            }
        }
        if r.chance(40) {
            flag |= 0x10;
        }
        if r.chance(8) {
            flag |= 0x100;
        }
        if r.chance(8) {
            flag |= 0x800;
        }
        let unmapped = g.refs.is_empty() || r.chance(20);
        let (rname, pos, cigar, mapq) = if unmapped {
            flag |= 4;
            if !g.refs.is_empty() && r.chance(40) {
                let (n, l) = &g.refs[r.below(g.refs.len() as u64) as usize];
                (
                    n.clone(),
                    (1 + r.below(*l.min(&300))).to_string(),
                    "*".to_string(),
                    0,
                )
            } else {
                ("*".to_string(), "0".to_string(), "*".to_string(), 0)
            }
        } else {
            let (n, l) = &g.refs[r.below(g.refs.len() as u64) as usize];
            let p = if r.chance(50) {
                positions[r.below(positions.len() as u64) as usize].min(*l)
            } else {
                1 + r.below((*l).min(400))
            };
            (n.clone(), p.to_string(), rand_cigar(r, len), r.below(61))
        };
        let (rnext, pnext) = if paired && flag & 8 == 0 && !g.refs.is_empty() {
            let (n, l) = &g.refs[r.below(g.refs.len() as u64) as usize];
            let nn = if *n == rname {
                "=".to_string()
            } else {
                n.clone()
            };
            (nn, (1 + r.below((*l).min(400))).to_string())
        } else {
            ("*".to_string(), "0".to_string())
        };
        let seq = if r.chance(3) {
            "*".to_string()
        } else {
            rand_seq(r, len)
        };
        let qual = if seq == "*" || r.chance(30) {
            "*".to_string()
        } else {
            (0..len)
                .map(|_| (b'!' + r.below(40) as u8) as char)
                .collect()
        };
        let tlen = if paired { r.below(600) as i64 - 300 } else { 0 };
        let _ = write!(
            t,
            "{q}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq}\t{qual}"
        );
        if paired && flag & 8 == 0 && (clean || r.chance(99)) {
            let mclen = 5 + r.below(30) as usize;
            let mc = if !clean && r.chance(5) {
                "*".to_string()
            } else {
                rand_cigar(r, mclen)
            };
            let _ = write!(t, "\tMC:Z:{mc}");
        }
        if r.chance(70) && !g.rgs.is_empty() {
            let _ = write!(
                t,
                "\tRG:Z:{}",
                g.rgs[r.below(g.rgs.len() as u64) as usize].0
            );
        } else if r.chance(10) {
            t.push_str("\tRG:Z:unknown");
        }
        if r.chance(20) && !g.pgs.is_empty() {
            let _ = write!(t, "\tPG:Z:{}", g.pgs[r.below(g.pgs.len() as u64) as usize]);
        }
        if r.chance(30) {
            let _ = write!(t, "\tMI:Z:{}{}", r.below(3), r.pick(&["", "/A", "/B", "x"]));
        }
        if r.chance(20) {
            let _ = write!(t, "\tCB:Z:{}", r.pick(&["AAC", "AAG", "A"]));
        }
        if r.chance(15) {
            let _ = write!(t, "\tRX:Z:{}", r.pick(&["ACGT", "TTTT"]));
        }
        if let Some(x) = rand_xt(r) {
            t.push('\t');
            t.push_str(&x);
        }
        if !clean && r.chance(2) {
            t.push_str("\tMI:i:5");
        }
        t.push('\n');
    }
    t
}

fn rand_records(r: &mut Rng, g: &SamGen, n: usize, broken: bool) -> String {
    rand_records_ext(r, g, n, broken, false)
}

/// Convert with the reference (`view`); true when it worked.
fn ref_convert(c: &Check, dir: &Path, args: &[&str]) -> bool {
    run_in(&c.exe, dir, args, &c.empty, StdinMode::File).0 == 0
}

// ---------------------------------------------------------------- sort

/// Random `sort` arguments: (args, -T folders to make, keep @PG).
/// Fix B: `-O` / `--output-fmt` values of FASTQ and FASTA output, with `fastq_*` options.
const FASTX_FORMATS: &[&str] = &[
    "fastq",
    "fasta",
    "FASTQ",
    "fq",
    "fa",
    "fastq.gz",
    "fa.gz",
    "fastq,fastq_rnum",
    "fastq,fastq_casava,fastq_aux=RG",
    "fasta,fastq_aux",
    "fastq,fastq_umi=RG,fastq_barcode=RG,fastq_casava",
    "fastq,level=1",
];

/// Fix B: output names `sam_open_mode` reads as FASTQ / FASTA.
const FASTX_NAMES: &[&str] = &["out.fq", "out.fq.gz", "out.fa", "out.fasta.gz", "out.fastq"];

/// Fix B: whether a command line asks for FASTQ / FASTA output (by format or by name).
fn names_fastx(args: &[&str]) -> bool {
    let kind = |v: &str| {
        let l = v.to_ascii_lowercase();
        l.starts_with("fq") || l.starts_with("fa")
    };
    args.windows(2).any(|w| {
        ((w[0] == "-O" || w[0] == "--output-fmt") && kind(w[1]))
            || ((w[0] == "-o" || w[0] == "-u") && FASTX_NAMES.contains(&w[1]))
    })
}

fn rand_sort_args(
    r: &mut Rng,
    input: Option<&str>,
    big: bool,
) -> (Vec<String>, Vec<&'static str>, bool) {
    let mut a: Vec<String> = vec!["sort".into()];
    let mut dirs = Vec::new();
    let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
    match r.below(10) {
        0 | 1 => {}
        2 => push(&mut a, &["-n"]),
        3 => push(&mut a, &["-N"]),
        4 => {
            push(&mut a, &["-t", "XT"]);
            if r.chance(40) {
                push(&mut a, &[r.pick(&["-n", "-N"])]);
            }
        }
        5 => push(&mut a, &["-t", r.pick(&["RG", "MI", "XT", "A", "NM"])]),
        6 | 7 => {
            push(&mut a, &[r.pick(&["-M", "-MR", "-MH", "-MRH"])]);
            // k-mers of 16 and more (and the default, 20) can be compared in full only in
            // the test-only model build, which therefore asks for them most of the time
            let model = cfg!(feature = "model-win32-long");
            let k = if r.chance(if model { 25 } else { 85 }) {
                1 + r.below(15)
            } else {
                16 + r.below(16)
            };
            if !(model && r.chance(30)) {
                a.push("-K".into());
                a.push(k.to_string());
            }
            if r.chance(30) {
                push(&mut a, &["-I", "idx.sam"]);
                if r.chance(50) {
                    a.push("-w".into());
                    a.push(r.pick(&["5", "10", "30", "0", "1000"]).into());
                }
            }
        }
        _ => push(&mut a, &["--template-coordinate"]),
    }
    let m = if big {
        r.pick(&["1M", "1048576", "1100K", "0x100000", "1M"])
    } else {
        if r.chance(10) {
            r.pick(&["100K", "500000", "1048575"])
        } else {
            r.pick(&[
                "10M", "1M", "768M", "1G", "2000k", "1m", "3000000", "0x200000",
            ])
        }
    };
    if r.chance(85) {
        push(&mut a, &["-m", m]);
    }
    let out = r.below(10);
    if r.chance(5) {
        // the output cannot be created (after the temporary files, with -T elsewhere)
        push(&mut a, &["-o", "nodir/out.bam", "-T", "tpref"]);
    }
    let compressed;
    match out {
        0 => {
            push(&mut a, &["-o", "out.bam"]);
            compressed = true;
        }
        1 => {
            push(&mut a, &["-o", "out.sam"]);
            compressed = false;
        }
        2 => {
            push(&mut a, &["-o", "out.sam.gz"]);
            compressed = true;
        }
        3 => {
            push(&mut a, &["-o", "out.bam##idx##out.bai", "--write-index"]);
            compressed = true;
        }
        4 | 5 => {
            push(&mut a, &["-O", "sam"]);
            compressed = false;
        }
        6 => {
            push(&mut a, &["-O", "bam"]);
            compressed = true;
        }
        7 => {
            push(&mut a, &["-o", "out.bam", "--write-index"]);
            compressed = true;
        }
        // fix B: FASTQ / FASTA output, by format and by name
        8 => {
            match r.below(3) {
                0 => push(&mut a, &["-O", r.pick(FASTX_FORMATS)]),
                1 => push(&mut a, &["-o", r.pick(FASTX_NAMES)]),
                _ => push(&mut a, &["-o", "out.bam", "-O", r.pick(FASTX_FORMATS)]),
            }
            compressed = true;
        }
        _ => compressed = true,
    }
    match r.below(10) {
        0 => push(&mut a, &["-l", r.pick(&["0", "1", "6", "9", "12", "-1"])]),
        1 => push(&mut a, &["-u"]),
        _ => {}
    }
    match r.below(8) {
        0 => push(&mut a, &["-T", "tpref"]),
        1 => {
            push(&mut a, &["-T", "tdir"]);
            dirs.push("tdir");
        }
        2 => {
            push(&mut a, &["-T", "tdir/pfx"]);
            dirs.push("tdir");
        }
        3 => push(&mut a, &["-T", "taken"]),
        _ => {}
    }
    let keep_pg = !compressed && r.chance(50);
    if !keep_pg {
        push(&mut a, &["--no-PG"]);
    }
    if r.chance(15) {
        push(&mut a, &["-@", "2"]);
    }
    if r.chance(8) {
        push(&mut a, &["--verbosity", r.pick(&["1", "4"])]);
    }
    // the odd ones
    match r.below(40) {
        0 => push(&mut a, &["-Z"]),
        1 => push(&mut a, &["-l", "x"]),
        2 => push(&mut a, &["-K", "x"]),
        3 => push(&mut a, &["-w", "1.5"]),
        4 => push(&mut a, &["--write-index"]),
        5 => push(&mut a, &["--thre", "2"]),
        6 => push(&mut a, &["extra1", "extra2"]),
        _ => {}
    }
    if let Some(i) = input {
        a.push(i.to_string());
    }
    (a, dirs, keep_pg)
}

/// `sort` against the reference: random SAM, BAM and BGZF SAM inputs (from a file and
/// from stdin), every order and option group, temporary files with `-m 1M` on bigger
/// inputs, `-T` as prefix and as folder, a temporary name that is taken.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn sort_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("s{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let big = rng.chance(12);
        let large = rng.chance(5);
        let g = rand_gen(&mut rng, large);
        let nrec = if big {
            8000 + rng.below(12000) as usize
        } else {
            rng.below(60) as usize
        };
        // a broken line: with a big input it comes after temporary files were written
        let broken = rng.chance(if big { 25 } else { 6 });
        let text = format!(
            "{}{}",
            header_text(&mut rng, &g),
            rand_records(&mut rng, &g, nrec, broken)
        );
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        // the -I index: another SAM of sequences
        let ig = SamGen {
            refs: Vec::new(),
            rgs: Vec::new(),
            pgs: Vec::new(),
        };
        let nidx = 1 + rng.below(20) as usize;
        std::fs::write(
            dir.join("idx.sam"),
            rand_records(&mut rng, &ig, nidx, false),
        )
        .expect("idx");
        inputs.push("idx.sam".into());
        // a temporary name that is taken (EEXIST, then the -TTT names)
        std::fs::write(dir.join("taken.0000.bam"), b"not mine").expect("taken");
        inputs.push("taken.0000.bam".into());
        if ref_convert(
            &c,
            &dir,
            &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
        ) {
            inputs.push("in.bam".into());
            c.hit("bam-input");
        }
        if ref_convert(
            &c,
            &dir,
            &[
                "view",
                "-h",
                "--no-PG",
                "-O",
                "sam.gz",
                "-o",
                "in.sam.gz",
                "in.sam",
            ],
        ) {
            inputs.push("in.sam.gz".into());
        }
        let which = if inputs.contains(&"in.bam".to_string()) && rng.chance(50) {
            "in.bam"
        } else if inputs.contains(&"in.sam.gz".to_string()) && rng.chance(30) {
            "in.sam.gz"
        } else {
            "in.sam"
        };
        let from_stdin = rng.chance(25);
        let (args, dirs, keep_pg) = rand_sort_args(&mut rng, (!from_stdin).then_some(which), big);
        let a: Vec<&str> = args.iter().map(String::as_str).collect();
        if from_stdin {
            c.hit("stdin-input");
        }
        if big {
            c.hit("big-input");
        }
        if large {
            c.hit("large-reference");
        }
        if a.contains(&"-T") && a.contains(&"taken") {
            c.hit("taken-prefix");
        }
        if a.iter().any(|x| x.starts_with("-M")) {
            c.hit("minimiser");
        }
        if a.contains(&"-I") {
            c.hit("minimiser-index");
        }
        if a.contains(&"--template-coordinate") {
            c.hit("template-coordinate");
        }
        if a.contains(&"-t") {
            c.hit("tag");
        }
        if names_fastx(&a) {
            c.hit("fastx-output");
        }
        let input_rec = which;
        sm_case(
            &mut c,
            &dir,
            &format!("sort case {case} ({input_rec})"),
            &inputs,
            &dirs,
            &a,
            from_stdin.then_some(which),
            keep_pg,
        );
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let stages = c.stages.clone();
    let it = n;
    assert!(
        c.fails.is_empty(),
        "{} failures:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
    assert_stages(
        "sort_matches_the_reference",
        seed,
        &stages,
        &[
            ("command", it),
            ("exit-0", by_chance(it / 2)),
            ("exit-nonzero", by_chance(it / 10)),
            ("big-input", by_chance(it * 12 / 100)),
            ("temporary-files", by_chance(it / 20)),
            ("stdin-input", by_chance(it / 4)),
            ("minimiser", by_chance(it / 5)),
            ("minimiser-index", by_chance(it / 20)),
            ("template-coordinate", by_chance(it / 10)),
            ("tag", by_chance(it / 5)),
            // `tc-no-mc` (a pair without MC under --template-coordinate) comes two or three
            // times in 200 cases and has no minimum here: the edge test holds a fixed case
            ("truncated", by_chance(it / 30)),
            ("write-index-csi-same", by_chance(it / 40)),
            ("pg-kept", by_chance(it / 6)),
            ("taken-prefix", by_chance(it / 12)),
            if cfg!(feature = "model-win32-long") {
                ("d5-kmer-mask-compared-in-the-model", by_chance(it / 10))
            } else {
                ("d5-kmer-mask", by_chance(it * 3 / 100))
            },
            ("large-reference", by_chance(it / 20)),
            ("fastx-output", by_chance(it / 12)),
        ],
    );
}

/// The temporary-file consolidation of `sort`: an input of more than 32 blocks of `-m
/// 1M`, so that 32 temporary files are merged into one before the end (`MAX_TMP_FILES /
/// 2`); the reference's "merging from N files" then names fewer files than there were
/// blocks. One case per order family, compared in full.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn sort_consolidates_temporary_files_like_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    let dir = tmp.path().join("big");
    std::fs::create_dir_all(&dir).expect("dir");
    let g = SamGen {
        refs: vec![
            ("chr1".into(), 100_000),
            ("chr2".into(), 50_000),
            ("c10".into(), 900),
        ],
        rgs: vec![
            ("g1".into(), Some("L1".into())),
            ("g2".into(), Some("L2".into())),
        ],
        pgs: Vec::new(),
    };
    // about 150 bytes of record memory each: 40 blocks need about 290,000 records
    let nrec = 300_000;
    let text = format!(
        "{}{}",
        header_text(&mut rng, &g),
        rand_records_ext(&mut rng, &g, nrec, false, true)
    );
    std::fs::write(dir.join("in.sam"), &text).expect("sam");
    assert!(ref_convert(
        &c,
        &dir,
        &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]
    ));
    let inputs: Vec<String> = vec!["in.bam".into()];
    // the number of blocks C's accounting makes, from the records as BAM holds them
    let blocks = {
        use opaqs_hts::htsfile::HtsFile;
        use opaqs_hts::log::Log;
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let mut fp = HtsFile::open(&dir.join("in.bam").to_string_lossy(), None, None, &mut log)
            .expect("open");
        let mut h = fp.hdr_read(&mut log).expect("hdr");
        let mut b = opaqs_hts::record::Bam1::default();
        let (mut off, mut n) = (0u64, 0u64);
        while fp.read1(&mut h, &mut b, &mut log) >= 0 {
            let need = off + 80 + b.data.len() as u64;
            if need < 1 << 20 {
                off = (need + 7) & !7;
            } else {
                n += 1;
                off = 0;
            }
        }
        n
    };
    println!("{blocks} temporary blocks of 1M");
    assert!(blocks >= 33, "the input makes only {blocks} blocks");
    for (k, order) in [
        vec![],
        vec!["-n"],
        vec!["-t", "XT"],
        vec!["--template-coordinate"],
    ]
    .into_iter()
    .enumerate()
    {
        let mut a: Vec<&str> = vec!["sort"];
        a.extend(order);
        a.extend(["-m", "1M", "--no-PG", "-o", "out.bam", "in.bam"]);
        if k == 0 {
            a.extend(["-T", "tdir/x"]);
        }
        let r = sm_case(
            &mut c,
            &dir,
            "consolidation",
            &inputs,
            &["tdir"],
            &a,
            None,
            false,
        );
        let e = String::from_utf8_lossy(&r.2).into_owned();
        let p = e.find("merging from ").expect("a merge line");
        let nf: u64 = e[p + 13..]
            .split(' ')
            .next()
            .and_then(|x| x.parse().ok())
            .expect("count");
        println!(
            "{a:?}: {}",
            e.lines().find(|l| l.contains("merging from")).unwrap_or("")
        );
        assert!(
            r.0 != 0 || nf < blocks / 2,
            "no consolidation: {nf} files for {blocks} blocks"
        );
        c.hit("consolidated");
    }
    assert!(
        c.fails.is_empty(),
        "{} failures:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
    let stages = c.stages.clone();
    assert_stages(
        "sort_consolidates_temporary_files_like_the_reference",
        seed,
        &stages,
        &[("consolidated", 4), ("temporary-files", 3), ("command", 4)],
    );
}

// ---------------------------------------------------------------- merge

/// One input of a merge: a header that shares, drops, reorders or contradicts the
/// references of the first, with colliding read groups and programs.
fn merge_input_gen(r: &mut Rng, base: &SamGen) -> SamGen {
    let mut refs = base.refs.clone();
    match r.below(6) {
        0 => {
            if !refs.is_empty() {
                refs.remove(r.below(refs.len() as u64) as usize);
            }
        }
        1 => refs.reverse(),
        2 => {
            if let Some(x) = refs.first_mut() {
                x.1 += 7;
            }
        }
        3 => refs.push(("extra".into(), 777)),
        _ => {}
    }
    let mut g = rand_gen(r, false);
    g.refs = refs;
    g
}

/// The order option of a merge (and of the sort that makes its inputs).
fn rand_order(r: &mut Rng) -> Vec<&'static str> {
    match r.below(8) {
        0 => vec!["-n"],
        1 => vec!["-N"],
        2 => vec!["-t", "XT"],
        3 => vec!["-n", "-t", "RG"],
        4 => vec!["--template-coordinate"],
        _ => vec![],
    }
}

/// `merge` against the reference: 1-5 inputs sorted by the reference (or not), headers
/// equal, subset, reordered and conflicting, colliding `@RG`/`@PG` with and without `-c`
/// and `-p`, `-r`, `-h`, `-R` and `-L` through indexes, `-X`, `-b`, every order, an
/// existing output with and without `-f`, damaged, truncated and missing inputs, stdin.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn merge_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("m{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let base = rand_gen(&mut rng, false);
        let nin = 1 + rng.below(5) as usize;
        let order = rand_order(&mut rng);
        let presorted = rng.chance(85);
        let mut inputs: Vec<String> = Vec::new();
        let mut names: Vec<String> = Vec::new();
        let coordinate = order.is_empty();
        for k in 0..nin {
            let g = if k == 0 {
                SamGen {
                    refs: base.refs.clone(),
                    rgs: base.rgs.clone(),
                    pgs: base.pgs.clone(),
                }
            } else {
                merge_input_gen(&mut rng, &base)
            };
            let nrec = rng.below(30) as usize;
            let text = format!(
                "{}{}",
                header_text(&mut rng, &g),
                rand_records(&mut rng, &g, nrec, false)
            );
            let sam = format!("raw{k}.sam");
            std::fs::write(dir.join(&sam), &text).expect("sam");
            let bam = format!("in{k}.bam");
            let mut sa: Vec<&str> = vec!["sort"];
            sa.extend(order.iter().copied());
            sa.extend(["--no-PG", "-o", bam.as_str(), sam.as_str()]);
            let sorted = presorted && ref_convert(&c, &dir, &sa);
            if !sorted && !ref_convert(&c, &dir, &["view", "-b", "--no-PG", "-o", &bam, &sam]) {
                // the reference refuses this file: give it as SAM
                names.push(sam.clone());
                inputs.push(sam);
                continue;
            }
            inputs.push(sam);
            if coordinate && sorted {
                let ia: &[&str] = if rng.chance(30) {
                    &["index", "-c", &bam]
                } else {
                    &["index", &bam]
                };
                if ref_convert(&c, &dir, ia) {
                    for ext in [".bai", ".csi"] {
                        let f = format!("{bam}{ext}");
                        if dir.join(&f).is_file() {
                            std::fs::copy(dir.join(&f), dir.join(format!("idx{k}{ext}")))
                                .expect("copy");
                            inputs.push(f);
                            inputs.push(format!("idx{k}{ext}"));
                        }
                    }
                    c.hit("indexed-input");
                }
            }
            names.push(bam.clone());
            inputs.push(bam);
        }
        // damaged and truncated inputs, a missing one
        match rng.below(14) {
            0 => {
                let f = &names[0];
                if f.ends_with(".bam") {
                    let b = std::fs::read(dir.join(f)).expect("read");
                    let cut = (b.len() * (20 + rng.below(70) as usize) / 100).max(1);
                    std::fs::write(dir.join(f), &b[..cut]).expect("cut");
                    c.hit("cut-input");
                }
            }
            1 => {
                let f = &names[names.len() - 1];
                if f.ends_with(".bam") {
                    let mut b = std::fs::read(dir.join(f)).expect("read");
                    if b.len() > 60 {
                        let at = 30 + rng.below(b.len() as u64 - 40) as usize;
                        b[at] ^= 0x5a;
                        std::fs::write(dir.join(f), &b).expect("damage");
                        c.hit("damaged-input");
                    }
                }
            }
            2 => {
                names.push("missing.bam".into());
                c.hit("missing-named");
            }
            _ => {}
        }
        // a header file, a BED, a list of inputs, an existing output
        let hg = merge_input_gen(&mut rng, &base);
        std::fs::write(dir.join("hdr.sam"), header_text(&mut rng, &hg)).expect("hdr");
        inputs.push("hdr.sam".into());
        let mut bed = String::new();
        for (nm, l) in base.refs.iter().take(2) {
            let b = rng.below(*l / 2);
            let _ = writeln!(bed, "{nm}\t{b}\t{}", b + 1 + rng.below(200));
        }
        if rng.chance(10) {
            bed.push_str("nosuch\t1\t5\n");
        }
        std::fs::write(dir.join("reg.bed"), bed).expect("bed");
        inputs.push("reg.bed".into());
        std::fs::write(dir.join("out.bam"), b"old output").expect("old");
        let existing = rng.chance(10);
        if existing {
            inputs.push("out.bam".into());
        }
        // the arguments
        let mut a: Vec<String> = vec!["merge".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        if rng.chance(85) {
            push(&mut a, &order);
        } else {
            push(&mut a, &rand_order(&mut rng));
        }
        for f in ["-c", "-p", "-r"] {
            if rng.chance(25) {
                a.push(f.into());
            }
        }
        // always a seed: IDs may be rewritten with lrand48()
        let s = rng.pick(&["1", "42", "0", "-1", "2147483647", "123456789"]);
        push(&mut a, &["-s", s]);
        if rng.chance(15) {
            push(&mut a, &["-h", "hdr.sam"]);
        }
        let mut compressed = true;
        let out_named = match rng.below(6) {
            0 => {
                push(&mut a, &["-o", "out.bam"]);
                true
            }
            1 => {
                push(&mut a, &["-O", "sam", "-o", "-"]);
                compressed = false;
                false
            }
            2 => {
                push(&mut a, &["-O", "sam"]);
                a.push("-".into());
                compressed = false;
                false
            }
            3 => {
                push(&mut a, &["-o", "out.sam"]);
                compressed = false;
                true
            }
            _ => {
                a.push("out.bam".into());
                true
            }
        };
        if out_named && rng.chance(30) {
            a.push("-f".into());
        }
        match rng.below(8) {
            0 => push(&mut a, &["-l", rng.pick(&["0", "1", "5", "11"])]),
            1 => a.push("-u".into()),
            2 => a.push("-1".into()),
            _ => {}
        }
        if out_named && rng.chance(15) {
            a.push("--write-index".into());
        }
        let regions = coordinate && rng.chance(30);
        if regions {
            if rng.chance(50) {
                push(&mut a, &["-L", "reg.bed"]);
            } else {
                let reg = base.refs.first().map_or_else(
                    || "nosuch".to_string(),
                    |(nm, l)| {
                        format!(
                            "{nm}:{}-{}",
                            1 + rng.below(*l / 2),
                            *l / 2 + rng.below(*l / 2)
                        )
                    },
                );
                a.push("-R".into());
                a.push(reg);
            }
            c.hit("regions");
        }
        let keep_pg = !compressed && rng.chance(50);
        if !keep_pg {
            a.push("--no-PG".into());
        }
        if rng.chance(10) {
            push(&mut a, &["-@", "2"]);
        }
        // the inputs: on the command line, from a list, with index names, one from stdin
        let mut stdin = None;
        let use_x = regions && rng.chance(30);
        if !use_x && names.len() > 1 && rng.chance(20) {
            let list: String = names[1..].iter().map(|n| format!("{n}\n")).collect();
            std::fs::write(dir.join("list.txt"), list).expect("list");
            inputs.push("list.txt".into());
            push(&mut a, &["-b", "list.txt"]);
            a.push(names[0].clone());
            c.hit("list");
        } else if use_x {
            a.push("-X".into());
            let mut idx = Vec::new();
            for nm in &names {
                a.push(nm.clone());
                let k = nm.trim_start_matches("in").trim_end_matches(".bam");
                idx.push(if dir.join(format!("idx{k}.bai")).is_file() {
                    format!("idx{k}.bai")
                } else {
                    format!("idx{k}.csi")
                });
            }
            a.extend(idx);
            c.hit("custom-index");
        } else {
            for (k, nm) in names.iter().enumerate() {
                if k == 0 && rng.chance(10) && nm.ends_with(".bam") {
                    a.push("-".into());
                    stdin = Some(nm.clone());
                    c.hit("stdin-input");
                } else {
                    a.push(nm.clone());
                }
            }
        }
        match rng.below(40) {
            0 => push(&mut a, &["-Q"]),
            1 => push(&mut a, &["-l", "x"]),
            2 => push(&mut a, &["-s", "x1"]),
            3 => push(&mut a, &["-R", "x", "-L", "reg.bed"]),
            4 => {
                a.truncate(1);
                a.push("-o".into());
            }
            _ => {}
        }
        if existing {
            c.hit("existing-output");
        }
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        sm_case(
            &mut c,
            &dir,
            &format!("merge case {case}"),
            &inputs,
            &[],
            &args,
            stdin.as_deref(),
            keep_pg,
        );
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let stages = c.stages.clone();
    let it = n;
    assert!(
        c.fails.is_empty(),
        "{} failures:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
    assert_stages(
        "merge_matches_the_reference",
        seed,
        &stages,
        &[
            ("command", it),
            ("exit-0", by_chance(it / 2)),
            ("exit-nonzero", by_chance(it / 10)),
            ("regions", by_chance(it * 12 / 100)),
            ("indexed-input", by_chance(it / 4)),
            ("list", by_chance(it / 20)),
            ("custom-index", by_chance(it / 50)),
            ("existing-output", by_chance(it / 10)),
            // 2 of 200 on seed 20261230, with no mismatch: the expectation was set too high
            ("exists-no-force", by_chance(it / 50)),
            ("cut-input", by_chance(it / 20)),
            ("damaged-input", by_chance(it / 20)),
            ("missing-input", by_chance(it / 20)),
            ("unknown-rg-pg", by_chance(it / 10)),
            ("lost-coord-sort", by_chance(it / 20)),
            ("pg-kept", by_chance(it / 8)),
            ("stdin-input", by_chance(it / 30)),
        ],
    );
}

/// Directed edge cases of both commands, each compared in full: memory settings, odd tags
/// and k-mers, `-I` failures, `--write-index` where it cannot work, lists and their C
/// `realloc` corner, header files, regions, BED files and indexes that fail, refused
/// formats. (Not here, and why: `-s` beyond 32 bits and `-K 16`.. are ledger D5; a `-m`
/// that `malloc` may or may not give depends on the machine; `-b LIST -X` with regions is
/// the proposed D4 refusal.)
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn sort_and_merge_edge_cases_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut rng = Rng(20_261_120);
    let mut c = Check::new(&exe, tmp.path());
    let dir = tmp.path().join("edge");
    std::fs::create_dir_all(&dir).expect("dir");
    let g = SamGen {
        refs: vec![("chr1".into(), 1000), ("chr2".into(), 800)],
        rgs: vec![("g1".into(), Some("L1".into()))],
        pgs: vec!["bwa".into()],
    };
    let text = format!(
        "{}{}",
        header_text(&mut rng, &g),
        rand_records_ext(&mut rng, &g, 60, false, true)
    );
    std::fs::write(dir.join("in.sam"), &text).expect("sam");
    let ig = SamGen {
        refs: Vec::new(),
        rgs: Vec::new(),
        pgs: Vec::new(),
    };
    std::fs::write(dir.join("idx.sam"), rand_records(&mut rng, &ig, 10, false)).expect("idx");
    std::fs::write(dir.join("in.fa"), ">c\nACGTACGTAC\n").expect("fa");
    std::fs::write(dir.join("empty.txt"), b"").expect("empty");
    std::fs::write(dir.join("empty.bed"), b"").expect("bed");
    std::fs::write(dir.join("chr1.bed"), b"chr1\t10\t500\n").expect("bed");
    assert!(ref_convert(
        &c,
        &dir,
        &["sort", "--no-PG", "-o", "in0.bam", "in.sam"]
    ));
    assert!(ref_convert(
        &c,
        &dir,
        &["sort", "--no-PG", "-o", "in1.bam", "in.sam"]
    ));
    assert!(ref_convert(&c, &dir, &["index", "in0.bam"]));
    std::fs::write(dir.join("l.txt"), b"in0.bam\nin1.bam\n").expect("list");
    // inputs that need temporary files with -m 1M: one plain, one with a reference longer
    // than INT32_MAX (temporary files as BGZF SAM)
    let big = format!(
        "{}{}",
        header_text(&mut rng, &g),
        rand_records_ext(&mut rng, &g, 12_000, false, true)
    );
    std::fs::write(dir.join("big.sam"), &big).expect("big");
    let lg = SamGen {
        refs: vec![("chr1".into(), 3_000_000_000), ("chr2".into(), 800)],
        rgs: Vec::new(),
        pgs: Vec::new(),
    };
    let large = format!(
        "{}{}",
        header_text(&mut rng, &lg),
        rand_records_ext(&mut rng, &lg, 12_000, false, true)
    );
    std::fs::write(dir.join("large.sam"), &large).expect("large");
    // unplaced reads only (no @SQ): with `-M` their minimiser hash is cached in pos, which
    // the filter of C's final merge then reads (ledger D17)
    std::fs::write(
        dir.join("unm.sam"),
        rand_records(&mut rng, &ig, 30_000, false),
    )
    .expect("unm");
    // a pair whose mate is mapped and has no MC tag: the template-coordinate order refuses
    // it ("no MC tag"). Here and not left to chance: the random test reaches it two or
    // three times in 200 cases, and not at all on seed 20270114.
    std::fs::write(
        dir.join("nomc.sam"),
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n\
         p1\t99\tchr1\t10\t60\t4M\t=\t50\t44\tACGT\tIIII\n\
         p1\t147\tchr1\t50\t60\t4M\t=\t10\t-44\tACGT\tIIII\n",
    )
    .expect("nomc");
    // taken temporary names: two EEXIST retries (each loses a record in C; ours keeps them
    // all and is compared with the reference's run without the taken names, ledger D17)
    std::fs::write(dir.join("taken.0000.bam"), b"x").expect("taken");
    std::fs::write(dir.join("taken.0000-001.bam"), b"x").expect("taken");
    let inputs: Vec<String> = [
        "taken.0000.bam",
        "taken.0000-001.bam",
        "in.sam",
        "idx.sam",
        "in.fa",
        "empty.txt",
        "empty.bed",
        "chr1.bed",
        "in0.bam",
        "in1.bam",
        "in0.bam.bai",
        "l.txt",
        "big.sam",
        "large.sam",
        "unm.sam",
        "nomc.sam",
    ]
    .map(String::from)
    .to_vec();
    let cases: Vec<Vec<&str>> = vec![
        vec![
            "sort", "-m", "1M", "-T", "taken", "--no-PG", "-O", "sam", "big.sam",
        ],
        // temporary files: C applies the input filter again when its final merge reads them,
        // with `-M` to the minimiser's hash kept in `pos` (ledger D17: the reference loses
        // records, ours reads its temporary files back without the filter and is compared
        // with the reference's run without `-m`); -T given twice is one prefix
        vec![
            "sort",
            "-m",
            "1M",
            "--input-fmt-option",
            "filter=pos>50",
            "--no-PG",
            "-O",
            "sam",
            "big.sam",
        ],
        vec![
            "sort",
            "-M",
            "-K",
            "7",
            "-m",
            "1M",
            "--input-fmt-option",
            "filter=pos>50",
            "--no-PG",
            "-O",
            "sam",
            "big.sam",
        ],
        vec![
            "sort",
            "-M",
            "-K",
            "10",
            "-m",
            "1M",
            "--input-fmt-option",
            "filter=pos<1",
            "--no-PG",
            "-O",
            "sam",
            "unm.sam",
        ],
        // ledger D17: an output that is one of the inputs is refused before it is opened
        vec![
            "merge", "-f", "--no-PG", "-o", "in1.bam", "in1.bam", "in0.bam",
        ],
        vec!["merge", "-f", "--no-PG", "-o", "./in0.bam", "in0.bam"],
        vec!["sort", "-m", "1M", "--no-PG", "-O", "sam", "large.sam"],
        vec![
            "sort",
            "-n",
            "-m",
            "1M",
            "--no-PG",
            "-o",
            "o.sam.gz",
            "large.sam",
        ],
        vec!["sort", "-m", "1M", "-o", "o.bam", "large.sam"],
        vec![
            "sort", "-m", "1M", "-T", "a", "-T", "b", "--no-PG", "-O", "sam", "big.sam",
        ],
        vec![
            "sort",
            "-m",
            "1M",
            "-o",
            "nodir/o.bam",
            "-T",
            "tp",
            "big.sam",
        ],
        vec![
            "sort",
            "-m",
            "1M",
            "--write-index",
            "-o",
            "o.bam",
            "--no-PG",
            "big.sam",
        ],
        vec![
            "sort",
            "-m",
            "1M",
            "--verbosity",
            "1",
            "-O",
            "sam",
            "--no-PG",
            "big.sam",
        ],
        vec![
            "sort", "-t", "XT", "-m", "1M", "-O", "sam", "--no-PG", "big.sam",
        ],
        vec!["sort", "-m", "-1", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-m", "0", "in.sam"],
        vec!["sort", "-m", "9216", "in.sam"],
        vec!["sort", "-m", "9217", "in.sam"],
        vec!["sort", "-m", "1023K", "in.sam"],
        vec!["sort", "-m", "1Mx", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-t", "", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-t", "A", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-t", "XTZ", "-n", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-M", "-K", "0", "--no-PG", "-O", "sam", "in.sam"],
        vec![
            "sort", "-I", "idx.sam", "-w", "-5", "-K", "5", "--no-PG", "-O", "sam", "in.sam",
        ],
        vec![
            "sort", "-I", "idx.sam", "-w", "0", "-K", "1", "-H", "--no-PG", "-O", "sam", "in.sam",
        ],
        vec!["sort", "-I", "missing.sam", "-K", "5", "in.sam"],
        vec![
            "sort", "-I", "in.fa", "-K", "5", "--no-PG", "-O", "sam", "in.sam",
        ],
        vec!["sort"],
        vec!["sort", "-o", "x.bam", "in.sam", "extra"],
        vec!["sort", "in.sam", "a", "b"],
        vec!["sort", "-n", "-N", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "-N", "-t", "RG", "--no-PG", "-O", "sam", "in.sam"],
        vec!["sort", "--write-index", "-o", "-", "--no-PG", "in.sam"],
        vec![
            "sort",
            "--write-index",
            "-O",
            "sam",
            "-o",
            "o.sam",
            "--no-PG",
            "in.sam",
        ],
        vec![
            "sort",
            "--write-index",
            "-o",
            "o.sam.gz",
            "--no-PG",
            "in.sam",
        ],
        vec!["sort", "-O", "cram", "in.sam"],
        vec!["sort", "-O", "fastq", "--no-PG", "in.sam"],
        vec!["sort", "-l", "15", "-o", "o.bam", "--no-PG", "in.sam"],
        vec!["sort", "-u", "-o", "o.sam.gz", "--no-PG", "in.sam"],
        vec!["sort", "--verbosity", "1", "--no-PG", "-O", "sam", "in.sam"],
        vec![
            "sort",
            "--input-fmt-option",
            "filter=pos>50",
            "--no-PG",
            "-O",
            "sam",
            "in.sam",
        ],
        vec!["sort", "-o", "nodir/o.bam", "in.sam"],
        vec![
            "sort",
            "--template-coordinate",
            "--write-index",
            "-o",
            "o.bam",
            "--no-PG",
            "in0.bam",
        ],
        vec![
            "sort",
            "--template-coordinate",
            "-O",
            "sam",
            "--no-PG",
            "nomc.sam",
        ],
        vec!["sort", "-O", "sam", "--no-PG", "in.fa"],
        vec!["sort", "-O", "sam", "--no-PG", "missing.bam"],
        vec!["sort", "-O", "sam", "--no-PG", "empty.txt"],
        vec!["merge"],
        vec!["merge", "-o", "-"],
        vec!["merge", "out.bam"],
        vec!["merge", "-X", "out.bam", "in0.bam"],
        vec!["merge", "-b", "nolist.txt", "-O", "sam", "-"],
        vec![
            "merge",
            "-b",
            ":in0.bam,in1.bam",
            "-s",
            "1",
            "-O",
            "sam",
            "-",
        ],
        vec![
            "merge",
            "-b",
            ":in0.bam,,in1.bam",
            "-s",
            "1",
            "-O",
            "sam",
            "-",
        ],
        vec![
            "merge",
            "-b",
            "empty.txt",
            "-b",
            "empty.txt",
            "-O",
            "sam",
            "-",
        ],
        vec!["merge", "-b", "empty.txt", "-O", "sam", "-", "in0.bam"],
        vec![
            "merge",
            "-b",
            "l.txt",
            "-b",
            "empty.txt",
            "-s",
            "2",
            "-O",
            "sam",
            "-",
        ],
        vec!["merge", "-X", "-b", "l.txt", "-O", "sam", "-"],
        vec!["merge", "-h", "missing.sam", "-O", "sam", "-", "in0.bam"],
        vec!["merge", "-h", "empty.txt", "-O", "sam", "-", "in0.bam"],
        vec![
            "merge", "-h", "in.sam", "-s", "3", "-O", "sam", "-", "in0.bam", "in1.bam",
        ],
        vec![
            "merge",
            "-R",
            "chr1:1-100",
            "-O",
            "sam",
            "--no-PG",
            "-",
            "in0.bam",
            "in1.bam",
        ],
        vec![
            "merge",
            "-R",
            "chr1:1-100",
            "-O",
            "sam",
            "--no-PG",
            "-",
            "in0.bam",
        ],
        vec![
            "merge",
            "-R",
            "chr2",
            "-O",
            "sam",
            "--no-PG",
            "-X",
            "-",
            "in0.bam",
            "in0.bam.bai",
        ],
        vec!["merge", "-R", "nosuch", "-O", "sam", "-", "in0.bam"],
        vec!["merge", "-R", "chr1:100-50", "-O", "sam", "-", "in0.bam"],
        vec!["merge", "-L", "empty.bed", "-O", "sam", "-", "in0.bam"],
        vec!["merge", "-L", "missing.bed", "-O", "sam", "-", "in0.bam"],
        vec![
            "merge", "-L", "chr1.bed", "-O", "sam", "--no-PG", "-", "in0.bam",
        ],
        vec![
            "merge", "-L", "chr1.bed", "-O", "sam", "--no-PG", "-", "in.sam",
        ],
        vec!["merge", "-l", "x", "-", "in0.bam"],
        vec!["merge", "-s", "x", "-", "in0.bam"],
        vec!["merge", "--write-index", "-o", "-", "-O", "sam", "in0.bam"],
        vec!["merge", "--write-index", "-o", "o.sam", "in0.bam"],
        vec!["merge", "-O", "cram", "-o", "x.cram", "in0.bam"],
        vec!["merge", "-u", "-o", "o.sam.gz", "--no-PG", "in0.bam"],
        vec![
            "merge", "-r", "-s", "1", "-O", "sam", "--no-PG", "-", "in0.bam", "in1.bam",
        ],
        vec![
            "merge", "-cpr", "-s", "1", "-O", "sam", "-", "in0.bam", "in.sam",
        ],
        vec![
            "merge", "-n", "-O", "sam", "--no-PG", "-", "in0.bam", "in1.bam",
        ],
        vec![
            "merge", "-t", "XT", "-O", "sam", "--no-PG", "-", "in0.bam", "in1.bam",
        ],
        vec![
            "merge",
            "--template-coordinate",
            "-O",
            "sam",
            "--no-PG",
            "-",
            "in0.bam",
            "in1.bam",
        ],
        vec!["merge", "-f", "--no-PG", "-o", "in1.bam", "in0.bam"],
        vec!["merge", "-O", "sam", "-", "missing.bam", "in0.bam"],
        vec!["merge", "-O", "sam", "-", "in0.bam", "empty.txt"],
    ];
    for a in &cases {
        // every compressed output above has --no-PG; @PG of text outputs is normalised
        let keep = !a.contains(&"--no-PG");
        // a merge whose IDs may be rewritten gets a seed (lrand48), unless the case is about
        // the options themselves
        let mut a = a.clone();
        if a[0] == "merge" && a.len() > 3 && !a.contains(&"-s") {
            a.splice(1..1, ["-s", "5"]);
        }
        sm_case(&mut c, &dir, "edge", &inputs, &[], &a, None, keep);
    }
    // a BED file and a file list on stdin
    let stdin_cases: [(&[&str], &str); 2] = [
        (
            &["merge", "-L", "-", "-O", "sam", "--no-PG", "-", "in0.bam"],
            "chr1.bed",
        ),
        (
            &["merge", "-s", "5", "-b", "-", "-O", "sam", "--no-PG", "-"],
            "l.txt",
        ),
    ];
    for (a, s) in stdin_cases {
        sm_case(&mut c, &dir, "edge stdin", &inputs, &[], a, Some(s), false);
    }
    // `sort -o X X` sorts a file in place (C opens its output after the whole input is
    // read, also with temporary files): never refused by the D17 check of `merge`. The
    // output is an input, which `run_side` leaves out of the files it compares, so the
    // sorted file of each side is compared here.
    for a in [
        ["sort", "--no-PG", "-O", "sam", "-o", "in.sam", "in.sam"].as_slice(),
        &[
            "sort", "--no-PG", "-m", "1M", "-O", "sam", "-o", "big.sam", "big.sam",
        ],
    ] {
        let r = sm_case(&mut c, &dir, "edge in place", &inputs, &[], a, None, false);
        let f = a[a.len() - 1];
        let theirs = std::fs::read(dir.join("ref").join(f)).unwrap_or_default();
        let ours = std::fs::read(dir.join("ours").join(f)).unwrap_or_default();
        let orig = std::fs::read(dir.join(f)).unwrap_or_default();
        if r.0 != 0 || theirs.is_empty() || theirs == orig || theirs != ours {
            c.fail(format!(
                "edge in place [{}]: ref exit {}, {} bytes sorted by the reference, ours {} \
                 bytes, {}",
                a.join(" "),
                r.0,
                theirs.len(),
                ours.len(),
                if theirs == ours { "equal" } else { "different" }
            ));
        } else {
            c.hit("sort-in-place-same");
        }
    }
    assert!(
        c.fails.is_empty(),
        "{} failures:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
    let stages = c.stages.clone();
    assert_stages(
        "sort_and_merge_edge_cases_match_the_reference",
        0,
        &stages,
        &[
            ("command", cases.len() as u64),
            ("bad-list", 1),
            ("no-index", 2),
            ("min-mem", 4),
            // fix B: `sort -O fastq` is compared now; phase 6b: the two FASTA inputs too (`-I in.fa
            // ... in.sam` and `in.fa`); since 7d-2 the two CRAM outputs
            ("cram output: the same but for @PG", 2),
            ("tmp-name-taken", 1),
            ("d17-reference-lost-records", 1),
            ("temporary-files", 8),
            ("d17-sort-filter-applied-to-temp-files", 2),
            ("d17-sort-filter-reference-lost-records", 1),
            ("d17-output-is-an-input", 2),
            ("sort-in-place-same", 2),
            ("tc-no-mc", 1),
        ],
    );
}

// ================================================================ phase 3b
// cat, collate, split, reheader, addreplacerg, samples, reset. Every case goes through
// `sm_case` (both EXEs, every file compared); a case whose output is compressed has --no-PG
// (the @PG normalisation is textual), the @PG lines of BAM outputs are compared in the edge
// test through the reference's `view -H`.

/// An aux field of every type, values at the type limits now and then.
fn rand_aux_any(r: &mut Rng, tag: &str) -> String {
    match r.below(12) {
        0 => format!("{tag}:A:{}", r.pick(&["a", "Z", "!", "~"])),
        1 => format!(
            "{tag}:i:{}",
            r.pick(&[
                "0",
                "-1",
                "127",
                "-128",
                "255",
                "-32768",
                "65535",
                "2147483647",
                "-2147483648",
                "4294967295"
            ])
        ),
        2 => format!(
            "{tag}:f:{}",
            r.pick(&["1.5", "-0", "1e-30", "3.4e38", "nan", "inf"])
        ),
        3 => format!("{tag}:Z:{}", r.pick(&["", "x", "ACGT", "a b", "g1", "g2"])),
        4 => format!("{tag}:H:{}", r.pick(&["", "00", "DEADBEEF", "0a1B"])),
        5 => format!("{tag}:B:c,{},-128,127", r.below(5)),
        6 => format!("{tag}:B:C,0,{},255", r.below(200)),
        7 => format!("{tag}:B:s,-32768,{}", r.below(9)),
        8 => format!("{tag}:B:S,{},65535", r.below(9)),
        9 => format!("{tag}:B:i,-2147483648,{}", r.below(9)),
        10 => format!("{tag}:B:I,{},4294967295", r.below(9)),
        _ => format!("{tag}:B:f,{},2.5,-1e-5", r.below(9)),
    }
}

/// Mate pairs (R1/R2, the mates far apart or next to each other), single reads, mates of
/// both flags, secondaries and supplementaries of the same name, name ties; rich aux.
fn pairs_text(r: &mut Rng, g: &SamGen, n_pairs: usize, aux: bool) -> (String, u64) {
    let mut recs: Vec<String> = Vec::new();
    let one = |r: &mut Rng, q: &str, flag: u32| -> String {
        let len = 3 + r.below(20) as usize;
        let mapped = !g.refs.is_empty() && flag & 4 == 0;
        let (rname, pos, cigar) = if mapped {
            let (n, l) = &g.refs[r.below(g.refs.len() as u64) as usize];
            (
                n.clone(),
                (1 + r.below((*l).min(300))).to_string(),
                format!("{len}M"),
            )
        } else {
            ("*".to_string(), "0".to_string(), "*".to_string())
        };
        let flag = if mapped { flag } else { flag | 4 };
        let seq = rand_seq(r, len);
        let qual: String = (0..len)
            .map(|_| (b'!' + r.below(40) as u8) as char)
            .collect();
        let mut s = format!(
            "{q}\t{flag}\t{rname}\t{pos}\t{}\t{cigar}\t*\t0\t0\t{seq}\t{qual}",
            r.below(61)
        );
        if !g.rgs.is_empty() && r.chance(60) {
            let _ = write!(
                s,
                "\tRG:Z:{}",
                g.rgs[r.below(g.rgs.len() as u64) as usize].0
            );
        }
        if aux {
            for t in ["NM", "MD", "X0", "XT", "AS", "MC", "ZZ"] {
                if r.chance(25) {
                    s.push('\t');
                    s.push_str(&rand_aux_any(r, t));
                }
            }
        }
        s
    };
    for k in 0..n_pairs {
        let q = if r.chance(15) {
            r.pick(&["dup", "dup", "a1", "a10"]).to_string()
        } else {
            format!("p{k}{}", r.pick(&["", "x", "/1"]))
        };
        let rev1 = if r.chance(50) { 0x10 } else { 0 };
        let rev2 = if r.chance(50) { 0x10 | 0x20 } else { 0 };
        match r.below(10) {
            0 => recs.push(one(r, &q, rev1)),
            1 => recs.push(one(r, &q, 1 | 0xc0 | rev1)),
            2 => {
                recs.push(one(r, &q, 1 | 0x40 | rev1));
                recs.push(one(r, &q, 1 | 0x40 | 0x100));
                recs.push(one(r, &q, 1 | 0x80 | 0x800 | rev2));
                recs.push(one(r, &q, 1 | 0x80 | rev2));
            }
            _ => {
                let d1 = if r.chance(10) { 0x400 } else { 0 };
                recs.push(one(r, &q, 1 | 0x40 | rev1 | d1));
                let d2 = if r.chance(10) { 0x2 } else { 0 };
                recs.push(one(r, &q, 1 | 0x80 | rev2 | d2));
            }
        }
    }
    // mates far apart: a random permutation now and then, else neighbours
    if r.chance(60) {
        for i in (1..recs.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            recs.swap(i, j);
        }
    }
    let n = recs.len() as u64;
    let mut t = String::new();
    for x in recs {
        t.push_str(&x);
        t.push('\n');
    }
    (t, n)
}

/// A phase 3b input: header, random records, pairs; (text, number of records).
fn input3b(r: &mut Rng, g: &SamGen, big: bool, aux: bool) -> (String, u64) {
    let n1 = if big {
        3000 + r.below(5000) as usize
    } else {
        r.below(25) as usize
    };
    let mut t = header_text(r, g);
    t.push_str(&rand_records(r, g, n1, false));
    let np = if big { 2000 } else { r.below(30) as usize };
    let (p, n2) = pairs_text(r, g, np, aux);
    t.push_str(&p);
    (t, n1 as u64 + n2)
}

/// The test's end: no failure, the stages reached.
fn finish3b(name: &str, seed: u64, c: &Check, mins: &[(&str, u64)]) {
    assert!(
        c.fails.is_empty(),
        "{} failures:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
    let stages = c.stages.clone();
    assert_stages(name, seed, &stages, mins);
}

/// Inflate every gzip member (a BAM back to its bytes).
fn gunzip_all(v: &[u8]) -> Vec<u8> {
    use std::io::Read as _;
    let mut out = Vec::new();
    let _ = flate2::read::MultiGzDecoder::new(v).read_to_end(&mut out);
    out
}

/// BGZF of `raw` in 0xff00-byte blocks (bgzip's layout, not samtools' record-aligned one).
fn bgzip(raw: &[u8], level: i32) -> Vec<u8> {
    let mut z = Vec::new();
    {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut z), level);
        w.write(raw).expect("bgzf");
        w.close().expect("close");
    }
    z
}

/// The offset of the BGZF block that starts at or after `from`.
fn next_block(b: &[u8], from: usize) -> Option<usize> {
    let mut i = 0;
    while i + 18 <= b.len() {
        if i >= from {
            return Some(i);
        }
        i += usize::from(u16::from_le_bytes([b[i + 16], b[i + 17]])) + 1;
    }
    None
}

/// `cat`: random BAM inputs (equal and different headers and read groups, recompressed,
/// without their EOF block, header only, cut, a damaged block in the middle, uncompressed,
/// SAM, empty), `-h`, `-b`, `-o`, standard input.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn cat_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("c{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let base_g = rand_gen(&mut rng, false);
        let nfiles = 1 + rng.below(4) as usize;
        let mut inputs: Vec<String> = Vec::new();
        let mut names: Vec<String> = Vec::new();
        // the inputs with no byte after their header (ledger D4 when one comes first)
        let mut nothing_after: Vec<String> = Vec::new();
        let mut rg_sets = std::collections::BTreeSet::new();
        for k in 0..nfiles {
            let g = SamGen {
                refs: base_g.refs.clone(),
                rgs: if rng.chance(50) {
                    rand_gen(&mut rng, false).rgs
                } else {
                    base_g.rgs.clone()
                },
                pgs: base_g.pgs.clone(),
            };
            rg_sets.insert(g.rgs.iter().map(|x| x.0.clone()).collect::<Vec<_>>());
            let (text, _) = {
                let bg = rng.chance(10);
                input3b(&mut rng, &g, bg, false)
            };
            let sam = format!("in{k}.sam");
            let bam = format!("in{k}.bam");
            std::fs::write(dir.join(&sam), &text).expect("sam");
            if !ref_convert(&c, &dir, &["view", "-b", "--no-PG", "-o", &bam, &sam]) {
                continue;
            }
            let data = std::fs::read(dir.join(&bam)).expect("bam");
            let (file, stage): (String, &'static str) = match rng.below(14) {
                0 => {
                    std::fs::write(dir.join(&bam), &data[..data.len() - 28]).expect("w");
                    (bam, "cat-no-eof-block")
                }
                1 => {
                    let lvl = rng.below(10) as i32;
                    std::fs::write(dir.join(&bam), bgzip(&gunzip_all(&data), lvl)).expect("w");
                    (bam, "cat-recompressed")
                }
                2 => {
                    let h = format!("in{k}.h.bam");
                    if !ref_convert(&c, &dir, &["view", "-H", "-b", "--no-PG", "-o", &h, &sam]) {
                        continue;
                    }
                    if rng.chance(50) {
                        let v = std::fs::read(dir.join(&h)).expect("h");
                        std::fs::write(dir.join(&h), &v[..v.len() - 28]).expect("w");
                        nothing_after.push(h.clone());
                    }
                    (h, "cat-header-only")
                }
                3 => {
                    let cut = data.len() - 28 - 1 - rng.below(20) as usize;
                    std::fs::write(dir.join(&bam), &data[..cut]).expect("w");
                    (bam, "cat-cut")
                }
                4 => {
                    let mut v = data.clone();
                    if let Some(b2) = next_block(&v, 1)
                        && b2 + 30 < v.len() - 28
                    {
                        v[b2 + 20] ^= 0x55;
                    }
                    std::fs::write(dir.join(&bam), v).expect("w");
                    (bam, "cat-damaged-block")
                }
                5 => {
                    let u = format!("in{k}.u.bam");
                    if !ref_convert(&c, &dir, &["view", "-u", "--no-PG", "-o", &u, &sam]) {
                        continue;
                    }
                    // read whole into the first (uncompressed) block: nothing raw after it
                    if std::fs::metadata(dir.join(&u)).map_or(0, |m| m.len()) <= 0x10000 {
                        nothing_after.push(u.clone());
                    }
                    (u, "cat-uncompressed-input")
                }
                6 => (sam, "cat-sam-input"),
                7 => {
                    std::fs::write(dir.join("empty.bam"), b"").expect("w");
                    ("empty.bam".to_string(), "cat-empty-input")
                }
                _ => (bam, "cat-plain-input"),
            };
            c.hit(stage);
            if !inputs.contains(&file) {
                inputs.push(file.clone());
            }
            names.push(file);
        }
        if names.is_empty() {
            continue;
        }
        for k in 0..nfiles {
            let s = format!("in{k}.sam");
            if !inputs.contains(&s) && dir.join(&s).exists() {
                inputs.push(s);
            }
        }
        if rg_sets.len() > 1 {
            c.hit("cat-read-groups-differ");
        }
        let mut a: Vec<String> = vec!["cat".into(), "--no-PG".into()];
        if rng.chance(20) {
            let hg = SamGen {
                refs: base_g.refs.clone(),
                rgs: rand_gen(&mut rng, false).rgs,
                pgs: Vec::new(),
            };
            std::fs::write(dir.join("hdr.sam"), header_text(&mut rng, &hg)).expect("hdr");
            inputs.push("hdr.sam".into());
            a.extend(["-h".into(), "hdr.sam".into()]);
            c.hit("cat-h");
        }
        if rng.chance(15) && names.len() > 1 {
            let k = 1 + rng.below(names.len() as u64 - 1) as usize;
            let list: String = names[..k].iter().map(|x| format!("{x}\n")).collect();
            std::fs::write(dir.join("list.txt"), list).expect("list");
            inputs.push("list.txt".into());
            a.extend(["-b".into(), "list.txt".into()]);
            names.drain(..k);
            c.hit("cat-b");
        }
        if rng.chance(5) {
            names.push("missing.bam".into());
            c.hit("cat-missing-input");
        }
        let mut stdin: Option<String> = None;
        if rng.chance(15) && !a.contains(&"-b".to_string()) {
            stdin = Some(names[0].clone());
            names[0] = "-".into();
            c.hit("cat-stdin");
        }
        if rng.chance(50) {
            a.extend(["-o".into(), "out.bam".into()]);
        }
        if rng.chance(10) {
            a.push("-q".into());
        }
        a.extend(names.iter().cloned());
        if rng.chance(10) {
            // options after the operands (getopt permutes them)
            let x = a.remove(1);
            a.push(x);
        }
        // the inputs in the order C reads them: the -b list, then the operands; the leading
        // ones with no byte after their header all meet C's uninitialised `ebuf` (ledger D4)
        let mut order: Vec<String> = Vec::new();
        if a.iter().any(|x| x == "-b") {
            order.extend(
                std::fs::read_to_string(dir.join("list.txt"))
                    .unwrap_or_default()
                    .lines()
                    .map(str::to_string),
            );
        }
        order.extend(names.iter().cloned());
        c.d4_cat_first = order
            .into_iter()
            .take_while(|x| {
                let file = if x == "-" {
                    stdin.clone()
                } else {
                    Some(x.clone())
                };
                file.is_some_and(|f| nothing_after.contains(&f))
            })
            .collect();
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        let r = sm_case(
            &mut c,
            &dir,
            &format!("cat case {case}"),
            &inputs,
            &[],
            &av,
            stdin.as_deref(),
            false,
        );
        c.d4_cat_first = Vec::new();
        let e = String::from_utf8_lossy(&r.2);
        if e.contains("Unexpected block structure") {
            c.hit("cat-warning-block-structure");
        }
        if e.contains("truncated file?") {
            c.hit("cat-truncated-message");
        }
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "cat_matches_the_reference",
        seed,
        &c,
        &[
            ("command", by_chance(it * 9 / 10)),
            ("exit-0", by_chance(it / 3)),
            ("exit-nonzero", by_chance(it / 4)),
            ("cat-no-eof-block", by_chance(it * 2 * 2 / 14 / 3)),
            ("cat-recompressed", by_chance(it * 2 / 14)),
            ("cat-header-only", by_chance(it * 2 / 14)),
            ("cat-cut", by_chance(it * 2 / 14)),
            ("cat-damaged-block", by_chance(it * 2 / 14)),
            ("cat-uncompressed-input", by_chance(it * 2 / 14)),
            ("cat-sam-input", by_chance(it * 2 / 14)),
            ("cat-empty-input", by_chance(it * 2 / 14)),
            ("cat-read-groups-differ", by_chance(it / 3)),
            ("cat-h", by_chance(it / 5)),
            ("cat-b", by_chance(it / 12)),
            ("cat-stdin", by_chance(it / 8)),
            ("cat-missing-input", by_chance(it / 20)),
            ("cat-warning-block-structure", by_chance(it / 10)),
        ],
    );
}

/// `collate`: name ties, mates far apart, secondary and supplementary reads, `-f` with
/// small `-r`, small and large `-n`, `-T`, prefix and output modes, threads.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn collate_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("o{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let g = rand_gen(&mut rng, false);
        let big = rng.chance(10);
        let (mut text, _) = input3b(&mut rng, &g, big, false);
        if rng.chance(4) {
            text.push_str("broken\tline\n");
            c.hit("collate-broken-input");
        }
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let mut input = "in.sam".to_string();
        if rng.chance(40)
            && ref_convert(
                &c,
                &dir,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            )
        {
            inputs.push("in.bam".into());
            input = "in.bam".into();
            c.hit("collate-bam-input");
        }
        let mut a: Vec<String> = vec!["collate".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        let fast = rng.chance(40);
        if fast {
            push(&mut a, &["-f"]);
            c.hit("collate-fast");
            match rng.below(4) {
                0 => {}
                1 => {
                    let rv = (rng.below(12) as i64 - 2).to_string();
                    push(&mut a, &["-r", &rv]);
                    c.hit("collate-fast-small-r");
                }
                2 => push(&mut a, &["-r", "3"]),
                _ => push(&mut a, &["-r", "100000"]),
            }
        }
        match rng.below(10) {
            0..=3 => {
                let nv = (1 + rng.below(8)).to_string();
                push(&mut a, &["-n", &nv]);
            }
            4 => {
                let nv = (200 + rng.below(200)).to_string();
                push(&mut a, &["-n", &nv]);
                c.hit("collate-many-temporary-files");
            }
            5 => push(&mut a, &["-n", "0"]),
            _ => {}
        }
        let mut compressed = true;
        let mut prefix_arg: Option<&str> = None;
        let fmt = if rng.chance(20) {
            rng.pick(FASTX_FORMATS)
        } else {
            rng.pick(&["", "", "sam", "bam", "sam.gz"])
        };
        match rng.below(4) {
            0 => {
                push(&mut a, &["-O"]);
                c.hit("collate-stdout");
            }
            1 => {
                let o = rng.pick(&[
                    "out.sam",
                    "out.bam",
                    "out.sam.gz",
                    "out",
                    "out.fq",
                    "out.fa",
                ]);
                push(&mut a, &["-o", o]);
                compressed = !(o == "out.sam" || o == "out") || matches!(fmt, "bam" | "sam.gz");
                if o == "out" {
                    compressed = !matches!(fmt, "sam");
                }
                c.hit("collate-o");
            }
            _ => {
                prefix_arg = Some("pre");
                c.hit("collate-prefix");
            }
        }
        if !fmt.is_empty() {
            push(&mut a, &["--output-fmt", fmt]);
            if a.contains(&"-O".to_string()) || prefix_arg.is_some() {
                compressed = fmt != "sam";
            }
        } else if a.contains(&"-O".to_string()) || prefix_arg.is_some() {
            compressed = true;
        }
        match rng.below(6) {
            0 => {
                push(&mut a, &["-T", "tp"]);
                c.hit("collate-T");
            }
            1 => {
                push(&mut a, &["-T", "tmpd3b/tp"]);
                c.hit("collate-T");
            }
            _ => {}
        }
        match rng.below(6) {
            0 => {
                let l = rng.below(12).to_string();
                push(&mut a, &["-l", &l]);
            }
            1 => push(&mut a, &["-u"]),
            _ => {}
        }
        if rng.chance(10) {
            push(&mut a, &["-@", "2"]);
        }
        let keep_pg = !compressed && rng.chance(60);
        if !keep_pg {
            push(&mut a, &["--no-PG"]);
        }
        let from_stdin = rng.chance(15);
        a.push(if from_stdin {
            "-".into()
        } else {
            input.clone()
        });
        if let Some(p) = prefix_arg {
            a.push(p.into());
        }
        if rng.chance(8) {
            let x = a.remove(1);
            a.push(x);
        }
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        if names_fastx(&av) {
            c.hit("fastx-output");
        }
        sm_case(
            &mut c,
            &dir,
            &format!("collate case {case}"),
            &inputs,
            &[TMPD],
            &av,
            from_stdin.then_some(input.as_str()),
            keep_pg,
        );
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "collate_matches_the_reference",
        seed,
        &c,
        &[
            ("command", it),
            ("fastx-output", by_chance(it / 10)),
            ("exit-0", by_chance(it / 2)),
            ("exit-nonzero", by_chance(it / 20)),
            ("collate-fast", by_chance(it * 4 / 10)),
            ("collate-fast-small-r", by_chance(it / 10)),
            ("collate-many-temporary-files", by_chance(it / 10)),
            ("collate-stdout", by_chance(it / 4)),
            ("collate-o", by_chance(it / 4)),
            ("collate-prefix", by_chance(it / 2)),
            ("collate-T", by_chance(it / 3)),
            ("collate-bam-input", by_chance(it * 4 / 10)),
            ("pg-kept", by_chance(it / 8)),
            ("threads-same-reference", by_chance(it / 10)),
        ],
    );
}

/// The format strings of the `split` fuzz: every directive, literal `%%`, names that are
/// the same for every output or the input's own name, and the two bad forms.
const SPLIT_FORMATS: &[&str] = &[
    "%*_%#.%.",
    "%*_%!.%.",
    "o_%!.%.",
    "o%%_%#_%!.%.",
    "o_%!",
    "same.%.",
    "%*.%.",
    "o_%#",
    "x%",
    "x%q",
];

/// `split`: read groups with and without records, records without or with unknown `RG`,
/// `-d TAG` with values of every type against `-M`, every `-f` directive, `-u`, `-h`,
/// headers that say they are sorted by the tag, output names that collide (ledger D17).
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn split_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("p{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut g = rand_gen(&mut rng, false);
        if rng.chance(30) {
            g.rgs.push(("empty".into(), None));
            c.hit("split-read-group-without-records");
        }
        let (mut text, nrec) = {
            let bg = rng.chance(8);
            input3b(&mut rng, &g, bg, false)
        };
        let tag = match rng.below(6) {
            0 | 1 => None,
            2 => Some("RG"),
            3 => Some("XT"),
            4 => Some("ZZ"),
            _ => Some("R"),
        };
        // a header that says the file is sorted by the tag (true or not)
        if rng.chance(25) {
            let t = tag.unwrap_or("RG");
            let hd = format!("@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:{t}:coordinate\n");
            text = if text.starts_with("@HD") {
                let p = text.find('\n').map_or(text.len(), |p| p + 1);
                format!("{hd}{}", &text[p..])
            } else {
                format!("{hd}{text}")
            };
            c.hit("split-sorted-claim");
        }
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let mut input = "in.sam".to_string();
        if rng.chance(20) {
            // really sorted by the tag
            let t = tag.unwrap_or("RG").to_string();
            if ref_convert(
                &c,
                &dir,
                &[
                    "sort",
                    "-t",
                    &t,
                    "--no-PG",
                    "-O",
                    "sam",
                    "-o",
                    "sorted.sam",
                    "in.sam",
                ],
            ) {
                inputs.push("sorted.sam".into());
                input = "sorted.sam".into();
                c.hit("split-sorted-input");
            }
        } else if rng.chance(25)
            && ref_convert(
                &c,
                &dir,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            )
        {
            inputs.push("in.bam".into());
            input = "in.bam".into();
        }
        let mut a: Vec<String> = vec!["split".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        if let Some(t) = tag {
            push(&mut a, &["-d", t]);
            c.hit("split-d");
        }
        let fmt = rng.pick(SPLIT_FORMATS);
        if fmt != "%*_%#.%." || rng.chance(50) {
            push(&mut a, &["-f", fmt]);
        }
        if fmt == "same.%." || fmt == "%*.%." {
            c.hit("split-name-collision-format");
        }
        if rng.chance(25) {
            let p = rng.pick(&["0", "1", "3", "6", "21", "x"]);
            push(&mut a, &["-p", p]);
        }
        if rng.chance(30) {
            let m = rng.pick(&["1", "2", "3", "-1", "0", "x", "5"]);
            push(&mut a, &["-M", m]);
            c.hit("split-M");
        }
        let out_sam = rng.chance(60);
        if out_sam {
            let f = if rng.chance(25) {
                c.hit("fastx-output");
                rng.pick(&["fastq", "fasta", "fastq,fastq_rnum", "fq.gz"])
            } else {
                "sam"
            };
            push(&mut a, &["--output-fmt", f]);
        }
        let mut unk_bam = false;
        if rng.chance(60) {
            let u = if rng.chance(30) {
                unk_bam = true;
                "unk.bam"
            } else {
                "unk.sam"
            };
            push(&mut a, &["-u", u]);
            c.hit("split-u");
            if rng.chance(20) {
                let hg = SamGen {
                    refs: if rng.chance(70) {
                        g.refs.clone()
                    } else {
                        rand_gen(&mut rng, false).refs
                    },
                    rgs: Vec::new(),
                    pgs: Vec::new(),
                };
                std::fs::write(dir.join("hdr.sam"), header_text(&mut rng, &hg)).expect("hdr");
                inputs.push("hdr.sam".into());
                push(&mut a, &["-h", "hdr.sam"]);
                c.hit("split-h");
            }
        }
        if rng.chance(10) {
            push(&mut a, &["-v"]);
        }
        let any_bam = !out_sam || unk_bam;
        if any_bam && rng.chance(15) {
            push(&mut a, &["--write-index"]);
            c.hit("split-write-index");
        }
        if rng.chance(8) {
            push(&mut a, &["-@", "2"]);
        }
        let keep_pg = !any_bam && rng.chance(60);
        if !keep_pg {
            push(&mut a, &["--no-PG"]);
        }
        let from_stdin = rng.chance(10);
        a.push(if from_stdin {
            "-".into()
        } else {
            input.clone()
        });
        if rng.chance(8) {
            let x = a.remove(1);
            a.push(x);
        }
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        c.expect_records = Some(nrec);
        let r = sm_case(
            &mut c,
            &dir,
            &format!("split case {case}"),
            &inputs,
            &[],
            &av,
            from_stdin.then_some(input.as_str()),
            keep_pg,
        );
        c.expect_records = None;
        let e = String::from_utf8_lossy(&r.2);
        if e.contains("with unaccounted for tag") || e.contains(" tag.\n") {
            c.hit("split-unaccounted-without-u");
        }
        if e.contains("Invalid -M") || e.contains("Invalid -p") {
            c.hit("split-bad-number");
        }
        if e.contains("filename format string") {
            c.hit("split-bad-format");
        }
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "split_matches_the_reference",
        seed,
        &c,
        &[
            ("command", it),
            ("fastx-output", by_chance(it / 10)),
            ("exit-0", by_chance(it / 4)),
            ("exit-nonzero", by_chance(it / 4)),
            ("split-d", by_chance(it * 4 / 6)),
            ("split-M", by_chance(it * 3 / 10)),
            ("split-u", by_chance(it * 6 / 10)),
            ("split-h", by_chance(it / 10)),
            ("split-sorted-claim", by_chance(it / 4)),
            ("split-sorted-input", by_chance(it / 5)),
            ("split-read-group-without-records", by_chance(it * 3 / 10)),
            ("split-name-collision-format", by_chance(it / 5)),
            ("d17-split-same-file", by_chance(it / 20)),
            ("split-write-index", by_chance(it / 20)),
            ("split-unaccounted-without-u", by_chance(it / 10)),
            ("split-bad-number", by_chance(it / 20)),
            ("split-bad-format", by_chance(it / 10)),
            ("pg-kept", by_chance(it / 8)),
        ],
    );
}

/// The `-c` commands of the `reheader` fuzz, for the platform's command interpreter.
#[cfg(windows)]
const REHEADER_COMMANDS: &[&str] = &[
    "findstr /v CO",
    "findstr /v @RG",
    "findstr /b @",
    "sort",
    "type nul",
    "exit 3",
    "findstr /v @SQ",
];
#[cfg(not(windows))]
const REHEADER_COMMANDS: &[&str] = &[
    "grep -v CO",
    "grep -v @RG",
    "grep ^@",
    "sort",
    "true",
    "exit 3",
    "grep -v @SQ",
];

/// `reheader`: headers shorter and longer than the old one, `@SQ` dropped or reordered,
/// `-P`, `-c CMD`, `-i`, inputs without their EOF block, cut, SAM.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn reheader_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("h{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let g = rand_gen(&mut rng, false);
        let (text, _) = {
            let bg = rng.chance(10);
            input3b(&mut rng, &g, bg, false)
        };
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let mut input = "in.sam".to_string();
        if ref_convert(
            &c,
            &dir,
            &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
        ) {
            inputs.push("in.bam".into());
            input = "in.bam".into();
            let v = std::fs::read(dir.join("in.bam")).expect("bam");
            match rng.below(10) {
                0 => {
                    std::fs::write(dir.join("in.bam"), &v[..v.len() - 28]).expect("w");
                    c.hit("reheader-no-eof-block");
                }
                1 => {
                    std::fs::write(
                        dir.join("in.bam"),
                        &v[..v.len() - 30 - rng.below(30) as usize],
                    )
                    .expect("w");
                    c.hit("reheader-cut");
                }
                2 => {
                    input = "in.sam".into();
                    c.hit("reheader-sam-input");
                }
                3 | 4 => {
                    // bgzip's layout: the header shares its block with records, whose rest
                    // the program compresses itself
                    let lvl = rng.below(10) as i32;
                    std::fs::write(dir.join("in.bam"), bgzip(&gunzip_all(&v), lvl)).expect("w");
                    c.hit("reheader-recompressed-input");
                }
                _ => {}
            }
        }
        // the new header: refs dropped, reordered, added; other read groups
        let mut hg = SamGen {
            refs: g.refs.clone(),
            rgs: rand_gen(&mut rng, false).rgs,
            pgs: g.pgs.clone(),
        };
        match rng.below(4) {
            0 => {
                hg.refs.reverse();
                c.hit("reheader-sq-reordered");
            }
            1 => {
                hg.refs.truncate(hg.refs.len() / 2);
                c.hit("reheader-sq-dropped");
            }
            2 => {
                hg.refs.extend(
                    rand_gen(&mut rng, false)
                        .refs
                        .into_iter()
                        .map(|(n, l)| (format!("x{n}"), l)),
                );
                c.hit("reheader-sq-added");
            }
            _ => {}
        }
        let mut ht = header_text(&mut rng, &hg);
        if rng.chance(30) {
            for k in 0..(50 + rng.below(3000)) {
                let _ = writeln!(ht, "@CO\tcomment line {k}");
            }
            c.hit("reheader-long-header");
        }
        if rng.chance(10) {
            ht = String::new();
            c.hit("reheader-empty-header-file");
        }
        std::fs::write(dir.join("new.sam"), &ht).expect("hdr");
        inputs.push("new.sam".into());
        let mut a: Vec<String> = vec!["reheader".into()];
        let ext = rng
            .chance(30)
            .then(|| rng.pick(REHEADER_COMMANDS).to_string());
        if rng.chance(90) {
            a.push(rng.pick(&["-P", "--no-PG", "--no"]).into());
        }
        if rng.chance(5) {
            a.push("-i".into());
            c.hit("reheader-in-place");
        }
        let mut dirs: Vec<&str> = Vec::new();
        if let Some(x) = &ext {
            a.extend(["-c".into(), x.clone()]);
            dirs.push(TMPD);
            c.hit("reheader-c");
        } else {
            a.push("new.sam".into());
        }
        a.push(input.clone());
        if rng.chance(10) {
            let x = a.remove(1);
            a.push(x);
        }
        let keep_pg = !a.iter().any(|x| x == "-P" || x.starts_with("--no"));
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        if keep_pg {
            // a BAM with @PG cannot be compared textually: ledger D2 in the edge test
            continue;
        }
        let r = sm_case(
            &mut c,
            &dir,
            &format!("reheader case {case}"),
            &inputs,
            &dirs,
            &av,
            None,
            false,
        );
        if String::from_utf8_lossy(&r.2).contains("Non-zero exit code") {
            c.hit("reheader-c-failed");
        }
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "reheader_matches_the_reference",
        seed,
        &c,
        &[
            ("command", by_chance(it * 8 / 10)),
            ("exit-0", by_chance(it / 2)),
            ("exit-nonzero", by_chance(it / 10)),
            ("reheader-c", by_chance(it * 3 / 10)),
            ("reheader-c-failed", by_chance(it / 30)),
            ("reheader-no-eof-block", by_chance(it / 10)),
            ("reheader-cut", by_chance(it / 10)),
            ("reheader-sam-input", by_chance(it / 10)),
            ("reheader-sq-reordered", by_chance(it / 4)),
            ("reheader-sq-dropped", by_chance(it / 4)),
            ("reheader-sq-added", by_chance(it / 4)),
            ("reheader-long-header", by_chance(it * 3 / 10)),
            ("reheader-empty-header-file", by_chance(it / 10)),
            ("reheader-recompressed-input", by_chance(it / 5)),
        ],
    );
}

/// The `-r` texts of the `addreplacerg` fuzz: with and without `@RG`, escapes good and bad
/// (`\q`, `\n`: ledger D4), IDs that exist, no `ID`, malformed and other line types.
const ADDRG_LINES: &[&str] = &[
    "ID:new",
    "@RG\\tID:new\\tSM:x",
    "ID:g1",
    "ID:g2",
    "@RG\\tID:g1\\tSM:x",
    "ID:grp",
    "@RG\\tID:g1\\tLB:L9",
    "SM:x",
    "ID:a\\\\b",
    "ID:x\\q",
    "ID:x\\n",
    "@RG\\tID:new\\tbad",
    "@XX\\tID:new",
    "ID:new\\tPG:bwa",
    "@RG",
];

/// `addreplacerg`: every mode with `-r` / `-R` / `-w`, bad `@RG` text, existing and missing
/// IDs, inputs with and without read groups.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn addreplacerg_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("a{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let g = rand_gen(&mut rng, false);
        let (text, _) = {
            let bg = rng.chance(8);
            input3b(&mut rng, &g, bg, true)
        };
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let mut input = "in.sam".to_string();
        if rng.chance(30)
            && ref_convert(
                &c,
                &dir,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            )
        {
            inputs.push("in.bam".into());
            input = "in.bam".into();
        }
        let mut a: Vec<String> = vec!["addreplacerg".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        match rng.below(5) {
            0 | 1 => {
                let l = rng.pick(ADDRG_LINES);
                push(&mut a, &["-r", l]);
                if rng.chance(20) {
                    push(&mut a, &["-r", rng.pick(&["LB:z", "ID:other", "DS:a\\tb"])]);
                }
                c.hit("addrg-r");
            }
            2 => {
                let id = rng.pick(&["g1", "g2", "grp", "nope"]);
                push(&mut a, &["-R", id]);
                c.hit("addrg-R");
            }
            3 => {
                push(&mut a, &["-r", "ID:x", "-R", "g1"]);
            }
            _ => c.hit("addrg-from-header"),
        }
        match rng.below(5) {
            0 => push(&mut a, &["-m", "orphan_only"]),
            1 => push(&mut a, &["-m", "overwrite_all"]),
            2 if rng.chance(20) => push(&mut a, &["-m", "bad"]),
            _ => {}
        }
        if rng.chance(30) {
            push(&mut a, &["-w"]);
            c.hit("addrg-w");
        }
        let mut compressed = false;
        match rng.below(7) {
            6 => {
                if rng.chance(50) {
                    push(&mut a, &["-O", rng.pick(FASTX_FORMATS)]);
                } else {
                    push(&mut a, &["-o", rng.pick(FASTX_NAMES)]);
                }
                compressed = true;
                c.hit("fastx-output");
            }
            0 => {
                push(&mut a, &["-o", "out.bam"]);
                compressed = true;
                if rng.chance(30) {
                    push(&mut a, &["--write-index"]);
                }
            }
            1 => push(&mut a, &["-o", "out.sam"]),
            2 => {
                push(&mut a, &["-O", "bam"]);
                compressed = true;
            }
            3 => {
                push(&mut a, &["-u", "-o", "out.bam"]);
                compressed = true;
            }
            _ => {}
        }
        if rng.chance(8) {
            push(&mut a, &["-@", "2"]);
        }
        let keep_pg = !compressed && rng.chance(60);
        if !keep_pg {
            push(&mut a, &["--no-PG"]);
        }
        let from_stdin = rng.chance(10);
        a.push(if from_stdin {
            "-".into()
        } else {
            input.clone()
        });
        if rng.chance(8) {
            let x = a.remove(1);
            a.push(x);
        }
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        let r = sm_case(
            &mut c,
            &dir,
            &format!("addreplacerg case {case}"),
            &inputs,
            &[],
            &av,
            from_stdin.then_some(input.as_str()),
            keep_pg,
        );
        let e = String::from_utf8_lossy(&r.2);
        if e.contains("already present") {
            c.hit("addrg-id-exists");
        }
        if e.contains("does not exist in header") {
            c.hit("addrg-id-missing");
        }
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "addreplacerg_matches_the_reference",
        seed,
        &c,
        &[
            ("command", it),
            ("fastx-output", by_chance(it / 10)),
            ("exit-0", by_chance(it / 3)),
            ("exit-nonzero", by_chance(it / 5)),
            ("addrg-r", by_chance(it * 2 / 5)),
            ("addrg-R", by_chance(it / 5)),
            ("addrg-from-header", by_chance(it / 5)),
            ("addrg-w", by_chance(it * 3 / 10)),
            ("addrg-id-exists", by_chance(it / 30)),
            ("addrg-id-missing", by_chance(it / 30)),
            ("d4-reference-crash", by_chance(it * 2 / 5 / 6)),
            ("pg-kept", by_chance(it / 4)),
        ],
    );
}

/// A header for `samples`: read groups with sample tags (repeated values, missing tags).
fn samples_header(r: &mut Rng, refs: &[(String, u64)]) -> String {
    let mut t = String::new();
    if r.chance(70) {
        t.push_str("@HD\tVN:1.6\n");
    }
    for (n, l) in refs {
        let _ = writeln!(t, "@SQ\tSN:{n}\tLN:{l}");
    }
    let pool = ["s1", "s2", "s3", "S1", "a b", "x", "s10", "s01", "y", "zz"];
    for k in 0..r.below(8) {
        let _ = write!(t, "@RG\tID:r{k}");
        if r.chance(80) {
            let _ = write!(t, "\tSM:{}", r.pick(&pool));
        }
        if r.chance(50) {
            let _ = write!(t, "\tLB:{}", r.pick(&pool));
        }
        if r.chance(20) {
            t.push_str("\tSM:");
        }
        t.push('\n');
    }
    t
}

/// A FASTA of `refs` (`.fai` made by the reference when asked).
fn fasta_of(refs: &[(String, u64)]) -> String {
    let mut t = String::new();
    for (n, l) in refs {
        let _ = writeln!(t, ">{n}");
        let mut k = 0;
        while k < *l {
            let w = (*l - k).min(60);
            t.push_str(&"ACGT".repeat(w as usize / 4 + 1)[..w as usize]);
            t.push('\n');
            k += w;
        }
    }
    t
}

/// `samples`: several files, `-T`, `-h`, `-i` with and without indexes, `-X` (operands and
/// standard input), `-f` / `-F` with `.fai` files present and absent, `-o`.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn samples_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("m{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut inputs: Vec<String> = Vec::new();
        let mut files: Vec<String> = Vec::new();
        let mut idx: Vec<String> = Vec::new();
        let nf = 1 + rng.below(4) as usize;
        let mut refs0: Vec<(String, u64)> = Vec::new();
        for k in 0..nf {
            let g = rand_gen(&mut rng, false);
            if k == 0 {
                refs0.clone_from(&g.refs);
            }
            let refs = if rng.chance(40) {
                refs0.clone()
            } else {
                g.refs.clone()
            };
            let gg = SamGen {
                refs: refs.clone(),
                rgs: Vec::new(),
                pgs: Vec::new(),
            };
            let nr = rng.below(10) as usize;
            let h = samples_header(&mut rng, &refs);
            let text = format!("{h}{}", rand_records(&mut rng, &gg, nr, false));
            let sam = format!("f{k}.sam");
            std::fs::write(dir.join(&sam), &text).expect("sam");
            inputs.push(sam.clone());
            let mut file = sam.clone();
            if rng.chance(60) {
                let bam = format!("f{k}.bam");
                let sorted = format!("f{k}.s.bam");
                if ref_convert(&c, &dir, &["sort", "--no-PG", "-o", &sorted, &sam]) {
                    std::fs::rename(dir.join(&sorted), dir.join(&bam)).expect("mv");
                    inputs.push(bam.clone());
                    file = bam.clone();
                    if rng.chance(50) {
                        let csi = rng.chance(30);
                        let mut ia = vec!["index"];
                        if csi {
                            ia.push("-c");
                        }
                        ia.push(&bam);
                        if ref_convert(&c, &dir, &ia) {
                            let i = format!("{bam}.{}", if csi { "csi" } else { "bai" });
                            inputs.push(i.clone());
                            idx.push(i);
                            c.hit("samples-indexed");
                        }
                    }
                }
            }
            files.push(file);
        }
        let mut a: Vec<String> = vec!["samples".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        if rng.chance(50) {
            push(&mut a, &["-h"]);
        }
        if rng.chance(50) {
            push(&mut a, &["-i"]);
            c.hit("samples-i");
        }
        if rng.chance(30) {
            push(
                &mut a,
                &["-T", rng.pick(&["LB", "SM", "ID", "DS", "S", "SMX"])],
            );
            c.hit("samples-T");
        }
        if rng.chance(40) {
            // references: one matching the first file's @SQ, one not
            std::fs::write(dir.join("r1.fa"), fasta_of(&refs0)).expect("fa");
            let other: Vec<(String, u64)> = refs0.iter().map(|(n, l)| (n.clone(), l + 1)).collect();
            std::fs::write(dir.join("r2.fa"), fasta_of(&other)).expect("fa");
            inputs.extend(["r1.fa".to_string(), "r2.fa".to_string()]);
            if rng.chance(50) && ref_convert(&c, &dir, &["faidx", "r1.fa"]) {
                inputs.push("r1.fa.fai".into());
                c.hit("samples-fai-present");
            } else {
                c.hit("samples-fai-absent");
            }
            if rng.chance(30) {
                std::fs::write(dir.join("refs.txt"), "r2.fa\nr1.fa\n").expect("list");
                inputs.push("refs.txt".into());
                push(&mut a, &["-F", "refs.txt"]);
            } else {
                push(&mut a, &["-f", "r2.fa", "-f", "r1.fa"]);
            }
            if rng.chance(10) {
                push(&mut a, &["-f", "missing.fa"]);
            }
            c.hit("samples-f");
        }
        if rng.chance(25) {
            push(&mut a, &["-o", "out.txt"]);
            c.hit("samples-o");
        }
        let use_x = rng.chance(30);
        let mut stdin: Option<&str> = None;
        if use_x {
            push(&mut a, &["-X"]);
            c.hit("samples-X");
        }
        if rng.chance(25) {
            // the file list on standard input
            let mut l = String::new();
            for f in &files {
                if use_x {
                    let i = idx
                        .iter()
                        .find(|i| i.starts_with(f.as_str()))
                        .cloned()
                        .unwrap_or_else(|| "none.bai".into());
                    let _ = writeln!(l, "{f}\t{i}");
                } else {
                    let _ = writeln!(l, "{f}");
                }
            }
            std::fs::write(dir.join("list.txt"), l).expect("list");
            inputs.push("list.txt".into());
            stdin = Some("list.txt");
            c.hit("samples-stdin-list");
        } else if use_x {
            for f in &files {
                a.push(f.clone());
            }
            let nidx = if rng.chance(15) {
                files.len() - 1
            } else {
                files.len()
            };
            for f in files.iter().take(nidx) {
                let i = idx
                    .iter()
                    .find(|i| i.starts_with(f.as_str()))
                    .cloned()
                    .unwrap_or_else(|| "none.bai".into());
                a.push(i);
            }
        } else {
            a.extend(files.iter().cloned());
            if rng.chance(5) {
                a.push("missing.bam".into());
            }
        }
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        sm_case(
            &mut c,
            &dir,
            &format!("samples case {case}"),
            &inputs,
            &[],
            &av,
            stdin,
            false,
        );
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "samples_matches_the_reference",
        seed,
        &c,
        &[
            ("command", it),
            ("exit-0", by_chance(it / 2)),
            ("exit-nonzero", by_chance(it / 30)),
            ("samples-i", by_chance(it / 2)),
            ("samples-indexed", by_chance(it / 4)),
            ("samples-T", by_chance(it * 3 / 10)),
            ("samples-f", by_chance(it * 2 / 5)),
            ("samples-fai-present", by_chance(it / 5)),
            ("samples-fai-absent", by_chance(it / 5)),
            ("samples-o", by_chance(it / 4)),
            ("samples-X", by_chance(it * 3 / 10)),
            ("samples-stdin-list", by_chance(it / 4)),
        ],
    );
}

/// `reset`: every option, reverse-strand reads with aux values of every type, duplicates
/// with and without `--dupflag`, secondary and supplementary reads, tag lists good and bad.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn reset_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("r{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let g = rand_gen(&mut rng, false);
        let (mut text, _) = {
            let bg = rng.chance(8);
            input3b(&mut rng, &g, bg, true)
        };
        if rng.chance(4) {
            text.push_str("broken\tline\n");
        }
        std::fs::write(dir.join("in.sam"), &text).expect("sam");
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let mut input = "in.sam".to_string();
        if rng.chance(35)
            && ref_convert(
                &c,
                &dir,
                &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            )
        {
            inputs.push("in.bam".into());
            input = "in.bam".into();
            c.hit("reset-bam-input");
        }
        let mut a: Vec<String> = vec!["reset".into()];
        let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
        if rng.chance(50) {
            push(&mut a, &["--dupflag"]);
            c.hit("reset-dupflag");
        }
        if rng.chance(30) {
            push(&mut a, &["--no-RG"]);
            if rng.chance(10) {
                push(&mut a, &["--no-RG"]);
            }
        }
        if rng.chance(30) {
            let id = if g.pgs.is_empty() || rng.chance(30) {
                rng.pick(&["nope", ""]).to_string()
            } else {
                g.pgs[rng.below(g.pgs.len() as u64) as usize].clone()
            };
            push(&mut a, &["--reject-PG", &id]);
            c.hit("reset-reject-pg");
        }
        let lists = [
            "NM", "MD,X0", "XT,AS,MC", "RG", "ZZ,NM,MD", "ABC", "N", "NM,", "X0,X1",
        ];
        match rng.below(6) {
            0 => {
                let l = rng.pick(&lists);
                push(&mut a, &["-x", l]);
                c.hit("reset-x");
            }
            1 => {
                let l = format!("^{}", rng.pick(&lists));
                push(&mut a, &["--remove-tag", &l]);
                c.hit("reset-x-keep");
            }
            2 => {
                let l = rng.pick(&lists);
                push(&mut a, &["--keep-tag", l]);
                c.hit("reset-keep-tag");
            }
            3 => {
                let (l1, l2) = (rng.pick(&lists), rng.pick(&lists));
                push(&mut a, &["-x", l1, "--keep-tag", l2]);
            }
            _ => {}
        }
        let mut compressed = false;
        match rng.below(6) {
            5 => {
                if rng.chance(50) {
                    push(&mut a, &["-O", rng.pick(FASTX_FORMATS)]);
                } else {
                    push(&mut a, &["-o", rng.pick(FASTX_NAMES)]);
                }
                compressed = true;
                c.hit("fastx-output");
            }
            0 => {
                push(&mut a, &["-o", "out.bam"]);
                compressed = true;
            }
            1 => push(&mut a, &["-o", "out.sam"]),
            2 => {
                push(&mut a, &["-O", "bam"]);
                compressed = true;
            }
            3 if rng.chance(20) => push(&mut a, &["-o", "a", "-o", "b"]),
            _ => {}
        }
        if rng.chance(8) {
            push(&mut a, &["-@", "2"]);
        }
        let keep_pg = !compressed && rng.chance(60);
        if !keep_pg {
            push(&mut a, &["--no-PG"]);
        }
        let mut stdin = None;
        match rng.below(6) {
            0 => {
                a.push("-".into());
                stdin = Some(input.as_str());
            }
            1 => stdin = Some(input.as_str()),
            _ => a.push(input.clone()),
        }
        if rng.chance(8) && a.len() > 1 {
            let x = a.remove(1);
            a.push(x);
        }
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        sm_case(
            &mut c,
            &dir,
            &format!("reset case {case}"),
            &inputs,
            &[],
            &av,
            stdin,
            keep_pg,
        );
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            kept(&dir);
            break;
        }
    }
    let it = n;
    finish3b(
        "reset_matches_the_reference",
        seed,
        &c,
        &[
            ("command", it),
            ("fastx-output", by_chance(it / 10)),
            ("exit-0", by_chance(it * 2 / 3)),
            ("exit-nonzero", by_chance(it / 20)),
            ("reset-dupflag", by_chance(it / 2)),
            ("reset-reject-pg", by_chance(it * 3 / 10)),
            ("reset-x", by_chance(it / 6)),
            ("reset-x-keep", by_chance(it / 6)),
            ("reset-keep-tag", by_chance(it / 6)),
            ("reset-bam-input", by_chance(it * 3 / 10)),
            ("pg-kept", by_chance(it / 4)),
        ],
    );
}

/// The directed phase 3b cases: messages, exit statuses and files of option errors, missing
/// and damaged inputs, the uninitialised `ebuf` of `cat` (ledger D4), output names of `split`
/// that collide (D17), the crash of `addreplacerg` on a bad escape (D4), and the `@PG`
/// lines of BAM outputs through the reference's `view -H` (D2).
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn phase3b_edge_cases_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path().join("edge");
    std::fs::create_dir_all(&dir).expect("dir");
    let mut c = Check::new(&exe, tmp.path());
    let mut rng = Rng(3_000_303);
    let g = SamGen {
        refs: vec![("chr1".into(), 500), ("chr2".into(), 300)],
        rgs: vec![
            ("g1".into(), Some("L1".into())),
            ("g2".into(), None),
            ("g3".into(), None),
        ],
        pgs: vec!["bwa".into(), "p1".into()],
    };
    let (text, nrec) = input3b(&mut rng, &g, false, true);
    std::fs::write(dir.join("in.sam"), &text).expect("sam");
    let (big, _) = input3b(&mut rng, &g, true, true);
    std::fs::write(dir.join("big.sam"), &big).expect("sam");
    for a in [
        vec!["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
        vec!["view", "-b", "--no-PG", "-o", "big.bam", "big.sam"],
        vec!["view", "-H", "-b", "--no-PG", "-o", "h.bam", "in.sam"],
        vec!["sort", "--no-PG", "-o", "s.bam", "in.sam"],
        vec!["index", "s.bam"],
    ] {
        assert!(ref_convert(&c, &dir, &a), "{a:?}");
    }
    let v = std::fs::read(dir.join("h.bam")).expect("h");
    std::fs::write(dir.join("h_noeof.bam"), &v[..v.len() - 28]).expect("w");
    let v = std::fs::read(dir.join("in.bam")).expect("b");
    std::fs::write(dir.join("noeof.bam"), &v[..v.len() - 28]).expect("w");
    std::fs::write(dir.join("short.bam"), &v[..v.len() - 40]).expect("w");
    std::fs::write(dir.join("tiny.bam"), &v[..v.len().min(300)]).expect("w");
    std::fs::write(dir.join("empty.txt"), b"").expect("w");
    std::fs::write(
        dir.join("hdr.sam"),
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n@RG\tID:z1\tSM:q\n",
    )
    .expect("w");
    std::fs::write(
        dir.join("hdr_bad.sam"),
        "@SQ\tSN:chr1\tLN:5\n@SQ\tSN:chr2\tLN:7\n",
    )
    .expect("w");
    std::fs::write(dir.join("ref.fa"), fasta_of(&g.refs)).expect("w");
    std::fs::write(dir.join("list.txt"), "in.bam\nnoeof.bam\n").expect("w");
    std::fs::write(dir.join("xlist.txt"), "s.bam\ts.bam.bai\nin.sam\n").expect("w");
    std::fs::write(
        dir.join("ss.sam"),
        "@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:RG:x\n@SQ\tSN:c\tLN:100\n@RG\tID:a\nr1\t0\tc\t1\t0\t2M\t*\t0\t0\tAC\t*\n",
    )
    .expect("w");
    // a false claim to be sorted by RG: g1 comes back after g2, and `%!` names its file again
    std::fs::write(
        dir.join("ssr.sam"),
        "@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:RG:x\n@SQ\tSN:c\tLN:100\n@RG\tID:g1\n@RG\tID:g2\n\
         r1\t0\tc\t1\t0\t2M\t*\t0\t0\tAC\t*\tRG:Z:g1\n\
         r2\t0\tc\t2\t0\t2M\t*\t0\t0\tAC\t*\tRG:Z:g2\n\
         r3\t0\tc\t3\t0\t2M\t*\t0\t0\tAC\t*\tRG:Z:g1\n",
    )
    .expect("w");
    let inputs: Vec<String> = [
        "ssr.sam",
        "in.sam",
        "big.sam",
        "in.bam",
        "big.bam",
        "h.bam",
        "h_noeof.bam",
        "noeof.bam",
        "short.bam",
        "tiny.bam",
        "empty.txt",
        "hdr.sam",
        "hdr_bad.sam",
        "ref.fa",
        "list.txt",
        "xlist.txt",
        "s.bam",
        "s.bam.bai",
        "ss.sam",
    ]
    .iter()
    .map(|s| (*s).to_string())
    .collect();
    let cases: Vec<Vec<&str>> = vec![
        // cat
        vec!["cat"],
        vec!["cat", "-Z", "in.bam"],
        vec!["cat", "--no-PG", "h_noeof.bam", "in.bam"],
        vec!["cat", "--no-PG", "noeof.bam", "h_noeof.bam"],
        vec!["cat", "--no-PG", "h.bam", "in.bam", "h.bam"],
        vec!["cat", "--no-PG", "in.bam", "short.bam", "in.bam"],
        vec!["cat", "--no-PG", "in.bam", "tiny.bam"],
        vec!["cat", "--no-PG", "in.sam", "in.bam"],
        vec!["cat", "--no-PG", "in.bam", "in.sam"],
        vec!["cat", "--no-PG", "in.bam", "missing.bam"],
        vec!["cat", "--no-PG", "in.bam", "empty.txt"],
        vec!["cat", "--no-PG", "-h", "hdr.sam", "in.bam", "big.bam"],
        vec!["cat", "--no-PG", "-h", "missing.sam", "in.bam"],
        vec!["cat", "--no-PG", "-h", "empty.txt", "in.bam"],
        vec!["cat", "--no-PG", "-b", "list.txt", "big.bam"],
        vec!["cat", "--no-PG", "-b", "missing.txt", "in.bam"],
        vec!["cat", "--no-PG", "-o", "o/x.bam", "in.bam"],
        vec![
            "cat", "--no-PG", "-r", "chr1", "-q", "-f", "-p", "1/2", "in.bam",
        ],
        // ledger D17: an output that is one of the inputs is refused before it is opened
        // (the reference truncates it and exits 0); the same file under another spelling too
        vec!["cat", "--no-PG", "-o", "big.bam", "in.bam", "big.bam"],
        vec!["cat", "--no-PG", "-o", "./in.bam", "in.bam"],
        vec!["cat", "--no-PG", "-o", "in.bam", "-b", "list.txt"],
        vec!["collate", "--no-PG", "in.bam", "in"],
        vec![
            "collate",
            "--no-PG",
            "--output-fmt",
            "sam",
            "-o",
            "in.sam",
            "in.sam",
        ],
        vec![
            "addreplacerg",
            "--no-PG",
            "-r",
            "ID:x",
            "-o",
            "in.sam",
            "in.sam",
        ],
        vec!["reset", "--no-PG", "-o", "./in.sam", "in.sam"],
        // reheader
        vec!["reheader"],
        vec!["reheader", "-h"],
        vec!["reheader", "-Z", "a", "b"],
        vec!["reheader", "in.bam", "-c"],
        vec!["reheader", "-P", "hdr.sam"],
        vec!["reheader", "-P", "hdr.sam", "in.bam", "x"],
        vec!["reheader", "-P", "-c", "x", "a", "b"],
        vec!["reheader", "-P", "missing.sam", "in.bam"],
        vec!["reheader", "-P", "empty.txt", "in.bam"],
        vec!["reheader", "-P", "hdr.sam", "missing.bam"],
        vec!["reheader", "-P", "hdr.sam", "in.sam"],
        vec!["reheader", "-P", "-i", "hdr.sam", "in.bam"],
        vec!["reheader", "-P", "hdr.sam", "noeof.bam"],
        vec!["reheader", "-P", "hdr.sam", "short.bam"],
        vec!["reheader", "-P", "hdr.sam", "tiny.bam"],
        vec!["reheader", "hdr.sam", "in.bam", "-P"],
        vec!["reheader", "empty.txt", "in.bam", "-P"],
        // addreplacerg
        vec!["addreplacerg"],
        vec!["addreplacerg", "-h"],
        vec!["addreplacerg", "-r", "ID:x"],
        vec!["addreplacerg", "-r", "ID:x", "-R", "g1", "in.sam"],
        vec!["addreplacerg", "-r", "ID:x\\q", "in.sam"],
        vec!["addreplacerg", "-r", "ID:x\\n", "in.sam"],
        vec!["addreplacerg", "-r", "ID:x\\", "in.sam"],
        vec!["addreplacerg", "-r", "SM:x", "in.sam"],
        vec!["addreplacerg", "-m", "x", "in.sam"],
        vec!["addreplacerg", "-O", "sam", "missing.sam"],
        vec!["addreplacerg", "-O", "sam", "-r", "ID:x", "tiny.bam"],
        vec!["addreplacerg", "-O", "sam", "-r", "ID:x", "empty.txt"],
        vec![
            "addreplacerg",
            "-O",
            "sam",
            "-r",
            "ID:x",
            "-o",
            "o/x.sam",
            "in.sam",
        ],
        vec![
            "addreplacerg",
            "--no-PG",
            "-r",
            "ID:x",
            "--write-index",
            "-o",
            "o.bam",
            "in.sam",
        ],
        vec![
            "addreplacerg",
            "--no-PG",
            "-r",
            "ID:x",
            "--write-index",
            "in.sam",
        ],
        vec![
            "addreplacerg",
            "-O",
            "sam",
            "-r",
            "@RG\\tID:g2\\tSM:new",
            "-w",
            "-m",
            "orphan_only",
            "in.sam",
        ],
        // samples
        vec!["samples", "-Z"],
        vec!["samples", "-?"],
        vec!["samples", "-T", "L", "in.sam"],
        vec!["samples", "-X", "in.sam"],
        vec![
            "samples",
            "-i",
            "-X",
            "s.bam",
            "in.sam",
            "s.bam.bai",
            "none.bai",
        ],
        vec![
            "samples", "-h", "-i", "-f", "ref.fa", "s.bam", "in.sam", "in.bam",
        ],
        vec!["samples", "-f", "missing.fa", "in.sam"],
        vec!["samples", "-F", "missing.txt", "in.sam"],
        vec!["samples", "in.sam", "missing.bam", "in.bam"],
        vec!["samples", "-o", "o/x.txt", "in.sam"],
        vec!["samples", "tiny.bam"],
        // reset
        vec!["reset", "--no-RG", "--no-RG", "in.sam"],
        vec!["reset", "--no-PG", "--no-PG", "in.sam"],
        vec!["reset", "--reject-PG", "a", "--reject-PG", "b", "in.sam"],
        vec!["reset", "-o", "a", "-o", "b", "in.sam"],
        vec!["reset", "in.sam", "in.sam"],
        vec!["reset", "-x", "ABC", "in.sam"],
        vec!["reset", "--keep-tag", "N", "in.sam"],
        vec!["reset", "missing.sam"],
        vec!["reset", "-o", "o/x.sam", "in.sam"],
        vec!["reset", "-o", "o/x.sam", "missing.sam"],
        vec!["reset", "tiny.bam"],
        vec!["reset", "empty.txt"],
        vec!["reset", "-Z"],
        // collate
        vec!["collate"],
        vec!["collate", "in.sam"],
        vec!["collate", "-O", "-o", "x", "in.sam"],
        vec!["collate", "-n", "0", "-O", "in.sam"],
        vec!["collate", "-n", "5", "-Z", "in.sam"],
        vec!["collate", "-O", "missing.sam"],
        vec!["collate", "-O", "--no-PG", "tiny.bam", "p"],
        vec!["collate", "-O", "--no-PG", "empty.txt", "p"],
        vec!["collate", "--no-PG", "-o", "o/x.bam", "-T", "tp", "in.sam"],
        vec!["collate", "--no-PG", "-O", "-T", "o/tp", "in.sam"],
        vec![
            "collate",
            "-f",
            "-r",
            "2",
            "-n",
            "3",
            "--output-fmt",
            "sam",
            "-O",
            "big.sam",
        ],
        vec!["collate", "-n", "1", "--output-fmt", "sam", "-O", "big.bam"],
        vec![
            "collate",
            "--output-fmt",
            "sam",
            "-O",
            "-T",
            "tmpd3b/q",
            "-n",
            "400",
            "in.bam",
        ],
        // split
        vec!["split"],
        vec!["split", "-Z", "in.sam"],
        vec!["split", "in.sam", "in.sam"],
        vec!["split", "-M", "x", "in.sam"],
        vec!["split", "-M", "0", "in.sam"],
        vec!["split", "-M", "", "in.sam"],
        vec!["split", "-p", "21", "in.sam"],
        vec!["split", "-p", "-1", "in.sam"],
        vec!["split", "-f", "x%", "--output-fmt", "sam", "in.sam"],
        vec!["split", "-f", "x%q", "--output-fmt", "sam", "in.sam"],
        vec!["split", "missing.sam"],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-h",
            "hdr_bad.sam",
            "in.sam",
        ],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-h",
            "missing.sam",
            "in.sam",
        ],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-f",
            "same.sam",
            "in.sam",
        ],
        vec!["split", "--output-fmt", "sam", "-u", "in.sam", "in.sam"],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-f",
            "u.sam",
            "in.sam",
        ],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-f",
            "%*.%.",
            "in.sam",
        ],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-d",
            "XT",
            "-M",
            "2",
            "in.sam",
        ],
        vec!["split", "--output-fmt", "sam", "-d", "ZZ", "in.sam"],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-v",
            "-u",
            "u.sam",
            "tiny.bam",
        ],
        vec!["split", "--no-PG", "--write-index", "-u", "u.bam", "in.bam"],
        vec![
            "split",
            "--no-PG",
            "--write-index",
            "-u",
            "u.bam",
            "-f",
            "o/%#.bam",
            "in.bam",
        ],
        vec!["split", "--no-PG", "--write-index", "-u", "u.bam", "ss.sam"],
        vec![
            "split",
            "--output-fmt",
            "sam",
            "-u",
            "u.sam",
            "-h",
            "hdr_bad.sam",
            "ss.sam",
        ],
        vec![
            "split",
            "--no-PG",
            "--output-fmt",
            "sam",
            "-f",
            "o_%!.%.",
            "ssr.sam",
        ],
    ];
    for a in &cases {
        let keep = !a.contains(&"--no-PG")
            && !a
                .iter()
                .any(|x| x.ends_with(".bam") && !inputs.contains(&(*x).to_string()));
        c.expect_records = Some(nrec);
        c.d4_cat_first = (a[0] == "cat" && a.get(2) == Some(&"h_noeof.bam"))
            .then(|| "h_noeof.bam".to_string())
            .into_iter()
            .collect();
        let dirs: &[&str] = if a[0] == "collate" || a[0] == "reheader" {
            &[TMPD]
        } else {
            &[]
        };
        sm_case(
            &mut c,
            &dir,
            "edge 3b",
            &inputs,
            dirs,
            a,
            None,
            keep && a[0] != "cat" && a[0] != "reheader",
        );
    }
    // standard input: a BAM to cat, a file list to samples
    let stdin_cases: [(&[&str], &str); 4] = [
        (&["cat", "--no-PG", "-", "in.bam"], "in.bam"),
        (&["samples", "-i"], "list.txt"),
        (&["samples", "-i", "-X"], "xlist.txt"),
        (&["reset", "--no-PG"], "in.sam"),
    ];
    for (a, s) in stdin_cases {
        sm_case(
            &mut c,
            &dir,
            "edge 3b stdin",
            &inputs,
            &[],
            a,
            Some(s),
            false,
        );
    }
    // ledger D2: the @PG line of a BAM output, read back by the reference's `view -H`
    for a in [
        vec!["cat", "-o", "o.bam", "in.bam", "big.bam"],
        vec!["reheader", "hdr.sam", "in.bam"],
        vec!["collate", "-o", "o.bam", "in.sam"],
        vec!["split", "-u", "o.bam", "in.sam"],
        vec!["addreplacerg", "-r", "ID:q", "-o", "o.bam", "in.sam"],
        vec!["reset", "-o", "o.bam", "in.sam"],
    ] {
        let mut sides = Vec::new();
        for (exe, sub) in [(exe.clone(), "pgref"), (our_exe(), "pgours")] {
            let d = dir.join(sub);
            let _ = std::fs::remove_dir_all(&d);
            std::fs::create_dir_all(&d).expect("dir");
            for i in &inputs {
                std::fs::copy(dir.join(i), d.join(i)).expect("copy");
            }
            let tmpd = d.join(TMPD);
            std::fs::create_dir_all(&tmpd).expect("tmp");
            let r = run_in_env(
                &exe,
                &d,
                &a,
                &c.empty,
                StdinMode::File,
                &[("TMPDIR", TMPD), ("TMP", TMPD), ("TEMP", TMPD)],
            );
            if a[0] == "reheader" {
                std::fs::write(d.join("o.bam"), &r.1).expect("o");
            }
            let mut texts = Vec::new();
            let mut names: Vec<String> = std::fs::read_dir(&d)
                .expect("dir")
                .flatten()
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.ends_with(".bam") && !inputs.contains(n))
                .collect();
            names.sort();
            for f in &names {
                let v = run_in(
                    &c.exe,
                    &d,
                    &["view", "-H", "--no-PG", f],
                    &c.empty,
                    StdinMode::File,
                );
                texts.push((f.clone(), v.0, v.1));
            }
            sides.push((r.0, texts));
        }
        let norm = |t: &[(String, i32, Vec<u8>)], ours: bool| -> Vec<(String, i32, Vec<u8>)> {
            t.iter()
                .map(|(f, code, v)| (f.clone(), *code, pg_normalise(v, ours)))
                .collect()
        };
        let (r, o) = (&sides[0], &sides[1]);
        if r.0 != o.0 || norm(&r.1, false) != norm(&o.1, true) {
            c.fail(format!(
                "edge 3b @PG of BAM output [{}]: exit ref={} ours={}\n--- ref\n{:?}\n--- ours\n{:?}",
                a.join(" "),
                r.0,
                o.0,
                norm(&r.1, false),
                norm(&o.1, true)
            ));
        } else {
            c.hit("pg-of-bam-output-same");
        }
    }
    c.expect_records = None;
    finish3b(
        "phase3b_edge_cases_match_the_reference",
        0,
        &c,
        &[
            ("command", cases.len() as u64 + 4),
            ("usage", 8),
            ("d4-reference-crash", 4),
            ("d17-split-same-file", 4),
            ("d17-split-refused-output-is-the-input", 2),
            ("d17-split-refused-output-is-the-u-file", 1),
            ("d17-split-refused-format-gives-one-name", 1),
            ("d17-split-refused-sorted-claim-reopens-a-name", 1),
            ("d17-output-is-an-input", 7),
            ("pg-of-bam-output-same", 6),
            ("collate-temporary-files-kept-by-the-reference", 1),
            ("d4-cat-uninitialised-ebuf", 1),
            ("win32-isatty-errno", 1),
            ("d4-split-reference-crashed-in-cleanup", 1),
        ],
    );
}
