//! The differential harness shared by `differential_pileup.rs` and
//! `differential_edit.rs`: the reference binary and the built EXE run in a case
//! folder, the stderr comparison with the reference's getopt lines translated to glibc's
//! (ledger D3) and its strerror wordings to glibc's (D5), the seed, the stage counters.
//! Moved here unchanged from `differential_pileup.rs` (the command's option
//! table is now a parameter).
#![allow(
    dead_code,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::missing_panics_doc,
    clippy::must_use_candidate,
    clippy::map_unwrap_or
)]

pub mod cram;
pub mod threads;

use std::collections::BTreeMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::{Duration, Instant};

/// `REF_PATH` and `REF_CACHE` for a run: folders of the build tree that stay empty, so that
/// neither program looks a reference up anywhere.
pub fn no_references(c: &mut Command) {
    let base = Path::new(env!("CARGO_TARGET_TMPDIR")).join("no_references");
    for (var, name) in [("REF_PATH", "path"), ("REF_CACHE", "cache")] {
        let d = base.join(name);
        std::fs::create_dir_all(&d).expect("the empty reference folder");
        c.env(var, d);
    }
}

pub fn tmpdir(prefix: &str) -> tempfile::TempDir {
    // inside the build tree, not the user's %TEMP%
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp")
}

// ---------------------------------------------------------------- harness (copied)

pub fn samtools() -> PathBuf {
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
pub type Out = (i32, Vec<u8>, Vec<u8>);

pub fn crlf_to_lf(v: &[u8]) -> Vec<u8> {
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

/// The exit code [`finish`] gives a run it had to stop; no program ends with it.
pub const HUNG: i32 = -99;

/// Wait for `child` and take what it printed. A run with a thread option has two minutes:
/// samtools 1.25 never ends when its threaded reader opens a BAM cut inside its first block
/// (`index --threads=2 -c`, 60 of 60 runs), and a test without a limit then waits for ever.
/// A run stopped here gives [`HUNG`], so that it is equal to no other.
pub fn finish(mut child: Child, args: &[&str]) -> Out {
    if !args
        .iter()
        .any(|a| a.starts_with("-@") || a.starts_with("--thr"))
    {
        let mut o = child.wait_with_output().expect("wait");
        // (`depth -a` of a chromosome: 1.5 GB for each run, and as much again as room to grow)
        o.stdout.shrink_to_fit();
        return (o.status.code().unwrap_or(-1), o.stdout, o.stderr);
    }
    let mut so = child.stdout.take().expect("stdout");
    let mut se = child.stderr.take().expect("stderr");
    let to = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = so.read_to_end(&mut v);
        // (`depth -a` of a chromosome: 1.5 GB for each run, and as much again as room to grow)
        v.shrink_to_fit();
        v
    });
    let te = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = se.read_to_end(&mut v);
        v
    });
    let start = Instant::now();
    let code = loop {
        if let Some(s) = child.try_wait().expect("wait") {
            break s.code().unwrap_or(-1);
        }
        if start.elapsed() > Duration::from_secs(120) {
            let _ = child.kill();
            let _ = child.wait();
            break HUNG;
        }
        std::thread::sleep(Duration::from_millis(2));
    };
    (
        code,
        to.join().unwrap_or_default(),
        te.join().unwrap_or_default(),
    )
}

pub fn run_in(exe: &Path, dir: &Path, args: &[&str], stdin: Option<&Path>) -> Out {
    let once = |args: &[&str], t| Some(run_in_once(exe, dir, args, stdin, t));
    threads::twice(exe, Some(dir), args, &once).expect("a result")
}

fn run_in_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: Option<&Path>,
    threads: Option<u32>,
) -> Out {
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .env_remove("COLUMNS")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    no_references(&mut c);
    match stdin {
        Some(f) => c.stdin(std::fs::File::open(f).expect("stdin file")),
        None => c.stdin(Stdio::null()),
    };
    finish(c.spawn().expect("run"), args)
}

/// [`run_in`] with the file fed through a pipe (`pipe`) or redirected (seekable) when given.
pub fn run_in_stdin(exe: &Path, dir: &Path, args: &[&str], stdin: Option<(&Path, bool)>) -> Out {
    let Some((f, true)) = stdin else {
        return run_in(exe, dir, args, stdin.map(|(f, _)| f));
    };
    let once = |args: &[&str], t| Some(run_piped_once(exe, dir, args, f, t));
    threads::twice(exe, Some(dir), args, &once).expect("a result")
}

fn run_piped_once(exe: &Path, dir: &Path, args: &[&str], f: &Path, threads: Option<u32>) -> Out {
    let data = std::fs::read(f).expect("stdin file");
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .env_remove("COLUMNS")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    no_references(&mut c);
    let mut child = c.spawn().expect("spawn");
    let mut w = child.stdin.take().expect("stdin");
    // a writer thread, so that a program that does not read all of it cannot block us
    let t = std::thread::spawn(move || {
        use std::io::Write;
        let _ = w.write_all(&data);
    });
    let o = finish(child, args);
    let _ = t.join();
    o
}

// ---------------------------------------------------------------- ledger D17: a clip counts bases
//
// `fixmate`, `view -z` and `checksum -z` clip a read at the end of its contig, and samtools
// 1.25 counts the deleted and skipped positions of the clipped part as bases: the CIGAR no
// longer fits the read. The port counts bases only. Such a case is compared in two steps: the
// port must give the same for the input as it is and for the input clipped here beforehand,
// and that second input is then a case like any other, which samtools clips no more.

/// Whether these arguments clip reads at the end of their contig (`FIX_CIGAR` of the last
/// `-z` / `--sanitize`; `by_default` without one).
pub fn clips(args: &[&str], by_default: bool) -> bool {
    let mut on = by_default;
    for (i, a) in args.iter().enumerate() {
        let v = if *a == "-z" || *a == "--sanitize" {
            args.get(i + 1).copied().unwrap_or("")
        } else if let Some(v) = a.strip_prefix("--sanitize=") {
            v
        } else {
            continue;
        };
        on = false;
        for k in v.split(',') {
            if k.starts_with("none") || k.starts_with("off") {
                on = false;
            } else if k.starts_with("all")
                || k.starts_with('*')
                || k.starts_with("on")
                || (k.starts_with("cigar") && !k.starts_with("cigarx"))
            {
                on = true;
            }
        }
    }
    on
}

/// The SAM `text` with every read clipped at its contig's end that samtools 1.25 would clip
/// wrong; `None` when it holds no such read.
pub fn clipped_sam(text: &str) -> Option<String> {
    let mut lens: BTreeMap<&str, i64> = BTreeMap::new();
    let mut out = String::with_capacity(text.len());
    let mut changed = false;
    for line in text.split_inclusive('\n') {
        if line.starts_with("@SQ\t") {
            let field = |k: &str| line.trim_end().split('\t').find_map(|x| x.strip_prefix(k));
            if let (Some(n), Some(l)) = (field("SN:"), field("LN:"))
                && let Ok(l) = l.parse()
            {
                lens.entry(n).or_insert(l);
            }
        }
        let new = if line.starts_with('@') {
            None
        } else {
            clipped_line(line, &lens)
        };
        changed |= new.is_some();
        out.push_str(new.as_deref().unwrap_or(line));
    }
    changed.then_some(out)
}

fn clipped_line(line: &str, lens: &BTreeMap<&str, i64>) -> Option<String> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 || f[1].parse::<u32>().ok()? & 4 != 0 {
        return None;
    }
    let end = *lens.get(f[2])?;
    let mut at = f[3].parse::<i64>().ok()? - 1;
    if at < 0 {
        return None;
    }
    let mut ops: Vec<(i64, char)> = Vec::new();
    let mut n = 0i64;
    for ch in f[5].chars() {
        if let Some(d) = ch.to_digit(10) {
            n = n * 10 + i64::from(d);
        } else {
            ops.push((n, ch));
            n = 0;
        }
    }
    let bases = |ch: char| "MIS=X".contains(ch);
    for (i, &(n, ch)) in ops.iter().enumerate() {
        if !"MDN=X".contains(ch) {
            continue;
        }
        if at + n <= end {
            at += n;
            continue;
        }
        // (a read that starts at the end, or has an operation start there, is made unmapped)
        if at >= end {
            return None;
        }
        let over = at + n - end;
        let mut tail = vec![(over, ch)];
        tail.extend(ops[i + 1..].iter().filter(|o| o.1 != 'H'));
        if tail.iter().all(|&(n, c)| n == 0 || bases(c)) {
            return None;
        }
        let clip: i64 = tail.iter().filter(|o| bases(o.1)).map(|o| o.0).sum();
        let mut new = ops[..i].to_vec();
        new.push((n - over, ch));
        if clip > 0 {
            new.push((clip, 'S'));
        }
        new.extend(ops[i + 1..].iter().filter(|o| o.1 == 'H'));
        let new: Vec<String> = new.iter().map(|(n, c)| format!("{n}{c}")).collect();
        let cigar = new.concat();
        let mut g: Vec<&str> = f.clone();
        g[5] = &cigar;
        return Some(g.join("\t"));
    }
    None
}

/// The files of a case (by name) with [`clipped_sam`] done to the SAM, BAM and SAM.gz among
/// them (through the reference), and their indexes made again; `None` when nothing changes.
pub fn clipped_files(
    reference: &Path,
    files: &BTreeMap<String, Vec<u8>>,
) -> Option<BTreeMap<String, Vec<u8>>> {
    let t = tmpdir("clip");
    let d = t.path();
    let mut out = files.clone();
    let mut changed = false;
    for (name, v) in files {
        let format = if name.ends_with(".sam") {
            "sam"
        } else if name.ends_with(".bam") {
            "bam"
        } else if name.ends_with(".sam.gz") {
            "sam.gz"
        } else {
            continue;
        };
        std::fs::write(d.join(name), v).expect("write");
        let text = if format == "sam" {
            v.clone()
        } else {
            let r = run_in(reference, d, &["view", "-h", "--no-PG", name], None);
            if r.0 != 0 {
                continue;
            }
            crlf_to_lf(&r.1)
        };
        let Some(new) = String::from_utf8(text).ok().and_then(|x| clipped_sam(&x)) else {
            continue;
        };
        std::fs::write(d.join("clipped.txt"), &new).expect("write");
        if format == "sam" {
            std::fs::write(d.join(name), new).expect("write");
        } else {
            let to = ["-O", format, "-o", name];
            let a: Vec<&str> = ["view", "-h", "--no-PG", "clipped.txt"]
                .into_iter()
                .chain(to)
                .collect();
            if run_in(reference, d, &a, None).0 != 0 {
                continue;
            }
        }
        changed = true;
        out.insert(name.clone(), std::fs::read(d.join(name)).expect("read"));
        for ext in ["bai", "csi"] {
            let ix = format!("{name}.{ext}");
            if let Some(old) = files.get(&ix) {
                // (a CSI may stand under the name of a BAI)
                let bai = old.starts_with(b"BAI\x01");
                let kind = if bai { "-b" } else { "-c" };
                if run_in(reference, d, &["index", kind, name, &ix], None).0 == 0 {
                    out.insert(ix.clone(), std::fs::read(d.join(&ix)).expect("read"));
                }
            }
        }
    }
    changed.then_some(out)
}

pub fn our_exe() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
}

pub fn lines(v: &[u8]) -> Vec<&[u8]> {
    let mut l: Vec<&[u8]> = v.split(|&c| c == b'\n').collect();
    if l.last().is_some_and(|x| x.is_empty()) {
        l.pop();
    }
    l
}

/// (name, has_arg, val) of a long option.
pub type LongOpt = (&'static str, u8, i32);

/// The long-option table of a command, for the getopt translation (`None`: no table).
pub type Table = fn(&str) -> Option<Vec<LongOpt>>;

pub fn global_lopts(o: [u8; 6]) -> Vec<LongOpt> {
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

pub fn glibc_lookup(t: &[LongOpt], typed: &str) -> Result<Option<&'static str>, Vec<&'static str>> {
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

pub fn glibc_for_mingw(
    line: &[u8],
    args: &[&str],
    long_options: Table,
) -> Option<Result<String, String>> {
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
    Some(translate_getopt(prog, k, &x, args, long_options).map_err(|e| format!("{s:?}: {e}")))
}

pub fn translate_getopt(
    prog: &str,
    k: usize,
    x: &str,
    args: &[&str],
    long_options: Table,
) -> Result<String, String> {
    let cmd = args.first().copied().unwrap_or("");
    let table = long_options(cmd);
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
        args.iter()
            .skip(1)
            .any(|a| a.starts_with('-') && !a.starts_with("--") && a[1..].contains(ch))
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
            let long = args.iter().any(|a| a.strip_prefix("--") == Some(x));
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

/// The strerror texts of the Windows reference that glibc words differently (ledger D5).
pub fn linux_strerror(e: &[u8]) -> Vec<u8> {
    const WORDING: [(&[u8], &[u8]); 3] = [
        (b": Result too large", b": Numerical result out of range"),
        (b": Invalid seek", b": Illegal seek"),
        (b": Not enough space", b": Cannot allocate memory"),
    ];
    let mut out = Vec::with_capacity(e.len());
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        match WORDING
            .iter()
            .find_map(|&(win, linux)| body.strip_suffix(win).map(|head| (head, linux)))
        {
            Some((head, linux)) => {
                out.extend_from_slice(head);
                out.extend_from_slice(linux);
                out.extend_from_slice(&l[body.len()..]);
            }
            None => out.extend_from_slice(l),
        }
    }
    out
}

pub fn compare_stderr(
    r: &[u8],
    o: &[u8],
    args: &[&str],
    long_options: Table,
) -> Result<(), String> {
    let r = linux_strerror(r);
    let (rl, ol) = (lines(&r), lines(o));
    let mut want: Vec<Vec<u8>> = Vec::with_capacity(rl.len());
    let mut untranslated = Vec::new();
    for l in rl {
        match glibc_for_mingw(l, args, long_options) {
            None => want.push(l.to_vec()),
            Some(Ok(g)) => want.push(g.into_bytes()),
            Some(Err(e)) => {
                untranslated.push(e);
                want.push(l.to_vec());
            }
        }
    }
    let ends = |v: &[u8]| v.is_empty() || v.ends_with(b"\n");
    if !untranslated.is_empty() || want.iter().map(Vec::as_slice).ne(ol) || ends(&r) != ends(o) {
        return Err(format!(
            "stderr differs (untranslatable: {untranslated:?})\n--- ref (translated)\n{}--- ours\n{}",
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

/// SplitMix64 (copied).
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    pub fn chance(&mut self, pct: u64) -> bool {
        self.below(100) < pct
    }
    pub fn pick<'a>(&mut self, v: &[&'a str]) -> &'a str {
        v[self.below(v.len() as u64) as usize]
    }
}

pub fn seed() -> u64 {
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

pub fn iters() -> u64 {
    std::env::var("OPAQS_DIFF_ITERS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(200)
}

/// The minimum for a stage reached by chance (copied).
pub fn by_chance(expected: u64) -> u64 {
    if expected == 0 {
        0
    } else {
        (expected / 3)
            .min(expected.saturating_sub(4 * expected.isqrt()))
            .max(1)
    }
}

pub fn kept(dir: &Path) {
    pub fn copy(from: &Path, to: &Path) {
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

// ---------------------------------------------------------------- the case runner

pub struct Check {
    pub reference: PathBuf,
    pub ours: PathBuf,
    pub fails: Vec<String>,
    pub stages: BTreeMap<&'static str, u64>,
}

impl Check {
    pub fn new() -> Self {
        Self {
            reference: samtools(),
            ours: our_exe(),
            fails: Vec::new(),
            stages: BTreeMap::new(),
        }
    }
    pub fn hit(&mut self, s: &'static str) {
        *self.stages.entry(s).or_insert(0) += 1;
    }
    pub fn fail(&mut self, m: String) {
        println!("FAIL: {m}");
        self.fails.push(m);
    }
    /// The reference binary, for making inputs.
    pub fn make(&self, dir: &Path, args: &[&str]) {
        let o = run_in(&self.reference, dir, args, None);
        assert_eq!(o.0, 0, "{args:?}: {}", String::from_utf8_lossy(&o.2));
    }
    pub fn finish(&self, name: &str, seed: u64, mins: &[(&str, u64)]) {
        println!("{name} (seed {seed}) stages reached: {:?}", self.stages);
        for (stage, min) in mins {
            let got = self.stages.get(stage).copied().unwrap_or(0);
            if got < min * 2 {
                println!(
                    "{name} (seed {seed}) margin: stage '{stage}' reached {got}, minimum {min}"
                );
            }
            assert!(
                got >= *min,
                "{name} (seed {seed}): stage '{stage}' reached {got} times, expected at least {min}"
            );
        }
        assert!(
            self.fails.is_empty(),
            "{name} (seed {seed}): {} of the cases differ",
            self.fails.len()
        );
    }
}
