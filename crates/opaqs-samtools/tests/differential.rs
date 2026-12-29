//! Differential tests against the reference samtools binary.
//!
//! Run: set `OPAQS_SAMTOOLS` to the folder holding `samtools.exe` (samtools 1.25 exactly),
//! then `cargo test -p opaqs-samtools --test differential -- --ignored --nocapture`.
//! `OPAQS_DIFF_ITERS` (default 300) and `OPAQS_DIFF_SEED` (default: from the clock) repeat a
//! run; the seed is printed, and a failing case is kept on disk and its path printed.
//!
//! Compared for every command: exit status, stdout bytes and the whole stderr. The reference
//! writes stderr in text mode, so its CR/LF becomes LF (on the reference side only). The
//! only stderr lines left out are listed in [`compare_stderr`], each with its reason.
//!
//! * every upstream `*.sam`: the reference's `view -h --no-PG` against our reading of the
//!   file, of the reference's BAM of it, and the reference's reading of our BAM;
//!   `flagstat` (3 formats), `idxstats` (SAM, and BAM with the reference's index),
//!   `quickcheck`, `head` with random `-h`/`-n`;
//! * random SAM files mixing valid and malformed lines through the same commands;
//! * random coordinate-sorted multi-contig files through every `idxstats` path;
//! * damaged and compressed inputs; non-sequence inputs (quickcheck bit 4);
//! * `flagstat` percentages at exact ties; the options layer.
//!
//! No case is skipped silently: every stage a case reaches is counted, the counts are
//! printed, and each test asserts a minimum for them.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::format_push_string,
    clippy::map_unwrap_or,
    clippy::let_and_return,
    clippy::manual_string_new,
    clippy::useless_format,
    clippy::many_single_char_names,
    clippy::case_sensitive_file_extension_comparisons
)]

mod diff_harness;

use diff_harness::{clipped_files, clips, finish, threads};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{HtsFile, HtsWriter, OutFormat};
use opaqs_hts::log::Log;
use opaqs_hts::record::Bam1;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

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

/// How a program's standard input is given: redirected from the file (seekable), or the
/// file's bytes fed through a pipe.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StdinMode {
    File,
    Pipe,
}

/// Run `exe ARGS` with `stdin` given as `mode`: (exit, stdout, stderr).
fn run_exe(exe: &Path, args: &[&str], stdin: &Path, mode: StdinMode) -> Out {
    let once = |args: &[&str], t| Some(run_exe_once(exe, args, stdin, mode, t));
    threads::twice(exe, None, args, &once).expect("a result")
}

fn run_exe_once(
    exe: &Path,
    args: &[&str],
    stdin: &Path,
    mode: StdinMode,
    threads: Option<u32>,
) -> Out {
    use std::io::Write as _;
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args).env_remove("POSIXLY_CORRECT");
    c.stdout(Stdio::piped()).stderr(Stdio::piped());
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
            // the program may stop reading early: a failed write is not an error here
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

/// The reference with `stdin` redirected from a file (stderr: CR/LF -> LF).
fn reference(exe: &Path, args: &[&str], stdin: &Path) -> Out {
    reference_mode(exe, args, stdin, StdinMode::File)
}

/// The reference with `stdin` given as `mode` (stderr: CR/LF -> LF).
///
/// samtools 1.25 allocates from counts it reads in a damaged index (ledger D15). Whether that
/// succeeds is up to the memory the PC has left: such a run is repeated, a few seconds apart.
fn reference_mode(exe: &Path, args: &[&str], stdin: &Path, mode: StdinMode) -> Out {
    let mut left = 10;
    loop {
        let (c, o, e) = run_exe(exe, args, stdin, mode);
        if left == 0 || !String::from_utf8_lossy(&e).contains(": Not enough space") {
            return (c, o, crlf_to_lf(&e));
        }
        left -= 1;
        std::thread::sleep(std::time::Duration::from_secs(6));
    }
}

/// This port's built EXE (so that `main.rs` is compared too: argv, the stdin handle, the
/// stdout buffer, the final flush and the exit status).
fn our_exe() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
}

/// This port, with `stdin` given as `mode`.
fn ours(args: &[&str], stdin: &Path, mode: StdinMode) -> Out {
    run_exe(&our_exe(), args, stdin, mode)
}

fn lines(v: &[u8]) -> Vec<&[u8]> {
    let mut l: Vec<&[u8]> = v.split(|&c| c == b'\n').collect();
    if l.last().is_some_and(|x| x.is_empty()) {
        l.pop();
    }
    l
}

/// One entry of a C `struct option` table: name, `has_arg` (0 no, 1 required, 2
/// optional) and `val` (the `flag` pointer is NULL in every table here).
type LongOpt = (&'static str, u8, i32);

/// `SAM_OPT_GLOBAL_OPTIONS(o1..o6)` of sam_opts.h; `SAM_OPT_VAL(v, d)` is `'?'` for `'-'`,
/// else `v`, else `d` (the enum starts at `CHAR_MAX + 1`).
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

/// The long-option table of each sub-command whose getopt reports its own errors (copied
/// from the C sources: bam_index.c, bam_stat.c, sam_view.c `main_head`, dict.c, faidx.c).
/// `view` sets `opterr = 0`; `quickcheck` has no long options.
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    let c = |x: u8| i32::from(x);
    Some(match cmd {
        "index" => {
            let mut v = global_lopts(*b"-----@");
            v.extend([
                ("output", 1, c(b'o')),
                ("bai", 0, c(b'b')),
                ("csi", 0, c(b'c')),
                ("min-shift", 1, c(b'm')),
            ]);
            v
        }
        "idxstats" => global_lopts(*b"-\0---@"),
        "flagstat" => global_lopts(*b"-\0O--@"),
        "head" => {
            let mut v = global_lopts(*b"-\0--T@");
            v.extend([("headers", 1, c(b'h')), ("records", 1, c(b'n'))]);
            v
        }
        "dict" => vec![
            ("help", 0, c(b'h')),
            ("no-header", 0, c(b'H')),
            ("alias", 0, c(b'A')),
            ("alt", 1, c(b'l')),
            ("alternative-name", 0, c(b'A')),
            ("assembly", 1, c(b'a')),
            ("species", 1, c(b's')),
            ("uri", 1, c(b'u')),
            ("output", 1, c(b'o')),
        ],
        "faidx" | "fqidx" => {
            let mut v = global_lopts(*b"---\0-@");
            v.extend([
                ("output", 1, c(b'o')),
                ("help", 0, c(b'h')),
                ("length", 1, c(b'n')),
                ("continue", 0, c(b'c')),
                ("region-file", 1, c(b'r')),
                ("fastq", 0, c(b'f')),
                ("reverse-complement", 0, c(b'i')),
                ("mark-strand", 1, 1000),
                ("fai-idx", 1, 1001),
                ("gzi-idx", 1, 1002),
            ]);
            v
        }
        "quickcheck" => Vec::new(),
        _ => return None,
    })
}

/// glibc `process_long_option`'s lookup of the typed name `typed` (before any `=`): the
/// exact match, else the first abbreviation; `Err(possibilities)` when a later
/// abbreviation differs from the first in `has_arg` or `val` (from knowledge of glibc
/// getopt.c; mingw-w64's BSD getopt_long uses the same ambiguity rule).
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

/// The glibc line (ledger D3) for a diagnostic of the reference's getopt (mingw-w64's BSD
/// getopt_long: `unknown option -- X`, `option requires an argument -- X`, `ambiguous option
/// -- X`, `option doesn't take an argument -- X`), program name and option included.
/// `None`: not a getopt line. `Some(Err)`: a getopt line that cannot be translated; the
/// comparison fails on it.
fn glibc_for_mingw(line: &[u8], args: &[&str]) -> Option<Result<String, String>> {
    let s = String::from_utf8_lossy(line).into_owned();
    // samtools' own messages ("samtools view: ...") are not getopt's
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
    // plain getopt (no long options, as quickcheck): "--verbose" is a cluster "-verbose"
    let long_cmd = table.as_ref().is_none_or(|t| !t.is_empty());
    // where the option came from: a long "--x..." argument, or a cluster of short options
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
        // unknown: a long one is printed whole (with any "=value"), a short one is a char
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
        // a missing argument: glibc names a long option in full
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
        // ambiguous: glibc prints the whole argument and the possibilities in table order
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

/// G7: every mingw getopt form becomes the exact glibc line (wrong program name or option
/// character fails), and a line that cannot be translated fails the comparison.
#[test]
fn getopt_lines_are_translated_exactly() {
    let ok = |r: &str, o: &str, a: &[&str]| compare_stderr(r.as_bytes(), o.as_bytes(), a);
    let a = ["faidx", "-Y", "x"];
    assert!(
        ok(
            "faidx: unknown option -- Y\nUsage\n",
            "faidx: invalid option -- 'Y'\nUsage\n",
            &a
        )
        .is_ok()
    );
    assert!(
        ok(
            "faidx: unknown option -- Y\n",
            "faidx: invalid option -- 'Z'\n",
            &a
        )
        .is_err()
    );
    assert!(
        ok(
            "faidx: unknown option -- Y\n",
            "fqidx: invalid option -- 'Y'\n",
            &a
        )
        .is_err()
    );
    let a = ["faidx", "--zzz=1", "x"];
    assert!(
        ok(
            "faidx: unknown option -- zzz=1\n",
            "faidx: unrecognized option '--zzz=1'\n",
            &a
        )
        .is_ok()
    );
    let a = ["faidx", "x", "--len"];
    assert!(
        ok(
            "faidx: option requires an argument -- len\n",
            "faidx: option '--length' requires an argument\n",
            &a
        )
        .is_ok()
    );
    let a = ["faidx", "x", "-o"];
    assert!(
        ok(
            "faidx: option requires an argument -- o\n",
            "faidx: option requires an argument -- 'o'\n",
            &a
        )
        .is_ok()
    );
    let a = ["dict", "--alias=1", "x"];
    assert!(
        ok(
            "dict: option doesn't take an argument -- alias\n",
            "dict: option '--alias' doesn't allow an argument\n",
            &a
        )
        .is_ok()
    );
    let a = ["dict", "--al=3", "x"];
    assert!(
        ok(
            "dict: ambiguous option -- al\n",
            "dict: option '--al=3' is ambiguous; possibilities: '--alias' '--alt'\n",
            &a
        )
        .is_ok()
    );
    // no table for the command, and a form that cannot be placed: fail loudly
    assert!(
        ok(
            "x: option requires an argument -- len\n",
            "x: option '--len' requires an argument\n",
            &["nosuch", "--len"]
        )
        .is_err()
    );
    assert!(
        ok(
            "faidx: unknown option -- q\n",
            "faidx: invalid option -- 'q'\n",
            &["faidx", "-q", "--q"]
        )
        .is_err()
    );
    // plain getopt (quickcheck): "--verbose" is the cluster "-verbose", first option '-'
    let a = ["quickcheck", "--verbose", "x"];
    assert!(
        ok(
            "quickcheck: unknown option -- -\n",
            "quickcheck: invalid option -- '-'\n",
            &a
        )
        .is_ok()
    );
}

/// The lines `ol` of the port without what it says about a damaged index (`idxstats`): the
/// refusal, and where the reference `r` loads that index, the two lines of the slow way the
/// port takes then (the counts it prints are compared as ever).
fn without_damaged_index<'a>(r: &[u8], ol: Vec<&'a [u8]>, args: &[&str]) -> Vec<&'a [u8]> {
    let refusal = |l: &[u8]| {
        l.starts_with(b"[E::idx_read] The index is damaged: ")
            && l.ends_with(b"which no index of this kind can have. Make it again with 'index'")
    };
    if args.first() != Some(&"idxstats") || !ol.iter().any(|l| refusal(l)) {
        return ol;
    }
    let slow = |l: &[u8]| {
        l.starts_with(b"[E::hts_idx_load3] Could not load local index file '")
            || (l.starts_with(b"samtools idxstats: fail to load index for \"")
                && l.ends_with(b"\", reverting to slow method"))
    };
    let loads = !lines(r).into_iter().any(slow);
    ol.into_iter()
        .filter(|l| !(refusal(l) || (loads && slow(l))))
        .collect()
}

/// The whole stderr must match, line for line and byte for byte. The reference's getopt
/// lines (mingw-w64 wording) are first translated into the glibc lines this port must
/// print (ledger D3, [`glibc_for_mingw`], with the arguments `args` of the run); a getopt
/// line that cannot be translated fails the comparison.
///
/// `idxstats` of a damaged index the port refuses and samtools takes as it is (ledger D17 (an)):
/// see [`without_damaged_index`].
///
/// Nothing else is excluded; a platform difference of the Windows reference (strerror
/// wording, C `long` width, `_WIN32` branches) is reported as a mismatch so that it is seen.
fn compare_stderr(r: &[u8], o: &[u8], args: &[&str]) -> Result<(), String> {
    let (rl, ol) = (lines(r), without_damaged_index(r, lines(o), args));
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

/// htslib's own diagnostics only: for [`our_view`], a test helper standing in for
/// `samtools view` (not ported yet), whose own messages it does not reproduce.
fn htslib_lines(s: &[u8]) -> Vec<&[u8]> {
    lines(s)
        .into_iter()
        .filter(|l| l.starts_with(b"[E::") || l.starts_with(b"[W::"))
        .collect()
}

/// `samtools view -h --no-PG FILE` as this port would print it (header + records, exit 1
/// and the records read so far when reading fails).
fn our_view(path: &Path) -> Out {
    let mut err = Vec::new();
    let mut out = Vec::new();
    let mut code = 0;
    {
        let mut log = Log::new(&mut err);
        match HtsFile::open(&path.to_string_lossy(), None, None, &mut log) {
            Err(_) => code = 1,
            Ok(mut fp) => match fp.hdr_read(&mut log) {
                Err(_) => code = 1,
                Ok(mut h) => {
                    let mut w = HtsWriter::new(Box::new(&mut out), OutFormat::Sam);
                    if w.hdr_write(&h).is_err() {
                        code = 1;
                    } else {
                        let mut b = Bam1::default();
                        loop {
                            let r = fp.read1(&mut h, &mut b, &mut log);
                            if r < 0 {
                                if r < -1 {
                                    code = 1;
                                }
                                break;
                            }
                            if w.write1(&h, &b, &mut log).is_err() {
                                code = 1;
                                break;
                            }
                        }
                    }
                    let _ = w.close();
                }
            },
        }
    }
    (code, out, err)
}

/// Our BAM of a file: `Err(why)` when we cannot read or write it.
fn our_bam(path: &Path, dest: &Path) -> Result<(), String> {
    let mut err = Vec::new();
    let r = (|| {
        let mut log = Log::new(&mut err);
        let mut fp =
            HtsFile::open(&path.to_string_lossy(), None, None, &mut log).map_err(|_| "open")?;
        let mut h: SamHdr = fp.hdr_read(&mut log).map_err(|_| "header")?;
        let mut buf = Vec::new();
        {
            let mut w = HtsWriter::new(Box::new(&mut buf), OutFormat::Bam(-1));
            w.hdr_write(&h).map_err(|_| "write header")?;
            let mut b = Bam1::default();
            loop {
                let r = fp.read1(&mut h, &mut b, &mut log);
                if r < -1 {
                    return Err("read");
                }
                if r < 0 {
                    break;
                }
                w.write1(&h, &b, &mut log).map_err(|_| "write record")?;
            }
            w.close().map_err(|_| "close")?;
        }
        std::fs::write(dest, buf).map_err(|_| "save")
    })();
    r.map_err(|stage| format!("{stage}: {}", String::from_utf8_lossy(&err)))
}

/// Is `b` a BGZF file shorter than the 28-byte EOF block? (Every block that holds data is
/// longer than 28 bytes, so such a file is always truncated.)
fn is_short_bgzf(b: &[u8]) -> bool {
    (18..28).contains(&b.len()) && b[..4] == [0x1f, 0x8b, 0x08, 0x04] && &b[12..16] == b"BC\x02\x00"
}

/// Does the first (truncated) block inflate to the BAM magic, so that `hts_detect_format2`
/// calls it BAM? Inflated here with flate2 directly, not with the port's code.
fn short_bgzf_is_bam(b: &[u8]) -> bool {
    let mut d = flate2::Decompress::new(false);
    let mut out = vec![0u8; 64];
    let _ = d.decompress(&b[18..], &mut out, flate2::FlushDecompress::Sync);
    let n = d.total_out() as usize;
    out[..n].starts_with(b"BAM\x01")
}

/// The one platform effect of the Windows reference this file accounts for:
/// `bgzf_check_EOF_common` maps `EINVAL` from `lseek(-28, SEEK_END)` (a BGZF file shorter
/// than 28 bytes) to 2 ("not seekable") under `#ifdef _WIN32` and to 0 ("no EOF block")
/// elsewhere; this port follows Linux. Given the reference's result for a command whose
/// input is such a file (`target`, a file operand or the redirected stdin), return what the
/// Linux build prints:
/// * `quickcheck` (hts_verbose 0): exit bit 16 added; the Linux EOF line replaces the
///   `-vvv` "not seekable" line, or comes after the header lines and before "did not close
///   cleanly"; with `-v` the name is listed on stdout;
/// * any other command on a file detected as BAM: `bam_hdr_read`'s
///   "[W::bam_hdr_read] EOF marker is absent" warning first;
/// * anything else: unchanged.
fn linux_for_short_bgzf(args: &[&str], r: &Out, target: &Path) -> Option<Out> {
    let b = std::fs::read(target).ok()?;
    if !is_short_bgzf(&b) {
        return None;
    }
    let err = String::from_utf8_lossy(&r.2).into_owned();
    if args.first() == Some(&"quickcheck") {
        if args.iter().any(|a| a.starts_with("-q")) || r.0 & 16 != 0 {
            return None;
        }
        let f = *args.last()?;
        let win = format!("{f} cannot be checked for EOF block as it is not seekable.\n");
        let linux = format!("{f} was missing EOF block when one should be present.\n");
        let close = format!("{f} did not close cleanly.\n");
        let err = if err.contains(&win) {
            err.replace(&win, &linux)
        } else if let Some(at) = err.find(&close) {
            format!("{}{linux}{}", &err[..at], &err[at..])
        } else {
            format!("{err}{linux}")
        };
        let mut out = r.1.clone();
        if out.is_empty() && args.iter().any(|a| a.starts_with("-v")) {
            out = format!("{f}\n").into_bytes();
        }
        return Some((r.0 | 16, out, err.into_bytes()));
    }
    if !short_bgzf_is_bam(&b) {
        return None;
    }
    let warn = "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated\n";
    Some((r.0, r.1.clone(), format!("{warn}{err}").into_bytes()))
}

/// The other platform effect accounted for: a crypt4gh container. The Windows reference was
/// built without plug-ins, so its `crypt4gh_needed` message has one more line ("You also
/// need to rebuild HTSlib with plug-ins enabled."), and its C runtime has no text for
/// `EPROTONOSUPPORT` ("Unknown error"). A Linux release build (`--enable-plugins`, glibc)
/// prints neither: that line is dropped and "Unknown error" at the end of the open-failure
/// lines becomes "Protocol not supported". Only when the `crypt4gh_needed` message is there.
fn linux_for_crypt4gh(r: &Out) -> Option<Out> {
    let e = String::from_utf8_lossy(&r.2).into_owned();
    if !e.contains("[E::crypt4gh_needed] Accessing \"") {
        return None;
    }
    let mut o = String::new();
    for l in e.split_inclusive('\n') {
        if l == "You also need to rebuild HTSlib with plug-ins enabled.\n" {
            continue;
        }
        let body = l.strip_suffix('\n').unwrap_or(l);
        let nl = if l.ends_with('\n') { "\n" } else { "" };
        match body.strip_suffix(": Unknown error") {
            Some(head)
                if head.starts_with("[E::hts_open_format] Failed to open file ")
                    || head.starts_with("samtools ") =>
            {
                o.push_str(head);
                o.push_str(": Protocol not supported");
                o.push_str(nl);
            }
            _ => o.push_str(l),
        }
    }
    Some((r.0, r.1.clone(), o.into_bytes()))
}

/// How many references does this (possibly damaged) index file hold, as `hts_idx_load`
/// reads it? BAI: the int32 after the magic. CSI (BGZF): the int32 after `l_aux` bytes of
/// auxiliary data. `None` for any other magic, a short file or a negative count.
fn index_refs(file: &[u8]) -> Option<usize> {
    let raw = if file.starts_with(&[0x1f, 0x8b]) {
        gunzip_all(file)
    } else {
        file.to_vec()
    };
    let i32_at = |at: usize| {
        let b = raw.get(at..at.checked_add(4)?)?;
        Some(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    };
    let n = match raw.get(..4)? {
        b"BAI\x01" => i32_at(4)?,
        b"CSI\x01" => i32_at(16usize.checked_add(usize::try_from(i32_at(12)?).ok()?)?)?,
        _ => return None,
    };
    usize::try_from(n).ok()
}

/// Ledger D6: `idxstats` through an index that holds fewer references than the header.
/// `hts_idx_get_stat` returns -1 for the others without setting its results and samtools
/// prints the uninitialised variables; the port prints `0 0`. Given the reference's result
/// and the number of references in the index, return what the port must print: columns 3
/// and 4 become 0 on the lines of the references the index does not hold (never on the
/// last line, `*`). Only for the index path (exit 0, no "reverting to slow method"), and
/// only when a line changes.
fn d6_expected(args: &[&str], r: &Out, idx_refs: usize) -> Option<Out> {
    let slow = b"reverting to slow method";
    if args.first() != Some(&"idxstats") || r.0 != 0 || r.2.windows(slow.len()).any(|w| w == slow) {
        return None;
    }
    let text = std::str::from_utf8(&r.1).ok()?;
    let n_lines = text.lines().count();
    let mut out = String::new();
    let mut changed = false;
    for (i, l) in text.split_inclusive('\n').enumerate() {
        let f: Vec<&str> = l.strip_suffix('\n')?.split('\t').collect();
        if i >= idx_refs && i + 1 < n_lines && f.len() == 4 {
            let new = format!("{}\t{}\t0\t0\n", f[0], f[1]);
            changed |= new != l;
            out.push_str(&new);
        } else {
            out.push_str(l);
        }
    }
    changed.then(|| (r.0, out.into_bytes(), r.2.clone()))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Cmp<'x> {
    /// exit, stdout and the whole stderr ([`compare_stderr`]); the arguments of the run
    /// (to translate the reference's getopt lines).
    All(&'x [&'x str]),
    /// exit, stdout and htslib's lines: [`our_view`] against `samtools view`.
    ViewHelper,
    /// exit and stdout: the same records read from two different inputs.
    StdoutOnly,
}

struct Check<'a> {
    exe: &'a Path,
    /// An empty file: the stdin of every command not given one.
    empty: PathBuf,
    fails: Vec<String>,
    /// Stage -> number of times reached.
    stages: BTreeMap<&'static str, u64>,
    /// Alternates the way stdin is given (both programs always get it the same way).
    flip: bool,
    /// Set by a test that hands `idxstats` a damaged index: the number of references that
    /// index holds ([`index_refs`]), for the D6 mapping ([`d6_expected`]).
    idx_refs: Option<usize>,
}

impl<'a> Check<'a> {
    fn new(exe: &'a Path, dir: &Path) -> Self {
        let empty = dir.join("empty-stdin");
        std::fs::write(&empty, b"").expect("empty stdin");
        Self {
            exe,
            empty,
            fails: Vec::new(),
            stages: BTreeMap::new(),
            flip: false,
            idx_refs: None,
        }
    }

    fn hit(&mut self, stage: &'static str) {
        *self.stages.entry(stage).or_insert(0) += 1;
    }

    fn fail(&mut self, msg: String) {
        self.fails.push(msg);
    }

    fn same(&mut self, what: &str, r: &Out, o: &Out, cmp: Cmp<'_>) -> bool {
        let mut bad = String::new();
        if r.0 != o.0 {
            let _ = writeln!(bad, "exit ref={} ours={}", r.0, o.0);
        }
        if r.1 != o.1 {
            let _ = writeln!(
                bad,
                "stdout differs\n--- ref\n{}\n--- ours\n{}",
                String::from_utf8_lossy(&r.1),
                String::from_utf8_lossy(&o.1)
            );
        }
        match cmp {
            Cmp::All(args) => {
                if let Err(e) = compare_stderr(&r.2, &o.2, args) {
                    bad.push_str(&e);
                }
            }
            Cmp::ViewHelper => {
                if htslib_lines(&r.2) != htslib_lines(&o.2) {
                    let _ = writeln!(
                        bad,
                        "htslib stderr differs\n--- ref\n{}--- ours\n{}",
                        String::from_utf8_lossy(&r.2),
                        String::from_utf8_lossy(&o.2)
                    );
                }
            }
            Cmp::StdoutOnly => {}
        }
        if bad.is_empty() {
            true
        } else {
            self.fails.push(format!("{what}: {bad}"));
            false
        }
    }

    /// Run a command on both sides and compare everything; returns the reference's result.
    fn cmd_in(&mut self, what: &str, args: &[&str], stdin: Option<&Path>) -> Out {
        let stdin = stdin.map_or_else(|| self.empty.clone(), Path::to_path_buf);
        self.flip = !self.flip;
        let mode = if self.flip {
            self.hit("stdin-pipe");
            StdinMode::Pipe
        } else {
            self.hit("stdin-file");
            StdinMode::File
        };
        let r = reference_mode(self.exe, args, &stdin, mode);
        let o = ours(args, &stdin, mode);
        self.hit("command");
        let operand = args
            .last()
            .filter(|a| **a != "-" && Path::new(a).is_file())
            .map(PathBuf::from);
        // through a pipe, lseek fails with ESPIPE on both platforms: nothing to adjust
        let expect = match operand {
            None if mode == StdinMode::Pipe => None,
            _ => linux_for_short_bgzf(args, &r, operand.as_deref().unwrap_or(&stdin)),
        };
        let expect = match expect {
            Some(linux) => {
                self.hit("win32-short-bgzf");
                linux
            }
            None => r.clone(),
        };
        let expect = match linux_for_crypt4gh(&expect) {
            Some(linux) => {
                self.hit("win32-crypt4gh");
                linux
            }
            None => expect,
        };
        let expect = match self.idx_refs.and_then(|n| d6_expected(args, &expect, n)) {
            Some(port) => {
                self.hit("d6-absent-reference");
                port
            }
            None => expect,
        };
        self.same(
            &format!("{what} [{}] (stdin {mode:?})", args.join(" ")),
            &expect,
            &o,
            Cmp::All(args),
        );
        r
    }

    fn cmd(&mut self, what: &str, args: &[&str]) -> Out {
        self.cmd_in(what, args, None)
    }

    fn reference(&self, args: &[&str]) -> Out {
        reference(self.exe, args, &self.empty)
    }

    /// Every comparison for one SAM file.
    fn file(&mut self, what: &str, sam: &Path, tmp: &Path, rng: &mut Rng) {
        self.hit("file");
        let s = sam.to_string_lossy().into_owned();
        // `view` is ported: the built EXE against the reference, everything compared
        let rv = self.cmd(what, &["view", "-h", "--no-PG", &s]);
        let _ = our_view;
        for fmt in [None, Some("json"), Some("tsv")] {
            match fmt {
                None => self.cmd(what, &["flagstat", &s]),
                Some(f) => self.cmd(what, &["flagstat", "-O", f, &s]),
            };
        }
        self.cmd(what, &["idxstats", &s]);
        self.cmd(what, &["quickcheck", "-v", &s]);
        let h = rng.below(40).to_string();
        let n = rng.below(12).to_string();
        self.cmd(what, &["head", "-h", &h, "-n", &n, &s]);
        self.cmd_in(what, &["head", "-n", &n], Some(sam));

        // BAM in both directions; only when the reference reads the file (counted)
        if rv.0 != 0 {
            self.hit("ref-cannot-read");
            return;
        }
        self.hit("ref-reads");
        let ref_bam = tmp.join("ref.bam");
        let rbs = ref_bam.to_string_lossy().into_owned();
        let rb = self.reference(&["view", "-b", "--no-PG", "-o", &rbs, &s]);
        if rb.0 == 0 {
            self.hit("ref-bam");
            let ob = our_view(&ref_bam);
            self.same(
                &format!("{what} our reading of the reference BAM"),
                &rv,
                &ob,
                Cmp::StdoutOnly,
            );
            if self.reference(&["index", &rbs]).0 == 0 {
                self.hit("ref-bai");
                self.cmd(what, &["idxstats", &rbs]);
                let _ = std::fs::remove_file(ref_bam.with_extension("bam.bai"));
            } else {
                self.hit("ref-bai-refused");
            }
            self.cmd(what, &["flagstat", &rbs]);
            self.cmd(what, &["quickcheck", "-v", &rbs]);
            self.cmd(what, &["head", "-n", &n, &rbs]);
            if self.reference(&["index", "-c", &rbs]).0 == 0 {
                self.hit("ref-csi");
                self.cmd(what, &["idxstats", &rbs]);
                let _ = std::fs::remove_file(ref_bam.with_extension("bam.csi"));
            } else {
                self.hit("ref-csi-refused");
            }
        } else {
            self.hit("ref-bam-refused");
        }
        let our = tmp.join("our.bam");
        match our_bam(sam, &our) {
            Ok(()) => {
                self.hit("our-bam");
                if rb.0 != 0 {
                    self.fail(format!(
                        "{what}: our writer wrote a BAM the reference refused to write"
                    ));
                }
                let os = our.to_string_lossy().into_owned();
                let r2 = self.reference(&["view", "-h", "--no-PG", &os]);
                self.same(
                    &format!("{what} reference reading of our BAM"),
                    &rv,
                    &r2,
                    Cmp::StdoutOnly,
                );
                self.cmd(what, &["quickcheck", "-v", &os]);
            }
            Err(e) => {
                if rb.0 == 0 {
                    self.fail(format!(
                        "{what}: our writer refused input the reference wrote as BAM: {e}"
                    ));
                } else {
                    self.hit("both-refuse-bam");
                }
            }
        }
    }
}

/// The minimum for a stage that a case reaches by chance: `expected` is about how often
/// that happens in a run, and a third of it must be there. (With the expectation itself as
/// the minimum, some seeds failed without any mismatch: `truncated` 7 of 10, `form-build`
/// 9 of 10, `unsorted` 3 of 4.) A stage that is expected at all must still be reached.
/// And not more than four standard deviations below the expectation: a count of rare cases
/// scatters like a Poisson variable, and with 10 expected, 2 or fewer come about once in
/// 360 runs.
fn by_chance(expected: u64) -> u64 {
    if expected == 0 {
        0
    } else {
        (expected / 3)
            .min(expected.saturating_sub(4 * expected.isqrt()))
            .max(1)
    }
}

/// Print the stage counts and assert each `(stage, minimum)`.
fn assert_stages(
    name: &str,
    seed: u64,
    stages: &BTreeMap<&'static str, u64>,
    mins: &[(&str, u64)],
) {
    println!("{name} (seed {seed}) stages reached: {stages:?}");
    for (stage, min) in mins {
        let got = stages.get(stage).copied().unwrap_or(0);
        // shown with --nocapture: a stage that only just reaches its minimum will miss it
        // on some other seed (a stage every case reaches has got == min and is listed too)
        if got < min * 2 {
            println!("{name} (seed {seed}) margin: stage '{stage}' reached {got}, minimum {min}");
        }
        assert!(
            got >= *min,
            "{name} (seed {seed}): stage '{stage}' reached {got} times, expected at least {min} ({stages:?})"
        );
    }
}

fn merge(into: &mut BTreeMap<&'static str, u64>, from: &BTreeMap<&'static str, u64>) {
    for (k, v) in from {
        *into.entry(k).or_insert(0) += v;
    }
}

/// SplitMix64.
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

fn sam_files() -> Vec<PathBuf> {
    fn collect(dir: &Path, out: &mut Vec<PathBuf>) {
        let Ok(rd) = std::fs::read_dir(dir) else {
            return;
        };
        let mut v: Vec<PathBuf> = rd.filter_map(|e| e.ok().map(|e| e.path())).collect();
        v.sort();
        for p in v {
            if p.is_dir() {
                collect(&p, out);
            } else if p.extension().is_some_and(|e| e == "sam") {
                out.push(p);
            }
        }
    }
    let root = src_dir();
    let mut v = Vec::new();
    collect(&root.join("htslib-1.25").join("test"), &mut v);
    collect(&root.join("test").join("dat"), &mut v);
    v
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

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn upstream_sam_files_match_the_reference() {
    let exe = samtools();
    let seed = seed();
    println!("seed {seed}");
    let mut rng = Rng(seed);
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    let root = src_dir();
    let files = sam_files();
    assert!(files.len() > 100, "only {} upstream SAM files", files.len());
    for f in &files {
        let rel = f
            .strip_prefix(&root)
            .map_or_else(|_| f.display().to_string(), |r| r.display().to_string());
        c.file(&rel, f, tmp.path(), &mut rng);
    }
    let n = files.len() as u64;
    assert_stages(
        "upstream",
        seed,
        &c.stages,
        &[
            ("file", n),
            ("ref-reads", by_chance(n / 2)),
            ("ref-bam", by_chance(n / 2)),
            ("our-bam", by_chance(n / 2)),
            ("ref-bai", by_chance(n / 10)),
            ("ref-csi", by_chance(n / 10)),
        ],
    );
    assert!(
        c.fails.is_empty(),
        "seed {seed}: {} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

// ---------------------------------------------------------------- random SAM

fn rand_name(r: &mut Rng) -> String {
    let len = 1 + r.below(12) as usize;
    (0..len)
        .map(|_| (b'!' + r.below(94) as u8) as char)
        // no '@' (a header line) and no '>' (a file that starts ">..." is detected as
        // FASTA, whose reading is not ported yet: phase 1 refuses it by design)
        .filter(|&c| c != '@' && c != '>' && c != '*' && c != '=')
        .collect::<String>()
        + "x"
}

fn rand_seq(r: &mut Rng, n: usize) -> String {
    const B: &[u8] = b"ACGTNacgtn=MRWSYKVHDB.";
    (0..n)
        .map(|_| {
            let k = if r.chance(90) { 4 } else { B.len() as u64 };
            B[r.below(k) as usize] as char
        })
        .collect()
}

fn rand_int_text(r: &mut Rng) -> String {
    match r.below(14) {
        0 => "-1".into(),
        1 => "0".into(),
        2 => "255".into(),
        3 => "256".into(),
        4 => "65535".into(),
        5 => "65536".into(),
        6 => "2147483647".into(),
        7 => "2147483648".into(),
        8 => "-2147483648".into(),
        9 => "-2147483649".into(),
        10 => "4294967295".into(),
        11 => "4294967296".into(),
        12 => "-129".into(),
        _ => r.below(100_000).to_string(),
    }
}

fn rand_aux(r: &mut Rng) -> String {
    let tag = if r.chance(95) {
        format!(
            "{}{}",
            (b'A' + r.below(26) as u8) as char,
            (b'A' + r.below(36) as u8).min(b'Z') as char
        )
    } else {
        r.pick(&["X", "1A", "\u{e9}a", " a", "XYZ"]).to_string()
    };
    let v = match r.below(16) {
        0 => format!("{tag}:A:{}", r.pick(&["a", "~", "!", "", "ab"])),
        1 | 2 => format!("{tag}:i:{}", rand_int_text(r)),
        3 => format!(
            "{tag}:f:{}",
            r.pick(&[
                "3.14159",
                "1e-10",
                "1e40",
                "-0",
                "nan",
                "-inf",
                "inf",
                "0x1p3",
                "1.5e",
                "abc",
                "",
                "6.022e23",
                "1e-46",
                "123456789",
                "0.1",
                "-2.5e-5",
                "1e-45",
                "3.4028236e38",
                "nan(0x20000000)",
            ])
        ),
        4 => format!("{tag}:Z:{}", r.pick(&["hello world", "", "a\tb", "x"])),
        5 => format!("{tag}:H:{}", r.pick(&["DEADBEEF", "ABC", "", "zz"])),
        6..=9 => {
            let sub = r.pick(&["c", "C", "s", "S", "i", "I", "f", "A", "Z", "d", "x"]);
            let n = r.below(6);
            let mut s = format!("{tag}:B:{sub}");
            for _ in 0..n {
                s.push(',');
                if sub == "f" {
                    s.push_str(r.pick(&[
                        "1.5",
                        "-0.25",
                        "1e30",
                        "2.71828",
                        "x",
                        "6.626e-34",
                        "1e-7",
                    ]));
                } else {
                    s.push_str(&rand_int_text(r));
                }
            }
            if r.chance(5) {
                s.push_str(r.pick(&[",", "junk", ",,"]));
            }
            s
        }
        10 => format!(
            "{tag}:d:{}",
            r.pick(&["2.5", "1e300", "-1e-300", "x", "nan(0x1)", "nan(12)"])
        ),
        11 => format!("{tag}:{}", r.pick(&["Q:1", "i", "Z", "i:", "B"])),
        12 => "CG:B:I,40,4".into(),
        _ => format!("{tag}:i:{}", r.below(1000)),
    };
    v
}

fn rand_cigar(r: &mut Rng, len: usize) -> String {
    if len == 0 {
        return r.pick(&["*", "5M", "3S2H"]).to_string();
    }
    match r.below(12) {
        0 => "*".into(),
        1 => format!("{}M", len + 1),
        2 => "10".into(),
        3 => format!("{len}Q"),
        4 => format!("M{len}"),
        5 => "".into(),
        6 => format!("{}M{}I{}D", len.saturating_sub(1).max(1), 1, 3),
        7 => format!("268435456M"),
        _ => {
            let mut left = len;
            let mut s = String::new();
            if r.chance(20) {
                s.push_str(&format!("{}H", 1 + r.below(5)));
            }
            while left > 0 {
                let k = 1 + r.below(left as u64) as usize;
                let op = r.pick(&["M", "M", "I", "S", "=", "X"]);
                s.push_str(&format!("{k}{op}"));
                if r.chance(20) {
                    s.push_str(&format!("{}{}", 1 + r.below(5), r.pick(&["D", "N", "P"])));
                }
                left -= k;
            }
            s
        }
    }
}

/// A random SAM file. Half of the files are "clean": every line well formed (valid flags,
/// positions, CIGARs, qualities and aux fields, references from the header), so that the
/// BAM, index and reading-back stages are reached often; the others mix in malformed lines.
fn rand_sam(r: &mut Rng) -> String {
    let clean = r.chance(50);
    let nref = if clean { 1 + r.below(3) } else { r.below(4) };
    let names: Vec<String> = (0..nref)
        .map(|i| format!("chr{i}{}", if r.chance(10) { "_alt" } else { "" }))
        .collect();
    let mut s = String::new();
    if r.chance(60) {
        s.push_str(r.pick(&[
            "@HD\tVN:1.6\tSO:coordinate\n",
            "@HD\tVN:1.4\n",
            "@HD\tSO:unsorted\n",
        ]));
    }
    for n in &names {
        let ln = r.pick(&["1000", "50", "2147483647", "4294967296"]);
        s.push_str(&format!("@SQ\tSN:{n}\tLN:{ln}\n"));
    }
    if r.chance(30) {
        s.push_str("@RG\tID:g1\tSM:x\n");
    }
    if !clean && r.chance(10) {
        s.push_str(r.pick(&[
            "@CO\tcomment\n",
            "@CO\n",
            "@SQ\tSN:dup\tLN:0\n",
            "@XX\tbad\n",
            "@PG\tPN:x\n",
            "@RG\tSM:y\n",
        ]));
    }
    let nrec = r.below(14);
    for _ in 0..nrec {
        let len = r.below(15) as usize;
        let seq = if len == 0 {
            "*".to_string()
        } else {
            rand_seq(r, len)
        };
        let rname = if names.is_empty() || (!clean && r.chance(15)) {
            r.pick(&["*", "unknownref", "="]).to_string()
        } else {
            names[r.below(names.len() as u64) as usize].clone()
        };
        let flag = match if clean { 9 } else { r.below(10) } {
            0 => format!("0x{:x}", r.below(4096)),
            1 => format!("0{:o}", r.below(4096)),
            2 => r
                .pick(&["70000", "-1", "", "PAIRED", "0", "0x", "08"])
                .to_string(),
            _ => r.below(4096).to_string(),
        };
        let pos = match if clean { 9 } else { r.below(10) } {
            0 => "0".to_string(),
            1 => r
                .pick(&["-5", "", "abc", "4611686018427387904", "2147483648"])
                .to_string(),
            _ => (1 + r.below(1000)).to_string(),
        };
        let mapq = if !clean && r.chance(5) {
            r.pick(&["256", "-1", "x"]).to_string()
        } else {
            r.below(256).to_string()
        };
        let cigar = if (clean || r.chance(70)) && len > 0 {
            format!("{len}M")
        } else if clean {
            "*".to_string()
        } else {
            rand_cigar(r, len)
        };
        let rnext = if clean || r.chance(70) {
            "=".to_string()
        } else {
            r.pick(&["*", "chr0", "chr1", "nope"]).to_string()
        };
        let pnext = if r.chance(10) {
            "0".to_string()
        } else {
            r.below(1000).to_string()
        };
        let tlen = if !clean && r.chance(5) {
            r.pick(&["9223372036854775807", "-9223372036854775808", "x"])
                .to_string()
        } else {
            (r.below(1000) as i64 - 500).to_string()
        };
        let qual = match if clean { 9 } else { r.below(10) } {
            0 => "*".to_string(),
            1 => "!".repeat(len + 1),
            2 => " ".repeat(len),
            _ => (0..len)
                .map(|_| (b'!' + r.below(94) as u8) as char)
                .collect(),
        };
        let qual = if qual.is_empty() && (clean || r.chance(80)) {
            "*".to_string()
        } else {
            qual
        };
        let qname = if !clean && r.chance(3) {
            r.pick(&["", "*", &"q".repeat(300)]).to_string()
        } else {
            rand_name(r)
        };
        let mut line = format!(
            "{qname}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{seq}\t{qual}"
        );
        for _ in 0..r.below(4) {
            line.push('\t');
            if clean {
                let t = (b'A' + r.below(26) as u8) as char;
                line.push_str(&match r.below(4) {
                    0 => format!("X{t}:i:{}", r.below(70_000) as i64 - 1000),
                    1 => format!("Y{t}:Z:z{}", r.below(99)),
                    2 => format!("Z{t}:B:s,{},{}", r.below(300), r.below(9)),
                    _ => format!("W{t}:f:{}.5", r.below(99)),
                });
            } else {
                line.push_str(&rand_aux(r));
            }
        }
        if !clean && r.chance(3) {
            line = line
                .splitn(1 + r.below(10) as usize, '\t')
                .collect::<Vec<_>>()
                .join("\t");
            if r.chance(50) {
                line.truncate(line.len() / 2);
            }
        }
        s.push_str(&line);
        s.push_str(if r.chance(5) { "\r\n" } else { "\n" });
    }
    s
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn random_sam_matches_the_reference() {
    let exe = samtools();
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-diff")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let text = rand_sam(&mut rng);
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let p = dir.join("in.sam");
        std::fs::write(&p, &text).expect("write");
        let mut c = Check::new(&exe, &dir);
        c.file(&format!("case {case}"), &p, &dir, &mut rng);
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "case {case} ({}):\n{}",
                p.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    assert_stages(
        "random SAM",
        seed,
        &stages,
        &[
            ("file", iters),
            ("ref-reads", by_chance(iters / 5)),
            ("ref-bam", by_chance(iters / 5)),
            ("our-bam", by_chance(iters / 5)),
            ("ref-bai", by_chance(iters / 10)),
            ("ref-csi", by_chance(iters / 10)),
            ("ref-cannot-read", by_chance(iters / 10)),
        ],
    );
}

// ---------------------------------------------------------------- sorted, multi-contig

/// A coordinate-sorted SAM: several contigs, one empty contig between populated ones,
/// unmapped reads placed at coordinates, trailing unplaced reads.
fn rand_sorted_sam(rng: &mut Rng) -> String {
    let r = rng;
    let ncontig = 3 + r.below(4) as usize;
    let empty = 1 + r.below((ncontig - 2) as u64) as usize;
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for i in 0..ncontig {
        text.push_str(&format!("@SQ\tSN:ctg{i}\tLN:100000\n"));
    }
    let mut k = 0;
    for i in 0..ncontig {
        if i == empty {
            continue;
        }
        let m = 1 + r.below(12);
        let mut pos: Vec<u64> = (0..m).map(|_| 1 + r.below(99_000)).collect();
        pos.sort_unstable();
        for p in pos {
            k += 1;
            let len = 1 + r.below(150) as usize;
            let seq: String = (0..len)
                .map(|_| ['A', 'C', 'G', 'T'][r.below(4) as usize])
                .collect();
            if r.chance(25) {
                // unmapped, placed at its mate's coordinates
                let flag = r.pick(&["4", "69", "133", "516"]);
                text.push_str(&format!(
                    "u{k}\t{flag}\tctg{i}\t{p}\t0\t*\t=\t{p}\t0\t{seq}\t*\n"
                ));
            } else {
                let flag = r.pick(&["0", "16", "99", "147", "1024", "256", "2048", "512"]);
                let mapq = r.below(61);
                text.push_str(&format!(
                    "m{k}\t{flag}\tctg{i}\t{p}\t{mapq}\t{len}M\t*\t0\t0\t{seq}\t*\n"
                ));
            }
        }
    }
    for _ in 0..=r.below(5) {
        k += 1;
        text.push_str(&format!("t{k}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"));
    }
    text
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn sorted_files_through_every_idxstats_path() {
    let exe = samtools();
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-sorted")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let sam = dir.join("in.sam");
        std::fs::write(&sam, rand_sorted_sam(&mut rng)).expect("write");
        let s = sam.to_string_lossy().into_owned();
        let a = dir.join("a.bam");
        let c_ = dir.join("c.bam");
        let (as_, cs) = (
            a.to_string_lossy().into_owned(),
            c_.to_string_lossy().into_owned(),
        );
        let mut c = Check::new(&exe, &dir);
        let what = format!("case {case}");
        let made = c.reference(&["view", "-b", "--no-PG", "-o", &as_, &s]).0 == 0
            && std::fs::copy(&a, &c_).is_ok()
            && c.reference(&["index", &as_]).0 == 0
            && c.reference(&["index", "-c", &cs]).0 == 0;
        if made {
            c.hit("indexed");
            let bai = format!("{as_}.bai");
            let csi = format!("{cs}.csi");
            c.cmd(&what, &["idxstats", &as_]);
            c.cmd(&what, &["idxstats", &cs]);
            c.cmd(&what, &["idxstats", "-X", &as_, &bai]);
            c.cmd(&what, &["idxstats", "-X", &cs, &csi]);
            c.cmd(&what, &["idxstats", "-X", &as_, &csi]);
            c.cmd_in(&what, &["idxstats", "-"], Some(&a));
            c.cmd(&what, &["idxstats", &s]);
            c.cmd(&what, &["flagstat", &as_]);
            c.cmd(&what, &["quickcheck", "-vvv", &as_]);
        } else {
            c.fail(format!(
                "{what}: the reference could not make the BAM or its indexes"
            ));
        }
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "{what} ({}):\n{}",
                sam.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    assert_stages(
        "sorted",
        seed,
        &stages,
        &[("indexed", iters), ("command", iters * 9)],
    );
}

// ---------------------------------------------------------------- damaged / compressed

/// Compressed and damaged inputs: the reference's BAM of a random SAM, truncated, with a
/// byte flipped, without its EOF block or with junk appended; and the SAM itself as BGZF
/// and as plain (multi-member) gzip.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn damaged_and_compressed_inputs_match_the_reference() {
    use std::io::Write as _;
    let exe = samtools();
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-damage")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut c = Check::new(&exe, &dir);
        let text = rand_sam(&mut rng);
        let sam = dir.join("in.sam");
        std::fs::write(&sam, &text).expect("write");
        let target = dir.join("t.bin");
        let kind = rng.below(6);
        let made = match kind {
            0..=3 => {
                let bam = dir.join("ref.bam");
                let r = c.reference(&[
                    "view",
                    "-b",
                    "--no-PG",
                    "-o",
                    &bam.to_string_lossy(),
                    &sam.to_string_lossy(),
                ]);
                if r.0 != 0 {
                    false
                } else {
                    let mut b = std::fs::read(&bam).expect("bam");
                    match kind {
                        0 => b.truncate(rng.below(b.len() as u64 + 1) as usize),
                        1 => {
                            let i = rng.below(b.len() as u64) as usize;
                            b[i] ^= 1 << rng.below(8);
                        }
                        2 => b.truncate(b.len().saturating_sub(28)),
                        _ => b.extend((0..rng.below(40)).map(|_| rng.below(256) as u8)),
                    }
                    std::fs::write(&target, b).expect("write");
                    true
                }
            }
            4 => {
                let mut out = Vec::new();
                {
                    let mut bw = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut out), -1);
                    bw.write(text.as_bytes()).expect("bgzf");
                    bw.close().expect("bgzf");
                }
                std::fs::write(&target, out).expect("write");
                true
            }
            _ => {
                let mut all = Vec::new();
                let cut = rng.below(text.len() as u64 + 1) as usize;
                for part in [&text.as_bytes()[..cut], &text.as_bytes()[cut..]] {
                    let mut e =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                    e.write_all(part).expect("gz");
                    all.extend(e.finish().expect("gz"));
                }
                std::fs::write(&target, all).expect("write");
                true
            }
        };
        if made {
            c.hit("made");
            let t = target.to_string_lossy().into_owned();
            let what = format!("case {case} kind {kind}");
            c.cmd(&what, &["flagstat", &t]);
            c.cmd(&what, &["quickcheck", "-v", &t]);
            c.cmd(&what, &["head", "-n", "4", &t]);
            c.cmd_in(&what, &["head", "-n", "4"], Some(&target));
            c.cmd(&what, &["idxstats", &t]);
            let rv = c.reference(&["view", "-h", "--no-PG", &t]);
            let ov = our_view(&target);
            let rv = linux_for_short_bgzf(&["view"], &rv, &target).unwrap_or(rv);
            c.same(&format!("{what} view"), &rv, &ov, Cmp::ViewHelper);
        } else {
            c.hit("reference refused the SAM");
        }
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "case {case} ({}):\n{}",
                target.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    // kinds 4 and 5 (a third of the cases) are always made; kinds 0-3 need the reference to
    // accept the random SAM (about a quarter of them do)
    assert_stages("damaged", seed, &stages, &[("made", by_chance(iters / 4))]);
}

// ---------------------------------------------------------------- deterministic inputs

/// `bz2.compress(b"@SQ\tSN:c1\tLN:100\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n")`.
const REAL_SAM_BZ2: &str = "425a68393141592653597c4bae1400000f5f8000300010641068852c0008001000200021a98100d3214d323131311197c8609c8a111c004b55a691b3ec1cd039ace3e2ee48a70a120f8975c280";

fn hex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).expect("hex"))
        .collect()
}

fn bgzf(data: &[u8], with_eof: bool) -> Vec<u8> {
    let mut out = Vec::new();
    {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut out), -1);
        w.write(data).expect("bgzf");
        w.close().expect("bgzf");
    }
    if !with_eof {
        out.truncate(out.len() - 28);
    }
    out
}

/// quickcheck exit bit 4 (not sequence data) next to 2, 8 and 16, on inputs of every other
/// kind; format detection is checked through what each command prints and returns.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn non_sequence_inputs_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    let bcf = b"BCF\x02\x02\x05\x00\x00\x00##x\n\0".to_vec();
    let inputs: Vec<(&str, Vec<u8>, i32)> = vec![
        ("a.vcf", b"##fileformat=VCFv4.2\n#CHROM\tPOS\n".to_vec(), 4),
        (
            "a.vcf.gz",
            bgzf(b"##fileformat=VCFv4.2\n#CHROM\tPOS\n", true),
            4,
        ),
        ("a.bcf", bgzf(&bcf, true), 4),
        ("b.bcf", bgzf(&bcf, false), 4 | 16),
        // indexes are not formats hts_hopen opens (EFTYPE): 2, not 4
        ("a.tbi", bgzf(b"TBI\x01\0\0\0\0", true), 2),
        ("a.csi", bgzf(b"CSI\x01\0\0\0\0", true), 2),
        ("a.txt", b"hello world\n".to_vec(), 4),
        ("a.bed", b"chr1\t10\t20\n".to_vec(), 4),
        ("empty", Vec::new(), 4),
        ("e.bz2", b"BZh9\x17\x72\x45\x38\x50\x90\0\0\0\0".to_vec(), 4),
        // a non-empty bzip2 stream: unknown format, which hts_hopen refuses: 2
        ("f.bz2", b"BZh91AY&SY\0\0\0\0\0\0".to_vec(), 2),
        // a real bzip2 stream of a valid SAM file: the contents cannot be peeked (2)
        ("g.sam.bz2", hex(REAL_SAM_BZ2), 2),
        // a crypt4gh container: the plug-in is needed (EPROTONOSUPPORT): 2
        (
            "a.c4gh",
            [&b"crypt4gh\x01\0\0\0\x01\0\0\0"[..], &[0u8; 40]].concat(),
            2,
        ),
        // not here, on purpose (unit-tested in opaqs-hts htsfile.rs): an htsget ticket
        // (the reference follows it, this port refuses it at open) and xz (the reference
        // has liblzma, this port detects xz as htslib without liblzma does)
        ("bad.sam", b"@SQ\tSN:a\n".to_vec(), 8),
        ("none.sam", b"@CO\tx\n".to_vec(), 8),
        ("ok.sam", b"@SQ\tSN:a\tLN:9\n".to_vec(), 0),
    ];
    let mut names = Vec::new();
    for (name, bytes, code) in &inputs {
        let p = tmp.path().join(name);
        std::fs::write(&p, bytes).expect("write");
        let s = p.to_string_lossy().into_owned();
        let r = c.cmd("quickcheck", &["quickcheck", "-v", &s]);
        assert_eq!(r.0, *code, "{name}: reference exit code");
        c.cmd("quickcheck", &["quickcheck", "-vvv", &s]);
        c.cmd_in("quickcheck stdin", &["quickcheck", "-vvv", "-"], Some(&p));
        c.cmd("flagstat", &["flagstat", &s]);
        c.cmd("head", &["head", &s]);
        c.cmd("idxstats", &["idxstats", &s]);
        names.push(s);
    }
    let mut all = vec!["quickcheck", "-v"];
    all.extend(names.iter().map(String::as_str));
    all.push("missing.bam");
    let r = c.cmd("all", &all);
    assert_eq!(r.0, 2 | 4 | 8 | 16);
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

/// `flagstat` percentages at exact ties (3.125, 9.375, 15.625, 12.5) and where float and
/// double give different digits (1/160, 7/160).
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn flagstat_percentages_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    for (total, mapped) in [
        (32, 1),
        (32, 3),
        (32, 5),
        (8, 1),
        (160, 1),
        (160, 7),
        (3, 1),
        (7, 2),
        (9, 1),
    ] {
        let mut s = String::from("@SQ\tSN:c\tLN:10\n");
        for i in 0..total {
            if i < mapped {
                // paired, properly paired, mate unmapped: also a singleton
                s.push_str(&format!("r{i}\t75\tc\t1\t0\t1M\t*\t0\t0\tA\t*\n"));
            } else {
                s.push_str(&format!("r{i}\t69\t*\t0\t0\t*\t*\t0\t0\tA\t*\n"));
            }
        }
        let p = tmp.path().join(format!("p{total}_{mapped}.sam"));
        std::fs::write(&p, s).expect("write");
        let ps = p.to_string_lossy().into_owned();
        c.cmd("pct", &["flagstat", &ps]);
        c.cmd("pct", &["flagstat", "-O", "json", &ps]);
        c.cmd("pct", &["flagstat", "-O", "tsv", &ps]);
    }
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn flags_and_options_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    let t = src_dir().join("test");
    let qc = |f: &str| t.join("quickcheck").join(f).to_string_lossy().into_owned();
    let sam = t
        .join("dat")
        .join("view.001.sam")
        .to_string_lossy()
        .into_owned();
    let bam = qc("3.quickcheck.ok.bam");
    let cases: Vec<Vec<String>> = vec![
        vec!["flags".into()],
        vec!["flags".into(), "0".into()],
        vec![
            "flags".into(),
            "4095".into(),
            "0x10".into(),
            "010".into(),
            "PAIRED,dup".into(),
        ],
        vec!["flags".into(), "PAIRED,".into()],
        vec!["flags".into(), "nonsense".into()],
        // not "9999999999": C `long` is 32-bit on Windows, so the Windows reference saturates
        // to 0x7fffffff where Linux (LP64, the upstream platform) truncates to 1410065407;
        // this port follows Linux (ledger candidate, unit-tested in cmd::flags)
        vec!["flags".into(), "-5".into()],
        vec!["flag".into(), "UNMAP,MUNMAP".into()],
        vec!["flagstat".into()],
        vec!["flagstat".into(), "-O".into(), "TSV".into(), sam.clone()],
        vec!["flagstat".into(), "-O".into(), "JSON".into(), sam.clone()],
        vec!["flagstat".into(), "-O".into(), "other".into(), sam.clone()],
        vec!["flagstat".into(), "-Ojson".into(), sam.clone()],
        vec!["flagstat".into(), sam.clone(), sam.clone()],
        vec!["flagstats".into(), "-@".into(), "2".into(), sam.clone()],
        vec!["flagstat".into(), "-@".into(), "x".into(), sam.clone()],
        vec!["flagstat".into(), "-z".into(), sam.clone()],
        vec!["flagstat".into(), "-@".into()],
        vec![
            "flagstat".into(),
            "--input-fmt-option".into(),
            "nope".into(),
            sam.clone(),
        ],
        vec![
            "flagstat".into(),
            "--input-fmt-option=nope".into(),
            sam.clone(),
        ],
        vec![
            "flagstat".into(),
            "--input-fmt".into(),
            "sam".into(),
            sam.clone(),
        ],
        vec!["flagstat".into(), "--input-fmt=sam".into(), sam.clone()],
        vec![
            "flagstat".into(),
            "--input-fmt".into(),
            "xyz".into(),
            sam.clone(),
        ],
        vec![
            "flagstat".into(),
            "--verbosity".into(),
            "0".into(),
            "nonexistent.bam".into(),
        ],
        vec!["flagstat".into(), "--verbosity=x".into(), sam.clone()],
        vec!["flagstat".into(), "--thr".into(), "2".into(), sam.clone()],
        vec!["flagstat".into(), "--threads=2".into(), sam.clone()],
        vec![
            "flagstat".into(),
            "--out".into(),
            "json".into(),
            sam.clone(),
        ],
        vec!["flagstat".into(), "--output-fmt=json".into(), sam.clone()],
        vec![
            "flagstat".into(),
            "--output-fmt-o".into(),
            "level=1".into(),
            sam.clone(),
        ],
        vec!["flagstat".into(), "--write-index=1".into(), sam.clone()],
        vec!["flagstat".into(), "--threads".into()],
        vec!["flagstat".into(), "nonexistent.bam".into()],
        vec!["idxstats".into()],
        vec!["idxstat".into(), sam.clone()],
        vec!["idxstats".into(), "-X".into(), sam.clone()],
        vec!["idxstats".into(), bam.clone()],
        vec!["idxstats".into(), "--bogus".into(), bam.clone()],
        vec!["idxstats".into(), "--thr".into(), "1".into(), bam.clone()],
        vec!["idxstats".into(), "--threads=1".into(), bam.clone()],
        vec!["idxstats".into(), "--out".into(), "x".into(), bam.clone()],
        vec!["idxstats".into(), "--ref".into(), "x".into(), bam.clone()],
        vec!["quickcheck".into()],
        vec![
            "quickcheck".into(),
            "-q".into(),
            qc("1.quickcheck.badeof.bam"),
        ],
        vec![
            "quickcheck".into(),
            "-qv".into(),
            qc("1.quickcheck.badeof.bam"),
            qc("3.quickcheck.ok.bam"),
        ],
        vec![
            "quickcheck".into(),
            "-vvv".into(),
            qc("2.quickcheck.badheader.bam"),
            qc("4.quickcheck.ok.bam"),
        ],
        vec![
            "quickcheck".into(),
            "-u".into(),
            qc("10.quickcheck.notargets.bam"),
            "missing.bam".into(),
        ],
        vec!["quickcheck".into(), "-z".into(), sam.clone()],
        vec!["quickcheck".into(), "--verbose".into(), sam.clone()],
        vec!["head".into(), "--bogus".into(), sam.clone()],
        vec!["head".into(), "-h".into(), "abc".into(), sam.clone()],
        vec![
            "head".into(),
            "-h".into(),
            "0x3".into(),
            "-n".into(),
            "010".into(),
            sam.clone(),
        ],
        vec![
            "head".into(),
            "--headers=2".into(),
            "--records".into(),
            "1".into(),
            sam.clone(),
        ],
        vec!["head".into(), "--head".into(), "1".into(), sam.clone()],
        vec!["head".into(), "--rec=2".into(), sam.clone()],
        vec!["head".into(), "--thr".into(), "2".into(), sam.clone()],
        vec!["head".into(), "--out".into(), "x".into(), sam.clone()],
        vec![
            "head".into(),
            "--output-fmt-op".into(),
            "level=1".into(),
            sam.clone(),
        ],
        vec!["head".into(), "--records".into()],
        vec!["head".into(), "-n".into()],
        vec!["head".into(), "-h".into(), "-1".into(), sam.clone()],
        vec!["head".into(), sam.clone(), sam.clone()],
        vec!["head".into(), "missing.sam".into()],
        vec![
            "head".into(),
            "-n".into(),
            "2".into(),
            "--".into(),
            sam.clone(),
        ],
        vec![
            "head".into(),
            "-n".into(),
            "3".into(),
            qc("1.quickcheck.badeof.bam"),
        ],
        vec!["help".into(), "flags".into()],
        vec!["help".into(), "flagstat".into(), "extra".into()],
        vec!["pileup".into()],
        vec!["nonsense".into()],
    ];
    for a in &cases {
        let v: Vec<&str> = a.iter().map(String::as_str).collect();
        c.cmd("options", &v);
    }
    // stdin as "-", and a reference supplying @SQ lines to a SAM file that has none
    let nosq = tmp.path().join("nosq.sam");
    std::fs::write(
        &nosq,
        "@CO\tno SQ lines\nr1\t0\tref1\t5\t30\t4M\t*\t0\t0\tACGT\t*\nr2\t16\tref2\t9\t60\t2M\t=\t3\t0\tAC\tII\n",
    )
    .expect("write");
    let nosq_s = nosq.to_string_lossy().into_owned();
    let fa = t
        .join("dat")
        .join("view.001.fa")
        .to_string_lossy()
        .into_owned();
    let view_sam = t.join("dat").join("view.001.sam");
    let badeof = t.join("quickcheck").join("1.quickcheck.badeof.bam");
    c.cmd_in("stdin", &["flagstat", "-"], Some(&view_sam));
    c.cmd_in("stdin", &["idxstats", "-"], Some(&view_sam));
    c.cmd_in("stdin", &["head", "-n", "2", "-"], Some(&view_sam));
    c.cmd_in("stdin", &["head", "-n", "2"], Some(&badeof));
    c.cmd_in("stdin", &["quickcheck", "-vvv", "-"], Some(&view_sam));
    c.cmd_in("stdin", &["quickcheck", "-vvv", "-"], Some(&badeof));
    c.cmd("reference", &["head", "-T", &fa, "-n", "5", &nosq_s]);
    c.cmd(
        "reference",
        &["head", "--reference", &fa, "-n", "5", &nosq_s],
    );
    c.cmd("reference", &["flagstat", "--reference", &fa, &nosq_s]);
    c.cmd("reference", &["flagstat", &nosq_s]);
    c.cmd("reference", &["head", "-n", "5", &nosq_s]);
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

// ---------------------------------------------------------------- damaged indexes, gzip

/// The final reviewer's `tie.sam`: float and double aux values on rounding ties.
const TIE_SAM: &str = "@SQ\tSN:c1\tLN:100\n\
    r1\t0\tc1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tXF:f:1234565\tXG:f:1234575\tXD:d:1234565\t\
    XB:B:f,1234565,1234575,0.000125\n";

/// Run one fuzz test: `body(case, dir, check, rng)` per case, the failures kept on disk.
fn fuzz(
    name: &str,
    min_stage: &[(&str, u64)],
    mut body: impl FnMut(u64, &Path, &mut Check<'_>, &mut Rng),
) {
    let exe = samtools();
    let seed = seed();
    let iters = iters();
    println!("{name}: seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-fuzz")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut c = Check::new(&exe, &dir);
        body(case, &dir, &mut c, &mut rng);
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "case {case} ({}):\n{}",
                dir.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "{name} seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    let mins: Vec<(&str, u64)> = min_stage
        .iter()
        .map(|(s, m)| (*s, (*m).min(iters)))
        .collect();
    assert_stages(name, seed, &stages, &mins);
}

fn gunzip_all(b: &[u8]) -> Vec<u8> {
    use std::io::Read as _;
    let mut out = Vec::new();
    let _ = flate2::read::MultiGzDecoder::new(b).read_to_end(&mut out);
    out
}

/// T1: damaged `.bai` and `.csi` files through `idxstats` (found next to the BAM, and given
/// with `-X`). The first cases are the final reviewer's (`final_review\idx.py`): truncated
/// to half, text junk, empty, `-X` with a truncated index and with a missing one.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn damaged_indexes_match_the_reference() {
    let iters = iters();
    fuzz(
        "damaged index",
        &[("indexed", iters), ("command", iters * 2)],
        |case, dir, c, rng| {
            let sam = dir.join("in.sam");
            let text = if case < 6 {
                TIE_SAM.to_string()
            } else {
                rand_sorted_sam(rng)
            };
            std::fs::write(&sam, text).expect("write");
            let bam = dir.join("t.bam");
            let (ss, bs) = (
                sam.to_string_lossy().into_owned(),
                bam.to_string_lossy().into_owned(),
            );
            let csi = case >= 6 && rng.chance(50);
            if c.reference(&["view", "-b", "--no-PG", "-o", &bs, &ss]).0 != 0
                || c.reference(&if csi {
                    vec!["index", "-c", bs.as_str()]
                } else {
                    vec!["index", bs.as_str()]
                })
                .0 != 0
            {
                c.fail(format!("case {case}: the reference could not index"));
                return;
            }
            c.hit("indexed");
            let idx = PathBuf::from(format!("{bs}.{}", if csi { "csi" } else { "bai" }));
            let is = idx.to_string_lossy().into_owned();
            let good = std::fs::read(&idx).expect("index");
            let kind = if case < 6 { case } else { rng.below(9) };
            let bad: Vec<u8> = match kind {
                0 | 4 => good[..good.len() / 2].to_vec(),
                1 => b"hello world, not an index\n".to_vec(),
                2 => Vec::new(),
                3 => {
                    // the right container, the wrong magic
                    let mut raw = if csi { gunzip_all(&good) } else { good.clone() };
                    let m: &[u8; 4] = if rng.chance(50) {
                        b"BAI\x02"
                    } else {
                        b"CSI\x02"
                    };
                    raw[..4].copy_from_slice(m);
                    if csi { bgzf(&raw, true) } else { raw }
                }
                5 => {
                    let mut b = good.clone();
                    let i = rng.below(b.len() as u64) as usize;
                    b[i] ^= 1 << rng.below(8);
                    b
                }
                6 => {
                    let mut b = good.clone();
                    b.extend((0..=rng.below(40)).map(|_| rng.below(256) as u8));
                    b
                }
                7 => {
                    let mut b = good.clone();
                    let i = rng.below(b.len() as u64) as usize;
                    let n = (1 + rng.below(8) as usize).min(b.len() - i);
                    for x in &mut b[i..i + n] {
                        *x = rng.below(256) as u8;
                    }
                    b
                }
                _ => good[..rng.below(good.len() as u64) as usize].to_vec(),
            };
            std::fs::write(&idx, &bad).expect("write index");
            c.idx_refs = index_refs(&bad);
            let what = format!(
                "case {case} kind {kind} {}",
                if csi { "csi" } else { "bai" }
            );
            // ledger D17 (an): where the port refuses the index, its counts are those of the
            // reference without one, not what the reference takes from the damaged index
            for a in [&["idxstats", &bs][..], &["idxstats", "-X", &bs, &is]] {
                let o = ours(a, &c.empty, StdinMode::File);
                let refused =
                    String::from_utf8_lossy(&o.2).contains("[E::idx_read] The index is damaged: ");
                if refused && c.reference(a).1 != o.1 {
                    std::fs::remove_file(&idx).expect("index away");
                    let truth = c.reference(&["idxstats", &bs]);
                    std::fs::write(&idx, &bad).expect("index back");
                    if (truth.0, &truth.1) == (o.0, &o.1) {
                        c.hit("command");
                        c.hit("d17-damaged-index-counts");
                        continue;
                    }
                }
                c.cmd(&what, a);
            }
            if kind == 4 {
                let nope = dir.join("nope.bai").to_string_lossy().into_owned();
                c.cmd(&what, &["idxstats", "-X", &bs, &nope]);
            }
        },
    );
}

/// T1: damaged plain-gzip SAM through every command. The first cases are the final
/// reviewer's (`final_review\gz.py`): CRC32 trailer, ISIZE, deflate data, truncated by 12
/// bytes, junk after the member.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn damaged_gzip_sam_matches_the_reference() {
    use std::io::Write as _;
    let iters = iters();
    fuzz(
        "damaged gzip",
        &[("made", iters), ("command", iters * 5)],
        |case, dir, c, rng| {
            let text = if case < 5 {
                TIE_SAM.to_string()
            } else {
                rand_sam(rng)
            };
            let gz = |part: &[u8]| {
                let mut e =
                    flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
                e.write_all(part).expect("gz");
                e.finish().expect("gz")
            };
            let mut g = if case >= 5 && rng.chance(30) {
                let cut = rng.below(text.len() as u64 + 1) as usize;
                [gz(&text.as_bytes()[..cut]), gz(&text.as_bytes()[cut..])].concat()
            } else {
                gz(text.as_bytes())
            };
            let n = g.len();
            let kind = if case < 5 { case } else { rng.below(9) };
            match kind {
                0 => g[n - 6] ^= 0xff,
                1 => g[n - 2] ^= 0xff,
                2 => g[12] ^= 0x55,
                3 => g.truncate(n - 12),
                4 => g.extend_from_slice(b"\x00\x01junk"),
                5 => g.truncate(rng.below(n as u64) as usize),
                6 => {
                    let i = rng.below(n as u64) as usize;
                    g[i] ^= 1 << rng.below(8);
                }
                7 => {
                    // the header: flags, method, extra/name fields
                    let i = rng.below(10) as usize;
                    g[i] ^= 1 << rng.below(8);
                }
                _ => g.extend((0..=rng.below(30)).map(|_| rng.below(256) as u8)),
            }
            let target = dir.join("t.sam.gz");
            std::fs::write(&target, &g).expect("write");
            c.hit("made");
            let t = target.to_string_lossy().into_owned();
            let what = format!("case {case} kind {kind}");
            c.cmd(&what, &["flagstat", &t]);
            c.cmd(&what, &["quickcheck", "-v", &t]);
            c.cmd(&what, &["head", "-n", "4", &t]);
            c.cmd_in(&what, &["head", "-n", "4"], Some(&target));
            c.cmd(&what, &["idxstats", &t]);
        },
    );
}

// ---------------------------------------------------------------- directed cases

/// A BGZF block holding `z` as its deflate data, with `data`'s CRC32 and length.
fn bgzf_block_raw(z: &[u8], data: &[u8]) -> Vec<u8> {
    let bsize = u16::try_from(18 + z.len() + 8 - 1).expect("block size");
    let mut b = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00".to_vec();
    b.extend_from_slice(&bsize.to_le_bytes());
    b.extend_from_slice(z);
    b.extend_from_slice(&crc32fast_hash(data).to_le_bytes());
    b.extend_from_slice(&(data.len() as u32).to_le_bytes());
    b
}

fn crc32fast_hash(data: &[u8]) -> u32 {
    let mut h = flate2::Crc::new();
    h.update(data);
    h.sum()
}

/// (a) BGZF blocks whose inflate fails around the 64 KiB block size: the libdeflate result
/// the reference prints (1 BAD_DATA, 3 INSUFFICIENT_SPACE) for a stream that stops short
/// after 65535 / 65536 bytes, that runs on past the block, and that has junk after them.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn inflate_failures_at_the_block_size_match_the_reference() {
    use std::io::Write as _;
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    let head = [
        &b"@SQ\tSN:c1\tLN:100\n"[..],
        &b"r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n".repeat(3),
    ]
    .concat();
    let line = b"r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n";
    let eof = bgzf(b"", true);
    for n in [65_535usize, 65_536, 65_537, 70_000] {
        let data: Vec<u8> = line.iter().copied().cycle().take(n).collect();
        let mut e = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(6));
        e.write_all(&data).expect("deflate");
        e.flush().expect("sync flush");
        let sync = e.get_ref().clone();
        let fin = e.finish().expect("deflate");
        let junk = [&sync[..], b"\xff\xff"].concat();
        for (kind, z) in [("sync", sync), ("final", fin), ("junk", junk)] {
            let mut f = bgzf(&head, true);
            f.truncate(f.len() - 28);
            f.extend(bgzf_block_raw(&z, &data));
            f.extend_from_slice(&eof[eof.len() - 28..]);
            let p = tmp.path().join(format!("inflate_{kind}_{n}.sam.gz"));
            std::fs::write(&p, f).expect("write");
            let s = p.to_string_lossy().into_owned();
            let what = format!("inflate {kind} {n}");
            c.cmd(&what, &["head", "-n", "1000000", &s]);
            c.cmd(&what, &["flagstat", &s]);
            c.cmd(&what, &["quickcheck", "-v", &s]);
        }
    }
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

/// (b) float and double aux values (`f`, `d`, `B:f`) exactly on a rounding tie at the last
/// digit `%g` prints, through `head`.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn float_ties_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    let values = [
        "1234565",
        "1234575",
        "-1234565",
        "9999995",
        "1000005",
        "1000015",
        "8388605",
        "123456.5",
        "123457.5",
        "-123456.5",
        "12345.25",
        "12345.75",
        "1234.5625",
        "0.000125",
        "2.5",
        "0.03125",
        "1234565000",
        "1234565000000",
        "1000000000000005",
        "3.4028235e38",
        "1.5e-45",
        "4.9e-324",
    ];
    let mut s = String::from("@SQ\tSN:c1\tLN:100\n");
    for (i, v) in values.iter().enumerate() {
        s.push_str(&format!(
            "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXF:f:{v}\tXD:d:{v}\tXB:B:f,{v},{v}\n"
        ));
    }
    let tie = tmp.path().join("ties.sam");
    std::fs::write(&tie, s).expect("write");
    let reviewer = tmp.path().join("tie.sam");
    std::fs::write(&reviewer, TIE_SAM).expect("write");
    for p in [&tie, &reviewer] {
        let ps = p.to_string_lossy().into_owned();
        c.cmd("ties", &["head", "-n", "1000", &ps]);
        c.cmd_in("ties", &["head", "-n", "1000"], Some(p));
    }
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

/// F5: a BAM whose target list has an empty name, no header text: `sam_hrecs_add` writes
/// `SN:` with an empty value.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn empty_target_name_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut c = Check::new(&exe, tmp.path());
    for names in [&[&b""[..], b"a"][..], &[b"a", b"", b"c"], &[b""]] {
        let mut h = b"BAM\x01".to_vec();
        h.extend_from_slice(&0u32.to_le_bytes());
        h.extend_from_slice(&(names.len() as u32).to_le_bytes());
        for (i, n) in names.iter().enumerate() {
            h.extend_from_slice(&(n.len() as u32 + 1).to_le_bytes());
            h.extend_from_slice(n);
            h.push(0);
            h.extend_from_slice(&(5 + i as u32).to_le_bytes());
        }
        let p = tmp.path().join(format!("empty{}.bam", names.len()));
        std::fs::write(&p, bgzf(&h, true)).expect("write");
        let s = p.to_string_lossy().into_owned();
        c.cmd("empty name", &["head", &s]);
        c.cmd("empty name", &["head", "-h", "1", &s]);
        c.cmd("empty name", &["idxstats", &s]);
        c.cmd("empty name", &["quickcheck", "-vvv", &s]);
    }
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n")
    );
}

// ---------------------------------------------------------------- stdout and stderr merged

/// Where both streams of a program go.
#[derive(Debug, Clone, Copy)]
enum Merged {
    /// One pipe for stdout and stderr (`2>&1 |`).
    Pipe,
    /// One file for both (`>f 2>&1`).
    File,
}

/// Run `exe ARGS` with stdout and stderr sent to the same pipe or file: (exit, bytes).
fn run_merged(exe: &Path, args: &[&str], how: Merged, file: &Path) -> (i32, Vec<u8>) {
    use std::io::Read as _;
    let mut c = Command::new(exe);
    c.args(args)
        .env_remove("POSIXLY_CORRECT")
        .stdin(Stdio::null());
    match how {
        Merged::Pipe => {
            let (mut r, w) = std::io::pipe().expect("pipe");
            let w2 = w.try_clone().expect("pipe");
            c.stdout(w).stderr(w2);
            let mut child = c.spawn().expect("run");
            // the Command holds the write ends: close them so that the read ends at exit
            drop(c);
            let mut buf = Vec::new();
            r.read_to_end(&mut buf).expect("read");
            let st = child.wait().expect("wait");
            (st.code().unwrap_or(-1), buf)
        }
        Merged::File => {
            let f = std::fs::File::create(file).expect("create");
            let f2 = f.try_clone().expect("clone");
            c.stdout(f).stderr(f2);
            let st = c.status().expect("run");
            drop(c);
            (st.code().unwrap_or(-1), std::fs::read(file).expect("read"))
        }
    }
}

/// G1: with `2>&1` an htslib message lands where the C program's stdio buffer put it: after
/// a whole number of 4096-byte blocks of output. A BAM of ~600 KB of SAM text, cut at
/// several places, through `head -n 100000000`, `flagstat` and `idxstats`, into one pipe and
/// into one file. The reference's CR/LF becomes LF (its stdout is binary and this SAM text
/// has no CR, so only its message lines have CR/LF).
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn merged_stdout_and_stderr_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut rng = Rng(seed());
    let mut s = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n");
    for i in 0..5000 {
        let len = 60 + rng.below(80) as usize;
        let seq: String = (0..len)
            .map(|_| ['A', 'C', 'G', 'T'][rng.below(4) as usize])
            .collect();
        let qual: String = (0..len)
            .map(|_| (b'!' + rng.below(40) as u8) as char)
            .collect();
        s.push_str(&format!(
            "read{i}\t0\tchr1\t{}\t60\t{len}M\t*\t0\t0\t{seq}\t{qual}\tNM:i:{}\n",
            1 + i * 100,
            rng.below(5)
        ));
    }
    assert!(!s.contains('\r'));
    let sam = tmp.path().join("big.sam");
    std::fs::write(&sam, &s).expect("write");
    let bam = tmp.path().join("big.bam");
    let r = reference(
        &exe,
        &[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &bam.to_string_lossy(),
            &sam.to_string_lossy(),
        ],
        &sam,
    );
    assert_eq!(r.0, 0, "reference view -b");
    let full = std::fs::read(&bam).expect("bam");
    let mut fails = Vec::new();
    let mut runs = 0;
    for pct in [23, 50, 77, 97] {
        let cut = full.len() * pct / 100;
        let p = tmp.path().join(format!("cut{cut}.bam"));
        std::fs::write(&p, &full[..cut]).expect("write");
        let ps = p.to_string_lossy().into_owned();
        for args in [
            vec!["head", "-n", "100000000", ps.as_str()],
            vec!["flagstat", ps.as_str()],
            vec!["idxstats", ps.as_str()],
        ] {
            for how in [Merged::Pipe, Merged::File] {
                let (rc, ro) = run_merged(&exe, &args, how, &tmp.path().join("ref.out"));
                let (oc, oo) = run_merged(&our_exe(), &args, how, &tmp.path().join("our.out"));
                let ro = crlf_to_lf(&ro);
                runs += 1;
                if rc != oc || ro != oo {
                    let at = ro
                        .iter()
                        .zip(&oo)
                        .position(|(a, b)| a != b)
                        .unwrap_or(ro.len().min(oo.len()));
                    fails.push(format!(
                        "{} ({how:?}): exit ref={rc} ours={oc}, {} vs {} bytes, first \
                         difference at {at}:\n--- ref\n{}\n--- ours\n{}",
                        args.join(" "),
                        ro.len(),
                        oo.len(),
                        String::from_utf8_lossy(
                            &ro[at.saturating_sub(80)..(at + 200).min(ro.len())]
                        ),
                        String::from_utf8_lossy(
                            &oo[at.saturating_sub(80)..(at + 200).min(oo.len())]
                        ),
                    ));
                }
            }
        }
    }
    println!("merged streams: {runs} runs");
    assert!(fails.is_empty(), "{}", fails.join("\n\n"));
}

// ---------------------------------------------------------------- phase 2a: index

/// Run `exe ARGS` in `dir` (each program gets its own copy of the inputs, so that both
/// can write the index next to the input under the same relative name).
fn run_in(exe: &Path, dir: &Path, args: &[&str], stdin: &Path, mode: StdinMode) -> Out {
    let once = |args: &[&str], t| Some(run_in_once(exe, dir, args, stdin, mode, t));
    threads::twice(exe, Some(dir), args, &once).expect("a result")
}

fn run_in_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: &Path,
    mode: StdinMode,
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
    match mode {
        StdinMode::File => {
            c.stdin(std::fs::File::open(stdin).expect("stdin file"));
            finish(c.spawn().expect("run"), args)
        }
        StdinMode::Pipe => {
            c.stdin(Stdio::piped());
            let mut child = c.spawn().expect("run");
            let data = std::fs::read(stdin).expect("stdin file");
            let mut w = child.stdin.take().expect("stdin pipe");
            let t = std::thread::spawn(move || {
                let _ = w.write_all(&data);
            });
            let o = finish(child, args);
            let _ = t.join();
            o
        }
    }
}

/// Inflate every BGZF block of `b`: (the data, the uncompressed size of each block), or
/// `None` when `b` is not a sequence of whole BGZF blocks. Inflated with flate2 directly.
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

/// The raw-bytes token of a BGZF layout line: the port writes BGZF with
/// libdeflate's bytes (ledger D1 ended for libdeflate outputs), so the compressed stream
/// itself is compared, through its CRC-32 and length. [`pg_normalise`] drops the token
/// where the content is edited (`@PG` kept: the bytes differ by design, D2).
fn raw_token(b: &[u8]) -> String {
    format!("raw {:08x} {}", opaqs_hts::deflate::crc32(0, b), b.len())
}

/// A file as compared: raw bytes, or for BGZF the inflated data plus the block sizes and
/// the raw-bytes token (the inflated form names the block or record that differs).
fn normalise(b: &[u8]) -> Vec<u8> {
    match bgzf_blocks(b) {
        Some((data, sizes)) if !b.is_empty() => {
            let mut v = b"BGZF blocks ".to_vec();
            for s in sizes {
                v.extend_from_slice(format!("{s} ").as_bytes());
            }
            v.extend_from_slice(raw_token(b).as_bytes());
            v.extend_from_slice(b"\n");
            v.extend_from_slice(&data);
            v
        }
        _ => {
            // stdout with text before the BGZF blocks (`--save-counts -` writes its JSON
            // first): the text as it is, then the blocks normalised
            let magic = [0x1f, 0x8b, 8, 4];
            if let Some(p) = b.windows(4).position(|w| w == magic)
                && p > 0
                && bgzf_blocks(&b[p..]).is_some()
            {
                let mut v = b[..p].to_vec();
                v.extend_from_slice(&normalise(&b[p..]));
                return v;
            }
            normalise_mixed(b).unwrap_or_else(|| b.to_vec())
        }
    }
}

/// A whole BGZF block at `i` that inflates to the size and the CRC it states: its length in
/// the stream and its data.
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

/// Standard output that holds BGZF blocks and other bytes in turn: `view -b` with `-U -`
/// and `--save-counts -` writes two BAM streams and a JSON text into the one pipe (seed
/// 20261228). Sound blocks are inflated, every other byte is kept as it is; the layout line
/// names the size of each block and the length of each run of other bytes. `None` when no
/// sound block is found.
fn normalise_mixed(b: &[u8]) -> Option<Vec<u8>> {
    let (mut i, mut run, mut blocks) = (0usize, 0usize, 0usize);
    let mut layout = String::new();
    let mut data = Vec::new();
    while i < b.len() {
        if let Some((bsize, block)) = bgzf_block_at(b, i) {
            if run > 0 {
                layout.push_str(&format!("other{run} "));
                run = 0;
            }
            layout.push_str(&format!("{} ", block.len()));
            data.extend_from_slice(&block);
            blocks += 1;
            i += bsize;
        } else {
            data.push(b[i]);
            run += 1;
            i += 1;
        }
    }
    if blocks == 0 {
        return None;
    }
    if run > 0 {
        layout.push_str(&format!("other{run} "));
    }
    let mut v = format!("BGZF blocks and other bytes {layout}{}\n", raw_token(b)).into_bytes();
    v.extend_from_slice(&data);
    Some(v)
}

/// Every file in `dir` that is not one of the inputs, normalised.
fn new_files(dir: &Path, inputs: &[&str]) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::new();
    for e in std::fs::read_dir(dir).expect("dir").flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if inputs.contains(&name.as_str()) || !e.path().is_file() {
            continue;
        }
        m.insert(name, normalise(&std::fs::read(e.path()).expect("read")));
    }
    m
}

/// A coordinate-sorted SAM for indexing: contigs of different lengths (one longer than
/// the BAI limit of 2^29 now and then), empty contigs, reads at and across bin borders
/// (16 kb .. 64 Mb), long `N` skips (higher-level bins), clusters of many reads in one bin,
/// unmapped reads placed at a coordinate, trailing unplaced reads. `big` makes enough
/// records for many BGZF blocks (chunks merged by `compress_binning`). `broken`: 1 two
/// records swapped, 2 a contig's block split, 3 an unplaced read before placed ones.
fn rand_index_sam(r: &mut Rng, big: bool, broken: u64) -> String {
    let ncontig = 1 + r.below(5) as usize;
    let mut lens = Vec::new();
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for i in 0..ncontig {
        let len: u64 = match r.below(10) {
            0 => 600_000_000,
            1 => 70_000_000,
            2..=4 => 1_000 + r.below(50_000),
            _ => 100_000 + r.below(2_000_000),
        };
        lens.push(len);
        text.push_str(&format!("@SQ\tSN:c{i}\tLN:{len}\n"));
    }
    let mut recs: Vec<Vec<String>> = Vec::new();
    let mut k = 0;
    for (i, &len) in lens.iter().enumerate() {
        let mut v = Vec::new();
        if ncontig > 1 && r.chance(20) {
            recs.push(v);
            continue;
        }
        let m = if big {
            300 + r.below(1500)
        } else {
            1 + r.below(40)
        };
        let mut pos: Vec<u64> = Vec::new();
        let borders = [16_384u64, 131_072, 1 << 20, 1 << 23, 1 << 26, 1 << 29];
        while (pos.len() as u64) < m {
            let p = match r.below(6) {
                // just before a bin border, so that the read spans it
                0 | 1 => {
                    let b = borders[r.below(borders.len() as u64) as usize];
                    let n = 1 + r.below(len / b + 1);
                    (n * b).saturating_sub(r.below(120))
                }
                // a cluster: many reads in one 16 kb bin
                2 => pos.last().map_or(1, |&q| q + r.below(30)),
                _ => 1 + r.below(len),
            };
            pos.push(p.clamp(1, len));
        }
        pos.sort_unstable();
        for p in pos {
            k += 1;
            let l = 20 + r.below(130) as usize;
            let seq: String = (0..l)
                .map(|_| ['A', 'C', 'G', 'T'][r.below(4) as usize])
                .collect();
            let qual: String = if big || r.chance(50) {
                (0..l).map(|_| (b'!' + r.below(41) as u8) as char).collect()
            } else {
                "*".into()
            };
            let line = match r.below(10) {
                0 | 1 => format!(
                    "u{k}\t{}\tc{i}\t{p}\t0\t*\t=\t{p}\t0\t{seq}\t{qual}",
                    r.pick(&["4", "69", "133"])
                ),
                2 => {
                    let skip = r.pick(&["100", "20000", "200000", "3000000"]);
                    let a = l / 2;
                    format!(
                        "s{k}\t0\tc{i}\t{p}\t60\t{a}M{skip}N{}M\t*\t0\t0\t{seq}\t{qual}",
                        l - a
                    )
                }
                _ => format!(
                    "m{k}\t{}\tc{i}\t{p}\t{}\t{l}M\t*\t0\t0\t{seq}\t{qual}",
                    r.pick(&["0", "16", "99", "147", "1024", "256", "2048"]),
                    r.below(61)
                ),
            };
            v.push(line);
        }
        recs.push(v);
    }
    let mut lines: Vec<String> = Vec::new();
    for v in &recs {
        lines.extend(v.iter().cloned());
    }
    let unplaced = r.below(4);
    let tail: Vec<String> = (0..unplaced)
        .map(|j| format!("t{j}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*"))
        .collect();
    match broken {
        1 if lines.len() >= 2 => {
            let i = r.below(lines.len() as u64 - 1) as usize;
            lines.swap(i, i + 1);
        }
        2 if recs.iter().filter(|v| !v.is_empty()).count() >= 2 => {
            let first = recs.iter().find(|v| !v.is_empty()).expect("one");
            lines.push(first[0].clone());
        }
        3 if !lines.is_empty() => {
            let i = r.below(lines.len() as u64) as usize;
            lines.insert(i, "x\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*".into());
        }
        _ => {}
    }
    lines.extend(tail);
    for l in lines {
        text.push_str(&l);
        text.push('\n');
    }
    text
}

/// The strerror texts of the Windows reference these commands reach that glibc words
/// differently (ledger D5), each added when a run showed it, never from memory:
/// `ERANGE` is "Result too large" in the Windows C runtime and "Numerical result out of
/// range" in glibc; `ESPIPE` (left in `errno` by the seek on a piped stdin, printed when
/// `index -` then fails) is "Invalid seek" there and "Illegal seek" in glibc. Only at the
/// end of a `samtools <cmd>: ...` line (`print_error_errno`). Returns the text and how many
/// lines were changed.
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
                .filter(|head| head.starts_with(b"samtools "))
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

/// Ledger D5/D9: a file name of the form `scheme:rest` with a scheme htslib does not know is
/// tried as a local file, and `ENOENT` becomes `EPROTONOSUPPORT`. glibc words that "Protocol
/// not supported"; the Windows C runtime has no text for it ("Unknown error"). Only in the
/// two open-failure lines, and only when the quoted name has that form (a scheme of two or
/// more characters: one letter is a drive on Windows). Found by the `view` fuzz, seed
/// 20261213 (`-o` given twice took the input name, so a region became the input).
fn linux_eprotonosupport(e: &[u8]) -> (Vec<u8>, usize) {
    const WIN: &[u8] = b": Unknown error";
    let scheme_name = |line: &[u8]| -> bool {
        let Some(a) = line.iter().position(|&c| c == b'"') else {
            return false;
        };
        let name = &line[a + 1..];
        let Some(colon) = name.iter().position(|&c| c == b':') else {
            return false;
        };
        let s = &name[..colon];
        s.len() >= 2
            && s[0].is_ascii_alphabetic()
            && s.iter()
                .all(|c| c.is_ascii_alphanumeric() || b"+.-".contains(c))
    };
    let mut out = Vec::with_capacity(e.len());
    let mut n = 0;
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let open_failure = body.starts_with(b"[E::hts_open_format] Failed to open file \"")
            || (body.starts_with(b"samtools ")
                && body.windows(16).any(|w| w == b": failed to open"));
        match body.strip_suffix(WIN) {
            Some(head) if open_failure && scheme_name(head) => {
                out.extend_from_slice(head);
                out.extend_from_slice(b": Protocol not supported");
                out.extend_from_slice(&l[body.len()..]);
                n += 1;
            }
            _ => out.extend_from_slice(l),
        }
    }
    (out, n)
}

/// Ledger D5: a file name with a character Windows cannot hold in a name (`*?<>|`) is an
/// ordinary missing file on Linux (`ENOENT`, as the port says, `Errno::from_io`); the
/// Windows C runtime refuses the open with `EINVAL` (ERROR_INVALID_NAME). Only in the two
/// open-failure lines, and only when the quoted name has such a character. Found by the
/// `view` fuzz, seed 20270743 (`view ... -o in.bam * ...`: the input was named `*`).
fn linux_invalid_name(e: &[u8]) -> (Vec<u8>, usize) {
    const WIN: &[u8] = b": Invalid argument";
    let bad_name = |line: &[u8]| -> bool {
        let (Some(a), Some(b)) = (
            line.iter().position(|&c| c == b'"'),
            line.iter().rposition(|&c| c == b'"'),
        ) else {
            return false;
        };
        a < b && line[a + 1..b].iter().any(|c| b"*?<>|".contains(c))
    };
    let mut out = Vec::with_capacity(e.len());
    let mut n = 0;
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let open_failure = body.starts_with(b"[E::hts_open_format] Failed to open file \"")
            || (body.starts_with(b"samtools ")
                && body.windows(16).any(|w| w == b": failed to open"));
        match body.strip_suffix(WIN) {
            Some(head) if open_failure && bad_name(head) => {
                out.extend_from_slice(head);
                out.extend_from_slice(b": No such file or directory");
                out.extend_from_slice(&l[body.len()..]);
                n += 1;
            }
            _ => out.extend_from_slice(l),
        }
    }
    (out, n)
}

/// Ledger D5: a directory given as an input. Linux opens it and the first read fails with
/// `EISDIR`, so htslib prints `[E::hts_hopen] Failed to open file NAME` and then the open
/// failure with "Is a directory"; the Windows C runtime refuses the open with `EACCES`
/// ("Permission denied") and htslib prints the open failure only. Translated only when the
/// quoted name is a directory in the run folder `dir`; the command's own line about that
/// name follows it. Found by the `view` fuzz, seed 20270115 (`-o` given twice took the input
/// name, so the region `.` became the input).
fn linux_directory_input(e: &[u8], dir: &Path) -> (Vec<u8>, usize) {
    const WIN: &[u8] = b": Permission denied";
    const HEAD: &[u8] = b"[E::hts_open_format] Failed to open file \"";
    let mut out = Vec::with_capacity(e.len());
    let mut names: Vec<Vec<u8>> = Vec::new();
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let name = body
            .strip_prefix(HEAD)
            .and_then(|x| x.strip_suffix(WIN))
            .and_then(|x| x.strip_suffix(b"\" "));
        if let Some(name) = name
            && std::str::from_utf8(name).is_ok_and(|s| dir.join(s).is_dir())
        {
            out.extend_from_slice(b"[E::hts_hopen] Failed to open file ");
            out.extend_from_slice(name);
            out.push(b'\n');
            out.extend_from_slice(&body[..body.len() - WIN.len()]);
            out.extend_from_slice(b": Is a directory");
            out.extend_from_slice(&l[body.len()..]);
            names.push(name.to_vec());
            continue;
        }
        let own_line = body.starts_with(b"samtools ")
            && names.iter().any(|n| {
                let quoted = [b"\"".as_slice(), n, b"\""].concat();
                body.windows(quoted.len()).any(|w| w == quoted.as_slice())
            });
        match body.strip_suffix(WIN) {
            Some(head) if own_line => {
                out.extend_from_slice(head);
                out.extend_from_slice(b": Is a directory");
                out.extend_from_slice(&l[body.len()..]);
            }
            _ => out.extend_from_slice(l),
        }
    }
    (out, names.len())
}

/// Ledger D4: in the read-rest branch of `hts_itr_next` / `hts_itr_multi_next` (the unmapped
/// tail, region `*`) a failed read leaves `int tid` unset, and `view` prints it: "retrieval
/// of region #518 failed" in one run, #0 or #-1 in others. The number in that one line is
/// replaced by `N`. Used only when a `*` region was asked for and the texts differ.
fn blank_region_number(e: &[u8]) -> Vec<u8> {
    const HEAD: &[u8] = b"samtools view: retrieval of region #";
    const TAIL: &[u8] = b" failed";
    let mut out = Vec::with_capacity(e.len());
    for l in e.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let number = body
            .strip_prefix(HEAD)
            .and_then(|x| x.strip_suffix(TAIL))
            .map(|x| x.strip_prefix(b"-").unwrap_or(x))
            .is_some_and(|x| !x.is_empty() && x.iter().all(u8::is_ascii_digit));
        if number {
            out.extend_from_slice(HEAD);
            out.push(b'N');
            out.extend_from_slice(TAIL);
            out.extend_from_slice(&l[body.len()..]);
        } else {
            out.extend_from_slice(l);
        }
    }
    out
}

/// One run in `base/sub` on a fresh copy of `inputs`: the result (stderr of the reference
/// in Linux form) and the files written.
fn side_run(
    c: &mut Check<'_>,
    exe: &Path,
    base: &Path,
    sub: &str,
    inputs: &[&str],
    args: &[&str],
    stdin: Option<&str>,
    mode: StdinMode,
) -> (Out, BTreeMap<String, Vec<u8>>) {
    let d = base.join(sub);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("dir");
    for i in inputs {
        std::fs::copy(base.join(i), d.join(i)).expect("copy input");
    }
    let stdin_path = stdin.map_or_else(|| c.empty.clone(), |s| base.join(s));
    let (code, out, err) = run_in(exe, &d, args, &stdin_path, mode);
    let err = if exe == c.exe {
        let (e, n) = linux_strerror(&crlf_to_lf(&err));
        for _ in 0..n {
            c.hit("win32-strerror");
        }
        let (e, n) = linux_eprotonosupport(&e);
        for _ in 0..n {
            c.hit("win32-eprotonosupport");
        }
        let (e, n) = linux_invalid_name(&e);
        for _ in 0..n {
            c.hit("win32-invalid-name");
        }
        let (e, n) = linux_directory_input(&e, &d);
        for _ in 0..n {
            c.hit("win32-directory-as-input");
        }
        e
    } else {
        err
    };
    ((code, normalise(&out), err), new_files(&d, inputs))
}

/// One comparison of `index`: both programs run `args` in their own copy of `inputs`
/// (names relative to the case folder); exit, stdout, stderr and every file written
/// must agree (`.bai` byte for byte, BGZF files after inflating, block sizes included).
///
/// The one exclusion: with `-@`, htslib reads through its threaded BGZF reader, whose
/// messages for a damaged file differ from the single-threaded ones (and whose index is
/// the same). This port reads single-threaded whatever `-@` says, so when the reference's
/// result with `-@` differs from its result without it, ours is compared with the result
/// without (`unthreaded`, the same arguments minus the thread option), counted as
/// `threads-change-reference`. Returns the reference's result.
fn index_case(
    c: &mut Check<'_>,
    base: &Path,
    what: &str,
    inputs: &[&str],
    args: &[&str],
    unthreaded: Option<&[&str]>,
    stdin: Option<&str>,
) -> Out {
    c.flip = !c.flip;
    let mode = if c.flip {
        StdinMode::Pipe
    } else {
        StdinMode::File
    };
    let exe = c.exe.to_path_buf();
    let mut rr = side_run(c, &exe, base, "ref", inputs, args, stdin, mode);
    if let Some(u) = unthreaded {
        let r0 = side_run(c, &exe, base, "ref0", inputs, u, stdin, mode);
        if r0 == rr {
            c.hit("threads-same-reference");
        } else {
            c.hit("threads-change-reference");
            if r0.1 != rr.1 {
                c.hit("threads-change-reference-index");
            }
            rr = r0;
        }
    }
    let oo = side_run(c, &our_exe(), base, "ours", inputs, args, stdin, mode);
    let res = [rr, oo];
    c.hit("command");
    let (r, rf) = &res[0];
    let (o, of) = &res[1];
    let name = format!("{what} [{}] (stdin {mode:?})", args.join(" "));
    c.same(&name, r, o, Cmp::All(args));
    if rf != of {
        let mut msg = format!(
            "{name}: files differ: ref {:?} ours {:?}",
            rf.keys(),
            of.keys()
        );
        for (k, v) in rf {
            if let Some(w) = of.get(k)
                && v != w
            {
                let at = v
                    .iter()
                    .zip(w)
                    .position(|(a, b)| a != b)
                    .unwrap_or(v.len().min(w.len()));
                let _ = write!(
                    msg,
                    "\n  {k}: {} vs {} bytes, first difference at {at}",
                    v.len(),
                    w.len()
                );
            }
        }
        c.fail(msg);
    }
    if r.0 == 0 {
        c.hit("index-ok");
        if rf.keys().any(|k| k.ends_with(".csi")) {
            c.hit("csi-written");
        }
        if rf.keys().any(|k| k.ends_with(".bai")) {
            c.hit("bai-written");
        }
    } else {
        c.hit("index-refused");
    }
    let e = String::from_utf8_lossy(&r.2);
    for (needle, stage) in [
        ("cannot be stored in a bai index", "bai-too-long"),
        ("Unsorted positions", "unsorted"),
        ("Chromosome blocks not continuous", "not-continuous"),
        ("NO_COOR reads not in a single block", "no-coor"),
        ("Adjusted min_shift", "min-shift-adjusted"),
        ("not BGZF compressed", "not-bgzf"),
        ("cannot be usefully indexed", "not-indexable"),
        ("failed to create or write index", "write-failed"),
    ] {
        if e.contains(needle) {
            c.hit(stage);
        }
    }
    r.clone()
}

/// `idxstats` on the index each program wrote itself (in its own folder).
fn idxstats_own_index(c: &mut Check<'_>, base: &Path, what: &str, input: &str) {
    let mut res = Vec::new();
    for (side, exe) in [("ref", c.exe.to_path_buf()), ("ours", our_exe())] {
        let d = base.join(side);
        let (code, out, err) = run_in(&exe, &d, &["idxstats", input], &c.empty, StdinMode::File);
        res.push((
            code,
            out,
            if side == "ref" { crlf_to_lf(&err) } else { err },
        ));
    }
    c.hit("idxstats-own-index");
    c.same(
        &format!("{what} idxstats on its own index"),
        &res[0],
        &res[1],
        Cmp::All(&["idxstats", input]),
    );
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn index_matches_the_reference() {
    use std::io::{Read as _, Write as _};
    let exe = samtools();
    let bgzip = exe.with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(bgzip.is_file(), "{} not found", bgzip.display());
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-index")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut c = Check::new(&exe, &dir);
        let what = format!("case {case}");
        let big = rng.chance(8);
        let broken = if rng.chance(25) { 1 + rng.below(3) } else { 0 };
        let text = rand_index_sam(&mut rng, big, broken);
        std::fs::write(dir.join("in.sam"), &text).expect("write");
        let r = c.reference(&[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &dir.join("in.bam").to_string_lossy(),
            &dir.join("in.sam").to_string_lossy(),
        ]);
        if r.0 != 0 {
            c.fail(format!(
                "{what}: the reference could not write the BAM: {}",
                String::from_utf8_lossy(&r.2)
            ));
            total.push(c.fails.join("\n"));
            continue;
        }
        c.hit("bam");
        if big {
            c.hit("big");
        }
        std::fs::copy(dir.join("in.bam"), dir.join("in2.bam")).expect("copy");
        std::fs::write(dir.join("old.bai"), b"BAI\x01\0\0\0\0\0\0\0\0\0\0\0\0").expect("old");
        let bam = std::fs::read(dir.join("in.bam")).expect("bam");
        // the input of this case
        let kind = rng.below(10);
        let input = match kind {
            0 => {
                // BGZF-compressed SAM, by the reference's bgzip
                let o = Command::new(&bgzip)
                    .arg("-c")
                    .arg(dir.join("in.sam"))
                    .output()
                    .expect("bgzip");
                std::fs::write(dir.join("in.sam.gz"), o.stdout).expect("write");
                c.hit("sam.gz");
                "in.sam.gz"
            }
            1 => {
                // damaged BAM: cut, a flipped bit, no EOF block, junk after
                let mut b = bam.clone();
                match rng.below(4) {
                    0 => b.truncate(40 + rng.below(b.len() as u64 - 40) as usize),
                    1 => {
                        let i = rng.below(b.len() as u64) as usize;
                        b[i] ^= 1 << rng.below(8);
                    }
                    2 => b.truncate(b.len() - 28),
                    _ => b.extend((0..=rng.below(40)).map(|_| rng.below(256) as u8)),
                }
                std::fs::write(dir.join("bad.bam"), b).expect("write");
                c.hit("damaged");
                "bad.bam"
            }
            2 => {
                // not BGZF: plain gzip of the BAM's data, uncompressed SAM, plain gzip SAM,
                // a FASTA, an index, an empty file
                let mut data = Vec::new();
                flate2::read::MultiGzDecoder::new(&bam[..])
                    .read_to_end(&mut data)
                    .expect("gunzip");
                let bytes = match rng.below(6) {
                    0 => {
                        let mut e =
                            flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
                        e.write_all(&data).expect("gz");
                        e.finish().expect("gz")
                    }
                    1 => text.as_bytes().to_vec(),
                    2 => {
                        let mut e =
                            flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
                        e.write_all(text.as_bytes()).expect("gz");
                        e.finish().expect("gz")
                    }
                    3 => b">c0 desc\nACGT\nAC\n".to_vec(),
                    4 => b"BAI\x01\0\0\0\0\0\0\0\0\0\0\0\0".to_vec(),
                    _ => Vec::new(),
                };
                std::fs::write(dir.join("odd.bin"), bytes).expect("write");
                c.hit("odd-input");
                "odd.bin"
            }
            _ => "in.bam",
        };
        let ms = rng
            .pick(&[
                "1", "5", "10", "14", "16", "20", "24", "30", "0", "-3", "40",
            ])
            .to_string();
        let msl = format!("--min-shift={ms}");
        let th = rng.pick(&["1", "2", "4"]).to_string();
        let thl = format!("--threads={th}");
        let form = rng.below(22);
        let mut stdin = None;
        let mut inputs = vec![input, "in2.bam", "old.bai"];
        let args: Vec<&str> = match form {
            0 => vec!["index", input],
            1 => vec!["index", "-b", input],
            2 => vec!["index", "-c", input],
            3 => vec!["index", "--csi", input],
            4 => vec!["index", "-m", &ms, input],
            5 => vec!["index", &msl, input],
            6 => vec!["index", "-c", "-b", input],
            7 => vec!["index", "-o", "out.idx", input],
            8 => vec!["index", "-c", "--output", "o.csi", input],
            9 => vec!["index", input, "legacy.bai"],
            10 => vec!["index", "-M", input, "in2.bam"],
            11 => vec!["index", "-@", &th, input],
            12 => vec!["index", &thl, "-c", input],
            13 => vec!["index", "-o", "-", input],
            14 => vec!["index", "-c", "-o", "-", input],
            15 => {
                stdin = Some(input);
                vec!["index", "-"]
            }
            16 => vec!["index", input, "in2.bam"],
            17 => vec![
                "index",
                rng.pick(&["-M", "-b"]),
                "-o",
                "x.bai",
                input,
                "in2.bam",
            ],
            18 => vec!["index", "-o", "nodir/x.bai", input],
            19 => vec!["index", "-M", input, "missing.bam"],
            20 => vec!["index", input, "old.bai"],
            _ => vec![
                "index",
                rng.pick(&["-m", "-@"]),
                rng.pick(&["z", "", "9x", "99999999999"]),
                input,
            ],
        };
        if form == 21 && rng.chance(30) {
            inputs.retain(|i| *i != "old.bai");
        }
        c.hit(match form {
            0..=6 => "form-plain",
            7..=9 => "form-output",
            10 | 19 => "form-multi",
            11 | 12 => "form-threads",
            13 | 14 => "form-stdout",
            15 => "form-stdin",
            _ => "form-error",
        });
        let unthreaded: Option<Vec<&str>> = match form {
            11 => Some(vec!["index", input]),
            12 => Some(vec!["index", "-c", input]),
            _ => None,
        };
        let r = index_case(
            &mut c,
            &dir,
            &what,
            &inputs,
            &args,
            unthreaded.as_deref(),
            stdin,
        );
        if r.0 == 0 && matches!(form, 0..=6 | 10..=12) {
            idxstats_own_index(&mut c, &dir, &what, input);
        }
        // index_case alternates the stdin mode: the reference's result decides nothing more
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "{what} ({}):\n{}",
                dir.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    let n = iters;
    assert_stages(
        "index",
        seed,
        &stages,
        &[
            ("bam", n),
            ("command", n),
            ("index-ok", by_chance(n / 3)),
            ("index-refused", by_chance(n / 20)),
            ("csi-written", by_chance(n / 20)),
            ("bai-written", by_chance(n / 10)),
            ("idxstats-own-index", by_chance(n / 5)),
            ("sam.gz", by_chance(n / 20)),
            ("damaged", by_chance(n / 20)),
            ("odd-input", by_chance(n / 20)),
            ("form-stdout", by_chance(n / 20)),
            ("form-stdin", by_chance(n / 50)),
            ("form-multi", by_chance(n / 20)),
            ("unsorted", by_chance(n / 50)),
            ("big", by_chance(n / 50)),
        ],
    );
}

/// `index` with stdout and stderr in one pipe or file: a warning, then the index on stdout;
/// the usage text.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn index_merged_streams_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    // a reference longer than 2^28: -m 1 is adjusted with a warning, then the CSI goes to
    // stdout after it
    let sam = "@SQ\tSN:big\tLN:300000000\n@SQ\tSN:s\tLN:1000\nr1\t0\tbig\t100\t60\t4M\t*\t0\t0\tACGT\t*\nr2\t0\ts\t5\t60\t4M\t*\t0\t0\tACGT\t*\n";
    std::fs::write(tmp.path().join("m.sam"), sam).expect("write");
    let bam = tmp.path().join("m.bam");
    let r = reference(
        &exe,
        &[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &bam.to_string_lossy(),
            &tmp.path().join("m.sam").to_string_lossy(),
        ],
        &tmp.path().join("m.sam"),
    );
    assert_eq!(r.0, 0);
    let bs = bam.to_string_lossy().into_owned();
    let mut fails = Vec::new();
    let mut runs = 0;
    for args in [
        vec!["index", "-m", "1", "-o", "-", bs.as_str()],
        vec!["index"],
        vec!["index", "-c", "-o", "-", bs.as_str()],
        vec!["index", "-o", "-", bs.as_str()],
    ] {
        for how in [Merged::Pipe, Merged::File] {
            let (rc, ro) = run_merged(&exe, &args, how, &tmp.path().join("ref.out"));
            let (oc, oo) = run_merged(&our_exe(), &args, how, &tmp.path().join("our.out"));
            // the reference's stderr lines end in CR/LF; its stdout is binary
            let ro = {
                let s = b"bases.\r\n";
                match ro.windows(s.len()).position(|w| w == s) {
                    Some(at) => [&ro[..at], b"bases.\n", &ro[at + s.len()..]].concat(),
                    None if args.len() == 1 => crlf_to_lf(&ro),
                    None => ro,
                }
            };
            runs += 1;
            // a BGZF tail compares inflated (D1)
            let split = |v: &[u8]| -> Vec<u8> {
                match v.windows(4).position(|w| w == [0x1f, 0x8b, 8, 4]) {
                    Some(at) => [&v[..at], &normalise(&v[at..])[..]].concat(),
                    None => v.to_vec(),
                }
            };
            if rc != oc || split(&ro) != split(&oo) {
                fails.push(format!(
                    "{} ({how:?}): exit ref={rc} ours={oc}\n--- ref\n{}\n--- ours\n{}",
                    args.join(" "),
                    String::from_utf8_lossy(&ro),
                    String::from_utf8_lossy(&oo)
                ));
            }
        }
    }
    println!("index merged streams: {runs} runs");
    assert_eq!(runs, 8);
    assert!(fails.is_empty(), "{}", fails.join("\n\n"));
}

// ---------------------------------------------------------------- phase 2a: faidx, fqidx

/// A random FASTA (or FASTQ) text: names with and without descriptions (tab or space),
/// long names, duplicates; line widths 1..80, a shorter last line, lower case, IUPAC and N;
/// LF or CR/LF; blank lines; no final newline; and (`broken`) layouts that must fail:
/// an uneven line, a stray character, '@' in FASTA / '>' in FASTQ, a short quality.
fn rand_fastx(r: &mut Rng, fastq: bool, broken: bool) -> Vec<u8> {
    let crlf = r.chance(15);
    let eol: &[u8] = if crlf { b"\r\n" } else { b"\n" };
    let n = 1 + r.below(6) as usize;
    let mut names: Vec<String> = Vec::new();
    let mut o = Vec::new();
    if r.chance(10) {
        o.extend_from_slice(eol);
    }
    for k in 0..n {
        let name = if k > 0 && r.chance(10) {
            names[r.below(names.len() as u64) as usize].clone()
        } else if r.chance(10) {
            (0..50 + r.below(150))
                .map(|_| (b'a' + r.below(26) as u8) as char)
                .collect()
        } else {
            let base = r.pick(&["chr", "seq", "c", "HLA-A*01:01", "x.y", "s|1|", "n"]);
            format!("{base}{k}")
        };
        names.push(name.clone());
        o.push(if fastq { b'@' } else { b'>' });
        o.extend_from_slice(name.as_bytes());
        match r.below(5) {
            0 => o.extend_from_slice(b" some description"),
            1 => o.extend_from_slice(b"\tdesc\twith tabs"),
            _ => {}
        }
        o.extend_from_slice(eol);
        let len = match r.below(10) {
            0 => 0,
            1 => 1 + r.below(5),
            _ => 1 + r.below(900),
        } as usize;
        let width = 1 + r.below(80) as usize;
        let alphabet: &[u8] = if r.chance(20) {
            b"ACGTNacgtnRYKMSWBDHV"
        } else {
            b"ACGT"
        };
        let seq: Vec<u8> = (0..len)
            .map(|_| alphabet[r.below(alphabet.len() as u64) as usize])
            .collect();
        let last = k + 1 == n;
        let mut lines: Vec<Vec<u8>> = seq.chunks(width).map(<[u8]>::to_vec).collect();
        if broken && r.chance(40) && lines.len() > 2 {
            let i = r.below(lines.len() as u64 - 1) as usize;
            if r.chance(50) {
                lines[i].push(b'A');
            } else {
                lines[i].pop();
            }
        }
        for (j, l) in lines.iter().enumerate() {
            o.extend_from_slice(l);
            if !(last && j + 1 == lines.len() && !fastq && r.chance(20)) {
                o.extend_from_slice(eol);
            }
        }
        if fastq {
            o.push(b'+');
            if r.chance(20) {
                o.extend_from_slice(name.as_bytes());
            }
            o.extend_from_slice(eol);
            let mut q: Vec<u8> = (0..len).map(|_| b'!' + r.below(60) as u8).collect();
            if broken && r.chance(30) && !q.is_empty() {
                q.pop();
            }
            for (j, l) in q.chunks(width).enumerate() {
                o.extend_from_slice(l);
                if !(last && (j + 1) * width >= q.len() && r.chance(20)) {
                    o.extend_from_slice(eol);
                }
            }
        }
        if r.chance(10) {
            o.extend_from_slice(eol);
        }
    }
    if broken && r.chance(30) {
        let at = r.below(o.len() as u64) as usize;
        let junk = r.pick(&["@", ">", "x", "\r", "\0", " "]);
        o.splice(at..at, junk.bytes());
    }
    o
}

/// A random region string over `names`.
fn rand_region(r: &mut Rng, names: &[String]) -> String {
    let name = if names.is_empty() || r.chance(10) {
        "missing".to_string()
    } else {
        names[r.below(names.len() as u64) as usize].clone()
    };
    let b = r.below(1000) + 1;
    let e = b + r.below(300);
    match r.below(12) {
        0 | 1 => name,
        2 => format!("{name}:{b}"),
        3 => format!("{name}:-{e}"),
        4 => format!("{{{name}}}:{b}-{e}"),
        5 => format!("{name}:{b},{}-{e}", r.below(10)),
        6 => format!("{name}:0-{e}"),
        7 => format!("{name}:{e}-{b}"),
        8 => format!("{name}:{b}.5-{e}"),
        9 => format!("{name}:{b}-{e}x"),
        _ => format!("{name}:{b}-{e}"),
    }
}

/// The names a FASTA/FASTQ text declares (the first word of each header).
fn fastx_names(text: &[u8], fastq: bool) -> Vec<String> {
    let mark = if fastq { b'@' } else { b'>' };
    text.split(|&c| c == b'\n')
        .filter(|l| l.first() == Some(&mark))
        .map(|l| {
            let l = &l[1..];
            let end = l
                .iter()
                .position(u8::is_ascii_whitespace)
                .unwrap_or(l.len());
            String::from_utf8_lossy(&l[..end]).into_owned()
        })
        .collect()
}

/// faidx output files as compared. Two named effects of the platforms:
/// * `--write-index` writes `<output>.fai` with C stdio `fopen(..., "w")`, which on Windows
///   is text mode: the reference's lines end in CR/LF, Linux's (and ours) in LF. Only for
///   that file, on the reference side (stage `win32-text-fai`).
/// * The `.gzi` of a BGZF output (`<output>.gzi`) is compared as it is: its compressed
///   offsets are the reference's (ledger D1 ended for libdeflate outputs).
fn faidx_files(
    c: &mut Check<'_>,
    files: &BTreeMap<String, Vec<u8>>,
    output: Option<&str>,
    reference: bool,
) -> BTreeMap<String, Vec<u8>> {
    let mut m = files.clone();
    if let Some(out) = output {
        let fai = format!("{out}.fai");
        if reference && let Some(v) = m.get_mut(&fai) {
            let lf = crlf_to_lf(v);
            if lf != *v {
                c.hit("win32-text-fai");
                *v = lf;
            }
        }
    }
    m
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn faidx_and_fqidx_match_the_reference() {
    use std::io::Write as _;
    let exe = samtools();
    let bgzip = exe.with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(bgzip.is_file(), "{} not found", bgzip.display());
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-faidx")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut c = Check::new(&exe, &dir);
        let what = format!("case {case}");
        let fastq = rng.chance(35);
        let broken = rng.chance(20);
        let text = rand_fastx(&mut rng, fastq, broken);
        let names = fastx_names(&text, fastq);
        let ext = if fastq { "fq" } else { "fa" };
        // the input: plain, BGZF by the reference's bgzip (with or without its .gzi),
        // plain gzip
        let kind = rng.below(10);
        let input = match kind {
            0..=2 => {
                let mut cmd = Command::new(&bgzip);
                cmd.arg("-c");
                let with_gzi = rng.chance(50);
                if with_gzi {
                    cmd.arg("-i")
                        .arg("-I")
                        .arg(dir.join(format!("in.{ext}.gz.gzi")));
                }
                let mut child = cmd
                    .stdin(Stdio::piped())
                    .stdout(Stdio::piped())
                    .spawn()
                    .expect("bgzip");
                let mut w = child.stdin.take().expect("stdin");
                let data = text.clone();
                let th = std::thread::spawn(move || {
                    let _ = w.write_all(&data);
                });
                let o = child.wait_with_output().expect("bgzip");
                let _ = th.join();
                std::fs::write(dir.join(format!("in.{ext}.gz")), o.stdout).expect("write");
                c.hit("bgzf-input");
                format!("in.{ext}.gz")
            }
            3 => {
                let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
                e.write_all(&text).expect("gz");
                std::fs::write(dir.join(format!("in.{ext}.gz")), e.finish().expect("gz"))
                    .expect("write");
                c.hit("gzip-input");
                format!("in.{ext}.gz")
            }
            _ => {
                std::fs::write(dir.join(format!("in.{ext}")), &text).expect("write");
                format!("in.{ext}")
            }
        };
        let mut inputs: Vec<String> = vec![input.clone()];
        if dir.join(format!("{input}.gzi")).is_file() {
            inputs.push(format!("{input}.gzi"));
        }
        // a region file
        let nreg = 1 + rng.below(5);
        let mut regs = Vec::new();
        for _ in 0..nreg {
            regs.push(rand_region(&mut rng, &names));
        }
        let reg_eol = if rng.chance(20) { "\r\n" } else { "\n" };
        let mut rtext = regs.join(reg_eol);
        if rng.chance(70) {
            rtext.push_str(reg_eol);
        }
        // a NUL inside a line (kgetline keeps each hgets chunk up to its NUL only), with a
        // short tail, a tail across a newline, or a tail longer than the first chunks
        let mut rbytes = rtext.into_bytes();
        if rng.chance(15) && !rbytes.is_empty() {
            let at = rng.below(rbytes.len() as u64) as usize;
            let tail: Vec<u8> = match rng.below(3) {
                0 => b"junk".to_vec(),
                1 => b"j\nchr".to_vec(),
                _ => vec![b'x'; 200 + rng.below(1200) as usize],
            };
            let mut ins = vec![0u8];
            ins.extend(tail);
            rbytes.splice(at..at, ins);
            c.hit("region-file-nul");
        }
        std::fs::write(dir.join("regs.txt"), rbytes).expect("regs");
        inputs.push("regs.txt".into());
        let cmd = if fastq && rng.chance(70) {
            "fqidx"
        } else {
            "faidx"
        };
        let mut args: Vec<String> = vec![cmd.into()];
        let mut output: Option<String> = None;
        let form = rng.below(10);
        let threads = rng.chance(10);
        if form == 0 {
            // build the index only, maybe with named index files
            if rng.chance(30) {
                args.extend(["--fai-idx".into(), "named.fai".into()]);
            }
            if rng.chance(20) {
                args.extend(["--gzi-idx".into(), "named.gzi".into()]);
            }
            if rng.chance(10) {
                args.extend(["-o".into(), "built.fai".into()]);
            }
            args.push(input.clone());
            c.hit("form-build");
        } else {
            if rng.chance(40) {
                let n = rng.pick(&["0", "1", "5", "60", "7", "-3", "x", "100000"]);
                args.extend(["-n".into(), n.into()]);
            }
            if rng.chance(40) {
                args.push("-c".into());
            }
            if rng.chance(30) {
                args.push("-i".into());
            }
            if rng.chance(25) {
                let m = rng.pick(&[
                    "rc",
                    "no",
                    "sign",
                    "custom,+,-",
                    "custom,only",
                    "custom,a,b,c",
                    "bad",
                ]);
                args.extend(["--mark-strand".into(), m.into()]);
            }
            if cmd == "faidx" && fastq && rng.chance(60) {
                args.push("-f".into());
            }
            if rng.chance(30) {
                let o = rng
                    .pick(&["out.txt", "out.gz", "out.bgz", "out.bgzf"])
                    .to_string();
                args.extend(["-o".into(), o.clone()]);
                if rng.chance(50) {
                    args.push("--write-index".into());
                }
                if o != "out.txt" && rng.chance(30) {
                    let l = rng.pick(&["0", "1", "4", "9", "12", "-1"]);
                    args.push(format!("--output-fmt-option=level={l}"));
                }
                output = Some(o);
                c.hit("form-output");
            }
            if rng.chance(30) {
                args.extend(["-r".into(), "regs.txt".into()]);
                c.hit("form-region-file");
            }
            if threads {
                args.extend(["-@".into(), "2".into()]);
            }
            args.push(input.clone());
            let k = rng.below(4) as usize;
            // A name of a broken file can hold a NUL; no caller can pass one
            // in an argument, where the text ends at it. The region file keeps such names.
            let as_argument = |s: String| match s.find('\0') {
                Some(at) => s[..at].to_string(),
                None => s,
            };
            for _ in 0..k {
                args.push(as_argument(rand_region(&mut rng, &names)));
            }
            if k == 0 && !args.iter().any(|a| a == "-r") {
                args.push(as_argument(
                    names.first().cloned().unwrap_or_else(|| "x".into()),
                ));
            }
            c.hit("form-fetch");
        }
        let argv: Vec<&str> = args.iter().map(String::as_str).collect();
        let ins: Vec<&str> = inputs.iter().map(String::as_str).collect();
        c.flip = !c.flip;
        let mode = if c.flip {
            StdinMode::Pipe
        } else {
            StdinMode::File
        };
        let exe_p = exe.clone();
        let (mut r, mut rf) = side_run(&mut c, &exe_p, &dir, "ref", &ins, &argv, None, mode);
        if threads {
            let un: Vec<&str> = argv
                .iter()
                .copied()
                .filter(|a| *a != "-@" && *a != "2")
                .collect();
            let r0 = side_run(&mut c, &exe_p, &dir, "ref0", &ins, &un, None, mode);
            if r0 == (r.clone(), rf.clone()) {
                c.hit("threads-same-reference");
            } else {
                c.hit("threads-change-reference");
                (r, rf) = r0;
            }
        }
        let (o, of) = side_run(&mut c, &our_exe(), &dir, "ours", &ins, &argv, None, mode);
        c.hit("command");
        let name = format!("{what} [{}] (stdin {mode:?})", args.join(" "));
        c.same(&name, &r, &o, Cmp::All(&argv));
        let rf = faidx_files(&mut c, &rf, output.as_deref(), true);
        let of = faidx_files(&mut c, &of, output.as_deref(), false);
        if rf != of {
            let mut msg = format!(
                "{name}: files differ: ref {:?} ours {:?}",
                rf.keys(),
                of.keys()
            );
            for (k, v) in &rf {
                if of.get(k) != Some(v) {
                    let _ = write!(
                        msg,
                        "\n  {k}:\n--- ref\n{}\n--- ours\n{}",
                        String::from_utf8_lossy(&v[..v.len().min(600)]),
                        of.get(k)
                            .map_or_else(String::new, |w| String::from_utf8_lossy(
                                &w[..w.len().min(600)]
                            )
                            .into_owned())
                    );
                }
            }
            c.fail(msg);
        }
        c.hit(if r.0 == 0 { "exit-0" } else { "exit-nonzero" });
        let e = String::from_utf8_lossy(&r.2);
        for (needle, stage) in [
            ("Ignoring duplicate sequence", "duplicate"),
            ("Different line length", "uneven-line"),
            ("Truncated sequence", "truncated"),
            ("not found in FASTA file", "not-found"),
            ("Zero length sequence", "zero-length"),
            ("Cannot index files compressed with gzip", "gzip-refused"),
            ("Format error", "format-error"),
            ("Range is ambiguous", "ambiguous"),
            ("Discarding fractional part", "fraction"),
        ] {
            if e.contains(needle) {
                c.hit(stage);
            }
        }
        if !r.1.is_empty() {
            c.hit("stdout-sequence");
        }
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "{what} ({}):\n{}",
                dir.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    let n = iters;
    assert_stages(
        "faidx",
        seed,
        &stages,
        &[
            ("command", n),
            ("form-build", by_chance(n / 20)),
            ("form-fetch", by_chance(n / 2)),
            ("form-output", by_chance(n / 10)),
            ("form-region-file", by_chance(n / 10)),
            ("region-file-nul", by_chance(n / 20)),
            ("bgzf-input", by_chance(n / 10)),
            ("gzip-input", by_chance(n / 40)),
            ("exit-0", by_chance(n / 3)),
            ("exit-nonzero", by_chance(n / 20)),
            ("stdout-sequence", by_chance(n / 4)),
            ("not-found", by_chance(n / 20)),
            ("truncated", by_chance(n / 20)),
        ],
    );
}

/// `faidx` with stdout and stderr in one pipe or file: sequences written through the
/// 128 KiB `hFILE` of fd 1 and messages straight to stderr, so a message lands at a buffer
/// boundary of the output; with `-c` the run goes on after missing regions.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn faidx_merged_streams_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut rng = Rng(seed());
    let mut fa = Vec::new();
    for s in 0..3 {
        fa.extend_from_slice(format!(">s{s}\n").as_bytes());
        let seq: Vec<u8> = (0..120_000)
            .map(|_| b"ACGT"[rng.below(4) as usize])
            .collect();
        for l in seq.chunks(60) {
            fa.extend_from_slice(l);
            fa.push(b'\n');
        }
    }
    let p = tmp.path().join("m.fa");
    std::fs::write(&p, &fa).expect("write");
    let ps = p.to_string_lossy().into_owned();
    assert_eq!(reference(&exe, &["faidx", &ps], &p).0, 0);
    let mut fails = Vec::new();
    let mut runs = 0;
    for args in [
        vec![
            "faidx",
            "-c",
            &ps,
            "s0",
            "zz",
            "s1",
            "s2:5-70000",
            "yy",
            "s2",
        ],
        vec!["faidx", &ps, "s0", "s1", "zz", "s2"],
        vec![
            "faidx",
            "-c",
            "-n",
            "7",
            &ps,
            "s1:1-50000",
            "s1:200000-300000",
            "qq",
            "s0",
        ],
        vec!["faidx", "-h"],
    ] {
        for how in [Merged::Pipe, Merged::File] {
            let (rc, ro) = run_merged(&exe, &args, how, &tmp.path().join("ref.out"));
            let (oc, oo) = run_merged(&our_exe(), &args, how, &tmp.path().join("our.out"));
            // the sequences have no CR: only the reference's message lines end in CR/LF
            let ro = crlf_to_lf(&ro);
            runs += 1;
            if rc != oc || ro != oo {
                let at = ro
                    .iter()
                    .zip(&oo)
                    .position(|(a, b)| a != b)
                    .unwrap_or(ro.len().min(oo.len()));
                fails.push(format!(
                    "{} ({how:?}): exit ref={rc} ours={oc}, {} vs {} bytes, first difference at {at}:\n--- ref\n{}\n--- ours\n{}",
                    args.join(" "),
                    ro.len(),
                    oo.len(),
                    String::from_utf8_lossy(&ro[at.saturating_sub(80)..(at + 200).min(ro.len())]),
                    String::from_utf8_lossy(&oo[at.saturating_sub(80)..(at + 200).min(oo.len())]),
                ));
            }
        }
    }
    println!("faidx merged streams: {runs} runs");
    assert_eq!(runs, 8);
    assert!(fails.is_empty(), "{}", fails.join("\n\n"));
}

// ---------------------------------------------------------------- phase 2a: dict

/// `s` with every occurrence of `from` replaced by `to`.
fn replace_bytes(s: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    if from.is_empty() {
        return s.to_vec();
    }
    let mut o = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i..].starts_with(from) {
            o.extend_from_slice(to);
            i += from.len();
        } else {
            o.push(s[i]);
            i += 1;
        }
    }
    o
}

/// `dict` on random FASTA/FASTQ, plain, BGZF (the reference's `bgzip`), gzip, damaged gzip
/// (cut, a flipped byte, junk after the end) and standard input; every option. Two named
/// adjustments:
/// * `UR:file://<absolute path>`: each program runs in its own folder, so each side's
///   folder is replaced by `@DIR@` in its own output (stage `ur-path`);
/// * `-o FILE` is written with C stdio `fopen(..., "w")`, text mode on Windows: the
///   reference's CR/LF become LF in that file only (stage `win32-text-dict`).
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn dict_matches_the_reference() {
    use std::io::{Read as _, Write as _};
    const END: &str = "truncated or damaged, the dictionary is incomplete\n";
    let exe = samtools();
    let bgzip = exe.with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    let seed = seed();
    let iters = iters();
    println!("seed {seed}, {iters} cases");
    let mut rng = Rng(seed);
    let keep = tempfile::Builder::new()
        .prefix("opaqs-dict")
        .tempdir()
        .expect("tmp");
    let mut total = Vec::new();
    let mut stages = BTreeMap::new();
    for case in 0..iters {
        let dir = keep.path().join(format!("case{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut c = Check::new(&exe, &dir);
        let what = format!("case {case}");
        let fastq = rng.chance(15);
        let broken = rng.chance(10);
        let mut text = rand_fastx(&mut rng, fastq, broken);
        if rng.chance(15) {
            // names that the alias rules look at
            text.extend_from_slice(
                rng.pick(&[
                    ">chrM\nAC\n",
                    ">MT x\nGG\n",
                    ">chrMT\nT\n",
                    ">M\nA\n",
                    ">chr\nC\n",
                ])
                .as_bytes(),
            );
        }
        let names = fastx_names(&text, fastq);
        let gz = |d: &[u8]| {
            let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
            e.write_all(d).expect("gz");
            e.finish().expect("gz")
        };
        let (input, bytes): (&str, Vec<u8>) = match rng.below(8) {
            0 => {
                let mut child = Command::new(&bgzip)
                    .arg("-c")
                    .stdin(Stdio::piped())
                    .stdout(Stdio::piped())
                    .spawn()
                    .expect("bgzip");
                let mut w = child.stdin.take().expect("stdin");
                let data = text.clone();
                let th = std::thread::spawn(move || {
                    let _ = w.write_all(&data);
                });
                let out = child.wait_with_output().expect("bgzip");
                let _ = th.join();
                c.hit("bgzf");
                ("in.fa.gz", out.stdout)
            }
            1 => {
                c.hit("gzip");
                ("in.fa.gz", gz(&text))
            }
            2 => {
                let mut z = gz(&text);
                match rng.below(3) {
                    0 => z.truncate(10 + rng.below(z.len() as u64 - 10) as usize),
                    1 => {
                        let i = 10 + rng.below(z.len() as u64 - 10) as usize;
                        z[i] ^= 1 << rng.below(8);
                    }
                    _ => z.extend_from_slice(b"trailing junk\n>zz\nACGT\n"),
                }
                c.hit("damaged-gzip");
                ("in.fa.gz", z)
            }
            _ => ("in.fa", text.clone()),
        };
        std::fs::write(dir.join(input), &bytes).expect("write");
        // an alt file
        let mut alt = String::from("@SQ\tSN:x\n\n");
        for n in names.iter().filter(|_| rng.chance(40)) {
            alt.push_str(&format!("{n}\tsomething\n"));
        }
        alt.push_str("notaname\n");
        std::fs::write(dir.join("alts.txt"), alt).expect("alt");
        let mut args: Vec<String> = vec!["dict".into()];
        if rng.chance(30) {
            args.extend(["-a".into(), "GRCh37 x".into()]);
        }
        if rng.chance(30) {
            args.push(rng.pick(&["-A", "--alias", "--alternative-name"]).into());
        }
        if rng.chance(30) {
            args.push(rng.pick(&["-H", "--no-header"]).into());
        }
        if rng.chance(25) {
            args.extend(["-l".into(), rng.pick(&["alts.txt", "missing.alt"]).into()]);
        }
        if rng.chance(25) {
            args.extend(["--species".into(), "Homo sapiens".into()]);
        }
        let uri = rng.chance(50);
        if uri {
            args.extend(["-u".into(), "ftp://example.org/x.fa".into()]);
        }
        let out_file = rng.chance(20);
        if out_file {
            args.extend(["-o".into(), "out.dict".into()]);
        }
        if rng.chance(5) {
            args.push(rng.pick(&["-x", "-h", "-?"]).into());
        }
        let stdin = rng.chance(20);
        if stdin {
            c.hit("stdin");
        } else if rng.chance(5) {
            args.push("nofile.fa".into());
        } else {
            args.push(input.into());
        }
        let argv: Vec<&str> = args.iter().map(String::as_str).collect();
        let ins = [input, "alts.txt"];
        c.flip = !c.flip;
        let mode = if c.flip {
            StdinMode::Pipe
        } else {
            StdinMode::File
        };
        let exe_p = exe.clone();
        let st = stdin.then_some(input);
        let (r, rf) = side_run(&mut c, &exe_p, &dir, "ref", &ins, &argv, st, mode);
        let (o, of) = side_run(&mut c, &our_exe(), &dir, "ours", &ins, &argv, st, mode);
        c.hit("command");
        // each side's folder in UR:file://...
        let fix = |c: &mut Check<'_>, side: &str, v: &[u8]| -> Vec<u8> {
            let d = dir.join(side).to_string_lossy().into_owned();
            let w = replace_bytes(v, d.as_bytes(), b"@DIR@");
            if w != v {
                c.hit("ur-path");
            }
            w
        };
        let r = (r.0, fix(&mut c, "ref", &r.1), r.2);
        let o = (o.0, fix(&mut c, "ours", &o.1), o.2);
        let name = format!("{what} [{}] (stdin {mode:?})", args.join(" "));
        // Ledger D17: a file that cannot be read to its end gives no dictionary, where the
        // reference lists the contigs it saw, exit status 0. Then an independent decoder cannot
        // read the file either, or the reference has fewer contigs than the FASTQ has records
        let refused = (r.0, o.0) == (0, 1) && String::from_utf8_lossy(&o.2).ends_with(END);
        let r = if refused {
            let sq = |v: &[u8]| {
                v.split(|&b| b == b'\n')
                    .filter(|l| l.starts_with(b"@SQ"))
                    .count()
            };
            let listed = sq(&r.1) + rf.get("out.dict").map_or(0, |v| sq(v));
            let mut sink = Vec::new();
            let mut z = flate2::read::MultiGzDecoder::new(&bytes[..]);
            let whole = !bytes.starts_with(&[31, 139]) || z.read_to_end(&mut sink).is_ok();
            let started = r.1.starts_with(&o.1) && o.2.starts_with(&r.2);
            if (whole && (!fastq || listed >= names.len())) || !started {
                c.fail(format!(
                    "{name}: refused, but the reference has it all: {listed} contigs"
                ));
            }
            c.hit("d17-dict-of-a-damaged-file");
            o.clone()
        } else {
            r
        };
        c.same(&name, &r, &o, Cmp::All(&argv));
        let mut rf2 = BTreeMap::new();
        for (k, v) in &rf {
            let mut v = fix(&mut c, "ref", v);
            if k == "out.dict" {
                let lf = crlf_to_lf(&v);
                if lf != v {
                    c.hit("win32-text-dict");
                }
                v = lf;
            }
            rf2.insert(k.clone(), v);
        }
        let of2: BTreeMap<String, Vec<u8>> = of
            .iter()
            .map(|(k, v)| (k.clone(), fix(&mut c, "ours", v)))
            .collect();
        if refused {
            rf2.clone_from(&of2);
        }
        if rf2 != of2 {
            c.fail(format!(
                "{name}: files differ:\n--- ref\n{:?}\n--- ours\n{:?}",
                rf2.iter()
                    .map(|(k, v)| (k, String::from_utf8_lossy(v)))
                    .collect::<Vec<_>>(),
                of2.iter()
                    .map(|(k, v)| (k, String::from_utf8_lossy(v)))
                    .collect::<Vec<_>>()
            ));
        }
        c.hit(if r.0 == 0 { "exit-0" } else { "exit-nonzero" });
        if r.1.windows(4).any(|w| w == b"\tAH:")
            || rf2.values().any(|v| v.windows(4).any(|w| w == b"\tAH:"))
        {
            c.hit("alt-tag");
        }
        if r.1.windows(4).any(|w| w == b"\tAN:")
            || rf2.values().any(|v| v.windows(4).any(|w| w == b"\tAN:"))
        {
            c.hit("alias-tag");
        }
        if r.1.windows(4).any(|w| w == b"\tM5:") {
            c.hit("m5");
        }
        merge(&mut stages, &c.stages);
        if c.fails.is_empty() {
            let _ = std::fs::remove_dir_all(&dir);
        } else {
            total.push(format!(
                "{what} ({}):\n{}",
                dir.display(),
                c.fails.join("\n")
            ));
        }
    }
    if !total.is_empty() {
        let kept = keep.keep();
        panic!(
            "seed {seed}: {} of {iters} cases differ (kept in {}):\n{}",
            total.len(),
            kept.display(),
            total.join("\n\n")
        );
    }
    let n = iters;
    assert_stages(
        "dict",
        seed,
        &stages,
        &[
            ("command", n),
            ("m5", by_chance(n / 3)),
            ("bgzf", by_chance(n / 20)),
            ("gzip", by_chance(n / 20)),
            ("damaged-gzip", by_chance(n / 20)),
            ("stdin", by_chance(n / 10)),
            ("ur-path", by_chance(n / 10)),
            ("alt-tag", by_chance(n / 40)),
            ("alias-tag", by_chance(n / 10)),
            ("exit-nonzero", by_chance(n / 50)),
        ],
    );
}

// ---------------------------------------------------------------- phase 2b: view

/// A coordinate-sorted SAM for `view`: 1-3 contigs (sometimes none), read groups with and
/// without a library, `@PG` lines naming `pg` (the program each side adds, so that ID
/// uniqueness and `PP` chaining can be compared), pairs (mates on other contigs, unmapped
/// mates, trailing unplaced pairs), every CIGAR kind including `B`, typed tags. Returns the
/// text and the contig names.
fn rand_view_sam(r: &mut Rng, pg: &str) -> (String, Vec<String>) {
    let mut h = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    let nctg = if r.chance(8) {
        0
    } else {
        1 + r.below(3) as usize
    };
    let mut lens = Vec::new();
    let mut names = Vec::new();
    for i in 0..nctg {
        let len = match r.below(4) {
            0 => 60_000 + r.below(200_000),
            1 => 2_000 + r.below(20_000),
            _ => 20_000 + r.below(60_000),
        };
        lens.push(len);
        names.push(format!("c{i}"));
        h.push_str(&format!("@SQ\tSN:c{i}\tLN:{len}"));
        if r.chance(30) {
            h.push_str(&format!("\tUR:file:/x/c{i}.fa"));
        }
        h.push('\n');
    }
    for (g, lb) in [
        ("g0", Some("L0")),
        ("g1", Some("L1")),
        ("g2", None),
        ("g3", Some("L0")),
    ] {
        if r.chance(80) {
            h.push_str(&format!("@RG\tID:{g}\tSM:s"));
            if let Some(l) = lb {
                h.push_str(&format!("\tLB:{l}"));
            }
            h.push('\n');
        }
    }
    match r.below(5) {
        0 => {}
        1 => h.push_str("@PG\tID:prog1\tPN:x\n"),
        2 => h.push_str(&format!(
            "@PG\tID:prog1\tPN:x\n@PG\tID:{pg}\tPN:{pg}\tPP:prog1\tVN:1\n"
        )),
        3 => h.push_str(&format!(
            "@PG\tID:{pg}\tPN:{pg}\n@PG\tID:{pg}.1\tPN:{pg}\tPP:{pg}\n@PG\tID:b\tPN:b\n"
        )),
        _ => h.push_str(&format!(
            "@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\tPP:nope\n@PG\tID:{pg}\tPN:{pg}\tPP:a\n"
        )),
    }
    if r.chance(20) {
        h.push_str("@CO\tsome comment\n");
    }
    let mut recs: Vec<(i64, i64, String)> = Vec::new();
    let npairs = 3 + r.below(40);
    let tags_for = |r: &mut Rng| -> String {
        let mut t = String::new();
        if r.chance(80) {
            t.push_str(&format!(
                "\tRG:Z:{}",
                r.pick(&["g0", "g1", "g2", "g3", "g9"])
            ));
        }
        if r.chance(60) {
            t.push_str(&format!(
                "\tBC:Z:{}",
                r.pick(&["ACGT", "TGCA", "AATTCCGG", "A"])
            ));
        }
        if r.chance(60) {
            t.push_str(&format!("\tNM:i:{}", r.below(6)));
        }
        if r.chance(30) {
            t.push_str(&format!("\tXA:A:{}", r.pick(&["a", "z", "!", "~"])));
        }
        if r.chance(30) {
            t.push_str(&format!(
                "\tXF:f:{}",
                r.pick(&["0.5", "-3.25", "1e+20", "0"])
            ));
        }
        if r.chance(20) {
            t.push_str(&format!("\tXI:i:-{}", r.below(300)));
        }
        if r.chance(15) {
            t.push_str("\tXB:B:c,1,-2,3");
        }
        if r.chance(15) {
            t.push_str("\tXH:H:BEEF");
        }
        t
    };
    for p in 0..npairs {
        let name = format!("q{p}");
        let l1 = 10 + r.below(60) as usize;
        let seq = |r: &mut Rng, n: usize| -> String {
            (0..n)
                .map(|_| ['A', 'C', 'G', 'T', 'N'][r.below(5) as usize])
                .collect()
        };
        let qual = |r: &mut Rng, n: usize| -> String {
            if r.chance(15) {
                "*".into()
            } else {
                (0..n).map(|_| (b'!' + r.below(41) as u8) as char).collect()
            }
        };
        let cigar = |r: &mut Rng, n: usize| -> (String, usize) {
            let a = n / 2;
            let b = n - a;
            // n >= 10 here; the B forms feed `-B` (bam_remove_B): B in the middle, at the
            // start (refused), longer than the query before it (refused), several in a row,
            // next to soft clips, at the end (ignored), after an insertion
            match r.below(19) {
                0 => (format!("2S{}M", n - 2), n),
                1 => (format!("3H{n}M2H"), n),
                2 => (format!("{a}M1I{}M", b - 1), n),
                3 => (format!("{a}M2D{b}M"), n),
                4 => (format!("{a}M300N{b}M"), n),
                5 => (format!("{a}={}X{}=", 1, b - 1), n),
                6 => (format!("{a}M2B{b}M"), n),
                7 => (format!("1S{}M1S", n - 2), n),
                8 => (format!("2B{n}M"), n),
                9 => (format!("1M3B{}M", n - 1), n),
                10 => (format!("{a}M1B1B{b}M"), n),
                11 => (format!("2S1B{}M", n - 2), n),
                12 => (format!("{a}M2B2S{}M", b - 2), n),
                13 => (format!("{n}M3B"), n),
                14 => (format!("{a}M1I2B{}M", b - 1), n),
                15 => (format!("3S2B1S{}M", n - 4), n),
                _ => (format!("{n}M"), n),
            }
        };
        let place = |r: &mut Rng| -> Option<(usize, i64)> {
            if nctg == 0 || r.chance(10) {
                None
            } else {
                let t = r.below(nctg as u64) as usize;
                if r.chance(3) {
                    // at or past the reference end (bam_sanitize trims or unmaps these)
                    return Some((t, (lens[t] - 3 + r.below(8)) as i64));
                }
                Some((t, 1 + r.below(lens[t].saturating_sub(200).max(1)) as i64))
            }
        };
        let a = place(r);
        let paired = r.chance(80);
        let b = if paired { place(r) } else { None };
        let mut write =
            |r: &mut Rng, me: Option<(usize, i64)>, mate: Option<(usize, i64)>, first: bool| {
                let mut flag = 0u32;
                if paired {
                    flag |= 1 | if first { 64 } else { 128 };
                    if mate.is_none() {
                        flag |= 8;
                    }
                    if r.chance(40) {
                        flag |= 2;
                    }
                    if r.chance(30) {
                        flag |= 32;
                    }
                }
                if me.is_none() {
                    flag |= 4;
                }
                if r.chance(25) {
                    flag |= 16;
                }
                for (bit, pct) in [(256u32, 8), (512, 8), (1024, 12), (2048, 6)] {
                    if r.chance(pct) {
                        flag |= bit;
                    }
                }
                let (rname, pos, cig, n) = match me {
                    Some((t, p)) => {
                        let (c, n) = cigar(r, l1);
                        (names[t].clone(), p, c, n)
                    }
                    None => ("*".into(), 0, "*".to_string(), l1),
                };
                let (rnext, pnext) = match (mate, me) {
                    (Some((t, p)), Some((tm, _))) if t == tm => ("=".to_string(), p),
                    (Some((t, p)), _) => (names[t].clone(), p),
                    (None, _) => ("*".into(), 0),
                };
                let mapq = if me.is_some() { r.below(70) } else { 0 };
                let line = format!(
                    "{name}\t{flag}\t{rname}\t{pos}\t{mapq}\t{cig}\t{rnext}\t{pnext}\t0\t{}\t{}{}",
                    seq(r, n),
                    qual(r, n),
                    tags_for(r)
                );
                let key = me.map_or((i64::MAX, 0), |(t, p)| (t as i64, p));
                recs.push((key.0, key.1, line));
            };
        write(r, a, b, true);
        if paired {
            write(r, b, a, false);
        }
    }
    recs.sort_by_key(|x| (x.0, x.1));
    let mut t = h;
    for (_, _, l) in recs {
        t.push_str(&l);
        t.push('\n');
    }
    (t, names)
}

/// A random region argument: a contig with or without coordinates (thousands separators,
/// open ends, out of range, reversed), an unknown name, `*`, `.`, braces.
fn rand_view_region(r: &mut Rng, names: &[String]) -> String {
    let n = if names.is_empty() || r.chance(10) {
        r.pick(&["nope", "c9", "*", ".", "{c0}"]).to_string()
    } else {
        names[r.below(names.len() as u64) as usize].clone()
    };
    if n == "*" || n == "." || r.chance(25) {
        return n;
    }
    let a = 1 + r.below(90_000);
    let b = a + r.below(40_000);
    match r.below(9) {
        0 => format!("{n}:{a}"),
        1 => format!("{n}:{a}-"),
        2 => format!("{n}:-{b}"),
        3 => format!("{n}:{a},000-{b}"),
        4 => format!("{n}:{b}-{a}"),
        5 => format!("{n}:0-{b}"),
        6 => format!("{n}:{a}-{b}x"),
        _ => format!("{n}:{a}-{b}"),
    }
}

/// A random BED file: 3-column and 2-column (1-based) lines, comments, track/browser lines,
/// leading space, CRLF, an unknown contig, sometimes a bad line.
fn rand_view_bed(r: &mut Rng, names: &[String]) -> Vec<u8> {
    let mut s = String::new();
    let eol = if r.chance(20) { "\r\n" } else { "\n" };
    for _ in 0..=r.below(8) {
        let n = if names.is_empty() || r.chance(10) {
            "cX".to_string()
        } else {
            names[r.below(names.len() as u64) as usize].clone()
        };
        let a = r.below(90_000);
        let b = a + 1 + r.below(30_000);
        match r.below(12) {
            0 => s.push_str(&format!("# comment{eol}")),
            1 => s.push_str(&format!("track name=x{eol}")),
            2 => s.push_str(&format!("browser position x{eol}")),
            3 => s.push_str(&format!("{n}\t{a}{eol}")),
            4 => s.push_str(&format!("  {n}  {a}   {b} extra{eol}")),
            5 => s.push_str(eol),
            6 if r.chance(20) => s.push_str(&format!("{n}\t{b}\t{a}{eol}")),
            7 if r.chance(20) => s.push_str(&format!("{n}{eol}")),
            _ => s.push_str(&format!("{n}\t{a}\t{b}{eol}")),
        }
    }
    s.into_bytes()
}

/// A random filter expression from the `hts_expr.c` grammar: every operator and function,
/// SAM symbols and tags, numbers in every form, strings with escapes, regular expressions
/// that TRE (the reference) and glibc (this port) read the same way, now and then a
/// syntax or regex error.
fn rand_expr(r: &mut Rng, depth: u32) -> String {
    let atom = |r: &mut Rng| -> String {
        match r.below(10) {
            0 => r
                .pick(&[
                    "0", "1", "-3", "2.5", "0x10", "1e3", "inf", "nan", "00.5", ".5",
                ])
                .to_string(),
            1 => r
                .pick(&[
                    "\"ACGT\"",
                    "\"\"",
                    "\"g1\"",
                    "\"a\\\"b\"",
                    "\"tab\\there\"",
                    "\"L0\"",
                ])
                .to_string(),
            2..=5 => r
                .pick(&[
                    "pos",
                    "mapq",
                    "flag",
                    "flag.paired",
                    "flag.read1",
                    "flag.reverse",
                    "flag.dup",
                    "flag.secondary",
                    "flag.unmap",
                    "flag.munmap",
                    "flag.qcfail",
                    "flag.supplementary",
                    "flag.proper_pair",
                    "flag.mreverse",
                    "flag.read2",
                    "qname",
                    "rname",
                    "rnext",
                    "mrname",
                    "cigar",
                    "seq",
                    "qual",
                    "endpos",
                    "rlen",
                    "qlen",
                    "sclen",
                    "hclen",
                    "ncigar",
                    "tlen",
                    "mpos",
                    "pnext",
                    "refid",
                    "mrefid",
                    "library",
                ])
                .to_string(),
            6 | 7 => r
                .pick(&[
                    "[RG]", "[BC]", "[NM]", "[XA]", "[XF]", "[XI]", "[ZZ]", "[XH]", "[XB]",
                ])
                .to_string(),
            8 => {
                let f = r.pick(&[
                    "length", "min", "max", "avg", "sqrt", "log", "exp", "exists",
                ]);
                let arg = r.pick(&["qname", "seq", "qual", "[BC]", "mapq", "[ZZ]", "\"abc\""]);
                format!("{f}({arg})")
            }
            _ => {
                let f = r.pick(&["pow", "default"]);
                let a = r.pick(&["mapq", "[NM]", "[ZZ]", "2"]);
                let b = r.pick(&["2", "0.5", "[XI]", "\"x\""]);
                format!("{f}({a}, {b})")
            }
        }
    };
    if depth == 0 || r.chance(30) {
        let a = atom(r);
        return match r.below(8) {
            0 => format!("!{a}"),
            1 => format!("-{a}"),
            2 => format!("~{a}"),
            _ => a,
        };
    }
    if r.chance(12) {
        let subject = r.pick(&[
            "qname", "rname", "[BC]", "[RG]", "seq", "cigar", "[ZZ]", "library",
        ]);
        let re = r.pick(&[
            "^q1",
            "1$",
            "q[0-9]+",
            "^c[01]$",
            "A.G",
            "(AC|GT)+",
            "^g[13]",
            "[^ACGT]",
            "T{2,}",
            "x|",
            "q?1",
            "M",
            ".",
            "^$",
            "AAT+C",
            "[[:digit:]]",
        ]);
        let re = if r.chance(5) {
            r.pick(&["[", "(a"])
        } else {
            re
        };
        let op = if r.chance(50) { "=~" } else { "!~" };
        return format!("{subject} {op} \"{re}\"");
    }
    let op = r.pick(&[
        "*", "/", "%", "+", "-", "&", "^", "|", "<", "<=", ">", ">=", "==", "!=", "&&", "||",
    ]);
    let a = rand_expr(r, depth - 1);
    let b = rand_expr(r, depth - 1);
    let sp = if r.chance(30) { "" } else { " " };
    let e = format!("{a}{sp}{op}{sp}{b}");
    match r.below(10) {
        0 => format!("({e}"),
        1 => format!("{e})"),
        2 => format!("{e} junk"),
        3..=5 => format!("({e})"),
        _ => e,
    }
}

/// The `@PG` lines made comparable: this port's name becomes samtools' (the inputs of the
/// two sides name their own program, see [`rand_view_sam`]); `VN:` and `CL:` of every
/// `@PG` line are dropped (the version and the command line naming the EXE differ by
/// design, ledger D2).
fn pg_normalise(v: &[u8], ours: bool) -> Vec<u8> {
    let s = String::from_utf8_lossy(v).into_owned();
    let mut o = String::new();
    for l in s.split_inclusive('\n') {
        if l.starts_with("BGZF blocks ")
            && let Some(at) = l.find(" raw ")
        {
            // the compressed bytes hold the @PG lines too (D2): content only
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

/// The `Failed regex:` line: its text is the regex library's (`regerror`: TRE in the
/// Windows reference, glibc in this port and on Linux, ledger D5); the line itself, and so
/// the failure, must be there on both sides. Returns the stderr with that text blanked,
/// and how many lines it changed.
fn regex_wording(e: &[u8]) -> (Vec<u8>, usize) {
    let mut out = Vec::new();
    let mut n = 0;
    for l in e.split_inclusive(|&c| c == b'\n') {
        if l.starts_with(b"Failed regex: ") {
            out.extend_from_slice(b"Failed regex: <regerror text>\n");
            n += 1;
        } else {
            out.extend_from_slice(l);
        }
    }
    (out, n)
}

/// The context of one `view` case: the inputs made for it.
struct ViewCtx {
    names: Vec<String>,
    has_bam: bool,
    has_gz: bool,
    qnames: Vec<String>,
}

/// Random `view` arguments over every option group; returns (args, output file named by
/// `-o` if any, `--write-index` asked, `@PG` kept).
fn rand_view_args(
    r: &mut Rng,
    cx: &ViewCtx,
    c: &mut Check<'_>,
) -> (Vec<String>, Option<String>, bool, bool) {
    let mut a: Vec<String> = Vec::new();
    let push = |a: &mut Vec<String>, s: &[&str]| a.extend(s.iter().map(|x| (*x).to_string()));
    // header and count modes
    match r.below(8) {
        0 => push(&mut a, &["-h"]),
        1 => push(&mut a, &["-H"]),
        2 => push(&mut a, &["-c"]),
        3 => push(&mut a, &["-h", "--no-header"]),
        _ => {}
    }
    let mut keep_pg = false;
    if r.chance(55) {
        push(&mut a, &["--no-PG"]);
    } else {
        keep_pg = true;
    }
    // output
    let mut out = None;
    let mut write_index = false;
    match r.below(14) {
        0 => {
            push(&mut a, &["-o", "out.bam"]);
            out = Some("out.bam".to_string());
        }
        1 => {
            push(&mut a, &["-o", "out.sam"]);
            out = Some("out.sam".to_string());
        }
        2 => {
            push(&mut a, &["-o", "out.sam.gz"]);
            out = Some("out.sam.gz".to_string());
        }
        3 => push(&mut a, &["-b"]),
        4 => push(&mut a, &["-u"]),
        5 => push(&mut a, &["-1"]),
        6 => push(
            &mut a,
            &[
                "-O",
                r.pick(&[
                    "bam",
                    "sam",
                    "sam.gz",
                    "bam,level=0",
                    "sam,level=3",
                    "BAM",
                    "vcf",
                    "bogus",
                ]),
            ],
        ),
        7 => push(
            &mut a,
            &[
                "--output-fmt-option",
                r.pick(&["level=1", "level=0", "nope=1", "block_size=100"]),
                "-b",
            ],
        ),
        8 => {
            let o = r.pick(&["out.x", "out.txt", "out.bam##idx##out.bai", "dir/out.bam"]);
            push(&mut a, &["-o", o]);
            out = Some(o.to_string());
        }
        // fix B: FASTQ / FASTA output by format (with `fastq_*` options) and by name
        9 => {
            push(
                &mut a,
                &[
                    "-O",
                    r.pick(&[
                        "fastq",
                        "fasta",
                        "FASTQ",
                        "fq",
                        "fa.gz",
                        "fastq.gz",
                        "fastq,fastq_rnum",
                        "fastq,fastq_casava,fastq_aux=RG",
                        "fasta,fastq_aux",
                        "fastq,fastq_aux=RG,XA,fastq_rnum",
                        "fastq,fastq_umi=RG,fastq_barcode=RG,fastq_casava",
                        "fastq,fastq_umi=R",
                        "fastq,level=1",
                    ]),
                ],
            );
            if r.chance(25) {
                // a tag list with commas goes through --output-fmt-option only
                push(
                    &mut a,
                    &[
                        "--output-fmt-option",
                        r.pick(&["fastq_aux=RG,NM", "fastq_umi=XA,RG", "fastq_rnum"]),
                    ],
                );
            }
            c.hit("view-fastx-output");
        }
        10 => {
            let o = r.pick(&["out.fq", "out.fq.gz", "out.fa", "out.fasta.gz", "out.fastq"]);
            push(&mut a, &["-o", o]);
            if r.chance(30) {
                push(&mut a, &["-u"]);
            }
            out = Some(o.to_string());
            c.hit("view-fastx-output");
        }
        _ => {}
    }
    if r.chance(20) {
        // two `.bai` names of the five: with one of four, `write-index-bai-same` came out
        // at 1-7 a seed and 0 once, under its floor of 1
        let o = r.pick(&[
            "out.bam",
            "out.sam.gz",
            "out.bam##idx##out.bam.bai",
            "out.sam",
            "out.bam##idx##out.bai",
        ]);
        if !a.iter().any(|x| x == "-o") {
            push(&mut a, &["-o", o]);
            out = Some(o.to_string());
        }
        push(&mut a, &["--write-index"]);
        write_index = true;
        c.hit("view-write-index");
    }
    if r.chance(12) {
        push(&mut a, &["-U", r.pick(&["un.sam", "un.bam", "-", "un.fq"])]);
        c.hit("view-unselected");
    }
    if r.chance(10) {
        push(&mut a, &["--save-counts", r.pick(&["counts.json", "-"])]);
    }
    // record filters
    let flags = [
        "0x10",
        "16",
        "PAIRED",
        "UNMAP,MUNMAP",
        "DUP",
        "SECONDARY,SUPPLEMENTARY",
        "READ1",
        "0",
        "0x900",
        "4",
        "read2,dup",
        "2048",
        "0x4",
        "PROPER_PAIR",
    ];
    let bad_flags = ["nope", "-1", "PAIRED,", ""];
    for opt in [
        "-f",
        "-F",
        "-G",
        "--rf",
        "--incl-flags",
        "--excl-flags",
        "--require-flags",
    ] {
        if r.chance(10) {
            let f = if r.chance(8) {
                r.pick(&bad_flags)
            } else {
                r.pick(&flags)
            };
            push(&mut a, &[opt, f]);
            c.hit("view-flags");
        }
    }
    if r.chance(12) {
        push(&mut a, &["-q", r.pick(&["0", "20", "50", "70", "x", "-5"])]);
    }
    if r.chance(10) {
        push(&mut a, &["-m", r.pick(&["10", "30", "60", "1x"])]);
    }
    if r.chance(8) {
        push(&mut a, &["-l", r.pick(&["L0", "L1", "L9"])]);
    }
    if r.chance(10) {
        push(&mut a, &["-r", r.pick(&["g0", "g1", "g9"])]);
    }
    if r.chance(8) {
        push(
            &mut a,
            &["-R", r.pick(&["rg.txt", "^rg.txt", "missing.txt"])],
        );
        c.hit("view-rg-file");
    }
    if r.chance(6) {
        push(&mut a, &["-n"]);
    }
    if r.chance(8) {
        push(&mut a, &["-N", r.pick(&["names.txt", "^names.txt"])]);
        c.hit("view-names-file");
    }
    if r.chance(10) {
        push(
            &mut a,
            &[
                "-d",
                r.pick(&[
                    "BC", "BC:ACGT", "NM:2", "XA:z", "RG:g1", "XF:0.5", "X", "BCx", "XI:-5",
                ]),
            ],
        );
        c.hit("view-tag");
    }
    if r.chance(6) {
        push(
            &mut a,
            &[
                "-D",
                r.pick(&["BC:tv.txt", "RG;tv.txt", "BC:missing", "BCtv"]),
            ],
        );
    }
    if r.chance(25) {
        let e = rand_expr(r, 2);
        push(&mut a, &["-e", &e]);
        c.hit("view-expr");
    }
    if r.chance(6) {
        let e = rand_expr(r, 1);
        push(&mut a, &["--input-fmt-option", &format!("filter={e}")]);
        c.hit("view-filter-option");
    }
    // record edits
    if r.chance(10) {
        push(
            &mut a,
            &[
                "-x",
                r.pick(&["NM", "BC,RG", "^NM,BC", "XA,XF,XI", "N", "NM,", "NMX"]),
            ],
        );
        c.hit("view-tag-edit");
    }
    if r.chance(6) {
        push(&mut a, &["--keep-tag", r.pick(&["RG", "BC,NM", "XB"])]);
    }
    if r.chance(15) {
        push(&mut a, &["-B"]);
        c.hit("view-remove-b-option");
    }
    if r.chance(8) {
        push(
            &mut a,
            &["--add-flags", r.pick(&["DUP", "1024", "QCFAIL,DUP"])],
        );
    }
    if r.chance(8) {
        push(
            &mut a,
            &["--remove-flags", r.pick(&["DUP", "PAIRED", "0xfff"])],
        );
    }
    if r.chance(8) {
        push(&mut a, &["-p"]);
    }
    if r.chance(12) {
        // bam_sanitize (crate::sanitize): every keyword, and combinations
        push(
            &mut a,
            &[
                r.pick(&["-z", "--sanitize"]),
                r.pick(&[
                    "off",
                    "none",
                    "bogus",
                    "on",
                    "all",
                    "*",
                    "pos",
                    "pos,unmap",
                    "cigar",
                    "cigar,unmap",
                    "mqual,unmap,aux",
                    "cigarx",
                    "cigdup",
                    "on,pos,cigarx",
                    "aux",
                    ",,pos,,cigar",
                ]),
            ],
        );
        c.hit("view-sanitize");
    }
    if r.chance(4) {
        push(&mut a, &["--remove-ur"]);
    }
    if r.chance(5) {
        push(&mut a, &["-t", "ref.fai"]);
    }
    if r.chance(5) {
        push(&mut a, &["-@", r.pick(&["2", "0", "x"])]);
    }
    if r.chance(3) {
        push(
            &mut a,
            &[r.pick(&["--bogus", "-Y", "-?", "--help", "-o", "--rf"])],
        );
        c.hit("view-odd-option");
    }
    // input and regions
    let wants_index = r.chance(50);
    let input = if cx.has_bam && (r.chance(55) || (wants_index && r.chance(85))) {
        "in.bam"
    } else if cx.has_gz && r.chance(30) {
        "in.sam.gz"
    } else if r.chance(10) {
        "-"
    } else {
        "in.sam"
    };
    if r.chance(15) {
        push(
            &mut a,
            &[
                r.pick(&["-L", "--region-file", "--regions-file", "--target-file"]),
                r.pick(&["reg.bed", "reg.bed", "missing.bed", "-"]),
            ],
        );
        c.hit("view-bed");
    }
    if r.chance(10) {
        push(&mut a, &["-M"]);
    }
    if r.chance(6) && !a.iter().any(|x| x == "-c") {
        push(&mut a, &["--fetch-pairs"]);
        c.hit("view-fetch-pairs");
    }
    let xidx = r.chance(6);
    if xidx {
        push(&mut a, &["-X"]);
    }
    a.push(input.to_string());
    if xidx {
        let ix = if input == "in.bam" {
            "in.bam.bai"
        } else {
            "in.sam.gz.csi"
        };
        a.push(r.pick(&[ix, ix, "missing.bai"]).to_string());
    }
    if wants_index {
        for _ in 0..=r.below(4) {
            a.push(rand_view_region(r, &cx.names));
        }
        c.hit("view-regions");
    }
    let _ = &cx.qnames;
    // @PG kept only for plain SAM output: in a BGZF stream the longer program name of this
    // port moves the block boundaries (ledger D2)
    let targets: Vec<&String> = a
        .windows(2)
        .filter(|w| w[0] == "-o" || w[0] == "-U")
        .map(|w| &w[1])
        .collect();
    let bgzf_out = a
        .iter()
        .any(|x| ["-b", "-u", "-1", "-O", "--output-fmt-option", "-C"].contains(&x.as_str()))
        || targets.iter().any(|x| {
            x.ends_with(".bam") || x.ends_with(".gz") || *x == "out.x" || x.contains("##idx##")
        });
    if keep_pg && bgzf_out {
        a.insert(0, "--no-PG".into());
        keep_pg = false;
    }
    (a, out, write_index, keep_pg)
}

/// Ledger D17 (q): the outputs of these `view` arguments that go to standard output cannot be
/// told apart there: counts among records, or two streams of records, cut into each other
/// wherever a buffer was full.
fn view_streams_clash(args: &[&str]) -> bool {
    let val = |o: &str| {
        let i = args.iter().rposition(|a| *a == o)?;
        args.get(i + 1).copied()
    };
    let has = |o: &[&str]| args.iter().any(|a| o.contains(a));
    let main = val("-o").unwrap_or("-") == "-";
    let un = val("-U") == Some("-");
    if has(&["-c"]) {
        return false;
    }
    (val("--save-counts") == Some("-") && (main || un)) || (main && un)
}

/// Ledger D17: `view` in a region ends with 1 at a record it cannot process, where samtools 1.25
/// leaves the region without a word (exit status 0). Ours must have said what the reference said
/// up to there, and written what it wrote; without the regions the reference must fail too.
fn view_region_error(
    c: &mut Check<'_>,
    base: &Path,
    args: &[&str],
    stdin: Option<&str>,
    r: &Out,
    o: &Out,
) -> bool {
    const LINE: &str = "samtools view: error reading file \"";
    // (or C crashes at its end, `-c -o FILE`)
    let crash = r.0 == -1_073_741_819 || r.0 == 3_221_225_477u32 as i32;
    if !(r.0 == 0 || crash) || o.0 != 1 {
        return false;
    }
    let said = String::from_utf8_lossy(&o.2).into_owned();
    let Some(p) = said.find(LINE) else {
        return false;
    };
    let end = said[p..].find('\n').map_or(said.len(), |n| p + n + 1);
    let before = crash || r.2.starts_with(&o.2[..p.min(o.2.len())]);
    let text = r.1.is_empty()
        || !r.1.starts_with(b"@")
        || pg_normalise(&r.1, false).starts_with(&pg_normalise(&o.1, true));
    let Some(k) = args.iter().position(|a| {
        ["in.bam", "in.sam.gz", "in.sam", "in.cram", "-"].contains(a)
            && said[p + LINE.len()..].starts_with(a)
    }) else {
        return false;
    };
    let mut whole: Vec<&str> = Vec::new();
    let mut words = args[..=k].iter().copied();
    while let Some(a) = words.next() {
        if a.len() > 8 && "--regions-file".starts_with(a) || a == "--region-file" {
            words.next();
        } else if !["-M", "-X", "-P", "--fetch-pairs", "--use-index"].contains(&a) {
            whole.push(a);
        }
    }
    let exe = c.exe.to_path_buf();
    let mut inputs: Vec<String> = Vec::new();
    for e in std::fs::read_dir(base).expect("dir").flatten() {
        if e.path().is_file() {
            inputs.push(e.file_name().to_string_lossy().into_owned());
        }
    }
    let names: Vec<&str> = inputs.iter().map(String::as_str).collect();
    let (w, _) = side_run(
        c,
        &exe,
        base,
        "whole",
        &names,
        &whole,
        stdin,
        StdinMode::File,
    );
    let ok = before && text && end == said.len() && w.0 == 1;
    if ok {
        c.hit("d17-view-error-in-a-region");
    }
    ok
}

/// Run one `view` case on both sides and compare everything: exit, stdout (BGZF inflated,
/// block sizes kept), stderr, every file written. The two named adjustments: `@PG` lines
/// (`pg_normalise`, only when `@PG` is kept) and the regex library's error text
/// (`regex_wording`). With `--write-index` the index files are not compared with each other
/// (their compressed offsets differ by design, D1); ours is compared with the index the
/// reference builds for our output file.
fn view_case(
    c: &mut Check<'_>,
    base: &Path,
    inputs: &[&str],
    args: &[&str],
    keep_pg: bool,
    ours_inputs: Option<&BTreeMap<String, Vec<u8>>>,
    stdin: Option<&str>,
) {
    c.flip = !c.flip;
    let mode = if c.flip {
        StdinMode::Pipe
    } else {
        StdinMode::File
    };
    let exe = c.exe.to_path_buf();
    let (mut r, mut rf) = side_run(c, &exe, base, "ref", inputs, args, stdin, mode);
    // ledger D13: with `-@ N` the reference reads and writes through a thread pool, and a
    // failure inside it surfaces elsewhere (a record out of order with `--write-index`: no
    // "cannot be indexed" line, "writing index failed" at the end, an empty output file).
    // This port works single-threaded whatever `-@` says: when the reference's result
    // without the option differs from its result with it, ours is compared with the one
    // without (`threads-change-reference`), as `index_case` does.
    if let Some(i) = args.iter().position(|a| *a == "-@")
        && args
            .get(i + 1)
            .is_some_and(|v| v.parse::<u32>().is_ok_and(|n| n > 0))
    {
        let unthreaded: Vec<&str> = args
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != i && *k != i + 1)
            .map(|(_, a)| *a)
            .collect();
        let (r0, rf0) = side_run(c, &exe, base, "ref0", inputs, &unthreaded, stdin, mode);
        // the command line is part of @PG (dropped from the comparison further down)
        let pg = |v: &[u8]| {
            if keep_pg {
                pg_normalise(v, false)
            } else {
                v.to_vec()
            }
        };
        let same = r.0 == r0.0
            && pg(&r.1) == pg(&r0.1)
            && r.2 == r0.2
            && rf.len() == rf0.len()
            && rf
                .iter()
                .zip(&rf0)
                .all(|((k, v), (k0, v0))| k == k0 && pg(v) == pg(v0));
        if same {
            c.hit("threads-same-reference");
        } else {
            c.hit("threads-change-reference");
            r = r0;
            rf = rf0;
        }
    }
    // the variant of the inputs that names this port's program in @PG
    // (each swapped file keeps the modification time of the file it replaces, so that the
    // "index older than data" check sees what the reference saw)
    let saved: Vec<(String, Vec<u8>)> = ours_inputs.map_or_else(Vec::new, |m| {
        m.iter()
            .map(|(k, v)| {
                let p = base.join(k);
                let old = std::fs::read(&p).expect("read");
                let mtime = std::fs::metadata(&p).and_then(|m| m.modified()).ok();
                std::fs::write(&p, v).expect("write");
                if let Some(t) = mtime
                    && let Ok(f) = std::fs::File::options().write(true).open(&p)
                {
                    let _ = f.set_modified(t);
                }
                (k.clone(), old)
            })
            .collect()
    });
    let (mut o, mut of) = side_run(c, &our_exe(), base, "ours", inputs, args, stdin, mode);
    for (k, v) in saved {
        std::fs::write(base.join(k), v).expect("restore");
    }
    c.hit("command");
    // `-c -o FILE`: the count goes through C stdio (fopen "w"), text mode on Windows, so
    // its line ends in CR/LF there (ledger D5)
    if args.contains(&"-c")
        && let Some(i) = args.iter().position(|&x| x == "-o")
        && let Some(f) = args.get(i + 1)
        && let Some(v) = rf.get_mut(*f)
        && v.ends_with(b"\r\n")
    {
        let n = v.len();
        v.remove(n - 2);
        c.hit("win32-text-count");
    }
    let (re, n1) = regex_wording(&r.2);
    let (oe, n2) = regex_wording(&o.2);
    if n1 + n2 > 0 {
        c.hit("regex-error");
    }
    r.2 = re;
    o.2 = oe;
    // ledger D17 (au): `-q` and `-m` with no number: both say so, C ends with 0 and may print
    // counts of 0, or crashes (`-c -o FILE`); the port writes nothing and ends with 1
    let crash = r.0 == -1_073_741_819 || r.0 == 3_221_225_477u32 as i32;
    if o.0 == 1
        && o.1.is_empty()
        && (crash || (r.0 == 0 && r.2 == o.2 && !r.1.iter().any(|b| (b'1'..=b'9').contains(b))))
    {
        let said = String::from_utf8_lossy(&o.2);
        if ["min_mapQ", "min_qlen"]
            .iter()
            .any(|w| said.contains(&format!("samtools view: Incorrect {w} \"")))
        {
            c.hit("d17-view-bad-number");
            return;
        }
    }
    // (`--help` asks for nothing but the help, whatever else stands there)
    let help = args.iter().any(|a| a.len() > 3 && "--help".starts_with(a));
    if view_streams_clash(args) && !(help && o.0 == 0) {
        let said = String::from_utf8_lossy(&o.2).into_owned();
        if o.0 == 1 && said.contains("both written to standard output") {
            c.hit("d17-view-streams-refused");
            return;
        }
        if o.0 == 0 {
            c.fail(format!(
                "view [{}]: two outputs in one stream, exit 0",
                args.join(" ")
            ));
            return;
        }
    }
    if view_region_error(c, base, args, stdin, &r, &o) {
        return;
    }
    // ledger D4: the unset `tid` a failed read of the unmapped tail leaves behind
    if args.contains(&"*") && r.2 != o.2 {
        let (rn, on) = (blank_region_number(&r.2), blank_region_number(&o.2));
        if rn == on {
            r.2 = rn;
            o.2 = on;
            c.hit("d4-unset-tid-after-failed-read");
        }
    }
    if keep_pg {
        r.1 = pg_normalise(&r.1, false);
        o.1 = pg_normalise(&o.1, true);
        for v in rf.values_mut() {
            *v = pg_normalise(v, false);
        }
        for v in of.values_mut() {
            *v = pg_normalise(v, true);
        }
        c.hit("pg-kept");
    }
    let name = format!("view [{}] (stdin {mode:?})", args.join(" ")); // ledger D4: where samtools 1.25 dereferences a NULL output (`-c` with `--write-index`,
    // or `-c -o FILE` ending at an option error) it crashes (Windows status 0xC0000005,
    // Linux SIGSEGV); this port refuses with a message and exit 1
    if r.0 == -1_073_741_819 || r.0 == 3_221_225_477u32 as i32 {
        let refused = o.0 == 1
            && String::from_utf8_lossy(&o.2).contains("(samtools 1.25 crashes here); refused");
        if refused {
            c.hit("d4-crash-refused");
        } else {
            c.fail(format!(
                "{name}: the reference crashed, ours did not refuse: exit {} {:?}",
                o.0,
                String::from_utf8_lossy(&o.2)
            ));
        }
        return;
    } // --write-index: our index against the reference's index of our output
    let idx_names: Vec<String> = of
        .keys()
        .filter(|k| k.ends_with(".csi") || k.ends_with(".bai"))
        .filter(|k| !inputs.contains(&k.as_str()))
        .cloned()
        .collect();
    if args.contains(&"--write-index") && o.0 == 0 {
        for k in &idx_names {
            let ref_idx = rf.remove(k);
            let ours_idx = of.remove(k).unwrap_or_default();
            // our data file is the reference's byte for byte (D1 ended for
            // libdeflate outputs), so its own on-the-fly index must be ours too, virtual
            // offsets included; with @PG kept the files differ by design (D2)
            if !keep_pg && let Some(ri) = &ref_idx {
                if *ri == ours_idx {
                    c.hit("write-index-same-as-reference");
                } else {
                    c.fail(format!(
                        "[{}]: our on-the-fly {k} differs from the reference's own",
                        args.join(" ")
                    ));
                }
            }
            let data = k
                .strip_suffix(".csi")
                .or_else(|| k.strip_suffix(".bai"))
                .unwrap_or(k);
            let d = base.join("ours");
            // the reference's index of our data file; `##idx##NAME.bai` names it apart
            let data_file = if d.join(data).is_file() {
                data.to_string()
            } else if k == "out.bai" {
                "out.bam".to_string()
            } else {
                data.to_string()
            };
            let csi = k.ends_with(".csi");
            let mut a: Vec<&str> = vec!["index"];
            if csi {
                a.push("-c");
            }
            a.extend([data_file.as_str(), "check.idx"]);
            let rr = run_in(&exe, &d, &a, &c.empty, StdinMode::File);
            let built = std::fs::read(d.join("check.idx")).unwrap_or_default();
            let _ = std::fs::remove_file(d.join("check.idx"));
            of.remove("check.idx");
            // a record that `samtools index` will not read (a CIGAR that does not fit SEQ,
            // let through by `view -z cigar`): the reference cannot index its own output
            // either, with the same message; the index is then not checked (our offsets are
            // not the reference's, D1, so its on-the-fly index cannot stand in), the data
            // file is compared below as always
            let own_fails = rr.0 != 0 && {
                let dr = base.join("ref");
                let r2 = run_in(&exe, &dr, &a, &c.empty, StdinMode::File);
                let _ = std::fs::remove_file(dr.join("check.idx"));
                r2.0 != 0 && crlf_to_lf(&r2.2) == crlf_to_lf(&rr.2)
            };
            if own_fails {
                c.hit("write-index-of-a-file-index-cannot-read");
            } else if rr.0 != 0 {
                c.fail(format!(
                    "[{}]: the reference cannot index our {data_file}: {}",
                    args.join(" "),
                    String::from_utf8_lossy(&rr.2)
                ));
            } else if normalise(&built) != ours_idx {
                c.fail(format!(
                    "[{}]: our on-the-fly {k} differs from the reference's index of our output",
                    args.join(" ")
                ));
            } else {
                c.hit(if csi {
                    "write-index-csi-same"
                } else {
                    "write-index-bai-same"
                });
            }
        }
    }
    c.same(&name, &r, &o, Cmp::All(args));
    if rf != of {
        let mut msg = format!(
            "{name}: files differ: ref {:?} ours {:?}",
            rf.keys(),
            of.keys()
        );
        for (k, v) in &rf {
            if let Some(w) = of.get(k)
                && v != w
            {
                let at = v
                    .iter()
                    .zip(w)
                    .position(|(a, b)| a != b)
                    .unwrap_or(v.len().min(w.len()));
                let _ = write!(
                    msg,
                    "\n  {k}: {} vs {} bytes, first difference at {at}:\n  ref {:?}\n  ours {:?}",
                    v.len(),
                    w.len(),
                    String::from_utf8_lossy(&v[at.saturating_sub(40)..(at + 80).min(v.len())]),
                    String::from_utf8_lossy(&w[at.saturating_sub(40)..(at + 80).min(w.len())])
                );
            }
        }
        c.fail(msg);
    }
    c.hit(if r.0 == 0 { "exit-0" } else { "exit-nonzero" });
    if !r.1.is_empty() {
        c.hit("stdout-written");
    }
    if r.1.starts_with(b"BGZF blocks") {
        c.hit("stdout-bgzf");
    }
    if rf.keys().any(|k| k.ends_with(".bam")) {
        c.hit("bam-file");
    }
    let e = String::from_utf8_lossy(&r.2);
    for (needle, stage) in [
        ("Unknown flag", "err-flag"),
        ("Unable to parse expression", "err-expr-parse"),
        ("Couldn't process filter expression", "err-expr-eval"),
        ("specifies an invalid region", "err-region"),
        ("Random alignment retrieval only works", "err-no-index"),
        ("Parse error reading", "err-bed"),
        ("unknown reference name", "warn-region-unknown"),
        ("failed to open", "err-open"),
        ("invalid option", "err-option"),
        ("Usage: samtools view", "usage"),
    ] {
        if e.contains(needle) {
            c.hit(stage);
        }
    }
}

/// `samtools view` against the reference: random SAM inputs (also as BAM and BGZF SAM,
/// indexed), random region lists, BED files, expressions, tag/name/read-group files with
/// NULs and CRLF, every option group, stdin as pipe and as redirected file.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn view_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    println!("seed {seed}, {n} cases");
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for case in 0..n {
        let dir = tmp.path().join(format!("v{case}"));
        std::fs::create_dir_all(&dir).expect("dir");
        let mut r2 = Rng(rng.next());
        let (text_ref, names) = rand_view_sam(&mut Rng(r2.0), "samtools");
        let (text_ours, _) = rand_view_sam(&mut Rng(r2.0), "OpaqsRustySamtools");
        let _ = r2.next();
        std::fs::write(dir.join("in.sam"), &text_ref).expect("sam");
        let qnames: Vec<String> = text_ref
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.split('\t').next().unwrap_or("").to_string())
            .collect();
        // in.bam (+ index) and in.sam.gz (+ csi) made by the reference
        let mut inputs: Vec<String> = vec!["in.sam".into()];
        let ds = dir.to_string_lossy().into_owned();
        let rv = run_in(
            &exe,
            &dir,
            &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
            &c.empty,
            StdinMode::File,
        );
        let has_bam = rv.0 == 0;
        if has_bam {
            inputs.push("in.bam".into());
            let csi = rng.chance(30);
            let ia: &[&str] = if csi {
                &["index", "-c", "in.bam"]
            } else {
                &["index", "in.bam"]
            };
            if run_in(&exe, &dir, ia, &c.empty, StdinMode::File).0 == 0 {
                inputs.push(if csi {
                    "in.bam.csi".into()
                } else {
                    "in.bam.bai".into()
                });
                if csi {
                    // -X names a .bai file: give the CSI under that name too
                    std::fs::copy(dir.join("in.bam.csi"), dir.join("in.bam.bai")).expect("copy");
                    inputs.push("in.bam.bai".into());
                }
                c.hit("indexed-bam");
            }
        }
        let rz = run_in(
            &exe,
            &dir,
            &[
                "view",
                "--no-PG",
                "-O",
                "sam.gz",
                "-h",
                "-o",
                "in.sam.gz",
                "in.sam",
            ],
            &c.empty,
            StdinMode::File,
        );
        let has_gz = rz.0 == 0
            && run_in(
                &exe,
                &dir,
                &["index", "-c", "in.sam.gz"],
                &c.empty,
                StdinMode::File,
            )
            .0 == 0;
        if has_gz {
            inputs.push("in.sam.gz".into());
            inputs.push("in.sam.gz.csi".into());
        } else if rz.0 == 0 {
            inputs.push("in.sam.gz".into());
        }
        // aux files: read groups, names, tag values (NULs, CRLF), BED, a .fai
        let nul = |r: &mut Rng, s: &str| -> Vec<u8> {
            let mut v = s.as_bytes().to_vec();
            if r.chance(15) && !v.is_empty() {
                let at = r.below(v.len() as u64) as usize;
                v.insert(at, 0);
            }
            v
        };
        let eol = if rng.chance(20) { "\r\n" } else { "\n" };
        let rg_text = format!("g0{eol}g3 {eol}\tg9{eol}");
        std::fs::write(dir.join("rg.txt"), nul(&mut rng, &rg_text)).expect("rg");
        let mut nm = String::new();
        for q in qnames.iter().take(1 + rng.below(6) as usize) {
            nm.push_str(q);
            nm.push_str(eol);
        }
        std::fs::write(dir.join("names.txt"), nul(&mut rng, &nm)).expect("names");
        std::fs::write(
            dir.join("tv.txt"),
            nul(&mut rng, &format!("ACGT{eol}g1 TGCA{eol}")),
        )
        .expect("tv");
        std::fs::write(dir.join("reg.bed"), rand_view_bed(&mut rng, &names)).expect("bed");
        let mut fai = String::new();
        for (i, nmn) in names.iter().enumerate() {
            fai.push_str(&format!("{nmn}\t{}\t0\t60\t61\n", 1000 * (i + 1)));
        }
        std::fs::write(dir.join("ref.fai"), fai).expect("fai");
        inputs.extend(["rg.txt", "names.txt", "tv.txt", "reg.bed", "ref.fai"].map(String::from));
        let cx = ViewCtx {
            names: names.clone(),
            has_bam,
            has_gz,
            qnames,
        };
        let (args, _out, _wi, keep_pg) = rand_view_args(&mut rng, &cx, &mut c);
        let ins: Vec<&str> = inputs.iter().map(String::as_str).collect();
        let argv: Vec<&str> = std::iter::once("view")
            .chain(args.iter().map(String::as_str))
            .collect();
        // the PG-naming inputs of our side (in.sam, and BAM/SAM.gz made from it by ours)
        let mut ours_inputs = BTreeMap::new();
        if keep_pg && text_ours != text_ref {
            ours_inputs.insert("in.sam".to_string(), text_ours.clone().into_bytes());
            // the BAM / BGZF SAM and their indexes, made from ours' text the same way
            let tmpd = dir.join("mk");
            let _ = std::fs::remove_dir_all(&tmpd);
            std::fs::create_dir_all(&tmpd).expect("mk");
            std::fs::write(tmpd.join("in.sam"), &text_ours).expect("w");
            for (f, fmt) in [("in.bam", "bam"), ("in.sam.gz", "sam.gz")] {
                if inputs.iter().any(|x| x == f) {
                    let _ = run_in(
                        &exe,
                        &tmpd,
                        &["view", "--no-PG", "-h", "-O", fmt, "-o", f, "in.sam"],
                        &c.empty,
                        StdinMode::File,
                    );
                }
            }
            for (ix, a) in [
                ("in.bam.bai", vec!["index", "in.bam", "in.bam.bai"]),
                ("in.bam.csi", vec!["index", "-c", "in.bam", "in.bam.csi"]),
                (
                    "in.sam.gz.csi",
                    vec!["index", "-c", "in.sam.gz", "in.sam.gz.csi"],
                ),
            ] {
                if inputs.iter().any(|x| x == ix) {
                    // the CSI copied under the .bai name stays a CSI
                    let csi_as_bai = ix == "in.bam.bai" && inputs.iter().any(|x| x == "in.bam.csi");
                    let a: Vec<&str> = if csi_as_bai {
                        vec!["index", "-c", "in.bam", "in.bam.bai"]
                    } else {
                        a
                    };
                    let _ = run_in(&exe, &tmpd, &a, &c.empty, StdinMode::File);
                }
            }
            for f in [
                "in.bam",
                "in.sam.gz",
                "in.bam.bai",
                "in.bam.csi",
                "in.sam.gz.csi",
            ] {
                if inputs.iter().any(|x| x == f)
                    && let Ok(v) = std::fs::read(tmpd.join(f))
                {
                    ours_inputs.insert(f.to_string(), v);
                }
            }
            c.hit("pg-variant-inputs");
        }
        let stdin = if args.iter().any(|a| a == "-") {
            Some(if has_bam && rng.chance(50) {
                "in.bam"
            } else {
                "in.sam"
            })
        } else {
            None
        };
        // stdin for "-" in the inputs folder (side_run reads it from base)
        let _ = ds;
        // G8: `-B` really meets CIGARs with B operators of every shape
        if argv.contains(&"-B") {
            let cigars: Vec<&str> = text_ref
                .lines()
                .filter(|l| !l.starts_with('@'))
                .filter_map(|l| l.split('\t').nth(5))
                .filter(|cg| cg.contains('B'))
                .collect();
            if !cigars.is_empty() {
                c.hit("view-remove-b");
            }
            let first_b = |cg: &str| {
                cg.trim_start_matches(|x: char| x.is_ascii_digit())
                    .starts_with('B')
            };
            for (stage, hit) in [
                ("view-remove-b-start", cigars.iter().any(|cg| first_b(cg))),
                (
                    "view-remove-b-too-long",
                    cigars.iter().any(|cg| cg.starts_with("1M3B")),
                ),
                (
                    "view-remove-b-run",
                    cigars.iter().any(|cg| cg.contains("B1B")),
                ),
                (
                    "view-remove-b-softclip",
                    cigars
                        .iter()
                        .any(|cg| cg.contains("S1B") || cg.contains("S2B") || cg.contains("B2S")),
                ),
            ] {
                if hit {
                    c.hit(stage);
                }
            }
        }
        // ledger D17: `-z` clips a read at its contig's end by its bases, where samtools 1.25
        // counts deleted and skipped positions too; the reference gets those reads clipped
        if clips(&argv[1..], false) {
            let files: BTreeMap<String, Vec<u8>> = inputs
                .iter()
                .filter_map(|x| Some((x.clone(), std::fs::read(dir.join(x)).ok()?)))
                .collect();
            if let Some(clipped) = clipped_files(&exe, &files) {
                c.hit("d17-clip-counts-bases");
                for (k, v) in clipped {
                    if v == files[&k] {
                        continue;
                    }
                    ours_inputs
                        .entry(k.clone())
                        .or_insert_with(|| files[&k].clone());
                    std::fs::write(dir.join(&k), v).expect("write");
                }
            }
        }
        let before = c.fails.len();
        view_case(
            &mut c,
            &dir,
            &ins,
            &argv,
            keep_pg,
            (!ours_inputs.is_empty()).then_some(&ours_inputs),
            stdin,
        );
        // OPAQS_DIFF_KEEP=<folder>: the inputs of a failing case are kept there
        if c.fails.len() > before
            && let Some(keep) = std::env::var_os("OPAQS_DIFF_KEEP")
        {
            let to = Path::new(&keep).join(format!("view-{seed}-{case}"));
            let _ = std::fs::create_dir_all(&to);
            for i in &ins {
                let _ = std::fs::copy(dir.join(i), to.join(i));
            }
            let _ = std::fs::write(to.join("args.txt"), argv.join("\n"));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert_stages(
        "view",
        seed,
        &c.stages,
        &[
            ("command", n),
            ("indexed-bam", by_chance(n / 2)),
            ("exit-0", by_chance(n / 4)),
            ("exit-nonzero", by_chance(n / 20)),
            ("view-regions", by_chance(n / 4)),
            ("view-expr", by_chance(n / 8)),
            ("view-bed", by_chance(n / 15)),
            ("view-flags", by_chance(n / 10)),
            ("view-tag", by_chance(n / 30)),
            ("view-tag-edit", by_chance(n / 20)),
            ("view-write-index", by_chance(n / 20)),
            ("write-index-csi-same", by_chance(n / 80)),
            ("write-index-bai-same", by_chance(n / 200)),
            ("view-unselected", by_chance(n / 20)),
            ("view-fetch-pairs", by_chance(n / 40)),
            ("pg-kept", by_chance(n / 10)),
            ("stdout-written", by_chance(n / 4)),
            ("bam-file", by_chance(n / 40)),
            ("view-remove-b", by_chance(n / 20)),
            ("view-remove-b-start", by_chance(n / 40)),
            ("view-remove-b-too-long", by_chance(n / 40)),
            ("view-remove-b-run", by_chance(n / 40)),
            ("view-remove-b-softclip", by_chance(n / 40)),
            ("view-fastx-output", by_chance(n / 8)),
        ],
    );
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
}

/// glibc `srand(seed); rand()` (TYPE_3; from knowledge of glibc random_r.c), the scramble
/// `samtools view` applies to its subsampling seed on Linux.
fn glibc_rand(seed: u32) -> u32 {
    let seed = if seed == 0 { 1 } else { seed };
    let mut r = vec![0i32; 345];
    r[0] = seed as i32;
    // `int32_t word = seed`: negative for a seed of 2^31 or more (every Schrage step's
    // result fits int32_t, so the i64 arithmetic below is C's)
    let mut w = i64::from(seed as i32);
    for v in r.iter_mut().take(31).skip(1) {
        let hi = w / 127_773;
        let lo = w % 127_773;
        w = 16807 * lo - 2836 * hi;
        if w < 0 {
            w += 2_147_483_647;
        }
        *v = w as i32;
    }
    for i in 31..34 {
        r[i] = r[i - 31];
    }
    for i in 34..345 {
        r[i] = r[i - 31].wrapping_add(r[i - 3]);
    }
    (r[344] as u32) >> 1
}

/// C `printf("%g", d)` for the positive, finite fractions of the subsample test, written
/// independently of the port: precision 6, exponent form when the exponent is < -4 or
/// >= 6, trailing zeros removed.
fn c_g(d: f64) -> String {
    if d == 0.0 {
        return "0".into();
    }
    let e = format!("{d:.5e}");
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let x: i32 = exp.parse().unwrap_or(0);
    let trim = |s: String| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    };
    if (-4..6).contains(&x) {
        let prec = (5 - x).max(0) as usize;
        trim(format!("{d:.prec$}"))
    } else {
        let m = trim(mant.to_string());
        format!("{m}e{}{:02}", if x < 0 { '-' } else { '+' }, x.abs())
    }
}

fn fnv1a(s: &[u8]) -> u32 {
    let mut h: u32 = 2_166_136_261;
    for &c in s {
        if c == 0 {
            break;
        }
        h = (h ^ u32::from(c)).wrapping_mul(16_777_619);
    }
    h
}

fn x31(s: &[u8]) -> u32 {
    let mut it = s.iter().take_while(|&&c| c != 0);
    let Some(&f) = it.next() else { return 0 };
    let mut h = i32::from(f as i8) as u32;
    for &c in it {
        h = (h << 5)
            .wrapping_sub(h)
            .wrapping_add(i32::from(c as i8) as u32);
    }
    h
}

fn wang(mut k: u32) -> u32 {
    k = k.wrapping_add(!(k << 15));
    k ^= k >> 10;
    k = k.wrapping_add(k << 3);
    k ^= k >> 6;
    k = k.wrapping_add(!(k << 11));
    k ^= k >> 16;
    k
}

/// Subsampling (`-s`, `--subsample`, `--subsample-seed`). The Windows reference scrambles
/// the seed with its C runtime's `rand()`, the Linux build (and this port) with glibc's
/// (ledger D5), so the selection itself cannot be compared with the reference's. What is
/// compared instead, against the reference: everything else of the run (the same command
/// without the subsampling options gives the records before selection and the header),
/// and the selection is computed here independently: the `@CO` line, the seed (explicit,
/// or FNV-1a of the header text), glibc's `rand()`, `__ac_Wang_hash(X31(qname) ^ seed)`.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn view_subsample_matches_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let seed = seed();
    let n = iters();
    let mut rng = Rng(seed);
    let mut c = Check::new(&exe, tmp.path());
    for _ in 0..n {
        let (text, _) = rand_view_sam(&mut Rng(rng.next()), "samtools");
        // no @CO lines (the new one would go after them) and no @PG lines
        let text: String = text
            .lines()
            .filter(|l| !l.starts_with("@CO") && !l.starts_with("@PG"))
            .flat_map(|l| [l, "\n"])
            .collect();
        let sam = tmp.path().join("in.sam");
        std::fs::write(&sam, &text).expect("write");
        let frac = rng.pick(&["0.1", "0.5", "0.9", "0.33", "1", "0", "0.000001"]);
        let (opts, explicit): (Vec<String>, Option<u32>) = match rng.below(5) {
            0 => (vec!["--subsample".into(), frac.into()], None),
            1 => {
                let s = rng.below(5000) as u32;
                (
                    vec![
                        "--subsample".into(),
                        frac.into(),
                        "--subsample-seed".into(),
                        s.to_string(),
                    ],
                    Some(s),
                )
            }
            2 => (
                vec![
                    "--subsample".into(),
                    frac.into(),
                    "--subsample-seed".into(),
                    "auto".into(),
                ],
                None,
            ),
            3 => {
                let s = rng.below(40) as u32;
                let f = frac.trim_start_matches('0');
                let f = if f.starts_with('.') {
                    f.to_string()
                } else {
                    ".5".to_string()
                };
                (vec!["-s".into(), format!("{s}{f}")], Some(s))
            }
            _ => {
                let f = frac.trim_start_matches('0');
                let f = if f.starts_with('.') {
                    f.to_string()
                } else {
                    ".5".to_string()
                };
                (vec!["-s".into(), format!("auto{f}")], None)
            }
        };
        let ss = sam.to_string_lossy().into_owned();
        let extra: Vec<&str> = match rng.below(4) {
            0 => vec!["-F", "4"],
            1 => vec!["-q", "10"],
            _ => vec![],
        };
        let mut full_args: Vec<&str> = vec!["view", "-h", "--no-PG"];
        full_args.extend(extra.iter().copied());
        full_args.push(&ss);
        let reff = reference(&exe, &full_args, &c.empty);
        let mut args: Vec<&str> = vec!["view", "-h", "--no-PG"];
        args.extend(extra.iter().copied());
        args.extend(opts.iter().map(String::as_str));
        args.push(&ss);
        let o = ours(&args, &c.empty, StdinMode::File);
        let r = reference(&exe, &args, &c.empty);
        c.hit("command");
        if r.0 != o.0 || r.2 != o.2 {
            c.fail(format!(
                "[{}]: exit/stderr ref {} {:?} ours {} {:?}",
                args.join(" "),
                r.0,
                String::from_utf8_lossy(&r.2),
                o.0,
                String::from_utf8_lossy(&o.2)
            ));
            continue;
        }
        if r.0 != 0 {
            c.hit("refused");
            continue;
        }
        // the expected output from the reference's unsampled run
        let full = String::from_utf8_lossy(&reff.1).into_owned();
        let (hdr, body): (Vec<&str>, Vec<&str>) =
            full.split_inclusive('\n').partition(|l| l.starts_with('@'));
        let hdr_text: String = hdr.concat();
        let f: f64 = {
            let a = opts
                .iter()
                .position(|x| x == "--subsample")
                .map(|i| opts[i + 1].clone());
            if let Some(v) = a {
                v.parse().unwrap_or(0.0)
            } else {
                let s = &opts[opts.iter().position(|x| x == "-s").unwrap_or(0) + 1];
                let p = s.find('.').unwrap_or(0);
                s[p..].parse().unwrap_or(0.0)
            }
        };
        let mut want = String::new();
        if f > 0.0 {
            let seed0 = explicit.unwrap_or_else(|| fnv1a(hdr_text.as_bytes()));
            let seed1 = if seed0 != 0 { glibc_rand(seed0) } else { 0 };
            want.push_str(&hdr_text);
            // %g of the fraction (C: 6 significant digits, exponent form below 1e-4)
            let fs = c_g(f);
            want.push_str(&format!("@CO\tSub-sampled fraction={fs} seed={seed0}\n"));
            for l in &body {
                let q = l.split('\t').next().unwrap_or("");
                let k = wang(x31(q.as_bytes()) ^ seed1);
                if f64::from(k & 0xff_ffff) / f64::from(0x0100_0000u32) < f {
                    want.push_str(l);
                }
            }
            c.hit("sampled");
        } else {
            want = full.clone();
            c.hit("not-sampled");
        }
        if o.1 != want.as_bytes() {
            c.fail(format!(
                "[{}]: ours differs from the computed selection\n--- want\n{want}\n--- ours\n{}",
                args.join(" "),
                String::from_utf8_lossy(&o.1)
            ));
        }
    }
    assert_stages(
        "view subsample",
        seed,
        &c.stages,
        &[("command", n), ("sampled", by_chance(n / 3))],
    );
    assert!(
        c.fails.is_empty(),
        "{} mismatches:\n{}",
        c.fails.len(),
        c.fails.join("\n\n")
    );
}

/// A merged stream of binary stdout and message lines (which land between two `hFILE`
/// writes, possibly inside a BGZF block): the stdout bytes alone, normalised (BGZF
/// inflated, block sizes kept), and each message line (CR/LF as LF) with the number of
/// stdout bytes before it.
fn split_messages(v: &[u8]) -> (Vec<u8>, Vec<(usize, Vec<u8>)>) {
    let mut out = Vec::new();
    let mut msgs = Vec::new();
    let mut i = 0;
    let starts = |b: &[u8]| {
        b.starts_with(b"[E::") || b.starts_with(b"[W::") || b.starts_with(b"samtools view")
    };
    while i < v.len() {
        if starts(&v[i..]) {
            let end = v[i..]
                .iter()
                .position(|&c| c == b'\n')
                .map_or(v.len(), |k| i + k + 1);
            msgs.push((out.len(), crlf_to_lf(&v[i..end])));
            i = end;
        } else {
            out.push(v[i]);
            i += 1;
        }
    }
    (normalise(&out), msgs)
}

/// `view` with stdout and stderr in one pipe / one file: records go through the 128 KiB
/// `hFILE` (SAM) or BGZF blocks (BAM), messages straight to stderr; damaged BAM inputs
/// (cut) and an expression that fails half way, plain and with `-o`.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn view_merged_streams_match_the_reference() {
    let exe = samtools();
    let tmp = tempfile::tempdir().expect("tmp");
    let mut rng = Rng(seed());
    let mut s = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000000\n");
    for i in 0..9000 {
        let len = 60 + rng.below(80) as usize;
        let seq: String = (0..len)
            .map(|_| ['A', 'C', 'G', 'T'][rng.below(4) as usize])
            .collect();
        let qual: String = (0..len)
            .map(|_| (b'!' + rng.below(40) as u8) as char)
            .collect();
        let tag = if i == 6000 { "\tXX:i:1" } else { "\tXX:Z:s" };
        s.push_str(&format!(
            "read{i}\t0\tchr1\t{}\t60\t{len}M\t*\t0\t0\t{seq}\t{qual}{tag}\n",
            1 + i * 100
        ));
    }
    let sam = tmp.path().join("big.sam");
    std::fs::write(&sam, &s).expect("write");
    let bam = tmp.path().join("big.bam");
    let r = reference(
        &exe,
        &[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &bam.to_string_lossy(),
            &sam.to_string_lossy(),
        ],
        &sam,
    );
    assert_eq!(r.0, 0);
    let full = std::fs::read(&bam).expect("bam");
    let mut fails = Vec::new();
    let mut runs = 0;
    let ss = sam.to_string_lossy().into_owned();
    for pct in [31, 64, 97] {
        let cut = full.len() * pct / 100;
        let p = tmp.path().join(format!("cut{cut}.bam"));
        std::fs::write(&p, &full[..cut]).expect("write");
        let ps = p.to_string_lossy().into_owned();
        let cases: Vec<Vec<&str>> = vec![
            vec!["view", "--no-PG", ps.as_str()],
            vec!["view", "-h", "--no-PG", ps.as_str()],
            vec!["view", "-u", "--no-PG", ps.as_str()],
            vec!["view", "--no-PG", "-e", "[XX] =~ \"s\"", ss.as_str()],
            vec!["view", "-c", ps.as_str()],
        ];
        for args in cases {
            for how in [Merged::Pipe, Merged::File] {
                let (rc, ro_raw) = run_merged(&exe, &args, how, &tmp.path().join("ref.out"));
                let (oc, oo) = run_merged(&our_exe(), &args, how, &tmp.path().join("our.out"));
                // the reference's stderr lines end in CR/LF (not its binary stdout)
                let ro = crlf_to_lf(&ro_raw);
                runs += 1;
                let same = if args.contains(&"-u") {
                    // BGZF blocks with messages between them: compare the sequence of
                    // (inflated block, block size) and message lines, in order (D1); only
                    // the reference's message lines lose their CR
                    split_messages(&ro_raw) == split_messages(&oo)
                } else {
                    ro == oo
                };
                if rc != oc || !same {
                    let at = ro
                        .iter()
                        .zip(&oo)
                        .position(|(a, b)| a != b)
                        .unwrap_or(ro.len().min(oo.len()));
                    fails.push(format!(
                        "{} ({how:?}): exit ref={rc} ours={oc}, {} vs {} bytes, first difference at {at}:\n--- ref\n{}\n--- ours\n{}",
                        args.join(" "),
                        ro.len(),
                        oo.len(),
                        String::from_utf8_lossy(&ro[at.saturating_sub(80)..(at + 200).min(ro.len())]),
                        String::from_utf8_lossy(&oo[at.saturating_sub(80)..(at + 200).min(oo.len())]),
                    ));
                }
            }
        }
    }
    println!("view merged streams: {runs} runs");
    assert!(fails.is_empty(), "{}", fails.join("\n\n"));
}
