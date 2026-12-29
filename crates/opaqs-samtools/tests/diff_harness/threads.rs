//! The second run of every differential: our program does each case once more with worker
//! threads and must leave exactly what it left without them, on sound and on damaged input:
//! exit status, stdout, stderr and every file of the case folder.
//!
//! The threads come through `OPAQS_TEST_THREADS`, which a debug build takes as the default
//! of `-@` (`sam_opts::default_threads`): the command line, which the program writes into
//! `@PG CL`, stays the same, and so must every byte. What `-@ N` itself does on the command
//! line is for `process_8.rs`.
//!
//! One line may differ (the only exception to the rule): `sort` says how many files and
//! in-memory blocks it merges as C does with the same `-@`.
use super::Out;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::SystemTime;

pub const VAR: &str = "OPAQS_TEST_THREADS";

/// Gives `c` the worker threads of a second run (`None`: the first run, without any).
pub fn set(c: &mut Command, threads: Option<u32>) {
    match threads {
        Some(n) => c.env(VAR, n.to_string()),
        None => c.env_remove(VAR),
    };
}

type Tree = BTreeMap<PathBuf, (Vec<u8>, SystemTime)>;

/// Every file below `dirs`, folders as well (their content is `/`).
fn tree(dirs: &[PathBuf]) -> Tree {
    let mut t = Tree::new();
    let mut todo = dirs.to_vec();
    while let Some(d) = todo.pop() {
        let Ok(l) = std::fs::read_dir(&d) else {
            continue;
        };
        for e in l.flatten() {
            let p = e.path();
            let Ok(m) = std::fs::symlink_metadata(&p) else {
                continue;
            };
            let when = m.modified().unwrap_or(SystemTime::UNIX_EPOCH);
            if m.is_dir() {
                todo.push(p.clone());
                t.insert(p, (b"/".to_vec(), SystemTime::UNIX_EPOCH));
            } else if let Ok(v) = std::fs::read(&p) {
                t.insert(p, (v, when));
            }
        }
    }
    t
}

/// Makes the folders what they were when `then` was taken; `now` is what they are.
fn restore(then: &Tree, now: &Tree) {
    for (p, (v, _)) in now.iter().rev() {
        if !then.contains_key(p) {
            let _ = if v == b"/" {
                std::fs::remove_dir(p)
            } else {
                std::fs::remove_file(p)
            };
        }
    }
    for (p, (v, when)) in then {
        if now.get(p) == Some(&(v.clone(), *when)) {
            continue;
        }
        if v == b"/" {
            let _ = std::fs::create_dir(p);
        } else {
            std::fs::write(p, v).expect("a file of the case, put back");
            // an index older than its file is worth a message
            let f = std::fs::File::options().write(true).open(p);
            f.and_then(|f| f.set_modified(*when)).expect("its time");
        }
    }
}

/// What a run printed, without the one line that may differ.
fn printed(o: Option<&Out>) -> Option<Out> {
    let (code, out, err) = o.cloned()?;
    let l: Vec<&[u8]> = err
        .split_inclusive(|&c| c == b'\n')
        .filter(|l| !l.starts_with(b"[bam_sort_core] merging from "))
        .collect();
    Some((code, out, l.concat()))
}

fn show(o: Option<&Out>) -> String {
    let Some((code, out, err)) = o else {
        return "stopped at the time limit".into();
    };
    let e = String::from_utf8_lossy(err);
    let cut: String = e.chars().take(1500).collect();
    format!("exit {code}, stdout {} bytes, stderr:\n{cut}", out.len())
}

/// How two runs differ, `None` when they do not.
fn difference(a: &(Option<Out>, Tree), b: &(Option<Out>, Tree)) -> Option<String> {
    let mut m = Vec::new();
    let (oa, ob) = (a.0.as_ref(), b.0.as_ref());
    // a warning of the CRAM compressor comes when the block is finished, with threads some
    // lines later: the same lines then, in another order (ledger D13)
    let later = |o: Option<&Out>| {
        let (code, out, err) = o?;
        let l = String::from_utf8_lossy(err).replace("\r\n", "\n");
        let mut l: Vec<String> = l.lines().map(String::from).collect();
        l.sort();
        let one = l.iter().any(|x| x.starts_with("[W::cram_compress_block3]"));
        one.then(|| (*code, out.clone(), l))
    };
    let moved = later(oa).is_some() && later(oa) == later(ob);
    if printed(oa) != printed(ob) && !moved {
        let first = match (oa, ob) {
            (Some(x), Some(y)) if x.1 != y.1 => {
                let at = x.1.iter().zip(&y.1).position(|(p, q)| p != q);
                format!(" (stdout differs from byte {at:?})")
            }
            _ => String::new(),
        };
        m.push(format!("{}\n  and\n{}{first}", show(oa), show(ob)));
    }
    let new = b.1.keys().filter(|p| !a.1.contains_key(*p));
    for p in a.1.keys().chain(new) {
        let (x, y) = (a.1.get(p).map(|v| &v.0), b.1.get(p).map(|v| &v.0));
        if x != y {
            let l = |v: Option<&Vec<u8>>| v.map(Vec::len);
            m.push(format!("{}: {:?} and {:?} bytes", p.display(), l(x), l(y)));
        }
    }
    (!m.is_empty()).then(|| m.join("\n"))
}

/// The folders a run can write to: its own, and those of the absolute paths among `args`.
fn folders(dir: Option<&Path>, args: &[&str]) -> Vec<PathBuf> {
    let tmp = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let mut v: Vec<PathBuf> = dir.map(Path::to_path_buf).into_iter().collect();
    for a in args {
        let a = a.rsplit('=').next().unwrap_or(a);
        for a in a.split("##idx##") {
            let p = Path::new(a);
            if p.is_absolute()
                && p.starts_with(tmp)
                && let Some(d) = p.parent()
                && d != tmp
                && !v.iter().any(|w| d.starts_with(w))
            {
                v.push(d.to_path_buf());
            }
        }
    }
    v
}

static RUNS: AtomicU64 = AtomicU64::new(0);

/// `sort ... -m M ...` as `sort ... -m n*M ... --no-PG`, `None` for anything else.
fn sort_with_more_memory(args: &[&str], n: u64) -> Option<Vec<String>> {
    if args.first() != Some(&"sort") {
        return None;
    }
    let mut v: Vec<String> = args.iter().map(|a| (*a).to_string()).collect();
    let i = args.iter().position(|a| a.starts_with("-m"))?;
    let (i, cut) = if args[i] == "-m" { (i + 1, 0) } else { (i, 2) };
    let m = args.get(i)?.get(cut..)?;
    let digits = m.trim_end_matches(['k', 'K', 'm', 'M', 'g', 'G']);
    let num = match digits.strip_prefix("0x") {
        Some(h) => u64::from_str_radix(h, 16).ok()?,
        None => digits.parse().ok()?,
    };
    v[i] = format!("{}{}{}", &args[i][..cut], num * n, &m[digits.len()..]);
    v.insert(1, "--no-PG".into());
    Some(v)
}

/// A comparison that contradicts itself (a NaN in the float tag of `sort -t`) gives a result
/// that depends on where `sort` cuts its input into blocks, so on `-m`, in C as here; and
/// `-@ N` means N times that memory. Then the run with threads must be the run without that
/// has the same memory. (Both with `--no-PG`, since the command lines are not the same.)
fn same_with_the_same_memory(
    args: &[&str],
    n: u32,
    dirs: &[PathBuf],
    before: &Tree,
    run: Run,
) -> bool {
    let Some(more) = sort_with_more_memory(args, u64::from(n)) else {
        return false;
    };
    let mut plain = args.to_vec();
    plain.insert(1, "--no-PG");
    let more: Vec<&str> = more.iter().map(String::as_str).collect();
    let got = [(&plain, Some(n)), (&more, None)].map(|(a, t)| {
        restore(before, &tree(dirs));
        let o = run(a, t);
        (o, tree(dirs))
    });
    difference(&got[0], &got[1]).is_none()
}

/// How a harness runs our program: these arguments, this many threads.
pub type Run<'a> = &'a dyn Fn(&[&str], Option<u32>) -> Option<Out>;

/// Runs a case of our program without threads, puts the folders back and runs it with 1, 2,
/// 4 or 11. Panics when the two differ; returns the result.
pub fn twice(exe: &Path, dir: Option<&Path>, args: &[&str], run: Run) -> Option<Out> {
    let ours = exe == Path::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"));
    if !ours || !cfg!(debug_assertions) || std::env::var_os("OPAQS_NO_SECOND_RUN").is_some() {
        return run(args, None);
    }
    let dirs = folders(dir, args);
    let before = tree(&dirs);
    let first = run(args, None);
    let left = tree(&dirs);
    let first = (first, left);
    // which one is a matter of the command line, so that a case can be done again
    let mut h = RUNS.fetch_add(1, Ordering::Relaxed);
    for a in args {
        for b in a.bytes() {
            h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
        }
    }
    let n = [1, 2, 4, 11][(h >> 7) as usize % 4];
    restore(&before, &first.1);
    let o = run(args, Some(n));
    let second = (o, tree(&dirs));
    if let Some(m) = difference(&first, &second) {
        // names with a process id, the clock: is the program equal to itself?
        restore(&before, &second.1);
        let again = run(args, None);
        let again = (again, tree(&dirs));
        if difference(&first, &again).is_none()
            && !same_with_the_same_memory(args, n, &dirs, &before, run)
        {
            restore(&before, &again.1);
            for d in &dirs {
                super::kept(d);
            }
            panic!(
                "our program with {n} threads is not our program without: {args:?} (folders \
                 {dirs:?})\nwithout, and with:\n{m}"
            );
        }
        // the case goes on with what the first run left
        restore(&first.1, &tree(&dirs));
    }
    first.0
}
