//! The upstream cases: `test/consensus/consensus.reg` (driven upstream by
//! `test/regression.sh` twice, with `PARAM` empty and `-@4 -Z4`; stdout only, CR removed).
//! The file is read as it stands; the `INIT` lines (`view --write-index X.sam -o X.bam`) run
//! on this port's own `view`. Every command runs in-process. `-@4 -Z4` is accepted and
//! ignored (ledger D13): the expected files are the same for both runs.
//!
//! `test.pl` has no case for `targetcut` or `phase`, and no regression file names them;
//! their usage is checked by `upstream.rs` (`test_usage_subcommand`).
#![allow(
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::case_sensitive_file_extension_comparisons
)]

use std::path::{Path, PathBuf};

fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn run(args: &[String]) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().cloned());
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let mut inp: &[u8] = b"";
    let code = {
        let mut io = opaqs_samtools::Io {
            stdin: opaqs_samtools::StdinSource::Stream(&mut inp),
            stdin_is_tty: false,
            stdout: &mut out,
            stderr: &mut err,
            posixly_correct: false,
        };
        opaqs_samtools::bamtk::run(&argv, &mut io)
    };
    Run { code, out, err }
}

/// One shell command of a `.reg` line, its words naming files of the folder made paths.
fn words(dir: &Path, cmd: &str) -> Vec<String> {
    cmd.split_whitespace()
        .map(|t| {
            let f = dir.join(t);
            if !t.starts_with('-') && (f.exists() || t.ends_with(".tmp") || t.ends_with(".bam")) {
                f.to_string_lossy().into_owned()
            } else {
                t.to_string()
            }
        })
        .collect()
}

#[test]
fn consensus_reg() {
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path().join("consensus");
    std::fs::create_dir(&dir).expect("mkdir");
    let src = src_dir().join("test/consensus");
    for e in std::fs::read_dir(&src).expect("fixtures").flatten() {
        if e.path().is_file() {
            std::fs::copy(e.path(), dir.join(e.file_name())).expect("copy");
        }
    }
    std::fs::create_dir(dir.join("expected")).expect("mkdir");
    for e in std::fs::read_dir(src.join("expected"))
        .expect("expected")
        .flatten()
    {
        std::fs::copy(e.path(), dir.join("expected").join(e.file_name())).expect("copy");
    }
    let reg = std::fs::read_to_string(src.join("consensus.reg")).expect("reg");
    let mut cases = 0;
    for param in ["", "-@4 -Z4"] {
        for line in reg.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut it = line.splitn(3, char::is_whitespace);
            let (p, exp, cmd) = (
                it.next().unwrap_or(""),
                it.next().unwrap_or(""),
                it.next().unwrap_or("").trim().replace("$PARAM", param),
            );
            let mut out = Vec::new();
            for part in cmd.split(';').map(str::trim) {
                if let Some(rest) = part.strip_prefix("$samtools ") {
                    let r = run(&words(&dir, rest));
                    if p == "INIT" {
                        assert_eq!(r.code, 0, "{part}: {}", String::from_utf8_lossy(&r.err));
                    }
                    out.extend_from_slice(&r.out);
                } else if let Some(f) = part.strip_prefix("cat ") {
                    out.extend_from_slice(&std::fs::read(dir.join(f.trim())).expect("cat"));
                } else if let Some(f) = part.strip_prefix("rm ") {
                    std::fs::remove_file(dir.join(f.trim())).expect("rm");
                } else {
                    panic!("unknown command {part:?}");
                }
            }
            if p == "INIT" {
                continue;
            }
            let got: Vec<u8> = out.into_iter().filter(|&c| c != b'\r').collect();
            let want = std::fs::read(dir.join("expected").join(exp)).expect("expected");
            assert_eq!(p, "P", "{line}");
            assert!(
                got == want,
                "{cmd}\n--- ours\n{}\n--- expected {exp}\n{}",
                String::from_utf8_lossy(&got),
                String::from_utf8_lossy(&want)
            );
            cases += 1;
        }
    }
    assert_eq!(cases, 162, "the cases of consensus.reg, twice");
}
