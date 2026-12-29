//! The `test/test.pl` cases of the ported commands, transcribed: `test_usage` (samtools and
//! the ported sub-commands), `test_head`, `test_idxstat`, `test_quickcheck`. Fixtures are
//! read in place from `../../third_party/samtools-1.25` (or the folder in
//! `OPAQS_SAMTOOLS_SRC`); outputs are compared byte for byte with the upstream `.expected`
//! (test.pl turns CR/LF into LF on the Windows output it captures; ours must be LF already,
//! so nothing is normalised here).
#![allow(
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::format_collect,
    clippy::many_single_char_names,
    clippy::trivially_copy_pass_by_ref,
    clippy::format_push_string,
    clippy::doc_markdown,
    clippy::items_after_statements
)]

use std::path::{Path, PathBuf};

fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

fn test_dir() -> PathBuf {
    src_dir().join("test")
}

/// A path as test.pl writes it (forward slashes), so `sed 's,.*/quickcheck/,,'` applies.
fn slash(p: &Path) -> String {
    p.to_string_lossy().replace('\\', "/")
}

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn show(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

fn run_with(args: &[&str], mut stdin: opaqs_samtools::StdinSource<'_>, tty: bool) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().map(|s| (*s).to_string()));
    let mut out = Vec::new();
    let mut err = Vec::new();
    let code = {
        let mut io = opaqs_samtools::Io {
            stdin: stdin.reborrow(),
            stdin_is_tty: tty,
            stdout: &mut out,
            stderr: &mut err,
            posixly_correct: false,
        };
        opaqs_samtools::bamtk::run(&argv, &mut io)
    };
    Run { code, out, err }
}

fn run(args: &[&str], stdin: &[u8], tty: bool) -> Run {
    let mut inp: &[u8] = stdin;
    run_with(args, opaqs_samtools::StdinSource::Stream(&mut inp), tty)
}

/// `samtools ... < file`: standard input redirected from a file (seekable).
fn run_redirected(args: &[&str], file: &Path) -> Run {
    let mut f = std::fs::File::open(file).expect("stdin file");
    run_with(args, opaqs_samtools::StdinSource::File(&mut f), false)
}

fn expected(rel: &str) -> Vec<u8> {
    std::fs::read(test_dir().join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"))
}

/// `test_cmd`: exit status as wanted, stdout equal to the expected file, and stderr equal
/// to the `.err` file when one is given.
fn test_cmd(out: &str, err: Option<&str>, args: &[&str], stdin: &[u8], want_fail: bool) {
    let r = run(args, stdin, false);
    assert_eq!(
        r.code != 0,
        want_fail,
        "{args:?}: exit {}\n{}",
        r.code,
        show(&r.err)
    );
    let want = expected(out);
    assert!(
        r.out == want,
        "{args:?}: stdout\n--- ours\n{}\n--- expected\n{}",
        show(&r.out),
        show(&want)
    );
    if let Some(e) = err {
        let want = expected(e);
        assert!(
            r.err == want,
            "{args:?}: stderr\n--- ours\n{}\n--- expected\n{}",
            show(&r.err),
            show(&want)
        );
    }
}

// ---------------------------------------------------------------- test_usage

/// test.pl's section split: `m/(^[A-Za-z]+.*?)(?:(?=^[A-Za-z]+:)|\z)/msg`.
fn sections(s: &str) -> Vec<String> {
    let lines: Vec<&str> = s.split_inclusive('\n').collect();
    let starts_section = |l: &str| l.chars().next().is_some_and(|c| c.is_ascii_alphabetic());
    let is_header = |l: &str| {
        let w: String = l.chars().take_while(char::is_ascii_alphabetic).collect();
        !w.is_empty() && l[w.len()..].starts_with(':')
    };
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        if !starts_section(lines[i]) {
            i += 1;
            continue;
        }
        let mut sec = lines[i].to_string();
        i += 1;
        while i < lines.len() && !is_header(lines[i]) {
            sec.push_str(lines[i]);
            i += 1;
        }
        out.push(sec);
    }
    out
}

/// The sub-command names of the `Commands:` section, as test.pl extracts them.
fn subcommands(sec: &str) -> Vec<String> {
    let body = sec.split_once('\n').map_or("", |(_, b)| b);
    body.lines()
        .map(str::trim_start)
        .filter(|l| !l.is_empty() && !l.starts_with(|c: char| c.is_ascii_punctuation()))
        .filter_map(|l| {
            let w: String = l
                .chars()
                .take_while(|c| c.is_alphanumeric() || *c == '_')
                .collect();
            (!w.is_empty() && l[w.len()..].starts_with(char::is_whitespace)).then_some(w)
        })
        .collect()
}

const PORTED: &[&str] = &[
    "flags",
    "import",
    "flagstat",
    "idxstats",
    "quickcheck",
    "head",
    "index",
    "faidx",
    "fqidx",
    "dict",
    "view",
    "sort",
    "merge",
    "cat",
    "collate",
    "split",
    "reheader",
    "addreplacerg",
    "samples",
    "reset",
    "mpileup",
    "depth",
    "bedcov",
    "coverage",
    "targetcut",
    "phase",
    "consensus",
    "fixmate",
    "calmd",
    "depad",
    "markdup",
    "ampliconclip",
    "ampliconstats",
    "fastq",
    "fasta",
    "reference",
    "checksum",
    "stats",
    "tview",
];

/// `checksum` (`usage_exit(stdout, 0)`, bam_checksum.c:1182-1208): the option list on stderr,
/// its "Global options" part on stdout, exit status 0.
const USAGE_SPLIT: &[&str] = &["checksum"];

/// Ported sub-commands that print their usage on stderr (test.pl counts that as an expected
/// failure, "Usage on stderr rather than stdout").
const USAGE_ON_STDERR: &[&str] = &[
    "dict",
    "cat",
    "reheader",
    "samples",
    "mpileup",
    "bedcov",
    "targetcut",
    "phase",
    "calmd",
    "depad",
    "markdup",
    "ampliconclip",
    "tview",
];

#[test]
fn test_usage_samtools_and_ported_subcommands() {
    let r = run(&[], b"", true);
    assert_eq!(r.code, 1);
    let secs = sections(&show(&r.err));
    let usage = secs
        .iter()
        .find(|s| s.to_ascii_lowercase().starts_with("usage"))
        .expect("Usage:");
    assert!(
        secs.iter()
            .any(|s| s.to_ascii_lowercase().starts_with("version")),
        "Version:"
    );
    let cmds = secs
        .iter()
        .find(|s| s.to_ascii_lowercase().starts_with("command"))
        .expect("Commands:");
    assert!(usage.contains("samtools"), "usage did not mention samtools");
    let subs = subcommands(cmds);
    assert!(subs.len() > 30, "could not parse subcommands: {subs:?}");
    for sub in &subs {
        if sub == "help" || sub == "version" {
            continue;
        }
        let r = run(&[sub.as_str()], b"", true);
        if USAGE_SPLIT.contains(&sub.as_str()) {
            let usage = sections(&show(&r.err))
                .into_iter()
                .find(|s| s.to_ascii_lowercase().starts_with("usage"))
                .unwrap_or_else(|| panic!("{sub}: no Usage: on stderr"));
            assert!(usage.contains(&format!("samtools {sub}")), "{sub}: {usage}");
            assert_eq!(r.code, 0, "{sub}");
            assert!(show(&r.out).starts_with("\nGlobal options:\n"), "{sub}");
        } else if USAGE_ON_STDERR.contains(&sub.as_str()) {
            // these print their usage on stderr (exit 1): test.pl counts that as an
            // expected failure ("Usage on stderr rather than stdout")
            let usage = sections(&show(&r.err))
                .into_iter()
                .find(|s| s.to_ascii_lowercase().starts_with("usage"))
                .unwrap_or_else(|| panic!("{sub}: no Usage: on stderr"));
            assert!(usage.contains(&format!("samtools {sub}")), "{sub}: {usage}");
            assert_eq!((r.code, r.out.as_slice()), (1, &b""[..]), "{sub}");
        } else if PORTED.contains(&sub.as_str()) {
            let usage = sections(&String::from_utf8_lossy(&r.out))
                .into_iter()
                .find(|s| s.to_ascii_lowercase().starts_with("usage"))
                .unwrap_or_else(|| panic!("{sub}: no Usage: on stdout"));
            assert!(
                usage.contains(&format!("samtools {sub}")),
                "{sub}: usage did not mention samtools {sub}"
            );
            assert!(
                !sections(&show(&r.err))
                    .iter()
                    .any(|s| s.to_ascii_lowercase().starts_with("usage")),
                "{sub}: usage on stderr"
            );
        } else {
            panic!("{sub}: listed in the usage, not in PORTED");
        }
    }
    for p in PORTED {
        assert!(subs.iter().any(|s| s == p), "{p} not listed in the usage");
    }
    assert_eq!(subs.len() - 2, PORTED.len());
}

// ---------------------------------------------------------------- test_head

/// test.pl `gen_head_output`: the first `h` header lines and `n` record lines.
fn gen_head_output(h: usize, n: usize) -> Vec<u8> {
    let text = expected("dat/view.001.sam");
    let mut out = Vec::new();
    let (mut h, mut n) = (h, n);
    for line in text.split_inclusive(|&c| c == b'\n') {
        let counter = if line.first() == Some(&b'@') {
            &mut h
        } else {
            &mut n
        };
        if *counter == 0 {
            continue;
        }
        out.extend_from_slice(line);
        *counter -= 1;
    }
    out
}

#[test]
fn test_head() {
    let infile = slash(&test_dir().join("dat").join("view.001.sam"));
    let cases: &[(&[&str], usize, usize)] = &[
        (&[], 1000, 0),
        (&["-h", "0"], 0, 0),
        (&["-h", "1"], 1, 0),
        (&["-h", "5"], 5, 0),
        (&["-h", "29"], 29, 0),
        (&["-h", "30"], 30, 0),
        (&["-n", "0"], 1000, 0),
        (&["-n", "1"], 1000, 1),
        (&["-n", "5"], 1000, 5),
    ];
    for (opts, h, n) in cases {
        let mut args = vec!["head"];
        args.extend_from_slice(opts);
        args.push(&infile);
        let r = run(&args, b"", false);
        assert_eq!(r.code, 0, "{args:?}: {}", show(&r.err));
        assert!(
            r.out == gen_head_output(*h, *n),
            "{args:?}\n{}",
            show(&r.out)
        );
    }
    // samtools head -h 5 -n 5 < $infile
    let r = run_redirected(
        &["head", "-h", "5", "-n", "5"],
        &test_dir().join("dat").join("view.001.sam"),
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert!(r.out == gen_head_output(5, 5), "{}", show(&r.out));
}

/// The full `head` usage (`head_usage` + `sam_global_opt_help(fp, "-.--T@-.")`), written
/// out from `sam_view.c` and `sam_opts.c`.
const HEAD_USAGE: &str = concat!(
    "Usage: samtools head [OPTION]... [FILE]\n",
    "Options:\n",
    "  -h, --headers INT   Display INT header lines [all]\n",
    "  -n, --records INT   Display INT alignment record lines [none]\n",
    "      --input-fmt-option OPT[=VAL]\n",
    "               Specify a single input file format option in the form\n",
    "               of OPTION or OPTION=VALUE\n",
    "  -T, --reference FILE\n",
    "               Reference sequence FASTA FILE [null]\n",
    "  -@, --threads INT\n",
    "               Number of additional threads to use [0]\n",
    "      --verbosity INT\n",
    "               Set level of verbosity\n",
    "\n",
    "See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\n",
    "for more details.\n",
);

#[test]
fn head_usage_byte_for_byte() {
    // no file and a terminal on stdin: usage on stdout, exit 0
    let r = run(&["head"], b"", true);
    assert_eq!(r.code, 0);
    assert_eq!(show(&r.out), HEAD_USAGE);
    assert!(r.err.is_empty(), "{}", show(&r.err));
    // two files: usage on stderr, exit 1
    let r = run(&["head", "a", "b"], b"", false);
    assert_eq!(r.code, 1);
    assert_eq!(r.out, b"");
    assert_eq!(show(&r.err), HEAD_USAGE);
}

// ---------------------------------------------------------------- test_idxstat

#[test]
fn test_idxstat_bam_and_sam() {
    // test.pl runs test_index first, which leaves dat/test_input_1_a.bam.bai behind; its
    // bytes are dat/test_input_1_a.bam.bai.expected. Use a copy so the source stays read-only.
    let dir = tempfile::tempdir().expect("tmp");
    let bam = dir.path().join("test_input_1_a.bam");
    std::fs::write(&bam, expected("dat/test_input_1_a.bam")).expect("bam");
    std::fs::write(
        dir.path().join("test_input_1_a.bam.bai"),
        expected("dat/test_input_1_a.bam.bai.expected"),
    )
    .expect("bai");
    let out = "idxstats/test_input_1_a.bam.expected";
    let err = Some("idxstats/test_input_1_a.bam.expected.err");
    test_cmd(out, err, &["idxstats", &slash(&bam)], b"", false);
    let sam = slash(&test_dir().join("dat").join("test_input_1_a.sam"));
    test_cmd(out, err, &["idxstats", &sam], b"", false);
}

#[test]
fn test_idxstat_cram() {
    let cram = slash(&test_dir().join("dat").join("test_input_1_a.cram"));
    test_cmd(
        "idxstats/test_input_1_a.bam.expected",
        Some("idxstats/test_input_1_a.bam.expected.err"),
        &["idxstats", &cram],
        b"",
        false,
    );
}

// ---------------------------------------------------------------- test_quickcheck

const QC_FILES: &[&str] = &[
    "quickcheck/1.quickcheck.badeof.bam",
    "quickcheck/2.quickcheck.badheader.bam",
    "quickcheck/3.quickcheck.ok.bam",
    "quickcheck/4.quickcheck.ok.bam",
    "quickcheck/5.quickcheck.scramble30.truncated.cram",
    "quickcheck/6.quickcheck.cram21.ok.cram",
    "quickcheck/7.quickcheck.cram30.ok.cram",
    "quickcheck/8.quickcheck.cram21.truncated.cram",
    "quickcheck/9.quickcheck.cram30.truncated.cram",
    "quickcheck/10.quickcheck.notargets.bam",
];

/// `| sed 's,.*/quickcheck/,,'` on bytes.
fn sed_quickcheck(v: &[u8]) -> Vec<u8> {
    const PAT: &[u8] = b"/quickcheck/";
    let mut o = Vec::new();
    for line in v.split_inclusive(|&c| c == b'\n') {
        match line.windows(PAT.len()).rposition(|w| w == PAT) {
            Some(p) => o.extend_from_slice(&line[p + PAT.len()..]),
            None => o.extend_from_slice(line),
        }
    }
    o
}

#[test]
fn test_quickcheck_bam_files() {
    for f in QC_FILES.iter().filter(|f| f.ends_with(".bam")) {
        let p = slash(&test_dir().join(f));
        test_cmd(
            "dat/empty.expected",
            None,
            &["quickcheck", &p],
            b"",
            !f.contains(".ok."),
        );
    }
    // samtools quickcheck -uv 10.quickcheck.notargets.bam | sed ...
    let p = slash(&test_dir().join("quickcheck/10.quickcheck.notargets.bam"));
    let r = run(&["quickcheck", "-uv", &p], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert_eq!(sed_quickcheck(&r.out), expected("dat/empty.expected"));
}

#[test]
fn test_quickcheck_all_bam_lines() {
    // The upstream "-v all files" case restricted to its BAM files: the same lines of
    // quickcheck/all.expected, in order.
    let files: Vec<String> = QC_FILES
        .iter()
        .filter(|f| f.ends_with(".bam"))
        .map(|f| slash(&test_dir().join(f)))
        .collect();
    let mut args = vec!["quickcheck", "-v"];
    args.extend(files.iter().map(String::as_str));
    let r = run(&args, b"", false);
    assert_ne!(r.code, 0);
    let want: Vec<u8> = expected("quickcheck/all.expected")
        .split_inclusive(|&c| c == b'\n')
        .filter(|l| l.ends_with(b".bam\n"))
        .flatten()
        .copied()
        .collect();
    assert!(
        sed_quickcheck(&r.out) == want,
        "{}",
        show(&sed_quickcheck(&r.out))
    );
}

#[test]
fn test_quickcheck_cram_files_and_all() {
    for f in QC_FILES.iter().filter(|f| f.ends_with(".cram")) {
        let p = slash(&test_dir().join(f));
        test_cmd(
            "dat/empty.expected",
            None,
            &["quickcheck", &p],
            b"",
            !f.contains(".ok."),
        );
    }
    let files: Vec<String> = QC_FILES
        .iter()
        .map(|f| slash(&test_dir().join(f)))
        .collect();
    let mut args = vec!["quickcheck", "-v"];
    args.extend(files.iter().map(String::as_str));
    let r = run(&args, b"", false);
    assert_ne!(r.code, 0);
    assert_eq!(sed_quickcheck(&r.out), expected("quickcheck/all.expected"));
}

// ---------------------------------------------------------------- test_index

/// A fixture copied into `dir` (test.pl writes the index next to the fixture; the tree is
/// read-only here).
fn fixture_copy(rel: &str, dir: &Path) -> String {
    let name = Path::new(rel).file_name().expect("name").to_owned();
    let to = dir.join(&name);
    std::fs::copy(test_dir().join(rel), &to).expect("copy fixture");
    slash(&to)
}

/// Our BAM of a SAM fixture (test.pl makes it with `samtools view -b`, not ported yet).
fn bam_of(sam: &Path, dest: &Path) {
    use opaqs_hts::htsfile::{HtsFile, HtsWriter, OutFormat};
    use opaqs_hts::log::Log;
    let mut err = Vec::new();
    let mut log = Log::new(&mut err);
    let mut fp = HtsFile::open(&sam.to_string_lossy(), None, None, &mut log).expect("open");
    let mut h = fp.hdr_read(&mut log).expect("header");
    let mut buf = Vec::new();
    {
        let mut w = HtsWriter::new(Box::new(&mut buf), OutFormat::Bam(-1));
        w.hdr_write(&h).expect("hdr");
        let mut b = opaqs_hts::record::Bam1::default();
        while fp.read1(&mut h, &mut b, &mut log) >= 0 {
            w.write1(&h, &b, &mut log).expect("write");
        }
        w.close().expect("close");
    }
    std::fs::write(dest, buf).expect("save");
}

/// `test_index`, with and without `-@ 2`. The cases that need `view` (region queries,
/// `-X`, `--write-index`) or CRAM wait for those commands; what they check of the index
/// itself is checked here directly: the `.bai` bytes against the `.expected` file, the
/// legacy and `-o` forms writing the same bytes, `-M`, and `-c` on a reference beyond the
/// BAI limit (with `idxstats` through the CSI agreeing with the slow path).
#[test]
fn test_index() {
    let want_a = expected("dat/test_input_1_a.bam.bai.expected");
    for threads in [None, Some("2")] {
        let tmp = tempfile::tempdir().expect("tmp");
        let t = tmp.path();
        let th: Vec<&str> = threads.map_or_else(Vec::new, |n| vec!["-@", n]);
        let with = |args: &[&str]| -> Vec<String> {
            let mut v = vec!["index".to_string()];
            v.extend(th.iter().map(|s| (*s).to_string()));
            v.extend(args.iter().map(|s| (*s).to_string()));
            v
        };
        let go = |args: &[&str]| {
            let v = with(args);
            let r: Vec<&str> = v.iter().map(String::as_str).collect();
            run(&r, b"", false)
        };
        // large_chrom: BAI refused (ref2 is 541556283 bases), CSI accepted
        let lc = t.join("large_chrom.bam");
        bam_of(&test_dir().join("dat/large_chrom.sam"), &lc);
        let lcs = slash(&lc);
        let r = go(&[&lcs]);
        assert_eq!(r.code, 1, "{}", show(&r.err));
        assert!(
            show(&r.err).contains("cannot be stored in a bai index"),
            "{}",
            show(&r.err)
        );
        let r = go(&["-c", &lcs]);
        assert_eq!((r.code, show(&r.err)), (0, String::new()));
        assert_eq!(r.out, b"");
        let fast = run(&["idxstats", &lcs], b"", false);
        std::fs::remove_file(format!("{lcs}.csi")).expect("csi written");
        let slow = run(&["idxstats", &lcs], b"", false);
        assert_eq!(fast.code, 0);
        assert_eq!(show(&fast.out), show(&slow.out));
        // test_input_1_a.bam.bai byte for byte
        let a = fixture_copy("dat/test_input_1_a.bam", t);
        let r = go(&[&a]);
        assert_eq!(
            (r.code, show(&r.out), show(&r.err)),
            (0, String::new(), String::new())
        );
        assert_eq!(std::fs::read(format!("{a}.bai")).expect("bai"), want_a);
        // legacy output name and -o write the same index
        let b = fixture_copy("dat/test_input_1_b.bam", t);
        let legacy = slash(&t.join("test_input_1_b.bam.bai"));
        let r = go(&[&b, &legacy]);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let opt = slash(&t.join("test_input_1_b_opt.bam.bai"));
        let r = go(&["-o", &opt, &b]);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let bai_b = std::fs::read(&legacy).expect("legacy");
        assert_eq!(std::fs::read(&opt).expect("-o"), bai_b);
        assert_eq!(&bai_b[..4], b"BAI\x01");
        let x = run(&["idxstats", "-X", &b, &opt], b"", false);
        let slow = run(
            &[
                "idxstats",
                &slash(&test_dir().join("dat/test_input_1_b.sam")),
            ],
            b"",
            false,
        );
        assert_eq!((x.code, show(&x.out)), (0, show(&slow.out)));
        // several files: refused without -M, indexed with it
        std::fs::remove_file(format!("{a}.bai")).expect("rm");
        std::fs::remove_file(&legacy).expect("rm");
        let r = go(&[&a, &b]);
        assert_ne!(r.code, 0);
        assert_eq!(r.out, expected("dat/empty.expected"));
        assert!(!Path::new(&format!("{a}.bai")).exists());
        let r = go(&["-M", &a, &b]);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        assert_eq!(std::fs::read(format!("{a}.bai")).expect("bai"), want_a);
        assert_eq!(std::fs::read(&legacy).expect("bai b"), bai_b);
    }
}

/// `samtools index` usage, byte for byte (`bam_index.c` `index_usage`), on stdout with no
/// file and on stderr (exit 1) after a bad option.
#[test]
fn index_usage_byte_for_byte() {
    let usage = "Usage: samtools index -M [-bc] [-m INT] <in1.bam> <in2.bam>...\n   or: samtools index [-bc] [-m INT] <in.bam> [out.index]\nOptions:\n  -b, --bai            Generate BAI-format index for BAM files [default]\n  -c, --csi            Generate CSI-format index for BAM files\n  -m, --min-shift INT  Set minimum interval size for CSI indices to 2^INT [14]\n  -M                   Interpret all filename arguments as files to be indexed\n  -o, --output FILE    Write index to FILE [alternative to <out.index> in args]\n  -@, --threads INT    Sets the number of additional threads [0]\n";
    let r = run(&["index"], b"", false);
    assert_eq!(
        (r.code, show(&r.out), show(&r.err)),
        (0, usage.into(), String::new())
    );
    let r = run(&["index", "-m", "x", "f.bam"], b"", false);
    assert_eq!(
        (r.code, show(&r.out), show(&r.err)),
        (
            1,
            String::new(),
            format!("samtools index: invalid min_shift\n{usage}")
        )
    );
    let r = run(&["index", "--input-fmt", "bam", "f.bam"], b"", false);
    assert_eq!((r.code, show(&r.err)), (1, usage.into()));
}

// ---------------------------------------------------------------- test_faidx / test_fqidx

/// test.pl `faidx_num_to_seq`.
fn num_to_seq(mut dec: u64, base: &[u8; 4]) -> Vec<u8> {
    let mut out = Vec::new();
    loop {
        let r = dec % 4;
        out.insert(0, base[r as usize]);
        dec = (dec - r) / 4;
        if dec == 0 {
            break;
        }
    }
    out
}

/// test.pl `faidx_seq_to_num` / `fqidx_qual_to_num`.
fn seq_to_num(s: &[u8], base: &[u8; 4]) -> u64 {
    s.iter().fold(0, |acc, c| {
        acc * 4 + base.iter().position(|b| b == c).expect("coded base") as u64
    })
}

/// test.pl `faidx_wrap` (60 per line).
fn wrap60(s: &[u8]) -> Vec<u8> {
    let mut o = Vec::new();
    for c in s.chunks(60) {
        o.extend_from_slice(c);
        o.push(b'\n');
    }
    o
}

/// The coded sequence of test.pl (offsets as A/C/G/T, separated by N; or as I/J/K/L
/// separated by '!').
fn coded(base: &[u8; 4], sep: u8) -> Vec<u8> {
    let mut out = Vec::new();
    let mut nwr = 1u64;
    while nwr < 100_000 {
        let mut tmp = num_to_seq(nwr, base);
        tmp.push(sep);
        nwr += tmp.len() as u64;
        out.extend(tmp);
    }
    out
}

/// A BGZF copy of `data` with its `.gzi`, made with this crate's writer (test.pl uses
/// `bgzip -i`).
fn bgzip_with_gzi(data: &[u8], dest: &Path, gzi: &Path) {
    let mut out = Vec::new();
    let idx = {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut out), -1);
        opaqs_hts::faidx::writer_index_init(&mut w);
        w.write(data).expect("bgzf");
        w.flush().expect("flush");
        let idx = w.idx.clone();
        w.close().expect("close");
        idx
    };
    std::fs::write(dest, out).expect("write");
    let mut e = Vec::new();
    let mut en = None;
    opaqs_hts::faidx::bgzf_index_dump(
        idx.as_ref(),
        &gzi.to_string_lossy(),
        None,
        &mut opaqs_hts::log::Log::new(&mut e),
        &mut en,
    )
    .expect("gzi");
}

/// Everything in a BGZF file, inflated with flate2 (`bgzip -d`).
fn gunzip(p: &str) -> Vec<u8> {
    use std::io::Read as _;
    let mut v = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(p).expect("open"))
        .read_to_end(&mut v)
        .expect("inflate");
    v
}

/// `test_faidx` (fasta = true) and `test_fqidx`, with and without `-@ 2`: every case of
/// test.pl, outputs compared byte for byte as test.pl's `diff` does.
fn faidx_suite(fasta: bool, threads: Option<&str>) {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = |n: &str| slash(&tmp.path().join(n));
    let (cmd, ext) = if fasta {
        ("faidx", "fa")
    } else {
        ("fqidx", "fq")
    };
    let src = t(&format!("{cmd}.{ext}"));
    let mut text = Vec::new();
    let seq = coded(b"ACGT", b'N');
    let qual = coded(b"IJKL", b'!');
    for s in 1..=3 {
        text.extend_from_slice(format!("{}{s}\n", if fasta { '>' } else { '@' }).as_bytes());
        text.extend(wrap60(&seq));
        if !fasta {
            text.extend_from_slice(b"+\n");
            text.extend(wrap60(&qual));
        }
    }
    std::fs::write(&src, &text).expect("write");
    let go = |args: &[&str]| -> Run {
        let mut v = vec![cmd];
        v.extend_from_slice(args);
        let r = run(&v, b"", false);
        assert_eq!(r.code, 0, "{v:?}: {}", show(&r.err));
        r
    };
    let th: Vec<&str> = threads.map_or_else(Vec::new, |n| vec!["-@", n]);
    // index plain and compressed
    go(&[&src]);
    let gz = format!("{src}.gz");
    bgzip_with_gzi(&text, Path::new(&gz), Path::new(&format!("{gz}.gzi")));
    go(&[&gz]);
    // write to a file, plain and BGZF, with a level and with threads
    let base = go(&["--length", "5", &src, "1:1-104"]).out;
    let base1 = go(&["--length", "5", &src, "1"]).out;
    let o = t("output.txt");
    go(&["--length", "5", "--output", &o, &src, "1:1-104"]);
    assert_eq!(std::fs::read(&o).expect("o"), base);
    for name in ["o.1.gz", "o.2.bgz", "o.3.bgzf"] {
        let p = t(name);
        go(&["--length", "5", "--output", &p, &src, "1:1-104"]);
        assert_eq!(gunzip(&p), base, "{name}");
    }
    let p4 = t("o.4.gz");
    go(&[
        "--length",
        "5",
        "--output",
        &p4,
        &src,
        "1",
        "--output-fmt-opt=level=4",
    ]);
    assert_eq!(gunzip(&p4), base1);
    let p5 = t("o.5.gz");
    let mut a5 = th.clone();
    a5.extend(["--length", "5", "--output", &p5, &src, "1"]);
    go(&a5);
    assert_eq!(gunzip(&p5), base1);
    // indices written to named files
    let (fi, gi) = (t("test.fai"), t("test.gzi"));
    go(&["--fai-idx", &fi, "--gzi-idx", &gi, &gz]);
    let fai = std::fs::read(format!("{src}.fai")).expect("fai");
    assert_eq!(std::fs::read(&fi).expect("fai"), fai);
    assert_eq!(
        std::fs::read(&gi).expect("gzi"),
        std::fs::read(format!("{gz}.gzi")).expect("gzi")
    );
    // --write-index
    go(&[&src, "1", "--write-index"]);
    let reg = t("1.reg");
    std::fs::write(&reg, b"1\n2\n3\n").expect("reg");
    let one = t(&format!("1.{ext}"));
    go(&[&src, "--write-index", "-r", &reg, "-o", &one]);
    assert_eq!(std::fs::read(format!("{one}.fai")).expect("fai"), fai);
    let outgz = t(&format!("out.{ext}.gz"));
    go(&[&src, "-r", &reg, "-o", &outgz]);
    go(&[&outgz]);
    let onegz = t(&format!("1.{ext}.gz"));
    go(&[&src, "--write-index", "-r", &reg, "-o", &onegz]);
    for e in ["fai", "gzi"] {
        assert_eq!(
            std::fs::read(format!("{outgz}.{e}")).expect("out"),
            std::fs::read(format!("{onegz}.{e}")).expect("1"),
            ".{e}"
        );
    }
    go(&[
        "--fai-idx",
        &fi,
        "--gzi-idx",
        &gi,
        &gz,
        "-r",
        &reg,
        "-o",
        &one,
    ]);
    assert_eq!(std::fs::read(format!("{one}.fai")).expect("fai"), fai);
    go(&[
        "--fai-idx",
        &fi,
        "--gzi-idx",
        &gi,
        &gz,
        "-r",
        &reg,
        "-o",
        &onegz,
    ]);
    for e in ["fai", "gzi"] {
        assert_eq!(
            std::fs::read(format!("{outgz}.{e}")).expect("out"),
            std::fs::read(format!("{onegz}.{e}")).expect("1"),
            ".{e}"
        );
    }
    // continuing after an error
    go(&["--output", &o, "--continue", &src, "100", "EEE", "FFF"]);
    // retrieval errors: zero results and truncated
    let r = go(&[&src, "1:10000000-10000005"]);
    assert!(show(&r.err).contains("Zero"), "{}", show(&r.err));
    let r = go(&[&src, "1:99998-100099"]);
    assert!(show(&r.err).contains("Truncated"), "{}", show(&r.err));
    // regions from a file; fqidx as faidx -f
    let rt = t("region.txt");
    std::fs::write(&rt, b"1\n2:5-10\n3:20-30\n").expect("regions");
    let want = go(&[&src, "1", "2:5-10", "3:20-30"]).out;
    let got = if fasta {
        go(&[&src, "-r", &rt]).out
    } else {
        let r = run(&["faidx", "-f", &src, "-r", &rt], b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        r.out
    };
    assert_eq!(got, want);
    // reverse complement
    let fseq = b"ATGAAATGTAACCCAAGAGATATACTCTTCAAGGTACTGTAAGCTATTTCTGTGGACACC";
    let fqual = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwx";
    let rseq: Vec<u8> = fseq
        .iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect();
    let rqual: Vec<u8> = fqual.iter().rev().copied().collect();
    let fwd = t(&format!("forward_test.{ext}"));
    let rec = |name: &str, s: &[u8], q: &[u8]| -> Vec<u8> {
        let mut v = Vec::new();
        if fasta {
            v.extend_from_slice(format!(">{name}\n").as_bytes());
            v.extend_from_slice(s);
            v.push(b'\n');
        } else {
            v.extend_from_slice(format!("@{name}\n").as_bytes());
            v.extend_from_slice(s);
            v.extend_from_slice(b"\n+\n");
            v.extend_from_slice(q);
            v.push(b'\n');
        }
        v
    };
    std::fs::write(&fwd, rec("rc", fseq, fqual)).expect("fwd");
    let mut cases: Vec<(Vec<&str>, &str)> = vec![
        (vec![], "rc/rc"),
        (vec!["--mark-strand", "no"], "rc"),
        (
            vec!["--mark-strand", "custom, forward, reverse"],
            "rc reverse",
        ),
    ];
    if fasta {
        cases.insert(1, (vec!["--mark-strand", "sign"], "rc(-)"));
    }
    for (opts, name) in cases {
        let mut a = opts.clone();
        a.extend(["-i", &fwd, "rc"]);
        assert_eq!(go(&a).out, rec(name, &rseq, &rqual), "{opts:?}");
    }
    // the coded offsets come back from plain and compressed files
    for reg in ["3:11-13", "2:998-1003", "1:100-104", "1:99998-100007"] {
        let xreg: u64 = reg
            .split_once(':')
            .expect(":")
            .1
            .split('-')
            .next()
            .expect("beg")
            .parse()
            .expect("number");
        for file in [&src, &gz] {
            let out = go(&[file.as_str(), reg]).out;
            let lines: Vec<&[u8]> = out.split(|&c| c == b'\n').collect();
            let s = lines[1];
            let s = &s[..s.iter().position(|&c| c == b'N').unwrap_or(s.len())];
            assert_eq!(seq_to_num(s, b"ACGT"), xreg, "{file} {reg}");
            if !fasta {
                let q = lines[3];
                let q = &q[..q.iter().position(|&c| c == b'!').unwrap_or(q.len())];
                assert_eq!(seq_to_num(q, b"IJKL"), xreg, "{file} {reg} qual");
            }
        }
    }
}

#[test]
fn test_faidx() {
    faidx_suite(true, None);
    faidx_suite(true, Some("2"));
}

#[test]
fn test_fqidx() {
    faidx_suite(false, None);
    faidx_suite(false, Some("2"));
}
// ---------------------------------------------------------------- test_dict

/// `test_dict`: plain, BGZF (made here; test.pl uses `bgzip -c`) and standard input, the
/// alias and alt-file forms, raw bytes against the `.expected`-style outputs.
#[test]
fn test_dict() {
    let tmp = tempfile::tempdir().expect("tmp");
    let fa = test_dir().join("dat/dict.fa");
    let gz = tmp.path().join("dict.fa.gz");
    let mut z = Vec::new();
    {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut z), -1);
        w.write(&std::fs::read(&fa).expect("fa")).expect("bgzf");
        w.close().expect("close");
    }
    std::fs::write(&gz, z).expect("gz");
    let opts = [
        "dict",
        "-a",
        "hf37d5",
        "-s",
        "Homo floresiensis",
        "-u",
        "ftp://example.com/hf37d5.fa.gz",
    ];
    for file in [slash(&fa), slash(&gz)] {
        let mut a = opts.to_vec();
        a.push(&file);
        test_cmd("dat/dict.out", None, &a, b"", false);
    }
    // cat dict.fa | samtools dict ...
    test_cmd(
        "dat/dict.out",
        None,
        &opts,
        &std::fs::read(&fa).expect("fa"),
        false,
    );
    // samtools dict -AH < dict.alias.fa
    let alias = test_dir().join("dat/dict.alias.fa");
    let r = run_redirected(&["dict", "-AH"], &alias);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert_eq!(show(&r.out), show(&expected("dat/dict.alias.out")));
    let alt = slash(&test_dir().join("dat/dict.alt"));
    let r = run_redirected(&["dict", "-H", "-l", &alt], &alias);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert_eq!(show(&r.out), show(&expected("dat/dict.alt.out")));
    // no file and a terminal on stdin: the usage, exit 1
    let r = run(&["dict"], b"", true);
    assert_eq!(r.code, 1);
    assert!(show(&r.err).contains("Usage:   samtools dict [options] <file.fa|file.fa.gz>"));
}

// ---------------------------------------------------------------- test_view

/// A command line of `samtools view ...` in-process, stdin from a file when given.
fn view_run(args: &[&str], stdin: Option<&Path>) -> Run {
    match stdin {
        Some(p) => {
            // test.pl pipes `cat FILE` into stdin
            let data = std::fs::read(p).expect("stdin");
            run(args, &data, false)
        }
        None => run(args, b"", false),
    }
}

/// test.pl `add_ur_tags`.
fn add_ur_tags(input: &Path, out: &Path, fasta: &str) {
    let text = std::fs::read(input).expect("read");
    let mut o = Vec::new();
    for l in text.split_inclusive(|&c| c == b'\n') {
        if l.starts_with(b"@SQ") {
            let body = l.strip_suffix(b"\n").unwrap_or(l);
            o.extend_from_slice(body);
            o.extend_from_slice(format!("\tUR:{fasta}\n").as_bytes());
        } else {
            o.extend_from_slice(l);
        }
    }
    std::fs::write(out, o).expect("write");
}

fn cigar_len(c: &str, consumes: &str) -> i64 {
    let mut n = 0i64;
    let mut num = String::new();
    for ch in c.chars() {
        if ch.is_ascii_digit() {
            num.push(ch);
        } else {
            if "MIDNSHP=X".contains(ch) && consumes.contains(ch) {
                n += num.parse::<i64>().unwrap_or(0);
            }
            num.clear();
        }
    }
    n
}

/// The arguments of test.pl `filter_sam`.
#[derive(Default, Clone)]
#[allow(clippy::struct_excessive_bools)] // filter_sam's switches
struct Filt {
    no_body: bool,
    no_header: bool,
    no_m5: bool,
    no_sq: bool,
    min_map_qual: i64,
    flags_required: i64,
    flags_rejected: i64,
    read_groups: Option<Vec<&'static str>>,
    read_names: Option<Vec<&'static str>>,
    tag: &'static str,
    tag_values: Option<Vec<&'static str>>,
    libraries: Option<Vec<&'static str>>,
    region: Option<Vec<(String, Option<i64>, Option<i64>)>>,
    strip_tags: Option<Vec<&'static str>>,
    min_qlen: i64,
}

/// test.pl `filter_sam`: (total records, records written).
fn filter_sam(input: &Path, out: &Path, a: &Filt) -> (usize, usize) {
    let text = String::from_utf8(std::fs::read(input).expect("read")).expect("utf8");
    let body_filter = a.flags_required != 0
        || a.flags_rejected != 0
        || a.read_groups.is_some()
        || a.read_names.is_some()
        || a.tag_values.is_some()
        || a.min_map_qual != 0
        || a.libraries.is_some()
        || a.region.is_some()
        || a.strip_tags.is_some()
        || a.min_qlen != 0;
    let mut lib_groups: Option<Vec<String>> = a.libraries.as_ref().map(|_| Vec::new());
    let field = |l: &str, key: &str| -> String {
        l.split('\t')
            .find_map(|f| f.strip_prefix(key).map(str::to_string))
            .unwrap_or_default()
    };
    let mut o = String::new();
    let (mut total, mut written) = (0, 0);
    for line in text.lines() {
        if line.starts_with('@') {
            if a.no_header {
                continue;
            }
            if let Some(libs) = &a.libraries
                && line.starts_with("@RG")
            {
                let id = field(line, "ID:");
                let lib = field(line, "LB:");
                if libs.contains(&lib.as_str()) {
                    lib_groups.get_or_insert_with(Vec::new).push(id);
                }
            }
            if let Some(rg) = &a.read_groups
                && line.starts_with("@RG")
                && !rg.contains(&field(line, "ID:").as_str())
            {
                continue;
            }
            if a.no_sq && line.starts_with("@SQ") {
                continue;
            }
            let mut l = line.to_string();
            if a.no_m5
                && l.starts_with("@SQ")
                && let Some(p) = l.find("\tM5:")
            {
                let e = l[p + 1..].find('\t').map_or(l.len(), |k| p + 1 + k);
                l.replace_range(p..e, "");
            }
            o.push_str(&l);
            o.push('\n');
            continue;
        }
        if a.no_body {
            continue;
        }
        total += 1;
        let mut l = line.to_string();
        if body_filter {
            let sam: Vec<&str> = line.split('\t').collect();
            let flag: i64 = sam[1].parse().unwrap_or(0);
            if a.flags_required != 0 && (flag & a.flags_required) != a.flags_required {
                continue;
            }
            if a.flags_rejected != 0 && (flag & a.flags_rejected) != 0 {
                continue;
            }
            if a.min_map_qual != 0 && sam[4].parse::<i64>().unwrap_or(0) < a.min_map_qual {
                continue;
            }
            if a.read_groups.is_some() || lib_groups.is_some() {
                let group = sam[11..]
                    .iter()
                    .find_map(|f| f.strip_prefix("RG:Z:"))
                    .unwrap_or("");
                if let Some(rg) = &a.read_groups
                    && !rg.contains(&group)
                {
                    continue;
                }
                if let Some(lg) = &lib_groups
                    && !lg.iter().any(|g| g == group)
                {
                    continue;
                }
            }
            if let Some(tv) = &a.tag_values {
                let mut v = "";
                for f in &sam[11..] {
                    let b = f.as_bytes();
                    if f.len() >= 5
                        && f.starts_with(a.tag)
                        && b[2] == b':'
                        && b"ZiIsScCA".contains(&b[3])
                        && b[4] == b':'
                    {
                        v = &f[5..];
                        break;
                    }
                }
                if !tv.contains(&v) {
                    continue;
                }
            }
            if let Some(rn) = &a.read_names
                && !rn.contains(&sam[0])
            {
                continue;
            }
            if let Some(reg) = &a.region {
                let pos: i64 = sam[3].parse().unwrap_or(0);
                let ok = reg.iter().any(|(r, b, e)| {
                    r == sam[2]
                        && b.is_none_or(|b| pos + cigar_len(sam[5], "MDN=X") > b)
                        && e.is_none_or(|e| pos <= e)
                });
                if !ok {
                    continue;
                }
            }
            if a.min_qlen > 0 && cigar_len(sam[5], "MIS=X") < a.min_qlen {
                continue;
            }
            if let Some(st) = &a.strip_tags {
                let mut v: Vec<&str> = sam.clone();
                let mut stripped = false;
                let mut i = v.len();
                while i > 11 {
                    i -= 1;
                    if st.contains(&&v[i][..2]) {
                        stripped = true;
                        v.remove(i);
                    }
                }
                if stripped {
                    l = v.join("\t");
                }
            }
        }
        written += 1;
        o.push_str(&l);
        o.push('\n');
    }
    std::fs::write(out, o).expect("write");
    (total, written)
}

/// Strip the first `\tKEY:...` field of a header line (test.pl `s/\tKEY:[^\t\n]+//`).
fn strip_hdr_tag(l: &str, k: &str) -> String {
    let mut l = l.to_string();
    if let Some(p) = l.find(&format!("\t{k}:")) {
        let e = l[p + 1..].find(['\t', '\n']).map_or(l.len(), |q| p + 1 + q);
        l.replace_range(p..e, "");
    }
    l
}

/// `s/(e[-+])0(\d\d)/$1$2/g` of test.pl `sam_compare`.
fn exp_fix(t: &str) -> String {
    let c: Vec<char> = t.chars().collect();
    let mut o = String::new();
    let mut i = 0;
    while i < c.len() {
        if c[i] == 'e'
            && i + 4 < c.len() + 1
            && c.get(i + 1).is_some_and(|&x| x == '-' || x == '+')
            && c.get(i + 2) == Some(&'0')
            && c.get(i + 3).is_some_and(char::is_ascii_digit)
            && c.get(i + 4).is_some_and(char::is_ascii_digit)
        {
            o.push(c[i]);
            o.push(c[i + 1]);
            i += 3;
            continue;
        }
        o.push(c[i]);
        i += 1;
    }
    o
}

/// test.pl `sam_compare` (headers collated by type, `@PG` VN/CL/PP and `@SQ` M5 ignored,
/// tags in any order, `e+0dd` exponents as `e+dd`). `Err(why)` when they differ.
fn sam_compare(got: &[u8], want: &[u8]) -> Result<(), String> {
    use std::collections::BTreeMap;
    fn split(v: &[u8]) -> (BTreeMap<String, Vec<String>>, Vec<String>) {
        let s = String::from_utf8_lossy(v).into_owned();
        let mut hdr: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut body = Vec::new();
        let mut in_hdr = true;
        for l in s.split_inclusive('\n') {
            if in_hdr && l.starts_with('@') && l.len() > 1 && !l[1..2].trim().is_empty() {
                let key: String = l.split(char::is_whitespace).next().unwrap_or("").into();
                hdr.entry(key).or_default().push(l.replace("\r\n", "\n"));
            } else {
                in_hdr = false;
                body.push(l.to_string());
            }
        }
        (hdr, body)
    }
    let (h1, b1) = split(got);
    let (h2, b2) = split(want);
    for (ht, l1) in &h1 {
        let Some(l2) = h2.get(ht) else {
            return Err(format!("header type {ht} missing"));
        };
        if l1.len() != l2.len() {
            return Err(format!("header type {ht} differs: {l1:?} vs {l2:?}"));
        }
        for (a, b) in l1.iter().zip(l2) {
            if a == b {
                continue;
            }
            if ht == "@SQ"
                && a.contains("\tM5")
                && !b.contains("\tM5")
                && strip_hdr_tag(a, "M5") == *b
            {
                continue;
            }
            if ht == "@PG" {
                let n =
                    |x: &str| strip_hdr_tag(&strip_hdr_tag(&strip_hdr_tag(x, "VN"), "CL"), "PP");
                if n(a) == n(b) {
                    continue;
                }
            }
            return Err(format!("header type {ht} differs: {a:?} vs {b:?}"));
        }
    }
    let norm = |l: &str| -> String {
        let l = l.trim_end_matches('\n').trim_end_matches('\r');
        let mut f: Vec<String> = l.split('\t').map(str::to_string).collect();
        let mut tags: Vec<String> = if f.len() > 11 {
            f.split_off(11)
        } else {
            vec![]
        };
        tags.sort();
        f.extend(tags.iter().map(|t| exp_fix(t)));
        f.join("\t")
    };
    let n = b1.len().max(b2.len());
    for i in 0..n {
        match (b1.get(i), b2.get(i)) {
            (Some(a), Some(b)) if norm(a) == norm(b) => {}
            (a, b) => return Err(format!("SAM files differ at record {i}: {a:?} / {b:?}")),
        }
    }
    Ok(())
}

/// Every BGZF member inflated (test.pl `bgzip -c -d`).
fn gunzip_bytes(v: &[u8]) -> Vec<u8> {
    use std::io::Read as _;
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(v)
        .read_to_end(&mut out)
        .expect("gunzip");
    out
}

/// test.pl `check_saved_counts`.
fn check_saved_counts(f: &Path, total: usize, accepted: usize) {
    let got = std::fs::read_to_string(f).expect("counts");
    let want = format!(
        "{{\n    \"records_processed\" : {total},\n    \"records_filter_accepted\" : {accepted},\n    \"records_filter_rejected\" : {}\n}}\n",
        total - accepted
    );
    assert_eq!(got, want, "{}", f.display());
}

/// Count of non-header lines (test.pl `count_compare` against a SAM file).
fn sam_records(p: &Path) -> usize {
    std::fs::read(p)
        .expect("read")
        .split(|&c| c == b'\n')
        .filter(|l| !l.is_empty() && l[0] != b'@')
        .count()
}

/// The `compare*` options of `run_view_test`.
enum VCmp<'a> {
    Sam(&'a Path),
    /// The output converted back to SAM (`view -h --no-PG out`), then compared.
    SamOf(&'a Path),
    Bam(&'a Path),
    Count(usize),
    None,
}

/// test.pl `run_view_test`: the command succeeds (or fails when `expect_fail`), its output
/// compared as asked.
fn view_test(
    msg: &str,
    args: &[&str],
    out: &Path,
    redirect: bool,
    stdin: Option<&Path>,
    cmp: &VCmp<'_>,
    expect_fail: bool,
) {
    let os = slash(out);
    let mut a: Vec<&str> = vec!["view"];
    if !redirect {
        a.extend(["-o", &os]);
    }
    a.extend_from_slice(args);
    let r = view_run(&a, stdin);
    if redirect {
        std::fs::write(out, &r.out).expect("redirect");
    }
    if expect_fail {
        assert_ne!(r.code, 0, "{msg}: expected to fail\n{}", show(&r.err));
        return;
    }
    assert_eq!(r.code, 0, "{msg}: {a:?}\n{}", show(&r.err));
    match cmp {
        VCmp::Sam(want) => {
            let got = std::fs::read(out).expect("out");
            let want = std::fs::read(want).expect("want");
            if let Err(e) = sam_compare(&got, &want) {
                panic!("{msg}: {e}");
            }
        }
        VCmp::SamOf(want) => {
            let r2 = view_run(&["view", "-h", "--no-PG", &os], None);
            assert_eq!(r2.code, 0, "{msg}: reading back\n{}", show(&r2.err));
            let want = std::fs::read(want).expect("want");
            if let Err(e) = sam_compare(&r2.out, &want) {
                panic!("{msg}: {e}");
            }
        }
        VCmp::Bam(want) => {
            let g = gunzip_bytes(&std::fs::read(out).expect("out"));
            let w = gunzip_bytes(&std::fs::read(want).expect("want"));
            assert!(g == w, "{msg}: BAM files differ");
        }
        VCmp::Count(n) => {
            let got = String::from_utf8(std::fs::read(out).expect("out")).expect("utf8");
            assert_eq!(
                got.trim_end().parse::<usize>().ok(),
                Some(*n),
                "{msg}: count {got:?}"
            );
        }
        VCmp::None => {}
    }
}

/// A deterministic stand-in for test.pl `gen_file` (Perl's `rand` cannot be reproduced):
/// the same layout (one reference, read pairs every 20 bases, NM/MD/RG tags), a BGZF SAM.
fn gen_file(prefix: &Path, size: usize, seed: u64) -> (PathBuf, usize) {
    let mut s = seed;
    let mut rnd = |n: u64| {
        s = s
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (s >> 33) % n
    };
    let seq: Vec<u8> = (0..size).map(|_| b"ACGT"[rnd(4) as usize]).collect();
    let qual: Vec<u8> = (0..size).map(|_| 33 + rnd(40) as u8).collect();
    // "$prefix.fa" and "$prefix.fa.fai", as test.pl names them
    let fasta = PathBuf::from(format!("{}.fa", prefix.display()));
    let mut fa = b">ref1\n".to_vec();
    for c in seq.chunks(60) {
        fa.extend_from_slice(c);
        fa.push(b'\n');
    }
    std::fs::write(&fasta, fa).expect("fa");
    let fai = PathBuf::from(format!("{}.fa.fai", prefix.display()));
    std::fs::write(&fai, format!("ref1\t{size}\t6\t60\t61\n")).expect("fai");
    let mut sam = format!(
        "@HD\tVN:1.4\tSO:coordinate\n@RG\tID:g1\tDS:Group 1\tLB:Lib1\tSM:Sample1\n@SQ\tSN:ref1\tLN:{size}\tUR:{}\n",
        slash(&fasta)
    )
    .into_bytes();
    let mut store = std::collections::BTreeMap::<usize, Vec<String>>::default();
    let mut rnum = 0;
    for i in 0..size {
        if i % 20 == 0 {
            rnum += 1;
            let l1 = 75 + rnd(50) as usize;
            let l2 = 75 + rnd(50) as usize;
            let pos2 = i + 275 + rnd(50) as usize;
            if pos2 + l2 <= size {
                let orient = rnd(2) == 1;
                let name = format!("ERR123456.{rnum}");
                let s1 = String::from_utf8_lossy(&seq[i..i + l1]).into_owned();
                let q1 = String::from_utf8_lossy(&qual[i..i + l1]).into_owned();
                let s2 = String::from_utf8_lossy(&seq[pos2..pos2 + l2]).into_owned();
                let q2 = String::from_utf8_lossy(&qual[pos2..pos2 + l2]).into_owned();
                let tl = pos2 + l2 - i;
                store.entry(i).or_default().push(format!(
                    "{name}\t{}\tref1\t{}\t40\t{l1}M\t=\t{}\t{tl}\t{s1}\t{q1}\tNM:i:0\tMD:Z:{l1}\tRG:Z:g1",
                    if orient { 99 } else { 163 },
                    i + 1,
                    pos2 + 1
                ));
                store.entry(pos2).or_default().push(format!(
                    "{name}\t{}\tref1\t{}\t40\t{l2}M\t=\t{}\t-{tl}\t{s2}\t{q2}\tNM:i:0\tMD:Z:{l2}\tRG:Z:g1",
                    if orient { 147 } else { 83 },
                    pos2 + 1,
                    i + 1
                ));
            }
        }
        if let Some(v) = store.remove(&i) {
            for r in v {
                sam.extend_from_slice(r.as_bytes());
                sam.push(b'\n');
            }
        }
    }
    let n = sam.split(|&c| c == b'\n').count() - 4;
    let out = prefix.with_extension("sam.gz");
    let mut z = Vec::new();
    {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut z), -1);
        w.write(&sam).expect("bgzf");
        w.close().expect("close");
    }
    std::fs::write(&out, z).expect("write");
    (out, n)
}

type RegSpec = Vec<(String, Option<i64>, Option<i64>)>;

/// One region test of test.pl `test_view`: name, input (0 = view.002, 1 = view.001),
/// the `filter_sam` arguments that give the expected records, options, regions.
type RegionTest<'a> = (&'static str, usize, Filt, Vec<&'a str>, Vec<&'static str>);

/// The region tests of test.pl `test_view`, run on the BAM inputs by `test_view` and on
/// the CRAM inputs by `test_view_cram_regions`. `beds` holds view.001.01, view.001.02,
/// view.002.01, view.002.02 and view.001.03.bed.
#[allow(clippy::too_many_lines)] // test.pl's table
fn view_region_tests(beds: &[String; 5]) -> Vec<RegionTest<'_>> {
    let [bed1, bed2, bed3, bed4, bed5] = beds;
    let f = Filt::default;
    let r = |s: &str, b: Option<i64>, e: Option<i64>| (s.to_string(), b, e);
    let bed1reg = vec![
        r("ref1", Some(11), Some(24)),
        r("ref1", Some(45), Some(45)),
        r("ref2", Some(17), Some(17)),
    ];
    let rt = |reg: RegSpec| Filt {
        region: Some(reg),
        ..f()
    };
    let rtf = |reg: RegSpec, g: Filt| Filt {
        region: Some(reg),
        ..g
    };
    vec![
        (
            "1bp_reg1",
            0,
            rt(vec![r("Z", None, None)]),
            vec![],
            vec!["Z"],
        ),
        (
            "1bp_reg2",
            0,
            rt(vec![r("Z", Some(30), None)]),
            vec![],
            vec!["Z:30"],
        ),
        (
            "1bp_reg3",
            0,
            rt(vec![r("Z", Some(20), Some(40))]),
            vec![],
            vec!["Z:20-40"],
        ),
        (
            "reg1",
            1,
            rt(vec![r("ref1", None, None)]),
            vec![],
            vec!["ref1"],
        ),
        (
            "reg2",
            1,
            rt(vec![r("ref1", Some(15), None)]),
            vec![],
            vec!["ref1:15"],
        ),
        (
            "reg3",
            1,
            rt(vec![r("ref1", Some(15), Some(45))]),
            vec![],
            vec!["ref1:15-45"],
        ),
        (
            "reg4",
            1,
            rt(vec![r("ref1", Some(15), Some(45)), r("ref2", None, None)]),
            vec![],
            vec!["ref1:15-45", "ref2"],
        ),
        (
            "reg5",
            1,
            rt(vec![
                r("ref1", Some(15), Some(45)),
                r("ref2", Some(16), None),
            ]),
            vec![],
            vec!["ref1:15-45", "ref2:16"],
        ),
        (
            "reg6",
            1,
            rt(vec![
                r("ref1", Some(15), Some(45)),
                r("ref2", Some(16), Some(31)),
            ]),
            vec![],
            vec!["ref1:15-45", "ref2:16-31"],
        ),
        (
            "reg7",
            1,
            rt(vec![
                r("ref1", Some(15), Some(15)),
                r("ref1", Some(45), Some(45)),
            ]),
            vec![],
            vec!["ref1:15-15", "ref1:45-45"],
        ),
        (
            "reg8",
            1,
            rtf(
                vec![r("ref1", None, None)],
                Filt {
                    flags_required: 128,
                    ..f()
                },
            ),
            vec!["-f", "128"],
            vec!["ref1"],
        ),
        (
            "reg9",
            1,
            rtf(
                vec![r("ref1", Some(15), Some(45))],
                Filt {
                    min_map_qual: 50,
                    ..f()
                },
            ),
            vec!["-q", "50"],
            vec!["ref1:15-45"],
        ),
        (
            "reg10",
            1,
            rtf(
                vec![r("ref1", Some(15), Some(45))],
                Filt {
                    read_groups: Some(vec!["grp2"]),
                    ..f()
                },
            ),
            vec!["-r", "grp2"],
            vec!["ref1:15-45"],
        ),
        (
            "reg_unmapped1",
            1,
            rt(vec![r("*", None, None)]),
            vec![],
            vec!["*"],
        ),
        (
            "1bp_bed3",
            0,
            rt(vec![r("Z", Some(20), Some(40))]),
            vec!["-L", &bed3],
            vec![],
        ),
        (
            "1bp_bed4",
            0,
            rt(vec![
                r("Z", Some(10), Some(15)),
                r("Z", Some(20), Some(20)),
                r("Z", Some(25), Some(30)),
                r("Z", Some(35), Some(35)),
                r("Z", Some(40), Some(50)),
            ]),
            vec!["-L", &bed4],
            vec![],
        ),
        ("bed1", 1, rt(bed1reg.clone()), vec!["-L", &bed1], vec![]),
        (
            "bed2",
            1,
            rt(vec![r("ref1", Some(6), Some(20))]),
            vec!["-L", &bed2],
            vec![],
        ),
        (
            "bed5",
            1,
            rt(vec![
                r("ref1", Some(11), Some(24)),
                r("ref1", Some(45), Some(45)),
                r("ref2", Some(12), Some(12)),
                r("ref2", Some(47), Some(47)),
            ]),
            vec!["-L", &bed5],
            vec![],
        ),
        (
            "1bp_bed3r1",
            0,
            rt(vec![r("Z", Some(20), Some(40))]),
            vec!["-L", &bed3],
            vec!["Z"],
        ),
        (
            "1bp_bed3r2",
            0,
            rt(vec![r("Z", Some(30), Some(40))]),
            vec!["-L", &bed3],
            vec!["Z:30"],
        ),
        (
            "1bp_bed3r3",
            0,
            rt(vec![r("Z", Some(20), Some(30))]),
            vec!["-L", &bed3],
            vec!["Z:10-30"],
        ),
        (
            "1bp_bed3r4",
            0,
            rt(vec![r("Z", Some(25), Some(35))]),
            vec!["-L", &bed3],
            vec!["Z:25-35"],
        ),
        (
            "bed1r1",
            1,
            rt(vec![r("ref1", Some(11), Some(16))]),
            vec!["-L", &bed1],
            vec!["ref1:11-16"],
        ),
        (
            "bed1r2",
            1,
            rt(vec![r("ref2", Some(17), Some(17))]),
            vec!["-L", &bed1],
            vec!["ref2"],
        ),
        (
            "bed1r11",
            1,
            rt(vec![
                r("ref1", Some(11), Some(15)),
                r("ref1", Some(45), Some(45)),
            ]),
            vec!["-L", &bed1],
            vec!["ref1:1-15", "ref1:44-45"],
        ),
        (
            "bed1f1",
            1,
            rtf(
                bed1reg.clone(),
                Filt {
                    read_groups: Some(vec!["grp1"]),
                    ..f()
                },
            ),
            vec!["-L", &bed1, "-r", "grp1"],
            vec![],
        ),
        (
            "bed1f2",
            1,
            rtf(
                bed1reg.clone(),
                Filt {
                    flags_required: 128,
                    ..f()
                },
            ),
            vec!["-L", &bed1, "-f", "128"],
            vec![],
        ),
        (
            "bed1f3",
            1,
            rtf(
                bed1reg.clone(),
                Filt {
                    min_map_qual: 5,
                    ..f()
                },
            ),
            vec!["-L", &bed1, "-q", "5"],
            vec![],
        ),
        (
            "bed1f1",
            1,
            rtf(
                vec![r("ref1", Some(11), Some(16))],
                Filt {
                    read_groups: Some(vec!["grp1"]),
                    ..f()
                },
            ),
            vec!["-L", &bed1, "-r", "grp1"],
            vec!["ref1:11-16"],
        ),
        (
            "bed1M1",
            1,
            rt(bed1reg.clone()),
            vec!["-L", &bed1, "-M", "--unmap"],
            vec![],
        ),
        (
            "bed1M2",
            1,
            rt(vec![r("ref1", Some(11), Some(24))]),
            vec!["-L", &bed1, "-M", "--unmap"],
            vec!["ref1:11-30"],
        ),
    ]
}

/// test.pl `test_view`; the CRAM cases that need `REF_PATH` (M5 header tags) are in
/// `test_view_cram_cases`. Every CRAM here is written by the port.
#[test]
fn test_view() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_view_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    let dat = test_dir().join("dat");
    let sam_no_ur = dat.join("view.001.sam");
    let sam_with_ur = t.join("view.001.sam");
    add_ur_tags(&sam_no_ur, &sam_with_ur, &slash(&dat.join("view.001.fa")));
    let out = |n: u32, ext: &str| t.join(format!("view.test{n:03}.{ext}"));
    let swu = slash(&sam_with_ur);
    let mut n = 1;
    let bam_with_ur_out = out(n, "bam");
    view_test(
        "SAM -> BAM -> SAM",
        &["-b", &swu, "--no-PG"],
        &bam_with_ur_out,
        false,
        None,
        &VCmp::SamOf(&sam_with_ur),
        false,
    );
    n += 1;
    let uncomp_bam = out(n, "bam");
    view_test(
        "SAM -> uncompressed BAM",
        &["-u", &swu, "--no-PG"],
        &uncomp_bam,
        false,
        None,
        &VCmp::Bam(&bam_with_ur_out),
        false,
    );
    n += 1;
    view_test(
        "uncompressed BAM -> SAM",
        &["-h", &slash(&uncomp_bam), "--no-PG"],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    n += 1;
    let fast_bam = out(n, "bam");
    view_test(
        "SAM -> fast compressed BAM",
        &["-1", &swu, "--no-PG"],
        &fast_bam,
        false,
        None,
        &VCmp::Bam(&bam_with_ur_out),
        false,
    );
    n += 1;
    view_test(
        "fast compressed BAM -> SAM",
        &["-h", &slash(&fast_bam), "--no-PG"],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    let cram_with_ur_out = out(n, "cram");
    view_test(
        "SAM -> CRAM -> SAM (UR header tags)",
        &["-C", &swu, "--no-PG"],
        &cram_with_ur_out,
        false,
        None,
        &VCmp::SamOf(&sam_with_ur),
        false,
    );
    n += 2; // 7 (M5 header tags) is in test_view_cram_cases
    let cram_from_bam = out(n, "cram");
    view_test(
        "BAM -> CRAM with UR -> SAM",
        &["-C", &slash(&bam_with_ur_out), "--no-PG"],
        &cram_from_bam,
        false,
        None,
        &VCmp::SamOf(&sam_with_ur),
        false,
    );
    n += 1;
    let bam_no_ur = out(n, "bam");
    view_test(
        "SAM -> BAM (M5 header tags)",
        &["-b", &slash(&sam_no_ur), "--no-PG"],
        &bam_no_ur,
        false,
        None,
        &VCmp::SamOf(&sam_no_ur),
        false,
    );
    n += 2; // 10 (M5 header tags) is in test_view_cram_cases
    view_test(
        "CRAM -> BAM with UR",
        &["-b", &slash(&cram_from_bam), "--no-PG"],
        &out(n, "bam"),
        false,
        None,
        &VCmp::SamOf(&sam_with_ur),
        false,
    );
    n += 2; // 12 (M5 header tags) is in test_view_cram_cases
    view_test(
        "SAM -> SAM via stdout",
        &["-h", &swu, "--no-PG"],
        &out(n, "sam"),
        true,
        None,
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    n += 1;
    view_test(
        "SAM -> BAM via stdout",
        &["-b", &swu, "--no-PG"],
        &out(n, "bam"),
        true,
        None,
        &VCmp::Bam(&bam_with_ur_out),
        false,
    );
    n += 1;
    view_test(
        "SAM -> CRAM via stdout",
        &["-C", &swu, "--no-PG"],
        &out(n, "cram"),
        true,
        None,
        &VCmp::SamOf(&sam_with_ur),
        false,
    );
    n += 1;
    view_test(
        "SAM from stdin -> SAM",
        &["-h", "-", "--no-PG"],
        &out(n, "sam"),
        false,
        Some(&sam_with_ur),
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    n += 1;
    view_test(
        "BAM from stdin -> SAM",
        &["-h", "-", "--no-PG"],
        &out(n, "sam"),
        false,
        Some(&bam_with_ur_out),
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    n += 1;
    view_test(
        "CRAM from stdin -> SAM",
        &["-h", "-", "--no-PG"],
        &out(n, "sam"),
        false,
        Some(&cram_with_ur_out),
        &VCmp::Sam(&sam_with_ur),
        false,
    );
    n += 1;
    view_test(
        "SAM -> BAM --remove-ur -> SAM",
        &["-b", "--remove-ur", &swu, "--no-PG"],
        &out(n, "bam"),
        false,
        None,
        &VCmp::SamOf(&sam_no_ur),
        false,
    );
    n += 1;
    let sam_header = t.join("view.001.header.sam");
    filter_sam(
        &sam_with_ur,
        &sam_header,
        &Filt {
            no_body: true,
            ..Filt::default()
        },
    );
    view_test(
        "view -H (SAM input)",
        &["-H", &swu, "--no-PG"],
        &out(n, "header"),
        false,
        None,
        &VCmp::Sam(&sam_header),
        false,
    );
    n += 1;
    view_test(
        "view -H (BAM input)",
        &["-H", &slash(&bam_with_ur_out), "--no-PG"],
        &out(n, "header"),
        false,
        None,
        &VCmp::Sam(&sam_header),
        false,
    );
    n += 1;
    view_test(
        "view -H (CRAM input)",
        &["-H", &slash(&cram_with_ur_out), "--no-PG"],
        &out(n, "header"),
        false,
        None,
        &VCmp::Sam(&sam_header),
        false,
    );
    n += 1;
    let sam_body = t.join("view.001.body.sam");
    filter_sam(
        &sam_with_ur,
        &sam_body,
        &Filt {
            no_header: true,
            ..Filt::default()
        },
    );
    view_test(
        "No headers (SAM input)",
        &[&swu, "--no-PG"],
        &out(n, "body"),
        false,
        None,
        &VCmp::Sam(&sam_body),
        false,
    );
    n += 1;
    view_test(
        "No headers (BAM input)",
        &[&slash(&bam_with_ur_out), "--no-PG"],
        &out(n, "body"),
        false,
        None,
        &VCmp::Sam(&sam_body),
        false,
    );
    n += 1;
    view_test(
        "No headers (CRAM input)",
        &[&slash(&cram_with_ur_out), "--no-PG"],
        &out(n, "body"),
        false,
        None,
        &VCmp::Sam(&sam_body),
        false,
    );
    n += 1;
    let fogn = t.join("view.001.fogn");
    std::fs::write(&fogn, "grp1\ngrp3\n").expect("fogn");
    let fobc = t.join("view.001.fobc");
    std::fs::write(&fobc, "ACGT\nAATTCCGG\n").expect("fobc");
    let forn = t.join("view.001.forn");
    std::fs::write(&forn, "ref1_grp1_p001\nunaligned_grp3_p001\nr008\nr009\n").expect("forn");
    let (fogn_s, forn_s) = (slash(&fogn), slash(&forn));
    let d_fobc = format!("BC:{}", slash(&fobc));
    let d_fogn = format!("RG:{fogn_s}");
    let d_bclong = format!("BClong:{}", slash(&fobc));
    let f = Filt::default;
    let all_tags = "RG,BC,NM,MD,H0,aa,ab,za,ba,bb,bc,bd,be,bf,bg,ia";
    let neg_tags = format!("^{all_tags}");
    let filters: Vec<(&str, Filt, Vec<&str>, bool)> = vec![
        (
            "req128",
            Filt {
                flags_required: 128,
                ..f()
            },
            vec!["-f", "128"],
            false,
        ),
        (
            "rej128",
            Filt {
                flags_rejected: 128,
                ..f()
            },
            vec!["-F", "128"],
            false,
        ),
        (
            "rej128req2",
            Filt {
                flags_rejected: 128,
                flags_required: 2,
                ..f()
            },
            vec!["-F", "128", "-f", "2"],
            false,
        ),
        (
            "rg_grp2",
            Filt {
                read_groups: Some(vec!["grp2"]),
                ..f()
            },
            vec!["-r", "grp2"],
            false,
        ),
        (
            "rg_fogn",
            Filt {
                read_groups: Some(vec!["grp1", "grp3"]),
                ..f()
            },
            vec!["-R", &fogn_s],
            false,
        ),
        (
            "rg_both",
            Filt {
                read_groups: Some(vec!["grp1", "grp2", "grp3"]),
                ..f()
            },
            vec!["-R", &fogn_s, "-r", "grp2"],
            false,
        ),
        (
            "rg_both2",
            Filt {
                read_groups: Some(vec!["grp1", "grp2", "grp3"]),
                ..f()
            },
            vec!["-r", "grp2", "-R", &fogn_s],
            false,
        ),
        (
            "rn",
            Filt {
                read_names: Some(vec![
                    "unaligned_grp3_p001",
                    "ref1_grp1_p001",
                    "r008",
                    "r009",
                ]),
                ..f()
            },
            vec!["-N", &forn_s],
            false,
        ),
        (
            "tv_BC",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "TGCA", "AATTCCGG"]),
                ..f()
            },
            vec!["-d", "BC"],
            false,
        ),
        (
            "tv_BC_TGCA",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["TGCA"]),
                ..f()
            },
            vec!["-d", "BC:TGCA"],
            false,
        ),
        (
            "tv_BC_fobc",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "AATTCCGG"]),
                ..f()
            },
            vec!["-D", &d_fobc],
            false,
        ),
        (
            "tv_D_and_d",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "TGCA", "AATTCCGG"]),
                ..f()
            },
            vec!["-D", &d_fobc, "-d", "BC:TGCA"],
            false,
        ),
        (
            "tv_d_and_D",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "TGCA", "AATTCCGG"]),
                ..f()
            },
            vec!["-d", "BC:TGCA", "-D", &d_fobc],
            false,
        ),
        (
            "tv_D_RG_fogn",
            Filt {
                tag: "RG",
                tag_values: Some(vec!["grp1", "grp3"]),
                ..f()
            },
            vec!["-D", &d_fogn],
            false,
        ),
        (
            "tv_d_non_existent_tag",
            Filt {
                tag: "NE",
                tag_values: Some(vec!["TGCA"]),
                ..f()
            },
            vec!["-d", "NE:TGCA"],
            false,
        ),
        (
            "tv_d_no_tag",
            Filt {
                tag: "",
                tag_values: Some(vec!["TGCA"]),
                ..f()
            },
            vec!["-d", "TGCA"],
            true,
        ),
        (
            "tv_D_invalid_tag_fobc",
            Filt {
                tag: "BClong",
                tag_values: Some(vec!["ACGT", "AATTCCGG"]),
                ..f()
            },
            vec!["-D", &d_bclong],
            true,
        ),
        (
            "tv_d_different_tags",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "grp2"]),
                ..f()
            },
            vec!["-d", "BC:ACGT", "-d", "RG:grp2"],
            true,
        ),
        (
            "tv_NM_13",
            Filt {
                tag: "NM",
                tag_values: Some(vec!["13"]),
                ..f()
            },
            vec!["-d", "NM:13"],
            false,
        ),
        (
            "tv_ab_z",
            Filt {
                tag: "ab",
                tag_values: Some(vec!["z"]),
                ..f()
            },
            vec!["-d", "ab:z"],
            false,
        ),
        (
            "lib2",
            Filt {
                libraries: Some(vec!["Library 2"]),
                ..f()
            },
            vec!["-l", "Library 2"],
            false,
        ),
        (
            "lib3",
            Filt {
                libraries: Some(vec!["Library 3"]),
                ..f()
            },
            vec!["-l", "Library 3"],
            false,
        ),
        (
            "mq50",
            Filt {
                min_map_qual: 50,
                ..f()
            },
            vec!["-q", "50"],
            false,
        ),
        (
            "mq99",
            Filt {
                min_map_qual: 99,
                ..f()
            },
            vec!["-q", "99"],
            false,
        ),
        (
            "mq100",
            Filt {
                min_map_qual: 100,
                ..f()
            },
            vec!["-q", "100"],
            false,
        ),
        (
            "tags1",
            Filt {
                strip_tags: Some(vec!["fa"]),
                ..f()
            },
            vec!["-x", "fa"],
            false,
        ),
        (
            "tags2",
            Filt {
                strip_tags: Some(vec!["fa", "ha"]),
                ..f()
            },
            vec!["-x", "fa", "-x", "ha"],
            false,
        ),
        (
            "tags2",
            Filt {
                strip_tags: Some(vec!["fa", "ha"]),
                ..f()
            },
            vec!["-x", "fa,ha"],
            false,
        ),
        (
            "tags2",
            Filt {
                strip_tags: Some(vec!["fa", "ha"]),
                ..f()
            },
            vec!["-x", &neg_tags],
            false,
        ),
        (
            "tags2",
            Filt {
                strip_tags: Some(vec!["fa", "ha"]),
                ..f()
            },
            vec!["--keep-tag", all_tags],
            false,
        ),
        (
            "tags_rg1",
            Filt {
                strip_tags: Some(vec!["fa"]),
                read_groups: Some(vec!["grp2"]),
                ..f()
            },
            vec!["-x", "fa", "-r", "grp2"],
            false,
        ),
        (
            "tags_rg2",
            Filt {
                strip_tags: Some(vec!["RG"]),
                read_groups: Some(vec!["grp2"]),
                ..f()
            },
            vec!["-x", "RG", "-r", "grp2"],
            false,
        ),
        (
            "qlen10",
            Filt {
                min_qlen: 10,
                ..f()
            },
            vec!["-m", "10"],
            false,
        ),
        (
            "qlen11",
            Filt {
                min_qlen: 11,
                ..f()
            },
            vec!["-m", "11"],
            false,
        ),
        (
            "qlen15",
            Filt {
                min_qlen: 15,
                ..f()
            },
            vec!["-m", "15"],
            false,
        ),
        (
            "qlen16",
            Filt {
                min_qlen: 16,
                ..f()
            },
            vec!["-m", "16"],
            false,
        ),
        (
            "expr_rej128req2",
            Filt {
                flags_rejected: 128,
                flags_required: 2,
                ..f()
            },
            vec!["-e", "!(flag & 128) && (flag & 2)"],
            false,
        ),
        (
            "expr_BC",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "TGCA", "AATTCCGG"]),
                ..f()
            },
            vec!["-e", "[BC]"],
            false,
        ),
        (
            "expr_BC2",
            Filt {
                tag: "BC",
                tag_values: Some(vec!["ACGT", "AATTCCGG"]),
                ..f()
            },
            vec!["-e", "[BC] == \"ACGT\" || [BC] == \"AATTCCGG\""],
            false,
        ),
        (
            "expr_mq50",
            Filt {
                min_map_qual: 50,
                ..f()
            },
            vec!["-e", "mapq >= 50"],
            false,
        ),
        (
            "expr_mq99",
            Filt {
                min_map_qual: 99,
                ..f()
            },
            vec!["-e", "mapq >= 99"],
            false,
        ),
        (
            "expr_mq100",
            Filt {
                min_map_qual: 100,
                ..f()
            },
            vec!["-e", "mapq >= 100"],
            false,
        ),
    ];
    let bam_s = slash(&bam_with_ur_out);
    let cram_s = slash(&cram_with_ur_out);
    for (name, filt, args, fail) in &filters {
        let sam_file = t.join(format!("view.001.{name}.sam"));
        let (total, accepted) = filter_sam(&sam_with_ur, &sam_file, filt);
        for input in [&swu, &bam_s, &cram_s] {
            let counts = out(n, "counts.json");
            let cs = slash(&counts);
            let mut a: Vec<&str> = vec!["-h"];
            a.extend(args.iter().copied());
            if !fail {
                a.extend(["--save-counts", &cs]);
            }
            a.extend([input.as_str(), "--no-PG"]);
            view_test(
                &format!("{n}: Filter {args:?} ({input})"),
                &a,
                &out(n, "sam"),
                false,
                None,
                &VCmp::Sam(&sam_file),
                *fail,
            );
            if !fail {
                check_saved_counts(&counts, total, accepted);
            }
            n += 1;
            let mut a: Vec<&str> = vec!["-c"];
            a.extend(args.iter().copied());
            a.extend([input.as_str(), "--no-PG"]);
            view_test(
                &format!("{n}: Count {args:?} ({input})"),
                &a,
                &out(n, "count"),
                true,
                None,
                &VCmp::Count(sam_records(&sam_file)),
                *fail,
            );
            n += 1;
        }
    }
    let sam_no_ur2 = dat.join("view.002.sam");
    let sam_with_ur2 = t.join("view.002.sam");
    add_ur_tags(&sam_no_ur2, &sam_with_ur2, &slash(&dat.join("view.002.fa")));
    let bam2 = out(n, "bam");
    view_test(
        "1bp reads file SAM -> BAM -> SAM",
        &["-b", &slash(&sam_with_ur2), "--no-PG"],
        &bam2,
        false,
        None,
        &VCmp::SamOf(&sam_with_ur2),
        false,
    );
    n += 1;
    for b in [&bam_with_ur_out, &bam2] {
        let r = run(&["index", &slash(b)], b"", false);
        assert_eq!(r.code, 0, "index {}", show(&r.err));
    }
    let region_sams = [&sam_with_ur2, &sam_with_ur];
    let region_bams = [slash(&bam2), slash(&bam_with_ur_out)];
    let bed = |x: &str| slash(&dat.join(x));
    let beds = [
        bed("view.001.01.bed"),
        bed("view.001.02.bed"),
        bed("view.002.01.bed"),
        bed("view.002.02.bed"),
        bed("view.001.03.bed"),
    ];
    let tests = view_region_tests(&beds);
    for (name, which, filt, opts, regs) in &tests {
        let sam_file = t.join(format!("view.{name}.sam"));
        filter_sam(region_sams[*which], &sam_file, filt);
        let input = &region_bams[*which];
        let mut a: Vec<&str> = vec!["-h"];
        a.extend(opts.iter().copied());
        a.push(input);
        a.extend(regs.iter().copied());
        a.push("--no-PG");
        view_test(
            &format!("{n}: Region {opts:?} {regs:?}"),
            &a,
            &out(n, "sam"),
            false,
            None,
            &VCmp::Sam(&sam_file),
            false,
        );
        n += 1;
        a[0] = "-c";
        view_test(
            &format!("{n}: Count {opts:?} {regs:?}"),
            &a,
            &out(n, "count"),
            true,
            None,
            &VCmp::Count(sam_records(&sam_file)),
            false,
        );
        n += 3; // CRAM region and count
    }
    view_test(
        "-L with nested regions",
        &[
            "-h",
            "-L",
            &bed("nested.bed"),
            "--no-PG",
            &bed("large_chrom.sam"),
        ],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&dat.join("nested.expected.sam")),
        false,
    );
    n += 1;
    let sam_no_sq = t.join("view.001.no_sq.sam");
    filter_sam(&sam_no_ur, &sam_no_sq, &Filt { no_sq: true, ..f() });
    let sam_no_m5 = t.join("view.001.no_m5.sam");
    filter_sam(&sam_no_ur, &sam_no_m5, &Filt { no_m5: true, ..f() });
    let bam_no_m5 = t.join("view.001.no_sq.bam");
    view_test(
        "Make BAM with no M5/UR tags",
        &["-b", &slash(&sam_no_m5), "--no-PG"],
        &bam_no_m5,
        false,
        None,
        &VCmp::SamOf(&sam_no_m5),
        false,
    );
    n += 1;
    // the reference and its index are copied into tmp (-T may write a .fai next to it)
    let ref_file = t.join("view.001.fa");
    std::fs::copy(dat.join("view.001.fa"), &ref_file).expect("fa");
    let ref_idx = t.join("view.001.fa.fai");
    std::fs::copy(dat.join("view.001.fa.fai"), &ref_idx).expect("fai");
    let (rf, ri) = (slash(&ref_file), slash(&ref_idx));
    // test.pl compares the CRAM cases with $sam_with_ur, whose UR names the FASTA the CRAM
    // was made from: here the copy
    let sam_with_tmp_ur = t.join("view.001.tmp_ur.sam");
    add_ur_tags(&sam_no_ur, &sam_with_tmp_ur, &rf);
    for input in [slash(&sam_no_sq), slash(&bam_no_m5)] {
        for topt in [["-t", ri.as_str()], ["-T", rf.as_str()]] {
            view_test(
                &format!("{n}: Add @SQ with {topt:?} -> SAM"),
                &["-h", topt[0], topt[1], &input, "--no-PG"],
                &out(n, "sam"),
                false,
                None,
                &VCmp::Sam(&sam_no_m5),
                false,
            );
            n += 1;
        }
    }
    for input in [slash(&sam_no_sq), slash(&bam_no_m5)] {
        for topt in [["-t", ri.as_str()], ["-T", rf.as_str()]] {
            view_test(
                &format!("{n}: Add @SQ with {topt:?} -> BAM"),
                &["-b", topt[0], topt[1], &input, "--no-PG"],
                &out(n, "bam"),
                false,
                None,
                &VCmp::SamOf(&sam_no_m5),
                false,
            );
            n += 1;
        }
    }
    for input in [slash(&sam_no_sq), slash(&bam_no_m5)] {
        for topt in [["-t", ri.as_str()], ["-T", rf.as_str()]] {
            view_test(
                &format!("{n}: Add @SQ with {topt:?} -> CRAM"),
                &["-C", topt[0], topt[1], &input, "--no-PG"],
                &out(n, "cram"),
                false,
                None,
                &VCmp::SamOf(&sam_with_tmp_ur),
                false,
            );
            n += 1;
        }
    }
    n += 2; // CRAM without UR (REF_PATH) and its -T decoding: test_view_cram_cases
    view_test(
        "CIGAR B-operator removal",
        &["-h", "-B", &bed("view.003.sam"), "--no-PG"],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&dat.join("view.003.expected.sam")),
        false,
    );
    n += 1;
    let (big_sam, big_count) = gen_file(&t.join("view.big"), 200_000, 99);
    let big_bam = out(n, "bam");
    view_test(
        "Big SAM -> BAM",
        &["-b", &slash(&big_sam), "--no-PG"],
        &big_bam,
        false,
        None,
        &VCmp::None,
        false,
    );
    n += 1;
    for th in ["2", "4"] {
        view_test(
            &format!("Big SAM -> BAM ({th} threads)"),
            &["-b", "-@", th, &slash(&big_sam), "--no-PG"],
            &out(n, "bam"),
            false,
            None,
            &VCmp::Bam(&big_bam),
            false,
        );
        n += 1;
    }
    let big_text = t.join("view.big.sam");
    std::fs::write(
        &big_text,
        gunzip_bytes(&std::fs::read(&big_sam).expect("big")),
    )
    .expect("big sam");
    let big_cram = out(n, "cram");
    view_test(
        "Big SAM -> CRAM",
        &["-C", &slash(&big_sam), "--no-PG"],
        &big_cram,
        false,
        None,
        &VCmp::SamOf(&big_text),
        false,
    );
    n += 1;
    for th in ["2", "4"] {
        view_test(
            &format!("Big SAM -> CRAM ({th} threads)"),
            &["-C", "-@", th, &slash(&big_sam), "--no-PG"],
            &out(n, "cram"),
            false,
            None,
            &VCmp::SamOf(&big_text),
            false,
        );
        n += 1;
    }
    for input in [slash(&big_sam), slash(&big_bam), slash(&big_cram)] {
        for frac in [0.2f64, 0.5, 0.8] {
            let mut counts = Vec::new();
            for tr in 0..10 {
                let s = format!("{}", f64::from(tr) + frac);
                let r = view_run(&["view", "-s", &s, &input], None);
                assert_eq!(r.code, 0, "{}", show(&r.err));
                let mut names = std::collections::HashMap::<Vec<u8>, usize>::default();
                for l in r.out.split(|&c| c == b'\n').filter(|l| !l.is_empty()) {
                    let name = l.split(|&c| c == b'\t').next().unwrap_or(b"").to_vec();
                    *names.entry(name).or_default() += 1;
                }
                assert!(
                    names.values().all(|&v| v == 2),
                    "subsample {s}: a pair split"
                );
                counts.push(names.values().sum::<usize>());
            }
            let (lo, hi) = (
                big_count as f64 * frac * 0.95,
                big_count as f64 * frac * 1.05,
            );
            assert!(
                counts.iter().all(|&c| (c as f64) >= lo && (c as f64) <= hi),
                "subsample {frac} {input}: {counts:?} not in {lo}..{hi}"
            );
            n += 1;
        }
    }
    let variants: [&[&str]; 3] = [
        &["--subsample", "0.5"],
        &["--subsample", "0.5", "--subsample-seed", "auto"],
        &["-s", "auto.5"],
    ];
    for v in variants {
        let mut input = big_bam.clone();
        let mut prev = big_count as f64;
        for round in 1..=3 {
            let o = t.join(format!("view.test{n:03}.round{round}.bam"));
            let mut a: Vec<&str> = vec!["view", "-b"];
            a.extend_from_slice(v);
            let is = slash(&input);
            let os = slash(&o);
            a.extend([is.as_str(), "-o", &os]);
            let r = view_run(&a, None);
            assert_eq!(r.code, 0, "{}", show(&r.err));
            let c = view_run(&["view", "-c", &os], None);
            let count: f64 = show(&c.out).trim().parse().expect("count");
            let exp = prev * 0.5;
            assert!(
                count >= exp * 0.7 && count <= exp * 1.3,
                "{v:?} round {round}: {count} vs {exp}"
            );
            prev = count;
            input = o;
        }
        n += 1;
    }
    let co = t.join("sub_co.bam");
    let cos = slash(&co);
    let r = view_run(
        &[
            "view",
            "-b",
            "--subsample",
            "0.5",
            "--subsample-seed",
            "42",
            &slash(&big_bam),
            "-o",
            &cos,
        ],
        None,
    );
    assert_eq!(r.code, 0);
    let h = view_run(&["view", "-H", &cos], None);
    assert!(
        show(&h.out)
            .lines()
            .any(|l| l == "@CO\tSub-sampled fraction=0.5 seed=42"),
        "{}",
        show(&h.out)
    );
    n += 1;
    // SAM add PG (this port's @PG carries its own ID/PN, ledger D2)
    let r = view_run(&["view", "-h", &slash(&sam_no_ur)], None);
    assert_eq!(r.code, 0);
    let got = show(&r.out).replace(
        "ID:OpaqsRustySamtools\tPN:OpaqsRustySamtools",
        "ID:samtools\tPN:samtools",
    );
    if let Err(e) = sam_compare(got.as_bytes(), &expected("dat/view.004.expected.sam")) {
        panic!("SAM add PG: {e}");
    }
    n += 1;
    let dup = bed("view.005.sam");
    view_test(
        "Unset dup flag, remove dt and do tags",
        &[
            "-h",
            "--remove-flags",
            "DUP",
            "-x",
            "do",
            "-x",
            "dt",
            "--no-PG",
            &dup,
        ],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&dat.join("view.005.expected.sam")),
        false,
    );
    n += 1;
    view_test(
        "Unmap dup flagged reads",
        &["-h", "-F", "DUP", "-p", "--no-PG", &dup],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Sam(&dat.join("view.005.unmap.expected.sam")),
        false,
    );
    n += 1;
    view_test(
        "Unmap dup flagged reads (count)",
        &["-c", "-F", "DUP", "-p", "--no-PG", &dup],
        &out(n, "sam"),
        false,
        None,
        &VCmp::Count(2),
        false,
    );
    n += 1;
    let base = t.join(format!("view.test{n:03}.sam"));
    let bs = slash(&base);
    // test.pl names one file for both sides here, and samtools 1.25 loses the 2 records of the
    // main output in it (8 of 10 are left, exit 0). The port refuses that (ledger D17 (q)); with
    // two files the unselected side is what upstream expects
    let args = ["-h", "-U", &bs, "-F", "DUP", "-p", "--no-PG", &dup];
    let msg = "Unmap + Unoutput dup flagged reads";
    view_test(msg, &args, &base, false, None, &VCmp::None, true);
    let main = t.join(format!("view.test{n:03}.main.sam"));
    view_test(msg, &args, &main, false, None, &VCmp::None, false);
    assert_eq!((sam_records(&main), sam_records(&base)), (2, 8));
    let want = std::fs::read(dat.join("view.005.unoutput.expected.sam")).expect("want");
    if let Err(e) = sam_compare(&std::fs::read(&base).expect("out"), &want) {
        panic!("{msg}: {e}");
    }
    let fp = PathBuf::from(fixture_copy("dat/view.fetch-pairs.bam", t));
    let fps = slash(&fp);
    assert_eq!(run(&["index", &fps], b"", false).code, 0);
    let cases: [(&[&str], &str, usize, usize); 3] = [
        (
            &[
                "6:25515943-25515943",
                "6:25020026-25020026",
                "6:25515822-25515822",
            ],
            "dat/view.fetch-pairs.expected.sam",
            28,
            28,
        ),
        (
            &["6:25515857-25515857"],
            "dat/view.fetch-pairs.filter0.expected.sam",
            34,
            34,
        ),
        (
            &["6:25515857-25515857"],
            "dat/view.fetch-pairs.filter1.expected.sam",
            31,
            28,
        ),
    ];
    for (i, (regs, want, total, acc)) in cases.iter().enumerate() {
        let counts = t.join(format!("fp{i}.counts.json"));
        let cs = slash(&counts);
        let mut a: Vec<&str> = vec!["--no-PG", "--save-counts", &cs, "--fetch-pairs"];
        if i == 2 {
            a.extend(["--exclude-flags", "DUP"]);
        }
        a.push(&fps);
        a.extend(regs.iter().copied());
        view_test(
            &format!("fetch pairs {i}"),
            &a,
            &t.join(format!("fp{i}.bam")),
            false,
            None,
            &VCmp::SamOf(&test_dir().join(want)),
            false,
        );
        check_saved_counts(&counts, *total, *acc);
    }
}

/// The CRAM cases of test.pl `test_view` that need `REF_PATH` (test.pl sets it to
/// dat/cram_md5 for the whole test): view.001 without UR tags, its references found by
/// their M5 tags. The EXE runs them with `REF_PATH` naming that folder (and `REF_CACHE` an
/// empty one of the temporary folder): case 7 (SAM -> CRAM -> SAM), 10 (SAM -> BAM -> CRAM
/// -> SAM), 12 (CRAM -> BAM -> SAM), "Make CRAM with no UR field", then that CRAM decoded
/// in process with `-T` (no `REF_PATH` needed).
#[test]
fn test_view_cram_cases() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_view_cram_m5_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    std::fs::create_dir_all(t.join("refcache")).expect("refcache");
    let ref_path = format!("{}/%s", slash(&test_dir().join("dat/cram_md5")));
    let exe = |a: &[&str]| {
        let r = exe_run_refpath(a, t, &ref_path, b"");
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        r
    };
    let dat = test_dir().join("dat");
    let sam_no_ur = dat.join("view.001.sam");
    let sno = slash(&sam_no_ur);
    let want = std::fs::read(&sam_no_ur).expect("view.001.sam");
    let back = |msg: &str, f: &str| {
        let r = exe(&["view", "-h", "--no-PG", f]);
        if let Err(e) = sam_compare(&r.out, &want) {
            panic!("{msg}: {e}");
        }
    };
    let p = |n: &str| slash(&t.join(n));
    // 7
    exe(&["view", "-o", &p("t7.cram"), "-C", &sno, "--no-PG"]);
    back("SAM -> CRAM -> SAM (M5 header tags)", &p("t7.cram"));
    // 9 (BAM, in test_view too), 10
    exe(&["view", "-o", &p("t9.bam"), "-b", &sno, "--no-PG"]);
    exe(&["view", "-o", &p("t10.cram"), "-C", &p("t9.bam"), "--no-PG"]);
    back("SAM -> BAM -> CRAM -> SAM (M5 header tags)", &p("t10.cram"));
    // 12
    exe(&["view", "-o", &p("t12.bam"), "-b", &p("t10.cram"), "--no-PG"]);
    back("CRAM -> BAM with M5", &p("t12.bam"));
    // CRAM with no UR field, decoded with -T
    exe(&["view", "-o", &p("tnour.cram"), "-C", &sno, "--no-PG"]);
    let rf = slash(&dat.join("view.001.fa"));
    let r = run(
        &[
            "view",
            "-o",
            &p("tnour.sam"),
            "-T",
            &rf,
            &p("tnour.cram"),
            "--no-PG",
        ],
        b"",
        false,
    );
    assert_eq!(
        r.code,
        0,
        "Decoding CRAM with no UR field via -T: {}",
        show(&r.err)
    );
    let got = std::fs::read(t.join("tnour.sam")).expect("out");
    if let Err(e) = sam_compare(&got, &want) {
        panic!("Decoding CRAM with no UR field via -T: {e}");
    }
    let n = std::fs::read_dir(t.join("refcache")).map_or(0, Iterator::count);
    assert_eq!(n, 0, "a reference was cached");
}

/// The port run in process, its exit status asserted 0.
fn port_ok(args: &[&str]) {
    let r = run(args, b"", false);
    assert_eq!(r.code, 0, "{args:?}: {}", show(&r.err));
}

/// The CRAM region and count cases of test.pl `test_view`: the port writes `view -C
/// --no-PG` of the UR-tagged view.002 and view.001 SAMs and indexes them, as test.pl does,
/// then runs every region test of `view_region_tests` on them, as test.pl does for its
/// CRAM inputs, the records compared with `filter_sam`'s.
#[test]
fn test_view_cram_regions() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_view_cram_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    let samtools = port_ok;
    let dat = test_dir().join("dat");
    let mut sams = Vec::new();
    let mut crams = Vec::new();
    for v in ["002", "001"] {
        let sam = t.join(format!("view.{v}.sam"));
        add_ur_tags(
            &dat.join(format!("view.{v}.sam")),
            &sam,
            &slash(&dat.join(format!("view.{v}.fa"))),
        );
        let cram = slash(&t.join(format!("view.{v}.cram")));
        samtools(&["view", "-C", &slash(&sam), "--no-PG", "-o", &cram]);
        samtools(&["index", &cram]);
        sams.push(sam);
        crams.push(cram);
    }
    let bed = |x: &str| slash(&dat.join(x));
    let beds = [
        bed("view.001.01.bed"),
        bed("view.001.02.bed"),
        bed("view.002.01.bed"),
        bed("view.002.02.bed"),
        bed("view.001.03.bed"),
    ];
    let tests = view_region_tests(&beds);
    assert!(tests.len() > 30, "the region table is test.pl's");
    for (i, (name, which, filt, opts, regs)) in tests.iter().enumerate() {
        let sam_file = t.join(format!("view.{name}.{i}.sam"));
        filter_sam(&sams[*which], &sam_file, filt);
        let mut a: Vec<&str> = vec!["-h"];
        a.extend(opts.iter().copied());
        a.push(&crams[*which]);
        a.extend(regs.iter().copied());
        a.push("--no-PG");
        view_test(
            &format!("{i}: Region {opts:?} {regs:?} (CRAM input)"),
            &a,
            &t.join(format!("region{i}.sam")),
            false,
            None,
            &VCmp::Sam(&sam_file),
            false,
        );
        a[0] = "-c";
        view_test(
            &format!("{i}: Count {opts:?} {regs:?} (CRAM input)"),
            &a,
            &t.join(format!("region{i}.count")),
            true,
            None,
            &VCmp::Count(sam_records(&sam_file)),
            false,
        );
    }
}

/// The `view` checks of test.pl `test_index` (BAM and BGZF SAM; the CRAM case waits for
/// phase 7), with and without `-@ 2`.
#[test]
fn test_index_view_cases() {
    for threads in [None, Some("2")] {
        let tmp = tempfile::tempdir().expect("tmp");
        let t = tmp.path();
        let th: Vec<&str> = threads.map_or(vec![], |n| vec!["-@", n]);
        let with = |cmd: &str, rest: &[&str]| -> Run {
            let mut a = vec![cmd];
            a.extend(th.iter().copied());
            a.extend_from_slice(rest);
            run(&a, b"", false)
        };
        let lc = slash(&t.join("large_chrom.bam"));
        let r = with(
            "view",
            &[
                "-b",
                &slash(&test_dir().join("dat/large_chrom.sam")),
                "-o",
                &lc,
            ],
        );
        assert_eq!(r.code, 0, "{}", show(&r.err));
        assert_eq!(with("index", &["-c", &lc]).code, 0);
        for reg in ["ref2", "ref2:1-541556283"] {
            let r = with("view", &[&lc, reg]);
            assert_eq!(r.code, 0, "{}", show(&r.err));
            assert!(
                r.out == expected("dat/large_chrom.out"),
                "large_chrom {reg}:\n{}",
                show(&r.out)
            );
        }
        let b = fixture_copy("dat/test_input_1_b.bam", t);
        let bai = slash(&t.join("test_input_1_b.bam.bai.x"));
        assert_eq!(with("index", &[&b, &bai]).code, 0);
        let r = with("view", &["-X", &b, &bai, "ref2"]);
        assert!(
            r.code == 0 && r.out == expected("dat/test_input_1_b.X.expected"),
            "-X ref2: {}",
            show(&r.err)
        );
        let r = with("view", &["-X", &b, &bai]);
        assert!(
            r.code == 0 && r.out == expected("dat/test_input_1_b.X2.expected"),
            "-X: {}",
            show(&r.err)
        );
        let opt = slash(&t.join("opt.bam.bai"));
        assert_eq!(with("index", &["-o", &opt, &b]).code, 0);
        let r = with("view", &["-X", &b, &opt, "ref2"]);
        assert!(
            r.code == 0 && r.out == expected("dat/test_input_1_b.X.expected"),
            "-o index"
        );
        // auto-indexing: the index written on the fly equals the one built afterwards
        let mp = slash(&test_dir().join("dat/mpileup.1.sam"));
        for (out, extra) in [
            ("auto.tmp.bam", vec![]),
            ("auto.tmp.sam", vec!["-h", "-O", "sam,level=5"]),
        ] {
            let o = slash(&t.join(out));
            let mut a = extra.clone();
            a.extend(["--write-index", "-o", &o, &mp]);
            let r = with("view", &a);
            assert_eq!(r.code, 0, "{}", show(&r.err));
            let built = slash(&t.join("built.csi"));
            assert_eq!(with("index", &["-c", &o, &built]).code, 0);
            let a = std::fs::read(format!("{o}.csi")).expect("auto csi");
            let b = std::fs::read(&built).expect("built csi");
            assert!(
                a == b,
                "{out}: the on-the-fly index differs from the built one"
            );
        }
    }
}

/// The `view` checks of test.pl `test_large_positions` (round trip, CSI region query, BED).
#[test]
fn test_large_positions_view() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let src = expected("large_pos/longref.sam");
    let z = t.join("longref.sam.gz");
    let mut buf = Vec::new();
    {
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut buf), -1);
        w.write(&src).expect("bgzf");
        w.close().expect("close");
    }
    std::fs::write(&z, buf).expect("write");
    let zs = slash(&z);
    let r = run(&["view", "-h", "--no-PG", &zs], b"", false);
    assert!(r.code == 0 && r.out == src, "round trip: {}", show(&r.err));
    assert_eq!(run(&["index", "-c", &zs], b"", false).code, 0);
    let want = expected("large_pos/longref_idx.expected.sam");
    let r = run(
        &[
            "view",
            "-h",
            "--no-PG",
            &zs,
            "CHROMOSOME_I:10000000114-10000000168",
        ],
        b"",
        false,
    );
    assert!(
        r.code == 0 && r.out == want,
        "region: {}\n{}",
        show(&r.err),
        show(&r.out)
    );
    let bed = slash(&test_dir().join("large_pos/test.bed"));
    let r = run(&["view", "-h", "--no-PG", "-L", &bed, &zs], b"", false);
    assert!(
        r.code == 0 && r.out == want,
        "bed: {}\n{}",
        show(&r.err),
        show(&r.out)
    );
}

/// Not from test.pl: a region is half-open on the read's end (`bam_endpos` > beg), so a
/// read ending just before the region and one starting at its end are left out.
#[test]
fn view_region_edges_are_half_open() {
    use std::fmt::Write as _;
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100\n");
    for (q, pos) in [("left", 1), ("in", 11), ("right", 21)] {
        let _ = writeln!(sam, "{q}\t0\tc\t{pos}\t60\t10M\t*\t0\t0\tACGTACGTAC\t*");
    }
    let s = t.join("e.sam");
    std::fs::write(&s, sam).expect("write");
    let b = slash(&t.join("e.bam"));
    assert_eq!(
        run(&["view", "-b", "-o", &b, &slash(&s)], b"", false).code,
        0
    );
    assert_eq!(run(&["index", &b], b"", false).code, 0);
    let r = run(&["view", &b, "c:11-20"], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let names: Vec<&[u8]> = r
        .out
        .split(|&c| c == b'\n')
        .filter(|l| !l.is_empty())
        .map(|l| l.split(|&c| c == b'\t').next().unwrap_or_default())
        .collect();
    assert_eq!(names, vec![&b"in"[..]]);
}

/// Not from test.pl: `-F` drops a read with ANY of its bits, `-f` keeps one with ALL.
#[test]
fn view_flag_masks_any_and_all() {
    use std::fmt::Write as _;
    let mut sam = String::from("@SQ\tSN:c\tLN:100\n");
    for (q, flag) in [("f0", 0), ("f4", 4), ("f16", 16), ("f20", 20)] {
        let _ = writeln!(sam, "{q}\t{flag}\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*");
    }
    let names = |args: &[&str]| -> Vec<String> {
        let mut a = vec!["view"];
        a.extend_from_slice(args);
        a.push("-");
        let r = run(&a, sam.as_bytes(), false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        String::from_utf8_lossy(&r.out)
            .lines()
            .map(|l| l.split('\t').next().unwrap_or_default().to_string())
            .collect()
    };
    assert_eq!(names(&["-F", "20"]), vec!["f0"]);
    assert_eq!(names(&["-f", "20"]), vec!["f20"]);
}

/// Not from test.pl: `-d TAG:VALUE` reads a one-byte signed integer (`c`) as signed.
#[test]
fn view_tag_value_of_a_negative_small_integer() {
    let sam = "@SQ\tSN:c\tLN:100\nneg\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\tXX:i:-5\n\
               pos\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\tXX:i:251\n";
    let r = run(&["view", "-d", "XX:-5", "-"], sam.as_bytes(), false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert!(r.out.starts_with(b"neg\t") && r.out.split(|&c| c == b'\n').count() == 2);
}

/// Not from test.pl: the index search's failed `stat()` of `in.bam.csi` leaves ENOENT,
/// which a later write failure that sets no errno of its own prints; `-X` searches nothing.
#[test]
fn view_write_failure_prints_the_errno_left_by_the_index_search() {
    use std::fmt::Write as _;
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let mut sam = String::from("@SQ\tSN:c0\tLN:1000\n@SQ\tSN:c1\tLN:1000\n");
    for (i, c) in ["c0", "c0", "c1", "c1"].iter().enumerate() {
        let _ = writeln!(sam, "r{i}\t0\t{c}\t{}\t60\t4M\t*\t0\t0\tACGT\t*", 10 + i);
    }
    std::fs::write(t.join("in.sam"), sam).expect("write");
    let b = slash(&t.join("in.bam"));
    assert_eq!(
        run(
            &["view", "-b", "-o", &b, &slash(&t.join("in.sam"))],
            b"",
            false
        )
        .code,
        0
    );
    assert_eq!(run(&["index", &b], b"", false).code, 0);
    let out = slash(&t.join("out.sam.gz"));
    let bai = format!("{b}.bai");
    for (x, tail) in [(false, ": No such file or directory"), (true, "")] {
        let mut a = vec!["view", "--no-PG", "-o", &out, "--write-index"];
        if x {
            a.extend(["-X", &b, &bai]);
        } else {
            a.push(&b);
        }
        // the same region twice: unsorted positions, the index push fails
        a.extend(["c1", "c1"]);
        let r = run(&a, b"", false);
        assert_eq!(r.code, 1);
        let want = format!("samtools view: writing to \"{out}\" failed{tail}\n");
        assert!(
            String::from_utf8_lossy(&r.err).ends_with(&want),
            "{}",
            show(&r.err)
        );
    }
}

/// B5 (not from test.pl): `-c -o FILE` with `--save-counts` on the same file. In C the count
/// reaches the file at `fclose`, after the JSON was written and closed (sam_view.c:1594-1611),
/// and overwrites its first bytes: neither a count nor JSON, exit status 0. Refused (ledger D17).
#[test]
fn view_refuses_the_count_and_the_counts_in_one_file() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let sam = "@SQ\tSN:c\tLN:100\nr1\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\t*\n\
               r2\t0\tc\t2\t60\t4M\t*\t0\t0\tACGT\t*\n";
    let x = slash(&t.join("x.txt"));
    let y = slash(&t.join("y.txt"));
    let r = run(
        &["view", "-c", "--save-counts", &x, "-o", &x, "-"],
        sam.as_bytes(),
        false,
    );
    assert_eq!(r.code, 1);
    assert!(
        show(&r.err).contains("are the same file"),
        "{}",
        show(&r.err)
    );
    let r = run(
        &["view", "-c", "--save-counts", &y, "-o", &x, "-"],
        sam.as_bytes(),
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert_eq!(r.out, b"");
    let json = "{\n    \"records_processed\" : 2,\n    \"records_filter_accepted\" : 2,\n    \"records_filter_rejected\" : 0\n}\n";
    let read = |f: &str| show(&std::fs::read(t.join(f)).expect("read"));
    assert_eq!(
        (read("x.txt"), read("y.txt")),
        ("2\n".to_string(), json.to_string())
    );
}

/// A1 (not from test.pl): `faidx` / `fqidx` `-o -` write to standard output, as
/// `bgzf_open("-")` = `hopen("-")` does (hfile.c:1338); with no region the `.fai` named
/// "-" goes there too.
#[test]
fn faidx_output_dash_is_standard_output() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let fa = t.join("g.fa");
    std::fs::write(&fa, b">chr1\nACGTACGTAC\n>chr2\nTTTTGGGGCC\n").expect("write");
    let fa = slash(&fa);
    let r = run(&["faidx", &fa, "chr1:1-3", "-o", "-"], b"", false);
    assert_eq!(
        (r.code, show(&r.out)),
        (0, ">chr1:1-3\nACG\n".to_string()),
        "{}",
        show(&r.err)
    );
    let fq = t.join("r.fq");
    std::fs::write(&fq, b"@q1\nACGT\n+\nFFFF\n").expect("write");
    let fq = slash(&fq);
    let r = run(&["fqidx", &fq, "q1", "-o", "-"], b"", false);
    assert_eq!(
        (r.code, show(&r.out)),
        (0, "@q1\nACGT\n+\nFFFF\n".to_string()),
        "{}",
        show(&r.err)
    );
    let r = run(&["faidx", &fa, "-o", "-"], b"", false);
    assert_eq!(
        (r.code, show(&r.out)),
        (0, "chr1\t10\t6\t10\t11\nchr2\t10\t23\t10\t11\n".to_string()),
        "{}",
        show(&r.err)
    );
}

/// B4 (not from test.pl): `-L -` reads the BED through `gzdopen(fileno(stdin))`, whose
/// `gzclose` closes fd 0; the input "-" then opens (Linux `hdopen` does not check the fd)
/// and its first read fails with EBADF in format detection.
#[test]
fn view_bed_from_stdin_closes_it_for_the_input() {
    let r = run(&["view", "-c", "-L", "-", "-"], b"chr1\t0\t10\n", false);
    assert_eq!(r.code, 1);
    assert_eq!(r.out, b"");
    assert_eq!(
        show(&r.err),
        "[E::hts_hopen] Failed to open file -\n\
         [E::hts_open_format] Failed to open file \"-\" : Bad file descriptor\n\
         samtools view: failed to open \"-\" for reading: Bad file descriptor\n"
    );
    // a second "-" list: gzdopen of the closed fd reads nothing, gzclose fails EBADF
    let r = run(
        &["view", "-c", "-L", "-", "-L", "-", "x.sam"],
        b"chr1\t0\t10\n",
        false,
    );
    assert_eq!(r.code, 1);
    assert_eq!(
        show(&r.err),
        "samtools view: Could not read file \"-\": Bad file descriptor\n"
    );
}

/// B7 (not from test.pl): `-B` on a record whose CIGAR consumes more query than SEQ holds
/// (SEQ `*`, no aux): C reads and writes past the record's data. Refused, ledger D4.
#[test]
fn view_remove_b_past_the_record_is_refused_d4() {
    let sam = "@SQ\tSN:c\tLN:100\nshort\t0\tc\t1\t60\t3M1B2M\t*\t0\t0\t*\t*\n";
    let r = run(&["view", "-B", "--no-PG", "-"], sam.as_bytes(), false);
    assert_eq!(r.code, 1);
    assert!(
        show(&r.err).contains("-B: removing the 'B' of \"short\" would read outside the record"),
        "{}",
        show(&r.err)
    );
    // a consistent record is still worked as before
    let ok = "@SQ\tSN:c\tLN:100\nfine\t0\tc\t1\t60\t3M1B2M\t*\t0\t0\tACGTA\tIIIII\n";
    let r = run(&["view", "-B", "--no-PG", "-"], ok.as_bytes(), false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert!(show(&r.out).contains("\t4M\t"), "{}", show(&r.out));
}

// ---------------------------------------------------------------- test_sort, test_merge

/// test.pl `ignore_pg_header`: `s/(^|\n)(?:\@PG\t[^\n]*\n)+/$1/sg`.
fn strip_pg(v: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len());
    let mut i = 0;
    let mut line_start = true;
    while i < v.len() {
        if line_start && v[i..].starts_with(b"@PG\t") {
            // a run of whole @PG lines (each must end with '\n' to be removed)
            let mut j = i;
            let mut removed = false;
            while v[j..].starts_with(b"@PG\t") {
                match v[j..].iter().position(|&c| c == b'\n') {
                    Some(p) => {
                        j += p + 1;
                        removed = true;
                    }
                    None => break,
                }
            }
            if removed {
                i = j;
                continue;
            }
        }
        line_start = v[i] == b'\n';
        out.push(v[i]);
        i += 1;
    }
    out
}

/// `test_cmd(out => EXP, ignore_pg_header => 1, cmd => ...)`, the command run with and
/// without `-@ 2` (test.pl's `threads => 2` pass) right after the sub-command.
fn sort_merge_cmd(exp: &str, err: Option<&str>, args: &[&str], want_fail: bool, ignore_pg: bool) {
    for threads in [false, true] {
        let mut a: Vec<&str> = vec![args[0]];
        if threads {
            a.extend(["-@", "2"]);
        }
        a.extend_from_slice(&args[1..]);
        let r = run(&a, b"", false);
        assert_eq!(
            r.code != 0,
            want_fail,
            "{a:?}: exit {}\n{}",
            r.code,
            show(&r.err)
        );
        let (got, want) = if ignore_pg {
            (strip_pg(&r.out), strip_pg(&expected(exp)))
        } else {
            (r.out.clone(), expected(exp))
        };
        assert!(
            got == want,
            "{a:?}: stdout\n--- ours\n{}\n--- expected\n{}",
            show(&got),
            show(&want)
        );
        if let Some(e) = err {
            assert!(r.err == expected(e), "{a:?}: stderr\n{}", show(&r.err));
        }
    }
}

/// test.pl `test_sort` (the cases whose input comes from `fixmate` or `reset` are listed
/// in `test_sort_cases_needing_fixmate_or_reset`).
#[test]
fn test_sort() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let dat = |f: &str| slash(&test_dir().join("dat").join(f));
    let a_bam = dat("test_input_1_a.bam");
    // obsolete invocations are detected
    let sortout = slash(&t.join("sortout"));
    sort_merge_cmd(
        "dat/empty.expected",
        None,
        &["sort", &a_bam, &sortout],
        true,
        true,
    );
    let sortout_bam = slash(&t.join("sortout.bam"));
    sort_merge_cmd(
        "dat/empty.expected",
        None,
        &["sort", "-f", &a_bam, &sortout_bam],
        true,
        true,
    );
    // `-o <the input> <prefix>`: test.pl names the fixture itself; a copy keeps the tree intact
    let a_copy = fixture_copy("dat/test_input_1_a.bam", t);
    let sorttmp = slash(&t.join("sorttmp"));
    sort_merge_cmd(
        "dat/empty.expected",
        None,
        &["sort", "-o", &a_copy, &sorttmp],
        true,
        true,
    );
    assert_eq!(
        std::fs::read(&a_copy).expect("copy"),
        expected("dat/test_input_1_a.bam")
    );
    let cases: [(&str, &[&str], String); 11] = [
        ("sort/pos.sort.expected.sam", &[], a_bam.clone()),
        ("sort/name.sort.expected.sam", &["-n"], a_bam.clone()),
        (
            "sort/name2.sort.expected.sam",
            &["-N"],
            dat("test_input_1_b.bam"),
        ),
        (
            "sort/name3.sort.expected.sam",
            &["-n"],
            dat("sort_name_input_1.sam"),
        ),
        (
            "sort/tag.rg.sort.expected.sam",
            &["-t", "RG"],
            a_bam.clone(),
        ),
        (
            "sort/tag.rg.n.sort.expected.sam",
            &["-n", "-t", "RG"],
            a_bam.clone(),
        ),
        (
            "sort/tag.as.sort.expected.sam",
            &["-t", "AS"],
            dat("test_input_1_d.sam"),
        ),
        (
            "sort/tag.fi.sort.expected.sam",
            &["-t", "FI"],
            dat("test_input_1_d.sam"),
        ),
        (
            "sort/template-coordinate.sort.expected.sam",
            &["--template-coordinate"],
            slash(&test_dir().join("sort/template-coordinate.sort.sam")),
        ),
        (
            "sort/template-coordinate.cell-barcode.sort.expected.sam",
            &["--template-coordinate"],
            slash(&test_dir().join("sort/template-coordinate.cell-barcode.sort.sam")),
        ),
        (
            "sort/template-coordinate-hardclip.sort.expected.sam",
            &["--template-coordinate"],
            slash(&test_dir().join("sort/template-coordinate-hardclip.sort.sam")),
        ),
    ];
    for (exp, opts, input) in &cases {
        let mut a: Vec<&str> = vec!["sort"];
        a.extend_from_slice(opts);
        a.extend(["-m", "10M", input.as_str(), "-O", "SAM", "-o", "-"]);
        sort_merge_cmd(exp, None, &a, false, true);
    }
}

/// test.pl `test_sort`, "Minimiser sort, indexed reference" and "... plus homopolymer
/// squash": `reset --dupflag dat/auto_indexed.tmp.bam | sort${threads} -m 10M -M[H] -K10 -I
/// dat/mpileup.ref.fa -O SAM -o -` (the FASTA is read as records), with and
/// without `-@ 2`.
#[test]
fn test_sort_minimiser_indexed_reference() {
    let tmp = tempfile::tempdir().expect("tmp");
    let bam = slash(&tmp.path().join("auto_indexed.tmp.bam"));
    let sam = slash(&test_dir().join("dat/mpileup.1.sam"));
    let fa = slash(&test_dir().join("dat/mpileup.ref.fa"));
    let r = run(&["view", "--write-index", "-o", &bam, &sam], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let r = run(&["reset", "--dupflag", &bam], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let reset_out = r.out;
    for (m, exp) in [
        ("-M", "sort/minimiser-indexed.sam"),
        ("-MH", "sort/minimiser-indexed-poly.sam"),
    ] {
        for threads in [false, true] {
            let mut a = vec!["sort"];
            if threads {
                a.extend(["-@", "2"]);
            }
            a.extend(["-m", "10M", m, "-K10", "-I", &fa, "-O", "SAM", "-o", "-"]);
            let r = run(&a, &reset_out, false);
            assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
            let want = strip_pg(&expected(exp));
            assert!(
                strip_pg(&r.out) == want,
                "{a:?}\n--- ours\n{}\n--- expected\n{}",
                show(&strip_pg(&r.out)),
                show(&want)
            );
        }
    }
}

/// test.pl `test_sort`, template-coordinate with a supplementary read: `fixmate -O bam
/// sort/template-coordinate-supplementary.sam - | sort${threads} --template-coordinate -m
/// 10M -O SAM -o -` (fixmate must give the supplementary its mate's `MC`, or the sort
/// aborts), with and without `-@ 2` on the sort.
#[test]
fn test_sort_template_coordinate_supplementary_through_fixmate() {
    let input = slash(&test_dir().join("sort/template-coordinate-supplementary.sam"));
    let f = run(&["fixmate", "-O", "bam", &input, "-"], b"", false);
    assert_eq!(f.code, 0, "{}", show(&f.err));
    for threads in [false, true] {
        let mut a = vec!["sort"];
        if threads {
            a.extend(["-@", "2"]);
        }
        a.extend(["--template-coordinate", "-m", "10M", "-O", "SAM", "-o", "-"]);
        let r = run(&a, &f.out, false);
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        let want = strip_pg(&expected(
            "sort/template-coordinate-supplementary.expected.sam",
        ));
        assert!(
            strip_pg(&r.out) == want,
            "{a:?}\n--- ours\n{}\n--- expected\n{}",
            show(&strip_pg(&r.out)),
            show(&want)
        );
    }
}

/// test.pl `test_sort`, "Minimiser sort, basic": `reset --dupflag dat/auto_indexed.tmp.bam |
/// sort -m 10M -M -K10 -O SAM -o -` (the BAM is the one `test_index` makes with `view
/// --write-index`), with and without `-@ 2`.
#[test]
fn test_sort_minimiser_basic() {
    let tmp = tempfile::tempdir().expect("tmp");
    let bam = slash(&tmp.path().join("auto_indexed.tmp.bam"));
    let sam = slash(&test_dir().join("dat/mpileup.1.sam"));
    let r = run(&["view", "--write-index", "-o", &bam, &sam], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let r = run(&["reset", "--dupflag", &bam], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let reset_out = r.out;
    for threads in [false, true] {
        let mut a = vec!["sort"];
        if threads {
            a.extend(["-@", "2"]);
        }
        a.extend(["-m", "10M", "-M", "-K10", "-O", "SAM", "-o", "-"]);
        let r = run(&a, &reset_out, false);
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        let want = strip_pg(&expected("sort/minimiser-basic.sam"));
        assert!(
            strip_pg(&r.out) == want,
            "{a:?}\n--- ours\n{}\n--- expected\n{}",
            show(&strip_pg(&r.out)),
            show(&want)
        );
    }
}

/// test.pl `test_merge`.
#[test]
fn test_merge() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let dat = |f: &str| slash(&test_dir().join("dat").join(f));
    let m = |f: &str| slash(&test_dir().join("merge").join(f));
    let (a_sam, b_sam, c_sam) = (
        dat("test_input_1_a.sam"),
        dat("test_input_1_b.sam"),
        dat("test_input_1_c.sam"),
    );
    let (a_bam, b_bam, c_bam) = (
        dat("test_input_1_a.bam"),
        dat("test_input_1_b.bam"),
        dat("test_input_1_c.bam"),
    );
    let e2 = "merge/2.merge.expected.sam";
    sort_merge_cmd(
        e2,
        None,
        &["merge", "-s", "1", "-O", "sam", "-", &a_sam, &b_sam, &c_sam],
        false,
        true,
    );
    sort_merge_cmd(
        e2,
        None,
        &["merge", "-s", "1", "-O", "sam", "-", &a_bam, &b_bam, &c_bam],
        false,
        true,
    );
    // a file of file names, each line prefixed with the test folder
    let fofn = std::fs::read_to_string(test_dir().join("merge/test_3.fofn")).expect("fofn");
    let list: String = fofn
        .lines()
        .map(|l| format!("{}/{l}\n", slash(&test_dir())))
        .collect();
    let lf = t.join("fofn.txt");
    std::fs::write(&lf, list).expect("fofn");
    let lfs = slash(&lf);
    sort_merge_cmd(
        "merge/3.merge.expected.sam",
        Some("merge/3.merge.expected.err"),
        &["merge", "-s", "1", "-O", "sam", "-b", &lfs, "-", &a_bam],
        false,
        true,
    );
    sort_merge_cmd(
        "merge/4.merge.expected.sam",
        None,
        &["merge", "-s", "1", "-O", "sam", "-", &b_bam],
        false,
        true,
    );
    sort_merge_cmd(
        "merge/5.merge.expected.sam",
        None,
        &[
            "merge", "-r", "-s", "1", "-O", "sam", "-", &a_sam, &b_sam, &c_sam,
        ],
        false,
        true,
    );
    sort_merge_cmd(
        "merge/6.merge.expected.sam",
        None,
        &["merge", "-cp", "-s", "1", "-O", "sam", "-", &a_sam, &b_sam],
        false,
        true,
    );
    sort_merge_cmd(
        "merge/7.merge.expected.sam",
        None,
        &[
            "merge",
            "-s",
            "1",
            "-O",
            "sam",
            "-",
            &dat("test_input_1_a_regex.sam"),
            &dat("test_input_1_b_regex.sam"),
        ],
        false,
        true,
    );
    sort_merge_cmd(
        e2,
        None,
        &[
            "merge", "-o", "-", "-s", "1", "-O", "sam", &a_sam, &b_sam, &c_sam,
        ],
        false,
        true,
    );
    // sort the inputs by PG, then merge (coordinate, then name as the second key)
    let sorted = |name: &str, extra: &[&str], input: &str| -> String {
        let o = slash(&t.join(name));
        let mut a = vec!["sort", "-o", o.as_str()];
        a.extend_from_slice(extra);
        a.extend(["-t", "PG", "-m", "10M", input]);
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        o
    };
    let d_sam = dat("test_input_1_d.sam");
    let t1 = sorted("merge.tag.1.bam", &[], &b_sam);
    let t2 = sorted("merge.tag.2.bam", &[], &d_sam);
    sort_merge_cmd(
        "merge/tag.pg.merge.expected.sam",
        None,
        &[
            "merge", "-s", "1", "-p", "-c", "-t", "PG", "-O", "SAM", "-", &t1, &t2,
        ],
        false,
        true,
    );
    let t3 = sorted("merge.tag.3.bam", &["-n"], &c_sam);
    let t4 = sorted("merge.tag.4.bam", &["-n"], &d_sam);
    sort_merge_cmd(
        "merge/tag.pg.n.merge.expected.sam",
        None,
        &[
            "merge", "-s", "1", "-p", "-c", "-n", "-t", "PG", "-O", "SAM", "-", &t3, &t4,
        ],
        false,
        true,
    );
    // no PG, RG or CO lines (PR #1095): the one input comes out as it is
    let nopg = m("test_no_pg_rg_co.sam");
    sort_merge_cmd(
        "merge/test_no_pg_rg_co.sam",
        None,
        &["merge", "--no-PG", "-O", "SAM", "-", &nopg],
        false,
        false,
    );
    // -L through the indexes of two BAM files
    let mut bams = Vec::new();
    for k in ["1", "2"] {
        let o = slash(&t.join(format!("merge.bed.{k}.bam")));
        let r = run(
            &[
                "view",
                "-ho",
                &o,
                "--no-PG",
                &m(&format!("merge.bed.{k}.sam")),
            ],
            b"",
            false,
        );
        assert_eq!(r.code, 0, "{}", show(&r.err));
        assert_eq!(run(&["index", &o], b"", false).code, 0);
        bams.push(o);
    }
    sort_merge_cmd(
        "merge/merge.bed.expected.sam",
        None,
        &[
            "merge",
            "--no-PG",
            "-O",
            "SAM",
            "-L",
            &m("merge.bed"),
            "-",
            &bams[0],
            &bams[1],
        ],
        false,
        false,
    );
    // -r with no @RG line in the input
    sort_merge_cmd(
        "merge/rg_from_r_mode.expected.sam",
        None,
        &["merge", "--no-PG", "-r", "-O", "SAM", "-", &nopg],
        false,
        false,
    );
    // template-coordinate
    sort_merge_cmd(
        "merge/test_template_coordinate.expected.sam",
        None,
        &[
            "merge",
            "--no-PG",
            "-O",
            "SAM",
            "--template-coordinate",
            "-",
            &m("test_template_coordinate.1.sam"),
            &m("test_template_coordinate.2.sam"),
        ],
        false,
        false,
    );
}

/// The `sort` and `merge` cases of test.pl `test_large_positions` (the last case pipes
/// through `fixmate`: `test_large_positions_sort_fixmate`).
#[test]
fn test_large_positions_sort_merge() {
    let lp = |f: &str| slash(&test_dir().join("large_pos").join(f));
    let r = run(
        &[
            "sort",
            "-O",
            "sam",
            "--no-PG",
            "-m",
            "10M",
            &lp("longref_name.sam"),
        ],
        b"",
        false,
    );
    assert!(
        r.code == 0 && r.out == expected("large_pos/longref.sam"),
        "sort: {}\n{}",
        show(&r.err),
        show(&r.out)
    );
    let r = run(
        &[
            "merge",
            "-O",
            "sam",
            "--no-PG",
            "-",
            &lp("longref.sam"),
            &lp("longref2.sam"),
        ],
        b"",
        false,
    );
    assert!(
        r.code == 0 && r.out == expected("large_pos/merge.expected.sam"),
        "merge: {}\n{}",
        show(&r.err),
        show(&r.out)
    );
}

/// test.pl `test_large_positions`, "Sort and fixmates": `sort -O sam --no-PG -n -m 10M
/// large_pos/longref3.sam | fixmate -O sam --no-PG - - | sort -O sam --no-PG -m 10M`.
#[test]
fn test_large_positions_sort_fixmate() {
    let input = slash(&test_dir().join("large_pos/longref3.sam"));
    let a = run(
        &["sort", "-O", "sam", "--no-PG", "-n", "-m", "10M", &input],
        b"",
        false,
    );
    assert_eq!(a.code, 0, "{}", show(&a.err));
    let b = run(
        &["fixmate", "-O", "sam", "--no-PG", "-", "-"],
        &a.out,
        false,
    );
    assert_eq!(b.code, 0, "{}", show(&b.err));
    let c = run(
        &["sort", "-O", "sam", "--no-PG", "-m", "10M"],
        &b.out,
        false,
    );
    assert_eq!(c.code, 0, "{}", show(&c.err));
    let want = expected("large_pos/longref3.expected.sam");
    assert!(
        c.out == want,
        "--- ours\n{}\n--- expected\n{}",
        show(&c.out),
        show(&want)
    );
}

// ------------------------------------------------- phase 5a: fixmate calmd depad

/// test.pl `test_fixmate`, run twice as test.pl runs it (plain and `threads => 2`, the `-@
/// 2` right after the sub-command): stdout with its `@PG` lines removed
/// (`ignore_pg_header`), stderr where an `.err` file is given, the exit status.
#[test]
fn test_fixmate() {
    let f = |n: &str| slash(&test_dir().join("fixmate").join(n));
    let mut cases: Vec<(String, Option<&str>, Vec<&str>, bool)> = vec![
        (
            "1_coord_sort".into(),
            Some("1_coord_sort.sam.expected.err"),
            vec![],
            true,
        ),
        ("2_isize_overflow".into(), None, vec!["-z", "off"], false),
        ("3_reverse_read_pp_lt".into(), None, vec![], false),
        ("4_reverse_read_pp_equal".into(), None, vec![], false),
        // test.pl writes "-cO sam" as one cluster
        ("5_ct".into(), None, vec!["-c"], false),
        ("6_ct_replace".into(), None, vec!["-c"], false),
        ("7_two_read_mapped".into(), None, vec!["-z", "off"], false),
        (
            "8_isize_overflow_64bit".into(),
            None,
            vec!["-z", "off"],
            false,
        ),
        ("sanitize".into(), None, vec![], false),
        ("9_supplementary_mc".into(), None, vec![], false),
    ];
    // fixmate -M base-modification tests
    for m in [
        "ok+",
        "ok-",
        "draft",
        "not_updated",
        "not_updated_noML",
        "not_updated_noMN",
        "bad_MN",
        "MN_only",
        "ML_only",
        "ML_wrong_len",
        "noseq",
        "bounds",
    ] {
        cases.push((format!("mod_{m}"), None, vec!["-M", "-z", "off"], false));
    }
    let mut n = 0;
    for threads in [false, true] {
        for (name, err, opts, want_fail) in &cases {
            let input = f(&format!("{name}.sam"));
            let mut a: Vec<&str> = vec!["fixmate"];
            if threads {
                a.extend(["-@", "2"]);
            }
            a.extend(opts.iter().copied());
            a.extend(["-O", "sam", input.as_str(), "-"]);
            let r = run(&a, b"", false);
            assert_eq!(
                r.code != 0,
                *want_fail,
                "{a:?}: exit {}\n{}",
                r.code,
                show(&r.err)
            );
            let want = strip_pg(&expected(&format!("fixmate/{name}.sam.expected")));
            assert!(
                strip_pg(&r.out) == want,
                "{a:?}: stdout\n--- ours\n{}\n--- expected\n{}",
                show(&strip_pg(&r.out)),
                show(&want)
            );
            if let Some(e) = err {
                // test.pl's case 1 is an expected failure (`expect_fail`): test_cmd stops at
                // the exit status and never reads this file, whose text ends in one more
                // newline than samtools 1.25 prints (checked on the reference binary)
                let mut want = expected(&format!("fixmate/{e}"));
                assert!(want.ends_with(
                    b"

"
                ));
                want.pop();
                assert!(
                    r.err == want,
                    "{a:?}: stderr\n--- ours\n{}\n--- expected\n{}",
                    show(&r.err),
                    show(&want)
                );
            }
            n += 1;
        }
    }
    assert_eq!(n, 44);
}

/// test.pl `test_calmd` (plain and `threads => 2`): `calmd -uAr dat/mpileup.1.sam
/// dat/mpileup.ref.fa` writes BGZF-compressed output.
#[test]
fn test_calmd() {
    let sam = slash(&test_dir().join("dat/mpileup.1.sam"));
    let fa = slash(&test_dir().join("dat/mpileup.ref.fa"));
    for threads in [false, true] {
        let mut a = vec!["calmd"];
        if threads {
            a.extend(["-@", "2"]);
        }
        a.extend(["-uAr", sam.as_str(), fa.as_str()]);
        let r = run(&a, b"", false);
        assert!(
            r.out.starts_with(b"\x1f\x8b"),
            "{a:?}: Expected BGZF-compressed output\n{}",
            show(&r.err)
        );
    }
}

/// test.pl `test_markdup` (plain and `threads => 2`): every case, `-O sam --no-PG INPUT -`
/// with the case's options, stdout compared with `markdup/NAME.expected.sam`; the first
/// four are expected failures (test.pl stops at the exit status: their `.err` files are
/// not what samtools 1.25 prints and are not read).
#[test]
fn test_markdup() {
    let f = |n: &str| slash(&test_dir().join("markdup").join(n));
    let cases: Vec<(&str, Vec<&str>, bool)> = vec![
        ("1_name_sort", vec![], true),
        ("2_bad_order", vec![], true),
        ("3_missing_mc", vec![], true),
        ("4_missing_ms", vec![], true),
        ("5_markdup", vec![], false),
        ("6_remove_dups", vec!["-r"], false),
        ("7_mark_supp_dup", vec!["-S"], false),
        (
            "8_optical_dup",
            vec!["-S", "-d", "100", "--mode", "s", "-t"],
            false,
        ),
        (
            "9_optical_dup_qcfail",
            vec!["-S", "-d", "2500", "--mode", "s", "-t", "--include-fails"],
            false,
        ),
        (
            "10_optical_chain",
            vec!["-S", "-d", "2500", "--mode", "s", "-t", "-S"],
            false,
        ),
        (
            "10_optical_chain",
            vec![
                "-S",
                "-d",
                "2500",
                "--mode",
                "s",
                "-t",
                "--read-coords",
                "([[:digit:]]+):([[:digit:]]+):([[:digit:]]+)$",
                "-S",
            ],
            false,
        ),
        (
            "11_optical_dup_regex",
            vec![
                "-S",
                "-d",
                "100",
                "--mode",
                "s",
                "-t",
                "--read-coords",
                "^([0-9]+):([0-9]+):([[:print:]]+)",
                "--coords-order",
                "xyt",
            ],
            false,
        ),
        (
            "11_optical_dup_regex",
            vec![
                "-S",
                "-d",
                "100",
                "--mode",
                "s",
                "-t",
                "--read-coords",
                "^([0-9]+):([0-9]+)",
                "--coords-order",
                "xy",
            ],
            false,
        ),
        (
            "12_optical_chain_regex",
            vec![
                "-S",
                "-d",
                "2500",
                "--mode",
                "s",
                "-t",
                "--read-coords",
                "([[:digit:]]+):([[:digit:]]+)$",
                "--coords-order",
                "xy",
            ],
            false,
        ),
        (
            "13_optical_barcode_tag",
            vec![
                "-S",
                "-d",
                "100",
                "--mode",
                "s",
                "-t",
                "--barcode-tag",
                "BX",
            ],
            false,
        ),
        (
            "14_optical_barcode_name",
            vec!["-S", "-d", "100", "--mode", "s", "-t", "--barcode-name"],
            false,
        ),
        (
            "15_optical_barcode_rgx_name",
            vec![
                "-S",
                "-d",
                "100",
                "--mode",
                "s",
                "-t",
                "--barcode-rgx",
                "^([!-9;-?A-~]+):[0-9]+:",
                "--read-coords",
                "^[!-9;-?A-~]+:([0-9]+):([0-9]+)",
                "--coords-order",
                "xy",
            ],
            false,
        ),
        (
            "16_optical_barcode_rgx_name_test_2",
            vec![
                "-S",
                "-d",
                "100",
                "--mode",
                "s",
                "-t",
                "--barcode-rgx",
                "^([!-9;-?A-~]+):[0-9]+:",
                "--read-coords",
                "^[!-9;-?A-~]+:([0-9]{4})([0-9]{4})",
                "--coords-order",
                "xy",
            ],
            false,
        ),
        (
            "17_read_group",
            vec!["-d", "100", "--mode", "s", "-t", "--use-read-groups"],
            false,
        ),
        (
            "18_primary_duplicate_count",
            vec![
                "--mode",
                "t",
                "-t",
                "--duplicate-count",
                "--barcode-tag",
                "BC",
                "-S",
            ],
            false,
        ),
        (
            "19_move_umi_to_tag",
            vec!["--barcode-name", "--move-umi-to-tag"],
            false,
        ),
        (
            "20_move_umi_in_middle",
            vec![
                "--barcode-rgx",
                ":([A-Z]{7}):",
                "--umi-separator",
                ":",
                "--move-umi-to-tag",
            ],
            false,
        ),
        (
            "21_move_umi_custom_sep",
            vec![
                "--barcode-rgx",
                "_([A-Z]{7})_",
                "--umi-separator",
                "_",
                "--move-umi-to-tag",
            ],
            false,
        ),
        ("22_optical_prefix_length", vec!["-d", "2500", "-t"], false),
    ];
    let mut n = 0;
    for threads in [false, true] {
        for (name, opts, want_fail) in &cases {
            let input = f(&format!("{name}.sam"));
            let mut a: Vec<&str> = vec!["markdup"];
            if threads {
                a.extend(["-@", "2"]);
            }
            a.extend(opts.iter().copied());
            a.extend(["-O", "sam", "--no-PG", input.as_str(), "-"]);
            let r = run(&a, b"", false);
            assert_eq!(
                r.code != 0,
                *want_fail,
                "{a:?}: exit {}\n{}",
                r.code,
                show(&r.err)
            );
            if !*want_fail {
                let want = expected(&format!("markdup/{name}.expected.sam"));
                assert!(
                    r.out == want,
                    "{a:?}: stdout\n--- ours\n{}\n--- expected\n{}",
                    show(&r.out),
                    show(&want)
                );
            }
            n += 1;
        }
    }
    assert_eq!(n, 48);
}

/// test.pl `test_ampliconclip` (plain and `threads => 2`): stdout (SAM) against
/// `ampliconclip/*.expected.sam`, and the primer counts (`--primer-counts`) against their
/// `.tsv` files.
#[test]
fn test_ampliconclip() {
    let a = |n: &str| slash(&test_dir().join("ampliconclip").join(n));
    let (bed, bed2, mbed) = (a("ac_test.bed"), a("ac_test2.bed"), a("multi_ref.bed"));
    let (d1, d2, d3, d4) = (
        a("1_test_data.sam"),
        a("2_both_test_data.sam"),
        a("3_multi_ref_data.sam"),
        a("4_total_hc_data.sam"),
    );
    let tmp = tempfile::tempdir().expect("tmp");
    let pc = slash(&tmp.path().join("primer_counts.tsv"));
    let k = |x: &str| x.to_string();
    let cases: Vec<(Vec<String>, &str, Option<&str>)> = vec![
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_soft_clipped.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--primer-counts"),
                pc.clone(),
                k("--output-fmt=sam"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_soft_clipped.expected.sam",
            Some("1_soft_clipped_primer_counts.expected.tsv"),
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--hard-clip"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_hard_clipped.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--strand"),
                k("--primer-counts"),
                pc.clone(),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_soft_clipped_strand.expected.sam",
            Some("1_soft_clipped_strand_primer_counts.expected.tsv"),
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--strand"),
                k("--filter-len"),
                k("185"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_filter.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--strand"),
                k("--fail-len"),
                k("185"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_fail.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--original"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_original_tag.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--output-fmt=sam"),
                k("-b"),
                bed.clone(),
                d1.clone(),
            ],
            "1_delete_tag.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--keep-tag"),
                k("--output-fmt=sam"),
                k("--strand"),
                k("--both-ends"),
                k("-b"),
                bed.clone(),
                d2.clone(),
            ],
            "2_both_clipped.expected.sam",
            None,
        ),
        (
            vec![
                k("--no-PG"),
                k("--output-fmt=sam"),
                k("--keep-tag"),
                k("--primer-counts"),
                pc.clone(),
                k("-b"),
                mbed.clone(),
                d3.clone(),
            ],
            "3_multi_ref_clip.expected.sam",
            Some("3_multi_ref_data_primer_counts.expected.tsv"),
        ),
        (
            vec![
                k("--no-PG"),
                k("--output-fmt=sam"),
                k("--hard-clip"),
                k("-b"),
                bed2.clone(),
                d4.clone(),
            ],
            "4_total_hc_data.expected.sam",
            None,
        ),
    ];
    let mut n = 0;
    for threads in [false, true] {
        for (opts, exp, counts) in &cases {
            let _ = std::fs::remove_file(&pc);
            let mut args: Vec<&str> = vec!["ampliconclip"];
            if threads {
                args.extend(["-@", "2"]);
            }
            args.extend(opts.iter().map(String::as_str));
            let r = run(&args, b"", false);
            assert_eq!(r.code, 0, "{args:?}: {}", show(&r.err));
            let want = expected(&format!("ampliconclip/{exp}"));
            assert!(
                r.out == want,
                "{args:?}: stdout\n--- ours\n{}\n--- expected\n{}",
                show(&r.out),
                show(&want)
            );
            if let Some(c) = counts {
                let got = std::fs::read(&pc).expect("primer counts");
                assert_eq!(
                    got,
                    expected(&format!("ampliconclip/{c}")),
                    "{args:?}: primer counts"
                );
            }
            n += 1;
        }
    }
    assert_eq!(n, 22);
}

/// test.pl `test_ampliconstats` (plain and `threads => 2`): the report without its
/// `Samtools version` and `Command line` lines (test.pl's `grep -v`).
#[test]
fn test_ampliconstats() {
    let a = |n: &str| slash(&test_dir().join("ampliconclip").join(n));
    let s = |n: &str| slash(&test_dir().join("ampliconstats").join(n));
    let ins = [
        a("1_hard_clipped.expected.sam"),
        a("1_soft_clipped.expected.sam"),
        a("1_soft_clipped_strand.expected.sam"),
        a("2_both_clipped.expected.sam"),
    ];
    let bed = a("ac_test.bed");
    let mut c1: Vec<String> = ["-S", "-t", "50", "-d", "1,20,100"]
        .map(String::from)
        .to_vec();
    c1.push(bed.clone());
    c1.extend(ins.iter().cloned());
    let cases: Vec<(Vec<String>, &str)> = vec![
        (c1, "stats.expected.txt"),
        (
            vec![
                "-c".into(),
                "0".into(),
                a("multi_ref.bed"),
                s("mixed_clipped.sam"),
            ],
            "stats_mixed.expected.txt",
        ),
        (
            vec!["-c".into(), "0".into(), bed.clone(), s("mixed_clipped.sam")],
            "stats_partial.expected.txt",
        ),
    ];
    let mut n = 0;
    for threads in [false, true] {
        for (opts, exp) in &cases {
            let mut args: Vec<&str> = vec!["ampliconstats"];
            if threads {
                args.extend(["-@", "2"]);
            }
            args.extend(opts.iter().map(String::as_str));
            let r = run(&args, b"", false);
            assert_eq!(r.code, 0, "{args:?}: {}", show(&r.err));
            let got: Vec<u8> = r
                .out
                .split_inclusive(|&c| c == b'\n')
                .filter(|l| {
                    let t = String::from_utf8_lossy(l);
                    !t.contains("Samtools version") && !t.contains("Command line")
                })
                .flatten()
                .copied()
                .collect();
            let want = expected(&format!("ampliconstats/{exp}"));
            assert!(
                got == want,
                "{args:?}\n--- ours\n{}\n--- expected\n{}",
                show(&got),
                show(&want)
            );
            n += 1;
        }
    }
    assert_eq!(n, 6);
}

/// test.pl `test_depad`: a BAM made from `dat/depad.001p.sam` (`view -b --no-PG`, compared
/// back with the SAM), then `depad -T dat/depad.001.fa [FMT] INPUT --no-PG` with standard
/// output as the file, for the SAM and the BAM input and the formats `''` (BAM), `-s`
/// (SAM, compared as it is), `-u` and `-1` (BAM, compared after `view -h --no-PG`), each
/// against `dat/depad.001u.sam` with test.pl's `sam_compare`.
#[test]
fn test_depad() {
    let dat = |f: &str| slash(&test_dir().join("dat").join(f));
    let (pad_sam, fa) = (dat("depad.001p.sam"), dat("depad.001.fa"));
    let tmp = tempfile::tempdir().expect("tmp");
    let pad_bam = slash(&tmp.path().join("depad.001p.bam"));
    let r = run(
        &["view", "-b", &pad_sam, "--no-PG", "-o", &pad_bam],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let back = run(&["view", "-h", "--no-PG", &pad_bam], b"", false);
    sam_compare(&back.out, &expected("dat/depad.001p.sam")).expect("Generate BAM file");
    let want = expected("dat/depad.001u.sam");
    let mut n = 0;
    for input in [&pad_sam, &pad_bam] {
        for (fmt, is_sam) in [("", false), ("-s", true), ("-u", false), ("-1", false)] {
            let mut a = vec!["depad", "-T", fa.as_str()];
            if !fmt.is_empty() {
                a.push(fmt);
            }
            a.extend([input.as_str(), "--no-PG"]);
            let r = run(&a, b"", false);
            assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
            let got = if is_sam {
                r.out.clone()
            } else {
                let out = slash(&tmp.path().join(format!("depad.test{n:03}.bam")));
                std::fs::write(&out, &r.out).expect("write");
                let v = run(&["view", "-h", "--no-PG", &out], b"", false);
                assert_eq!(v.code, 0, "{}", show(&v.err));
                v.out
            };
            if let Err(e) = sam_compare(&got, &want) {
                panic!("{a:?}: {e}");
            }
            n += 1;
        }
    }
    assert_eq!(n, 8);
}

/// Not from test.pl: the `@PG` line sort and merge add (ledger D2), chained to the input's.
#[test]
fn sort_and_merge_add_their_pg_line() {
    let a_bam = slash(&test_dir().join("dat/test_input_1_a.bam"));
    for cmd in [
        vec!["sort", "-O", "sam", &a_bam],
        vec!["merge", "-s", "1", "-O", "sam", "-", &a_bam],
    ] {
        let r = run(&cmd, b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let o = show(&r.out);
        let pg: Vec<&str> = o.lines().filter(|l| l.starts_with("@PG\t")).collect();
        // the input's two chains (bull->donkey, cow->moose) each get one: the second ID is .1
        let last = pg.last().expect("@PG");
        assert!(
            last.starts_with("@PG\tID:OpaqsRustySamtools.1\tPN:OpaqsRustySamtools\tPP:cow\t"),
            "{last}"
        );
        assert!(
            last.contains(&format!("\tCL:samtools {}", cmd[0])),
            "{last}"
        );
    }
}

// ------------------------------------------------- phase 3b: cat collate split reheader
// ------------------------------------------------- addreplacerg reset

/// test.pl `reorder_headers($exp, $out)`: the header lines of `exp` put into the order of
/// `out` (`@PG`/`@RG` matched by `ID`), the left-overs after them, then exp's body.
fn reorder_headers(exp: &[u8], out: &[u8]) -> Vec<u8> {
    use std::collections::BTreeMap;
    let es = show(exp);
    let os = show(out);
    // ^@(..)(.*)\n with /m: header-looking lines anywhere
    let hdr_lines = |s: &str| -> Vec<(String, String)> {
        s.split_inclusive('\n')
            .filter(|l| l.ends_with('\n') && l.starts_with('@') && l.chars().count() >= 4)
            .map(|l| {
                let l = &l[1..l.len() - 1];
                let t: String = l.chars().take(2).collect();
                let v: String = l.chars().skip(2).collect();
                (t, v)
            })
            .collect()
    };
    let id_of = |v: &str| -> String {
        v.find("\tID:")
            .map(|p| {
                let r = &v[p + 4..];
                r[..r.find('\t').unwrap_or(r.len())].to_string()
            })
            .unwrap_or_default()
    };
    let mut keyed: BTreeMap<String, BTreeMap<String, Vec<String>>> = BTreeMap::new();
    let mut plain: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (t, v) in hdr_lines(&es) {
        if t == "PG" || t == "RG" {
            keyed
                .entry(t)
                .or_default()
                .entry(id_of(&v))
                .or_default()
                .push(v);
        } else {
            plain.entry(t).or_default().push(v);
        }
    }
    // $exp =~ s/^\@...*\n//mg
    let body: String = es
        .split_inclusive('\n')
        .filter(|l| !(l.ends_with('\n') && l.starts_with('@') && l.chars().count() >= 4))
        .collect();
    let mut reorder = String::new();
    for (t, v) in hdr_lines(&os) {
        if t == "PG" || t == "RG" {
            let id = id_of(&v);
            if let Some(list) = keyed.get_mut(&t).and_then(|m| m.get_mut(&id))
                && !list.is_empty()
            {
                let x = list.remove(0);
                reorder.push_str(&format!("@{t}{x}\n"));
            }
        } else if let Some(list) = plain.get_mut(&t)
            && !list.is_empty()
        {
            let x = list.remove(0);
            reorder.push_str(&format!("@{t}{x}\n"));
        }
    }
    // left-overs, types and IDs sorted
    let mut types: Vec<String> = keyed.keys().chain(plain.keys()).cloned().collect();
    types.sort();
    types.dedup();
    for t in types {
        if let Some(m) = keyed.get(&t) {
            for list in m.values() {
                for v in list {
                    reorder.push_str(&format!("@{t}{v}\n"));
                }
            }
        } else if let Some(list) = plain.get(&t) {
            for v in list {
                reorder.push_str(&format!("@{t}{v}\n"));
            }
        }
    }
    reorder.push_str(&body);
    reorder.into_bytes()
}

/// The built EXE, for the cases whose command needs an environment variable set
/// (`TMPDIR`: in-process tests run in parallel and cannot set one).
fn exe_run(args: &[&str], tmpdir: &Path, stdin: &[u8]) -> Run {
    use std::io::Write as _;
    use std::process::{Command, Stdio};
    let mut child = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .env("TMPDIR", tmpdir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run the EXE");
    let mut w = child.stdin.take().expect("stdin");
    let data = stdin.to_vec();
    let t = std::thread::spawn(move || {
        let _ = w.write_all(&data);
    });
    let o = child.wait_with_output().expect("wait");
    let _ = t.join();
    Run {
        code: o.status.code().unwrap_or(-1),
        out: o.stdout,
        err: o.stderr,
    }
}

/// test.pl `test_cmd` with `out_map`: exit status, stdout, and each mapped output file
/// (`hskip` lines skipped, `@PG` lines removed, header reordered when asked) against its
/// expected file.
fn out_map_check(r: &Run, what: &str, map: &[(&Path, &str)], hskip: usize, reorder: bool) {
    for (actual, exp) in map {
        let got =
            std::fs::read(actual).unwrap_or_else(|e| panic!("{what}: {}: {e}", actual.display()));
        let mut got: Vec<u8> = got
            .split_inclusive(|&c| c == b'\n')
            .skip(hskip)
            .flatten()
            .copied()
            .collect();
        got = crlf_to_lf_bytes(&got);
        let mut want = strip_pg(&expected(exp));
        got = strip_pg(&got);
        if reorder {
            want = reorder_headers(&want, &got);
        }
        assert!(
            got == want,
            "{what}: {} vs {exp}\n--- ours\n{}\n--- expected\n{}\n--- stderr\n{}",
            actual.display(),
            show(&got),
            show(&want),
            show(&r.err)
        );
    }
}

/// `s/\x0d\x0a/\x0a/g` of test.pl's out_map reader.
fn crlf_to_lf_bytes(v: &[u8]) -> Vec<u8> {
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

/// test.pl `cat_sams($out, @files)`: the first file's header, a `@PG` line (here this
/// program's, ledger D2), then the records of every file.
fn cat_sams(files: &[Vec<u8>]) -> Vec<u8> {
    let mut out = Vec::new();
    for (k, f) in files.iter().enumerate() {
        let mut lines = f.split_inclusive(|&c| c == b'\n').peekable();
        if k == 0 {
            while let Some(l) = lines.peek() {
                if l.first() == Some(&b'@') {
                    out.extend_from_slice(l);
                    lines.next();
                } else {
                    break;
                }
            }
            out.extend_from_slice(b"@PG\tID:OpaqsRustySamtools\tPN:OpaqsRustySamtools\n");
        }
        for l in lines {
            if l.first() == Some(&b'@') && k != 0 {
                continue;
            }
            out.extend_from_slice(l);
        }
    }
    out
}

/// test.pl `test_cat` without the CRAM cases (`test_cat_cram_cases`).
#[test]
fn test_cat() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let mut sams = Vec::new();
    let mut bams = Vec::new();
    let mut bgbams = Vec::new();
    for i in 0..4 {
        let (sam, _) = gen_file(&t.join(format!("cat.{}", i + 1)), 10000, 15551);
        let bam = t.join(format!("cat.{}.bam", i + 1));
        let r = run(
            &[
                "view",
                "-b",
                &slash(&sam),
                "--no-PG",
                "--write-index",
                "-o",
                &slash(&bam),
            ],
            b"",
            false,
        );
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let r = run(
            &[
                "view",
                "-h",
                &slash(&bam),
                "--no-PG",
                "ref1:4240-7150",
                "-o",
                &slash(&t.join(format!("cat.{}.reg.sam", i + 1))),
            ],
            b"",
            false,
        );
        assert_eq!(r.code, 0, "{}", show(&r.err));
        // recompressed with bgzip: other BGZF block boundaries
        let raw = gunzip_bytes(&std::fs::read(&bam).expect("bam"));
        let mut z = Vec::new();
        {
            let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut z), -1);
            w.write(&raw).expect("bgzf");
            w.close().expect("close");
        }
        let bg = t.join(format!("cat.{}.bgzip.bam", i + 1));
        std::fs::write(&bg, z).expect("bgzip");
        sams.push(gunzip_bytes(&std::fs::read(&sam).expect("sam")));
        bams.push(slash(&bam));
        bgbams.push(slash(&bg));
    }
    let catsam1 = cat_sams(&sams);
    let check = |msg: &str, args: Vec<String>, redirect: bool, want: &[u8], n: usize| {
        let out = t.join(format!("cat.test{n:03}.bam"));
        let os = slash(&out);
        let mut a: Vec<&str> = vec!["cat"];
        if !redirect {
            a.extend(["-o", &os]);
        }
        a.extend(args.iter().map(String::as_str));
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{msg}: {}", show(&r.err));
        if redirect {
            std::fs::write(&out, &r.out).expect("redirect");
        }
        let r2 = run(&["view", "-h", "--no-PG", &os], b"", false);
        assert_eq!(r2.code, 0, "{msg}: reading back\n{}", show(&r2.err));
        if let Err(e) = sam_compare(&r2.out, want) {
            panic!("{msg}: {e}");
        }
    };
    let mut n = 1;
    for redirect in [false, true] {
        check("cat BAM files", bams.clone(), redirect, &catsam1, n);
        n += 1;
        check(
            "cat recompressed BAM files",
            bgbams.clone(),
            redirect,
            &catsam1,
            n,
        );
        n += 1;
        n += 2; // the two CRAM cases
    }
    n += 1; // the CRAM -p case
    // the reheader option
    let header = t.join("cat.hdr");
    add_ur_tags(
        &test_dir().join("dat/cat.hdr"),
        &header,
        &slash(&t.join("cat.1.fa")),
    );
    let mut with_hdr = vec![std::fs::read(&header).expect("hdr")];
    with_hdr.extend(sams.iter().cloned());
    let catsam2 = cat_sams(&with_hdr);
    let hs = slash(&header);
    let mut a = vec!["-h".to_string(), hs.clone()];
    a.extend(bams.iter().cloned());
    check("cat BAM files with new header", a, false, &catsam2, n);
    n += 1;
    let mut a = vec!["-h".to_string(), hs];
    a.extend(bgbams.iter().cloned());
    check(
        "cat recompressed BAM files with new header",
        a,
        false,
        &catsam2,
        n,
    );
}

/// test.pl `test_cat`, its CRAM cases: four CRAMs written by the port (`-O
/// CRAM,seqs_per_slice=100 --write-index`, read back equal to their SAM), then `cat` of
/// them to a file and to standard output, the `-r ref1:4240-7150` sub-region (equal to
/// the BAM region), `-p 1/2` and `-p 2/2` concatenated back to the whole, and `-h` with a
/// new header.
#[test]
fn test_cat_cram_cases() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_cat_cram_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    let ok = |a: &[&str]| {
        let r = run(a, b"", false);
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        r
    };
    let mut sams = Vec::new();
    let mut sams_r = Vec::new();
    let mut crams = Vec::new();
    for i in 0..4 {
        let (sam, _) = gen_file(&t.join(format!("cat.{}", i + 1)), 10000, 15551);
        let bam = slash(&t.join(format!("cat.{}.bam", i + 1)));
        ok(&[
            "view",
            "-b",
            &slash(&sam),
            "--no-PG",
            "--write-index",
            "-o",
            &bam,
        ]);
        let reg = t.join(format!("cat.{}.reg.sam", i + 1));
        ok(&[
            "view",
            "-h",
            &bam,
            "--no-PG",
            "ref1:4240-7150",
            "-o",
            &slash(&reg),
        ]);
        let cram = slash(&t.join(format!("cat.{}.cram", i + 1)));
        ok(&[
            "view",
            "-O",
            "CRAM,seqs_per_slice=100",
            &slash(&sam),
            "--no-PG",
            "--write-index",
            "-o",
            &cram,
        ]);
        assert!(
            t.join(format!("cat.{}.cram.crai", i + 1)).is_file(),
            "--write-index"
        );
        let text = gunzip_bytes(&std::fs::read(&sam).expect("sam"));
        let back = ok(&["view", "-h", "--no-PG", &cram]);
        if let Err(e) = sam_compare(&back.out, &text) {
            panic!("Generate CRAM file #{}: {e}", i + 1);
        }
        sams.push(text);
        sams_r.push(std::fs::read(&reg).expect("reg"));
        crams.push(cram);
    }
    let catsam1 = cat_sams(&sams);
    let catsam1r = cat_sams(&sams_r);
    let check = |msg: &str, args: Vec<String>, redirect: bool, want: Option<&[u8]>, out: &str| {
        let os = slash(&t.join(out));
        let mut a: Vec<&str> = vec!["cat"];
        if !redirect {
            a.extend(["-o", &os]);
        }
        a.extend(args.iter().map(String::as_str));
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{msg}: {}", show(&r.err));
        if redirect {
            std::fs::write(t.join(out), &r.out).expect("redirect");
        }
        if let Some(want) = want {
            let r2 = run(&["view", "-h", "--no-PG", &os], b"", false);
            assert_eq!(r2.code, 0, "{msg}: reading back\n{}", show(&r2.err));
            if let Err(e) = sam_compare(&r2.out, want) {
                panic!("{msg}: {e}");
            }
        }
    };
    let mut n = 1;
    for redirect in [false, true] {
        n += 2; // the two BAM cases
        check(
            "cat CRAM files",
            crams.clone(),
            redirect,
            Some(&catsam1),
            &format!("cat.test{n:03}.cram"),
        );
        n += 1;
        let mut a = vec!["-r".to_string(), "ref1:4240-7150".to_string()];
        a.extend(crams.iter().cloned());
        check(
            "cat CRAM subregion files",
            a,
            redirect,
            Some(&catsam1r),
            &format!("cat.test{n:03}.cram"),
        );
        n += 1;
    }
    for (p, out) in [("1/2", "cat.test_p1.cram"), ("2/2", "cat.test_p2.cram")] {
        let mut a = vec!["-p".to_string(), p.to_string()];
        a.extend(crams.iter().cloned());
        check(&format!("cat CRAM part {p}"), a, false, None, out);
    }
    let a = vec![
        "--no-PG".to_string(),
        slash(&t.join("cat.test_p1.cram")),
        slash(&t.join("cat.test_p2.cram")),
    ];
    check(
        "cat CRAM parts 1/2 + 2/2",
        a,
        false,
        Some(&catsam1),
        "cat.test_p12.cram",
    );
    n += 3; // the -p case, the two BAM -h cases
    let header = t.join("cat.hdr");
    add_ur_tags(
        &test_dir().join("dat/cat.hdr"),
        &header,
        &slash(&t.join("cat.1.fa")),
    );
    let mut with_hdr = vec![std::fs::read(&header).expect("hdr")];
    with_hdr.extend(sams.iter().cloned());
    let catsam2 = cat_sams(&with_hdr);
    let mut a = vec!["-h".to_string(), slash(&header)];
    a.extend(crams.iter().cloned());
    check(
        "cat CRAM files with new header",
        a,
        false,
        Some(&catsam2),
        &format!("cat.test{n:03}.cram"),
    );
}

/// test.pl `test_collate`, with and without `-@ 2`.
#[test]
fn test_collate() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let d_sam = slash(&test_dir().join("dat/test_input_1_d.sam"));
    let fast = slash(&test_dir().join("collate/fast_collate.sam"));
    for threads in [false, true] {
        let thr: Vec<&str> = if threads { vec!["-@", "2"] } else { vec![] };
        let with = |a: &[&str]| -> Vec<String> {
            let mut v = vec!["collate".to_string()];
            v.extend(thr.iter().map(|s| (*s).to_string()));
            v.extend(a.iter().map(|s| (*s).to_string()));
            v
        };
        // output to stdout: the temporary files go to $TMPDIR (the EXE, with it set)
        let a = with(&["--output-fmt=sam", "-O", &d_sam]);
        let av: Vec<&str> = a.iter().map(String::as_str).collect();
        let r = exe_run(&av, t, b"");
        assert_eq!(r.code, 0, "{av:?}: {}", show(&r.err));
        assert!(
            strip_pg(&r.out) == strip_pg(&expected("collate/collate.expected.sam")),
            "{av:?}\n{}",
            show(&r.out)
        );
        let cases: [(&str, Vec<&str>, &str); 5] = [
            (
                "collate1.tmp.sam",
                vec!["-o", "OUT", &d_sam],
                "collate/collate.expected.sam",
            ),
            (
                "collate2.tmp.sam",
                vec!["-o", "OUT", &d_sam, "PREFIX"],
                "collate/collate.expected.sam",
            ),
            (
                "collate3.tmp.sam",
                vec!["--output-fmt=sam", &d_sam, "PREFIX"],
                "collate/collate.expected.sam",
            ),
            (
                "1_fast_collate.sam",
                vec!["--output-fmt=sam", "-f", &fast, "-o", "OUT"],
                "collate/1_fast_collate.sam.expected",
            ),
            (
                "2_fast_collate_with_tmp.sam",
                vec!["--output-fmt=sam", "-f", "-r", "4", &fast, "-o", "OUT"],
                "collate/2_fast_collate_with_tmp_used.sam.expected",
            ),
        ];
        for (file, args, exp) in cases {
            let outp = t.join(file);
            let _ = std::fs::remove_file(&outp);
            let os = slash(&outp);
            let prefix = slash(&t.join(file.trim_end_matches(".sam")));
            let mapped: Vec<&str> = args
                .iter()
                .map(|a| match *a {
                    "OUT" => os.as_str(),
                    "PREFIX" => prefix.as_str(),
                    x => x,
                })
                .collect();
            let a = with(&mapped);
            let av: Vec<&str> = a.iter().map(String::as_str).collect();
            let r = run(&av, b"", false);
            assert_eq!(r.code, 0, "{av:?}: {}", show(&r.err));
            assert_eq!(r.out, expected("dat/empty.expected"), "{av:?}");
            out_map_check(&r, &format!("{av:?}"), &[(&outp, exp)], 0, false);
        }
        // nothing of the temporary files is left
        let left: Vec<String> = std::fs::read_dir(t)
            .expect("dir")
            .flatten()
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .filter(|n| n.ends_with(".bam"))
            .collect();
        assert!(left.is_empty(), "temporary files left: {left:?}");
    }
}

/// test.pl `test_reheader`, the BAM cases (`-c` through the EXE, with `TMPDIR` set; the
/// command is the upstream `sed` one where a POSIX shell runs it, and a PowerShell
/// equivalent where the command interpreter is cmd.exe).
#[test]
fn test_reheader() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let bam = t.join("view.001.tmp.bam");
    let r = run(
        &[
            "view",
            "-b",
            "--no-PG",
            "-o",
            &slash(&bam),
            &slash(&test_dir().join("dat/view.001.sam")),
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let bs = slash(&bam);
    let hdr = slash(&test_dir().join("reheader/hdr.sam"));
    // `| samtools view -h --no-PG | perl -pe 's/\tVN:.*//'`, exp_fix, reorder_header
    let view_back = |what: &str, rh: &Run, exp: &str, err: &str| {
        assert_eq!(rh.code, 0, "{what}: {}", show(&rh.err));
        assert!(rh.err == expected(err), "{what}: stderr\n{}", show(&rh.err));
        let v = run(&["view", "-h", "--no-PG", "-"], &rh.out, false);
        assert_eq!(v.code, 0, "{what}: view: {}", show(&v.err));
        let mut got = String::new();
        for l in show(&v.out).split_inclusive('\n') {
            let (body, nl) = l.strip_suffix('\n').map_or((l, ""), |b| (b, "\n"));
            let body = body.find("\tVN:").map_or(body, |p| &body[..p]);
            // ledger D2: this program's @PG line, named as samtools' in the expected file
            if body.starts_with("@PG\t") {
                got.push_str(&body.replace("OpaqsRustySamtools", "samtools"));
            } else {
                got.push_str(body);
            }
            got.push_str(nl);
        }
        let got = exp_fix_pm(&got).into_bytes();
        let want = reorder_headers(&expected(exp), &got);
        assert!(
            got == want,
            "{what}\n--- ours\n{}\n--- expected\n{}",
            show(&got),
            show(&want)
        );
    };
    let r = run(&["reheader", &hdr, &bs], b"", false);
    view_back(
        "reheader hdr.sam BAM",
        &r,
        "reheader/1_view1.sam.expected",
        "reheader/1_view1.sam.expected.err",
    );
    #[cfg(windows)]
    let cmd = "powershell -NoProfile -Command \"$input | ForEach-Object { $_ -replace '2014 Genome','2019 Genome' }\"";
    #[cfg(not(windows))]
    let cmd = "sed 's/2014 Genome/2019 Genome/g'";
    let r = exe_run(&["reheader", "-c", cmd, &bs], t, b"");
    view_back(
        "reheader -c BAM",
        &r,
        "reheader/4_view1.sam.expected",
        "reheader/1_view1.sam.expected.err",
    );
    let left: Vec<String> = std::fs::read_dir(t)
        .expect("dir")
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with("reheader"))
        .collect();
    assert!(left.is_empty(), "temporary files left: {left:?}");
}

/// `s/e([-+])0(\d\d)/e$1$2/g` (test.pl `_cmd` with `exp_fix`).
fn exp_fix_pm(s: &str) -> String {
    exp_fix(s)
}

/// The EXE with `REF_PATH` set (test.pl's `local $ENV{REF_PATH}`), `TMPDIR` as
/// [`exe_run`] sets it.
fn exe_run_refpath(args: &[&str], tmpdir: &Path, ref_path: &str, stdin: &[u8]) -> Run {
    use std::io::Write as _;
    use std::process::{Command, Stdio};
    let mut child = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .env("TMPDIR", tmpdir)
        .env("REF_PATH", ref_path)
        .env(
            "REF_CACHE",
            format!("{}/%2s/%2s/%s", slash(&tmpdir.join("refcache"))),
        )
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run the EXE");
    let mut w = child.stdin.take().expect("stdin");
    let data = stdin.to_vec();
    let t = std::thread::spawn(move || {
        let _ = w.write_all(&data);
    });
    let o = child.wait_with_output().expect("wait");
    let _ = t.join();
    Run {
        code: o.status.code().unwrap_or(-1),
        out: o.stdout,
        err: o.stderr,
    }
}

/// test.pl `test_reheader`, its CRAM cases: view.001 written by the port as CRAM 2.1 and
/// 3.0 (`REF_PATH` naming dat/cram_md5, as test.pl sets it), then `reheader hdr.sam` of
/// each to standard output, `reheader --in-place` of each, and `reheader -c` of the 3.0
/// one, each read back with `view -h --no-PG` and its `VN:` cut, as test.pl does.
#[test]
fn test_reheader_cram_cases() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_reheader_cram_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    std::fs::create_dir_all(t.join("refcache")).expect("refcache");
    let ref_path = format!("{}/%s", slash(&test_dir().join("dat/cram_md5")));
    let exe = |a: &[&str], stdin: &[u8]| exe_run_refpath(a, t, &ref_path, stdin);
    let sam = slash(&test_dir().join("dat/view.001.sam"));
    let mut crams = Vec::new();
    for v in ["2.1", "3.0"] {
        let f = slash(&t.join(format!("view.001.tmp.v{}.cram", v.replace('.', ""))));
        let o = format!("version={v}");
        let r = exe(
            &[
                "view",
                "-C",
                "--no-PG",
                "--output-fmt-option",
                &o,
                "-o",
                &f,
                &sam,
            ],
            b"",
        );
        assert_eq!(r.code, 0, "write CRAM {v}: {}", show(&r.err));
        crams.push(f);
    }
    let hdr = slash(&test_dir().join("reheader/hdr.sam"));
    // `samtools view -h --no-PG | perl -pe 's/\tVN:.*//'`, exp_fix, reorder_header
    let check = |what: &str, data: &[u8], file: Option<&str>, exp: &str| {
        let v = match file {
            Some(f) => exe(&["view", "-h", "--no-PG", f], b""),
            None => exe(&["view", "-h", "--no-PG", "-"], data),
        };
        assert_eq!(v.code, 0, "{what}: view: {}", show(&v.err));
        let mut got = String::new();
        for l in show(&v.out).split_inclusive('\n') {
            let (body, nl) = l.strip_suffix('\n').map_or((l, ""), |b| (b, "\n"));
            let body = body.find("\tVN:").map_or(body, |p| &body[..p]);
            // ledger D2: this program's @PG line, named as samtools' in the expected file
            if body.starts_with("@PG\t") {
                got.push_str(&body.replace("OpaqsRustySamtools", "samtools"));
            } else {
                got.push_str(body);
            }
            got.push_str(nl);
        }
        let got = exp_fix_pm(&got).into_bytes();
        let want = reorder_headers(&expected(exp), &got);
        assert!(
            got == want,
            "{what}\n--- ours\n{}\n--- expected\n{}",
            show(&got),
            show(&want)
        );
    };
    for (v, f) in ["2.1", "3.0"].iter().zip(&crams) {
        let r = exe(&["reheader", &hdr, f], b"");
        assert_eq!(r.code, 0, "reheader CRAM {v}: {}", show(&r.err));
        assert!(
            r.err == expected("reheader/2_view1.sam.expected.err"),
            "reheader CRAM {v}: stderr\n{}",
            show(&r.err)
        );
        check(
            &format!("reheader CRAM {v}"),
            &r.out,
            None,
            "reheader/2_view1.sam.expected",
        );
    }
    for (v, f) in ["2.1", "3.0"].iter().zip(&crams) {
        let r = exe(&["reheader", "--in-place", &hdr, f], b"");
        assert_eq!(r.code, 0, "reheader --in-place CRAM {v}: {}", show(&r.err));
        assert!(
            r.err == expected("reheader/3_view1.sam.expected.err"),
            "reheader --in-place CRAM {v}: stderr\n{}",
            show(&r.err)
        );
        check(
            &format!("reheader --in-place CRAM {v}"),
            b"",
            Some(f),
            "reheader/3_view1.sam.expected",
        );
    }
    // -c on the 3.0 CRAM, after its in-place reheader as in test.pl
    #[cfg(windows)]
    let cmd = "powershell -NoProfile -Command \"$input | ForEach-Object { $_ -replace '2014 Genome','2019 Genome' }\"";
    #[cfg(not(windows))]
    let cmd = "sed 's/2014 Genome/2019 Genome/g'";
    let r = exe(&["reheader", "-c", cmd, &crams[1]], b"");
    assert_eq!(r.code, 0, "reheader -c CRAM: {}", show(&r.err));
    check(
        "reheader -c CRAM",
        &r.out,
        None,
        "reheader/5_view1.sam.expected",
    );
}

/// test.pl `test_addrprg`, with and without `-@ 2`.
#[test]
fn test_addrprg() {
    let a = |f: &str| slash(&test_dir().join("addrprg").join(f));
    let cases: [(&str, Option<&str>, Vec<String>, bool); 7] = [
        (
            "addrprg/1_fixup.sam.expected",
            Some("addrprg/1_fixup.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-m".into(),
                "overwrite_all".into(),
                a("1_fixup.sam"),
            ],
            false,
        ),
        (
            "addrprg/2_fixup_orphan.sam.expected",
            Some("addrprg/2_fixup_orphan.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-m".into(),
                "orphan_only".into(),
                a("2_fixup_orphan.sam"),
            ],
            false,
        ),
        (
            "addrprg/3_fixup.sam.expected",
            Some("addrprg/3_fixup.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-R".into(),
                "1#9".into(),
                a("1_fixup.sam"),
            ],
            true,
        ),
        (
            "addrprg/4_fixup_norg.sam.expected",
            Some("addrprg/4_fixup_norg.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-r".into(),
                "@RG\\tID:1#8\\tCN:SC".into(),
                a("4_fixup_norg.sam"),
            ],
            false,
        ),
        (
            "addrprg/1_fixup.sam.expected",
            Some("addrprg/1_fixup.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-m".into(),
                "overwrite_all".into(),
                "-R".into(),
                "1#8".into(),
                a("1_fixup.sam"),
            ],
            false,
        ),
        (
            "addrprg/4_fixup_norg.sam.expected",
            Some("addrprg/4_fixup_norg.sam.expected.err"),
            vec![
                "-O".into(),
                "sam".into(),
                "-r".into(),
                "ID:1#8".into(),
                "-r".into(),
                "CN:SC".into(),
                a("4_fixup_norg.sam"),
            ],
            false,
        ),
        (
            "addrprg/5_editrg.sam.expected",
            None,
            vec![
                "-O".into(),
                "sam".into(),
                "-w".into(),
                "-r".into(),
                "@RG\\tID:1#8\\tCN:Sanger\\tDS:Testing the editing code.".into(),
                a("1_fixup.sam"),
            ],
            false,
        ),
    ];
    for threads in [false, true] {
        for (exp, err, args, fail) in &cases {
            let mut v: Vec<&str> = vec!["addreplacerg"];
            if threads {
                v.extend(["-@", "2"]);
            }
            v.extend(args.iter().map(String::as_str));
            let r = run(&v, b"", false);
            assert_eq!(r.code != 0, *fail, "{v:?}: {}", show(&r.err));
            assert!(
                strip_pg(&r.out) == strip_pg(&expected(exp)),
                "{v:?}\n--- ours\n{}\n--- expected\n{}",
                show(&r.out),
                show(&expected(exp))
            );
            if let Some(e) = err {
                assert!(r.err == expected(e), "{v:?}: stderr\n{}", show(&r.err));
            }
        }
    }
}

/// test.pl `test_split`, with and without `-@ 2`.
#[test]
fn test_split() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let s = |f: &str| slash(&test_dir().join("split").join(f));
    let o = |f: &str| t.join(f);
    let unk = slash(&o("split.tmp.unk.sam"));
    let f_hash = slash(&o("split.tmp.%#.%."));
    let f_bang = slash(&o("split.tmp.%!.%."));
    let f_nn = slash(&o("split.tmp.d_nn.%!.%."));
    let unk_nn = slash(&o("split.tmp.d_nn.unk.sam"));
    let unk_nn0 = slash(&o("split.tmp.d_nn.0unk.sam"));
    type Case<'a> = (Vec<&'a str>, Vec<(&'a str, &'a str)>);
    let base = s("split.sam");
    let nn = s("split_d_nn.sam");
    let cases: Vec<Case<'_>> = vec![
        (
            vec!["--output-fmt", "sam", "-u", &unk, "-f", &f_hash, &base],
            vec![
                ("split.tmp.0.sam", "split/split.expected.grp1.sam"),
                ("split.tmp.1.sam", "split/split.expected.grp2.sam"),
                ("split.tmp.unk.sam", "split/split.expected.unk.sam"),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-u",
                &unk,
                "-p",
                "5",
                "-f",
                &f_hash,
                &base,
            ],
            vec![
                ("split.tmp.00000.sam", "split/split.expected.grp1.sam"),
                ("split.tmp.00001.sam", "split/split.expected.grp2.sam"),
                ("split.tmp.unk.sam", "split/split.expected.unk.sam"),
            ],
        ),
        (
            vec!["--output-fmt", "sam", "-u", &unk, "-f", &f_bang, &base],
            vec![
                ("split.tmp.grp1.sam", "split/split.expected.grp1.sam"),
                ("split.tmp.grp2.sam", "split/split.expected.grp2.sam"),
                ("split.tmp.unk.sam", "split/split.expected.unk.sam"),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-d",
                "RG",
                "-u",
                &unk,
                "-f",
                &f_bang,
                &base,
            ],
            vec![
                ("split.tmp.grp1.sam", "split/split.expected.grp1.sam"),
                ("split.tmp.grp2.sam", "split/split.expected.grp2.sam"),
                ("split.tmp.grp3.sam", "split/split.expected_d_RG.grp3.sam"),
                ("split.tmp.unk.sam", "split/split.expected_d_RG.unk.sam"),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-d",
                "an",
                "-u",
                &unk,
                "-f",
                &f_bang,
                &base,
            ],
            vec![
                (
                    "split.tmp.aardvark.sam",
                    "split/split.expected_d_an.aardvark.sam",
                ),
                (
                    "split.tmp.badger.sam",
                    "split/split.expected_d_an.badger.sam",
                ),
                ("split.tmp.cat.sam", "split/split.expected_d_an.cat.sam"),
                ("split.tmp.dog.sam", "split/split.expected_d_an.dog.sam"),
                ("split.tmp.unk.sam", "split/split.expected_d_an.unk.sam"),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-d",
                "an",
                "-M",
                "3",
                "-u",
                &unk,
                "-f",
                &f_bang,
                &base,
            ],
            vec![
                (
                    "split.tmp.badger.sam",
                    "split/split.expected_d_an.badger.sam",
                ),
                ("split.tmp.cat.sam", "split/split.expected_d_an.cat.sam"),
                ("split.tmp.dog.sam", "split/split.expected_d_an.dog.sam"),
                ("split.tmp.unk.sam", "split/split.expected_d_an_M_3.unk.sam"),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-f",
                &f_nn,
                "-d",
                "nn",
                "-u",
                &unk_nn,
                &nn,
            ],
            vec![
                ("split.tmp.d_nn.-2.sam", "split/split.expected_d_nn.-2.sam"),
                ("split.tmp.d_nn.-1.sam", "split/split.expected_d_nn.-1.sam"),
                ("split.tmp.d_nn.1.sam", "split/split.expected_d_nn.1.sam"),
                ("split.tmp.d_nn.2.sam", "split/split.expected_d_nn.2.sam"),
                (
                    "split.tmp.d_nn.unk.sam",
                    "split/split.expected_d_nn.unk.sam",
                ),
            ],
        ),
        (
            vec![
                "--output-fmt",
                "sam",
                "-f",
                &f_nn,
                "-p",
                "4",
                "-d",
                "nn",
                "-u",
                &unk_nn0,
                &nn,
            ],
            vec![
                (
                    "split.tmp.d_nn.-0002.sam",
                    "split/split.expected_d_nn.-2.sam",
                ),
                (
                    "split.tmp.d_nn.-0001.sam",
                    "split/split.expected_d_nn.-1.sam",
                ),
                ("split.tmp.d_nn.0001.sam", "split/split.expected_d_nn.1.sam"),
                ("split.tmp.d_nn.0002.sam", "split/split.expected_d_nn.2.sam"),
                (
                    "split.tmp.d_nn.0unk.sam",
                    "split/split.expected_d_nn.unk.sam",
                ),
            ],
        ),
    ];
    for threads in [false, true] {
        for (args, map) in &cases {
            let mut v: Vec<&str> = vec!["split"];
            if threads {
                v.extend(["-@", "2"]);
            }
            v.extend(args.iter().copied());
            let r = run(&v, b"", false);
            assert_eq!(r.code, 0, "{v:?}: {}", show(&r.err));
            assert_eq!(r.out, expected("dat/empty.expected"), "{v:?}");
            let m: Vec<(PathBuf, &str)> = map.iter().map(|(a, e)| (o(a), *e)).collect();
            let mr: Vec<(&Path, &str)> = m.iter().map(|(a, e)| (a.as_path(), *e)).collect();
            out_map_check(&r, &format!("{v:?}"), &mr, 0, true);
            for (a, _) in &m {
                let _ = std::fs::remove_file(a);
            }
        }
        // sorted by the tag: `sort -m 10M -t nn | split ... -`
        let mut sv: Vec<&str> = vec!["sort"];
        if threads {
            sv.extend(["-@", "2"]);
        }
        sv.extend(["-m", "10M", "-t", "nn", &nn]);
        let sorted = run(&sv, b"", false);
        assert_eq!(sorted.code, 0, "{}", show(&sorted.err));
        let mut v: Vec<&str> = vec!["split"];
        if threads {
            v.extend(["-@", "2"]);
        }
        v.extend([
            "--output-fmt",
            "sam",
            "-f",
            &f_nn,
            "-p",
            "4",
            "-d",
            "nn",
            "-u",
            &unk_nn0,
            "-",
        ]);
        let r = run(&v, &sorted.out, false);
        assert_eq!(r.code, 0, "{v:?}: {}", show(&r.err));
        let map = [
            (
                "split.tmp.d_nn.-0002.sam",
                "split/split.expected_d_nn_sorted.-2.sam",
            ),
            (
                "split.tmp.d_nn.-0001.sam",
                "split/split.expected_d_nn_sorted.-1.sam",
            ),
            (
                "split.tmp.d_nn.0001.sam",
                "split/split.expected_d_nn_sorted.1.sam",
            ),
            (
                "split.tmp.d_nn.0002.sam",
                "split/split.expected_d_nn_sorted.2.sam",
            ),
            (
                "split.tmp.d_nn.0unk.sam",
                "split/split.expected_d_nn_sorted.unk.sam",
            ),
        ];
        let m: Vec<(PathBuf, &str)> = map.iter().map(|(a, e)| (o(a), *e)).collect();
        let mr: Vec<(&Path, &str)> = m.iter().map(|(a, e)| (a.as_path(), *e)).collect();
        out_map_check(&r, &format!("{v:?}"), &mr, 0, true);
        for (a, _) in &m {
            let _ = std::fs::remove_file(a);
        }
    }
}

/// test.pl `test_reset` without the CRAM cases (`test_reset_cram_cases`). The `@PG` line
/// counted in "reject-PG 1" is this program's (ledger D2).
#[test]
fn test_reset() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let mp = test_dir().join("dat/mpileup.1.sam");
    let mps = slash(&mp);
    let mp_data = std::fs::read(&mp).expect("mpileup.1.sam");
    let view_body = |r: &Run, what: &str| -> Vec<u8> {
        assert_eq!(r.code, 0, "{what}: {}", show(&r.err));
        assert!(r.err.is_empty(), "{what}: stderr {}", show(&r.err));
        let v = run(&["view", "-"], &r.out, false);
        assert_eq!(v.code, 0, "{what}: view {}", show(&v.err));
        v.out
    };
    let want = expected("reset/basic.1.mp.1.expected");
    // basic op 1, from a pipe, to stdout
    let r = run(&["reset", "--dupflag"], &mp_data, false);
    assert!(view_body(&r, "pipe") == want, "pipe");
    // basic op 2, from redirection
    let r = run_redirected(&["reset", "--dupflag"], &mp);
    assert!(view_body(&r, "redirect") == want, "redirect");
    // basic op 3, explicit input
    let r = run(&["reset", "--dupflag", &mps], b"", false);
    assert!(view_body(&r, "explicit") == want, "explicit");
    let out_tmp = t.join("output.tmp.sam");
    let ot = slash(&out_tmp);
    let output = t.join("output");
    let os = slash(&output);
    let file_case = |what: &str, args: &[&str], stdin: &[u8], out: &Path, exp: &str| {
        let mut v: Vec<&str> = vec!["reset"];
        v.extend_from_slice(args);
        let r = run(&v, stdin, false);
        assert_eq!(r.code, 0, "{what}: {}", show(&r.err));
        assert!(
            r.out.is_empty() && r.err.is_empty(),
            "{what}: {}",
            show(&r.err)
        );
        out_map_check(&r, what, &[(out, exp)], 1, false);
    };
    // basic op 4, output to a given file
    file_case(
        "op 4",
        &["--dupflag", "-o", &ot],
        &mp_data,
        &out_tmp,
        "reset/basic.output.mp.1.expected",
    );
    // basic op 5, bam input
    let a_bam = slash(&test_dir().join("dat/test_input_1_a.bam"));
    file_case(
        "op 5",
        &["--dupflag", "-o", &ot, &a_bam],
        b"",
        &out_tmp,
        "reset/basic.bam.input.expected",
    );
    // basic op 6, cram input
    let a_cram = slash(&test_dir().join("dat/test_input_1_a.cram"));
    file_case(
        "op 6",
        &["--dupflag", "-o", &ot, &a_cram],
        b"",
        &out_tmp,
        "reset/basic.cram.input.expected",
    );
    // reject-PG 1, reject all: one @PG line of this program left
    let r = run(
        &[
            "reset",
            "--dupflag",
            "--reject-PG",
            "bwa_index",
            &mps,
            "-o",
            &ot,
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let text = std::fs::read_to_string(&out_tmp).expect("out");
    let n = text
        .lines()
        .filter(|l| l.contains("@PG\tID:OpaqsRustySamtools\tPN:OpaqsRustySamtools"))
        .count();
    assert_eq!(
        format!("{n}\n").into_bytes(),
        expected("reset/reject.1.expected")
    );
    // reject-PG 2: keep bwa, remove samtools onwards
    let r = run(
        &[
            "reset",
            "--dupflag",
            "--reject-PG",
            "sam_to_fixed_bam",
            &mps,
            "-o",
            &ot,
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let text = std::fs::read_to_string(&out_tmp).expect("out");
    let n = text.lines().filter(|l| l.contains("@PG\tID:")).count();
    assert_eq!(
        format!("{n}\n").into_bytes(),
        expected("reset/reject.2.expected")
    );
    // no-PG: no @PG line at all (grep fails)
    let r = run(
        &[
            "reset",
            "--dupflag",
            "--reject-PG",
            "bwa_index",
            "--no-PG",
            &mps,
            "-o",
            &ot,
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert!(
        !std::fs::read_to_string(&out_tmp)
            .expect("out")
            .contains("@PG")
    );
    let cases: [(&[&str], &str); 7] = [
        (&["--no-RG"], "reset/output.nRG.1.expected"),
        (
            &["--no-RG", "--keep-tag", "RG"],
            "reset/output.nRG.2.expected",
        ),
        (
            &["--no-RG", "--keep-tag", "X0,MD"],
            "reset/output.keep.1.expected",
        ),
        (
            &["--no-RG", "--remove-tag", "X0,X1,MD", "--keep-tag", "X0,MD"],
            "reset/output.keep.1.expected",
        ),
        (
            &["--no-RG", "--remove-tag", "X0,X1,MD"],
            "reset/output.keep.2.expected",
        ),
        (
            &["--no-RG", "-x", "X0,X1,MD"],
            "reset/output.keep.2.expected",
        ),
        (
            &["--no-RG", "--remove-tag", "^X0,MD", "--keep-tag", "X1"],
            "reset/output.keep.3.expected",
        ),
    ];
    for (extra, exp) in cases {
        let mut a: Vec<&str> = vec!["--dupflag", "--reject-PG", "bwa_index", &mps];
        a.extend_from_slice(extra);
        a.extend(["-o", &os]);
        file_case(&format!("{a:?}"), &a, b"", &output, exp);
    }
    let seq = slash(&test_dir().join("reset/seq.sam"));
    file_case(
        "flags and reverse",
        &["--dupflag", &seq, "-o", &os],
        b"",
        &output,
        "reset/output.flg.1.expected",
    );
    file_case(
        "flags default",
        &[&seq, "-o", &os],
        b"",
        &output,
        "reset/output.flg.2.expected",
    );
}

/// test.pl `test_reset`, its two CRAM output cases: view.001 written as CRAM by the port
/// with a copy of its FASTA that is then removed, then `reset` of it with `-T` the real
/// FASTA, `filter=pos>35` and `version=3.0` / `3.1`, read back with `view -h` and compared
/// with reset/cram.expected (`@PG` lines dropped).
#[test]
fn test_reset_cram_cases() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_reset_cram_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    let fa = test_dir().join("dat/view.001.fa");
    let tmp_fa = t.join("view.tmp.fa");
    std::fs::copy(&fa, &tmp_fa).expect("fa copy");
    let cram = slash(&t.join("view.tmp.cram"));
    let sam = slash(&test_dir().join("dat/view.001.sam"));
    port_ok(&["view", &sam, "-T", &slash(&tmp_fa), "-o", &cram]);
    std::fs::remove_file(&tmp_fa).expect("rm fa");
    let _ = std::fs::remove_file(t.join("view.tmp.fa.fai"));
    let want = strip_pg(&expected("reset/cram.expected"));
    for v in ["3.0", "3.1"] {
        let out = slash(&t.join(format!("view{}.tmp.cram", v.replace('.', ""))));
        let vo = format!("--output-fmt-option=version={v}");
        let r = run(
            &[
                "reset",
                &cram,
                "-T",
                &slash(&fa),
                "--input-fmt-option=filter=pos>35",
                &vo,
                "-o",
                &out,
            ],
            b"",
            false,
        );
        assert_eq!(r.code, 0, "reset to CRAM {v}: {}", show(&r.err));
        assert!(
            r.out.is_empty() && r.err.is_empty(),
            "reset to CRAM {v}: {}",
            show(&r.err)
        );
        let back = run(&["view", "-h", &out], b"", false);
        assert_eq!(back.code, 0, "view CRAM {v}: {}", show(&back.err));
        let got = strip_pg(&back.out);
        assert!(
            got == want,
            "reset to CRAM {v}\n--- ours\n{}\n--- expected\n{}",
            show(&got),
            show(&want)
        );
    }
}

// ------------------------------------------------- phase 3b: not from test.pl

/// Ledger D17 (proposed): samtools 1.25 `split` opens an output name a second time with
/// O_TRUNC (two read groups expanding to one name, `-u` naming an output or the input, an
/// output named as the input) and loses records with exit status 0. The port refuses before
/// it opens the name: exit 1, the input untouched, no record written twice over.
#[test]
fn split_refuses_an_output_that_overwrites_another_or_the_input() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let input = t.join("in.sam");
    std::fs::copy(test_dir().join("split/split.sam"), &input).expect("copy");
    let before = std::fs::read(&input).expect("in");
    let is = slash(&input);
    let same = slash(&t.join("same.sam"));
    let unk = slash(&t.join("u.sam"));
    let base_fmt = slash(&t.join("%*.%."));
    for (what, args) in [
        (
            "two read groups, one name",
            vec!["split", "--output-fmt", "sam", "-u", &unk, "-f", &same, &is],
        ),
        (
            "-u is the input",
            vec!["split", "--output-fmt", "sam", "-u", &is, &is],
        ),
        (
            "an output is -u",
            vec!["split", "--output-fmt", "sam", "-u", &unk, "-f", &unk, &is],
        ),
        (
            "an output is the input",
            vec![
                "split",
                "--output-fmt",
                "sam",
                "-u",
                &unk,
                "-f",
                &base_fmt,
                &is,
            ],
        ),
    ] {
        let r = run(&args, b"", false);
        assert_eq!(r.code, 1, "{what}: {}", show(&r.err));
        assert!(
            show(&r.err).contains("(samtools 1.25 overwrites it and loses records); refused"),
            "{what}: {}",
            show(&r.err)
        );
        assert_eq!(
            std::fs::read(&input).expect("in"),
            before,
            "{what}: the input changed"
        );
    }
    // a header that says SS:unsorted:RG: but is not sorted: grp1 comes back after grp2,
    // and `%!` would reopen (truncate) grp1's file
    let unsorted = t.join("claim.sam");
    let text = show(&before);
    let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('@')).collect();
    let mut s = String::from("@HD\tVN:1.4\tSO:unsorted\tSS:unsorted:RG:x\n");
    for l in text
        .lines()
        .filter(|l| l.starts_with("@SQ") || l.starts_with("@RG"))
    {
        s.push_str(l);
        s.push('\n');
    }
    for l in body.iter().filter(|l| l.contains("RG:Z:grp1")).take(1) {
        s.push_str(l);
        s.push('\n');
    }
    for l in body.iter().filter(|l| l.contains("RG:Z:grp2")).take(1) {
        s.push_str(l);
        s.push('\n');
    }
    for l in body
        .iter()
        .filter(|l| l.contains("RG:Z:grp1"))
        .skip(1)
        .take(1)
    {
        s.push_str(l);
        s.push('\n');
    }
    std::fs::write(&unsorted, s).expect("claim");
    let f = slash(&t.join("o_%!.%."));
    let r = run(
        &[
            "split",
            "--output-fmt",
            "sam",
            "-d",
            "RG",
            "-f",
            &f,
            &slash(&unsorted),
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 1, "{}", show(&r.err));
    assert!(
        show(&r.err).contains("loses records); refused"),
        "{}",
        show(&r.err)
    );
    // grp1's file keeps the record written before the refusal
    let g1 = std::fs::read_to_string(t.join("o_grp1.sam")).expect("grp1");
    assert_eq!(
        g1.lines().filter(|l| !l.starts_with('@')).count(),
        1,
        "{g1}"
    );
}

/// Ledger D4 (proposed): the first input of `cat` has no byte after its header, so C checks
/// its uninitialised `ebuf` (the Windows reference warned and wrote 28 zero bytes into the
/// output). The port checks nothing there: no warning, every BGZF block of the output whole.
#[test]
fn cat_does_not_read_an_unset_end_buffer() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let a = slash(&test_dir().join("dat/test_input_1_a.bam"));
    let h = t.join("h.bam");
    let r = run(
        &["view", "-H", "-b", "--no-PG", "-o", &slash(&h), &a],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let v = std::fs::read(&h).expect("h");
    std::fs::write(&h, &v[..v.len() - 28]).expect("cut");
    let r = run(&["cat", "--no-PG", &slash(&h), &a], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    assert!(
        !show(&r.err).contains("Unexpected block structure"),
        "{}",
        show(&r.err)
    );
    // block by block: a valid BGZF stream (no 28 stray bytes after the header block)
    let o = &r.out;
    let mut i = 0;
    while i < o.len() {
        assert!(
            o.len() - i >= 28 && o[i..i + 4] == [0x1f, 0x8b, 8, 4],
            "not a block at {i}"
        );
        i += usize::from(u16::from_le_bytes([o[i + 16], o[i + 17]])) + 1;
    }
    assert_eq!(i, o.len());
    let back = run(&["view", "-c", "-"], &r.out, false);
    assert_eq!(show(&back.out).trim(), "15", "{}", show(&back.err));
}

/// Ledger D4 (proposed): an `addreplacerg -r` text that `basic_unescape` rejects makes C
/// crash (`get_rg_id(NULL)`); the port refuses with a message, exit 1, nothing written.
#[test]
fn addreplacerg_refuses_a_bad_escape_instead_of_crashing() {
    let sam = slash(&test_dir().join("addrprg/1_fixup.sam"));
    for (r_text, first) in [
        ("ID:x\\q", "[basic_unescape] Unsupported escape sequence.\n"),
        (
            "ID:x\\n",
            "[basic_unescape] \\n in escape sequence is not supported.\n",
        ),
        ("ID:x\\", "[basic_unescape] Unterminated escape sequence.\n"),
    ] {
        let r = run(&["addreplacerg", "-r", r_text, &sam], b"", false);
        assert_eq!(r.code, 1, "{r_text}");
        assert_eq!(
            show(&r.err),
            format!(
                "{first}[parse_args] the -r text could not be unescaped (samtools 1.25 crashes here); refused\n"
            ),
            "{r_text}"
        );
        assert!(r.out.is_empty(), "{r_text}");
    }
}

/// Ledger D4 (proposed): `split --write-index` on a header that says it is sorted by the tag,
/// when no record opened an output: C calls `sam_idx_save(NULL)` (a crash); the port
/// refuses with a message, exit 1.
#[test]
fn split_write_index_without_an_output_is_refused() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let s = t.join("ss.sam");
    std::fs::write(
        &s,
        "@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:RG:x\n@SQ\tSN:c\tLN:100\n@RG\tID:a\nr1\t0\tc\t1\t0\t2M\t*\t0\t0\tAC\t*\n",
    )
    .expect("w");
    let r = run(
        &[
            "split",
            "--write-index",
            "-u",
            &slash(&t.join("u.bam")),
            &slash(&s),
        ],
        b"",
        false,
    );
    assert_eq!(r.code, 1);
    assert_eq!(
        show(&r.err),
        "samtools split: --write-index: there is no output to index (samtools 1.25 crashes here); refused\n"
    );
}

/// C `collate` leaves its temporary files when it fails after making them (bamshuf.c
/// `fail:`); the port removes them on every path (proposed ledger entry).
#[test]
fn collate_removes_its_temporary_files_when_it_fails() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let a = std::fs::read(test_dir().join("dat/test_input_1_a.bam")).expect("bam");
    let cut = t.join("cut.bam");
    std::fs::write(&cut, &a[..a.len() - 40]).expect("cut");
    let pre = slash(&t.join("tp"));
    let r = run(
        &["collate", "-O", "--no-PG", "-n", "5", &slash(&cut), &pre],
        b"",
        false,
    );
    assert_eq!(r.code, 1, "{}", show(&r.err));
    assert!(
        show(&r.err).contains("Error reading input file"),
        "{}",
        show(&r.err)
    );
    let left: Vec<String> = std::fs::read_dir(t)
        .expect("dir")
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with("tp."))
        .collect();
    assert!(left.is_empty(), "left: {left:?}");
}

// ---------------------------------------------------------------- test_bam2fq

/// test.pl `sam2fq($sam_in, $fq_out, $suffixes)`: the FASTQ the first six cases expect
/// (fields split as Perl's `split(/\t/, $_)` splits a line with its newline).
fn sam2fq(sam: &Path, suffixes: bool) -> Vec<u8> {
    let text = std::fs::read(sam).expect("sam");
    let mut out = Vec::new();
    for line in text.split_inclusive(|&c| c == b'\n') {
        if line.starts_with(b"@") {
            continue;
        }
        let mut s: Vec<Vec<u8>> = line.split(|&c| c == b'\t').map(<[u8]>::to_vec).collect();
        let flag: u32 = show(&s[1]).trim().parse().expect("flag");
        if flag & (256 | 2048) != 0 {
            continue;
        }
        let dirn = ((flag & 0xc0) >> 6) as usize;
        let suff: &[u8] = if suffixes {
            [&b""[..], b"/1", b"/2", b""][dirn]
        } else {
            b""
        };
        if flag & 0x10 != 0 {
            let from = b"ACGTMRWSYKVHDBN";
            let to = b"TGCAKYWSRMBDHVN";
            let t: Vec<u8> = s[9]
                .iter()
                .map(|c| from.iter().position(|f| f == c).map_or(*c, |p| to[p]))
                .rev()
                .collect();
            s[9] = t;
            s[10].reverse();
        }
        out.push(b'@');
        out.extend_from_slice(&s[0]);
        out.extend_from_slice(suff);
        out.push(b'\n');
        out.extend_from_slice(&s[9]);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&s[10]);
        out.push(b'\n');
    }
    out
}

/// test.pl `test_bam2fq` (plain and `threads => 2`): every case. The CRAM inputs of the
/// first loop (two of its six cases) wait for phase 7; the BAM input is made by this
/// program's `view -b`, as test.pl makes it with samtools.
#[test]
fn test_bam2fq() {
    for threads in [None, Some("2")] {
        bam2fq_suite(threads);
    }
}

fn bam2fq_suite(threads: Option<&str>) {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let th: Vec<&str> = threads.map_or_else(Vec::new, |n| vec!["-@", n]);
    let dat = |n: &str| slash(&test_dir().join("dat").join(n));
    let sam = test_dir().join("dat/bam2fq.001.sam");
    let bam = t.join("bam2fq.001.bam");
    let mut a = vec!["view", "-b", "--no-PG", "-o"];
    let bams = slash(&bam);
    a.push(&bams);
    let sams = slash(&sam);
    a.push(&sams);
    a.extend(&th);
    let r = run(&a, b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let want_suff = sam2fq(&sam, true);
    let want_nosuff = sam2fq(&sam, false);
    for input in [&sams, &bams] {
        for nosuffix in [false, true] {
            let mut a = vec!["fastq"];
            if nosuffix {
                a.push("-n");
            }
            a.extend(&th);
            a.push(input);
            let r = run(&a, b"", false);
            assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
            let want = if nosuffix { &want_nosuff } else { &want_suff };
            assert!(
                &r.out == want,
                "{a:?}\n--- ours\n{}\n--- expected\n{}",
                show(&r.out),
                show(want)
            );
        }
    }
    let p = |n: &str| t.join(n);
    let ps = |n: &str| slash(&t.join(n));
    // (stdout expected, [(output, expected)], args)
    let nm_d = format!("NM:{}", slash(&test_dir().join("dat/bam2fq.NM-D")));
    let md_d = format!("MD:{}", slash(&test_dir().join("dat/bam2fq.MD-D")));
    let umi = slash(&test_dir().join("import/UMI.expected.sam"));
    let umi_ox = slash(&test_dir().join("import/UMI-OX.expected.sam"));
    let (s1, s2, ss, sb, so, si, s0, si1, si2) = (
        ps("1.fq"),
        ps("2.fq"),
        ps("s.fq"),
        ps("bc.fq"),
        ps("o.fq"),
        ps("i.fq"),
        ps("0.fq"),
        ps("i1.fq"),
        ps("i2.fq"),
    );
    let (sbs, sfa, sdis, sdi0) = (
        ps("bc_split.fq"),
        ps("o.fa"),
        ps("discard.s.fq"),
        ps("discard.0.fq"),
    );
    let d001 = dat("bam2fq.001.sam");
    let d002 = dat("bam2fq.002.sam");
    let d003 = dat("bam2fq.003.sam");
    let d004 = dat("bam2fq.004.sam");
    let d005 = dat("bam2fq.005.sam");
    let d010 = dat("bam2fq.010.sam");
    let d013 = dat("bam2fq.013.sam");
    let d014 = dat("bam2fq.014.sam");
    let d703 = dat("bam2fq.703.sam");
    let dsc = dat("bam2fq.sc.sam");
    type Case<'c> = (&'c str, Vec<(&'c str, &'c str)>, Vec<&'c str>);
    let e = "dat/empty.expected";
    let cases: Vec<Case<'_>> = vec![
        (
            e,
            vec![
                ("1.fq", "bam2fq/1.1.fq.expected"),
                ("2.fq", "bam2fq/1.2.fq.expected"),
            ],
            vec!["-1", &s1, "-2", &s2, &d001],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/2.1.fq.expected"),
                ("2.fq", "bam2fq/2.2.fq.expected"),
                ("s.fq", "bam2fq/2.s.fq.expected"),
            ],
            vec!["-s", &ss, "-1", &s1, "-2", &s2, &d001],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/3.1.fq.expected"),
                ("2.fq", "bam2fq/3.2.fq.expected"),
                ("s.fq", "bam2fq/3.s.fq.expected"),
            ],
            vec!["-s", &ss, "-1", &s1, "-2", &s2, &d002],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/4.1.fq.expected"),
                ("2.fq", "bam2fq/4.2.fq.expected"),
                ("s.fq", "bam2fq/4.s.fq.expected"),
            ],
            vec!["-s", &ss, "-1", &s1, "-2", &s2, &d003],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/4.1.fq.expected"),
                ("2.fq", "bam2fq/4.2.fq.expected"),
                ("s.fq", "bam2fq/4.s.fq.expected"),
                ("bc.fq", "bam2fq/bc.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "--index-format",
                "n2i2",
                "--i1",
                &sb,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d004,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/4.1.fq.expected"),
                ("2.fq", "bam2fq/4.2.fq.expected"),
                ("s.fq", "bam2fq/4.s.fq.expected"),
                ("bc.fq", "bam2fq/bc.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "-O",
                "--index-format",
                "n2i2",
                "--i1",
                &sb,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d004,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/10.1.fq.expected"),
                ("2.fq", "bam2fq/10.2.fq.expected"),
                ("s.fq", "bam2fq/10.s.fq.expected"),
                ("bc.fq", "bam2fq/bc10.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "-O",
                "--index-format",
                "n2i2",
                "--i1",
                &sb,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d010,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/5.1.fq.expected"),
                ("2.fq", "bam2fq/5.2.fq.expected"),
                ("s.fq", "bam2fq/5.s.fq.expected"),
                ("bc_split.fq", "bam2fq/bc_split.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "-N",
                "--index-format",
                "n*i*",
                "--i1",
                &sbs,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d005,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/6.1.fq.expected"),
                ("2.fq", "bam2fq/6.2.fq.expected"),
                ("s.fq", "bam2fq/6.s.fq.expected"),
            ],
            vec!["-N", "-t", "-s", &ss, "-1", &s1, "-2", &s2, &d005],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/7.1.fq.expected"),
                ("2.fq", "bam2fq/7.2.fq.expected"),
                ("s.fq", "bam2fq/7.s.fq.expected"),
            ],
            vec![
                "-N", "-t", "-T", "MD,ia", "-s", &ss, "-1", &s1, "-2", &s2, &d005,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/8.1.fq.expected"),
                ("2.fq", "bam2fq/8.2.fq.expected"),
                ("s.fq", "bam2fq/8.s.fq.expected"),
                ("i.fq", "bam2fq/8.i.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "-i",
                "--index-format",
                "n2i2",
                "--i1",
                &si,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d004,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/12.1.fq.expected"),
                ("2.fq", "bam2fq/12.2.fq.expected"),
                ("s.fq", "bam2fq/12.s.fq.expected"),
                ("i.fq", "bam2fq/12.i.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "BC",
                "-i",
                "--index-format",
                "i*i*",
                "--i1",
                &si,
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d005,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/12.1.fq.expected"),
                ("2.fq", "bam2fq/12.2.fq.expected"),
                ("s.fq", "bam2fq/12.s.fq.expected"),
            ],
            vec![
                "-i",
                "--index-format",
                "i*i*",
                "-s",
                &ss,
                "-1",
                &s1,
                "-2",
                &s2,
                &d005,
            ],
        ),
        (
            e,
            vec![
                ("1.fq", "bam2fq/9.1.fq.expected"),
                ("2.fq", "bam2fq/9.2.fq.expected"),
            ],
            vec!["-1", &s1, "-2", &s2, &d703],
        ),
        (
            e,
            vec![("o.fq", "bam2fq/11.fq.expected")],
            vec!["-N", "-1", &so, "-2", &so, &d001],
        ),
        (
            e,
            vec![("o.fa", "bam2fq/11.fa.expected")],
            vec!["-N", "-1", &sfa, "-2", &sfa, &d001],
        ),
        (
            e,
            vec![("o.fq", "bam2fq/11.fq.expected")],
            vec!["-N", "-o", &so, &d001],
        ),
        (
            "bam2fq/11.fq.expected",
            vec![],
            vec!["-N", "-s", &sdis, "-0", &sdi0, &d001],
        ),
        (
            "bam2fq/13.fq.expected",
            vec![],
            vec!["-T", "ba,bb,bc,bd,be,bf,bg", &d013],
        ),
        (
            e,
            vec![
                ("0.fq", "bam2fq/14.0.fq.expected"),
                ("i1.fq", "bam2fq/14.i1.fq.expected"),
                ("i2.fq", "bam2fq/14.i2.fq.expected"),
            ],
            vec![
                "--index-format",
                "i8n1i8",
                "--i1",
                &si1,
                "--i2",
                &si2,
                "-0",
                &s0,
                &d014,
            ],
        ),
        ("bam2fq/15.fq.expected", vec![], vec!["-N", "-T", "", &d001]),
        (
            "bam2fq/15.fq.expected",
            vec![],
            vec!["-N", "-t", "-T", "*", &d001],
        ),
        (
            "bam2fq/16.fq.expected",
            vec![],
            vec!["-N", "-T", "*", "-d", "MD:10", &d001],
        ),
        (
            "bam2fq/17.fq.expected",
            vec![],
            vec!["-N", "-T", "*", "-d", "NM:0", &d001],
        ),
        (
            "bam2fq/18.fq.expected",
            vec![],
            vec!["-N", "-T", "*", "-d", "ia", &d001],
        ),
        (
            "bam2fq/20.fq.expected",
            vec![],
            vec!["-d", "NM:13", "-d", "NM:14", &d001],
        ),
        ("bam2fq/20.fq.expected", vec![], vec!["-D", &nm_d, &d001]),
        ("bam2fq/19.fq.expected", vec![], vec!["-D", &md_d, &d001]),
        (
            "bam2fq/21.fq.expected",
            vec![],
            vec!["-O", "--no-sc", "--no-sc-bkp", "-T", "s0", &dsc],
        ),
        (
            "bam2fq/22.fq.expected",
            vec![],
            vec!["-O", "--no-sc", "-Ts0", &dsc],
        ),
        ("bam2fq/23.fq.expected", vec![], vec!["-O", "--no-sc", &dsc]),
        (
            "bam2fq/24.fq.expected",
            vec![],
            vec!["-O", "--no-sc", "--sc-aux", "s1", "-Ts0,s1", &dsc],
        ),
    ];
    for (k, (out, map, args)) in cases.iter().enumerate() {
        for (f, _) in map {
            let _ = std::fs::remove_file(p(f));
        }
        let cmd = if map.iter().any(|(f, _)| f.ends_with(".fa")) {
            "fasta"
        } else {
            "fastq"
        };
        let mut a = vec![cmd];
        a.extend(&th);
        a.extend(args);
        let r = run(&a, b"", false);
        let what = format!("case {k}: {a:?}");
        assert_eq!(r.code, 0, "{what}: {}", show(&r.err));
        let want = expected(out);
        assert!(
            r.out == want,
            "{what}: stdout\n--- ours\n{}\n--- expected\n{}",
            show(&r.out),
            show(&want)
        );
        let m: Vec<(PathBuf, &str)> = map.iter().map(|(f, x)| (p(f), *x)).collect();
        let m: Vec<(&Path, &str)> = m.iter().map(|(f, x)| (f.as_path(), *x)).collect();
        out_map_check(&r, &what, &m, 0, false);
    }
    // UMI tags (test.pl runs these two without threads)
    if threads.is_none() {
        for args in [
            vec!["fastq", "-U", umi.as_str()],
            vec!["fastq", "-U", "--UMI-tag", "RX,OX", umi_ox.as_str()],
        ] {
            let r = run(&args, b"", false);
            assert_eq!(r.code, 0, "{args:?}: {}", show(&r.err));
            let want = expected("bam2fq/UMI.fq.expected");
            assert!(
                r.out == want,
                "{args:?}\n--- ours\n{}\n--- expected\n{}",
                show(&r.out),
                show(&want)
            );
        }
    }
}

// ---------------------------------------------------------------- test_import

/// test.pl `test_import`: every case, the `import | fastq` pipelines run as two
/// steps (the first one's stdout is the second one's stdin), the outputs of `fastq` compared
/// with the files test.pl maps them to.
#[test]
fn test_import() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let td = |rel: &str| slash(&test_dir().join(rel));
    // (import args, fastq args with the outputs named N.fq, [(output, expected)])
    type Piped<'a> = Vec<(Vec<String>, Vec<&'a str>, Vec<(&'a str, &'a str)>)>;
    let piped: Piped<'_> = vec![
        (
            vec!["-0".into(), td("bam2fq/1.1.fq.expected")],
            vec!["-0", "0.fq"],
            vec![("0.fq", "bam2fq/1.1.fq.expected")],
        ),
        (
            vec!["-s".into(), td("bam2fq/1.1.fq.expected")],
            vec!["-0", "0.fq"],
            vec![("0.fq", "bam2fq/1.1.fq.expected")],
        ),
        (
            vec!["-s".into(), td("bam2fq/5.s.fq.expected")],
            vec!["-s", "s.fq"],
            vec![("s.fq", "bam2fq/5.s.fq.expected")],
        ),
        (
            vec![td("bam2fq/1.1.fq.expected"), td("bam2fq/1.2.fq.expected")],
            vec!["-1", "1.fq", "-2", "2.fq"],
            vec![
                ("1.fq", "bam2fq/1.1.fq.expected"),
                ("2.fq", "bam2fq/1.2.fq.expected"),
            ],
        ),
        (
            vec![td("bam2fq/5.1.fq.expected"), td("bam2fq/5.2.fq.expected")],
            vec!["-N", "-1", "1.fq", "-2", "2.fq"],
            vec![
                ("1.fq", "bam2fq/5.1.fq.expected"),
                ("2.fq", "bam2fq/5.2.fq.expected"),
            ],
        ),
        (
            vec![
                "-i".into(),
                "-1".into(),
                td("bam2fq/12.1.fq.expected"),
                "-2".into(),
                td("bam2fq/12.2.fq.expected"),
            ],
            vec!["-i", "--index-format", "i*i*", "-1", "1.fq", "-2", "2.fq"],
            vec![
                ("1.fq", "bam2fq/12.1.fq.expected"),
                ("2.fq", "bam2fq/12.2.fq.expected"),
            ],
        ),
        (
            vec![
                "--barcode-tag".into(),
                "OX".into(),
                "-i".into(),
                "-1".into(),
                td("bam2fq/12.1.fq.expected"),
                "-2".into(),
                td("bam2fq/12.2.fq.expected"),
            ],
            vec![
                "--barcode-tag",
                "OX",
                "-i",
                "--index-format",
                "i*i*",
                "-1",
                "1.fq",
                "-2",
                "2.fq",
            ],
            vec![
                ("1.fq", "bam2fq/12.1.fq.expected"),
                ("2.fq", "bam2fq/12.2.fq.expected"),
            ],
        ),
        (
            vec![
                "-T".into(),
                String::new(),
                "-1".into(),
                td("bam2fq/6.1.fq.expected"),
                "-2".into(),
                td("bam2fq/6.2.fq.expected"),
            ],
            vec!["-N", "-T", "RG,BC,QT", "-1", "1.fq", "-2", "2.fq"],
            vec![
                ("1.fq", "bam2fq/6.1.fq.expected"),
                ("2.fq", "bam2fq/6.2.fq.expected"),
            ],
        ),
        (
            vec![
                "-T".into(),
                "*".into(),
                "-1".into(),
                td("bam2fq/7.1.fq.expected"),
                "-2".into(),
                td("bam2fq/7.2.fq.expected"),
            ],
            vec!["-N", "-T", "RG,BC,QT,MD,ia", "-1", "1.fq", "-2", "2.fq"],
            vec![
                ("1.fq", "bam2fq/7.1.fq.expected"),
                ("2.fq", "bam2fq/7.2.fq.expected"),
            ],
        ),
    ];
    for (k, (imp, fq, outs)) in piped.iter().enumerate() {
        let mut a = vec!["import", "--no-PG"];
        a.extend(imp.iter().map(String::as_str));
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
        let d = t.join(format!("p{k}"));
        std::fs::create_dir_all(&d).expect("dir");
        let mut b = vec!["fastq".to_string()];
        for x in fq {
            b.push(if x.ends_with(".fq") {
                slash(&d.join(x))
            } else {
                (*x).to_string()
            });
        }
        let bs: Vec<&str> = b.iter().map(String::as_str).collect();
        let r2 = run(&bs, &r.out, false);
        assert_eq!(r2.code, 0, "{bs:?}: {}", show(&r2.err));
        assert!(r2.out.is_empty(), "{bs:?}: stdout {}", show(&r2.out));
        for (o, e) in outs {
            let got = std::fs::read(d.join(o)).expect("output");
            let want = expected(e);
            assert!(
                got == want,
                "{a:?} | {bs:?}: {o}\n--- ours\n{}\n--- expected\n{}",
                show(&got),
                show(&want)
            );
        }
    }
    let direct: Vec<(&str, Vec<String>, bool)> = vec![
        (
            "import/1.expected.sam",
            vec![
                td("bam2fq/1.1.fq.expected"),
                td("bam2fq/1.2.fq.expected"),
                "-R".into(),
                "rgid".into(),
            ],
            false,
        ),
        (
            "import/1.expected.sam",
            vec![
                td("bam2fq/1.1.fq.expected"),
                td("bam2fq/1.2.fq.expected"),
                "-r".into(),
                "ID:rgid".into(),
            ],
            false,
        ),
        (
            "import/1.expected.sam",
            vec![
                td("bam2fq/1.1.fq.expected"),
                td("bam2fq/1.2.fq.expected"),
                "-r".into(),
                "@RG\tID:rgid".into(),
            ],
            false,
        ),
        (
            "import/2.expected.sam",
            vec![td("import/2.interleaved.fq"), "-T".into(), String::new()],
            false,
        ),
        (
            "import/3.expected.sam",
            vec![td("import/3.interleaved.fq"), "-i".into()],
            false,
        ),
        (
            "import/4.expected.sam",
            vec![td("import/4.aux.fq"), "-T".into(), "*".into()],
            false,
        ),
        (
            "import/4.expected.sam",
            vec![td("import/4.aux.fq"), "-T".into(), String::new()],
            false,
        ),
        (
            "import/4.expected-XZ,XA,AA.sam",
            vec![td("import/4.aux.fq"), "-T".into(), "XZ,XA,AA".into()],
            false,
        ),
        (
            "import/5-BC.expected.sam",
            vec![
                "--i1".into(),
                td("import/5-i1.fq"),
                "--i2".into(),
                td("import/5-i2.fq"),
                "--r1".into(),
                td("import/5-r1.fq"),
                "--r2".into(),
                td("import/5-r2.fq"),
            ],
            false,
        ),
        (
            "import/5-OX.expected.sam",
            vec![
                "--i1".into(),
                td("import/5-i1.fq"),
                "--i2".into(),
                td("import/5-i2.fq"),
                "--r1".into(),
                td("import/5-r1.fq"),
                "--r2".into(),
                td("import/5-r2.fq"),
                "--barcode-tag".into(),
                "OX".into(),
                "--quality-tag".into(),
                "BZ".into(),
            ],
            false,
        ),
        (
            "import/UMI.expected.sam",
            vec!["-U".into(), td("bam2fq/UMI.fq.expected")],
            false,
        ),
        (
            "import/UMI-OX.expected.sam",
            vec![
                "-U".into(),
                "--UMI-tag".into(),
                "OX".into(),
                td("bam2fq/UMI.fq.expected"),
            ],
            false,
        ),
        (
            "import/6-s.expected.sam",
            vec!["--allow-empty".into(), "-s".into(), td("import/6.empty.fq")],
            false,
        ),
        (
            "import/6-12.expected.sam",
            vec![
                "--allow-empty".into(),
                "-1".into(),
                td("import/6.empty.fq"),
                "-2".into(),
                td("import/6.empty.fq"),
            ],
            false,
        ),
        (
            "import/6-RG.expected.sam",
            vec![
                "--allow-empty".into(),
                "-1".into(),
                td("import/6.empty.fq"),
                "-2".into(),
                td("import/6.empty.fq"),
                "-r".into(),
                "ID:rgid".into(),
            ],
            false,
        ),
        (
            "import/6-RG.expected.sam",
            vec![
                "--allow-empty".into(),
                "-1".into(),
                td("import/6.empty.fq"),
                "-2".into(),
                td("import/6.empty.fq"),
                "-R".into(),
                "rgid".into(),
            ],
            false,
        ),
    ];
    for (out, args, fail) in &direct {
        let mut a = vec!["import", "--no-PG"];
        a.extend(args.iter().map(String::as_str));
        test_cmd(out, None, &a, b"", *fail);
    }
    // `cat 6.empty.fq | samtools import --no-PG --allow-empty -s -`
    let empty = expected("import/6.empty.fq");
    test_cmd(
        "import/6-s.expected.sam",
        None,
        &["import", "--no-PG", "--allow-empty", "-s", "-"],
        &empty,
        false,
    );
    // truncated input still fails (stdout to /dev/null)
    let r = run(
        &[
            "import",
            "--no-PG",
            "--allow-empty",
            "-s",
            &td("import/6.truncated.fq.gz"),
        ],
        b"",
        false,
    );
    assert_ne!(r.code, 0, "the truncated gzip must fail: {}", show(&r.err));
}

// ---------------------------------------------------------------- test_checksum

/// `sed 's/\(# Checksum[^:]*:\).*/\1/'`: the file name after "# Checksum ...:" removed.
fn sed_checksum(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    for l in v.split_inclusive(|&c| c == b'\n') {
        if let Some(p) = l.windows(10).position(|w| w == b"# Checksum")
            && let Some(k) = l[p..].iter().position(|&c| c == b':')
        {
            o.extend_from_slice(&l[..=p + k]);
            if l.ends_with(b"\n") {
                o.push(b'\n');
            }
            continue;
        }
        o.extend_from_slice(l);
    }
    o
}

fn checksum_cmd(out: &str, args: &[&str], stdin: &[u8], threads: bool, sed: bool) {
    let mut a = vec!["checksum"];
    if threads {
        a.extend(["-@", "2"]);
    }
    a.extend_from_slice(args);
    let r = run(&a, stdin, false);
    assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
    let got = if sed { sed_checksum(&r.out) } else { r.out };
    let want = expected(out);
    assert!(
        got == want,
        "{a:?}\n--- ours\n{}\n--- expected\n{}",
        show(&got),
        show(&want)
    );
}

/// test.pl `test_checksum` (plain and `-@ 2`) on `chk1.bam`; the `chk2.cram` cases are in
/// `test_checksum_cram`.
#[test]
fn test_checksum() {
    let td = |rel: &str| slash(&test_dir().join(rel));
    let chk1 = td("checksum/chk1.bam");
    for thr in [false, true] {
        let tmp = tempfile::tempdir().expect("tmp");
        let t = tmp.path();
        let tp = |f: &str| slash(&t.join(f));
        checksum_cmd("checksum/chk1.1.expected", &[&chk1], b"", thr, true);
        // split by read group, a checksum of each, merged
        let pat = tp("chk1-%!.tmp");
        let r = run(&["split", "-f", &pat, &chk1], b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let mut chks = Vec::new();
        for rg in ["ERR013140", "ERR016352", "ERR156632"] {
            let c = tp(&format!("chk1-{rg}.tmp.chk"));
            let r = run(
                &["checksum", &tp(&format!("chk1-{rg}.tmp")), "-o", &c],
                b"",
                false,
            );
            assert_eq!(r.code, 0, "{}", show(&r.err));
            chks.push(c);
        }
        let mut a = vec!["-m"];
        a.extend(chks.iter().map(String::as_str));
        checksum_cmd("checksum/chk1.1.expected", &a, b"", thr, true);
        // biobambam2 layout
        checksum_cmd("checksum/chk1.4.expected", &["-B", &chk1], b"", thr, false);
        // without @RG lines and RG tags: `view -h | sed '/@RG/d;s/\tRG:Z:[0-9a-zA-Z]*//g'`
        let r = run(&["view", "-h", &chk1], b"", false);
        assert_eq!(r.code, 0);
        let mut sam = Vec::new();
        for l in r.out.split_inclusive(|&c| c == b'\n') {
            if l.windows(3).any(|w| w == b"@RG") {
                continue;
            }
            let mut i = 0;
            while i < l.len() {
                if l[i..].starts_with(b"\tRG:Z:") {
                    i += 6;
                    while i < l.len() && l[i].is_ascii_alphanumeric() {
                        i += 1;
                    }
                    continue;
                }
                sam.push(l[i]);
                i += 1;
            }
        }
        checksum_cmd("checksum/chk1.5.expected", &["-B", "-"], &sam, thr, false);
        let e14 = td("checksum/chk1.4.expected");
        let e15 = td("checksum/chk1.5.expected");
        let e11 = td("checksum/chk1.1.expected");
        checksum_cmd(
            "checksum/chk1.4.expected",
            &["-B", "-m", &e14],
            b"",
            thr,
            false,
        );
        checksum_cmd(
            "checksum/chk1.6.expected",
            &["-B", "-m", &e14, &e15],
            b"",
            thr,
            false,
        );
        // another tag than the default: the merge fails, nothing on stdout
        let am = tp("chk1.tmp.chk");
        let r = run(&["checksum", "-t", "AM", &chk1, "-o", &am], b"", false);
        assert_eq!(r.code, 0);
        let r = run(&["checksum", "-m", &e11, &am], b"", false);
        assert!(r.code != 0 && r.out.is_empty(), "{}", show(&r.err));
        checksum_cmd(
            "checksum/chk1.7.expected",
            &["-m", &e11, &e14],
            b"",
            thr,
            false,
        );
        checksum_cmd(
            "checksum/chk1.8.expected",
            &["-B", "-m", &e11, &e14],
            b"",
            thr,
            false,
        );
    }
}

/// test.pl `test_checksum` (plain and `-@ 2`): the `chk2.cram` cases (whole-file CRAM
/// reading), the split of the CRAM by read group (`split -u`) and the merge.
#[test]
fn test_checksum_cram() {
    let td = |rel: &str| slash(&test_dir().join(rel));
    let chk2 = td("checksum/chk2.cram");
    for thr in [false, true] {
        checksum_cmd("checksum/chk2.1.expected", &[&chk2], b"", thr, true);
        checksum_cmd("checksum/chk2.2.expected", &["-a", &chk2], b"", thr, true);
        checksum_cmd("checksum/chk2.3.expected", &["-qv", &chk2], b"", thr, true);
        checksum_cmd(
            "checksum/chk2.4.expected",
            &["-qv", "-a", &chk2],
            b"",
            thr,
            true,
        );
        checksum_cmd(
            "checksum/chk2.5.expected",
            &["-a", "-V", &chk2],
            b"",
            thr,
            true,
        );
        let tmp = tempfile::tempdir().expect("tmp");
        let t = tmp.path();
        let tp = |f: &str| slash(&t.join(f));
        let pat = tp("chk2-%!.tmp");
        let unk = tp("chk2-noRG.tmp");
        let r = run(&["split", "-u", &unk, "-f", &pat, &chk2], b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        let mut chks = Vec::new();
        for rg in ["ERR013140", "ERR156632", "noRG"] {
            let c = tp(&format!("chk2-{rg}.tmp.chk"));
            let r = run(
                &["checksum", "-a", &tp(&format!("chk2-{rg}.tmp")), "-o", &c],
                b"",
                false,
            );
            assert_eq!(r.code, 0, "{}", show(&r.err));
            chks.push(c);
        }
        let mut a = vec!["-m"];
        a.extend(chks.iter().map(String::as_str));
        checksum_cmd("checksum/chk2.2.expected", &a, b"", thr, true);
    }
}

// ---------------------------------------------------------------- test_reference

/// test.pl `test_reference`, MD:Z mode (plain and `-@ 2`), on a BAM made as its CRAM is made
/// (`view -e 'pos<1000||pos>1200'` of mpileup.1.sam; the BAM keeps the same records and MD
/// tags), with a region through the index; the CRAM itself and `-e` (its embedded
/// reference): `test_reference_embedded_cram`.
#[test]
fn test_reference() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let tp = |f: &str| slash(&t.join(f));
    let bam = tp("mpileup.1.tmp.bam");
    let sam = slash(&test_dir().join("dat/mpileup.1.sam"));
    let r = run(
        &["view", "-e", "pos<1000||pos>1200", "-b", "-o", &bam, &sam],
        b"",
        false,
    );
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let r = run(&["index", &bam], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    // the region as `samtools faidx` cuts it from the whole reference
    let fa = tp("mpileup.MD.fa");
    std::fs::write(&fa, expected("reference/mpileup.MD.fa.expected")).expect("fa");
    let r = run(&["faidx", &fa, "17:1000-1500"], b"", false);
    assert_eq!(r.code, 0, "{}", show(&r.err));
    let region = r.out;
    for thr in [&[][..], &["-@", "2"][..]] {
        let mut a = vec!["reference"];
        a.extend_from_slice(thr);
        a.push(&bam);
        test_cmd("reference/mpileup.MD.fa.expected", None, &a, b"", false);
        let mut a = vec!["reference"];
        a.extend_from_slice(thr);
        a.extend(["-r", "17:1000-1500", &bam]);
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        assert!(r.out == region, "{a:?}\n{}", show(&r.out));
        assert_eq!(show(&r.err), "Dump ref 0 len 501, coverage 79.24%\n");
    }
}

/// test.pl `test_reference` on its CRAM: the port writes `view -e 'pos<1000||pos>1200' -O
/// cram,embed_ref=1` of mpileup.1.sam and indexes it, as test.pl does, then reads it in
/// MD:Z mode and with `-e` (the embedded reference), whole and for 17:1000-1500, plain and
/// with `-@ 2`.
#[test]
fn test_reference_embedded_cram() {
    let tmp = tempfile::Builder::new()
        .prefix("upstream_ref_")
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp");
    let t = tmp.path();
    let tp = |f: &str| slash(&t.join(f));
    let samtools = port_ok;
    let cram = tp("mpileup.1.tmp.cram");
    let sam = slash(&test_dir().join("dat/mpileup.1.sam"));
    let fa = slash(&test_dir().join("dat/mpileup.ref.fa"));
    samtools(&[
        "view",
        "-e",
        "pos<1000||pos>1200",
        "-O",
        "cram,embed_ref=1",
        "-T",
        &fa,
        "-o",
        &cram,
        &sam,
    ]);
    samtools(&["index", &cram]);
    // the regions as `samtools faidx` cuts them from the whole references
    let mut region = Vec::new();
    for name in ["mpileup.MD.fa", "mpileup.embed.fa"] {
        let f = tp(name);
        std::fs::write(&f, expected(&format!("reference/{name}.expected"))).expect("fa");
        let r = run(&["faidx", &f, "17:1000-1500"], b"", false);
        assert_eq!(r.code, 0, "{}", show(&r.err));
        region.push(r.out);
    }
    for thr in [&[][..], &["-@", "2"][..]] {
        for (k, (e, want)) in [
            (&[][..], "reference/mpileup.MD.fa.expected"),
            (&["-e"][..], "reference/mpileup.embed.fa.expected"),
        ]
        .into_iter()
        .enumerate()
        {
            let mut a = vec!["reference"];
            a.extend_from_slice(thr);
            a.extend_from_slice(e);
            a.push(&cram);
            test_cmd(want, None, &a, b"", false);
            let mut a = vec!["reference"];
            a.extend_from_slice(thr);
            a.extend(["-r", "17:1000-1500"]);
            a.extend_from_slice(e);
            a.push(&cram);
            let r = run(&a, b"", false);
            assert_eq!(r.code, 0, "{a:?}: {}", show(&r.err));
            assert!(
                r.out == region[k],
                "{a:?}\n--- ours\n{}\n--- expected\n{}",
                show(&r.out),
                show(&region[k])
            );
        }
    }
}

// ---------------------------------------------------------------- test_stats

/// `| tail -n +4`: from the fourth line on.
fn tail4(v: &[u8]) -> Vec<u8> {
    let mut n = 0;
    for (i, &b) in v.iter().enumerate() {
        if b == b'\n' {
            n += 1;
            if n == 3 {
                return v[i + 1..].to_vec();
            }
        }
    }
    Vec::new()
}

/// `| grep -E PATTERN`, the pattern given as a line test.
fn grep_lines(v: &[u8], keep: impl Fn(&str) -> bool) -> Vec<u8> {
    let mut o = Vec::new();
    for l in v.split_inclusive(|&b| b == b'\n') {
        if keep(&String::from_utf8_lossy(l)) {
            o.extend_from_slice(l);
        }
    }
    o
}

/// test.pl `test_stats` (`hskip` drops the first three lines of a split file only). The FASTA files are copied into a temporary folder (`-r` writes a
/// `.fai` beside a FASTA that has none) and `-S RG` runs on a copy of its input, so the split
/// files (named after the input) land there too. test.pl's three `13_barcodes_fail` cases and
/// `--ref-stats ... -r test.fa` are expected failures (`expect_fail`, whose expected file
/// does not exist): they are held to what samtools 1.25 does instead (checked on the
/// reference binary).
#[test]
fn test_stats() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let tp = |f: &str| slash(&t.join(f));
    let sp = |f: &str| slash(&test_dir().join("stat").join(f));
    for (src, dst) in [
        ("stat/test.fa", "test.fa"),
        ("stat/test1.fa", "test1.fa"),
        ("mpileup/ce.fa", "ce.fa"),
        ("stat/1_map_cigar.sam", "1_map_cigar.sam"),
        ("stat/10_map_cigar.sam", "10_map_cigar.sam"),
    ] {
        std::fs::copy(test_dir().join(src), t.join(dst)).expect("copy");
    }
    let fa = tp("test.fa");
    let fa1 = tp("test1.fa");
    let check = |out: &str, args: &[&str], filt: &dyn Fn(&[u8]) -> Vec<u8>| {
        let mut a = vec!["stats"];
        a.extend_from_slice(args);
        let r = run(&a, b"", false);
        assert_eq!(r.code, 0, "{a:?}\n{}", show(&r.err));
        let got = filt(&r.out);
        let want = expected(out);
        assert!(
            got == want,
            "{a:?}: stdout\n--- ours\n{}\n--- expected\n{}",
            show(&got),
            show(&want)
        );
    };
    let t4 = |v: &[u8]| tail4(v);
    for (n, file) in [
        ("1", "1_map_cigar"),
        ("2", "2_equal_cigar_full_seq"),
        ("3", "3_map_cigar_equal_seq"),
        ("4", "4_X_cigar_full_seq"),
        ("5", "5_insert_cigar"),
        ("7", "7_supp"),
        ("8", "8_secondary"),
    ] {
        check(
            &format!("stat/{n}.stats.expected"),
            &["-r", &fa, &sp(&format!("{file}.sam"))],
            &t4,
        );
        check(
            &format!("stat/{n}.stats.large.expected"),
            &[&sp(&format!("{file}_large.sam"))],
            &t4,
        );
    }
    check(
        "stat/6.stats.expected",
        &["-r", &fa, "-i", "0", &sp("5_insert_cigar.sam")],
        &t4,
    );
    // -S RG: the split files, their first three lines skipped (hskip)
    for (n, file, groups) in [
        ("9", "1_map_cigar.sam", &["s1_a_1"][..]),
        ("10", "10_map_cigar.sam", &["s1_a_1", "s1_b_1"][..]),
    ] {
        let input = tp(file);
        check(
            &format!("stat/{n}.stats.expected"),
            &["-S", "RG", "-r", &fa, &input],
            &t4,
        );
        for g in groups {
            let got = std::fs::read(t.join(format!("{file}_{g}.bamstat"))).expect("split");
            let want = expected(&format!("stat/{file}_{g}.expected.bamstat"));
            assert!(tail4(&got) == want, "{file} {g}\n{}", show(&got));
        }
    }
    let regs = ["ref1:10-24", "ref1:30-46", "ref1:39-56"];
    let tgt = sp("11.stats.targets");
    let bam11 = sp("11_target.bam");
    let sam11 = sp("11_target.sam");
    for (out, g) in [
        ("stat/11.stats.expected", &[][..]),
        ("stat/11.stats.g4.expected", &["-g", "4"][..]),
    ] {
        let mut a = g.to_vec();
        a.extend(["-t", &tgt, &sam11]);
        check(out, &a, &t4);
        let mut a = g.to_vec();
        a.push(&bam11);
        a.extend(regs);
        check(out, &a, &t4);
    }
    let bam12 = sp("12_overlaps.bam");
    for (out, p, bed) in [
        ("stat/12.3reads.overlap.expected", false, "12_3reads.bed"),
        ("stat/12.3reads.nooverlap.expected", true, "12_3reads.bed"),
        ("stat/12.2reads.overlap.expected", false, "12_2reads.bed"),
        ("stat/12.2reads.nooverlap.expected", true, "12_2reads.bed"),
    ] {
        let bed = sp(bed);
        let mut a = vec![bam12.as_str()];
        if p {
            a.push("-p");
        }
        a.extend(["-t", &bed]);
        check(out, &a, &t4);
    }
    check(
        "stat/13.barcodes.bc.ok.expected",
        &[&sp("13_barcodes_ok.sam")],
        &t4,
    );
    check(
        "stat/13.barcodes.ox.ok.expected",
        &[&sp("13_barcodes_ok_ox_bz.sam")],
        &t4,
    );
    for (file, msg) in [
        (
            "13_barcodes_fail_bc_length.sam",
            "Barcodes with tag BC differ in length at sequence 'MS6_23428:1:2104:12170:22971'\n",
        ),
        (
            "13_barcodes_fail_hyphen.sam",
            "Barcode separator for tag BC is in a different position or wrong barcode content\
             ('CGTGAA-GAACGGTAAG') at sequence 'MS6_23428:1:1109:12082:26423'\n",
        ),
        (
            "13_barcodes_fail_qt_length.sam",
            "BC length and QT length don't match for sequence 'MS6_23428:1:2105:21793:8519'\n",
        ),
    ] {
        let r = run(&["stats", &sp(file)], b"", false);
        assert_eq!((r.code, show(&r.err).as_str()), (0, msg), "{file}");
        assert!(
            r.out
                .starts_with(b"# This file was produced by samtools stats")
        );
    }
    for g in ["s1", "grp2", "grp3", "Sample"] {
        check(&format!("stat/14.rg.{g}.expected"), &["-I", g, &bam11], &t4);
    }
    check(
        "stat/15.stats.expected",
        &["-r", &tp("ce.fa"), &sp("15.big_del.sam")],
        &t4,
    );
    let cov = |v: &[u8]| grep_lines(v, |l| l.starts_with("COV"));
    check("stat/20.stats.expected", &[&sp("20_spliced.sam")], &cov);
    check(
        "stat/21.stats.expected",
        &[&sp("21_mixed_lengths.sam")],
        &cov,
    );
    let sn = |v: &[u8]| {
        grep_lines(v, |l| {
            [
                "sequences:",
                "reads duplicated:",
                "supplementary alignments:",
                "total length:",
                "bases duplicated:",
            ]
            .iter()
            .any(|k| l.len() > 3 && l.starts_with("SN") && l[3..].starts_with(k))
        })
    };
    check("stat/22.stats.expected", &[&sp("22_dup_supp.sam")], &sn);
    let isz = |v: &[u8]| {
        grep_lines(v, |l| {
            ["insert size average:", "insert size standard deviation:"]
                .iter()
                .any(|k| l.len() > 3 && l.starts_with("SN") && l[3..].starts_with(k))
        })
    };
    check("stat/23.stats.expected", &[&sp("23_isize_zero.sam")], &isz);
    check(
        "stat/24.stats.expected",
        &["-m", "0.65", &sp("23_isize_zero.sam")],
        &isz,
    );
    let rfs = |v: &[u8]| grep_lines(v, |l| l.starts_with("RFS"));
    check("stat/16.stats.expected", &["--ref-stats", &sam11], &rfs);
    let r = run(&["stats", "--ref-stats", &sam11, "-r", &fa], b"", false);
    assert_eq!(
        (r.code, show(&r.err).as_str()),
        (
            1,
            "[E::faidx_adjust_position] The sequence \"ref1\" was not found\n\
             Failed to fetch the sequence \"ref1\"\n"
        )
    );
    check(
        "stat/17.stats.expected",
        &["--ref-stats", &sam11, "-r", &fa1],
        &rfs,
    );
    check(
        "stat/17.stats.expected",
        &["--ref-stats", "--ref-stats-chunk", "-1", &sam11, "-r", &fa1],
        &rfs,
    );
    check(
        "stat/18.stats.expected",
        &["--ref-stats", &bam11, "-r", &fa1, "alpha:10-20"],
        &rfs,
    );
    check(
        "stat/19.stats.expected",
        &["--ref-stats", &sam11, "-r", &fa1, "-t", &tgt],
        &rfs,
    );
    check(
        "stat/19.stats.expected",
        &["--ref-stats", &bam11, "-r", &fa1, "-t", &tgt, "ref1"],
        &rfs,
    );
}
