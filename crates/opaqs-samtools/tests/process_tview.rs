//! `tview` through the built EXE and in-process: the case of test.pl (`test_large_positions`),
//! the views of CRAM and `-X`, and the interactive view where there is no terminal.
#![allow(clippy::doc_markdown)]

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn upstream_test_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC")
        .map_or_else(
            || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
            PathBuf::from,
        )
        .join("test")
}

/// Exit status, stdout, stderr of the EXE in `dir`.
fn run(dir: &Path, columns: Option<&str>, args: &[&str]) -> (i32, Vec<u8>, String) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"));
    c.args(args)
        .current_dir(dir)
        .env("REF_PATH", dir.join("none"))
        .env("REF_CACHE", dir.join("none"))
        .env_remove("COLUMNS")
        .stdin(Stdio::null());
    if let Some(w) = columns {
        c.env("COLUMNS", w);
    }
    let o = c.output().expect("run");
    (
        o.status.code().unwrap_or(-1),
        o.stdout,
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

fn ok(dir: &Path, args: &[&str]) -> Vec<u8> {
    let r = run(dir, None, args);
    assert_eq!((r.0, r.2.as_str()), (0, ""), "{args:?}");
    r.1
}

const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:50\n\
    r1\t0\tc1\t5\t60\t4M2I4M\t*\t0\t0\tACGTTTACGT\tIIIIIIIIII\n\
    r2\t16\tc1\t7\t12\t3M2D3M4N2M\t*\t0\t0\tGTACTTAA\tIIIIIIII\n";

fn sample() -> tempfile::TempDir {
    let t = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp");
    let d = t.path();
    std::fs::write(d.join("a.sam"), SAM).expect("sam");
    ok(d, &["view", "-b", "-o", "a.bam", "a.sam"]);
    ok(d, &["index", "a.bam"]);
    t
}

/// test.pl `test_large_positions`: `COLUMNS=80 samtools tview -d T -p
/// CHROMOSOME_I:10000000000 longref.sam.gz`.
#[test]
fn test_large_positions_tview() {
    let t = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp");
    let src = std::fs::read(upstream_test_dir().join("large_pos/longref.sam")).expect("longref");
    let mut buf = Vec::new();
    let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(&mut buf), -1);
    w.write(&src).expect("bgzf");
    w.close().expect("close");
    std::fs::write(t.path().join("longref.sam.gz"), buf).expect("write");
    ok(t.path(), &["index", "-c", "longref.sam.gz"]);
    let want =
        std::fs::read(upstream_test_dir().join("large_pos/tview.expected.out")).expect("expected");
    let r = run(
        t.path(),
        Some("80"),
        &[
            "tview",
            "-d",
            "T",
            "-p",
            "CHROMOSOME_I:10000000000",
            "longref.sam.gz",
        ],
    );
    assert_eq!((r.0, r.2.as_str()), (0, ""));
    assert_eq!(
        String::from_utf8_lossy(&r.1),
        String::from_utf8_lossy(&want).replace("\r\n", "\n")
    );
}

#[test]
fn a_small_view_as_text_and_html() {
    let t = sample();
    let text = ok(
        t.path(),
        &["tview", "-d", "T", "-w", "30", "-p", "c1:3", "a.bam"],
    );
    let got = String::from_utf8(text).expect("ascii");
    let rows: Vec<&str> = got.lines().collect();
    assert_eq!(rows.len(), 5);
    assert_eq!(rows[0], "          11        21        ");
    assert_eq!(rows[1], "NNNNNN**NNNNNNNNNNNNNNNNNNNNNN");
    // rows[2] is the consensus: compared with the reference in the differential test
    assert_eq!(rows[3], "  ACGTTTACGT                  ");
    assert_eq!(rows[4], "    gt**a**ctt<<<<aa          ");

    let html = ok(
        t.path(),
        &["tview", "-d", "H", "-w", "30", "-i", "-p", "c1:3", "a.bam"],
    );
    let html = String::from_utf8(html).expect("ascii");
    assert!(html.starts_with("<html><head><title>c1:3</title><style type='text/css'>\n"));
    assert!(
        html.contains("<span>    </span><span class='tviewc2'>gta**ctt&lt;&lt;&lt;&lt;aa</span>")
    );
    assert!(html.ends_with("</span></pre></div></body></html>"));
}

/// Ledger D17: samtools 1.25 opens the index as the alignment file with `-X`.
#[test]
fn an_index_with_its_own_name() {
    let t = sample();
    let d = t.path();
    let want = ok(d, &["tview", "-d", "T", "-p", "c1", "a.bam"]);
    std::fs::rename(d.join("a.bam.bai"), d.join("elsewhere")).expect("rename");
    let r = run(d, None, &["tview", "-d", "T", "-p", "c1", "a.bam"]);
    assert_eq!((r.0, r.1.len()), (1, 0));
    assert!(
        r.2.ends_with("samtools tview: cannot read index for \"a.bam\"\n"),
        "{}",
        r.2
    );
    let got = ok(
        d,
        &["tview", "-d", "T", "-p", "c1", "-X", "a.bam", "elsewhere"],
    );
    assert_eq!(got, want);
    std::fs::write(d.join("r.fa"), format!(">c1\n{}\n", "ACGT".repeat(25))).expect("fa");
    let got = ok(
        d,
        &[
            "tview",
            "-d",
            "T",
            "-p",
            "c1",
            "-X",
            "a.bam",
            "elsewhere",
            "r.fa",
        ],
    );
    assert!(got.windows(9).any(|w| w == b"\nACGTACGT"));
}

/// The interactive view without a terminal says so and ends, after the errors that come
/// before it; nothing is written to standard output.
#[test]
fn no_terminal_no_interactive_view() {
    let t = sample();
    let no_terminal = "samtools tview: the interactive view needs a terminal; use -d T for text \
                       or -d H for HTML\n";
    for args in [
        &["tview", "a.bam"][..],
        &["tview", "-d", "C", "-p", "c1:5", "a.bam"],
        &["tview", "-d", "x", "a.bam"],
    ] {
        let r = run(t.path(), None, args);
        assert_eq!(
            (r.0, r.1.len(), r.2.as_str()),
            (1, 0, no_terminal),
            "{args:?}"
        );
    }
    let r = run(t.path(), None, &["tview", "-s", "nobody", "a.bam"]);
    assert_eq!(
        r.2,
        "samtools tview: The sample or read group \"nobody\" not present.\n"
    );
}
