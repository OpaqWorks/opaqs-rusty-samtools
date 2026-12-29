//! The findings of the bug hunt of 2026-12-23, each on the command line of the built EXE. Most
//! are places where samtools 1.25 loses reads, tags or whole reports and ends with exit
//! status 0 (ledger D17), the others ends of the program that nobody asked for (D4, D15).
#![allow(
    clippy::many_single_char_names,
    clippy::format_push_string,
    clippy::format_collect,
    clippy::too_many_lines
)]
use std::path::Path;
use std::process::{Command, Stdio};

fn tmpdir() -> tempfile::TempDir {
    tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp")
}

/// Exit status, stdout, stderr.
fn run(dir: &Path, args: &[&str]) -> (i32, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(dir)
        .env("REF_PATH", dir.join("none"))
        .env("REF_CACHE", dir.join("none"))
        .stdin(Stdio::null())
        .output()
        .expect("run");
    let text = |v: Vec<u8>| String::from_utf8_lossy(&v).into_owned();
    (
        o.status.code().unwrap_or(-1),
        text(o.stdout),
        text(o.stderr),
    )
}

fn ok(dir: &Path, args: &[&str]) -> String {
    let (code, out, err) = run(dir, args);
    assert_eq!(code, 0, "{args:?}: {err}");
    out
}

fn put(dir: &Path, name: &str, text: &str) {
    std::fs::write(dir.join(name), text).expect("write");
}

/// `x.bam` and `x.cram`, both indexed, of the same reads on `ref.fa`: two contigs, pairs with
/// UMI, `XX`, NM and MD tags, two mismatches, a deletion, and two reads without a place.
fn bam_and_cram(p: &Path) {
    let c1 = "ACGTTGCAACGGTCATTGCAGGTACCATTGACCGTAAGCT";
    let c2 = "GGATCCATTACGACGTTAGCAATCGGCTAA";
    put(p, "ref.fa", &format!(">c1\n{c1}\n>c2\n{c2}\n"));
    let q = "IIIIIIIIII";
    let sam = [
        "@HD\tVN:1.6\tSO:coordinate".to_string(),
        "@SQ\tSN:c1\tLN:40".to_string(),
        "@SQ\tSN:c2\tLN:30".to_string(),
        format!(
            "a\t99\tc1\t2\t60\t10M\t=\t21\t29\t{}\t{q}\tRX:Z:AAC-GG\tXX:i:5\tNM:i:0\tMD:Z:10",
            &c1[1..11]
        ),
        format!(
            "b\t99\tc1\t5\t60\t10M\t=\t6\t11\tA{}\t{q}\tRX:Z:TTT-CC\tXX:i:6\tNM:i:1\tMD:Z:0T9",
            &c1[5..14]
        ),
        format!(
            "b\t147\tc1\t6\t60\t10M\t=\t5\t-11\t{}\t{q}\tRX:Z:TTT-CC\tXX:i:6\tNM:i:0\tMD:Z:10",
            &c1[5..15]
        ),
        format!(
            "d\t0\tc1\t10\t50\t5M4D5M\t*\t0\t0\t{}{}\t{q}\tXX:i:5\tNM:i:4\tMD:Z:5^{}5",
            &c1[9..14],
            &c1[18..23],
            &c1[14..18]
        ),
        format!(
            "a\t147\tc1\t21\t60\t10M\t=\t2\t-29\t{}\t{q}\tRX:Z:AAC-GG\tXX:i:5\tNM:i:0\tMD:Z:10",
            &c1[20..30]
        ),
        format!(
            "e\t0\tc2\t3\t60\t10M\t*\t0\t0\t{}\t{q}\tXX:i:5\tNM:i:0\tMD:Z:10",
            &c2[2..12]
        ),
        format!("u\t77\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t{q}\tRX:Z:GGG-AA\tXX:i:5"),
        format!("u\t141\t*\t0\t0\t*\t*\t0\t0\tCCCCACGTAC\t{q}\tRX:Z:GGG-AA\tXX:i:5"),
    ];
    put(p, "x.sam", &(sam.join("\n") + "\n"));
    ok(p, &["view", "--no-PG", "-b", "-o", "x.bam", "x.sam"]);
    ok(
        p,
        &[
            "view", "--no-PG", "-C", "-T", "ref.fa", "-o", "x.cram", "x.sam",
        ],
    );
    ok(p, &["index", "x.bam"]);
    ok(p, &["index", "x.cram"]);
}

/// The output of `CMD ... x.bam` and of the same on `x.cram` (`FILE` stands for the name).
fn both(p: &Path, args: &[&str]) -> (String, String) {
    let with = |f: &'static str| {
        let a: Vec<&str> = args
            .iter()
            .map(|a| if *a == "FILE" { f } else { a })
            .collect();
        ok(p, &a)
    };
    (with("x.bam"), with("x.cram"))
}

#[test]
fn an_input_filter_passes_the_same_reads_of_a_cram() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    for filter in [
        "filter=[XX]==5",
        "filter=[NM]==0",
        "filter=mpos<8",
        "filter=[MD]==\"10\"",
    ] {
        for args in [
            &["fastq", "-N", "--input-fmt-option", filter, "FILE"][..],
            &["flagstat", "--input-fmt-option", filter, "FILE"],
            &["depth", "-aa", "--input-fmt-option", filter, "FILE"],
            &["coverage", "--input-fmt-option", filter, "FILE"],
            &["idxstats", "--input-fmt-option", filter, "-"],
            &["view", "-c", "--input-fmt-option", filter, "FILE"],
            &[
                "mpileup",
                "-B",
                "-f",
                "ref.fa",
                "--input-fmt-option",
                filter,
                "FILE",
            ],
        ] {
            if args[0] == "idxstats" {
                continue;
            }
            let (b, c) = both(p, args);
            assert_eq!(c, b, "{args:?}");
            assert!(!b.is_empty(), "{args:?}: the BAM itself gave nothing");
        }
    }
    // without an index idxstats reads the file
    for f in ["x.bam.bai", "x.cram.crai"] {
        std::fs::remove_file(p.join(f)).expect("remove");
    }
    let (b, c) = both(
        p,
        &["idxstats", "--input-fmt-option", "filter=[XX]==5", "FILE"],
    );
    assert_eq!(c, b);
    assert_eq!(b, "c1\t40\t3\t0\nc2\t30\t1\t0\n*\t0\t0\t2\n");
}

#[test]
fn fastq_and_mpileup_find_the_tags_of_a_cram() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    put(p, "md.txt", "10\n");
    for (args, want) in [
        (&["fastq", "-U", "-N", "FILE"][..], "@a:AAC+GG/1"),
        (&["fasta", "-U", "-n", "FILE"], ">a:AAC+GG"),
        (&["fastq", "-N", "-d", "NM:0", "FILE"], "@a/1"),
        (&["fastq", "-N", "-D", "MD:md.txt", "FILE"], "@a/1"),
        (&["fastq", "-N", "-T", "NM", "FILE"], "@b/1\tNM:i:1\n"),
        (
            &["fastq", "-N", "-T", "MD,RX", "FILE"],
            "@u/1\tRX:Z:GGG-AA\n",
        ),
        (&["fastq", "-N", "-T", "XX", "FILE"], "XX:i:5"),
        (
            &[
                "mpileup",
                "-B",
                "-f",
                "ref.fa",
                "--output-extra",
                "NM,MD",
                "FILE",
            ],
            "\t0,1\t10,0T9\n",
        ),
    ] {
        let (b, c) = both(p, args);
        assert_eq!(c, b, "{args:?}");
        assert!(b.contains(want), "{args:?}: {b}");
    }
}

#[test]
fn the_region_of_a_whole_file_is_the_whole_file() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    for args in [
        &["mpileup", "-aa", "-f", "ref.fa"][..],
        &["mpileup"],
        &["depth", "-aa"],
        &["depth"],
        &["consensus", "-a"],
        &["consensus", "-f", "pileup", "-aa"],
        &["coverage"],
        &["coverage", "-m"],
        &["reference"],
    ] {
        for f in ["x.bam", "x.cram"] {
            let whole = ok(p, &[args, &[f]].concat());
            assert_eq!(
                ok(p, &[args, &["-r", ".", f]].concat()),
                whole,
                "{args:?} {f}"
            );
            assert!(whole.contains("c2"), "{args:?} {f}: {whole}");
        }
    }
    // the index is still asked for
    std::fs::remove_file(p.join("x.bam.bai")).expect("remove");
    assert_ne!(run(p, &["depth", "-r", ".", "x.bam"]).0, 0);
    // and a real region is what it was
    let (b, c) = both(p, &["mpileup", "-aa", "-r", "c2:1-4", "x.cram"]);
    assert_eq!((b.lines().count(), c), (4, b.clone()));
}

#[test]
fn stats_counts_the_reads_of_the_whole_file_and_those_without_a_place() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    // without the three lines in front that name the command
    let numbers = |args: &[&str]| -> String {
        let o = ok(p, args);
        o.lines()
            .filter(|l| !l.starts_with('#'))
            .fold(String::new(), |a, l| a + l + "\n")
    };
    let total = |s: &str| {
        let l = s
            .lines()
            .find(|l| l.contains("raw total sequences:"))
            .expect("line");
        l.split('\t').nth(2).expect("number").to_string()
    };
    for f in ["x.bam", "x.cram"] {
        let whole = numbers(&["stats", f]);
        assert_eq!(total(&whole), "8");
        assert_eq!(numbers(&["stats", f, "."]), whole, "{f}");
        assert_eq!(numbers(&["stats", f, "c1", "."]), whole, "{f}");
        assert_eq!(total(&numbers(&["stats", f, "*"])), "2", "{f}");
        assert_eq!(total(&numbers(&["stats", f, "c2"])), "1", "{f}");
        assert_eq!(total(&numbers(&["stats", f, "c2", "*"])), "3", "{f}");
    }
    let (code, out, err) = run(p, &["stats", "-g", "1", "x.bam", "."]);
    assert_eq!((code, out.as_str()), (1, ""));
    assert!(err.contains("requires a list of target regions"), "{err}");
}

#[test]
fn import_says_when_nothing_or_not_everything_was_read() {
    let t = tmpdir();
    let p = t.path();
    let fq = |n: usize| (0..n).fold(String::new(), |a, i| a + &format!("@q{i}\nACGT\n+\nIIII\n"));
    for n in 1..=3 {
        put(p, &format!("{n}.fq"), &fq(n));
    }
    // outputs and header lines that cannot be
    for args in [
        &["import", "-o", "no/x.bam", "1.fq"][..],
        &["import", "-r", "SM:x", "-o", "o.bam", "1.fq"],
        &["import", "-r", "@RG", "-o", "o.bam", "1.fq"],
        &["import", "-r", "@RG\\tID:x\\tSM:y", "-o", "o.bam", "1.fq"],
    ] {
        let (code, _, err) = run(p, args);
        assert_eq!(code, 1, "{args:?}: {err}");
        assert!(!err.is_empty(), "{args:?}");
    }
    let good = ok(p, &["import", "-r", "@RG\tID:x\tSM:y", "-O", "sam", "1.fq"]);
    assert!(good.contains("@RG\tID:x\tSM:y\n"), "{good}");
    // three files: only equal lengths are a success
    for a in 1..=3 {
        for b in 1..=3 {
            for c in 1..=3 {
                let f = [a, b, c].map(|n| format!("{n}.fq"));
                let (code, _, err) = run(
                    p,
                    &["import", "-0", &f[0], "-1", &f[1], "-2", &f[2], "-O", "sam"],
                );
                let equal = a == b && b == c;
                assert_eq!(code, i32::from(!equal), "{f:?}: {err}");
                assert_eq!(
                    err.contains("differing number of records"),
                    !equal,
                    "{f:?}: {err}"
                );
            }
        }
    }
    // a first read that BAM cannot hold, with a second one that it can
    let long = "n".repeat(300);
    put(p, "l1.fq", &format!("@{long}\nACGT\n+\nIIII\n"));
    let (code, _, err) = run(p, &["import", "-1", "l1.fq", "-2", "1.fq", "-o", "l.bam"]);
    assert_eq!(code, 1, "{err}");
}

#[test]
fn a_bad_option_is_no_success() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    for cmd in ["reference", "cram-size"] {
        let (code, _, err) = run(p, &[cmd, "-o", "o.txt", "--bogus", "x.cram"]);
        assert_eq!(code, 1, "{cmd}: {err}");
        assert!(err.contains("unrecognized option"), "{cmd}: {err}");
        // no option of these commands either, but asking for help is no mistake
        for h in ["-h", "--help"] {
            assert!(ok(p, &[cmd, h]).starts_with("Usage: samtools"), "{cmd} {h}");
        }
    }
}

/// Every position once, a deletion or an intron as rows of depth 0.
#[test]
fn consensus_writes_each_position_once() {
    let t = tmpdir();
    let p = t.path();
    for (cigar, len) in [("10M6D10M", 40), ("10M300N10M", 330), ("10M1D10M", 25)] {
        let sam = format!(
            "@SQ\tSN:c\tLN:{len}\nr1\t0\tc\t3\t60\t{cigar}\t*\t0\t0\tACGTTGCAACGGTCATTGCA\t*\n\
             r2\t0\tc\t3\t60\t{cigar}\t*\t0\t0\tACGTTGCAACGGTCATTGCA\t*\n"
        );
        put(p, "d.sam", &sam);
        ok(p, &["view", "--no-PG", "-b", "-o", "d.bam", "d.sam"]);
        ok(p, &["index", "d.bam"]);
        let rows = |args: &[&str]| -> Vec<usize> {
            let o = ok(
                p,
                &[&["consensus", "-f", "pileup", "-m", "simple", "-a"], args].concat(),
            );
            o.lines()
                .map(|l| {
                    l.split('\t')
                        .nth(1)
                        .expect("column")
                        .parse()
                        .expect("number")
                })
                .collect()
        };
        assert_eq!(rows(&["d.bam"]), (1..=len).collect::<Vec<_>>(), "{cigar}");
        assert_eq!(
            rows(&["-r", "c:5-20", "d.bam"]),
            (5..=20).collect::<Vec<_>>(),
            "{cigar}"
        );
        assert_eq!(
            rows(&["--show-del", "yes", "d.bam"]),
            (1..=len).collect::<Vec<_>>(),
            "{cigar}"
        );
    }
}

#[test]
fn consensus_reads_an_md_tag_of_type_h() {
    let t = tmpdir();
    let p = t.path();
    let seq = "ACGTTGCAAC".repeat(5);
    let of = |ty: char| {
        // digits only, so that both types can hold the value
        let sam = format!(
            "@SQ\tSN:c\tLN:60\nr\t0\tc\t1\t20\t50M\t*\t0\t0\t{seq}\t{}\tMD:{ty}:0A0A0A0A0A0A0A0A0A0A40\n",
            "I".repeat(50)
        );
        put(p, "m.sam", &sam);
        ok(p, &["consensus", "-f", "fastq", "m.sam"])
    };
    assert_eq!(of('H'), of('Z'));
}

/// `4M2H1P` at the end of its contig: C makes two soft clips of it and nobody can read the file.
#[test]
fn a_hard_clip_inside_a_clipped_end_stays_one() {
    let t = tmpdir();
    let p = t.path();
    put(
        p,
        "h.sam",
        "@SQ\tSN:c\tLN:100\nr\t0\tc\t99\t30\t4M2H1P\t*\t0\t0\tACGT\tIIII\n\
         s\t0\tc\t98\t30\t4M2H3S\t*\t0\t0\tACGTACG\tIIIIIII\nn\t0\tc\t1\t30\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    for args in [
        &["fixmate", "--no-PG", "-O", "bam", "h.sam", "o.bam"][..],
        &[
            "view", "--no-PG", "-b", "-z", "cigar", "-o", "o.bam", "h.sam",
        ],
    ] {
        ok(p, args);
        let o = ok(p, &["view", "o.bam"]);
        let cigars: Vec<&str> = o.lines().filter_map(|l| l.split('\t').nth(5)).collect();
        assert_eq!(cigars, ["2M2S2H", "3M4S2H", "4M"], "{args:?}");
    }
}

#[test]
fn phase_names_a_read_without_bases() {
    let t = tmpdir();
    let p = t.path();
    let mut sam = "@SQ\tSN:c\tLN:100\n".to_string();
    for i in 0..20 {
        // two sites, two haplotypes
        let s = if i % 2 == 0 {
            "ACGTTGCAACGG"
        } else {
            "ACGATGCTACGG"
        };
        sam += &format!("r{i}\t0\tc\t11\t60\t12M\t*\t0\t0\t{s}\tIIIIIIIIIIII\n");
    }
    put(p, "p.sam", &sam);
    let whole = ok(p, &["phase", "p.sam"]);
    assert!(whole.contains("PS\tc\t"), "{whole}");
    put(
        p,
        "q.sam",
        &(sam + "n\t0\tc\t11\t60\t12M\t*\t0\t0\t*\t*\tXX:Z:text that is no base\n"),
    );
    let (code, _, err) = run(p, &["phase", "q.sam"]);
    assert_eq!(code, 1);
    assert!(
        err.contains("Read n: it has no SEQ (samtools 1.25 takes the bytes behind it"),
        "{err}"
    );
}

#[test]
fn a_cram_names_the_errno_of_a_reference_that_cannot_be_indexed() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    put(p, "uneven.fa", ">c0\nACGT\nAC\nACGTACGT\n>c1\nACGT\n");
    for args in [
        &["view", "--no-PG", "-T", "uneven.fa", "x.cram"][..],
        &[
            "view",
            "--no-PG",
            "-C",
            "-T",
            "uneven.fa",
            "-o",
            "w.cram",
            "x.sam",
        ],
    ] {
        let (code, _, err) = run(p, args);
        assert_eq!(code, 1);
        assert!(
            err.trim_end().ends_with(": Invalid argument"),
            "{args:?}: {err}"
        );
    }
    // only a reference that is the first option becomes EINVAL (hts.c:968)
    let (code, _, err) = run(
        p,
        &[
            "view",
            "--input-fmt-option",
            "decode_md=0",
            "--reference",
            "uneven.fa",
            "x.cram",
        ],
    );
    assert_eq!(code, 1);
    assert!(
        err.trim_end().ends_with(": No such file or directory"),
        "{err}"
    );
    // an index that had to be built leaves the errno of the look for it, for the read that
    // fails later; one that is there does not
    let other = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
    put(
        p,
        "other.fa",
        &format!(">c1\n{other}\n>c2\n{}\n", &other[..30]),
    );
    let args = [
        "addreplacerg",
        "--no-PG",
        "-r",
        "ID:x",
        "-O",
        "sam",
        "--reference",
        "other.fa",
        "x.cram",
    ];
    for want in ["No such file or directory", "Numerical result out of range"] {
        let (code, _, err) = run(p, &args);
        assert_eq!(code, 1);
        assert!(err.trim_end().ends_with(want), "{want}: {err}");
    }
}

/// An index that promises 10^14 bases of a small file.
#[test]
fn a_length_in_an_index_is_no_reason_to_die() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    put(
        p,
        "ref.fa.fai",
        "c1\t100000000000000\t4\t100000000000000\t100000000000001\n",
    );
    let (code, _, err) = run(p, &["faidx", "ref.fa", "c1"]);
    assert_eq!(code, 1, "{err}");
    assert!(err.contains("Failed to fetch sequence in c1"), "{err}");
    let (code, _, err) = run(p, &["mpileup", "-f", "ref.fa", "x.bam"]);
    assert_eq!(code, 1, "{err}");
    assert!(
        err.contains("cannot read the reference sequence \"c1\""),
        "{err}"
    );
}

/// `-1` as the end of a region is 2^64 - 1: the region ends before it starts.
#[test]
fn a_bed_line_with_a_negative_end_holds_no_read() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    put(p, "n.bed", "c1\t16384\t-1\nc1\t0\t3\n");
    assert_eq!(ok(p, &["view", "-c", "-L", "n.bed", "x.bam"]), "1\n");
    assert_eq!(
        ok(p, &["depth", "-b", "n.bed", "x.bam"]),
        "c1\t2\t1\nc1\t3\t1\n"
    );
    assert_eq!(
        ok(p, &["mpileup", "-l", "n.bed", "x.bam"]).lines().count(),
        2
    );
}

#[test]
fn long_rows_of_operators_and_deep_groups_end_no_run() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    let row = |c: &str, n: usize| c.repeat(n) + "1";
    for (e, n) in [
        (row("!", 498), "8"),
        (row("~", 498), "8"),
        (row("!", 20_000), "8"),
        (row("!", 20_001), "0"),
        (row("~", 20_000), "8"),
    ] {
        assert_eq!(
            ok(p, &["view", "-c", "-e", &e, "x.bam"]).trim_end(),
            n,
            "{} {}",
            &e[..1],
            e.len()
        );
    }
    let nested = |n: usize| format!("qname=~\"{}a{}\"", "(".repeat(n), ")".repeat(n));
    assert_eq!(
        ok(p, &["view", "-c", "-e", &nested(2_000), "x.bam"]).trim_end(),
        "2"
    );
    assert_eq!(
        ok(p, &["view", "-c", "-e", &nested(245), "x.bam"]).trim_end(),
        "2"
    );
    // sort runs on the main thread of Linux, with its smaller stack, when no argument is longer
    for (e, n) in [(row("!", 490), 8), (nested(240), 2)] {
        let e = format!("filter={e}");
        assert!(e.len() <= 500);
        let args = [
            "sort",
            "--no-PG",
            "-O",
            "sam",
            "--input-fmt-option",
            &e,
            "x.bam",
        ];
        let reads = ok(p, &args).lines().filter(|l| !l.starts_with('@')).count();
        assert_eq!(reads, n, "sort, {}", &e[..12]);
    }
    for (link, n) in [
        ("1<", 249),
        ("1==", 166),
        ("1&&", 166),
        ("1<", 8_000),
        ("1==", 5_000),
        ("1&&", 5_000),
    ] {
        let e = row(link, n);
        let want = if link == "1<" { "0" } else { "8" };
        assert_eq!(
            ok(p, &["view", "-c", "-e", &e, "x.bam"]).trim_end(),
            want,
            "{link}"
        );
    }
    for e in [
        nested(3_000),
        format!("qname=~\"a{}\"", "{0,1}".repeat(3_000)),
    ] {
        let (code, _, err) = run(p, &["view", "-c", "-e", &e, "x.bam"]);
        assert_eq!(code, 1);
        assert!(err.contains("Memory exhausted"), "{err}");
    }
}

/// `w.bam`, indexed: 200 single reads of 100 bases, one every 500 bases of one contig.
fn windows(p: &Path) {
    let (s, q) = ("ACGTTGCAAC".repeat(10), "I".repeat(100));
    let sam = (0..200).fold("@SQ\tSN:c\tLN:200000\n".to_string(), |a, i| {
        a + &format!("r{i}\t0\tc\t{}\t60\t100M\t*\t0\t0\t{s}\t{q}\n", 1 + i * 500)
    });
    put(p, "w.sam", &sam);
    ok(p, &["view", "--no-PG", "-b", "-o", "w.bam", "w.sam"]);
    ok(p, &["index", "w.bam"]);
}

/// Regions that touch or overlap are one region for `view -P` too.
#[test]
fn view_with_mates_keeps_the_reads_of_merged_regions() {
    let t = tmpdir();
    let p = t.path();
    windows(p);
    put(p, "one.bed", "c\t0\t60000\n");
    put(
        p,
        "touch.bed",
        "c\t0\t20000\nc\t20000\t40000\nc\t40000\t60000\n",
    );
    put(
        p,
        "over.bed",
        "c\t0\t25000\nc\t100\t200\nc\t15000\t45000\nc\t44000\t60000\n",
    );
    let want = ok(p, &["view", "-P", "-L", "one.bed", "w.bam"]);
    assert_eq!(want.lines().count(), 120);
    for bed in ["touch.bed", "over.bed"] {
        assert_eq!(ok(p, &["view", "-P", "-L", bed, "w.bam"]), want, "{bed}");
    }
    let regions = ["c:1-20000", "c:15001-40000", "c:40001-60000"];
    assert_eq!(
        ok(p, &[&["view", "-P", "w.bam"], &regions[..]].concat()),
        want
    );
}

/// A bin number that cannot be: samtools 1.25 leaves the reads of the bin out, exit status 0,
/// or never ends.
#[test]
fn a_damaged_index_is_refused() {
    let t = tmpdir();
    let p = t.path();
    windows(p);
    let bai = std::fs::read(p.join("w.bam.bai")).expect("bai");
    for bit in [16, 30, 31] {
        // magic, n_ref, n_bin, then the first bin
        let mut d = bai.clone();
        let key = u32::from_le_bytes(d[12..16].try_into().expect("4")) ^ (1 << bit);
        d[12..16].copy_from_slice(&key.to_le_bytes());
        std::fs::write(p.join("bad.bai"), d).expect("write");
        for cmd in [
            &["view", "-c"][..],
            &["view", "-c", "-M"],
            &["depth", "-r", "c"],
        ] {
            let args = if cmd[0] == "view" {
                [cmd, &["-X", "w.bam", "bad.bai", "c"]].concat()
            } else {
                [cmd, &["-X", "w.bam", "bad.bai"]].concat()
            };
            let (code, _, err) = run(p, &args);
            assert_eq!(code, 1, "{args:?}: {err}");
            assert!(err.contains("The index is damaged"), "{args:?}: {err}");
        }
    }
    ok(p, &["index", "-c", "w.bam", "w.csi"]);
    let mut csi = Vec::new();
    let z = std::fs::read(p.join("w.csi")).expect("csi");
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&z[..]), &mut csi)
        .expect("inflate");
    assert_eq!(&csi[..4], b"CSI\x01");
    for (levels, good) in [(csi[8], true), (11, false), (255, false)] {
        let mut d = csi.clone();
        d[8] = levels;
        std::fs::write(p.join("l.csi"), d).expect("write");
        let (code, out, err) = run(p, &["view", "-c", "-X", "w.bam", "l.csi", "c:1-1000"]);
        assert_eq!(
            (code, out.trim_end()),
            if good { (0, "2") } else { (1, "") },
            "{levels}: {err}"
        );
    }
}

/// Indexes that look odd and are right: of `index -c` with a `min_shift` that leaves 64 bits
/// behind, and with the 10 levels that `tabix -C -m 3` writes.
#[test]
fn an_unusual_index_is_not_a_damaged_one() {
    let t = tmpdir();
    let p = t.path();
    windows(p);
    for m in ["1", "3", "14", "30", "35", "37", "40", "60", "62"] {
        ok(p, &["index", "-c", "-m", m, "w.bam", "m.csi"]);
        let n = ok(p, &["view", "-c", "-X", "w.bam", "m.csi", "c:1001-1600"]);
        assert_eq!(n, "2\n", "-m {m}");
        assert_eq!(
            ok(p, &["view", "-c", "-X", "w.bam", "m.csi", "c"]),
            "200\n",
            "-m {m}"
        );
    }
    // 10 levels over bins of 8 bases: the reads of a level lie in bins (8^l - 1) / 7 + place
    let z = std::fs::read(p.join("w.bam")).expect("bam");
    let mut raw = Vec::new();
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&z[..]), &mut raw)
        .expect("inflate");
    ok(p, &["index", "-c", "-m", "3", "w.bam", "m.csi"]);
    let z = std::fs::read(p.join("m.csi")).expect("csi");
    let mut csi = Vec::new();
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&z[..]), &mut csi)
        .expect("inflate");
    let u32_at = |o: usize| u32::from_le_bytes(csi[o..o + 4].try_into().expect("4"));
    let levels = u32_at(8);
    assert!(levels < 10);
    let first = |l: u32| ((1u64 << (3 * l)) - 1) / 7;
    let mut deep = csi.clone();
    deep[8] = 10;
    let mut at = 16 + u32_at(12) as usize + 8;
    let bins = u32_at(at - 4);
    for _ in 0..bins {
        let (key, chunks) = (u64::from(u32_at(at)), u32_at(at + 12) as usize);
        // the same width of a bin lies `10 - levels` levels deeper; the bin of the counts is 1
        let new = if key == first(levels + 1) + 1 {
            1
        } else {
            let l = (0..=levels)
                .rev()
                .find(|l| key >= first(*l))
                .expect("a level");
            key - first(l) + first(l + 10 - levels)
        };
        deep[at..at + 4].copy_from_slice(&(new as u32).to_le_bytes());
        at += 16 + 16 * chunks;
    }
    std::fs::write(p.join("deep.csi"), deep).expect("write");
    let n = ok(p, &["view", "-c", "-X", "w.bam", "deep.csi", "c:1001-1600"]);
    assert_eq!(n, "2\n");
}

/// A region near the start of a file that comes through a pipe: no seek of the system is
/// needed for bytes that are already here.
#[test]
fn a_region_of_a_piped_file() {
    let t = tmpdir();
    let p = t.path();
    windows(p);
    bam_and_cram(p);
    let exe = env!("CARGO_BIN_EXE_OpaqsRustySamtools");
    // one of about 100 KB: the last contig, then the first one again
    let mut x = 20_261_223u64;
    let mut any = |n: u64| {
        x = x
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (x >> 33) % n
    };
    let mut sam = (1..=3)
        .map(|c| format!("@SQ\tSN:c{c}\tLN:100000\n"))
        .collect::<String>();
    for i in 0..1_500 {
        let s: String = (0..60).map(|_| b"ACGT"[any(4) as usize] as char).collect();
        let q: String = (0..60).map(|_| (b'+' + any(30) as u8) as char).collect();
        sam += &format!(
            "r{i}\t0\tc{}\t{}\t60\t60M\t*\t0\t0\t{s}\t{q}\n",
            1 + i / 500,
            1 + i % 500 * 99
        );
    }
    put(p, "p.sam", &sam);
    ok(p, &["view", "--no-PG", "-b", "-o", "p.bam", "p.sam"]);
    ok(p, &["index", "p.bam"]);
    let len = std::fs::metadata(p.join("p.bam")).expect("p.bam").len();
    assert!((90_000..128_000).contains(&len), "{len}");
    for (file, index, reg, want) in [
        ("w.bam", "w.bam.bai", "c", "200"),
        ("w.bam", "w.bam.bai", "c:1001-1600", "2"),
        ("x.cram", "x.cram.crai", "c1", "5"),
        ("p.bam", "p.bam.bai", "c3:1-1000", "11"),
        ("p.bam", "p.bam.bai", "c1:1-1000", "11"),
    ] {
        let bytes = std::fs::read(p.join(file)).expect("file");
        let mut to = Command::new(exe)
            .args(["view", "-c", "-T", "ref.fa", "-X", "-", index, reg])
            .current_dir(p)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("view");
        let mut pipe = to.stdin.take().expect("stdin");
        let feed = std::thread::spawn(move || {
            let _ = std::io::Write::write_all(&mut pipe, &bytes);
        });
        let o = to.wait_with_output().expect("wait");
        let _ = feed.join();
        let err = String::from_utf8_lossy(&o.stderr).into_owned();
        assert_eq!(
            String::from_utf8_lossy(&o.stdout).trim_end(),
            want,
            "{file} {reg}: {err}"
        );
        assert_eq!(o.status.code(), Some(0), "{file} {reg}: {err}");
    }
}

/// An operation of no bases behind the last base: C writes a slice that nobody can read.
#[test]
fn a_cram_holds_a_read_that_ends_in_an_empty_operation() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    let c1 = "ACGTTGCAACGGTCATTGCAGGTACCATTGACCGTAAGCT";
    let of = |cigars: &[&str]| {
        cigars
            .iter()
            .enumerate()
            .fold("@SQ\tSN:c1\tLN:40\n".to_string(), |a, (i, c)| {
                a + &format!(
                    "r{i}\t0\tc1\t1\t60\t{c}\t*\t0\t0\t{}\tIIIIIIIIII\n",
                    &c1[..10]
                )
            })
    };
    put(
        p,
        "e.sam",
        &of(&[
            "10M0I", "10M", "10M0S", "10M0I5H", "10M2D0I", "0S10M", "4M0I6M",
        ]),
    );
    for opt in [
        "cram",
        "cram,version=2.1",
        "cram,no_ref=1",
        "cram,embed_ref=2",
    ] {
        ok(
            p,
            &[
                "view", "--no-PG", "-O", opt, "-T", "ref.fa", "-o", "e.cram", "e.sam",
            ],
        );
        let o = ok(p, &["view", "-T", "ref.fa", "e.cram"]);
        let got: Vec<&str> = o.lines().filter_map(|l| l.split('\t').nth(5)).collect();
        assert_eq!(got[..5], ["10M", "10M", "10M", "10M5H", "10M2D"], "{opt}");
        assert_eq!(got.len(), 7, "{opt}");
    }
    // reads without a sequence, with a good one behind them
    let bare = of(&["10M0I", "10M0S", "10M0I5H", "10M2D0I"])
        .replace(&format!("{}\tIIIIIIIIII", &c1[..10]), "*\t*");
    put(
        p,
        "e.sam",
        &(bare
            + &format!(
                "z\t0\tc1\t9\t60\t10M\t*\t0\t0\t{}\tIIIIIIIIII\n",
                &c1[8..18]
            )),
    );
    for opt in [
        "cram",
        "cram,version=2.1",
        "cram,no_ref=1",
        "cram,embed_ref=2",
    ] {
        ok(
            p,
            &[
                "view", "--no-PG", "-O", opt, "-T", "ref.fa", "-o", "e.cram", "e.sam",
            ],
        );
        let o = ok(p, &["view", "-T", "ref.fa", "e.cram"]);
        let got: Vec<&str> = o.lines().filter_map(|l| l.split('\t').nth(5)).collect();
        assert_eq!(got, ["10M", "10M", "10M5H", "10M2D", "10M"], "{opt}");
    }
}

/// `view -c` counts the reads `view` writes, whatever chooses them, in a BAM with many records
/// to a block, in a CRAM and in SAM. (The records of the first are counted without being copied
/// when nothing looks at them; the second is asked only for the fields that are looked at.)
#[test]
fn a_count_is_the_number_of_reads_written() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    let sam = std::fs::read_to_string(p.join("x.sam")).expect("read");
    let (head, reads): (Vec<&str>, Vec<&str>) = sam.lines().partition(|l| l.starts_with('@'));
    let mut all = head.join("\n") + "\n@RG\tID:g\tLB:l\n@RG\tID:h\tLB:m\n";
    for r in &reads {
        for i in 0..30 {
            let rg = ["", "\tRG:Z:g", "\tRG:Z:h"][i % 3];
            let cut = if i % 5 == 0 {
                r.replace("10M\t", "6M4S\t")
            } else {
                (*r).to_string()
            };
            let cut = cut.replace(
                "\tNM:i:0\tMD:Z:10",
                if i % 5 == 0 { "" } else { "\tNM:i:0\tMD:Z:10" },
            );
            all += &format!("n{i}{cut}{rg}\n");
        }
    }
    put(p, "m.sam", &all);
    put(p, "names", "n3a\nn7u\n");
    put(p, "groups", "g\n");
    put(p, "values", "5\n");
    put(p, "part.bed", "c1\t0\t9\n");
    ok(p, &["view", "--no-PG", "-b", "-o", "m.bam", "m.sam"]);
    ok(
        p,
        &[
            "view", "--no-PG", "-C", "-T", "ref.fa", "-o", "m.cram", "m.sam",
        ],
    );
    let mut some = 0;
    for o in [
        &[][..],
        &["-f", "1"],
        &["-F", "4"],
        &["-G", "77"],
        &["--rf", "20"],
        &["-q", "55"],
        &["-m", "10"],
        &["-m", "11"],
        &["-n"],
        &["-n", "-q", "55"],
        &["-r", "g"],
        &["-R", "groups"],
        &["-R", "^groups"],
        &["-l", "m"],
        &["-N", "names"],
        &["-N", "^names"],
        &["-d", "XX"],
        &["-d", "XX:6"],
        &["-D", "XX:values"],
        &["-d", "RG:h"],
        &["-d", "NM:1"],
        &["-d", "MD:0T9"],
        &["-L", "part.bed"],
        &["-s", "7.5"],
        // (without a seed it is taken from the text of the header, and a CRAM has `M5` tags there)
        &["--subsample", "0.3", "--subsample-seed", "5"],
        &["-e", "mapq>50 && [XX]==5"],
        &["-e", "[NM]>=1"],
        &["-B"],
        &["-z", "on"],
    ] {
        let count = |f: &str, c: bool| {
            let mut a = vec!["view"];
            a.extend_from_slice(o);
            a.extend(c.then_some("-c"));
            a.push(f);
            let out = ok(p, &a);
            if c {
                out.trim_end().parse().expect("a number")
            } else {
                out.lines().count()
            }
        };
        let want = count("m.sam", false);
        for f in ["m.sam", "m.bam", "m.cram"] {
            assert_eq!(count(f, true), want, "view -c {o:?} {f}");
            assert_eq!(count(f, false), want, "view {o:?} {f}");
        }
        some += usize::from(want > 0 && want < 240);
    }
    assert!(
        some > 20,
        "too few options choose some of the reads: {some}"
    );
}

/// Runs that must end with 1 and say `why`.
fn refused(p: &Path, runs: &[&[&str]], why: &str) {
    for args in runs {
        let (code, _, err) = run(p, args);
        assert_eq!(code, 1, "{args:?}: {err}");
        assert!(err.contains(why), "{args:?}: {err}");
    }
}

/// A read that cannot be judged ends the run in a region as it does in a whole file: C leaves
/// the region, prints what it has and ends with 0.
#[test]
fn an_error_in_a_region_is_an_error() {
    let t = tmpdir();
    let p = t.path();
    let line = |n: &str, c: &str, pos: u32, tag: &str| {
        format!("{n}\t0\t{c}\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\tXX:{tag}\n")
    };
    let sam = "@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n".to_string()
        + &line("r1", "c1", 5, "i:7")
        + &line("r2", "c1", 9, "Z:abc")
        + &line("r3", "c1", 12, "i:7")
        + &line("r4", "c2", 5, "i:7");
    put(p, "b.sam", &sam);
    put(p, "b.bed", "c1\t0\t90\nc2\t0\t90\n");
    ok(p, &["view", "--no-PG", "-b", "-o", "b.bam", "b.sam"]);
    ok(p, &["index", "b.bam"]);
    let bad = "[XX]*2>0";
    refused(
        p,
        &[
            &["view", "-e", bad, "b.bam"],
            &["view", "-e", bad, "b.bam", "c1"],
            &["view", "-e", bad, "b.bam", "c1", "c2"],
            &["view", "-e", bad, "-M", "b.bam", "c1", "c2"],
            &["view", "-e", bad, "-M", "-L", "b.bed", "b.bam"],
            &["view", "-e", bad, "-L", "b.bed", "b.bam", "c1"],
        ],
        "error reading file \"b.bam\"",
    );
    for e in ["mapqq>20", "qname=~\"(r)\\1\"", bad] {
        let (code, out, err) = run(p, &["view", "-c", "-e", e, "b.bam", "c1"]);
        assert_eq!((code, out.as_str()), (1, ""), "{e}: {err}");
        assert!(err.contains("error reading file \"b.bam\""), "{e}: {err}");
    }
    assert_eq!(
        ok(p, &["view", "-c", "-e", "[XX]==7", "b.bam", "c1", "c2"]),
        "3\n"
    );
    // a tag of a type that does not exist, in the second record of four
    let bytes = std::fs::read(p.join("b.bam")).expect("read");
    let mut raw = Vec::new();
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&bytes[..]), &mut raw)
        .expect("bam");
    let at = raw
        .windows(6)
        .position(|w| w == b"XXZabc")
        .expect("the tag");
    raw[at + 2] = b'?';
    let mut z = opaqs_hts::bgzfio::BgzfWriter::new(
        Box::new(std::fs::File::create(p.join("d.bam")).expect("create")),
        -1,
    );
    z.write(&raw).expect("bgzf");
    z.close().expect("close");
    ok(p, &["index", "d.bam"]);
    refused(
        p,
        &[
            &["view", "-x", "YY", "d.bam"],
            &["view", "-x", "YY", "d.bam", "c1:1-90", "c2"],
            &["view", "--keep-tag", "XX", "-M", "d.bam", "c1", "c2"],
        ],
        "error reading file \"d.bam\"",
    );
}

/// Of two outputs in one file one is lost, and two streams in one pipe are none.
#[test]
fn view_refuses_outputs_that_destroy_each_other() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    let same = "are the same file (samtools 1.25";
    refused(
        p,
        &[
            &[
                "view",
                "-h",
                "-o",
                "o.sam",
                "--save-counts",
                "o.sam",
                "x.bam",
            ],
            &[
                "view",
                "-h",
                "-o",
                "o.sam",
                "--save-counts",
                "./o.sam",
                "x.bam",
            ],
            &[
                "view",
                "-b",
                "-o",
                "o.bam",
                "-f",
                "16",
                "-U",
                "u.bam",
                "--save-counts",
                "u.bam",
                "x.bam",
            ],
            &[
                "view",
                "-c",
                "-o",
                "o.txt",
                "--save-counts",
                "o.txt",
                "x.bam",
            ],
            &[
                "view",
                "-b",
                "--write-index",
                "-o",
                "o.bam##idx##o.bam",
                "x.bam",
            ],
            &[
                "view",
                "-b",
                "--write-index",
                "-o",
                "o.bam",
                "--save-counts",
                "o.bam.csi",
                "x.bam",
            ],
            &[
                "view",
                "-b",
                "--write-index",
                "-o",
                "o.bam##idx##i",
                "-U",
                "u.bam##idx##i",
                "x.bam",
            ],
            &[
                "view",
                "-b",
                "--write-index",
                "-o",
                "o.bam##idx##u.bam",
                "-U",
                "u.bam",
                "x.bam",
            ],
        ],
        same,
    );
    let pipe = "both written to standard output";
    refused(
        p,
        &[
            &["view", "-b", "--save-counts", "-", "x.bam"],
            &["view", "--save-counts", "-", "-o", "-", "x.bam"],
            &[
                "view",
                "-o",
                "o.sam",
                "-U",
                "-",
                "--save-counts",
                "-",
                "x.bam",
            ],
            &["view", "-b", "-U", "-", "-f", "16", "x.bam"],
            &["view", "-h", "-U", "-", "-f", "16", "x.bam"],
            // (also without a header: beyond a few kilobytes samtools 1.25 cuts lines and
            // compressed blocks into each other and ends with 0, seen on 2026-12-28)
            &["view", "-U", "-", "-f", "16", "x.bam"],
            &["view", "-O", "sam.gz", "-U", "-", "-f", "16", "x.bam"],
            &["view", "-o", "-", "-U", "-", "x.bam"],
        ],
        pipe,
    );
    // nothing is lost here
    ok(p, &["view", "-c", "--save-counts", "-", "x.bam"]);
    ok(
        p,
        &[
            "view",
            "-b",
            "--write-index",
            "-o",
            "o.bam",
            "-U",
            "u.bam",
            "--save-counts",
            "c.json",
            "x.bam",
        ],
    );
    let o = ok(p, &["view", "-U", "-", "-o", "s.sam", "-f", "16", "x.bam"]);
    let s = std::fs::read_to_string(p.join("s.sam")).expect("s.sam");
    assert_eq!(o.lines().count() + s.lines().count(), 8);
    if cfg!(windows) {
        ok(
            p,
            &[
                "view",
                "-b",
                "-o",
                "NUL",
                "-U",
                "NUL",
                "--save-counts",
                "NUL",
                "x.bam",
            ],
        );
        ok(
            p,
            &[
                "view",
                "-b",
                "--write-index",
                "-o",
                "NUL",
                "-U",
                "NUL",
                "x.bam",
            ],
        );
    }
}

/// `gzip` of `text`, as one member.
fn gz(text: &str) -> Vec<u8> {
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut e, text.as_bytes()).expect("gz");
    e.finish().expect("gz")
}

/// `name`: `text` compressed and whole; `cut-name` ends early, `bad-name` has another checksum.
fn damaged(p: &Path, name: &str, text: &str) {
    let mut z = gz(text);
    std::fs::write(p.join(name), &z).expect("write");
    std::fs::write(p.join(format!("cut-{name}")), &z[..z.len() * 3 / 5]).expect("write");
    let n = z.len();
    z[n - 6] ^= 1;
    std::fs::write(p.join(format!("bad-{name}")), &z).expect("write");
}

/// Contigs of a cut or damaged file are not a shorter genome.
#[test]
fn dict_of_a_damaged_file_is_no_dictionary() {
    let t = tmpdir();
    let p = t.path();
    let base = |i: usize| b"ACGT"[(i * 7 + i / 3) % 4] as char;
    let fa: String = (1..=5)
        .map(|c| {
            let s: String = (0..12_000).map(|i| base(i * c + c)).collect();
            format!(">c{c}\n{s}\n")
        })
        .collect();
    damaged(p, "a.fa.gz", &fa);
    put(p, "a.fa", &fa);
    assert_eq!(
        ok(p, &["dict", "-u", "x", "a.fa.gz"]),
        ok(p, &["dict", "-u", "x", "a.fa"])
    );
    // several members, as bgzip writes them
    let two = [gz(&fa[..30_000]), gz(&fa[30_000..])].concat();
    std::fs::write(p.join("two.fa.gz"), two).expect("write");
    assert_eq!(ok(p, &["dict", "-u", "x", "two.fa.gz"]).lines().count(), 6);
    put(p, "q.fq", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nII\n");
    put(p, "whole.fq", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n");
    assert_eq!(ok(p, &["dict", "-u", "x", "whole.fq"]).lines().count(), 3);
    refused(
        p,
        &[
            &["dict", "-u", "x", "cut-a.fa.gz"],
            &["dict", "-u", "x", "-o", "o.dict", "bad-a.fa.gz"],
            &["dict", "-u", "x", "q.fq"],
            &["dict", "-u", "x", "."],
        ],
        "samtools dict: Error reading",
    );
    let (_, out, _) = run(p, &["dict", "-u", "x", "cut-a.fa.gz"]);
    assert!(
        out.lines().skip(1).all(|l| l.contains("\tLN:12000\t")),
        "{out}"
    );
}

/// Regions behind the damage of a compressed list are not "no regions".
#[test]
fn a_damaged_list_of_regions_is_refused() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    let bed: String = (0..4_000)
        .map(|i| format!("c1\t{}\t{}\n", i * 7 % 30, 31 + i % 9))
        .collect();
    damaged(p, "l.bed.gz", &bed);
    let sites: String = (0..4_000)
        .map(|i| format!("c1\t{}\n", 1 + i * 7 % 40))
        .collect();
    damaged(p, "s.gz", &sites);
    std::fs::create_dir(p.join("folder")).expect("dir");
    for (list, code) in [
        ("l.bed.gz", 0),
        ("cut-l.bed.gz", 1),
        ("bad-l.bed.gz", 1),
        ("folder", 1),
    ] {
        for args in [
            &["view", "-c", "-L", list, "x.bam"][..],
            &["depth", "-b", list, "x.bam"],
            &["mpileup", "-l", list, "x.bam"],
            &["consensus", "--regions-file", list, "x.bam"],
            &["merge", "-f", "-L", list, "-o", "m.bam", "x.bam", "x.bam"],
        ] {
            let (c, _, err) = run(p, args);
            assert_eq!(c, code, "{args:?}: {err}");
            assert!(code == 0 || !err.is_empty(), "{args:?}: no message");
        }
        let (c, _, err) = run(p, &["bedcov", list, "x.bam"]);
        assert_eq!(c, 2 * code, "{list}: {err}");
        assert_eq!(
            err.contains("error reading BED file"),
            code == 1,
            "{list}: {err}"
        );
    }
    for (list, code) in [("s.gz", 0), ("cut-s.gz", 1), ("bad-s.gz", 1)] {
        let (c, _, err) = run(p, &["phase", "-l", list, "x.bam"]);
        assert_eq!(c, code, "{list}: {err}");
        assert_eq!(err.contains("Failed to read"), code == 1, "{list}: {err}");
    }
}

/// A block that is cut short makes everything behind it unreadable, the files after it too.
#[test]
fn a_cut_bam_is_not_copied_into_a_good_one() {
    let t = tmpdir();
    let p = t.path();
    windows(p);
    bam_and_cram(p);
    ok(p, &["view", "--no-PG", "-H", "-o", "h.sam", "w.bam"]);
    let whole = std::fs::read(p.join("w.bam")).expect("read");
    let n = whole.len();
    // without its last 28 bytes a BAM is whole (C warns, and so does the port)
    std::fs::write(p.join("noeof.bam"), &whole[..n - 28]).expect("write");
    for args in [
        &["cat", "--no-PG", "-o", "o.bam", "noeof.bam", "w.bam"][..],
        &["cat", "--no-PG", "-o", "o.bam", "w.bam", "noeof.bam"],
    ] {
        ok(p, args);
        assert_eq!(ok(p, &["view", "-c", "o.bam"]), "400\n", "{args:?}");
    }
    ok(p, &["reheader", "-P", "h.sam", "noeof.bam"]);
    for cut in [1, 12, 27, 29, 28 + 40, n / 3] {
        std::fs::write(p.join("cut.bam"), &whole[..n - cut]).expect("write");
        refused(
            p,
            &[
                &["cat", "--no-PG", "-o", "o.bam", "cut.bam", "w.bam"],
                &["cat", "--no-PG", "-o", "o.bam", "w.bam", "cut.bam"],
                &["reheader", "-P", "h.sam", "cut.bam"],
            ],
            "is damaged: a BGZF block after its header is cut short",
        );
    }
    std::fs::write(
        p.join("cut.bam"),
        [&whole[..n - 28], &b"no block at all, but text"[..]].concat(),
    )
    .expect("write");
    refused(
        p,
        &[&["cat", "-o", "o.bam", "cut.bam", "w.bam"]],
        "is damaged",
    );
    // 28 bytes that say how long they are and are no block
    let mut d = whole.clone();
    d[n - 28] ^= 1;
    std::fs::write(p.join("cut.bam"), d).expect("write");
    refused(
        p,
        &[&["cat", "-o", "o.bam", "cut.bam", "w.bam"]],
        "is damaged",
    );
}

/// The report of a long read leaves in pieces: every line is there, once and in order, on
/// standard output and in the file of a read group.
#[test]
fn the_report_of_a_long_read_is_whole() {
    let t = tmpdir();
    let p = t.path();
    let n = 3_000;
    let seq: String = (0..n)
        .map(|i| b"ACGT"[(i * 7 + i / 5) % 4] as char)
        .collect();
    let sam = format!(
        "@SQ\tSN:c\tLN:9000\n@RG\tID:g\nr\t0\tc\t1\t60\t{n}M\t*\t0\t0\t{seq}\t{}\tRG:Z:g\n",
        "I".repeat(n)
    );
    put(p, "l.sam", &sam);
    let all = ok(p, &["stats", "-S", "RG", "l.sam"]);
    let group = std::fs::read_to_string(p.join("l.sam_g.bamstat")).expect("the group's file");
    assert!(all.len() > 200_000, "{}", all.len());
    let rows = |o: &str, name: &str| -> Vec<String> {
        let head = format!("{name}\t");
        o.lines()
            .filter(|l| l.starts_with(&head))
            .map(str::to_string)
            .collect()
    };
    for name in ["FFQ", "GCC", "GCT", "FBC"] {
        let a = rows(&all, name);
        assert_eq!(a.len(), n, "{name}");
        for (i, l) in a.iter().enumerate() {
            assert!(
                l.starts_with(&format!("{name}\t{}\t", i + 1)),
                "{name} {i}: {l}"
            );
        }
        assert_eq!(rows(&group, name), a, "{name}");
    }
    assert_eq!(rows(&all, "RL"), ["RL\t3000\t1"]);
    assert_eq!(all.lines().count(), group.lines().count());
}

/// The index takes no place of the sequences it is made from, nor the other index's.
#[test]
fn an_index_never_replaces_its_fasta() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    put(p, "r.fq", "@r1\nACGT\n+\nIIII\n");
    let fa = std::fs::read(p.join("ref.fa")).expect("read");
    let mut z = opaqs_hts::bgzfio::BgzfWriter::new(
        Box::new(std::fs::File::create(p.join("z.fa.gz")).expect("create")),
        -1,
    );
    z.write(&fa).expect("bgzf");
    z.close().expect("close");
    let zipped = std::fs::read(p.join("z.fa.gz")).expect("read");
    let same = "is the same file as the input";
    refused(
        p,
        &[
            &["faidx", "-o", "ref.fa", "ref.fa"],
            &["faidx", "--fai-idx", "./ref.fa", "ref.fa"],
            &["faidx", "--gzi-idx", "z.fa.gz", "z.fa.gz"],
            &["faidx", "--fai-idx", "z.fa.gz", "z.fa.gz"],
            &["faidx", "--fai-idx", "z.fa.gz", "z.fa.gz", "c1:1-5"],
            &["fqidx", "-o", "r.fq", "r.fq"],
        ],
        same,
    );
    refused(
        p,
        &[&["faidx", "--fai-idx", "i", "--gzi-idx", "i", "z.fa.gz"]],
        "are the same file",
    );
    assert_eq!(std::fs::read(p.join("ref.fa")).expect("read"), fa);
    assert_eq!(std::fs::read(p.join("z.fa.gz")).expect("read"), zipped);
    ok(p, &["faidx", "--fai-idx", "i", "--gzi-idx", "j", "z.fa.gz"]);
    let q = ok(
        p,
        &[
            "faidx",
            "--fai-idx",
            "i",
            "--gzi-idx",
            "j",
            "z.fa.gz",
            "c1:1-5",
        ],
    );
    assert_eq!(q, ">c1:1-5\nACGTT\n");
}

/// A contig the index of the reference names and the file no longer holds is not an unknown one.
#[test]
fn a_reference_cut_short_is_refused() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    ok(p, &["faidx", "ref.fa"]);
    let fa = std::fs::read_to_string(p.join("ref.fa")).expect("read");
    put(p, "ref.fa", &fa[..50]);
    for args in [
        &["mpileup", "-f", "ref.fa", "x.bam"][..],
        &["mpileup", "-B", "-aa", "-f", "ref.fa", "x.bam"],
        &["calmd", "x.bam", "ref.fa"],
        &["targetcut", "-f", "ref.fa", "x.bam"],
        &["consensus", "-T", "ref.fa", "x.bam"],
    ] {
        let (code, _, err) = run(p, args);
        assert_eq!(code, 1, "{args:?}: {err}");
        assert!(err.contains("Failed to retrieve block"), "{args:?}: {err}");
        assert!(
            !err.contains("x.bam"),
            "the reads are not to blame, {args:?}: {err}"
        );
    }
    // a contig the index does not name stays an absent reference, as in samtools
    let one: String = fa.lines().take(2).fold(String::new(), |a, l| a + l + "\n");
    put(p, "one.fa", &one);
    ok(p, &["mpileup", "-f", "one.fa", "x.bam"]);
    let o = ok(p, &["calmd", "x.bam", "one.fa"]);
    assert_eq!(o.lines().filter(|l| l.starts_with("e\t")).count(), 1);
}

/// `embed_ref=2` after two failed builds (an unsorted slice, then one of two reads far apart):
/// samtools 1.25 packs the reads that follow into a slice of several contigs, compares them
/// with a reference the file does not hold, and ends with status 0; each base that agreed comes
/// back as `=`, and MD and NM are gone (gate round of 2026-12-27, ledger D17 (v)).
#[test]
fn embed_ref_2_after_failed_builds_keeps_the_bases() {
    let t = tmpdir();
    let p = t.path();
    let base = |i: usize| b"ACGT"[(i * 7 + i / 3 + i / 11) % 4] as char;
    let seq = |from: usize, n: usize| (from..from + n).map(base).collect::<String>();
    let mut fa = String::new();
    for (n, len) in [("c1", 3000), ("c2", 33000), ("c3", 3000)] {
        fa += &format!(">{n}\n{}\n", seq(0, len));
    }
    put(p, "ref.fa", &fa);
    let read = |name: &str, contig: &str, pos: usize| {
        format!(
            "{name}\t0\t{contig}\t{pos}\t30\t20M\t*\t0\t0\t{}\t{}\tMD:Z:20\tNM:i:0\n",
            seq(pos - 1, 20),
            "I".repeat(20)
        )
    };
    let head = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:3000\n@SQ\tSN:c2\tLN:33000\n@SQ\tSN:c3\tLN:3000\n";
    let reads = [
        read("u1", "c3", 414),
        read("u2", "c3", 20),
        read("far1", "c2", 2182),
        read("far2", "c2", 32000),
        read("lost1", "c3", 90),
        read("lost2", "c1", 100),
        read("lost3", "c1", 110),
        read("lost4", "c2", 500),
    ]
    .concat();
    put(p, "x.sam", &format!("{head}{reads}"));
    for v in ["2.1", "3.0", "3.1"] {
        let fmt = format!("cram,version={v},embed_ref=2");
        let args = [
            "view", "--no-PG", "-T", "ref.fa", "-O", &fmt, "-o", "x.cram", "x.sam",
        ];
        let (code, _, err) = run(p, &args);
        assert_eq!(code, 0, "{err}");
        assert_eq!(err.matches("Failed to build reference").count(), 2, "{err}");
        let told = "] Read \"lost1\" is compared with a reference the file would not hold: ";
        assert_eq!(err.matches(told).count(), 1, "{err}");
        assert_eq!(ok(p, &["view", "x.cram"]), reads, "{v}");
        assert_eq!(ok(p, &["view", "-T", "ref.fa", "x.cram"]), reads, "{v}");
    }
}

/// `view -q x` and `-m x`: samtools 1.25 says that this is no number, writes nothing and ends
/// with status 0, so that whoever reads the output takes it for a file without such reads.
#[test]
fn view_with_a_number_that_is_none_ends_with_1() {
    let t = tmpdir();
    let p = t.path();
    bam_and_cram(p);
    for (o, what) in [("-q", "min_mapQ"), ("-m", "min_qlen")] {
        let (code, out, err) = run(p, &["view", o, "x", "x.bam"]);
        assert_eq!((code, out.as_str()), (1, ""), "{o}");
        assert_eq!(err, format!("samtools view: Incorrect {what} \"x\"\n"));
        assert_eq!(run(p, &["view", o, "5", "x.bam"]).0, 0, "{o}");
    }
}
