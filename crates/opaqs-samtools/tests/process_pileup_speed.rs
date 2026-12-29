//! The built EXE on inputs that lie at the borders of the quick ways through the pileup, the
//! consensus and the mismatch text. What is expected here is what samtools 1.25 prints.
use std::path::Path;
use std::process::{Command, Stdio};

fn run(dir: &Path, args: &[&str]) -> String {
    let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(dir)
        .stdin(Stdio::null())
        .output()
        .expect("run");
    assert!(o.status.success(), "{args:?}");
    String::from_utf8(o.stdout).expect("text")
}

/// The digits 0 to 3 in a reference are `A C G T` to htslib (`seq_nt16_table`); `calmd` and
/// `mpileup` took them for `N` before 2026-12-23.
#[test]
fn digits_in_a_reference_are_bases() {
    let d = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp");
    let p = d.path();
    std::fs::write(p.join("r.fa"), ">c1\nACGT01230123NNACGT\n").expect("r.fa");
    let read = "ACGTACGTACGTNNACGT";
    let line = format!(
        "@SQ\tSN:c1\tLN:18\nr1\t0\tc1\t1\t60\t18M\t*\t0\t0\t{read}\t{}\n",
        "I".repeat(18)
    );
    std::fs::write(p.join("r.sam"), line).expect("r.sam");
    let md = run(p, &["calmd", "--no-PG", "r.sam", "r.fa"]);
    let last = md.lines().last().expect("a record");
    assert!(last.ends_with("\tNM:i:2\tMD:Z:12N0N4"), "{last}");
    for baq in [&["-B"][..], &[]] {
        let mut args = vec!["mpileup", "-f", "r.fa"];
        args.extend_from_slice(baq);
        args.push("r.sam");
        let text = run(p, &args);
        let column = |n: usize| -> String {
            text.lines()
                .map(|l| l.split('\t').nth(n).expect("a column"))
                .collect()
        };
        assert_eq!(column(2), "ACGT01230123NNACGT");
        assert_eq!(column(4), format!("^]{}$", ".".repeat(18)));
    }
}

/// A read whose match ends with the read, whose insertions and deletions touch, and one that
/// starts where it ends: every column of the simple steps and of the literal ones beside them.
#[test]
fn consensus_goes_through_every_operation() {
    let d = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("r.sam"),
        "@SQ\tSN:c1\tLN:30\n\
         r1\t0\tc1\t1\t60\t4M2I3M2D3M\t*\t0\t0\tACGTGGACGTAC\tIIIIIIIIIIII\n\
         r2\t16\tc1\t3\t60\t2S6M1I2M\t*\t0\t0\tTTGTACGTGAC\tIIIIIIIIIII\n\
         r3\t0\tc1\t13\t60\t1M\t*\t0\t0\tC\t5\n",
    )
    .expect("r.sam");
    let text = run(p, &["consensus", "-f", "pileup", "r.sam"]);
    let mut got = String::new();
    for l in text.lines() {
        let c: Vec<&str> = l.split('\t').collect();
        got += &[&format!("{}.{}", c[1], c[2]), c[6], c[7]].join(" ");
        got.push('\n');
    }
    let want = "\
1.0 A I\n2.0 C I\n3.0 Gg II\n4.0 Tt II\n4.1 G# II\n4.2 G# II\n5.0 Aa II\n6.0 Cc II\n7.0 Gg II\n\
8.0 *t II\n8.1 *g II\n9.0 *a II\n10.0 Tc II\n11.0 A I\n12.0 C I\n13.0 C 5\n";
    assert_eq!(got, want);
}
