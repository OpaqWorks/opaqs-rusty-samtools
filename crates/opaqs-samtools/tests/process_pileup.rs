//! Behaviour that the differential fuzz can only map, pinned in-process: the
//! deviations of the ledger (D4, D5, D17 as proposed) and the C quirks that are copied.
#![allow(
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::many_single_char_names
)]

use std::path::Path;

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn run(args: &[&str]) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().map(|s| (*s).to_string()));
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

fn s(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

const H: &str = "@SQ\tSN:c1\tLN:100
@SQ\tSN:c2\tLN:100
";

fn write(dir: &Path, name: &str, body: &str) -> String {
    let p = dir.join(name);
    std::fs::write(&p, body).expect("write");
    p.to_string_lossy().into_owned()
}

/// The same refusal for the smallest step back, one base before the previous start (a read
/// that starts AT the previous start is in order and counted). Added by the mutation spot
/// check of the phase 4 close: `pos + 1 < prev_pos` had passed every test.
#[test]
fn depth_refuses_a_read_one_base_before_the_previous_one() {
    let t = tempfile::tempdir().expect("tmp");
    let reads = |second_pos: u32| {
        format!(
            "{H}r1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n\
             r2\t0\tc1\t{second_pos}\t60\t20M\t*\t0\t0\t{}\t{}\n",
            "A".repeat(20),
            "I".repeat(20)
        )
    };
    let f = write(t.path(), "back1.sam", &reads(49));
    let r = run(&["depth", &f]);
    assert_eq!(
        (r.code, s(&r.out), s(&r.err)),
        (
            1,
            String::new(),
            "samtools depth: Data is not position sorted\n".into()
        )
    );
    let g = write(t.path(), "same.sam", &reads(50));
    let r = run(&["depth", &g]);
    assert_eq!((r.code, s(&r.err)), (0, String::new()));
    let lines: Vec<String> = s(&r.out).lines().map(str::to_string).collect();
    assert_eq!(lines.len(), 20);
    assert_eq!(
        (lines[0].as_str(), lines[9].as_str(), lines[10].as_str()),
        ("c1\t50\t2", "c1\t59\t2", "c1\t60\t1")
    );
}

/// Ledger D17 (proposed): C takes a read that starts before the previous one but ends after
/// the last position written, and the bases before that position are lost with exit 0.
#[test]
fn depth_refuses_a_read_that_starts_before_the_previous_one() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "u.sam",
        &format!(
            "{H}r1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII
\
             r2\t0\tc1\t20\t60\t40M\t*\t0\t0\t{}\t{}
",
            "A".repeat(40),
            "I".repeat(40)
        ),
    );
    let r = run(&["depth", &f]);
    assert_eq!(
        (r.code, s(&r.out), s(&r.err)),
        (
            1,
            String::new(),
            "samtools depth: Data is not position sorted
"
            .into()
        )
    );
    // the same reads in order: every base is counted
    let g = write(
        t.path(),
        "o.sam",
        &format!(
            "{H}r2\t0\tc1\t20\t60\t40M\t*\t0\t0\t{}\t{}
\
             r1\t0\tc1\t50\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII
",
            "A".repeat(40),
            "I".repeat(40)
        ),
    );
    let r = run(&["depth", &g]);
    assert_eq!(r.code, 0);
    assert_eq!(s(&r.out).lines().count(), 40);
    // a reference that comes back after another one is printed again, as in C (no loss)
    let k = write(
        t.path(),
        "k.sam",
        &format!(
            "{H}r4\t0\tc2\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII
\
             r1\t0\tc1\t50\t60\t2M\t*\t0\t0\tAA\tII
"
        ),
    );
    let r = run(&["depth", &k]);
    assert_eq!(
        (r.code, s(&r.out)),
        (
            0,
            "c2\t10\t1
c2\t11\t1
c2\t12\t1
c2\t13\t1
c2\t14\t1
c1\t50\t1
c1\t51\t1
"
            .into()
        )
    );
}

/// Ledger D17 (proposed): a 0-length M/=/X operation adds 1 to the rest of C's ring
/// buffer (depths too high, exit 0); here it adds nothing, as `mpileup` counts it.
#[test]
fn depth_adds_nothing_for_a_zero_length_match() {
    let t = tempfile::tempdir().expect("tmp");
    let z = write(
        t.path(),
        "z.sam",
        &format!(
            "{H}z1\t0\tc1\t10\t60\t5M0M5M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII
\
             z2\t0\tc1\t12\t60\t3M\t*\t0\t0\tAAA\tIII
"
        ),
    );
    let z0 = write(
        t.path(),
        "z0.sam",
        &format!(
            "{H}z1\t0\tc1\t10\t60\t5M5M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII
\
             z2\t0\tc1\t12\t60\t3M\t*\t0\t0\tAAA\tIII
"
        ),
    );
    let a = run(&["depth", "-a", &z]);
    let b = run(&["depth", "-a", &z0]);
    assert_eq!((a.code, b.code), (0, 0));
    assert_eq!(s(&a.out), s(&b.out));
    assert!(
        s(&a.out).contains(
            "c1\t15\t1
"
        ),
        "{}",
        s(&a.out)
    );
}

/// Ledger D4 (proposed): where C reads qualities past SEQ/QUAL (`SEQ *` with a CIGAR that
/// covers bases) the port stops with a message.
#[test]
fn reads_outside_the_record_are_refused() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "s.sam",
        &format!(
            "{H}s1\t0\tc1\t10\t60\t10M\t*\t0\t0\t*\t*\tNM:i:0
"
        ),
    );
    let fa = write(
        t.path(),
        "c.fa",
        &format!(
            ">c1
{}
>c2
{}
",
            "ACGT".repeat(25),
            "TTGCA".repeat(20)
        ),
    );
    // depth without -q reads no quality: fine
    let r = run(&["depth", &f]);
    assert_eq!((r.code, s(&r.out).lines().count()), (0, 10));
    let r = run(&["depth", "-q", "5", &f]);
    assert_eq!(r.code, 1);
    assert_eq!(
        s(&r.err),
        "[E::depth] Read s1: its CIGAR covers more bases than QUAL holds (samtools 1.25 reads \
         outside the record for -q here); refused
"
    );
    let r = run(&["mpileup", "-C", "50", "-f", &fa, &f]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains(
            "[E::sam_cap_mapq] Read s1: its CIGAR covers more bases than SEQ/QUAL hold \
             (samtools 1.25 reads outside the record here); refused
"
        ),
        "{}",
        s(&r.err)
    );
    assert!(s(&r.err).ends_with(
        "samtools mpileup: error reading from input file
"
    ));
    // BAQ itself stops at SEQ * (as C does: nothing to do)
    let r = run(&["mpileup", "-f", &fa, &f]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
}

/// Ledger D4 (proposed): with a ZQ tag before a BQ tag, C removes ZQ and then reads the BQ
/// values through its old pointer, from where BQ was before.
#[test]
fn bq_after_zq_is_refused_and_bq_before_zq_is_used() {
    let t = tempfile::tempdir().expect("tmp");
    let fa = write(
        t.path(),
        "c.fa",
        &format!(
            ">c1
{}
>c2
{}
",
            "ACGT".repeat(25),
            "TTGCA".repeat(20)
        ),
    );
    let bad = write(
        t.path(),
        "zb.sam",
        &format!(
            "{H}b1\t0\tc1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tZQ:Z:@@@@@\tBQ:Z:AAAAA
"
        ),
    );
    let r = run(&["mpileup", "-f", &fa, &bad]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains("Read b1: it has both a BQ and a ZQ tag, ZQ first"),
        "{}",
        s(&r.err)
    );
    let good = write(
        t.path(),
        "bz.sam",
        &format!(
            "{H}b2\t0\tc1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tBQ:Z:AAAAA\tZQ:Z:@@@@@
"
        ),
    );
    let r = run(&["mpileup", "-f", &fa, &good, "--output-extra", "ZQ,BQ"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    // BQ is converted into ZQ in place: qualities lowered by 1 ('A' - 64), the tag renamed
    let first = s(&r.out).lines().next().unwrap_or("").to_string();
    assert_eq!(first, "c1\t10\tC\t1\t^]A\tH\tAAAAA\t*");
}

/// Ledger D5: glibc prints the x86 default NaN of `0.0 / 0.0` as `-nan` (the Windows
/// reference prints `nan`).
#[test]
fn coverage_prints_the_default_nan_as_glibc_does() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "a.sam",
        &format!(
            "{H}r1\t0\tc1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII
"
        ),
    );
    let bam = t.path().join("a.bam");
    let b = bam.to_string_lossy().into_owned();
    assert_eq!(run(&["view", "-b", "-o", &b, &f]).code, 0);
    assert_eq!(run(&["index", &b]).code, 0);
    let r = run(&["coverage", "-m", "-r", "c2:1-50", &b]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(
        s(&r.out).contains(
            "Mean mapQ:       -nan
"
        ),
        "{}",
        s(&r.out)
    );
    // a region that starts behind the end of its contig: 0 of 0 bases
    let r = run(&["coverage", "-r", "c2:101", &b]);
    assert!(s(&r.out).contains("\t0\t-nan\t-nan\t"), "{}", s(&r.out));
}

/// Ledger D4: a histogram of a region that starts past the end of its contig has a negative
/// number of columns (coverage.c:558), the size of an array on C's stack (235): samtools 1.25
/// dies of a stack overflow. Refused, with no output, for BAM and CRAM, with reads that hang
/// over the end into the region and with none. The table is printed for these regions, as in
/// C, and so is the histogram of a region that ends there by number (`c1:102-110`).
#[test]
fn coverage_refuses_a_histogram_of_a_region_past_the_contig_end() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "a.sam",
        &format!(
            "@HD\tVN:1.6\tSO:coordinate\n{H}r1\t0\tc1\t90\t60\t40M\t*\t0\t0\t{}\t{}\n",
            "A".repeat(40),
            "I".repeat(40)
        ),
    );
    for (name, fmt) in [("a.bam", "bam"), ("a.cram", "cram,no_ref=1")] {
        let p = t.path().join(name).to_string_lossy().into_owned();
        let w = run(&["view", "-O", fmt, "-o", &p, &f]);
        assert_eq!(w.code, 0, "{name}: {}", s(&w.err));
        assert_eq!(run(&["index", &p]).code, 0);
        for (region, plot) in [
            ("c1:120", "-m"),
            ("c1:102", "-D"),
            ("c1:500", "-m"),
            ("c2:120-", "-m"),
        ] {
            let r = run(&["coverage", "-r", region, plot, "-w", "40", &p]);
            assert_eq!(r.code, 1, "{name} {region}: {}", s(&r.out));
            assert!(r.out.is_empty(), "{name} {region}: {}", s(&r.out));
            assert_eq!(
                s(&r.err),
                "[E::coverage] a region past the end of its reference in the histogram \
                 (samtools 1.25 crashes here); refused\n",
                "{name} {region}"
            );
            let r = run(&["coverage", "-r", region, &p]);
            assert_eq!(r.code, 0, "{name} {region}: {}", s(&r.err));
        }
        for region in ["c1:100", "c1:102-110"] {
            let r = run(&["coverage", "-r", region, "-m", "-w", "40", &p]);
            assert_eq!(r.code, 0, "{name} {region}: {}", s(&r.err));
            assert!(s(&r.out).contains("Percent covered: 100%"), "{}", s(&r.out));
        }
    }
}

/// A C quirk that is copied: an empty `--output-sep` is its NUL byte (`optarg[0]`).
#[test]
fn mpileup_writes_an_empty_output_sep_as_a_nul_byte() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "a.sam",
        &format!(
            "{H}r1\t0\tc1\t10\t60\t2M\t*\t0\t0\tAA\tII\tNM:i:1
\
             r2\t0\tc1\t10\t60\t2M\t*\t0\t0\tAA\tII\tNM:i:2
"
        ),
    );
    let r = run(&["mpileup", "--output-sep=", "--output-extra", "NM", &f]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert_eq!(
        r.out,
        b"c1\t10\tN\t2\t^]A^]A\tII\t1\x002
c1\t11\tN\t2\tA$A$\tII\t1\x002
"
    );
}

/// Overlap removal of a read pair (`tweak_overlap_quality`), pinned from the reference:
/// matching bases give the sum of both qualities to one mate (chosen by the name's hash),
/// a mismatch keeps 0.8 of the higher quality, equal qualities 0.8 for the hashed mate.
#[test]
fn mpileup_overlap_removal_matches_the_reference() {
    let t = tempfile::tempdir().expect("tmp");
    let pair = |q2: &str| {
        format!(
            "@SQ\tSN:c1\tLN:100\np1\t99\tc1\t10\t60\t6M\t=\t12\t8\tACGTAC\tIIIIII\n\
             p1\t147\tc1\t12\t60\t6M\t=\t10\t-8\tGTTCGT\t{q2}\n"
        )
    };
    let head =
        "c1\t10\tN\t1\t^]A\tI\nc1\t11\tN\t1\tC\tI\nc1\t12\tN\t2\tG^]g\t!]\nc1\t13\tN\t2\tTt\t!]\n";
    for (q2, at14, last) in [("55I55I", "!A", "I"), ("555555", "A!", "5")] {
        let f = write(t.path(), &format!("p{q2}.sam"), &pair(q2));
        let r = run(&["mpileup", "-B", "-Q0", &f]);
        assert_eq!(r.code, 0, "{}", s(&r.err));
        assert_eq!(
            s(&r.out),
            format!(
                "{head}c1\t14\tN\t2\tAt\t{at14}\nc1\t15\tN\t2\tC$c\t!]\nc1\t16\tN\t1\tg\t5\nc1\t17\tN\t1\tt$\t{last}\n"
            )
        );
        // -x keeps every quality as it is
        let r = run(&["mpileup", "-B", "-Q0", "-x", &f]);
        assert!(
            s(&r.out).contains("c1\t12\tN\t2\tG^]g\tI5\n"),
            "{}",
            s(&r.out)
        );
    }
}
/// `depth -X` with a single name leaves no input (C: 1/2 = 0 files): the -H line and exit 0
/// as in C; with -r or -aa C reads unset memory there (ledger D4): refused.
#[test]
fn depth_with_no_input_left_by_x() {
    let t = tempfile::tempdir().expect("tmp");
    let f = write(
        t.path(),
        "a.sam",
        &format!("{H}r1\t0\tc1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n"),
    );
    let r = run(&["depth", "-X", &f]);
    assert_eq!((r.code, r.out.len(), r.err.len()), (0, 0, 0));
    let r = run(&["depth", "-H", "-X", &f]);
    assert_eq!((r.code, s(&r.out)), (0, "#CHROM\tPOS\n".into()));
    for extra in [["-r", "c1"], ["-a", "-a"]] {
        let r = run(&["depth", extra[0], extra[1], "-X", &f]);
        assert_eq!(r.code, 1);
        assert!(s(&r.err).contains("no input file is left"), "{}", s(&r.err));
    }
}

/// A BGZF file of stored (uncompressed) blocks with the EOF block (copied from process.rs).
fn bgzf_stored(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in data.chunks(0xff00) {
        let len = u16::try_from(chunk.len()).expect("chunk");
        let mut b = vec![
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0, 1,
        ];
        b.extend_from_slice(&len.to_le_bytes());
        b.extend_from_slice(&(!len).to_le_bytes());
        b.extend_from_slice(chunk);
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        b.extend_from_slice(&crc.sum().to_le_bytes());
        b.extend_from_slice(&u32::from(len).to_le_bytes());
        let bsize = u16::try_from(b.len() - 1).expect("block");
        b[16..18].copy_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&b);
    }
    out.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    out
}

/// A BAM with references c1, c2 (LN 100) and one mapped read `4M` of AAAA on `tid` at the
/// 0-based `pos` (no SAM text can say -1 for a mapped read: `sam_parse1` makes it unmapped).
fn bam_one_read(tid: i32, pos: i32) -> Vec<u8> {
    let text = "@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n";
    let mut d = b"BAM\x01".to_vec();
    d.extend_from_slice(&u32::try_from(text.len()).expect("text").to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&2u32.to_le_bytes());
    for n in [b"c1\0", b"c2\0"] {
        d.extend_from_slice(&3u32.to_le_bytes());
        d.extend_from_slice(n);
        d.extend_from_slice(&100u32.to_le_bytes());
    }
    let mut r = Vec::new();
    r.extend_from_slice(&tid.to_le_bytes());
    r.extend_from_slice(&pos.to_le_bytes());
    r.push(3); // l_read_name ("r1\0")
    r.push(60); // mapq
    r.extend_from_slice(&4680u16.to_le_bytes()); // bin
    r.extend_from_slice(&1u16.to_le_bytes()); // n_cigar
    r.extend_from_slice(&0u16.to_le_bytes()); // flag
    r.extend_from_slice(&4u32.to_le_bytes()); // l_seq
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(b"r1\0");
    r.extend_from_slice(&(4u32 << 4).to_le_bytes()); // 4M
    r.extend_from_slice(&[0x11, 0x11]);
    r.extend_from_slice(&[30, 30, 30, 30]);
    d.extend_from_slice(&u32::try_from(r.len()).expect("rec").to_le_bytes());
    d.extend_from_slice(&r);
    bgzf_stored(&d)
}

/// Ledger D4: a mapped read at position -1 makes C read `ref[-1]`, the byte in front of the
/// reference: in `sam_cap_mapq` (`-C`, realn.c:55) and in the reference column of the
/// pileup line (bam_plcmd.c:743; the pileup reaches position -1 only on a reference after the
/// first). Refused there; without a reference it is printed as C does. Checked on the
/// reference binary: it printed the byte 0x8a as the reference base.
#[test]
fn a_read_before_the_first_base_is_refused_where_c_reads_ref_minus_one() {
    let t = tempfile::tempdir().expect("tmp");
    let bam = t.path().join("m1.bam");
    std::fs::write(&bam, bam_one_read(1, -1)).expect("bam");
    let b = bam.to_string_lossy().into_owned();
    let fa = write(
        t.path(),
        "c.fa",
        &format!(">c1\n{}\n>c2\n{}\n", "ACGT".repeat(25), "TTGCA".repeat(20)),
    );
    let r = run(&["mpileup", "-B", "-C", "50", "-f", &fa, &b]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains(
            "[E::sam_cap_mapq] Read r1: it is mapped before the first base of its reference \
             (samtools 1.25 reads the byte in front of the reference sequence here); refused\n"
        ),
        "{}",
        s(&r.err)
    );
    let r = run(&["mpileup", "-B", "-f", &fa, &b]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains("a read is mapped before the first base of reference id 1"),
        "{}",
        s(&r.err)
    );
    // no reference: nothing is read in front of a buffer
    let r = run(&["mpileup", "-B", &b]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(
        s(&r.out).starts_with("c2\t0\tN\t1\t^]A\t?\n"),
        "{}",
        s(&r.out)
    );
    // the same read at position 0 is fine with -C
    std::fs::write(&bam, bam_one_read(1, 0)).expect("bam");
    let r = run(&["mpileup", "-B", "-C", "50", "-f", &fa, &b]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
}
