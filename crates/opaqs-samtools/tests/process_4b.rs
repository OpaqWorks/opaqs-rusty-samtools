//! Behaviour pinned in-process: the refusals of the ledger (D4 as proposed:
//! where samtools 1.25 reads or writes outside a buffer), the reads `phase -b` keeps (D17 as
//! proposed) and the lgamma of the error model. Each refusal was reproduced on the reference
//! binary: targetcut on a read at
//! position -1 dies with a heap corruption (0xC0000374); consensus on base qualities above
//! 100 prints calls made from the bytes behind its tables; phase -k 0 dies with an access
//! violation; mpileup with BAQ on a read whose matches start past the reference end prints
//! qualities made from memory that BAQ never set.
#![allow(
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::many_single_char_names,
    clippy::format_push_string
)]

use std::path::Path;

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn run(args: &[&str]) -> Run {
    run_stdin(args, b"")
}

/// A run with `stdin` as standard input, a stream that cannot seek (a pipe).
fn run_stdin(args: &[&str], stdin: &[u8]) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().map(|s| (*s).to_string()));
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let mut inp: &[u8] = stdin;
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

fn write(dir: &Path, name: &str, body: &[u8]) -> String {
    let p = dir.join(name);
    std::fs::write(&p, body).expect("write");
    p.to_string_lossy().into_owned()
}

/// BGZF with stored (uncompressed) deflate blocks and the EOF block.
fn bgzf_stored(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in data.chunks(0xff00) {
        let mut z = vec![0x01];
        z.extend_from_slice(&u16::try_from(chunk.len()).expect("len").to_le_bytes());
        z.extend_from_slice(&(!u16::try_from(chunk.len()).expect("len")).to_le_bytes());
        z.extend_from_slice(chunk);
        let bsize = u16::try_from(18 + z.len() + 8 - 1).expect("bsize");
        out.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
        ]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&z);
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&u32::try_from(chunk.len()).expect("len").to_le_bytes());
    }
    out.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    out
}

/// A BAM over `c1`, `c2` (LN 100) with one read: tid, pos, MAPQ, a 4M CIGAR, ACGT, quality q.
fn bam_one_read(tid: i32, pos: i32, q: u8) -> Vec<u8> {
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
    r.extend_from_slice(&[0x12, 0x48]); // ACGT
    r.extend_from_slice(&[q, q, q, q]);
    d.extend_from_slice(&u32::try_from(r.len()).expect("rec").to_le_bytes());
    d.extend_from_slice(&r);
    bgzf_stored(&d)
}

/// Ledger D4: `targetcut` stores the column of position -1 at `cns[-1]`, in front of its
/// buffer (cut_target.c:253); the reference dies with a heap corruption. Refused.
#[test]
fn targetcut_refuses_a_read_at_position_minus_one() {
    let t = tempfile::tempdir().expect("tmp");
    let bam = write(t.path(), "m1.bam", &bam_one_read(1, -1, 30));
    let r = run(&["targetcut", &bam]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert_eq!(
        s(&r.err),
        "[E::main_cut_target] a read is mapped before the first base of reference id 1 \
         (samtools 1.25 writes in front of its buffer here); refused\n"
    );
    // position 0 is fine
    let bam0 = write(t.path(), "p0.bam", &bam_one_read(1, 0, 30));
    let r = run(&["targetcut", &bam0]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
}

/// Ledger D4: the Bayesian consensus indexes tables of 101 values by the base quality
/// (bam_consensus.c:1406, 1430); a BAM can hold qualities up to 254. Refused; the simple
/// mode has no table and works.
#[test]
fn consensus_refuses_base_qualities_above_100() {
    let t = tempfile::tempdir().expect("tmp");
    let bam = write(t.path(), "q.bam", &bam_one_read(1, 5, 120));
    let r = run(&["consensus", "-f", "pileup", &bam]);
    assert_eq!(r.code, 1);
    assert_eq!(
        s(&r.err),
        "[E::consensus] a base quality of 120 indexes the table of 101 error probabilities \
         (samtools 1.25 reads outside it here); refused\nsamtools consensus: failed\n"
    );
    let r = run(&["consensus", "-f", "pileup", "--no-use-MQ", &bam]);
    assert_eq!(r.code, 1);
    assert!(s(&r.err).contains("a quality of 120 indexes the probability tables"));
    let r = run(&["consensus", "-m", "simple", "-f", "pileup", &bam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert_eq!(
        s(&r.out),
        "c2\t6\t0\t1\tA\t100\tA\t~\nc2\t7\t0\t1\tC\t100\tC\t~\nc2\t8\t0\t1\tG\t100\tG\t~\nc2\t9\t0\t1\tT\t100\tT\t~\n"
    );
    // 100 is the last value of the tables
    let bam = write(t.path(), "q100.bam", &bam_one_read(1, 5, 100));
    assert_eq!(run(&["consensus", "-f", "pileup", &bam]).code, 0);
}

/// Ledger D4: a calibration line above quality 100 makes `load_qcal` write past its tables
/// of 101 values (bam_consensus.c:708-712); the reference dies with a segmentation fault.
/// Refused; 99 is fine.
#[test]
fn consensus_refuses_a_calibration_above_100() {
    let t = tempfile::tempdir().expect("tmp");
    let sam = write(
        t.path(),
        "x.sam",
        b"@SQ\tSN:c1\tLN:100\nr1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    let big = write(
        t.path(),
        "big.cal",
        b"QUAL 10 10 10 10\nQUAL 150 40 40 40\n",
    );
    let r = run(&["consensus", "-t", &big, &sam]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).starts_with("[E::consensus] the quality calibration \"")
            && s(&r.err).ends_with(
                "names a quality above 100 (samtools 1.25 reads and writes past its table of \
                 101 values here); refused\n"
            ),
        "{}",
        s(&r.err)
    );
    let ok = write(t.path(), "ok.cal", b"QUAL 10 10 10 10\nQUAL 99 40 40 40\n");
    let r = run(&["consensus", "-t", &ok, &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    // as the reference prints it (this calibration makes every base too weak to call)
    assert_eq!(s(&r.out), ">c1\nNNNN\n");
}

/// Ledger D4: with `-T`, consensus copies reference bases from where the reads lie; a read
/// past the end of the FASTA sequence makes C read past the sequence's buffer. Refused.
#[test]
fn consensus_refuses_to_read_a_reference_past_its_end() {
    let t = tempfile::tempdir().expect("tmp");
    let sam = write(
        t.path(),
        "x.sam",
        b"@SQ\tSN:c1\tLN:100\nr1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\nr2\t0\tc1\t50\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    let fa = write(
        t.path(),
        "s.fa",
        b">c1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    );
    assert_eq!(run(&["faidx", &fa]).code, 0);
    let r = run(&["consensus", "-T", &fa, "-f", "fastq", &sam]);
    assert_eq!(r.code, 1);
    assert_eq!(
        s(&r.err),
        "[E::consensus] position 41 lies outside the reference sequence of 40 bases \
         (samtools 1.25 reads outside its buffer here); refused\nsamtools consensus: failed\n"
    );
}

/// Ledger D4: BAQ of a read whose matches start past the end of the reference sequence:
/// C's `probaln_glocal` returns at once for a reference of length 0 and the qualities are
/// computed from `state` and `q`, which it never set. Refused (mpileup and targetcut).
#[test]
fn baq_without_a_reference_base_is_refused() {
    let t = tempfile::tempdir().expect("tmp");
    let sam = write(
        t.path(),
        "ld.sam",
        b"@SQ\tSN:c1\tLN:100\nr1\t0\tc1\t80\t60\t30D4M\t*\t0\t0\tACGT\tIIII\nr2\t0\tc1\t81\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    let seq: String = "ACGT".repeat(25);
    let fa = write(t.path(), "c.fa", format!(">c1\n{seq}\n").as_bytes());
    assert_eq!(run(&["faidx", &fa]).code, 0);
    let r = run(&["mpileup", "-f", &fa, &sam]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains(
            "[E::sam_prob_realn] Read r1: no reference base lies under it (samtools 1.25 then \
             computes BAQ from memory it never set); refused\n"
        ),
        "{}",
        s(&r.err)
    );
    // without BAQ the read is shown as C shows it
    let r = run(&["mpileup", "-B", "-f", &fa, &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(
        s(&r.out).starts_with("c1\t80\tT\t1\t^]*\tI\n"),
        "{}",
        s(&r.out)
    );
    // targetcut with a FASTA that lacks the sequence: C passes NULL with length -2
    let fa2 = write(t.path(), "o.fa", b">c9\nACGT\n");
    assert_eq!(run(&["faidx", &fa2]).code, 0);
    let r = run(&["targetcut", "-f", &fa2, &sam]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).contains("no reference base lies under it"),
        "{}",
        s(&r.err)
    );
}

/// A diploid sample: 3 het sites, 12 reads of each haplotype over all of them.
fn het_sam() -> String {
    let refseq: Vec<u8> = (0..200).map(|i| b"ACGT"[(i * 7 + i / 5) % 4]).collect();
    let mut h = [refseq.clone(), refseq.clone()];
    for &p in &[60usize, 80, 100] {
        h[1][p] = if refseq[p] == b'A' { b'C' } else { b'A' };
    }
    let mut s = String::from("@SQ\tSN:c1\tLN:200\n@SQ\tSN:c2\tLN:100\n");
    for k in 0..24 {
        let hp = k % 2;
        let pos = 40 + k;
        let seq = String::from_utf8_lossy(&h[hp][pos..pos + 80]).into_owned();
        s.push_str(&format!(
            "r{k}\t0\tc1\t{}\t60\t80M\t*\t0\t0\t{seq}\t{}\n",
            pos + 1,
            "I".repeat(80)
        ));
    }
    // reads on c2 without a het site: C never writes them with -b (ledger D17)
    for k in 0..5 {
        s.push_str(&format!(
            "t{k}\t0\tc2\t{}\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
            10 + k
        ));
    }
    s
}

/// Ledger D4: `phase -k` sizes its count tables as `1 << k` and its dynamic programme as
/// `1u << (k-1)`: outside 1-31 C shifts by more than the width or by a negative count (the
/// reference dies on -k 0). Refused where C would phase; 1 and 13 work.
#[test]
fn phase_refuses_a_block_length_outside_1_to_31() {
    let t = tempfile::tempdir().expect("tmp");
    let sam = write(t.path(), "h.sam", het_sam().as_bytes());
    for k in ["0", "-3", "32", "40"] {
        let r = run(&["phase", "-k", k, &sam]);
        assert_eq!(r.code, 1, "-k {k}");
        assert!(
            s(&r.err).contains(&format!(
                "[E::phase] block length -k {k} is outside 1-31 (samtools 1.25 shifts a number \
                 by more than its width or by a negative count here); refused"
            )),
            "{}",
            s(&r.err)
        );
    }
    for k in ["1", "13"] {
        let r = run(&["phase", "-k", k, &sam]);
        assert_eq!(r.code, 0, "-k {k}: {}", s(&r.err));
        assert!(s(&r.out).contains("\nPS\tc1\t61\t101\n"), "{}", s(&r.out));
    }
}

/// Ledger D17: `phase -b` dumps reads only when it prints a phase set; the reads
/// after the last one (here the 5 reads of c2, which has no het site) C never writes, exit
/// status 0. The port writes them as it writes the unphased reads: every read that passed
/// the filter is in one of the files.
#[test]
fn phase_b_writes_every_read_that_passed_the_filter() {
    let t = tempfile::tempdir().expect("tmp");
    let sam = write(t.path(), "h.sam", het_sam().as_bytes());
    let pre = t.path().join("o").to_string_lossy().into_owned();
    let r = run(&["phase", "-b", &pre, &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    let mut n = 0;
    let mut c2 = 0;
    for m in ["0", "1", "chimera"] {
        let f = format!("{pre}.{m}.bam");
        let v = run(&["view", &f]);
        assert_eq!(v.code, 0, "{}", s(&v.err));
        n += s(&v.out).lines().count();
        c2 += s(&v.out)
            .lines()
            .filter(|l| l.split('\t').nth(2) == Some("c2"))
            .count();
    }
    assert_eq!((n, c2), (29, 5));
}

/// The outputs of the reference binary on one diploid sample with a spot of 320 reads (more
/// than errmod's 255: the shuffle by drand48), made by a script and kept in
/// `tests/data/p4b`: phase, targetcut and consensus in several modes, compared in-process.
#[test]
fn phase_targetcut_and_consensus_print_what_the_reference_printed() {
    let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/p4b");
    let t = tempfile::tempdir().expect("tmp");
    for f in ["p4b_het.sam", "p4b_het.fa", "p4b_het.fa.fai"] {
        std::fs::copy(d.join(f), t.path().join(f)).expect("copy");
    }
    let sam = t.path().join("p4b_het.sam").to_string_lossy().into_owned();
    let fa = t.path().join("p4b_het.fa").to_string_lossy().into_owned();
    let cases: [(&str, Vec<&str>); 10] = [
        ("phase", vec!["phase", &sam]),
        (
            "phase_k5_F_D1000",
            vec!["phase", "-k", "5", "-F", "-D", "1000", &sam],
        ),
        ("phase_A_q20", vec!["phase", "-A", "-q", "20", &sam]),
        ("targetcut", vec!["targetcut", &sam]),
        (
            "targetcut_baq",
            vec!["targetcut", "-f", &fa, "-Q", "5", &sam],
        ),
        (
            "consensus_pileup",
            vec!["consensus", "-f", "pileup", "-A", &sam],
        ),
        (
            "consensus_fastq_mixed",
            vec!["consensus", "-f", "fastq", "-m", "bayesian_m", "-A", &sam],
        ),
        (
            "consensus_116_p",
            vec![
                "consensus",
                "-f",
                "pileup",
                "-m",
                "bayesian_116",
                "-p",
                &sam,
            ],
        ),
        (
            "consensus_simple",
            vec![
                "consensus",
                "-f",
                "fastq",
                "-m",
                "simple",
                "-q",
                "-A",
                "-H",
                "0.3",
                &sam,
            ],
        ),
        (
            "consensus_hifi_T",
            vec!["consensus", "-a", "-X", "hifi", "-T", &fa, &sam],
        ),
    ];
    // phase -b: the three files (SAM text, no @PG) as the reference wrote them
    let pre = t.path().join("pb").to_string_lossy().into_owned();
    let r = run(&["phase", "-b", &pre, "--no-PG", "--output-fmt", "SAM", &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    for m in ["0", "1", "chimera"] {
        let got = std::fs::read(format!("{pre}.{m}.sam")).expect("output");
        let want = std::fs::read(d.join(format!("p4b_het.phase_b.{m}.sam"))).expect("expected");
        assert!(got == want, "phase -b: {m} differs");
    }
    for (name, args) in cases {
        let want = std::fs::read(d.join(format!("p4b_het.{name}.out"))).expect("expected");
        let r = run(&args);
        assert_eq!(r.code, 0, "{name}: {}", s(&r.err));
        if r.out != want {
            let (a, b) = (s(&want), s(&r.out));
            let k = a
                .lines()
                .zip(b.lines())
                .position(|(x, y)| x != y)
                .unwrap_or(0);
            panic!(
                "{name}: differs at line {}\n ref : {}\n ours: {}",
                k + 1,
                a.lines().nth(k).unwrap_or(""),
                b.lines().nth(k).unwrap_or("")
            );
        }
    }
}

/// A BAM over `c1` (LN 100) with a 10M read at 5, a read at 10 with the CIGAR 5M 3<op> 5M
/// and a 10M read at 20.
fn bam_with_op(op: u32) -> Vec<u8> {
    let text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n";
    let mut d = b"BAM\x01".to_vec();
    d.extend_from_slice(&u32::try_from(text.len()).expect("text").to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&1u32.to_le_bytes());
    d.extend_from_slice(&3u32.to_le_bytes());
    d.extend_from_slice(b"c1\0");
    d.extend_from_slice(&100u32.to_le_bytes());
    let rec = |name: &[u8], pos: i32, cigar: &[u32]| {
        let mut r = Vec::new();
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(u8::try_from(name.len() + 1).expect("name"));
        r.push(60);
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&u16::try_from(cigar.len()).expect("n").to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&10u32.to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name);
        r.push(0);
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        r.extend_from_slice(&[0x12, 0x48, 0x12, 0x48, 0x12]);
        r.extend_from_slice(&[30; 10]);
        let mut out = u32::try_from(r.len()).expect("rec").to_le_bytes().to_vec();
        out.extend_from_slice(&r);
        out
    };
    d.extend(rec(b"a1", 4, &[10 << 4]));
    d.extend(rec(b"x1", 9, &[5 << 4, 3 << 4 | op, 5 << 4]));
    d.extend(rec(b"a2", 19, &[10 << 4]));
    bgzf_stored(&d)
}

/// `run` on a thread, failing the test when it has not ended after 5 seconds.
fn run_bounded(args: Vec<String>) -> Run {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let a: Vec<&str> = args.iter().map(String::as_str).collect();
        let _ = tx.send(run(&a));
    });
    rx.recv_timeout(std::time::Duration::from_secs(5))
        .expect("the run did not end")
}

/// Ledger D4 (proposed): on a CIGAR operation 9-15 consensus' pileup never moves past the
/// read, and C's column loop runs on to the largest position, printing "Unhandled cigar_op"
/// every column (the reference does not end; measured on 20 s). The port prints C's line
/// once, then the refusal, then C's message of a failed pileup loop; exit 1. targetcut and
/// phase (htslib's pileup) are not concerned.
#[test]
fn consensus_refuses_a_cigar_operation_it_cannot_end_on() {
    let t = tempfile::tempdir().expect("tmp");
    for op in [9u32, 12, 15] {
        let bam = write(t.path(), &format!("op{op}.bam"), &bam_with_op(op));
        for form in [
            vec!["consensus"],
            vec!["consensus", "-m", "simple"],
            vec!["consensus", "-f", "pileup"],
        ] {
            let mut a: Vec<String> = form.iter().map(|s| (*s).to_string()).collect();
            a.push(bam.clone());
            let r = run_bounded(a.clone());
            assert_eq!(r.code, 1, "{a:?}: {}", s(&r.err));
            assert_eq!(
                s(&r.err),
                format!(
                    "Unhandled cigar_op {op}\n[E::consensus] Read x1: its CIGAR has the operation \
                     {op}, which has no meaning (samtools 1.25 never ends here); refused\n\
                     samtools consensus: failed\n"
                ),
                "{a:?}"
            );
        }
        // htslib's pileup moves on
        assert_eq!(run(&["targetcut", &bam]).code, 0);
        assert_eq!(run(&["phase", &bam]).code, 0);
    }
    // the same shape from SAM text: a D or N of length 0 that the pileup steps into (at the
    // start, after a clip): C's count goes to -1, the read never ends; 5M0D5M ends in both
    for (cig, op, ends) in [
        ("0D10M", 'D', false),
        ("2S0N8M", 'N', false),
        ("5M0D5M", 'D', true),
    ] {
        let sam = write(
            t.path(),
            "z.sam",
            format!(
                "@SQ\tSN:c1\tLN:100\nz1\t0\tc1\t10\t60\t{cig}\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
            )
            .as_bytes(),
        );
        for form in [
            vec!["consensus"],
            vec!["consensus", "-m", "simple", "-f", "pileup"],
        ] {
            let mut a: Vec<String> = form.iter().map(|s| (*s).to_string()).collect();
            a.push(sam.clone());
            let r = run_bounded(a.clone());
            if ends {
                assert_eq!((r.code, r.err.len()), (0, 0), "{a:?}: {}", s(&r.err));
            } else {
                assert_eq!(r.code, 1, "{a:?}");
                assert_eq!(
                    s(&r.err),
                    format!(
                        "[E::consensus] Read z1: its CIGAR has a {op} of length 0 that the \
                         pileup steps into (samtools 1.25 never ends here); refused\n\
                         samtools consensus: failed\n"
                    )
                );
            }
        }
    }
}

/// The errno of consensus' close message: consensus_init's log(0) sets ERANGE (not in
/// simple mode); the header read of a BAM that cannot seek (a pipe) sets ESPIPE after it.
/// Threads change nothing (C with threads and no region looks for an index of "-", which
/// sets ENOENT after that: ledger D13). Measured on the reference.
#[test]
fn consensus_close_message_names_the_errno_c_has_there() {
    let t = tempfile::tempdir().expect("tmp");
    let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/p4b");
    let bam = t.path().join("h.bam").to_string_lossy().into_owned();
    let sam = d.join("p4b_het.sam").to_string_lossy().into_owned();
    assert_eq!(run(&["view", "-b", "-o", &bam, &sam]).code, 0);
    let full = std::fs::read(&bam).expect("bam");
    let cut = &full[..full.len() * 3 / 5];
    let cutf = write(t.path(), "cut.bam", cut);
    let tail = |r: &Run| s(&r.err).lines().rev().nth(1).unwrap_or("").to_string();
    for (args, pipe_tail, file_tail) in [
        (
            vec!["consensus"],
            "samtools consensus: Closing input file \"-\": Illegal seek",
            "samtools consensus: Closing input file \"F\": Numerical result out of range",
        ),
        (
            vec!["consensus", "-m", "simple"],
            "samtools consensus: Closing input file \"-\": Illegal seek",
            "samtools consensus: Closing input file \"F\"",
        ),
        (
            vec!["consensus", "-f", "pileup", "-aa"],
            "samtools consensus: Closing input file \"-\": Illegal seek",
            "samtools consensus: Closing input file \"F\": Numerical result out of range",
        ),
        (
            vec!["consensus", "-@", "2"],
            "samtools consensus: Closing input file \"-\": Illegal seek",
            "samtools consensus: Closing input file \"F\": Numerical result out of range",
        ),
    ] {
        let mut a = args.clone();
        a.push("-");
        let r = run_stdin(&a, cut);
        assert_eq!(
            (r.code, tail(&r)),
            (1, pipe_tail.to_string()),
            "{a:?}: {}",
            s(&r.err)
        );
        let mut a = args.clone();
        a.push(&cutf);
        let r = run(&a);
        assert_eq!(
            (r.code, tail(&r).replace(&cutf, "F")),
            (1, file_tail.to_string()),
            "{a:?}: {}",
            s(&r.err)
        );
    }
}

/// `consensus -@ N` without a region: C looks for an index; without one it says so and
/// runs serially. With `-f pileup` C then keeps every column line in a buffer it never
/// writes (ledger D17, proposed): the port prints the same lines as without `-@`, and
/// nothing else (ledger D13).
#[test]
fn consensus_threads_without_an_index() {
    let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/p4b");
    let sam = d.join("p4b_het.sam").to_string_lossy().into_owned();
    let r = run(&["consensus", "-@", "2", "-f", "pileup", &sam]);
    assert_eq!((r.code, s(&r.err)), (0, String::new()));
    let serial = run(&["consensus", "-f", "pileup", &sam]);
    assert!(r.out == serial.out && !r.out.is_empty());
    // -@ 0 is no thread
    let r0 = run(&["consensus", "-@", "0", &sam]);
    assert_eq!((r0.code, r0.err.len()), (0, 0));
}

/// FASTQ / FASTA text of SAM records as htslib's `fastq_format1` writes them with no
/// option set (written here independently of the port): the name, SEQ (reverse-complemented
/// on a reverse read), QUAL + 33 reversed on a reverse read, `B` for a missing QUAL.
fn fastx_of_sam(sam: &str, fastq: bool) -> String {
    let mut o = String::new();
    for l in sam.lines().filter(|l| !l.starts_with('@')) {
        let w: Vec<&str> = l.split('\t').collect();
        let rev = w[1].parse::<u32>().expect("flag") & 16 != 0;
        let mut seq: Vec<char> = w[9].chars().collect();
        let mut qual: Vec<char> = if w[10] == "*" {
            vec!['B'; seq.len()]
        } else {
            w[10].chars().collect()
        };
        if rev {
            seq.reverse();
            for c in &mut seq {
                *c = match *c {
                    'A' => 'T',
                    'C' => 'G',
                    'G' => 'C',
                    'T' => 'A',
                    x => x,
                };
            }
            if w[10] != "*" {
                qual.reverse();
            }
        }
        let seq: String = seq.into_iter().collect();
        if fastq {
            let q: String = qual.into_iter().collect();
            o.push_str(&format!("@{}\n{seq}\n+\n{q}\n", w[0]));
        } else {
            o.push_str(&format!(">{}\n{seq}\n", w[0]));
        }
    }
    o
}

/// Fix B: `phase -b PREFIX --output-fmt fastq|fasta` writes its three outputs as FASTQ /
/// FASTA (`PREFIX.0.fq`, ...; hts_format_file_extension), with the records of the SAM run.
#[test]
fn phase_writes_fastq_and_fasta_outputs() {
    let t = tempfile::tempdir().expect("tmp");
    let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/p4b");
    let sam = d.join("p4b_het.sam").to_string_lossy().into_owned();
    let pre = t.path().join("pf").to_string_lossy().into_owned();
    let base = run(&["phase", "-b", &pre, "--output-fmt", "sam", "--no-PG", &sam]);
    assert_eq!(base.code, 0, "{}", s(&base.err));
    for (fmt, ext, fq) in [("fastq", "fq", true), ("fasta", "fa", false)] {
        let r = run(&["phase", "-b", &pre, "--output-fmt", fmt, &sam]);
        assert_eq!((r.code, s(&r.out)), (0, s(&base.out)), "{}", s(&r.err));
        let mut n = 0;
        for mid in ["0", "1", "chimera"] {
            let text = std::fs::read_to_string(format!("{pre}.{mid}.sam")).expect("sam");
            let got = std::fs::read_to_string(format!("{pre}.{mid}.{ext}")).expect("fastx");
            assert_eq!(got, fastx_of_sam(&text, fq), "{mid}.{ext}");
            n += got.len();
        }
        assert!(n > 1000, "{fmt}: the outputs hold records");
    }
}

/// Fix B: `--write-index` with FASTQ / FASTA output. `idx_suffix` has no suffix for these
/// formats, so `auto_index` returns NULL without a message (sam_utils.c:90-104, 134-136):
/// `view` ends with 1 and says nothing, `sort` reports that it could not create its output
/// with the errno left behind; an index named by `##idx##` reaches `sam_idx_init`, which
/// refuses the format. Every line is the reference's (samtools 1.25, Windows).
#[test]
fn write_index_with_fastq_output_is_refused_as_in_htslib() {
    let t = tempfile::tempdir().expect("tmp");
    let p = t.path();
    let sam = write(
        p,
        "in.sam",
        b"@SQ\tSN:c1\tLN:1000\nr1\t65\tc1\t5\t60\t4M\t=\t10\t0\tACGT\tIIII\nr2\t4\t*\t0\t0\t*\t*\t0\t0\tAACG\t*\n",
    );
    let f = |n: &str| p.join(n).to_string_lossy().into_owned();
    let r = run(&["view", "--write-index", "-o", &f("x.fq"), &sam]);
    assert_eq!((r.code, s(&r.err)), (1, String::new()));
    let r = run(&[
        "view",
        "--write-index",
        "-O",
        "fasta",
        "-o",
        &f("x.bam"),
        &sam,
    ]);
    assert_eq!((r.code, s(&r.err)), (1, String::new()));
    let y = f("y.fq");
    let r = run(&["sort", "--write-index", "-o", &y, &sam]);
    assert_eq!(
        (r.code, s(&r.err)),
        (
            1,
            format!("samtools sort: failed to create \"{y}\": No such file or directory\n")
        )
    );
    let z = format!("{}##idx##{}", f("z.fq"), f("z.csi"));
    let r = run(&["view", "--write-index", "-o", &z, &sam]);
    assert_eq!(
        (r.code, s(&r.err)),
        (
            1,
            format!(
                "samtools auto_index: failed to open index \"{}\" for writing\n",
                f("z.csi")
            )
        )
    );
    for n in ["x.fq", "x.bam", "y.fq", "z.fq"] {
        assert_eq!(std::fs::read(p.join(n)).expect(n), b"", "{n}");
    }
}

/// Fix B: a FASTQ writer's aux lookups (`fastq_casava` without a `BC` tag) leave ENOENT in
/// errno, and a later read failure that sets none prints it, as the reference does
/// (`error reading file "cut.bam": No such file or directory`; without the option the line
/// ends at the name).
#[test]
fn view_fastq_writer_leaves_its_errno_for_a_later_read_error() {
    let t = tempfile::tempdir().expect("tmp");
    let p = t.path();
    let mut sam = String::from("@SQ\tSN:c1\tLN:1000\n");
    let mut x: u32 = 7;
    for i in 0..3000 {
        let mut seq = String::new();
        for _ in 0..100 {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
            seq.push(char::from(b"ACGT"[(x >> 16) as usize & 3]));
        }
        sam.push_str(&format!("x{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t*\n"));
    }
    let sam = write(p, "big.sam", sam.as_bytes());
    let bam = p.join("big.bam").to_string_lossy().into_owned();
    assert_eq!(run(&["view", "-b", "--no-PG", "-o", &bam, &sam]).code, 0);
    let data = std::fs::read(&bam).expect("bam");
    let cut = write(p, "cut.bam", &data[..data.len() * 3 / 5]);
    let want = format!("samtools view: error reading file \"{cut}\"");
    let r = run(&["view", "--output-fmt", "fastq,fastq_casava", &cut]);
    assert_eq!(r.code, 1);
    assert!(r.out.starts_with(b"@x0 0:N:0:0\n"), "{} bytes", r.out.len());
    assert!(
        s(&r.err).contains(&format!("{want}: No such file or directory\n")),
        "{}",
        s(&r.err)
    );
    let r = run(&["view", "-O", "fastq", &cut]);
    assert_eq!(r.code, 1);
    assert!(s(&r.err).contains(&format!("{want}\n")), "{}", s(&r.err));
}
