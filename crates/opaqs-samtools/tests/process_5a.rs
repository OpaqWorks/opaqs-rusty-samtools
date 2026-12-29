//! Behaviour pinned in-process: the refusals of the ledger (D4 as proposed:
//! where samtools 1.25 reads or writes outside a buffer, fails an assertion or uses freed
//! memory; D17 (f): an output that is the input) and one stale `errno` of `view` that the
//! phase 5a differential found. Each refusal was reproduced on the reference binary first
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

/// One BAM record (`flag`, `tid`, `pos`, a `n`M CIGAR or the CIGAR given, SEQ as text, all
/// qualities 30, then the aux bytes as they are).
struct R<'a> {
    name: &'a str,
    flag: u16,
    tid: i32,
    pos: i32,
    cigar: &'a [u32],
    seq: &'a [u8],
    aux: &'a [u8],
}

fn nt16(c: u8) -> u8 {
    match c {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'=' => 0,
        _ => 15,
    }
}

/// A BAM over `c1` (LN 100) with the records given.
fn bam(recs: &[R<'_>]) -> Vec<u8> {
    let text = "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:c1\tLN:100\n";
    let mut d = b"BAM\x01".to_vec();
    d.extend_from_slice(&u32::try_from(text.len()).expect("text").to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&1u32.to_le_bytes());
    d.extend_from_slice(&3u32.to_le_bytes());
    d.extend_from_slice(b"c1\0");
    d.extend_from_slice(&100u32.to_le_bytes());
    for x in recs {
        let mut r = Vec::new();
        r.extend_from_slice(&x.tid.to_le_bytes());
        r.extend_from_slice(&x.pos.to_le_bytes());
        r.push(u8::try_from(x.name.len() + 1).expect("name"));
        r.push(60); // mapq
        r.extend_from_slice(&4680u16.to_le_bytes()); // bin
        r.extend_from_slice(&u16::try_from(x.cigar.len()).expect("cig").to_le_bytes());
        r.extend_from_slice(&x.flag.to_le_bytes());
        r.extend_from_slice(&u32::try_from(x.seq.len()).expect("seq").to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(x.name.as_bytes());
        r.push(0);
        for c in x.cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        for p in x.seq.chunks(2) {
            r.push((nt16(p[0]) << 4) | p.get(1).map_or(0, |&c| nt16(c)));
        }
        r.extend(std::iter::repeat_n(30u8, x.seq.len()));
        r.extend_from_slice(x.aux);
        d.extend_from_slice(&u32::try_from(r.len()).expect("rec").to_le_bytes());
        d.extend_from_slice(&r);
    }
    bgzf_stored(&d)
}

const M: u32 = 0; // BAM_CMATCH
const H: u32 = 5; // BAM_CHARD_CLIP

/// Ledger D4: `fixmate -M` reads the `MN` value with `bam_aux2i` although `find_tags` found
/// it as a fragment at the end of the aux data (`bam_aux_next` stops there with "Corrupted
/// aux data"): two of its four bytes lie past the record. The reference reads them from
/// whatever follows in its buffer. Refused.
#[test]
fn fixmate_refuses_an_mn_value_that_ends_past_the_record() {
    let tmp = tempfile::tempdir().expect("tmp");
    let aux: &[u8] = b"MMZC+m,0;\0MLBC\x01\x00\x00\x00\x0aMNi\x0a\x00";
    let f = write(
        tmp.path(),
        "mn.bam",
        &bam(&[R {
            name: "r1",
            flag: 0,
            tid: 0,
            pos: 9,
            cigar: &[(10 << 4) | M],
            seq: b"ACGTACGTAC",
            aux,
        }]),
    );
    let r = run(&["fixmate", "-M", "-O", "sam", &f, "-"]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains(
            "samtools fixmate: Read 'r1': its MN tag ends past the end of the record \
             (samtools 1.25 reads or writes outside the record here); refused"
        ),
        "{}",
        s(&r.err)
    );
    // without -M the tags are never looked at: the record goes through
    let r = run(&["fixmate", "--no-PG", "-O", "sam", &f, "-"]);
    assert_eq!(r.code, 1, "{}", s(&r.err)); // its corrupt aux data cannot be printed as SAM
    let r = run(&["fixmate", "--no-PG", &f, "-"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
}

/// Ledger D4: `trim_MM` of a supplementary read walks its `MM` string up to a NUL; an `MM`
/// tag at the end of the data without one (`find_tags` takes it, `skip_aux` stops at the end
/// of the data) makes C read past the record. Refused; a terminated one is trimmed.
#[test]
fn fixmate_refuses_an_mm_string_without_its_nul() {
    let tmp = tempfile::tempdir().expect("tmp");
    let prim: &[u8] = b"MMZC+m,0,1;\0MLBC\x02\x00\x00\x00\x0a\x14";
    let mk = |sup_aux: &[u8]| {
        bam(&[
            R {
                name: "r1",
                flag: 0,
                tid: 0,
                pos: 9,
                cigar: &[(10 << 4) | M],
                seq: b"ACCGTCCGTA",
                aux: prim,
            },
            R {
                name: "r1",
                flag: 2048,
                tid: 0,
                pos: 49,
                cigar: &[(2 << 4) | H, (8 << 4) | M],
                seq: b"CGTCCGTA",
                aux: sup_aux,
            },
        ])
    };
    let good = write(
        tmp.path(),
        "good.bam",
        &mk(b"MLBC\x02\x00\x00\x00\x0a\x14MMZC+m,0,1;\0"),
    );
    let r = run(&["fixmate", "--no-PG", "-M", "-O", "sam", &good, "-"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    // the C before the clip is gone from the supplementary's MM and ML (and MN set)
    assert!(
        s(&r.out).contains("\t2H8M\t*\t0\t0\tCGTCCGTA\t????????\tML:B:C,20\tMM:Z:C+m,1;\tMN:i:8\n"),
        "{}",
        s(&r.out)
    );
    let bad = write(
        tmp.path(),
        "bad.bam",
        &mk(b"MLBC\x02\x00\x00\x00\x0a\x14MMZC+m,0,1;"),
    );
    let r = run(&["fixmate", "--no-PG", "-M", "-O", "sam", &bad, "-"]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains(
            "Read 'r1': its MM tag has no NUL inside the record (samtools 1.25 reads or \
             writes outside the record here); refused"
        ),
        "{}",
        s(&r.err)
    );
}

/// `fix_MM` on a primary without clips takes an `MN` of 0 as "no MN" and sets it to the
/// sequence length (`MNi <= 0`); the reference binary printed exactly this line.
#[test]
fn fixmate_sets_an_mn_of_zero_on_a_primary() {
    let tmp = tempfile::tempdir().expect("tmp");
    let f = write(
        tmp.path(),
        "mn0.sam",
        b"@SQ\tSN:c1\tLN:68\n\
m\t0\tc1\t5\t30\t10M\t*\t0\t0\tACGCCGTACC\tIIIIIIIIII\tMN:i:0\tMM:Z:C+m,0,1;\tML:B:C,10,20\n",
    );
    let r = run(&["fixmate", "--no-PG", "-M", "-O", "sam", &f, "-"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert_eq!(
        s(&r.out),
        "@SQ\tSN:c1\tLN:68\n\
m\t0\tc1\t5\t30\t10M\t*\t0\t0\tACGCCGTACC\tIIIIIIIIII\tMN:i:10\tMM:Z:C+m,0,1;\tML:B:C,10,20\n"
    );
}

/// Ledger D4: `fixmate` asserts `a->core.tid >= 0` in `plausibly_properly_paired` for a read
/// flagged as mapped without a reference, which only `-z` without `pos`/`unmap` lets through
/// (the reference prints "Assertion failed" and aborts). Refused; the default sanitizer
/// marks the read unmapped and the pair goes through.
#[test]
fn fixmate_refuses_where_its_assertion_fails() {
    let tmp = tempfile::tempdir().expect("tmp");
    // only a BAM holds a read without reference that is not flagged unmapped (the SAM
    // parser sets the flag)
    let f = write(
        tmp.path(),
        "a.bam",
        &bam(&[
            R {
                name: "a",
                flag: 65,
                tid: -1,
                pos: 4,
                cigar: &[(10 << 4) | M],
                seq: b"ACGTACGTTA",
                aux: b"",
            },
            R {
                name: "a",
                flag: 129,
                tid: 0,
                pos: 29,
                cigar: &[(10 << 4) | M],
                seq: b"CTAGCATCGA",
                aux: b"",
            },
        ]),
    );
    let r = run(&["fixmate", "-z", "off", "-O", "sam", &f, "-"]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains("with the failed assertion `a->core.tid >= 0`); refused"),
        "{}",
        s(&r.err)
    );
    let r = run(&["fixmate", "--no-PG", "-O", "sam", &f, "-"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(
        s(&r.out).contains("a\t69\tc1\t30\t0\t*\t=\t30\t0\t"),
        "{}",
        s(&r.out)
    );
}

/// Ledger D4: `calmd` reads `ref[-1]` for a read mapped at position -1 (only a BAM holds
/// one): the byte in front of the reference buffer. Refused.
#[test]
fn calmd_refuses_a_read_before_the_first_base() {
    let tmp = tempfile::tempdir().expect("tmp");
    let fa = write(tmp.path(), "c.fa", b">c1\nACGTACGTACGTACGTACGT\n");
    let f = write(
        tmp.path(),
        "neg.bam",
        &bam(&[R {
            name: "r1",
            flag: 0,
            tid: 0,
            pos: -1,
            cigar: &[(4 << 4) | M],
            seq: b"ACGT",
            aux: b"",
        }]),
    );
    let r = run(&["calmd", "--no-PG", &f, &fa]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains(
            "samtools calmd: Read 'r1': it is mapped before the first base of its reference"
        ),
        "{}",
        s(&r.err)
    );
    // at position 0 it is computed
    let f0 = write(
        tmp.path(),
        "zero.bam",
        &bam(&[R {
            name: "r1",
            flag: 0,
            tid: 0,
            pos: 0,
            cigar: &[(4 << 4) | M],
            seq: b"ACGA",
            aux: b"",
        }]),
    );
    let r = run(&["calmd", "--no-PG", &f0, &fa]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(s(&r.out).contains("\tNM:i:1\tMD:Z:3T0\n"), "{}", s(&r.out));
}

/// Ledger D17: `depad` takes a base stored as `=` for a gap (in the reference too when it is
/// embedded), so SEQ no longer fits the CIGAR: samtools 1.25 gives r0 `1M1D1I2M` here and
/// refuses its own output ("CIGAR and query sequence are of different length").
#[test]
fn depad_takes_an_equal_sign_for_a_base() {
    let tmp = tempfile::tempdir().expect("tmp");
    let fa = write(tmp.path(), "p.fa", b">p1\nAC*GT**ACGTTA-CG\n");
    let reads = "r0\t0\tp1\t1\t30\t5M\t*\t0\t0\tA=AGT\t*\n\
                 r1\t0\tp1\t3\t30\t2M\t*\t0\t0\t==\t*\n";
    let head = "@SQ\tSN:p1\tLN:16\n";
    let sam = write(tmp.path(), "s.sam", format!("{head}{reads}").as_bytes());
    let r = run(&["depad", "--no-PG", "-T", &fa, "-s", &sam]);
    assert_eq!((r.code, s(&r.err)), (0, String::new()));
    let body = "r0\t0\tp1\t1\t30\t2M1I2M\t*\t0\t0\tA=AGT\t*\n\
                r1\t0\tp1\t3\t30\t1I1M\t*\t0\t0\t==\t*\n";
    assert_eq!(s(&r.out), format!("@SQ\tSN:p1\tLN:12\n{body}"));
    let back = write(tmp.path(), "b.sam", &r.out);
    let r = run(&["view", "-c", &back]);
    assert_eq!((r.code, s(&r.out)), (0, "2\n".into()), "{}", s(&r.err));
    // the reference among the reads, a base of it unknown
    let embedded = "p1\t0\tp1\t1\t0\t2M1D2M2D6M1D2M\t*\t0\t0\tA=GTACGTTACG\t*\n";
    let sam = write(
        tmp.path(),
        "e.sam",
        format!("{head}{embedded}{reads}").as_bytes(),
    );
    let r = run(&["depad", "--no-PG", "-s", &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert!(s(&r.out).ends_with(body), "{}", s(&r.out));
}

/// Ledger D4: `depad` on a mapped read whose CIGAR has no reference length reads the first
/// byte of a buffer that holds nothing for it: a NULL pointer when it is the first such
/// buffer use (the reference dies with an access violation), else what an earlier read left
/// there (the reference writes the CIGAR `5S1M5S` for `5S`). `-s` after `-u` or `-1` fails an
/// assertion in C. Both refused.
#[test]
fn depad_refuses_where_c_has_no_defined_result() {
    let tmp = tempfile::tempdir().expect("tmp");
    let fa = write(tmp.path(), "p.fa", b">p1\nAC*GT**ACGTTA-CG\n");
    let sam = write(
        tmp.path(),
        "s.sam",
        b"@SQ\tSN:p1\tLN:16\n\
r0\t0\tp1\t1\t30\t5M\t*\t0\t0\tACAGT\t*\n\
r1\t0\tp1\t5\t30\t5S\t*\t0\t0\tACGTA\t*\n",
    );
    let r = run(&["depad", "-T", &fa, "-s", &sam]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains("Read 'r1': its CIGAR has no reference length"),
        "{}",
        s(&r.err)
    );
    // the read before it is written
    assert!(
        s(&r.out).contains("r0\t0\tp1\t1\t30\t2M1I2M\t"),
        "{}",
        s(&r.out)
    );
    let r = run(&["depad", "-u", "-s", &sam]);
    assert_eq!(r.code, 1);
    assert_eq!(
        s(&r.err),
        "[depad] ERROR: -s cannot follow -u or -1 (samtools 1.25 stops here with the failed \
         assertion `compress_level == -1'); refused\n"
    );
    let r = run(&["depad", "-1", "-s", &sam]);
    assert_eq!(r.code, 1);
    // -s first is fine
    let r = run(&["depad", "-s", "-u", "-T", &fa, &sam]);
    assert_eq!(r.code, 1, "{}", s(&r.err)); // r1 again
    assert!(!s(&r.err).contains("compress_level"));
}

/// Ledger D4: paired `rmdup` frees the best read of each position when the next position
/// starts, but its key stays in the hash; a later read with the same key (an input out of
/// position order) makes C use freed memory. Refused; in position order the same reads go
/// through.
#[test]
fn rmdup_refuses_a_key_of_a_freed_read() {
    let tmp = tempfile::tempdir().expect("tmp");
    let un = write(
        tmp.path(),
        "u.sam",
        b"@SQ\tSN:c1\tLN:68\n\
a1\t99\tc1\t9\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n\
a2\t99\tc1\t5\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n\
a3\t99\tc1\t9\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n",
    );
    let r = run(&["rmdup", "--no-PG", "--output-fmt", "sam", &un, "-"]);
    assert_eq!(r.code, 1, "{}", s(&r.err));
    assert!(
        s(&r.err).contains("read 'a3' has the key of a read already written"),
        "{}",
        s(&r.err)
    );
    let so = write(
        tmp.path(),
        "s.sam",
        b"@SQ\tSN:c1\tLN:68\n\
a2\t99\tc1\t5\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n\
a1\t99\tc1\t9\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n\
a3\t99\tc1\t9\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n",
    );
    let r = run(&["rmdup", "--no-PG", "--output-fmt", "sam", &so, "-"]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    assert_eq!(
        s(&r.err),
        "[bam_rmdup_core] processing reference c1...\n\
[bam_rmdup_core] 1 / 3 = 0.3333 in library '\t'\n"
    );
}

/// `depad` computes the bin of every moved read again: a read at padded position 16391
/// behind 100 pads lands at 16291 and so in bin 4681, not in the 4682 of its padded position
/// (the reference binary wrote pos 16290 and bin 4681 into its BAM).
#[test]
fn depad_recomputes_the_bin_of_a_moved_read() {
    use std::io::Read;
    let tmp = tempfile::tempdir().expect("tmp");
    let mut fa = b">p1\n".to_vec();
    fa.extend(std::iter::repeat_n(b'*', 100));
    fa.extend(std::iter::repeat_n(b'A', 16400));
    fa.push(b'\n');
    let fa = write(tmp.path(), "bin.fa", &fa);
    let sam = write(
        tmp.path(),
        "bin.sam",
        b"@SQ\tSN:p1\tLN:16500\nr1\t0\tp1\t16391\t30\t5M\t*\t0\t0\tAAAAA\t*\n",
    );
    let r = run(&["depad", "--no-PG", "-T", &fa, &sam]);
    assert_eq!(r.code, 0, "{}", s(&r.err));
    let mut d = Vec::new();
    flate2::read::MultiGzDecoder::new(&r.out[..])
        .read_to_end(&mut d)
        .expect("bgzf");
    let u32at = |p: usize| u32::from_le_bytes([d[p], d[p + 1], d[p + 2], d[p + 3]]) as usize;
    let mut p = 8 + u32at(4);
    let n = u32at(p);
    p += 4;
    for _ in 0..n {
        p += 4 + u32at(p) + 4;
    }
    // block_size, refID, pos, l_read_name, mapq, bin
    assert_eq!(u32at(p + 8), 16290);
    assert_eq!(u16::from_le_bytes([d[p + 14], d[p + 15]]), 4681);
}

/// Ledger D17 (f): `fixmate IN IN`, `rmdup IN IN` and `depad -o IN IN` are refused before
/// the output is opened (samtools 1.25 truncates the input while it reads it); the input is
/// left as it was.
#[test]
fn an_output_that_is_the_input_is_refused() {
    let tmp = tempfile::tempdir().expect("tmp");
    let body: &[u8] = b"@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:c1\tLN:68\n\
a\t99\tc1\t5\t30\t10M\t=\t30\t35\tACGTACGTTA\tIIIIIIIIII\n";
    let f = write(tmp.path(), "x.sam", body);
    for a in [
        vec!["fixmate", f.as_str(), f.as_str()],
        vec!["rmdup", f.as_str(), f.as_str()],
        vec!["depad", "-s", "-o", f.as_str(), f.as_str()],
    ] {
        let r = run(&a);
        assert_eq!(r.code, 1, "{a:?}: {}", s(&r.err));
        assert!(
            s(&r.err).contains("is the same file as the input"),
            "{a:?}: {}",
            s(&r.err)
        );
        assert_eq!(std::fs::read(&f).expect("read"), body, "{a:?}");
    }
}

/// Found by the phase 5a differential: `fai_path` asks `stat`
/// for `FA.csi` first (`hts_idx_check_local`), so `view -T FA --write-index` to an output
/// that cannot be indexed prints the `ENOENT` it leaves, as the reference does; without
/// `-T` there is none.
#[test]
fn view_prints_the_errno_its_fai_path_leaves() {
    let tmp = tempfile::tempdir().expect("tmp");
    let fa = write(tmp.path(), "c.fa", b">c1\nACGTACGTACGT\n");
    let sam = write(tmp.path(), "x.sam", b"@SQ\tSN:c1\tLN:12\n");
    let out = tmp.path().join("o.sam").to_string_lossy().into_owned();
    let r = run(&["view", "--write-index", "-T", &fa, "-o", &out, &sam]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).ends_with(".csi\" for writing: No such file or directory\n"),
        "{}",
        s(&r.err)
    );
    let r = run(&["view", "--write-index", "-o", &out, &sam]);
    assert!(s(&r.err).ends_with(".csi\" for writing\n"), "{}", s(&r.err));
    // and depad, which calls the same fai_path
    let r = run(&["depad", "-s", "-T", &fa, "-o", &out, "--write-index", &sam]);
    assert_eq!(r.code, 1);
    assert!(
        s(&r.err).ends_with(".csi\" for writing: No such file or directory\n"),
        "{}",
        s(&r.err)
    );
}

/// Ledger D17: a read clipped at the end of its contig (`fixmate`, `view -z`) gets a clip of
/// as many bases as are left. samtools 1.25 counts deleted and skipped positions and padding
/// too: `a` becomes `5M3D10S` with ten bases there, exit 0, and the file ends at that record
/// for every reader ("CIGAR and query sequence lengths differ").
#[test]
fn a_clip_at_the_contig_end_counts_bases_only() {
    let tmp = tempfile::tempdir().expect("tmp");
    let reads = [
        ("a", "5M8D5M", 10, "5M3D5S"),
        ("b", "4M20N6M", 10, "4M4N6S"),
        ("c", "10M2I1D3M", 15, "8M7S"),
        ("d", "10M1P5M3H", 15, "8M7S3H"),
        ("e", "10M5N", 10, "8M2S"),
        ("f", "6M5N", 6, "6M2N"),
        ("g", "12M", 12, "8M4S"),
        ("h", "3S8M2D", 11, "3S8M2D"),
    ];
    let mut sam = "@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:c\tLN:15\n".to_string();
    for (name, cigar, n, _) in &reads {
        let (pos, seq) = (if *name == "h" { 6 } else { 8 }, "ACGTACGTTAGGCAT");
        sam.push_str(&format!(
            "{name}\t0\tc\t{pos}\t30\t{cigar}\t*\t0\t0\t{}\t*\n",
            &seq[..*n]
        ));
    }
    let f = write(tmp.path(), "in.sam", sam.as_bytes());
    let bam = tmp.path().join("o.bam").to_string_lossy().into_owned();
    for a in [
        vec!["fixmate", "--no-PG", "-O", "bam", &f, &bam],
        vec!["view", "--no-PG", "-b", "-z", "on", "-o", &bam, &f],
    ] {
        let r = run(&a);
        assert_eq!(r.code, 0, "{a:?}: {}", s(&r.err));
        // read back, which checks that every CIGAR fits its bases
        let r = run(&["view", &bam]);
        assert_eq!(r.code, 0, "{a:?}: {}", s(&r.err));
        let got: Vec<String> = s(&r.out)
            .lines()
            .filter_map(|l| l.split('\t').nth(5).map(str::to_string))
            .collect();
        let want: Vec<&str> = reads.iter().map(|x| x.3).collect();
        assert_eq!(got, want, "{a:?}");
    }
}

/// Ledger D17 (q): `view -o X -U X` writes one file through two handles, and samtools 1.25
/// leaves the records of one of them, exit 0. Refused before a record is written, by any
/// spelling of the name.
#[test]
fn view_refuses_two_sides_in_one_file() {
    let tmp = tempfile::tempdir().expect("tmp");
    let line = |n: &str, flag: u32| format!("{n}\t{flag}\tc\t5\t30\t4M\t*\t0\t0\tACGT\t*\n");
    let head = "@SQ\tSN:c\tLN:99\n";
    let both = format!("{head}{}{}{}", line("a", 0), line("b", 16), line("c", 0));
    let both = write(tmp.path(), "both.sam", both.as_bytes());
    let x = tmp.path().join("x.sam").to_string_lossy().into_owned();
    let same = tmp.path().join(".").join("x.sam");
    let same = same.to_string_lossy().into_owned();
    let y = tmp.path().join("y.sam").to_string_lossy().into_owned();
    for u in [&x, &same] {
        let r = run(&["view", "-F", "16", "-o", &x, "-U", u, &both]);
        assert_eq!(r.code, 1, "{}", s(&r.err));
        assert!(
            s(&r.err).starts_with("samtools view: output files \"")
                && s(&r.err).contains("are the same file (samtools 1.25"),
            "{}",
            s(&r.err)
        );
    }
    let r = run(&["view", "-F", "16", "-o", &x, "-U", &y, &both]);
    assert_eq!((r.code, s(&r.err)), (0, String::new()));
    assert_eq!(std::fs::read_to_string(&x).expect("x").lines().count(), 2);
    assert_eq!(std::fs::read_to_string(&y).expect("y").lines().count(), 1);
}
