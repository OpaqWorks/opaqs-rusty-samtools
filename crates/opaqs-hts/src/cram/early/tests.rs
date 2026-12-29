//! CRAM files read with worker threads and without: the same calls give the same records,
//! return values and messages, whatever the reference is and whatever is wrong with the
//! file; and the workers' slices are in fact taken.
use super::{ADOPTED, BUILT};
use crate::cram::encode::watch;
use crate::hfile::StdinSource;
use crate::htsfile::HtsFile;
use crate::log::Log;
use crate::record::Bam1;
use crate::samout::{OutFmt, SamOut};
use crate::tpool::Pool;
use std::fmt::Write as _;
use std::path::Path;
use std::sync::atomic::Ordering;
use std::sync::{Mutex, PoisonError};

/// The tests count what is adopted: one at a time.
static ONE: Mutex<()> = Mutex::new(());

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 32) as usize % n
    }
}

const LENS: [usize; 4] = [60_000, 9_000, 400, 300];

/// Writes `ref.fa` and its index; the sequences.
fn reference(dir: &Path, r: &mut Rng) -> Vec<String> {
    let seqs: Vec<String> = LENS
        .iter()
        .map(|&n| {
            (0..n)
                .map(|_| char::from(b"ACGT"[r.below(4)]))
                .collect::<String>()
        })
        .collect();
    let (mut fa, mut fai) = (String::new(), String::new());
    for (i, s) in seqs.iter().enumerate() {
        let _ = writeln!(fa, ">c{i}");
        let _ = writeln!(fai, "c{i}\t{}\t{}\t50\t51", s.len(), fa.len());
        for l in s.as_bytes().chunks(50) {
            let _ = writeln!(fa, "{}", String::from_utf8_lossy(l));
        }
    }
    std::fs::write(dir.join("ref.fa"), fa).expect("fasta");
    std::fs::write(dir.join("ref.fa.fai"), fai).expect("fai");
    seqs
}

/// Reads along the references; `sorted` by coordinate, else in no order.
fn sam(seqs: &[String], r: &mut Rng, n: usize, sorted: bool) -> String {
    let mut at: Vec<(usize, usize)> = (0..n)
        .map(|_| {
            let t = [0, 0, 0, 0, 1, 1, 2, 3, 4][r.below(9)];
            (t, r.below(seqs.get(t).map_or(1, |s| s.len() - 60)))
        })
        .collect();
    let so = if sorted {
        at.sort_unstable();
        "coordinate"
    } else {
        "unsorted"
    };
    let mut o = format!("@HD\tVN:1.6\tSO:{so}\n");
    for (i, l) in LENS.iter().enumerate() {
        let _ = writeln!(o, "@SQ\tSN:c{i}\tLN:{l}");
    }
    o += "@RG\tID:g\tSM:s\n";
    for (i, &(t, p)) in at.iter().enumerate() {
        let Some(s) = seqs.get(t) else {
            let _ = writeln!(o, "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTN\t*\tRG:Z:g");
            continue;
        };
        let mut b = s.as_bytes()[p..p + 60].to_vec();
        if r.below(3) == 0 {
            b[r.below(60)] = b'N';
        }
        let cigar = ["60M", "5S55M", "20M2I38M", "30M4D30M"][r.below(4)];
        let q: String = (0..60)
            .map(|_| char::from(33 + r.below(40) as u8))
            .collect();
        let _ = writeln!(
            o,
            "r{i}\t0\tc{t}\t{}\t60\t{cigar}\t*\t0\t0\t{}\t{q}\tRG:Z:g\tXI:i:{i}",
            p + 1,
            String::from_utf8_lossy(&b)
        );
    }
    o
}

/// `view -C -O cram,OPTIONS -T ref.fa`: the file.
fn write_cram(dir: &Path, text: &str, options: &[(&str, &str)]) -> Vec<u8> {
    written(dir, text, options, 0).0
}

/// The same with `-@ threads`, and what was said.
fn written(dir: &Path, text: &str, options: &[(&str, &str)], threads: i32) -> (Vec<u8>, String) {
    let mut said = Vec::new();
    let mut log = Log::new(&mut said);
    let mut src = text.as_bytes();
    let mut fp =
        HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
    let mut h = fp.hdr_read(&mut log).expect("header");
    let f = OutFmt {
        format: "cram".into(),
        specific: options
            .iter()
            .map(|(k, v)| ((*k).into(), (*v).into()))
            .collect(),
        pool: Pool::new(threads),
        ..OutFmt::default()
    };
    let path = dir.join("x.cram");
    let path = path.to_str().expect("name");
    let mut o = SamOut::open(path, "wc", &f, None, 4096, &mut log).expect("open");
    let fa = dir.join("ref.fa");
    o.set_fai_filename(fa.to_str().expect("name"), &mut log)
        .expect("reference");
    o.hdr_write_log(&h, &mut log).expect("header");
    let mut b = Bam1::default();
    let mut i = 0;
    while fp.read1(&mut h, &mut b, &mut log) >= 0 {
        i += 1;
        if let Err(e) = o.write1(&h, &b, &mut log) {
            log.warning("write", format!("{i} {e:?}"));
            break;
        }
        if i == 1234 {
            o.settle().expect("settle");
        }
    }
    let r = o.close_log(&mut log);
    log.warning("close", format!("{r}"));
    drop(fp);
    let said = String::from_utf8_lossy(&said).into_owned();
    (std::fs::read(path).expect("file"), said)
}

/// A CRAM file written with worker threads is the file written without, and what is said is
/// the same: over enough containers for the metrics to choose the methods more than once,
/// from mapped to unmapped reads and back, with a container that is written again off its
/// reference (ledger D17) and with a read that is refused.
#[test]
fn writing_with_workers_is_writing_without() {
    let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path();
    let mut r = Rng(0x7ead);
    let seqs = reference(dir, &mut r);
    let kinds: [&[(&str, &str)]; 6] = [
        &[],
        &[("no_ref", "1"), ("level", "7")],
        &[("embed_ref", "2")],
        &[("version", "3.1"), ("small", "1")],
        &[("slices_per_container", "3"), ("lossy_names", "1")],
        &[("version", "2.1"), ("use_bzip2", "1")],
    ];
    let unmapped: String = (0..1000)
        .map(|i| format!("v{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTNACG\tI!IIIIII\tXQ:Z:{i}\n"))
        .collect();
    for (k, kind) in kinds.iter().enumerate() {
        let mut o = vec![("seqs_per_slice", "20")];
        o.extend(*kind);
        let mut text = sam(&seqs, &mut r, 2500, k != 3);
        text += &unmapped;
        for i in 0..900 {
            // the last contig is 300 long
            let (at, q) = (1 + i / 4, "I".repeat(60));
            let past = if i == 600 { 260 } else { at };
            let s = "A".repeat(60);
            let _ = writeln!(text, "w{i}\t0\tc3\t{past}\t9\t60M\t*\t0\t0\t{s}\t{q}");
        }
        if k == 1 {
            // a name with a NUL is refused (ledger D17); nothing after it is written
            text = text.replacen("w700\t", "w7\u{0}0\t", 1);
        }
        let want = written(dir, &text, &o, 0);
        let before = watch::TAKEN.load(Ordering::Relaxed);
        // the last time some of the workers' containers are encoded once more, as if one had
        // had something to say
        for (n, doubt) in [(1, false), (3, false), (8, false), (4, true)] {
            watch::DOUBT.store(doubt, Ordering::Relaxed);
            let got = written(dir, &text, &o, n);
            watch::DOUBT.store(false, Ordering::Relaxed);
            assert_eq!(got.1, want.1, "{kind:?}, {n} threads, doubt {doubt}");
            assert!(
                got.0 == want.0,
                "{kind:?}, {n} threads, doubt {doubt}: another file"
            );
        }
        let taken = watch::TAKEN.load(Ordering::Relaxed) - before;
        // a file without an order gets containers of several contigs, and names are only
        // dropped by the main thread
        assert_eq!(taken > 300, k != 3 && k != 4, "{kind:?}: {taken}");
    }
}

/// `embed_ref=2`: where no reference can be made from the reads, C changes its ways for the
/// containers to come. The main thread has to know at once; the workers only get what they
/// can do.
#[test]
fn a_reference_that_cannot_be_made_is_no_work_for_a_worker() {
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path();
    let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
    let mut r = Rng(0x5eed);
    let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:200000000\n@RG\tID:g\n";
    for case in 0..6 {
        let mut text = head.to_string();
        let mut at = 1000;
        for i in 0..2000 {
            let odd = i % 400 == 399;
            at += match case {
                // few bases for so many places, and a gap no buffer spans
                0 if odd => 20_000,
                1 if i % 800 == 799 => 70_000_000,
                _ => r.below(9),
            };
            // back a little: the reads are not in order
            let pos = if case == 2 && odd { at - 90 } else { at };
            let (cigar, md) = match case {
                3 if odd => ("20M4D", "20^ACGT"),
                4 if odd => ("20M", "900000000"),
                5 if odd => ("20M", "5^A15"),
                _ => ("20M", "20"),
            };
            let s: String = (0..20).map(|_| char::from(b"ACGT"[r.below(4)])).collect();
            let q = "I".repeat(20);
            let _ = writeln!(
                text,
                "r{i}\t0\tc\t{pos}\t9\t{cigar}\t*\t0\t0\t{s}\t{q}\tMD:Z:{md}\tNM:i:0\tRG:Z:g"
            );
        }
        std::fs::write(dir.join("ref.fa"), ">none\nA\n").expect("fasta");
        for per_slice in ["7", "50"] {
            let o = [("embed_ref", "2"), ("seqs_per_slice", per_slice)];
            let want = written(dir, &text, &o, 0);
            for n in [1, 5] {
                let got = written(dir, &text, &o, n);
                assert_eq!(
                    got.1, want.1,
                    "case {case}, {per_slice} a slice, {n} threads"
                );
                assert!(
                    got.0 == want.0,
                    "case {case}, {per_slice}, {n} threads: another file"
                );
            }
        }
    }
}

/// Everything a reader gets and says; `fields`: `required_fields`.
fn reads(dir: &Path, fields: Option<i64>, threads: i32, seek: bool) -> String {
    crate::cram::decode::a_new_run();
    let mut said = Vec::new();
    let mut calls = String::new();
    {
        let mut log = Log::new(&mut said);
        let path = dir.join("x.cram");
        let fa = dir.join("ref.fa");
        let (path, fa) = (path.to_str().expect("name"), fa.to_str().expect("name"));
        let Ok(mut fp) = HtsFile::open(path, None, Some(fa), &mut log) else {
            return "not opened".into();
        };
        if let Some(f) = fields {
            fp.set_cram_opt("required_fields", f, b"", &mut log).ok();
        }
        fp.set_threads(Pool::new(threads).as_ref());
        let Ok(mut h) = fp.hdr_read(&mut log) else {
            return "no header".into();
        };
        let mut b = Bam1::default();
        for part in 0..=usize::from(seek) {
            if part == 1 {
                let c = fp.cram_mut().expect("cram");
                let at = c.first_container;
                let _ = writeln!(calls, "seek {}", c.pseek(at));
            }
            let mut bad = 0;
            for i in 0.. {
                if bad == 2 || (seek && part == 0 && i == 700) {
                    break;
                }
                let r = fp.read1(&mut h, &mut b, &mut log);
                let e = (r, fp.errno_event.take());
                log.warning("read", format!("{e:?}"));
                let _ = writeln!(calls, "{e:?} {b:?}");
                bad += usize::from(r < 0);
            }
        }
        let _ = writeln!(calls, "{}", fp.close_log(&mut log));
    }
    calls + &String::from_utf8_lossy(&said)
}

fn same(dir: &Path, fields: Option<i64>, seek: bool, what: &str) -> usize {
    let want = reads(dir, fields, 0, seek);
    let before = ADOPTED.load(Ordering::Relaxed);
    for n in [1, 3, 8] {
        let got = reads(dir, fields, n, seek);
        if got != want {
            let d = (got.lines().zip(want.lines())).find(|(a, b)| a != b);
            panic!("{what}, {n} threads: {d:?}");
        }
    }
    ADOPTED.load(Ordering::Relaxed) - before
}

#[test]
fn slices_decoded_by_workers_are_the_readers() {
    let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path();
    let mut r = Rng(0x00c0_ffee);
    let seqs = reference(dir, &mut r);
    let kinds: [&[(&str, &str)]; 7] = [
        &[],
        &[("no_ref", "1")],
        &[("embed_ref", "1")],
        &[("embed_ref", "2")],
        &[("multi_seq_per_slice", "1")],
        &[("lossy_names", "1")],
        &[("version", "2.1"), ("slices_per_container", "3")],
    ];
    for sorted in [true, false] {
        for kind in kinds {
            let mut o = vec![("seqs_per_slice", "100")];
            o.extend(kind);
            let text = sam(&seqs, &mut r, 3000, sorted);
            let whole = write_cram(dir, &text, &o);
            let what = format!("{kind:?}, sorted {sorted}");
            // 30 slices, read with three pools; a sorted file's slices of several contigs
            // mostly find a sequence gone from memory again, and those of a file without an
            // order are all handed out (so short is the file) when few are loaded
            let built = BUILT.load(Ordering::Relaxed);
            let taken = same(dir, None, false, &what);
            // the workers have made the reads of every one
            assert_eq!(BUILT.load(Ordering::Relaxed) - built, taken, "{what}");
            let has = |o: &str| kind.iter().any(|k| k.0 == o);
            let several = has("multi_seq_per_slice");
            let few = if sorted {
                several
            } else {
                !several && !has("no_ref")
            };
            assert!(
                taken >= if few { 1 } else { 45 },
                "{what}: {taken} slices taken"
            );
            same(dir, None, true, &format!("{what}, seek"));
            // FLAG and POS only, and all but SEQ
            let taken = same(dir, Some(0xa), false, &format!("{what}, few fields"));
            // (no reference is needed for these)
            assert!(taken >= 45, "{what}, few fields: {taken} slices taken");
            same(dir, Some(0x5ff), false, &format!("{what}, no SEQ"));
            for _ in 0..6 {
                let mut d = whole.clone();
                match r.below(3) {
                    0 => d.truncate(d.len() - r.below(d.len() / 2)),
                    _ => {
                        let at = d.len() / 20 + r.below(d.len() * 9 / 10);
                        d[at] ^= 1 << r.below(8);
                    }
                }
                std::fs::write(dir.join("x.cram"), &d).expect("write");
                same(dir, None, false, &format!("{what}, damaged"));
            }
        }
    }
}

/// The reference is not that of the file, or is gone: the messages come at the same record.
#[test]
fn a_wrong_reference_is_told_as_without_workers() {
    let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path();
    let mut r = Rng(0xabcd);
    let seqs = reference(dir, &mut r);
    let text = sam(&seqs, &mut r, 3000, true);
    write_cram(dir, &text, &[("seqs_per_slice", "100")]);
    let fa = dir.join("ref.fa");
    let good = std::fs::read(&fa).expect("fasta");
    for at in [30_000, 50_000, good.len() - 20] {
        let mut bad = good.clone();
        bad[at] = if bad[at] == b'A' { b'C' } else { b'A' };
        std::fs::write(&fa, bad).expect("write");
        same(dir, None, false, "another base");
        std::fs::write(&fa, &good[..at]).expect("write");
        same(dir, None, false, "a short file");
    }
    std::fs::remove_file(&fa).expect("remove");
    same(dir, None, false, "no file");
}
