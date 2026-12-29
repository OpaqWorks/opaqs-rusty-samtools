//! SAM text with worker threads against SAM text without: the same calls give the same
//! records, return values, messages, line numbers and bytes.
use super::*;
use crate::bgzfio::BgzfWriter;
use crate::hfile::StdinSource;
use crate::htsfile::HtsFile;
use crate::log::Errno;
use crate::sam::{sam_format1, sam_parse1};
use crate::samout::{OutFmt, SamOut};
use std::io::Read;
use std::panic::{AssertUnwindSafe, catch_unwind};

struct Rng(u64);

impl Rng {
    /// A number below `n`.
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 32) as usize % n
    }
    fn of<'a>(&mut self, v: &[&'a str]) -> &'a str {
        v[self.below(v.len())]
    }
}

fn rounds() -> u64 {
    std::env::var("OPAQS_MT_ROUNDS").map_or(40, |v| v.parse().expect("a number"))
}

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:5000\tAN:two\n";

/// A line; one in `odd` has something in it that is not plain.
fn line(r: &mut Rng, i: usize, odd: usize) -> String {
    let n = 1 + r.below(150);
    let seq: String = (0..n).map(|_| r.of(&["A", "C", "G", "T", "N"])).collect();
    let qual = if r.below(9) == 0 {
        "*".into()
    } else {
        "I".repeat(n)
    };
    let own = r.of(&["c1", "c2", "two", "c1", "c1"]);
    let mate = r.of(&["=", "c1", "c2", "*", "two"]);
    let aux = r.of(&[
        "",
        "\tNM:i:4\tMD:Z:10A3",
        "\tXB:B:c,1,-2,3\tXF:f:1.5\tXA:A:x",
        "\tXH:H:1AE3\tXI:i:4000000000",
        "\tXE:B:S\tXD:d:0.1",
    ]);
    let end = r.of(&["", "", "", "\r"]);
    let (p, m) = (1 + r.below(4000), 1 + r.below(4000));
    let mut l = format!("r{i}\t0\t{own}\t{p}\t60\t{n}M\t{mate}\t{m}\t5\t{seq}\t{qual}{aux}{end}");
    if r.below(odd) == 0 {
        l = match r.below(12) {
            0 => l.replace(&format!("\t{own}\t"), "\tnobody\t"),
            1 => l.replace(&format!("\t{mate}\t"), "\tno\"body\t"),
            2 => l.replace(&format!("\t{p}\t"), "\t0\t"),
            3 => l.replace(&format!("\t{m}\t"), "\t0\t"),
            4 => l.replace(&format!("\t{n}M\t"), "\t*\t"),
            5 => l.replace(&format!("\t{n}M\t"), &format!("\t{}M\t", n + 1)),
            6 => l.replace("\t60\t", "\t600\t"),
            7 => l + "\tXX:Q:1",
            8 => l.replace("\t5\t", "\tx\t"),
            9 => String::new(),
            10 => format!("@CO\t{l}"),
            // a placeholder CIGAR without its CG tag leaves an errno
            _ => l.replace(&format!("\t{n}M\t"), &format!("\t{n}S10N\t")),
        };
    }
    l + "\n"
}

fn text(r: &mut Rng, lines: usize, odd: usize) -> String {
    let mut t = String::from(HEADER);
    for i in 0..lines {
        t += &line(r, i, odd);
    }
    if r.below(3) == 0 {
        t.pop();
    }
    t
}

/// Hands out a few bytes at a time, like a pipe; never more than it is asked for.
struct Trickle<'a>(&'a [u8], usize);

impl Read for Trickle<'_> {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.len().min(out.len()).min(self.1);
        out[..n].copy_from_slice(&self.0[..n]);
        self.0 = &self.0[n..];
        Ok(n)
    }
}

/// Every read of a file until `after` reads behind the first failure, as text.
fn reads(path: Option<&str>, data: &[u8], step: usize, pool: Option<&Pool>, skip: bool) -> String {
    use std::fmt::Write as _;
    let mut said = Vec::new();
    let mut calls = String::new();
    {
        let mut log = Log::new(&mut said);
        let mut src = Trickle(data, step);
        let stdin = path.is_none().then_some(StdinSource::Stream(&mut src));
        let mut fp = HtsFile::open(path.unwrap_or("-"), stdin, None, &mut log).expect("open");
        fp.set_threads(pool);
        let mut h = fp.hdr_read(&mut log).expect("header");
        h.ignore_sam_err = skip;
        let mut b = Bam1::default();
        let mut bad = 0;
        while bad < 3 {
            let r = fp.read1(&mut h, &mut b, &mut log);
            let at = (r, fp.lineno, fp.tell(), fp.errno_event.take());
            log.warning("read", format!("{at:?}"));
            let _ = writeln!(calls, "{at:?} {b:?}");
            bad += usize::from(r < 0);
        }
    }
    calls + &String::from_utf8_lossy(&said)
}

fn bgzf(r: &mut Rng, data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut w = BgzfWriter::new(Box::new(&mut out), 1);
    let mut rest = data;
    while !rest.is_empty() {
        // blocks that end anywhere, and blocks that end with a line
        let mut n = (1 + r.below(70_000)).min(rest.len());
        if r.below(2) == 0 {
            n = rest[..n]
                .iter()
                .rposition(|&c| c == b'\n')
                .map_or(n, |k| k + 1);
        }
        w.write(&rest[..n]).expect("write");
        w.flush().expect("flush");
        rest = &rest[n..];
    }
    w.close().expect("close");
    out
}

#[test]
fn reading_lines_with_threads_is_reading_them_without() {
    let dir = tempfile::tempdir().expect("tmp");
    let path = dir.path().join("x.sam");
    let path = path.to_str().expect("name");
    for round in 0..rounds() {
        let mut r = Rng(0x9e37 + round * 7919);
        let odd = [3, 40, 100_000][r.below(3)];
        let lines = r.below(1500);
        let mut data = text(&mut r, lines, odd).into_bytes();
        if r.below(2) == 0 {
            data = bgzf(&mut r, &data);
        }
        if r.below(4) == 0 {
            data.truncate(data.len() - r.below(data.len() / 3));
        }
        std::fs::write(path, &data).expect("write");
        let skip = r.below(2) == 0;
        let step = [700, 5000, 65_536, 1 << 30][r.below(4)];
        for file in [Some(path), None] {
            let want = reads(file, &data, step, None, skip);
            for n in [1, 3, 8] {
                let pool = Pool::new(n);
                let got = reads(file, &data, step, pool.as_ref(), skip);
                assert!(
                    got == want,
                    "round {round}, {n} threads, file {file:?}, step {step}"
                );
            }
        }
    }
}

/// The workers do parse the plain lines, and leave the others.
#[test]
fn plain_lines_are_parsed_by_the_workers() {
    let mut r = Rng(5);
    let t: String = (0..200).map(|i| line(&mut r, i, 1_000_000)).collect();
    assert_eq!(Lines::parse(t.as_bytes()).parsed.len(), 200);
    let bad = "r\t0\tc1\t0\t0\t1M\t*\t0\t0\tA\tI\n";
    assert_eq!(Lines::parse(bad.as_bytes()).parsed.len(), 0);
}

fn header() -> SamHdr {
    let mut e = Vec::new();
    let mut log = Log::new(&mut e);
    let mut h = SamHdr::new();
    h.add_lines(HEADER.as_bytes(), &mut log).expect("header");
    h
}

fn record(r: &mut Rng, h: &mut SamHdr, i: usize) -> Bam1 {
    let mut b = Bam1::default();
    let mut e = Vec::new();
    let l = line(r, i, 1_000_000);
    let l = l.trim_end();
    assert_eq!(
        sam_parse1(l.as_bytes(), h, &mut b, &mut Log::new(&mut e)),
        0
    );
    b
}

/// Damages a record as a file can.
fn damage(r: &mut Rng, b: &mut Bam1) {
    match r.below(8) {
        0 => b.core.l_qname = r.below(20) as u16,
        1 => b.core.n_cigar = r.below(60) as u32,
        2 => b.core.l_qseq = r.below(400) as i32 - 50,
        3 => b
            .data
            .truncate(b.data.len() - r.below(12).min(b.data.len())),
        _ => {
            let at = b.data.len() - 1 - r.below(40).min(b.data.len() - 1);
            b.data[at] = [0, b'B', b'Z', b'i', b'c', 1, 255][r.below(7)];
        }
    }
}

/// [`formats`] is right about every record: what it lets through becomes a line without a
/// word, what it does not fails (or has no room for its qualities).
#[test]
fn a_record_that_formats_is_known_before() {
    let mut h = header();
    let mut r = Rng(77);
    let (mut good, mut bad) = (0, 0);
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    for i in 0..rounds() * 200 {
        let mut b = record(&mut r, &mut h, i as usize);
        for _ in 0..r.below(3) {
            damage(&mut r, &mut b);
        }
        let mut said = Vec::new();
        let done = catch_unwind(AssertUnwindSafe(|| {
            sam_format1(&h, &b, &mut Vec::new(), &mut Log::new(&mut said)).is_ok()
        }));
        let fine = matches!(done, Ok(true)) && said.is_empty();
        // qualities that are not there at all are a line too ("*"), left to the caller
        let short = fine && b.aux_offset() > b.data.len();
        if formats(&b) != (fine && !short) {
            std::panic::set_hook(hook);
            panic!("{fine} {b:?}");
        }
        good += u32::from(fine);
        bad += u32::from(!fine);
    }
    std::panic::set_hook(hook);
    assert!(good > 100 && bad > 100, "{good} {bad}");
}

/// Writes the records, one after the other until one is refused; the result of every call
/// and what was said, and the file.
fn written(
    path: &str,
    h: &SamHdr,
    recs: &[Bam1],
    fmt: &str,
    pool: Option<&Pool>,
) -> (String, Vec<u8>) {
    let mut said = Vec::new();
    {
        let mut log = Log::new(&mut said);
        let f = OutFmt {
            format: fmt.into(),
            bgzf: fmt == "sam.gz",
            pool: pool.cloned(),
            ..OutFmt::default()
        };
        let mut o = SamOut::open(path, "w", &f, None, 4096, &mut log).expect("open");
        o.hdr_write_log(h, &mut log).expect("header");
        for (i, b) in recs.iter().enumerate() {
            let w = o.write1(h, b, &mut log);
            if w.is_err() {
                log.warning("write", format!("{i} {w:?}"));
                break;
            }
            if i % 700 == 699 {
                o.flush_log(&mut log).expect("flush");
            }
        }
        let c = o.close_log(&mut log);
        log.warning("close", format!("{c}"));
    }
    let said = String::from_utf8_lossy(&said).into_owned();
    (said, std::fs::read(path).expect("file"))
}

#[test]
fn writing_lines_with_threads_is_writing_them_without() {
    let dir = tempfile::tempdir().expect("tmp");
    let path = dir.path().join("x.sam");
    let path = path.to_str().expect("name");
    let mut h = header();
    for round in 0..rounds() {
        let mut r = Rng(0x51_7cc1 + round * 104_729);
        let n = r.below(2500);
        let mut recs: Vec<Bam1> = (0..n).map(|i| record(&mut r, &mut h, i)).collect();
        if n > 0 && r.below(2) == 0 {
            // an aux type there is none of
            let b = &mut recs[r.below(n)];
            b.data.extend_from_slice(b"XXQ1");
        }
        for fmt in ["sam", "sam.gz"] {
            let want = written(path, &h, &recs, fmt, None);
            for n in [1, 3, 8] {
                let got = written(path, &h, &recs, fmt, Pool::new(n).as_ref());
                assert_eq!(got.0, want.0, "round {round}, {n} threads, {fmt}");
                assert!(got.1 == want.1, "round {round}, {n} threads, {fmt}");
            }
        }
    }
}

/// A full disk: the failure to write is told once, by a write, by `settle` or at the close,
/// and nothing is written after it.
#[test]
fn a_failed_write_is_told_and_ends_the_output() {
    struct Full(usize, Arc<Mutex<Vec<u8>>>);
    impl std::io::Write for Full {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            let mut v = self.1.lock().expect("lock");
            if v.len() + b.len() > self.0 {
                return Err(std::io::Error::other("full"));
            }
            v.extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut h = header();
    let mut r = Rng(9);
    let recs: Vec<Bam1> = (0..3000).map(|i| record(&mut r, &mut h, i)).collect();
    let mut whole = Vec::new();
    for room in [100, 50_000, 300_000] {
        for settle in [false, true] {
            let v = Arc::new(Mutex::new(Vec::new()));
            let mut full = Full(room, Arc::clone(&v));
            let mut said = Vec::new();
            let mut log = Log::new(&mut said);
            let f = OutFmt {
                format: "sam".into(),
                pool: Pool::new(4),
                ..OutFmt::default()
            };
            let mut o = SamOut::open("-", "w", &f, Some(&mut full), 4096, &mut log).expect("open");
            o.hdr_write_log(&h, &mut log).ok();
            let bad = (recs.iter()).position(|b| o.write1(&h, b, &mut log).is_err());
            if let Some(i) = bad {
                assert_eq!(o.write1(&h, &recs[i], &mut log), Err(Some(Errno::Io)));
            }
            let settled = !settle || o.settle().is_ok();
            assert!(bad.is_some() || !settle || !settled);
            let closed = o.close_errno(&mut log);
            assert!(bad.is_some() || !settled || closed.is_err());
            let got = v.lock().expect("lock").clone();
            if whole.is_empty() {
                let mut l = Vec::new();
                for b in &recs {
                    sam_format1(&h, b, &mut l, &mut log).expect("format");
                    whole.extend_from_slice(&l);
                    whole.push(b'\n');
                }
            }
            let body = got.len().saturating_sub(HEADER.len());
            assert!(body == 0 || got[HEADER.len()..] == whole[..body]);
        }
    }
}

/// A file on disk that takes nothing: the worker's failure is told by a later call, stays
/// with the `hFILE` for its close, and nothing is counted as under way after it.
#[test]
fn a_failed_write_of_a_worker_is_told() {
    let dir = tempfile::tempdir().expect("tmp");
    let path = dir.path().join("x.sam");
    std::fs::write(&path, b"old").expect("write");
    let mut h = header();
    let mut r = Rng(11);
    let recs: Vec<Bam1> = (0..2000).map(|i| record(&mut r, &mut h, i)).collect();
    for threads in [1, 4] {
        let mut hf = HFileW::over_file(File::open(&path).expect("open to read"));
        let mut l = FormatBehind::new(&Pool::new(threads).expect("pool"));
        let mut told = None;
        for b in &recs {
            assert_ne!(l.push(&h, b), Taken::No);
        }
        while told.is_none()
            && let Some(t) = l.next(true)
        {
            match l.write(t.expect("lines"), &mut hf) {
                Ok(left) => assert!(left.is_none(), "a file on disk is the workers'"),
                Err(e) => told = Some(e),
            }
        }
        let told = told.or_else(|| l.settle(&mut hf).err());
        assert!(told.is_some());
        l.fail();
        assert_eq!(l.settle(&mut hf), Ok(()));
        assert_eq!(hf.close().err(), told);
        assert_eq!(std::fs::read(&path).expect("read"), b"old");
    }
}

/// `view` of the BAM at `path`, with the way through the blocks where it is open: the result
/// of every call and what was said, the text, and how many records went that way.
fn text_of_bam(path: &str, out: &str, pool: Option<&Pool>) -> (String, Vec<u8>, usize) {
    let mut said = Vec::new();
    let mut in_blocks = 0;
    {
        let mut log = Log::new(&mut said);
        let mut inp = HtsFile::open(path, None, None, &mut log).expect("open");
        inp.set_threads(pool);
        let mut h = inp.hdr_read(&mut log).expect("header");
        let f = OutFmt {
            format: "sam".into(),
            pool: pool.cloned(),
            ..OutFmt::default()
        };
        let mut o = SamOut::open(out, "w", &f, None, 4096, &mut log).expect("open");
        o.hdr_write_log(&h, &mut log).expect("header");
        inp.mark_records();
        let mut b = Bam1::default();
        for i in 0.. {
            // some are passed over, as a filter does
            let wanted = |c: &Core| i % 90 < 80 && c.qual != 3;
            let w = if o.takes_blocks()
                && let Some((r, at)) = inp.read1_in_block(&h, &mut b)
            {
                assert!(r > 0 && b.data.is_empty());
                in_blocks += 1;
                if wanted(&b.core) {
                    b.core.flag |= 1024;
                    o.write1_in_block(&h, &b.core, (&inp, at))
                } else {
                    Ok(())
                }
            } else {
                let r = inp.read1(&mut h, &mut b, &mut log);
                if r < 0 {
                    log.warning("read", format!("{i} {r}"));
                    break;
                }
                b.core.flag |= u16::from(wanted(&b.core)) * 1024;
                if wanted(&b.core) {
                    o.write1(&h, &b, &mut log)
                } else {
                    Ok(())
                }
            };
            if w.is_err() {
                log.warning("write", format!("{i} {w:?}"));
                break;
            }
        }
        let c = o.close_log(&mut log);
        log.warning("close", format!("{c}"));
    }
    let said = String::from_utf8_lossy(&said).into_owned();
    (said, std::fs::read(out).expect("file"), in_blocks)
}

/// Records that go from their block to the text without being copied make the same text, with
/// the same failures at the same places, however the blocks are cut and whatever is wrong.
#[test]
fn records_go_from_their_blocks_to_the_text() {
    let dir = tempfile::tempdir().expect("tmp");
    let name = |n: &str| dir.path().join(n).to_str().expect("name").to_owned();
    let (bam, sam) = (name("x.bam"), name("x.sam"));
    let mut h = header();
    let mut ways = [0usize; 4];
    for round in 0..rounds() {
        let mut r = Rng(0x7e_11ab + round * 15_485_863);
        let n = 1 + r.below(3000);
        let recs: Vec<Bam1> = (0..n).map(|i| record(&mut r, &mut h, i)).collect();
        // as it was written, cut into blocks at any place, and damaged besides; and written
        // with records in it that are not sound
        for (kind, ways) in ways.iter_mut().enumerate() {
            let mut recs = recs.clone();
            if kind == 3 {
                for _ in 0..=r.below(2) {
                    let b = &mut recs[r.below(n)];
                    if r.below(2) == 0 {
                        b.data.extend_from_slice(b"XXQ1");
                    } else {
                        let sound = b.clone();
                        damage(&mut r, b);
                        // (a name shorter than its padding no reader lets through)
                        if b.core.l_qname <= u16::from(b.core.l_extranul) {
                            *b = sound;
                        }
                    }
                }
            }
            written(&bam, &h, &recs, "bam", None);
            if kind == 1 || kind == 2 {
                let mut data = Vec::new();
                let whole = std::fs::read(&bam).expect("file");
                flate2::read::MultiGzDecoder::new(&whole[..])
                    .read_to_end(&mut data)
                    .expect("inflate");
                for _ in 0..if kind == 2 { 1 + r.below(3) } else { 0 } {
                    let at = 200 + r.below(data.len() - 200);
                    data[at] ^= 1 << r.below(8);
                }
                std::fs::write(&bam, bgzf(&mut r, &data)).expect("write");
            }
            let want = text_of_bam(&bam, &sam, None);
            assert_eq!(want.2, 0);
            for t in [1, 3, 8] {
                let got = text_of_bam(&bam, &sam, Pool::new(t).as_ref());
                assert_eq!(got.0, want.0, "round {round}, {t} threads, kind {kind}");
                assert!(got.1 == want.1, "round {round}, {t} threads, kind {kind}");
                *ways += got.2;
            }
        }
    }
    assert!(ways[0] > 1000 && ways[3] > 1000, "{ways:?}");
}
