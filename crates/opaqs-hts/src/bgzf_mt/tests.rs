//! A reader or writer with threads against one without, call by call: the same results, the
//! same state, the same messages.
use crate::bgzfio::{BgzfReader, BgzfWriter, EOF_BLOCK, Gzi};
use crate::hfile::HFile;
use crate::log::{Errno, Log};
use crate::tpool::Pool;
use crate::tpool::tests::in_time;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;

/// xorshift64*: the tests need no better one.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    /// A number below `n`.
    fn to(&mut self, n: usize) -> usize {
        ((self.next() >> 20) % n.max(1) as u64) as usize
    }
    fn one_in(&mut self, n: usize) -> bool {
        self.to(n) == 0
    }
}

/// Text lines of random letters: they deflate to a fraction, some blocks to more.
fn payload(rng: &mut Rng, n: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(n);
    let spread = 1 + rng.to(60) as u8;
    while v.len() < n {
        let line = rng.to(300);
        for _ in 0..line {
            v.push(b'!' + (rng.to(usize::from(spread)) as u8));
        }
        v.push(b'\n');
    }
    v.truncate(n);
    v
}

/// A BGZF file of blocks of very different sizes, empty ones among them.
fn bgzf_file(rng: &mut Rng, blocks: usize) -> (Vec<u8>, Vec<u64>, usize) {
    let mut out = Vec::new();
    let mut at = Vec::new();
    let mut total = 0;
    for _ in 0..blocks {
        at.push(out.len() as u64);
        let n = match rng.to(8) {
            0 => 0,
            1 => rng.to(20),
            2 => 0xff00,
            _ => rng.to(20_000),
        };
        total += n;
        let p = payload(rng, n);
        let level = [0, 1, 6][rng.to(3)];
        out.extend_from_slice(&BgzfWriter::compress_block(&p, level).expect("fits"));
    }
    at.push(out.len() as u64);
    out.extend_from_slice(&EOF_BLOCK);
    (out, at, total)
}

fn damage(rng: &mut Rng, data: &mut Vec<u8>, at: &[u64]) {
    match rng.to(7) {
        // whole
        0 | 1 => {}
        2 => data.truncate(rng.to(data.len())),
        // cut near the start or end of a block
        3 => {
            let a = at[rng.to(at.len())] as usize + rng.to(30);
            data.truncate(a);
        }
        4 => {
            for _ in 0..=rng.to(3) {
                let i = rng.to(data.len());
                data[i] ^= 1 << rng.to(8);
            }
        }
        // a header byte of some block
        5 => {
            let i = at[rng.to(at.len() - 1)] as usize + rng.to(18);
            if i < data.len() {
                data[i] = rng.next() as u8;
            }
        }
        // something else follows: junk, a plain gzip member, another file
        _ => {
            if rng.one_in(2) {
                data.truncate(at[rng.to(at.len())] as usize);
            }
            let tail = match rng.to(3) {
                0 => payload(rng, 100),
                1 => {
                    let mut e =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
                    e.write_all(b"a plain member\nof two lines\n").expect("gz");
                    e.finish().expect("gz")
                }
                _ => bgzf_file(rng, 3).0,
            };
            data.extend_from_slice(&tail);
        }
    }
}

/// A pipe: every read gives what is there at the moment.
struct Trickle<'d>(&'d [u8], Rng);

impl Read for Trickle<'_> {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let n = (1 + self.1.to(70_000)).min(self.0.len()).min(out.len());
        out[..n].copy_from_slice(&self.0[..n]);
        self.0 = &self.0[n..];
        Ok(n)
    }
}

/// Everything about a reader that a caller can see.
fn state(r: &BgzfReader<'_>) -> String {
    format!(
        "{:?}",
        (
            (r.block_offset, r.block_length, r.block_address),
            (r.last_block_eof, r.no_eof_block, r.errcode),
            (r.uncompressed_address, r.errno, &r.idx),
            (r.hf.tell(), r.hf.err, r.hf.seek_err, r.is_gzip),
            (r.tell(), r.utell(), r.compression(), r.last_errno()),
            md(r.block_rest()),
        )
    )
}

fn md(b: &[u8]) -> (usize, u32) {
    (b.len(), crc32fast::hash(b))
}

/// One random call on both readers.
fn step(rng: &mut Rng, r: [&mut BgzfReader<'_>; 2], at: &[u64], total: usize, ctx: &str) {
    let op = rng.to(24);
    let n = match rng.to(4) {
        0 => rng.to(10),
        1 => rng.to(500),
        2 => rng.to(200_000),
        _ => rng.to(20_000),
    };
    let block = at[rng.to(at.len())];
    let within = rng.to(500) as u64;
    let far = rng.to(total + 100) as u64;
    let got = r.map(|r| {
        let mut errw = Vec::new();
        let mut log = Log::new(&mut errw);
        let ret = match op {
            0..=9 => {
                let mut b = vec![0u8; n];
                let k = r.read(&mut b, &mut log);
                format!("read {n}: {k} {:?}", md(&b[..k.max(0) as usize]))
            }
            10..=13 => {
                let mut s = Vec::new();
                let k = r.getline(&mut s, &mut log);
                format!("getline: {k} {:?}", md(&s))
            }
            14 => format!("peek: {}", r.peek(&mut log)),
            // (getc after a seek past the end of a block gives a byte of whatever was in the
            // buffer, in C too; only faidx calls it, which never seeks)
            15 if r.block_offset > r.block_length => String::new(),
            15 => format!("getc: {}", r.getc(&mut log)),
            16 => format!("read_block: {}", r.read_block(&mut log)),
            17 | 18 => format!("seek: {}", r.seek((block << 16) | within)),
            19 => format!("useek: {}", r.useek(far, &mut log)),
            20 => format!("check_eof: {}", r.check_eof()),
            21 => {
                let mut b = vec![0u8; 28];
                let k = r.raw_read(&mut b);
                format!("raw_read: {k} {b:?}")
            }
            22 => format!("bad seek: {}", r.seek(within)),
            _ => {
                r.idx_build_otf = !r.idx_build_otf;
                String::new()
            }
        };
        let s = state(r);
        format!("{ret}\n{s}\n{}", String::from_utf8_lossy(&errw))
    });
    assert_eq!(got[1], got[0], "threads (left), none (right); {ctx}");
}

/// Runs the same random calls on a reader with and one without threads, `open` giving the
/// two inputs.
fn compare(
    rng: &mut Rng,
    pool: &Pool,
    inputs: [HFile<'_>; 2],
    data: &[u8],
    at: &[u64],
    total: usize,
    ctx: &str,
) {
    let mut msgs = Vec::new();
    let mut open = |hf| {
        let mut errw = Vec::new();
        let r = BgzfReader::new(hf, Some("x"), &mut Log::new(&mut errw));
        msgs.push(errw);
        r
    };
    let [a, b] = inputs.map(&mut open);
    assert_eq!(msgs[0], msgs[1], "{ctx}");
    let (mut a, mut b) = match (a, b) {
        (Ok(a), Ok(b)) => (a, b),
        (a, b) => {
            assert_eq!(a.err(), b.err(), "{ctx}");
            return;
        }
    };
    if rng.one_in(3) {
        // a .gzi, so that useek has something to go by
        let gzi = Gzi {
            offs: (0..at.len() as u64 - 1)
                .map(|i| (at[i as usize], i * 7000))
                .collect(),
            ublock_addr: 0,
        };
        a.idx = Some(gzi.clone());
        b.idx = Some(gzi);
    }
    // as the commands do it: the header may be read before the threads come
    for i in 0..rng.to(3) {
        let ctx = format!("{ctx}, before {i}");
        step(rng, [&mut a, &mut b], at, total, &ctx);
    }
    b.set_threads(pool);
    let steps = 1 + rng.to(60);
    for i in 0..steps {
        let ctx = format!("{ctx}, call {i}");
        step(rng, [&mut a, &mut b], at, total, &ctx);
    }
    if rng.one_in(2) {
        // and on to the end
        for i in 0..data.len() / 20_000 + 40 {
            let n = 1 + rng.to(60_000);
            let mut out = [Vec::new(), Vec::new()];
            for (r, o) in [&mut a, &mut b].into_iter().zip(&mut out) {
                let mut errw = Vec::new();
                let mut buf = vec![0u8; n];
                let k = r.read(&mut buf, &mut Log::new(&mut errw));
                write!(o, "{k} {:?} {}", md(&buf), state(r)).expect("vec");
                o.extend_from_slice(&errw);
            }
            assert_eq!(
                String::from_utf8_lossy(&out[1]),
                String::from_utf8_lossy(&out[0]),
                "{ctx}, tail {i}"
            );
        }
    }
}

fn tmp(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("opaqs_hts_mt_{}_{name}", std::process::id()))
}

fn round(seed: u64, path: &Path) {
    let mut rng = Rng(seed);
    let blocks = 1 + rng.to(40);
    let (mut data, at, total) = bgzf_file(&mut rng, blocks);
    damage(&mut rng, &mut data, &at);
    let pool = Pool::new([1, 2, 4, 11][rng.to(4)]).expect("pool");
    let ctx = format!("seed {seed}");
    match rng.to(4) {
        0 => {
            let inputs = [0, 0].map(|_| HFile::from_bytes(data.clone()));
            compare(&mut rng, &pool, inputs, &data, &at, total, &ctx);
        }
        1 => {
            std::fs::write(path, &data).expect("write");
            let inputs = [0, 0].map(|_| HFile::open(path).expect("open"));
            compare(&mut rng, &pool, inputs, &data, &at, total, &ctx);
        }
        2 => {
            // two handles whose positions others see
            std::fs::write(path, &data).expect("write");
            let mut f = [0, 0].map(|_| File::open(path).expect("open"));
            let inputs = [0, 1].map(|i| HFile::from_file(f[i].try_clone().expect("dup")));
            compare(&mut rng, &pool, inputs, &data, &at, total, &ctx);
            let [a, b] = [0, 1].map(|i| f[i].stream_position().expect("tell"));
            assert_eq!(a, b, "the shared position; {ctx}");
        }
        _ => {
            let mut t = [0, 0].map(|_| Trickle(&data, Rng(seed | 1)));
            let [t0, t1] = &mut t;
            let inputs = [HFile::stream(t0), HFile::stream(t1)];
            compare(&mut rng, &pool, inputs, &data, &at, total, &ctx);
            let [a, b] = [0, 1].map(|i| t[i].0.len());
            assert_eq!(a, b, "bytes left in the pipe; {ctx}");
        }
    }
}

#[test]
fn a_reader_with_threads_is_a_reader_without() {
    let p = tmp("read");
    let q = p.clone();
    in_time(600, move || {
        // OPAQS_MT_ROUNDS: more of them, for a longer search
        let rounds = std::env::var("OPAQS_MT_ROUNDS").ok();
        for seed in 0..rounds.and_then(|s| s.parse().ok()).unwrap_or(150) {
            round(0x9e37_79b9_7f4a_7c15 ^ (seed * 7919), &q);
        }
    });
    let _ = std::fs::remove_file(p);
}

/// The file on which samtools 1.25 hangs with threads is one cut inside its first block.
#[test]
fn a_file_cut_at_any_byte() {
    in_time(300, || {
        let mut rng = Rng(77);
        let (data, at, total) = {
            let mut d = Vec::new();
            for n in [300, 0, 900] {
                let p = payload(&mut rng, n);
                d.extend_from_slice(&BgzfWriter::compress_block(&p, 6).expect("fits"));
            }
            d.extend_from_slice(&EOF_BLOCK);
            (d, vec![0u64, 0], 1200)
        };
        for n in [1, 2, 8] {
            let pool = Pool::new(n).expect("pool");
            for cut in 0..=data.len() {
                let d = data[..cut].to_vec();
                let inputs = [0, 0].map(|_| HFile::from_bytes(d.clone()));
                let ctx = format!("cut at {cut}, {n} threads");
                compare(&mut rng, &pool, inputs, &d, &at, total, &ctx);
            }
        }
    });
}

/// Readers that are opened, read a little and dropped, the pool with them or not.
#[test]
fn readers_come_and_go() {
    in_time(300, || {
        let mut rng = Rng(5);
        let (data, at, _) = bgzf_file(&mut rng, 120);
        let shared = Pool::new(3).expect("pool");
        for i in 0..400 {
            let own = Pool::new(1 + i % 9).expect("pool");
            let pool = if i % 3 == 0 { &shared } else { &own };
            let mut errw = Vec::new();
            let mut log = Log::new(&mut errw);
            let mut r =
                BgzfReader::new(HFile::from_bytes(data.clone()), None, &mut log).expect("open");
            r.set_threads(pool);
            let mut b = vec![0u8; 1 + rng.to(300_000)];
            for _ in 0..rng.to(5) {
                if rng.one_in(3) {
                    r.seek(at[rng.to(at.len())] << 16);
                }
                r.read(&mut b, &mut log);
            }
            if i % 2 == 0 {
                drop(own);
                drop(r);
            } else {
                drop(r);
                drop(own);
            }
        }
    });
}

/// A sink that takes `left` bytes and then fails, as a full disk does.
struct Full<'o> {
    out: &'o mut Vec<u8>,
    left: usize,
}

impl Write for Full<'_> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if b.len() > self.left {
            return Err(std::io::ErrorKind::StorageFull.into());
        }
        self.left -= b.len();
        self.out.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Writes the same pieces with and without threads; returns the file, its `.gzi` and the
/// outcome (the first error, else that of the close).
fn write_all(
    seed: u64,
    level: i32,
    room: usize,
    pool: Option<&Pool>,
) -> (Vec<u8>, Option<Gzi>, Result<(), Errno>, Vec<u64>) {
    let mut rng = Rng(seed);
    let mut out = Vec::new();
    let mut offs = Vec::new();
    let mut w = BgzfWriter::new(
        Box::new(Full {
            out: &mut out,
            left: room,
        }),
        level,
    );
    if rng.one_in(2) {
        w.idx = Some(Gzi::default());
    }
    if let Some(p) = pool {
        w.set_threads(p);
    }
    let mut gzi = None;
    let r = (|| {
        if rng.one_in(2) {
            let p = payload(&mut rng, 5000);
            w.write(&p)?;
            if rng.one_in(2) {
                w.flush()?;
            }
        }
        w.number_blocks()?;
        for _ in 0..rng.to(60) {
            let n = if rng.one_in(4) { 200_000 } else { 9000 };
            let n = rng.to(n);
            let p = payload(&mut rng, n);
            match rng.to(12) {
                0 => w.flush()?,
                1 => w.raw_write(&p[..n.min(40)])?,
                _ => {
                    w.flush_try(p.len())?;
                    offs.push(w.tell());
                    w.write(&p)?;
                    offs.push(w.tell());
                }
            }
        }
        w.flush()?;
        if let Some(a) = w.block_addresses() {
            for o in &mut offs {
                *o = a.resolve(*o);
            }
        }
        offs.push(w.tell());
        gzi.clone_from(&w.idx);
        Ok(())
    })();
    let c = w.close();
    (out, gzi, r.and(c), offs)
}

#[test]
fn a_writer_with_threads_writes_what_one_without_writes() {
    in_time(600, || {
        for seed in 1..160u64 {
            let mut rng = Rng(seed * 104_729);
            let level = [-2, -1, 0, 1, 4, 9][rng.to(6)];
            let pool = Pool::new([1, 2, 4, 11][rng.to(4)]).expect("pool");
            let serial = write_all(seed, level, usize::MAX, None);
            let threads = write_all(seed, level, usize::MAX, Some(&pool));
            assert_eq!(serial.2, Ok(()));
            assert!(serial == threads, "seed {seed}, level {level}");
            // a disk that fills up on the way: the same error, and the same bytes before it
            if serial.0.is_empty() {
                continue;
            }
            let room = rng.to(serial.0.len());
            let serial = write_all(seed, level, room, None);
            let threads = write_all(seed, level, room, Some(&pool));
            assert!(serial.2.is_err());
            assert_eq!(threads.2, serial.2, "seed {seed}, room {room}");
            assert!(threads.0 == serial.0, "seed {seed}, room {room}");
        }
    });
}

#[test]
fn writers_come_and_go() {
    in_time(300, || {
        let mut rng = Rng(9);
        let p = payload(&mut rng, 400_000);
        for i in 0..200 {
            let pool = Pool::new(1 + i % 9).expect("pool");
            let mut out = Vec::new();
            let mut w = BgzfWriter::new(Box::new(&mut out), 1);
            w.set_threads(&pool);
            w.write(&p[..rng.to(p.len())]).expect("write");
            if i % 2 == 0 {
                drop(pool);
            }
            drop(w);
        }
    });
}

/// `look_ahead` on its own: whatever is looked at, the reads proper see no difference.
#[test]
fn looking_ahead_leaves_no_trace() {
    let p = tmp("look");
    let mut rng = Rng(31);
    let data = payload(&mut rng, 700_000);
    std::fs::write(&p, &data).expect("write");
    for seed in 1..200u64 {
        let mut rng = Rng(seed * 31_337);
        let mut f = File::open(&p).expect("open");
        let mut g = File::open(&p).expect("open");
        let shared = rng.one_in(2);
        let mut a = HFile::from_file(f.try_clone().expect("dup"));
        let mut b = if shared {
            HFile::from_file(g.try_clone().expect("dup"))
        } else {
            HFile::open(&p).expect("open")
        };
        for _ in 0..30 {
            if rng.one_in(2) {
                let want = rng.to(400_000);
                let at = b.tell() as usize;
                let seen = b.look_ahead(want);
                assert!(seen.len() >= want.min(data.len() - at));
                assert_eq!(seen, &data[at..at + seen.len()]);
            }
            match rng.to(5) {
                0 => {
                    let n = rng.to(100);
                    assert_eq!(a.peek(n), b.peek(n));
                }
                1 => {
                    let to = SeekFrom::Start(rng.to(data.len() + 10) as u64);
                    assert_eq!(a.seek(to), b.seek(to));
                }
                2 => {
                    let mut s = [Vec::new(), Vec::new()];
                    assert_eq!(a.getln(&mut s[0]), b.getln(&mut s[1]));
                    assert_eq!(s[0], s[1]);
                }
                3 => {
                    let n = rng.to(1000);
                    let mut s = [Vec::new(), Vec::new()];
                    assert_eq!(a.hgetln_sized(&mut s[0], n), b.hgetln_sized(&mut s[1], n));
                    assert_eq!(s[0], s[1]);
                }
                _ => {
                    let n = rng.to(150_000);
                    let mut s = [vec![0u8; n], vec![0u8; n]];
                    assert_eq!(a.read(&mut s[0]), b.read(&mut s[1]));
                    assert_eq!(md(&s[0]), md(&s[1]));
                }
            }
            assert_eq!(a.tell(), b.tell());
            if shared {
                let pos = [&mut f, &mut g].map(|h| h.stream_position().expect("tell"));
                assert_eq!(pos[0], pos[1]);
            }
        }
    }
    let _ = std::fs::remove_file(p);
}
