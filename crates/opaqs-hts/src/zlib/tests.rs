//! Unit tests of the zlib 1.4 deflate port: round trips through flate2's inflater at every
//! level and strategy it has, the call pattern of BGZF's gzip mode, the streaming corner cases
//! (no room, tiny room, input fed in pieces), and one stream the reference binary wrote.
use super::*;
use std::io::Read;

/// A small xorshift generator for test data.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Lines shaped like a `.crai`: six numbers, tab-separated.
fn crai_like(lines: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng(seed);
    let mut v = Vec::new();
    let mut pos = 1u64;
    let mut off = 26_000u64;
    for i in 0..lines {
        let rid = (i / 700) as i64 - 1;
        pos += r.below(4000);
        let span = 100 + r.below(20_000);
        off += 300 + r.below(90_000);
        v.extend_from_slice(
            format!(
                "{rid}\t{pos}\t{span}\t{off}\t{}\t{}\n",
                200 + r.below(80),
                r.below(400_000)
            )
            .as_bytes(),
        );
    }
    v
}

fn random_bytes(n: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng(seed);
    (0..n).map(|_| r.next() as u8).collect()
}

/// Text of a few words (matches near and far, literals of a small alphabet).
fn words(n: usize, seed: u64) -> Vec<u8> {
    const W: [&str; 12] = [
        "chr1",
        "chr2",
        "read",
        "ACGT",
        "TTGCA",
        "mapped",
        "\t",
        "\n",
        "60",
        "*",
        "=",
        "GGGCCCAAA",
    ];
    let mut r = Rng(seed);
    let mut v = Vec::new();
    while v.len() < n {
        v.extend_from_slice(W[r.below(W.len() as u64) as usize].as_bytes());
        if r.below(9) == 0 {
            v.extend_from_slice(r.next().to_string().as_bytes());
        }
    }
    v.truncate(n);
    v
}

/// The edge inputs: empty, one byte, a short text, exactly 64 KiB, one BGZF block, long
/// runs, incompressible bytes, `.crai`-like text, mixed text and noise.
fn corpus() -> Vec<(&'static str, Vec<u8>)> {
    let mut mixed = words(70_000, 7);
    mixed.extend(random_bytes(40_000, 8));
    mixed.extend(words(50_000, 9));
    vec![
        ("empty", Vec::new()),
        ("one byte", vec![b'x']),
        ("two bytes", b"ab".to_vec()),
        ("short", b"0\t10\t22\t342\t195\t165\n".to_vec()),
        ("64 KiB text", words(65_536, 1)),
        ("one BGZF block", words(65_280, 2)),
        ("64 KiB + 1", words(65_537, 3)),
        ("run of 300000", vec![b'A'; 300_000]),
        ("runs", {
            let mut v = Vec::new();
            for i in 0..2000u32 {
                v.extend(std::iter::repeat_n(
                    (i % 7) as u8 + b'a',
                    (i % 300) as usize + 1,
                ));
            }
            v
        }),
        ("incompressible 150000", random_bytes(150_000, 4)),
        ("crai lines", crai_like(9_000, 5)),
        ("mixed", mixed),
    ]
}

fn inflate_gzip(z: &[u8]) -> Vec<u8> {
    let mut d = flate2::read::GzDecoder::new(z);
    let mut v = Vec::new();
    d.read_to_end(&mut v).expect("a valid gzip stream");
    v
}

fn inflate_any(z: &[u8], wrap: i32) -> Vec<u8> {
    let mut v = Vec::new();
    match wrap {
        0 => flate2::read::DeflateDecoder::new(z).read_to_end(&mut v),
        1 => flate2::read::ZlibDecoder::new(z).read_to_end(&mut v),
        _ => flate2::read::GzDecoder::new(z).read_to_end(&mut v),
    }
    .expect("a valid stream");
    v
}

/// The calls of BGZF's gzip mode: one `deflate(Z_PARTIAL_FLUSH)` per 65280-byte block
/// with 65536 bytes of room, then `deflate(Z_FINISH)` with no input at the close.
fn bgzf_gzip(data: &[u8], level: i32) -> Vec<u8> {
    let mut z = Deflate::init2(level, 15 | 16, 8, Z_DEFAULT_STRATEGY).unwrap();
    let mut out = Vec::new();
    let mut buf = vec![0u8; 65_536];
    for chunk in data.chunks(65_280) {
        let (ret, used, n) = z.deflate(chunk, &mut buf, Z_PARTIAL_FLUSH);
        assert_eq!(ret, Z_OK);
        assert_eq!(used, chunk.len());
        out.extend_from_slice(&buf[..n]);
    }
    let (ret, used, n) = z.deflate(&[], &mut buf, Z_FINISH);
    assert_eq!((ret, used), (Z_STREAM_END, 0));
    out.extend_from_slice(&buf[..n]);
    assert_eq!(z.total_out as usize, out.len());
    assert_eq!(z.end(), Z_OK);
    out
}

/// One stream from all the input with `room` bytes of output per call; the input is fed
/// in pieces of up to `piece` bytes with Z_NO_FLUSH, then Z_FINISH until Z_STREAM_END.
fn deflate_pieces(
    data: &[u8],
    level: i32,
    wbits: i32,
    strategy: i32,
    piece: usize,
    room: usize,
) -> Vec<u8> {
    let mut z = Deflate::init2(level, wbits, 8, strategy).unwrap();
    let mut out = Vec::new();
    let mut buf = vec![0u8; room];
    let mut at = 0;
    while at < data.len() {
        let end = at.saturating_add(piece).min(data.len());
        let (ret, used, n) = z.deflate(&data[at..end], &mut buf, Z_NO_FLUSH);
        assert!(ret == Z_OK || ret == Z_BUF_ERROR, "ret {ret}");
        at += used;
        out.extend_from_slice(&buf[..n]);
    }
    loop {
        let (ret, used, n) = z.deflate(&[], &mut buf, Z_FINISH);
        assert_eq!(used, 0);
        out.extend_from_slice(&buf[..n]);
        if ret == Z_STREAM_END {
            break;
        }
        assert_eq!(ret, Z_OK);
    }
    assert_eq!(z.end(), Z_OK);
    out
}

#[test]
fn static_tables_are_zlibs_trees_h() {
    // CRC-32 of the tables of zlib 1.4's trees.h (static_ltree, static_dtree as code/len
    // u16 pairs, _dist_code, _length_code, base_length, base_dist as i32), little-endian
    let t = &trees::TABLES;
    let mut b = Vec::new();
    for c in t.static_ltree.iter().chain(t.static_dtree.iter()) {
        b.extend_from_slice(&c.fc.to_le_bytes());
        b.extend_from_slice(&c.dl.to_le_bytes());
    }
    b.extend_from_slice(&t.dist_code);
    b.extend_from_slice(&t.length_code);
    for x in t.base_length.iter().chain(t.base_dist.iter()) {
        b.extend_from_slice(&x.to_le_bytes());
    }
    assert_eq!(b.len(), 2276);
    assert_eq!(crate::deflate::crc32(0, &b), 0xcfce_f8a7);
}

#[test]
fn the_reference_crai_of_three_lines() {
    // `samtools index t.cram` of the reference (zlib 1.4, MinGW): the `.crai` of a CRAM
    // with two mapped containers and one unmapped one, byte for byte
    let text = b"0\t10\t22\t342\t195\t165\n1\t5\t10\t720\t199\t105\n-1\t0\t1\t1042\t182\t91\n";
    let want: [u8; 66] = [
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0a, 0x14, 0x8a, 0xb1, 0x0d, 0x00,
        0x20, 0x0c, 0xc3, 0xe6, 0xf4, 0x17, 0xa4, 0x26, 0x10, 0xa0, 0xff, 0x3f, 0x46, 0xd9, 0x6c,
        0xcb, 0x09, 0x26, 0x24, 0xcc, 0x25, 0xb0, 0x0c, 0x6e, 0x07, 0xe1, 0x5f, 0x8f, 0xb2, 0x53,
        0x35, 0x3a, 0x06, 0xd1, 0xd2, 0xf8, 0xb7, 0x2b, 0x14, 0xe3, 0x09, 0x30, 0x00, 0xb1, 0xc8,
        0xd9, 0x59, 0x3a, 0x00, 0x00, 0x00,
    ];
    assert_eq!(bgzf_gzip(text, -1), want);
}

#[test]
fn gzip_header_bytes() {
    for level in MIN_LEVEL..=9 {
        let z = bgzf_gzip(b"hello", level);
        let xfl = if level == 9 { 2 } else { 0 };
        assert_eq!(
            z[..10],
            [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, xfl, OS_CODE],
            "level {level}"
        );
        // the trailer: CRC-32 and ISIZE
        let n = z.len();
        assert_eq!(
            z[n - 8..n - 4],
            crate::deflate::crc32(0, b"hello").to_le_bytes()
        );
        assert_eq!(z[n - 4..], 5u32.to_le_bytes());
    }
    // the empty stream: header, an empty final static block, the trailer
    assert_eq!(
        bgzf_gzip(b"", 6),
        [
            0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 10, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0
        ]
    );
}

#[test]
fn bgzf_pattern_round_trips_at_every_level() {
    for (name, data) in corpus() {
        for level in [-1, 4, 5, 6, 7, 8, 9] {
            let z = bgzf_gzip(&data, level);
            assert_eq!(inflate_gzip(&z), data, "{name}, level {level}");
        }
    }
}

#[test]
fn every_wrapper_and_strategy_round_trips() {
    let inputs = [
        ("crai lines", crai_like(3_000, 11)),
        ("mixed", {
            let mut v = words(20_000, 12);
            v.extend(random_bytes(5_000, 13));
            v.extend(vec![b'q'; 2_000]);
            v
        }),
    ];
    for (name, data) in &inputs {
        for wbits in [-15, -9, 9, 12, 15, 31, 25] {
            for strategy in [Z_DEFAULT_STRATEGY, Z_FILTERED, Z_FIXED] {
                for level in [4, 6, 9] {
                    let wrap = if wbits < 0 {
                        0
                    } else if wbits > 15 {
                        2
                    } else {
                        1
                    };
                    let z = deflate_pieces(data, level, wbits, strategy, 70_000, 1 << 16);
                    assert_eq!(
                        &inflate_any(&z, wrap),
                        data,
                        "{name}, wbits {wbits}, strategy {strategy}, level {level}"
                    );
                }
            }
        }
    }
}

#[test]
fn output_does_not_depend_on_room_or_input_pieces() {
    // blocks and matches are decided from the data alone: any room and any input pieces
    // give the bytes of one call with all of it
    let data = {
        let mut v = crai_like(2_500, 21);
        v.extend(random_bytes(3_000, 22));
        v.extend(words(40_000, 23));
        v
    };
    for level in MIN_LEVEL..=9 {
        let whole = deflate_pieces(&data, level, 31, Z_DEFAULT_STRATEGY, usize::MAX, 1 << 20);
        assert_eq!(inflate_gzip(&whole), data, "level {level}");
        for (piece, room) in [(1, 1), (7, 3), (1000, 17), (65_536, 64), (300, 65_536)] {
            let z = deflate_pieces(&data, level, 31, Z_DEFAULT_STRATEGY, piece, room);
            assert_eq!(z, whole, "level {level}, pieces of {piece}, room {room}");
        }
    }
}

#[test]
fn flushes_round_trip() {
    let data = crai_like(4_000, 31);
    for level in [4, 6, 9] {
        for flush in [Z_PARTIAL_FLUSH, Z_SYNC_FLUSH, Z_FULL_FLUSH, Z_BLOCK] {
            let mut z = Deflate::init2(level, -15, 8, Z_DEFAULT_STRATEGY).unwrap();
            let mut out = Vec::new();
            let mut buf = vec![0u8; 1 << 17];
            for chunk in data.chunks(5_000) {
                let (ret, used, n) = z.deflate(chunk, &mut buf, flush);
                assert_eq!((ret, used), (Z_OK, chunk.len()));
                out.extend_from_slice(&buf[..n]);
                // a second flush with nothing new: Z_BUF_ERROR (nothing to do)
                let (ret, _, n) = z.deflate(&[], &mut buf, flush);
                assert_eq!((ret, n), (Z_BUF_ERROR, 0), "level {level} flush {flush}");
            }
            let (ret, _, n) = z.deflate(&[], &mut buf, Z_FINISH);
            assert_eq!(ret, Z_STREAM_END);
            out.extend_from_slice(&buf[..n]);
            assert_eq!(inflate_any(&out, 0), data, "level {level} flush {flush}");
        }
    }
}

#[test]
fn stream_states() {
    let mut buf = vec![0u8; 64];
    // no room: Z_BUF_ERROR
    let mut z = Deflate::init2(6, 31, 8, Z_DEFAULT_STRATEGY).unwrap();
    assert_eq!(z.deflate(b"abc", &mut [], Z_NO_FLUSH).0, Z_BUF_ERROR);
    // a bad flush value
    assert_eq!(z.deflate(b"abc", &mut buf, 6).0, Z_STREAM_ERROR);
    assert_eq!(z.deflate(b"abc", &mut buf, -1).0, Z_STREAM_ERROR);
    // finished: more Z_FINISH calls end the stream again, anything else is an error
    let (ret, _, _) = z.deflate(b"abc", &mut buf, Z_FINISH);
    assert_eq!(ret, Z_STREAM_END);
    assert_eq!(z.deflate(&[], &mut buf, Z_FINISH), (Z_STREAM_END, 0, 0));
    assert_eq!(z.deflate(&[], &mut buf, Z_NO_FLUSH).0, Z_STREAM_ERROR);
    assert_eq!(z.deflate(b"x", &mut buf, Z_FINISH).0, Z_BUF_ERROR);
    assert_eq!(z.end(), Z_OK);
    // ended in the middle: deflateEnd says Z_DATA_ERROR
    let mut z = Deflate::init2(6, 31, 8, Z_DEFAULT_STRATEGY).unwrap();
    let _ = z.deflate(b"abc", &mut buf, Z_NO_FLUSH);
    assert_eq!(z.end(), Z_DATA_ERROR);
    // parameters zlib refuses, then the levels and strategies this port leaves out
    for (l, w, m, s) in [
        (10, 15, 8, 0),
        (-2, 15, 8, 0),
        (0, 15, 8, 0),
        (3, 15, 8, 0),
        (6, 15, 8, 2),
        (6, 15, 8, 3),
        (6, 7, 8, 0),
        (6, 32, 8, 0),
        (6, -16, 8, 0),
        (6, -8, 8, 0),
        (6, 24, 8, 0),
        (6, 15, 0, 0),
        (6, 15, 10, 0),
        (6, 15, 8, 5),
    ] {
        assert_eq!(
            Deflate::init2(l, w, m, s).err(),
            Some(Z_STREAM_ERROR),
            "{l} {w} {m} {s}"
        );
    }
}

#[test]
fn small_memory_levels_and_windows_round_trip() {
    let data = {
        let mut v = words(30_000, 41);
        v.extend(random_bytes(10_000, 42));
        v
    };
    for level in [4, 5, 9] {
        let z = deflate_pieces(&data, level, 15, Z_DEFAULT_STRATEGY, 4_096, 512);
        assert_eq!(inflate_any(&z, 1), data, "level {level}");
    }
    for mem in [1, 2, 5, 9] {
        for level in [4, 5, 9] {
            let mut d = Deflate::init2(level, -10, mem, Z_DEFAULT_STRATEGY).unwrap();
            let mut out = vec![0u8; 1 << 17];
            let (ret, used, n) = d.deflate(&data, &mut out, Z_FINISH);
            assert_eq!((ret, used), (Z_STREAM_END, data.len()));
            assert_eq!(inflate_any(&out[..n], 0), data, "mem {mem}, level {level}");
        }
    }
}

/// trees.c `_tr_flush_block`: a block is stored when `stored_len + 4 <= opt_lenb` ("4: two
/// words for the lengths"). Under `Z_FIXED`, `opt_lenb` is the static length: for `n`
/// distinct bytes of 144..=255 (9-bit fixed codes; distinct, so no match) that is
/// `(9n + 7 + 3 + 7) >> 3` bytes, equal to `n + 4` for n 15..=22 and longer from 23 on. So
/// the block is stored from n = 15 (eight ties first), fixed codes below, and the stream
/// lengths follow.
#[test]
fn stored_block_when_four_bytes_shorter() {
    for n in 1..=40usize {
        let data: Vec<u8> = (0..n).map(|i| 144 + i as u8).collect();
        let z = deflate_pieces(&data, 6, -15, Z_FIXED, usize::MAX, 1024);
        let btype = (z[0] >> 1) & 3;
        let static_lenb = (9 * n + 7 + 3 + 7) >> 3;
        if n + 4 <= static_lenb {
            assert_eq!((btype, z.len()), (0, n + 5), "n {n}: a stored block");
        } else {
            assert_eq!((btype, z.len()), (1, static_lenb), "n {n}: fixed codes");
        }
        assert_eq!(inflate_any(&z, 0), data);
    }
}

/// LSB-first bits of a deflate stream (RFC 1951 3.1.1).
struct Bits<'a> {
    d: &'a [u8],
    at: usize,
}

impl Bits<'_> {
    fn get(&mut self, n: u32) -> u32 {
        let mut v = 0;
        for i in 0..n {
            let b = (self.d[self.at >> 3] >> (self.at & 7)) & 1;
            v |= u32::from(b) << i;
            self.at += 1;
        }
        v
    }
}

/// One symbol of the canonical code of `lens` (codes are sent from their top bit).
fn huff(b: &mut Bits<'_>, lens: &[u8]) -> usize {
    let (mut code, mut first) = (0u32, 0u32);
    for len in 1..=15u8 {
        code |= b.get(1);
        let count = lens.iter().filter(|&&l| l == len).count() as u32;
        if code < first + count {
            // the (code - first)-th symbol of this length, in symbol order
            let k = (code - first) as usize;
            return (0..lens.len()).filter(|&s| lens[s] == len).nth(k).unwrap();
        }
        first = (first + count) << 1;
        code <<= 1;
    }
    panic!("not a code of the bit length tree");
}

/// The code length codes zlib sends for one tree (trees.c `send_tree`, restated):
/// (code, extra bits value).
fn zlib_runs(lens: &[u8]) -> Vec<(u8, u32)> {
    let mut v = Vec::new();
    let mut prevlen = -1i32;
    let mut nextlen = i32::from(lens[0]);
    let mut count = 0u32;
    let (mut max_count, mut min_count) = if nextlen == 0 { (138, 3) } else { (7, 4) };
    for n in 0..lens.len() {
        let curlen = nextlen;
        nextlen = lens.get(n + 1).map_or(0xffff, |&l| i32::from(l));
        count += 1;
        if count < max_count && curlen == nextlen {
            continue;
        }
        if count < min_count {
            v.extend(std::iter::repeat_n((curlen as u8, 0), count as usize));
        } else if curlen != 0 {
            if curlen != prevlen {
                v.push((curlen as u8, 0));
                count -= 1;
            }
            v.push((16, count - 3));
        } else if count <= 10 {
            v.push((17, count - 3));
        } else {
            v.push((18, count - 11));
        }
        count = 0;
        prevlen = curlen;
        (max_count, min_count) = if nextlen == 0 {
            (138, 3)
        } else if curlen == nextlen {
            (6, 3)
        } else {
            (7, 4)
        };
    }
    v
}

/// One tree of a dynamic block header: the code length codes as sent (code, extra bits
/// value), and the lengths they give.
type TreeHeader = (Vec<(u8, u32)>, Vec<u8>);

/// The first block of a raw deflate stream, when dynamic: its literal/length tree, then
/// its distance tree.
fn dynamic_header(z: &[u8]) -> Option<[TreeHeader; 2]> {
    const ORDER: [usize; 19] = [
        16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
    ];
    let mut b = Bits { d: z, at: 0 };
    let _last = b.get(1);
    if b.get(2) != 2 {
        return None;
    }
    let hlit = b.get(5) as usize + 257;
    let hdist = b.get(5) as usize + 1;
    let hclen = b.get(4) as usize + 4;
    let mut bl = [0u8; 19];
    for &s in &ORDER[..hclen] {
        bl[s] = b.get(3) as u8;
    }
    let mut trees: [TreeHeader; 2] = Default::default();
    for (t, want) in [hlit, hdist].into_iter().enumerate() {
        let (codes, lens) = &mut trees[t];
        while lens.len() < want {
            let sym = huff(&mut b, &bl) as u8;
            let (extra, n, l) = match sym {
                16 => {
                    let e = b.get(2);
                    (
                        e,
                        e + 3,
                        *lens.last().expect("a repeat with a length before it"),
                    )
                }
                17 => {
                    let e = b.get(3);
                    (e, e + 3, 0)
                }
                18 => {
                    let e = b.get(7);
                    (e, e + 11, 0)
                }
                _ => (0, 1, sym),
            };
            codes.push((sym, extra));
            lens.extend(std::iter::repeat_n(l, n as usize));
        }
        // zlib never runs a repeat across the two trees
        assert_eq!(lens.len(), want, "a run across the trees");
    }
    Some(trees)
}

/// The trees of a dynamic block are sent as zlib's `send_tree` splits their runs: the first
/// run of each tree (`max_count` 7 when its first length is not 0), runs of 7 and more
/// after the same length (6), zero runs (10 and 138). Inputs over small alphabets that
/// include byte 0 give long first runs of equal non-zero lengths; the test checks it met
/// one.
#[test]
fn tree_runs_are_sent_as_zlib_splits_them() {
    let mut inputs: Vec<Vec<u8>> = Vec::new();
    for (k, alphabet) in [7u64, 8, 9, 12, 16, 24, 32, 64].into_iter().enumerate() {
        let mut r = Rng(0x5eed_0000 + k as u64);
        inputs.push((0..6000).map(|_| r.below(alphabet) as u8).collect());
    }
    for (_, d) in corpus() {
        inputs.push(d);
    }
    let (mut dynamic, mut long_first) = (0, 0);
    for d in &inputs {
        for level in [4, 6, 9] {
            let z = deflate_pieces(d, level, -15, Z_DEFAULT_STRATEGY, usize::MAX, 1 << 20);
            let Some(trees) = dynamic_header(&z) else {
                continue;
            };
            dynamic += 1;
            for (codes, lens) in &trees {
                assert_eq!(codes, &zlib_runs(lens), "level {level}");
                if lens[0] != 0 && lens.iter().take_while(|&&l| l == lens[0]).count() >= 7 {
                    long_first += 1;
                }
            }
        }
    }
    assert!(dynamic >= 20, "dynamic blocks met: {dynamic}");
    assert!(long_first >= 5, "first runs of 7 or more met: {long_first}");
}
