//! Unit tests of the bzip2 decoder. Three tiny streams written by the bzip2 1.0.8 tool are
//! kept as fixtures; the rest come from the test writer (randomised blocks, block sizes,
//! hand-set contents), whose streams the differential tests also check against the tool.

use super::testwriter::{self as tw, Block};
use super::*;

/// `printf '' | bzip2 -9`
pub(crate) const EMPTY: &[u8] = &[
    0x42, 0x5a, 0x68, 0x39, 0x17, 0x72, 0x45, 0x38, 0x50, 0x90, 0x00, 0x00, 0x00, 0x00,
];
/// `printf 'hello hello hello\n' | bzip2 -9`
pub(crate) const HELLO: &[u8] = &[
    0x42, 0x5a, 0x68, 0x39, 0x31, 0x41, 0x59, 0x26, 0x53, 0x59, 0xe5, 0xb5, 0xf3, 0x09, 0x00, 0x00,
    0x04, 0x51, 0x00, 0x00, 0x10, 0x40, 0x00, 0x02, 0x44, 0xa0, 0x00, 0x21, 0xb5, 0x18, 0x0c, 0x02,
    0x90, 0x69, 0xc2, 0xa3, 0x0b, 0xb9, 0x22, 0x9c, 0x28, 0x48, 0x72, 0xda, 0xf9, 0x84, 0x80,
];
pub(crate) const HELLO_TEXT: &[u8] = b"hello hello hello\n";
/// 300 `a`, `b`, bytes 0-6, by `bzip2 -1`
pub(crate) const RUNS: &[u8] = &[
    0x42, 0x5a, 0x68, 0x31, 0x31, 0x41, 0x59, 0x26, 0x53, 0x59, 0x65, 0x77, 0x36, 0x25, 0x00, 0x00,
    0x06, 0x51, 0x00, 0xff, 0x00, 0x00, 0x20, 0x30, 0x00, 0x00, 0x08, 0x20, 0x00, 0x21, 0xa6, 0x80,
    0x68, 0x20, 0x1a, 0x69, 0xa1, 0x17, 0x89, 0xab, 0x40, 0x72, 0x76, 0xe3, 0xe2, 0xee, 0x48, 0xa7,
    0x0a, 0x12, 0x0c, 0xae, 0xe6, 0xc4, 0xa0,
];

pub(crate) fn runs_text() -> Vec<u8> {
    let mut v = vec![b'a'; 300];
    v.push(b'b');
    v.extend(0..7u8);
    v
}

pub(crate) struct Rng(pub(crate) u64);

impl Rng {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub(crate) fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

/// Data of a few shapes: runs, small alphabets, all bytes, noise.
pub(crate) fn shape(r: &mut Rng, len: usize) -> Vec<u8> {
    let kind = r.below(4);
    let mut v = Vec::with_capacity(len);
    while v.len() < len {
        match kind {
            0 => {
                let b = r.below(3) as u8;
                let n = 1 + r.below(300);
                v.extend(std::iter::repeat_n(b, n));
            }
            1 => v.push(b"acgt"[r.below(4)]),
            2 => v.push(v.len() as u8),
            _ => v.push(r.next() as u8),
        }
    }
    v.truncate(len);
    v
}

#[test]
fn tables_match_the_c_files() {
    assert_eq!(BZ2_CRC32_TABLE[1], 0x04c1_1db7);
    assert_eq!(BZ2_CRC32_TABLE[4], 0x1304_76dc);
    assert_eq!(BZ2_CRC32_TABLE[255], 0xb1f7_40b4);
    assert_eq!((BZ2_RNUMS[0], BZ2_RNUMS[511]), (619, 638));
    assert_eq!(BZ2_RNUMS.iter().sum::<i32>(), 278_212);
}

#[test]
fn tool_fixtures_decode() {
    for (s, want) in [
        (EMPTY, Vec::new()),
        (HELLO, HELLO_TEXT.to_vec()),
        (RUNS, runs_text()),
    ] {
        let d = bz2_decompress_stream(s, want.len() + 3);
        assert_eq!(d.result, Ok(want.clone()));
        assert_eq!(d.consumed, s.len());
        assert_eq!(bz2_decompress(s, want.len()), Ok(want));
    }
    assert_eq!(bz2_decompress(EMPTY, 0), Ok(Vec::new()));
}

#[test]
fn room_and_input_ends() {
    let n = HELLO_TEXT.len();
    assert_eq!(bz2_decompress(HELLO, n - 1), Err(Bz2Error::OutbuffFull));
    assert_eq!(bz2_decompress(HELLO, 0), Err(Bz2Error::OutbuffFull));
    assert_eq!(bz2_decompress(RUNS, 299), Err(Bz2Error::OutbuffFull));
    let mut first_full = None;
    for k in 0..HELLO.len() {
        assert_eq!(
            bz2_decompress(&HELLO[..k], n + 1),
            Err(Bz2Error::UnexpectedEof),
            "{k}"
        );
        // input and room run out together: the room decides (bzlib.c 1352-1359)
        assert_eq!(
            bz2_decompress(&HELLO[..k], 0),
            Err(Bz2Error::OutbuffFull),
            "{k}"
        );
        match bz2_decompress(&HELLO[..k], n) {
            Err(Bz2Error::OutbuffFull) => _ = first_full.get_or_insert(k),
            e => assert_eq!((e, first_full), (Err(Bz2Error::UnexpectedEof), None), "{k}"),
        }
    }
    // once the block is written the room is full, so a cut in the end marker is OUTBUFF_FULL
    assert!(first_full.is_some_and(|k| k > 30), "{first_full:?}");
    // trailing bytes after the stream are left unread
    let mut t = HELLO.to_vec();
    t.extend_from_slice(b"BZh9 and more");
    let d = bz2_decompress_stream(&t, n);
    assert_eq!(
        (d.result, d.consumed),
        (Ok(HELLO_TEXT.to_vec()), HELLO.len())
    );
}

#[test]
fn headers_and_crcs() {
    for bad in [&b"BZh0"[..], b"BZh:", b"BZH9", b"bZh9", b"BYh9", b"\x00"] {
        let mut s = bad.to_vec();
        s.extend_from_slice(&EMPTY[4..]);
        assert_eq!(bz2_decompress(&s, 10), Err(Bz2Error::Magic), "{bad:?}");
    }
    assert_eq!(bz2_decompress(b"BZh", 10), Err(Bz2Error::UnexpectedEof));
    // every byte of the block magic and of the end marker
    for i in 4..10 {
        let mut s = HELLO.to_vec();
        s[i] ^= 0x10;
        assert_eq!(bz2_decompress(&s, 99), Err(Bz2Error::Data), "{i}");
        let mut e = EMPTY.to_vec();
        e[i] ^= 0x01;
        assert_eq!(bz2_decompress(&e, 99), Err(Bz2Error::Data), "{i}");
    }
    // the block CRC and the combined CRC
    for i in [10, 13] {
        let mut s = HELLO.to_vec();
        s[i] ^= 0x04;
        assert_eq!(bz2_decompress(&s, 99), Err(Bz2Error::Data), "{i}");
    }
    let mut e = EMPTY.to_vec();
    e[13] = 1;
    assert_eq!(bz2_decompress(&e, 9), Err(Bz2Error::Data));
}

#[test]
fn writer_streams_round_trip() {
    let mut r = Rng(20_271_820);
    for it in 0..60 {
        let len = [0, 1, 2, 5, 50, 300, 1000, 5000][it % 8] + r.below(40);
        let data = shape(&mut r, len);
        let chunk = [len.max(1), 1, 7, 100, 999][r.below(5)];
        let level = 1 + r.below(9) as u8;
        for randomised in [false, true] {
            let s = tw::compress(&data, chunk, level, randomised);
            let d = bz2_decompress_stream(&s, data.len());
            assert_eq!(
                d.result.as_ref(),
                Ok(&data),
                "it {it} chunk {chunk} rand {randomised}"
            );
            assert_eq!(d.consumed, s.len());
            if !data.is_empty() {
                let short = bz2_decompress(&s, data.len() - 1);
                assert_eq!(short, Err(Bz2Error::OutbuffFull), "it {it}");
            }
            // two streams: the first only (bzlib.c 1329-1343)
            let mut two = s.clone();
            two.extend_from_slice(HELLO);
            let d = bz2_decompress_stream(&two, data.len() + 99);
            assert_eq!((d.result, d.consumed), (Ok(data.clone()), s.len()));
        }
    }
}

#[test]
fn room_ends_on_a_block_boundary() {
    let data = b"abcabcabcXYZ".repeat(20);
    for randomised in [false, true] {
        let s = tw::compress(&data, 60, 1, randomised);
        for room in [60, 120, 180] {
            assert_eq!(
                bz2_decompress(&s, room),
                Err(Bz2Error::OutbuffFull),
                "{room}"
            );
        }
        assert_eq!(bz2_decompress(&s, data.len()), Ok(data.clone()));
    }
}

#[test]
fn block_ending_inside_a_run_is_corrupt() {
    // "xaaaa" has no count byte: the count read wraps to 'x' (0x78), 124 'a' are written,
    // then nblock_used is past the end (bzlib.c 627-629)
    for randomised in [false, true] {
        let b = Block {
            rle1: b"xaaaa".to_vec(),
            crc: 0,
            randomised,
        };
        // the first mask bit is at byte 617, so both halves read the same bytes
        let s = tw::stream(&[b], 1);
        assert_eq!(
            bz2_decompress(&s, 1000),
            Err(Bz2Error::Data),
            "{randomised}"
        );
        assert_eq!(
            bz2_decompress(&s, 50),
            Err(Bz2Error::OutbuffFull),
            "{randomised}"
        );
    }
    // an empty block has no symbols in use
    let b = Block {
        rle1: Vec::new(),
        crc: 0,
        randomised: false,
    };
    assert_eq!(bz2_decompress(&tw::stream(&[b], 1), 9), Err(Bz2Error::Data));
}

#[test]
fn block_size_limit_is_exact() {
    // runs of 1-3 over {a, b}: no first-stage change, and the sorted block ends in a run
    let mut r = Rng(7);
    let mut data = Vec::new();
    let mut b = b'a';
    while data.len() < 100_001 {
        data.extend(std::iter::repeat_n(b, 1 + r.below(3)));
        b ^= 3;
    }
    data.truncate(100_001);
    assert!(tw::rle1(&data).eq(&data), "no run of four");
    let full = tw::compress(&data[..100_000], 100_000, 1, false);
    let got = bz2_decompress(&full, 100_000);
    assert!(
        got.is_ok_and(|v| v[..] == data[..100_000]),
        "exactly nblockMAX"
    );
    let over = tw::compress(&data, 100_001, 1, false);
    assert_eq!(bz2_decompress(&over, 200_000), Err(Bz2Error::Data));
    let ok2 = tw::compress(&data, 100_001, 2, false);
    let got = bz2_decompress(&ok2, 200_000);
    assert!(got.is_ok_and(|v| v == data), "level 2");
}

#[test]
fn randomised_block_past_the_rnums_table() {
    // 290 000 bytes: the mask table (278 212 bytes) wraps
    let mut r = Rng(3);
    let data: Vec<u8> = (0..290_000).map(|_| b"xyz"[r.below(3)]).collect();
    let s = tw::compress(&data, data.len(), 3, true);
    let got = bz2_decompress(&s, data.len());
    assert!(got.is_ok_and(|v| v == data), "randomised past the table");
}

#[test]
fn damaged_streams_never_panic() {
    let mut r = Rng(20_271_829);
    let mut bases: Vec<Vec<u8>> = vec![EMPTY.to_vec(), HELLO.to_vec(), RUNS.to_vec()];
    for k in 0..6 {
        let d = shape(&mut r, 50 + k * 200);
        bases.push(tw::compress(&d, 64 + k * 100, 1, k % 2 == 1));
    }
    let mut outcomes = [0usize; 5];
    for i in 0..6000 {
        let mut s = bases[i % bases.len()].clone();
        for _ in 0..=r.below(3) {
            let p = r.below(s.len());
            match r.below(4) {
                0 => s[p] ^= 1 << r.below(8),
                1 => s[p] = r.next() as u8,
                2 => s.truncate(p),
                _ => s.insert(p, r.next() as u8),
            }
            if s.is_empty() {
                break;
            }
        }
        let room = if i % 4 == 0 { r.below(400) } else { 1 << 20 };
        let d = bz2_decompress_stream(&s, room);
        assert!(d.consumed <= s.len());
        let slot = match d.result {
            Ok(v) => {
                assert!(v.len() <= room);
                0
            }
            Err(Bz2Error::Data) => 1,
            Err(Bz2Error::Magic) => 2,
            Err(Bz2Error::UnexpectedEof | Bz2Error::OutbuffFull) => 3,
            Err(Bz2Error::Undefined(_)) => 4,
            Err(e @ (Bz2Error::Param | Bz2Error::Sequence)) => panic!("decoder gave {e}"),
        };
        outcomes[slot] += 1;
    }
    assert_eq!(outcomes[4], 0, "{outcomes:?}");
    assert!(outcomes[..4].iter().all(|&n| n > 0), "{outcomes:?}");
}
