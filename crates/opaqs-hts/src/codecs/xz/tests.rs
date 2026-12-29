//! Unit tests of the xz decoder: the check algorithms, the liblzma test vectors (with
//! `OPAQS_XZ_TESTFILES` naming `xz-5.8.4\tests\files`), every filter and LZMA2 chunk kind
//! through the test writer, the memory limit edge, truncations, trailing bytes, damaged
//! streams and the stops of `lzma_code`.

use super::testwriter::{self as w, ChunkKind, HeaderSpec, Plan};
use super::{
    Action, CONCATENATED, EASY_DECODER_MEMUSAGE_9, Ret, TELL_ANY_CHECK, TELL_NO_CHECK,
    TELL_UNSUPPORTED_CHECK, XzDecoder, XzError, crc32, crc64, sha256, xz_decompress,
};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

/// An application loop over `lzma_code`: input in pieces of `inc` bytes, output room of
/// `room` bytes per call, `LZMA_FINISH` once all input is given; until the stream ends or
/// a call fails.
fn drive(input: &[u8], flags: u32, inc: usize, room: usize) -> (Ret, Vec<u8>) {
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, flags).expect("flags");
    let mut out = Vec::new();
    let mut buf = vec![0u8; room];
    let (mut given, mut pos) = (0usize, 0usize);
    loop {
        given = (given + inc).min(input.len()).max(given);
        let act = if given == input.len() {
            Action::Finish
        } else {
            Action::Run
        };
        let s = d.code(&input[pos..given], &mut buf, act);
        pos += s.used;
        out.extend_from_slice(&buf[..s.written]);
        match s.ret {
            Ret::Ok if !(given == input.len() && s.used == 0 && s.written == 0 && pos == given) => {
            }
            Ret::Ok => {
                // one more call with nothing new: lzma_code's second no-progress call
                let s2 = d.code(&input[pos..given], &mut buf, act);
                out.extend_from_slice(&buf[..s2.written]);
                if s2.written == 0 {
                    return (s2.ret, out);
                }
            }
            r => return (r, out),
        }
    }
}

fn whole(input: &[u8], flags: u32) -> (Ret, Vec<u8>) {
    drive(input, flags, usize::MAX / 2, 1 << 22)
}

fn noise(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| r.next() as u8).collect()
}

/// Text-like data with repeats near and far (so every match path shows up).
fn texty(r: &mut Rng, n: usize) -> Vec<u8> {
    let words: [&[u8]; 8] = [
        b"ACGT",
        b"acgtN",
        b"read",
        b" 1234 ",
        b"\n",
        b"\x00\x00",
        b"QQQQQQQQ",
        b"xyz",
    ];
    let mut v = Vec::with_capacity(n);
    while v.len() < n {
        match r.below(10) {
            0..=5 => v.extend_from_slice(words[r.below(8) as usize]),
            6 if v.len() > 10 => {
                let back = 1 + r.below(v.len() as u64) as usize;
                let len = 1 + r.below(300) as usize;
                for _ in 0..len {
                    let b = v[v.len() - back];
                    v.push(b);
                }
            }
            _ => v.push(r.next() as u8),
        }
    }
    v.truncate(n);
    v
}

/// Bytes rich in the opcodes every BCJ filter looks for.
fn code_like(r: &mut Rng, n: usize) -> Vec<u8> {
    const OPS: [u8; 22] = [
        0x00, 0xFF, 0xE8, 0xE9, 0xEB, 0x48, 0x49, 0x4B, 0x40, 0x7F, 0xF0, 0xF7, 0xF8, 0x94, 0x90,
        0xEF, 0x17, 0x10, 0x11, 0x16, 0x01, 0x05,
    ];
    (0..n)
        .map(|_| {
            if r.below(3) == 0 {
                r.next() as u8
            } else {
                OPS[r.below(OPS.len() as u64) as usize]
            }
        })
        .collect()
}

fn hs() -> HeaderSpec {
    HeaderSpec::default()
}

#[test]
fn check_algorithms_give_the_published_values() {
    assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
    assert_eq!(crc64(b"123456789"), 0x995D_C9BB_DF19_39FA);
    let hex = |d: [u8; 32]| d.iter().map(|b| format!("{b:02x}")).collect::<String>();
    assert_eq!(
        hex(sha256(b"")),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        hex(sha256(b"abc")),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(
        hex(sha256(
            b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"
        )),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
    // pieces give the same digest
    let mut s = super::Sha256::default();
    for c in b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq".chunks(7) {
        s.update(c);
    }
    assert_eq!(
        hex(s.finish()),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
    assert_eq!(super::check_size(10), 32);
    assert_eq!(super::check_size(2), 4);
    assert!(!super::check_is_supported(2));
}

/// Every file of liblzma's test set gives the outcome its name says. `.lz` and `.lzma`
/// files are not .xz: the stream decoder gives `LZMA_FORMAT_ERROR`.
#[test]
fn liblzma_test_vectors() {
    let Some(dir) = std::env::var_os("OPAQS_XZ_TESTFILES") else {
        eprintln!("liblzma_test_vectors skipped: OPAQS_XZ_TESTFILES is not set");
        return;
    };
    let mut names: Vec<_> = std::fs::read_dir(&dir)
        .expect("OPAQS_XZ_TESTFILES")
        .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
        .filter(|n| {
            n.starts_with("good-") || n.starts_with("bad-") || n.starts_with("unsupported-")
        })
        .collect();
    names.sort();
    // the codes liblzma 5.8.4 gives (README section 2 where it says)
    let pinned: &[(&str, Ret)] = &[
        ("bad-0-header_magic.xz", Ret::FormatError),
        ("bad-0-footer_magic.xz", Ret::DataError),
        ("bad-0cat-header_magic.xz", Ret::DataError),
        ("unsupported-block_header.xz", Ret::OptionsError),
        ("unsupported-filter_flags-1.xz", Ret::OptionsError),
        ("unsupported-filter_flags-2.xz", Ret::OptionsError),
        ("unsupported-filter_flags-3.xz", Ret::OptionsError),
    ];
    let (mut good, mut bad, mut unsup, mut other) = (0, 0, 0, 0);
    for n in &names {
        let data = std::fs::read(std::path::Path::new(&dir).join(n)).expect("read");
        let (ret, out) = whole(&data, CONCATENATED);
        if !std::path::Path::new(n)
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("xz"))
        {
            assert_eq!(ret, Ret::FormatError, "{n}");
            other += 1;
            continue;
        }
        if let Some((_, want)) = pinned.iter().find(|(p, _)| p == n) {
            assert_eq!(ret, *want, "{n}");
        }
        if n.starts_with("good-") {
            assert_eq!(ret, Ret::StreamEnd, "{n}");
            good += 1;
            // the same with every output room and input piece
            for (inc, room) in [(1, 1), (7, 3), (1 << 20, 1), (5, 4096)] {
                assert_eq!(
                    drive(&data, CONCATENATED, inc, room),
                    (ret, out.clone()),
                    "{n} {inc} {room}"
                );
            }
            // htslib's call: the first stream (the cat/pad files hold only empty streams)
            assert_eq!(xz_decompress(&data, out.len()), Ok(out.clone()), "{n}");
        } else if n.starts_with("bad-") {
            assert!(!matches!(ret, Ret::Ok | Ret::StreamEnd), "{n}: {ret:?}");
            bad += 1;
            for (inc, room) in [(1, 1), (3, 64)] {
                assert_eq!(
                    drive(&data, CONCATENATED, inc, room).0,
                    ret,
                    "{n} {inc} {room}"
                );
            }
        } else if n == "unsupported-check.xz" {
            // decoded without the check unless the caller asks to be told
            assert_eq!(ret, Ret::StreamEnd, "{n}");
            assert_eq!(
                whole(&data, TELL_UNSUPPORTED_CHECK).0,
                Ret::UnsupportedCheck
            );
            unsup += 1;
        } else {
            assert_eq!(ret, Ret::OptionsError, "{n}");
            unsup += 1;
        }
        eprintln!("{n}: {ret:?} ({} bytes out)", out.len());
    }
    eprintln!("vectors: {good} good, {bad} bad, {unsup} unsupported .xz; {other} .lz/.lzma");
    assert_eq!((good, bad, unsup, other), (22, 44, 5, 26));
    // the files that hold the same data (README 2.1) decode to the same bytes
    let dec = |n: &str| {
        whole(
            &std::fs::read(std::path::Path::new(&dir).join(n)).expect("read"),
            0,
        )
        .1
    };
    let hello = dec("good-1-check-none.xz");
    assert_eq!(hello, b"Hello\nWorld!\n");
    for n in [
        "good-1-check-crc32.xz",
        "good-1-check-crc64.xz",
        "good-1-check-sha256.xz",
        "good-1-block_header-1.xz",
        "good-1-block_header-2.xz",
        "good-1-block_header-3.xz",
        "good-2-lzma2.xz",
        "unsupported-check.xz",
    ] {
        assert_eq!(dec(n), hello, "{n}");
    }
    let lorem = dec("good-1-lzma2-1.xz");
    assert!(
        lorem.starts_with(b"Lorem ipsum dolor sit amet"),
        "{lorem:?}"
    );
    for n in [
        "good-1-lzma2-2.xz",
        "good-1-lzma2-3.xz",
        "good-1-lzma2-4.xz",
        "good-1-3delta-lzma2.xz",
    ] {
        assert_eq!(dec(n), lorem, "{n}");
    }
    assert_eq!(
        dec("good-1-arm64-lzma2-1.xz"),
        dec("good-1-arm64-lzma2-2.xz")
    );
}

#[test]
fn round_trips_through_every_check_and_header_form() {
    let mut r = Rng(0x9E37_79B9_7F4A_7C15);
    for i in 0..60 {
        let n = [0, 1, 2, 100, 5000, 70_000][i % 6];
        let raw = if i % 2 == 0 {
            texty(&mut r, n)
        } else {
            noise(&mut r, n)
        };
        let check = [0u8, 1, 4, 10, 2, 7, 13, 15][i % 8];
        let h = HeaderSpec {
            comp_size: i % 3 == 0,
            uncomp_size: i % 4 < 2,
            padding: (i % 5) * 3,
        };
        let plan = if i % 7 == 0 {
            Plan::stored()
        } else {
            Plan::lzma(1 << 16)
        };
        if raw.is_empty() && i % 3 == 0 {
            continue; // an empty LZMA2 payload is the end marker alone: covered below
        }
        let s = w::xz(&raw, &[], &plan, check, &h);
        assert_eq!(whole(&s, 0), (Ret::StreamEnd, raw.clone()), "case {i}");
        assert_eq!(xz_decompress(&s, raw.len()), Ok(raw.clone()), "case {i}");
        if !raw.is_empty() {
            assert_eq!(
                xz_decompress(&s, raw.len() - 1),
                Err(XzError::Longer(raw.len() as u64)),
                "case {i}"
            );
        }
        // the stored check is checked: flip each byte of it in turn
        if check != 0 && !raw.is_empty() {
            let payload = w::lzma2(&raw, &plan);
            let blk = w::block(&[(0x21, vec![16])], &h, check, &raw, &payload);
            let size = super::check_size(check);
            for k in 0..size {
                let mut b = blk.clone();
                let at = b.0.len() - 1 - k;
                b.0[at] ^= 0x40;
                let got = whole(&w::stream(check, &[b]), 0).0;
                if super::check_is_supported(check) {
                    assert_eq!(got, Ret::DataError, "case {i} check byte {k}");
                } else {
                    assert_eq!(
                        got,
                        Ret::StreamEnd,
                        "case {i}: an unsupported check is skipped"
                    );
                }
            }
        }
    }
}

#[test]
fn lzma_round_trips_with_matches_props_and_windows() {
    let mut r = Rng(77);
    for i in 0..80 {
        let n = 1 + r.below(if i % 10 == 0 { 300_000 } else { 20_000 }) as usize;
        let raw = texty(&mut r, n);
        let lc = r.below(5) as u32;
        let lp = r.below(u64::from(5 - lc)) as u32;
        let pb = r.below(5) as u32;
        let window = [4096usize, 6000, 65_536, 1 << 20][i % 4];
        let mut plan = Plan::lzma(window);
        plan.props = (lc, lp, pb);
        plan.props2 = Some((r.below(3) as u32, 0, r.below(5) as u32));
        let sizes = [1usize, 2, 100, 4095, 1 << 15];
        plan.chunks = (0..6)
            .map(|k| {
                let kind = if k == 0 {
                    ChunkKind::Lzma { control: 0xE0 }
                } else {
                    match r.below(6) {
                        1 => ChunkKind::Lzma { control: 0xA0 },
                        2 => ChunkKind::Lzma { control: 0xC0 },
                        3 => ChunkKind::Lzma { control: 0xE0 },
                        4 => ChunkKind::Stored { reset_dict: false },
                        _ => ChunkKind::Lzma { control: 0x80 },
                    }
                };
                (kind, sizes[r.below(5) as usize])
            })
            .collect();
        let s = w::xz(&raw, &[], &plan, 1, &hs());
        let got = whole(&s, 0);
        assert_eq!(got.0, Ret::StreamEnd, "case {i} {plan:?}");
        assert!(got.1 == raw, "case {i}");
        // output rooms of every size stop the decoder anywhere
        let room = 1 + r.below(5000) as usize;
        assert_eq!(
            drive(&s, 0, 1 + r.below(100) as usize, room),
            (Ret::StreamEnd, raw),
            "case {i}"
        );
    }
}

#[test]
fn lzma2_chunk_rules() {
    use ChunkKind::{Lzma, Stored};
    let raw = b"hello hello hello world, hello world".repeat(20);
    let one = |chunks: Vec<(ChunkKind, usize)>| {
        let mut p = Plan::lzma(1 << 16);
        p.chunks = chunks;
        whole(&w::xz(&raw, &[], &p, 1, &hs()), 0).0
    };
    assert_eq!(
        one(vec![
            (Lzma { control: 0xE0 }, 100),
            (Stored { reset_dict: false }, 50),
            (Lzma { control: 0x80 }, 1000)
        ]),
        Ret::StreamEnd
    );
    assert_eq!(
        one(vec![
            (Stored { reset_dict: true }, 10),
            (Lzma { control: 0xC0 }, 1000)
        ]),
        Ret::StreamEnd
    );
    assert_eq!(
        one(vec![
            (Stored { reset_dict: true }, 10),
            (Stored { reset_dict: true }, 10),
            (Lzma { control: 0xE0 }, 1000)
        ]),
        Ret::StreamEnd
    );
    // the first chunk must reset the dictionary
    assert_eq!(one(vec![(Lzma { control: 0xC0 }, 1000)]), Ret::DataError);
    assert_eq!(
        one(vec![(Stored { reset_dict: false }, 1000)]),
        Ret::DataError
    );
    // after a stored chunk with a dictionary reset, LZMA needs new properties
    assert_eq!(
        one(vec![
            (Stored { reset_dict: true }, 10),
            (Lzma { control: 0xA0 }, 1000)
        ]),
        Ret::DataError
    );
    assert_eq!(
        one(vec![
            (Stored { reset_dict: true }, 10),
            (Lzma { control: 0x80 }, 1000)
        ]),
        Ret::DataError
    );
    // a reserved control byte, a bad property byte, an LZMA chunk that reads too much
    let mut p = Plan::lzma(1 << 16);
    p.chunks = vec![(Stored { reset_dict: true }, 5000)];
    let base = w::lzma2(&raw, &p);
    for (control, want) in [(3u8, Ret::DataError), (0x7F, Ret::DataError)] {
        let mut b = base.clone();
        b[0] = control;
        let blk = w::block(&[(0x21, vec![16])], &hs(), 0, &raw, &b);
        assert_eq!(
            whole(&w::stream(0, &[blk]), 0).0,
            want,
            "control {control:#x}"
        );
    }
    let mut lz = Plan::lzma(1 << 16);
    lz.chunks = vec![(Lzma { control: 0xE0 }, 5000)];
    let good = w::lzma2(&raw, &lz);
    for (at, v, want) in [
        (5usize, 225u8, Ret::DataError),
        (5, 9 * 5, Ret::DataError),
        (3, 0xFF, Ret::DataError),
    ] {
        // byte 5 is the property byte (lc+lp > 4 or > 224); bytes 3-4 the packed size
        let mut b = good.clone();
        b[at] = v;
        let blk = w::block(&[(0x21, vec![16])], &hs(), 0, &raw, &b);
        let got = whole(&w::stream(0, &[blk]), 0).0;
        assert_eq!(got, want, "byte {at} = {v}");
    }
    // a dictionary property over 40 or with reserved bits
    for prop in [41u8, 0x40] {
        let blk = w::block(&[(0x21, vec![prop])], &hs(), 0, &raw, &good);
        assert_eq!(whole(&w::stream(0, &[blk]), 0).0, Ret::OptionsError);
    }
}

#[test]
fn every_filter_round_trips() {
    let mut r = Rng(4242);
    let lz = Plan::lzma(1 << 16);
    for id in [4u64, 5, 6, 7, 8, 9, 0x0A, 0x0B] {
        let mut changed = 0;
        for i in 0..12 {
            let n = [0usize, 1, 3, 4, 7, 15, 17, 100, 1000, 4097, 30_000, 70_001][i];
            let raw = code_like(&mut r, n);
            let start = match id {
                4 => r.next() as u32,
                6 => (r.next() as u32) & !15,
                8 | 0x0B => (r.next() as u32) & !1,
                _ => (r.next() as u32) & !3,
            };
            for props in [vec![], start.to_le_bytes().to_vec()] {
                let enc = w::bcj_encode(id, if props.is_empty() { 0 } else { start }, &raw);
                changed += usize::from(enc != raw);
                let s = w::xz(&raw, &[(id, props.clone())], &lz, 4, &hs());
                assert_eq!(
                    whole(&s, 0),
                    (Ret::StreamEnd, raw.clone()),
                    "filter {id} n {n}"
                );
                let room = 1 + r.below(40) as usize;
                assert_eq!(
                    drive(&s, 0, 1 + r.below(9) as usize, room).1,
                    raw,
                    "filter {id} n {n} room {room}"
                );
            }
        }
        assert!(changed > 4, "filter {id} never changed the data");
        // a start offset off the filter's alignment
        if id != 4 {
            let s = w::xz(
                b"0123456789",
                &[(id, 1u32.to_le_bytes().to_vec())],
                &lz,
                1,
                &hs(),
            );
            assert_eq!(whole(&s, 0).0, Ret::OptionsError, "filter {id}");
        }
        // properties of a wrong size
        let s = w::xz(b"0123456789", &[(id, vec![0, 0])], &lz, 1, &hs());
        assert_eq!(whole(&s, 0).0, Ret::OptionsError);
    }
    for dist in [0u8, 1, 3, 255] {
        let raw = texty(&mut r, 20_000);
        let s = w::xz(&raw, &[(3, vec![dist])], &lz, 10, &hs());
        assert_eq!(whole(&s, 0), (Ret::StreamEnd, raw.clone()), "delta {dist}");
        assert_eq!(drive(&s, 0, 3, 5).1, raw);
    }
    // chains of four, with the filters in any order before LZMA2
    for chain in [
        vec![(3u64, vec![1u8]), (4, vec![]), (3, vec![0])],
        vec![(7, vec![]), (8, vec![]), (0x0A, vec![])],
        vec![(0x0B, vec![]), (3, vec![7]), (6, vec![])],
    ] {
        let raw = code_like(&mut r, 50_000);
        let s = w::xz(&raw, &chain, &lz, 1, &hs());
        assert_eq!(whole(&s, 0), (Ret::StreamEnd, raw.clone()), "{chain:?}");
        assert_eq!(drive(&s, 0, 11, 13).1, raw, "{chain:?}");
    }
    // delta last, LZMA2 not last, an unknown ID, an ID past the reserved start
    let pay = w::lzma2(b"abc", &Plan::stored());
    for (filters, want) in [
        (vec![(3u64, vec![0u8])], Ret::OptionsError),
        (vec![(0x21, vec![16]), (0x21, vec![16])], Ret::OptionsError),
        (vec![(0x7F, vec![]), (0x21, vec![16])], Ret::OptionsError),
        (vec![(1 << 62, vec![]), (0x21, vec![16])], Ret::DataError),
    ] {
        let blk = w::block(&filters, &hs(), 1, b"abc", &pay);
        assert_eq!(whole(&w::stream(1, &[blk]), 0).0, want, "{filters:?}");
    }
}

#[test]
fn memory_limit_edge_is_preset_nine() {
    let raw = b"memlimit".repeat(100);
    let pay = w::lzma2(&raw, &Plan::stored());
    let one = |filters: Vec<(u64, Vec<u8>)>, pre: &[u8]| {
        let mut full = filters;
        let body = if pre.is_empty() {
            pay.clone()
        } else {
            w::lzma2(pre, &Plan::stored())
        };
        full.push((0x21, vec![]));
        let n = full.len();
        full[n - 1].1 = vec![0];
        (full, body)
    };
    let _ = one;
    // 64 MiB (prop 28) alone fits, 96 MiB (29) does not; 64 MiB with another filter does not
    for (prop, pre, want) in [
        (28u8, vec![], Ret::StreamEnd),
        (29, vec![], Ret::MemlimitError),
        (40, vec![], Ret::MemlimitError),
        (28, vec![(3u64, vec![0u8])], Ret::MemlimitError),
        (28, vec![(4, vec![])], Ret::MemlimitError),
        (
            27,
            vec![(3, vec![0]), (4, vec![]), (3, vec![0])],
            Ret::StreamEnd,
        ),
    ] {
        let mut filters = pre.clone();
        filters.push((0x21, vec![prop]));
        let mut data = raw.clone();
        for (id, p) in &pre {
            data = if *id == 3 {
                w::delta_encode(usize::from(p[0]) + 1, &data)
            } else {
                w::bcj_encode(*id, 0, &data)
            };
        }
        let body = w::lzma2(&data, &Plan::stored());
        let blk = w::block(&filters, &hs(), 1, &raw, &body);
        let s = w::stream(1, &[blk]);
        let (ret, out) = whole(&s, 0);
        assert_eq!(ret, want, "prop {prop} {pre:?}");
        if want == Ret::StreamEnd {
            assert_eq!(out, raw);
            assert_eq!(xz_decompress(&s, raw.len()), Ok(raw.clone()));
        } else {
            assert_eq!(
                xz_decompress(&s, raw.len()),
                Err(XzError::Run(Ret::MemlimitError))
            );
        }
    }
}

#[test]
fn truncation_at_every_byte_gives_a_prefix() {
    let mut r = Rng(5);
    let raw = texty(&mut r, 3000);
    for (k, plan) in [Plan::lzma(1 << 16), Plan::stored()]
        .into_iter()
        .enumerate()
    {
        let s = w::xz(&raw, &[(3, vec![0])], &plan, [1, 10][k], &hs());
        let mut last = 0;
        for cut in 0..s.len() {
            // htslib's call never fails on a cut stream: the closing LZMA_FINISH call makes
            // no progress and so returns LZMA_OK
            let got = xz_decompress(&s[..cut], raw.len()).expect("a cut stream succeeds in C");
            assert!(raw.starts_with(&got), "cut {cut}");
            assert!(got.len() >= last, "cut {cut}");
            last = got.len();
            // a streaming caller sees the cut: LZMA_BUF_ERROR on the second idle call
            let (ret, _) = whole(&s[..cut], 0);
            assert_eq!(ret, Ret::BufError, "cut {cut}");
        }
        assert_eq!(
            last,
            raw.len(),
            "the cut before the last byte holds all data"
        );
        assert_eq!(xz_decompress(&s, raw.len()), Ok(raw.clone()));
    }
}

#[test]
fn bytes_after_the_stream() {
    let raw = b"after the stream".to_vec();
    let s = w::xz(&raw, &[], &Plan::lzma(4096), 1, &hs());
    let second = w::xz(b"SECOND", &[], &Plan::stored(), 4, &hs());
    let cases: Vec<(Vec<u8>, Ret, Vec<u8>)> = vec![
        (
            [s.clone(), vec![0; 4]].concat(),
            Ret::StreamEnd,
            raw.clone(),
        ),
        (
            [s.clone(), vec![0; 5]].concat(),
            Ret::DataError,
            raw.clone(),
        ),
        // a non-zero byte starts a new stream header: 7 bytes are too few to judge it
        (
            [s.clone(), b"garbage".to_vec()].concat(),
            Ret::BufError,
            raw.clone(),
        ),
        (
            [s.clone(), b"garbage garbage".to_vec()].concat(),
            Ret::DataError,
            raw.clone(),
        ),
        (
            [s.clone(), second.clone()].concat(),
            Ret::StreamEnd,
            [raw.clone(), b"SECOND".to_vec()].concat(),
        ),
        (
            [s.clone(), vec![0; 8], second.clone()].concat(),
            Ret::StreamEnd,
            [raw.clone(), b"SECOND".to_vec()].concat(),
        ),
        (
            [s.clone(), vec![0; 3], second.clone()].concat(),
            Ret::DataError,
            raw.clone(),
        ),
    ];
    for (i, (data, want, out)) in cases.iter().enumerate() {
        // htslib: flags 0, so everything after the first stream is ignored
        assert_eq!(xz_decompress(data, raw.len()), Ok(raw.clone()), "case {i}");
        assert_eq!(whole(data, 0), (Ret::StreamEnd, raw.clone()), "case {i}");
        let got = whole(data, CONCATENATED);
        assert_eq!(got.0, *want, "case {i}");
        assert!(got.1.starts_with(out) || got.1 == *out, "case {i}");
    }
}

#[test]
fn container_errors() {
    let raw = b"container".repeat(30);
    let pay = w::lzma2(&raw, &Plan::lzma(4096));
    let filters = vec![(0x21u64, vec![0u8])];
    let full =
        |hs: &HeaderSpec, check: u8| w::stream(check, &[w::block(&filters, hs, check, &raw, &pay)]);
    let good = full(
        &HeaderSpec {
            comp_size: true,
            uncomp_size: true,
            padding: 0,
        },
        1,
    );
    assert_eq!(whole(&good, 0), (Ret::StreamEnd, raw.clone()));
    let flip = |at: usize, x: u8| {
        let mut b = good.clone();
        b[at] ^= x;
        whole(&b, 0).0
    };
    assert_eq!(flip(0, 1), Ret::FormatError); // header magic
    assert_eq!(flip(7, 0x10), Ret::DataError); // flags under the header CRC
    assert_eq!(flip(9, 1), Ret::DataError); // header CRC
    assert_eq!(flip(13, 0x04), Ret::DataError); // block flags under the block CRC
    let n = good.len();
    assert_eq!(flip(n - 1, 1), Ret::DataError); // footer magic
    assert_eq!(flip(n - 12, 1), Ret::DataError); // footer CRC
    // reserved stream flag bits with a right CRC
    let mut h = good.clone();
    h[6] = 1;
    let c = crc32(&h[6..8]);
    h[8..12].copy_from_slice(&c.to_le_bytes());
    assert_eq!(whole(&h, 0).0, Ret::OptionsError);
    // block header: reserved flag bits, non-zero padding (with right CRCs)
    let fixed = |mut b: Vec<u8>, at: usize, v: u8| {
        b[at] = v;
        let hs = (usize::from(b[12]) + 1) * 4;
        let c = crc32(&b[12..12 + hs - 4]);
        b[12 + hs - 4..12 + hs].copy_from_slice(&c.to_le_bytes());
        whole(&b, 0).0
    };
    assert_eq!(fixed(good.clone(), 13, good[13] | 0x04), Ret::OptionsError);
    let padded = full(
        &HeaderSpec {
            comp_size: false,
            uncomp_size: false,
            padding: 4,
        },
        1,
    );
    let hlen = (usize::from(padded[12]) + 1) * 4;
    assert_eq!(fixed(padded.clone(), 12 + hlen - 5, 1), Ret::OptionsError);
    // declared sizes that disagree with the data
    for (cs, us) in [(true, false), (false, true)] {
        let mut b = w::block(
            &filters,
            &HeaderSpec {
                comp_size: cs,
                uncomp_size: us,
                padding: 0,
            },
            1,
            &raw,
            &pay,
        )
        .0;
        b[2] = b[2].wrapping_add(1);
        let hl = (usize::from(b[0]) + 1) * 4;
        let c = crc32(&b[..hl - 4]);
        b[hl - 4..hl].copy_from_slice(&c.to_le_bytes());
        let s = [w::stream_header(1), b, w::index(&[(1, 1)])].concat();
        assert_eq!(whole(&s, 0).0, Ret::DataError, "{cs} {us}");
    }
    // the index: count, sizes, padding, CRC; the backward size; a footer check ID
    let blk = w::block(&filters, &hs(), 1, &raw, &pay);
    let (u, c) = (blk.1, blk.2);
    let mk = |x: Vec<u8>, back: usize, fcheck: u8| {
        let mut s = w::stream_header(1);
        s.extend_from_slice(&blk.0);
        s.extend_from_slice(&x);
        s.extend(w::stream_footer(fcheck, back));
        whole(&s, 0).0
    };
    let ix = w::index(&[(u, c)]);
    assert_eq!(mk(ix.clone(), ix.len(), 1), Ret::StreamEnd);
    assert_eq!(
        mk(w::index(&[(u, c), (u, c)]), ix.len() + 4, 1),
        Ret::DataError
    );
    assert_eq!(mk(w::index(&[(u + 1, c)]), ix.len(), 1), Ret::DataError);
    assert_eq!(mk(w::index(&[(u, c + 1)]), ix.len(), 1), Ret::DataError);
    assert_eq!(mk(w::index(&[(u, c)]), ix.len() + 4, 1), Ret::DataError);
    assert_eq!(mk(w::index(&[(u, c)]), ix.len(), 4), Ret::DataError);
    let mut bad_crc = ix.clone();
    let l = bad_crc.len();
    bad_crc[l - 1] ^= 1;
    assert_eq!(mk(bad_crc, ix.len(), 1), Ret::DataError);
    // two blocks with their records swapped: the sums agree, only the hash of the records
    // tells (index_hash.c 283-298)
    let small = w::block(
        &filters,
        &hs(),
        1,
        b"abc",
        &w::lzma2(b"abc", &Plan::stored()),
    );
    let two = [w::stream_header(1), blk.0.clone(), small.0.clone()].concat();
    let swapped = w::index(&[(small.1, small.2), (u, c)]);
    let right = w::index(&[(u, c), (small.1, small.2)]);
    assert_eq!(swapped.len(), right.len());
    let with = |x: &[u8]| [two.clone(), x.to_vec(), w::stream_footer(1, x.len())].concat();
    assert_eq!(whole(&with(&right), 0).0, Ret::StreamEnd);
    assert_eq!(whole(&with(&swapped), 0).0, Ret::DataError);
    // the checks: none told, unsupported told, any told
    let none = full(&hs(), 0);
    assert_eq!(whole(&none, TELL_NO_CHECK).0, Ret::NoCheck);
    assert_eq!(
        whole(&full(&hs(), 2), TELL_UNSUPPORTED_CHECK).0,
        Ret::UnsupportedCheck
    );
    assert_eq!(whole(&full(&hs(), 2), 0), (Ret::StreamEnd, raw.clone()));
    assert_eq!(whole(&none, TELL_ANY_CHECK).0, Ret::GetCheck);
    assert!(XzDecoder::new(1, 0x40).is_err());
}

/// A VLI may take 9 bytes at most (vli_decoder.c 62-80): a 10-byte Uncompressed Size whose
/// last byte only holds bits past 64 (so the value is right modulo 2^64) is refused, as is
/// the same 10-byte form in the Index; 9 bytes of a too big value are refused by the size
/// tests instead.
#[test]
fn vli_longer_than_nine_bytes() {
    let raw = b"vli".repeat(50);
    let pay = w::lzma2(&raw, &Plan::stored());
    let padded = |v: u64, n: usize| {
        let mut o: Vec<u8> = (0..n - 1)
            .map(|i| ((v >> (7 * i)) & 0x7F) as u8 | 0x80)
            .collect();
        o.push(2); // bit 64 and up: lost in a u64
        o
    };
    let mk = |uncomp_vli: &[u8], index_vli: &[u8]| {
        let mut h = vec![0u8, 0x80];
        h.extend_from_slice(uncomp_vli);
        h.extend_from_slice(&[0x21, 1, 0]);
        while (h.len() + 4) % 4 != 0 {
            h.push(0);
        }
        h[0] = ((h.len() + 4) / 4 - 1) as u8;
        let c = crc32(&h);
        h.extend_from_slice(&c.to_le_bytes());
        let unpadded = (h.len() + pay.len()) as u64;
        let mut b = h;
        b.extend_from_slice(&pay);
        while b.len() % 4 != 0 {
            b.push(0);
        }
        let mut x = vec![0u8, 1];
        x.extend(w::vli(unpadded));
        x.extend_from_slice(index_vli);
        while x.len() % 4 != 0 {
            x.push(0);
        }
        let c = crc32(&x);
        x.extend_from_slice(&c.to_le_bytes());
        let s = [
            w::stream_header(0),
            b,
            x.clone(),
            w::stream_footer(0, x.len()),
        ]
        .concat();
        whole(&s, 0)
    };
    let n = raw.len() as u64;
    assert_eq!(mk(&w::vli(n), &w::vli(n)), (Ret::StreamEnd, raw.clone()));
    assert_eq!(mk(&padded(n, 10), &w::vli(n)).0, Ret::DataError);
    assert_eq!(mk(&w::vli(n), &padded(n, 10)).0, Ret::DataError);
    assert_eq!(mk(&padded(n, 9), &w::vli(n)).0, Ret::DataError);
}

#[test]
fn lzma_code_sequence_rules() {
    let raw = b"sequence".repeat(10);
    let s = w::xz(&raw, &[], &Plan::lzma(4096), 1, &hs());
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).expect("init");
    let mut out = vec![0u8; 1000];
    let a = d.code(&s, &mut out, Action::Run);
    assert_eq!(
        (a.ret, a.used, a.written),
        (Ret::StreamEnd, s.len(), raw.len())
    );
    // after the end, every call says so
    assert_eq!(d.code(&s, &mut out, Action::Run).ret, Ret::StreamEnd);
    assert_eq!(d.code(&[], &mut out, Action::Finish).ret, Ret::StreamEnd);
    // LZMA_FINISH with other input is a programming error; after an error, PROG_ERROR
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).expect("init");
    assert_eq!(d.code(&s[..10], &mut out, Action::Finish).ret, Ret::Ok);
    assert_eq!(
        d.code(&s[..5], &mut out, Action::Finish).ret,
        Ret::ProgError
    );
    assert_eq!(d.code(&s[10..], &mut out, Action::Run).ret, Ret::ProgError);
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).expect("init");
    assert_eq!(
        d.code(b"not xz at all", &mut out, Action::Run).ret,
        Ret::FormatError
    );
    assert_eq!(d.code(&s, &mut out, Action::Run).ret, Ret::ProgError);
    // no room and no input: the second idle call is LZMA_BUF_ERROR
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).expect("init");
    assert_eq!(d.code(&[], &mut out, Action::Run).ret, Ret::Ok);
    assert_eq!(d.code(&[], &mut out, Action::Run).ret, Ret::BufError);
    // an empty input to htslib's call is "success" with no bytes
    assert_eq!(xz_decompress(&[], 5), Ok(vec![]));
}

#[test]
fn damaged_streams_never_panic() {
    let mut r = Rng(31337);
    let mut kinds = std::collections::BTreeMap::new();
    for i in 0..3000 {
        let n = 1 + r.below(3000) as usize;
        let raw = if i % 2 == 0 {
            texty(&mut r, n)
        } else {
            code_like(&mut r, n)
        };
        let pre: Vec<(u64, Vec<u8>)> = match i % 4 {
            0 => vec![],
            1 => vec![(3, vec![r.below(8) as u8])],
            2 => vec![(4 + r.below(8), vec![])],
            _ => vec![(3, vec![1]), (7, vec![])],
        };
        let plan = if i % 5 == 0 {
            Plan::stored()
        } else {
            Plan::lzma(4096 << r.below(5))
        };
        let mut s = w::xz(&raw, &pre, &plan, [0u8, 1, 4, 10][i % 4], &hs());
        for _ in 0..=r.below(3) {
            let at = r.below(s.len() as u64) as usize;
            s[at] ^= 1 << r.below(8);
        }
        let limit = r.below(4000) as usize;
        let got = xz_decompress(&s, limit);
        let k = match got {
            Ok(_) => "ok".to_string(),
            Err(XzError::Run(r)) => format!("run {r:?}"),
            Err(XzError::Finish(r)) => format!("finish {r:?}"),
            Err(XzError::Longer(_)) => "longer".to_string(),
        };
        *kinds.entry(k).or_insert(0) += 1;
        let _ = drive(
            &s,
            CONCATENATED,
            1 + r.below(50) as usize,
            1 + r.below(50) as usize,
        );
    }
    eprintln!("{kinds:?}");
    assert!(kinds.len() >= 4, "{kinds:?}");
}
