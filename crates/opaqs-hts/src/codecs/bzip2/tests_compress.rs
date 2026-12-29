//! Unit tests of the bzip2 compressor. The three tool fixtures of the decoder tests are
//! written again byte for byte; for the other inputs the length and the CRC of what the
//! bzip2 1.0.8 tool wrote (`bzip2 -z -c -<level>`, work factor 30) are pinned below
//! (`print_tool_pins` prints them again with `OPAQS_BZIP2`). Every stream is read back
//! by the native decoder.
#![allow(clippy::unreadable_literal)]

use super::super::tests::{EMPTY, HELLO, HELLO_TEXT, RUNS, Rng, runs_text, shape};
use super::*;
use crate::codecs::bzip2::bz2_decompress;

/// Length and running bzip2 CRC (not finalised) of a stream.
fn digest(v: &[u8]) -> (usize, u32) {
    (
        v.len(),
        v.iter().fold(0xffff_ffff, |c, &b| bz2_crc_update(c, b)),
    )
}

fn noise(seed: u64, n: usize) -> Vec<u8> {
    let mut r = Rng(seed);
    (0..n).map(|_| r.next() as u8).collect()
}

fn acgt(seed: u64, n: usize) -> Vec<u8> {
    let mut r = Rng(seed);
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

/// Quality-like lines: mostly high scores, runs, a newline every 100 bytes.
fn qual(seed: u64, n: usize) -> Vec<u8> {
    let mut r = Rng(seed);
    let mut v = Vec::with_capacity(n + 101);
    while v.len() < n {
        for _ in 0..100 {
            let q = if r.below(10) < 7 {
                b'F' + r.below(5) as u8
            } else {
                b'#' + r.below(30) as u8
            };
            let k = 1 + r.below(3) * r.below(3);
            v.extend(std::iter::repeat_n(q, k));
        }
        v.push(b'\n');
    }
    v.truncate(n);
    v
}

/// Read-name-like lines.
fn names(seed: u64, n: usize) -> Vec<u8> {
    let mut r = Rng(seed);
    let mut v = Vec::with_capacity(n + 64);
    let mut i = 0;
    while v.len() < n {
        i += 1 + r.below(3);
        let line = format!(
            "SRR0{}.{i} HWI-ST{}:8:{}:{}:{}\n",
            1_234_567 + r.below(2),
            1200 + r.below(3),
            1101 + r.below(16),
            r.below(20_000),
            r.below(200_000)
        );
        v.extend_from_slice(line.as_bytes());
    }
    v.truncate(n);
    v
}

/// `p` random bytes repeated to `n` bytes.
fn period(seed: u64, p: usize, n: usize) -> Vec<u8> {
    let unit = noise(seed, p);
    unit.iter().copied().cycle().take(n).collect()
}

type Case = (String, i32, Vec<u8>);

fn small_cases() -> Vec<Case> {
    let mut c: Vec<Case> = Vec::new();
    for level in 1..=9 {
        c.push((format!("empty-{level}"), level, Vec::new()));
        c.push((format!("acgt3000-{level}"), level, acgt(11, 3000)));
    }
    c.push(("hello".into(), 9, HELLO_TEXT.to_vec()));
    c.push(("runs".into(), 1, runs_text()));
    for n in [
        1, 2, 3, 4, 5, 6, 251, 252, 253, 254, 255, 256, 257, 258, 259, 260, 1000,
    ] {
        c.push((format!("run{n}"), 1, vec![b'q'; n]));
    }
    for n in [150, 199, 200, 201, 598, 600, 1199, 1200, 2399, 2400, 5000] {
        c.push((format!("noise{n}"), 2, noise(n as u64, n)));
    }
    let mut all = Vec::new();
    let mut r = Rng(17);
    for _ in 0..40 {
        let mut p: Vec<u8> = (0..=255).collect();
        for i in (1..256).rev() {
            p.swap(i, r.below(i + 1));
        }
        all.extend_from_slice(&p);
    }
    c.push(("all256x40".into(), 1, all));
    c.push(("noise20k".into(), 1, noise(20, 20_000)));
    c.push(("acgt50k".into(), 1, acgt(50, 50_000)));
    c.push(("acgt250k".into(), 1, acgt(250, 250_000)));
    c.push(("qual40k".into(), 1, qual(40, 40_000)));
    c.push(("names40k".into(), 3, names(41, 40_000)));
    let mut r = Rng(60);
    c.push(("runs60k".into(), 1, shape(&mut r, 60_000)));
    c.push(("period1_30k".into(), 2, vec![b'a'; 30_000]));
    c.push(("period2_12k".into(), 1, period(2, 2, 12_000)));
    c.push(("period3_50k".into(), 1, period(3, 3, 50_000)));
    c.push(("period7_120k".into(), 2, period(7, 7, 120_000)));
    c.push(("period13_250k".into(), 3, period(13, 13, 250_000)));
    c.push(("period1000_90k".into(), 1, period(1000, 1000, 90_000)));
    c.push(("period5_9999".into(), 1, period(5, 5, 9_999)));
    // whole copies: groups of 5-9 identical rotations reach fallbackSimpleSort's 4-step pass
    c.push(("exact1000x6".into(), 1, period(1000, 1000, 6_000)));
    c.push(("exact1111x9".into(), 2, period(1111, 1111, 9_999)));
    c.push(("exact4000x5".into(), 1, period(4000, 4000, 20_000)));
    c
}

/// Sizes around `nblockMAX = 100000 * level - 19` for every level, and runs across the
/// block boundary. `_end_full` names an input that ends with the block full.
fn boundary_cases() -> Vec<Case> {
    let mut c: Vec<Case> = Vec::new();
    for level in 1..=9 {
        let max = 100_000 * level as usize - 19;
        for (d, tag) in [(-1i64, ""), (0, ""), (1, "_end_full"), (2, "")] {
            let n = (max as i64 + d) as usize;
            c.push((
                format!("noise-{level}-max{d:+}{tag}"),
                level,
                noise(100 + level as u64, n),
            ));
        }
    }
    let max = 99_981;
    for (k, run, tail, tag) in [
        (2, 4, 1000, ""),
        (2, 5, 1000, ""),
        (3, 255, 1000, ""),
        (2, 256, 1000, ""),
        (1, 300, 1000, ""),
        (2, 255, 0, ""),
        (2, 256, 0, "_end_full"),
        (4, 4, 0, ""),
    ] {
        let mut v = noise(7, max - k);
        v.extend(std::iter::repeat_n(0xa5, run));
        v.extend(noise(8, tail));
        c.push((format!("straddle-{k}-{run}-{tail}{tag}"), 1, v));
    }
    c
}

/// Each case `keep` selects must give the pinned tool stream; the one-shot call gives the
/// same bytes unless the input ends with the block full; every stream decodes.
fn check_pins(cases: &[Case], pins: &[(usize, u32)], keep: impl Fn(i32) -> bool) {
    assert_eq!(cases.len(), pins.len(), "one pin per case");
    for ((name, level, input), &pin) in cases.iter().zip(pins).filter(|(c, _)| keep(c.1)) {
        let (one, st) = bz2_compress_stats(input, *level, 30, false).unwrap();
        assert_eq!(st.end_full, name.ends_with("_end_full"), "{name}");
        let tool = if st.end_full {
            let (t, st_t) = bz2_compress_stats(input, *level, 30, true).unwrap();
            assert_eq!(st_t.blocks, st.blocks + 1, "{name}");
            assert_eq!(bz2_decompress(&t, input.len()).as_deref(), Ok(&input[..]));
            t
        } else {
            one.clone()
        };
        assert_eq!(digest(&tool), pin, "{name}: not the tool's stream");
        assert_eq!(
            bz2_decompress(&one, input.len()).as_deref(),
            Ok(&input[..]),
            "{name}: round trip"
        );
    }
}

#[rustfmt::skip]
const SMALL_PINS: &[(usize, u32)] = &[
    (14, 0xdc9306af), // empty-1
    (898, 0x102d2d17), // acgt3000-1
    (14, 0xd2a7932a), // empty-2
    (898, 0xd026c542), // acgt3000-2
    (14, 0x2b0b14c4), // empty-3
    (898, 0x6c60961c), // acgt3000-3
    (14, 0xceceb820), // empty-4
    (898, 0x54f0085f), // acgt3000-4
    (14, 0x37623fce), // empty-5
    (898, 0xe8b65b01), // acgt3000-5
    (14, 0x3956aa4b), // empty-6
    (898, 0x28bdb354), // acgt3000-6
    (14, 0xc0fa2da5), // empty-7
    (898, 0x94fbe00a), // acgt3000-7
    (14, 0xf61cee34), // empty-8
    (898, 0x599c8fd2), // acgt3000-8
    (14, 0x0fb069da), // empty-9
    (898, 0xe5dadc8c), // acgt3000-9
    (47, 0x6ae1296b), // hello
    (55, 0x5dc97157), // runs
    (37, 0x1456a2e4), // run1
    (37, 0x860a7251), // run2
    (37, 0xa254b2a9), // run3
    (39, 0x0474c142), // run4
    (39, 0x2aea7d40), // run5
    (39, 0xa4e7b90e), // run6
    (39, 0x6dbb0391), // run251
    (39, 0x7e04446b), // run252
    (39, 0xd6470e70), // run253
    (39, 0x6901881f), // run254
    (39, 0x3d03ca6b), // run255
    (39, 0xdd3cfb99), // run256
    (39, 0x3f81165d), // run257
    (39, 0xf2abf7ec), // run258
    (45, 0x63876b92), // run259
    (45, 0x63607348), // run260
    (45, 0x3bda02bf), // run1000
    (229, 0x3a1a935d), // noise150
    (318, 0xe7d6c048), // noise199
    (344, 0x5dedd0a6), // noise200
    (353, 0xfc3ca531), // noise201
    (783, 0x376a2b4f), // noise598
    (801, 0x0a0ce372), // noise600
    (1570, 0xde68e485), // noise1199
    (1556, 0x587dc59c), // noise1200
    (2878, 0x77982936), // noise2399
    (2873, 0xd0f86d05), // noise2400
    (5512, 0x0be1e2d6), // noise5000
    (10710, 0x6bf5291a), // all256x40
    (20465, 0x1ca4218e), // noise20k
    (13741, 0x5fa6d929), // acgt50k
    (68543, 0x6b45a802), // acgt250k
    (16819, 0x4bf36e1a), // qual40k
    (7651, 0x522fc623), // names40k
    (60602, 0x688cb1b0), // runs60k
    (46, 0xdaacdeb8), // period1_30k
    (45, 0xfd1b57cd), // period2_12k
    (51, 0x3453772a), // period3_50k
    (71, 0x1d57bd1e), // period7_120k
    (105, 0xacceac31), // period13_250k
    (2720, 0xb3cd57b4), // period1000_90k
    (58, 0x20971e5d), // period5_9999
    (1967, 0x7e33ba04), // exact1000x6
    (2242, 0xef481fdf), // exact1111x9
    (6834, 0xc41500cb), // exact4000x5
];

#[rustfmt::skip]
const BOUNDARY_PINS: &[(usize, u32)] = &[
    (100788, 0xbfeacf62), // noise-1-max-1
    (100807, 0x707cdd5f), // noise-1-max+0
    (100830, 0x82be225a), // noise-1-max+1_end_full
    (100832, 0xc751921c), // noise-1-max+2
    (201319, 0x64437216), // noise-2-max-1
    (201279, 0xf3f2ef31), // noise-2-max+0
    (201301, 0x2b6adbd2), // noise-2-max+1_end_full
    (201302, 0x0a60fc6c), // noise-2-max+2
    (301792, 0x81d0f250), // noise-3-max-1
    (301772, 0x0a15c625), // noise-3-max+0
    (301794, 0xc319dc38), // noise-3-max+1_end_full
    (301796, 0x2d380a3a), // noise-3-max+2
    (402195, 0x7c55158c), // noise-4-max-1
    (402216, 0x076729bf), // noise-4-max+0
    (402238, 0x315da81b), // noise-4-max+1_end_full
    (402240, 0xed64e906), // noise-4-max+2
    (502646, 0x955ee339), // noise-5-max-1
    (502713, 0x60e7a450), // noise-5-max+0
    (502735, 0x5bd9015f), // noise-5-max+1_end_full
    (502737, 0x2787d199), // noise-5-max+2
    (603078, 0xb261fb41), // noise-6-max-1
    (603118, 0x3ee46930), // noise-6-max+0
    (603140, 0xf2110c95), // noise-6-max+1_end_full
    (603142, 0x6340f50f), // noise-6-max+2
    (703505, 0x70e5d598), // noise-7-max-1
    (703571, 0xb5bf1018), // noise-7-max+0
    (703594, 0x396a4c76), // noise-7-max+1_end_full
    (703596, 0xba644204), // noise-7-max+2
    (803581, 0x7b2bac58), // noise-8-max-1
    (803567, 0x2303757c), // noise-8-max+0
    (803590, 0x47b9da73), // noise-8-max+1_end_full
    (803592, 0x78da0da4), // noise-8-max+2
    (903755, 0x11a824c9), // noise-9-max-1
    (903866, 0x930b686e), // noise-9-max+0
    (903888, 0x1dd3302c), // noise-9-max+1_end_full
    (903891, 0x24f7a8aa), // noise-9-max+2
    (102056, 0xe06bdbfd), // straddle-2-4-1000
    (102077, 0x8f06f1ee), // straddle-2-5-1000
    (102074, 0x3e20295b), // straddle-3-255-1000
    (102086, 0x9029f65f), // straddle-2-256-1000
    (102096, 0x41792094), // straddle-1-300-1000
    (100797, 0x4fb7e302), // straddle-2-255-0
    (100820, 0x14c4edf9), // straddle-2-256-0_end_full
    (100804, 0x8b6f8bba), // straddle-4-4-0
];

#[test]
fn tool_fixtures_are_written_again() {
    assert_eq!(bz2_compress(b"", 9, 30, 14).as_deref(), Ok(EMPTY));
    assert_eq!(bz2_compress(HELLO_TEXT, 9, 30, 1000).as_deref(), Ok(HELLO));
    assert_eq!(bz2_compress(&runs_text(), 1, 0, 1000).as_deref(), Ok(RUNS));
    assert_eq!(bz2_compress_like_tool(HELLO_TEXT, 9).as_deref(), Ok(HELLO));
    for level in 1..=9 {
        let e = bz2_compress(b"", level, 30, 14).unwrap();
        assert_eq!(e[..3], *b"BZh");
        assert_eq!(e[3], b'0' + level as u8);
        assert_eq!(e[4..], EMPTY[4..]);
    }
}

#[test]
fn pinned_small_inputs_match_the_tool() {
    check_pins(&small_cases(), SMALL_PINS, |_| true);
}

#[test]
fn pinned_block_boundaries_match_the_tool() {
    // levels 3, 4, 6, 7 and 8 take a minute in a debug build: the tool differential
    // (`diff_bzip2_compress_matches_the_tool`) covers every level's boundary
    check_pins(&boundary_cases(), BOUNDARY_PINS, |l| {
        matches!(l, 1 | 2 | 5 | 9)
    });
}

/// Prints the pins from the tool named by `OPAQS_BZIP2`.
#[test]
#[ignore = "needs OPAQS_BZIP2 (bzip2 1.0.8): prints SMALL_PINS and BOUNDARY_PINS"]
fn print_tool_pins() {
    use std::io::Write as _;
    use std::process::{Command, Stdio};
    let exe = std::env::var_os("OPAQS_BZIP2").expect("OPAQS_BZIP2");
    for (title, cases) in [("SMALL", small_cases()), ("BOUNDARY", boundary_cases())] {
        println!("const {title}_PINS: &[(usize, u32)] = &[");
        for (name, level, input) in cases {
            let mut child = Command::new(&exe)
                .args([format!("-{level}").as_str(), "-z", "-c"])
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()
                .unwrap();
            let mut stdin = child.stdin.take().unwrap();
            let feeder = std::thread::spawn(move || stdin.write_all(&input).unwrap());
            let out = child.wait_with_output().unwrap();
            feeder.join().unwrap();
            assert!(out.status.success());
            let (n, crc) = digest(&out.stdout);
            println!("    ({n}, {crc:#010x}), // {name}");
        }
        println!("];");
    }
}

#[test]
fn parameters_room_and_codes() {
    let data = acgt(5, 5000);
    let full = bz2_compress(&data, 9, 30, usize::MAX).unwrap();
    // BZ_PARAM_ERROR (bzlib.c 1259-1264)
    for (l, w) in [
        (0, 30),
        (10, 30),
        (-1, 30),
        (9, -1),
        (9, 251),
        (1, i32::MAX),
    ] {
        assert_eq!(bz2_compress(&data, l, w, usize::MAX), Err(Bz2Error::Param));
    }
    assert_eq!(Bz2Error::Param.code(), Some(-2));
    assert_eq!(Bz2Error::Sequence.code(), Some(-1));
    // room: exact is BZ_OK, one short is BZ_OUTBUFF_FULL
    assert_eq!(bz2_compress(&data, 9, 30, full.len()).as_ref(), Ok(&full));
    assert_eq!(
        bz2_compress(&data, 9, 30, full.len() - 1),
        Err(Bz2Error::OutbuffFull)
    );
    assert_eq!(bz2_compress(&data, 9, 30, 0), Err(Bz2Error::OutbuffFull));
    // empty input: no room is BZ_SEQUENCE_ERROR (no progress), some room OUTBUFF_FULL
    assert_eq!(bz2_compress(b"", 9, 30, 0), Err(Bz2Error::Sequence));
    assert_eq!(bz2_compress(b"", 9, 30, 1), Err(Bz2Error::OutbuffFull));
    assert_eq!(bz2_compress(b"", 9, 30, 13), Err(Bz2Error::OutbuffFull));
    assert_eq!(bz2_compress(b"", 9, 30, 14).as_deref(), Ok(EMPTY));
    // a room that ends inside the first of three blocks stops there
    let big = acgt(9, 250_000);
    assert_eq!(bz2_compress(&big, 1, 30, 1000), Err(Bz2Error::OutbuffFull));
    let all = bz2_compress(&big, 1, 30, usize::MAX).unwrap();
    assert_eq!(bz2_compress(&big, 1, 30, all.len()).as_ref(), Ok(&all));
    assert_eq!(
        bz2_compress(&big, 1, 30, all.len() - 1),
        Err(Bz2Error::OutbuffFull)
    );
    // CRAM's room: in_size*1.01 + 600, truncated (cram_io.c 1527)
    assert_eq!(bz2_cram_room(0), Some(600));
    assert_eq!(bz2_cram_room(100), Some(701));
    assert_eq!(bz2_cram_room(1000), Some(1610));
    assert_eq!(bz2_cram_room(3_000_000), Some(3_030_600));
    assert_eq!(bz2_cram_room(usize::MAX), None);
    assert_eq!(bz2_compress_cram(&data, 9).as_ref(), Ok(&full));
    assert_eq!(bz2_compress_cram(&data, 0), Err(Bz2Error::Param));
    let n = noise(3, 600_000);
    let c = bz2_compress_cram(&n, 6).unwrap();
    assert_eq!(bz2_decompress(&c, n.len()).as_deref(), Ok(&n[..]));
    // work factor 0 is 30
    let p = period(3, 3, 50_000);
    assert_eq!(
        bz2_compress(&p, 1, 0, usize::MAX),
        bz2_compress(&p, 1, 30, usize::MAX)
    );
}

/// The budget of `mainSort` (`nblock * ((wf - 1) / 3)`, wf clamped to 1-100) and the switch
/// to `fallbackSort` (blocksort.c 1063-1080).
#[test]
fn work_factor_budget_and_fallback() {
    let fallbacks = |d: &[u8], level: i32, wf: i32| {
        let (c, st) = bz2_compress_stats(d, level, wf, false).unwrap();
        assert_eq!(bz2_decompress(&c, d.len()).as_deref(), Ok(d), "wf {wf}");
        (c, st.budget_fallbacks)
    };
    // unique rotations: the sorted order and so the stream do not depend on the sort; read
    // names share long prefixes, which cost budget
    let a = names(41, 40_000);
    let (c1, f1) = fallbacks(&a, 1, 1);
    let (c30, f30) = fallbacks(&a, 1, 30);
    assert_eq!((f1, f30), (1, 0), "wf 1 has no budget, wf 30 has enough");
    assert_eq!(c1, c30);
    // random ACGT never compares 12 bytes past the radix depth: no budget used at wf 1
    assert_eq!(fallbacks(&acgt(50, 50_000), 1, 1).1, 0);
    // a short period: equal rotations, every work factor runs out
    // (600 000 equal bytes are 11 765 bytes after the first run-length stage)
    for (p, n, level) in [(1, 600_000, 1), (3, 50_000, 1), (7, 120_000, 2)] {
        let d = period(p as u64, p, n);
        let mut outs = Vec::new();
        for wf in [0, 1, 2, 3, 4, 30, 100, 250] {
            let (c, f) = fallbacks(&d, level, wf);
            assert!(f >= 1, "period {p} wf {wf}");
            outs.push(c);
        }
        // 250 is clamped to 100 in blockSort; 0 is 30
        assert_eq!(outs[6], outs[7]);
        assert_eq!(outs[0], outs[5]);
    }
    // under 10000 bytes always fallbackSort, never counted as a budget fallback
    let (_, f) = fallbacks(&period(5, 5, 9_999), 1, 30);
    assert_eq!(f, 0);
    // a long period still has equal rotations
    let d = period(1000, 1000, 90_000);
    assert_eq!(fallbacks(&d, 1, 1).1, 1);
    assert_eq!(fallbacks(&d, 1, 100).1, 1);
}

#[test]
fn huffman_lengths_are_capped_at_17() {
    // Fibonacci counts make a tree 29 deep: the counts are halved until it fits
    let mut freq = [0i32; BZ_MAX_ALPHA_SIZE];
    let (mut a, mut b) = (1i32, 1i32);
    for f in freq.iter_mut().take(30) {
        *f = a;
        (a, b) = (b, a + b);
    }
    let mut len = [0u8; BZ_MAX_ALPHA_SIZE];
    hb_make_code_lengths(&mut len, &freq, 30, 17).unwrap();
    let max = *len[..30].iter().max().unwrap();
    assert!((15..=17).contains(&max), "{:?}", &len[..30]);
    let kraft: f64 = len[..30].iter().map(|&l| 0.5f64.powi(i32::from(l))).sum();
    assert!((kraft - 1.0).abs() < 1e-12, "complete code");
    // without the cap the same counts give the full depth
    hb_make_code_lengths(&mut len, &freq, 30, 40).unwrap();
    assert_eq!(*len[..30].iter().max().unwrap(), 29);
    // zero counts weigh 1; codes are canonical, shortest first
    let mut code = [0i32; BZ_MAX_ALPHA_SIZE];
    let mut len = [0u8; BZ_MAX_ALPHA_SIZE];
    let mut freq = [0i32; BZ_MAX_ALPHA_SIZE];
    freq[..4].copy_from_slice(&[10, 0, 3, 3]);
    hb_make_code_lengths(&mut len, &freq, 4, 17).unwrap();
    // the two 3s tie on weight; the heap order (huffman.c 33-59) puts symbol 3 with the 1
    assert_eq!(len[..4], [1, 3, 2, 3]);
    hb_assign_codes(&mut code, &len, 1, 3, 4);
    assert_eq!(code[..4], [0, 6, 2, 7]);
}

/// Inputs of many shapes and sizes at every level and work factor: every stream decodes,
/// with exactly its room and not with one byte less.
#[test]
fn round_trips_of_many_shapes() {
    let mut r = Rng(20_271_900);
    for it in 0..120 {
        let len = [r.below(40), r.below(3000), r.below(30_000)][it % 3];
        let d = match it % 5 {
            0 => qual(it as u64, len),
            1 => names(it as u64, len),
            2 => period(it as u64, 1 + r.below(20), len),
            _ => shape(&mut r, len),
        };
        let level = 1 + (it % 9) as i32;
        let wf = [0, 1, 30, 100, 250][it % 5];
        let c = bz2_compress(&d, level, wf, usize::MAX).unwrap();
        assert_eq!(
            bz2_decompress(&c, d.len()).as_deref(),
            Ok(&d[..]),
            "case {it}"
        );
        assert_eq!(bz2_compress(&d, level, wf, c.len()).as_ref(), Ok(&c));
        assert_eq!(
            bz2_compress(&d, level, wf, c.len() - 1),
            Err(Bz2Error::OutbuffFull),
            "case {it}"
        );
    }
}

/// Sorting by keys gives the stream that sorting as C does it gives.
#[test]
fn sorted_by_keys_or_as_c_does() {
    let mut r = Rng(20_274_206);
    for it in 0..60usize {
        let len = [
            r.below(12_000),
            10_000 + r.below(30_000),
            90_000 + r.below(30_000),
        ][it % 3];
        let d = match it % 6 {
            0 => qual(it as u64, len),
            1 => names(it as u64, len),
            2 => period(it as u64, 1 + r.below(3000), len),
            3 => {
                // long runs and copies far apart
                let part = qual(it as u64, len / 7 + 1);
                let mut d = part.repeat(7);
                let at = r.below(d.len());
                d[at] ^= 1;
                d
            }
            4 => acgt(it as u64, len),
            _ => shape(&mut r, len),
        };
        let level = 1 + (it % 3) as i32;
        for wf in [1, 30] {
            let c = bz2_compress(&d, level, wf, usize::MAX).unwrap();
            let (plain, _) = bz2_compress_stats(&d, level, wf, false).unwrap();
            assert!(c == plain, "case {it}, work factor {wf}");
        }
    }
}

#[test]
fn repeats_are_found() {
    for n in 1..200usize {
        let a: Vec<u8> = (0..n).map(|i| u8::from(i == 0)).collect();
        assert!(!repeats(&a));
        for k in 2..5 {
            let mut d = a.repeat(k);
            assert!(repeats(&d));
            d.push(9);
            assert!(!repeats(&d));
        }
    }
}
