//! Unit tests of the libdeflate compressor port. The pinned outputs (`PINS`) are the port's
//! bytes (length and CRC-32) for the shared corpus at levels 0-12; the ignored differential
//! `opaqs-samtools/tests/differential_deflate.rs` checks the same corpus inputs of one BGZF
//! block at every BGZF level (libdeflate 1, 2, 3, 5, 6, 7, 8, 10, 12) against the reference
//! bgzip byte for byte, so those pins are the reference's bytes.

use super::*;
use crate::bgzfio::BgzfWriter;

fn bound(n: usize) -> usize {
    n + 5 * n.div_ceil(MIN_BLOCK_LENGTH).max(1) + 16
}

fn inflate(z: &[u8], n: usize) -> Vec<u8> {
    let mut out = vec![0u8; n + 1];
    let got = crate::ldinflate::decompress(z, &mut out).expect("inflate");
    out.truncate(got);
    out
}

fn pin(z: &[u8]) -> u64 {
    ((z.len() as u64) << 32) | u64::from(crc32(0, z))
}

/// (input, pins of levels 0-12): output length << 32 | CRC-32 of the output.
#[rustfmt::skip]
#[allow(clippy::unreadable_literal)]
const PINS: &[(&str, [u64; 13])] = &[
    ("empty", [0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52, 0x54564cc52]),
    ("one", [0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918, 0x66a5b8918]),
    ("short", [0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x1f9b1cb643, 0x12ab56e3fe, 0x12ab56e3fe, 0x12ab56e3fe, 0x12ab56e3fe, 0x12ab56e3fe]),
    ("pass7", [0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46, 0xc4596cd46]),
    ("pass8", [0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xda261ccf4, 0xa5ff33d9d]),
    ("pass56", [0x3d29f45ef4, 0x37bf8bb12f, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3625a00bf8, 0x3a6a8be28d, 0x3625a00bf8, 0x3625a00bf8]),
    ("run", [0xff05a4ef278e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e, 0x5072cc6d7e]),
    ("run300k", [0x493fa6c51e426, 0x165f4635e8a, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2, 0x133316caae2]),
    ("text", [0x138dff1a0092, 0x5cc338888c, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5c253b06c6, 0x5d6592d5b5, 0x5d6592d5b5, 0x5d6592d5b5]),
    ("text5000x14", [0xff05fc46387c, 0x13bee2bfd85, 0x139bcac4465, 0x139bcac4465, 0x139bcac4465, 0x139bcac4465, 0x139bcac4465, 0x137da8c3cd2, 0x1219364d91a, 0x1219364d91a, 0x13a7d0da73c, 0x13bf5b79ab1, 0x123dcd73cf4]),
    ("acgt", [0xff059234bc5c, 0x4f352767d43e, 0x4d11d769756a, 0x4795f3f7ebbd, 0x463f2a76a449, 0x463f5ecfda76, 0x45aa3c564757, 0x4594ce746873, 0x459ee6cda1a4, 0x459dbffb39de, 0x45e1b904b754, 0x453d864caef3, 0x4532aefcb702]),
    ("qual", [0xff05ee0ba1e8, 0x80000f94e343, 0x8971661d8b29, 0x89190bce0b67, 0x88eed1081799, 0x8901a688cf98, 0x88d6e20f2ad4, 0x88bd5a3fc183, 0x88dcfee0bcb1, 0x88d6a2605a5c, 0x78881a7be706, 0x777590c6b6c0, 0x77429a7b5f0c]),
    ("bam", [0xfe34b75b2c3f, 0x8dcf5765f968, 0x93380fb2272e, 0x92f64c74a091, 0x92db59b541ee, 0x95002580a850, 0x94b57eb50d5b, 0x93fa46e8bb97, 0x93854ded1d02, 0x936efa701c22, 0x8980476a4df7, 0x893e96e0dea8, 0x88f8fc72ef6f]),
    ("noise", [0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935, 0xff054267b935]),
    ("shift", [0xafcd83f00357, 0x3799d91253c7, 0x340a5f48e389, 0x338fddef051a, 0x3313ae4b5c8b, 0x32b4a98fd510, 0x328dc8fdfa3a, 0x32a65950e7ea, 0x328a99f76993, 0x328a99f76993, 0x31be1919a296, 0x31afe2c27718, 0x319440d735fb]),
    ("big", [0xb32db6f461ae8, 0x3583316830604, 0x32c3cb096ce56, 0x3130c2986617c, 0x316ea0f5aa69d, 0x31545722063b2, 0x313e93d59f641, 0x31334e2c2cd69, 0x312811ecdbf3c, 0x312811ecdbf3c, 0x30b2cfdbbcb2e, 0x30c4d327fe340, 0x308b55f927acf]),
    ("tie29", [0xb21f90e905, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e, 0xb23226e32e]),
    ("tie30", [0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a, 0xb373d0dd8a]),
    ("nice65", [0x103d598581f, 0x88444d25b2, 0x88444d25b2, 0x88444d25b2, 0x88444d25b2, 0x88444d25b2, 0x88444d25b2, 0x87d0407db0, 0x87d0407db0, 0x87d0407db0, 0x87d0407db0, 0x87d0407db0, 0x87d0407db0]),
    ("static3", [0x1958aab78a7, 0x18f7aeefa1a, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620, 0x189ca3c1620]),
];

#[test]
fn every_level_round_trips_and_matches_the_pins() {
    use std::fmt::Write as _;
    let mut table = String::new();
    let mut bad = 0;
    for (name, data) in test_corpus() {
        let mut row = [0u64; 13];
        for (level, slot) in row.iter_mut().enumerate() {
            let z = deflate_compress(level as i32, &data, bound(data.len()))
                .unwrap_or_else(|| panic!("{name} level {level}: no room"));
            assert_eq!(inflate(&z, data.len()), data, "{name} level {level}");
            *slot = pin(&z);
        }
        let vals: Vec<String> = row.iter().map(|v| format!("{v:#x}")).collect();
        let _ = writeln!(table, "    (\"{name}\", [{}]),", vals.join(", "));
        match PINS.iter().find(|p| p.0 == name) {
            Some(p) if p.1 == row => {}
            Some(p) => {
                bad += 1;
                for (l, (a, b)) in p.1.iter().zip(&row).enumerate() {
                    if a != b {
                        println!("{name} level {l}: pinned {a:#x}, got {b:#x}");
                    }
                }
            }
            None => bad += 1,
        }
    }
    assert!(
        bad == 0,
        "{bad} corpus inputs differ from the pins; now:\n{table}"
    );
}

/// The stream of one level with the match finder of the C or with the tables of `links.rs`.
fn with_finder(d: &[u8], level: u32, links: bool) -> Vec<u8> {
    let mut os = OutStream {
        out: Vec::new(),
        end: bound(d.len()) + 8,
        bitbuf: 0,
        bitcount: 0,
        overflow: false,
    };
    let mut c = Common::new();
    let mut seqs = vec![Seq::default(); SEQ_STORE_LENGTH + 1];
    match (level, links) {
        (1, false) => compress_fastest(&mut c, &mut seqs, &mut Ht::new(), d, &mut os, 32),
        (1, true) => compress_fastest(&mut c, &mut seqs, &mut Links::new(), d, &mut os, 32),
        (_, false) => compress_hc_with(&mut c, &mut seqs, &mut Hc::new(), d, &mut os, level),
        (_, true) => compress_hc_with(&mut c, &mut seqs, &mut Links::new(), d, &mut os, level),
    }
    assert!(!os.overflow);
    os.out.push(os.bitbuf as u8);
    os.out
}

/// `links.rs` answers as the C's match finders do: random input of many kinds and lengths,
/// the lengths around the window and the largest input, and first bytes with the hash 0, whose
/// bucket the first position is put into whatever its bytes are.
#[test]
fn link_tables_find_what_the_c_finds() {
    let mut s = 0xD1B5_4A32_D192_ED03u64;
    let mut rnd = move |n: usize| {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 13) as usize % n
    };
    let check = |d: &[u8], what: &str| {
        for level in 1..=9 {
            let (a, b) = (with_finder(d, level, false), with_finder(d, level, true));
            assert!(a == b, "{what}, {} bytes, level {level}", d.len());
        }
    };
    let mut make = |n: usize, kind: usize| -> Vec<u8> {
        let mut d: Vec<u8> = Vec::with_capacity(n + 300);
        while d.len() < n {
            match kind {
                // copies from anywhere before, near and far, into noise
                0 if d.len() > 8 && rnd(3) > 0 => {
                    let from = rnd(d.len());
                    let most = if rnd(4) == 0 { 300 } else { 12 };
                    let len = 3 + rnd(most);
                    for k in 0..len {
                        d.push(d[from + k]);
                    }
                }
                0 => d.push(rnd(256) as u8),
                // few letters, and runs
                1 => {
                    let most = 1 + rnd(60);
                    d.extend(vec![b"AC\0F"[rnd(4)]; 1 + rnd(most)]);
                }
                2 => d.push(b"FFFFFFFF:,#"[rnd(11)]),
                // records of one shape
                3 => {
                    d.extend_from_slice(
                        format!("A009:105:HC:{}:{}\0", rnd(4), rnd(99_999)).as_bytes(),
                    );
                    d.extend((0..rnd(80)).map(|_| [0x11, 0x12, 0x48, 0x81, 0xFF][rnd(5)]));
                }
                _ => d.push(b"AB"[rnd(2)]),
            }
        }
        d.truncate(n);
        d
    };
    // shorter input is stored and never gets here
    for n in (20..60).chain([255, 256, 257, 258, 259, 300, 511, 512, 513]) {
        for kind in 0..5 {
            check(&make(n, kind), "short");
        }
    }
    for round in 0..10 {
        for kind in 0..5 {
            check(&make(600 + 297 * round, kind), "medium");
        }
    }
    for (kind, n) in [32_767, 33_100, 65_279, 65_535].into_iter().enumerate() {
        check(&make(n, kind), "long");
    }
    // far copies: the last offsets that are still in reach, and the first that are not
    for far in 32_760..32_775 {
        let mut d = make(66, 0);
        d.resize(far, 7);
        for (k, x) in d[66..].iter_mut().enumerate() {
            *x = (k % 251) as u8;
        }
        let again = d[..66].to_vec();
        d.extend_from_slice(&again);
        d.extend_from_slice(b"end of it");
        check(&d, "far");
    }
    // words with the hash 0 in front, once and again later
    let mut inverse = 1u32;
    for _ in 0..32 {
        let product = inverse.wrapping_mul(0x1E35_A7BD);
        inverse = inverse.wrapping_mul(2u32.wrapping_sub(product));
    }
    for i in 0..40 {
        let x = inverse.wrapping_mul(i * i * 41);
        assert_eq!(mf::lz_hash(x, 16), 0);
        let mut d = x.to_le_bytes().to_vec();
        d.extend_from_slice(b"tail");
        d.extend(make(700, 3));
        for k in 0..4 {
            d.extend_from_slice(&x.to_le_bytes());
            d.extend_from_slice(&b"tail"[..k]);
            d.extend(make(40 + i as usize, 0));
        }
        check(&d, "hash 0");
    }
}

#[test]
fn room_exactly_enough_and_one_short() {
    for (name, data) in test_corpus() {
        if data.len() > 70_000 {
            continue;
        }
        for level in [0, 1, 2, 4, 5, 7, 8, 9, 10, 12] {
            let z = deflate_compress(level, &data, bound(data.len())).expect("fits");
            assert_eq!(
                deflate_compress(level, &data, z.len()),
                Some(z.clone()),
                "{name} {level}"
            );
            assert_eq!(
                deflate_compress(level, &data, z.len() - 1),
                None,
                "{name} {level}"
            );
        }
    }
    // the empty input is one stored block of 5 bytes at every level
    for level in 0..=12 {
        assert_eq!(
            deflate_compress(level, b"", 5),
            Some(vec![1, 0, 0, 0xFF, 0xFF])
        );
        assert_eq!(deflate_compress(level, b"", 4), None);
    }
    assert_eq!(deflate_compress(6, b"", 0), None);
}

#[test]
fn short_inputs_pass_through_as_stored_blocks() {
    // max_passthrough_size = 55 - 4 * level: 51 bytes at level 1, 7 at level 12
    for level in 1..=12u32 {
        let pass = 55 - 4 * level as usize;
        let data: Vec<u8> =
            b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"[..=pass].to_vec();
        let z = deflate_compress(level as i32, &data[..pass], 1000).expect("fits");
        assert_eq!(z.len(), pass + 5, "level {level}");
        assert_eq!(&z[..5], &[1, pass as u8, 0, !(pass as u8), 0xFF]);
        // one byte more goes through the compressor: a Huffman block, not a stored one
        let z = deflate_compress(level as i32, &data, 1000).expect("fits");
        assert_ne!((z[0] >> 1) & 3, 0, "level {level}");
        assert_eq!(inflate(&z, data.len()), data);
    }
    // level 0: stored blocks of 65535 bytes, the last one final
    let data = vec![9u8; 65535 * 2 + 3];
    let z = deflate_compress(0, &data, 1 << 20).expect("fits");
    assert_eq!(z.len(), data.len() + 15);
    assert_eq!(&z[..5], &[0, 0xFF, 0xFF, 0, 0]);
    assert_eq!(z[65540], 0);
    assert_eq!(&z[131_080..131_085], &[1, 3, 0, 0xFC, 0xFF]);
    assert_eq!(deflate_compress(0, &data, z.len() - 1), None);
    assert_eq!(inflate(&z, data.len()), data);
}

#[test]
fn incompressible_input_falls_back_to_stored_blocks() {
    let noise = test_corpus()
        .into_iter()
        .find(|c| c.0 == "noise")
        .expect("noise")
        .1;
    for level in 1..=12 {
        let z = deflate_compress(level, &noise, bound(noise.len())).expect("fits");
        // one stored block with its 3 header bits padded: 5 bytes over the input
        assert_eq!(z.len(), noise.len() + 5, "level {level}");
        assert_eq!(z[0], 1, "level {level}");
        assert_eq!(&z[5..], &noise[..], "level {level}");
    }
}

#[test]
fn stored_and_static_costs_meet_to_the_bit() {
    // n distinct bytes, `high` of them from 144 up: no match, and a dynamic code costs far
    // more. Static: 3 + 8n + high + 7 bits; stored: 3 + 5 (padding) + 32 + 8n. They meet at
    // high = 30, where the tie goes to the stored block.
    for (high, btype) in [(28u8, 1u8), (29, 1), (30, 0), (31, 0)] {
        let data: Vec<u8> = (0..144 + high).collect();
        for level in 1..=12 {
            let z = deflate_compress(level, &data, bound(data.len())).expect("fits");
            assert_eq!(
                (z[0] >> 1) & 3,
                btype,
                "{high} high literals, level {level}"
            );
            assert_eq!(inflate(&z, data.len()), data);
        }
    }
}

#[test]
fn levels_and_compressor_allocation() {
    assert!(LibdeflateCompressor::new(13).is_none());
    assert!(LibdeflateCompressor::new(-2).is_none());
    assert_eq!(LibdeflateCompressor::new(-1).map(|c| c.level()), Some(6));
    let bgzf: Vec<i32> = (-1..=12).map(bgzf_libdeflate_level).collect();
    assert_eq!(bgzf, [7, 7, 1, 2, 3, 5, 6, 7, 8, 10, 12, 12, 12, 12]);
    let cram: Vec<Option<i32>> = (-1..=11).map(|l| cram_libdeflate_level(l, false)).collect();
    let want = [7, 7, 1, 2, 3, 4, 6, 7, 9, 10, 12, 12, 12].map(Some);
    assert_eq!(cram, want);
    assert_eq!(cram_libdeflate_level(9, true), Some(1));
    assert_eq!(cram_libdeflate_level(1_745_000_000, false), Some(12));
    assert_eq!(cram_libdeflate_level(1_746_000_000, false), None);
    assert_eq!(cram_libdeflate_level(i32::MAX, true), None);
}

#[test]
fn gzip_member_header_and_footer() {
    let data = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".repeat(20);
    for (level, xfl) in [(0, 4), (1, 4), (2, 0), (7, 0), (8, 2), (12, 2)] {
        let g = gzip_compress(level, &data, 10_000).expect("fits");
        assert_eq!(
            &g[..10],
            &[0x1F, 0x8B, 8, 0, 0, 0, 0, 0, xfl, 0xFF],
            "level {level}"
        );
        let z = deflate_compress(level, &data, 10_000).expect("fits");
        assert_eq!(&g[10..g.len() - 8], &z[..]);
        assert_eq!(&g[g.len() - 8..g.len() - 4], &crc32(0, &data).to_le_bytes());
        assert_eq!(&g[g.len() - 4..], &(data.len() as u32).to_le_bytes());
        assert_eq!(gzip_compress(level, &data, g.len()), Some(g.clone()));
        assert_eq!(gzip_compress(level, &data, g.len() - 1), None);
    }
    assert_eq!(gzip_compress(6, b"", 18), None);
    assert_eq!(gzip_compress(6, b"", 23).map(|g| g.len()), Some(23));
    assert_eq!(gzip_compress(13, b"x", 100), None);
}

#[test]
fn crc32_matches_zlib() {
    assert_eq!(crc32(0, b"123456789"), 0xCBF4_3926);
    assert_eq!(crc32(crc32(0, b"1234"), b"56789"), 0xCBF4_3926);
    assert_eq!(crc32(7, b""), 7);
}

#[test]
fn bgzf_writer_uses_the_mapped_level() {
    let data = test_corpus()
        .into_iter()
        .find(|c| c.0 == "big")
        .expect("big")
        .1;
    let data = &data[..200_000];
    for level in -1..=9 {
        let mut out = Vec::new();
        let mut w = BgzfWriter::new(Box::new(&mut out), level);
        w.write(data).expect("write");
        w.close().expect("close");
        // the first block is the first 0xff00 bytes at bgzf_libdeflate_level(level)
        let first = BgzfWriter::compress_block(&data[..0xff00], level).expect("fits");
        assert_eq!(&out[..first.len()], &first[..], "level {level}");
        let bsize = usize::from(u16::from_le_bytes([first[16], first[17]])) + 1;
        assert_eq!(bsize, first.len());
        if level != 0 {
            let z = deflate_compress(bgzf_libdeflate_level(level), &data[..0xff00], 65510)
                .expect("fits");
            assert_eq!(&first[18..bsize - 8], &z[..], "level {level}");
        }
        assert_eq!(
            &first[bsize - 8..bsize - 4],
            &crc32(0, &data[..0xff00]).to_le_bytes()
        );
        // the EOF block ends the file
        assert_eq!(
            &out[out.len() - 28..],
            b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0"
        );
    }
}

#[test]
fn huffman_codes_respect_the_length_limits() {
    // Fibonacci frequencies force depths past 14/15/7: the limiter must keep a full code.
    let mut fib = [0u32; 30];
    fib[0] = 1;
    fib[1] = 1;
    for i in 2..30 {
        fib[i] = fib[i - 1] + fib[i - 2];
    }
    for (num_syms, max_len) in [
        (NUM_LITLEN_SYMS, 14u32),
        (NUM_OFFSET_SYMS, 15),
        (NUM_PRECODE_SYMS, 7),
    ] {
        let freqs: Vec<u32> = (0..num_syms)
            .map(|i| if i < 25 { fib[i] } else { 0 })
            .collect();
        let mut lens = vec![0u8; num_syms];
        let mut cw = vec![0u32; num_syms];
        make_huffman_code(num_syms, max_len, &freqs, &mut lens, &mut cw);
        let kraft: f64 = lens
            .iter()
            .filter(|&&l| l > 0)
            .map(|&l| 0.5f64.powi(i32::from(l)))
            .sum();
        assert!((kraft - 1.0).abs() < 1e-12, "{num_syms}: Kraft sum {kraft}");
        assert!(lens.iter().all(|&l| u32::from(l) <= max_len));
        assert_eq!(lens.iter().filter(|&&l| l > 0).count(), 25.min(num_syms));
    }
    // one used symbol: it and symbol 0 (or 1) get 1-bit codes
    let mut lens = [9u8; 32];
    let mut cw = [0u32; 32];
    let mut f = [0u32; 32];
    f[5] = 3;
    make_huffman_code(32, 15, &f, &mut lens, &mut cw);
    assert_eq!((lens[0], lens[5], cw[0], cw[5]), (1, 1, 0, 1));
    f = [0; 32];
    make_huffman_code(32, 15, &f, &mut lens, &mut cw);
    assert_eq!((lens[0], lens[1], cw[0], cw[1]), (1, 1, 0, 1));
}
