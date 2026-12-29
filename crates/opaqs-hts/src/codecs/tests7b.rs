//! Phase 7b unit tests: fqzcomp (`fqzcomp_qual.c`) and the name tokeniser
//! (`tokenise_name3.c`). The upstream htscodecs vectors (decode, and encode where this
//! version wrote them), round trips, error paths and a no-panic fuzz of both decoders.
//!
//! bzip2 (arith X_EXT, tried by the tokeniser with arith at levels 5 and up) decodes and
//! encodes natively (phases 7c-1 and 7c-2).

use super::tests::{Rng, src_dir};
use super::*;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

// ---------------------------------------------------------------- fqzcomp vectors

/// `parse_lines` of fqzcomp_qual_test.c (276-317): QUAL [is_read2 [selector]] per line,
/// phred+33; with `cut` only the first column (as `cut -f 1`).
fn fqz_test_input(raw: &[u8], cut: bool) -> (Vec<u8>, Vec<u32>, Vec<u32>) {
    let text: Vec<u8> = if cut {
        let mut t = Vec::new();
        for line in raw.split_inclusive(|&b| b == b'\n') {
            let end = line.iter().position(|&b| b == b'\t').unwrap_or(line.len());
            t.extend_from_slice(&line[..end]);
            if end < line.len() && line.last() == Some(&b'\n') {
                t.push(b'\n');
            }
        }
        t
    } else {
        raw.to_vec()
    };
    let at = |i: usize| text.get(i).copied().unwrap_or(b'\n');
    let sp = |c: u8| c == b' ' || (9..=13).contains(&c);
    let atoi = |mut i: usize| {
        let mut v = 0i64;
        while at(i).is_ascii_digit() {
            v = v * 10 + i64::from(at(i) - b'0');
            i += 1;
        }
        v as u32
    };
    let (mut q, mut lens, mut flags) = (Vec::new(), Vec::new(), Vec::new());
    let mut start = 0usize;
    let mut i = 0usize;
    while i < text.len() {
        let c = text[i];
        if c == b'\n' || c == b' ' || c == b'\t' {
            lens.push((i - start) as u32);
            while i < text.len() && at(i) != b'\n' && sp(at(i)) {
                i += 1;
            }
            let r2 = if at(i) == b'\n' { 0 } else { atoi(i) };
            while i < text.len() && !sp(at(i)) {
                i += 1;
            }
            while i < text.len() && at(i) != b'\n' && sp(at(i)) {
                i += 1;
            }
            let sel = if at(i) == b'\n' { 0 } else { atoi(i) };
            while i < text.len() && at(i) != b'\n' {
                i += 1;
            }
            start = i + 1;
            flags.push((r2 * fqzcomp::FQZ_FREAD2) | (sel << 16));
        } else {
            q.push(c.wrapping_sub(33));
        }
        i += 1;
    }
    (q, lens, flags)
}

/// Every fqzcomp vector decodes to its input; re-encoding (vers 4, as the test program)
/// gives the vector where this version wrote it.
#[test]
fn fqz_upstream_vectors() {
    let dat = src_dir().join("htslib-1.25/htscodecs/tests/dat");
    if !dat.is_dir() {
        eprintln!("upstream vectors not found at {}: skipped", dat.display());
        return;
    }
    let mut names: Vec<String> = std::fs::read_dir(dat.join("fqzcomp"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    let (mut decoded, mut same, mut other) = (0, Vec::new(), Vec::new());
    for f in names {
        let (name, s) = f.rsplit_once('.').unwrap();
        let strat: i32 = s.parse().unwrap();
        let raw = std::fs::read(dat.join(name)).unwrap();
        let vector = std::fs::read(dat.join("fqzcomp").join(&f)).unwrap();
        let (q, lens, _) = fqz_test_input(&raw, true);
        let dec = fqz_decompress(&vector, 1 << 26).unwrap_or_else(|e| panic!("{f}: {e}"));
        assert_eq!(dec.data, q, "decode {f}");
        assert_eq!(dec.lengths, lens, "lengths {f}");
        decoded += 1;
        let mut hit = None;
        for cut in [true, false] {
            let (q, lens, flags) = fqz_test_input(&raw, cut);
            let enc = fqz_compress(4, &lens, &flags, &q, strat).unwrap();
            let back = fqz_decompress(&enc, q.len()).unwrap();
            assert_eq!(back.data, q, "round trip {f}");
            if enc == vector {
                hit = Some(cut);
            }
        }
        match hit {
            Some(cut) => same.push(format!("{f}{}", if cut { "" } else { " (all columns)" })),
            None => other.push(f),
        }
    }
    eprintln!(
        "fqzcomp vectors decoded {decoded}, encoded identically {same:?}, otherwise {other:?}"
    );
    assert_eq!(decoded, 16);
    // every vector of htscodecs 1.6.7's tests/dat/fqzcomp is written again byte for byte
    assert!(
        other.is_empty(),
        "fqzcomp vectors written otherwise: {other:?}"
    );
    assert_eq!(same.len(), 16);
}

// ---------------------------------------------------------------- name vectors

/// Every name vector decodes to its file; re-encoding gives the vector where this version
/// wrote it.
#[test]
fn tok3_upstream_vectors() {
    let dir = src_dir().join("htslib-1.25/htscodecs/tests/names");
    if !dir.is_dir() {
        eprintln!("upstream names not found at {}: skipped", dir.display());
        return;
    }
    let mut files: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| {
            let n = e.unwrap().file_name().into_string().unwrap();
            std::path::Path::new(&n)
                .extension()
                .is_some_and(|x| x == "names")
                .then_some(n)
        })
        .collect();
    files.sort();
    let (mut decoded, mut same, mut other) = (0, 0, Vec::new());
    let mut why: HashMap<&'static str, usize> = HashMap::new();
    for f in &files {
        let input = std::fs::read(dir.join(f)).unwrap();
        let want: Vec<u8> = input
            .iter()
            .map(|&b| if b == b'\n' { 0 } else { b })
            .collect();
        for lvl in [1, 3, 5, 7, 9, 11, 13, 15, 17, 19] {
            let vector = std::fs::read(dir.join("tok3").join(format!("{f}.{lvl}"))).unwrap();
            let (level, arith) = if lvl > 10 {
                (lvl - 10, true)
            } else {
                (lvl, false)
            };
            match tok3_decode_names(&vector, 1 << 26) {
                Ok(d) => {
                    assert_eq!(d, want, "decode {f}.{lvl}");
                    decoded += 1;
                }
                Err(e) => panic!("decode {f}.{lvl}: {e}"),
            }
            match tok3_encode_names(&input, level, arith) {
                Ok(e) => {
                    let back = tok3_decode_names(&e, input.len()).unwrap();
                    assert_eq!(back, want, "round trip {f}.{lvl}");
                    if e == vector {
                        same += 1;
                    } else {
                        let w = tok3_first_difference(&vector, &e);
                        *why.entry(w).or_insert(0) += 1;
                        if w == "method of a stream" {
                            other.push(format!("{f}.{lvl}"));
                        } else {
                            other.push(format!("{f}.{lvl} ({w})"));
                        }
                    }
                }
                Err(e) => panic!("encode {f}.{lvl}: {e}"),
            }
        }
    }
    eprintln!("name vectors decoded {decoded}, encoded identically {same}, otherwise {other:?}");
    let mut why: Vec<_> = why.into_iter().collect();
    why.sort_unstable();
    eprintln!("name vectors written otherwise, first difference: {why:?}");
    assert_eq!(decoded, 110);
    {
        // The vectors date from January 2020, before htscodecs 1.4.0 chose the method per
        // token type (NEWS 1.4.0); the token layout of every one is ours, the 10 written
        // identically are the ones where the old and new method lists agree.
        assert_eq!(same, 10, "names vectors written identically");
        assert!(
            why.iter()
                .all(|(w, _)| *w == "method of a stream" || *w == "coded bytes"),
            "a names vector parts from ours before the methods: {why:?}"
        );
    }
}

/// The streams of a tok3 block: (token, type, duplicate, method byte) in order.
fn tok3_stream_meta(s: &[u8]) -> Vec<(usize, u8, bool, u8)> {
    let (mut v, mut o, mut tnum) = (Vec::new(), 9usize, 0usize);
    while o < s.len() {
        let t = s[o];
        o += 1;
        if t & 128 != 0 && !v.is_empty() {
            tnum += 1;
        }
        if t & 64 != 0 {
            v.push((tnum, t & 15, true, 0));
            o += 2;
            continue;
        }
        let Ok((clen, nb)) = varint::var_get_u32(s, o, Some(s.len())) else {
            break;
        };
        v.push((tnum, t & 15, false, s.get(o + nb).copied().unwrap_or(0)));
        o += nb + clen as usize;
    }
    v
}

/// Where an upstream names vector first parts from the port's stream: the token layout,
/// the method chosen for a stream, or only the coded bytes.
fn tok3_first_difference(vector: &[u8], ours: &[u8]) -> &'static str {
    if vector.get(..9) != ours.get(..9) {
        return "header";
    }
    let (a, b) = (tok3_stream_meta(vector), tok3_stream_meta(ours));
    let layout = |m: &[(usize, u8, bool, u8)]| m.iter().map(|x| (x.0, x.1)).collect::<Vec<_>>();
    if layout(&a) != layout(&b) {
        return "token streams";
    }
    if a.iter().zip(&b).any(|(x, y)| x.2 != y.2) {
        return "duplicate streams";
    }
    if a.iter().zip(&b).any(|(x, y)| x.3 != y.3) {
        return "method of a stream";
    }
    "coded bytes"
}

// ---------------------------------------------------------------- generators

/// A block of names, each ended by `\0` (sometimes `\n`), in a style: 0 Illumina,
/// 1 ONT, 2 IonTorrent, 3 PacBio, 4 random printable, 5 zero-padded numbers, 6 mostly
/// duplicates, 7 empty and one-byte names, 8 long names (under 128 tokens), 9 mixed.
pub(super) fn gen_names(r: &mut Rng, n: usize, style: u64) -> Vec<u8> {
    let mut out = Vec::new();
    let mut prev: Vec<Vec<u8>> = Vec::new();
    let (mut x, mut tile) = (r.below(5000), 1101 + r.below(10));
    let suffix = r.below(3);
    let at = r.below(3);
    for k in 0..n {
        let s = if style == 9 { r.below(9) } else { style };
        let name: Vec<u8> = match s {
            0 => {
                x += r.below(300);
                if r.below(20) == 0 {
                    tile += 1;
                    x = r.below(100);
                }
                let mut t = format!(
                    "{}HWI-ST1234:8:C1A2BACXX:{}:{}:{}:{}",
                    if at == 1 { "@" } else { "" },
                    1 + r.below(2),
                    tile,
                    x,
                    r.below(21000)
                );
                match suffix {
                    1 => t.push_str(if k % 2 == 0 { "/1" } else { "/2" }),
                    2 => t.push_str(" 1:N:0:ATCACG"),
                    _ => {}
                }
                t.into_bytes()
            }
            1 => format!(
                "{}{:08x}-{:04x}-{:04x}-{:04x}-{:012x}_Basecall_1D_template",
                ["", "@", ">"][at as usize],
                r.next() as u32,
                r.below(65536),
                r.below(65536),
                r.below(65536),
                r.next() & 0xffff_ffff_ffff
            )
            .into_bytes(),
            2 => format!(
                "{}{}{}{}{}:{:05}:{:05}",
                char::from(b'A' + r.below(26) as u8),
                char::from(b'A' + r.below(26) as u8),
                'X',
                'Y',
                'Z',
                r.below(100_000),
                r.below(100_000)
            )
            .into_bytes(),
            3 => format!(
                "m{:06}_{:06}_{:05}_c{:033}_s1_p0/{}/{}_{}",
                140_415,
                143_853,
                42175,
                r.below(1 << 40),
                r.below(100_000),
                r.below(5000),
                r.below(15000)
            )
            .into_bytes(),
            4 => (0..r.below(20)).map(|_| 32 + r.below(96) as u8).collect(),
            5 => {
                let w = 1 + r.below(9) as usize;
                let v = (k as u64 * (1 + r.below(3))) % 10u64.pow(w as u32);
                format!("r{v:0w$}_{:03}:{}", r.below(1000), r.below(3)).into_bytes()
            }
            6 if !prev.is_empty() => prev[r.below(prev.len() as u64) as usize].clone(),
            6 => b"dup".to_vec(),
            7 => (0..r.below(2)).map(|_| 33 + r.below(90) as u8).collect(),
            _ => {
                let mut v: Vec<u8> = (0..60 + r.below(200))
                    .map(|_| b'a' + r.below(26) as u8)
                    .collect();
                v.extend_from_slice(format!(":{}:{}", r.below(1 << 30), k).as_bytes());
                v
            }
        };
        prev.push(name.clone());
        out.extend_from_slice(&name);
        out.push(if r.below(6) == 0 { b'\n' } else { 0 });
    }
    out
}

/// Qualities of `nrec` records: kind 0 two values, 1 four (NovaSeq bins), 2 eight,
/// 3 41, 4 ninety-four, 5 runs; lengths fixed or not; flags with reverse and read-2
/// bits and sometimes small selectors; some records copied from the one before.
pub(super) fn gen_quals(r: &mut Rng, nrec: usize, kind: u64) -> (Vec<u8>, Vec<u32>, Vec<u32>) {
    let fixed = r.below(2) == 0;
    let flen = 1 + r.below(200) as u32;
    let sel = r.below(4) == 0;
    let dups = r.below(3) == 0;
    let bins: &[u8] = match kind {
        0 => &[2, 37],
        1 => &[2, 12, 23, 37],
        2 => &[2, 6, 15, 22, 27, 33, 37, 40],
        _ => &[],
    };
    let (mut q, mut lens, mut flags) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..nrec {
        let len = if fixed { flen } else { 1 + r.below(300) as u32 };
        let mut f = 0u32;
        if r.below(2) == 0 {
            f |= 16;
        }
        if r.below(2) == 0 {
            f |= 128;
        }
        if sel {
            f |= (r.below(3) as u32) << 16;
        }
        if dups && k > 0 && r.below(4) == 0 && lens.last() == Some(&len) {
            let l = len as usize;
            let from = q.len() - l;
            let copy: Vec<u8> = q[from..].to_vec();
            q.extend_from_slice(&copy);
        } else {
            let mut cur = 30u8;
            for p in 0..len {
                let v = match kind {
                    0..=2 => {
                        bins[if r.below(5) == 0 {
                            r.below(bins.len() as u64) as usize
                        } else {
                            (bins.len() - 1).min((len - p) as usize * bins.len() / len as usize)
                        }]
                    }
                    3 => (r.below(41) as u8).min(41 - (p * 20 / len.max(1)) as u8),
                    4 => r.below(94) as u8,
                    _ => {
                        if r.below(10) == 0 {
                            cur = r.below(42) as u8;
                        }
                        cur
                    }
                };
                q.push(v);
            }
        }
        lens.push(len);
        flags.push(f);
    }
    (q, lens, flags)
}

// ---------------------------------------------------------------- round trips

#[test]
fn tok3_round_trips() {
    let mut r = Rng(0x70_4B_33);
    for case in 0..60u64 {
        let n = [1, 2, 5, 40, 300, 1200][(case % 6) as usize];
        let input = gen_names(&mut r, n, case % 10);
        let want: Vec<u8> = input
            .iter()
            .map(|&b| if b == b'\n' { 0 } else { b })
            .collect();
        // bytes after the last ending are not encoded
        let mut with_tail = input.clone();
        with_tail.extend_from_slice(b"tail");
        for level in [0, 1, 2, 3, 5, 7, 9, 12] {
            for arith in [false, true] {
                let src = if level == 5 { &with_tail } else { &input };
                let enc = match tok3_encode_names(src, level, arith) {
                    Ok(e) => e,
                    Err(e) => panic!("case {case} level {level} arith {arith}: {e}"),
                };
                let dec = tok3_decode_names(&enc, src.len()).unwrap();
                assert_eq!(dec, want, "case {case} level {level} arith {arith}");
                assert_eq!(enc[8], u8::from(arith));
            }
        }
    }
}

#[test]
fn fqz_round_trips() {
    let mut r = Rng(0xF9_2C0);
    for case in 0..48u64 {
        let nrec = [1, 3, 50, 400, 2000, 7][(case % 6) as usize];
        let (q, lens, flags) = gen_quals(&mut r, nrec, case % 6);
        for strat in 0..=4 {
            for vers in [3, 4] {
                let enc = fqz_compress(vers, &lens, &flags, &q, strat)
                    .unwrap_or_else(|e| panic!("case {case} strat {strat}: {e}"));
                let dec = fqz_decompress(&enc, q.len()).unwrap();
                assert_eq!(dec.data, q, "case {case} strat {strat} vers {vers}");
                assert_eq!(dec.lengths, lens, "case {case} strat {strat} vers {vers}");
            }
        }
    }
    // lengths that do not add up: C clips them and gives the rest to the last record
    let q: Vec<u8> = (0..100u8).map(|i| i % 7).collect();
    let enc = fqz_compress(3, &[30, 90, 5], &[0, 16, 0], &q, 0).unwrap();
    let dec = fqz_decompress(&enc, 100).unwrap();
    assert_eq!(dec.data, q);
    assert_eq!(dec.lengths, [30, 70]);
    let enc = fqz_compress(4, &[10, 20], &[0, 0], &q, 1).unwrap();
    assert_eq!(fqz_decompress(&enc, 100).unwrap().lengths, [10, 90]);
    // no qualities at all
    let enc = fqz_compress(3, &[5], &[0], &[], 2).unwrap();
    let dec = fqz_decompress(&enc, 0).unwrap();
    assert!(dec.data.is_empty() && dec.lengths.is_empty());
}

// ---------------------------------------------------------------- error paths

/// A tokeniser stream from raw token streams (rANS order 0): `(tnum, type, bytes)` in order.
fn craft_tok3(ulen: u32, nreads: u32, descs: &[(usize, u8, &[u8])]) -> Vec<u8> {
    let mut v = Vec::new();
    v.extend_from_slice(&ulen.to_le_bytes());
    v.extend_from_slice(&nreads.to_le_bytes());
    v.push(0);
    let mut last = usize::MAX;
    for &(tnum, ty, bytes) in descs {
        let mut t = ty;
        if tnum != last {
            t |= 128;
            last = tnum;
        }
        v.push(t);
        let c = rans_compress_4x16(bytes, 0).unwrap();
        let mut l = [0u8; 5];
        let nb = varint::var_put_u32(&mut l, 0, None, c.len() as u32).unwrap();
        v.extend_from_slice(&l[..nb]);
        v.extend_from_slice(&c);
    }
    v
}

#[test]
fn tok3_error_paths() {
    let fail = |r: R<Vec<u8>>| matches!(r, Err(CodecError::Failed(_)));
    let undef = |r: R<Vec<u8>>| matches!(r, Err(CodecError::Undefined(_)));
    // encoder (1453-1497)
    assert!(fail(tok3_encode_names(b"", 1, false)));
    assert!(fail(tok3_encode_names(b"no ending", 1, false)));
    assert!(fail(tok3_encode_names(b"a\x01b\0", 1, false)));
    assert!(fail(tok3_encode_names(b"tab\there\0", 1, false)));
    assert!(fail(tok3_encode_names(
        "\u{e9}t\u{e9}\0".as_bytes(),
        1,
        false
    )));
    let many: Vec<u8> = b"a1".repeat(70).into_iter().chain([0]).collect();
    assert!(fail(tok3_encode_names(&many, 3, false)));
    let ok: Vec<u8> = b"a1".repeat(63).into_iter().chain([0]).collect();
    assert!(tok3_encode_names(&ok, 3, false).is_ok());
    // an arith level 5 or more tries bzip2 (native since 7c-2)
    let names = gen_names(&mut Rng(5), 200, 0);
    let e = tok3_encode_names(&names, 5, true).unwrap();
    let want: Vec<u8> = names.iter().map(|&b| u8::from(b != b'\n') * b).collect();
    assert_eq!(tok3_decode_names(&e, names.len()).unwrap(), want);
    assert!(tok3_encode_names(&names, 3, true).is_ok());
    assert!(tok3_encode_names(&names, 9, false).is_ok());

    // decoder header (1678-1704)
    let good = tok3_encode_names(&names, 3, false).unwrap();
    assert!(fail(tok3_decode_names(&good[..8], 1 << 20)));
    assert!(matches!(
        tok3_decode_names(&good, 100),
        Err(CodecError::TooLarge)
    ));
    let mut bad = good.clone();
    bad[3] = 0x80; // ulen < 0
    assert!(fail(tok3_decode_names(&bad, 1 << 20)));
    let mut bad = good.clone();
    bad[4..8].copy_from_slice(&0u32.to_le_bytes()); // no names
    assert!(fail(tok3_decode_names(&bad, 1 << 20)));
    bad[4..8].copy_from_slice(&10_000_001u32.to_le_bytes());
    assert!(fail(tok3_decode_names(&bad, 1 << 20)));
    // a header and nothing else: no names, no error (decode_name returns 0)
    assert_eq!(tok3_decode_names(&good[..9], 1 << 20).unwrap(), b"");

    // name 0: DIFF 0, DIGITS0 width 10: C counts 10 bytes it never writes
    let s = craft_tok3(
        20,
        1,
        &[
            (0, 0, &[6]),
            (0, 6, &[0, 0, 0, 0]),
            (1, 0, &[3]),
            (1, 3, &[5, 0, 0, 0]),
            (1, 4, &[10]),
            (2, 0, &[12]),
        ],
    );
    assert!(undef(tok3_decode_names(&s, 100)));
    // the same with width 3 decodes "005"
    let s = craft_tok3(
        20,
        1,
        &[
            (0, 0, &[6]),
            (0, 6, &[0, 0, 0, 0]),
            (1, 0, &[3]),
            (1, 3, &[5, 0, 0, 0]),
            (1, 4, &[3]),
            (2, 0, &[12]),
        ],
    );
    assert_eq!(tok3_decode_names(&s, 100).unwrap(), b"005\0");
    // name 1 takes a delta against name 0's character token: no number there
    let s = craft_tok3(
        20,
        2,
        &[
            (0, 0, &[6, 6]),
            (0, 6, &[0, 0, 0, 0, 1, 0, 0, 0]),
            (1, 0, &[2, 9]),
            (1, 2, b"a"),
            (1, 9, &[1]),
            (2, 0, &[12, 12]),
        ],
    );
    assert!(undef(tok3_decode_names(&s, 100)));
    // a duplicate of a name with a 0 inside is shorter than its tokens say; a match of
    // its alpha token then reads the name being written
    let s = craft_tok3(
        40,
        3,
        &[
            (0, 0, &[6, 5, 6]),
            (0, 5, &[1, 0, 0, 0]),
            (0, 6, &[0, 0, 0, 0, 1, 0, 0, 0]),
            (1, 0, &[2, 11]),
            (1, 2, &[0]),
            (2, 0, &[1, 10]),
            (2, 1, b"xyz\0"),
            (3, 0, &[12, 12]),
        ],
    );
    assert!(undef(tok3_decode_names(&s, 100)));
    // more names than nreads + 1
    let s = craft_tok3(
        40,
        1,
        &[(0, 0, &[6, 6, 6]), (0, 6, &[0; 12]), (1, 0, &[12, 12, 12])],
    );
    assert!(fail(tok3_decode_names(&s, 100)));
    // a duplicate of itself, a distance past the first name
    let s = craft_tok3(40, 2, &[(0, 0, &[5]), (0, 5, &[0, 0, 0, 0])]);
    assert!(fail(tok3_decode_names(&s, 100)));
    let s = craft_tok3(40, 2, &[(0, 0, &[6]), (0, 6, &[1, 0, 0, 0])]);
    assert!(fail(tok3_decode_names(&s, 100)));
    // a token stream declared far bigger than the names: refused before it is made
    let big = vec![7u8; 5000];
    let s = craft_tok3(10, 1, &[(0, 0, &[6]), (0, 6, &big)]);
    assert!(matches!(
        tok3_decode_names(&s, 10),
        Err(CodecError::TooLarge)
    ));
    // a stream length that wraps the offset back onto itself
    let mut s = craft_tok3(10, 1, &[(0, 0, &[6])]);
    let c = rans_compress_4x16(&[6], 0).unwrap();
    let mut l = [0u8; 5];
    let nb = varint::var_put_u32(&mut l, 0, None, u32::MAX - 4).unwrap();
    assert_eq!(nb, 5);
    s.truncate(9);
    s.push(128);
    s.extend_from_slice(&l);
    s.extend_from_slice(&c);
    assert!(undef(tok3_decode_names(&s, 100)));
}

#[test]
fn fqz_error_paths() {
    let undef = |r: R<Vec<u8>>| matches!(r, Err(CodecError::Undefined(_)));
    let fail = |r: R<Vec<u8>>| matches!(r, Err(CodecError::Failed(_)));
    let q = vec![20u8; 30];
    // no records: C reads len[0]
    assert!(undef(fqz_compress(3, &[], &[], &q, 0)));
    // strat_opts[-1]
    assert!(undef(fqz_compress(3, &[30], &[0], &q, -1)));
    assert!(fail(fqz_compress(3, &[30], &[0, 0], &q, 0)));
    // a record of length 0 reached
    assert!(fail(fqz_compress(3, &[10, 0, 20], &[0, 0, 0], &q, 0)));
    // ... but not one after the qualities end
    assert!(fqz_compress(3, &[30, 0], &[0, 0], &q, 0).is_ok());
    // a selector of 256 or more: SIMPLE_MODEL(256) made with more symbols
    assert!(undef(fqz_compress(3, &[10, 20], &[0, 300 << 16], &q, 0)));
    assert!(fqz_compress(3, &[10, 20], &[0, 255 << 16], &q, 0).is_ok());

    let enc = fqz_compress(3, &[10, 20], &[16, 0], &q, 0).unwrap();
    assert!(matches!(
        fqz_decompress(&enc, 29),
        Err(CodecError::TooLarge)
    ));
    assert!(fqz_decompress(&enc[..enc.len() / 2], 30).is_err());
    let mut bad = enc.clone();
    bad[1] = 4; // FQZ_VERS
    assert!(fqz_decompress(&bad, 30).is_err());
    assert!(fqz_decompress(&[], 30).is_err());
    assert!(fqz_decompress(&[30], 30).is_err());
}

// ---------------------------------------------------------------- fuzz

/// Damaged and random streams through both decoders: errors are fine, panics are not.
#[test]
fn fqz_tok3_malformed_never_panic() {
    let mut r = Rng(0x7B_F022);
    let mut seeds: Vec<(bool, Vec<u8>)> = Vec::new();
    for k in 0..12u64 {
        let nn = 1 + r.below(200) as usize;
        let names = gen_names(&mut r, nn, k % 10);
        for (level, arith) in [(1, false), (3, false), (9, false), (1, true), (9, true)] {
            if let Ok(e) = tok3_encode_names(&names, level, arith) {
                seeds.push((true, e));
            }
        }
        let nq = 1 + r.below(100) as usize;
        let (q, lens, flags) = gen_quals(&mut r, nq, k % 6);
        for strat in 0..4 {
            seeds.push((false, fqz_compress(3, &lens, &flags, &q, strat).unwrap()));
        }
    }
    for i in 0..4000u64 {
        let (tok, mut s) = if i % 7 == 0 {
            let n = r.below(80) as usize;
            (i % 2 == 0, (0..n).map(|_| r.next() as u8).collect())
        } else {
            seeds[r.below(seeds.len() as u64) as usize].clone()
        };
        for _ in 0..=r.below(4) {
            if s.is_empty() {
                break;
            }
            let at = r.below(s.len() as u64) as usize;
            match r.below(4) {
                0 => s[at] = r.next() as u8,
                1 => s[at] ^= 1 << r.below(8),
                2 => s.truncate(at),
                _ => s.insert(at, r.next() as u8),
            }
        }
        if tok {
            let _ = tok3_decode_names(&s, 1 << 16);
        } else {
            let _ = fqz_decompress(&s, 1 << 16);
        }
    }
}

/// The path of the upstream tests folder, for other test files.
#[allow(dead_code)]
pub(super) fn upstream(rel: &str) -> PathBuf {
    src_dir()
        .join("htslib-1.25/htscodecs/tests")
        .join(Path::new(rel))
}

/// The streams of a tok3 block that are not copies: (token, type, coded bytes).
fn tok3_stream_bytes(s: &[u8]) -> Vec<(usize, u8, &[u8])> {
    let (mut v, mut o, mut tnum, mut first) = (Vec::new(), 9usize, 0usize, true);
    while o < s.len() {
        let t = s[o];
        o += 1;
        if t & 128 != 0 && !first {
            tnum += 1;
        }
        first = false;
        if t & 64 != 0 {
            o += 2;
            continue;
        }
        let (clen, nb) = varint::var_get_u32(s, o, Some(s.len())).unwrap();
        let at = o + nb;
        v.push((tnum, t & 15, &s[at..at + clen as usize]));
        o = at + clen as usize;
    }
    v
}

/// rANS never gets bit 4 (arith's X_EXT, rANS's X_32): `compress` strips it before trying a
/// method (tokenise_name3.c 1372-1373), so level 5 tries its DIGITS row {132, 201} (1321)
/// as 128 and 201 (201 only for a length that is a multiple of 4, 1375-1376) and keeps the
/// first strict minimum (1369-1411). Every DIGITS stream must be that minimum; at least one
/// is over 1000 bytes, where X_32 would take effect (rANS_static4x16pr.c 1242), with four
/// equal bytes per value that pack two to a byte, so 128 wins there.
#[test]
fn tok3_rans_level5_digits_without_x32() {
    let mut r = Rng(0x7B_0004);
    let mut names = Vec::new();
    for i in 0..2000 {
        // a counter first (else most names are DUPs and the trie hands `v` a MATCH)
        let v = (1 + r.below(15)) * 0x0101_0101;
        names.extend_from_slice(format!("{i}x{v}").as_bytes());
        names.push(0);
    }
    let enc = tok3_encode_names(&names, 5, false).unwrap();
    let (mut big, mut seen) = (0, String::new());
    for (tok, ty, coded) in tok3_stream_bytes(&enc) {
        let raw = rans_uncompress_4x16(coded, 1 << 20).unwrap();
        let _ = write!(seen, " {tok}/{ty}:{}:{}", raw.len(), coded[0]);
        if ty != 7 {
            continue;
        }
        let a = rans_compress_4x16(&raw, 128).unwrap();
        let best = if raw.len().is_multiple_of(4) {
            let b = rans_compress_4x16(&raw, 201).unwrap();
            if b.len() < a.len() { b } else { a }
        } else {
            a
        };
        assert_eq!(coded, &best[..], "token {tok}, {} bytes", raw.len());
        if raw.len() > 1000 && best[0] == 128 {
            big += 1;
        }
    }
    assert!(
        big >= 1,
        "no DIGITS stream over 1000 bytes coded as PACK:{seen}"
    );
}
