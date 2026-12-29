//! Unit tests of the codecs: the upstream htscodecs vectors (decode, and encode where the
//! vector was written by this version), round trips of every flag form, size bounds,
//! error paths and a small no-panic fuzz.

use super::flags::{SIMD_AUTO, STRIPE_NO0, X_32, X_CAT, X_EXT, X_NOSZ, X_PACK, X_STRIPE};
use super::*;
use std::path::{Path, PathBuf};

/// SplitMix64.
pub(super) struct Rng(pub(super) u64);

impl Rng {
    pub(super) fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub(super) fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

/// Test inputs of `len` bytes in a few shapes: `kind` 0 all one byte, 1 two symbols,
/// 2 four, 3 sixteen, 4 seventeen, 5 all 256, 6 skewed, 7 runs, 8 uniform random.
fn shaped(rng: &mut Rng, kind: u32, len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len);
    let mut run_left = 0u64;
    let mut cur = 0u8;
    for i in 0..len {
        let b = match kind {
            0 => 42,
            1 => b"AC"[rng.below(2) as usize],
            2 => b"ACGT"[rng.below(4) as usize],
            3 => (rng.below(16) as u8) * 3 + 33,
            4 => (rng.below(17) as u8) + 60,
            5 => i as u8,
            6 => {
                let r = rng.next();
                (r.trailing_zeros().min(40) as u8) + 30
            }
            7 => {
                if run_left == 0 {
                    cur = b"ACGTN"[rng.below(5) as usize];
                    run_left = 1 + rng.below(12);
                }
                run_left -= 1;
                cur
            }
            _ => rng.next() as u8,
        };
        v.push(b);
    }
    v
}

const SIZES: [usize; 22] = [
    0, 1, 2, 3, 4, 7, 8, 9, 19, 20, 21, 31, 32, 33, 63, 255, 256, 257, 999, 1000, 1001, 4099,
];

const NX16_ORDERS: [i32; 25] = [
    0,
    1,
    4,
    5,
    8,
    9,
    0x20,
    64,
    65,
    128,
    129,
    192,
    193,
    68,
    69,
    132,
    133,
    196,
    197,
    9 | (3 << 8),
    8 | (7 << 8),
    9 | STRIPE_NO0,
    9 | 64 | 128,
    SIMD_AUTO | 1,
    1 | X_STRIPE | (1 << 8),
];

const ARITH_ORDERS: [i32; 16] = [
    0,
    1,
    2,
    3,
    8,
    9,
    0x20,
    64,
    65,
    128,
    129,
    192,
    193,
    9 | (3 << 8),
    8 | (5 << 8),
    8 | 64 | 128,
];

pub(super) fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

/// The upstream inputs: `cut -f 1 | tr -d '\n'`, except u32 which is used as it is.
fn upstream_input(dat: &Path, name: &str) -> Option<Vec<u8>> {
    let raw = std::fs::read(dat.join(name)).ok()?;
    if name.starts_with('u') {
        return Some(raw);
    }
    let mut out = Vec::with_capacity(raw.len());
    for line in raw.split(|&b| b == b'\n') {
        out.extend(line.split(|&b| b == b'\t').next().unwrap_or(&[]));
    }
    Some(out)
}

/// Every vector decodes to its input; the encoder writes the vector again byte for byte
/// except for the files listed in `old` (written by an older htscodecs).
#[test]
fn upstream_vectors() {
    let dat = src_dir().join("htslib-1.25/htscodecs/tests/dat");
    if !dat.is_dir() {
        eprintln!("upstream vectors not found at {}: skipped", dat.display());
        return;
    }
    let mut decoded = 0;
    let mut encoded_same = Vec::new();
    let mut encoded_other = Vec::new();
    for codec in ["r4x8", "r4x16", "arith"] {
        let mut names: Vec<String> = std::fs::read_dir(dat.join(codec))
            .unwrap()
            .map(|e| e.unwrap().file_name().into_string().unwrap())
            .collect();
        names.sort();
        for f in names {
            let (name, ord) = f.rsplit_once('.').unwrap();
            let order: i32 = ord.parse().unwrap();
            let input = upstream_input(&dat, name).unwrap();
            let vector = std::fs::read(dat.join(codec).join(&f)).unwrap();
            let (dec, enc) = match codec {
                "r4x8" => (
                    rans_uncompress(&vector, 1 << 26),
                    rans_compress(&input, order),
                ),
                "r4x16" => (
                    rans_uncompress_4x16(&vector, 1 << 26),
                    rans_compress_4x16(&input, order),
                ),
                _ => (
                    arith_uncompress(&vector, 1 << 26),
                    arith_compress(&input, order),
                ),
            };
            assert_eq!(dec.as_deref(), Ok(&input[..]), "decode {codec}/{f}");
            decoded += 1;
            let enc = enc.unwrap_or_else(|e| panic!("encode {codec}/{f}: {e}"));
            if enc == vector {
                encoded_same.push(format!("{codec}/{f}"));
            } else {
                encoded_other.push(format!("{codec}/{f}"));
            }
            // whatever the vector, our own bytes decode back
            let back = match codec {
                "r4x8" => rans_uncompress(&enc, 1 << 26),
                "r4x16" => rans_uncompress_4x16(&enc, 1 << 26),
                _ => arith_uncompress(&enc, 1 << 26),
            };
            assert_eq!(back.as_deref(), Ok(&input[..]), "round trip {codec}/{f}");
        }
    }
    eprintln!(
        "vectors decoded {decoded}, encoded identically {}, encoded otherwise {encoded_other:?}",
        encoded_same.len()
    );
    // 74 before 7c-1; the arith X_EXT vector decodes (7c-1) and encodes (7c-2) natively
    assert_eq!(decoded, 75);
    // Written by an older htscodecs: the 4x8 tables are those of a histogram without
    // hist1_4's T[last]+1 (utils.h 337); see the Phase 7a notes. They decode.
    let old = [
        "r4x8/q40+dir.1",
        "r4x8/qvar.1",
        "r4x16/q8.129",
        "r4x16/q8.193",
    ];
    assert_eq!(encoded_other, old);
}

fn round_trip_nx16(input: &[u8], order: i32) {
    let comp = rans_compress_4x16(input, order).unwrap_or_else(|e| panic!("order {order:#x}: {e}"));
    let bound = rans_compress_bound_4x16(input.len() as u32, order);
    assert!(
        comp.len() <= bound as usize,
        "bound order {order:#x} len {}",
        input.len()
    );
    let back = if order & X_NOSZ != 0 {
        rans_uncompress_to_4x16(&comp, input.len() as u32)
    } else {
        rans_uncompress_4x16(&comp, input.len())
    };
    assert_eq!(
        back.as_deref(),
        Ok(input),
        "order {order:#x} len {}",
        input.len()
    );
    // into a buffer of exactly the bound, and from a buffer of exactly the size
    assert_eq!(
        rans_compress_to_4x16(input, bound, order).as_deref(),
        Ok(&comp[..])
    );
    assert_eq!(
        rans_uncompress_to_4x16(&comp, input.len() as u32).as_deref(),
        Ok(input)
    );
}

fn round_trip_arith(input: &[u8], order: i32) {
    let comp = arith_compress(input, order).unwrap_or_else(|e| panic!("order {order:#x}: {e}"));
    let bound = arith_compress_bound(input.len() as u32, order);
    assert!(
        comp.len() <= bound as usize,
        "bound order {order:#x} len {}",
        input.len()
    );
    let back = if order & X_NOSZ != 0 {
        arith_uncompress_to(&comp, input.len() as u32)
    } else {
        arith_uncompress(&comp, input.len())
    };
    assert_eq!(
        back.as_deref(),
        Ok(input),
        "order {order:#x} len {}",
        input.len()
    );
    assert_eq!(
        arith_compress_to(input, bound, order).as_deref(),
        Ok(&comp[..])
    );
    assert_eq!(
        arith_uncompress_to(&comp, input.len() as u32).as_deref(),
        Ok(input)
    );
}

#[test]
fn round_trips_every_flag_form() {
    let mut rng = Rng(7_202_612_040);
    for kind in 0..9 {
        for &len in &SIZES {
            let input = shaped(&mut rng, kind, len);
            for order in [0, 1] {
                let comp = rans_compress(&input, order).unwrap();
                assert_eq!(
                    rans_uncompress(&comp, len).as_deref(),
                    Ok(&input[..]),
                    "4x8 o{order} kind {kind} len {len}"
                );
            }
            for order in NX16_ORDERS {
                round_trip_nx16(&input, order);
            }
            // X_NOSZ at the top: the size comes from the caller
            round_trip_nx16(&input, 1 | X_NOSZ);
            for order in ARITH_ORDERS {
                round_trip_arith(&input, order);
            }
            round_trip_arith(&input, 64 | X_NOSZ);
        }
    }
    // the X_32 (SIMD_AUTO) switch needs 50000 bytes
    let big = shaped(&mut rng, 6, 50_001);
    for order in [
        SIMD_AUTO,
        SIMD_AUTO | 1,
        SIMD_AUTO | 0x41,
        5,
        X_32 | X_PACK | 0x40,
    ] {
        round_trip_nx16(&big, order);
    }
}

#[test]
fn flags_in_the_stream_header() {
    let mut rng = Rng(11);
    let dna = shaped(&mut rng, 2, 3000);
    // PACK of 4 symbols, RLE skipped (no runs) or kept
    let c = rans_compress_4x16(&dna, 128 | 1).unwrap();
    assert_eq!(i32::from(c[0]) & X_PACK, X_PACK);
    let c = arith_compress(&dna, 128).unwrap();
    assert_eq!(i32::from(c[0]) & X_PACK, X_PACK);
    // 17 symbols cannot be packed: the flag is dropped
    let s17 = shaped(&mut rng, 4, 3000);
    assert_eq!(
        i32::from(rans_compress_4x16(&s17, 128).unwrap()[0]) & X_PACK,
        0
    );
    assert_eq!(i32::from(arith_compress(&s17, 128).unwrap()[0]) & X_PACK, 0);
    // random bytes do not compress: CAT, size kept
    let noise = shaped(&mut rng, 8, 3000);
    assert_eq!(
        i32::from(rans_compress_4x16(&noise, 0).unwrap()[0]) & X_CAT,
        X_CAT
    );
    assert_eq!(
        i32::from(arith_compress(&noise, 0).unwrap()[0]) & X_CAT,
        X_CAT
    );
    // X_32 is dropped below 1001 bytes; SIMD_AUTO sets it from 50000
    assert_eq!(
        i32::from(rans_compress_4x16(&dna[..1000], 5).unwrap()[0]) & X_32,
        0
    );
    assert_eq!(
        i32::from(rans_compress_4x16(&dna, 5).unwrap()[0]) & X_32,
        X_32
    );
    // STRIPE is dropped at 20 bytes and below
    assert_eq!(
        i32::from(rans_compress_4x16(&dna[..20], 9).unwrap()[0]) & X_STRIPE,
        0
    );
    assert_eq!(
        i32::from(arith_compress(&dna[..21], 9).unwrap()[0]) & X_STRIPE,
        X_STRIPE
    );
}

#[test]
fn size_bounds_and_small_buffers() {
    for n in [0u32, 1, 20, 21, 1000, 1001, 1 << 20, i32::MAX as u32] {
        for order in [0, 1, 64, 128, 193, 9, 5] {
            let b = rans_compress_bound_4x16(n, order);
            assert!(u64::from(b) >= u64::from(n), "nx16 {n} {order}");
            let a = arith_compress_bound(n, order);
            assert!(u64::from(a) >= u64::from(n), "arith {n} {order}");
        }
    }
    // the C values for small sizes
    assert_eq!(arith_compress_bound(0, 0), 780);
    assert_eq!(arith_compress_bound(100, 1), 199_036);
    assert_eq!(arith_compress_bound(100, 9), 199_036 + 27);
    let mut rng = Rng(3);
    let input = shaped(&mut rng, 6, 5000);
    for cap in [0u32, 1, 2, 5, 9, 30, 200, 1000, 4000] {
        for order in [0, 1, 9, 64, 128, 0x20] {
            let r = rans_compress_to_4x16(&input, cap, order);
            assert!(
                matches!(r, Err(CodecError::Failed(_)) | Ok(_)),
                "nx16 cap {cap} order {order}: {r:?}"
            );
            if let Ok(v) = r {
                assert_eq!(rans_uncompress_4x16(&v, 5000).as_deref(), Ok(&input[..]));
            }
            let r = arith_compress_to(&input, cap, order);
            assert!(
                matches!(
                    r,
                    Err(CodecError::Failed(_) | CodecError::Undefined(_)) | Ok(_)
                ),
                "arith cap {cap} order {order}: {r:?}"
            );
            if let Ok(v) = r {
                assert_eq!(arith_uncompress(&v, 5000).as_deref(), Ok(&input[..]));
            }
        }
    }
}

/// `normalise_freq` (rANS_static16_int.h) on the histogram of a 65,536-byte input as
/// `rans_compress_O0_4x16` passes it (size 65536, total 4096): 240 symbols seen once round to
/// 0 and are raised to 1, so the scaled sum is 4096 + 225, and the largest scaled count is
/// 450. `F[M]/2 >= -adjust` holds with equality on the first pass: C takes the 225 from that
/// symbol and does not rescale.
#[test]
fn normalise_freq_takes_the_excess_at_half_the_largest() {
    let mut f = [0u32; 256];
    f[..240].fill(1);
    f[240] = 450 * 16;
    f[241..249].fill(449 * 16);
    f[249] = 39 * 16;
    assert_eq!(f.iter().sum::<u32>(), 65536);
    assert_eq!(rans_nx16::normalise_freq(&mut f, 65536, 4096), 0);
    let mut want = [0u32; 256];
    want[..240].fill(1);
    want[240] = 225;
    want[241..249].fill(449);
    want[249] = 39;
    assert_eq!(f, want);
}

/// `rans_compute_shift` (rANS_static4x16pr.c 336-399) on the cycle 0 1 2 3 0 1 ...: one
/// successor per context, so the estimate is the table cost (1.3 per symbol at 10 bits, 4.7
/// at 12) against `fast_log`'s offset from `log`. The ratio `e10/e12` falls through 1.01 as
/// the input grows; C's choice
/// at 30,720 bytes is 12 bits (ratio 1.01030), at 30,728 10 bits (1.00923). The shift is the
/// high nibble of the byte after the size.
#[test]
fn order1_shift_choice_at_the_threshold() {
    for (n, shift) in [(30_720u32, 12u8), (30_728, 10)] {
        let input: Vec<u8> = (0..n).map(|i| (i % 4) as u8).collect();
        let c = rans_compress_4x16(&input, 1).unwrap();
        assert_eq!(c[0], 1);
        let (size, k) = varint::var_get_u32(&c, 1, None).unwrap();
        assert_eq!(size, n);
        assert_eq!(c[1 + k] >> 4, shift, "{n} bytes");
        assert_eq!(rans_uncompress_4x16(&c, n as usize).unwrap(), input);
    }
}

#[test]
fn error_paths() {
    // empty input
    assert!(rans_uncompress(&[], 10).is_err());
    assert!(rans_uncompress_4x16(&[], 10).is_err());
    assert!(arith_uncompress(&[], 10).is_err());
    // a declared size over the cap is refused before any allocation (D15)
    let big = [0x00u8, 0x8f, 0xff, 0xff, 0xff, 0x7f];
    assert_eq!(rans_uncompress_4x16(&big, 1000), Err(CodecError::TooLarge));
    // arith refuses a size of INT_MAX or more as C does (NULL) before the cap
    assert!(matches!(
        arith_uncompress(&big, 1000),
        Err(CodecError::Failed(_))
    ));
    let big2 = [0x00u8, 0x86, 0xff, 0xff, 0xff, 0x7f];
    assert_eq!(arith_uncompress(&big2, 1000), Err(CodecError::TooLarge));
    let mut r4 = vec![0u8, 21, 0, 0, 0, 0xff, 0xff, 0xff, 0x0f];
    r4.resize(30, 0);
    assert_eq!(rans_uncompress(&r4, 1000), Err(CodecError::TooLarge));
    // X_STRIPE nested deeper than 64 levels (D15)
    let mut s = vec![0u8];
    for _ in 0..70 {
        let mut t = vec![X_STRIPE as u8 | 0x10, 1, 1, 0, 0, 0];
        let k = varint::var_put_u32(&mut t, 3, None, s.len() as u32).unwrap();
        t.truncate(3 + k);
        t.extend_from_slice(&s);
        s = t;
    }
    assert_eq!(arith_uncompress(&s, 1000), Err(CodecError::TooLarge));
    assert_eq!(rans_uncompress_4x16(&s, 1000), Err(CodecError::TooLarge));
    // X_EXT (bzip2): not a bzip2 stream is C's NULL; compressing is native (7c-2), and a
    // stream bzip2 does not shrink becomes CAT (arith_dynamic.c 964-966)
    let ext = [X_EXT as u8, 5, 1, 2, 3, 4, 5, 6];
    assert!(matches!(
        arith_uncompress(&ext, 100),
        Err(CodecError::Failed(_))
    ));
    let c = arith_compress(&[1u8; 100], X_EXT).unwrap();
    assert_eq!(i32::from(c[0]), X_EXT);
    assert_eq!(arith_uncompress(&c, 100).as_deref(), Ok(&[1u8; 100][..]));
    let c = arith_compress(b"abc", X_EXT).unwrap();
    assert_eq!(i32::from(c[0]), X_CAT);
    // NOSZ needs the caller's size
    let c = arith_compress(b"hello hello hello", X_NOSZ).unwrap();
    assert!(arith_uncompress(&c, 100).is_err());
    assert_eq!(
        arith_uncompress_to(&c, 17).as_deref(),
        Ok(&b"hello hello hello"[..])
    );
    // truncated streams of every codec fail or decode, never panic
    let mut rng = Rng(5);
    let input = shaped(&mut rng, 7, 2000);
    let mut streams = vec![
        rans_compress(&input, 0).unwrap(),
        rans_compress(&input, 1).unwrap(),
    ];
    for o in [0, 1, 5, 9, 65, 193] {
        streams.push(rans_compress_4x16(&input, o).unwrap());
    }
    for o in [0, 1, 9, 65, 193] {
        streams.push(arith_compress(&input, o).unwrap());
    }
    for s in &streams {
        for cut in [1, 2, 5, 9, 10, s.len() / 2, s.len() - 1] {
            let t = &s[..cut.min(s.len())];
            let _ = rans_uncompress(t, 4000);
            let _ = rans_uncompress_4x16(t, 4000);
            let _ = arith_uncompress(t, 4000);
        }
    }
}

/// Random and mutated streams through every decoder: errors are fine, panics are not.
#[test]
fn malformed_input_never_panics() {
    let mut rng = Rng(0xC0DEC);
    let mut seeds = Vec::new();
    for (kind, len) in [(2u32, 300usize), (7, 900), (6, 1500), (0, 50), (3, 2100)] {
        let input = shaped(&mut rng, kind, len);
        for o in [0, 1] {
            seeds.push(rans_compress(&input, o).unwrap());
        }
        for o in [0, 1, 5, 9, 64, 65, 128, 193, 0x20] {
            seeds.push(rans_compress_4x16(&input, o).unwrap());
        }
        for o in [0, 1, 9, 64, 65, 128, 193] {
            seeds.push(arith_compress(&input, o).unwrap());
        }
    }
    for i in 0..3000u64 {
        let mut s = if i % 5 == 0 {
            let n = rng.below(64) as usize;
            (0..n).map(|_| rng.next() as u8).collect()
        } else {
            seeds[rng.below(seeds.len() as u64) as usize].clone()
        };
        for _ in 0..=rng.below(4) {
            if s.is_empty() {
                break;
            }
            let at = rng.below(s.len() as u64) as usize;
            match rng.below(4) {
                0 => s[at] = rng.next() as u8,
                1 => s[at] ^= 1 << rng.below(8),
                2 => s.truncate(at),
                _ => s.insert(at, rng.next() as u8),
            }
        }
        let _ = rans_uncompress(&s, 1 << 16);
        let _ = rans_uncompress_4x16(&s, 1 << 16);
        let _ = arith_uncompress(&s, 1 << 16);
        let cap = rng.below(5000) as u32;
        let _ = rans_uncompress_to_4x16(&s, cap);
        let _ = arith_uncompress_to(&s, cap);
    }
}
