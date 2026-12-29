//! The quick coders against the plain ones: the same bytes, sizes and refusals.

use super::super::tests::Rng;
use super::super::{rans_nx16, rans32x16};
use super::*;

/// Inputs whose symbols and contexts are skewed in different ways.
fn input(r: &mut Rng, len: usize) -> Vec<u8> {
    let kind = r.below(9);
    let mut last = 0u8;
    (0..len)
        .map(|i| {
            last = match kind {
                0 => 7,
                1 => (r.next().trailing_zeros() as u8).min(40),
                2 => r.next() as u8,
                3 => i as u8,
                4 if r.below(5) != 0 => last,
                4 => r.below(42) as u8,
                5 => last.wrapping_add(r.below(3) as u8),
                6 => u8::from(r.below(3000) == 0) * 255,
                7 => b"ACGT"[r.below(4) as usize],
                _ if r.below(4000) == 0 => r.next() as u8,
                _ => 37 - (r.next().trailing_zeros() as u8).min(37),
            };
            last
        })
        .collect()
}

type Enc = fn(&[u8], &mut [u8], bool) -> super::super::R<Option<usize>>;
type Dec = fn(&[u8], u32) -> super::super::R<Option<Vec<u8>>>;

/// Encodes and decodes `d` both ways; then damages the stream and decodes both ways again.
fn both<const N: usize>(r: &mut Rng, d: &[u8], order: i32, enc: Enc, dec: Dec) {
    let room = rans_compress_bound_4x16(d.len() as u32, order).wrapping_sub(20) as usize;
    let odd = r.below(2) == 1;
    let (mut a, mut b) = (vec![1u8; room + 3], vec![2u8; room + 3]);
    let quick = |d: &[u8], o: &mut [u8]| match order {
        0 => compress_o0::<N>(d, o, odd),
        _ => compress_o1::<N>(d, o, odd),
    };
    let n = quick(d, &mut a);
    let m = enc(d, &mut b, odd).ok().flatten();
    if d.len() >= N && !d.is_empty() {
        assert!(n.is_some(), "{} bytes", d.len());
    }
    let Some(n) = n else { return };
    assert_eq!(Some(n), m);
    assert_eq!(a[..n], b[..n], "order {order} of {} bytes", d.len());
    let mut s = a[..n].to_vec();
    for round in 0..4 {
        let size = match round {
            3 => r.below(d.len() as u64 + 40) as usize,
            _ => d.len(),
        };
        let mut out = vec![3u8; size];
        let ok = match order {
            0 => uncompress_o0::<N>(&s, &mut out),
            _ => uncompress_o1::<N>(&s, &mut out),
        };
        let want = dec(&s, size as u32).ok().flatten();
        if ok {
            assert_eq!(Some(&out), want.as_ref());
        }
        if round == 0 && s.len() >= 16.max(4 * N) {
            assert!(ok && out == d, "order {order} of {} bytes", d.len());
        }
        if round == 2 {
            s.truncate(r.below(s.len() as u64 + 1) as usize);
        } else if !s.is_empty() {
            let near = if r.below(2) == 0 { 60 } else { s.len() };
            let at = r.below(near.min(s.len()) as u64) as usize;
            s[at] = r.next() as u8;
        }
        if s.is_empty() {
            break;
        }
    }
}

#[test]
fn same_as_the_plain_coders() {
    let mut r = Rng(20_274_202);
    for round in 0..900 {
        let len = match round % 6 {
            0 => r.below(70),
            1 => r.below(600),
            2 => 4000 + r.below(300),
            3 => r.below(20_000),
            _ => 31 + r.below(5000),
        } as usize;
        let d = input(&mut r, len);
        both::<4>(
            &mut r,
            &d,
            0,
            rans_nx16::compress_o0,
            rans_nx16::uncompress_o0,
        );
        both::<4>(
            &mut r,
            &d,
            1,
            rans_nx16::compress_o1,
            rans_nx16::uncompress_o1,
        );
        both::<32>(
            &mut r,
            &d,
            0,
            rans32x16::compress_o0,
            rans32x16::uncompress_o0,
        );
        both::<32>(
            &mut r,
            &d,
            1,
            rans32x16::compress_o1,
            rans32x16::uncompress_o1,
        );
    }
    // large enough for the 12-bit tables and the 4-way decoder's other table
    for _ in 0..6 {
        let d = input(&mut r, 300_000);
        both::<4>(
            &mut r,
            &d,
            1,
            rans_nx16::compress_o1,
            rans_nx16::uncompress_o1,
        );
        both::<32>(
            &mut r,
            &d,
            1,
            rans32x16::compress_o1,
            rans32x16::uncompress_o1,
        );
    }
}

/// The quotient by multiplication is the one of the plain encoder's reciprocal, at the
/// states where they could part: around the multiples of the frequency and at the ends.
#[test]
fn quotients_at_the_edges() {
    for bits in [TF_SHIFT_O1_FAST, TF_SHIFT] {
        let full = 1u32 << bits;
        for f in 1..=full {
            let s = sym(0, f, bits);
            let p = rans_nx16::enc_sym(0, f, bits);
            let top = u64::from(L16 >> bits << 16) * u64::from(f);
            for x in [
                u64::from(L16),
                u64::from(L16) + 1,
                top - 1,
                top,
                top + 1,
                (top / u64::from(f) - 1) * u64::from(f),
                (top / u64::from(f) - 1) * u64::from(f) - 1,
                (1 << 31) - 1,
                (1 << 31) - u64::from(f),
            ] {
                let x = x.clamp(u64::from(L16), (1 << 31) - 1) as u32;
                let mut win = [[0u8; 2]; 4];
                let mut k = 4;
                let got = put(x, &s, &mut win, &mut k);
                let mut buf = [0u8; 8];
                let (mut want, mut ptr) = (x, 8usize);
                rans_nx16::put(&mut want, &mut buf, &mut ptr, &p).unwrap();
                assert_eq!((got, k * 2), (want, ptr), "x {x} f {f}");
            }
        }
    }
}

/// Orders that are said to write the same bytes do.
#[test]
fn dropped_forms_write_the_same() {
    use super::super::flags::SIMD_AUTO;
    let mut r = Rng(20_274_208);
    let mut dropped = 0;
    for round in 0..400 {
        let len = [40, 3000, 60_000][round % 3];
        let len = 1 + r.below(len) as usize;
        let d = input(&mut r, len);
        let mut facts = rans_nx16::Facts::default();
        for order in [1, 64, 9, 65, 128, 129, 192, 193] {
            let other = rans_nx16::same_as_order(&d, order, &mut facts);
            if other != order {
                dropped += 1;
                let a = rans_nx16::rans_compress_4x16(&d, order | SIMD_AUTO);
                let b = rans_nx16::rans_compress_4x16(&d, other | SIMD_AUTO);
                assert_eq!(a, b, "orders {order} and {other} of {} bytes", d.len());
            }
        }
    }
    assert!(dropped > 200);
}
