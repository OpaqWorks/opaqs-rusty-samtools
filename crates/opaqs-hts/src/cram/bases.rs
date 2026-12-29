//! Loops over the bases of a read for the CRAM writer.

use crate::codecs::utils::find_byte;
use crate::record::SEQ_NT16_STR;

/// The two letters of each packed byte.
static TWO: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [SEQ_NT16_STR[i >> 4], SEQ_NT16_STR[i & 15]];
        i += 1;
    }
    t
};

/// The letters of the bases `from..from + out.len()` of a packed sequence (`nibble2base`);
/// false when `packed` ends before them.
pub(super) fn unpack(packed: &[u8], from: usize, out: &mut [u8]) -> bool {
    let last = from + out.len();
    if last.div_ceil(2) > packed.len() {
        return false;
    }
    let mut packed = &packed[from / 2..];
    let (first, out) = out.split_at_mut((from % 2).min(out.len()));
    if let [o] = first {
        *o = TWO[usize::from(packed[0])][1];
        packed = &packed[1..];
    }
    let (pairs, one) = out.as_chunks_mut::<2>();
    for (o, &p) in pairs.iter_mut().zip(packed) {
        *o = TWO[usize::from(p)];
    }
    if let [o] = one {
        *o = TWO[usize::from(packed[pairs.len()])][0];
    }
    true
}

/// How many bases from the first on are the same in both; `n_too`: an `N` ends the count as
/// well.
#[inline]
pub(super) fn same_bases(a: &[u8], b: &[u8], n_too: bool) -> usize {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut same = n;
    let (x, y) = (a.as_chunks::<8>().0, b.as_chunks::<8>().0);
    let whole = x.len() * 8;
    let mut at = None;
    for (i, (x, y)) in x.iter().zip(y).enumerate() {
        let d = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if d != 0 {
            at = Some(i * 8 + (d.trailing_zeros() / 8) as usize);
            break;
        }
    }
    match at {
        Some(i) => same = i,
        None => {
            if let Some(i) = (whole..n).find(|&i| a[i] != b[i]) {
                same = i;
            }
        }
    }
    if n_too {
        find_byte(&a[..same], b'N').unwrap_or(same)
    } else {
        same
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unpack_is_nibble2base() {
        let packed: Vec<u8> = (0..60).map(|i| (i * 37 + 11) as u8).collect();
        let base = |i: usize| {
            let b = packed[i / 2];
            SEQ_NT16_STR[usize::from(if i.is_multiple_of(2) { b >> 4 } else { b & 15 })]
        };
        for from in 0..20 {
            for n in 0..=100 {
                let mut out = vec![0u8; n];
                assert!(unpack(&packed, from, &mut out));
                let want: Vec<u8> = (from..from + n).map(base).collect();
                assert_eq!(out, want);
            }
        }
        assert!(unpack(&packed, 119, &mut [0u8; 1]));
        assert!(!unpack(&packed, 119, &mut [0u8; 2]));
        assert!(unpack(&packed, 120, &mut []));
    }

    #[test]
    fn same_bases_is_a_plain_count() {
        let mut x = 0x2027_4204u64;
        for _ in 0..20_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let n = (x >> 40) as usize % 40;
            let a: Vec<u8> = (0..n)
                .map(|i| {
                    if (x >> i).is_multiple_of(64) {
                        b'N'
                    } else {
                        b"ACGT"[i % 4]
                    }
                })
                .collect();
            let mut b = a.clone();
            b.resize(n + (x >> 50) as usize % 3, b'A');
            if n > 0 && x & 1 == 0 {
                b[(x >> 20) as usize % n] = b"NC"[(x >> 30) as usize % 2];
            }
            for n_too in [false, true] {
                let want = a
                    .iter()
                    .zip(&b)
                    .take_while(|(a, b)| a == b && !(n_too && **a == b'N'))
                    .count();
                assert_eq!(same_bases(&a, &b, n_too), want);
            }
        }
    }
}
