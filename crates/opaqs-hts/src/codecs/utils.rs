//! The histogram helpers of `utils.h` (htscodecs) that change bytes, plus `fast_log`.
//! The unrolled C loops are plain counts; only their sums are ported.

/// `hist8` (utils.h 145-203): the order-0 byte counts.
pub(crate) fn hist8(input: &[u8]) -> [u32; 256] {
    let mut f = [0u32; 256];
    let mut rest = input;
    if input.len() >= 512 {
        let eights;
        (eights, rest) = input.as_chunks::<8>();
        // neighbours are often alike: they count in different tables
        let mut t = [[0u32; 256]; 4];
        for e in eights {
            let w = u64::from_le_bytes(*e);
            for k in 0..4 {
                t[k][(w >> (16 * k)) as usize & 255] += 1;
                t[k][(w >> (16 * k + 8)) as usize & 255] += 1;
            }
        }
        for (i, v) in f.iter_mut().enumerate() {
            *v = t[0][i] + t[1][i] + t[2][i] + t[3][i];
        }
    }
    for &b in rest {
        f[usize::from(b)] += 1;
    }
    f
}

/// `hist1_4` (utils.h 279-363): `f[prev][cur]` with the first byte in context 0, and
/// `t[c]` = the row sum of `c` plus one for the context of the last byte (context 0 when
/// the input is empty).
pub(crate) fn hist1_4(input: &[u8], f: &mut [[u32; 256]; 256], t: &mut [u32; 256]) {
    let mut l = 0usize;
    for &c in input {
        f[l][usize::from(c)] += 1;
        l = usize::from(c);
    }
    t[l] += 1;
    for i in 0..256 {
        // int tt += uint32: the sum wraps like C's for inputs below 2^31
        let tt = f[i].iter().fold(0u32, |a, &v| a.wrapping_add(v));
        t[i] = t[i].wrapping_add(tt);
    }
}

/// `fast_log` (utils.h 69-72): a crude log2 from the bits of a double.
pub(crate) fn fast_log(a: f64) -> f64 {
    let x = a.to_bits() as i64;
    (x - 4_606_921_278_410_026_770) as f64 * 1.539_095_918_623_324e-16
}

/// Where `b` first is in `h` (`memchr`).
#[inline]
pub(crate) fn find_byte(h: &[u8], b: u8) -> Option<usize> {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let want = ONES * u64::from(b);
    let (chunks, rest) = h.as_chunks::<8>();
    for (i, c) in chunks.iter().enumerate() {
        // the lowest marked byte is the first zero of `x`; a mark above it may be false
        let x = u64::from_le_bytes(*c) ^ want;
        let m = x.wrapping_sub(ONES) & !x & (ONES << 7);
        if m != 0 {
            return Some(i * 8 + (m.trailing_zeros() / 8) as usize);
        }
    }
    let at = chunks.len() * 8;
    rest.iter().position(|&x| x == b).map(|i| at + i)
}

/// The decimal digits of `i` to the end of `v`.
#[inline]
pub(crate) fn push_decimal(v: &mut Vec<u8>, i: u32) {
    if i < 10 {
        v.push(b'0' + i as u8);
        return;
    }
    let mut b = [0u8; 10];
    let mut k = b.len();
    let mut i = i;
    while i != 0 {
        k -= 1;
        b[k] = b'0' + (i % 10) as u8;
        i /= 10;
    }
    v.extend_from_slice(&b[k..]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn find_byte_is_position() {
        let mut h: Vec<u8> = (0..70).map(|i| (i % 5 + 1) as u8).collect();
        for n in 0..=h.len() {
            for b in 0..7 {
                assert_eq!(find_byte(&h[..n], b), h[..n].iter().position(|&x| x == b));
            }
        }
        for at in 0..70 {
            h[at] = 200;
            for n in 0..=70 {
                assert_eq!(find_byte(&h[..n], 200), (n > at).then_some(at));
            }
            h[at] = 1;
        }
    }

    #[test]
    fn push_decimal_is_to_string() {
        for i in (0..2000).chain([9999, 10_000, 1 << 31, u32::MAX]) {
            let mut v = b"x".to_vec();
            push_decimal(&mut v, i);
            assert_eq!(v, format!("x{i}").into_bytes());
        }
    }
}
