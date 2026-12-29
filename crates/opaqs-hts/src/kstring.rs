//! Number formatting exactly as htslib's `kstring.c` and C `printf` produce it.
//!
//! `kputw`/`kputuw`/`kputll` are plain decimal; `kputd` is a port of htslib's own fast float
//! printer (which differs from both `%g` and Rust's `Display`); `put_g` is C `printf("%g")`
//! (precision 6) as glibc prints it, used where htslib calls `ksprintf("%g")`.

/// `kputw`: a C `int` in decimal.
pub fn kputw(x: i32, s: &mut Vec<u8>) {
    kputll(i64::from(x), s);
}

/// `kputuw`: a C `unsigned int` in decimal.
pub fn kputuw(x: u32, s: &mut Vec<u8>) {
    put_u64(u64::from(x), s);
}

/// `kputll`: a C `long long` in decimal.
pub fn kputll(x: i64, s: &mut Vec<u8>) {
    if x < 0 {
        s.push(b'-');
    }
    put_u64(x.unsigned_abs(), s);
}

/// "00" to "99" (`kputuw_dig2r`).
pub(crate) static DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

/// An unsigned 64-bit value in decimal, two digits at a time.
pub fn put_u64(x: u64, s: &mut Vec<u8>) {
    if x < 10 {
        s.push(b'0' + x as u8);
        return;
    }
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    let mut put2 = |r: usize| {
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGIT_PAIRS[r]);
    };
    let mut big = x;
    while big > u64::from(u32::MAX) {
        put2((big % 100) as usize);
        big /= 100;
    }
    let mut x = big as u32;
    while x >= 100 {
        put2((x % 100) as usize);
        x /= 100;
    }
    put2(x as usize);
    // a leading zero of the last pair
    i += usize::from(x < 10);
    s.extend_from_slice(&buf[i..]);
}

/// Port of htslib `kputd` (kstring.c): 6 significant digits for 0.0001 <= |d| <= 999999,
/// C `%g` outside that range (and for NaN / infinity).
pub fn kputd(d: f64, s: &mut Vec<u8>) {
    let mut d = d;
    if d == 0.0 {
        if d.is_sign_negative() {
            s.extend_from_slice(b"-0");
        } else {
            s.push(b'0');
        }
        return;
    }
    if d < 0.0 {
        s.push(b'-');
        d = -d;
    }
    // `!(d >= 0.0001 && d <= 999999)` is also true for NaN
    if !((0.0001..=999_999.0).contains(&d)) {
        put_g(d, s);
        return;
    }

    let mut buf = [0u8; 21];
    let mut cp: usize = 20;
    // rint() in the default rounding mode = round half to even
    let i_f;
    if d < 0.001 {
        i_f = (d * 1_000_000_000.0).round_ties_even();
        cp -= 1;
    } else if d < 0.01 {
        i_f = (d * 100_000_000.0).round_ties_even();
        cp -= 2;
    } else if d < 0.1 {
        i_f = (d * 10_000_000.0).round_ties_even();
        cp -= 3;
    } else if d < 1.0 {
        i_f = (d * 1_000_000.0).round_ties_even();
        cp -= 4;
    } else if d < 10.0 {
        i_f = (d * 100_000.0).round_ties_even();
        cp -= 5;
    } else if d < 100.0 {
        i_f = (d * 10_000.0).round_ties_even();
        cp -= 6;
    } else if d < 1000.0 {
        i_f = (d * 1000.0).round_ties_even();
        cp -= 7;
    } else if d < 10000.0 {
        i_f = (d * 100.0).round_ties_even();
        cp -= 8;
    } else if d < 100_000.0 {
        i_f = (d * 10.0).round_ties_even();
        cp -= 9;
    } else {
        i_f = d.round_ties_even();
        cp -= 10;
    }
    // the value is at most 1,000,000 here, so the conversion is exact
    let mut i = i_f as u32;
    let pair = |v: u32| -> [u8; 2] { [b'0' + (v / 10) as u8, b'0' + (v % 10) as u8] };
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&pair(i % 100));
    i /= 100;
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&pair(i % 100));
    i /= 100;
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&pair(i % 100));
    // except when it rounds up (d = 0.009999999 is i = 1000000)
    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }

    let mut p = 20 - cp;
    let mut ep;
    if p <= 10 {
        // d < 1: add leading zeros and "0."
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        // move the integer digits down one place and put the point after them
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }
    // cull trailing zeros
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }
    s.extend_from_slice(&buf[cp..ep]);
}

/// C `printf("%g", d)` as glibc prints it (precision 6).
pub fn put_g(d: f64, s: &mut Vec<u8>) {
    put_g_prec(d, 6, s);
}

/// C `printf("%.<prec>g", d)` as glibc prints it.
pub fn put_g_prec(d: f64, prec: usize, s: &mut Vec<u8>) {
    if d.is_nan() {
        s.extend_from_slice(if d.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
        return;
    }
    if d.is_sign_negative() {
        s.push(b'-');
    }
    let a = d.abs();
    if a.is_infinite() {
        s.extend_from_slice(b"inf");
        return;
    }
    let p = if prec == 0 { 1 } else { prec };
    // exponent X of the %e conversion at precision P-1 (after its rounding)
    let x: i64 = if a == 0.0 {
        0
    } else {
        let e = format!("{:.*e}", p - 1, a);
        let pos = e.find('e').unwrap_or(e.len());
        e[pos + 1..].parse::<i64>().unwrap_or(0)
    };
    let p_i = p as i64;
    let mut body: Vec<u8> = if p_i > x && x >= -4 {
        format!("{:.*}", (p_i - 1 - x) as usize, a).into_bytes()
    } else {
        let e = format!("{:.*e}", p - 1, a);
        let pos = e.find('e').unwrap_or(e.len());
        let mut v = e.as_bytes()[..pos].to_vec();
        strip_fraction_zeros(&mut v);
        v.push(b'e');
        v.push(if x < 0 { b'-' } else { b'+' });
        let ax = x.unsigned_abs();
        if ax < 10 {
            v.push(b'0');
        }
        put_u64(ax, &mut v);
        s.extend_from_slice(&v);
        return;
    };
    strip_fraction_zeros(&mut body);
    s.extend_from_slice(&body);
}

/// `%g` without `#`: trailing zeros of the fraction go, and the point when nothing follows it.
fn strip_fraction_zeros(v: &mut Vec<u8>) {
    if v.contains(&b'.') {
        while v.last() == Some(&b'0') {
            v.pop();
        }
        if v.last() == Some(&b'.') {
            v.pop();
        }
    }
}

/// C `printf("%.<prec>f", d)` for finite values, as glibc prints it (exact, ties to even).
pub fn put_f(d: f64, prec: usize, s: &mut Vec<u8>) {
    if d.is_nan() {
        s.extend_from_slice(if d.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
        return;
    }
    if d.is_infinite() {
        s.extend_from_slice(if d < 0.0 { b"-inf" } else { b"inf" });
        return;
    }
    s.extend_from_slice(format!("{d:.prec$}").as_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(x: f64) -> String {
        let mut s = Vec::new();
        kputd(x, &mut s);
        String::from_utf8(s).expect("ascii")
    }
    fn g(x: f64) -> String {
        let mut s = Vec::new();
        put_g(x, &mut s);
        String::from_utf8(s).expect("ascii")
    }

    #[test]
    fn kputd_matches_htslib() {
        // values worked through by hand from kstring.c
        assert_eq!(d(0.5), "0.5");
        assert_eq!(d(1.5), "1.5");
        assert_eq!(d(123.0), "123");
        assert_eq!(d(0.000_123_456), "0.000123456");
        assert_eq!(d(0.009_999_999_9), "0.01");
        assert_eq!(d(9.999_999), "10");
        assert_eq!(d(-2.25), "-2.25");
        assert_eq!(d(0.0), "0");
        assert_eq!(d(-0.0), "-0");
        assert_eq!(d(1e-5), "1e-05");
        assert_eq!(d(1e7), "1e+07");
        assert_eq!(d(f64::INFINITY), "inf");
        assert_eq!(d(f64::NEG_INFINITY), "-inf");
        assert_eq!(d(f64::NAN), "nan");
        assert_eq!(d(999_999.0), "999999");
        // rint() rounds ties to even
        assert_eq!(d(100_000.5), "100000");
        assert_eq!(d(100_001.5), "100002");
        assert_eq!(d(4.567_891_234), "4.56789");
        assert_eq!(d(f64::from(0.1f32)), "0.1");
    }

    #[test]
    fn g_matches_glibc() {
        assert_eq!(g(0.0), "0");
        assert_eq!(g(100_000.0), "100000");
        assert_eq!(g(1_000_000.0), "1e+06");
        assert_eq!(g(0.0001), "0.0001");
        assert_eq!(g(0.000_01), "1e-05");
        assert_eq!(g(123_456_789.0), "1.23457e+08");
        assert_eq!(g(1.5e-300), "1.5e-300");
        assert_eq!(g(f64::from(2.5f32)), "2.5");
        assert_eq!(g(999_999.5), "1e+06");
        assert_eq!(g(-1.0), "-1");
    }

    #[test]
    fn fixed_point_rounds_ties_to_even_like_glibc() {
        let f = |x: f64| {
            let mut s = Vec::new();
            put_f(x, 2, &mut s);
            String::from_utf8(s).expect("ascii")
        };
        assert_eq!(f(0.125), "0.12");
        assert_eq!(f(0.375), "0.38");
        assert_eq!(f(100.0), "100.00");
        assert_eq!(f(66.666_666_666), "66.67");
    }

    #[test]
    fn integers() {
        let mut s = Vec::new();
        kputw(i32::MIN, &mut s);
        s.push(b' ');
        kputuw(u32::MAX, &mut s);
        s.push(b' ');
        kputll(i64::MIN, &mut s);
        assert_eq!(s, b"-2147483648 4294967295 -9223372036854775808");
    }
}
