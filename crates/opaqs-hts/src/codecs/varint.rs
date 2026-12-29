//! `varint.h` (htscodecs): the big-endian 7-bit variable-length integers of the Nx16 and
//! arith stream headers. Buffers are C buffers: `buf` is the whole allocation, `cp` the
//! write or read position and `endp` the end C passes (`None` for NULL).

use super::{OOB_READ, OOB_WRITE, R};

/// `var_put_u32_safe` (varint.h 179-203).
fn put_u32_safe(buf: &mut [u8], cp: usize, endp: Option<usize>, i: u32) -> R<usize> {
    let mut s = 0u32;
    let mut x = i;
    loop {
        s += 7;
        x >>= 7;
        if x == 0 {
            break;
        }
    }
    if let Some(e) = endp {
        // (endp-cp)*7 < s, in ptrdiff_t
        if (e as i64 - cp as i64) * 7 < i64::from(s) {
            return Ok(0);
        }
    }
    let mut p = cp;
    for _ in 0..5 {
        s -= 7;
        let b = ((i >> s) & 0x7f) as u8 + if s != 0 { 128 } else { 0 };
        *buf.get_mut(p).ok_or(OOB_WRITE)? = b;
        p += 1;
        if s == 0 {
            break;
        }
    }
    Ok(p - cp)
}

/// `var_put_u32` (varint.h 205-237): bytes written, 0 when `endp` leaves too little room.
pub fn var_put_u32(buf: &mut [u8], cp: usize, endp: Option<usize>, i: u32) -> R<usize> {
    if let Some(e) = endp
        && (e as i64 - cp as i64) < 5
    {
        return put_u32_safe(buf, cp, endp, i);
    }
    let n = if i < 1 << 7 {
        1
    } else if i < 1 << 14 {
        2
    } else if i < 1 << 21 {
        3
    } else if i < 1 << 28 {
        4
    } else {
        5
    };
    let out = buf.get_mut(cp..cp + n).ok_or(OOB_WRITE)?;
    for (k, b) in out.iter_mut().enumerate() {
        let shift = 7 * (n - 1 - k);
        // the top group of a 5-byte value keeps i>>28 & 0x7f, which is i>>28
        let v = ((i >> shift) & 0x7f) as u8;
        *b = if k + 1 < n { v | 128 } else { v };
    }
    Ok(n)
}

/// `var_get_u32` (varint.h 266-306): `(value, bytes read)`; `(0, 0)` at `endp`.
pub fn var_get_u32(buf: &[u8], cp: usize, endp: Option<usize>) -> R<(u32, usize)> {
    let mut j = 0u32;
    let mut p = cp;
    let fast = match endp {
        None => true,
        Some(e) => e as i64 - cp as i64 >= 6,
    };
    if fast {
        let mut n = 5;
        loop {
            let c = *buf.get(p).ok_or(OOB_READ)?;
            p += 1;
            j = (j << 7) | u32::from(c & 0x7f);
            if c & 0x80 == 0 {
                break;
            }
            let go = n > 0;
            n -= 1;
            if !go {
                break;
            }
        }
    } else {
        let e = endp.unwrap_or(0);
        if p >= e {
            return Ok((0, 0));
        }
        let c0 = *buf.get(p).ok_or(OOB_READ)?;
        if c0 < 128 {
            return Ok((u32::from(c0), 1));
        }
        loop {
            let c = *buf.get(p).ok_or(OOB_READ)?;
            p += 1;
            j = (j << 7) | u32::from(c & 0x7f);
            if c & 0x80 == 0 || p >= e {
                break;
            }
        }
    }
    Ok((j, p - cp))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_widths() {
        for (v, n) in [
            (0u32, 1),
            (127, 1),
            (128, 2),
            (16383, 2),
            (16384, 3),
            (1 << 21, 4),
        ] {
            let mut b = [0u8; 8];
            assert_eq!(var_put_u32(&mut b, 0, None, v).unwrap(), n);
            assert_eq!(var_get_u32(&b, 0, None).unwrap(), (v, n));
        }
        let mut b = [0u8; 8];
        assert_eq!(var_put_u32(&mut b, 0, None, u32::MAX).unwrap(), 5);
        assert_eq!(&b[..5], &[0x8f, 0xff, 0xff, 0xff, 0x7f]);
        assert_eq!(var_get_u32(&b, 0, Some(5)).unwrap(), (u32::MAX, 5));
        // the safe writer refuses when the room is too small
        let mut c = [0u8; 2];
        assert_eq!(var_put_u32(&mut c, 0, Some(2), 1 << 14).unwrap(), 0);
        assert_eq!(var_put_u32(&mut c, 0, Some(2), 300).unwrap(), 2);
        // reading at the end gives 0 bytes; a truncated value stops at the end
        assert_eq!(var_get_u32(&c, 2, Some(2)).unwrap(), (0, 0));
        assert_eq!(var_get_u32(&[0x81], 0, Some(1)).unwrap(), (1, 1));
        // the fast reader takes at most 6 bytes and wraps
        let all = [0xffu8; 8];
        assert_eq!(var_get_u32(&all, 0, None).unwrap().1, 6);
        assert!(var_get_u32(&all[..3], 0, None).is_err());
    }
}
