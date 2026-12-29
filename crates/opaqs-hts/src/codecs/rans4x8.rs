//! `rANS_static.c` with `rANS_byte.h` (htscodecs 1.6.7): the 4-way byte rANS of CRAM 3.0,
//! orders 0 and 1.
//!
//! The encoder writes the table forward from byte 9 and the rANS words backward from the
//! end of a buffer of C's size, then moves them down, as C does. `RansEncPutSymbol`'s
//! unconditional `ptr[-1]` store is a byte below the live data that the next store or
//! the flush always overwrites, so only its bound is checked. The decoder's unchecked
//! `RansDecRenorm` runs only while 8 bytes are left, where it reads what
//! `RansDecRenormSafe` reads, so the safe form is used throughout.

use super::utils::{hist1_4, hist8};
use super::{CodecError, OOB_WRITE, R, le32, len32, table256, zeroed};

const TF_SHIFT: u32 = 12;
const TOTFREQ: i32 = 1 << TF_SHIFT;
const MASK: u32 = (1 << TF_SHIFT) - 1;
const RANS_BYTE_L: u32 = 1 << 23;

const FAIL: CodecError = CodecError::Failed("malformed rANS 4x8 stream");

/// `RansEncSymbol` (rANS_byte.h 176-181).
#[derive(Clone, Copy, Default)]
struct EncSym {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    cmpl_freq: u16,
    rcp_shift: u16,
}

/// `RansEncSymbolInit` (rANS_byte.h 197-268), scale bits 12.
fn enc_sym(start: u32, freq: u32) -> EncSym {
    let mut s = EncSym {
        x_max: ((RANS_BYTE_L >> TF_SHIFT) << 8).wrapping_mul(freq),
        cmpl_freq: (1u32 << TF_SHIFT).wrapping_sub(freq) as u16,
        ..EncSym::default()
    };
    if freq < 2 {
        s.rcp_freq = !0;
        s.rcp_shift = 0;
        s.bias = start + (1 << TF_SHIFT) - 1;
    } else {
        let mut shift = 0u32;
        while freq > (1u32 << shift) {
            shift += 1;
        }
        s.rcp_freq = (((1u64 << (shift + 31)) + u64::from(freq) - 1) / u64::from(freq)) as u32;
        s.rcp_shift = (shift - 1) as u16;
        s.bias = start;
    }
    s.rcp_shift += 32;
    s
}

/// `RansEncPutSymbol` (rANS_byte.h 283-318).
#[inline]
fn put(x: &mut u32, buf: &mut [u8], ptr: &mut usize, s: &EncSym) -> R<()> {
    let mut v = *x;
    // C stores ptr[-1] whether or not it renormalises
    if *ptr == 0 {
        return Err(OOB_WRITE);
    }
    if v >= s.x_max {
        *ptr -= 1;
        buf[*ptr] = v as u8;
        v >>= 8;
    }
    if v >= s.x_max {
        if *ptr == 0 {
            return Err(OOB_WRITE);
        }
        *ptr -= 1;
        buf[*ptr] = v as u8;
        v >>= 8;
    }
    let q = ((u64::from(v) * u64::from(s.rcp_freq)) >> s.rcp_shift) as u32;
    *x = q
        .wrapping_mul(u32::from(s.cmpl_freq))
        .wrapping_add(v)
        .wrapping_add(s.bias);
    Ok(())
}

/// `RansEncFlush` (rANS_byte.h 109-121).
fn flush(x: u32, buf: &mut [u8], ptr: &mut usize) -> R<()> {
    if *ptr < 4 {
        return Err(OOB_WRITE);
    }
    *ptr -= 4;
    buf[*ptr..*ptr + 4].copy_from_slice(&x.to_le_bytes());
    Ok(())
}

/// The `malloc` of both encoders: `1.05*in_size + 257*257*3 + 9` bytes, which is also
/// `(uint32_t)(1.05*in_size) + 257*257*3 + 9` (the fraction is a multiple of 1/20).
fn enc_buf_size(in_size: u32) -> usize {
    (1.05 * f64::from(in_size)) as u32 as usize + 257 * 257 * 3 + 9
}

/// Writes one frequency as 1 or 2 bytes.
fn put_freq(buf: &mut [u8], cp: &mut usize, f: i32) {
    if f < 128 {
        buf[*cp] = f as u8;
        *cp += 1;
    } else {
        buf[*cp] = (128 | (f >> 8)) as u8;
        buf[*cp + 1] = (f & 0xff) as u8;
        *cp += 2;
    }
}

/// The 9-byte header and the move of the rANS bytes down to the table's end.
fn finish(mut buf: Vec<u8>, order: u8, tab_size: usize, ptr: usize, in_size: u32) -> R<Vec<u8>> {
    let out_end = buf.len();
    if ptr < tab_size {
        // the rANS bytes reached the table: C's memmove would write past the buffer
        return Err(OOB_WRITE);
    }
    let out_size = (out_end - ptr + tab_size) as u32;
    buf[0] = order;
    buf[1..5].copy_from_slice(&out_size.wrapping_sub(9).to_le_bytes());
    buf[5..9].copy_from_slice(&in_size.to_le_bytes());
    buf.copy_within(ptr..out_end, tab_size);
    buf.truncate(out_size as usize);
    Ok(buf)
}

/// `rans_compress_O0` (rANS_static.c 71-214).
fn compress_o0(input: &[u8]) -> R<Vec<u8>> {
    let in_size = len32(input)?;
    let mut buf = vec![0u8; enc_buf_size(in_size)];
    let out_end = buf.len();
    let h = hist8(input);
    let mut f = [0i32; 256];
    for (d, &s) in f.iter_mut().zip(&h) {
        *d = s as i32;
    }
    let n = u64::from(in_size);
    let mut tr: u64 = match (1u32 << 30).checked_div(in_size) {
        Some(q) => ((TOTFREQ as u64) << 31) / n + u64::from(q),
        None => 0,
    };
    // normalise_harder: (rANS_static.c 98-121)
    loop {
        let (mut fsum, mut m, mut big) = (0i32, 0i32, 0usize);
        for (j, fj) in f.iter_mut().enumerate() {
            if *fj == 0 {
                continue;
            }
            if m < *fj {
                m = *fj;
                big = j;
            }
            *fj = ((*fj as u64).wrapping_mul(tr) >> 31) as i32;
            if *fj == 0 {
                *fj = 1;
            }
            fsum += *fj;
        }
        fsum += 1;
        if fsum < TOTFREQ {
            f[big] += TOTFREQ - fsum;
            break;
        } else if fsum - TOTFREQ > f[big] / 2 {
            tr = 2_104_533_975; // equiv to *0.98
        } else {
            f[big] -= fsum - TOTFREQ;
            break;
        }
    }
    let mut syms = [EncSym::default(); 256];
    let mut cp = 9usize;
    let (mut x, mut rle) = (0u32, 0i32);
    for j in 0..256usize {
        if f[j] == 0 {
            continue;
        }
        if rle != 0 {
            rle -= 1;
        } else {
            buf[cp] = j as u8;
            cp += 1;
            if j != 0 && f[j - 1] != 0 {
                let mut r = j + 1;
                while r < 256 && f[r] != 0 {
                    r += 1;
                }
                rle = (r - (j + 1)) as i32;
                buf[cp] = rle as u8;
                cp += 1;
            }
        }
        put_freq(&mut buf, &mut cp, f[j]);
        syms[j] = enc_sym(x, f[j] as u32);
        x += f[j] as u32;
    }
    buf[cp] = 0;
    cp += 1;
    let tab_size = cp;

    let mut r = [RANS_BYTE_L; 4];
    let mut ptr = out_end;
    let n = input.len();
    let rem = n & 3;
    for k in (0..rem).rev() {
        put(
            &mut r[k],
            &mut buf,
            &mut ptr,
            &syms[usize::from(input[n - (rem - k)])],
        )?;
    }
    let mut i = n & !3;
    while i > 0 {
        for k in (0..4).rev() {
            put(
                &mut r[k],
                &mut buf,
                &mut ptr,
                &syms[usize::from(input[i - 4 + k])],
            )?;
        }
        i -= 4;
    }
    for k in (0..4).rev() {
        flush(r[k], &mut buf, &mut ptr)?;
    }
    finish(buf, 0, tab_size, ptr, in_size)
}

/// `rans_compress_O1` (rANS_static.c 387-596).
fn compress_o1(input: &[u8]) -> R<Vec<u8>> {
    let in_size = len32(input)?;
    if in_size < 4 {
        return compress_o0(input);
    }
    let mut hf = table256(0u32);
    let mut ht = [0u32; 256];
    hist1_4(input, &mut hf, &mut ht);
    let mut f: Box<[[i32; 256]; 256]> = table256(0i32);
    let mut t = [0i32; 256];
    for i in 0..256 {
        for j in 0..256 {
            f[i][j] = hf[i][j] as i32;
        }
        t[i] = ht[i] as i32;
    }
    let n = input.len();
    let isz4 = n >> 2;
    f[0][usize::from(input[isz4])] += 1;
    f[0][usize::from(input[2 * isz4])] += 1;
    f[0][usize::from(input[3 * isz4])] += 1;
    t[0] += 3;

    let mut buf = vec![0u8; enc_buf_size(in_size)];
    let out_end = buf.len();
    let mut syms: Box<[[EncSym; 256]; 256]> = table256(EncSym::default());
    let mut cp = 9usize;
    let mut rle_i = 0usize;
    for i in 0..256usize {
        if t[i] == 0 {
            continue;
        }
        let mut p = f64::from(TOTFREQ) / f64::from(t[i]);
        let row = &mut f[i];
        // normalise_harder: (rANS_static.c 432-458)
        loop {
            let (mut t2, mut m, mut big) = (0i32, 0i32, 0usize);
            for (j, fj) in row.iter_mut().enumerate() {
                if *fj == 0 {
                    continue;
                }
                if m < *fj {
                    m = *fj;
                    big = j;
                }
                // F *= p: the double product truncated to int
                *fj = (f64::from(*fj) * p) as i32;
                if *fj == 0 {
                    *fj = 1;
                }
                t2 += *fj;
            }
            t2 += 1;
            if t2 < TOTFREQ {
                row[big] += TOTFREQ - t2;
                break;
            } else if t2 - TOTFREQ >= row[big] / 2 {
                p = 0.98;
            } else {
                row[big] -= t2 - TOTFREQ;
                break;
            }
        }
        if rle_i != 0 {
            rle_i -= 1;
        } else {
            buf[cp] = i as u8;
            cp += 1;
            if i != 0 && t[i - 1] != 0 {
                let mut r = i + 1;
                while r < 256 && t[r] != 0 {
                    r += 1;
                }
                rle_i = r - (i + 1);
                buf[cp] = rle_i as u8;
                cp += 1;
            }
        }
        let (mut x, mut rle_j) = (0u32, 0usize);
        for j in 0..256usize {
            let fj = row[j];
            if fj == 0 {
                continue;
            }
            if rle_j != 0 {
                rle_j -= 1;
            } else {
                buf[cp] = j as u8;
                cp += 1;
                if j != 0 && row[j - 1] != 0 {
                    let mut r = j + 1;
                    while r < 256 && row[r] != 0 {
                        r += 1;
                    }
                    rle_j = r - (j + 1);
                    buf[cp] = rle_j as u8;
                    cp += 1;
                }
            }
            put_freq(&mut buf, &mut cp, fj);
            syms[i][j] = enc_sym(x, fj as u32);
            x += fj as u32;
        }
        buf[cp] = 0;
        cp += 1;
    }
    buf[cp] = 0;
    cp += 1;
    let tab_size = cp;

    let mut r = [RANS_BYTE_L; 4];
    let mut ptr = out_end;
    // i0..i3 = k*isz4-2 (rANS_static.c 507-520), as signed ints
    let isz4 = isz4 as i64;
    let mut ii = [isz4 - 2, 2 * isz4 - 2, 3 * isz4 - 2, 4 * isz4 - 2];
    let mut l = [0u8; 4];
    for k in 0..3 {
        l[k] = input[(ii[k] + 1) as usize];
    }
    l[3] = input[n - 1];
    let mut i3 = n as i64 - 2;
    while i3 > 4 * isz4 - 2 {
        let c3 = input[i3 as usize];
        put(
            &mut r[3],
            &mut buf,
            &mut ptr,
            &syms[usize::from(c3)][usize::from(l[3])],
        )?;
        l[3] = c3;
        i3 -= 1;
    }
    ii[3] = i3;
    while ii[0] >= 0 {
        let c = [
            input[ii[0] as usize],
            input[ii[1] as usize],
            input[ii[2] as usize],
            input[ii[3] as usize],
        ];
        for k in (0..4).rev() {
            put(
                &mut r[k],
                &mut buf,
                &mut ptr,
                &syms[usize::from(c[k])][usize::from(l[k])],
            )?;
        }
        l = c;
        for v in &mut ii {
            *v -= 1;
        }
    }
    for k in (0..4).rev() {
        put(&mut r[k], &mut buf, &mut ptr, &syms[0][usize::from(l[k])])?;
    }
    for k in (0..4).rev() {
        flush(r[k], &mut buf, &mut ptr)?;
    }
    finish(buf, 1, tab_size, ptr, in_size)
}

/// `RansDecRenormSafe` (rANS_byte.h 544-554).
#[inline]
fn renorm(x: &mut u32, input: &[u8], cp: &mut usize) {
    let end = input.len();
    if *x >= RANS_BYTE_L || *cp >= end {
        return;
    }
    *x = (*x << 8) | u32::from(input[*cp]);
    *cp += 1;
    if *x < RANS_BYTE_L && *cp < end {
        *x = (*x << 8) | u32::from(input[*cp]);
        *cp += 1;
    }
}

/// The checks shared by both decoders: the order byte, `in_sz == in_size-9` and
/// `out_sz < INT_MAX`; then the caller's limit.
fn header(input: &[u8], order: u8, max_out: usize) -> R<usize> {
    if input[0] != order {
        return Err(FAIL);
    }
    let in_sz = le32(input, 1)?;
    let out_sz = le32(input, 5)?;
    if in_sz != len32(input)?.wrapping_sub(9) {
        return Err(FAIL);
    }
    if out_sz >= i32::MAX as u32 {
        return Err(FAIL);
    }
    let out_sz = out_sz as usize;
    if out_sz > max_out {
        return Err(CodecError::TooLarge);
    }
    Ok(out_sz)
}

/// Reads the four initial states; each must be at least `RANS_BYTE_L`.
fn init_states(input: &[u8], cp: &mut usize) -> R<[u32; 4]> {
    let mut r = [0u32; 4];
    for v in &mut r {
        *v = le32(input, *cp)?;
        *cp += 4;
        if *v < RANS_BYTE_L {
            return Err(FAIL);
        }
    }
    Ok(r)
}

/// `rans_uncompress_O0` (rANS_static.c 221-384).
fn uncompress_o0(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    if input.len() < 26 {
        return Err(FAIL);
    }
    let out_sz = header(input, 0, max_out)?;
    let mut out = zeroed(out_sz)?;
    let cp_end = input.len();
    let mut sfreq = vec![0u16; TOTFREQ as usize + 32];
    let mut ssym = vec![0u8; TOTFREQ as usize + 32];
    let mut sbase = vec![0u32; TOTFREQ as usize + 16];
    let mut cp = 9usize;
    let (mut rle, mut x) = (0i32, 0u32);
    let mut j = i32::from(input[cp]);
    cp += 1;
    loop {
        if cp > cp_end - 16 {
            return Err(FAIL);
        }
        let mut f = u32::from(input[cp]);
        cp += 1;
        if f >= 128 {
            f = ((f & 127) << 8) | u32::from(input[cp]);
            cp += 1;
        }
        let c = x;
        if x + f > TOTFREQ as u32 {
            return Err(FAIL);
        }
        for y in 0..f {
            let k = (y + c) as usize;
            ssym[k] = j as u8;
            sfreq[k] = f as u16;
            sbase[k] = y;
        }
        x += f;
        if rle == 0 && j + 1 == i32::from(input[cp]) {
            j = i32::from(input[cp]);
            rle = i32::from(input[cp + 1]);
            cp += 2;
        } else if rle != 0 {
            rle -= 1;
            j += 1;
            if j > 255 {
                return Err(FAIL);
            }
        } else {
            j = i32::from(input[cp]);
            cp += 1;
        }
        if j == 0 {
            break;
        }
    }
    if x < TOTFREQ as u32 - 1 || x > TOTFREQ as u32 {
        return Err(FAIL);
    }
    if x != TOTFREQ as u32 {
        let x = x as usize;
        ssym[x] = ssym[x - 1];
        sfreq[x] = sfreq[x - 1];
        sbase[x] = sbase[x - 1] + 1;
    }
    if cp > cp_end - 16 {
        return Err(FAIL);
    }
    let mut r = init_states(input, &mut cp)?;
    let out_end = out_sz & !3;
    for o in out[..out_end].as_chunks_mut::<4>().0 {
        let mut m = [0usize; 4];
        for k in 0..4 {
            m[k] = (r[k] & MASK) as usize;
            r[k] = u32::from(sfreq[m[k]])
                .wrapping_mul(r[k] >> TF_SHIFT)
                .wrapping_add(sbase[m[k]]);
        }
        for v in &mut r {
            renorm(v, input, &mut cp);
        }
        for k in 0..4 {
            o[k] = ssym[m[k]];
        }
    }
    for k in (0..out_sz & 3).rev() {
        out[out_end + k] = ssym[(r[k] & MASK) as usize];
    }
    Ok(out)
}

/// `rans_uncompress_O1` (rANS_static.c 599-824). The context map, the zeroed (`calloc`)
/// tables and the fill of entry 4095 in row `i` rather than row `map[i]` are C's.
fn uncompress_o1(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    if input.len() < 27 {
        return Err(FAIL);
    }
    let out_sz = header(input, 1, max_out)?;
    let ptr_end = input.len();
    let mut d = vec![[0u8; TOTFREQ as usize]; 256];
    // syms[m_i][j] = (freq, start)
    let mut syms = vec![[(0u32, 0u32); 256]; 256];
    let mut map = [-1i16; 256];
    let mut map_i = 0i16;
    let mut cp = 9usize;
    let mut rle_i = 0i32;
    let mut i = i32::from(input[cp]);
    cp += 1;
    loop {
        let iu = i as usize;
        if map[iu] == -1 {
            map[iu] = map_i;
            map_i += 1;
        }
        let m_i = map[iu] as usize;
        let (mut rle_j, mut x) = (0i32, 0u32);
        let mut j = i32::from(input[cp]);
        cp += 1;
        loop {
            let ju = j as usize;
            if map[ju] == -1 {
                map[ju] = map_i;
                map_i += 1;
            }
            if cp > ptr_end - 16 {
                return Err(FAIL);
            }
            let mut f = u32::from(input[cp]);
            cp += 1;
            if f >= 128 {
                f = ((f & 127) << 8) | u32::from(input[cp]);
                cp += 1;
            }
            let c = x;
            if f == 0 {
                f = TOTFREQ as u32;
            }
            syms[m_i][ju] = (f, c);
            if x + f > TOTFREQ as u32 {
                return Err(FAIL);
            }
            d[m_i][x as usize..(x + f) as usize].fill(j as u8);
            x += f;
            if rle_j == 0 && j + 1 == i32::from(input[cp]) {
                j = i32::from(input[cp]);
                rle_j = i32::from(input[cp + 1]);
                cp += 2;
            } else if rle_j != 0 {
                rle_j -= 1;
                j += 1;
                if j > 255 {
                    return Err(FAIL);
                }
            } else {
                j = i32::from(input[cp]);
                cp += 1;
            }
            if j == 0 {
                break;
            }
        }
        if x < TOTFREQ as u32 - 1 || x > TOTFREQ as u32 {
            return Err(FAIL);
        }
        if x < TOTFREQ as u32 {
            // historically we fill 4095, not 4096; C indexes D by i here, not by m_i
            d[iu][x as usize] = d[iu][x as usize - 1];
        }
        if rle_i == 0 && i + 1 == i32::from(input[cp]) {
            i = i32::from(input[cp]);
            rle_i = i32::from(input[cp + 1]);
            cp += 2;
        } else if rle_i != 0 {
            rle_i -= 1;
            i += 1;
            if i > 255 {
                return Err(FAIL);
            }
        } else {
            i = i32::from(input[cp]);
            cp += 1;
        }
        if i == 0 {
            break;
        }
    }
    for v in &mut map {
        if *v == -1 {
            *v = 0;
        }
    }
    let map = map.map(|v| v as usize);
    if cp > ptr_end - 16 {
        return Err(FAIL);
    }
    let mut r = init_states(input, &mut cp)?;
    let isz4 = out_sz >> 2;
    let mut out = zeroed(out_sz)?;
    let mut l = [0usize; 4];
    let mut cc = [0u8; 4];
    for k in 0..4 {
        cc[k] = d[map[l[k]]][(r[k] & MASK) as usize];
    }
    for i0 in 0..isz4 {
        for k in 0..4 {
            out[k * isz4 + i0] = cc[k];
        }
        for k in 0..4 {
            let (freq, start) = syms[l[k]][usize::from(cc[k])];
            r[k] = freq
                .wrapping_mul(r[k] >> TF_SHIFT)
                .wrapping_add(r[k] & MASK)
                .wrapping_sub(start);
        }
        for v in &mut r {
            renorm(v, input, &mut cp);
        }
        for k in 0..4 {
            l[k] = map[usize::from(cc[k])];
            cc[k] = d[l[k]][(r[k] & MASK) as usize];
        }
    }
    for o in &mut out[4 * isz4..] {
        let c3 = d[l[3]][(r[3] & MASK) as usize];
        *o = c3;
        let m = r[3] & MASK;
        let (freq, start) = syms[l[3]][usize::from(c3)];
        r[3] = freq
            .wrapping_mul(r[3] >> TF_SHIFT)
            .wrapping_add(m)
            .wrapping_sub(start);
        renorm(&mut r[3], input, &mut cp);
        l[3] = map[usize::from(c3)];
    }
    Ok(out)
}

/// `rans_compress` (rANS_static.c 829-838): order 0 when `order` is 0, else order 1.
///
/// # Errors
/// An input of `INT_MAX` bytes or more ([`CodecError::Failed`]).
pub fn rans_compress(input: &[u8], order: i32) -> R<Vec<u8>> {
    if len32(input)? > i32::MAX as u32 {
        return Err(CodecError::Failed("input over INT_MAX"));
    }
    if order != 0 {
        compress_o1(input)
    } else {
        compress_o0(input)
    }
}

/// `rans_uncompress` (rANS_static.c 840-850). `max_out` caps the declared size (D15).
///
/// # Errors
/// A malformed stream, or a declared size above `max_out`.
pub fn rans_uncompress(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    if len32(input)? < 9 {
        return Err(FAIL);
    }
    if input[0] != 0 {
        uncompress_o1(input, max_out)
    } else {
        uncompress_o0(input, max_out)
    }
}
