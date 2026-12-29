//! `rANS_static4x16pr.c` with `rANS_static16_int.h` and `rANS_word.h` (htscodecs 1.6.7):
//! the rANS Nx16 codec of CRAM 3.1 with its order-0/1 models and the STRIPE, NOSZ, CAT,
//! RLE, PACK and X_32 forms. X_32 goes to the scalar [`super::rans32x16`] coders.
//!
//! Buffers follow C. An encoder gets the slice C may write (`*out_size` bytes) and the
//! parity of its address (`odd`: C drops one byte of room when `out` is odd). The word
//! encoder's unconditional 2-byte store below `ptr` is kept. The decoders' unchecked
//! `RansDecRenorm` runs only while enough input is left that it reads what
//! `RansDecRenormSafe` reads, so the safe form is used throughout. The order-1 decoders
//! keep C's uninitialised scratch tables as byte arrays with an "initialised" mark per
//! byte: a read of a byte this call never wrote is refused (D4), since C would read what
//! an earlier call left there.

use super::flags::{ORDER, SIMD_AUTO, STRIPE_NO0, X_32, X_CAT, X_NOSZ, X_PACK, X_RLE, X_STRIPE};
use super::pack::{hts_pack, hts_unpack, hts_unpack_meta, packable};
use super::rle::{hts_rle_decode, hts_rle_encode_below, rle_may_pay};
use super::utils::{fast_log, hist1_4, hist8};
use super::varint::{var_get_u32, var_put_u32};
use super::{
    CodecError, OOB_READ, OOB_WRITE, R, le32, len32, rans_fast, rans32x16, rd, table256, wr, zeroed,
};
use std::cell::Cell;

pub(crate) const TF_SHIFT: u32 = 12;
pub(crate) const TOTFREQ: u32 = 1 << TF_SHIFT;
pub(crate) const TF_SHIFT_O1: u32 = 12;
pub(crate) const TF_SHIFT_O1_FAST: u32 = 10;
/// `RANS_BYTE_L` of `rANS_word.h`.
pub(crate) const L16: u32 = 1 << 15;
/// `MAGIC2`: the padding of each order-1 decode table row.
pub(crate) const MAGIC2: usize = 179;
/// Stripe nesting this port follows (C recurses without a limit; D15).
pub(crate) const MAX_DEPTH: u32 = 64;
/// The largest order-1 frequency table this port decompresses (D15). An encoder writes
/// at most 1 + 513 + 256 * 512 bytes.
pub(crate) const MAX_O1_TABLE: u32 = 1 << 20;

const INT_MAX: u32 = i32::MAX as u32;

/// `RansEncSymbol` (rANS_word.h).
#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct EncSym {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    cmpl_freq: u16,
    rcp_shift: u16,
}

/// `RansEncSymbolInit` (rANS_word.h 203-268).
pub(crate) fn enc_sym(start: u32, freq: u32, sb: u32) -> EncSym {
    let mut s = EncSym {
        x_max: ((L16 >> sb) << 16).wrapping_mul(freq).wrapping_sub(1),
        cmpl_freq: (1u32 << sb).wrapping_sub(freq) as u16,
        ..EncSym::default()
    };
    if freq < 2 {
        s.rcp_freq = !0;
        s.rcp_shift = 0;
        s.bias = start.wrapping_add(1 << sb).wrapping_sub(1);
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

/// `RansEncPutSymbol` (rANS_word.h 289-337), little-endian: the low 16 bits of the state
/// are stored below `ptr` whether or not the state renormalises.
#[inline]
pub(crate) fn put(x: &mut u32, buf: &mut [u8], ptr: &mut usize, s: &EncSym) -> R<()> {
    let p = *ptr;
    if p < 2 {
        return Err(OOB_WRITE);
    }
    let mut v = *x;
    buf[p - 2..p].copy_from_slice(&(v as u16).to_le_bytes());
    if v > s.x_max {
        *ptr = p - 2;
        v >>= 16;
    }
    let q = ((u64::from(v) * u64::from(s.rcp_freq)) >> s.rcp_shift) as u32;
    *x = v
        .wrapping_add(s.bias)
        .wrapping_add(q.wrapping_mul(u32::from(s.cmpl_freq)));
    Ok(())
}

/// `RansEncFlush` (rANS_word.h 107-121).
pub(crate) fn flush(x: u32, buf: &mut [u8], ptr: &mut usize) -> R<()> {
    if *ptr < 4 {
        return Err(OOB_WRITE);
    }
    *ptr -= 4;
    buf[*ptr..*ptr + 4].copy_from_slice(&x.to_le_bytes());
    Ok(())
}

/// `RansDecRenormSafe` (rANS_word.h 470-478); `end` is the end of the input.
#[inline]
pub(crate) fn renorm(x: &mut u32, input: &[u8], cp: &mut usize, end: usize) {
    if *x >= L16 || *cp + 1 >= end {
        return;
    }
    *x = (*x << 16) | u32::from(u16::from_le_bytes([input[*cp], input[*cp + 1]]));
    *cp += 2;
}

/// The final `memmove(out + tab_size, ptr, out_end - ptr)` of every encoder: the output
/// size, or a refusal where C's move would leave the buffer.
pub(crate) fn finish(out: &mut [u8], tab_size: usize, ptr: usize, out_end: usize) -> R<usize> {
    let n = out_end - ptr;
    if tab_size + n > out.len() {
        return Err(OOB_WRITE);
    }
    out.copy_within(ptr..out_end, tab_size);
    Ok(n + tab_size)
}

/// `round2` (rANS_static16_int.h 86-95): the next power of two.
pub(crate) fn round2(v: u32) -> u32 {
    let mut v = v.wrapping_sub(1);
    v |= v >> 1;
    v |= v >> 2;
    v |= v >> 4;
    v |= v >> 8;
    v |= v >> 16;
    v.wrapping_add(1)
}

/// `normalise_freq` (rANS_static16_int.h 97-149): scales `f` to sum to `tot`. `f` has the
/// counts of all 256 symbols, or of some of them that hold all the counts but 0 and symbol 0.
pub(crate) fn normalise_freq(f: &mut [u32], size: i32, tot: u32) -> i32 {
    if size == 0 {
        return 0;
    }
    let mut size = size;
    let mut lp = 0;
    let mut big;
    loop {
        // ((uint64_t)tot<<31)/size + (1<<30)/size, the second in int
        let tr = ((u64::from(tot) << 31) / (i64::from(size) as u64))
            .wrapping_add(i64::from((1i32 << 30) / size) as u64);
        size = 0;
        let mut m = 0u32;
        big = 0usize;
        for (j, fj) in f.iter_mut().enumerate() {
            if *fj == 0 {
                continue;
            }
            if m < *fj {
                m = *fj;
                big = j;
            }
            *fj = (u64::from(*fj).wrapping_mul(tr) >> 31) as u32;
            if *fj == 0 {
                *fj = 1;
            }
            size = size.wrapping_add(*fj as i32);
        }
        let adjust = tot.wrapping_sub(size as u32) as i32;
        if adjust > 0 {
            f[big] = f[big].wrapping_add(adjust as u32);
        } else if adjust < 0 {
            let neg = adjust.wrapping_neg() as u32;
            if f[big] > neg && (lp == 1 || f[big] / 2 >= neg) {
                f[big] = f[big].wrapping_add(adjust as u32);
            } else {
                if lp < 1 {
                    lp += 1;
                    continue;
                }
                let mut adjust = (adjust as u32).wrapping_add(f[big]).wrapping_sub(1) as i32;
                f[big] = 1;
                let mut j = 0;
                while adjust != 0 && j < f.len() {
                    if f[j] >= 2 {
                        let d = f[j] > adjust.wrapping_neg() as u32;
                        let mm = if d {
                            adjust
                        } else {
                            1u32.wrapping_sub(f[j]) as i32
                        };
                        f[j] = f[j].wrapping_add(mm as u32);
                        adjust = adjust.wrapping_sub(mm);
                    }
                    j += 1;
                }
            }
        }
        break;
    }
    if f[big] > 0 { 0 } else { -1 }
}

/// `normalise_freq_shift` (rANS_static16_int.h 151-163).
pub(crate) fn normalise_freq_shift(f: &mut [u32; 256], size: u32, max_tot: u32) {
    if size == 0 || size == max_tot {
        return;
    }
    let (mut size, mut shift) = (size, 0u32);
    while size < max_tot {
        size = size.wrapping_mul(2);
        shift += 1;
    }
    for v in f.iter_mut() {
        *v = v.checked_shl(shift).unwrap_or(0);
    }
}

/// `encode_alphabet` (rANS_static16_int.h 165-189).
pub(crate) fn encode_alphabet(buf: &mut [u8], cp0: usize, f: &[u32; 256]) -> R<usize> {
    let mut cp = cp0;
    let mut rle = 0usize;
    for j in 0..256usize {
        if f[j] == 0 {
            continue;
        }
        if rle != 0 {
            rle -= 1;
        } else {
            wr(buf, cp, j as u8)?;
            cp += 1;
            if j != 0 && f[j - 1] != 0 {
                let mut r = j + 1;
                while r < 256 && f[r] != 0 {
                    r += 1;
                }
                rle = r - (j + 1);
                wr(buf, cp, rle as u8)?;
                cp += 1;
            }
        }
    }
    wr(buf, cp, 0)?;
    Ok(cp + 1 - cp0)
}

/// `decode_alphabet` (rANS_static16_int.h 191-238): bytes read, 0 on failure.
pub(crate) fn decode_alphabet(
    buf: &[u8],
    cp0: usize,
    cp_end: usize,
    f: &mut [u32; 256],
) -> R<usize> {
    if cp0 == cp_end {
        return Ok(0);
    }
    let mut cp = cp0;
    let mut rle = 0i32;
    let mut j = i32::from(rd(buf, cp)?);
    cp += 1;
    if cp + 2 < cp_end {
        loop {
            f[j as usize] = 1;
            if rle == 0 && j + 1 == i32::from(rd(buf, cp)?) {
                j = i32::from(rd(buf, cp)?);
                rle = i32::from(rd(buf, cp + 1)?);
                cp += 2;
            } else if rle != 0 {
                rle -= 1;
                j += 1;
                if j > 255 {
                    return Ok(0);
                }
            } else {
                j = i32::from(rd(buf, cp)?);
                cp += 1;
            }
            if !(j != 0 && cp + 2 < cp_end) {
                break;
            }
        }
    }
    // carefully:
    if j != 0 {
        loop {
            f[j as usize] = 1;
            if cp >= cp_end {
                return Ok(0);
            }
            if rle == 0 && j + 1 == i32::from(rd(buf, cp)?) {
                if cp + 1 >= cp_end {
                    return Ok(0);
                }
                j = i32::from(rd(buf, cp)?);
                rle = i32::from(rd(buf, cp + 1)?);
                cp += 2;
            } else if rle != 0 {
                rle -= 1;
                j += 1;
                if j > 255 {
                    return Ok(0);
                }
            } else {
                j = i32::from(rd(buf, cp)?);
                cp += 1;
            }
            if !(j != 0 && cp < cp_end) {
                break;
            }
        }
    }
    Ok(cp - cp0)
}

/// `encode_freq` (rANS_static16_int.h 240-252).
pub(crate) fn encode_freq(buf: &mut [u8], cp0: usize, f: &[u32; 256]) -> R<usize> {
    let mut cp = cp0 + encode_alphabet(buf, cp0, f)?;
    for &v in f {
        if v != 0 {
            cp += var_put_u32(buf, cp, None, v)?;
        }
    }
    Ok(cp - cp0)
}

/// `decode_freq` (rANS_static16_int.h 254-276): `(bytes read, total)`, 0 bytes on failure.
pub(crate) fn decode_freq(
    buf: &[u8],
    cp0: usize,
    cp_end: usize,
    f: &mut [u32; 256],
) -> R<(usize, u32)> {
    if cp0 == cp_end {
        return Ok((0, 0));
    }
    let mut cp = cp0 + decode_alphabet(buf, cp0, cp_end, f)?;
    let mut tot = 0u32;
    for v in f.iter_mut() {
        if *v != 0 {
            let (x, n) = var_get_u32(buf, cp, Some(cp_end))?;
            *v = x;
            cp += n;
            tot = tot.wrapping_add(x);
        }
    }
    Ok((cp - cp0, tot))
}

/// `encode_freq_d` (rANS_static16_int.h 278-310): the frequencies of the symbols present
/// in `f0`, with runs of zeros written as 0 and the run length less one.
pub(crate) fn encode_freq_d(
    buf: &mut [u8],
    cp0: usize,
    f0: &[u32; 256],
    f: &[u32; 256],
) -> R<usize> {
    let mut cp = cp0;
    let mut dz = 0usize;
    for j in 0..256 {
        if f0[j] == 0 {
            continue;
        }
        if f[j] != 0 {
            if dz != 0 {
                cp -= dz - 1;
                wr(buf, cp, (dz - 1) as u8)?;
                cp += 1;
            }
            dz = 0;
            cp += var_put_u32(buf, cp, None, f[j])?;
        } else {
            dz += 1;
            wr(buf, cp, 0)?;
            cp += 1;
        }
    }
    if dz != 0 {
        cp -= dz - 1;
        wr(buf, cp, (dz - 1) as u8)?;
        cp += 1;
    }
    Ok(cp - cp0)
}

/// `decode_freq_d` (rANS_static16_int.h 425-456): `(bytes read, total)`, 0 bytes on failure.
pub(crate) fn decode_freq_d(
    buf: &[u8],
    cp0: usize,
    cp_end: usize,
    f0: &[u32; 256],
    f: &mut [u32; 256],
) -> R<(usize, u32)> {
    if cp0 == cp_end {
        return Ok((0, 0));
    }
    let mut cp = cp0;
    let (mut dz, mut t) = (0u32, 0u32);
    let mut j = 0;
    while j < 256 && cp < cp_end {
        if f0[j] != 0 {
            let v;
            if dz != 0 {
                v = 0;
                dz -= 1;
            } else {
                let (x, n) = var_get_u32(buf, cp, Some(cp_end))?;
                cp += n;
                v = x;
                if v == 0 {
                    if cp >= cp_end {
                        return Ok((0, 0));
                    }
                    dz = u32::from(rd(buf, cp)?);
                    cp += 1;
                }
            }
            f[j] = v;
            t = t.wrapping_add(v);
        }
        j += 1;
    }
    Ok((cp - cp0, t))
}

/// `rans_compute_shift` (rANS_static4x16pr.c 336-399): 10 or 12 bits for an order-1
/// table, and in `s` the total each row is first scaled to. `ln` is libm's `log`, here
/// only of integers 1024..=1280 and 4096..=4352, all correctly rounded by both C
/// runtimes (checked when this port was made).
pub(crate) fn rans_compute_shift(
    f0: &[u32; 256],
    f: &[[u32; 256]; 256],
    t: &[u32; 256],
    s: &mut [u32; 256],
) -> u32 {
    let (mut e10, mut e12) = (0f64, 0f64);
    let mut max_tot = 0u32;
    for i in 0..256 {
        if f0[i] == 0 {
            continue;
        }
        let mut max_val = round2(t[i]);
        let mut ns = 0;
        let (mut sm10, mut sm12) = (0u32, 0u32);
        for &v in &f[i] {
            if v != 0 && max_val / v > 1 << TF_SHIFT_O1_FAST {
                sm10 += 1;
            }
            if v != 0 && max_val / v > 1 << TF_SHIFT_O1 {
                sm12 += 1;
            }
        }
        let l10 = f64::from((1u32 << TF_SHIFT_O1_FAST) + sm10).ln();
        let l12 = f64::from((1u32 << TF_SHIFT_O1) + sm12).ln();
        let t_slow = f64::from(1u32 << TF_SHIFT_O1) / f64::from(t[i]);
        let t_fast = f64::from(1u32 << TF_SHIFT_O1_FAST) / f64::from(t[i]);
        for &v in &f[i] {
            if v != 0 {
                ns += 1;
                let fv = f64::from(v);
                let a = fv * t_fast;
                let b = fv * t_slow;
                e10 -= fv * (fast_log(if a > 1.0 { a } else { 1.0 }) - l10);
                e12 -= fv * (fast_log(if b > 1.0 { b } else { 1.0 }) - l12);
                e10 += 1.3;
                e12 += 4.7;
            }
        }
        if ns < 64 && max_val > 128 {
            max_val /= 2;
        }
        if max_val > 1024 {
            max_val /= 2;
        }
        if max_val > 1 << TF_SHIFT_O1 {
            max_val = 1 << TF_SHIFT_O1;
        }
        s[i] = max_val;
        if max_tot < max_val {
            max_tot = max_val;
        }
    }
    if e10 / e12 < 1.01 || max_tot <= 1 << TF_SHIFT_O1_FAST {
        TF_SHIFT_O1_FAST
    } else {
        TF_SHIFT_O1
    }
}

/// The order-1 encoders' symbol table, `RansEncSymbol syms[256][256]`.
pub(crate) type Syms1 = [[EncSym; 256]; 256];

/// `encode_freq1` (rANS_static16_int.h 312-423): writes the order-1 table at `buf[out..]`
/// and fills `syms`; `(shift, end of the table)`, or `None` where C returns -1.
pub(crate) fn encode_freq1(
    input: &[u8],
    nway: usize,
    syms: &mut Syms1,
    buf: &mut [u8],
    out: usize,
) -> R<Option<(u32, usize)>> {
    let mut f = table256(0u32);
    let mut t = [0u32; 256];
    let isz4 = input.len() / nway;
    hist1_4(input, &mut f, &mut t);
    for z in 1..nway {
        f[0][usize::from(rd(input, z * isz4)?)] += 1;
    }
    t[0] = t[0].wrapping_add(nway as u32 - 1);
    let tmp_t0 = t[0];
    t[0] = 1;
    let mut cp = out;
    wr(buf, cp, 0)?; // marker for uncompressed (may change)
    cp += 1;
    cp += encode_alphabet(buf, cp, &t)?;
    t[0] = tmp_t0;
    let mut s = [0u32; 256];
    let shift = rans_compute_shift(&t, &f, &t, &mut s);
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let mut max_val = s[i];
        if shift == TF_SHIFT_O1_FAST && max_val > 1 << TF_SHIFT_O1_FAST {
            max_val = 1 << TF_SHIFT_O1_FAST;
        }
        if normalise_freq(&mut f[i], t[i] as i32, max_val) < 0 {
            return Ok(None);
        }
        t[i] = max_val;
        cp += encode_freq_d(buf, cp, &t, &f[i])?;
        normalise_freq_shift(&mut f[i], t[i], 1 << shift);
        t[i] = 1 << shift;
        let mut x = 0u32;
        for j in 0..256 {
            syms[i][j] = enc_sym(x, f[i][j], shift);
            x = x.wrapping_add(f[i][j]);
        }
    }
    wr(buf, out, (shift << 4) as u8)?;
    if cp - out > 1000 {
        let op = out;
        let u_freq_sz = (cp - (op + 1)) as u32;
        let src = buf[op + 1..cp].to_vec();
        // rans_compress_O0_4x16(.., NULL, ..): a fresh (even) buffer of its own bound
        let mut tmp = vec![0u8; rans_compress_bound_4x16(u_freq_sz, 0).wrapping_sub(20) as usize];
        if let Some(c_freq_sz) = compress_o0(&src, &mut tmp, false)?
            && (c_freq_sz as u64 + 6) < (cp - op) as u64
        {
            buf[op] |= 1; // compressed
            let mut o = op + 1;
            o += var_put_u32(buf, o, None, u_freq_sz)?;
            o += var_put_u32(buf, o, None, c_freq_sz as u32)?;
            buf.get_mut(o..o + c_freq_sz)
                .ok_or(OOB_WRITE)?
                .copy_from_slice(&tmp[..c_freq_sz]);
            cp = o + c_freq_sz;
        }
    }
    Ok(Some((shift, cp)))
}

/// `rans_compress_bound_4x16` (rANS_static4x16pr.c 93-106), in C's double arithmetic.
pub fn rans_compress_bound_4x16(size: u32, order: i32) -> u32 {
    let mut n = (order >> 8) & 0xff;
    if n == 0 {
        n = 4;
    }
    let order = order & 0xff;
    let s = f64::from(size);
    let mut d = if order == 0 {
        1.05 * s + f64::from(257 * 3) + 4.0
    } else {
        1.05 * s + f64::from(257 * 257 * 3) + 4.0 + f64::from(257 * 3) + 4.0
    };
    d += if order & X_PACK != 0 { 1.0 } else { 0.0 };
    d += if order & X_RLE != 0 {
        f64::from(1 + 257 * 3 + 4)
    } else {
        0.0
    };
    d += 20.0;
    d += if order & X_32 != 0 {
        f64::from((32 - 4) * 4)
    } else {
        0.0
    };
    d += if order & X_STRIPE != 0 {
        f64::from(7 + 5 * n)
    } else {
        0.0
    };
    let sz = crate::cnum::c_i64(d) as u32;
    sz.wrapping_add(sz & 1).wrapping_add(2)
}

/// `rans_compress_O0_4x16` (rANS_static4x16pr.c 112-211) into `out` (`*out_size` bytes).
pub(crate) fn compress_o0(input: &[u8], out: &mut [u8], odd: bool) -> R<Option<usize>> {
    let in_size = len32(input)?;
    let mut bound = rans_compress_bound_4x16(in_size, 0).wrapping_sub(20) as usize;
    if bound > out.len() {
        return Ok(None);
    }
    if odd {
        bound -= 1;
    }
    let out_end = bound;
    let mut ptr = out_end;
    if in_size == 0 {
        return finish(out, 0, ptr, out_end).map(Some);
    }
    let mut f = hist8(input);
    let mut max_val = round2(in_size);
    if max_val > TOTFREQ {
        max_val = TOTFREQ;
    }
    if normalise_freq(&mut f, in_size as i32, max_val) < 0 {
        return Ok(None);
    }
    let tab_size = encode_freq(out, 0, &f)?;
    if normalise_freq(&mut f, max_val as i32, TOTFREQ) < 0 {
        return Ok(None);
    }
    let mut syms = [EncSym::default(); 256];
    let mut x = 0u32;
    for j in 0..256 {
        if f[j] != 0 {
            syms[j] = enc_sym(x, f[j], TF_SHIFT);
            x += f[j];
        }
    }
    let mut r = [L16; 4];
    let n = input.len();
    let rem = n & 3;
    for k in (0..rem).rev() {
        put(
            &mut r[k],
            out,
            &mut ptr,
            &syms[usize::from(input[n - (rem - k)])],
        )?;
    }
    let mut i = n & !3;
    while i > 0 {
        for k in (0..4).rev() {
            put(
                &mut r[k],
                out,
                &mut ptr,
                &syms[usize::from(input[i - 4 + k])],
            )?;
        }
        i -= 4;
    }
    for k in (0..4).rev() {
        flush(r[k], out, &mut ptr)?;
    }
    finish(out, tab_size, ptr, out_end).map(Some)
}

/// `rans_compress_O1_4x16` (rANS_static4x16pr.c 402-497).
pub(crate) fn compress_o1(input: &[u8], out: &mut [u8], odd: bool) -> R<Option<usize>> {
    let in_size = len32(input)?;
    let mut bound = rans_compress_bound_4x16(in_size, 1).wrapping_sub(20) as usize;
    if bound > out.len() {
        return Ok(None);
    }
    if odd {
        bound -= 1;
    }
    let out_end = bound;
    if in_size < 4 {
        // C reads in[-1] (the top level never asks for order 1 below 8 bytes)
        return Err(OOB_READ);
    }
    let mut syms: Box<Syms1> = table256(EncSym::default());
    let Some((_, tab_size)) = encode_freq1(input, 4, &mut syms, out, 0)? else {
        return Ok(None);
    };
    let mut r = [L16; 4];
    let mut ptr = out_end;
    let n = input.len();
    let isz4 = (n >> 2) as i64;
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
            out,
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
                out,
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
        put(&mut r[k], out, &mut ptr, &syms[0][usize::from(l[k])])?;
    }
    for k in (0..4).rev() {
        flush(r[k], out, &mut ptr)?;
    }
    finish(out, tab_size, ptr, out_end).map(Some)
}

/// `rans_uncompress_O0_4x16` (rANS_static4x16pr.c 213-328).
pub(crate) fn uncompress_o0(input: &[u8], out_sz: u32) -> R<Option<Vec<u8>>> {
    let in_size = input.len();
    if in_size < 16 || out_sz >= INT_MAX {
        return Ok(None);
    }
    let cp_end = in_size - 8;
    let mut f = [0u32; 256];
    let (fsz, fsum) = decode_freq(input, 0, cp_end, &mut f)?;
    if fsz == 0 {
        return Ok(None);
    }
    let mut cp = fsz;
    normalise_freq_shift(&mut f, fsum, TOTFREQ);
    let mut ssym = vec![0u8; TOTFREQ as usize];
    let mut sfreq = vec![0u32; TOTFREQ as usize];
    let mut sbase = vec![0u32; TOTFREQ as usize];
    let mut x = 0u32;
    for j in 0..256 {
        if f[j] != 0 {
            if f[j] > TOTFREQ - x {
                return Ok(None);
            }
            for y in 0..f[j] {
                let k = (y + x) as usize;
                ssym[k] = j as u8;
                sfreq[k] = f[j];
                sbase[k] = y;
            }
            x += f[j];
        }
    }
    if x != TOTFREQ || cp + 16 > cp_end + 8 {
        return Ok(None);
    }
    let mut r = [0u32; 4];
    for v in &mut r {
        *v = le32(input, cp)?;
        cp += 4;
        if *v < L16 {
            return Ok(None);
        }
    }
    let mut out = zeroed(out_sz as usize)?;
    let mask = TOTFREQ - 1;
    for (i, o) in out.iter_mut().enumerate() {
        let s = &mut r[i % 4];
        let m = (*s & mask) as usize;
        *s = sfreq[m].wrapping_mul(*s >> TF_SHIFT).wrapping_add(sbase[m]);
        *o = ssym[m];
        renorm(s, input, &mut cp, in_size);
    }
    Ok(Some(out))
}

/// C's uninitialised scratch memory (`htscodecs_tls_alloc`): bytes plus a mark for the
/// ones this call wrote.
#[derive(Debug)]
pub(crate) struct Scratch {
    b: Vec<u8>,
    ok: Vec<bool>,
}

/// A read of scratch memory this call never wrote.
pub(crate) const UNINIT: CodecError =
    CodecError::Undefined("read of a table entry the stream never set");

impl Scratch {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            b: vec![0; n],
            ok: vec![false; n],
        }
    }
    /// `memset(p + at, v, n)`.
    pub(crate) fn fill(&mut self, at: usize, n: usize, v: u8) -> R<()> {
        self.b.get_mut(at..at + n).ok_or(OOB_WRITE)?.fill(v);
        self.ok[at..at + n].fill(true);
        Ok(())
    }
    /// A little-endian store of `bytes`.
    pub(crate) fn put(&mut self, at: usize, bytes: &[u8]) -> R<()> {
        self.b
            .get_mut(at..at + bytes.len())
            .ok_or(OOB_WRITE)?
            .copy_from_slice(bytes);
        self.ok[at..at + bytes.len()].fill(true);
        Ok(())
    }
    #[inline]
    pub(crate) fn get8(&self, at: usize) -> R<u8> {
        match self.ok.get(at) {
            Some(true) => Ok(self.b[at]),
            Some(false) => Err(UNINIT),
            None => Err(OOB_READ),
        }
    }
    #[inline]
    pub(crate) fn get16(&self, at: usize) -> R<u16> {
        Ok(u16::from_le_bytes([self.get8(at)?, self.get8(at + 1)?]))
    }
    #[inline]
    pub(crate) fn get32(&self, at: usize) -> R<u32> {
        Ok(u32::from_le_bytes([
            self.get8(at)?,
            self.get8(at + 1)?,
            self.get8(at + 2)?,
            self.get8(at + 3)?,
        ]))
    }
}

/// [`o1_table`]'s result.
pub(crate) type O1Table = (Option<Vec<u8>>, usize, usize, usize);

/// The compressed order-1 frequency table (`*cp & 1`), shared by both order-1 decoders:
/// `(table bytes, where the table starts in them, their end, input position after it)`.
pub(crate) fn o1_table(input: &[u8]) -> R<Option<O1Table>> {
    let in_size = input.len();
    let mut cp = 1usize;
    if input[0] & 1 == 0 {
        return Ok(Some((None, cp, in_size, 0)));
    }
    let (u_freq_sz, n1) = var_get_u32(input, cp, Some(in_size))?;
    cp += n1;
    let (c_freq_sz, n2) = var_get_u32(input, cp, Some(in_size))?;
    cp += n2;
    if c_freq_sz as usize > in_size - cp {
        return Ok(None);
    }
    let tab_end = cp + c_freq_sz as usize;
    if u_freq_sz > MAX_O1_TABLE {
        return Err(CodecError::TooLarge);
    }
    let mut c_freq = zeroed(u_freq_sz as usize)?;
    if !dec_func(false, 0, &input[cp..tab_end], &mut c_freq)? {
        return Ok(None);
    }
    Ok(Some((Some(c_freq), 0, u_freq_sz as usize, tab_end)))
}

/// `rans_uncompress_O1_4x16` (rANS_static4x16pr.c 504-800).
pub(crate) fn uncompress_o1(input: &[u8], out_sz: u32) -> R<Option<Vec<u8>>> {
    let in_size = input.len();
    if in_size < 16 || out_sz >= INT_MAX {
        return Ok(None);
    }
    let stride = if input[0] >> 4 == TF_SHIFT_O1 as u8 {
        (1 << TF_SHIFT_O1) + MAGIC2
    } else {
        (1 << TF_SHIFT_O1_FAST) + MAGIC2
    };
    // sfb_ (s3 is the same memory as uint32_t[256][1024]) and fb, both uninitialised
    let mut sfb = Scratch::new(256 * ((1 << TF_SHIFT_O1) + MAGIC2));
    let mut fb = Scratch::new(256 * 256 * 4);
    let shift = u32::from(input[0] >> 4);
    let Some((c_freq, tab_cp, tab_end, after)) = o1_table(input)? else {
        return Ok(None);
    };
    let tab: &[u8] = c_freq.as_deref().unwrap_or(input);
    let mut f0 = [0u32; 256];
    let fsz = decode_alphabet(tab, tab_cp, tab_end, &mut f0)?;
    if fsz == 0 {
        return Ok(None);
    }
    let mut cp = tab_cp + fsz;
    if cp >= tab_end {
        return Ok(None);
    }
    let s3_fast_on = in_size >= 100_000;
    for i in 0..256 {
        if f0[i] == 0 {
            continue;
        }
        let mut f = [0u32; 256];
        let (fsz, t) = decode_freq_d(tab, cp, tab_end, &f0, &mut f)?;
        if fsz == 0 {
            return Ok(None);
        }
        cp += fsz;
        if t == 0 {
            continue;
        }
        normalise_freq_shift(&mut f, t, 1 << shift);
        let mut x = 0u32;
        for j in 0..256 {
            if f[j] == 0 {
                continue;
            }
            if f[j] > (1u32 << shift).wrapping_sub(x) {
                return Ok(None);
            }
            if shift == TF_SHIFT_O1_FAST && s3_fast_on {
                for y in 0..f[j] {
                    let v = (f[j] << (shift + 8)) | (y << 8) | j as u32;
                    sfb.put((i * 1024 + (y + x) as usize) * 4, &v.to_le_bytes())?;
                }
            } else {
                sfb.fill(i * stride + x as usize, f[j] as usize, j as u8)?;
                let mut e = [0u8; 4];
                e[..2].copy_from_slice(&(f[j] as u16).to_le_bytes());
                e[2..].copy_from_slice(&(x as u16).to_le_bytes());
                fb.put((i * 256 + j) * 4, &e)?;
            }
            x += f[j];
        }
        if x != 1 << shift {
            return Ok(None);
        }
    }
    if c_freq.is_some() {
        cp = after;
    }
    if cp + 16 > in_size {
        return Ok(None);
    }
    let mut r = [0u32; 4];
    for v in &mut r {
        *v = le32(input, cp)?;
        cp += 4;
        if *v < L16 {
            return Ok(None);
        }
    }
    let out_sz = out_sz as usize;
    let isz4 = out_sz >> 2;
    let mut out = zeroed(out_sz)?;
    let mut l = [0usize; 4];
    let step_fb = |l: usize, s: &mut u32, sh: u32, sfb: &Scratch, fb: &Scratch| -> R<u8> {
        let mask = (1u32 << sh) - 1;
        let m = *s & mask;
        let c = sfb.get8(l * stride + m as usize)?;
        let at = (l * 256 + usize::from(c)) * 4;
        let (ff, bb) = (u32::from(fb.get16(at)?), u32::from(fb.get16(at + 2)?));
        *s = ff.wrapping_mul(*s >> sh).wrapping_add(m).wrapping_sub(bb);
        Ok(c)
    };
    let step_s3 = |l: usize, s: &mut u32, sfb: &Scratch| -> R<u8> {
        let mask = (1u32 << TF_SHIFT_O1_FAST) - 1;
        let v = sfb.get32((l * 1024 + (*s & mask) as usize) * 4)?;
        let ff = (v >> (TF_SHIFT_O1_FAST + 8)) as u16;
        let bb = (v >> 8) & mask;
        *s = u32::from(ff)
            .wrapping_mul(*s >> TF_SHIFT_O1_FAST)
            .wrapping_add(bb);
        Ok(v as u8)
    };
    let mode_sh = if shift == TF_SHIFT_O1 {
        TF_SHIFT_O1
    } else {
        TF_SHIFT_O1_FAST
    };
    let use_s3 = shift != TF_SHIFT_O1 && s3_fast_on;
    for i0 in 0..isz4 {
        for k in 0..4 {
            let c = if use_s3 {
                step_s3(l[k], &mut r[k], &sfb)?
            } else {
                step_fb(l[k], &mut r[k], mode_sh, &sfb, &fb)?
            };
            out[k * isz4 + i0] = c;
            l[k] = usize::from(c);
        }
        for v in &mut r {
            renorm(v, input, &mut cp, in_size);
        }
    }
    for o in &mut out[4 * isz4..] {
        let c = if use_s3 {
            step_s3(l[3], &mut r[3], &sfb)?
        } else {
            step_fb(l[3], &mut r[3], mode_sh, &sfb, &fb)?
        };
        *o = c;
        renorm(&mut r[3], input, &mut cp, in_size);
        l[3] = usize::from(c);
    }
    Ok(Some(out))
}

/// `rans_enc_func` (rANS_static4x16pr.c 941-1016): X_32 picks the 32-way coders.
/// The quick encoders write what the plain ones do; where they do not go to the end (no room,
/// an input too short) the plain ones say what C does.
fn enc_func(simd: bool, order: i32, input: &[u8], out: &mut [u8], odd: bool) -> R<Option<usize>> {
    if !input.is_empty() && input.len() <= INT_MAX as usize {
        let done = match (simd, order & 1 != 0) {
            (false, false) => rans_fast::compress_o0::<4>(input, out, odd),
            (false, true) => rans_fast::compress_o1::<4>(input, out, odd),
            (true, false) => rans_fast::compress_o0::<32>(input, out, odd),
            (true, true) => rans_fast::compress_o1::<32>(input, out, odd),
        };
        if done.is_some() {
            return Ok(done);
        }
    }
    match (simd, order & 1 != 0) {
        (false, false) => compress_o0(input, out, odd),
        (false, true) => compress_o1(input, out, odd),
        (true, false) => rans32x16::compress_o0(input, out, odd),
        (true, true) => rans32x16::compress_o1(input, out, odd),
    }
}

/// `rans_dec_func` (rANS_static4x16pr.c 1018-1068) into `out` (`out_sz` bytes, whatever they
/// hold): false where C returns NULL. The quick decoders do a well-formed stream; the plain
/// ones judge anything else.
fn dec_func(simd: bool, order: i32, input: &[u8], out: &mut [u8]) -> R<bool> {
    let out_sz = len32(out)?;
    if out_sz >= INT_MAX {
        return Ok(false);
    }
    let order1 = order & 1 != 0;
    let done = match (simd, order1) {
        (false, false) => rans_fast::uncompress_o0::<4>(input, out),
        (false, true) => rans_fast::uncompress_o1::<4>(input, out),
        (true, false) => rans_fast::uncompress_o0::<32>(input, out),
        (true, true) => rans_fast::uncompress_o1::<32>(input, out),
    };
    if done {
        return Ok(true);
    }
    let plain = match (simd, order1) {
        (false, false) => uncompress_o0(input, out_sz),
        (false, true) => uncompress_o1(input, out_sz),
        (true, false) => rans32x16::uncompress_o0(input, out_sz),
        (true, true) => rans32x16::uncompress_o1(input, out_sz),
    }?;
    let Some(v) = plain else {
        return Ok(false);
    };
    out.copy_from_slice(&v);
    Ok(true)
}

thread_local!(
    /// The literals of a run-length coded or the packed bytes of a bit-packed stream, kept
    /// from call to call (`htscodecs_tls_alloc`).
    static SCRATCH: Cell<Vec<u8>> = const { Cell::new(Vec::new()) }
);

/// At least `n` bytes of scratch memory, whatever they hold.
fn scratch(n: usize) -> R<Vec<u8>> {
    let mut v = SCRATCH.take();
    if v.len() < n {
        if !crate::room::grow(&mut v, n) {
            return Err(CodecError::Failed("out of memory"));
        }
        v.resize(n, 0);
    }
    Ok(v)
}

/// `rans_compress_to_4x16` (rANS_static4x16pr.c 1203-1579) into `out` (`*out_size` bytes,
/// at an odd address when `odd`): the bytes used, or `None` where C returns NULL.
fn compress_to(input: &[u8], out: &mut [u8], odd: bool, order: i32) -> R<Option<usize>> {
    let mut in_size = len32(input)?;
    if in_size > INT_MAX || out.is_empty() {
        return Ok(None);
    }
    let mut order = order;
    let cap = out.len();
    let out_end = cap;
    if order & SIMD_AUTO != 0 && in_size >= 50_000 && order & X_STRIPE == 0 {
        order |= X_32;
    }
    if in_size <= 20 {
        order &= !X_STRIPE;
    }
    if in_size <= 1000 {
        order &= !X_32;
    }
    if order & X_STRIPE != 0 {
        let mut nn = ((order >> 8) & 0xff) as u32;
        if nn == 0 {
            nn = 4;
        }
        if nn > in_size {
            nn = in_size;
        }
        let n = nn as usize;
        let mut part_len = vec![0usize; n];
        let mut idx = vec![0usize; n];
        for i in 0..n {
            part_len[i] = (in_size / nn + u32::from(in_size % nn > i as u32)) as usize;
            idx[i] = if i > 0 {
                idx[i - 1] + part_len[i - 1]
            } else {
                0
            };
        }
        let mut transposed = vec![0u8; input.len()];
        for (p, &b) in input.iter().enumerate() {
            transposed[idx[p % n] + p / n] = b;
        }
        out[0] = (order & !X_NOSZ) as u8;
        let mut c_meta_len = 1usize;
        c_meta_len += var_put_u32(out, c_meta_len, Some(out_end), in_size)?;
        if c_meta_len >= cap {
            return Ok(None);
        }
        out[c_meta_len] = nn as u8;
        c_meta_len += 1;
        let mut out_best: Vec<u8> = Vec::new();
        let out2_start = 7 + 5 * n;
        let mut out2 = out2_start;
        for i in 0..n {
            let m = [ORDER, 64, 128, 0];
            let mut best_sz = INT_MAX;
            let part = &transposed[idx[i]..idx[i] + part_len[i]];
            for mj in m {
                if order & mj != mj {
                    continue;
                }
                if order & STRIPE_NO0 != 0 && mj & 1 == 0 {
                    continue;
                }
                if out2 > cap {
                    continue; // an error, but caught in best_sz check later
                }
                let r = compress_to(
                    part,
                    &mut out[out2..cap],
                    odd ^ (out2 & 1 == 1),
                    mj | X_NOSZ | (order & X_32),
                )?;
                if let Some(olen2) = r
                    && olen2 != 0
                    && best_sz > olen2 as u32
                {
                    best_sz = olen2 as u32;
                    out_best.clear();
                    out_best.extend_from_slice(&out[out2..out2 + olen2]);
                }
            }
            if best_sz == INT_MAX {
                return Ok(None);
            }
            let olen2 = best_sz as usize;
            out.get_mut(out2..out2 + olen2)
                .ok_or(OOB_WRITE)?
                .copy_from_slice(&out_best);
            out2 += olen2;
            c_meta_len += var_put_u32(out, c_meta_len, Some(out_end), best_sz)?;
        }
        if c_meta_len + (out2 - out2_start) > cap {
            return Err(OOB_WRITE);
        }
        out.copy_within(out2_start..out2, c_meta_len);
        return Ok(Some(c_meta_len + out2 - out2_start));
    }
    if order & X_CAT != 0 {
        out[0] = X_CAT as u8;
        let c_meta_len = 1 + var_put_u32(out, 1, Some(out_end), in_size)?;
        if c_meta_len + in_size as usize > cap {
            return Ok(None);
        }
        out[c_meta_len..c_meta_len + input.len()].copy_from_slice(input);
        return Ok(Some(c_meta_len + input.len()));
    }
    let do_pack = order & X_PACK != 0;
    let do_rle = order & X_RLE != 0;
    let no_size = order & X_NOSZ;
    let mut do_simd = order & X_32 != 0;
    out[0] = order as u8;
    let mut c_meta_len = 1usize;
    if no_size == 0 {
        c_meta_len += var_put_u32(out, 1, Some(out_end), in_size)?;
    }
    let mut ord = order & 3;
    // *out_size as C shrinks it
    let mut out_size = cap;
    let mut cur: std::borrow::Cow<'_, [u8]> = std::borrow::Cow::Borrowed(input);
    if do_pack && in_size != 0 {
        if c_meta_len + 256 > out_size {
            return Ok(None);
        }
        match hts_pack(&cur, out, c_meta_len)? {
            None => {
                out[0] &= !(X_PACK as u8);
            }
            Some((pmeta_len, packed)) => {
                in_size = packed.len() as u32;
                cur = std::borrow::Cow::Owned(packed);
                c_meta_len += pmeta_len;
                let sz = var_put_u32(out, c_meta_len, Some(out_end), in_size)?;
                c_meta_len += sz;
                out_size -= sz;
                if do_simd && in_size < 32 {
                    do_simd = false;
                    out[0] &= !(X_32 as u8);
                }
            }
        }
    } else if do_pack {
        out[0] &= !(X_PACK as u8);
    }
    if do_rle && in_size != 0 {
        let most = 0.99 * f64::from(in_size);
        let done = hts_rle_encode_below(&cur, most)?.map(|(lits, runs, syms)| {
            let mut meta = Vec::with_capacity(runs.len() + syms.len() + 1);
            meta.push(syms.len() as u8);
            meta.extend_from_slice(&syms);
            meta.extend_from_slice(&runs);
            (lits, meta)
        });
        let (lits, meta) = done.unwrap_or_default();
        let rmeta_len = meta.len() as u32;
        let rle_len = lits.len() as u64;
        if meta.is_empty() || (rle_len + u64::from(rmeta_len)) as f64 >= most {
            out[0] &= !(X_RLE as u8);
        } else {
            let mut sz = var_put_u32(out, c_meta_len, Some(out_end), rmeta_len.wrapping_mul(2))?;
            sz += var_put_u32(out, c_meta_len + sz, Some(out_end), rle_len as u32)?;
            if c_meta_len + sz + 5 > out_size {
                return Ok(None);
            }
            let at = c_meta_len + sz + 5;
            if do_simd && (rmeta_len < 32 || rle_len < 32) {
                do_simd = false;
                out[0] &= !(X_32 as u8);
            }
            let Some(mut c_rmeta_len) = enc_func(
                do_simd,
                0,
                &meta,
                &mut out[at..out_size],
                odd ^ (at & 1 == 1),
            )?
            else {
                return Ok(None);
            };
            let sz2;
            if (c_rmeta_len as u64) < u64::from(rmeta_len) {
                sz2 = var_put_u32(out, c_meta_len + sz, Some(out_end), c_rmeta_len as u32)?;
                out.copy_within(at..at + c_rmeta_len, c_meta_len + sz + sz2);
            } else {
                sz = var_put_u32(
                    out,
                    c_meta_len,
                    Some(out_end),
                    rmeta_len.wrapping_mul(2) | 1,
                )?;
                sz2 = var_put_u32(out, c_meta_len + sz, Some(out_end), rle_len as u32)?;
                out.get_mut(c_meta_len + sz + sz2..c_meta_len + sz + sz2 + meta.len())
                    .ok_or(OOB_WRITE)?
                    .copy_from_slice(&meta);
                c_rmeta_len = meta.len();
            }
            c_meta_len += sz + sz2 + c_rmeta_len;
            in_size = lits.len() as u32;
            cur = std::borrow::Cow::Owned(lits);
        }
    } else if do_rle {
        out[0] &= !(X_RLE as u8);
    }
    if c_meta_len > out_size {
        return Ok(None);
    }
    out_size -= c_meta_len;
    if ord != 0 && in_size < 8 {
        out[0] &= !1;
        ord &= !1;
    }
    let at = c_meta_len;
    let Some(mut used) = enc_func(
        do_simd,
        ord,
        &cur,
        &mut out[at..at + out_size],
        odd ^ (at & 1 == 1),
    )?
    else {
        return Ok(None);
    };
    if used >= in_size as usize {
        out[0] &= !3;
        out[0] |= (X_CAT | no_size) as u8;
        if c_meta_len + in_size as usize > out_end {
            return Ok(None);
        }
        out[c_meta_len..c_meta_len + cur.len()].copy_from_slice(&cur);
        used = in_size as usize;
    }
    Ok(Some(used + c_meta_len))
}

/// `rans_compress_to_4x16` with a caller's buffer of `out_size` bytes: the bytes used.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL (input over `INT_MAX`, too small a buffer).
pub fn rans_compress_to_4x16(input: &[u8], out_size: u32, order: i32) -> R<Vec<u8>> {
    let size = out_size as usize;
    // the room is kept from call to call; an encoder reads only what it has written
    let mut out = WORDS.take();
    if out.len() < size {
        out.resize(size, 0);
    }
    let v = compress_to(input, &mut out[..size], false, order)?.map(|n| out[..n].to_vec());
    if out.len() <= KEPT_WORDS {
        WORDS.set(out);
    }
    v.ok_or(CodecError::Failed("rANS Nx16 encode"))
}

/// What [`same_as_order`] has found out about an input.
#[derive(Debug, Default)]
pub(crate) struct Facts {
    few_symbols: Option<bool>,
    runs: Option<bool>,
}

/// The order without the forms that [`rans_compress_4x16`] drops for this input (X_PACK for
/// more than 16 symbols, X_RLE that does not pay): the two write the same bytes, so a caller
/// that tries several orders need not try both.
pub(crate) fn same_as_order(input: &[u8], order: i32, facts: &mut Facts) -> i32 {
    let mut order = order;
    if order & X_STRIPE != 0 || input.is_empty() {
        return order;
    }
    if order & X_PACK != 0 {
        if *facts.few_symbols.get_or_insert_with(|| packable(input)) {
            return order;
        }
        order &= !X_PACK;
    }
    if order & X_RLE != 0
        && !*facts
            .runs
            .get_or_insert_with(|| rle_may_pay(input, 0.99 * input.len() as f64))
    {
        order &= !X_RLE;
    }
    order
}

/// The most room for words that is kept.
const KEPT_WORDS: usize = 64 << 20;

thread_local!(
    /// The output buffer of [`rans_compress_to_4x16`].
    static WORDS: Cell<Vec<u8>> = const { Cell::new(Vec::new()) }
);

/// `rans_compress_4x16` (rANS_static4x16pr.c 1581-1584): into a buffer of
/// [`rans_compress_bound_4x16`] bytes.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL.
pub fn rans_compress_4x16(input: &[u8], order: i32) -> R<Vec<u8>> {
    let in_size = len32(input)?;
    if in_size > INT_MAX {
        return Err(CodecError::Failed("input over INT_MAX"));
    }
    rans_compress_to_4x16(input, rans_compress_bound_4x16(in_size, order), order)
}

/// `rans_uncompress_to_4x16` (rANS_static4x16pr.c 1586-1866). `out_cap` is the caller's
/// buffer (`None` for NULL, then `max_out` caps what the stream may declare).
fn uncompress_to(
    input: &[u8],
    out_cap: Option<u32>,
    max_out: usize,
    depth: u32,
) -> R<Option<Vec<u8>>> {
    let in_size = input.len();
    if in_size == 0 {
        return Ok(None);
    }
    if i32::from(input[0]) & X_STRIPE != 0 {
        if depth >= MAX_DEPTH {
            return Err(CodecError::TooLarge);
        }
        let mut c_meta_len = 1usize;
        let (ulen, n1) = var_get_u32(input, c_meta_len, Some(in_size))?;
        c_meta_len += n1;
        if c_meta_len >= in_size {
            return Ok(None);
        }
        let nn = u32::from(input[c_meta_len]);
        c_meta_len += 1;
        if nn < 1 {
            return Ok(None);
        }
        let cap = match out_cap {
            None => {
                if ulen >= INT_MAX {
                    return Ok(None);
                }
                if ulen as usize > max_out {
                    return Err(CodecError::TooLarge);
                }
                ulen
            }
            Some(c) => c,
        };
        if ulen != cap {
            return Ok(None);
        }
        let n = nn as usize;
        let (mut ulen_n, mut clen_n) = (vec![0u32; n], vec![0u32; n]);
        let mut clen_tot = 0u64;
        for i in 0..n {
            ulen_n[i] = ulen / nn + u32::from(ulen % nn > i as u32);
            let (c, k) = var_get_u32(input, c_meta_len, Some(in_size))?;
            clen_n[i] = c;
            c_meta_len += k;
            clen_tot += u64::from(c);
            if c_meta_len > in_size || c as usize > in_size || c < 1 {
                return Ok(None);
            }
        }
        if c_meta_len as u64 + clen_tot > in_size as u64 {
            return Ok(None);
        }
        let in_size = c_meta_len + clen_tot as usize;
        // unstripe (utils.h 79-143): round robin over the parts, each as it comes
        let mut out = zeroed(ulen as usize)?;
        for i in 0..n {
            if in_size < c_meta_len {
                return Ok(None);
            }
            let Some(v) = uncompress_to(
                &input[c_meta_len..in_size],
                Some(ulen_n[i]),
                ulen_n[i] as usize,
                depth + 1,
            )?
            else {
                return Ok(None);
            };
            if v.len() != ulen_n[i] as usize {
                return Ok(None);
            }
            if n == 4 {
                // the usual one: every 4th byte
                let (rounds, rest) = out.as_chunks_mut::<4>();
                for (r, &b) in rounds.iter_mut().zip(&v) {
                    r[i] = b;
                }
                if let (Some(o), Some(&b)) = (rest.get_mut(i), v.get(rounds.len())) {
                    *o = b;
                }
            } else if let Some(from) = out.get_mut(i..) {
                for (o, &b) in from.iter_mut().step_by(n).zip(&v) {
                    *o = b;
                }
            }
            c_meta_len += clen_n[i] as usize;
        }
        return Ok(Some(out));
    }
    let order = i32::from(input[0]);
    let in_end = in_size;
    let mut p = 1usize;
    let do_pack = order & X_PACK != 0;
    let do_rle = order & X_RLE != 0;
    let do_cat = order & X_CAT != 0;
    let no_size = order & X_NOSZ != 0;
    let do_simd = order & X_32 != 0;
    let ord = order & 1;
    let osz = if no_size {
        out_cap.unwrap_or(0)
    } else {
        let (v, sz) = var_get_u32(input, p, Some(in_end))?;
        p += sz;
        v
    };
    if no_size && out_cap.is_none() {
        return Ok(None); // Need one or the other
    }
    match out_cap {
        None if osz as usize > max_out => return Err(CodecError::TooLarge),
        Some(c) if c < osz => return Ok(None),
        _ => {}
    }
    let out_size = osz as usize;
    // C's tmp1, tmp2 and tmp3 are the entropy coder's, the run-length step's and the
    // unpacking's output: out itself, or tmp when another step follows
    let mut out = zeroed(out_size)?;
    let mut tmp = if do_pack || do_rle {
        scratch(out_size)?
    } else {
        Vec::new()
    };
    let first_in_tmp = do_pack != do_rle;
    let mut tmp1_size = osz;
    let mut map = [0u8; 16];
    let mut npacked_sym = 0;
    let mut unpacked_sz = 0u64;
    if do_pack {
        let (c_meta_size, nsym) = hts_unpack_meta(&input[p..in_end], &mut map);
        if c_meta_size == 0 {
            return Ok(None);
        }
        npacked_sym = nsym;
        unpacked_sz = u64::from(osz);
        p += c_meta_size;
        let (osz2, sz) = var_get_u32(input, p, Some(in_end))?;
        p += sz;
        if osz2 > tmp1_size {
            return Ok(None);
        }
        tmp1_size = osz2;
    }
    // the RLE meta: in the input (raw) or decoded
    let mut meta_owned: Option<Vec<u8>> = None;
    let mut meta_at = 0usize;
    let mut u_meta_size = 0u32;
    if do_rle {
        let (u, s1) = var_get_u32(input, p, Some(in_end))?;
        let (rle_len, s2) = var_get_u32(input, p + s1, Some(in_end))?;
        let mut sz = s1 + s2;
        u_meta_size = u;
        if rle_len > tmp1_size {
            return Ok(None); // should never grow
        }
        let c_meta_size;
        if u_meta_size & 1 != 0 {
            meta_at = p + sz;
            let avail = (in_end - meta_at) as u64;
            u_meta_size = if u64::from(u_meta_size / 2) > avail {
                avail as u32
            } else {
                u_meta_size / 2
            };
            c_meta_size = u_meta_size;
        } else {
            let (c, s3) = var_get_u32(input, p + sz, Some(in_end))?;
            sz += s3;
            c_meta_size = c;
            u_meta_size /= 2;
            if u64::from(u_meta_size) > u64::from(osz) + 257 {
                return Err(CodecError::TooLarge);
            }
            let mut m = zeroed(u_meta_size as usize)?;
            if !dec_func(do_simd, 0, &input[p + sz..in_end], &mut m)? {
                return Ok(None);
            }
            meta_owned = Some(m);
        }
        let adv = c_meta_size.wrapping_add(sz as u32) as usize;
        if adv > in_end - p {
            return Ok(None);
        }
        p += adv;
        tmp1_size = rle_len;
    }
    if p < in_end {
        let rest = &input[p..in_end];
        if do_cat {
            if tmp1_size as usize > rest.len() || tmp1_size as usize > out_size {
                return Ok(None);
            }
            let to = if first_in_tmp { &mut tmp } else { &mut out };
            to[..tmp1_size as usize].copy_from_slice(&rest[..tmp1_size as usize]);
        } else {
            // C never asks for more than its buffer holds (tmp1_size <= osz)
            let to = if first_in_tmp { &mut tmp } else { &mut out };
            let to = to.get_mut(..tmp1_size as usize).ok_or(OOB_WRITE)?;
            if !dec_func(do_simd, ord, rest, to)? {
                return Ok(None);
            }
        }
    } else {
        tmp1_size = 0;
    }
    let mut tmp2_size = tmp1_size as usize;
    let mut tmp3_size = tmp2_size;
    if do_rle {
        if u_meta_size == 0 {
            return Ok(None);
        }
        let meta: &[u8] = match &meta_owned {
            Some(m) => m,
            None => &input[meta_at..meta_at + u_meta_size as usize],
        };
        let nsyms = if meta[0] != 0 {
            usize::from(meta[0])
        } else {
            256
        };
        if (u_meta_size as usize) < 1 + nsyms {
            return Ok(None);
        }
        let (src, dst) = if first_in_tmp {
            (&tmp, &mut out)
        } else {
            (&out, &mut tmp)
        };
        let Some(n) = hts_rle_decode(
            &src[..tmp1_size as usize],
            &meta[1 + nsyms..u_meta_size as usize],
            &meta[1..=nsyms],
            &mut dst[..out_size],
        )?
        else {
            return Ok(None);
        };
        tmp2_size = n;
        tmp3_size = n;
    }
    if do_pack {
        if npacked_sym == 1 {
            unpacked_sz = tmp2_size as u64;
        }
        // tmp2 is the tmp buffer and tmp3 is out whenever PACK is on
        if !hts_unpack(&tmp[..tmp2_size], &mut out, unpacked_sz, npacked_sym, &map)? {
            return Ok(None);
        }
        tmp3_size = unpacked_sz as usize;
    }
    if !tmp.is_empty() {
        SCRATCH.set(tmp);
    }
    out.truncate(tmp3_size);
    Ok(Some(out))
}

/// `rans_uncompress_to_4x16` with a caller's buffer of `out_size` bytes.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL; [`CodecError::Undefined`] where C's
/// behaviour is undefined.
pub fn rans_uncompress_to_4x16(input: &[u8], out_size: u32) -> R<Vec<u8>> {
    len32(input)?;
    uncompress_to(input, Some(out_size), out_size as usize, 0)?
        .ok_or(CodecError::Failed("malformed rANS Nx16 stream"))
}

/// `rans_uncompress_4x16` (rANS_static4x16pr.c 1868-1871): the output is allocated from
/// the size in the stream, which must not exceed `max_out` (D15).
///
/// # Errors
/// As [`rans_uncompress_to_4x16`], plus [`CodecError::TooLarge`].
pub fn rans_uncompress_4x16(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    len32(input)?;
    uncompress_to(input, None, max_out, 0)?.ok_or(CodecError::Failed("malformed rANS Nx16 stream"))
}
