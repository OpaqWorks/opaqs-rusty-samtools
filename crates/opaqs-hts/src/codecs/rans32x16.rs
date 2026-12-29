//! The scalar `rANS_static32x16pr.c` (htscodecs 1.6.7): the 32-state coders behind the
//! X_32 flag of rANS Nx16, with `decode_freq1` and `rans_F_to_s3` of
//! `rANS_static16_int.h`.
//!
//! The SIMD files (`_sse4`, `_avx2`, `_avx512`, `_neon`) are not ported: they assign the
//! same symbol to the same state in the same order, renormalise with the same compare,
//! update with the same reciprocal arithmetic and write the same words (their decoders
//! must read the scalar encoder's output), so the bytes are the scalar bytes. The
//! scalar encoder's two loop shapes (`low_ent` or not) also write the same bytes; the
//! branchless shape, with its unconditional 2-byte store below `ptr`, is the one kept.

use super::rans_nx16::{
    EncSym, L16, MAGIC2, Scratch, Syms1, TF_SHIFT, TF_SHIFT_O1, TF_SHIFT_O1_FAST, TOTFREQ,
    decode_alphabet, decode_freq, decode_freq_d, enc_sym, encode_freq, encode_freq1, finish, flush,
    normalise_freq, normalise_freq_shift, o1_table, put, rans_compress_bound_4x16, renorm, round2,
};
use super::utils::hist8;
use super::{R, le32, len32, table256, zeroed};

const NX: usize = 32;
const INT_MAX: u32 = i32::MAX as u32;

/// `rans_compress_O0_32x16` (rANS_static32x16pr.c 67-252).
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
    // hist8e: the same counts; its entropy only picks the loop shape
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
    let mut r = [L16; NX];
    let n = input.len();
    let rem = n & (NX - 1);
    for z in (0..rem).rev() {
        put(
            &mut r[z],
            out,
            &mut ptr,
            &syms[usize::from(input[n - (rem - z)])],
        )?;
    }
    let mut i = n & !(NX - 1);
    while i > 0 {
        for z in (0..NX).rev() {
            put(
                &mut r[z],
                out,
                &mut ptr,
                &syms[usize::from(input[i - NX + z])],
            )?;
        }
        i -= NX;
    }
    for z in (0..NX).rev() {
        flush(r[z], out, &mut ptr)?;
    }
    finish(out, tab_size, ptr, out_end).map(Some)
}

/// `rans_F_to_s3` (rANS_static16_int.h 540-551): symbols that do not fit are skipped;
/// `true` (C's 1) unless the table is exactly full.
fn rans_f_to_s3(f: &[u32; 256], shift: u32, s3: &mut [u32]) -> bool {
    let mut x = 0u32;
    for j in 0..256u32 {
        let fj = f[j as usize];
        if fj != 0 && fj <= (1u32 << shift).wrapping_sub(x) {
            let base = fj.wrapping_shl(shift + 8) | j;
            for y in 0..fj {
                s3[x as usize] = base.wrapping_add(y << 8);
                x += 1;
            }
        }
    }
    x != 1 << shift
}

/// `rans_uncompress_O0_32x16` (rANS_static32x16pr.c 254-408).
pub(crate) fn uncompress_o0(input: &[u8], out_sz: u32) -> R<Option<Vec<u8>>> {
    let in_size = input.len();
    if in_size < 16 || out_sz >= INT_MAX {
        return Ok(None);
    }
    let mut f = [0u32; 256];
    let (fsz, fsum) = decode_freq(input, 0, in_size, &mut f)?;
    if fsz == 0 {
        return Ok(None);
    }
    let mut cp = fsz;
    normalise_freq_shift(&mut f, fsum, TOTFREQ);
    let mut s3 = vec![0u32; TOTFREQ as usize];
    if rans_f_to_s3(&f, TF_SHIFT, &mut s3) {
        return Ok(None);
    }
    if in_size - cp < NX * 4 {
        return Ok(None);
    }
    let mut r = [0u32; NX];
    for v in &mut r {
        *v = le32(input, cp)?;
        cp += 4;
        if *v < L16 {
            return Ok(None);
        }
    }
    let out_sz = out_sz as usize;
    let out_end = out_sz & !(NX - 1);
    let mask = TOTFREQ - 1;
    let mut out = zeroed(out_sz)?;
    for (i, o) in out[..out_end].iter_mut().enumerate() {
        let s = &mut r[i % NX];
        let v = s3[(*s & mask) as usize];
        *s = (v >> (TF_SHIFT + 8))
            .wrapping_mul(*s >> TF_SHIFT)
            .wrapping_add((v >> 8) & mask);
        *o = v as u8;
        renorm(s, input, &mut cp, in_size);
    }
    for z in 0..out_sz & (NX - 1) {
        out[out_end + z] = s3[(r[z] & mask) as usize] as u8;
    }
    Ok(Some(out))
}

/// `rans_compress_O1_32x16` (rANS_static32x16pr.c 410-521).
pub(crate) fn compress_o1(input: &[u8], out: &mut [u8], odd: bool) -> R<Option<usize>> {
    let in_size = len32(input)?;
    // int bound: the same value for inputs below INT_MAX
    let mut bound = rans_compress_bound_4x16(in_size, 1).wrapping_sub(20) as usize;
    if (in_size as usize) < NX {
        return Ok(None); // force O0 instead
    }
    if bound > out.len() {
        return Ok(None);
    }
    if odd {
        bound -= 1;
    }
    let out_end = bound;
    let mut syms: Box<Syms1> = table256(EncSym::default());
    let Some((_, tab_size)) = encode_freq1(input, NX, &mut syms, out, 0)? else {
        return Ok(None);
    };
    let mut r = [L16; NX];
    let mut ptr = out_end;
    let n = input.len();
    let isz4 = (n / NX) as i64;
    let mut i_n = [0i64; NX];
    let mut l_n = [0u8; NX];
    for z in 0..NX {
        i_n[z] = (z as i64 + 1) * isz4 - 2;
        l_n[z] = input[(i_n[z] + 1) as usize];
    }
    let z = NX - 1;
    l_n[z] = input[n - 1];
    i_n[z] = n as i64 - 2;
    while i_n[z] > NX as i64 * isz4 - 2 {
        let c = input[i_n[z] as usize];
        put(
            &mut r[z],
            out,
            &mut ptr,
            &syms[usize::from(c)][usize::from(l_n[z])],
        )?;
        l_n[z] = c;
        i_n[z] -= 1;
    }
    while i_n[0] >= 0 {
        for z in (0..NX).rev() {
            let c = input[i_n[z] as usize];
            put(
                &mut r[z],
                out,
                &mut ptr,
                &syms[usize::from(c)][usize::from(l_n[z])],
            )?;
            l_n[z] = c;
            i_n[z] -= 1;
        }
    }
    for z in (0..NX).rev() {
        put(&mut r[z], out, &mut ptr, &syms[0][usize::from(l_n[z])])?;
    }
    for z in (0..NX).rev() {
        flush(r[z], out, &mut ptr)?;
    }
    finish(out, tab_size, ptr, out_end).map(Some)
}

/// `decode_freq1` (rANS_static16_int.h 468-538) as the 32x16 decoder calls it: with
/// `s3 = NULL`, `s3F` over the start of the scratch memory and `fb` at `fb_base`.
/// Bytes read, 0 on failure (whatever the tables hold by then stays).
fn decode_freq1(
    tab: &[u8],
    cp0: usize,
    cp_end: usize,
    shift: u32,
    mem: &mut Scratch,
    stride: usize,
    fb_base: usize,
) -> R<usize> {
    let mut f0 = [0u32; 256];
    let fsz = decode_alphabet(tab, cp0, cp_end, &mut f0)?;
    if fsz == 0 {
        return Ok(0);
    }
    let mut cp = cp0 + fsz;
    if cp >= cp_end {
        return Ok(0);
    }
    mem.put(fb_base + 2, &[0, 0])?; // fb[0][0].b = 0
    mem.put(0, &[0, 0, 0, 0])?; // s3F[0][0] = 0
    for i in 0..256 {
        if f0[i] == 0 {
            continue;
        }
        let mut f = [0u32; 256];
        let (fsz, t) = decode_freq_d(tab, cp, cp_end, &f0, &mut f)?;
        if fsz == 0 {
            return Ok(0);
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
                return Ok(0);
            }
            if shift == TF_SHIFT_O1 {
                mem.fill(i * stride + x as usize, f[j] as usize, j as u8)?;
                let mut e = [0u8; 4];
                e[..2].copy_from_slice(&(f[j] as u16).to_le_bytes());
                e[2..].copy_from_slice(&(x as u16).to_le_bytes());
                mem.put(fb_base + (i * 256 + j) * 4, &e)?;
            } else if shift == TF_SHIFT_O1_FAST {
                for y in 0..f[j] {
                    let v = (f[j] << (shift + 8)) | (y << 8) | j as u32;
                    mem.put((i * 1024 + (y + x) as usize) * 4, &v.to_le_bytes())?;
                }
            }
            x += f[j];
        }
        if x != 1 << shift {
            return Ok(0);
        }
    }
    Ok(cp - cp0)
}

/// `rans_uncompress_O1_32x16` (rANS_static32x16pr.c 527-754). The table decoder's result
/// is not checked, as in C.
pub(crate) fn uncompress_o1(input: &[u8], out_sz: u32) -> R<Option<Vec<u8>>> {
    let in_size = input.len();
    if in_size < NX * 4 || out_sz >= INT_MAX {
        return Ok(None);
    }
    let stride = if input[0] >> 4 == TF_SHIFT_O1 as u8 {
        (1 << TF_SHIFT_O1) + MAGIC2
    } else {
        (1 << TF_SHIFT_O1_FAST) + MAGIC2
    };
    // sfb_: 256 rows, then fb (fb_t[256][256]) at sfb[256]; s3 over the start
    let mut mem = Scratch::new(256 * ((1 << TF_SHIFT_O1) + MAGIC2 + 256 * 4));
    let fb_base = 256 * stride;
    let shift = u32::from(input[0] >> 4);
    let Some((c_freq, tab_cp, tab_end, after)) = o1_table(input)? else {
        return Ok(None);
    };
    let tab: &[u8] = c_freq.as_deref().unwrap_or(input);
    let used = decode_freq1(tab, tab_cp, tab_end, shift, &mut mem, stride, fb_base)?;
    let mut cp = if c_freq.is_some() {
        after
    } else {
        tab_cp + used
    };
    if in_size - cp < NX * 4 {
        return Ok(None);
    }
    let mut r = [0u32; NX];
    for v in &mut r {
        *v = le32(input, cp)?;
        cp += 4;
        if *v < L16 {
            return Ok(None);
        }
    }
    let out_sz = out_sz as usize;
    let isz4 = out_sz / NX;
    let mut out = zeroed(out_sz)?;
    let mut l = [0usize; NX];
    let step = |l: usize, s: &mut u32, mem: &Scratch| -> R<u8> {
        if shift == TF_SHIFT_O1 {
            let m = *s & ((1 << TF_SHIFT_O1) - 1);
            let c = mem.get8(l * stride + m as usize)?;
            let at = fb_base + (l * 256 + usize::from(c)) * 4;
            let (ff, bb) = (u32::from(mem.get16(at)?), u32::from(mem.get16(at + 2)?));
            *s = ff
                .wrapping_mul(*s >> TF_SHIFT_O1)
                .wrapping_add(m.wrapping_sub(bb));
            Ok(c)
        } else {
            let mask = (1u32 << TF_SHIFT_O1_FAST) - 1;
            let v = mem.get32((l * 1024 + (*s & mask) as usize) * 4)?;
            *s = (v >> (TF_SHIFT_O1_FAST + 8))
                .wrapping_mul(*s >> TF_SHIFT_O1_FAST)
                .wrapping_add((v >> 8) & mask);
            Ok(v as u8)
        }
    };
    for i0 in 0..isz4 {
        for z in 0..NX {
            let c = step(l[z], &mut r[z], &mem)?;
            out[z * isz4 + i0] = c;
            l[z] = usize::from(c);
            renorm(&mut r[z], input, &mut cp, in_size);
        }
    }
    for o in &mut out[NX * isz4..] {
        let c = step(l[NX - 1], &mut r[NX - 1], &mem)?;
        *o = c;
        l[NX - 1] = usize::from(c);
        renorm(&mut r[NX - 1], input, &mut cp, in_size);
    }
    Ok(Some(out))
}
