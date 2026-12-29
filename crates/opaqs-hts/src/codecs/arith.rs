//! `arith_dynamic.c` (htscodecs 1.6.7) with `c_range_coder.h` and `c_simple_model.h`:
//! the adaptive arithmetic coder of CRAM 3.1 (block method 6), orders 0 and 1, with the
//! X_STRIPE, X_NOSZ, X_CAT, X_RLE and X_PACK forms. X_EXT (bzip2) decodes and encodes
//! natively ([`super::bzip2`]).

use super::bzip2::{Bz2Error, bz2_compress, bz2_decompress};
use super::flags::{X_CAT, X_EXT, X_NOSZ, X_PACK, X_RLE, X_STRIPE};
use super::pack::{hts_pack, hts_unpack, hts_unpack_meta};
use super::varint::{var_get_u32, var_put_u32};
use super::{CodecError, OOB_WRITE, R, len32, wr, zeroed};

const INT_MAX: u32 = i32::MAX as u32;
/// `TOP` and `Thres` (c_range_coder.h).
const TOP: u32 = 1 << 24;
const THRES: u32 = 255 * TOP;
/// `MAX_FREQ` and `STEP` (c_simple_model.h).
const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u16 = 16;
/// `MAX_RUN` (arith_dynamic.c 438).
const MAX_RUN: i64 = 4;
/// Nesting limit for X_STRIPE streams inside X_STRIPE streams (D15): C recurses without
/// a bound.
const MAX_DEPTH: u32 = 64;
/// The largest model (NSYM 258): sentinel, `F[NSYM+1]`, terminal.
const SLOTS: usize = 258 + 3;

const NOT_IN_MODEL: CodecError =
    CodecError::Undefined("symbol outside the model (uninitialised slot)");

/// `arith_compress_bound` (arith_dynamic.c 70-80), in C's double arithmetic. Note that
/// the order test is `order == 0` on the whole value, flags included.
pub fn arith_compress_bound(size: u32, order: i32) -> u32 {
    let mut n = (order >> 8) & 0xff;
    if n == 0 {
        n = 4;
    }
    let s = f64::from(size);
    let mut d = if order == 0 {
        1.05 * s + f64::from(257 * 3) + 4.0
    } else {
        1.05 * s + f64::from(257 * 257 * 3) + 4.0 + f64::from(257 * 3) + 4.0
    };
    d += 5.0;
    d += if order & X_PACK != 0 { 1.0 } else { 0.0 };
    d += if order & X_RLE != 0 {
        f64::from(1 + 257 * 3 + 4)
    } else {
        0.0
    };
    d += if order & X_STRIPE != 0 {
        f64::from(7 + 5 * n)
    } else {
        0.0
    };
    crate::cnum::c_i64(d) as u32
}

// ---------------------------------------------------------------------------------------
// c_range_coder.h

/// 2^62 / `d`, made larger by about one part in 2^40; `d` is not 0.
///
/// Each step of the encoder waits for the range of the step before, but the total it is to be
/// divided by is known long before. So the division is done here, while the processor waits
/// anyway, and [`quotient`] is one multiplication.
#[inline]
fn reciprocal(d: u32) -> u64 {
    // 2^62 + 2^22, exact in an f64
    const TOP62: f64 = 4_611_686_018_431_582_208.0;
    (TOP62 / f64::from(d)) as i64 as u64
}

/// `n / d` for `r = reciprocal(d)`, `d` below 2^17 (a model's total is below 2^16). Exact:
/// the division in `r` is right to 53 bits and the cut to an integer takes less than one part
/// in 2^45, so `r` is above 2^62 / d by less than one part in 2^39 and never below it, and
/// `n r / 2^62` is above `n / d` by less than 1 / d.
#[inline]
fn quotient(n: u32, r: u64) -> u32 {
    ((u128::from(u64::from(n) << 2) * u128::from(r)) >> 64) as u32
}

/// The encoding half of `RangeCoder`; writes `out[1..]` (`out_buf` starts at `out + 1`,
/// `out_end` is `out + *out_size`).
pub(crate) struct Enc<'a> {
    low: u32,
    range: u32,
    ff_num: u32,
    cache: u32,
    carry: u32,
    out: &'a mut [u8],
    pos: usize,
    err: bool,
}

impl<'a> Enc<'a> {
    /// `RC_SetOutput(out + 1)`, `RC_SetOutputEnd`, `RC_StartEncode`.
    fn new(out: &'a mut [u8]) -> Self {
        Self::at(out, 1)
    }

    /// `RC_SetOutput(out + pos)`, `RC_SetOutputEnd(out + out.len())`, `RC_StartEncode`.
    pub(crate) fn at(out: &'a mut [u8], pos: usize) -> Self {
        Enc {
            low: 0,
            range: 0xFFFF_FFFF,
            ff_num: 0,
            cache: 0,
            carry: 0,
            out,
            pos,
            err: false,
        }
    }

    /// `RC_ShiftLowCheck`: on a full buffer it flags the error and returns without the
    /// shift of `low`.
    fn shift_low(&mut self) -> R<()> {
        if self.low < THRES || self.carry != 0 {
            let room = self.out.len() as i64 - self.pos as i64;
            if i64::from(self.ff_num) >= room {
                self.err = true;
                return Ok(());
            }
            wr(
                self.out,
                self.pos,
                self.cache.wrapping_add(self.carry) as u8,
            )?;
            self.pos += 1;
            while self.ff_num != 0 {
                wr(self.out, self.pos, self.carry.wrapping_sub(1) as u8)?;
                self.pos += 1;
                self.ff_num -= 1;
            }
            self.cache = self.low >> 24;
            self.carry = 0;
        } else {
            self.ff_num += 1;
        }
        self.low <<= 8;
        Ok(())
    }

    /// `RC_Encode`.
    #[inline]
    pub(crate) fn encode(&mut self, cum: u32, freq: u32, tot: u32) -> R<()> {
        let tmp = self.low;
        if tot == 0 {
            return Err(CodecError::Undefined("division by zero"));
        }
        self.range = quotient(self.range, reciprocal(tot));
        self.low = self.low.wrapping_add(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        self.carry = self.carry.wrapping_add(u32::from(self.low < tmp));
        while self.range < TOP {
            if self.range == 0 {
                return Err(CodecError::Undefined("range coder range of 0"));
            }
            self.range <<= 8;
            self.shift_low()?;
        }
        Ok(())
    }

    /// `RC_FinishEncode`, then the end of the output (`RC_OutSize` plus the start):
    /// `None` on a full buffer.
    pub(crate) fn finish(mut self) -> R<Option<usize>> {
        for _ in 0..5 {
            self.shift_low()?;
        }
        Ok(if self.err { None } else { Some(self.pos) })
    }
}

/// The decoding half of `RangeCoder` over `inp` (`in_buf` .. `in_end`).
pub(crate) struct Dec<'a> {
    code: u32,
    range: u32,
    inp: &'a [u8],
    pos: usize,
    pub(crate) err: bool,
}

impl<'a> Dec<'a> {
    /// `RC_SetInput`, `RC_StartDecode`: fewer than 5 bytes leave `code` at 0 and the
    /// input used up.
    pub(crate) fn new(inp: &'a [u8]) -> Self {
        let mut d = Dec {
            code: 0,
            range: 0xFFFF_FFFF,
            inp,
            pos: 0,
            err: false,
        };
        if inp.len() < 5 {
            d.pos = inp.len();
            return d;
        }
        for _ in 0..5 {
            d.code = (d.code << 8) | u32::from(inp[d.pos]);
            d.pos += 1;
        }
        d
    }

    /// `RC_GetFreq`: divides `range` in place.
    fn get_freq(&mut self, tot: u32) -> u32 {
        if tot != 0 && self.range >= tot {
            self.range = quotient(self.range, reciprocal(tot));
            self.code / self.range
        } else {
            0
        }
    }

    /// `RC_Decode`: running out of input flags the error and stops.
    fn decode(&mut self, cum: u32, freq: u32) {
        self.code = self.code.wrapping_sub(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        while self.range < TOP {
            let Some(&b) = self.inp.get(self.pos) else {
                self.err = true;
                return;
            };
            self.code = (self.code << 8).wrapping_add(u32::from(b));
            self.pos += 1;
            self.range <<= 8;
        }
    }
}

// ---------------------------------------------------------------------------------------
// c_simple_model.h

#[derive(Clone, Copy, Default)]
struct SymFreq {
    freq: u16,
    sym: u16,
}

/// `SIMPLE_MODEL(NSYM,_)`: `e[0]` is the sentinel, `e[1 + i]` is `F[i]` (`i <= NSYM`),
/// `e[NSYM + 2]` the terminal.
#[derive(Clone)]
pub(crate) struct Model {
    tot: u32,
    nsym: usize,
    e: [SymFreq; SLOTS],
}

impl Model {
    /// `SIMPLE_MODEL(NSYM,_init)`. `F[NSYM].Symbol` stays unset in C; it is never read
    /// (the scans refuse it below).
    pub(crate) fn new(nsym: usize, max_sym: usize) -> Self {
        let mut e = [SymFreq::default(); SLOTS];
        for (i, s) in e[1..=nsym].iter_mut().enumerate() {
            s.sym = i as u16;
            s.freq = u16::from(i < max_sym);
        }
        e[0] = SymFreq {
            freq: MAX_FREQ as u16,
            sym: 0,
        };
        e[nsym + 2] = SymFreq {
            freq: MAX_FREQ as u16,
            sym: 0,
        };
        e[nsym + 1].freq = 0;
        Model {
            tot: max_sym as u32,
            nsym,
            e,
        }
    }

    /// `SIMPLE_MODEL(NSYM,_normalize)`: halves up to the first zero frequency.
    fn normalize(&mut self) {
        self.tot = 0;
        let mut k = 1;
        while self.e[k].freq != 0 {
            self.e[k].freq -= self.e[k].freq >> 1;
            self.tot += u32::from(self.e[k].freq);
            k += 1;
        }
    }

    /// The common tail of encode and decode: adapt, then keep the list roughly sorted.
    /// Returns where the symbol now sits.
    fn update(&mut self, k: usize) -> usize {
        self.e[k].freq = self.e[k].freq.wrapping_add(STEP);
        self.tot += u32::from(STEP);
        if self.tot > MAX_FREQ {
            self.normalize();
        }
        if self.e[k].freq > self.e[k - 1].freq {
            self.e.swap(k, k - 1);
            return k - 1;
        }
        k
    }

    /// The frequency of the symbol that is looked at first.
    #[inline]
    pub(crate) fn first(&self) -> u16 {
        self.e[1].freq
    }

    /// `SIMPLE_MODEL(NSYM,_encodeSymbol)`.
    pub(crate) fn encode(&mut self, rc: &mut Enc, sym: u16) -> R<()> {
        // Most symbols are among the first four, but which one nobody can foretell: those are
        // looked at without a branch. (In a model of fewer symbols what follows them has
        // symbol 0, which is found before.)
        let (mut acc, mut k, mut ahead) = (0u32, 1usize, u32::MAX);
        for s in &self.e[1..5] {
            ahead &= u32::from(s.sym == sym).wrapping_sub(1);
            acc = acc.wrapping_add(u32::from(s.freq) & ahead);
            k += (ahead & 1) as usize;
        }
        if ahead != 0 {
            loop {
                if k > self.nsym {
                    return Err(NOT_IN_MODEL);
                }
                let s = self.e[k];
                if s.sym == sym {
                    break;
                }
                acc = acc.wrapping_add(u32::from(s.freq));
                k += 1;
            }
        }
        rc.encode(acc, u32::from(self.e[k].freq), self.tot)?;
        self.update(k);
        Ok(())
    }

    /// `SIMPLE_MODEL(NSYM,_decodeSymbol)`: 0 on a damaged stream (no error is flagged).
    pub(crate) fn decode(&mut self, rc: &mut Dec) -> u16 {
        let freq = rc.get_freq(self.tot);
        if freq > MAX_FREQ {
            return 0;
        }
        // the terminal (MAX_FREQ) always ends the scan
        let mut k = 1;
        let mut acc = 0u32;
        loop {
            acc += u32::from(self.e[k].freq);
            if acc > freq || k == self.nsym + 2 {
                break;
            }
            k += 1;
        }
        if k - 1 > self.nsym {
            return 0;
        }
        acc -= u32::from(self.e[k].freq);
        rc.decode(acc, u32::from(self.e[k].freq));
        let at = self.update(k);
        self.e[at].sym
    }
}

// ---------------------------------------------------------------------------------------
// the four coders (arith_dynamic.c 97-269, 440-728)

/// The highest byte plus one (`m`, 1 for no input).
fn max_sym(input: &[u8]) -> u32 {
    input.iter().copied().max().map_or(0, u32::from) + 1
}

/// The coders' `bound > *out_size` test (`arith_compress_bound(in_size,0)-5`).
fn too_small(input: &[u8], out: &[u8]) -> R<bool> {
    let bound = arith_compress_bound(len32(input)?, 0).wrapping_sub(5);
    Ok(u64::from(bound) > out.len() as u64)
}

/// `arith_compress_O0` (97-137) and `arith_compress_O1` (171-224) into `out`
/// (`*out_size` bytes).
fn compress_plain(input: &[u8], out: &mut [u8], o1: bool) -> R<Option<usize>> {
    if too_small(input, out)? {
        return Ok(None);
    }
    let m = max_sym(input);
    out[0] = m as u8;
    let mut models = vec![Model::new(256, m as usize); if o1 { 256 } else { 1 }];
    let mut rc = Enc::new(out);
    let mut last = 0usize;
    for &b in input {
        models[if o1 { last } else { 0 }].encode(&mut rc, u16::from(b))?;
        last = usize::from(b);
    }
    rc.finish()
}

/// `arith_compress_O0_RLE` (440-515) and `arith_compress_O1_RLE` (574-657).
fn compress_rle(input: &[u8], out: &mut [u8], o1: bool) -> R<Option<usize>> {
    if too_small(input, out)? {
        return Ok(None);
    }
    let m = max_sym(input);
    out[0] = m as u8;
    let mut models = vec![Model::new(256, m as usize); if o1 { 256 } else { 1 }];
    let mut run_model = vec![Model::new(258, MAX_RUN as usize); 258];
    let mut rc = Enc::new(out);
    let mut last = 0u8;
    let mut i = 0usize;
    while i < input.len() {
        models[if o1 { usize::from(last) } else { 0 }].encode(&mut rc, u16::from(input[i]))?;
        let mut run = 0i64;
        last = input[i];
        i += 1;
        while i < input.len() && input[i] == last {
            run += 1;
            i += 1;
        }
        let mut rctx = usize::from(last);
        loop {
            let c = if run < MAX_RUN { run } else { MAX_RUN - 1 };
            run_model[rctx].encode(&mut rc, c as u16)?;
            run -= c;
            if rctx == usize::from(last) {
                rctx = 256;
            } else {
                rctx += usize::from(rctx < 257);
            }
            if c == MAX_RUN - 1 && run == 0 {
                run_model[rctx].encode(&mut rc, 0)?;
            }
            if run == 0 {
                break;
            }
        }
    }
    rc.finish()
}

/// `m` of a stream: `in[0]`, with 0 for 256.
fn stream_m(input: &[u8]) -> usize {
    match input[0] {
        0 => 256,
        m => usize::from(m),
    }
}

/// `arith_uncompress_O0` (139-169) and `arith_uncompress_O1` (226-269) into `out`
/// (`out_sz` bytes); `false` where C returns NULL. `input` is not empty.
fn uncompress_plain(input: &[u8], out: &mut [u8], o1: bool) -> bool {
    let m = stream_m(input);
    let mut models = vec![Model::new(256, m); if o1 { 256 } else { 1 }];
    let mut rc = Dec::new(&input[1..]);
    let mut last = 0usize;
    for o in out.iter_mut() {
        *o = models[if o1 { last } else { 0 }].decode(&mut rc) as u8;
        last = usize::from(*o);
    }
    !rc.err
}

/// `arith_uncompress_O0_RLE` (517-572) and `arith_uncompress_O1_RLE` (659-728).
fn uncompress_rle(input: &[u8], out: &mut [u8], o1: bool) -> R<bool> {
    let m = stream_m(input);
    let out_sz = out.len();
    let mut models = vec![Model::new(256, m); if o1 { 256 } else { 1 }];
    let mut run_model = vec![Model::new(258, MAX_RUN as usize); 258];
    let mut rc = Dec::new(&input[1..]);
    let mut last = 0u8;
    let mut i = 0usize;
    while i < out_sz {
        let s = models[if o1 { usize::from(last) } else { 0 }].decode(&mut rc) as u8;
        out[i] = s;
        last = s;
        let mut run = 0i64;
        let mut rctx = usize::from(last);
        loop {
            let r = i64::from(run_model[rctx].decode(&mut rc));
            if rctx == usize::from(last) {
                rctx = 256;
            } else {
                rctx += usize::from(rctx < 257);
            }
            run += r;
            if !(r == MAX_RUN - 1 && run < out_sz as i64) {
                break;
            }
        }
        if run > i64::from(i32::MAX) {
            return Err(CodecError::Undefined("int overflow of the run length"));
        }
        while run != 0 {
            run -= 1;
            if i + 1 >= out_sz {
                break;
            }
            i += 1;
            out[i] = last;
        }
        i += 1;
    }
    Ok(!rc.err)
}

// ---------------------------------------------------------------------------------------
// arith_compress_to / arith_uncompress_to

/// The method rows of the X_STRIPE search (arith_dynamic.c 832-835): the count, then the
/// sub-orders tried for stripe `MIN(i,3)`.
const STRIPE_M: [[i32; 4]; 4] = [[3, 1, 64, 0], [2, 1, 0, 0], [2, 1, 128, 0], [2, 1, 128, 0]];

/// `arith_compress_to` (arith_dynamic.c 730-1026) into `out` (`*out_size` bytes): the
/// bytes used, or `None` where C returns NULL.
fn compress_to(input: &[u8], out: &mut [u8], order: i32) -> R<Option<usize>> {
    let mut in_size = len32(input)?;
    if in_size > INT_MAX || out.is_empty() {
        return Ok(None);
    }
    let cap = out.len();
    let out_end = cap;
    let mut order = order;
    if in_size <= 20 {
        order &= !X_STRIPE;
    }
    if order & X_CAT != 0 {
        out[0] = X_CAT as u8;
        let c_meta_len = 1 + var_put_u32(out, 1, Some(out_end), in_size)?;
        if c_meta_len + input.len() > cap {
            return Ok(None);
        }
        out[c_meta_len..c_meta_len + input.len()].copy_from_slice(input);
        return Ok(Some(c_meta_len + input.len()));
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
        let mut c_meta_len = 1 + var_put_u32(out, 1, Some(out_end), in_size)?;
        if c_meta_len >= cap {
            return Ok(None);
        }
        out[c_meta_len] = nn as u8;
        c_meta_len += 1;
        // the parts are written after room for the largest meta, then moved down
        let out2_start = 7 + 5 * n;
        let mut out2 = out2_start;
        for i in 0..n {
            let row = STRIPE_M[i.min(3)];
            let part = &transposed[idx[i]..idx[i] + part_len[i]];
            let (mut best_j, mut best_sz) = (0usize, INT_MAX);
            let mut olen2 = 0usize;
            let mut j = 1usize;
            while j <= row[0] as usize {
                let mj = row[j];
                j += 1;
                if out2 > cap {
                    continue; // an error, but caught in best_sz check later
                }
                olen2 = cap - out2;
                // (order&3) == 0
                if order.trailing_zeros() >= 2 && mj & 1 != 0 {
                    continue;
                }
                let r = compress_to(part, &mut out[out2..cap], mj | X_NOSZ)?;
                olen2 = r.unwrap_or(0);
                if r.is_some() && olen2 != 0 && best_sz as usize > olen2 {
                    best_sz = olen2 as u32;
                    best_j = j - 1;
                }
            }
            if best_sz == INT_MAX {
                return Ok(None);
            }
            if best_j != j - 1 {
                // the last method tried was not the best: write the best again
                match compress_to(part, &mut out[out2..cap], row[best_j] | X_NOSZ)? {
                    Some(v) => olen2 = v,
                    None => return Ok(None),
                }
            }
            out2 += olen2;
            c_meta_len += var_put_u32(out, c_meta_len, Some(out_end), olen2 as u32)?;
        }
        out.copy_within(out2_start..out2, c_meta_len);
        return Ok(Some(c_meta_len + out2 - out2_start));
    }

    let do_pack = order & X_PACK != 0;
    let do_rle = order & X_RLE != 0;
    let no_size = order & X_NOSZ;
    let do_ext = order & X_EXT != 0;
    out[0] = order as u8;
    let mut c_meta_len = 1usize;
    if no_size == 0 {
        c_meta_len += var_put_u32(out, 1, Some(out_end), in_size)?;
    }
    let mut ord = order & 3;
    let mut out_size = cap;
    let packed;
    let mut data = input;
    if do_pack && in_size != 0 {
        if c_meta_len + 256 > out_size {
            return Ok(None);
        }
        // hts_pack writes up to 257 bytes of meta: a 256-symbol input in a buffer of
        // exactly c_meta_len+256 bytes is C's one-byte overflow (refused by wr)
        match hts_pack(input, out, c_meta_len)? {
            None => out[0] &= !(X_PACK as u8),
            Some((pmeta_len, p)) => {
                packed = p;
                data = &packed;
                in_size = len32(data)?;
                c_meta_len += pmeta_len;
                let sz = var_put_u32(out, c_meta_len, Some(out_end), in_size)?;
                c_meta_len += sz;
                // C subtracts sz here and again inside c_meta_len below
                out_size = out_size.checked_sub(sz).ok_or(OOB_WRITE)?;
            }
        }
    } else if do_pack {
        out[0] &= !(X_PACK as u8);
    }
    if do_rle && in_size == 0 {
        out[0] &= !(X_RLE as u8);
    }
    out_size = out_size.checked_sub(c_meta_len).ok_or(OOB_WRITE)?;
    if ord != 0 && in_size < 8 {
        out[0] &= !3;
        ord = 0;
    }
    if do_ext {
        // BZ2_bzBuffToBuffCompress(out+c_meta_len, &out_size, in, in_size, 9, 0, 30)
        // (964-966): anything but BZ_OK makes out_size in_size, i.e. CAT below
        match bz2_compress(data, 9, 30, out_size) {
            Ok(b) => {
                out[c_meta_len..c_meta_len + b.len()].copy_from_slice(&b);
                out_size = b.len();
            }
            Err(Bz2Error::Undefined(w)) => return Err(CodecError::Undefined(w)),
            Err(_) => out_size = in_size as usize,
        }
    } else {
        let sub = &mut out[c_meta_len..c_meta_len + out_size];
        let r = if do_rle {
            compress_rle(data, sub, ord != 0)?
        } else {
            compress_plain(data, sub, ord == 1)?
        };
        let Some(r) = r else {
            return Ok(None);
        };
        out_size = r;
    }
    if out_size >= in_size as usize {
        // no entropy encoding, but keep e.g. PACK (and RLE)
        out[0] &= !((3 | X_EXT) as u8);
        out[0] |= (X_CAT | no_size) as u8;
        if c_meta_len + data.len() > out_end {
            return Ok(None);
        }
        out[c_meta_len..c_meta_len + data.len()].copy_from_slice(data);
        out_size = data.len();
    }
    Ok(Some(out_size + c_meta_len))
}

/// `arith_compress_to` with a caller's buffer of `out_size` bytes.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL.
pub fn arith_compress_to(input: &[u8], out_size: u32, order: i32) -> R<Vec<u8>> {
    let mut out = vec![0u8; out_size as usize];
    match compress_to(input, &mut out, order)? {
        Some(n) => {
            out.truncate(n);
            Ok(out)
        }
        None => Err(CodecError::Failed("arith encode")),
    }
}

/// `arith_compress` (arith_dynamic.c 1028-1031): into a buffer of
/// [`arith_compress_bound`] bytes.
///
/// # Errors
/// As [`arith_compress_to`].
pub fn arith_compress(input: &[u8], order: i32) -> R<Vec<u8>> {
    let in_size = len32(input)?;
    if in_size > INT_MAX {
        return Err(CodecError::Failed("input over INT_MAX"));
    }
    arith_compress_to(input, arith_compress_bound(in_size, order), order)
}

/// `arith_uncompress_to` (arith_dynamic.c 1033-1278). `out_cap` is the caller's buffer
/// (`None` for NULL, then `max_out` caps what the stream may declare).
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
        let (mut ulen_n, mut idx_n, mut clen_n) = (vec![0u32; n], vec![0u32; n], vec![0u32; n]);
        let mut clen_tot = 0u64;
        for i in 0..n {
            ulen_n[i] = ulen / nn + u32::from(ulen % nn > i as u32);
            idx_n[i] = if i > 0 {
                idx_n[i - 1] + ulen_n[i - 1]
            } else {
                0
            };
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
        let mut out_n = zeroed(ulen as usize)?;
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
            let at = idx_n[i] as usize;
            out_n[at..at + v.len()].copy_from_slice(&v);
            c_meta_len += clen_n[i] as usize;
        }
        // unstripe (utils.h 79-143): round robin over the parts
        let mut out = zeroed(ulen as usize)?;
        for (j, o) in out.iter_mut().enumerate() {
            *o = out_n[idx_n[j % n] as usize + j / n];
        }
        return Ok(Some(out));
    }

    let order = i32::from(input[0]);
    let do_pack = order & X_PACK != 0;
    let do_rle = order & X_RLE != 0;
    let do_cat = order & X_CAT != 0;
    let no_size = order & X_NOSZ != 0;
    let do_ext = order & X_EXT != 0;
    let ord = order & 3;
    let mut p = 1usize;
    let osz = if no_size {
        // C reads the caller's *out_size; with no buffer it fails just below
        out_cap.unwrap_or(0)
    } else {
        let (v, sz) = var_get_u32(input, p, Some(in_size))?;
        p += sz;
        v
    };
    if osz >= INT_MAX {
        return Ok(None);
    }
    let out_size = match out_cap {
        None if no_size => return Ok(None),
        None => {
            if osz as usize > max_out {
                return Err(CodecError::TooLarge);
            }
            osz
        }
        Some(c) => {
            if c < osz {
                return Ok(None);
            }
            osz
        }
    };
    let mut tmp1_size = out_size;
    let mut map = [0u8; 16];
    let mut npacked_sym = 0i32;
    let mut unpacked_sz = 0u64;
    if do_pack {
        let (c_meta_size, ns) = hts_unpack_meta(&input[p..], &mut map);
        npacked_sym = ns;
        if c_meta_size == 0 {
            return Ok(None);
        }
        unpacked_sz = u64::from(osz);
        p += c_meta_size;
        let (osz2, sz) = var_get_u32(input, p, Some(in_size))?;
        p += sz;
        if osz2 > tmp1_size {
            return Ok(None);
        }
        tmp1_size = osz2;
    }
    let rest = &input[p..];
    // tmp1: the decoded bytes (the tmp buffer under PACK, else out)
    let mut tmp1 = zeroed(tmp1_size as usize)?;
    if rest.is_empty() {
        tmp1_size = 0;
        tmp1.clear();
    } else if do_cat {
        if tmp1_size as usize > rest.len() || tmp1_size > out_size {
            return Ok(None);
        }
        tmp1.copy_from_slice(&rest[..tmp1_size as usize]);
    } else if do_ext {
        // BZ2_bzBuffToBuffDecompress(tmp1, &tmp1_size, in, in_size, 0, 0) (1226-1229):
        // tmp1_size becomes the size bzip2 gave; any other return is NULL
        match bz2_decompress(rest, tmp1_size as usize) {
            Ok(v) => {
                tmp1_size = v.len() as u32;
                tmp1 = v;
            }
            Err(Bz2Error::Undefined(w)) => return Err(CodecError::Undefined(w)),
            Err(_) => return Ok(None),
        }
    } else {
        let ok = if do_rle {
            uncompress_rle(rest, &mut tmp1, ord == 1)?
        } else {
            uncompress_plain(rest, &mut tmp1, ord == 1)
        };
        if !ok {
            return Ok(None);
        }
    }
    if !do_pack {
        return Ok(Some(tmp1));
    }
    if npacked_sym == 1 {
        unpacked_sz = u64::from(tmp1_size);
    }
    let mut out = zeroed(out_size as usize)?;
    if !hts_unpack(&tmp1, &mut out, unpacked_sz, npacked_sym, &map)? {
        return Ok(None);
    }
    out.truncate(unpacked_sz as usize);
    Ok(Some(out))
}

/// `arith_uncompress_to` with a caller's buffer of `out_size` bytes.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL; [`CodecError::Undefined`] where C's
/// behaviour is undefined. X_EXT (bzip2) decodes natively ([`super::bzip2`]).
pub fn arith_uncompress_to(input: &[u8], out_size: u32) -> R<Vec<u8>> {
    len32(input)?;
    uncompress_to(input, Some(out_size), out_size as usize, 0)?
        .ok_or(CodecError::Failed("malformed arith stream"))
}

/// `arith_uncompress` (arith_dynamic.c 1280-1283): the output is allocated from the size
/// in the stream, which must not exceed `max_out` (D15).
///
/// # Errors
/// As [`arith_uncompress_to`], plus [`CodecError::TooLarge`].
pub fn arith_uncompress(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    len32(input)?;
    uncompress_to(input, None, max_out, 0)?.ok_or(CodecError::Failed("malformed arith stream"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quotient_is_the_division() {
        let mut x = 0x2027_4205u32;
        for d in 1..1u32 << 17 {
            let r = reciprocal(d);
            let top = u32::MAX / d;
            for q in [0, 1, 2, top / 2, top - 1, top] {
                let m = q.min(top) * d;
                for n in [m.wrapping_sub(1), m, m | 1, m.saturating_add(d - 1)] {
                    assert_eq!(quotient(n, r), n / d, "{n} / {d}");
                }
            }
            for _ in 0..20 {
                x ^= x << 13;
                x ^= x >> 17;
                x ^= x << 5;
                assert_eq!(quotient(x, r), x / d, "{x} / {d}");
            }
            assert_eq!(quotient(u32::MAX, r), u32::MAX / d);
        }
    }
}
