//! The quick loops of the rANS Nx16 decoders, for the 4-way and the 32-way forms.
//!
//! They hold what the plain decoders of [`super::rans_nx16`] and [`super::rans32x16`] do for
//! a well-formed stream: the same symbol for the same state in the same order, the same state
//! update, the same words read. Anything else (a table C would call an error, a read of a
//! table entry the stream never set, too short an input) is `false` here, and the caller asks
//! the plain decoder, which gives C's answer to it.
//!
//! What makes them quick: one 32-bit table entry holds symbol, frequency and offset; the
//! tables are kept from call to call and only the rows this stream can reach are written;
//! the words of one round of all states come from one window of the input, so that a
//! renormalisation is a load without a test; and the output is collected in short rows on
//! the stack instead of being written to 32 places at once.
// the steps of the loops, one place each: a call in there would cost more than the step
#![allow(clippy::inline_always)]

use super::rans_nx16::{
    L16, TF_SHIFT, TF_SHIFT_O1, TF_SHIFT_O1_FAST, TOTFREQ, decode_alphabet, decode_freq,
    encode_alphabet, encode_freq, normalise_freq, normalise_freq_shift, o1_table,
    rans_compress_bound_4x16, round2,
};
use super::utils::{fast_log, hist8};
use super::varint::{var_get_u32, var_put_u32};
use std::cell::RefCell;

/// Bit 31 of an order-1 entry: the stream never set it.
const UNSET: u32 = 1 << 31;
/// Rounds of all states between two copies to the output.
const ROWS: usize = 64;

/// The order-1 tables, 256 rows each: for 10 bits `f << 18 | offset << 8 | symbol` by row
/// and state; for 12 bits the symbol by row and state, then `start << 16 | f` by row and
/// symbol (as C keeps them: a 12-bit row of whole entries would be 16 KiB).
#[derive(Default)]
struct Tables {
    s10: Vec<u32>,
    sym12: Vec<u8>,
    fb12: Vec<u32>,
}

thread_local!(static TABLES: RefCell<Tables> = const {
    RefCell::new(Tables { s10: Vec::new(), sym12: Vec::new(), fb12: Vec::new() })
});

/// `v` as an array of `N`, made on first use.
fn fixed<T: Copy + Default, const N: usize>(v: &mut Vec<T>) -> Option<&mut [T; N]> {
    if v.len() != N {
        v.resize(N, T::default());
    }
    v.as_mut_slice().try_into().ok()
}

/// One order-1 lookup: `(symbol, next state before the renormalisation, entry)`.
trait Order1 {
    const SHIFT: u32;
    fn step(&self, l: u32, x: u32) -> (u32, u32, u32);
    /// The row of context `i`: `(symbol, frequency)`, together exactly `1 << SHIFT`.
    fn set_row(&mut self, i: u8, row: &[(u8, u32)]);
    /// A context the stream has no row for.
    fn no_row(&mut self, i: u8);
}

struct Bits10<'a>(&'a mut [u32; 256 << 10]);

impl Order1 for Bits10<'_> {
    const SHIFT: u32 = TF_SHIFT_O1_FAST;
    #[inline(always)]
    fn step(&self, l: u32, x: u32) -> (u32, u32, u32) {
        let e = self.0[(((l & 0xff) << 10) | (x & 1023)) as usize];
        let next = (e >> 18)
            .wrapping_mul(x >> 10)
            .wrapping_add((e >> 8) & 1023);
        (e & 0xff, next, e)
    }
    fn set_row(&mut self, i: u8, row: &[(u8, u32)]) {
        let at = usize::from(i) << 10;
        let mut left = &mut self.0[at..at + 1024];
        for &(j, f) in row {
            let (cells, rest) = left.split_at_mut(f as usize);
            let base = (f << 18) | u32::from(j);
            for (y, c) in cells.iter_mut().enumerate() {
                *c = base | ((y as u32) << 8);
            }
            left = rest;
        }
    }
    fn no_row(&mut self, i: u8) {
        let at = usize::from(i) << 10;
        self.0[at..at + 1024].fill(UNSET);
    }
}

struct Bits12<'a> {
    sym: &'a mut [u8; 256 << 12],
    fb: &'a mut [u32; 256 << 8],
}

impl Order1 for Bits12<'_> {
    const SHIFT: u32 = TF_SHIFT_O1;
    #[inline(always)]
    fn step(&self, l: u32, x: u32) -> (u32, u32, u32) {
        let m = x & 4095;
        let c = u32::from(self.sym[(((l & 0xff) << 12) | m) as usize]);
        let e = self.fb[(((l & 0xff) << 8) | c) as usize];
        let next = (e & 0xffff)
            .wrapping_mul(x >> 12)
            .wrapping_add(m)
            .wrapping_sub(e >> 16);
        (c, next, e)
    }
    fn set_row(&mut self, i: u8, row: &[(u8, u32)]) {
        let at = usize::from(i) << 12;
        let mut x = 0;
        for &(j, f) in row {
            self.sym[at + x as usize..at + (x + f) as usize].fill(j);
            self.fb[(usize::from(i) << 8) | usize::from(j)] = (x << 16) | f;
            x += f;
        }
    }
    fn no_row(&mut self, i: u8) {
        let at = usize::from(i) << 12;
        self.sym[at..at + 4096].fill(0);
        self.fb[usize::from(i) << 8] = UNSET;
    }
}

/// The order-1 frequency table at `tab[cp..end]` into `t`: the position after it, `None`
/// for whatever the plain decoder has to judge.
fn read_rows<T: Order1>(tab: &[u8], cp: usize, end: usize, t: &mut T) -> Option<usize> {
    let mut f0 = [0u32; 256];
    let used = decode_alphabet(tab, cp, end, &mut f0).ok()?;
    if used == 0 {
        return None;
    }
    let mut cp = cp + used;
    let mut syms = [0u8; 256];
    let mut n = 0;
    for (j, &f) in (0..=255u8).zip(&f0) {
        syms[n & 255] = j;
        n += usize::from(f != 0);
    }
    let syms = &syms[..n];
    if f0[0] == 0 {
        t.no_row(0);
    }
    let full = 1u32 << T::SHIFT;
    for &i in syms {
        if cp >= end {
            return None;
        }
        // decode_freq_d
        let mut row = [(0u8, 0u32); 256];
        let (mut m, mut total, mut zeros) = (0usize, 0u32, 0u8);
        for &j in syms {
            if cp >= end {
                break;
            }
            if zeros != 0 {
                zeros -= 1;
                continue;
            }
            let b = *tab.get(cp)?;
            let v = if b < 128 {
                cp += 1;
                u32::from(b)
            } else {
                let (v, k) = var_get_u32(tab, cp, Some(end)).ok()?;
                cp += k;
                v
            };
            if v == 0 {
                if cp >= end {
                    return None;
                }
                zeros = *tab.get(cp)?;
                cp += 1;
            } else {
                row[m & 255] = (j, v);
                m += 1;
                total = total.wrapping_add(v);
            }
        }
        let row = &mut row[..m];
        if total == 0 {
            t.no_row(i);
            continue;
        }
        // normalise_freq_shift
        let (mut size, mut shift) = (total, 0u32);
        while size < full {
            size = size.wrapping_mul(2);
            shift += 1;
        }
        let mut left = full;
        for (_, f) in row.iter_mut() {
            *f = f.checked_shl(shift).unwrap_or(0);
            if *f > left {
                return None;
            }
            left -= *f;
        }
        // a frequency that shifts out to 0 is no symbol of the row: cannot be with a full row
        // of nonzero ones, and the plain decoder knows
        if left != 0 || row.iter().any(|r| r.1 == 0) {
            return None;
        }
        t.set_row(i, row);
    }
    Some(cp)
}

/// The `N` start states at `input[cp..]`, or `None` (too short, or a state too small).
fn states<const N: usize>(input: &[u8], cp: usize) -> Option<([u32; N], &[[u8; 2]])> {
    let (four, _) = input.get(cp..)?.as_chunks::<4>();
    let mut r = [0u32; N];
    for (v, b) in r.iter_mut().zip(four.get(..N)?) {
        *v = u32::from_le_bytes(*b);
        if *v < L16 {
            return None;
        }
    }
    Some((r, input[cp + 4 * N..].as_chunks::<2>().0))
}

/// `RansDecRenormSafe`.
#[inline(always)]
fn renorm(x: u32, words: &[[u8; 2]], wp: &mut usize) -> u32 {
    if x < L16
        && let Some(w) = words.get(*wp)
    {
        *wp += 1;
        return (x << 16) | u32::from(u16::from_le_bytes(*w));
    }
    x
}

/// The order-1 loop: state `z` gives the `z`th of `N` equal parts of the output, the last
/// one also what is left over. False when an entry was used that the stream never set.
#[inline(always)]
fn run1<T: Order1, const N: usize>(
    t: &T,
    mut r: [u32; N],
    words: &[[u8; 2]],
    out: &mut [u8],
) -> bool {
    let part = out.len() / N;
    let mut l = [0u32; N];
    let mut seen = 0u32;
    let mut wp = 0usize;
    let mut rows = [[0u8; ROWS]; N];
    let mut at = 0;
    while at < part {
        let n = ROWS.min(part - at);
        let mut i = 0;
        while i < n
            && let Some(win) = words.get(wp..).and_then(|w| w.first_chunk::<N>())
        {
            let mut k = 0usize;
            for z in 0..N {
                let (c, x, e) = t.step(l[z], r[z]);
                seen |= e;
                l[z] = c;
                rows[z][i & (ROWS - 1)] = c as u8;
                let w = (x << 16) | u32::from(u16::from_le_bytes(win[k & (N - 1)]));
                let low = x < L16;
                r[z] = if low { w } else { x };
                k += usize::from(low);
            }
            wp += k;
            i += 1;
        }
        while i < n {
            for z in 0..N {
                let (c, x, e) = t.step(l[z], r[z]);
                seen |= e;
                l[z] = c;
                rows[z][i & (ROWS - 1)] = c as u8;
                r[z] = renorm(x, words, &mut wp);
            }
            i += 1;
        }
        for (z, row) in rows.iter().enumerate() {
            let p = z * part + at;
            if n == ROWS {
                out[p..p + ROWS].copy_from_slice(row);
            } else {
                out[p..p + n].copy_from_slice(&row[..n]);
            }
        }
        at += n;
    }
    for o in &mut out[N * part..] {
        let (c, x, e) = t.step(l[N - 1], r[N - 1]);
        seen |= e;
        l[N - 1] = c;
        *o = c as u8;
        r[N - 1] = renorm(x, words, &mut wp);
    }
    seen & UNSET == 0
}

/// `rans_uncompress_O1_4x16` (`N` = 4) and `_32x16` (`N` = 32) into `out`; false: ask the
/// plain decoder.
pub(crate) fn uncompress_o1<const N: usize>(input: &[u8], out: &mut [u8]) -> bool {
    order1::<N>(input, out).unwrap_or(false)
}

fn order1<const N: usize>(input: &[u8], out: &mut [u8]) -> Option<bool> {
    if input.len() < 16.max(4 * N) {
        return None;
    }
    let shift = u32::from(input[0] >> 4);
    if shift != TF_SHIFT_O1 && shift != TF_SHIFT_O1_FAST {
        return None;
    }
    let (c_freq, cp, end, after) = o1_table(input).ok()??;
    let tab = c_freq.as_deref().unwrap_or(input);
    TABLES.with_borrow_mut(|t| {
        if shift == TF_SHIFT_O1_FAST {
            let mut t = Bits10(fixed(&mut t.s10)?);
            let used = read_rows(tab, cp, end, &mut t)?;
            let (r, words) = states::<N>(input, if c_freq.is_some() { after } else { used })?;
            Some(run1(&t, r, words, out))
        } else {
            let mut t = Bits12 {
                sym: fixed(&mut t.sym12)?,
                fb: fixed(&mut t.fb12)?,
            };
            let used = read_rows(tab, cp, end, &mut t)?;
            let (r, words) = states::<N>(input, if c_freq.is_some() { after } else { used })?;
            Some(run1(&t, r, words, out))
        }
    })
}

/// `rans_uncompress_O0_4x16` (`N` = 4) and `_32x16` (`N` = 32) into `out`; false: ask the
/// plain decoder.
pub(crate) fn uncompress_o0<const N: usize>(input: &[u8], out: &mut [u8]) -> bool {
    order0::<N>(input, out).is_some()
}

fn order0<const N: usize>(input: &[u8], out: &mut [u8]) -> Option<()> {
    if input.len() < 16 {
        return None;
    }
    // the 4-way decoder keeps its table 8 bytes away from the end
    let table_end = if N == 4 { input.len() - 8 } else { input.len() };
    let mut f = [0u32; 256];
    let (cp, total) = decode_freq(input, 0, table_end, &mut f).ok()?;
    if cp == 0 {
        return None;
    }
    normalise_freq_shift(&mut f, total, TOTFREQ);
    let mut tab = [0u32; TOTFREQ as usize];
    let mut left = &mut tab[..];
    let mut only = None;
    for (j, &f) in (0..=255u8).zip(&f) {
        if f == 0 {
            continue;
        }
        let (cells, rest) = left.split_at_mut_checked(f as usize)?;
        // a lone symbol of 4096 does not fit 12 bits; C's 32-way table has 0 there too
        let base = (f << (TF_SHIFT + 8)) | u32::from(j);
        for (y, c) in cells.iter_mut().enumerate() {
            *c = base | ((y as u32) << 8);
        }
        left = rest;
        if f == TOTFREQ {
            only = Some(j);
        }
    }
    if !left.is_empty() {
        return None;
    }
    let (mut r, words) = states::<N>(input, cp)?;
    if N == 4
        && let Some(j) = only
    {
        // C's 4-way tables hold 4096: the states never move
        out.fill(j);
        return Some(());
    }
    let step = |x: u32| {
        let e = tab[(x & (TOTFREQ - 1)) as usize];
        let next = (e >> (TF_SHIFT + 8))
            .wrapping_mul(x >> TF_SHIFT)
            .wrapping_add((e >> 8) & (TOTFREQ - 1));
        (e as u8, next)
    };
    let (rounds, rest) = out.as_chunks_mut::<N>();
    let mut wp = 0usize;
    let mut done = 0;
    for o in rounds.iter_mut() {
        let Some(win) = words.get(wp..).and_then(|w| w.first_chunk::<N>()) else {
            break;
        };
        let mut k = 0usize;
        for z in 0..N {
            let (c, x) = step(r[z]);
            o[z] = c;
            let w = (x << 16) | u32::from(u16::from_le_bytes(win[k & (N - 1)]));
            let low = x < L16;
            r[z] = if low { w } else { x };
            k += usize::from(low);
        }
        wp += k;
        done += 1;
    }
    for o in &mut rounds[done..] {
        for z in 0..N {
            let (c, x) = step(r[z]);
            o[z] = c;
            r[z] = renorm(x, words, &mut wp);
        }
    }
    for (o, &x) in rest.iter_mut().zip(&r) {
        *o = step(x).0;
    }
    Some(())
}

// ------------------------------------------------------------------------ the encoders
//
// The same words as `RansEncPutSymbol` writes. The quotient `x / freq` comes from the high
// half of one 64-bit multiplication; both ways are exact for every state below 2^31, and for
// a frequency of 1 both give `x - 1`, which `bias` makes good.

/// `RansEncSymbol` for the quick loops.
#[derive(Clone, Copy, Default)]
struct Sym {
    rcp: u64,
    x_max: u32,
    bias: u16,
    cmpl_freq: u16,
}

/// `RansEncSymbolInit` for a frequency of 1 to `1 << bits`.
fn sym(start: u32, freq: u32, bits: u32) -> Sym {
    let full = 1u32 << bits;
    let (rcp, bias) = if freq < 2 {
        (u64::MAX, start + full - 1)
    } else {
        (u64::MAX / u64::from(freq) + 1, start)
    };
    Sym {
        rcp,
        x_max: ((L16 >> bits) << 16).wrapping_mul(freq).wrapping_sub(1),
        bias: bias as u16,
        cmpl_freq: (full - freq) as u16,
    }
}

/// `RansEncPutSymbol` into a window of `N` words of which the first `k` (at least one) are
/// free.
#[inline(always)]
fn put<const N: usize>(x: u32, s: &Sym, win: &mut [[u8; 2]; N], k: &mut usize) -> u32 {
    win[(*k - 1) & (N - 1)] = (x as u16).to_le_bytes();
    let high = x > s.x_max;
    *k -= usize::from(high);
    let v = if high { x >> 16 } else { x };
    let q = ((u128::from(v) * u128::from(s.rcp)) >> 64) as u32;
    v.wrapping_add(u32::from(s.bias))
        .wrapping_add(q.wrapping_mul(u32::from(s.cmpl_freq)))
}

/// The `N` words below `ptr`.
#[inline(always)]
fn window<const N: usize>(out: &mut [u8], ptr: usize) -> Option<&mut [[u8; 2]; N]> {
    out.get_mut(ptr.checked_sub(2 * N)?..ptr)?
        .as_chunks_mut::<2>()
        .0
        .first_chunk_mut()
}

/// `RansEncFlush` of all states and the move of the words behind the table: the size used.
fn close<const N: usize>(
    out: &mut [u8],
    r: &[u32; N],
    ptr: usize,
    end: usize,
    tab: usize,
) -> Option<usize> {
    let at = ptr.checked_sub(4 * N)?;
    for (o, x) in out[at..ptr].as_chunks_mut::<4>().0.iter_mut().zip(r) {
        *o = x.to_le_bytes();
    }
    let n = end - at;
    if tab + n > out.len() {
        return None;
    }
    out.copy_within(at..end, tab);
    Some(tab + n)
}

/// Where the encoders put the end of their words (`bound` in C).
fn end_of(len: usize, order: i32, out: &[u8], odd: bool) -> Option<usize> {
    let size = u32::try_from(len).ok()?;
    let bound = rans_compress_bound_4x16(size, order).wrapping_sub(20) as usize;
    (bound <= out.len()).then(|| bound - usize::from(odd))
}

/// `rans_compress_O0_4x16` (`N` = 4) and `_32x16` (`N` = 32): the bytes used of `out`;
/// `None`: ask the plain encoder.
pub(crate) fn compress_o0<const N: usize>(
    input: &[u8],
    out: &mut [u8],
    odd: bool,
) -> Option<usize> {
    if input.is_empty() {
        return None;
    }
    let end = end_of(input.len(), 0, out, odd)?;
    let size = input.len() as u32;
    let mut f = hist8(input);
    let tot = round2(size).min(TOTFREQ);
    if normalise_freq(&mut f, size as i32, tot) < 0 {
        return None;
    }
    let tab = encode_freq(out, 0, &f).ok()?;
    if normalise_freq(&mut f, tot as i32, TOTFREQ) < 0 {
        return None;
    }
    let mut syms = [Sym::default(); 256];
    let mut x = 0;
    for (s, &f) in syms.iter_mut().zip(&f) {
        if f != 0 {
            *s = sym(x, f, TF_SHIFT);
            x += f;
        }
    }
    let mut r = [L16; N];
    let mut ptr = end;
    let (rounds, rest) = input.as_chunks::<N>();
    {
        let win = window::<N>(out, ptr)?;
        let mut k = N;
        for (x, &c) in r.iter_mut().zip(rest).rev() {
            *x = put(*x, &syms[usize::from(c)], win, &mut k);
        }
        ptr -= 2 * (N - k);
    }
    for i in rounds.iter().rev() {
        let win = window::<N>(out, ptr)?;
        let mut k = N;
        for z in (0..N).rev() {
            r[z] = put(r[z], &syms[usize::from(i[z])], win, &mut k);
        }
        ptr -= 2 * (N - k);
    }
    close(out, &r, ptr, end, tab)
}

/// What the order-1 encoders keep from call to call: the symbols by context and symbol (only
/// what the input has is written), and the counts, all 0 between two calls.
struct Order1Space {
    syms: Vec<Sym>,
    counts: Vec<u32>,
}

thread_local!(static ORDER1: RefCell<Order1Space> = const {
    RefCell::new(Order1Space { syms: Vec::new(), counts: Vec::new() })
});

type Syms = [[Sym; 256]; 256];
type Counts = [[u32; 256]; 256];

/// `v` as 256 rows of 256, made on first use.
fn rows<T: Copy + Default>(v: &mut Vec<T>) -> Option<&mut [[T; 256]; 256]> {
    if v.len() != 1 << 16 {
        v.resize(1 << 16, T::default());
    }
    v.as_chunks_mut::<256>().0.first_chunk_mut()
}

/// `rans_compress_O1_4x16` (`N` = 4) and `_32x16` (`N` = 32), as [`compress_o0`].
pub(crate) fn compress_o1<const N: usize>(
    input: &[u8],
    out: &mut [u8],
    odd: bool,
) -> Option<usize> {
    if input.len() < N {
        return None;
    }
    let end = end_of(input.len(), 1, out, odd)?;
    ORDER1.with_borrow_mut(|t| {
        let syms: &mut Syms = rows(&mut t.syms)?;
        let tab = table1::<N>(input, rows(&mut t.counts)?, syms, out)?;
        order1_words::<N>(input, syms, out, end, tab)
    })
}

/// The loop of [`compress_o1`].
fn order1_words<const N: usize>(
    input: &[u8],
    syms: &Syms,
    out: &mut [u8],
    end: usize,
    tab: usize,
) -> Option<usize> {
    let n = input.len();
    let part = n / N;
    let mut r = [L16; N];
    let mut ptr = end;
    // the symbol after the one to encode, for each state
    let mut l = [0u8; N];
    for (z, l) in l.iter_mut().enumerate() {
        *l = input[(z + 1) * part - 1];
    }
    // the last state also has what is left over
    let z = N - 1;
    l[z] = input[n - 1];
    for &c in input[N * part - 1..n - 1].iter().rev() {
        let win = window::<N>(out, ptr)?;
        let mut k = N;
        r[z] = put(r[z], &syms[usize::from(c)][usize::from(l[z])], win, &mut k);
        ptr -= 2 * (N - k);
        l[z] = c;
    }
    let mut hi = part - 1;
    let mut row = [[0u8; ROWS]; N];
    while hi > 0 {
        let m = ROWS.min(hi);
        let lo = hi - m;
        for (z, row) in row.iter_mut().enumerate() {
            let p = z * part + lo;
            if m == ROWS {
                row.copy_from_slice(&input[p..p + ROWS]);
            } else {
                row[..m].copy_from_slice(&input[p..p + m]);
            }
        }
        for i in (0..m).rev() {
            let win = window::<N>(out, ptr)?;
            let mut k = N;
            for z in (0..N).rev() {
                let c = row[z][i & (ROWS - 1)];
                let s = &syms[usize::from(c)][usize::from(l[z])];
                r[z] = put(r[z], s, win, &mut k);
                l[z] = c;
            }
            ptr -= 2 * (N - k);
        }
        hi = lo;
    }
    let win = window::<N>(out, ptr)?;
    let mut k = N;
    for z in (0..N).rev() {
        r[z] = put(r[z], &syms[0][usize::from(l[z])], win, &mut k);
    }
    ptr -= 2 * (N - k);
    close(out, &r, ptr, end, tab)
}

/// `encode_freq1`: the order-1 table at the start of `out` (its size), and `syms`.
fn table1<const N: usize>(
    input: &[u8],
    counts: &mut Counts,
    syms: &mut Syms,
    out: &mut [u8],
) -> Option<usize> {
    let mut t = hist8(input);
    // context 0 stands before the first byte of each part
    t[0] += N as u32;
    pair_counts(input, counts);
    let part = input.len() / N;
    for z in 1..N {
        counts[0][usize::from(input[z * part])] += 1;
    }
    // the symbols there are, and the counts of each context by them
    let mut have = [0u8; 256];
    let mut n = 0;
    for (j, &c) in (0..=255u8).zip(&t) {
        have[n & 255] = j;
        n += usize::from(c != 0);
    }
    let have = &have[..n];
    let mut small = vec![0u32; n * n];
    for (row, &i) in small.chunks_exact_mut(n).zip(have) {
        let from = &mut counts[usize::from(i)];
        for (v, &j) in row.iter_mut().zip(have) {
            *v = from[usize::from(j)];
        }
        from.fill(0);
    }
    *out.first_mut()? = 0;
    let mut cp = 1 + encode_alphabet(out, 1, &t).ok()?;
    let mut tot = [0u32; 256];
    let shift = compute_shift(&small, have, &t, &mut tot);
    for ((row, &i), &tot) in small.chunks_exact_mut(n).zip(have).zip(&tot) {
        let tot = if shift == TF_SHIFT_O1_FAST {
            tot.min(1 << TF_SHIFT_O1_FAST)
        } else {
            tot
        };
        if normalise_freq(row, t[usize::from(i)] as i32, tot) < 0 {
            return None;
        }
        // encode_freq_d: a run of zeros is a 0 and its length less one
        let mut zeros = 0usize;
        for &f in row.iter() {
            if f == 0 {
                zeros += 1;
                continue;
            }
            if zeros != 0 {
                *out.get_mut(cp..)?.first_chunk_mut()? = [0, (zeros - 1) as u8];
                cp += 2;
                zeros = 0;
            }
            if f < 128 {
                *out.get_mut(cp)? = f as u8;
                cp += 1;
            } else {
                cp += var_put_u32(out, cp, None, f).ok()?;
            }
        }
        if zeros != 0 {
            *out.get_mut(cp..)?.first_chunk_mut()? = [0, (zeros - 1) as u8];
            cp += 2;
        }
        let up = shift - tot.trailing_zeros();
        let to = &mut syms[usize::from(i)];
        let mut x = 0;
        for (&f, &j) in row.iter().zip(have) {
            if f != 0 {
                to[usize::from(j)] = sym(x, f << up, shift);
                x += f << up;
            }
        }
    }
    out[0] = (shift << 4) as u8;
    if cp > 1000 {
        let size = (cp - 1) as u32;
        let src = out[1..cp].to_vec();
        let mut tmp = vec![0u8; rans_compress_bound_4x16(size, 0).wrapping_sub(20) as usize];
        let c = compress_o0::<4>(&src, &mut tmp, false)?;
        if c + 6 < cp {
            out[0] |= 1; // compressed
            let mut o = 1;
            o += var_put_u32(out, o, None, size).ok()?;
            o += var_put_u32(out, o, None, c as u32).ok()?;
            out.get_mut(o..o + c)?.copy_from_slice(&tmp[..c]);
            cp = o + c;
        }
    }
    Some(cp)
}

/// How often each byte follows each other one, the first byte after a 0, added to `f`.
fn pair_counts(input: &[u8], f: &mut Counts) {
    let q = input.len() / 4;
    if q < 16 {
        let mut l = 0;
        for &c in input {
            f[l][usize::from(c)] += 1;
            l = usize::from(c);
        }
        return;
    }
    // four places at once: neighbours are often alike, and so count in the same cell
    let (a, rest) = input.split_at(q);
    let (b, rest) = rest.split_at(q);
    let (c, d) = rest.split_at(q);
    let mut l = [
        0,
        usize::from(a[q - 1]),
        usize::from(b[q - 1]),
        usize::from(c[q - 1]),
    ];
    for (((&a, &b), &c), &d) in a.iter().zip(b).zip(c).zip(d) {
        let v = [
            usize::from(a),
            usize::from(b),
            usize::from(c),
            usize::from(d),
        ];
        for z in 0..4 {
            f[l[z] & 255][v[z] & 255] += 1;
        }
        l = v;
    }
    let mut l = l[3];
    for &c in &d[q..] {
        f[l][usize::from(c)] += 1;
        l = usize::from(c);
    }
}

/// `rans_compute_shift` over the counts of the `have` symbols only (the others are 0, and
/// add nothing); the totals in `s` are by place in `have`.
fn compute_shift(small: &[u32], have: &[u8], t: &[u32; 256], s: &mut [u32; 256]) -> u32 {
    let (mut e10, mut e12) = (0f64, 0f64);
    let mut max_tot = 0u32;
    for ((row, &i), s) in small.chunks_exact(have.len()).zip(have).zip(s.iter_mut()) {
        let t = t[usize::from(i)];
        let mut max_val = round2(t);
        let (mut ns, mut sm10, mut sm12) = (0, 0u32, 0u32);
        for &v in row {
            // max_val / v > 1024, > 4096
            let (v, m) = (u64::from(v), u64::from(max_val));
            sm10 += u32::from(v != 0 && v * 1025 <= m);
            sm12 += u32::from(v != 0 && v * 4097 <= m);
        }
        let l10 = f64::from((1u32 << TF_SHIFT_O1_FAST) + sm10).ln();
        let l12 = f64::from((1u32 << TF_SHIFT_O1) + sm12).ln();
        let t_slow = f64::from(1u32 << TF_SHIFT_O1) / f64::from(t);
        let t_fast = f64::from(1u32 << TF_SHIFT_O1_FAST) / f64::from(t);
        for &v in row {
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
        *s = max_val;
        max_tot = max_tot.max(max_val);
    }
    if e10 / e12 < 1.01 || max_tot <= 1 << TF_SHIFT_O1_FAST {
        TF_SHIFT_O1_FAST
    } else {
        TF_SHIFT_O1
    }
}

#[cfg(test)]
mod tests;
