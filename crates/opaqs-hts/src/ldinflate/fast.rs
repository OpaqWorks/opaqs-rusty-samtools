//! The fast way through a deflate stream: libdeflate 1.26's decoder (`decompress_template.h`)
//! in safe Rust, laid out for x86-64 without BMI2 and for the blocks of BAM files.
//!
//! [`Inflater`] only ever says "this is the output" or "I do not know". The first is said
//! when the stream was decoded to its end by libdeflate's own rules, all of its input bits
//! being there and all of its output fitting in the room; then the plain decoder of the
//! parent module gives the same bytes. The second covers every stream libdeflate refuses, and
//! its number (bad data, no space) is left to the plain decoder. So nothing here has to know
//! in which order libdeflate finds the faults of a damaged stream.
//!
//! What differs from the C:
//!
//! * The entries of the literal/length table hold the whole length when the extra bits fit in
//!   the index bits too, and two literals at once in blocks where that happens often.
//! * A turn of the fast loop takes one table entry of literals without asking whether it is
//!   one (another entry is a step over nothing, and is looked up again): whether a match is
//!   followed by a literal is as good as random in a BAM, and a wrong guess costs more than
//!   the second look-up.
#![allow(
    // the parts of one loop, whose state has to stay in registers
    clippy::inline_always
)]

use super::{LEN_BASE, LEN_EXTRA, OFF_BASE, OFF_EXTRA, PRECODE_ORDER};

/// `LITLEN_TABLEBITS` and the room for the table with its subtables (`LITLEN_ENOUGH` is
/// 2342; a power of two, so that a masked index needs no bounds check).
const LIT_BITS: usize = 11;
const LIT_SIZE: usize = 4096;
/// `OFFSET_TABLEBITS`; `OFFSET_ENOUGH` is 402.
const OFF_BITS: usize = 8;
const OFF_SIZE: usize = 512;
/// `PRECODE_TABLEBITS`: the longest codeword, so no subtables.
const PRE_BITS: usize = 7;
const PRE_SIZE: usize = 128;
const NUM_LITLEN: usize = 288;
const NUM_OFFSET: usize = 32;

/// The largest output of a BGZF block (`BGZF_MAX_BLOCK_SIZE`).
const BLOCK: usize = 0x10000;
/// Bytes that may be written behind the end of a match.
const SLACK: usize = 64;
/// A buffer for the output of a BGZF block, with room behind it for hasty copies.
pub const WINDOW: usize = BLOCK + SLACK;
/// The longest output of one turn of the fast loop, before the hasty copies: literals of
/// four table entries, a match.
const TURN_OUT: usize = 8 + 258;
/// What [`copy_match`] copies at a time.
const STRIDE: usize = 32;
/// Input that must be there at the start of a turn: two refills, each reads 8 bytes and
/// moves on by 7 at most.
const TURN_IN: usize = 16;

// Entries of the literal/length table. Bits 0-5: how many bits of input to drop when the
// entry is taken for literals, 0 when it is none; bits 6-7: 0.
//   literals     LITERAL times their number (1 or 2), the literals in bits 8-15 and 16-23
//   length       bits 8-13 all the bits of its code, 16-24 the length
//   SPECIAL      bits 8-13 the bits of the codeword, 16-20 the symbol less 256: the end of
//                the block (0) and lengths whose extra bits are still to be read
//   SPECIAL|SUB  bits 8-11 the index bits of a subtable, 16-23 half its start behind the
//                main table
const LITERAL: u32 = 1 << 30;
const SPECIAL: u32 = 1 << 29;
const SUB: u32 = 1 << 28;
// Entries of the offset table. Bits 0-5: bits to drop; 8-13: bits of the codeword; 16-28:
// mask of the extra bits; from 32 on the base. FAR: bits 8-11 the index bits of a subtable,
// from 32 on its start.
const FAR: u64 = 1 << 14;

/// A code that has passed libdeflate's checks.
struct Code {
    /// The used symbols by codeword length, then value.
    symbols: [u16; 512],
    /// Where they start in `symbols`; those before are not used.
    first: usize,
    /// Codewords of each length.
    count: [u32; 16],
    /// The incomplete codes libdeflate allows: this symbol for both one-bit codewords.
    lone: Option<u16>,
}

impl Code {
    /// The checks of `build_decode_table`; `None` when libdeflate refuses the lengths.
    fn new(lens: &[u8]) -> Option<Self> {
        const FULL: u32 = 1 << 15;
        let mut count = [0u32; 16];
        for &l in lens {
            count[usize::from(l & 15)] += 1;
        }
        let mut at = [0u32; 16];
        at[1] = count[0];
        let mut used = 0u32;
        for l in 1..15 {
            at[l + 1] = at[l] + count[l];
            used = (used << 1) + count[l];
        }
        used = (used << 1) + count[15];
        let mut symbols = [0u16; 512];
        for (s, &l) in lens.iter().enumerate() {
            let i = &mut at[usize::from(l & 15)];
            symbols[*i as usize & 511] = s as u16;
            *i += 1;
        }
        let first = count[0] as usize;
        let lone = match used {
            FULL => None,
            0 => Some(0),
            _ if used == FULL >> 1 && count[1] == 1 => Some(symbols[first & 511]),
            _ => return None,
        };
        Some(Self {
            symbols,
            first,
            count,
            lone,
        })
    }
}

/// What the tables of the three codes differ in.
trait Table<const SIZE: usize> {
    type Entry: Copy;
    /// The index bits of the main table.
    const BITS: usize;
    /// The entry of a symbol with `len` bits of codeword left to read. `codeword` is the
    /// whole of it, bit-reversed.
    fn entry(&mut self, sym: u16, codeword: usize, len: usize) -> Self::Entry;
    /// The table is done up to codewords of `len` bits, in its first `1 << len` entries.
    fn done(&mut self, _table: &mut [Self::Entry; SIZE], _len: usize) {}
    /// The main table's entry for a subtable of `1 << bits` entries at `start`.
    fn link(start: usize, bits: usize) -> Self::Entry;
}

/// `build_decode_table` for a code that has passed its checks; `None` cannot happen.
fn build<T: Table<SIZE>, const SIZE: usize>(
    kind: &mut T,
    table: &mut [T::Entry; SIZE],
    s: &Code,
) -> Option<()> {
    if let Some(sym) = s.lone {
        // no codeword to tell: this entry is the same for all
        let e = kind.entry(sym, usize::MAX, 1);
        table[..1 << T::BITS].fill(e);
        return Some(());
    }
    let mask = SIZE - 1;
    let mut next = s.first;
    let mut codeword = 0usize;
    let mut finished = false;
    // codewords of up to BITS bits: the table is doubled for each bit more
    for len in 1..=T::BITS {
        let half = 1usize << (len - 1);
        if len > 1 {
            table.copy_within(..half, half);
        }
        let ones = 2 * half - 1;
        for _ in 0..s.count[len & 15] {
            table[codeword & mask] = kind.entry(s.symbols[next & 511], codeword, len);
            next += 1;
            if codeword == ones {
                finished = true;
            } else {
                codeword = next_codeword(codeword, ones);
            }
        }
        kind.done(table, len);
    }
    if finished {
        return Some(());
    }
    // longer ones: a subtable for each value of the first BITS bits
    let main = (1usize << T::BITS) - 1;
    let mut end = main + 1;
    let mut prefix = usize::MAX;
    let mut start = 0;
    let mut len = T::BITS + 1;
    let mut left = *s.count.get(len)?;
    while left == 0 {
        len += 1;
        left = *s.count.get(len)?;
    }
    loop {
        if codeword & main != prefix {
            prefix = codeword & main;
            start = end;
            let mut sub = len - T::BITS;
            let mut used = left;
            while used < 1 << sub {
                sub += 1;
                used = (used << 1) + *s.count.get(T::BITS + sub)?;
            }
            end = start + (1 << sub);
            if end > SIZE {
                return None;
            }
            table[prefix & mask] = T::link(start, sub);
        }
        let step = 1usize << (len - T::BITS);
        let e = kind.entry(s.symbols[next & 511], usize::MAX, len - T::BITS);
        next += 1;
        let mut i = start + (codeword >> T::BITS);
        while i < end {
            table[i & mask] = e;
            i += step;
        }
        let ones = (1usize << len) - 1;
        if codeword == ones {
            return Some(());
        }
        codeword = next_codeword(codeword, ones);
        left -= 1;
        while left == 0 {
            len += 1;
            left = *s.count.get(len)?;
        }
    }
}

/// The codeword after `c`, both bit-reversed; `ones` is the last one of this length, not `c`.
#[inline(always)]
fn next_codeword(c: usize, ones: usize) -> usize {
    let bit = 1usize << ((c ^ ones) | 1).ilog2();
    (c & (bit - 1)) | bit
}

struct Precode;
impl Table<PRE_SIZE> for Precode {
    /// Bits 0-2 the codeword length, 3-7 the symbol.
    type Entry = u8;
    const BITS: usize = PRE_BITS;
    #[inline(always)]
    fn entry(&mut self, sym: u16, _: usize, len: usize) -> u8 {
        ((sym as u8) << 3) | len as u8
    }
    fn link(_: usize, _: usize) -> u8 {
        0
    }
}

struct Offsets;
impl Table<OFF_SIZE> for Offsets {
    type Entry = u64;
    const BITS: usize = OFF_BITS;
    #[inline(always)]
    fn entry(&mut self, sym: u16, _: usize, len: usize) -> u64 {
        let s = usize::from(sym) % NUM_OFFSET;
        let extra = u64::from(OFF_EXTRA[s]);
        (u64::from(OFF_BASE[s]) << 32)
            | (((1 << extra) - 1) << 16)
            | ((len as u64) << 8)
            | (extra + len as u64)
    }
    fn link(start: usize, bits: usize) -> u64 {
        ((start as u64) << 32) | FAR | ((bits as u64) << 8)
    }
}

/// The literals and lengths. A length whose codeword and extra bits all lie in the index
/// gets one entry for each value of these: `later` has them by their bits, as codeword, its
/// length and symbol.
struct Lits {
    later: [[(u16, u8, u8); 32]; LIT_BITS + 1],
    n: [u8; LIT_BITS + 1],
}
impl Table<LIT_SIZE> for Lits {
    type Entry = u32;
    const BITS: usize = LIT_BITS;
    #[inline(always)]
    fn entry(&mut self, sym: u16, codeword: usize, len: usize) -> u32 {
        if sym < 256 {
            return LITERAL | (u32::from(sym) << 8) | len as u32;
        }
        let s = usize::from(sym - 256) & 31;
        if s == 0 {
            return SPECIAL | ((len as u32) << 8);
        }
        let extra = usize::from(LEN_EXTRA[s - 1]);
        if extra == 0 {
            return (u32::from(LEN_BASE[s - 1]) << 16) | ((len as u32) << 8);
        }
        if codeword != usize::MAX && len + extra <= LIT_BITS {
            let n = &mut self.n[len + extra];
            self.later[len + extra][usize::from(*n & 31)] = (codeword as u16, len as u8, s as u8);
            *n += 1;
        }
        SPECIAL | ((s as u32) << 16) | ((len as u32) << 8)
    }
    #[inline(always)]
    fn done(&mut self, table: &mut [u32; LIT_SIZE], len: usize) {
        for &(codeword, bits, s) in &self.later[len][..usize::from(self.n[len] & 31)] {
            let base = u32::from(LEN_BASE[usize::from(s) - 1]);
            for x in 0..1usize << (len - usize::from(bits)) {
                let i = usize::from(codeword) | (x << bits);
                table[i & (LIT_SIZE - 1)] = ((base + x as u32) << 16) | ((len as u32) << 8);
            }
        }
    }
    fn link(start: usize, bits: usize) -> u32 {
        // subtables have an even number of entries, and the last starts below 2342
        let half = (start - (1 << LIT_BITS)) / 2;
        SPECIAL | SUB | ((half as u32) << 16) | ((bits as u32) << 8)
    }
}

/// Is it likely that the index bits hold the codewords of two literals? Going by the lengths,
/// in at least half of all places.
fn literals_come_in_pairs(s: &Code) -> bool {
    // the part of all index values that start with a literal of up to so many bits
    let mut upto = [0u64; LIT_BITS + 1];
    let mut part = [0u64; LIT_BITS + 1];
    let mut at = s.first;
    for l in 1..=LIT_BITS {
        let n = s.count[l] as usize;
        let literals = (s.symbols[at & 511..].iter().take(n)).filter(|&&x| x < 256);
        part[l] = (literals.count() as u64) << (LIT_BITS - l);
        upto[l] = upto[l - 1] + part[l];
        at += n;
    }
    let both: u64 = (1..LIT_BITS).map(|l| part[l] * upto[LIT_BITS - l]).sum();
    both >= 1 << (2 * LIT_BITS - 1)
}

/// Puts a second literal into each entry of a literal that leaves enough index bits for the
/// codeword of one.
fn pair_literals(table: &mut [u32; LIT_SIZE], s: &Code) {
    let mut single = [0u32; 1 << LIT_BITS];
    single.copy_from_slice(&table[..1 << LIT_BITS]);
    let mut next = s.first;
    let mut codeword = 0usize;
    for len in 1..LIT_BITS {
        let ones = (1usize << len) - 1;
        let left = LIT_BITS - len;
        for _ in 0..s.count[len] {
            let sym = s.symbols[next & 511];
            next += 1;
            if sym < 256 {
                let a = LITERAL | (u32::from(sym) << 8) | len as u32;
                let mut i = codeword;
                for &b in &single[..1 << left] {
                    // sums: two times LITERAL, the bits of both
                    let both = a.wrapping_add((b & 0xff00) << 8) + (b & 63) + LITERAL;
                    let fits = b >= LITERAL && (b & 63) as usize <= left;
                    table[i & (LIT_SIZE - 1)] = if fits { both } else { a };
                    i += 1 << len;
                }
            }
            if codeword == ones {
                return;
            }
            codeword = next_codeword(codeword, ones);
        }
    }
}

/// Where the output goes. The positions given are inside by the checks of the decoder.
trait Out {
    /// Bytes of output there is room for.
    fn room(&self) -> usize;
    /// While the output is shorter than this, a turn of the fast loop has room to work in.
    fn fast_end(&self) -> usize;
    fn byte(&self, at: usize) -> u8;
    fn put(&mut self, at: usize, v: u8);
    fn put2(&mut self, at: usize, v: [u8; 2]);
    fn load(&self, at: usize) -> [u8; 8];
    fn store(&mut self, at: usize, v: [u8; 8]);
    fn put_all(&mut self, at: usize, v: &[u8]);
}

/// A BGZF block: with positions below 64 KiB no access can be out of bounds.
impl Out for [u8; WINDOW] {
    #[inline(always)]
    fn room(&self) -> usize {
        BLOCK
    }
    /// No access of a turn may start at 64 KiB or behind it: the mask would lead it to the start
    /// of the block. The last one of [`copy_match`] starts up to 32 - 8 bytes behind the match.
    #[inline(always)]
    fn fast_end(&self) -> usize {
        BLOCK - TURN_OUT - STRIDE
    }
    #[inline(always)]
    fn byte(&self, at: usize) -> u8 {
        self[at & (BLOCK - 1)]
    }
    #[inline(always)]
    fn put(&mut self, at: usize, v: u8) {
        self[at & (BLOCK - 1)] = v;
    }
    #[inline(always)]
    fn put2(&mut self, at: usize, v: [u8; 2]) {
        let at = at & (BLOCK - 1);
        self[at..at + 2].copy_from_slice(&v);
    }
    #[inline(always)]
    fn load(&self, at: usize) -> [u8; 8] {
        let at = at & (BLOCK - 1);
        let mut v = [0; 8];
        v.copy_from_slice(&self[at..at + 8]);
        v
    }
    #[inline(always)]
    fn store(&mut self, at: usize, v: [u8; 8]) {
        let at = at & (BLOCK - 1);
        self[at..at + 8].copy_from_slice(&v);
    }
    fn put_all(&mut self, at: usize, v: &[u8]) {
        self[at..at + v.len()].copy_from_slice(v);
    }
}

/// Any other output.
impl Out for [u8] {
    #[inline(always)]
    fn room(&self) -> usize {
        self.len()
    }
    #[inline(always)]
    fn fast_end(&self) -> usize {
        self.len().saturating_sub(TURN_OUT + SLACK)
    }
    #[inline(always)]
    fn byte(&self, at: usize) -> u8 {
        self[at]
    }
    #[inline(always)]
    fn put(&mut self, at: usize, v: u8) {
        self[at] = v;
    }
    #[inline(always)]
    fn put2(&mut self, at: usize, v: [u8; 2]) {
        self[at..at + 2].copy_from_slice(&v);
    }
    #[inline(always)]
    fn load(&self, at: usize) -> [u8; 8] {
        let mut v = [0; 8];
        v.copy_from_slice(&self[at..at + 8]);
        v
    }
    #[inline(always)]
    fn store(&mut self, at: usize, v: [u8; 8]) {
        self[at..at + 8].copy_from_slice(&v);
    }
    fn put_all(&mut self, at: usize, v: &[u8]) {
        self[at..at + v.len()].copy_from_slice(v);
    }
}

/// Where the fast loop takes its input from.
trait In {
    /// The eight bytes from `at` on, which are there by the checks of the decoder.
    fn word(&self, at: usize) -> Option<u64>;
}

impl In for [u8] {
    #[inline(always)]
    fn word(&self, at: usize) -> Option<u64> {
        Some(u64::from_le_bytes(*self.get(at..)?.first_chunk::<8>()?))
    }
}

/// Bytes that start with the compressed data of a BGZF block and go on with whatever lies
/// behind it: with positions below 64 KiB no access can be out of bounds.
pub const AHEAD: usize = BLOCK + 8;
impl In for [u8; AHEAD] {
    #[inline(always)]
    fn word(&self, at: usize) -> Option<u64> {
        let at = at & (BLOCK - 1);
        let mut v = [0; 8];
        v.copy_from_slice(&self[at..at + 8]);
        Some(u64::from_le_bytes(v))
    }
}

/// The input as a bit stream.
#[derive(Clone, Copy, Default)]
struct Bits {
    /// How many bytes of the input are in `buf`; more than there are when bits past its end
    /// were asked for (they are zeros).
    at: usize,
    buf: u64,
    /// The low 6 bits: how many bits of `buf` count. What lies above them is right already,
    /// but not yet part of `at`. The other bits are anything.
    left: u32,
}

impl Bits {
    /// `REFILL_BITS_BRANCHLESS`: at least 56 bits count from here on, and all 64 are right.
    #[inline(always)]
    fn refill(&mut self, src: &[u8]) {
        let word = match src.get(self.at..).and_then(<[u8]>::first_chunk::<8>) {
            Some(w) => u64::from_le_bytes(*w),
            None => last_word(src, self.at),
        };
        self.buf |= word << (self.left & 63);
        self.at += 7 - ((self.left as usize >> 3) & 7);
        self.left |= 0x38;
    }

    /// Drops as many bits as the low byte of `n` (below 64) says.
    #[inline(always)]
    fn drop(&mut self, n: u32) {
        self.buf >>= n & 63;
        self.left = self.left.wrapping_sub(n);
    }

    /// The next `n` bits, not dropped.
    #[inline(always)]
    fn peek(&self, n: u32) -> usize {
        self.buf as usize & ((1 << n) - 1)
    }

    /// Bits used so far.
    fn used(&self) -> usize {
        self.at * 8 - (self.left & 63) as usize
    }
}

/// The bytes of `src` from `at` on, zeros behind its end.
#[cold]
fn last_word(src: &[u8], at: usize) -> u64 {
    let mut w = [0u8; 8];
    for (k, b) in w.iter_mut().enumerate() {
        *b = src.get(at + k).copied().unwrap_or(0);
    }
    u64::from_le_bytes(w)
}

/// The match of `len` bytes that starts `dist` before `n`, written from `n` on, and up to
/// [`SLACK`] bytes behind its end.
#[inline(always)]
fn copy_match<O: Out + ?Sized>(out: &mut O, n: usize, dist: usize, len: usize) {
    let from = n - dist;
    if dist >= 8 {
        // 32 bytes are enough for nine of ten; word by word, as they may overlap
        let mut k = 0;
        loop {
            out.store(n + k, out.load(from + k));
            out.store(n + k + 8, out.load(from + k + 8));
            out.store(n + k + 16, out.load(from + k + 16));
            out.store(n + k + 24, out.load(from + k + 24));
            k += STRIDE;
            if k >= len {
                break;
            }
        }
    } else {
        // `dist` bytes over and over: a word full of them, put down at every multiple
        const TIMES: [u64; 8] = [
            0,
            0x0101_0101_0101_0101,
            0x0001_0001_0001_0001,
            0x0001_0000_0100_0001,
            0x0000_0001_0000_0001,
            0x0000_0100_0000_0001,
            0x0001_0000_0000_0001,
            0x0100_0000_0000_0001,
        ];
        const STEP: [usize; 8] = [8, 8, 8, 6, 8, 5, 6, 7];
        let d = dist & 7;
        let one = u64::from_le_bytes(out.load(from)) & ((1u64 << (8 * d)) - 1);
        let word = one.wrapping_mul(TIMES[d]).to_le_bytes();
        let mut k = 0;
        while k < len {
            out.store(n + k, word);
            k += STEP[d];
        }
    }
}

struct Tables {
    lit: [u32; LIT_SIZE],
    off: [u64; OFF_SIZE],
    /// `lit` has entries of two literals.
    paired: bool,
}

/// The decoder: its tables, kept from one stream to the next.
pub struct Inflater {
    t: Box<Tables>,
    /// The tables are those of the fixed codes (`static_codes_loaded`).
    fixed: bool,
}

impl std::fmt::Debug for Inflater {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Inflater").finish_non_exhaustive()
    }
}

impl Default for Inflater {
    fn default() -> Self {
        Self::new()
    }
}

impl Inflater {
    pub fn new() -> Self {
        Self {
            t: Box::new(Tables {
                lit: [0; LIT_SIZE],
                off: [0; OFF_SIZE],
                paired: false,
            }),
            fixed: false,
        }
    }

    /// The deflate stream that `src` starts with, for a room of 64 KiB: bytes of output (now
    /// at the start of `out`) and of input. `None`: not decoded, see the head of this file.
    /// What lies in `out` behind the output is anything, in both cases.
    pub fn block(&mut self, src: &[u8], out: &mut [u8; WINDOW]) -> Option<(usize, usize)> {
        self.stream(src, src, out)
    }

    /// [`Inflater::block`] for the first `len` bytes (64 KiB at most) of `ahead`: the same
    /// result in less time.
    pub fn block_ahead(
        &mut self,
        ahead: &[u8; AHEAD],
        len: usize,
        out: &mut [u8; WINDOW],
    ) -> Option<(usize, usize)> {
        self.stream(&ahead[..len.min(BLOCK)], ahead, out)
    }

    /// [`Inflater::block`] with all of `out` for a room.
    pub fn slice(&mut self, src: &[u8], out: &mut [u8]) -> Option<(usize, usize)> {
        self.stream(src, src, out)
    }

    /// `fast` is `src` for the fast loop, which stops before the end of `src`.
    fn stream<I: In + ?Sized, O: Out + ?Sized>(
        &mut self,
        src: &[u8],
        fast: &I,
        out: &mut O,
    ) -> Option<(usize, usize)> {
        let mut n = 0usize;
        let mut b = Bits::default();
        loop {
            // past the end of the input: libdeflate refuses the stream, now or later
            if b.at > src.len() + 8 {
                return None;
            }
            b.refill(src);
            let last = b.buf & 1 != 0;
            match (b.buf >> 1) & 3 {
                0 => {
                    b.drop(3);
                    let p = b.used().div_ceil(8);
                    let head = src.get(p..)?.first_chunk::<4>()?;
                    let len = u16::from_le_bytes([head[0], head[1]]);
                    if len != !u16::from_le_bytes([head[2], head[3]]) {
                        return None;
                    }
                    let len = usize::from(len);
                    if len > out.room() - n {
                        return None;
                    }
                    out.put_all(n, src.get(p + 4..p + 4 + len)?);
                    n += len;
                    b = Bits {
                        at: p + 4 + len,
                        ..Bits::default()
                    };
                }
                3 => return None,
                kind => {
                    if kind == 2 {
                        self.fixed = false;
                        self.dynamic_tables(src, &mut b)?;
                    } else {
                        b.drop(3);
                        if !self.fixed {
                            self.fixed_tables()?;
                        }
                    }
                    if n < out.fast_end() {
                        n = if self.t.paired {
                            self.t.symbols::<I, O, true>(src, fast, out, n, &mut b)?
                        } else {
                            self.t.symbols::<I, O, false>(src, fast, out, n, &mut b)?
                        };
                    } else {
                        n = self.t.last_symbols(src, out, n, &mut b)?;
                    }
                }
            }
            if last {
                let used = b.used();
                return (used <= src.len() * 8).then(|| (n, used.div_ceil(8)));
            }
        }
    }

    fn fixed_tables(&mut self) -> Option<()> {
        let mut lens = [8u8; NUM_LITLEN];
        lens[144..256].fill(9);
        lens[256..280].fill(7);
        self.tables(&lens, &[5; NUM_OFFSET])?;
        self.fixed = true;
        Some(())
    }

    fn tables(&mut self, lit: &[u8], off: &[u8]) -> Option<()> {
        build(&mut Offsets, &mut self.t.off, &Code::new(off)?)?;
        let lit = Code::new(lit)?;
        let mut kind = Lits {
            later: [[(0, 0, 0); 32]; LIT_BITS + 1],
            n: [0; LIT_BITS + 1],
        };
        build(&mut kind, &mut self.t.lit, &lit)?;
        self.t.paired = lit.lone.is_none() && literals_come_in_pairs(&lit);
        if self.t.paired {
            pair_literals(&mut self.t.lit, &lit);
        }
        Some(())
    }

    /// The header of a dynamic block, `bits` being refilled and at its first bit.
    fn dynamic_tables(&mut self, src: &[u8], bits: &mut Bits) -> Option<()> {
        let mut b = *bits;
        b.drop(3);
        let nlit = 257 + b.peek(5);
        b.drop(5);
        let noff = 1 + b.peek(5);
        b.drop(5);
        let npre = 4 + b.peek(4);
        b.drop(4);
        b.refill(src);
        let mut pre_lens = [0u8; 19];
        for (k, &i) in PRECODE_ORDER.iter().take(npre).enumerate() {
            if k == 16 {
                b.refill(src);
            }
            pre_lens[i] = b.peek(3) as u8;
            b.drop(3);
        }
        let mut pre = [0u8; PRE_SIZE];
        build(&mut Precode, &mut pre, &Code::new(&pre_lens)?)?;
        // a run may go up to 137 lengths past the last one
        let mut lens = [0u8; 512];
        let total = nlit + noff;
        let mut i = 0usize;
        b.refill(src);
        while i < total {
            if b.left & 63 < 14 {
                b.refill(src);
            }
            let e = pre[b.peek(PRE_BITS as u32) & (PRE_SIZE - 1)];
            b.drop(u32::from(e & 7));
            match e >> 3 {
                16 => {
                    let v = lens[i.checked_sub(1)? & 511];
                    lens[i & 511..][..6].fill(v);
                    i += 3 + b.peek(2);
                    b.drop(2);
                }
                17 => {
                    lens[i & 511..][..10].fill(0);
                    i += 3 + b.peek(3);
                    b.drop(3);
                }
                18 => {
                    let run = 11 + b.peek(7);
                    lens[i & 511..][..run].fill(0);
                    i += run;
                    b.drop(7);
                }
                sym => {
                    lens[i & 511] = sym;
                    i += 1;
                }
            }
        }
        if i != total {
            return None;
        }
        *bits = b;
        self.tables(&lens[..nlit], &lens[nlit..total])
    }
}

impl Tables {
    /// The symbols of one Huffman block, from `out[n]` on; the new end of the output. `PAIRED`
    /// as in [`Tables`].
    fn symbols<I: In + ?Sized, O: Out + ?Sized, const PAIRED: bool>(
        &self,
        src: &[u8],
        fast: &I,
        out: &mut O,
        mut n: usize,
        bits: &mut Bits,
    ) -> Option<usize> {
        // the state in variables of its own: they stay in registers
        let (mut at, mut buf, mut left) = (bits.at, bits.buf, bits.left);
        let lim = src.len().saturating_sub(TURN_IN);
        macro_rules! refill {
            () => {
                buf |= fast.word(at)? << (left & 63);
                at += 7 - ((left as usize >> 3) & 7);
                left |= 0x38;
            };
        }
        macro_rules! drop {
            ($n:expr) => {
                let k: u32 = $n;
                buf >>= k & 63;
                left = left.wrapping_sub(k);
            };
        }
        macro_rules! next_entry {
            () => {
                self.lit[buf as usize & ((1 << LIT_BITS) - 1)]
            };
        }
        // the literals of an entry, or nothing (of consequence: one or two bytes are written
        // that the next output covers) when it has none
        macro_rules! literals {
            ($e:expr) => {
                if PAIRED {
                    out.put2(n, (($e >> 8) as u16).to_le_bytes());
                } else {
                    out.put(n, ($e >> 8) as u8);
                }
                n += ($e >> 30) as usize;
                drop!($e);
            };
        }
        if at < lim {
            refill!();
            // looked up before the refill, or after: the bits it needs are there in any case
            let mut e = next_entry!();
            // a turn starts with 56 bits or more; it drops 11 at most for each entry of the
            // main table, 15 and 5 for a length and 15 and 13 for an offset
            while at < lim && n < out.fast_end() {
                literals!(e);
                e = next_entry!();
                if e >= SPECIAL {
                    if e >= LITERAL {
                        literals!(e);
                        e = next_entry!();
                        literals!(e);
                        e = next_entry!();
                        refill!();
                        continue;
                    }
                    if e & SUB != 0 {
                        drop!(LIT_BITS as u32);
                        let sub = buf as usize & ((1 << ((e >> 8) & 15)) - 1);
                        let start = (1 << LIT_BITS) + ((e >> 16) & 0xff) as usize * 2;
                        e = self.lit[(start + sub) & (LIT_SIZE - 1)];
                        if e >= LITERAL {
                            literals!(e);
                            refill!();
                            e = next_entry!();
                            continue;
                        }
                    }
                    if e & SPECIAL != 0 {
                        drop!((e >> 8) & 63);
                        let s = (e >> 16) as usize & 31;
                        if s == 0 {
                            *bits = Bits { at, buf, left };
                            return Some(n);
                        }
                        let extra = u32::from(LEN_EXTRA[s - 1]);
                        let len = u32::from(LEN_BASE[s - 1]) + (buf as u32 & ((1 << extra) - 1));
                        drop!(extra);
                        // a length with nothing left to drop
                        e = len << 16;
                    }
                    refill!();
                }
                drop!(e >> 8);
                let len = (e >> 16) as usize;
                let mut o = self.off[buf as usize & ((1 << OFF_BITS) - 1)];
                if o & FAR != 0 {
                    drop!(OFF_BITS as u32);
                    let sub = buf as usize & ((1 << ((o >> 8) & 15)) - 1);
                    o = self.off[((o >> 32) as usize + sub) & (OFF_SIZE - 1)];
                }
                let extra = (buf >> ((o >> 8) & 63)) as u32 & (o as u32 >> 16);
                let dist = (o >> 32) as usize + extra as usize;
                drop!(o as u32);
                if dist > n {
                    return None;
                }
                e = next_entry!();
                refill!();
                copy_match(out, n, dist, len);
                n += len;
            }
        }
        *bits = Bits { at, buf, left };
        self.last_symbols(src, out, n, bits)
    }

    /// As [`Tables::symbols`], near an end of the input or of the output: an entry at a time,
    /// with every check.
    fn last_symbols<O: Out + ?Sized>(
        &self,
        src: &[u8],
        out: &mut O,
        mut n: usize,
        b: &mut Bits,
    ) -> Option<usize> {
        loop {
            if b.at > src.len() + 8 {
                return None;
            }
            b.refill(src);
            let mut e = self.lit[b.peek(LIT_BITS as u32) & (LIT_SIZE - 1)];
            if e < LITERAL && e & SUB != 0 {
                b.drop(LIT_BITS as u32);
                let start = (1 << LIT_BITS) + ((e >> 16) & 0xff) as usize * 2;
                e = self.lit[(start + b.peek((e >> 8) & 15)) & (LIT_SIZE - 1)];
            }
            if e >= LITERAL {
                let two = ((e >> 8) as u16).to_le_bytes();
                for &c in two.iter().take((e >> 30) as usize) {
                    if n >= out.room() {
                        return None;
                    }
                    out.put(n, c);
                    n += 1;
                }
                b.drop(e & 63);
                continue;
            }
            b.drop((e >> 8) & 63);
            let mut len = (e >> 16) as usize & 0x1ff;
            if e & SPECIAL != 0 {
                let s = len & 31;
                if s == 0 {
                    return Some(n);
                }
                let extra = u32::from(LEN_EXTRA[s - 1]);
                len = usize::from(LEN_BASE[s - 1]) + b.peek(extra);
                b.drop(extra);
            }
            if len > out.room() - n {
                return None;
            }
            b.refill(src);
            let mut o = self.off[b.peek(OFF_BITS as u32) & (OFF_SIZE - 1)];
            if o & FAR != 0 {
                b.drop(OFF_BITS as u32);
                o = self.off[((o >> 32) as usize + b.peek((o >> 8) as u32 & 15)) & (OFF_SIZE - 1)];
            }
            let extra = (b.buf >> ((o >> 8) & 63)) as u32 & (o as u32 >> 16);
            let dist = (o >> 32) as usize + extra as usize;
            b.drop(o as u32 & 63);
            if dist > n {
                return None;
            }
            for k in n..n + len {
                out.put(k, out.byte(k - dist));
            }
            n += len;
        }
    }
}
