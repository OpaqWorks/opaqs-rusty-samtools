//! The decisions of `libdeflate_deflate_decompress` (libdeflate 1.26), which htslib's
//! libdeflate build runs on every BGZF block (`bgzf_uncompress`). libdeflate accepts some
//! damaged streams that zlib refuses, so this is not left to an inflate of zlib's rules: for
//! any input and output room this returns what libdeflate returns, success with the same
//! bytes, `LIBDEFLATE_BAD_DATA` or `LIBDEFLATE_INSUFFICIENT_SPACE`. Each rule was measured on
//! the libdeflate.dll that samtools 1.25 ships with (ledger D7, "Fix A notes"):
//!
//! * litlen symbols 286 and 287 are length 258 (no extra bits) and offset symbols 30 and 31
//!   are offset 24577 + 13 extra bits, as 285 and 29 are; a dynamic header may declare 288
//!   litlen and 32 offset symbols.
//! * an empty code (every length 0) reads one bit for each codeword and gives symbol 0; a code
//!   of a single length-1 codeword gives that symbol for both one-bit codewords; any other
//!   incomplete code, and any over-subscribed code (precode, litlen, offset), is bad data. The
//!   litlen code needs no end-of-block codeword.
//! * an offset may reach back to the first byte of the output (there is no 32 KiB window).
//! * past the end of the input the stream reads as zero bits; it is bad data when a block
//!   header or a literal/length symbol starts more than 8 bits past the end, when a stored
//!   block header ends past it, and when the final block ends past it.
//! * a literal into a full buffer, or a match longer than the room left (checked before its
//!   offset is read), is insufficient space; a stored block checks LEN against NLEN, then the
//!   room, then the input left.
//!
//! Two decoders: [`Inflater`], made for speed, decodes the streams libdeflate accepts and
//! says nothing about the others; the plain one ([`decompress_plain`], a bit at a time) then
//! says what is wrong with them.

mod fast;
pub use fast::{AHEAD, Inflater, WINDOW};
use std::cell::RefCell;

/// `LIBDEFLATE_BAD_DATA`.
pub const LIBDEFLATE_BAD_DATA: i32 = 1;
/// `LIBDEFLATE_INSUFFICIENT_SPACE`.
pub const LIBDEFLATE_INSUFFICIENT_SPACE: i32 = 3;

const BAD: i32 = LIBDEFLATE_BAD_DATA;
const SPACE: i32 = LIBDEFLATE_INSUFFICIENT_SPACE;

/// The order of the precode lengths in a dynamic block header.
const PRECODE_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];
/// Litlen symbols 257..=287: base length and extra bits (286 and 287 as 285).
const LEN_BASE: [u16; 31] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258, 258, 258,
];
const LEN_EXTRA: [u8; 31] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0, 0, 0,
];
/// Offset symbols 0..=31: base offset and extra bits (30 and 31 as 29).
const OFF_BASE: [u16; 32] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577, 24577, 24577,
];
const OFF_EXTRA: [u8; 32] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13, 13, 13,
];
const MAX_CODEWORD_LEN: usize = 15;

/// The input as a bit stream, least significant bit first, zero bits past its end.
struct Bits<'a> {
    src: &'a [u8],
    /// Bits consumed so far.
    pos: usize,
}

impl Bits<'_> {
    fn bit(&mut self) -> u32 {
        let i = self.pos;
        self.pos += 1;
        self.src
            .get(i >> 3)
            .map_or(0, |&b| u32::from(b >> (i & 7)) & 1)
    }

    fn bits(&mut self, n: u8) -> u32 {
        let mut v = 0;
        for k in 0..n {
            v |= self.bit() << k;
        }
        v
    }

    /// Bits consumed past the end of the input.
    fn overread(&self) -> usize {
        self.pos.saturating_sub(self.src.len() * 8)
    }
}

/// A prefix code as libdeflate builds it.
enum Code {
    /// The incomplete codes libdeflate allows (empty, or one codeword of length 1): every
    /// codeword is one bit long and gives this symbol.
    One(u16),
    /// A complete canonical code: codewords per length, symbols by length then value.
    Canonical {
        count: [u16; MAX_CODEWORD_LEN + 1],
        symbols: Vec<u16>,
    },
}

impl Code {
    /// `build_decode_table`; `None` when libdeflate refuses the lengths.
    fn new(lens: &[u8]) -> Option<Self> {
        let mut count = [0u16; MAX_CODEWORD_LEN + 1];
        for &l in lens {
            count[usize::from(l)] += 1;
        }
        let mut used = 0u32;
        for (l, &c) in count.iter().enumerate().skip(1) {
            used += u32::from(c) << (MAX_CODEWORD_LEN - l);
        }
        let full = 1u32 << MAX_CODEWORD_LEN;
        if used > full {
            return None;
        }
        if used < full {
            if used == 0 {
                return Some(Self::One(0));
            }
            if used == full >> 1 && count[1] == 1 {
                let s = lens.iter().position(|&l| l == 1)?;
                return Some(Self::One(s as u16));
            }
            return None;
        }
        let mut next = [0u16; MAX_CODEWORD_LEN + 2];
        for l in 1..=MAX_CODEWORD_LEN {
            next[l + 1] = next[l] + count[l];
        }
        let mut symbols = vec![0u16; usize::from(next[MAX_CODEWORD_LEN + 1])];
        for (s, &l) in lens.iter().enumerate() {
            if l != 0 {
                let at = &mut next[usize::from(l)];
                symbols[usize::from(*at)] = s as u16;
                *at += 1;
            }
        }
        count[0] = 0;
        Some(Self::Canonical { count, symbols })
    }

    fn decode(&self, b: &mut Bits<'_>) -> Option<usize> {
        match self {
            Self::One(s) => {
                b.bit();
                Some(usize::from(*s))
            }
            Self::Canonical { count, symbols } => {
                let (mut code, mut first, mut index) = (0usize, 0usize, 0usize);
                for &c in &count[1..] {
                    code |= b.bit() as usize;
                    let c = usize::from(c);
                    if code < first + c {
                        return symbols.get(index + code - first).map(|&s| usize::from(s));
                    }
                    index += c;
                    first = (first + c) << 1;
                    code <<= 1;
                }
                None
            }
        }
    }
}

fn fixed_codes() -> (Code, Code) {
    let mut lit = [8u8; 288];
    lit[144..256].fill(9);
    lit[256..280].fill(7);
    let lit = Code::new(&lit);
    let off = Code::new(&[5u8; 32]);
    match (lit, off) {
        (Some(l), Some(o)) => (l, o),
        _ => unreachable!("the fixed codes are complete"),
    }
}

/// A dynamic block header: the litlen and offset codes.
fn dynamic_codes(b: &mut Bits<'_>) -> Result<(Code, Code), i32> {
    let nlit = 257 + b.bits(5) as usize;
    let noff = 1 + b.bits(5) as usize;
    let npre = 4 + b.bits(4) as usize;
    let mut pre = [0u8; 19];
    for &i in &PRECODE_ORDER[..npre] {
        pre[i] = b.bits(3) as u8;
    }
    let pre = Code::new(&pre).ok_or(BAD)?;
    let total = nlit + noff;
    let mut lens: Vec<u8> = Vec::with_capacity(total + 138);
    while lens.len() < total {
        let (value, run) = match pre.decode(b).ok_or(BAD)? {
            s @ 0..=15 => (s as u8, 1),
            16 => (*lens.last().ok_or(BAD)?, 3 + b.bits(2)),
            17 => (0, 3 + b.bits(3)),
            _ => (0, 11 + b.bits(7)),
        };
        lens.resize(lens.len() + run as usize, value);
    }
    if lens.len() != total {
        return Err(BAD);
    }
    let off = Code::new(&lens[nlit..]).ok_or(BAD)?;
    let lit = Code::new(&lens[..nlit]).ok_or(BAD)?;
    Ok((lit, off))
}

/// The symbols of one Huffman block, appended to `out[..n]`; the new length.
fn huffman_block(
    b: &mut Bits<'_>,
    lit: &Code,
    off: &Code,
    out: &mut [u8],
    mut n: usize,
) -> Result<usize, i32> {
    loop {
        if b.overread() > 8 {
            return Err(BAD);
        }
        let s = lit.decode(b).ok_or(BAD)?;
        if s < 256 {
            *out.get_mut(n).ok_or(SPACE)? = s as u8;
            n += 1;
            continue;
        }
        if s == 256 {
            return Ok(n);
        }
        let k = s - 257;
        let len = usize::from(LEN_BASE[k]) + b.bits(LEN_EXTRA[k]) as usize;
        if len > out.len() - n {
            return Err(SPACE);
        }
        let ds = off.decode(b).ok_or(BAD)?;
        let dist = usize::from(OFF_BASE[ds]) + b.bits(OFF_EXTRA[ds]) as usize;
        if dist > n {
            return Err(BAD);
        }
        for i in n..n + len {
            out[i] = out[i - dist];
        }
        n += len;
    }
}

/// `libdeflate_deflate_decompress(d, src, src.len(), out, out.len(), &n)` on a fresh
/// decompressor: `Ok(n)` with `out[..n]` written, or the error number (1 or 3). Bytes of
/// `out` past `n` are left in an unspecified state.
pub fn decompress(src: &[u8], out: &mut [u8]) -> Result<usize, i32> {
    decompress_ex(src, out).map(|(n, _)| n)
}

/// `libdeflate_deflate_decompress_ex`: as [`decompress`], and also the number of input
/// bytes the stream took (`actual_in_nbytes`: the bits read, rounded up to whole bytes).
pub fn decompress_ex(src: &[u8], out: &mut [u8]) -> Result<(usize, usize), i32> {
    thread_local! {
        static INFLATER: RefCell<Inflater> = RefCell::new(Inflater::new());
    }
    match INFLATER.with_borrow_mut(|d| d.slice(src, out)) {
        Some(r) => Ok(r),
        None => decompress_plain(src, out),
    }
}

/// A buffer for [`Inflater::bgzf_block`].
pub fn window() -> Box<[u8; WINDOW]> {
    match vec![0u8; WINDOW].into_boxed_slice().try_into() {
        Ok(b) => b,
        Err(_) => unreachable!("the length is that of the array"),
    }
}

impl Inflater {
    /// [`decompress`] for a BGZF block: the room is 64 KiB, `out` has [`WINDOW`] bytes, and
    /// what lies in it past the output is anything.
    /// The input is `data[..len]`. Whatever lies behind it has no part in the result, but
    /// with [`AHEAD`] bytes in all it comes faster.
    pub fn bgzf_block(
        &mut self,
        data: &[u8],
        len: usize,
        out: &mut [u8; WINDOW],
    ) -> Result<usize, i32> {
        let src = &data[..len];
        let r = match data.first_chunk::<AHEAD>() {
            Some(ahead) if len <= AHEAD - 8 => self.block_ahead(ahead, len, out),
            _ => self.block(src, out),
        };
        match r {
            Some((n, _)) => Ok(n),
            None => decompress_plain(src, &mut out[..0x10000]).map(|(n, _)| n),
        }
    }
}

/// [`decompress_ex`] by the plain decoder alone.
pub fn decompress_plain(src: &[u8], out: &mut [u8]) -> Result<(usize, usize), i32> {
    let mut b = Bits { src, pos: 0 };
    let mut n = 0usize;
    loop {
        if b.overread() > 8 {
            return Err(BAD);
        }
        let last = b.bit() == 1;
        match b.bits(2) {
            0 => {
                if b.overread() > 0 {
                    return Err(BAD);
                }
                let p = b.pos.div_ceil(8);
                let head = src.get(p..p + 4).ok_or(BAD)?;
                let len = u16::from_le_bytes([head[0], head[1]]);
                if len != !u16::from_le_bytes([head[2], head[3]]) {
                    return Err(BAD);
                }
                let len = usize::from(len);
                if len > out.len() - n {
                    return Err(SPACE);
                }
                let data = src.get(p + 4..p + 4 + len).ok_or(BAD)?;
                out[n..n + len].copy_from_slice(data);
                n += len;
                b.pos = (p + 4 + len) * 8;
            }
            1 => {
                let (lit, off) = fixed_codes();
                n = huffman_block(&mut b, &lit, &off, out, n)?;
            }
            2 => {
                let (lit, off) = dynamic_codes(&mut b)?;
                n = huffman_block(&mut b, &lit, &off, out, n)?;
            }
            _ => return Err(BAD),
        }
        if last {
            if b.overread() > 0 {
                return Err(BAD);
            }
            return Ok((n, b.pos.div_ceil(8)));
        }
    }
}

#[cfg(test)]
mod tests;
