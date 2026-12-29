//! The writer under `sam_format1`: a line grows inside a buffer that is made long enough
//! first, so that numbers and short strings are stored whole words at a time, without a call
//! or a guess for each byte. What it writes is what the plain helpers of
//! [`crate::kstring`] write; the tests compare the two.
use crate::kstring::DIGIT_PAIRS;
use crate::record::{BAM_CIGAR_STR, SEQ_NT16_STR, SEQ_NT16_TABLE};

/// What the stores below may touch behind the end of the text.
const SLACK: usize = 32;

pub(super) struct Line<'a> {
    v: &'a mut Vec<u8>,
    /// The end of the text; `v` is longer.
    n: usize,
}

/// `10^i` where the number of digits changes within a power of two: the digits of `x` are
/// `(x + DIGITS[log2 x]) >> 32`.
static DIGITS: [u64; 32] = {
    let mut t = [0u64; 32];
    let mut i = 0;
    while i < 32 {
        // the digits of 2^i, and the first number with one digit more
        let mut d = 1u64;
        let mut p = 10u64;
        while p <= 1 << i {
            p *= 10;
            d += 1;
        }
        t[i] = if p < 1 << (i + 1) {
            ((d + 1) << 32) - p
        } else {
            d << 32
        };
        i += 1;
    }
    t
};

/// The decimal digits of `x`, 1 for 0.
#[inline]
fn digits(x: u32) -> usize {
    ((u64::from(x) + DIGITS[(x | 1).ilog2() as usize]) >> 32) as usize
}

/// `x < 10^4` as four digits, the first in the lowest byte.
#[inline]
fn four(x: u32) -> u32 {
    let (a, b) = (
        DIGIT_PAIRS[(x / 100 % 100) as usize],
        DIGIT_PAIRS[(x % 100) as usize],
    );
    u32::from_le_bytes([a[0], a[1], b[0], b[1]])
}

/// ",0" to ",255", padded with NULs, and their lengths.
static BYTE_VALUES: [([u8; 4], u8); 256] = {
    let mut t = [([0u8; 4], 0u8); 256];
    let mut i = 0;
    while i < 256 {
        let d = [
            b'0' + (i / 100) as u8,
            b'0' + (i / 10 % 10) as u8,
            b'0' + (i % 10) as u8,
        ];
        t[i] = if i > 99 {
            ([b',', d[0], d[1], d[2]], 4)
        } else if i > 9 {
            ([b',', d[1], d[2], 0], 3)
        } else {
            ([b',', d[2], 0, 0], 2)
        };
        i += 1;
    }
    t
};

/// The two bases of every packed byte.
static BASE_PAIRS: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [SEQ_NT16_STR[i >> 4], SEQ_NT16_STR[i & 0xf]];
        i += 1;
    }
    t
};

/// The letters of the codes `A`, `C`, `G`, `T` and `N`, 0 for the others, which are counted
/// in `other`. Written so that the compiler does the 16 at once.
#[inline(always)]
#[allow(clippy::inline_always)] // vector code only inside the loop it is called from
fn letters(codes: &mut [u8; 16], other: &mut u8) {
    for x in codes {
        let c = *x;
        let is = |code: u8, letter: u8| if c == code { letter } else { 0 };
        *x = is(1, b'A') | is(2, b'C') | is(4, b'G') | is(8, b'T') | is(15, b'N');
        *other |= u8::from(*x == 0);
    }
}

/// 32 bases at a time. (A function of its own: inside a larger one the compiler falls back
/// to single bytes.)
#[inline(never)]
fn many_bases(seqs: &[[u8; 16]], outs: &mut [[u8; 32]]) {
    for (s, o) in seqs.iter().zip(outs) {
        let (mut high, mut low) = ([0u8; 16], [0u8; 16]);
        for i in 0..16 {
            high[i] = s[i] >> 4;
            low[i] = s[i] & 15;
        }
        let mut other = 0;
        letters(&mut high, &mut other);
        letters(&mut low, &mut other);
        for i in 0..16 {
            o[2 * i] = high[i];
            o[2 * i + 1] = low[i];
        }
        if other != 0 {
            for (o, &b) in o.as_chunks_mut::<2>().0.iter_mut().zip(s) {
                *o = BASE_PAIRS[usize::from(b)];
            }
        }
    }
}

/// The way back, for the parser: `A`, `C`, `G`, `T` and `N` by comparisons, 32 at a time,
/// and by the table what has another letter among them. A function of its own like
/// [`many_bases`].
#[inline(never)]
fn many_codes(seqs: &[[u8; 32]], outs: &mut [[u8; 16]]) {
    for (s, o) in seqs.iter().zip(outs) {
        let (mut high, mut low) = ([0u8; 16], [0u8; 16]);
        for i in 0..16 {
            high[i] = s[2 * i];
            low[i] = s[2 * i + 1];
        }
        let mut other = 0;
        codes(&mut high, &mut other);
        codes(&mut low, &mut other);
        for i in 0..16 {
            o[i] = (high[i] << 4) | low[i];
        }
        if other != 0 {
            for (o, w) in o.iter_mut().zip(s.as_chunks::<2>().0) {
                *o = pack(*w);
            }
        }
    }
}

/// The codes of `A`, `C`, `G`, `T` and `N`, 0 for the others, which are counted in `other`.
#[inline(always)]
#[allow(clippy::inline_always)] // as `letters`
fn codes(letters: &mut [u8; 16], other: &mut u8) {
    for x in letters {
        let c = *x;
        let is = |letter: u8, code: u8| if c == letter { code } else { 0 };
        *x = is(b'A', 1) | is(b'C', 2) | is(b'G', 4) | is(b'T', 8) | is(b'N', 15);
        *other |= u8::from(*x == 0);
    }
}

#[inline]
fn pack(w: [u8; 2]) -> u8 {
    (SEQ_NT16_TABLE[usize::from(w[0])] << 4) | SEQ_NT16_TABLE[usize::from(w[1])]
}

/// SEQ as BAM has it, two bases to a byte, behind what `out` holds.
pub(super) fn pack_bases(seq: &[u8], out: &mut Vec<u8>) {
    let at = out.len();
    out.resize(at + seq.len().div_ceil(2), 0);
    let (seqs, rest) = seq.as_chunks::<32>();
    let (outs, out_rest) = out[at..].as_chunks_mut::<16>();
    // the last whole chunk of `outs` may belong to 31 bases
    many_codes(seqs, &mut outs[..seqs.len()]);
    let out_rest = outs[seqs.len()..]
        .as_flattened_mut()
        .iter_mut()
        .chain(out_rest);
    let (pairs, last) = rest.as_chunks::<2>();
    let all = pairs.iter().copied().chain(last.iter().map(|&c| [c, 0]));
    for (o, w) in out_rest.zip(all) {
        *o = pack(w);
    }
    if last.len() == 1 {
        // the unused half of the last byte is 0
        *out.last_mut().expect("the base just written") &= 0xF0;
    }
}

/// A function of its own for the same reason.
#[inline(never)]
fn add_33(qual: &[u8], out: &mut [u8]) {
    let ((quals, q), (outs, o)) = (qual.as_chunks::<32>(), out.as_chunks_mut::<32>());
    for (o, q) in outs.iter_mut().zip(quals) {
        for i in 0..32 {
            o[i] = q[i].wrapping_add(33);
        }
    }
    for (o, &q) in o.iter_mut().zip(q) {
        *o = q.wrapping_add(33);
    }
}

impl<'a> Line<'a> {
    /// Writes behind what `v` holds.
    pub(super) fn new(v: &'a mut Vec<u8>) -> Self {
        let n = v.len();
        Self { v, n }
    }

    /// Writes in place of what `v` holds.
    pub(super) fn over(v: &'a mut Vec<u8>) -> Self {
        Self { v, n: 0 }
    }

    /// Makes room for `more` bytes of text: to be called before anything is written, with at
    /// least what is written until the next call.
    #[inline]
    pub(super) fn room(&mut self, more: usize) {
        let need = self.n + more + SLACK;
        if self.v.len() < need {
            self.grow(need);
        }
    }

    #[cold]
    fn grow(&mut self, need: usize) {
        self.v.resize(need + 64, 0);
    }

    /// The text is complete.
    pub(super) fn end(self) {
        self.v.truncate(self.n);
    }

    /// The buffer with the text so far, for a helper that appends to it; to be taken up
    /// again by [`Line::again`].
    pub(super) fn as_vec(&mut self) -> &mut Vec<u8> {
        self.v.truncate(self.n);
        self.v
    }

    /// After [`Line::as_vec`].
    pub(super) fn again(&mut self) {
        self.n = self.v.len();
    }

    #[inline]
    pub(super) fn byte(&mut self, c: u8) {
        self.v[self.n] = c;
        self.n += 1;
    }

    /// The first `len` bytes of `w`.
    #[inline]
    pub(super) fn word<const N: usize>(&mut self, w: [u8; N], len: usize) {
        self.v[self.n..self.n + N].copy_from_slice(&w);
        self.n += len;
    }

    /// `d[from..to]`.
    #[inline]
    pub(super) fn bytes(&mut self, d: &[u8], from: usize, to: usize) {
        let len = to - from;
        // a short string is copied with what is behind it
        match d.get(from..from + 32) {
            Some(w) if len <= 32 => self.v[self.n..self.n + 32].copy_from_slice(w),
            _ => self.v[self.n..self.n + len].copy_from_slice(&d[from..to]),
        }
        self.n += len;
    }

    /// `kputuw`.
    #[inline]
    pub(super) fn num(&mut self, x: u32) {
        let d = digits(x);
        if x < 10_000 {
            let w = four(x) >> ((32 - 8 * d) & 31);
            self.word(w.to_le_bytes(), d);
        } else {
            self.long_num(x, d);
        }
    }

    #[inline]
    fn long_num(&mut self, x: u32, d: usize) {
        let (high, low) = (x / 100_000_000, x % 100_000_000);
        let w = u64::from(four(low / 10_000)) | (u64::from(four(low % 10_000)) << 32);
        if high == 0 {
            self.word((w >> ((64 - 8 * d) & 63)).to_le_bytes(), d);
        } else {
            let h = DIGIT_PAIRS[high as usize];
            if high > 9 {
                self.byte(h[0]);
            }
            self.byte(h[1]);
            self.word(w.to_le_bytes(), 8);
        }
    }

    /// `kputll`.
    #[inline]
    pub(super) fn signed(&mut self, x: i64) {
        if x < 0 {
            self.byte(b'-');
        }
        match u32::try_from(x.unsigned_abs()) {
            Ok(x) => self.num(x),
            Err(_) => self.huge(x.unsigned_abs()),
        }
    }

    /// Beyond 32 bits: 20 digits at most, more than the caller counted on.
    #[cold]
    fn huge(&mut self, x: u64) {
        let len = self.v.len() + 20;
        crate::kstring::put_u64(x, self.as_vec());
        self.again();
        self.v.resize(len, 0);
    }

    /// The operations of a CIGAR.
    #[inline]
    pub(super) fn cigar(&mut self, ops: impl Iterator<Item = u32>) {
        for op in ops {
            self.num(op >> 4);
            self.byte(BAM_CIGAR_STR[(op & 0xf) as usize]);
        }
    }

    /// `nibble2base`: the `n` bases packed in `seq` as letters.
    pub(super) fn bases(&mut self, seq: &[u8], n: usize) {
        let (seq, out) = (&seq[..n.div_ceil(2)], &mut self.v[self.n..self.n + n]);
        let (outs, out_rest) = out.as_chunks_mut::<32>();
        let (seqs, _) = seq.as_chunks::<16>();
        many_bases(seqs, outs);
        let rest = &seq[outs.len() * 16..];
        let (pairs, last) = out_rest.as_chunks_mut::<2>();
        for (o, &b) in pairs.iter_mut().zip(rest) {
            *o = BASE_PAIRS[usize::from(b)];
        }
        if let ([o], Some(&b)) = (last, rest.last()) {
            *o = BASE_PAIRS[usize::from(b)][0];
        }
        self.n += n;
    }

    /// The qualities, 33 added to each.
    pub(super) fn quals(&mut self, qual: &[u8]) {
        add_33(qual, &mut self.v[self.n..self.n + qual.len()]);
        self.n += qual.len();
    }

    /// The values of a `B:C` array, each with its comma; room is made here.
    pub(super) fn byte_values(&mut self, d: &[u8]) {
        self.room(4 * d.len());
        for &x in d {
            let (w, len) = BYTE_VALUES[usize::from(x)];
            self.word(w, usize::from(len));
        }
    }

    /// The values of another integer array, each with its comma; room is made here.
    pub(super) fn values(&mut self, d: impl ExactSizeIterator<Item = i64>) {
        self.room(12 * d.len());
        for x in d {
            self.byte(b',');
            self.signed(x);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rnd(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    #[test]
    fn numbers_are_those_of_display() {
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        let check = |x: i64| {
            let mut got = b"ab".to_vec();
            let mut l = Line::new(&mut got);
            l.room(20);
            l.signed(x);
            l.byte(b'!');
            if let Ok(x) = u32::try_from(x) {
                l.room(20);
                l.num(x);
            }
            l.end();
            let more = u32::try_from(x).map_or(String::new(), |x| x.to_string());
            assert_eq!(got, format!("ab{x}!{more}").into_bytes());
        };
        for x in 0..20_100 {
            check(x);
        }
        for x in [i64::MIN, i64::MAX, i64::from(i32::MIN), i64::from(u32::MAX)] {
            for y in -3..=3 {
                check(x.saturating_add(y));
            }
        }
        for p in 0..19 {
            for y in -2..=2 {
                check(10i64.pow(p) + y);
                check(-(10i64.pow(p) + y));
                check((1i64 << (3 * p)) + y);
            }
        }
        for _ in 0..200_000 {
            let r = rnd(&mut s);
            check((r >> (r & 63)) as i64);
        }
    }

    #[test]
    fn bases_and_qualities_are_those_of_the_plain_loops() {
        let mut s = 0x1234_5678_9ABC_DEF1u64;
        for n in (0..200usize).chain([255, 256, 257, 4000, 4001]) {
            for kind in 0..3 {
                let seq: Vec<u8> = (0..n.div_ceil(2))
                    .map(|_| {
                        let r = rnd(&mut s);
                        let acgtn = [1u8, 2, 4, 8, 15];
                        let one = |r: u64| acgtn[(r % 5) as usize];
                        match kind {
                            0 => one(r) << 4 | one(r >> 8),
                            1 if r & 0xF00 != 0 => one(r) << 4 | one(r >> 16),
                            _ => r as u8,
                        }
                    })
                    .collect();
                let mut got = b"x".to_vec();
                let mut l = Line::new(&mut got);
                l.room(n);
                l.bases(&seq, n);
                l.end();
                let mut want = b"x".to_vec();
                for i in 0..n {
                    let b = seq[i / 2];
                    let code = if i % 2 == 0 { b >> 4 } else { b & 15 };
                    want.push(SEQ_NT16_STR[usize::from(code)]);
                }
                assert_eq!(got, want, "{n} bases");
                // and back again, also from letters of any kind
                let letters: Vec<u8> = match kind {
                    2 => (0..n).map(|_| rnd(&mut s) as u8).collect(),
                    _ => want[1..].to_vec(),
                };
                let mut got = b"xy".to_vec();
                pack_bases(&letters, &mut got);
                let mut want = b"xy".to_vec();
                for w in letters.chunks(2) {
                    let code = |i: usize| w.get(i).map_or(0, |&c| SEQ_NT16_TABLE[usize::from(c)]);
                    want.push(code(0) << 4 | code(1));
                }
                assert_eq!(got, want, "{n} letters");
            }
            let qual: Vec<u8> = (0..n).map(|_| rnd(&mut s) as u8).collect();
            let mut got = Vec::new();
            let mut l = Line::new(&mut got);
            l.room(n);
            l.quals(&qual);
            l.byte_values(&qual);
            l.values(qual.iter().map(|&x| i64::from(x as i8)));
            l.end();
            let mut want: Vec<u8> = qual.iter().map(|x| x.wrapping_add(33)).collect();
            for x in &qual {
                want.extend_from_slice(format!(",{x}").as_bytes());
            }
            for x in &qual {
                want.extend_from_slice(format!(",{}", *x as i8).as_bytes());
            }
            assert_eq!(got, want);
        }
    }

    #[test]
    fn strings_are_copied_from_anywhere() {
        let d: Vec<u8> = (0..100).collect();
        for from in 0..=100 {
            for to in from..=100 {
                let mut got = b"<".to_vec();
                let mut l = Line::new(&mut got);
                l.room(to - from + 1);
                l.bytes(&d, from, to);
                l.byte(b'>');
                l.end();
                assert_eq!(got, [b"<", &d[from..to], b">"].concat());
            }
        }
    }
}
