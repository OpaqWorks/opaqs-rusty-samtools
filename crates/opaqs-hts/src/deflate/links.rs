//! `hc_matchfinder.h` for inputs of less than 64 KiB (every BGZF block): the same candidates
//! in the same order as [`super::mf::Hc`], from tables made before the search.
//!
//! What a position finds in its hash bucket does not depend on the matches chosen: every
//! position enters the tables when it is passed, whether a match covers it or not, and the
//! place of the chain where a search stops (`node <= cutoff`, or the search depth) depends on
//! the position alone. So the bucket's content at each position can be written down in one
//! plain loop over the whole input, two hashes and four memory accesses for a position, with
//! nothing in between that the processor has to guess. The search is then left with the walk.
//!
//! The walk differs from the C's in how it tests a candidate. C compares the 4 bytes that end
//! where a longer match must go on, then the first 4, and measures the match; a third of the
//! candidates that pass turn out no longer than the best. Here a match of up to 7 bytes is
//! tested whole, in one word, so what passes is longer, and beyond that the last 8 bytes and
//! the first 8 are. A candidate that is longer than the best passes either way, and no other
//! counts, so the answers are the C's.
//!
//! A position is kept as its number plus 1, 0 is "none" (C: -32768). The first position of an
//! input goes into bucket 0 of both hash tables, whatever its bytes are, as in C, where
//! `next_hashes` starts as zeros.
//!
//! Level 1 (`ht_matchfinder.h`) is done alike: a bucket of its table holds the two latest
//! positions with a hash of 4 bytes, which are the last one and the last one before that.
//! (Where the C leaves the second entry of a bucket as it is, because the first is out of
//! reach, both are out of reach for good.)
use super::mf::{FastFinder, Finder, PAD, lz_hash, same3, table};

const N: usize = 1 << 16;
/// The longest input: positions plus 1 fit a `u16`.
pub(super) const MAX_INPUT: usize = N - 1;
/// `MATCHFINDER_WINDOW_SIZE`: a match starts at less than this before the current position.
const REACH: u16 = 1 << 15;

/// The input, from index 1 on.
type Bytes = [u8; N + PAD];

pub(super) struct Links {
    b: Box<Bytes>,
    head3: Box<[u16; 1 << 15]>,
    head4: Box<[u16; N]>,
    /// The latest earlier position with the same hash of 3 bytes.
    prev3: Box<[u16; N]>,
    /// The same for 4 bytes.
    prev4: Box<[u16; N]>,
}

/// The word at `at + off`; `off` is below 512 here, which the mask says to the compiler.
#[inline(always)]
#[allow(clippy::inline_always)] // the bounds checks go away only inside the caller
fn le64(b: &Bytes, at: u16, off: u32) -> u64 {
    let i = usize::from(at) + (off & 0x1FF) as usize;
    u64::from_le_bytes(b[i..i + 8].try_into().expect("8"))
}

/// `lz_extend` for two positions that agree in their first `len` bytes, at most `max`.
#[inline(always)]
#[allow(clippy::inline_always)]
fn extend(b: &Bytes, v: u16, p: u16, mut len: u32, max: u32) -> u32 {
    while len < max {
        let x = le64(b, v, len) ^ le64(b, p, len);
        if x != 0 {
            return (len + (x.trailing_zeros() >> 3)).min(max);
        }
        len += 8;
    }
    max
}

/// To the next candidate, or out: the end of the chain or of the search depth.
macro_rules! step {
    ($left:ident, $q:ident, $prev4:ident, $cutoff:ident, $found:expr) => {
        $left -= 1;
        if $left == 0 {
            return $found;
        }
        $q = $prev4[usize::from($q)];
        if $q <= $cutoff {
            return $found;
        }
    };
}

impl Links {
    pub(super) fn new() -> Self {
        Self {
            b: table(),
            head3: table(),
            head4: table(),
            prev3: table(),
            prev4: table(),
        }
    }

    /// The matches of 4 bytes and more for `v`, whose latest candidate is `q`: the length and
    /// the position, `len` and `v` when none is longer than `len` (3 at least). `max_len` is
    /// 8 at least.
    #[inline(always)]
    #[allow(clippy::inline_always)] // a call costs 5 % at level 5
    fn walk(
        &self,
        v: u16,
        mut q: u16,
        mut len: u32,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
    ) -> (u32, u16) {
        let (b, prev4) = (&*self.b, &*self.prev4);
        let cutoff = v.saturating_sub(REACH);
        let cur = le64(b, v, 0);
        let mut at = v;
        let mut left = max_search_depth;
        while len < 7 {
            // the first len + 1 bytes
            let mask = u64::MAX >> ((56 - 8 * len) & 63);
            let mut x = le64(b, q, 0) ^ cur;
            while x & mask != 0 {
                step!(left, q, prev4, cutoff, (len, at));
                x = le64(b, q, 0) ^ cur;
            }
            at = q;
            if x == 0 {
                len = extend(b, v, q, 8, max_len);
                if len >= nice_len {
                    return (len, at);
                }
            } else {
                len = x.trailing_zeros() >> 3;
            }
            step!(left, q, prev4, cutoff, (len, at));
        }
        self.walk_on(v, q, (len, at), max_len, nice_len, left)
    }

    /// The rest of the walk, for a match longer than `best` (7 at least). A function of its
    /// own: most of the time goes into this loop, and inside the compressor there are not
    /// registers enough for it.
    #[inline(never)]
    fn walk_on(
        &self,
        v: u16,
        mut q: u16,
        best: (u32, u16),
        max_len: u32,
        nice_len: u32,
        mut left: u32,
    ) -> (u32, u16) {
        let (b, prev4) = (&*self.b, &*self.prev4);
        let cutoff = v.saturating_sub(REACH);
        let cur = le64(b, v, 0);
        let (mut len, mut at) = best;
        loop {
            // the last 8 of the first len + 1 bytes (len < nice_len <= max_len)
            let tail = len - 7;
            let want = le64(b, v, tail);
            while le64(b, q, tail) != want || le64(b, q, 0) != cur {
                step!(left, q, prev4, cutoff, (len, at));
            }
            let n = extend(b, v, q, 8, max_len);
            if n > len {
                (len, at) = (n, q);
                if len >= nice_len {
                    return (len, at);
                }
            }
            step!(left, q, prev4, cutoff, (len, at));
        }
    }

    /// [`Links::walk`] for the last bytes of the input, where a whole word reaches past
    /// `max_len` (5 to 7).
    #[cold]
    #[inline(never)]
    fn walk_end(
        &self,
        v: u16,
        mut q: u16,
        mut len: u32,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
    ) -> (u32, u16) {
        let mut at = v;
        for _ in 0..max_search_depth {
            if q <= v.saturating_sub(REACH) {
                break;
            }
            let n = extend(&self.b, v, q, 0, max_len);
            if n > len {
                (len, at) = (n, q);
                if len >= nice_len {
                    break;
                }
            }
            q = self.prev4[usize::from(q)];
        }
        (len, at)
    }
}

impl FastFinder for Links {
    /// Takes at most [`MAX_INPUT`] bytes. `head3` and `prev4` serve as the tables.
    fn init(&mut self, d: &[u8]) {
        let n = d.len();
        self.b[1..=n].copy_from_slice(d);
        self.head3.fill(0);
        let Self {
            b,
            head3: head,
            prev4: prev,
            ..
        } = self;
        (prev[0], prev[1]) = (0, 0);
        head[0] = 1;
        for v in 2..=n.saturating_sub(3) as u16 {
            let h = &mut head[(lz_hash(le64(b, v, 0) as u32, 15) & 0x7FFF) as usize];
            prev[usize::from(v)] = *h;
            *h = v;
        }
    }

    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn longest_match(
        &mut self,
        _d: &[u8],
        in_next: usize,
        max_len: u32,
        nice_len: u32,
        offset: &mut u32,
    ) -> u32 {
        let (b, prev) = (&*self.b, &*self.prev4);
        let v = (in_next + 1) as u16;
        let cutoff = v.saturating_sub(REACH);
        let seq = le64(b, v, 0) as u32;
        let first = prev[usize::from(v)];
        // `prev[0]` is 0, "none"
        let second = prev[usize::from(first)];
        let is_match = |p: u16| (p > cutoff) & (le64(b, p, 0) as u32 == seq);
        let (is_first, is_second) = (is_match(first), is_match(second));
        if !(is_first | is_second) {
            return 0;
        }
        let mut at = if is_first { first } else { second };
        let mut len = extend(b, v, at, 4, max_len);
        if is_first & is_second && len < nice_len {
            let tail = len - 3;
            if le64(b, second, tail) as u32 == le64(b, v, tail) as u32 {
                let n = extend(b, v, second, 4, max_len);
                if n > len {
                    (len, at) = (n, second);
                }
            }
        }
        *offset = u32::from(v - at);
        len
    }

    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn skip_bytes(&mut self, _d: &[u8], _in_next: usize, _in_end: usize, _count: u32) {}
}

impl Finder for Links {
    /// Takes at most [`MAX_INPUT`] bytes.
    fn init(&mut self, d: &[u8]) {
        let n = d.len();
        self.b[1..=n].copy_from_slice(d);
        self.head3.fill(0);
        self.head4.fill(0);
        let Self {
            b,
            head3,
            head4,
            prev3,
            prev4,
        } = self;
        (prev3[1], prev4[1]) = (0, 0);
        (head3[0], head4[0]) = (1, 1);
        // positions with 4 bytes; the C has no use for the last of them either
        for v in 2..=n.saturating_sub(3) as u16 {
            let seq = le64(b, v, 0) as u32;
            let h3 = &mut head3[(lz_hash(seq & 0xFF_FFFF, 15) & 0x7FFF) as usize];
            let h4 = &mut head4[(lz_hash(seq, 16) & 0xFFFF) as usize];
            prev3[usize::from(v)] = *h3;
            prev4[usize::from(v)] = *h4;
            *h3 = v;
            *h4 = v;
        }
    }

    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn longest_match(
        &mut self,
        _d: &[u8],
        in_next: usize,
        best_len: u32,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
        offset: &mut u32,
    ) -> u32 {
        *offset = 0;
        if max_len < 5 || best_len >= nice_len {
            return best_len;
        }
        let v = (in_next + 1) as u16;
        let cutoff = v.saturating_sub(REACH);
        let (mut len, mut at) = (best_len, v);
        if best_len < 4 {
            let p = self.prev3[usize::from(v)];
            if p <= cutoff {
                return best_len;
            }
            if best_len < 3 && same3(le64(&self.b, p, 0) as u32, le64(&self.b, v, 0) as u32) {
                (len, at) = (3, p);
            }
        }
        let q = self.prev4[usize::from(v)];
        if q > cutoff {
            let least = best_len.max(3);
            let (n, p) = if max_len >= 8 {
                self.walk(v, q, least, max_len, nice_len, max_search_depth)
            } else {
                self.walk_end(v, q, least, max_len, nice_len, max_search_depth)
            };
            if p != v {
                (len, at) = (n, p);
            }
        }
        *offset = u32::from(v - at);
        len
    }

    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn skip_bytes(&mut self, _d: &[u8], _in_next: usize, _in_end: usize, _count: u32) {}
}
