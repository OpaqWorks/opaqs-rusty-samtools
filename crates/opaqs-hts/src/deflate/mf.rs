//! The three libdeflate 1.26 match finders: `hc_matchfinder.h` (hash chains, levels 2-9),
//! `ht_matchfinder.h` (hash table with two-entry buckets, level 1) and `bt_matchfinder.h`
//! (binary trees, levels 10-12), with the helpers of `matchfinder_common.h`.
//!
//! Where the C follows pointers into the input, the port reads a [`Window`]: a fixed array with
//! the 32 KiB before `in_base`, the 32 KiB from it, and a tail of padding, copied from the input
//! when the base moves (twice 32 KiB per 32 KiB of input, next to nothing beside the search).
//! The C's positions (`mf_pos_t`, `i16`, relative to `in_base`) are kept as window indices
//! instead: `pos + 32768`, a `u16`. So "no position" (`MATCHFINDER_INITVAL`, -32768) is 0,
//! `matchfinder_rebase` (subtract 32768, saturating at -32768) saturates at 0, and the C's
//! `node <= cutoff` with `cutoff = cur_pos - 32768` is `m <= cur_pos`. Every index into the
//! window and into the tables is then bounded by its type or by a mask that changes nothing,
//! which is what lets the compiler drop the bounds checks from the search loops.
//!
//! The chain and child tables are not initialised in C; every read of them is of an entry
//! written for a live node, so what an earlier call left there has no effect.

/// `MATCHFINDER_WINDOW_SIZE`.
pub(super) const WINDOW_SIZE: usize = 1 << 15;
/// `HT_MATCHFINDER_REQUIRED_NBYTES` and `BT_MATCHFINDER_REQUIRED_NBYTES`.
pub(super) const REQUIRED_NBYTES: u32 = 5;
const MAX_LEN: usize = super::MAX_MATCH_LEN as usize;
/// Room behind the last position for a match (258) and the last word read for it.
pub(super) const PAD: usize = 512 + 16;

/// A zeroed table on the heap (never on the stack).
pub(super) fn table<T: Copy + Default, const N: usize>() -> Box<[T; N]> {
    let v: Box<[T]> = vec![T::default(); N].into_boxed_slice();
    v.try_into().ok().expect("the length is N")
}

/// The input around the current base; see the module comment.
struct Window {
    b: Box<[u8; 2 * WINDOW_SIZE + PAD]>,
}

impl Window {
    fn new() -> Self {
        Self { b: table() }
    }

    /// Base 0: nothing before it.
    fn start(&mut self, d: &[u8]) {
        let n = d.len().min(WINDOW_SIZE + PAD);
        self.b[WINDOW_SIZE..WINDOW_SIZE + n].copy_from_slice(&d[..n]);
    }

    /// The base moved to `base` (at least 32768).
    fn slide(&mut self, d: &[u8], base: usize) {
        let from = &d[base - WINDOW_SIZE..];
        let n = from.len().min(self.b.len());
        self.b[..n].copy_from_slice(&from[..n]);
    }

    #[inline(always)]
    #[allow(clippy::inline_always)] // the bounds checks go away only inside the caller
    fn le32(&self, i: usize) -> u32 {
        u32::from_le_bytes([self.b[i], self.b[i + 1], self.b[i + 2], self.b[i + 3]])
    }

    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn le64(&self, i: usize) -> u64 {
        u64::from_le_bytes(self.b[i..i + 8].try_into().expect("8"))
    }

    /// `lz_extend`: the match length from `start_len`, at most `max_len`. The C ends with
    /// single bytes where fewer than 8 are left; the window has bytes behind every match, so
    /// whole words go to the end and a length past `max_len` is cut.
    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn lz_extend(&self, strptr: u16, matchptr: u16, start_len: u32, max_len: u32) -> u32 {
        let (s, m) = (strptr as usize, matchptr as usize);
        let max = (max_len as usize).min(MAX_LEN);
        let mut len = start_len as usize;
        while len < max {
            let x = self.le64(m + len) ^ self.le64(s + len);
            if x != 0 {
                return (len + (x.trailing_zeros() >> 3) as usize).min(max) as u32;
            }
            len += 8;
        }
        max as u32
    }
}

/// `lz_hash`.
#[inline]
pub(super) fn lz_hash(seq: u32, num_bits: u32) -> u32 {
    seq.wrapping_mul(0x1E35_A7BD) >> (32 - num_bits)
}

/// The first three bytes of two little-endian words agree (`load_u24_unaligned` of both).
#[inline]
pub(super) fn same3(a: u32, b: u32) -> bool {
    (a ^ b) << 8 == 0
}

/// `matchfinder_rebase`.
fn rebase(t: &mut [u16]) {
    for v in t {
        *v = v.saturating_sub(WINDOW_SIZE as u16);
    }
}

/// The match finder of levels 2 to 9: [`Hc`], or [`super::links::Links`], which gives the same
/// answers for short inputs.
pub(super) trait Finder {
    /// `hc_matchfinder_init`.
    fn init(&mut self, d: &[u8]);

    /// `hc_matchfinder_longest_match`: returns the length (`best_len` as given when nothing
    /// longer is found) and sets `offset` (0 when nothing was found).
    #[allow(clippy::too_many_arguments)] // those of the C
    fn longest_match(
        &mut self,
        d: &[u8],
        in_next: usize,
        best_len: u32,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
        offset: &mut u32,
    ) -> u32;

    /// `hc_matchfinder_skip_bytes`.
    fn skip_bytes(&mut self, d: &[u8], in_next: usize, in_end: usize, count: u32);
}

/// The match finder of level 1: [`Ht`], or [`super::links::Links`] likewise.
pub(super) trait FastFinder {
    /// `ht_matchfinder_init`.
    fn init(&mut self, d: &[u8]);

    /// `ht_matchfinder_longest_match` (`HT_MATCHFINDER_BUCKET_SIZE == 2`): 0 or a length of
    /// at least 4.
    fn longest_match(
        &mut self,
        d: &[u8],
        in_next: usize,
        max_len: u32,
        nice_len: u32,
        offset: &mut u32,
    ) -> u32;

    /// `ht_matchfinder_skip_bytes`.
    fn skip_bytes(&mut self, d: &[u8], in_next: usize, in_end: usize, count: u32);
}

/// `struct hc_matchfinder` (orders 15 and 16), with the caller's `in_cur_base` and
/// `next_hashes`.
pub(super) struct Hc {
    hash3: Box<[u16; 1 << 15]>,
    hash4: Box<[u16; 1 << 16]>,
    next: Box<[u16; WINDOW_SIZE]>,
    win: Window,
    base: usize,
    next_hashes: [u32; 2],
}

impl Hc {
    pub(super) fn new() -> Self {
        Self {
            hash3: table(),
            hash4: table(),
            next: table(),
            win: Window::new(),
            base: 0,
            next_hashes: [0; 2],
        }
    }

    #[cold]
    fn slide(&mut self, d: &[u8]) {
        rebase(&mut self.hash3[..]);
        rebase(&mut self.hash4[..]);
        rebase(&mut self.next[..]);
        self.base += WINDOW_SIZE;
        self.win.slide(d, self.base);
    }
}

impl Finder for Hc {
    fn init(&mut self, d: &[u8]) {
        self.hash3.fill(0);
        self.hash4.fill(0);
        self.win.start(d);
        self.base = 0;
        self.next_hashes = [0; 2];
    }

    #[inline(always)]
    #[allow(clippy::inline_always)] // `forceinline` in C, 4 % here
    fn longest_match(
        &mut self,
        d: &[u8],
        in_next: usize,
        mut best_len: u32,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
        offset: &mut u32,
    ) -> u32 {
        let mut depth_remaining = max_search_depth;
        if in_next - self.base == WINDOW_SIZE {
            self.slide(d);
        }
        // The C's cur_pos, 0..32768; `cur` is the window index of in_next.
        let cur_pos = (in_next - self.base) as u16 & 0x7FFF;
        let cur = cur_pos | 0x8000;
        let cutoff = cur_pos;
        let mut best_matchptr = cur;
        let w = &self.win;
        let next = &mut *self.next;
        'out: {
            if max_len < 5 {
                break 'out;
            }
            let h3 = &mut self.hash3[(self.next_hashes[0] & 0x7FFF) as usize];
            let h4 = &mut self.hash4[(self.next_hashes[1] & 0xFFFF) as usize];
            let cur_node3 = *h3;
            let mut cur_node4 = *h4;
            *h3 = cur;
            *h4 = cur;
            next[cur_pos as usize] = cur_node4;
            let next_hashseq = w.le32(cur as usize + 1);
            self.next_hashes = [
                lz_hash(next_hashseq & 0xFF_FFFF, 15),
                lz_hash(next_hashseq, 16),
            ];
            let seq4 = w.le32(cur as usize);
            // The next node of the chain; false at the end of the chain (`node <= cutoff`) or
            // of the search depth. The C tests the two the other way round; both end the
            // search, and in this order the count compiles to one instruction.
            let mut step = |node: &mut u16| {
                depth_remaining = depth_remaining.wrapping_sub(1);
                *node = next[(*node & 0x7FFF) as usize];
                depth_remaining != 0 && *node > cutoff
            };
            if best_len < 4 {
                if cur_node3 <= cutoff {
                    break 'out;
                }
                if best_len < 3 && same3(w.le32(cur_node3 as usize), seq4) {
                    best_len = 3;
                    best_matchptr = cur_node3;
                }
                if cur_node4 <= cutoff {
                    break 'out;
                }
                while w.le32(cur_node4 as usize) != seq4 {
                    if !step(&mut cur_node4) {
                        break 'out;
                    }
                }
                best_matchptr = cur_node4;
                best_len = w.lz_extend(cur, cur_node4, 4, max_len);
                if best_len >= nice_len || !step(&mut cur_node4) {
                    break 'out;
                }
            } else if cur_node4 <= cutoff || best_len >= nice_len {
                break 'out;
            }
            loop {
                // UNALIGNED_ACCESS_IS_FAST (x86_64): the 4 bytes ending at best_len and the
                // first 4 bytes; the other build tests byte best_len and extends from 0. Both
                // pass every candidate longer than best_len and only those can win, with one
                // depth step per candidate either way.
                let b = ((best_len - 3) & 0xFF) as usize;
                let tail = w.le32(cur as usize + b);
                while w.le32(cur_node4 as usize + b) != tail || w.le32(cur_node4 as usize) != seq4 {
                    if !step(&mut cur_node4) {
                        break 'out;
                    }
                }
                let len = w.lz_extend(cur, cur_node4, 4, max_len);
                if len > best_len {
                    best_len = len;
                    best_matchptr = cur_node4;
                    if best_len >= nice_len {
                        break 'out;
                    }
                }
                if !step(&mut cur_node4) {
                    break 'out;
                }
            }
        }
        *offset = u32::from(cur - best_matchptr);
        best_len
    }

    #[inline]
    fn skip_bytes(&mut self, d: &[u8], in_next: usize, in_end: usize, count: u32) {
        if count as usize + 5 > in_end - in_next {
            return;
        }
        let mut cur_pos = in_next - self.base;
        let [mut hash3, mut hash4] = self.next_hashes;
        for _ in 0..count {
            if cur_pos == WINDOW_SIZE {
                self.slide(d);
                cur_pos = 0;
            }
            let pos = cur_pos as u16 & 0x7FFF;
            let cur = pos | 0x8000;
            let h4 = &mut self.hash4[(hash4 & 0xFFFF) as usize];
            self.hash3[(hash3 & 0x7FFF) as usize] = cur;
            self.next[pos as usize] = *h4;
            *h4 = cur;
            let next_hashseq = self.win.le32(cur as usize + 1);
            hash3 = lz_hash(next_hashseq & 0xFF_FFFF, 15);
            hash4 = lz_hash(next_hashseq, 16);
            cur_pos += 1;
        }
        self.next_hashes = [hash3, hash4];
    }
}

/// `struct ht_matchfinder` (order 15, buckets of 2), with the caller's `in_cur_base` and
/// `next_hash`.
pub(super) struct Ht {
    tab: Box<[[u16; 2]; 1 << 15]>,
    win: Window,
    base: usize,
    next_hash: u32,
}

impl Ht {
    pub(super) fn new() -> Self {
        Self {
            tab: table(),
            win: Window::new(),
            base: 0,
            next_hash: 0,
        }
    }

    #[cold]
    fn slide(&mut self, d: &[u8]) {
        rebase(self.tab.as_flattened_mut());
        self.base += WINDOW_SIZE;
        self.win.slide(d, self.base);
    }
}

impl FastFinder for Ht {
    fn init(&mut self, d: &[u8]) {
        self.tab.fill([0; 2]);
        self.win.start(d);
        self.base = 0;
        self.next_hash = 0;
    }

    #[inline]
    fn longest_match(
        &mut self,
        d: &[u8],
        in_next: usize,
        max_len: u32,
        nice_len: u32,
        offset: &mut u32,
    ) -> u32 {
        let mut best_len = 0;
        if in_next - self.base == WINDOW_SIZE {
            self.slide(d);
        }
        let cutoff = (in_next - self.base) as u16 & 0x7FFF;
        let cur = cutoff | 0x8000;
        let mut best_matchptr = cur;
        let w = &self.win;
        let bucket = &mut self.tab[(self.next_hash & 0x7FFF) as usize];
        self.next_hash = lz_hash(w.le32(cur as usize + 1), 15);
        let seq = w.le32(cur as usize);
        'out: {
            let node = bucket[0];
            bucket[0] = cur;
            if node <= cutoff {
                break 'out;
            }
            let node2 = bucket[1];
            bucket[1] = node;
            if w.le32(node as usize) == seq {
                best_len = w.lz_extend(cur, node, 4, max_len);
                best_matchptr = node;
                if node2 <= cutoff || best_len >= nice_len {
                    break 'out;
                }
                let b = ((best_len - 3) & 0xFF) as usize;
                if w.le32(node2 as usize) == seq
                    && w.le32(node2 as usize + b) == w.le32(cur as usize + b)
                {
                    let len = w.lz_extend(cur, node2, 4, max_len);
                    if len > best_len {
                        best_len = len;
                        best_matchptr = node2;
                    }
                }
            } else {
                if node2 <= cutoff {
                    break 'out;
                }
                if w.le32(node2 as usize) == seq {
                    best_len = w.lz_extend(cur, node2, 4, max_len);
                    best_matchptr = node2;
                }
            }
        }
        *offset = u32::from(cur - best_matchptr);
        best_len
    }

    /// `ht_matchfinder_skip_bytes`: may slide early, leaving positions before the base (window
    /// indices below 32768).
    #[inline]
    fn skip_bytes(&mut self, d: &[u8], in_next: usize, in_end: usize, count: u32) {
        if count as usize + REQUIRED_NBYTES as usize > in_end - in_next {
            return;
        }
        if in_next - self.base + count as usize > WINDOW_SIZE {
            self.slide(d);
        }
        let mut cur = (in_next + WINDOW_SIZE - self.base) as u16;
        let mut hash = self.next_hash;
        for _ in 0..count {
            let bucket = &mut self.tab[(hash & 0x7FFF) as usize];
            *bucket = [cur, bucket[0]];
            hash = lz_hash(self.win.le32(cur as usize + 1), 15);
            // Past 65535 only behind the last byte, where the C's position is not used either.
            cur = cur.wrapping_add(1);
        }
        self.next_hash = hash;
    }
}

/// `struct lz_match`: a match (length, offset), or in the near-optimal match cache the
/// per-position entry (number of matches, literal).
#[derive(Clone, Copy, Default, Debug)]
pub(super) struct LzMatch {
    pub length: u16,
    pub offset: u16,
}

/// `struct bt_matchfinder` (hash3 order 16 with 2 ways, hash4 order 16), with the caller's
/// `in_cur_base` and `next_hashes`.
pub(super) struct Bt {
    hash3: Box<[[u16; 2]; 1 << 16]>,
    hash4: Box<[u16; 1 << 16]>,
    child: Box<[u16; 2 * WINDOW_SIZE]>,
    win: Window,
    base: usize,
    next_hashes: [u32; 2],
}

impl Bt {
    pub(super) fn new() -> Self {
        Self {
            hash3: table(),
            hash4: table(),
            child: table(),
            win: Window::new(),
            base: 0,
            next_hashes: [0; 2],
        }
    }

    /// `bt_matchfinder_init`.
    pub(super) fn init(&mut self, d: &[u8]) {
        self.hash3.fill([0; 2]);
        self.hash4.fill(0);
        self.win.start(d);
        self.base = 0;
        self.next_hashes = [0; 2];
    }

    /// `bt_matchfinder_slide_window`: the base moves to `base`, 32 KiB further.
    pub(super) fn slide(&mut self, d: &[u8], base: usize) {
        rebase(self.hash3.as_flattened_mut());
        rebase(&mut self.hash4[..]);
        rebase(&mut self.child[..]);
        debug_assert_eq!(base, self.base + WINDOW_SIZE);
        self.base = base;
        self.win.slide(d, base);
    }

    /// `bt_matchfinder_advance_one_byte`: with `RECORD` the matches found are pushed to `out`
    /// (lengths increasing; `bt_matchfinder_get_matches`), without it is
    /// `bt_matchfinder_skip_byte`.
    #[inline]
    pub(super) fn advance_one_byte<const RECORD: bool>(
        &mut self,
        in_next: usize,
        max_len: u32,
        nice_len: u32,
        max_search_depth: u32,
        out: &mut Vec<LzMatch>,
    ) {
        let mut depth_remaining = max_search_depth;
        let cutoff = (in_next - self.base) as u16 & 0x7FFF;
        let cur = cutoff | 0x8000;
        let w = &self.win;
        let child = &mut *self.child;
        let next_hashseq = w.le32(cur as usize + 1);
        let bucket3 = &mut self.hash3[(self.next_hashes[0] & 0xFFFF) as usize];
        let bucket4 = &mut self.hash4[(self.next_hashes[1] & 0xFFFF) as usize];
        self.next_hashes = [
            lz_hash(next_hashseq & 0xFF_FFFF, 16),
            lz_hash(next_hashseq, 16),
        ];
        let [node, node_2] = *bucket3;
        *bucket3 = [cur, node];
        if RECORD && node > cutoff {
            let seq = w.le32(cur as usize);
            let same3 = |n: u16| same3(w.le32(n as usize), seq);
            if same3(node) {
                out.push(LzMatch {
                    length: 3,
                    offset: cur - node,
                });
            } else if node_2 > cutoff && same3(node_2) {
                out.push(LzMatch {
                    length: 3,
                    offset: cur - node_2,
                });
            }
        }
        let mut cur_node = *bucket4;
        *bucket4 = cur;
        // bt_left_child; the right child is the entry behind it.
        let left = |n: u16| 2 * (n & 0x7FFF) as usize;
        let mut pending_lt = left(cur);
        let mut pending_gt = pending_lt + 1;
        if cur_node <= cutoff {
            child[pending_lt] = 0;
            child[pending_gt] = 0;
            return;
        }
        let mut best_lt_len = 0u32;
        let mut best_gt_len = 0u32;
        let mut len = 0u32;
        let mut best_len = 3u32;
        // Byte `len` of the string at window index `n`: `len` stays below 258 here.
        let byte = |n: u16, len: u32| w.b[n as usize + (len & 0x1FF) as usize];
        loop {
            if byte(cur_node, len) == byte(cur, len) {
                len = w.lz_extend(cur, cur_node, len + 1, max_len);
                if !RECORD || len > best_len {
                    if RECORD {
                        best_len = len;
                        out.push(LzMatch {
                            length: len as u16,
                            offset: cur - cur_node,
                        });
                    }
                    if len >= nice_len {
                        child[pending_lt] = child[left(cur_node)];
                        child[pending_gt] = child[left(cur_node) + 1];
                        return;
                    }
                }
            }
            if byte(cur_node, len) < byte(cur, len) {
                child[pending_lt] = cur_node;
                pending_lt = left(cur_node) + 1;
                cur_node = child[pending_lt];
                best_lt_len = len;
                len = len.min(best_gt_len);
            } else {
                child[pending_gt] = cur_node;
                pending_gt = left(cur_node);
                cur_node = child[pending_gt];
                best_gt_len = len;
                len = len.min(best_lt_len);
            }
            if cur_node <= cutoff {
                break;
            }
            depth_remaining = depth_remaining.wrapping_sub(1);
            if depth_remaining == 0 {
                break;
            }
        }
        child[pending_lt] = 0;
        child[pending_gt] = 0;
    }
}
