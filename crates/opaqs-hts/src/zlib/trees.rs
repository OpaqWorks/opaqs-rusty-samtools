//! zlib 1.4 `trees.c`: the Huffman trees and the bit output of deflate (static tables,
//! `build_tree`, `gen_bitlen`, `gen_codes`, `scan_tree`, `send_tree`, `send_all_trees`,
//! `compress_block`, `_tr_flush_block`, `_tr_stored_block`, `_tr_align`, the tallies).
//!
//! `ct_data` keeps C's two unions: [`Ct::fc`] is `Freq` and `Code`, [`Ct::dl`] is `Dad` and
//! `Len`, so a write to one name of a pair overwrites the other as in C (`scan_tree`'s guard
//! `Len = 0xffff` and `gen_codes` writing `Code` over `Freq` rely on it).

/// `LENGTH_CODES`.
pub(super) const LENGTH_CODES: usize = 29;
/// `LITERALS`.
pub(super) const LITERALS: usize = 256;
/// `L_CODES`.
pub(super) const L_CODES: usize = LITERALS + 1 + LENGTH_CODES;
/// `D_CODES`.
pub(super) const D_CODES: usize = 30;
/// `BL_CODES`.
pub(super) const BL_CODES: usize = 19;
/// `HEAP_SIZE`.
pub(super) const HEAP_SIZE: usize = 2 * L_CODES + 1;
/// `MAX_BITS`.
const MAX_BITS: usize = 15;
/// `MAX_BL_BITS`.
const MAX_BL_BITS: usize = 7;
/// `END_BLOCK`.
const END_BLOCK: usize = 256;
/// `REP_3_6`, `REPZ_3_10`, `REPZ_11_138`.
const REP_3_6: usize = 16;
const REPZ_3_10: usize = 17;
const REPZ_11_138: usize = 18;
/// `STORED_BLOCK`, `STATIC_TREES`, `DYN_TREES`.
const STORED_BLOCK: i32 = 0;
const STATIC_TREES: i32 = 1;
const DYN_TREES: i32 = 2;
/// `Buf_size`.
const BUF_SIZE: i32 = 16;
/// `MIN_MATCH`, `MAX_MATCH`.
pub(super) const MIN_MATCH: usize = 3;
pub(super) const MAX_MATCH: usize = 258;

const EXTRA_LBITS: [i32; LENGTH_CODES] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const EXTRA_DBITS: [i32; D_CODES] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const EXTRA_BLBITS: [i32; BL_CODES] = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 3, 7];
/// `bl_order`.
const BL_ORDER: [usize; BL_CODES] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

/// `ct_data`: `fc` = `Freq` / `Code`, `dl` = `Dad` / `Len`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Ct {
    pub fc: u16,
    pub dl: u16,
}

/// The tables `tr_static_init` builds (the content of zlib's `trees.h`).
pub(super) struct Tables {
    pub static_ltree: [Ct; L_CODES + 2],
    pub static_dtree: [Ct; D_CODES],
    pub dist_code: [u8; 512],
    pub length_code: [u8; MAX_MATCH - MIN_MATCH + 1],
    pub base_length: [i32; LENGTH_CODES],
    pub base_dist: [i32; D_CODES],
}

/// `bi_reverse(code, len)`.
const fn bi_reverse(mut code: u32, mut len: i32) -> u32 {
    let mut res = 0;
    loop {
        res |= code & 1;
        code >>= 1;
        res <<= 1;
        len -= 1;
        if len <= 0 {
            break;
        }
    }
    res >> 1
}

/// `tr_static_init`.
const fn build_tables() -> Tables {
    let mut t = Tables {
        static_ltree: [Ct { fc: 0, dl: 0 }; L_CODES + 2],
        static_dtree: [Ct { fc: 0, dl: 0 }; D_CODES],
        dist_code: [0; 512],
        length_code: [0; MAX_MATCH - MIN_MATCH + 1],
        base_length: [0; LENGTH_CODES],
        base_dist: [0; D_CODES],
    };
    // the mapping length (0..255) -> length code (0..28)
    let mut length = 0;
    let mut code = 0;
    while code < LENGTH_CODES - 1 {
        t.base_length[code] = length as i32;
        let mut n = 0;
        while n < (1 << EXTRA_LBITS[code]) {
            t.length_code[length] = code as u8;
            length += 1;
            n += 1;
        }
        code += 1;
    }
    // length 255 (match length 258) is code 285, not 284 + 5 bits
    t.length_code[length - 1] = code as u8;
    // the mapping dist (0..32K) -> dist code (0..29)
    let mut dist = 0;
    code = 0;
    while code < 16 {
        t.base_dist[code] = dist as i32;
        let mut n = 0;
        while n < (1 << EXTRA_DBITS[code]) {
            t.dist_code[dist] = code as u8;
            dist += 1;
            n += 1;
        }
        code += 1;
    }
    dist >>= 7;
    while code < D_CODES {
        t.base_dist[code] = (dist << 7) as i32;
        let mut n = 0;
        while n < (1 << (EXTRA_DBITS[code] - 7)) {
            t.dist_code[256 + dist] = code as u8;
            dist += 1;
            n += 1;
        }
        code += 1;
    }
    // the static literal tree
    let mut bl_count = [0u16; MAX_BITS + 1];
    let mut n = 0;
    while n <= 143 {
        t.static_ltree[n].dl = 8;
        bl_count[8] += 1;
        n += 1;
    }
    while n <= 255 {
        t.static_ltree[n].dl = 9;
        bl_count[9] += 1;
        n += 1;
    }
    while n <= 279 {
        t.static_ltree[n].dl = 7;
        bl_count[7] += 1;
        n += 1;
    }
    while n <= 287 {
        t.static_ltree[n].dl = 8;
        bl_count[8] += 1;
        n += 1;
    }
    // gen_codes(static_ltree, L_CODES + 1, bl_count)
    let mut next_code = [0u16; MAX_BITS + 1];
    let mut c: u32 = 0;
    let mut bits = 1;
    while bits <= MAX_BITS {
        c = (c + bl_count[bits - 1] as u32) << 1;
        next_code[bits] = c as u16;
        bits += 1;
    }
    n = 0;
    while n <= L_CODES + 1 {
        let len = t.static_ltree[n].dl as usize;
        if len != 0 {
            t.static_ltree[n].fc = bi_reverse(next_code[len] as u32, len as i32) as u16;
            next_code[len] = next_code[len].wrapping_add(1);
        }
        n += 1;
    }
    // the static distance tree is trivial
    n = 0;
    while n < D_CODES {
        t.static_dtree[n].dl = 5;
        t.static_dtree[n].fc = bi_reverse(n as u32, 5) as u16;
        n += 1;
    }
    t
}

pub(super) static TABLES: Tables = build_tables();

/// `d_code(dist)`: `dist` is the match distance - 1.
fn d_code(dist: usize) -> usize {
    if dist < 256 {
        TABLES.dist_code[dist] as usize
    } else {
        TABLES.dist_code[256 + (dist >> 7)] as usize
    }
}

/// `static_tree_desc`.
pub(super) struct StaticDesc {
    pub static_tree: Option<&'static [Ct]>,
    pub extra_bits: &'static [i32],
    pub extra_base: usize,
    pub elems: usize,
    pub max_length: usize,
}

pub(super) static STATIC_L_DESC: StaticDesc = StaticDesc {
    static_tree: Some(&TABLES.static_ltree),
    extra_bits: &EXTRA_LBITS,
    extra_base: LITERALS + 1,
    elems: L_CODES,
    max_length: MAX_BITS,
};
pub(super) static STATIC_D_DESC: StaticDesc = StaticDesc {
    static_tree: Some(&TABLES.static_dtree),
    extra_bits: &EXTRA_DBITS,
    extra_base: 0,
    elems: D_CODES,
    max_length: MAX_BITS,
};
pub(super) static STATIC_BL_DESC: StaticDesc = StaticDesc {
    static_tree: None,
    extra_bits: &EXTRA_BLBITS,
    extra_base: 0,
    elems: BL_CODES,
    max_length: MAX_BL_BITS,
};

/// The pending buffer and the bit buffer (`pending_buf`, `pending`, `pending_out`,
/// `bi_buf`, `bi_valid`; `bi_used`, read by `deflateUsed` only, is not kept). The symbol
/// buffer lies inside `buf` at `sym_off` (C overlays `sym_buf` on `pending_buf` the same
/// way, `LIT_MEM` undefined).
#[allow(clippy::struct_field_names)] // C's names
pub(super) struct Out {
    pub buf: Vec<u8>,
    pub pending: usize,
    pub pending_out: usize,
    pub sym_off: usize,
    pub bi_buf: u16,
    pub bi_valid: i32,
}

impl Out {
    /// `put_byte`.
    pub fn put_byte(&mut self, c: u8) {
        self.buf[self.pending] = c;
        self.pending += 1;
    }

    /// `put_short`: LSB first.
    pub fn put_short(&mut self, w: u16) {
        self.put_byte(w as u8);
        self.put_byte((w >> 8) as u8);
    }

    /// `send_bits(s, value, length)` (the macro of a build without `ZLIB_DEBUG`).
    pub fn send_bits(&mut self, value: i32, length: i32) {
        let len = length;
        if self.bi_valid > BUF_SIZE - len {
            let val = u32::from(value as u16);
            self.bi_buf |= (val << self.bi_valid) as u16;
            self.put_short(self.bi_buf);
            self.bi_buf = (val >> (BUF_SIZE - self.bi_valid)) as u16;
            self.bi_valid += len - BUF_SIZE;
        } else {
            self.bi_buf |= (u32::from(value as u16) << self.bi_valid) as u16;
            self.bi_valid += len;
        }
    }

    /// `send_code(s, c, tree)`.
    fn send_code(&mut self, c: usize, tree: &[Ct]) {
        self.send_bits(i32::from(tree[c].fc), i32::from(tree[c].dl));
    }

    /// `bi_flush`: at most 7 bits stay in the bit buffer.
    pub fn bi_flush(&mut self) {
        if self.bi_valid == 16 {
            self.put_short(self.bi_buf);
            self.bi_buf = 0;
            self.bi_valid = 0;
        } else if self.bi_valid >= 8 {
            self.put_byte(self.bi_buf as u8);
            self.bi_buf >>= 8;
            self.bi_valid -= 8;
        }
    }

    /// `bi_windup`: flush the bit buffer and align on a byte boundary.
    pub fn bi_windup(&mut self) {
        if self.bi_valid > 8 {
            self.put_short(self.bi_buf);
        } else if self.bi_valid > 0 {
            self.put_byte(self.bi_buf as u8);
        }
        self.bi_buf = 0;
        self.bi_valid = 0;
    }

    /// `_tr_stored_block(s, buf, stored_len, last)`: `buf` `None` is C's NULL (an empty
    /// block, or the header of a block whose data `deflate_stored` copies itself).
    pub fn tr_stored_block(&mut self, buf: Option<&[u8]>, stored_len: usize, last: i32) {
        self.send_bits((STORED_BLOCK << 1) + last, 3);
        self.bi_windup();
        self.put_short(stored_len as u16);
        self.put_short(!(stored_len as u16));
        if stored_len != 0
            && let Some(b) = buf
        {
            self.buf[self.pending..self.pending + stored_len].copy_from_slice(&b[..stored_len]);
        }
        self.pending += stored_len;
    }

    /// `_tr_align`: one empty static block (10 bits, of which 7 may stay in the bit buffer).
    pub fn tr_align(&mut self) {
        self.send_bits(STATIC_TREES << 1, 3);
        self.send_code(END_BLOCK, &TABLES.static_ltree);
        self.bi_flush();
    }

    /// `compress_block(s, ltree, dtree)`: the symbols of the block, then END_BLOCK.
    fn compress_block(&mut self, sym_next: usize, ltree: &[Ct], dtree: &[Ct]) {
        let mut sx = 0;
        if sym_next != 0 {
            loop {
                let base = self.sym_off;
                let mut dist = usize::from(self.buf[base + sx]);
                sx += 1;
                dist += usize::from(self.buf[base + sx]) << 8;
                sx += 1;
                let mut lc = i32::from(self.buf[base + sx]);
                sx += 1;
                if dist == 0 {
                    // a literal byte
                    self.send_code(lc as usize, ltree);
                } else {
                    // lc is the match length - MIN_MATCH
                    let code = TABLES.length_code[lc as usize] as usize;
                    self.send_code(code + LITERALS + 1, ltree);
                    let extra = EXTRA_LBITS[code];
                    if extra != 0 {
                        lc -= TABLES.base_length[code];
                        self.send_bits(lc, extra);
                    }
                    dist -= 1;
                    let code = d_code(dist);
                    self.send_code(code, dtree);
                    let extra = EXTRA_DBITS[code];
                    if extra != 0 {
                        dist = dist.wrapping_sub(TABLES.base_dist[code] as usize);
                        self.send_bits(dist as i32, extra);
                    }
                }
                if sx >= sym_next {
                    break;
                }
            }
        }
        self.send_code(END_BLOCK, ltree);
    }

    /// `send_tree(s, tree, max_code)`: a literal or distance tree in compressed form, with
    /// the codes of `bl_tree`.
    fn send_tree(&mut self, tree: &[Ct], bl_tree: &[Ct], max_code: i32) {
        let mut prevlen: i32 = -1;
        let mut nextlen = i32::from(tree[0].dl);
        let mut count = 0;
        let mut max_count = 7;
        let mut min_count = 4;
        if nextlen == 0 {
            max_count = 138;
            min_count = 3;
        }
        for n in 0..=max_code {
            let curlen = nextlen;
            nextlen = i32::from(tree[(n + 1) as usize].dl);
            count += 1;
            if count < max_count && curlen == nextlen {
                continue;
            }
            if count < min_count {
                loop {
                    self.send_code(curlen as usize, bl_tree);
                    count -= 1;
                    if count == 0 {
                        break;
                    }
                }
            } else if curlen != 0 {
                if curlen != prevlen {
                    self.send_code(curlen as usize, bl_tree);
                    count -= 1;
                }
                self.send_code(REP_3_6, bl_tree);
                self.send_bits(count - 3, 2);
            } else if count <= 10 {
                self.send_code(REPZ_3_10, bl_tree);
                self.send_bits(count - 3, 3);
            } else {
                self.send_code(REPZ_11_138, bl_tree);
                self.send_bits(count - 11, 7);
            }
            count = 0;
            prevlen = curlen;
            if nextlen == 0 {
                max_count = 138;
                min_count = 3;
            } else if curlen == nextlen {
                max_count = 6;
                min_count = 3;
            } else {
                max_count = 7;
                min_count = 4;
            }
        }
    }
}

/// The heap and the counters `build_tree` works with (`heap`, `heap_len`, `heap_max`,
/// `depth`, `bl_count`, `opt_len`, `static_len`). `opt_len` and `static_len` are C's
/// `ulg` and may pass below zero on the way (`build_tree` takes one bit off for each code
/// it forces); the arithmetic wraps as C's does, and the sums come out right.
#[allow(clippy::struct_field_names)] // C's names
pub(super) struct Heap {
    pub heap: [i32; HEAP_SIZE],
    pub heap_len: i32,
    pub heap_max: i32,
    pub depth: [u8; HEAP_SIZE],
    pub bl_count: [u16; MAX_BITS + 1],
    pub opt_len: u64,
    pub static_len: u64,
}

impl Default for Heap {
    fn default() -> Self {
        Self {
            heap: [0; HEAP_SIZE],
            heap_len: 0,
            heap_max: 0,
            depth: [0; HEAP_SIZE],
            bl_count: [0; MAX_BITS + 1],
            opt_len: 0,
            static_len: 0,
        }
    }
}

/// `smaller(tree, n, m, depth)`.
fn smaller(tree: &[Ct], n: i32, m: i32, depth: &[u8]) -> bool {
    let (n, m) = (n as usize, m as usize);
    tree[n].fc < tree[m].fc || (tree[n].fc == tree[m].fc && depth[n] <= depth[m])
}

impl Heap {
    /// `pqdownheap(s, tree, k)`.
    fn pqdownheap(&mut self, tree: &[Ct], mut k: i32) {
        let v = self.heap[k as usize];
        let mut j = k << 1;
        while j <= self.heap_len {
            if j < self.heap_len
                && smaller(
                    tree,
                    self.heap[(j + 1) as usize],
                    self.heap[j as usize],
                    &self.depth,
                )
            {
                j += 1;
            }
            if smaller(tree, v, self.heap[j as usize], &self.depth) {
                break;
            }
            self.heap[k as usize] = self.heap[j as usize];
            k = j;
            j <<= 1;
        }
        self.heap[k as usize] = v;
    }

    /// `gen_bitlen(s, desc)`: the optimal bit lengths, limited to `max_length`.
    fn gen_bitlen(&mut self, tree: &mut [Ct], max_code: i32, stat: &StaticDesc) {
        let stree = stat.static_tree;
        let extra = stat.extra_bits;
        let base = stat.extra_base as i32;
        let max_length = stat.max_length;
        let mut overflow = 0;
        self.bl_count.fill(0);
        // in a first pass, the optimal bit lengths (which may overflow for the bit length
        // tree)
        tree[self.heap[self.heap_max as usize] as usize].dl = 0; // root of the heap
        let mut h = self.heap_max as usize + 1;
        while h < HEAP_SIZE {
            let n = self.heap[h];
            let mut bits = usize::from(tree[usize::from(tree[n as usize].dl)].dl) + 1;
            if bits > max_length {
                bits = max_length;
                overflow += 1;
            }
            tree[n as usize].dl = bits as u16;
            h += 1;
            if n > max_code {
                continue; // not a leaf node
            }
            self.bl_count[bits] = self.bl_count[bits].wrapping_add(1);
            let xbits = if n >= base {
                extra[(n - base) as usize]
            } else {
                0
            };
            let f = u64::from(tree[n as usize].fc);
            self.opt_len = self
                .opt_len
                .wrapping_add(f.wrapping_mul((bits as i32 + xbits) as u64));
            if let Some(st) = stree {
                self.static_len = self
                    .static_len
                    .wrapping_add(f.wrapping_mul((i32::from(st[n as usize].dl) + xbits) as u64));
            }
        }
        if overflow == 0 {
            return;
        }
        // the first bit length which could increase
        loop {
            let mut bits = max_length - 1;
            while self.bl_count[bits] == 0 {
                bits -= 1;
            }
            self.bl_count[bits] = self.bl_count[bits].wrapping_sub(1); // one leaf down
            self.bl_count[bits + 1] = self.bl_count[bits + 1].wrapping_add(2); // its brother
            self.bl_count[max_length] = self.bl_count[max_length].wrapping_sub(1);
            overflow -= 2;
            if overflow <= 0 {
                break;
            }
        }
        // recompute all bit lengths, scanning in increasing frequency (h is HEAP_SIZE)
        let mut h = HEAP_SIZE;
        let mut bits = max_length;
        while bits != 0 {
            let mut n = self.bl_count[bits];
            while n != 0 {
                h -= 1;
                let m = self.heap[h];
                if m > max_code {
                    continue;
                }
                let m = m as usize;
                if u32::from(tree[m].dl) != bits as u32 {
                    self.opt_len = self.opt_len.wrapping_add(
                        (bits as u64)
                            .wrapping_sub(u64::from(tree[m].dl))
                            .wrapping_mul(u64::from(tree[m].fc)),
                    );
                    tree[m].dl = bits as u16;
                }
                n -= 1;
            }
            bits -= 1;
        }
    }

    /// `build_tree(s, desc)`: one Huffman tree; returns `max_code` (`desc->max_code`).
    pub fn build_tree(&mut self, tree: &mut [Ct], stat: &StaticDesc) -> i32 {
        let stree = stat.static_tree;
        let elems = stat.elems;
        let mut max_code: i32 = -1;
        self.heap_len = 0;
        self.heap_max = HEAP_SIZE as i32;
        for (n, t) in tree.iter_mut().enumerate().take(elems) {
            if t.fc == 0 {
                t.dl = 0;
            } else {
                self.heap_len += 1;
                self.heap[self.heap_len as usize] = n as i32;
                max_code = n as i32;
                self.depth[n] = 0;
            }
        }
        // at least two codes of non-zero frequency
        while self.heap_len < 2 {
            let node = if max_code < 2 {
                max_code += 1;
                max_code
            } else {
                0
            };
            self.heap_len += 1;
            self.heap[self.heap_len as usize] = node;
            let node = node as usize;
            tree[node].fc = 1;
            self.depth[node] = 0;
            self.opt_len = self.opt_len.wrapping_sub(1);
            if let Some(st) = stree {
                self.static_len = self.static_len.wrapping_sub(u64::from(st[node].dl));
            }
        }
        // heap[heap_len/2 + 1 .. heap_len] are leaves: sub-heaps of increasing lengths
        let mut n = self.heap_len / 2;
        while n >= 1 {
            self.pqdownheap(tree, n);
            n -= 1;
        }
        // combine the two least frequent nodes until one is left
        let mut node = elems;
        loop {
            // pqremove
            let n = self.heap[1];
            self.heap[1] = self.heap[self.heap_len as usize];
            self.heap_len -= 1;
            self.pqdownheap(tree, 1);
            let m = self.heap[1];
            self.heap_max -= 1;
            self.heap[self.heap_max as usize] = n;
            self.heap_max -= 1;
            self.heap[self.heap_max as usize] = m;
            let (nu, mu) = (n as usize, m as usize);
            tree[node].fc = tree[nu].fc.wrapping_add(tree[mu].fc);
            self.depth[node] = self.depth[nu].max(self.depth[mu]).wrapping_add(1);
            tree[nu].dl = node as u16;
            tree[mu].dl = node as u16;
            self.heap[1] = node as i32;
            node += 1;
            self.pqdownheap(tree, 1);
            if self.heap_len < 2 {
                break;
            }
        }
        self.heap_max -= 1;
        self.heap[self.heap_max as usize] = self.heap[1];
        self.gen_bitlen(tree, max_code, stat);
        gen_codes(tree, max_code, &self.bl_count);
        max_code
    }
}

/// `gen_codes(tree, max_code, bl_count)`.
fn gen_codes(tree: &mut [Ct], max_code: i32, bl_count: &[u16; MAX_BITS + 1]) {
    let mut next_code = [0u16; MAX_BITS + 1];
    let mut code: u32 = 0;
    for bits in 1..=MAX_BITS {
        code = (code + u32::from(bl_count[bits - 1])) << 1;
        next_code[bits] = code as u16;
    }
    for n in 0..=max_code {
        let len = usize::from(tree[n as usize].dl);
        if len == 0 {
            continue;
        }
        tree[n as usize].fc = bi_reverse(u32::from(next_code[len]), len as i32) as u16;
        next_code[len] = next_code[len].wrapping_add(1);
    }
}

/// `scan_tree(s, tree, max_code)`: the bit length tree frequencies of `tree`.
fn scan_tree(bl_tree: &mut [Ct], tree: &mut [Ct], max_code: i32) {
    let mut prevlen: i32 = -1;
    let mut nextlen = i32::from(tree[0].dl);
    let mut count = 0;
    let mut max_count = 7;
    let mut min_count = 4;
    if nextlen == 0 {
        max_count = 138;
        min_count = 3;
    }
    tree[(max_code + 1) as usize].dl = 0xffff; // guard
    for n in 0..=max_code {
        let curlen = nextlen;
        nextlen = i32::from(tree[(n + 1) as usize].dl);
        count += 1;
        if count < max_count && curlen == nextlen {
            continue;
        }
        if count < min_count {
            bl_tree[curlen as usize].fc = bl_tree[curlen as usize].fc.wrapping_add(count as u16);
        } else if curlen != 0 {
            if curlen != prevlen {
                bl_tree[curlen as usize].fc = bl_tree[curlen as usize].fc.wrapping_add(1);
            }
            bl_tree[REP_3_6].fc = bl_tree[REP_3_6].fc.wrapping_add(1);
        } else if count <= 10 {
            bl_tree[REPZ_3_10].fc = bl_tree[REPZ_3_10].fc.wrapping_add(1);
        } else {
            bl_tree[REPZ_11_138].fc = bl_tree[REPZ_11_138].fc.wrapping_add(1);
        }
        count = 0;
        prevlen = curlen;
        if nextlen == 0 {
            max_count = 138;
            min_count = 3;
        } else if curlen == nextlen {
            max_count = 6;
            min_count = 3;
        } else {
            max_count = 7;
            min_count = 4;
        }
    }
}

/// The trees of the current block (`dyn_ltree`, `dyn_dtree`, `bl_tree`, the three
/// `max_code`s), the heap and the symbol counters.
pub(super) struct Trees {
    pub dyn_ltree: [Ct; HEAP_SIZE],
    pub dyn_dtree: [Ct; 2 * D_CODES + 1],
    pub bl_tree: [Ct; 2 * BL_CODES + 1],
    pub l_max_code: i32,
    pub d_max_code: i32,
    pub hp: Heap,
    pub sym_next: usize,
    pub sym_end: usize,
    pub matches: u32,
}

impl Trees {
    pub fn new(sym_end: usize) -> Self {
        Self {
            dyn_ltree: [Ct::default(); HEAP_SIZE],
            dyn_dtree: [Ct::default(); 2 * D_CODES + 1],
            bl_tree: [Ct::default(); 2 * BL_CODES + 1],
            l_max_code: 0,
            d_max_code: 0,
            hp: Heap::default(),
            sym_next: 0,
            sym_end,
            matches: 0,
        }
    }

    /// `init_block`.
    pub fn init_block(&mut self) {
        for t in &mut self.dyn_ltree[..L_CODES] {
            t.fc = 0;
        }
        for t in &mut self.dyn_dtree[..D_CODES] {
            t.fc = 0;
        }
        for t in &mut self.bl_tree[..BL_CODES] {
            t.fc = 0;
        }
        self.dyn_ltree[END_BLOCK].fc = 1;
        self.hp.opt_len = 0;
        self.hp.static_len = 0;
        self.sym_next = 0;
        self.matches = 0;
    }

    /// `_tr_tally_lit(s, c, flush)`: true when the block must be flushed.
    pub fn tally_lit(&mut self, out: &mut Out, c: u8) -> bool {
        let p = out.sym_off + self.sym_next;
        out.buf[p] = 0;
        out.buf[p + 1] = 0;
        out.buf[p + 2] = c;
        self.sym_next += 3;
        let t = &mut self.dyn_ltree[usize::from(c)];
        t.fc = t.fc.wrapping_add(1);
        self.sym_next == self.sym_end
    }

    /// `_tr_tally_dist(s, distance, length, flush)`: `length` is the match length -
    /// MIN_MATCH.
    pub fn tally_dist(&mut self, out: &mut Out, distance: usize, length: usize) -> bool {
        let len = length as u8;
        let dist = distance as u16;
        let p = out.sym_off + self.sym_next;
        out.buf[p] = dist as u8;
        out.buf[p + 1] = (dist >> 8) as u8;
        out.buf[p + 2] = len;
        self.sym_next += 3;
        let dist = dist.wrapping_sub(1);
        let lt = &mut self.dyn_ltree[TABLES.length_code[usize::from(len)] as usize + LITERALS + 1];
        lt.fc = lt.fc.wrapping_add(1);
        let dt = &mut self.dyn_dtree[d_code(usize::from(dist))];
        dt.fc = dt.fc.wrapping_add(1);
        self.sym_next == self.sym_end
    }

    /// `build_bl_tree`: the index in `bl_order` of the last bit length code to send.
    fn build_bl_tree(&mut self) -> usize {
        scan_tree(&mut self.bl_tree, &mut self.dyn_ltree, self.l_max_code);
        scan_tree(&mut self.bl_tree, &mut self.dyn_dtree, self.d_max_code);
        self.hp.build_tree(&mut self.bl_tree, &STATIC_BL_DESC);
        // at least 4 bit length codes are sent
        let mut max_blindex = BL_CODES - 1;
        while max_blindex >= 3 {
            if self.bl_tree[BL_ORDER[max_blindex]].dl != 0 {
                break;
            }
            max_blindex -= 1;
        }
        self.hp.opt_len = self
            .hp
            .opt_len
            .wrapping_add(3 * (max_blindex as u64 + 1) + 5 + 5 + 4);
        max_blindex
    }

    /// `send_all_trees(s, lcodes, dcodes, blcodes)`.
    fn send_all_trees(&self, out: &mut Out, lcodes: i32, dcodes: i32, blcodes: usize) {
        out.send_bits(lcodes - 257, 5);
        out.send_bits(dcodes - 1, 5);
        out.send_bits(blcodes as i32 - 4, 4);
        for &o in &BL_ORDER[..blcodes] {
            out.send_bits(i32::from(self.bl_tree[o].dl), 3);
        }
        out.send_tree(&self.dyn_ltree, &self.bl_tree, lcodes - 1);
        out.send_tree(&self.dyn_dtree, &self.bl_tree, dcodes - 1);
    }

    /// `_tr_flush_block(s, buf, stored_len, last)`: `buf` is the window slice of the block
    /// (`None` when `block_start` went below the window, C's NULL); `level`, `strategy` are
    /// the stream's.
    pub fn tr_flush_block(
        &mut self,
        out: &mut Out,
        buf: Option<&[u8]>,
        stored_len: usize,
        last: i32,
        level: i32,
        strategy: i32,
    ) {
        let mut max_blindex = 0;
        let (mut opt_lenb, static_lenb);
        if level > 0 {
            // (strm->data_type is only reported to the caller: not computed here)
            self.l_max_code = self.hp.build_tree(&mut self.dyn_ltree, &STATIC_L_DESC);
            self.d_max_code = self.hp.build_tree(&mut self.dyn_dtree, &STATIC_D_DESC);
            max_blindex = self.build_bl_tree();
            opt_lenb = self.hp.opt_len.wrapping_add(3 + 7) >> 3;
            static_lenb = self.hp.static_len.wrapping_add(3 + 7) >> 3;
            if static_lenb <= opt_lenb || strategy == super::Z_FIXED {
                opt_lenb = static_lenb;
            }
        } else {
            opt_lenb = stored_len as u64 + 5;
            static_lenb = opt_lenb;
        }
        if stored_len as u64 + 4 <= opt_lenb && buf.is_some() {
            out.tr_stored_block(buf, stored_len, last);
        } else if static_lenb == opt_lenb {
            out.send_bits((STATIC_TREES << 1) + last, 3);
            out.compress_block(self.sym_next, &TABLES.static_ltree, &TABLES.static_dtree);
        } else {
            out.send_bits((DYN_TREES << 1) + last, 3);
            self.send_all_trees(
                out,
                self.l_max_code + 1,
                self.d_max_code + 1,
                max_blindex + 1,
            );
            out.compress_block(self.sym_next, &self.dyn_ltree, &self.dyn_dtree);
        }
        self.init_block();
        if last != 0 {
            out.bi_windup();
        }
    }
}
