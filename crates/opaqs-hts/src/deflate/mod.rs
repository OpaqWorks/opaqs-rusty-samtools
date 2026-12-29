//! The libdeflate 1.26 compressor, byte for byte: `deflate_compress.c` (all levels 0-12:
//! stored, `deflate_compress_fastest`, `_greedy`, `_lazy`, `_lazy2`, `_near_optimal`), the
//! three match finders (`mf.rs`), `gzip_compress.c`, and `libdeflate_crc32`, as the reference
//! samtools/bgzip 1.25 link them (mingw-w64-libdeflate 1.26-1, x86_64).
//!
//! Which levels are reachable: BGZF maps its
//! level through `{0,1,2,3,5,6,7,8,10,12}` (bgzf.c 595-597; `bgzf_libdeflate_level`), CRAM's
//! gzip blocks through `level * 1.23 (+1 from 8)` capped at 12 (cram_io.c 864-871), so levels
//! 1-10 and 12 are used; 11 differs from 12 only in its parameters and comes along.
//!
//! The output bytes do not depend on the CPU: the x86 SIMD `matchfinder_init`/`_rebase`, the
//! word-at-a-time `lz_extend` and the unaligned bit flushes give the same values as the
//! generic C, and the one `UNALIGNED_ACCESS_IS_FAST` branch that tests candidates differently
//! (`hc_matchfinder_longest_match`) accepts the same winners (see `mf.rs`). The port takes
//! the x86_64 branch everywhere. The output buffer is a `Vec` that only receives a block
//! after libdeflate's room check for that block (`deflate_flush_block` 1811) passed, so no
//! byte is written past the room; a block that does not fit ends the call with 0 (`None`).

mod costs;
mod links;
mod mf;
mod nearopt;
#[cfg(test)]
mod tests;

use links::Links;
use mf::{FastFinder, Finder, Hc, Ht};

const MIN_BLOCK_LENGTH: usize = 5000;
const SOFT_MAX_BLOCK_LENGTH: usize = 300_000;
const SEQ_STORE_LENGTH: usize = 50_000;
const FAST_SOFT_MAX_BLOCK_LENGTH: usize = 65_535;
const FAST_SEQ_STORE_LENGTH: usize = 8192;
const MAX_LITLEN_CODEWORD_LEN: u32 = 14;
const MAX_OFFSET_CODEWORD_LEN: u32 = 15;
const MAX_PRE_CODEWORD_LEN: u32 = 7;
const NUM_LITLEN_SYMS: usize = 288;
const NUM_OFFSET_SYMS: usize = 32;
const NUM_PRECODE_SYMS: usize = 19;
const NUM_LITERALS: usize = 256;
const END_OF_BLOCK: usize = 256;
const FIRST_LEN_SYM: usize = 257;
const MIN_MATCH_LEN: u32 = 3;
const MAX_MATCH_LEN: u32 = 258;
const SEQ_LENGTH_SHIFT: u32 = 23;
const SEQ_LITRUNLEN_MASK: u32 = (1 << SEQ_LENGTH_SHIFT) - 1;
const NUM_SYMBOL_BITS: u32 = 10;
const SYMBOL_MASK: u32 = (1 << NUM_SYMBOL_BITS) - 1;
const FREQ_MASK: u32 = !SYMBOL_MASK;
const NUM_OBSERVATION_TYPES: usize = 10;
const NUM_OBSERVATIONS_PER_BLOCK_CHECK: u32 = 512;
/// `GZIP_MIN_OVERHEAD`.
const GZIP_MIN_OVERHEAD: usize = 18;

const LENGTH_SLOT_BASE: [u32; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const EXTRA_LENGTH_BITS: [u32; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const OFFSET_SLOT_BASE: [u32; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const EXTRA_OFFSET_BITS: [u32; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const PRECODE_LENS_PERMUTATION: [usize; NUM_PRECODE_SYMS] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];
const EXTRA_PRECODE_BITS: [u32; NUM_PRECODE_SYMS] =
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 3, 7];

/// `deflate_length_slot[]`, built from the slot bases (258 is slot 28).
static LENGTH_SLOT: [u8; 259] = {
    let mut t = [0u8; 259];
    let mut s = 0;
    while s < 29 {
        let mut len = LENGTH_SLOT_BASE[s];
        while len < LENGTH_SLOT_BASE[s] + (1 << EXTRA_LENGTH_BITS[s]) && len <= 258 {
            t[len as usize] = s as u8;
            len += 1;
        }
        s += 1;
    }
    t
};

/// `deflate_offset_slot[]`: the slot of offsets 1-256, by `offset - 1`.
static OFFSET_SLOT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut s = 0;
    while s < 30 {
        let mut off = OFFSET_SLOT_BASE[s];
        while off < OFFSET_SLOT_BASE[s] + (1 << EXTRA_OFFSET_BITS[s]) && off <= 256 {
            t[off as usize - 1] = s as u8;
            off += 1;
        }
        s += 1;
    }
    t
};

/// `deflate_get_offset_slot` (offsets 1-32768).
#[inline]
fn offset_slot(offset: u32) -> usize {
    let n = 256u32.wrapping_sub(offset) >> 29;
    OFFSET_SLOT[((offset - 1) >> n) as usize] as usize + (n << 1) as usize
}

/// `bsr32`.
#[inline]
fn bsr32(v: u32) -> i32 {
    31 - v.leading_zeros() as i32
}

/// `struct deflate_freqs`.
#[derive(Clone)]
struct Freqs {
    litlen: [u32; NUM_LITLEN_SYMS],
    offset: [u32; NUM_OFFSET_SYMS],
}

/// `struct deflate_codes`. `lens` is `struct deflate_lens` as one array (litlen 0-287, then
/// offset), as the C moves the offset lengths through it (`deflate_precompute_huffman_header`).
#[derive(Clone)]
struct Codes {
    litlen_cw: [u32; NUM_LITLEN_SYMS],
    offset_cw: [u32; NUM_OFFSET_SYMS],
    lens: [u8; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS],
}

impl Codes {
    fn new() -> Self {
        Self {
            litlen_cw: [0; NUM_LITLEN_SYMS],
            offset_cw: [0; NUM_OFFSET_SYMS],
            lens: [0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS],
        }
    }
}

/// `c->o.precode`.
struct Precode {
    freqs: [u32; NUM_PRECODE_SYMS],
    codewords: [u32; NUM_PRECODE_SYMS],
    lens: [u8; NUM_PRECODE_SYMS],
    items: [u32; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS],
    num_litlen_syms: usize,
    num_offset_syms: usize,
    num_explicit_lens: usize,
    num_items: usize,
}

/// `struct deflate_sequence`.
#[derive(Clone, Copy, Default)]
struct Seq {
    litrunlen_and_length: u32,
    offset: u16,
    offset_slot: u16,
}

/// The sequences of a block in the making. The literals since the last match are counted here
/// and written with the next one (C counts them in the store).
struct SeqOut<'a> {
    seqs: &'a mut [Seq],
    n: usize,
    litrunlen: u32,
}

impl SeqOut<'_> {
    /// All of them, with the literals behind the last match in one of length 0.
    fn end(&mut self) -> &[Seq] {
        self.seqs[self.n] = Seq {
            litrunlen_and_length: self.litrunlen,
            ..Seq::default()
        };
        &self.seqs[..=self.n]
    }
}

/// `struct block_split_stats`.
#[derive(Clone, Default)]
struct SplitStats {
    new_observations: [u32; NUM_OBSERVATION_TYPES],
    observations: [u32; NUM_OBSERVATION_TYPES],
    num_new_observations: u32,
    num_observations: u32,
}

impl SplitStats {
    #[inline]
    fn observe_literal(&mut self, lit: u8) {
        self.new_observations[(((lit >> 5) & 0x6) | (lit & 1)) as usize] += 1;
        self.num_new_observations += 1;
    }

    #[inline]
    fn observe_match(&mut self, length: u32) {
        self.new_observations[8 + usize::from(length >= 9)] += 1;
        self.num_new_observations += 1;
    }

    fn merge_new_observations(&mut self) {
        for i in 0..NUM_OBSERVATION_TYPES {
            self.observations[i] = self.observations[i].wrapping_add(self.new_observations[i]);
            self.new_observations[i] = 0;
        }
        self.num_observations = self
            .num_observations
            .wrapping_add(self.num_new_observations);
        self.num_new_observations = 0;
    }

    /// `do_end_block_check` (u32 arithmetic as in C).
    fn do_end_block_check(&mut self, block_length: u32) -> bool {
        if self.num_observations > 0 {
            let mut total_delta = 0u32;
            for i in 0..NUM_OBSERVATION_TYPES {
                let expected = self.observations[i].wrapping_mul(self.num_new_observations);
                let actual = self.new_observations[i].wrapping_mul(self.num_observations);
                total_delta = total_delta.wrapping_add(actual.abs_diff(expected));
            }
            let num_items = self
                .num_observations
                .wrapping_add(self.num_new_observations);
            let mut cutoff = (self.num_new_observations.wrapping_mul(200) / 512)
                .wrapping_mul(self.num_observations);
            if block_length < 10000 && num_items < 8192 {
                let add = u64::from(cutoff) * u64::from(8192 - num_items) / 8192;
                cutoff = (u64::from(cutoff) + add) as u32;
            }
            if total_delta.wrapping_add((block_length / 4096).wrapping_mul(self.num_observations))
                >= cutoff
            {
                return true;
            }
        }
        self.merge_new_observations();
        false
    }

    /// `ready_to_check_block`.
    #[inline]
    fn ready(&self, block_begin: usize, in_next: usize, in_end: usize) -> bool {
        self.num_new_observations >= NUM_OBSERVATIONS_PER_BLOCK_CHECK
            && in_next - block_begin >= MIN_BLOCK_LENGTH
            && in_end - in_next >= MIN_BLOCK_LENGTH
    }

    /// `should_end_block`.
    #[inline]
    fn should_end_block(&mut self, block_begin: usize, in_next: usize, in_end: usize) -> bool {
        self.ready(block_begin, in_next, in_end)
            && self.do_end_block_check((in_next - block_begin) as u32)
    }
}

/// `struct deflate_output_bitstream`: bytes go to `out`, which never passes `end` bytes.
struct OutStream {
    out: Vec<u8>,
    end: usize,
    bitbuf: u64,
    bitcount: u32,
    overflow: bool,
}

/// The local `bitbuf`, `bitcount` and `out_next` of `deflate_flush_block`, over the bytes the
/// block may take. `add` is `ADD_BITS` and `flush` `FLUSH_BITS`: at most 7 bits stay behind a
/// flush, so up to 56 go in between two of them.
struct BitWriter<'a> {
    out: &'a mut [u8],
    pos: usize,
    bitbuf: u64,
    bitcount: u32,
}

impl BitWriter<'_> {
    #[inline(always)]
    #[allow(clippy::inline_always)] // one shift and one or, inside every write loop
    fn add(&mut self, bits: u32, n: u32) {
        self.bitbuf |= u64::from(bits) << (self.bitcount & 63);
        self.bitcount += n;
        debug_assert!(self.bitcount < 64);
    }

    /// Writes the whole word and moves on by its full bytes (the unaligned branch of the C).
    #[inline(always)]
    #[allow(clippy::inline_always)]
    fn flush(&mut self) {
        self.out[self.pos..self.pos + 8].copy_from_slice(&self.bitbuf.to_le_bytes());
        self.pos += (self.bitcount >> 3) as usize;
        self.bitbuf >>= self.bitcount & 0x38;
        self.bitcount &= 7;
    }
}

/// What a block is written from: sequences, or the near-optimal item list.
enum Items<'a> {
    Seqs(&'a [Seq]),
    Nodes(&'a [nearopt::Node], &'a [u8]),
}

/// The level-independent part of `struct libdeflate_compressor`.
struct Common {
    freqs: Freqs,
    split: SplitStats,
    codes: Codes,
    static_codes: Codes,
    pre: Precode,
}

impl Common {
    fn new() -> Self {
        let mut c = Self {
            freqs: Freqs {
                litlen: [0; NUM_LITLEN_SYMS],
                offset: [0; NUM_OFFSET_SYMS],
            },
            split: SplitStats::default(),
            codes: Codes::new(),
            static_codes: Codes::new(),
            pre: Precode {
                freqs: [0; NUM_PRECODE_SYMS],
                codewords: [0; NUM_PRECODE_SYMS],
                lens: [0; NUM_PRECODE_SYMS],
                items: [0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS],
                num_litlen_syms: 0,
                num_offset_syms: 0,
                num_explicit_lens: 0,
                num_items: 0,
            },
        };
        // deflate_init_static_codes
        for (i, f) in c.freqs.litlen.iter_mut().enumerate() {
            // 1 << (9 - length): 8 bits for 0-143 and 280-287, 9 for 144-255, 7 for 256-279
            *f = match i {
                144..256 => 1,
                256..280 => 4,
                _ => 2,
            };
        }
        // 1 << (5 - 5): every offset symbol 5 bits
        c.freqs.offset = [1; NUM_OFFSET_SYMS];
        let mut sc = Codes::new();
        make_huffman_codes(&c.freqs, &mut sc);
        c.static_codes = sc;
        c
    }

    fn reset_freqs(&mut self) {
        self.freqs.litlen = [0; NUM_LITLEN_SYMS];
        self.freqs.offset = [0; NUM_OFFSET_SYMS];
    }

    /// `deflate_begin_sequences`.
    fn begin_sequences<'a>(&mut self, seqs: &'a mut [Seq]) -> SeqOut<'a> {
        self.reset_freqs();
        SeqOut {
            seqs,
            n: 0,
            litrunlen: 0,
        }
    }

    /// `deflate_choose_literal`.
    #[inline]
    fn choose_literal(&mut self, lit: u8, gather: bool, sq: &mut SeqOut<'_>) {
        self.freqs.litlen[lit as usize] += 1;
        if gather {
            self.split.observe_literal(lit);
        }
        sq.litrunlen += 1;
    }

    /// `deflate_choose_match`.
    #[inline]
    fn choose_match(&mut self, length: u32, offset: u32, gather: bool, sq: &mut SeqOut<'_>) {
        let ls = LENGTH_SLOT[length as usize] as usize;
        let os = offset_slot(offset);
        self.freqs.litlen[FIRST_LEN_SYM + ls] += 1;
        self.freqs.offset[os] += 1;
        if gather {
            self.split.observe_match(length);
        }
        sq.seqs[sq.n] = Seq {
            litrunlen_and_length: sq.litrunlen | (length << SEQ_LENGTH_SHIFT),
            offset: offset as u16,
            offset_slot: os as u16,
        };
        sq.n += 1;
        sq.litrunlen = 0;
    }

    /// `deflate_precompute_huffman_header`.
    fn precompute_huffman_header(&mut self) {
        let lens = &mut self.codes.lens;
        let mut nl = NUM_LITLEN_SYMS;
        while nl > 257 && lens[nl - 1] == 0 {
            nl -= 1;
        }
        let mut no = NUM_OFFSET_SYMS;
        while no > 1 && lens[NUM_LITLEN_SYMS + no - 1] == 0 {
            no -= 1;
        }
        if nl != NUM_LITLEN_SYMS {
            lens.copy_within(NUM_LITLEN_SYMS..NUM_LITLEN_SYMS + no, nl);
        }
        let p = &mut self.pre;
        p.num_litlen_syms = nl;
        p.num_offset_syms = no;
        p.num_items = compute_precode_items(&lens[..nl + no], &mut p.freqs, &mut p.items);
        make_huffman_code(
            NUM_PRECODE_SYMS,
            MAX_PRE_CODEWORD_LEN,
            &p.freqs,
            &mut p.lens,
            &mut p.codewords,
        );
        let mut ne = NUM_PRECODE_SYMS;
        while ne > 4 && p.lens[PRECODE_LENS_PERMUTATION[ne - 1]] == 0 {
            ne -= 1;
        }
        p.num_explicit_lens = ne;
        if nl != NUM_LITLEN_SYMS {
            lens.copy_within(nl..nl + no, NUM_LITLEN_SYMS);
        }
    }

    /// `deflate_finish_block`.
    fn finish_block(
        &mut self,
        os: &mut OutStream,
        block: &[u8],
        items: &Items<'_>,
        is_final: bool,
    ) {
        self.freqs.litlen[END_OF_BLOCK] += 1;
        make_huffman_codes(&self.freqs, &mut self.codes);
        self.flush_block(os, block, items, is_final);
    }

    /// `deflate_flush_block`: the cheapest of dynamic, static and stored (ties: stored, then
    /// static), or the overflow flag when the block does not fit the room.
    #[allow(clippy::too_many_lines)]
    fn flush_block(&mut self, os: &mut OutStream, block: &[u8], items: &Items<'_>, is_final: bool) {
        let block_length = block.len() as u32;
        let mut dynamic_cost: u32 = 3;
        let mut static_cost: u32 = 3;
        let mut uncompressed_cost: u32 = 3;
        self.precompute_huffman_header();
        let p = &self.pre;
        let f = &self.freqs;
        let lens = &self.codes.lens;
        dynamic_cost += 5 + 5 + 4 + 3 * p.num_explicit_lens as u32;
        for ((&pf, &pl), &extra) in p.freqs.iter().zip(&p.lens).zip(&EXTRA_PRECODE_BITS) {
            dynamic_cost = dynamic_cost.wrapping_add(pf.wrapping_mul(extra + u32::from(pl)));
        }
        for (sym, (&fr, &l)) in f.litlen.iter().zip(lens.iter()).take(256).enumerate() {
            dynamic_cost = dynamic_cost.wrapping_add(fr.wrapping_mul(u32::from(l)));
            let w = if sym < 144 { 8 } else { 9 };
            static_cost = static_cost.wrapping_add(fr.wrapping_mul(w));
        }
        dynamic_cost = dynamic_cost.wrapping_add(u32::from(lens[END_OF_BLOCK]));
        static_cost += 7;
        for sym in FIRST_LEN_SYM..FIRST_LEN_SYM + 29 {
            let extra = EXTRA_LENGTH_BITS[sym - FIRST_LEN_SYM];
            dynamic_cost =
                dynamic_cost.wrapping_add(f.litlen[sym].wrapping_mul(extra + u32::from(lens[sym])));
            static_cost = static_cost.wrapping_add(
                f.litlen[sym].wrapping_mul(extra + u32::from(self.static_codes.lens[sym])),
            );
        }
        for sym in 0..30 {
            let extra = EXTRA_OFFSET_BITS[sym];
            dynamic_cost = dynamic_cost.wrapping_add(
                f.offset[sym].wrapping_mul(extra + u32::from(lens[NUM_LITLEN_SYMS + sym])),
            );
            static_cost = static_cost.wrapping_add(f.offset[sym].wrapping_mul(extra + 5));
        }
        uncompressed_cost = uncompressed_cost.wrapping_add(
            ((os.bitcount + 3).wrapping_neg() & 7)
                + 32
                + 40 * (block_length.div_ceil(u32::from(u16::MAX)) - 1)
                + 8 * block_length,
        );
        let best_cost = dynamic_cost.min(static_cost.min(uncompressed_cost));
        if (os.bitcount + best_cost).div_ceil(8) as usize > os.end - os.out.len() {
            os.overflow = true;
            return;
        }
        if best_cost == uncompressed_cost {
            let mut rest = block;
            loop {
                let mut bfinal = 0u8;
                let mut len = usize::from(u16::MAX);
                if u16::try_from(rest.len()).is_ok() {
                    bfinal = u8::from(is_final);
                    len = rest.len();
                }
                os.out.push((bfinal << os.bitcount) | os.bitbuf as u8);
                if os.bitcount > 5 {
                    os.out.push(0);
                }
                os.bitbuf = 0;
                os.bitcount = 0;
                os.out.extend_from_slice(&(len as u16).to_le_bytes());
                os.out.extend_from_slice(&(!(len as u16)).to_le_bytes());
                os.out.extend_from_slice(&rest[..len]);
                rest = &rest[len..];
                if rest.is_empty() {
                    break;
                }
            }
            return;
        }
        // The bytes of this block (its cost was just checked against the room) and the 8 of
        // the last flush; what is not used is taken back at the end.
        let begin = os.out.len();
        let need = (os.bitcount + best_cost).div_ceil(8) as usize;
        os.out.resize(begin + need + 8, 0);
        let mut bw = BitWriter {
            out: &mut os.out[begin..],
            pos: 0,
            bitbuf: os.bitbuf,
            bitcount: os.bitcount,
        };
        let use_static = best_cost == static_cost;
        bw.add(u32::from(is_final), 1);
        if use_static {
            bw.add(1, 2);
            bw.flush();
        } else {
            bw.add(2, 2);
            bw.add((p.num_litlen_syms - 257) as u32, 5);
            bw.add((p.num_offset_syms - 1) as u32, 5);
            bw.add((p.num_explicit_lens - 4) as u32, 4);
            bw.flush();
            for &sym in &PRECODE_LENS_PERMUTATION[..p.num_explicit_lens] {
                bw.add(u32::from(p.lens[sym]), 3);
                bw.flush();
            }
            for &item in &p.items[..p.num_items] {
                let sym = (item & 0x1F) as usize;
                bw.add(p.codewords[sym], u32::from(p.lens[sym]));
                bw.add(item >> 5, EXTRA_PRECODE_BITS[sym]);
                bw.flush();
            }
        }
        let codes = if use_static {
            &self.static_codes
        } else {
            &self.codes
        };
        // deflate_compute_full_len_codewords, `codeword | length << 24` in one word: at most
        // 14 + 5 bits. The literals (14 bits) and the offset symbols (15) likewise.
        let packed = |sym: usize| codes.litlen_cw[sym] | (u32::from(codes.lens[sym]) << 24);
        let mut full_len = [0u32; 512];
        for len in MIN_MATCH_LEN as usize..=MAX_MATCH_LEN as usize {
            let slot = LENGTH_SLOT[len] as usize;
            let sym = FIRST_LEN_SYM + slot;
            let extra = len as u32 - LENGTH_SLOT_BASE[slot];
            full_len[len] =
                (packed(sym) | (extra << codes.lens[sym])) + (EXTRA_LENGTH_BITS[slot] << 24);
        }
        let mut lits = [0u32; NUM_LITERALS];
        for (sym, l) in lits.iter_mut().enumerate() {
            *l = packed(sym);
        }
        // By offset slot: the codeword, its length, the first offset of the slot, and the
        // length with the extra bits.
        let mut offsets = [[0u32; 4]; NUM_OFFSET_SYMS];
        for (slot, o) in offsets.iter_mut().take(OFFSET_SLOT_BASE.len()).enumerate() {
            let len = u32::from(codes.lens[NUM_LITLEN_SYMS + slot]);
            let bits = len + EXTRA_OFFSET_BITS[slot];
            *o = [codes.offset_cw[slot], len, OFFSET_SLOT_BASE[slot], bits];
        }
        let put = |bw: &mut BitWriter<'_>, e: u32| bw.add(e & 0xFF_FFFF, e >> 24);
        // WRITE_MATCH: at most 19 + 15 + 13 bits, one flush.
        let write_match = |bw: &mut BitWriter<'_>, length: u32, offset: u32, slot: usize| {
            put(bw, full_len[(length & 0x1FF) as usize]);
            let [codeword, len, first, bits] = offsets[slot & 31];
            bw.add(codeword | (offset.wrapping_sub(first) << (len & 31)), bits);
            bw.flush();
        };
        match items {
            Items::Nodes(nodes, slot_full) => {
                let mut i = 0;
                while i != block.len() {
                    let length = nodes[i].item & nearopt::OPTIMUM_LEN_MASK;
                    let offset = nodes[i].item >> nearopt::OPTIMUM_OFFSET_SHIFT;
                    if length == 1 {
                        put(&mut bw, lits[(offset & 0xFF) as usize]);
                        bw.flush();
                    } else {
                        let slot = slot_full[offset as usize] as usize;
                        write_match(&mut bw, length, offset, slot);
                    }
                    i += length as usize;
                }
            }
            Items::Seqs(seqs) => {
                let mut in_next = 0;
                for s in *seqs {
                    let litrunlen = (s.litrunlen_and_length & SEQ_LITRUNLEN_MASK) as usize;
                    let length = s.litrunlen_and_length >> SEQ_LENGTH_SHIFT;
                    // Four literals (56 bits) per flush, as in C.
                    let (four, rest) = block[in_next..in_next + litrunlen].as_chunks::<4>();
                    for q in four {
                        put(&mut bw, lits[q[0] as usize]);
                        put(&mut bw, lits[q[1] as usize]);
                        put(&mut bw, lits[q[2] as usize]);
                        put(&mut bw, lits[q[3] as usize]);
                        bw.flush();
                    }
                    in_next += litrunlen;
                    if let Some(w) = block.get(in_next - rest.len()..in_next - rest.len() + 4) {
                        // Up to three more, without a branch on their number, which nothing
                        // foretells: what is not wanted is written with no bits.
                        let keep = |k: usize| 0u32.wrapping_sub(u32::from(k < rest.len()));
                        put(&mut bw, lits[w[0] as usize] & keep(0));
                        put(&mut bw, lits[w[1] as usize] & keep(1));
                        put(&mut bw, lits[w[2] as usize] & keep(2));
                    } else {
                        for &b in rest {
                            put(&mut bw, lits[b as usize]);
                        }
                    }
                    bw.flush();
                    if length == 0 {
                        break;
                    }
                    write_match(&mut bw, length, u32::from(s.offset), s.offset_slot as usize);
                    in_next += length as usize;
                }
            }
        }
        put(&mut bw, packed(END_OF_BLOCK));
        bw.flush();
        let BitWriter {
            pos,
            bitbuf,
            bitcount,
            ..
        } = bw;
        os.bitbuf = bitbuf;
        os.bitcount = bitcount;
        os.out.truncate(begin + pos);
    }
}

/// `sort_symbols`: the used symbols ordered by (freq, sym) in `symout`, their number returned,
/// `lens` 0 for the others. A counting sort by frequency; all frequencies from
/// `num_counters - 1` on share the last counter, which is sorted after that (a heap sort in C;
/// the keys are unique, so every sort gives the same order).
fn sort_symbols(num_syms: usize, freqs: &[u32], lens: &mut [u8], symout: &mut [u32]) -> usize {
    const MAX_COUNTERS: usize = 320;
    // GET_NUM_COUNTERS
    let num_counters = num_syms;
    let mut counters = [0u32; MAX_COUNTERS];
    let counters = &mut counters[..num_counters];
    let (freqs, lens) = (&freqs[..num_syms], &mut lens[..num_syms]);
    for &f in freqs {
        counters[(f as usize).min(num_counters - 1)] += 1;
    }
    let mut num_used = 0;
    let mut last_begin = 0;
    for c in &mut counters[1..] {
        last_begin = num_used;
        num_used += *c;
        *c = last_begin;
    }
    for (sym, (&f, len)) in freqs.iter().zip(lens).enumerate() {
        if f != 0 {
            let c = &mut counters[(f as usize).min(num_counters - 1)];
            symout[*c as usize] = sym as u32 | (f << NUM_SYMBOL_BITS);
            *c += 1;
        } else {
            *len = 0;
        }
    }
    symout[last_begin as usize..num_used as usize].sort_unstable();
    num_used as usize
}

/// `deflate_make_huffman_code`: `lens` and `codewords` from `freqs` (the codewords array is
/// the work array `A` of the C).
fn make_huffman_code(
    num_syms: usize,
    max_len: u32,
    freqs: &[u32],
    lens: &mut [u8],
    codewords: &mut [u32],
) {
    let num_used = sort_symbols(num_syms, freqs, lens, codewords);
    if num_used < 2 {
        let sym = if num_used != 0 {
            (codewords[0] & SYMBOL_MASK) as usize
        } else {
            0
        };
        let nonzero_idx = if sym != 0 { sym } else { 1 };
        codewords[0] = 0;
        lens[0] = 1;
        codewords[nonzero_idx] = 1;
        lens[nonzero_idx] = 1;
        return;
    }
    build_tree(codewords, num_used);
    let mut len_counts = [0u32; 16];
    compute_length_counts(codewords, num_used - 2, &mut len_counts, max_len);
    gen_codewords(codewords, lens, &len_counts, max_len, num_syms);
}

/// `build_tree`.
fn build_tree(a: &mut [u32], sym_count: usize) {
    let last_idx = sym_count - 1;
    let (mut i, mut b, mut e) = (0usize, 0usize, 0usize);
    loop {
        let new_freq;
        if i < last_idx && (b == e || (a[i + 1] & FREQ_MASK) <= (a[b] & FREQ_MASK)) {
            new_freq = (a[i] & FREQ_MASK).wrapping_add(a[i + 1] & FREQ_MASK);
            i += 2;
        } else if b + 2 <= e && (i > last_idx || (a[b + 1] & FREQ_MASK) < (a[i] & FREQ_MASK)) {
            new_freq = (a[b] & FREQ_MASK).wrapping_add(a[b + 1] & FREQ_MASK);
            a[b] = ((e as u32) << NUM_SYMBOL_BITS) | (a[b] & SYMBOL_MASK);
            a[b + 1] = ((e as u32) << NUM_SYMBOL_BITS) | (a[b + 1] & SYMBOL_MASK);
            b += 2;
        } else {
            new_freq = (a[i] & FREQ_MASK).wrapping_add(a[b] & FREQ_MASK);
            a[b] = ((e as u32) << NUM_SYMBOL_BITS) | (a[b] & SYMBOL_MASK);
            i += 1;
            b += 1;
        }
        a[e] = new_freq | (a[e] & SYMBOL_MASK);
        e += 1;
        if e >= last_idx {
            break;
        }
    }
}

/// `compute_length_counts`: depths with the length limit (a too-deep leaf takes the
/// deepest shorter length that still has a node to split).
fn compute_length_counts(a: &mut [u32], root_idx: usize, len_counts: &mut [u32; 16], max_len: u32) {
    let max = max_len as usize;
    len_counts[..=max].fill(0);
    len_counts[1] = 2;
    a[root_idx] &= SYMBOL_MASK;
    for node in (0..root_idx).rev() {
        let parent = (a[node] >> NUM_SYMBOL_BITS) as usize;
        let parent_depth = a[parent] >> NUM_SYMBOL_BITS;
        let mut depth = (parent_depth + 1) as usize;
        a[node] = (a[node] & SYMBOL_MASK) | ((depth as u32) << NUM_SYMBOL_BITS);
        if depth >= max {
            depth = max;
            loop {
                depth -= 1;
                if len_counts[depth] != 0 {
                    break;
                }
            }
        }
        len_counts[depth] -= 1;
        len_counts[depth + 1] += 2;
    }
}

/// `gen_codewords` with the table `reverse_codeword` of the x86 build.
fn gen_codewords(
    a: &mut [u32],
    lens: &mut [u8],
    len_counts: &[u32; 16],
    max_len: u32,
    num_syms: usize,
) {
    let mut i = 0;
    for len in (1..=max_len as usize).rev() {
        for _ in 0..len_counts[len] {
            lens[(a[i] & SYMBOL_MASK) as usize] = len as u8;
            i += 1;
        }
    }
    let mut next = [0u32; 16];
    for len in 2..=max_len as usize {
        next[len] = (next[len - 1] + len_counts[len - 1]) << 1;
    }
    for sym in 0..num_syms {
        let l = lens[sym] as usize;
        let cw = next[l];
        next[l] += 1;
        a[sym] = ((cw & 0xFFFF).reverse_bits() >> 16) >> (16 - l);
    }
}

/// `deflate_make_huffman_codes`.
fn make_huffman_codes(freqs: &Freqs, codes: &mut Codes) {
    let (ll, ol) = codes.lens.split_at_mut(NUM_LITLEN_SYMS);
    make_huffman_code(
        NUM_LITLEN_SYMS,
        MAX_LITLEN_CODEWORD_LEN,
        &freqs.litlen,
        ll,
        &mut codes.litlen_cw,
    );
    make_huffman_code(
        NUM_OFFSET_SYMS,
        MAX_OFFSET_CODEWORD_LEN,
        &freqs.offset,
        ol,
        &mut codes.offset_cw,
    );
}

/// `deflate_compute_precode_items`.
fn compute_precode_items(
    lens: &[u8],
    freqs: &mut [u32; NUM_PRECODE_SYMS],
    items: &mut [u32],
) -> usize {
    *freqs = [0; NUM_PRECODE_SYMS];
    let num_lens = lens.len();
    let mut n = 0;
    let mut run_start = 0;
    loop {
        let len = lens[run_start];
        let mut run_end = run_start;
        loop {
            run_end += 1;
            if run_end == num_lens || len != lens[run_end] {
                break;
            }
        }
        if len == 0 {
            while run_end - run_start >= 11 {
                let extra = ((run_end - run_start) - 11).min(0x7F) as u32;
                freqs[18] += 1;
                items[n] = 0x12 | (extra << 5); // symbol 18
                n += 1;
                run_start += 11 + extra as usize;
            }
            if run_end - run_start >= 3 {
                let extra = ((run_end - run_start) - 3).min(0x7) as u32;
                freqs[17] += 1;
                items[n] = 0x11 | (extra << 5); // symbol 17
                n += 1;
                run_start += 3 + extra as usize;
            }
        } else if run_end - run_start >= 4 {
            freqs[len as usize] += 1;
            items[n] = u32::from(len);
            n += 1;
            run_start += 1;
            loop {
                let extra = ((run_end - run_start) - 3).min(0x3) as u32;
                freqs[16] += 1;
                items[n] = 16 | (extra << 5);
                n += 1;
                run_start += 3 + extra as usize;
                if run_end - run_start < 3 {
                    break;
                }
            }
        }
        while run_start != run_end {
            freqs[len as usize] += 1;
            items[n] = u32::from(len);
            n += 1;
            run_start += 1;
        }
        if run_start == num_lens {
            break;
        }
    }
    n
}

/// `adjust_max_and_nice_len`.
#[inline]
fn adjust_max_and_nice_len(max_len: &mut u32, nice_len: &mut u32, remaining: usize) {
    if remaining < MAX_MATCH_LEN as usize {
        *max_len = remaining as u32;
        *nice_len = (*nice_len).min(*max_len);
    }
}

/// `choose_min_match_len`.
fn choose_min_match_len(num_used_literals: u32, max_search_depth: u32) -> u32 {
    if num_used_literals as usize >= costs::MIN_LENS.len() {
        return 3;
    }
    let mut min_len = u32::from(costs::MIN_LENS[num_used_literals as usize]);
    if max_search_depth < 16 {
        if max_search_depth < 5 {
            min_len = min_len.min(4);
        } else if max_search_depth < 10 {
            min_len = min_len.min(5);
        } else {
            min_len = min_len.min(7);
        }
    }
    min_len
}

/// `calculate_min_match_len`.
fn calculate_min_match_len(data: &[u8], max_search_depth: u32) -> u32 {
    if data.len() < 512 {
        return MIN_MATCH_LEN;
    }
    let mut used = [false; 256];
    for &b in &data[..data.len().min(4096)] {
        used[b as usize] = true;
    }
    choose_min_match_len(used.iter().filter(|&&u| u).count() as u32, max_search_depth)
}

/// `recalculate_min_match_len`.
fn recalculate_min_match_len(freqs: &Freqs, max_search_depth: u32) -> u32 {
    let literal_freq = freqs.litlen[..NUM_LITERALS]
        .iter()
        .fold(0u32, |a, &f| a.wrapping_add(f));
    let cutoff = literal_freq >> 10;
    let n = freqs.litlen[..NUM_LITERALS]
        .iter()
        .filter(|&&f| f > cutoff)
        .count();
    choose_min_match_len(n as u32, max_search_depth)
}

/// `choose_max_block_end`.
#[inline]
fn choose_max_block_end(block_begin: usize, in_end: usize, soft_max_len: usize) -> usize {
    if in_end - block_begin < soft_max_len + MIN_BLOCK_LENGTH {
        in_end
    } else {
        block_begin + soft_max_len
    }
}

/// `deflate_compress_none`.
fn compress_none(input: &[u8], room: usize) -> Option<Vec<u8>> {
    if input.is_empty() {
        if room < 5 {
            return None;
        }
        return Some(vec![1, 0, 0, 0xFF, 0xFF]);
    }
    let mut out = Vec::with_capacity(room.min(input.len() + 5 * input.len().div_ceil(65535)));
    for (k, chunk) in input.chunks(usize::from(u16::MAX)).enumerate() {
        if room - out.len() < 5 + chunk.len() {
            return None;
        }
        let last = (k + 1) * usize::from(u16::MAX) >= input.len();
        out.push(u8::from(last));
        out.extend_from_slice(&(chunk.len() as u16).to_le_bytes());
        out.extend_from_slice(&(!(chunk.len() as u16)).to_le_bytes());
        out.extend_from_slice(chunk);
    }
    Some(out)
}

/// `deflate_compress_fastest` (level 1).
fn compress_fastest(
    c: &mut Common,
    seqs: &mut [Seq],
    mf: &mut impl FastFinder,
    d: &[u8],
    os: &mut OutStream,
    nice_match_length: u32,
) {
    let in_end = d.len();
    let mut in_next = 0;
    let mut max_len = MAX_MATCH_LEN;
    let mut nice_len = nice_match_length.min(max_len);
    mf.init(d);
    loop {
        let block_begin = in_next;
        let max_block_end = choose_max_block_end(in_next, in_end, FAST_SOFT_MAX_BLOCK_LENGTH);
        let mut sq = c.begin_sequences(seqs);
        loop {
            let remaining = in_end - in_next;
            if remaining < MAX_MATCH_LEN as usize {
                max_len = remaining as u32;
                if max_len < mf::REQUIRED_NBYTES {
                    loop {
                        c.choose_literal(d[in_next], false, &mut sq);
                        in_next += 1;
                        max_len -= 1;
                        if max_len == 0 {
                            break;
                        }
                    }
                    break;
                }
                nice_len = nice_len.min(max_len);
            }
            let mut offset = 0;
            let length = mf.longest_match(d, in_next, max_len, nice_len, &mut offset);
            if length != 0 {
                c.choose_match(length, offset, false, &mut sq);
                mf.skip_bytes(d, in_next + 1, in_end, length - 1);
                in_next += length as usize;
            } else {
                c.choose_literal(d[in_next], false, &mut sq);
                in_next += 1;
            }
            if !(in_next < max_block_end && sq.n < FAST_SEQ_STORE_LENGTH) {
                break;
            }
        }
        c.finish_block(
            os,
            &d[block_begin..in_next],
            &Items::Seqs(sq.end()),
            in_next == in_end,
        );
        if in_next == in_end || os.overflow {
            break;
        }
    }
}

/// `deflate_compress_greedy` (levels 2-4).
fn compress_greedy(
    c: &mut Common,
    seqs: &mut [Seq],
    mf: &mut impl Finder,
    d: &[u8],
    os: &mut OutStream,
    max_search_depth: u32,
    nice_match_length: u32,
) {
    let in_end = d.len();
    let mut in_next = 0;
    let mut max_len = MAX_MATCH_LEN;
    let mut nice_len = nice_match_length.min(max_len);
    mf.init(d);
    loop {
        let block_begin = in_next;
        let max_block_end = choose_max_block_end(in_next, in_end, SOFT_MAX_BLOCK_LENGTH);
        c.split = SplitStats::default();
        let mut sq = c.begin_sequences(seqs);
        let min_len = calculate_min_match_len(&d[in_next..max_block_end], max_search_depth);
        loop {
            adjust_max_and_nice_len(&mut max_len, &mut nice_len, in_end - in_next);
            let mut offset = 0;
            let length = mf.longest_match(
                d,
                in_next,
                min_len - 1,
                max_len,
                nice_len,
                max_search_depth,
                &mut offset,
            );
            if length >= min_len && (length > MIN_MATCH_LEN || offset <= 4096) {
                c.choose_match(length, offset, true, &mut sq);
                mf.skip_bytes(d, in_next + 1, in_end, length - 1);
                in_next += length as usize;
            } else {
                c.choose_literal(d[in_next], true, &mut sq);
                in_next += 1;
            }
            if !(in_next < max_block_end
                && sq.n < SEQ_STORE_LENGTH
                && !c.split.should_end_block(block_begin, in_next, in_end))
            {
                break;
            }
        }
        c.finish_block(
            os,
            &d[block_begin..in_next],
            &Items::Seqs(sq.end()),
            in_next == in_end,
        );
        if in_next == in_end || os.overflow {
            break;
        }
    }
}

/// `deflate_compress_lazy_generic` (levels 5-7 lazy, 8-9 lazy2).
#[allow(clippy::too_many_lines)]
fn compress_lazy<const LAZY2: bool>(
    c: &mut Common,
    seqs: &mut [Seq],
    mf: &mut impl Finder,
    d: &[u8],
    os: &mut OutStream,
    max_search_depth: u32,
    nice_match_length: u32,
) {
    let in_end = d.len();
    let mut in_next = 0;
    let mut max_len = MAX_MATCH_LEN;
    let mut nice_len = nice_match_length.min(max_len);
    mf.init(d);
    loop {
        let block_begin = in_next;
        let max_block_end = choose_max_block_end(in_next, in_end, SOFT_MAX_BLOCK_LENGTH);
        let mut next_recalc_min_len = in_next + (in_end - in_next).min(10000);
        c.split = SplitStats::default();
        let mut sq = c.begin_sequences(seqs);
        let mut min_len = calculate_min_match_len(&d[in_next..max_block_end], max_search_depth);
        loop {
            if in_next >= next_recalc_min_len {
                min_len = recalculate_min_match_len(&c.freqs, max_search_depth);
                next_recalc_min_len += (in_end - next_recalc_min_len).min(in_next - block_begin);
            }
            adjust_max_and_nice_len(&mut max_len, &mut nice_len, in_end - in_next);
            let mut cur_offset = 0;
            let mut cur_len = mf.longest_match(
                d,
                in_next,
                min_len - 1,
                max_len,
                nice_len,
                max_search_depth,
                &mut cur_offset,
            );
            if cur_len < min_len || (cur_len == MIN_MATCH_LEN && cur_offset > 8192) {
                c.choose_literal(d[in_next], true, &mut sq);
                in_next += 1;
            } else {
                in_next += 1;
                // have_cur_match:
                loop {
                    if cur_len >= nice_len {
                        c.choose_match(cur_len, cur_offset, true, &mut sq);
                        mf.skip_bytes(d, in_next, in_end, cur_len - 1);
                        in_next += cur_len as usize - 1;
                        break;
                    }
                    adjust_max_and_nice_len(&mut max_len, &mut nice_len, in_end - in_next);
                    let mut next_offset = 0;
                    let next_len = mf.longest_match(
                        d,
                        in_next,
                        cur_len - 1,
                        max_len,
                        nice_len,
                        max_search_depth >> 1,
                        &mut next_offset,
                    );
                    in_next += 1;
                    if next_len >= cur_len
                        && 4 * (next_len - cur_len) as i32
                            + (bsr32(cur_offset) - bsr32(next_offset))
                            > 2
                    {
                        c.choose_literal(d[in_next - 2], true, &mut sq);
                        cur_len = next_len;
                        cur_offset = next_offset;
                        continue;
                    }
                    if LAZY2 {
                        adjust_max_and_nice_len(&mut max_len, &mut nice_len, in_end - in_next);
                        let next_len = mf.longest_match(
                            d,
                            in_next,
                            cur_len - 1,
                            max_len,
                            nice_len,
                            max_search_depth >> 2,
                            &mut next_offset,
                        );
                        in_next += 1;
                        if next_len >= cur_len
                            && 4 * (next_len - cur_len) as i32
                                + (bsr32(cur_offset) - bsr32(next_offset))
                                > 6
                        {
                            c.choose_literal(d[in_next - 3], true, &mut sq);
                            c.choose_literal(d[in_next - 2], true, &mut sq);
                            cur_len = next_len;
                            cur_offset = next_offset;
                            continue;
                        }
                        c.choose_match(cur_len, cur_offset, true, &mut sq);
                        if cur_len > 3 {
                            mf.skip_bytes(d, in_next, in_end, cur_len - 3);
                            in_next += cur_len as usize - 3;
                        }
                    } else {
                        c.choose_match(cur_len, cur_offset, true, &mut sq);
                        mf.skip_bytes(d, in_next, in_end, cur_len - 2);
                        in_next += cur_len as usize - 2;
                    }
                    break;
                }
            }
            if !(in_next < max_block_end
                && sq.n < SEQ_STORE_LENGTH
                && !c.split.should_end_block(block_begin, in_next, in_end))
            {
                break;
            }
        }
        c.finish_block(
            os,
            &d[block_begin..in_next],
            &Items::Seqs(sq.end()),
            in_next == in_end,
        );
        if in_next == in_end || os.overflow {
            break;
        }
    }
}

/// The memory of `struct libdeflate_compressor`, one per thread and kept between calls: the C
/// allocates it for every BGZF block without clearing it, a safe port would write 700 KB of
/// zeros each time. Nothing read from it survives from an earlier call: each compressor starts
/// with the C's `init` of its match finder, frequencies and statistics, and the Huffman code
/// arrays are written whole before they are read. The parts are made when a level first needs
/// them.
struct Compressor {
    c: Common,
    /// `SEQ_STORE_LENGTH + 1` entries; level 1 uses the first `FAST_SEQ_STORE_LENGTH + 1`.
    seqs: Vec<Seq>,
    ht: Option<Box<Ht>>,
    hc: Option<Box<Hc>>,
    links: Option<Box<Links>>,
    near: Option<Box<nearopt::State>>,
}

impl Compressor {
    fn new() -> Self {
        Self {
            c: Common::new(),
            seqs: vec![Seq::default(); SEQ_STORE_LENGTH + 1],
            ht: None,
            hc: None,
            links: None,
            near: None,
        }
    }

    /// Level 1, with the match finder that suits the input; both give the same answers.
    fn compress_ht(&mut self, d: &[u8], os: &mut OutStream) {
        let Self {
            c, seqs, ht, links, ..
        } = self;
        if d.len() <= links::MAX_INPUT {
            let mf = &mut **links.get_or_insert_with(|| Box::new(Links::new()));
            compress_fastest(c, seqs, mf, d, os, 32);
        } else {
            let mf = &mut **ht.get_or_insert_with(|| Box::new(Ht::new()));
            compress_fastest(c, seqs, mf, d, os, 32);
        }
    }

    /// Levels 2 to 9, with the match finder that suits the input; both give the same answers.
    fn compress_hc(&mut self, d: &[u8], os: &mut OutStream, level: u32) {
        let Self {
            c, seqs, hc, links, ..
        } = self;
        if d.len() <= links::MAX_INPUT {
            let mf = &mut **links.get_or_insert_with(|| Box::new(Links::new()));
            compress_hc_with(c, seqs, mf, d, os, level);
        } else {
            let mf = &mut **hc.get_or_insert_with(|| Box::new(Hc::new()));
            compress_hc_with(c, seqs, mf, d, os, level);
        }
    }
}

/// The parameters of levels 2 to 9 (`libdeflate_alloc_compressor_ex`).
fn compress_hc_with(
    c: &mut Common,
    seqs: &mut [Seq],
    mf: &mut impl Finder,
    d: &[u8],
    os: &mut OutStream,
    level: u32,
) {
    match level {
        2 => compress_greedy(c, seqs, mf, d, os, 6, 10),
        3 => compress_greedy(c, seqs, mf, d, os, 12, 14),
        4 => compress_greedy(c, seqs, mf, d, os, 16, 30),
        5 => compress_lazy::<false>(c, seqs, mf, d, os, 16, 30),
        6 => compress_lazy::<false>(c, seqs, mf, d, os, 35, 65),
        7 => compress_lazy::<false>(c, seqs, mf, d, os, 100, 130),
        8 => compress_lazy::<true>(c, seqs, mf, d, os, 300, MAX_MATCH_LEN),
        _ => compress_lazy::<true>(c, seqs, mf, d, os, 600, MAX_MATCH_LEN),
    }
}

thread_local! {
    static COMPRESSOR: std::cell::RefCell<Option<Box<Compressor>>> =
        const { std::cell::RefCell::new(None) };
}

/// `libdeflate_alloc_compressor(level)`: `None` (C's NULL) for a level outside -1..=12;
/// -1 is 6.
#[derive(Debug, Clone, Copy)]
pub struct LibdeflateCompressor {
    level: u32,
}

impl LibdeflateCompressor {
    pub fn new(level: i32) -> Option<Self> {
        let level = if level == -1 { 6 } else { level };
        if !(0..=12).contains(&level) {
            return None;
        }
        Some(Self {
            level: level as u32,
        })
    }

    /// `libdeflate_get_compression_level`.
    pub fn level(&self) -> u32 {
        self.level
    }

    /// `libdeflate_deflate_compress`: the raw deflate stream, or `None` (C's 0) when it does
    /// not fit `room` bytes.
    pub fn deflate_compress(&self, input: &[u8], room: usize) -> Option<Vec<u8>> {
        let mut out = Vec::new();
        self.deflate_append(input, room, &mut out).then_some(out)
    }

    /// [`LibdeflateCompressor::deflate_compress`] behind what `out` holds already; false (and
    /// `out` as it was) when the stream does not fit `room` bytes.
    pub fn deflate_append(&self, input: &[u8], room: usize, out: &mut Vec<u8>) -> bool {
        let max_passthrough_size = if self.level == 0 {
            usize::MAX
        } else {
            55 - self.level as usize * 4
        };
        if input.len() <= max_passthrough_size {
            let z = compress_none(input, room);
            out.extend_from_slice(z.as_deref().unwrap_or_default());
            return z.is_some();
        }
        let begin = out.len();
        // D15: the buffer grows with the output, never past `room` (each block is checked
        // against the room before it is written); the hint is the stored-block bound.
        let hint = room.min(input.len() + 5 * input.len().div_ceil(MIN_BLOCK_LENGTH) + 8);
        out.reserve(hint + 8);
        let mut os = OutStream {
            out: std::mem::take(out),
            end: begin.saturating_add(room),
            bitbuf: 0,
            bitcount: 0,
            overflow: false,
        };
        COMPRESSOR.with_borrow_mut(|z| {
            let z = &mut **z.get_or_insert_with(|| Box::new(Compressor::new()));
            match self.level {
                1 => z.compress_ht(input, &mut os),
                l @ 2..=9 => z.compress_hc(input, &mut os, l),
                l => nearopt::compress(z, input, &mut os, &nearopt::Params::for_level(l)),
            }
        });
        if os.overflow {
            os.out.truncate(begin);
        } else if os.bitcount != 0 {
            os.out.push(os.bitbuf as u8);
        }
        debug_assert!(os.out.len() - begin <= room);
        *out = os.out;
        !os.overflow
    }

    /// `libdeflate_gzip_compress`: a gzip member (no name, MTIME 0, XFL 4 below level 2 and 2
    /// from level 8, OS 255), or `None` when it does not fit `room` bytes.
    pub fn gzip_compress(&self, input: &[u8], room: usize) -> Option<Vec<u8>> {
        if room <= GZIP_MIN_OVERHEAD {
            return None;
        }
        let xfl = if self.level < 2 {
            4
        } else if self.level >= 8 {
            2
        } else {
            0
        };
        let z = self.deflate_compress(input, room - GZIP_MIN_OVERHEAD)?;
        let mut out = Vec::with_capacity(z.len() + GZIP_MIN_OVERHEAD);
        out.extend_from_slice(&[0x1F, 0x8B, 8, 0, 0, 0, 0, 0, xfl, 0xFF]);
        out.extend_from_slice(&z);
        out.extend_from_slice(&crc32(0, input).to_le_bytes());
        out.extend_from_slice(&(input.len() as u32).to_le_bytes());
        Some(out)
    }
}

/// `libdeflate_alloc_compressor(level)` + `libdeflate_deflate_compress`: `None` for a bad
/// level (NULL compressor) or when the stream does not fit `room` (0).
pub fn deflate_compress(level: i32, input: &[u8], room: usize) -> Option<Vec<u8>> {
    LibdeflateCompressor::new(level)?.deflate_compress(input, room)
}

/// [`deflate_compress`] behind what `out` holds already; false, and `out` as it was, for `None`.
pub fn deflate_append(level: i32, input: &[u8], room: usize, out: &mut Vec<u8>) -> bool {
    LibdeflateCompressor::new(level).is_some_and(|c| c.deflate_append(input, room, out))
}

/// `libdeflate_alloc_compressor(level)` + `libdeflate_gzip_compress` (CRAM's gzip blocks).
pub fn gzip_compress(level: i32, input: &[u8], room: usize) -> Option<Vec<u8>> {
    LibdeflateCompressor::new(level)?.gzip_compress(input, room)
}

/// `libdeflate_crc32(crc, buf, len)`: the CRC-32 of `buf` continued from `crc` (every
/// variant of the C gives the same value).
pub fn crc32(crc: u32, buf: &[u8]) -> u32 {
    let mut h = crc32fast::Hasher::new_with_initial(crc);
    h.update(buf);
    h.finalize()
}

/// bgzf.c 594-597 (`bgzf_compress`): the libdeflate level for a BGZF level other than 0
/// (`level > 0 ? level : 6`, then `{0,1,2,3,5,6,7,8,10,12}` with 9 and above as 9).
pub fn bgzf_libdeflate_level(level: i32) -> i32 {
    const LVL_MAP: [i32; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
    let level = if level > 0 { level } else { 6 };
    LVL_MAP[level.min(9) as usize]
}

/// cram_io.c 864-871 (`libdeflate_deflate`): the libdeflate level for a CRAM gzip block
/// (`level > 0 ? level : 6`, `level *= 1.23` truncated, `+1` from 8, at most 12; `Z_RLE`
/// is level 1). `None` (refused, D4) where `level * 1.23` passes `INT_MAX`: the C converts
/// an out-of-range double to int there, which is undefined (CRAM accepts levels up to
/// `INT_MAX`, cram_io.c 5630).
pub fn cram_libdeflate_level(level: i32, z_rle: bool) -> Option<i32> {
    let level = if level > 0 { level } else { 6 };
    let p = f64::from(level) * 1.23;
    if p >= 2_147_483_648.0 {
        return None;
    }
    if z_rle {
        return Some(1);
    }
    let mut l = p as i32;
    l += i32::from(l >= 8);
    Some(l.min(12))
}

/// Deterministic inputs of many shapes (text, runs, noise, ACGT, qualities, BAM-like records,
/// a change of statistics for the block splitter, block-size edges), shared by the unit
/// tests and the bgzip differential of `opaqs-samtools` (which checks the pinned outputs of
/// the BGZF levels against the reference). Not part of the API.
#[doc(hidden)]
pub fn test_corpus() -> Vec<(&'static str, Vec<u8>)> {
    let mut s = 0x9E37_79B9_7F4A_7C15u64;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    let text: Vec<u8> =
        b"r001\t99\tchr1\t7\t30\t8M2I4M1D3M\t=\t37\t39\tTTAGATAAAGGATACTG\t*\tNM:i:1\n"
            .iter()
            .copied()
            .cycle()
            .take(5000)
            .collect();
    let acgt: Vec<u8> = (0..65280).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
    let mut q = 30i32;
    let qual: Vec<u8> = (0..65280)
        .map(|_| {
            q = (q + (rnd() % 7) as i32 - 3).clamp(2, 41);
            (q + 33) as u8
        })
        .collect();
    let mut bam = Vec::new();
    while bam.len() < 65000 {
        let l = 50 + (rnd() % 100) as usize;
        bam.extend_from_slice(&((32 + l) as u32).to_le_bytes());
        bam.extend_from_slice(&[0, 0, 0, 0]);
        bam.extend_from_slice(&((rnd() % 100_000) as u32).to_le_bytes());
        bam.extend_from_slice(&[12, 60, 0x48, 0x12, 1, 0, 99, 0]);
        bam.extend_from_slice(&(l as u32).to_le_bytes());
        bam.extend_from_slice(b"read_name");
        bam.push(0);
        for _ in 0..l / 2 {
            bam.push(
                [
                    0x11, 0x12, 0x14, 0x18, 0x21, 0x22, 0x24, 0x28, 0x41, 0x44, 0x88,
                ][(rnd() % 11) as usize],
            );
        }
        for _ in 0..l {
            bam.push((20 + rnd() % 21) as u8);
        }
    }
    let noise: Vec<u8> = (0..65280).map(|_| rnd() as u8).collect();
    let mut shift = text.repeat(4);
    shift.extend((0..12000).map(|_| b"ACGT"[(rnd() % 4) as usize]));
    shift.extend((0..9000).map(|_| (rnd() % 256) as u8));
    shift.extend_from_slice(&text[..4000]);
    let mut big = Vec::new();
    while big.len() < 700_000 {
        let k = rnd() % 4;
        let n = 2000 + (rnd() % 60_000) as usize;
        for _ in 0..n {
            big.push(match k {
                0 => b"ACGTN"[(rnd() % 5) as usize],
                1 => (33 + rnd() % 10) as u8,
                2 => text[big.len() % text.len()],
                _ => rnd() as u8,
            });
        }
    }
    // a 65-byte match close by and a 70-byte one farther back: level 6 (nice length 65)
    // stops at the near one, a longer nice length would go on to the far one
    let s: Vec<u8> = (0..70).map(|_| rnd() as u8).collect();
    let mut nice65 = s.clone();
    nice65.extend((0..16).map(|_| rnd() as u8));
    nice65.extend_from_slice(&s[..65]);
    nice65.push(s[65] ^ 0x55);
    nice65.extend((0..16).map(|_| rnd() as u8));
    nice65.extend_from_slice(&s);
    nice65.extend((0..16).map(|_| rnd() as u8));
    // 400 random bytes below 144 (the static code beats a dynamic one and a stored block)
    // with 3-byte repeats 300 back: they pay under the static code, not under the first
    // dynamic costs (the static try of levels 11 and 12)
    let mut static3: Vec<u8> = (0..400).map(|_| (rnd() % 144) as u8).collect();
    for p in (320..400).step_by(20) {
        static3.copy_within(p - 300..p - 297, p);
    }
    vec![
        ("empty", Vec::new()),
        ("one", vec![b'A']),
        ("short", b"hello, hello, hello world\n".to_vec()),
        ("pass7", b"ACGTACG".to_vec()),
        ("pass8", b"ACGTACGT".to_vec()),
        ("pass56", text[..56].to_vec()),
        ("run", vec![b'N'; 65280]),
        ("run300k", vec![0; 300_001]),
        ("text", text.clone()),
        ("text5000x14", text.repeat(14)[..65280].to_vec()),
        ("acgt", acgt),
        ("qual", qual),
        ("bam", bam),
        ("noise", noise),
        ("shift", shift),
        ("big", big),
        // all distinct, 144 literals of 8 static bits and 29 or 30 of 9: static and stored
        // cost meet at 30 (see `stored_and_static_costs_meet_to_the_bit`)
        ("tie29", (0..=172).collect()),
        ("tie30", (0..=173).collect()),
        ("nice65", nice65),
        ("static3", static3),
    ]
}
