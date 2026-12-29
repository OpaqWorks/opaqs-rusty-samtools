//! `deflate_compress_near_optimal` (levels 10-12) of libdeflate 1.26 with its cost model:
//! the binary-tree match finder fills a match cache per block, `deflate_find_min_cost_path`
//! walks it backwards, and `deflate_optimize_and_flush_block` repeats that with costs from
//! the previous pass, against an all-literals and (levels 11-12, short blocks) a static-code
//! alternative.
//!
//! The C's fixed arrays become vectors sized from the input: the match cache grows as C
//! fills it (it stops at `MATCH_CACHE_LENGTH` entries plus one position, as in C), and the
//! node array holds `min(MAX_BLOCK_LENGTH, input + 258) + 1` nodes, every index the C can
//! touch for this input (ledger D15).

use super::costs::DEFAULT_LITLEN_COSTS;
use super::mf::{Bt, LzMatch, REQUIRED_NBYTES, WINDOW_SIZE};
use super::{
    Common, Compressor, END_OF_BLOCK, EXTRA_LENGTH_BITS, EXTRA_OFFSET_BITS, EXTRA_PRECODE_BITS,
    FIRST_LEN_SYM, Items, LENGTH_SLOT, MAX_MATCH_LEN, MIN_BLOCK_LENGTH, MIN_MATCH_LEN,
    NUM_LITERALS, NUM_LITLEN_SYMS, NUM_OBSERVATION_TYPES, OFFSET_SLOT_BASE, OutStream,
    SOFT_MAX_BLOCK_LENGTH, Seq, SplitStats, calculate_min_match_len, choose_max_block_end,
    choose_min_match_len, make_huffman_codes,
};

pub(super) const OPTIMUM_OFFSET_SHIFT: u32 = 9;
pub(super) const OPTIMUM_LEN_MASK: u32 = (1 << OPTIMUM_OFFSET_SHIFT) - 1;
const BIT_COST: u32 = 16;
const LITERAL_NOSTAT_BITS: u32 = 13;
const LENGTH_NOSTAT_BITS: u32 = 13;
const OFFSET_NOSTAT_BITS: u32 = 10;
const MATCH_CACHE_LENGTH: usize = SOFT_MAX_BLOCK_LENGTH * 5;
/// `MAX_BLOCK_LENGTH`.
const MAX_BLOCK_LENGTH: usize = {
    let a = SOFT_MAX_BLOCK_LENGTH + MIN_BLOCK_LENGTH - 1;
    let b = SOFT_MAX_BLOCK_LENGTH + 1 + MAX_MATCH_LEN as usize;
    if a > b { a } else { b }
};

/// `struct deflate_optimum_node`.
#[derive(Clone, Copy, Default)]
pub(super) struct Node {
    pub cost_to_end: u32,
    pub item: u32,
}

/// `struct deflate_costs` (in 1/16 bit).
#[derive(Clone, Copy)]
struct Costs {
    literal: [u32; NUM_LITERALS],
    length: [u32; MAX_MATCH_LEN as usize + 1],
    offset_slot: [u32; 32],
}

/// The level parameters of `libdeflate_alloc_compressor_ex` 3981-4011.
pub(super) struct Params {
    max_search_depth: u32,
    nice_match_length: u32,
    max_optim_passes: u32,
    min_improvement_to_continue: u32,
    min_bits_to_use_nonfinal_path: u32,
    max_len_to_optimize_static_block: u32,
}

impl Params {
    pub(super) fn for_level(level: u32) -> Self {
        match level {
            10 => Self {
                max_search_depth: 35,
                nice_match_length: 75,
                max_optim_passes: 2,
                min_improvement_to_continue: 32,
                min_bits_to_use_nonfinal_path: 32,
                max_len_to_optimize_static_block: 0,
            },
            11 => Self {
                max_search_depth: 100,
                nice_match_length: 150,
                max_optim_passes: 4,
                min_improvement_to_continue: 16,
                min_bits_to_use_nonfinal_path: 16,
                max_len_to_optimize_static_block: 1000,
            },
            _ => Self {
                max_search_depth: 300,
                nice_match_length: MAX_MATCH_LEN,
                max_optim_passes: 10,
                min_improvement_to_continue: 1,
                min_bits_to_use_nonfinal_path: 1,
                max_len_to_optimize_static_block: 10000,
            },
        }
    }
}

/// `c->p.n`, kept between calls like the rest of the compressor.
pub(super) struct State {
    bt: Bt,
    cache: Vec<LzMatch>,
    /// The nodes the C can touch and `NODE_WINDOW` more, so that every position of a block has
    /// a whole window of nodes behind it.
    nodes: Vec<Node>,
    /// The last node of the C's array for this input.
    last_node: usize,
    costs: Costs,
    costs_saved: Costs,
    offset_slot_full: Box<[u8; 1 << 16]>,
    prev_observations: [u32; NUM_OBSERVATION_TYPES],
    prev_num_observations: u32,
    new_match_len_freqs: [u32; MAX_MATCH_LEN as usize + 1],
    match_len_freqs: [u32; MAX_MATCH_LEN as usize + 1],
}

/// A node and the 258 a match from it can lead to.
const NODE_WINDOW: usize = MAX_MATCH_LEN as usize + 1;

impl State {
    fn new() -> Self {
        // deflate_init_offset_slot_full (one entry for every u16, offsets end at 32768)
        let mut offset_slot_full: Box<[u8; 1 << 16]> = vec![0u8; 1 << 16]
            .into_boxed_slice()
            .try_into()
            .expect("65536 entries");
        for (slot, &base) in OFFSET_SLOT_BASE.iter().enumerate() {
            let end = base + (1 << EXTRA_OFFSET_BITS[slot]);
            offset_slot_full[base as usize..end as usize].fill(slot as u8);
        }
        let zero_costs = Costs {
            literal: [0; NUM_LITERALS],
            length: [0; MAX_MATCH_LEN as usize + 1],
            offset_slot: [0; 32],
        };
        Self {
            bt: Bt::new(),
            cache: Vec::new(),
            nodes: Vec::new(),
            last_node: 0,
            costs: zero_costs,
            costs_saved: zero_costs,
            offset_slot_full,
            prev_observations: [0; NUM_OBSERVATION_TYPES],
            prev_num_observations: 0,
            new_match_len_freqs: [0; MAX_MATCH_LEN as usize + 1],
            match_len_freqs: [0; MAX_MATCH_LEN as usize + 1],
        }
    }

    /// The state a call starts with, for the input `d`.
    fn start(&mut self, d: &[u8]) {
        self.bt.init(d);
        self.cache.clear();
        self.last_node = MAX_BLOCK_LENGTH.min(d.len() + MAX_MATCH_LEN as usize);
        if self.nodes.len() < self.last_node + NODE_WINDOW {
            self.nodes
                .resize(self.last_node + NODE_WINDOW, Node::default());
        }
        self.prev_observations = [0; NUM_OBSERVATION_TYPES];
        self.prev_num_observations = 0;
    }

    /// `deflate_near_optimal_init_stats`.
    fn init_stats(&mut self, split: &mut SplitStats) {
        *split = SplitStats::default();
        self.new_match_len_freqs.fill(0);
        self.match_len_freqs.fill(0);
    }

    /// `deflate_near_optimal_merge_stats`.
    fn merge_stats(&mut self, split: &mut SplitStats) {
        split.merge_new_observations();
        for i in 0..self.match_len_freqs.len() {
            self.match_len_freqs[i] =
                self.match_len_freqs[i].wrapping_add(self.new_match_len_freqs[i]);
            self.new_match_len_freqs[i] = 0;
        }
    }

    /// `deflate_near_optimal_save_stats`.
    fn save_stats(&mut self, split: &SplitStats) {
        self.prev_observations = split.observations;
        self.prev_num_observations = split.num_observations;
    }

    /// `deflate_near_optimal_clear_old_stats`.
    fn clear_old_stats(&mut self, split: &mut SplitStats) {
        split.observations = [0; NUM_OBSERVATION_TYPES];
        split.num_observations = 0;
        self.match_len_freqs.fill(0);
    }

    /// `deflate_set_costs_from_codes` (`lens` as `struct deflate_lens`).
    fn set_costs_from_codes(&mut self, lens: &[u8]) {
        for (cost, &l) in self.costs.literal.iter_mut().zip(&lens[..NUM_LITERALS]) {
            let bits = if l != 0 {
                u32::from(l)
            } else {
                LITERAL_NOSTAT_BITS
            };
            *cost = bits * BIT_COST;
        }
        for (i, &slot) in LENGTH_SLOT.iter().enumerate().skip(MIN_MATCH_LEN as usize) {
            let slot = slot as usize;
            let sym = FIRST_LEN_SYM + slot;
            let mut bits = if lens[sym] != 0 {
                u32::from(lens[sym])
            } else {
                LENGTH_NOSTAT_BITS
            };
            bits += EXTRA_LENGTH_BITS[slot];
            self.costs.length[i] = bits * BIT_COST;
        }
        for i in 0..OFFSET_SLOT_BASE.len() {
            let l = lens[NUM_LITLEN_SYMS + i];
            let mut bits = if l != 0 {
                u32::from(l)
            } else {
                OFFSET_NOSTAT_BITS
            };
            bits += EXTRA_OFFSET_BITS[i];
            self.costs.offset_slot[i] = bits * BIT_COST;
        }
    }

    /// `deflate_set_default_costs`.
    fn set_default_costs(&mut self, lit_cost: u32, len_sym_cost: u32) {
        self.costs.literal = [lit_cost; NUM_LITERALS];
        for i in MIN_MATCH_LEN..=MAX_MATCH_LEN {
            self.costs.length[i as usize] = default_length_cost(i, len_sym_cost);
        }
        for i in 0..OFFSET_SLOT_BASE.len() {
            self.costs.offset_slot[i] = default_offset_slot_cost(i);
        }
    }

    /// `deflate_adjust_costs_impl`.
    fn adjust_costs_impl(&mut self, lit_cost: u32, len_sym_cost: u32, change_amount: u32) {
        for c in &mut self.costs.literal {
            adjust_cost(c, lit_cost, change_amount);
        }
        for i in MIN_MATCH_LEN..=MAX_MATCH_LEN {
            adjust_cost(
                &mut self.costs.length[i as usize],
                default_length_cost(i, len_sym_cost),
                change_amount,
            );
        }
        for i in 0..OFFSET_SLOT_BASE.len() {
            adjust_cost(
                &mut self.costs.offset_slot[i],
                default_offset_slot_cost(i),
                change_amount,
            );
        }
    }

    /// `deflate_adjust_costs`: how far to move towards the defaults, by how much the block
    /// statistics changed.
    fn adjust_costs(&mut self, split: &SplitStats, lit_cost: u32, len_sym_cost: u32) {
        let mut total_delta = 0u64;
        for i in 0..NUM_OBSERVATION_TYPES {
            let prev = u64::from(self.prev_observations[i]) * u64::from(split.num_observations);
            let cur = u64::from(split.observations[i]) * u64::from(self.prev_num_observations);
            total_delta += prev.abs_diff(cur);
        }
        let cutoff =
            (u64::from(self.prev_num_observations) * u64::from(split.num_observations) * 200) / 512;
        if total_delta > 3 * cutoff {
            self.set_default_costs(lit_cost, len_sym_cost);
        } else if 4 * total_delta > 9 * cutoff {
            self.adjust_costs_impl(lit_cost, len_sym_cost, 3);
        } else if 2 * total_delta > 3 * cutoff {
            self.adjust_costs_impl(lit_cost, len_sym_cost, 2);
        } else if 2 * total_delta > cutoff {
            self.adjust_costs_impl(lit_cost, len_sym_cost, 1);
        } else {
            self.adjust_costs_impl(lit_cost, len_sym_cost, 0);
        }
    }
}

/// `deflate_default_length_cost`.
fn default_length_cost(len: u32, len_sym_cost: u32) -> u32 {
    len_sym_cost + EXTRA_LENGTH_BITS[LENGTH_SLOT[len as usize] as usize] * BIT_COST
}

/// `deflate_default_offset_slot_cost`: 4.907 bits for the symbol plus the extra bits.
fn default_offset_slot_cost(slot: usize) -> u32 {
    4 * BIT_COST + (907 * BIT_COST) / 1000 + EXTRA_OFFSET_BITS[slot] * BIT_COST
}

/// `deflate_adjust_cost`.
#[allow(clippy::manual_midpoint)] // the C's `(a + b) / 2`; costs are far from overflow
fn adjust_cost(cost: &mut u32, default_cost: u32, change_amount: u32) {
    *cost = match change_amount {
        0 => (default_cost + 3 * *cost) / 4,
        1 => (default_cost + *cost) / 2,
        2 => (5 * default_cost + 3 * *cost) / 8,
        _ => (3 * default_cost + *cost) / 4,
    };
}

/// `deflate_choose_default_litlen_costs` (also leaves the literal counts of the block in
/// `c.freqs`, as C does).
fn choose_default_litlen_costs(
    c: &mut Common,
    n: &State,
    prm: &Params,
    block: &[u8],
) -> (u32, u32) {
    let mut num_used_literals = 0u32;
    let mut literal_freq = block.len() as u32;
    let mut match_freq = 0u32;
    c.freqs.litlen[..NUM_LITERALS].fill(0);
    let cutoff = literal_freq >> 11;
    for &b in block {
        c.freqs.litlen[b as usize] += 1;
    }
    for &f in &c.freqs.litlen[..NUM_LITERALS] {
        if f > cutoff {
            num_used_literals += 1;
        }
    }
    if num_used_literals == 0 {
        num_used_literals = 1;
    }
    let mut i = choose_min_match_len(num_used_literals, prm.max_search_depth);
    while (i as usize) < n.match_len_freqs.len() {
        match_freq = match_freq.wrapping_add(n.match_len_freqs[i as usize]);
        literal_freq = literal_freq.wrapping_sub(i.wrapping_mul(n.match_len_freqs[i as usize]));
        i += 1;
    }
    if (literal_freq as i32) < 0 {
        literal_freq = 0;
    }
    let k = if match_freq > literal_freq {
        2
    } else {
        usize::from(match_freq.wrapping_mul(4) > literal_freq)
    };
    let (tab, len_sym_cost) = &DEFAULT_LITLEN_COSTS[k];
    (u32::from(tab[num_used_literals as usize]), *len_sym_cost)
}

/// `deflate_tally_item_list`.
fn tally_item_list(c: &mut Common, n: &State, block_length: usize) {
    let mut i = 0;
    while i != block_length {
        let length = n.nodes[i].item & OPTIMUM_LEN_MASK;
        let offset = n.nodes[i].item >> OPTIMUM_OFFSET_SHIFT;
        if length == 1 {
            c.freqs.litlen[offset as usize] += 1;
        } else {
            c.freqs.litlen[FIRST_LEN_SYM + LENGTH_SLOT[length as usize] as usize] += 1;
            c.freqs.offset[n.offset_slot_full[offset as usize] as usize] += 1;
        }
        i += length as usize;
    }
    c.freqs.litlen[END_OF_BLOCK] += 1;
}

/// `deflate_choose_all_literals`.
fn choose_all_literals(c: &mut Common, block: &[u8]) {
    c.reset_freqs();
    for &b in block {
        c.freqs.litlen[b as usize] += 1;
    }
    c.freqs.litlen[END_OF_BLOCK] += 1;
    make_huffman_codes(&c.freqs, &mut c.codes);
}

/// `deflate_compute_true_cost`: the block's size in bits with its dynamic code, without the
/// 3 header bits.
fn compute_true_cost(c: &mut Common) -> u32 {
    c.precompute_huffman_header();
    let nl = c.pre.num_litlen_syms;
    c.codes.lens[nl..NUM_LITLEN_SYMS].fill(0);
    let mut cost: u32 = 5 + 5 + 4 + 3 * c.pre.num_explicit_lens as u32;
    for ((&f, &l), &extra) in c.pre.freqs.iter().zip(&c.pre.lens).zip(&EXTRA_PRECODE_BITS) {
        cost = cost.wrapping_add(f.wrapping_mul(u32::from(l) + extra));
    }
    let lens = &c.codes.lens;
    for (&f, &l) in c.freqs.litlen.iter().zip(lens.iter()).take(FIRST_LEN_SYM) {
        cost = cost.wrapping_add(f.wrapping_mul(u32::from(l)));
    }
    for sym in FIRST_LEN_SYM..FIRST_LEN_SYM + EXTRA_LENGTH_BITS.len() {
        cost = cost.wrapping_add(
            c.freqs.litlen[sym]
                .wrapping_mul(u32::from(lens[sym]) + EXTRA_LENGTH_BITS[sym - FIRST_LEN_SYM]),
        );
    }
    for sym in 0..EXTRA_OFFSET_BITS.len() {
        cost = cost.wrapping_add(
            c.freqs.offset[sym]
                .wrapping_mul(u32::from(lens[NUM_LITLEN_SYMS + sym]) + EXTRA_OFFSET_BITS[sym]),
        );
    }
    cost
}

/// `deflate_find_min_cost_path`: the cheapest items from the end of the block back, with
/// the cache entries that end at `cache_end`; then the codes for that path.
fn find_min_cost_path(c: &mut Common, n: &mut State, block_length: usize, cache_end: usize) {
    let mut cache_ptr = cache_end;
    n.nodes[block_length].cost_to_end = 0;
    for cur in (0..block_length).rev() {
        // cur_node and the nodes its matches can lead to
        let nodes: &mut [Node; NODE_WINDOW] = (&mut n.nodes[cur..cur + NODE_WINDOW])
            .try_into()
            .expect("a window of nodes");
        cache_ptr -= 1;
        let LzMatch {
            length: num_matches,
            offset: literal,
        } = n.cache[cache_ptr];
        let mut best =
            n.costs.literal[(literal & 0xFF) as usize].wrapping_add(nodes[1].cost_to_end);
        let mut item = (u32::from(literal) << OPTIMUM_OFFSET_SHIFT) | 1;
        if num_matches != 0 {
            let first = cache_ptr - num_matches as usize;
            // The first match has length 3 or more and each next one is longer.
            let mut len = MIN_MATCH_LEN as usize;
            for m in &n.cache[first..cache_ptr] {
                let slot = n.offset_slot_full[m.offset as usize];
                let offset_cost = n.costs.offset_slot[(slot & 31) as usize];
                let end = (m.length as usize).min(MAX_MATCH_LEN as usize);
                while len <= end {
                    let cost_to_end = offset_cost
                        .wrapping_add(n.costs.length[len])
                        .wrapping_add(nodes[len].cost_to_end);
                    if cost_to_end < best {
                        best = cost_to_end;
                        item = len as u32 | (u32::from(m.offset) << OPTIMUM_OFFSET_SHIFT);
                    }
                    len += 1;
                }
            }
            cache_ptr = first;
        }
        nodes[0] = Node {
            cost_to_end: best,
            item,
        };
    }
    c.reset_freqs();
    tally_item_list(c, n, block_length);
    make_huffman_codes(&c.freqs, &mut c.codes);
}

/// `deflate_optimize_and_flush_block`.
#[allow(clippy::too_many_arguments)]
fn optimize_and_flush_block(
    c: &mut Common,
    n: &mut State,
    prm: &Params,
    os: &mut OutStream,
    block: &[u8],
    cache_end: usize,
    is_first_block: bool,
    is_final_block: bool,
    used_only_literals: &mut bool,
) {
    let block_length = block.len();
    let mut num_passes_remaining = prm.max_optim_passes;
    let mut best_true_cost = u32::MAX;
    let mut true_cost;
    let mut static_cost = u32::MAX;
    choose_all_literals(c, block);
    let only_lits_cost = compute_true_cost(c);
    let last = (block_length - 1 + MAX_MATCH_LEN as usize).min(n.last_node);
    for node in &mut n.nodes[block_length..=last] {
        node.cost_to_end = 0x8000_0000;
    }
    if block_length <= prm.max_len_to_optimize_static_block as usize {
        n.costs_saved = n.costs;
        let sl = c.static_codes.lens;
        n.set_costs_from_codes(&sl);
        find_min_cost_path(c, n, block_length, cache_end);
        static_cost = n.nodes[0].cost_to_end / BIT_COST + 7;
        n.costs = n.costs_saved;
    }
    // deflate_set_initial_costs
    let (lit_cost, len_sym_cost) = choose_default_litlen_costs(c, n, prm, block);
    if is_first_block {
        n.set_default_costs(lit_cost, len_sym_cost);
    } else {
        n.adjust_costs(&c.split, lit_cost, len_sym_cost);
    }
    loop {
        find_min_cost_path(c, n, block_length, cache_end);
        true_cost = compute_true_cost(c);
        if true_cost.wrapping_add(prm.min_improvement_to_continue) > best_true_cost {
            break;
        }
        best_true_cost = true_cost;
        n.costs_saved = n.costs;
        let l = c.codes.lens;
        n.set_costs_from_codes(&l);
        num_passes_remaining -= 1;
        if num_passes_remaining == 0 {
            break;
        }
    }
    *used_only_literals = false;
    let only = [Seq {
        litrunlen_and_length: block_length as u32,
        offset: 0,
        offset_slot: 0,
    }];
    let mut use_only = false;
    if only_lits_cost.min(static_cost) < best_true_cost {
        if only_lits_cost < static_cost {
            choose_all_literals(c, block);
            let l = c.codes.lens;
            n.set_costs_from_codes(&l);
            use_only = true;
            *used_only_literals = true;
        } else {
            let sl = c.static_codes.lens;
            n.set_costs_from_codes(&sl);
            find_min_cost_path(c, n, block_length, cache_end);
        }
    } else if true_cost >= best_true_cost.wrapping_add(prm.min_bits_to_use_nonfinal_path) {
        n.costs = n.costs_saved;
        find_min_cost_path(c, n, block_length, cache_end);
        let l = c.codes.lens;
        n.set_costs_from_codes(&l);
    }
    let items = if use_only {
        Items::Seqs(&only)
    } else {
        Items::Nodes(&n.nodes, &n.offset_slot_full[..])
    };
    c.flush_block(os, block, &items, is_final_block);
}

/// `deflate_compress_near_optimal`.
#[allow(clippy::too_many_lines)]
pub(super) fn compress(z: &mut Compressor, d: &[u8], os: &mut OutStream, prm: &Params) {
    let Compressor { c, near, .. } = z;
    let n = &mut **near.get_or_insert_with(|| Box::new(State::new()));
    n.start(d);
    let in_end = d.len();
    let depth = prm.max_search_depth;
    let mut in_next = 0;
    let mut in_block_begin = 0;
    let mut in_next_slide = in_end.min(WINDOW_SIZE);
    let mut max_len = MAX_MATCH_LEN;
    let mut nice_len = prm.nice_match_length.min(max_len);
    let mut prev_block_used_only_literals = false;
    n.init_stats(&mut c.split);
    loop {
        let in_max_block_end = choose_max_block_end(in_block_begin, in_end, SOFT_MAX_BLOCK_LENGTH);
        let mut prev_end_block_check = None;
        let mut change_detected = false;
        let mut next_observation = in_next;
        let min_len = if prev_block_used_only_literals {
            MAX_MATCH_LEN + 1
        } else {
            calculate_min_match_len(&d[in_block_begin..in_max_block_end], depth)
        };
        loop {
            let remaining = in_end - in_next;
            if in_next == in_next_slide {
                n.bt.slide(d, in_next);
                in_next_slide = in_next + remaining.min(WINDOW_SIZE);
            }
            let matches = n.cache.len();
            let mut best_len = 0;
            super::adjust_max_and_nice_len(&mut max_len, &mut nice_len, remaining);
            if max_len >= REQUIRED_NBYTES {
                n.bt.advance_one_byte::<true>(in_next, max_len, nice_len, depth, &mut n.cache);
                if n.cache.len() > matches {
                    best_len = u32::from(n.cache[n.cache.len() - 1].length);
                }
            }
            if in_next >= next_observation {
                if best_len >= min_len {
                    c.split.observe_match(best_len);
                    next_observation = in_next + best_len as usize;
                    n.new_match_len_freqs[best_len as usize] += 1;
                } else {
                    c.split.observe_literal(d[in_next]);
                    next_observation = in_next + 1;
                }
            }
            let count = (n.cache.len() - matches) as u16;
            n.cache.push(LzMatch {
                length: count,
                offset: u16::from(d[in_next]),
            });
            in_next += 1;
            if best_len >= MIN_MATCH_LEN && best_len >= nice_len {
                best_len -= 1;
                loop {
                    let remaining = in_end - in_next;
                    if in_next == in_next_slide {
                        n.bt.slide(d, in_next);
                        in_next_slide = in_next + remaining.min(WINDOW_SIZE);
                    }
                    super::adjust_max_and_nice_len(&mut max_len, &mut nice_len, remaining);
                    if max_len >= REQUIRED_NBYTES {
                        n.bt.advance_one_byte::<false>(
                            in_next,
                            nice_len,
                            nice_len,
                            depth,
                            &mut n.cache,
                        );
                    }
                    n.cache.push(LzMatch {
                        length: 0,
                        offset: u16::from(d[in_next]),
                    });
                    in_next += 1;
                    best_len -= 1;
                    if best_len == 0 {
                        break;
                    }
                }
            }
            if in_next >= in_max_block_end {
                break;
            }
            if n.cache.len() >= MATCH_CACHE_LENGTH {
                break;
            }
            if !c.split.ready(in_block_begin, in_next, in_end) {
                continue;
            }
            if c.split
                .do_end_block_check((in_next - in_block_begin) as u32)
            {
                change_detected = true;
                break;
            }
            n.merge_stats(&mut c.split);
            prev_end_block_check = Some(in_next);
        }
        if let (true, Some(in_block_end)) = (change_detected, prev_end_block_check) {
            // End the block at the last check that saw no change and keep the cache
            // entries of the bytes after it for the next block.
            let is_first = in_block_begin == 0;
            let orig = n.cache.len();
            let mut cp = orig;
            let mut num_bytes_to_rewind = in_next - in_block_end;
            loop {
                cp -= 1;
                cp -= n.cache[cp].length as usize;
                num_bytes_to_rewind -= 1;
                if num_bytes_to_rewind == 0 {
                    break;
                }
            }
            optimize_and_flush_block(
                c,
                n,
                prm,
                os,
                &d[in_block_begin..in_block_end],
                cp,
                is_first,
                false,
                &mut prev_block_used_only_literals,
            );
            n.cache.drain(..cp);
            n.save_stats(&c.split);
            n.clear_old_stats(&mut c.split);
            in_block_begin = in_block_end;
        } else {
            let is_first = in_block_begin == 0;
            let is_final = in_next == in_end;
            n.merge_stats(&mut c.split);
            let cache_end = n.cache.len();
            optimize_and_flush_block(
                c,
                n,
                prm,
                os,
                &d[in_block_begin..in_next],
                cache_end,
                is_first,
                is_final,
                &mut prev_block_used_only_literals,
            );
            n.cache.clear();
            n.save_stats(&c.split);
            n.init_stats(&mut c.split);
            in_block_begin = in_next;
        }
        if in_next == in_end || os.overflow {
            break;
        }
    }
}
