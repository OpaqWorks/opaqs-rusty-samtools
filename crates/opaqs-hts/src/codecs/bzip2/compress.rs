//! bzip2 1.0.8 compression, byte for byte: `bzlib.c` (`BZ2_bzBuffToBuffCompress`,
//! `BZ2_bzCompress` with `BZ_FINISH`, `handle_compress`, `copy_input_until_stop`,
//! `ADD_CHAR_TO_BLOCK`, `add_pair_to_block`, `flush_RL`), `compress.c` (`BZ2_compressBlock`,
//! the bit writer, `generateMTFValues`, `sendMTFValues`), `blocksort.c` (`BZ2_blockSort`:
//! `mainSort` under its work budget, the switch to `fallbackSort`) and `huffman.c`
//! (`BZ2_hbMakeCodeLengths`, `BZ2_hbAssignCodes`), as the reference samtools links them
//! (mingw-w64-bzip2 1.0.8-4).
//!
//! `BZ2_bzBuffToBuffCompress` makes one `BZ2_bzCompress(BZ_FINISH)` call with all the input
//! and all the room. The output bytes do not depend on the room (the stream is built in
//! `arr2` and copied out), so the port builds the stream and compares its length with the
//! room: longer is `BZ_OUTBUFF_FULL` (`BZ_FINISH_OK`, bzlib.c 1280), except that an empty
//! input with no room at all makes no progress and is `BZ_SEQUENCE_ERROR` (bzlib.c 457).
//! The work stops at the first block past the room, as C stops copying.
//!
//! The C keeps the block, the sort pointers, the MTF values and the output in two shared
//! arrays (`arr1`, `arr2`, bzlib.c 176-201); the port gives each its own vector. Every read
//! the C makes of those arrays is of memory written for the same block (see the Phase 7c-2
//! notes in `PORT_PLAN.md`), so no outcome depends on the sharing. Allocations come from the
//! block size, which is bounded by the level (ledger D15). The `AssertH` checks (C prints
//! "internal error" and exits) are kept and refused as [`Bz2Error::Undefined`] (ledger D4);
//! none is reachable.

use super::{Bz2Error, bz2_crc_update};

const BZ_N_RADIX: i32 = 2;
const BZ_N_QSORT: i32 = 12;
const BZ_N_SHELL: i32 = 18;
const BZ_N_OVERSHOOT: i32 = BZ_N_RADIX + BZ_N_QSORT + BZ_N_SHELL + 2;
const BZ_N_GROUPS: usize = 6;
const BZ_G_SIZE: i32 = 50;
const BZ_N_ITERS: i32 = 4;
const BZ_MAX_ALPHA_SIZE: usize = 258;
const BZ_MAX_SELECTORS: i32 = 2 + 900_000 / BZ_G_SIZE;
const BZ_RUNA: u16 = 0;
const BZ_RUNB: u16 = 1;
/// compress.c 235-236.
const BZ_LESSER_ICOST: u8 = 0;
const BZ_GREATER_ICOST: u8 = 15;
/// blocksort.c 747-748.
const SETMASK: u32 = 1 << 21;
const CLEARMASK: u32 = !SETMASK;
const MAIN_QSORT_SMALL_THRESH: i32 = 20;
const MAIN_QSORT_DEPTH_THRESH: i32 = BZ_N_RADIX + BZ_N_QSORT;
const MAIN_QSORT_STACK_SIZE: usize = 100;
const FALLBACK_QSORT_SMALL_THRESH: i32 = 10;
const FALLBACK_QSORT_STACK_SIZE: usize = 100;
/// Knuth's increments (blocksort.c 480-482).
const INCS: [i32; 14] = [
    1, 4, 13, 40, 121, 364, 1093, 3280, 9841, 29524, 88573, 265_720, 797_161, 2_391_484,
];
/// `mainSort` is used from this block size up (blocksort.c 1044).
const MAIN_SORT_MIN: i32 = 10_000;

const fn internal(what: &'static str) -> Bz2Error {
    Bz2Error::Undefined(what)
}

/// `BZ2_bzBuffToBuffCompress(dest, &room, input, len, block_size_100k, 0, work_factor)`
/// (bzlib.c 1247-1295): the stream, or the code C returns instead of `BZ_OK`.
/// `work_factor` 0 means 30. Verbosity is 0 (both htslib callers pass 0; it only prints).
///
/// # Errors
/// [`Bz2Error::Param`] for a level outside 1-9 or a work factor outside 0-250;
/// [`Bz2Error::OutbuffFull`] when the stream is longer than `room`;
/// [`Bz2Error::Sequence`] for an empty input with `room == 0`; [`Bz2Error::Undefined`]
/// for an input C cannot be given (over 4 GiB) or a failed internal check (unreachable).
pub fn bz2_compress(
    input: &[u8],
    block_size_100k: i32,
    work_factor: i32,
    room: usize,
) -> Result<Vec<u8>, Bz2Error> {
    run(input, block_size_100k, work_factor, room, false, false).map(|s| s.out)
}

/// What the bzip2 1.0.8 tool writes for `bzip2 -z -c -<level>` (bzip2.c `compressStream`:
/// `BZ2_bzWrite` with `BZ_RUN` on 5000-byte reads, then `BZ_FINISH` with no input; work
/// factor 30). It equals [`bz2_compress`] with any room, except when the input ends with
/// the block full (`nblock >= nblockMAX` after the last byte): `BZ_RUN` then compresses the
/// full block (bzlib.c 390-392) and `BZ_FINISH` writes the pending run as a block of its
/// own, where one `BZ_FINISH` flushes the run into the full block (384-388). For the
/// differential tests against the tool.
///
/// # Errors
/// As [`bz2_compress`] (never `OutbuffFull`).
pub fn bz2_compress_like_tool(input: &[u8], block_size_100k: i32) -> Result<Vec<u8>, Bz2Error> {
    run(input, block_size_100k, 30, usize::MAX, true, false).map(|s| s.out)
}

/// The room cram_io.c 1527 gives a BZIP2 block: `unsigned int comp_size = in_size*1.01 +
/// 600` (double arithmetic, truncated). `None` where the double does not fit an unsigned
/// int, which is undefined in C.
pub fn bz2_cram_room(in_size: usize) -> Option<u32> {
    let d = in_size as f64 * 1.01 + 600.0;
    (d < 4_294_967_296.0).then_some(d as u32)
}

/// The CRAM BZIP2 block compressor (cram_io.c 1525-1540): `BZ2_bzBuffToBuffCompress(comp,
/// &comp_size, in, in_size, level, 0, 30)` into [`bz2_cram_room`] bytes. Any error is C's
/// NULL (the block is not written with bzip2).
///
/// # Errors
/// As [`bz2_compress`]; a room C cannot compute is [`Bz2Error::Undefined`].
pub fn bz2_compress_cram(input: &[u8], level: i32) -> Result<Vec<u8>, Bz2Error> {
    let room = bz2_cram_room(input.len()).ok_or(internal(
        "cram_io.c: in_size*1.01+600 does not fit an unsigned int",
    ))?;
    bz2_compress(input, level, 30, room as usize)
}

/// What one compression did, for the tests: blocks written, blocks sorted by
/// `fallbackSort` after `mainSort` ran out of budget, and whether the input ended with the
/// block full (where the tool writes otherwise, see [`bz2_compress_like_tool`]).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) struct Stats {
    pub blocks: u32,
    pub budget_fallbacks: u32,
    pub end_full: bool,
}

/// The compressor with its counters (tests). It sorts as C does, budget and all.
#[cfg(test)]
pub(crate) fn bz2_compress_stats(
    input: &[u8],
    level: i32,
    work_factor: i32,
    tool: bool,
) -> Result<(Vec<u8>, Stats), Bz2Error> {
    run(input, level, work_factor, usize::MAX, tool, true).map(|s| (s.out, s.stats))
}

/// `EState`, the parts the one-shot call uses.
struct EState {
    block_size_100k: i32,
    work_factor: i32,
    nblock_max: i32,
    /// `block[0 .. nblock]`, after the first run-length stage.
    block: Vec<u8>,
    in_use: [bool; 256],
    block_crc: u32,
    combined_crc: u32,
    block_no: i32,
    state_in_ch: u32,
    state_in_len: i32,
    bs_buff: u32,
    bs_live: i32,
    /// Everything written so far (`zbits` of every block, in order).
    out: Vec<u8>,
    stats: Stats,
    /// Every block is sorted as C does it ([`block_sort`]).
    plain: bool,
}

/// `BZ2_bzCompressInit` + `BZ2_bzCompress(BZ_FINISH)` (+ the tool's `BZ_RUN` with `tool`).
fn run(
    input: &[u8],
    block_size_100k: i32,
    work_factor: i32,
    room: usize,
    tool: bool,
    plain: bool,
) -> Result<EState, Bz2Error> {
    // bzlib.c 1259-1266 and 159-164
    if !(1..=9).contains(&block_size_100k) || !(0..=250).contains(&work_factor) {
        return Err(Bz2Error::Param);
    }
    if u32::try_from(input.len()).is_err() {
        return Err(internal(
            "input over 4 GiB: C's sourceLen is an unsigned int",
        ));
    }
    let mut s = EState {
        block_size_100k,
        work_factor: if work_factor == 0 { 30 } else { work_factor },
        nblock_max: 100_000 * block_size_100k - 19,
        block: Vec::new(),
        in_use: [false; 256],
        block_crc: 0,
        combined_crc: 0,
        block_no: 0,
        state_in_ch: 256,
        state_in_len: 0,
        bs_buff: 0,
        bs_live: 0,
        out: Vec::new(),
        stats: Stats::default(),
        plain,
    };
    s.prepare_new_block();
    let mut pos = 0;
    // handle_compress (bzlib.c 361-403) in BZ_M_FINISHING, avail_in_expect == avail_in
    loop {
        // copy_input_until_stop (289-329)
        while (s.block.len() as i32) < s.nblock_max && pos < input.len() {
            s.add_char_to_block(u32::from(input[pos]));
            pos += 1;
        }
        if pos == input.len() {
            s.stats.end_full = s.block.len() as i32 >= s.nblock_max;
            if tool && s.stats.end_full {
                // BZ_RUN: block full with no input left (390-392); BZ_FINISH then finds the
                // run pending (372-374) and makes a new block of it
                s.compress_block(false)?;
                s.prepare_new_block();
            }
            s.flush_rl();
            s.compress_block(true)?;
            break;
        }
        s.compress_block(false)?;
        if s.out.len() > room {
            // the room ran out in this block: BZ_FINISH_OK (457-459), BZ_OUTBUFF_FULL
            return Err(Bz2Error::OutbuffFull);
        }
        s.prepare_new_block();
    }
    if s.out.len() > room {
        // no input taken and nothing copied out is "no progress" (457)
        return Err(if input.is_empty() && room == 0 {
            Bz2Error::Sequence
        } else {
            Bz2Error::OutbuffFull
        });
    }
    Ok(s)
}

impl EState {
    /// `prepare_new_block` (bzlib.c 117-126).
    fn prepare_new_block(&mut self) {
        self.block.clear();
        self.block_crc = 0xffff_ffff;
        self.in_use = [false; 256];
        self.block_no += 1;
    }

    /// `add_pair_to_block` (215-247): the pending run, as 1-3 bytes or 4 and a count.
    fn add_pair_to_block(&mut self) {
        let ch = self.state_in_ch as u8;
        for _ in 0..self.state_in_len {
            self.block_crc = bz2_crc_update(self.block_crc, ch);
        }
        self.in_use[self.state_in_ch as usize] = true;
        match self.state_in_len {
            1 => self.block.push(ch),
            2 => self.block.extend_from_slice(&[ch, ch]),
            3 => self.block.extend_from_slice(&[ch, ch, ch]),
            _ => {
                // state_in_len is 4..=255 here (ADD_CHAR_TO_BLOCK caps it)
                let extra = (self.state_in_len - 4) as u8;
                self.in_use[usize::from(extra)] = true;
                self.block.extend_from_slice(&[ch, ch, ch, ch, extra]);
            }
        }
    }

    /// `flush_RL` (252-256) with `init_RL` (131-135).
    fn flush_rl(&mut self) {
        if self.state_in_ch < 256 {
            self.add_pair_to_block();
        }
        self.state_in_ch = 256;
        self.state_in_len = 0;
    }

    /// `ADD_CHAR_TO_BLOCK` (260-284).
    fn add_char_to_block(&mut self, zchh: u32) {
        if zchh != self.state_in_ch && self.state_in_len == 1 {
            let ch = self.state_in_ch as u8;
            self.block_crc = bz2_crc_update(self.block_crc, ch);
            self.in_use[self.state_in_ch as usize] = true;
            self.block.push(ch);
            self.state_in_ch = zchh;
        } else if zchh != self.state_in_ch || self.state_in_len == 255 {
            if self.state_in_ch < 256 {
                self.add_pair_to_block();
            }
            self.state_in_ch = zchh;
            self.state_in_len = 1;
        } else {
            self.state_in_len += 1;
        }
    }

    /// `bsW` (compress.c 58-78): `bsNEEDW` then the `n` low bits of `v`.
    fn bs_w(&mut self, n: i32, v: u32) {
        while self.bs_live >= 8 {
            self.out.push((self.bs_buff >> 24) as u8);
            self.bs_buff <<= 8;
            self.bs_live -= 8;
        }
        self.bs_buff |= v << (32 - self.bs_live - n);
        self.bs_live += n;
    }

    /// `bsPutUInt32` (83-89).
    fn bs_put_u32(&mut self, u: u32) {
        self.bs_w(8, (u >> 24) & 0xff);
        self.bs_w(8, (u >> 16) & 0xff);
        self.bs_w(8, (u >> 8) & 0xff);
        self.bs_w(8, u & 0xff);
    }

    /// `bsPutUChar` (94-97), several in a row.
    fn bs_put_bytes(&mut self, b: &[u8]) {
        for &c in b {
            self.bs_w(8, u32::from(c));
        }
    }

    /// `BZ2_compressBlock` (602-667).
    fn compress_block(&mut self, is_last_block: bool) -> Result<(), Bz2Error> {
        let mut sorted = None;
        if !self.block.is_empty() {
            self.block_crc = !self.block_crc;
            self.combined_crc = self.combined_crc.rotate_left(1);
            self.combined_crc ^= self.block_crc;
            let (ptr, orig_ptr, fell_back) =
                block_sort(&mut self.block, self.work_factor, self.plain)?;
            self.stats.budget_fallbacks += u32::from(fell_back);
            sorted = Some((ptr, orig_ptr));
        }
        if self.block_no == 1 {
            // BZ2_bsInitWrite and the stream header
            self.bs_live = 0;
            self.bs_buff = 0;
            self.bs_put_bytes(b"BZh");
            self.bs_w(8, 0x30 + self.block_size_100k as u32);
        }
        if let Some((ptr, orig_ptr)) = sorted {
            self.stats.blocks += 1;
            self.bs_put_bytes(&[0x31, 0x41, 0x59, 0x26, 0x53, 0x59]);
            self.bs_put_u32(self.block_crc);
            // never randomised
            self.bs_w(1, 0);
            self.bs_w(24, orig_ptr as u32);
            let mtf = generate_mtf_values(&ptr, &self.block, &self.in_use);
            drop(ptr);
            self.send_mtf_values(&mtf)?;
        }
        if is_last_block {
            self.bs_put_bytes(&[0x17, 0x72, 0x45, 0x38, 0x50, 0x90]);
            self.bs_put_u32(self.combined_crc);
            // bsFinishWrite (46-54)
            while self.bs_live > 0 {
                self.out.push((self.bs_buff >> 24) as u8);
                self.bs_buff <<= 8;
                self.bs_live -= 8;
            }
        }
        Ok(())
    }

    /// `sendMTFValues` (compress.c 238-598). The `nGroups == 6` fast tracks (358-386,
    /// 410-427, 554-580) are not ported: their packed 16-bit sums are at most 50 * 17, so
    /// they give the slow paths' values.
    fn send_mtf_values(&mut self, m: &Mtf) -> Result<(), Bz2Error> {
        let mtfv = &m.mtfv;
        let n_mtf = mtfv.len() as i32;
        let alpha_size = m.n_in_use + 2;
        let asz = alpha_size as usize;
        let mut len = [[BZ_GREATER_ICOST; BZ_MAX_ALPHA_SIZE]; BZ_N_GROUPS];
        let mut code = [[0i32; BZ_MAX_ALPHA_SIZE]; BZ_N_GROUPS];
        let mut rfreq = [[0i32; BZ_MAX_ALPHA_SIZE]; BZ_N_GROUPS];

        if n_mtf <= 0 {
            return Err(internal("bzip2 internal error 3001 (C exits)"));
        }
        let n_groups: i32 = if n_mtf < 200 {
            2
        } else if n_mtf < 600 {
            3
        } else if n_mtf < 1200 {
            4
        } else if n_mtf < 2400 {
            5
        } else {
            6
        };
        let ng = n_groups as usize;

        // the initial coding tables (280-317)
        {
            let mut n_part = n_groups;
            let mut rem_f = n_mtf;
            let mut gs: i32 = 0;
            while n_part > 0 {
                let t_freq = rem_f / n_part;
                let mut ge = gs - 1;
                let mut a_freq = 0;
                while a_freq < t_freq && ge < alpha_size - 1 {
                    ge += 1;
                    a_freq += m.freq[ge as usize];
                }
                if ge > gs && n_part != n_groups && n_part != 1 && (n_groups - n_part) % 2 == 1 {
                    a_freq -= m.freq[ge as usize];
                    ge -= 1;
                }
                for v in 0..alpha_size {
                    len[(n_part - 1) as usize][v as usize] = if v >= gs && v <= ge {
                        BZ_LESSER_ICOST
                    } else {
                        BZ_GREATER_ICOST
                    };
                }
                n_part -= 1;
                gs = ge + 1;
                rem_f -= a_freq;
            }
        }

        // BZ_N_ITERS passes to improve the tables (322-452)
        let mut selector = vec![0u8; ((n_mtf + BZ_G_SIZE - 1) / BZ_G_SIZE) as usize];
        let mut n_selectors: i32 = 0;
        for _iter in 0..BZ_N_ITERS {
            for row in rfreq.iter_mut().take(ng) {
                row[..asz].fill(0);
            }
            // the lengths of a symbol in all tables as the 16-bit parts of one number: the sum
            // over a group (50 of at most 20) stays within each
            let mut all_len = [0u128; BZ_MAX_ALPHA_SIZE];
            for (v, all) in all_len.iter_mut().enumerate().take(asz) {
                for (t, l) in len.iter().enumerate().take(ng) {
                    *all |= u128::from(l[v]) << (16 * t);
                }
            }
            n_selectors = 0;
            let mut gs: i32 = 0;
            loop {
                if gs >= n_mtf {
                    break;
                }
                let ge = (gs + BZ_G_SIZE - 1).min(n_mtf - 1);
                let sum = mtfv[gs as usize..=ge as usize]
                    .iter()
                    .fold(0u128, |s, &icv| s + all_len[usize::from(icv)]);
                let cost: [u16; BZ_N_GROUPS] = std::array::from_fn(|t| (sum >> (16 * t)) as u16);
                let mut bc: i32 = 999_999_999;
                let mut bt: i32 = -1;
                for t in 0..ng {
                    if i32::from(cost[t]) < bc {
                        bc = i32::from(cost[t]);
                        bt = t as i32;
                    }
                }
                let Some(sel) = selector.get_mut(n_selectors as usize) else {
                    return Err(internal("bzip2 internal error 3003 (C exits)"));
                };
                *sel = bt as u8;
                n_selectors += 1;
                for &icv in &mtfv[gs as usize..=ge as usize] {
                    rfreq[bt as usize][usize::from(icv)] += 1;
                }
                gs = ge + 1;
            }
            // maxLen 17 since bzip2 1.0.3 (447-451)
            for t in 0..ng {
                hb_make_code_lengths(&mut len[t], &rfreq[t], alpha_size, 17)?;
            }
        }
        // C: `AssertH( nSelectors < 32768 && nSelectors <= BZ_MAX_SELECTORS, 3003 )`;
        // BZ_MAX_SELECTORS (18002) is below 32768, so the second test covers both.
        if n_selectors > BZ_MAX_SELECTORS {
            return Err(internal("bzip2 internal error 3003 (C exits)"));
        }

        // MTF values for the selectors (462-478)
        let mut selector_mtf = vec![0u8; n_selectors as usize];
        {
            let mut pos = [0u8, 1, 2, 3, 4, 5];
            for (i, &ll_i) in selector.iter().enumerate().take(n_selectors as usize) {
                let mut j = 0usize;
                let mut tmp = pos[j];
                while ll_i != tmp {
                    j += 1;
                    std::mem::swap(&mut tmp, &mut pos[j]);
                }
                pos[0] = tmp;
                selector_mtf[i] = j as u8;
            }
        }

        // the codes (481-492)
        for t in 0..ng {
            let mut min_len = 32;
            let mut max_len = 0;
            for &l in &len[t][..asz] {
                let l = i32::from(l);
                if l > max_len {
                    max_len = l;
                }
                if l < min_len {
                    min_len = l;
                }
            }
            if max_len > 17 {
                return Err(internal("bzip2 internal error 3004 (C exits)"));
            }
            if min_len < 1 {
                return Err(internal("bzip2 internal error 3005 (C exits)"));
            }
            hb_assign_codes(&mut code[t], &len[t], min_len, max_len, alpha_size);
        }

        // the mapping table (495-515)
        let mut in_use16 = [false; 16];
        for (i, u) in in_use16.iter_mut().enumerate() {
            *u = self.in_use[i * 16..i * 16 + 16].iter().any(|&b| b);
        }
        for &u in &in_use16 {
            self.bs_w(1, u32::from(u));
        }
        for (i, &u) in in_use16.iter().enumerate() {
            if u {
                for j in 0..16 {
                    let b = self.in_use[i * 16 + j];
                    self.bs_w(1, u32::from(b));
                }
            }
        }

        // the selectors (518-524)
        self.bs_w(3, n_groups as u32);
        self.bs_w(15, n_selectors as u32);
        for &sm in &selector_mtf {
            for _ in 0..sm {
                self.bs_w(1, 1);
            }
            self.bs_w(1, 0);
        }

        // the coding tables (529-539)
        for row in len.iter().take(ng) {
            let mut curr = i32::from(row[0]);
            self.bs_w(5, curr as u32);
            for &l in &row[..asz] {
                let l = i32::from(l);
                while curr < l {
                    self.bs_w(2, 2);
                    curr += 1;
                }
                while curr > l {
                    self.bs_w(2, 3);
                    curr -= 1;
                }
                self.bs_w(1, 0);
            }
        }

        // the block data (545-594)
        let mut sel_ctr = 0usize;
        let mut gs: i32 = 0;
        loop {
            if gs >= n_mtf {
                break;
            }
            let ge = (gs + BZ_G_SIZE - 1).min(n_mtf - 1);
            let sel = usize::from(selector[sel_ctr]);
            if sel >= ng {
                return Err(internal("bzip2 internal error 3006 (C exits)"));
            }
            let (len, code) = (&len[sel], &code[sel]);
            // `bsW` of each, with more bits kept between two writes
            let mut live = self.bs_live as u32;
            let mut bits = u64::from(self.bs_buff) >> (32 - live);
            for &v in &mtfv[gs as usize..=ge as usize] {
                let v = usize::from(v);
                // at most 31 and 20 bits
                bits = (bits << len[v]) | u64::from(code[v] as u32);
                live += u32::from(len[v]);
                if live >= 32 {
                    live -= 32;
                    let word = (bits >> live) as u32;
                    self.out.extend_from_slice(&word.to_be_bytes());
                }
            }
            self.bs_buff = ((bits << 32) >> live) as u32;
            self.bs_live = live as i32;
            gs = ge + 1;
            sel_ctr += 1;
        }
        if sel_ctr != n_selectors as usize {
            return Err(internal("bzip2 internal error 3007 (C exits)"));
        }
        Ok(())
    }
}

/// The MTF/RLE2 output of `generateMTFValues`.
struct Mtf {
    n_in_use: i32,
    freq: [i32; BZ_MAX_ALPHA_SIZE],
    /// `mtfv[0 .. nMTF]`, EOB last.
    mtfv: Vec<u16>,
}

/// `makeMaps_e` and `generateMTFValues` (compress.c 106-231).
fn generate_mtf_values(ptr: &[u32], block: &[u8], in_use: &[bool; 256]) -> Mtf {
    let nblock = block.len() as i32;
    let mut unseq_to_seq = [0u8; 256];
    let mut n_in_use: i32 = 0;
    for (i, &u) in in_use.iter().enumerate() {
        if u {
            unseq_to_seq[i] = n_in_use as u8;
            n_in_use += 1;
        }
    }
    let eob = n_in_use + 1;
    let mut mtf_freq = [0i32; BZ_MAX_ALPHA_SIZE];
    let mut mtfv: Vec<u16> = Vec::with_capacity(block.len() + 1);
    let mut z_pend: i32 = 0;
    let mut yy = [0u8; 256];
    for (i, y) in yy.iter_mut().enumerate().take(n_in_use as usize) {
        *y = i as u8;
    }
    // the RUNA/RUNB digits of zPend (174-188, 212-226)
    let flush = |z_pend: &mut i32, mtfv: &mut Vec<u16>, mtf_freq: &mut [i32; BZ_MAX_ALPHA_SIZE]| {
        *z_pend -= 1;
        loop {
            let sym = if *z_pend & 1 != 0 { BZ_RUNB } else { BZ_RUNA };
            mtfv.push(sym);
            mtf_freq[usize::from(sym)] += 1;
            if *z_pend < 2 {
                break;
            }
            *z_pend = (*z_pend - 2) / 2;
        }
        *z_pend = 0;
    };
    // the last column in pieces: its bytes come from all over the block, and are fetched side
    // by side this way
    let mut column = [0u8; 64];
    let bytes = ptr.chunks(column.len()).flat_map(|ptr| {
        for (c, &p) in column.iter_mut().zip(ptr) {
            let mut j = p.wrapping_sub(1) as i32;
            if j < 0 {
                j += nblock;
            }
            *c = unseq_to_seq[usize::from(block[j as usize])];
        }
        column.into_iter().take(ptr.len())
    });
    for ll_i in bytes {
        if yy[0] == ll_i {
            z_pend += 1;
        } else {
            if z_pend > 0 {
                flush(&mut z_pend, &mut mtfv, &mut mtf_freq);
            }
            let mut rtmp = yy[1];
            yy[1] = yy[0];
            let mut ryy_j = 1usize;
            while ll_i != rtmp {
                ryy_j += 1;
                std::mem::swap(&mut rtmp, &mut yy[ryy_j]);
            }
            yy[0] = rtmp;
            mtfv.push(ryy_j as u16 + 1);
            mtf_freq[ryy_j + 1] += 1;
        }
    }
    if z_pend > 0 {
        flush(&mut z_pend, &mut mtfv, &mut mtf_freq);
    }
    mtfv.push(eob as u16);
    mtf_freq[eob as usize] += 1;
    Mtf {
        n_in_use,
        freq: mtf_freq,
        mtfv,
    }
}

/// `BZ2_hbMakeCodeLengths` (huffman.c 63-148), with its `WEIGHTOF`/`DEPTHOF` tie-break.
fn hb_make_code_lengths(
    len: &mut [u8; BZ_MAX_ALPHA_SIZE],
    freq: &[i32; BZ_MAX_ALPHA_SIZE],
    alpha_size: i32,
    max_len: i32,
) -> Result<(), Bz2Error> {
    let mut heap = [0i32; BZ_MAX_ALPHA_SIZE + 2];
    let mut weight = [0i32; BZ_MAX_ALPHA_SIZE * 2];
    let mut parent = [0i32; BZ_MAX_ALPHA_SIZE * 2];
    let a = alpha_size as usize;
    for i in 0..a {
        weight[i + 1] = (if freq[i] == 0 { 1 } else { freq[i] }) << 8;
    }
    // ADDWEIGHTS (29-31), in C's unsigned arithmetic
    let add_weights = |w1: i32, w2: i32| -> i32 {
        let (w1, w2) = (w1 as u32, w2 as u32);
        let depth = 1 + (w1 & 0xff).max(w2 & 0xff);
        ((w1 & 0xffff_ff00).wrapping_add(w2 & 0xffff_ff00) | depth) as i32
    };
    loop {
        let mut n_nodes = alpha_size;
        let mut n_heap: i32 = 0;
        heap[0] = 0;
        weight[0] = 0;
        parent[0] = -2;
        for i in 1..=alpha_size {
            parent[i as usize] = -1;
            n_heap += 1;
            heap[n_heap as usize] = i;
            upheap(&mut heap, &weight, n_heap);
        }
        if n_heap >= (BZ_MAX_ALPHA_SIZE + 2) as i32 {
            return Err(internal("bzip2 internal error 2001 (C exits)"));
        }
        while n_heap > 1 {
            let n1 = heap[1];
            heap[1] = heap[n_heap as usize];
            n_heap -= 1;
            downheap(&mut heap, &weight, n_heap, 1);
            let n2 = heap[1];
            heap[1] = heap[n_heap as usize];
            n_heap -= 1;
            downheap(&mut heap, &weight, n_heap, 1);
            n_nodes += 1;
            parent[n1 as usize] = n_nodes;
            parent[n2 as usize] = n_nodes;
            weight[n_nodes as usize] = add_weights(weight[n1 as usize], weight[n2 as usize]);
            parent[n_nodes as usize] = -1;
            n_heap += 1;
            heap[n_heap as usize] = n_nodes;
            upheap(&mut heap, &weight, n_heap);
        }
        if n_nodes >= (BZ_MAX_ALPHA_SIZE * 2) as i32 {
            return Err(internal("bzip2 internal error 2002 (C exits)"));
        }
        let mut too_long = false;
        for i in 1..=a {
            let mut j: i32 = 0;
            let mut k = i;
            while parent[k] >= 0 {
                k = parent[k] as usize;
                j += 1;
            }
            len[i - 1] = j as u8;
            if j > max_len {
                too_long = true;
            }
        }
        if !too_long {
            return Ok(());
        }
        // scale the counts down and build again (142-146)
        for w in &mut weight[1..=a] {
            let j = 1 + (*w >> 8) / 2;
            *w = j << 8;
        }
    }
}

/// `UPHEAP` (huffman.c 33-42).
fn upheap(heap: &mut [i32], weight: &[i32], z: i32) {
    let mut zz = z as usize;
    let tmp = heap[zz];
    while weight[tmp as usize] < weight[heap[zz >> 1] as usize] {
        heap[zz] = heap[zz >> 1];
        zz >>= 1;
    }
    heap[zz] = tmp;
}

/// `DOWNHEAP` (huffman.c 44-59).
fn downheap(heap: &mut [i32], weight: &[i32], n_heap: i32, z: i32) {
    let mut zz = z;
    let tmp = heap[zz as usize];
    loop {
        let mut yy = zz << 1;
        if yy > n_heap {
            break;
        }
        if yy < n_heap
            && weight[heap[yy as usize + 1] as usize] < weight[heap[yy as usize] as usize]
        {
            yy += 1;
        }
        if weight[tmp as usize] < weight[heap[yy as usize] as usize] {
            break;
        }
        heap[zz as usize] = heap[yy as usize];
        zz = yy;
    }
    heap[zz as usize] = tmp;
}

/// `BZ2_hbAssignCodes` (huffman.c 152-166).
fn hb_assign_codes(
    code: &mut [i32; BZ_MAX_ALPHA_SIZE],
    length: &[u8; BZ_MAX_ALPHA_SIZE],
    min_len: i32,
    max_len: i32,
    alpha_size: i32,
) {
    let mut vec: i32 = 0;
    for n in min_len..=max_len {
        for i in 0..alpha_size as usize {
            if i32::from(length[i]) == n {
                code[i] = vec;
                vec += 1;
            }
        }
        vec <<= 1;
    }
}

#[cfg(test)]
#[path = "tests_compress.rs"]
mod tests;

// ---------------------------------------------------------------- blocksort.c

/// `BZ2_blockSort` (blocksort.c 1031-1089): the sorted order, `origPtr`, and whether
/// `mainSort` ran out of budget.
///
/// The rotations of a block that does not consist of copies of a part of itself all differ:
/// there is one order, whatever sorts them. Such a block is sorted by [`sort_by_keys`] within
/// `mainSort` unless `plain`. For the others the order of the copies is that of C's steps,
/// and they are taken as C takes them.
fn block_sort(
    block: &mut Vec<u8>,
    work_factor: i32,
    plain: bool,
) -> Result<(Vec<u32>, i32, bool), Bz2Error> {
    let nblock = block.len() as i32;
    let mut keys = (!plain && !repeats(block)).then(Vec::new);
    let mut ptr = vec![0u32; block.len()];
    let mut fell_back = false;
    if nblock < MAIN_SORT_MIN {
        fallback_sort(&mut ptr, block, nblock)?;
    } else {
        let wfact = work_factor.clamp(1, 100);
        let budget_init = nblock * ((wfact - 1) / 3);
        // C's Int32 budget, counted wide so that a wrap would show (refused below)
        let mut budget = i64::from(budget_init);
        // block[nblock .. nblock + BZ_N_OVERSHOOT] and the quadrant beside it
        block.resize(block.len() + BZ_N_OVERSHOOT as usize, 0);
        let mut quadrant = vec![0u16; block.len()];
        let mut ftab = vec![0u32; 65537];
        let r = main_sort(
            &mut ptr,
            block,
            &mut quadrant,
            &mut ftab,
            nblock,
            &mut budget,
            keys.as_mut(),
        );
        block.truncate(nblock as usize);
        r?;
        if budget < i64::from(i32::MIN) {
            return Err(internal("blocksort.c: the Int32 work budget wraps"));
        }
        if budget < 0 {
            fell_back = true;
            fallback_sort(&mut ptr, block, nblock)?;
        }
    }
    let orig_ptr = ptr
        .iter()
        .position(|&p| p == 0)
        .ok_or(internal("bzip2 internal error 1003 (C exits)"))?;
    Ok((ptr, orig_ptr as i32, fell_back))
}

#[inline]
fn set_bh(bhtab: &mut [u32], zz: i32) {
    bhtab[(zz >> 5) as usize] |= 1u32 << (zz & 31);
}

#[inline]
fn clear_bh(bhtab: &mut [u32], zz: i32) {
    bhtab[(zz >> 5) as usize] &= !(1u32 << (zz & 31));
}

#[inline]
fn isset_bh(bhtab: &[u32], zz: i32) -> bool {
    bhtab[(zz >> 5) as usize] & (1u32 << (zz & 31)) != 0
}

#[inline]
fn word_bh(bhtab: &[u32], zz: i32) -> u32 {
    bhtab[(zz >> 5) as usize]
}

#[inline]
fn unaligned_bh(zz: i32) -> bool {
    zz & 0x1f != 0
}

/// `fallbackSort` (blocksort.c 211-329). C sorts with `eclass` on top of the block and
/// rebuilds the block from `ftabCopy` at the end (322-328); the port keeps the block and
/// gives `eclass` its own array (the rebuild gives back the same bytes).
fn fallback_sort(fmap: &mut [u32], block: &[u8], nblock: i32) -> Result<(), Bz2Error> {
    let mut ftab = [0i32; 257];
    for &b in block {
        ftab[usize::from(b)] += 1;
    }
    for i in 1..257 {
        ftab[i] += ftab[i - 1];
    }
    for (i, &b) in block.iter().enumerate() {
        let j = usize::from(b);
        let k = ftab[j] - 1;
        ftab[j] = k;
        fmap[k as usize] = i as u32;
    }
    // the sentinel bits reach word (nblock + 63) >> 5, one past nBhtab - 1
    let n_bhtab = 2 + (nblock / 32) as usize;
    let mut bhtab = vec![0u32; n_bhtab + 1];
    for &f in &ftab[..256] {
        set_bh(&mut bhtab, f);
    }
    for i in 0..32 {
        set_bh(&mut bhtab, nblock + 2 * i);
        clear_bh(&mut bhtab, nblock + 2 * i + 1);
    }
    let mut eclass = vec![0u32; block.len()];

    let mut h: i32 = 1;
    loop {
        let mut j: i32 = 0;
        for i in 0..nblock {
            if isset_bh(&bhtab, i) {
                j = i;
            }
            let mut k = fmap[i as usize] as i32 - h;
            if k < 0 {
                k += nblock;
            }
            eclass[k as usize] = j as u32;
        }

        let mut n_not_done: i32 = 0;
        let mut r: i32 = -1;
        loop {
            // the next non-singleton bucket
            let mut k = r + 1;
            while isset_bh(&bhtab, k) && unaligned_bh(k) {
                k += 1;
            }
            if isset_bh(&bhtab, k) {
                while word_bh(&bhtab, k) == 0xffff_ffff {
                    k += 32;
                }
                while isset_bh(&bhtab, k) {
                    k += 1;
                }
            }
            let l = k - 1;
            if l >= nblock {
                break;
            }
            while !isset_bh(&bhtab, k) && unaligned_bh(k) {
                k += 1;
            }
            if !isset_bh(&bhtab, k) {
                while word_bh(&bhtab, k) == 0 {
                    k += 32;
                }
                while !isset_bh(&bhtab, k) {
                    k += 1;
                }
            }
            r = k - 1;
            if r >= nblock {
                break;
            }
            // [l, r] is the bucket
            if r > l {
                n_not_done += r - l + 1;
                fallback_qsort3(fmap, &eclass, l, r)?;
                let mut cc: i32 = -1;
                for i in l..=r {
                    let cc1 = eclass[fmap[i as usize] as usize] as i32;
                    if cc != cc1 {
                        set_bh(&mut bhtab, i);
                        cc = cc1;
                    }
                }
            }
        }
        h *= 2;
        if h > nblock || n_not_done == 0 {
            break;
        }
    }
    Ok(())
}

/// `fallbackSimpleSort` (blocksort.c 32-59).
fn fallback_simple_sort(fmap: &mut [u32], eclass: &[u32], lo: i32, hi: i32) {
    if lo == hi {
        return;
    }
    if hi - lo > 3 {
        let mut i = hi - 4;
        while i >= lo {
            let tmp = fmap[i as usize];
            let ec_tmp = eclass[tmp as usize];
            let mut j = i + 4;
            while j <= hi && ec_tmp > eclass[fmap[j as usize] as usize] {
                fmap[(j - 4) as usize] = fmap[j as usize];
                j += 4;
            }
            fmap[(j - 4) as usize] = tmp;
            i -= 1;
        }
    }
    let mut i = hi - 1;
    while i >= lo {
        let tmp = fmap[i as usize];
        let ec_tmp = eclass[tmp as usize];
        let mut j = i + 1;
        while j <= hi && ec_tmp > eclass[fmap[j as usize] as usize] {
            fmap[(j - 1) as usize] = fmap[j as usize];
            j += 1;
        }
        fmap[(j - 1) as usize] = tmp;
        i -= 1;
    }
}

/// `fvswap` / `mvswap`: swap `n` entries from `p1` and `p2`.
fn vswap(a: &mut [u32], p1: i32, p2: i32, n: i32) {
    for t in 0..n {
        a.swap((p1 + t) as usize, (p2 + t) as usize);
    }
}

/// `fallbackQSort3` (blocksort.c 92-180), with its own pseudo-random pivot choice.
fn fallback_qsort3(
    fmap: &mut [u32],
    eclass: &[u32],
    lo_st: i32,
    hi_st: i32,
) -> Result<(), Bz2Error> {
    let mut r: u32 = 0;
    let mut stack_lo = [0i32; FALLBACK_QSORT_STACK_SIZE];
    let mut stack_hi = [0i32; FALLBACK_QSORT_STACK_SIZE];
    let mut sp = 0usize;
    stack_lo[sp] = lo_st;
    stack_hi[sp] = hi_st;
    sp += 1;
    let ec = |fmap: &[u32], i: i32| eclass[fmap[i as usize] as usize];
    while sp > 0 {
        if sp >= FALLBACK_QSORT_STACK_SIZE - 1 {
            return Err(internal("bzip2 internal error 1004 (C exits)"));
        }
        sp -= 1;
        let (lo, hi) = (stack_lo[sp], stack_hi[sp]);
        if hi - lo < FALLBACK_QSORT_SMALL_THRESH {
            fallback_simple_sort(fmap, eclass, lo, hi);
            continue;
        }
        r = ((r * 7621) + 1) % 32768;
        let med = match r % 3 {
            0 => ec(fmap, lo),
            1 => ec(fmap, (lo + hi) >> 1),
            _ => ec(fmap, hi),
        };
        let (mut un_lo, mut lt_lo) = (lo, lo);
        let (mut un_hi, mut gt_hi) = (hi, hi);
        loop {
            loop {
                if un_lo > un_hi {
                    break;
                }
                let n = ec(fmap, un_lo) as i32 - med as i32;
                if n == 0 {
                    fmap.swap(un_lo as usize, lt_lo as usize);
                    lt_lo += 1;
                    un_lo += 1;
                    continue;
                }
                if n > 0 {
                    break;
                }
                un_lo += 1;
            }
            loop {
                if un_lo > un_hi {
                    break;
                }
                let n = ec(fmap, un_hi) as i32 - med as i32;
                if n == 0 {
                    fmap.swap(un_hi as usize, gt_hi as usize);
                    gt_hi -= 1;
                    un_hi -= 1;
                    continue;
                }
                if n < 0 {
                    break;
                }
                un_hi -= 1;
            }
            if un_lo > un_hi {
                break;
            }
            fmap.swap(un_lo as usize, un_hi as usize);
            un_lo += 1;
            un_hi -= 1;
        }
        if gt_hi < lt_lo {
            continue;
        }
        let n = (lt_lo - lo).min(un_lo - lt_lo);
        vswap(fmap, lo, un_lo - n, n);
        let m = (hi - gt_hi).min(gt_hi - un_hi);
        vswap(fmap, un_lo, hi - m + 1, m);
        let n = lo + un_lo - lt_lo - 1;
        let m = hi - (gt_hi - un_hi) + 1;
        let order = if n - lo > hi - m {
            [(lo, n), (m, hi)]
        } else {
            [(m, hi), (lo, n)]
        };
        for (a, b) in order {
            stack_lo[sp] = a;
            stack_hi[sp] = b;
            sp += 1;
        }
    }
    Ok(())
}

/// `mainGtU` (blocksort.c 347-469): is the rotation at `i1` above the one at `i2`? Each
/// 8-byte step past the first 12 bytes costs one unit of budget.
#[inline]
fn main_gtu(
    mut i1: u32,
    mut i2: u32,
    block: &[u8],
    quadrant: &[u16],
    nblock: u32,
    budget: &mut i64,
) -> bool {
    // eight and four bytes at a time, as big-endian numbers
    let eight = |i: u32| {
        block[i as usize..]
            .first_chunk()
            .map(|b| u64::from_be_bytes(*b))
    };
    let four = |i: u32| {
        block[i as usize..]
            .first_chunk()
            .map(|b| u32::from_be_bytes(*b))
    };
    let (a, b) = (eight(i1), eight(i2));
    if a.is_some() && b.is_some() {
        if a != b {
            return a > b;
        }
        i1 += 8;
        i2 += 8;
        let (a, b) = (four(i1), four(i2));
        if a.is_some() && b.is_some() && a != b {
            return a > b;
        }
        i1 -= 8;
        i2 -= 8;
    }
    for _ in 0..12 {
        let (c1, c2) = (block[i1 as usize], block[i2 as usize]);
        if c1 != c2 {
            return c1 > c2;
        }
        i1 += 1;
        i2 += 1;
    }
    let eight_ranks = |i: u32| quadrant[i as usize..].first_chunk::<8>();
    let mut k = nblock as i32 + 8;
    loop {
        // the same in all eight places: on to the next ones
        let same = eight(i1) == eight(i2) && eight_ranks(i1) == eight_ranks(i2);
        for _ in 0..if same { 0 } else { 8 } {
            let (c1, c2) = (block[i1 as usize], block[i2 as usize]);
            if c1 != c2 {
                return c1 > c2;
            }
            let (s1, s2) = (quadrant[i1 as usize], quadrant[i2 as usize]);
            if s1 != s2 {
                return s1 > s2;
            }
            i1 += 1;
            i2 += 1;
        }
        if same {
            i1 += 8;
            i2 += 8;
        }
        if i1 >= nblock {
            i1 -= nblock;
        }
        if i2 >= nblock {
            i2 -= nblock;
        }
        k -= 8;
        *budget -= 1;
        if k < 0 {
            return false;
        }
    }
}

/// `mainSimpleSort` (blocksort.c 485-555): Shell sort on `[lo, hi]` from depth `d`.
#[allow(clippy::too_many_arguments)]
fn main_simple_sort(
    ptr: &mut [u32],
    block: &[u8],
    quadrant: &[u16],
    nblock: i32,
    lo: i32,
    hi: i32,
    d: i32,
    budget: &mut i64,
) {
    let big_n = hi - lo + 1;
    if big_n < 2 {
        return;
    }
    let mut hp = 0usize;
    while INCS[hp] < big_n {
        hp += 1;
    }
    let mut hp = hp as i32 - 1;
    let du = d as u32;
    while hp >= 0 {
        let h = INCS[hp as usize];
        let mut i = lo + h;
        'pass: loop {
            // three copies of the insertion step, then the budget test
            for _ in 0..3 {
                if i > hi {
                    break 'pass;
                }
                let v = ptr[i as usize];
                let mut j = i;
                while main_gtu(
                    ptr[(j - h) as usize] + du,
                    v + du,
                    block,
                    quadrant,
                    nblock as u32,
                    budget,
                ) {
                    ptr[j as usize] = ptr[(j - h) as usize];
                    j -= h;
                    if j < lo + h {
                        break;
                    }
                }
                ptr[j as usize] = v;
                i += 1;
            }
            if *budget < 0 {
                return;
            }
        }
        hp -= 1;
    }
}

/// `mmed3` (blocksort.c 583-592).
fn mmed3(mut a: u8, mut b: u8, c: u8) -> u8 {
    if a > b {
        std::mem::swap(&mut a, &mut b);
    }
    if b > c {
        b = c;
        if a > b {
            b = a;
        }
    }
    b
}

/// `mainQSort3` (blocksort.c 621-717): Bentley-Sedgewick three-way string quicksort.
#[allow(clippy::too_many_arguments)]
fn main_qsort3(
    ptr: &mut [u32],
    block: &[u8],
    quadrant: &[u16],
    nblock: i32,
    lo_st: i32,
    hi_st: i32,
    d_st: i32,
    budget: &mut i64,
) -> Result<(), Bz2Error> {
    let mut stack = [(0i32, 0i32, 0i32); MAIN_QSORT_STACK_SIZE];
    let mut sp = 0usize;
    stack[sp] = (lo_st, hi_st, d_st);
    sp += 1;
    while sp > 0 {
        if sp >= MAIN_QSORT_STACK_SIZE - 2 {
            return Err(internal("bzip2 internal error 1001 (C exits)"));
        }
        sp -= 1;
        let (lo, hi, d) = stack[sp];
        if hi - lo < MAIN_QSORT_SMALL_THRESH || d > MAIN_QSORT_DEPTH_THRESH {
            main_simple_sort(ptr, block, quadrant, nblock, lo, hi, d, budget);
            if *budget < 0 {
                return Ok(());
            }
            continue;
        }
        let du = d as u32;
        let at = |ptr: &[u32], i: i32| block[(ptr[i as usize] + du) as usize];
        let med = i32::from(mmed3(at(ptr, lo), at(ptr, hi), at(ptr, (lo + hi) >> 1)));
        let (mut un_lo, mut lt_lo) = (lo, lo);
        let (mut un_hi, mut gt_hi) = (hi, hi);
        loop {
            loop {
                if un_lo > un_hi {
                    break;
                }
                let n = i32::from(at(ptr, un_lo)) - med;
                if n == 0 {
                    ptr.swap(un_lo as usize, lt_lo as usize);
                    lt_lo += 1;
                    un_lo += 1;
                    continue;
                }
                if n > 0 {
                    break;
                }
                un_lo += 1;
            }
            loop {
                if un_lo > un_hi {
                    break;
                }
                let n = i32::from(at(ptr, un_hi)) - med;
                if n == 0 {
                    ptr.swap(un_hi as usize, gt_hi as usize);
                    gt_hi -= 1;
                    un_hi -= 1;
                    continue;
                }
                if n < 0 {
                    break;
                }
                un_hi -= 1;
            }
            if un_lo > un_hi {
                break;
            }
            ptr.swap(un_lo as usize, un_hi as usize);
            un_lo += 1;
            un_hi -= 1;
        }
        if gt_hi < lt_lo {
            stack[sp] = (lo, hi, d + 1);
            sp += 1;
            continue;
        }
        let n = (lt_lo - lo).min(un_lo - lt_lo);
        vswap(ptr, lo, un_lo - n, n);
        let m = (hi - gt_hi).min(gt_hi - un_hi);
        vswap(ptr, un_lo, hi - m + 1, m);
        let n = lo + un_lo - lt_lo - 1;
        let m = hi - (gt_hi - un_hi) + 1;
        let mut next = [(lo, n, d), (m, hi, d), (n + 1, m - 1, d + 1)];
        let size = |x: (i32, i32, i32)| x.1 - x.0;
        if size(next[0]) < size(next[1]) {
            next.swap(0, 1);
        }
        if size(next[1]) < size(next[2]) {
            next.swap(1, 2);
        }
        if size(next[0]) < size(next[1]) {
            next.swap(0, 1);
        }
        for x in next {
            stack[sp] = x;
            sp += 1;
        }
    }
    Ok(())
}

/// Whether the block is two or more copies of a part of itself.
fn repeats(block: &[u8]) -> bool {
    let n = block.len();
    let mut left = n;
    let mut p = 2;
    while left > 1 {
        if p * p > left {
            p = left;
        }
        if left.is_multiple_of(p) {
            // for each prime factor: the longest part there could be
            if block[n / p..] == block[..n - n / p] {
                return true;
            }
            while left.is_multiple_of(p) {
                left /= p;
            }
        }
        p += 1;
    }
    false
}

/// Sorts `part`, rotations alike in their first `d` bytes, by the eight behind those, then
/// what is alike by the next eight, as far as the block's copy of its start behind its end
/// goes. What is alike then is added to `ties`; `at` is the place of `part`.
fn refine(
    part: &mut [(u64, u32)],
    at: usize,
    d: usize,
    block: &[u8],
    ties: &mut Vec<(usize, usize)>,
) {
    for x in part.iter_mut() {
        let b = block[x.1 as usize + d..].first_chunk();
        x.0 = b.map_or(0, |b| u64::from_be_bytes(*b));
    }
    part.sort_unstable_by_key(|k| k.0);
    let mut a = 0;
    while a < part.len() {
        let k = part[a].0;
        let n = part[a..].iter().take_while(|x| x.0 == k).count();
        if n > 1 {
            if d + 16 <= BZ_N_OVERSHOOT as usize {
                refine(&mut part[a..a + n], at + a, d + 8, block, ties);
            } else {
                ties.push((at + a, at + a + n - 1));
            }
        }
        a += n;
    }
}

/// `mainQSort3` on `[lo, hi]` for rotations that all differ and are alike in their first two
/// bytes: by eight bytes at a time, fetched once for each, and what is still alike by
/// `mainSimpleSort`.
#[allow(clippy::too_many_arguments)]
fn sort_by_keys(
    ptr: &mut [u32],
    block: &[u8],
    quadrant: &[u16],
    nblock: i32,
    lo: i32,
    hi: i32,
    keys: &mut Vec<(u64, u32)>,
    budget: &mut i64,
) {
    keys.clear();
    keys.extend(ptr[lo as usize..=hi as usize].iter().map(|&p| (0, p)));
    let mut ties: Vec<(usize, usize)> = Vec::new();
    refine(keys, 0, BZ_N_RADIX as usize, block, &mut ties);
    for (p, k) in ptr[lo as usize..].iter_mut().zip(keys.iter()) {
        *p = k.1;
    }
    for (a, b) in ties {
        // 34 bytes are alike; a comparison may read 20 behind the depth it is given
        let (a, b) = (lo + a as i32, lo + b as i32);
        main_simple_sort(ptr, block, quadrant, nblock, a, b, 12, budget);
        if *budget < 0 {
            return;
        }
    }
}

/// `mainSort` (blocksort.c 750-1011). `block` and `quadrant` hold `nblock +
/// BZ_N_OVERSHOOT` entries. Returns early, with `*budget < 0`, when the budget runs out.
/// With `keys` the small buckets are sorted by [`sort_by_keys`].
fn main_sort(
    ptr: &mut [u32],
    block: &mut [u8],
    quadrant: &mut [u16],
    ftab: &mut [u32],
    nblock: i32,
    budget: &mut i64,
    mut keys: Option<&mut Vec<(u64, u32)>>,
) -> Result<(), Bz2Error> {
    let nb = nblock as usize;
    // the 2-byte frequency table (770-792)
    ftab.fill(0);
    let mut j: i32 = i32::from(block[0]) << 8;
    let mut i = nblock - 1;
    while i >= 0 {
        quadrant[i as usize] = 0;
        j = (j >> 8) | (i32::from(block[i as usize]) << 8);
        ftab[j as usize] += 1;
        i -= 1;
    }
    for i in 0..BZ_N_OVERSHOOT as usize {
        block[nb + i] = block[i];
        quadrant[nb + i] = 0;
    }
    // complete the initial radix sort (803-830)
    for i in 1..=65536 {
        ftab[i] += ftab[i - 1];
    }
    let mut s: u16 = u16::from(block[0]) << 8;
    let mut i = nblock - 1;
    while i >= 0 {
        s = (s >> 8) | (u16::from(block[i as usize]) << 8);
        let j = ftab[usize::from(s)] - 1;
        ftab[usize::from(s)] = j;
        ptr[j as usize] = i as u32;
        i -= 1;
    }

    // the running order, smallest big bucket first (837-860)
    let mut big_done = [false; 256];
    let mut running_order: [i32; 256] = std::array::from_fn(|i| i as i32);
    let bigfreq = |ftab: &[u32], b: i32| ftab[((b + 1) << 8) as usize] - ftab[(b << 8) as usize];
    {
        let mut h: i32 = 1;
        loop {
            h = 3 * h + 1;
            if h > 256 {
                break;
            }
        }
        loop {
            h /= 3;
            for i in h..=255 {
                let vv = running_order[i as usize];
                let mut j = i;
                while bigfreq(ftab, running_order[(j - h) as usize]) > bigfreq(ftab, vv) {
                    running_order[j as usize] = running_order[(j - h) as usize];
                    j -= h;
                    if j < h {
                        break;
                    }
                }
                running_order[j as usize] = vv;
            }
            if h == 1 {
                break;
            }
        }
    }

    // the main sorting loop (866-1006)
    let mut copy_start = [0i32; 256];
    let mut copy_end = [0i32; 256];
    for i in 0..=255 {
        let ss = running_order[i as usize];
        // step 1: quicksort the small buckets [ss, j] not yet done
        for j in 0..=255 {
            if j != ss {
                let sb = ((ss << 8) + j) as usize;
                if ftab[sb] & SETMASK == 0 {
                    let lo = (ftab[sb] & CLEARMASK) as i32;
                    let hi = (ftab[sb + 1] & CLEARMASK) as i32 - 1;
                    if hi > lo {
                        if let Some(keys) = &mut keys {
                            sort_by_keys(ptr, block, quadrant, nblock, lo, hi, keys, budget);
                        } else {
                            main_qsort3(ptr, block, quadrant, nblock, lo, hi, BZ_N_RADIX, budget)?;
                        }
                        if *budget < 0 {
                            return Ok(());
                        }
                    }
                }
                ftab[sb] |= SETMASK;
            }
        }
        if big_done[ss as usize] {
            return Err(internal("bzip2 internal error 1006 (C exits)"));
        }
        // step 2: the order of the small buckets [t, ss] from big bucket [ss]
        for j in 0..=255 {
            copy_start[j as usize] = (ftab[((j << 8) + ss) as usize] & CLEARMASK) as i32;
            copy_end[j as usize] = (ftab[((j << 8) + ss + 1) as usize] & CLEARMASK) as i32 - 1;
        }
        let mut j = (ftab[(ss << 8) as usize] & CLEARMASK) as i32;
        while j < copy_start[ss as usize] {
            let mut k = ptr[j as usize] as i32 - 1;
            if k < 0 {
                k += nblock;
            }
            let c1 = usize::from(block[k as usize]);
            if !big_done[c1] {
                ptr[copy_start[c1] as usize] = k as u32;
                copy_start[c1] += 1;
            }
            j += 1;
        }
        let mut j = (ftab[((ss + 1) << 8) as usize] & CLEARMASK) as i32 - 1;
        while j > copy_end[ss as usize] {
            let mut k = ptr[j as usize] as i32 - 1;
            if k < 0 {
                k += nblock;
            }
            let c1 = usize::from(block[k as usize]);
            if !big_done[c1] {
                ptr[copy_end[c1] as usize] = k as u32;
                copy_end[c1] -= 1;
            }
            j -= 1;
        }
        let (cs, ce) = (copy_start[ss as usize], copy_end[ss as usize]);
        if !(cs - 1 == ce || (cs == 0 && ce == nblock - 1)) {
            return Err(internal("bzip2 internal error 1007 (C exits)"));
        }
        for j in 0..=255 {
            ftab[((j << 8) + ss) as usize] |= SETMASK;
        }
        // step 3: the quadrant descriptors of big bucket [ss]
        big_done[ss as usize] = true;
        if i < 255 {
            let bb_start = (ftab[(ss << 8) as usize] & CLEARMASK) as i32;
            let bb_size = (ftab[((ss + 1) << 8) as usize] & CLEARMASK) as i32 - bb_start;
            let mut shifts = 0;
            while (bb_size >> shifts) > 65534 {
                shifts += 1;
            }
            let mut j = bb_size - 1;
            while j >= 0 {
                let a2update = ptr[(bb_start + j) as usize] as i32;
                let q_val = (j >> shifts) as u16;
                quadrant[a2update as usize] = q_val;
                if a2update < BZ_N_OVERSHOOT {
                    quadrant[(a2update + nblock) as usize] = q_val;
                }
                j -= 1;
            }
            if ((bb_size - 1) >> shifts) > 65535 {
                return Err(internal("bzip2 internal error 1002 (C exits)"));
            }
        }
    }
    Ok(())
}
