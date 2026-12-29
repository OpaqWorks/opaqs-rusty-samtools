//! zlib 1.4 deflate (`deflate.c` + `trees.c`), ported for the one stream htslib writes
//! through zlib in a build with libdeflate: BGZF's gzip mode (`bgzf_open(fn, "wg")`, the
//! `.crai` index of `cram_index_build`). The output is the byte-identical zlib 1.4 stream:
//! the same match finder (hash chains, lazy evaluation, `TOO_FAR`), the same block split
//! (symbol buffer full, flush) and the same Huffman trees, with the zlib (`wrap` 1), gzip
//! (`wrap` 2) or raw (`wrap` 0) wrapper.
//!
//! htslib asks for level 6 and the default strategy only, so only what `deflate_slow` serves
//! is here: levels 4-9 (its table rows), `Z_FILTERED` and `Z_FIXED` beside the default
//! strategy, which the tests use to reach every branch of it and of the trees. Level 0
//! (`deflate_stored`), levels 1-3 (`deflate_fast`), `Z_RLE` and `Z_HUFFMAN_ONLY` are not
//! ported: no route of samtools leads to them.
//!
//! The streaming API mirrors `deflate()`: each call gives the input and the room for
//! output (C's `next_in`/`avail_in` and `next_out`/`avail_out`) and says how much of each it
//! used. Not ported: a gzip header from `deflateSetHeader` (bgzf never sets one),
//! `deflateSetDictionary`, `deflateParams`, `deflatePrime`, `deflateCopy`,
//! `deflateBound`, and `strm->data_type` (reported to the caller only, never in the bytes).
//!
//! The gzip header's OS byte is zutil.h's `OS_CODE`: 10 (`WIN32`, as the MinGW build of
//! the reference binary defines it), where a Linux zlib writes 3; see [`OS_CODE`].
mod trees;

#[cfg(test)]
mod tests;

use trees::{MAX_MATCH, MIN_MATCH, Out, Trees};

/// `Z_NO_FLUSH` .. `Z_BLOCK`.
pub const Z_NO_FLUSH: i32 = 0;
pub const Z_PARTIAL_FLUSH: i32 = 1;
pub const Z_SYNC_FLUSH: i32 = 2;
pub const Z_FULL_FLUSH: i32 = 3;
pub const Z_FINISH: i32 = 4;
pub const Z_BLOCK: i32 = 5;
/// Return codes.
pub const Z_OK: i32 = 0;
pub const Z_STREAM_END: i32 = 1;
pub const Z_STREAM_ERROR: i32 = -2;
pub const Z_DATA_ERROR: i32 = -3;
pub const Z_BUF_ERROR: i32 = -5;
/// Strategies.
pub const Z_DEFAULT_STRATEGY: i32 = 0;
pub const Z_FILTERED: i32 = 1;
pub const Z_FIXED: i32 = 4;
/// `Z_DEFAULT_COMPRESSION`.
pub const Z_DEFAULT_COMPRESSION: i32 = -1;

/// zutil.h `OS_CODE` of the reference build (MinGW-w64: zconf.h defines `WIN32` from
/// `_WIN32`, and zutil.h gives `WIN32` without `__CYGWIN__` the code 10, "TOPS-20" in RFC
/// 1952's list). A zlib built for Linux writes 3 ("Unix"). Measured: byte 9 of every
/// `.crai` the reference writes is `0a`. Ledger D5 proposal in the phase 7c-7 notes.
pub const OS_CODE: u8 = 10;

const MAX_MEM_LEVEL: i32 = 9;
const MIN_LOOKAHEAD: usize = MAX_MATCH + MIN_MATCH + 1;
const WIN_INIT: usize = MAX_MATCH;
const TOO_FAR: usize = 4096;

/// `deflate_state.status` values.
const INIT_STATE: i32 = 42;
const GZIP_STATE: i32 = 57;
const BUSY_STATE: i32 = 113;
const FINISH_STATE: i32 = 666;

/// `block_state`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BlockState {
    NeedMore,
    BlockDone,
    FinishStarted,
    FinishDone,
}

/// `config`: good, lazy, nice, chain.
struct Config {
    good_length: usize,
    max_lazy: usize,
    nice_length: usize,
    max_chain: u32,
}

const fn cfg(good: usize, lazy: usize, nice: usize, chain: u32) -> Config {
    Config {
        good_length: good,
        max_lazy: lazy,
        nice_length: nice,
        max_chain: chain,
    }
}

/// The lowest level kept: the first one of `deflate_slow`.
const MIN_LEVEL: i32 = 4;

/// `configuration_table` (not `FASTEST`) from [`MIN_LEVEL`] on.
const CONFIGURATION_TABLE: [Config; 6] = [
    cfg(4, 4, 16, 16),
    cfg(8, 16, 32, 32),
    cfg(8, 16, 128, 128),
    cfg(8, 32, 128, 256),
    cfg(32, 128, 258, 1024),
    cfg(32, 258, 258, 4096),
];

/// `RANK(f)`: Z_BLOCK ranks between Z_NO_FLUSH and Z_PARTIAL_FLUSH.
fn rank(f: i32) -> i32 {
    f * 2 - if f > 4 { 9 } else { 0 }
}

/// `adler32(adler, buf, len)`.
fn adler32(adler: u32, buf: &[u8]) -> u32 {
    const BASE: u32 = 65521;
    let mut a = adler & 0xffff;
    let mut b = adler >> 16;
    for &c in buf {
        a = (a + u32::from(c)) % BASE;
        b = (b + a) % BASE;
    }
    (b << 16) | a
}

/// The caller's buffers for one `deflate()` call: `next_in` / `avail_in` over `inp`,
/// `next_out` / `avail_out` over `out`.
struct Strm<'i, 'o> {
    inp: &'i [u8],
    next_in: usize,
    out: &'o mut [u8],
    next_out: usize,
}

impl<'i> Strm<'i, '_> {
    fn avail_in(&self) -> usize {
        self.inp.len() - self.next_in
    }
    fn avail_out(&self) -> usize {
        self.out.len() - self.next_out
    }
    /// The input bytes `read_buf` takes: at most `size`.
    fn take_in(&mut self, size: usize) -> &'i [u8] {
        let len = self.avail_in().min(size);
        let inp: &'i [u8] = self.inp;
        let s = &inp[self.next_in..self.next_in + len];
        self.next_in += len;
        s
    }
}

/// A deflate stream (`z_stream` with its `deflate_state`).
pub struct Deflate {
    /// `strm->total_in`, `strm->total_out`.
    pub total_in: u64,
    pub total_out: u64,
    /// `strm->adler`: the running CRC-32 (gzip) or Adler-32 (zlib).
    adler: u32,
    status: i32,
    out: Out,
    /// `wrap`: 0 raw, 1 zlib, 2 gzip; negative after the trailer.
    wrap: i32,
    last_flush: i32,
    w_size: usize,
    w_bits: u32,
    w_mask: usize,
    window: Vec<u8>,
    window_size: usize,
    prev: Vec<u16>,
    head: Vec<u16>,
    ins_h: usize,
    hash_mask: usize,
    hash_shift: u32,
    block_start: i64,
    match_length: usize,
    prev_match: usize,
    match_available: bool,
    strstart: usize,
    match_start: usize,
    lookahead: usize,
    prev_length: usize,
    max_chain_length: u32,
    max_lazy_match: usize,
    level: i32,
    strategy: i32,
    good_match: usize,
    nice_match: usize,
    t: Trees,
    insert: usize,
    high_water: usize,
}

impl std::fmt::Debug for Deflate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Deflate")
            .field("level", &self.level)
            .field("status", &self.status)
            .field("total_in", &self.total_in)
            .field("total_out", &self.total_out)
            .finish_non_exhaustive()
    }
}

impl Deflate {
    /// `deflateInit2(strm, level, Z_DEFLATED, window_bits, mem_level, strategy)`:
    /// `window_bits` 8-15 for a zlib stream, +16 for gzip, negative for raw deflate.
    /// `Err(Z_STREAM_ERROR)` for parameters zlib refuses, and for the levels and strategies
    /// that are not ported (see the module).
    pub fn init2(level: i32, window_bits: i32, mem_level: i32, strategy: i32) -> Result<Self, i32> {
        let mut level = level;
        let mut window_bits = window_bits;
        let mut wrap = 1;
        if level == Z_DEFAULT_COMPRESSION {
            level = 6;
        }
        if window_bits < 0 {
            wrap = 0;
            if window_bits < -15 {
                return Err(Z_STREAM_ERROR);
            }
            window_bits = -window_bits;
        } else if window_bits > 15 {
            wrap = 2;
            window_bits -= 16;
        }
        if !(1..=MAX_MEM_LEVEL).contains(&mem_level)
            || !(8..=15).contains(&window_bits)
            || !(MIN_LEVEL..=9).contains(&level)
            || ![Z_DEFAULT_STRATEGY, Z_FILTERED, Z_FIXED].contains(&strategy)
            || (window_bits == 8 && wrap != 1)
        {
            return Err(Z_STREAM_ERROR);
        }
        if window_bits == 8 {
            window_bits = 9; // until 256-byte window bug fixed
        }
        let w_bits = window_bits as u32;
        let w_size = 1usize << w_bits;
        let hash_bits = mem_level as u32 + 7;
        let hash_size = 1usize << hash_bits;
        let lit_bufsize = 1usize << (mem_level + 6);
        let mut s = Self {
            total_in: 0,
            total_out: 0,
            adler: 0,
            status: INIT_STATE,
            out: Out {
                buf: vec![0; lit_bufsize * 4],
                pending: 0,
                pending_out: 0,
                sym_off: lit_bufsize,
                bi_buf: 0,
                bi_valid: 0,
            },
            wrap,
            last_flush: -2,
            w_size,
            w_bits,
            w_mask: w_size - 1,
            window: vec![0; w_size * 2],
            window_size: 0,
            prev: vec![0; w_size],
            head: vec![0; hash_size],
            ins_h: 0,
            hash_mask: hash_size - 1,
            hash_shift: hash_bits.div_ceil(MIN_MATCH as u32),
            block_start: 0,
            match_length: 0,
            prev_match: 0,
            match_available: false,
            strstart: 0,
            match_start: 0,
            lookahead: 0,
            prev_length: 0,
            max_chain_length: 0,
            max_lazy_match: 0,
            level,
            strategy,
            good_match: 0,
            nice_match: 0,
            t: Trees::new((lit_bufsize - 1) * 3),
            insert: 0,
            high_water: 0,
        };
        s.reset();
        Ok(s)
    }

    /// `deflateReset` (`deflateResetKeep` + `lm_init`).
    fn reset(&mut self) {
        self.total_in = 0;
        self.total_out = 0;
        self.out.pending = 0;
        self.out.pending_out = 0;
        if self.wrap < 0 {
            self.wrap = -self.wrap;
        }
        self.status = if self.wrap == 2 {
            GZIP_STATE
        } else {
            INIT_STATE
        };
        self.adler = u32::from(self.wrap != 2);
        self.last_flush = -2;
        // _tr_init
        self.out.bi_buf = 0;
        self.out.bi_valid = 0;
        self.t.init_block();
        self.block_start = self.strstart as i64;
        self.lookahead = 0;
        self.match_length = MIN_MATCH - 1;
        self.prev_length = MIN_MATCH - 1;
        self.match_available = false;
        // lm_init
        self.window_size = 2 * self.w_size;
        self.clear_hash();
        self.t.matches = 0;
        let c = &CONFIGURATION_TABLE[(self.level - MIN_LEVEL) as usize];
        self.max_lazy_match = c.max_lazy;
        self.good_match = c.good_length;
        self.nice_match = c.nice_length;
        self.max_chain_length = c.max_chain;
        self.strstart = 0;
        self.block_start = 0;
        self.lookahead = 0;
        self.insert = 0;
        self.match_length = MIN_MATCH - 1;
        self.prev_length = MIN_MATCH - 1;
        self.match_available = false;
        self.ins_h = 0;
    }

    /// `CLEAR_HASH` (`slid`, read by `deflateParams` only, is not kept).
    fn clear_hash(&mut self) {
        self.head.fill(0);
    }

    /// `deflate(strm, flush)` with `input` as `next_in`/`avail_in` and `output` as
    /// `next_out`/`avail_out`: (return code, input bytes used, output bytes written).
    pub fn deflate(&mut self, input: &[u8], output: &mut [u8], flush: i32) -> (i32, usize, usize) {
        let mut strm = Strm {
            inp: input,
            next_in: 0,
            out: output,
            next_out: 0,
        };
        let ret = self.deflate_strm(&mut strm, flush);
        (ret, strm.next_in, strm.next_out)
    }

    /// `deflateEnd`: `Z_DATA_ERROR` when the stream was left in the middle (`BUSY_STATE`),
    /// else `Z_OK`.
    pub fn end(self) -> i32 {
        if self.status == BUSY_STATE {
            Z_DATA_ERROR
        } else {
            Z_OK
        }
    }

    /// Output bytes waiting in the pending buffer (`deflatePending`).
    pub fn pending(&self) -> usize {
        self.out.pending
    }

    /// `read_buf`'s bookkeeping for the bytes it took: the check value and `total_in`.
    fn account_in(&mut self, data: &[u8]) {
        if self.wrap == 1 {
            self.adler = adler32(self.adler, data);
        } else if self.wrap == 2 {
            self.adler = crate::deflate::crc32(self.adler, data);
        }
        self.total_in += data.len() as u64;
    }

    /// `flush_pending(strm)`.
    fn flush_pending(&mut self, strm: &mut Strm<'_, '_>) {
        self.out.bi_flush();
        let len = self.out.pending.min(strm.avail_out());
        if len == 0 {
            return;
        }
        let po = self.out.pending_out;
        strm.out[strm.next_out..strm.next_out + len].copy_from_slice(&self.out.buf[po..po + len]);
        strm.next_out += len;
        self.out.pending_out += len;
        self.total_out += len as u64;
        self.out.pending -= len;
        if self.out.pending == 0 {
            self.out.pending_out = 0;
        }
    }

    /// `putShortMSB`.
    fn put_short_msb(&mut self, b: u32) {
        self.out.put_byte((b >> 8) as u8);
        self.out.put_byte(b as u8);
    }

    fn deflate_strm(&mut self, strm: &mut Strm<'_, '_>, flush: i32) -> i32 {
        if !(0..=Z_BLOCK).contains(&flush) {
            return Z_STREAM_ERROR;
        }
        if self.status == FINISH_STATE && flush != Z_FINISH {
            return Z_STREAM_ERROR;
        }
        if strm.avail_out() == 0 {
            return Z_BUF_ERROR;
        }
        let old_flush = self.last_flush;
        self.last_flush = flush;
        // flush as much pending output as possible
        if self.out.pending != 0 {
            self.flush_pending(strm);
            if strm.avail_out() == 0 {
                // deflate is called again with more room, maybe with nothing to do
                self.last_flush = -1;
                return Z_OK;
            }
        } else if strm.avail_in() == 0 && rank(flush) <= rank(old_flush) && flush != Z_FINISH {
            return Z_BUF_ERROR;
        }
        // no more input after the first FINISH
        if self.status == FINISH_STATE && strm.avail_in() != 0 {
            return Z_BUF_ERROR;
        }
        if self.status == INIT_STATE && self.wrap == 0 {
            self.status = BUSY_STATE;
        }
        if self.status == INIT_STATE {
            // zlib header
            let mut header = (8 + ((self.w_bits - 8) << 4)) << 8;
            let level_flags = if self.strategy == Z_FIXED {
                0
            } else if self.level < 6 {
                1
            } else if self.level == 6 {
                2
            } else {
                3
            };
            header |= level_flags << 6;
            if self.strstart != 0 {
                header |= 0x20; // PRESET_DICT
            }
            header += 31 - (header % 31);
            self.put_short_msb(header);
            if self.strstart != 0 {
                self.put_short_msb(self.adler >> 16);
                self.put_short_msb(self.adler & 0xffff);
            }
            self.adler = 1;
            self.status = BUSY_STATE;
            // compression must start with an empty pending buffer
            self.flush_pending(strm);
            if self.out.pending != 0 {
                self.last_flush = -1;
                return Z_OK;
            }
        }
        if self.status == GZIP_STATE {
            // gzip header (no gz_header given)
            self.adler = 0;
            let xfl = if self.level == 9 {
                2
            } else if self.strategy == Z_FIXED {
                4
            } else {
                0
            };
            for b in [31, 139, 8, 0, 0, 0, 0, 0, xfl, OS_CODE] {
                self.out.put_byte(b);
            }
            self.status = BUSY_STATE;
            self.flush_pending(strm);
            if self.out.pending != 0 {
                self.last_flush = -1;
                return Z_OK;
            }
        }
        // start a new block or continue the current one
        if strm.avail_in() != 0
            || self.lookahead != 0
            || (flush != Z_NO_FLUSH && self.status != FINISH_STATE)
        {
            let bstate = self.deflate_slow(strm, flush);
            if matches!(bstate, BlockState::FinishStarted | BlockState::FinishDone) {
                self.status = FINISH_STATE;
            }
            if matches!(bstate, BlockState::NeedMore | BlockState::FinishStarted) {
                if strm.avail_out() == 0 {
                    self.last_flush = -1; // avoid BUF_ERROR next call
                }
                return Z_OK;
            }
            if bstate == BlockState::BlockDone {
                if flush == Z_PARTIAL_FLUSH {
                    self.out.tr_align();
                } else if flush != Z_BLOCK {
                    // FULL_FLUSH or SYNC_FLUSH
                    self.out.tr_stored_block(None, 0, 0);
                    if flush == Z_FULL_FLUSH {
                        self.clear_hash(); // forget history
                        if self.lookahead == 0 {
                            self.strstart = 0;
                            self.block_start = 0;
                            self.insert = 0;
                        }
                    }
                }
                self.flush_pending(strm);
                if strm.avail_out() == 0 {
                    self.last_flush = -1;
                    return Z_OK;
                }
            }
        }
        if flush != Z_FINISH {
            return Z_OK;
        }
        if self.wrap <= 0 {
            return Z_STREAM_END;
        }
        // the trailer
        if self.wrap == 2 {
            for b in self.adler.to_le_bytes() {
                self.out.put_byte(b);
            }
            // uLong total_in: its low 32 bits
            for b in (self.total_in as u32).to_le_bytes() {
                self.out.put_byte(b);
            }
        } else {
            self.put_short_msb(self.adler >> 16);
            self.put_short_msb(self.adler & 0xffff);
        }
        self.flush_pending(strm);
        // write the trailer only once
        if self.wrap > 0 {
            self.wrap = -self.wrap;
        }
        if self.out.pending != 0 {
            Z_OK
        } else {
            Z_STREAM_END
        }
    }

    /// `slide_hash`.
    fn slide_hash(&mut self) {
        let wsize = self.w_size;
        let slide = |p: &mut u16| {
            let m = usize::from(*p);
            *p = if m >= wsize { (m - wsize) as u16 } else { 0 };
        };
        self.head.iter_mut().for_each(slide);
        self.prev.iter_mut().for_each(slide);
    }

    /// `UPDATE_HASH(s, h, c)`.
    fn update_hash(&self, h: usize, c: u8) -> usize {
        ((h << self.hash_shift) ^ usize::from(c)) & self.hash_mask
    }

    /// `INSERT_STRING(s, str, match_head)`: the previous head of the chain.
    fn insert_string(&mut self, s: usize) -> usize {
        self.ins_h = self.update_hash(self.ins_h, self.window[s + (MIN_MATCH - 1)]);
        let head = self.head[self.ins_h];
        self.prev[s & self.w_mask] = head;
        self.head[self.ins_h] = s as u16;
        usize::from(head)
    }

    /// `MAX_DIST(s)`.
    fn max_dist(&self) -> usize {
        self.w_size - MIN_LOOKAHEAD
    }

    /// `fill_window(s)`.
    fn fill_window(&mut self, strm: &mut Strm<'_, '_>) {
        let wsize = self.w_size;
        loop {
            let mut more = self.window_size - self.lookahead - self.strstart;
            // the window is almost full: move the upper half to the lower one
            if self.strstart >= wsize + self.max_dist() {
                self.window.copy_within(wsize..wsize + (wsize - more), 0);
                self.match_start = self.match_start.wrapping_sub(wsize);
                self.strstart -= wsize;
                self.block_start -= wsize as i64;
                if self.insert > self.strstart {
                    self.insert = self.strstart;
                }
                self.slide_hash();
                more += wsize;
            }
            if strm.avail_in() == 0 {
                break;
            }
            let at = self.strstart + self.lookahead;
            let src = strm.take_in(more);
            self.window[at..at + src.len()].copy_from_slice(src);
            self.account_in(src);
            self.lookahead += src.len();
            // the hash value, now that there is some input
            if self.lookahead + self.insert >= MIN_MATCH {
                let mut s = self.strstart - self.insert;
                self.ins_h = usize::from(self.window[s]);
                self.ins_h = self.update_hash(self.ins_h, self.window[s + 1]);
                while self.insert != 0 {
                    self.ins_h = self.update_hash(self.ins_h, self.window[s + MIN_MATCH - 1]);
                    self.prev[s & self.w_mask] = self.head[self.ins_h];
                    self.head[self.ins_h] = s as u16;
                    s += 1;
                    self.insert -= 1;
                    if self.lookahead + self.insert < MIN_MATCH {
                        break;
                    }
                }
            }
            if !(self.lookahead < MIN_LOOKAHEAD && strm.avail_in() != 0) {
                break;
            }
        }
        // zero the WIN_INIT bytes past the data that were never written (C's window is
        // malloc'ed; this one starts zeroed, so this only keeps high_water as C has it)
        if self.high_water < self.window_size {
            let curr = self.strstart + self.lookahead;
            if self.high_water < curr {
                let init = (self.window_size - curr).min(WIN_INIT);
                self.window[curr..curr + init].fill(0);
                self.high_water = curr + init;
            } else if self.high_water < curr + WIN_INIT {
                let init =
                    (curr + WIN_INIT - self.high_water).min(self.window_size - self.high_water);
                self.window[self.high_water..self.high_water + init].fill(0);
                self.high_water += init;
            }
        }
    }

    /// `longest_match(s, cur_match)` (the byte-at-a-time version: `UNALIGNED_OK` is not
    /// defined for MinGW).
    fn longest_match(&mut self, cur_match: usize) -> usize {
        let mut chain_length = self.max_chain_length;
        let scan = self.strstart;
        let mut best_len = self.prev_length;
        let mut nice_match = self.nice_match;
        let limit = if self.strstart > self.max_dist() {
            self.strstart - self.max_dist()
        } else {
            0
        };
        let wmask = self.w_mask;
        let strend = self.strstart + MAX_MATCH;
        let w = &self.window;
        let mut scan_end1 = w[scan + best_len - 1];
        let mut scan_end = w[scan + best_len];
        // do not waste too much time if we already have a good match
        if self.prev_length >= self.good_match {
            chain_length >>= 2;
        }
        // do not look for matches beyond the end of the input
        if nice_match > self.lookahead {
            nice_match = self.lookahead;
        }
        let mut cur_match = cur_match;
        let mut match_start = self.match_start;
        loop {
            let m = cur_match;
            if !(w[m + best_len] != scan_end
                || w[m + best_len - 1] != scan_end1
                || w[m] != w[scan]
                || w[m + 1] != w[scan + 1])
            {
                // scan[2] and match[2] are equal when the hash keys are
                let mut sp = scan + 2;
                let mut mp = m + 2;
                'cmp: loop {
                    for _ in 0..8 {
                        sp += 1;
                        mp += 1;
                        if w[sp] != w[mp] {
                            break 'cmp;
                        }
                    }
                    if sp >= strend {
                        break;
                    }
                }
                let len = MAX_MATCH - (strend - sp);
                if len > best_len {
                    match_start = cur_match;
                    best_len = len;
                    if len >= nice_match {
                        break;
                    }
                    scan_end1 = w[scan + best_len - 1];
                    scan_end = w[scan + best_len];
                }
            }
            cur_match = usize::from(self.prev[cur_match & wmask]);
            if cur_match <= limit {
                break;
            }
            chain_length = chain_length.wrapping_sub(1);
            if chain_length == 0 {
                break;
            }
        }
        self.match_start = match_start;
        if best_len <= self.lookahead {
            best_len
        } else {
            self.lookahead
        }
    }

    /// `FLUSH_BLOCK_ONLY(s, last)`.
    fn flush_block_only(&mut self, strm: &mut Strm<'_, '_>, last: i32) {
        let stored_len = (self.strstart as i64 - self.block_start) as usize;
        let buf = (self.block_start >= 0).then(|| &self.window[self.block_start as usize..]);
        self.t.tr_flush_block(
            &mut self.out,
            buf,
            stored_len,
            last,
            self.level,
            self.strategy,
        );
        self.block_start = self.strstart as i64;
        self.flush_pending(strm);
    }

    /// `FLUSH_BLOCK(s, last)`'s premature exit: `Some(state)` to return.
    fn flush_block(&mut self, strm: &mut Strm<'_, '_>, last: i32) -> Option<BlockState> {
        self.flush_block_only(strm, last);
        if strm.avail_out() == 0 {
            if last == 0 {
                return Some(BlockState::NeedMore);
            }
            if self.out.pending != 0 || self.wrap != 0 {
                return Some(BlockState::FinishStarted);
            }
        }
        None
    }

    /// `deflate_slow(s, flush)`: lazy evaluation of matches (levels 4-9).
    fn deflate_slow(&mut self, strm: &mut Strm<'_, '_>, flush: i32) -> BlockState {
        loop {
            if self.lookahead < MIN_LOOKAHEAD {
                self.fill_window(strm);
                if self.lookahead < MIN_LOOKAHEAD && flush == Z_NO_FLUSH {
                    return BlockState::NeedMore;
                }
                if self.lookahead == 0 {
                    break;
                }
            }
            let mut hash_head = 0;
            if self.lookahead >= MIN_MATCH {
                hash_head = self.insert_string(self.strstart);
            }
            // the longest match, discarding those <= prev_length
            self.prev_length = self.match_length;
            self.prev_match = self.match_start;
            self.match_length = MIN_MATCH - 1;
            if hash_head != 0
                && self.prev_length < self.max_lazy_match
                && self.strstart - hash_head <= self.max_dist()
            {
                self.match_length = self.longest_match(hash_head);
                if self.match_length <= 5
                    && (self.strategy == Z_FILTERED
                        || (self.match_length == MIN_MATCH
                            && self.strstart.wrapping_sub(self.match_start) > TOO_FAR))
                {
                    // if prev_match is also MIN_MATCH, match_start is garbage, but the
                    // current match is ignored anyway
                    self.match_length = MIN_MATCH - 1;
                }
            }
            // a match at the previous step that the current one does not beat: output it
            if self.prev_length >= MIN_MATCH && self.match_length <= self.prev_length {
                let max_insert = self.strstart + self.lookahead - MIN_MATCH;
                let bflush = self.t.tally_dist(
                    &mut self.out,
                    (self.strstart - 1).wrapping_sub(self.prev_match),
                    self.prev_length - MIN_MATCH,
                );
                // insert all strings up to the end of the match (strstart - 1 and
                // strstart are already in)
                self.lookahead -= self.prev_length - 1;
                self.prev_length -= 2;
                loop {
                    self.strstart += 1;
                    if self.strstart <= max_insert {
                        self.insert_string(self.strstart);
                    }
                    self.prev_length -= 1;
                    if self.prev_length == 0 {
                        break;
                    }
                }
                self.match_available = false;
                self.match_length = MIN_MATCH - 1;
                self.strstart += 1;
                if bflush && let Some(b) = self.flush_block(strm, 0) {
                    return b;
                }
            } else if self.match_available {
                // no match at the previous position, or a longer one now: one literal
                let bflush = self
                    .t
                    .tally_lit(&mut self.out, self.window[self.strstart - 1]);
                if bflush {
                    self.flush_block_only(strm, 0);
                }
                self.strstart += 1;
                self.lookahead -= 1;
                if strm.avail_out() == 0 {
                    return BlockState::NeedMore;
                }
            } else {
                // no previous match to compare with: wait for the next step
                self.match_available = true;
                self.strstart += 1;
                self.lookahead -= 1;
            }
        }
        if self.match_available {
            self.t
                .tally_lit(&mut self.out, self.window[self.strstart - 1]);
            self.match_available = false;
        }
        self.insert = self.strstart.min(MIN_MATCH - 1);
        if flush == Z_FINISH {
            if let Some(b) = self.flush_block(strm, 1) {
                return b;
            }
            return BlockState::FinishDone;
        }
        if self.t.sym_next != 0
            && let Some(b) = self.flush_block(strm, 0)
        {
            return b;
        }
        BlockState::BlockDone
    }
}
