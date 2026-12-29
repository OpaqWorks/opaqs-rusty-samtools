//! The LZ layer: `lz\lz_decoder.[ch]` (dictionary and `decode_buffer`),
//! `lzma\lzma2_decoder.c` and `lzma\lzma_decoder.c` with `rangecoder\range_decoder.h`.
//!
//! The dictionary has the C's layout (`LZ_DICT_INIT_POS`, the 288-byte repeat area, the
//! wrap in `decode_buffer`), so every stop of the C is a stop here. The LZMA decoder is
//! the C's resumable ("safe") path; the C's fast path decodes the same symbols with the
//! same input reads (one normalisation before each bit) and only runs where the safe path
//! would not stop, so it is not ported. As in C, a decoder that meets a full output room
//! still decodes the next symbol (taking its input) and keeps it pending
//! (`SEQ_LITERAL_WRITE`, `SEQ_SHORTREP`, `SEQ_COPY`).

use super::{Ret, VLI_UNKNOWN, bufcpy};

/// `LZ_DICT_REPEAT_MAX`
const REPEAT_MAX: usize = 288;
/// `LZ_DICT_INIT_POS`
const INIT_POS: usize = 2 * REPEAT_MAX;

/// `lzma_dict` (lz_decoder.h 50-82).
pub(super) struct Dict {
    buf: Vec<u8>,
    pos: usize,
    full: usize,
    limit: usize,
    size: usize,
    has_wrapped: bool,
    need_reset: bool,
}

impl Dict {
    /// `lz_decoder_reset` (lz_decoder.c 46-55).
    fn reset(&mut self) {
        self.pos = INIT_POS;
        self.full = 0;
        self.buf[INIT_POS - 1] = 0;
        self.has_wrapped = false;
        self.need_reset = false;
    }

    /// The buffer index `distance + 1` bytes back (`dict_get`, `dict_repeat`).
    fn back(&self, distance: u32) -> usize {
        let d = distance as usize;
        if d < self.pos {
            self.pos - d - 1
        } else {
            self.pos + self.size - REPEAT_MAX - d - 1
        }
    }

    /// `dict_get`
    fn get(&self, distance: u32) -> u8 {
        self.buf[self.back(distance)]
    }

    /// `dict_get0`
    fn get0(&self) -> u8 {
        self.buf[self.pos - 1]
    }

    /// `dict_is_distance_valid`
    fn distance_valid(&self, distance: u32) -> bool {
        self.full > distance as usize
    }

    /// `dict_repeat`: true while length is left. A forward byte copy gives what both of
    /// the C's copies give on every byte that is read later (lz_decoder.h 151-224).
    fn repeat(&mut self, distance: u32, len: &mut u32) -> bool {
        let left = (self.limit - self.pos).min(*len as usize);
        *len -= left as u32;
        let back = self.back(distance);
        for k in 0..left {
            self.buf[self.pos + k] = self.buf[back + k];
        }
        self.pos += left;
        if !self.has_wrapped {
            self.full = self.pos - INIT_POS;
        }
        *len != 0
    }

    /// `dict_put`
    fn put(&mut self, b: u8) {
        self.buf[self.pos] = b;
        self.pos += 1;
        if !self.has_wrapped {
            self.full = self.pos - INIT_POS;
        }
    }

    /// `dict_put_safe`: true when the room is used up.
    fn put_safe(&mut self, b: u8) -> bool {
        if self.pos == self.limit {
            return true;
        }
        self.put(b);
        false
    }

    /// `dict_write`
    fn write(&mut self, inp: &[u8], in_pos: &mut usize, in_size: usize, left: &mut usize) {
        let in_size = if in_size - *in_pos > *left {
            *in_pos + *left
        } else {
            in_size
        };
        let limit = self.limit;
        *left -= bufcpy(inp, in_pos, in_size, &mut self.buf, &mut self.pos, limit);
        if !self.has_wrapped {
            self.full = self.pos - INIT_POS;
        }
    }
}

// probability layout of `lzma_lzma1_decoder` (lzma_decoder.c 161-215), flattened
const IS_MATCH: usize = 0;
const IS_REP: usize = IS_MATCH + 12 * 16;
const IS_REP0: usize = IS_REP + 12;
const IS_REP1: usize = IS_REP0 + 12;
const IS_REP2: usize = IS_REP1 + 12;
const IS_REP0_LONG: usize = IS_REP2 + 12;
const DIST_SLOT: usize = IS_REP0_LONG + 12 * 16;
const POS_SPECIAL: usize = DIST_SLOT + 4 * 64;
const POS_ALIGN: usize = POS_SPECIAL + 128 - 14;
const MATCH_LEN: usize = POS_ALIGN + 16;
/// choice, choice2, low[16][8], mid[16][8], high[256]
const LEN_SIZE: usize = 2 + 16 * 8 + 16 * 8 + 256;
const REP_LEN: usize = MATCH_LEN + LEN_SIZE;
const LITERAL: usize = REP_LEN + LEN_SIZE;
const NPROBS: usize = LITERAL + 0x300 * 16;
/// `RC_TOP_VALUE`
const TOP: u32 = 1 << 24;

/// The sequence values of `lzma_lzma1_decoder` (lzma_decoder.c 220-256) as the port
/// stops on them (`LenChoice(true)` is `SEQ_MATCH_LEN_CHOICE`, `false` the rep length);
/// `MatchCheck` and `LongRep` are steps between them that never stop.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Seq {
    IsMatch,
    Literal,
    LiteralMatched,
    LiteralWrite,
    IsRep,
    LenChoice(bool),
    LenChoice2(bool),
    LenBittree(bool),
    DistSlot,
    DistModel,
    Direct,
    Align,
    Eopm,
    MatchCheck,
    IsRep0,
    ShortRep,
    IsRep0Long,
    IsRep1,
    IsRep2,
    LongRep,
    Copy,
}

/// `lzma_lzma1_decoder` with its range decoder.
pub(super) struct Lzma1 {
    range: u32,
    code: u32,
    init_left: u32,
    state: u32,
    rep0: u32,
    rep1: u32,
    rep2: u32,
    rep3: u32,
    pos_mask: u32,
    lc: u32,
    literal_mask: u32,
    probs: Vec<u16>,
    seq: Seq,
    pbase: usize,
    symbol: u32,
    limit: u32,
    offset: u32,
    len: u32,
    uncompressed_size: u64,
    allow_eopm: bool,
}

impl Lzma1 {
    fn new() -> Self {
        Self {
            range: u32::MAX,
            code: 0,
            init_left: 5,
            state: 0,
            rep0: 0,
            rep1: 0,
            rep2: 0,
            rep3: 0,
            pos_mask: 0,
            lc: 0,
            literal_mask: 0,
            probs: vec![1024; NPROBS],
            seq: Seq::IsMatch,
            pbase: 0,
            symbol: 0,
            limit: 0,
            offset: 0,
            len: 0,
            uncompressed_size: VLI_UNKNOWN,
            allow_eopm: true,
        }
    }

    /// `rc_reset`
    fn rc_reset(&mut self) {
        self.range = u32::MAX;
        self.code = 0;
        self.init_left = 5;
    }

    /// `lzma_decoder_reset` (lzma_decoder.c 1080-1140). Entries the C leaves stale are
    /// never read; they are reset too.
    fn reset(&mut self, lc: u32, lp: u32, pb: u32) {
        self.pos_mask = (1 << pb) - 1;
        self.lc = lc;
        self.literal_mask = (0x100 << lp) - (0x100 >> lc);
        self.state = 0;
        self.rep0 = 0;
        self.rep1 = 0;
        self.rep2 = 0;
        self.rep3 = 0;
        self.rc_reset();
        self.probs.fill(1024);
        self.seq = Seq::IsMatch;
        self.pbase = 0;
        self.symbol = 0;
        self.limit = 0;
        self.offset = 0;
        self.len = 0;
    }

    /// `lzma_decoder_uncompressed`
    fn set_uncompressed(&mut self, size: u64, allow_eopm: bool) {
        self.uncompressed_size = size;
        self.allow_eopm = allow_eopm;
    }

    /// `rc_normalize_safe` up to the stop: true when a byte is needed and none is left.
    #[inline]
    fn starved(&mut self, inp: &[u8], ip: &mut usize, in_size: usize) -> bool {
        if self.range < TOP {
            if *ip == in_size {
                return true;
            }
            self.range <<= 8;
            self.code = (self.code << 8) | u32::from(inp[*ip]);
            *ip += 1;
        }
        false
    }

    /// One bit with probability `probs[i]` (`rc_if_0`, `rc_update_0`/`_1`), after the
    /// normalisation.
    #[inline]
    fn bit(&mut self, i: usize) -> u32 {
        let p = u32::from(self.probs[i]);
        let bound = (self.range >> 11) * p;
        if self.code < bound {
            self.range = bound;
            self.probs[i] = (p + ((2048 - p) >> 5)) as u16;
            0
        } else {
            self.range -= bound;
            self.code -= bound;
            self.probs[i] = (p - (p >> 5)) as u16;
            1
        }
    }

    /// `lzma_decode` (lzma_decoder.c 259-1060), the safe path.
    #[allow(clippy::too_many_lines)]
    fn decode(&mut self, dict: &mut Dict, inp: &[u8], in_pos: &mut usize, in_size: usize) -> Ret {
        // rc_read_init (range_decoder.h 78-99)
        while self.init_left > 0 {
            if *in_pos == in_size {
                return Ret::Ok;
            }
            if self.init_left == 5 && inp[*in_pos] != 0 {
                return Ret::DataError;
            }
            self.code = (self.code << 8) | u32::from(inp[*in_pos]);
            *in_pos += 1;
            self.init_left -= 1;
        }
        let dict_start = dict.pos;
        let outer_limit = dict.limit;
        let mut ret = Ret::Ok;
        let mut eopm_is_valid = self.uncompressed_size == VLI_UNKNOWN;
        let mut might_finish = false;
        if self.uncompressed_size != VLI_UNKNOWN
            && self.uncompressed_size <= (dict.limit - dict.pos) as u64
        {
            dict.limit = dict.pos + self.uncompressed_size as usize;
            might_finish = true;
        }
        let mut ip = *in_pos;
        let mut seq = self.seq;
        'out: loop {
            let pos_state = (dict.pos as u32 & self.pos_mask) as usize;
            let st = self.state as usize;
            match seq {
                Seq::IsMatch => {
                    if might_finish && dict.pos == dict.limit {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        if self.code == 0 {
                            ret = Ret::StreamEnd;
                            break 'out;
                        }
                        if !self.allow_eopm {
                            ret = Ret::DataError;
                            break 'out;
                        }
                        eopm_is_valid = true;
                    }
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(IS_MATCH + st * 16 + pos_state) == 0 {
                        let ctx = ((dict.pos as u32).wrapping_shl(8) + u32::from(dict.get0()))
                            & self.literal_mask;
                        self.pbase = LITERAL + 3 * (ctx << self.lc) as usize;
                        self.symbol = 1;
                        if self.state < 7 {
                            self.state = self.state.saturating_sub(3);
                            seq = Seq::Literal;
                        } else {
                            self.state = if self.state <= 9 {
                                self.state - 3
                            } else {
                                self.state - 6
                            };
                            self.len = u32::from(dict.get(self.rep0)) << 1;
                            self.offset = 0x100;
                            seq = Seq::LiteralMatched;
                        }
                    } else {
                        seq = Seq::IsRep;
                    }
                }
                Seq::Literal => {
                    while self.symbol < 0x100 {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        let b = self.bit(self.pbase + self.symbol as usize);
                        self.symbol = (self.symbol << 1) | b;
                    }
                    seq = Seq::LiteralWrite;
                }
                Seq::LiteralMatched => {
                    while self.symbol < 0x100 {
                        let match_bit = self.len & self.offset;
                        let idx = (self.offset + match_bit + self.symbol) as usize;
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        let b = self.bit(self.pbase + idx);
                        self.symbol = (self.symbol << 1) | b;
                        if b == 0 {
                            self.offset &= !match_bit;
                        } else {
                            self.offset &= match_bit;
                        }
                        self.len <<= 1;
                    }
                    seq = Seq::LiteralWrite;
                }
                Seq::LiteralWrite => {
                    if dict.put_safe(self.symbol as u8) {
                        break 'out;
                    }
                    seq = Seq::IsMatch;
                }
                Seq::IsRep => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(IS_REP + st) == 0 {
                        self.state = if self.state < 7 { 7 } else { 10 };
                        self.rep3 = self.rep2;
                        self.rep2 = self.rep1;
                        self.rep1 = self.rep0;
                        seq = Seq::LenChoice(true);
                    } else {
                        if !dict.distance_valid(0) {
                            ret = Ret::DataError;
                            break 'out;
                        }
                        seq = Seq::IsRep0;
                    }
                }
                Seq::LenChoice(m) => {
                    let base = if m { MATCH_LEN } else { REP_LEN };
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(base) == 0 {
                        self.pbase = base + 2 + pos_state * 8;
                        self.limit = 8;
                        self.len = 2;
                        self.symbol = 1;
                        seq = Seq::LenBittree(m);
                    } else {
                        seq = Seq::LenChoice2(m);
                    }
                }
                Seq::LenChoice2(m) => {
                    let base = if m { MATCH_LEN } else { REP_LEN };
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(base + 1) == 0 {
                        self.pbase = base + 2 + 16 * 8 + pos_state * 8;
                        self.limit = 8;
                        self.len = 2 + 8;
                    } else {
                        self.pbase = base + 2 + 2 * 16 * 8;
                        self.limit = 256;
                        self.len = 2 + 8 + 8;
                    }
                    self.symbol = 1;
                    seq = Seq::LenBittree(m);
                }
                Seq::LenBittree(m) => {
                    while self.symbol < self.limit {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        let b = self.bit(self.pbase + self.symbol as usize);
                        self.symbol = (self.symbol << 1) | b;
                    }
                    self.len += self.symbol - self.limit;
                    if m {
                        let ds = if self.len < 6 { self.len - 2 } else { 3 } as usize;
                        self.pbase = DIST_SLOT + 64 * ds;
                        self.symbol = 1;
                        seq = Seq::DistSlot;
                    } else {
                        seq = Seq::Copy;
                    }
                }
                Seq::DistSlot => {
                    while self.symbol < 64 {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        let b = self.bit(self.pbase + self.symbol as usize);
                        self.symbol = (self.symbol << 1) | b;
                    }
                    self.symbol -= 64;
                    if self.symbol < 4 {
                        self.rep0 = self.symbol;
                        seq = Seq::MatchCheck;
                    } else {
                        self.limit = (self.symbol >> 1) - 1;
                        self.rep0 = 2 + (self.symbol & 1);
                        if self.symbol < 14 {
                            self.rep0 <<= self.limit;
                            self.pbase =
                                POS_SPECIAL + self.rep0 as usize - self.symbol as usize - 1;
                            self.symbol = 1;
                            self.offset = 0;
                            seq = Seq::DistModel;
                        } else {
                            self.limit -= 4;
                            seq = Seq::Direct;
                        }
                    }
                }
                Seq::DistModel => {
                    loop {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        let b = self.bit(self.pbase + self.symbol as usize);
                        self.symbol = (self.symbol << 1) | b;
                        if b == 1 {
                            self.rep0 = self.rep0.wrapping_add(1 << self.offset);
                        }
                        self.offset += 1;
                        if self.offset >= self.limit {
                            break;
                        }
                    }
                    seq = Seq::MatchCheck;
                }
                Seq::Direct => {
                    loop {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        self.range >>= 1;
                        self.code = self.code.wrapping_sub(self.range);
                        let t = 0u32.wrapping_sub(self.code >> 31);
                        self.code = self.code.wrapping_add(self.range & t);
                        self.rep0 = self.rep0.wrapping_shl(1).wrapping_add(t.wrapping_add(1));
                        self.limit -= 1;
                        if self.limit == 0 {
                            break;
                        }
                    }
                    self.rep0 = self.rep0.wrapping_shl(4);
                    self.symbol = 0;
                    self.offset = 1;
                    seq = Seq::Align;
                }
                Seq::Align => {
                    while self.offset < 16 {
                        if self.starved(inp, &mut ip, in_size) {
                            break 'out;
                        }
                        if self.bit(POS_ALIGN + (self.offset + self.symbol) as usize) == 1 {
                            self.symbol += self.offset;
                        }
                        self.offset <<= 1;
                    }
                    self.rep0 = self.rep0.wrapping_add(self.symbol);
                    if self.rep0 == u32::MAX {
                        if !eopm_is_valid {
                            ret = Ret::DataError;
                            break 'out;
                        }
                        seq = Seq::Eopm;
                    } else {
                        seq = Seq::MatchCheck;
                    }
                }
                Seq::Eopm => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    ret = if self.code == 0 {
                        Ret::StreamEnd
                    } else {
                        Ret::DataError
                    };
                    break 'out;
                }
                Seq::MatchCheck => {
                    if !dict.distance_valid(self.rep0) {
                        ret = Ret::DataError;
                        break 'out;
                    }
                    seq = Seq::Copy;
                }
                Seq::IsRep0 => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    seq = if self.bit(IS_REP0 + st) == 0 {
                        Seq::IsRep0Long
                    } else {
                        Seq::IsRep1
                    };
                }
                Seq::IsRep0Long => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(IS_REP0_LONG + st * 16 + pos_state) == 0 {
                        self.state = if self.state < 7 { 9 } else { 11 };
                        seq = Seq::ShortRep;
                    } else {
                        seq = Seq::LongRep;
                    }
                }
                Seq::ShortRep => {
                    let b = dict.get(self.rep0);
                    if dict.put_safe(b) {
                        break 'out;
                    }
                    seq = Seq::IsMatch;
                }
                Seq::IsRep1 => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    if self.bit(IS_REP1 + st) == 0 {
                        std::mem::swap(&mut self.rep0, &mut self.rep1);
                        seq = Seq::LongRep;
                    } else {
                        seq = Seq::IsRep2;
                    }
                }
                Seq::IsRep2 => {
                    if self.starved(inp, &mut ip, in_size) {
                        break 'out;
                    }
                    let d = if self.bit(IS_REP2 + st) == 0 {
                        let d = self.rep2;
                        self.rep2 = self.rep1;
                        d
                    } else {
                        let d = self.rep3;
                        self.rep3 = self.rep2;
                        self.rep2 = self.rep1;
                        d
                    };
                    self.rep1 = self.rep0;
                    self.rep0 = d;
                    seq = Seq::LongRep;
                }
                Seq::LongRep => {
                    self.state = if self.state < 7 { 8 } else { 11 };
                    seq = Seq::LenChoice(false);
                }
                Seq::Copy => {
                    if dict.repeat(self.rep0, &mut self.len) {
                        break 'out;
                    }
                    seq = Seq::IsMatch;
                }
            }
        }
        *in_pos = ip;
        self.seq = seq;
        dict.limit = outer_limit;
        if self.uncompressed_size != VLI_UNKNOWN {
            self.uncompressed_size -= (dict.pos - dict_start) as u64;
            if self.uncompressed_size == 0
                && ret == Ret::Ok
                && matches!(seq, Seq::LiteralWrite | Seq::ShortRep | Seq::Copy)
            {
                ret = Ret::DataError;
            }
        }
        if ret == Ret::StreamEnd {
            self.rc_reset();
            self.seq = Seq::IsMatch;
        }
        ret
    }
}

/// `lzma_lzma_lclppb_decode` (lzma_decoder.c 1179-1191): (lc, lp, pb), or `None` where the
/// C returns true.
pub(super) fn lclppb(byte: u8) -> Option<(u32, u32, u32)> {
    if byte > (4 * 5 + 4) * 9 + 8 {
        return None;
    }
    let b = u32::from(byte);
    let pb = b / (9 * 5);
    let b = b - pb * 9 * 5;
    let lp = b / 9;
    let lc = b - lp * 9;
    (lc + lp <= 4).then_some((lc, lp, pb))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum L2Seq {
    Control,
    Uncompressed1,
    Uncompressed2,
    Compressed0,
    Compressed1,
    Properties,
    Lzma,
    Copy,
}

/// `lzma_lzma2_coder` (lzma2_decoder.c 18-56).
struct Lzma2 {
    seq: L2Seq,
    next_seq: L2Seq,
    lzma: Lzma1,
    uncompressed_size: usize,
    compressed_size: usize,
    need_properties: bool,
    need_dictionary_reset: bool,
    lclppb: (u32, u32, u32),
}

impl Lzma2 {
    /// `lzma2_decode` (lzma2_decoder.c 59-231).
    fn decode(&mut self, dict: &mut Dict, inp: &[u8], in_pos: &mut usize, in_size: usize) -> Ret {
        while *in_pos < in_size || self.seq == L2Seq::Lzma {
            match self.seq {
                L2Seq::Control => {
                    let control = inp[*in_pos];
                    *in_pos += 1;
                    if control == 0x00 {
                        return Ret::StreamEnd;
                    }
                    if control >= 0xE0 || control == 1 {
                        self.need_properties = true;
                        self.need_dictionary_reset = true;
                    } else if self.need_dictionary_reset {
                        return Ret::DataError;
                    }
                    if control >= 0x80 {
                        self.uncompressed_size = usize::from(control & 0x1F) << 16;
                        self.seq = L2Seq::Uncompressed1;
                        if control >= 0xC0 {
                            self.need_properties = false;
                            self.next_seq = L2Seq::Properties;
                        } else if self.need_properties {
                            return Ret::DataError;
                        } else {
                            self.next_seq = L2Seq::Lzma;
                            if control >= 0xA0 {
                                let (lc, lp, pb) = self.lclppb;
                                self.lzma.reset(lc, lp, pb);
                            }
                        }
                    } else {
                        if control > 2 {
                            return Ret::DataError;
                        }
                        self.seq = L2Seq::Compressed0;
                        self.next_seq = L2Seq::Copy;
                    }
                    if self.need_dictionary_reset {
                        self.need_dictionary_reset = false;
                        dict.need_reset = true;
                        return Ret::Ok;
                    }
                }
                L2Seq::Uncompressed1 => {
                    self.uncompressed_size += usize::from(inp[*in_pos]) << 8;
                    *in_pos += 1;
                    self.seq = L2Seq::Uncompressed2;
                }
                L2Seq::Uncompressed2 => {
                    self.uncompressed_size += usize::from(inp[*in_pos]) + 1;
                    *in_pos += 1;
                    self.seq = L2Seq::Compressed0;
                    self.lzma
                        .set_uncompressed(self.uncompressed_size as u64, false);
                }
                L2Seq::Compressed0 => {
                    self.compressed_size = usize::from(inp[*in_pos]) << 8;
                    *in_pos += 1;
                    self.seq = L2Seq::Compressed1;
                }
                L2Seq::Compressed1 => {
                    self.compressed_size += usize::from(inp[*in_pos]) + 1;
                    *in_pos += 1;
                    self.seq = self.next_seq;
                }
                L2Seq::Properties => {
                    let b = inp[*in_pos];
                    *in_pos += 1;
                    let Some(p) = lclppb(b) else {
                        return Ret::DataError;
                    };
                    self.lclppb = p;
                    self.lzma.reset(p.0, p.1, p.2);
                    self.seq = L2Seq::Lzma;
                }
                L2Seq::Lzma => {
                    let in_start = *in_pos;
                    let in_limit = *in_pos + (in_size - *in_pos).min(self.compressed_size + 1);
                    let ret = self.lzma.decode(dict, inp, in_pos, in_limit);
                    let used = *in_pos - in_start;
                    if used > self.compressed_size {
                        return Ret::DataError;
                    }
                    self.compressed_size -= used;
                    if ret != Ret::StreamEnd {
                        return ret;
                    }
                    if self.compressed_size != 0 {
                        return Ret::DataError;
                    }
                    self.seq = L2Seq::Control;
                }
                L2Seq::Copy => {
                    dict.write(inp, in_pos, in_size, &mut self.compressed_size);
                    if self.compressed_size != 0 {
                        return Ret::Ok;
                    }
                    self.seq = L2Seq::Control;
                }
            }
        }
        Ret::Ok
    }
}

/// The LZ decoder (`lzma_coder` of lz_decoder.c) with LZMA2 inside, the last coder of
/// every chain.
pub(super) struct LzDecoder {
    dict: Dict,
    lz: Lzma2,
}

impl LzDecoder {
    /// `lzma_lz_decoder_init` + `lzma2_decoder_init` for an LZMA2 dictionary size; the
    /// caller has passed the memory limit test. The C's `SIZE_MAX` test cannot fail on a
    /// 64-bit build.
    pub(super) fn new(dict_size: u32) -> Self {
        let d = (dict_size as usize).max(4096);
        let d = (d + 15) & !15;
        let size = d + 2 * REPEAT_MAX;
        let mut dict = Dict {
            buf: vec![0; size],
            pos: 0,
            full: 0,
            limit: 0,
            size,
            has_wrapped: false,
            need_reset: false,
        };
        dict.reset();
        Self {
            dict,
            lz: Lzma2 {
                seq: L2Seq::Control,
                next_seq: L2Seq::Control,
                lzma: Lzma1::new(),
                uncompressed_size: 0,
                compressed_size: 0,
                need_properties: true,
                need_dictionary_reset: true,
                lclppb: (0, 0, 0),
            },
        }
    }

    /// `decode_buffer` (lz_decoder.c 58-145; `lz_decode` calls it when this coder is
    /// last, which LZMA2 always is).
    pub(super) fn code(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
    ) -> Ret {
        let dict = &mut self.dict;
        loop {
            if dict.pos == dict.size {
                dict.pos = REPEAT_MAX;
                dict.has_wrapped = true;
                let s = dict.size;
                dict.buf.copy_within(s - REPEAT_MAX..s, 0);
            }
            let dict_start = dict.pos;
            dict.limit = dict.pos + (out_size - *out_pos).min(dict.size - dict.pos);
            let ret = self.lz.decode(dict, inp, in_pos, in_size);
            let copy = dict.pos - dict_start;
            out[*out_pos..*out_pos + copy].copy_from_slice(&dict.buf[dict_start..dict.pos]);
            *out_pos += copy;
            if dict.need_reset {
                dict.reset();
                if ret != Ret::Ok || *out_pos == out_size {
                    return ret;
                }
            } else if ret != Ret::Ok || *out_pos == out_size || dict.pos < dict.size {
                return ret;
            }
        }
    }
}
