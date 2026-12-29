//! The encoding side of CRAM's building blocks (htslib 1.25): the varint writers of
//! `cram_io.c` (`itf8_put`, `ltf8_put`, `itf8_size`), blocks being filled (`cram_block`
//! with its bit cursor, `store_bits_MSB` of `cram_codecs.c`), the value statistics of
//! `cram_stats.c`, the encoders of `cram_codecs.c` (EXTERNAL, HUFFMAN with one symbol,
//! BETA, BYTE_ARRAY_LEN, BYTE_ARRAY_STOP), and the block compressor with its learning
//! metrics (`cram_compress_block3`, `cram_compress_by_method`, `cram_new_metrics`,
//! `reset_metrics` of `cram_io.c`).
//!
//! C's `double` to `int` conversions of the metrics are reproduced as x86-64 does them
//! ([`c_dtoi`]); its `size_t` to `int` stores wrap.

use super::codecs::{E_BETA, E_BYTE_ARRAY_LEN, E_BYTE_ARRAY_STOP, E_EXTERNAL, E_HUFFMAN};
use super::quick::FastMap;
use crate::codecs::rans_nx16::{Facts, same_as_order};
use crate::codecs::utils::hist8;
use crate::codecs::{CodecError, flags::SIMD_AUTO};
use crate::log::Log;
use crate::tpool::{Pool, Ticket};
use std::sync::Arc;

/// `MAX_STAT_VAL`.
const MAX_STAT_VAL: i64 = 1024;

// Internal block methods (`enum cram_block_method_int`, cram_structs.h:201-247).
pub const M_RAW: u32 = 0;
pub const M_GZIP: u32 = 1;
pub const M_BZIP2: u32 = 2;
pub const M_LZMA: u32 = 3;
pub const M_RANS0: u32 = 4;
pub const M_RANS_PR0: u32 = 5;
pub const M_ARITH_PR0: u32 = 6;
pub const M_FQZ: u32 = 7;
pub const M_TOK3: u32 = 8;
pub const M_GZIP_RLE: u32 = 11;
pub const M_GZIP_1: u32 = 12;
pub const M_FQZ_B: u32 = 13;
pub const M_FQZ_C: u32 = 14;
pub const M_FQZ_D: u32 = 15;
pub const M_RANS1: u32 = 16;
pub const M_RANS_PR1: u32 = 17;
pub const M_RANS_PR64: u32 = 18;
pub const M_RANS_PR9: u32 = 19;
pub const M_RANS_PR128: u32 = 20;
pub const M_RANS_PR129: u32 = 21;
pub const M_RANS_PR192: u32 = 22;
pub const M_RANS_PR193: u32 = 23;
pub const M_TOKA: u32 = 24;
pub const M_ARITH_PR1: u32 = 25;
pub const M_ARITH_PR64: u32 = 26;
pub const M_ARITH_PR9: u32 = 27;
pub const M_ARITH_PR128: u32 = 28;
pub const M_ARITH_PR129: u32 = 29;
pub const M_ARITH_PR192: u32 = 30;
pub const M_ARITH_PR193: u32 = 31;

/// `CRAM_MAX_METHOD`.
const MAX_METHOD: usize = 32;
/// `NTRIALS`, `TRIAL_SPAN` (cram_io.c:118-119).
const NTRIALS: i32 = 3;
const TRIAL_SPAN: i32 = 70;

/// zlib strategies as C passes them.
const Z_DEFAULT_STRATEGY: i32 = 0;
const Z_FILTERED: i32 = 1;
const Z_RLE: i32 = 3;

/// The method written to the file for an internal one (`methmap` of
/// `cram_compress_block3`, cram_io.c:1687-1697).
const METHMAP: [u8; 32] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 0, 0, 1, 1, 7, 7, 7, 4, 5, 5, 5, 5, 5, 5, 5, 8, 6, 6, 6, 6, 6, 6, 6,
];

/// `cram_block_method2str` (cram_io.c:2085-2120) for the internal methods.
pub fn method2str(m: u32) -> &'static str {
    match m {
        M_RAW => "RAW",
        M_GZIP => "GZIP",
        M_BZIP2 => "BZIP2",
        M_LZMA => "LZMA",
        M_RANS0 => "RANS0",
        M_RANS1 => "RANS1",
        M_GZIP_RLE => "GZIP_RLE",
        M_GZIP_1 => "GZIP_1",
        M_FQZ => "FQZ",
        M_FQZ_B => "FQZ_b",
        M_FQZ_C => "FQZ_c",
        M_FQZ_D => "FQZ_d",
        M_RANS_PR0 => "RANS_PR0",
        M_RANS_PR1 => "RANS_PR1",
        M_RANS_PR64 => "RANS_PR64",
        M_RANS_PR9 => "RANS_PR9",
        M_RANS_PR128 => "RANS_PR128",
        M_RANS_PR129 => "RANS_PR129",
        M_RANS_PR192 => "RANS_PR192",
        M_RANS_PR193 => "RANS_PR193",
        M_TOK3 => "TOK3_R",
        M_TOKA => "TOK3_A",
        M_ARITH_PR0 => "ARITH_PR0",
        M_ARITH_PR1 => "ARITH_PR1",
        M_ARITH_PR64 => "ARITH_PR64",
        M_ARITH_PR9 => "ARITH_PR9",
        M_ARITH_PR128 => "ARITH_PR128",
        M_ARITH_PR129 => "ARITH_PR129",
        M_ARITH_PR192 => "ARITH_PR192",
        M_ARITH_PR193 => "ARITH_PR193",
        _ => "?",
    }
}

/// C's conversion of a `double` to `int` as x86-64 makes it (`cvttsd2si`): truncation
/// toward zero, and `INT_MIN` for a value outside the range (undefined in C, but this is
/// what both the Linux and the Windows builds do).
pub fn c_dtoi(d: f64) -> i32 {
    if d.is_nan() || d >= 2_147_483_648.0 || d <= -2_147_483_649.0 {
        i32::MIN
    } else {
        d as i32
    }
}

/// `itf8_put` (cram_io.c:271-307): the bytes of `val`.
pub fn itf8_put(out: &mut Vec<u8>, val: i32) -> usize {
    let v = val as u32;
    if v & !0x7f == 0 {
        out.push(v as u8);
        1
    } else if v & !0x3fff == 0 {
        out.extend_from_slice(&[((v >> 8) | 0x80) as u8, v as u8]);
        2
    } else if v & !0x1f_ffff == 0 {
        out.extend_from_slice(&[((v >> 16) | 0xc0) as u8, (v >> 8) as u8, v as u8]);
        3
    } else if v & !0x0fff_ffff == 0 {
        out.extend_from_slice(&[
            ((v >> 24) | 0xe0) as u8,
            (v >> 16) as u8,
            (v >> 8) as u8,
            v as u8,
        ]);
        4
    } else {
        out.extend_from_slice(&[
            (0xf0 | ((v >> 28) & 0xff)) as u8,
            (v >> 20) as u8,
            (v >> 12) as u8,
            (v >> 4) as u8,
            (v & 0x0f) as u8,
        ]);
        5
    }
}

/// `ltf8_put` (cram_io.c:309-378).
pub fn ltf8_put(out: &mut Vec<u8>, val: i64) -> usize {
    let v = val as u64;
    let fits = |bits: u32| v & !((1u64 << bits) - 1) == 0;
    let (n, lead): (usize, u64) = if fits(7) {
        out.push(v as u8);
        return 1;
    } else if fits(14) {
        (2, 0x80)
    } else if fits(21) {
        (3, 0xc0)
    } else if fits(28) {
        (4, 0xe0)
    } else if fits(35) {
        (5, 0xf0)
    } else if fits(42) {
        (6, 0xf8)
    } else if fits(49) {
        (7, 0xfc)
    } else if fits(56) {
        (8, 0xfe)
    } else {
        out.push(0xff);
        out.extend_from_slice(&v.to_be_bytes());
        return 9;
    };
    let shift = 8 * (n - 1);
    out.push(((v >> shift) | lead) as u8);
    for k in (0..n - 1).rev() {
        out.push((v >> (8 * k)) as u8);
    }
    n
}

/// `itf8_size(int64_t)` of `cram_io.c` (the `varint_size` of CRAM 2 and 3).
pub fn itf8_size(v: i64) -> i32 {
    if v & !0x7f == 0 {
        1
    } else if v & !0x3fff == 0 {
        2
    } else if v & !0x1f_ffff == 0 {
        3
    } else if v & !0x0fff_ffff == 0 {
        4
    } else {
        5
    }
}

/// A `cram_block` being written: bytes appended, or bits stored MSB first (the CORE
/// block); after compression `data` holds what is written.
#[derive(Debug, Clone)]
pub struct EBlock {
    /// Internal method until the block is compressed, the file's method after.
    pub method: u32,
    pub content_type: u8,
    pub content_id: i32,
    pub data: Vec<u8>,
    pub comp_size: i32,
    pub uncomp_size: i32,
    byte: usize,
    bit: i32,
    /// `data` for the worker threads, if a worker made the block ([`EBlock::share`]).
    shared: Option<Arc<Vec<u8>>>,
    tried: Tried,
}

/// How a block may be compressed: internal method, level, strategy.
type Way = (u32, i32, i32);

/// What the worker threads of `-@` make of a block, for the ways [`compress_block`] is
/// expected to try. `compress_block` itself stays what it is: it takes a result from here
/// where it would call the codec, and calls the codec when there is none (or when the codec
/// failed or had something to say, so that it says it now). The choice between the methods,
/// which depends on the containers before, is made in the order it always was.
#[derive(Default)]
struct Tried(Vec<(Way, Ticket<Option<Vec<u8>>>)>);

impl std::fmt::Debug for Tried {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.0.iter().map(|t| t.0)).finish()
    }
}

impl Clone for Tried {
    /// A copy of a block is compressed anew.
    fn clone(&self) -> Self {
        Self::default()
    }
}

/// The ways [`compress_block`] will try, by the state of the metrics before the call. (Were
/// this ever wrong, it would cost time and nothing else.)
fn ways(ctx: Ctx, usz: i32, metrics: Option<&Metrics>, method: i32, level: i32) -> Vec<Way> {
    let level = if level == -1 { ctx.level } else { level };
    if method == M_RAW as i32 || level == 0 || usz == 0 {
        return Vec::new();
    }
    let level_of = |m: u32| if m == M_GZIP_1 { 1 } else { level };
    let Some(x) = metrics else {
        return vec![(M_GZIP, level, Z_FILTERED)];
    };
    if x.trial <= 0 && !x.is_far(usz) && x.next_trial > 1 {
        return vec![(x.method, level_of(x.method), x.strat)];
    }
    let mut set = method as u32;
    if x.revised_method != 0 {
        set = x.revised_method;
    }
    if set & (1 << M_GZIP_RLE) != 0 && set & (1 << M_GZIP_1) != 0 {
        set &= !(1 << M_GZIP_RLE);
    }
    (0..MAX_METHOD as u32)
        .filter(|m| set & (1 << m) != 0)
        .map(|m| (m, level_of(m), strat_of(m, ctx.major)))
        .collect()
}

impl EBlock {
    /// Has the workers of `pool` do what [`compress_block`], called with the same arguments,
    /// is going to need. False when that is not known yet; else `metrics` is then as the next
    /// block will find it.
    pub fn hand_out(
        &mut self,
        pool: &Pool,
        ctx: &Ctx,
        fqz: &Arc<FqzInput>,
        metrics: Option<&mut Outlook>,
        method: i32,
        level: i32,
    ) -> bool {
        if self.method != M_RAW {
            return true;
        }
        let known = metrics.as_ref().is_none_or(|o| o.known);
        let now = metrics.as_ref().map(|o| &o.x);
        let mut ways = ways(*ctx, self.uncomp_size, now, method, level);
        if ways.is_empty() {
            return true;
        }
        if let Some(o) = metrics {
            o.pass(self.uncomp_size);
        }
        if !known {
            return false;
        }
        // a block may come twice, the metrics being further on
        ways.retain(|w| self.tried.0.iter().all(|t| t.0 != *w));
        if ways.is_empty() {
            return true;
        }
        self.share();
        let Some(data) = &self.shared else {
            return true;
        };
        for w in ways {
            let (data, fqz) = (Arc::clone(data), Arc::clone(fqz));
            let job = pool.submit(move || {
                let mut said = Vec::new();
                let mut log = Log::new(&mut said);
                let r = compress_by_method(Some(&fqz), &data, w.0, w.1, w.2, &mut log);
                r.ok().flatten().filter(|_| said.is_empty())
            });
            self.tried.0.push((w, job));
        }
        true
    }

    /// Are the workers done with it?
    pub fn is_ready(&self) -> bool {
        self.tried.0.iter().all(|t| t.1.is_ready())
    }

    /// Makes the copy of the data that [`EBlock::hand_out`] gives to the workers, once the
    /// block is complete.
    pub fn share(&mut self) {
        if self.shared.is_none() {
            self.shared = Some(Arc::new(self.data.clone()));
        }
    }

    /// The block is compressed: what was for the workers goes.
    pub fn settled(&mut self) {
        self.shared = None;
        self.tried = Tried::default();
    }

    /// [`compress_by_method`] of this block, by a worker if it was handed out.
    fn compressed(
        &mut self,
        fqz: Option<&FqzInput>,
        (method, level, strat): Way,
        log: &mut Log<'_>,
    ) -> Result<Option<Vec<u8>>, Refused> {
        let way = (method, level, strat);
        if let Some(i) = self.tried.0.iter().position(|t| t.0 == way)
            && let Ok(Some(v)) = self.tried.0.swap_remove(i).1.wait()
        {
            return Ok(Some(v));
        }
        compress_by_method(fqz, &self.data, method, level, strat, log)
    }

    /// `cram_new_block(type, id)`.
    pub fn new(content_type: u8, content_id: i32) -> Self {
        Self {
            method: M_RAW,
            content_type,
            content_id,
            data: Vec::new(),
            comp_size: 0,
            uncomp_size: 0,
            byte: 0,
            bit: 7,
            shared: None,
            tried: Tried::default(),
        }
    }

    /// `BLOCK_UPLEN`: the size of the appended data (`b->byte`), as both sizes.
    pub fn uplen(&mut self) {
        self.uncomp_size = self.data.len() as i32;
        self.comp_size = self.uncomp_size;
    }

    /// `store_bits_MSB(block, val, nbits)` (cram_codecs.c:260-315).
    pub fn store_bits(&mut self, val: u64, mut nbits: i32) {
        if self.data.is_empty() {
            // the first allocation zeroes the first byte
            self.data.push(0);
        }
        if nbits <= self.bit + 1 {
            let sh = (self.bit + 1 - nbits) as u32;
            self.data[self.byte] |= val.checked_shl(sh).unwrap_or(0) as u8;
            self.bit -= nbits;
            if self.bit == -1 {
                self.bit = 7;
                self.byte += 1;
                self.set_byte_zero();
            }
            return;
        }
        nbits -= self.bit + 1;
        self.data[self.byte] |= val.checked_shr(nbits as u32).unwrap_or(0) as u8;
        self.bit = 7;
        self.byte += 1;
        self.set_byte_zero();
        let mut mask: u32 = 1u32.wrapping_shl((nbits - 1) as u32);
        loop {
            if val & u64::from(mask) != 0 {
                self.data[self.byte] |= 1 << self.bit;
            }
            self.bit -= 1;
            if self.bit == -1 {
                self.bit = 7;
                self.byte += 1;
                self.set_byte_zero();
            }
            mask >>= 1;
            nbits -= 1;
            if nbits == 0 {
                break;
            }
        }
    }

    fn set_byte_zero(&mut self) {
        if self.data.len() <= self.byte {
            self.data.resize(self.byte + 1, 0);
        } else {
            self.data[self.byte] = 0;
        }
    }

    /// The size of a CORE block: `byte + (bit < 7)` (cram_encode.c:1121); its data is cut
    /// to that.
    pub fn finish_bits(&mut self) {
        let n = self.byte + usize::from(self.bit < 7);
        self.data.truncate(n);
        self.uncomp_size = n as i32;
        self.comp_size = n as i32;
    }
}

/// `cram_stats`: frequencies of small values, a hash for the others (`m_i2i`, 64-bit
/// keys).
#[derive(Debug, Clone)]
pub struct Stats {
    freqs: Vec<i32>,
    h: Option<FastMap<i64, i32>>,
    /// Set by [`Stats::encoding`].
    pub nvals: i32,
}

impl Default for Stats {
    fn default() -> Self {
        Self {
            freqs: vec![0; MAX_STAT_VAL as usize],
            h: None,
            nvals: 0,
        }
    }
}

impl Stats {
    /// `cram_stats_add`.
    #[inline]
    pub fn add(&mut self, val: i64) {
        if let Some(f) = usize::try_from(val)
            .ok()
            .and_then(|v| self.freqs.get_mut(v))
        {
            *f += 1;
        } else {
            *self
                .h
                .get_or_insert_with(FastMap::default)
                .entry(val)
                .or_insert(0) += 1;
        }
    }

    /// `cram_stats_add` of each of these letters (none above 127).
    pub fn add_bytes(&mut self, b: &[u8]) {
        for (f, n) in self.freqs.iter_mut().zip(hist8(b)) {
            *f += n as i32;
        }
    }

    /// `cram_stats_del`.
    pub fn del(&mut self, val: i64, log: &mut Log<'_>) {
        if (0..MAX_STAT_VAL).contains(&val) {
            self.freqs[val as usize] -= 1;
            return;
        }
        if let Some(h) = self.h.as_mut()
            && let Some(n) = h.get_mut(&val)
        {
            *n -= 1;
            if *n == 0 {
                h.remove(&val);
            }
            return;
        }
        log.warning(
            "cram_stats_del",
            format!("Failed to remove val {val} from cram_stats"),
        );
    }

    /// `cram_stats_encoding`: counts the distinct values; HUFFMAN (zero bits) for at most
    /// one, EXTERNAL otherwise.
    pub fn encoding(&mut self) -> i32 {
        let n = self.freqs.iter().filter(|&&f| f != 0).count()
            + self.h.as_ref().map_or(0, FastMap::len);
        self.nvals = n as i32;
        if n <= 1 { E_HUFFMAN } else { E_EXTERNAL }
    }

    /// The single value of a one-value table (the HUFFMAN symbol, as `int`).
    fn only_value(&self) -> Option<i32> {
        if let Some(i) = self.freqs.iter().position(|&f| f != 0) {
            return Some(i as i32);
        }
        self.h.as_ref()?.keys().next().map(|&k| k as i32)
    }

    /// The smallest and largest value (`cram_beta_encode_init`'s scan, as `int`).
    fn min_max(&self) -> (i64, i64) {
        let (mut lo, mut hi) = (i64::from(i32::MAX), i64::from(i32::MIN));
        for (i, &f) in self.freqs.iter().enumerate() {
            if f != 0 {
                lo = lo.min(i as i64);
                hi = i as i64;
            }
        }
        if let Some(h) = &self.h {
            for &k in h.keys() {
                let i = i64::from(k as i32);
                lo = lo.min(i);
                hi = hi.max(i);
            }
        }
        (lo, hi)
    }
}

/// What an encoder is fed (`enum cram_external_type`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Opt {
    Int,
    Byte,
}

/// An encoder (`cram_codec` built by `cram_encoder_init`).
#[derive(Debug, Clone)]
pub enum Enc {
    External {
        id: i32,
        opt: Opt,
    },
    /// A one-symbol table: every value costs zero bits.
    Huffman {
        symbol: i32,
    },
    Beta {
        offset: i32,
        nbits: i32,
    },
    ByteArrayLen {
        len: Box<Enc>,
        val: Box<Enc>,
    },
    ByteArrayStop {
        stop: u8,
        id: i32,
    },
}

/// Why an encoder could not be made: C's message is logged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InitFail;

impl Enc {
    /// `cram_encoder_init(codec, st, option, dat)` for the codecs the writer picks from
    /// statistics: `None` when the table is empty (C returns NULL, no codec is stored).
    pub fn from_stats(
        codec: i32,
        st: &Stats,
        opt: Opt,
        id: i32,
        log: &mut Log<'_>,
    ) -> Result<Option<Enc>, InitFail> {
        if st.nvals == 0 {
            return Ok(None);
        }
        match codec {
            E_HUFFMAN => match st.only_value() {
                Some(symbol) if st.nvals == 1 => Ok(Some(Enc::Huffman { symbol })),
                _ => {
                    // cram_stats_encoding never gives HUFFMAN for more than one value
                    log.error(
                        "cram_encoder_init",
                        "Unable to initialise codec of type HUFFMAN",
                    );
                    Err(InitFail)
                }
            },
            E_BETA => Self::beta(st.min_max(), opt, log).map(Some),
            _ => Ok(Some(Enc::External { id, opt })),
        }
    }

    /// `cram_beta_encode_init` with the range given (`dat`) or found in the statistics.
    pub fn beta(
        (min_val, max_val): (i64, i64),
        opt: Opt,
        log: &mut Log<'_>,
    ) -> Result<Enc, InitFail> {
        let fail = |log: &mut Log<'_>| {
            log.error(
                "cram_encoder_init",
                "Unable to initialise codec of type BETA",
            );
            InitFail
        };
        if max_val < min_val {
            return Err(fail(log));
        }
        let mut range = max_val.wrapping_sub(min_val);
        if opt == Opt::Int && (max_val > i64::from(u32::MAX) || range > i64::from(u32::MAX)) {
            return Err(fail(log));
        }
        let mut len = 0;
        while range != 0 {
            len += 1;
            range >>= 1;
        }
        Ok(Enc::Beta {
            offset: min_val.wrapping_neg() as i32,
            nbits: len,
        })
    }

    /// The `codec` number written in the header.
    fn number(&self) -> i32 {
        match self {
            Enc::External { .. } => E_EXTERNAL,
            Enc::Huffman { .. } => E_HUFFMAN,
            Enc::Beta { .. } => E_BETA,
            Enc::ByteArrayLen { .. } => E_BYTE_ARRAY_LEN,
            Enc::ByteArrayStop { .. } => E_BYTE_ARRAY_STOP,
        }
    }

    /// The `store` method: the codec's description, after `prefix` (a data series name).
    pub fn store(&self, out: &mut Vec<u8>, prefix: Option<&[u8]>) {
        if let Some(p) = prefix {
            out.extend_from_slice(p);
        }
        let mut body = Vec::new();
        match self {
            Enc::External { id, .. } => {
                itf8_put(&mut body, *id);
            }
            Enc::Huffman { symbol } => {
                itf8_put(&mut body, 1);
                itf8_put(&mut body, *symbol);
                itf8_put(&mut body, 1);
                itf8_put(&mut body, 0);
            }
            Enc::Beta { offset, nbits } => {
                itf8_put(&mut body, *offset);
                itf8_put(&mut body, *nbits);
            }
            Enc::ByteArrayLen { len, val } => {
                len.store(&mut body, None);
                val.store(&mut body, None);
            }
            Enc::ByteArrayStop { stop, id } => {
                body.push(*stop);
                itf8_put(&mut body, *id);
            }
        }
        itf8_put(out, self.number());
        itf8_put(out, body.len() as i32);
        out.extend_from_slice(&body);
    }
}

/// `cram_metrics` (cram_structs.h:270-291).
#[derive(Debug, Clone)]
pub struct Metrics {
    pub trial: i32,
    pub next_trial: i32,
    pub consistency: i32,
    pub sz: [i32; MAX_METHOD],
    pub input_avg_sz: i32,
    pub input_avg_delta: i32,
    pub method: u32,
    pub revised_method: u32,
    pub strat: i32,
    pub cnt: [i32; MAX_METHOD],
    pub extra: [f64; MAX_METHOD],
    pub unpackable: bool,
}

impl Default for Metrics {
    /// `cram_new_metrics`.
    fn default() -> Self {
        Self {
            trial: NTRIALS - 1,
            next_trial: TRIAL_SPAN / 2,
            consistency: 0,
            sz: [0; MAX_METHOD],
            input_avg_sz: 0,
            input_avg_delta: 0,
            method: M_RAW,
            revised_method: 0,
            strat: 0,
            cnt: [0; MAX_METHOD],
            extra: [0.0; MAX_METHOD],
            unpackable: false,
        }
    }
}

impl Metrics {
    /// One entry of `reset_metrics` (cram_io.c:3965-3992, no thread pool).
    pub fn reset(&mut self) {
        self.trial = NTRIALS;
        self.next_trial = TRIAL_SPAN;
        self.revised_method = 0;
        self.unpackable = false;
        self.sz = [0; MAX_METHOD];
    }

    /// Is a block of this size so unlike those before it that the methods are tried anew?
    fn is_far(&self, usz: i32) -> bool {
        let avg = self.input_avg_sz;
        avg != 0
            && (usz / 4 - 750 > avg || usz < avg / 4 - 750)
            && abs_i32(usz.wrapping_sub(avg)) / 10 > self.input_avg_delta
    }

    /// Takes the size of a block into the averages.
    fn note_size(&mut self, usz: i32) {
        self.input_avg_delta = c_dtoi(
            0.9 * f64::from(
                self.input_avg_delta
                    .wrapping_add(abs_i32(usz.wrapping_sub(self.input_avg_sz))),
            ),
        );
        self.input_avg_sz = c_dtoi(f64::from(self.input_avg_sz) + f64::from(usz) * 0.2);
        self.input_avg_sz = c_dtoi(f64::from(self.input_avg_sz) * 0.8);
    }
}

/// What the metrics will be when it is a block's turn, the blocks before it being under way.
/// What a trial will find nobody can say: a block behind the end of one waits for it, for
/// done by every method its work would be thrown away but for one.
#[derive(Debug, Clone)]
pub struct Outlook {
    x: Metrics,
    known: bool,
}

impl Outlook {
    pub fn of(x: &Metrics) -> Self {
        Self {
            x: x.clone(),
            known: true,
        }
    }

    /// [`Metrics::reset`] comes before the next block: it is one of a trial.
    pub fn reset(&mut self) {
        self.x.reset();
        self.known = true;
    }

    /// A block of this size is compressed ([`compress_block`]).
    fn pass(&mut self, usz: i32) {
        let x = &mut self.x;
        if x.is_far(usz) {
            x.next_trial = 0;
        }
        if x.trial <= 0 {
            x.next_trial -= 1;
        }
        if x.trial > 0 || x.next_trial <= 0 {
            if x.next_trial <= 0 {
                x.next_trial = TRIAL_SPAN;
                x.trial = NTRIALS;
            }
            x.trial -= 1;
            self.known &= x.trial > 0;
        }
        x.note_size(usz);
    }
}

/// The writer settings block compression reads.
#[derive(Debug, Clone, Copy)]
pub struct Ctx {
    /// `fd->level`.
    pub level: i32,
    /// CRAM major version.
    pub major: u8,
    pub use_bz2: bool,
    pub use_lzma: bool,
}

/// The per-record lengths and flags FQZ needs (`cram_compress_by_method`, cram_io.c:
/// 1543-1560).
#[derive(Debug, Clone, Default)]
pub struct FqzInput {
    pub lens: Vec<u32>,
    pub flags: Vec<u32>,
}

/// A compression C's behaviour does not define (refused, ledger D4); the message is
/// logged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Refused;

fn codec_result(
    r: Result<Vec<u8>, CodecError>,
    log: &mut Log<'_>,
) -> Result<Option<Vec<u8>>, Refused> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(CodecError::Undefined(w)) => {
            log.error(
                "cram_compress_block",
                format!("undefined behaviour in the C code refused: {w}"),
            );
            Err(Refused)
        }
        Err(_) => Ok(None),
    }
}

/// `cram_compress_by_method`: `Ok(None)` where C returns NULL.
fn compress_by_method(
    fqz: Option<&FqzInput>,
    input: &[u8],
    method: u32,
    level: i32,
    strat: i32,
    log: &mut Log<'_>,
) -> Result<Option<Vec<u8>>, Refused> {
    match method {
        M_GZIP | M_GZIP_RLE | M_GZIP_1 => {
            // libdeflate_deflate (cram_io.c:862-892)
            let Some(lvl) = crate::deflate::cram_libdeflate_level(level, strat == Z_RLE) else {
                log.error(
                    "libdeflate_deflate",
                    "a compression level whose libdeflate level C cannot compute is refused",
                );
                return Err(Refused);
            };
            let room = (input.len() as f64 * 1.05 + 100.0) as usize;
            match crate::deflate::gzip_compress(lvl, input, room) {
                Some(v) if !v.is_empty() => Ok(Some(v)),
                _ => {
                    log.error(
                        "libdeflate_deflate",
                        "Call to libdeflate_gzip_compress failed",
                    );
                    Ok(None)
                }
            }
        }
        M_BZIP2 => match crate::codecs::bzip2::bz2_compress_cram(input, level) {
            Ok(v) => Ok(Some(v)),
            Err(crate::codecs::bzip2::Bz2Error::Undefined(w)) => {
                log.error(
                    "cram_compress_block",
                    format!("undefined behaviour in the C code refused: {w}"),
                );
                Err(Refused)
            }
            Err(_) => Ok(None),
        },
        // D17: C's fqz_compress reverses the qualities of reverse reads in the block itself
        // and, when it fails (a record without qualities), returns before it puts them back
        // (fqzcomp_qual.c:1085-1105, 1117-1121, 1196-1215); the methods tried after it then
        // store them reversed. The port leaves the block as it is.
        M_FQZ | M_FQZ_B | M_FQZ_C | M_FQZ_D => {
            let Some(f) = fqz else { return Ok(None) };
            codec_result(
                crate::codecs::fqz_compress(strat & 0xff, &f.lens, &f.flags, input, strat >> 8),
                log,
            )
        }
        M_RANS0 | M_RANS1 => codec_result(
            crate::codecs::rans_compress(input, i32::from(method != M_RANS0)),
            log,
        ),
        M_RANS_PR0 | M_RANS_PR1..=M_RANS_PR193 => {
            let m = pr_order(method, M_RANS_PR0, M_RANS_PR1);
            codec_result(
                crate::codecs::rans_nx16::rans_compress_4x16(input, m | SIMD_AUTO),
                log,
            )
        }
        M_ARITH_PR0 | M_ARITH_PR1..=M_ARITH_PR193 => {
            let m = pr_order(method, M_ARITH_PR0, M_ARITH_PR1);
            codec_result(crate::codecs::arith::arith_compress(input, m), log)
        }
        M_TOK3 | M_TOKA => {
            let lev = if method == M_TOK3 && level > 3 {
                3
            } else {
                level
            };
            codec_result(
                crate::codecs::tok3_encode_names(input, lev, strat != 0),
                log,
            )
        }
        // RAW, and LZMA (refused when the option is set, ledger D8)
        _ => Ok(None),
    }
}

/// `methmap[] = { 1, 64, 9, 128, 129, 192, 193 }` of the PR methods.
fn pr_order(method: u32, m0: u32, m1: u32) -> i32 {
    const MAP: [i32; 7] = [1, 64, 9, 128, 129, 192, 193];
    if method == m0 {
        0
    } else {
        MAP[(method - m1) as usize]
    }
}

/// The strategy a method is tried with.
fn strat_of(m: u32, major: u8) -> i32 {
    let v = i32::from(major);
    match m {
        M_GZIP => Z_FILTERED,
        M_GZIP_1 => Z_DEFAULT_STRATEGY,
        M_GZIP_RLE => Z_RLE,
        M_FQZ => v,
        M_FQZ_B => v + 256,
        M_FQZ_C => v + 2 * 256,
        M_FQZ_D => v + 3 * 256,
        M_TOKA => 1,
        _ => 0,
    }
}

/// `meth_cost` of cram_io.c:1860-1895.
const METH_COST: [f64; 32] = [
    1.0, 1.04, 1.07, 1.08, 1.00, 1.00, 1.04, 1.05, 1.05, 1.00, 1.00, 1.01, 1.01, 1.05, 1.05, 1.05,
    1.01, 1.01, 1.00, 1.03, 1.00, 1.01, 1.00, 1.01, 1.07, 1.04, 1.04, 1.04, 1.03, 1.04, 1.04, 1.04,
];

fn abs_i32(a: i32) -> i32 {
    if a >= 0 { a } else { a.wrapping_neg() }
}

/// `cram_compress_block2(fd, s, b, metrics, method, level)` (cram_io.c:1675-2063); level
/// -1 is the writer's. The block keeps its data when no method makes it smaller; its
/// method is the file's afterwards.
#[allow(clippy::too_many_lines)]
pub fn compress_block(
    ctx: &Ctx,
    fqz: Option<&FqzInput>,
    b: &mut EBlock,
    metrics: Option<&mut Metrics>,
    method: i32,
    level: i32,
    log: &mut Log<'_>,
) -> Result<(), Refused> {
    compress_block3(*ctx, fqz, b, metrics, method as u32, level, false, log)
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn compress_block3(
    ctx: Ctx,
    fqz: Option<&FqzInput>,
    b: &mut EBlock,
    metrics: Option<&mut Metrics>,
    mut method: u32,
    mut level: i32,
    recurse: bool,
    log: &mut Log<'_>,
) -> Result<(), Refused> {
    if b.method != M_RAW {
        return Ok(());
    }
    let orig_method = method;
    if method == u32::MAX {
        method = 1 << M_GZIP;
        if ctx.use_bz2 {
            method |= 1 << M_BZIP2;
        }
        if ctx.use_lzma {
            method |= 1 << M_LZMA;
        }
    }
    if level == -1 {
        level = ctx.level;
    }
    if method == M_RAW || level == 0 || b.uncomp_size == 0 {
        b.method = M_RAW;
        b.comp_size = b.uncomp_size;
        return Ok(());
    }
    let usz = b.uncomp_size;
    if let Some(metrics) = metrics {
        if metrics.is_far(usz) {
            metrics.next_trial = 0;
        }
        let trial_now = metrics.trial > 0 || {
            metrics.next_trial -= 1;
            metrics.next_trial <= 0
        };
        if trial_now {
            let unpackable = metrics.unpackable;
            let mut sz_best = usz as usize;
            let mut sz = [0usize; MAX_METHOD];
            let mut method_best = M_RAW;
            let mut c_best: Option<Vec<u8>> = None;
            metrics.note_size(usz);
            if metrics.revised_method != 0 {
                method = metrics.revised_method;
            } else {
                metrics.revised_method = method;
            }
            if metrics.next_trial <= 0 {
                metrics.next_trial = TRIAL_SPAN;
                metrics.trial = NTRIALS;
                for s in &mut metrics.sz {
                    *s /= 2;
                }
                metrics.unpackable = false;
            }
            // `unpackable` only matters to CRAM 4 (not written by this port)
            let _ = unpackable;
            // HAVE_LIBDEFLATE
            if method & (1 << M_GZIP_RLE) != 0 && method & (1 << M_GZIP_1) != 0 {
                method &= !(1 << M_GZIP_RLE);
            }
            // the sizes of the rANS Nx16 orders tried so far
            let mut facts = Facts::default();
            let mut orders: Vec<(i32, usize)> = Vec::new();
            for m in 0..MAX_METHOD as u32 {
                if method & (1u32 << m) != 0 {
                    let order = matches!(m, M_RANS_PR0 | M_RANS_PR1..=M_RANS_PR193).then(|| {
                        let order = pr_order(m, M_RANS_PR0, M_RANS_PR1);
                        same_as_order(&b.data, order, &mut facts)
                    });
                    if let Some(o) = order
                        && let Some(&(_, size)) = orders.iter().find(|x| x.0 == o)
                    {
                        // the same bytes again: never smaller than the best
                        sz[m as usize] = size;
                        continue;
                    }
                    let mut lvl = level;
                    let strat = strat_of(m, ctx.major);
                    if m == M_GZIP_1 {
                        lvl = 1;
                    }
                    let c = b.compressed(fqz, (m, lvl, strat), log)?;
                    if let (Some(o), Some(c)) = (order, &c) {
                        orders.push((o, c.len()));
                    }
                    match c {
                        Some(c) if sz_best > c.len() => {
                            sz[m as usize] = c.len();
                            sz_best = c.len();
                            method_best = m;
                            c_best = Some(c);
                        }
                        Some(c) => sz[m as usize] = c.len(),
                        None => sz[m as usize] = u32::MAX as usize,
                    }
                } else {
                    sz[m as usize] = u32::MAX as usize;
                }
            }
            if let Some(c) = c_best {
                b.data = c;
                b.method = method_best;
                b.comp_size = sz_best as i32;
            }
            for (acc, &s) in metrics.sz.iter_mut().zip(&sz) {
                // int += size_t: the sum is cut to 32 bits
                *acc = (i64::from(*acc) as u64)
                    .wrapping_add(s as u64)
                    .wrapping_add(2000) as u32 as i32;
            }
            metrics.trial -= 1;
            if metrics.trial == 0 {
                let mut best_method = M_RAW;
                let mut best_sz = i32::MAX;
                let f: Option<fn(f64) -> f64> = if ctx.level <= 1 {
                    Some(|c| 1.0 + (c - 1.0) * 4.0)
                } else if ctx.level <= 3 {
                    Some(|c| 1.0 + (c - 1.0))
                } else if ctx.level <= 6 {
                    Some(|c| 1.0 + (c - 1.0) / 2.0)
                } else if ctx.level <= 7 {
                    Some(|c| 1.0 + (c - 1.0) / 3.0)
                } else {
                    None
                };
                if let Some(f) = f {
                    for (acc, &cost) in metrics.sz.iter_mut().zip(&METH_COST) {
                        *acc = c_dtoi(f64::from(*acc) * f(cost));
                    }
                }
                metrics.sz[9] = i32::MAX;
                metrics.sz[10] = i32::MAX;
                for m in 0..MAX_METHOD as u32 {
                    if metrics.sz[m as usize] == 0 || method & (1u32 << m) == 0 {
                        continue;
                    }
                    if best_sz > metrics.sz[m as usize] {
                        best_sz = metrics.sz[m as usize];
                        best_method = m;
                    }
                }
                if best_method == metrics.method {
                    metrics.next_trial = c_dtoi(
                        f64::from(metrics.next_trial)
                            * 2f64.min(1.0 + f64::from(metrics.consistency) / 4.0),
                    );
                    metrics.consistency += 1;
                } else {
                    metrics.consistency = 0;
                }
                metrics.method = best_method;
                metrics.strat = strat_of(best_method, ctx.major);
                let mul = 1 + i32::from(ctx.level >= 7);
                for m in 0..MAX_METHOD as u32 {
                    let mi = m as usize;
                    if best_method == m {
                        metrics.cnt[mi] = 0;
                        metrics.extra[mi] = 0.0;
                    } else if best_sz < metrics.sz[mi] {
                        let r = f64::from(metrics.sz[mi]) / f64::from(best_sz) - 1.0;
                        metrics.cnt[mi] += 1;
                        if metrics.cnt[mi] >= 4 * mul {
                            metrics.extra[mi] += r;
                            if metrics.extra[mi] >= 0.20 * f64::from(mul) {
                                method &= !(1u32 << m);
                            }
                        }
                        if matches!(m, M_FQZ | M_FQZ_B | M_FQZ_C | M_FQZ_D)
                            && metrics.sz[mi] > best_sz
                        {
                            method &= !(1u32 << m);
                        }
                    }
                }
                metrics.revised_method = method;
            }
        } else {
            metrics.note_size(usz);
            let strat = metrics.strat;
            let m = metrics.method;
            let lvl = if m == M_GZIP_1 { 1 } else { level };
            match b.compressed(fqz, (m, lvl, strat), log)? {
                None => {
                    if !recurse {
                        log.warning(
                            "cram_compress_block3",
                            format!(
                                "Compressed block ID {} method {} failed, redoing trial",
                                b.content_id,
                                method2str(m)
                            ),
                        );
                        metrics.trial = NTRIALS;
                        metrics.next_trial = TRIAL_SPAN;
                        metrics.revised_method = orig_method;
                        return compress_block3(ctx, fqz, b, Some(metrics), m, level, true, log);
                    }
                    return Err(Refused);
                }
                Some(c) => {
                    if c.len() < usz as usize {
                        b.comp_size = c.len() as i32;
                        b.data = c;
                        b.method = m;
                    }
                }
            }
        }
    } else {
        match b.compressed(fqz, (M_GZIP, level, Z_FILTERED), log)? {
            None => {
                log.error("cram_compress_block3", "Compression failed!");
                return Err(Refused);
            }
            Some(c) => {
                if c.len() < usz as usize {
                    b.comp_size = c.len() as i32;
                    b.data = c;
                    b.method = M_GZIP;
                }
            }
        }
    }
    log.info(
        "cram_compress_block3",
        format!(
            "Compressed block ID {} from {} to {} by method {}",
            b.content_id,
            b.uncomp_size,
            b.comp_size,
            method2str(b.method)
        ),
    );
    b.method = u32::from(METHMAP[b.method as usize]);
    Ok(())
}

/// `cram_write_block` (cram_io.c:1248-1300): the block's bytes, with its CRC32 from CRAM 3.
pub fn block_bytes(b: &EBlock, major: u8, out: &mut Vec<u8>) {
    let start = out.len();
    out.push(b.method as u8);
    out.push(b.content_type);
    itf8_put(out, b.content_id);
    itf8_put(out, b.comp_size);
    itf8_put(out, b.uncomp_size);
    let n = if b.method == M_RAW {
        b.uncomp_size
    } else {
        b.comp_size
    };
    out.extend_from_slice(&b.data[..n.max(0) as usize]);
    if major >= 3 {
        let crc = crate::deflate::crc32(0, &out[start..]);
        out.extend_from_slice(&crc.to_le_bytes());
    }
}

/// The size `cram_write_block` gives a block (the landmark arithmetic of
/// `cram_encode_container`).
pub fn block_size(b: &EBlock, major: u8) -> i32 {
    let data = if b.method == M_RAW {
        b.uncomp_size
    } else {
        b.comp_size
    };
    data + 2
        + 4 * i32::from(major >= 3)
        + itf8_size(i64::from(b.content_id))
        + itf8_size(i64::from(b.comp_size))
        + itf8_size(i64::from(b.uncomp_size))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_and_ltf8_bytes() {
        let mut v = Vec::new();
        itf8_put(&mut v, -1);
        assert_eq!(v, [0xff, 0xff, 0xff, 0xff, 0x0f]);
        v.clear();
        itf8_put(&mut v, 0x0045_4f46);
        assert_eq!(v, [0xe0, 0x45, 0x4f, 0x46]);
        v.clear();
        itf8_put(&mut v, 300);
        assert_eq!(v, [0x81, 0x2c]);
        v.clear();
        ltf8_put(&mut v, 1 << 20);
        assert_eq!(v, [0xd0, 0x00, 0x00]);
        v.clear();
        ltf8_put(&mut v, -1);
        assert_eq!(v.len(), 9);
        assert_eq!(itf8_size(-1), 5);
        assert_eq!(itf8_size(127), 1);
        assert_eq!(itf8_size(128), 2);
    }

    #[test]
    fn bits_are_stored_msb_first() {
        let mut b = EBlock::new(5, 0);
        b.store_bits(0b101, 3);
        b.store_bits(0b1_1111_0000, 9);
        b.finish_bits();
        assert_eq!(b.data, [0b1011_1111, 0b0000_0000]);
        assert_eq!(b.uncomp_size, 2);
        let mut b = EBlock::new(5, 0);
        b.store_bits(0, 0);
        b.finish_bits();
        assert_eq!(b.uncomp_size, 0);
    }

    #[test]
    fn x86_double_to_int() {
        assert_eq!(c_dtoi(2.9), 2);
        assert_eq!(c_dtoi(-2.9), -2);
        assert_eq!(c_dtoi(3e9), i32::MIN);
        assert_eq!(c_dtoi(f64::NAN), i32::MIN);
    }

    /// What the [`Outlook`] says is known comes true, however many blocks are under way: the
    /// ways it foretells are those [`compress_block`] goes when it is the block's turn.
    #[test]
    fn what_is_known_of_the_metrics_comes_true() {
        const AHEAD: usize = 9;
        let mut x = 0x2028_1229u64;
        let mut rnd = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 8) % n
        };
        let ctx = Ctx {
            level: 5,
            major: 3,
            use_bz2: false,
            use_lzma: false,
        };
        let set = 1 << M_GZIP | 1 << M_GZIP_1 | 1 << M_RANS0;
        let (mut trials, mut steady, mut unknown) = (0, 0, 0);
        for _ in 0..6 {
            // sizes, and whether the metrics are reset before the block
            let blocks: Vec<(usize, bool)> = (0..260)
                .map(|_| match rnd(60) {
                    0 => (0, false),
                    1 => (40_000, false),
                    2 => (900, true),
                    _ => (600 + rnd(500) as usize, false),
                })
                .collect();
            let mut m = Metrics::default();
            let mut told: Vec<Vec<Vec<Way>>> = vec![Vec::new(); blocks.len()];
            for (i, &(len, reset)) in blocks.iter().enumerate() {
                let mut o = Outlook::of(&m);
                for (k, &(len, reset)) in blocks.iter().enumerate().skip(i).take(AHEAD) {
                    if reset {
                        o.reset();
                    }
                    if len == 0 {
                        continue;
                    }
                    if o.known {
                        told[k].push(ways(ctx, len as i32, Some(&o.x), set, 5));
                    } else {
                        unknown += 1;
                    }
                    o.pass(len as i32);
                }
                if reset {
                    m.reset();
                }
                let real = ways(ctx, len as i32, Some(&m), set, 5);
                for t in &told[i] {
                    assert_eq!(*t, real, "block {i}");
                }
                if real.len() > 1 {
                    trials += told[i].len();
                } else {
                    steady += told[i].len();
                }
                let mut b = EBlock::new(4, 1);
                b.data = (0..len).map(|_| rnd(1 + i as u64 % 90) as u8).collect();
                b.uplen();
                let mut said = Vec::new();
                let mut log = Log::new(&mut said);
                compress_block(&ctx, None, &mut b, Some(&mut m), set, 5, &mut log).expect("done");
                assert_eq!(said, b"");
            }
        }
        assert!(
            trials > 100 && steady > 1000 && unknown > 100,
            "{trials} {steady} {unknown}"
        );
    }
}
