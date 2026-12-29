//! bzip2 1.0.8 decoding, outcome for outcome: `decompress.c` (`BZ2_decompress`),
//! `huffman.c` (`BZ2_hbCreateDecodeTables`), `bzlib.c` (`BZ2_bzDecompress`,
//! `unRLE_obuf_to_output_FAST`, `BZ2_bzBuffToBuffDecompress`), `crctable.c` and
//! `randtable.c`, as the reference samtools links them (mingw-w64-bzip2 1.0.8-4).
//!
//! The C is a resumable state machine fed by `BZ2_bzDecompress`. `BZ2_bzBuffToBuffDecompress`
//! calls it once with all the input and all the output room, so the port runs straight
//! through: "needs more input" and "output full" both end the call (`BZ_OK` from
//! `BZ2_bzDecompress`), and the room left decides between [`Bz2Error::UnexpectedEof`] and
//! [`Bz2Error::OutbuffFull`] (bzlib.c 1335-1360). Only the FAST path (`small == 0`, the
//! one arith and CRAM ask for) is ported. The compressor is in [`compress`]:
//! [`bz2_compress`], [`bz2_compress_cram`], [`bz2_compress_like_tool`].
//!
//! Every read the C makes is of memory it wrote;
//! the two spots that would not be are unreachable and refused with
//! [`Bz2Error::Undefined`] (ledger D4). The only allocations are the C's own: the block
//! table of `100000 * level` entries (level checked to be 1-9) and the output, which never
//! grows past the caller's room (ledger D15). Malformed input never panics.

use std::fmt;

/// `BZ2_rNums` (randtable.c 25-80): the run lengths of the randomised-block mask.
pub const BZ2_RNUMS: [i32; 512] = [
    619, 720, 127, 481, 931, 816, 813, 233, 566, 247, 985, 724, 205, 454, 863, 491, 741, 242, 949,
    214, 733, 859, 335, 708, 621, 574, 73, 654, 730, 472, 419, 436, 278, 496, 867, 210, 399, 680,
    480, 51, 878, 465, 811, 169, 869, 675, 611, 697, 867, 561, 862, 687, 507, 283, 482, 129, 807,
    591, 733, 623, 150, 238, 59, 379, 684, 877, 625, 169, 643, 105, 170, 607, 520, 932, 727, 476,
    693, 425, 174, 647, 73, 122, 335, 530, 442, 853, 695, 249, 445, 515, 909, 545, 703, 919, 874,
    474, 882, 500, 594, 612, 641, 801, 220, 162, 819, 984, 589, 513, 495, 799, 161, 604, 958, 533,
    221, 400, 386, 867, 600, 782, 382, 596, 414, 171, 516, 375, 682, 485, 911, 276, 98, 553, 163,
    354, 666, 933, 424, 341, 533, 870, 227, 730, 475, 186, 263, 647, 537, 686, 600, 224, 469, 68,
    770, 919, 190, 373, 294, 822, 808, 206, 184, 943, 795, 384, 383, 461, 404, 758, 839, 887, 715,
    67, 618, 276, 204, 918, 873, 777, 604, 560, 951, 160, 578, 722, 79, 804, 96, 409, 713, 940,
    652, 934, 970, 447, 318, 353, 859, 672, 112, 785, 645, 863, 803, 350, 139, 93, 354, 99, 820,
    908, 609, 772, 154, 274, 580, 184, 79, 626, 630, 742, 653, 282, 762, 623, 680, 81, 927, 626,
    789, 125, 411, 521, 938, 300, 821, 78, 343, 175, 128, 250, 170, 774, 972, 275, 999, 639, 495,
    78, 352, 126, 857, 956, 358, 619, 580, 124, 737, 594, 701, 612, 669, 112, 134, 694, 363, 992,
    809, 743, 168, 974, 944, 375, 748, 52, 600, 747, 642, 182, 862, 81, 344, 805, 988, 739, 511,
    655, 814, 334, 249, 515, 897, 955, 664, 981, 649, 113, 974, 459, 893, 228, 433, 837, 553, 268,
    926, 240, 102, 654, 459, 51, 686, 754, 806, 760, 493, 403, 415, 394, 687, 700, 946, 670, 656,
    610, 738, 392, 760, 799, 887, 653, 978, 321, 576, 617, 626, 502, 894, 679, 243, 440, 680, 879,
    194, 572, 640, 724, 926, 56, 204, 700, 707, 151, 457, 449, 797, 195, 791, 558, 945, 679, 297,
    59, 87, 824, 713, 663, 412, 693, 342, 606, 134, 108, 571, 364, 631, 212, 174, 643, 304, 329,
    343, 97, 430, 751, 497, 314, 983, 374, 822, 928, 140, 206, 73, 263, 980, 736, 876, 478, 430,
    305, 170, 514, 364, 692, 829, 82, 855, 953, 676, 246, 369, 970, 294, 750, 807, 827, 150, 790,
    288, 923, 804, 378, 215, 828, 592, 281, 565, 555, 710, 82, 896, 831, 547, 261, 524, 462, 293,
    465, 502, 56, 661, 821, 976, 991, 658, 869, 905, 758, 745, 193, 768, 550, 608, 933, 378, 286,
    215, 979, 792, 961, 61, 688, 793, 644, 986, 403, 106, 366, 905, 644, 372, 567, 466, 434, 645,
    210, 389, 550, 919, 135, 780, 773, 635, 389, 707, 100, 626, 958, 165, 504, 920, 176, 193, 713,
    857, 265, 203, 50, 668, 108, 645, 990, 626, 197, 510, 357, 358, 850, 858, 364, 936, 638,
];

/// `BZ2_crc32Table` (crctable.c 30-99): MSB-first CRC-32, polynomial 0x04c11db7.
pub const BZ2_CRC32_TABLE: [u32; 256] = crc_table();

const fn crc_table() -> [u32; 256] {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut r = (i as u32) << 24;
        let mut k = 0;
        while k < 8 {
            r = if r & 0x8000_0000 != 0 {
                (r << 1) ^ 0x04c1_1db7
            } else {
                r << 1
            };
            k += 1;
        }
        t[i] = r;
        i += 1;
    }
    t
}

/// `BZ_UPDATE_CRC` (bzlib_private.h 167-172).
#[inline]
#[must_use]
pub fn bz2_crc_update(crc: u32, b: u8) -> u32 {
    (crc << 8) ^ BZ2_CRC32_TABLE[((crc >> 24) ^ u32::from(b)) as usize]
}

/// Why `BZ2_bzBuffToBuffDecompress` did not return `BZ_OK`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bz2Error {
    /// `BZ_DATA_ERROR` (-4): a bad block header, table, CRC or run.
    Data,
    /// `BZ_DATA_ERROR_MAGIC` (-5): the stream does not start `BZh1`..`BZh9`.
    Magic,
    /// `BZ_UNEXPECTED_EOF` (-7): the input ended before the stream did.
    UnexpectedEof,
    /// `BZ_OUTBUFF_FULL` (-8): the output room was used up before the stream ended.
    OutbuffFull,
    /// `BZ_PARAM_ERROR` (-2), compressor: a level outside 1-9 or a work factor outside 0-250.
    Param,
    /// `BZ_SEQUENCE_ERROR` (-1), compressor: an empty input with no room at all makes no
    /// progress (bzlib.c 457).
    Sequence,
    /// C's behaviour is undefined here: refused (ledger D4).
    Undefined(&'static str),
}

impl Bz2Error {
    /// The `BZ_*` code C returns; `None` for [`Bz2Error::Undefined`].
    #[must_use]
    pub fn code(self) -> Option<i32> {
        match self {
            Self::Data => Some(-4),
            Self::Magic => Some(-5),
            Self::UnexpectedEof => Some(-7),
            Self::OutbuffFull => Some(-8),
            Self::Param => Some(-2),
            Self::Sequence => Some(-1),
            Self::Undefined(_) => None,
        }
    }
}

impl fmt::Display for Bz2Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Data => f.write_str("bzip2: data error (BZ_DATA_ERROR)"),
            Self::Magic => f.write_str("bzip2: not a bzip2 stream (BZ_DATA_ERROR_MAGIC)"),
            Self::UnexpectedEof => f.write_str("bzip2: input ends early (BZ_UNEXPECTED_EOF)"),
            Self::OutbuffFull => f.write_str("bzip2: output room used up (BZ_OUTBUFF_FULL)"),
            Self::Param => f.write_str("bzip2: bad level or work factor (BZ_PARAM_ERROR)"),
            Self::Sequence => f.write_str("bzip2: no progress possible (BZ_SEQUENCE_ERROR)"),
            Self::Undefined(w) => write!(f, "undefined behaviour in the C code refused: {w}"),
        }
    }
}

impl std::error::Error for Bz2Error {}

/// One call of `BZ2_bzBuffToBuffDecompress`, and how far it read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bz2Stream {
    /// The output (`BZ_OK`) or the error code.
    pub result: Result<Vec<u8>, Bz2Error>,
    /// Input bytes taken into the bit buffer (`sourceLen - avail_in`); after `BZ_OK` the
    /// next stream of a concatenation starts here (what `BZ2_bzReadGetUnused` leaves).
    pub consumed: usize,
}

/// `BZ2_bzBuffToBuffDecompress(dest, &room, input, len, 0, 0)` (bzlib.c 1299-1360): the
/// first stream of `input`, at most `room` bytes of it. Bytes after the first stream's end
/// are ignored, as in C.
///
/// # Errors
/// The `BZ_*` code C returns instead of `BZ_OK` (see [`Bz2Error`]).
pub fn bz2_decompress(input: &[u8], room: usize) -> Result<Vec<u8>, Bz2Error> {
    bz2_decompress_stream(input, room).result
}

/// [`bz2_decompress`] that also says how many input bytes the stream took.
#[must_use]
pub fn bz2_decompress_stream(input: &[u8], room: usize) -> Bz2Stream {
    let mut d = Dec {
        bits: Bits {
            inp: input,
            pos: 0,
            buff: 0,
            live: 0,
        },
        out: Vec::new(),
        room,
        tt: Vec::new(),
        block_size100k: 0,
        combined_crc: 0,
    };
    let r = d.run();
    let result = match r {
        Ok(()) => Ok(std::mem::take(&mut d.out)),
        Err(Stop::Fail(e)) => Err(e),
        // BZ2_bzDecompress returned BZ_OK: output_overflow_or_eof (1352-1359)
        Err(Stop::Pause) if d.out.len() < room => Err(Bz2Error::UnexpectedEof),
        Err(Stop::Pause) => Err(Bz2Error::OutbuffFull),
    };
    Bz2Stream {
        result,
        consumed: d.bits.pos,
    }
}

/// How a step ended early.
enum Stop {
    /// `BZ2_bzDecompress` returned `BZ_OK`: input used up, or output room used up.
    Pause,
    /// An error code.
    Fail(Bz2Error),
}

type S<T> = Result<T, Stop>;

const DATA: Stop = Stop::Fail(Bz2Error::Data);
const MAGIC: Stop = Stop::Fail(Bz2Error::Magic);

const BZ_MAX_ALPHA_SIZE: usize = 258;
const BZ_MAX_CODE_LEN: usize = 23;
const BZ_RUNA: i32 = 0;
const BZ_RUNB: i32 = 1;
const BZ_N_GROUPS: u32 = 6;
const BZ_G_SIZE: i32 = 50;
const BZ_MAX_SELECTORS: usize = 2 + 900_000 / 50;

/// The bit buffer of `GET_BITS` (decompress.c 43-65).
struct Bits<'a> {
    inp: &'a [u8],
    pos: usize,
    buff: u32,
    live: u32,
}

impl Bits<'_> {
    /// `GET_BITS(lll, vvv, n)`: `n` is 1-20; running out of input is `RETURN(BZ_OK)`.
    fn get(&mut self, n: u32) -> S<u32> {
        loop {
            if self.live >= n {
                let v = (self.buff >> (self.live - n)) & ((1u32 << n) - 1);
                self.live -= n;
                return Ok(v);
            }
            let Some(&b) = self.inp.get(self.pos) else {
                return Err(Stop::Pause);
            };
            self.buff = (self.buff << 8) | u32::from(b);
            self.live += 8;
            self.pos += 1;
        }
    }

    /// `GET_UCHAR`.
    fn byte(&mut self) -> S<u32> {
        self.get(8)
    }
}

/// One coding table after `BZ2_hbCreateDecodeTables` (huffman.c 170-200).
struct Table {
    limit: [i32; BZ_MAX_CODE_LEN],
    base: [i32; BZ_MAX_CODE_LEN],
    perm: [i32; BZ_MAX_ALPHA_SIZE],
    min_len: i32,
}

impl Table {
    /// `BZ2_hbCreateDecodeTables(limit, base, perm, length, minLen, maxLen, alphaSize)`;
    /// every length is 1-20 (decompress.c 327), so `base[length + 1]` stays below 23.
    fn new(length: &[i32], min_len: i32, max_len: i32) -> Table {
        let mut t = Table {
            limit: [0; BZ_MAX_CODE_LEN],
            base: [0; BZ_MAX_CODE_LEN],
            perm: [0; BZ_MAX_ALPHA_SIZE],
            min_len,
        };
        let mut pp = 0;
        for i in min_len..=max_len {
            for (j, &l) in length.iter().enumerate() {
                if l == i {
                    t.perm[pp] = j as i32;
                    pp += 1;
                }
            }
        }
        for &l in length {
            t.base[(l + 1) as usize] += 1;
        }
        for i in 1..BZ_MAX_CODE_LEN {
            t.base[i] += t.base[i - 1];
        }
        let mut vec = 0i32;
        for i in min_len as usize..=max_len as usize {
            vec += t.base[i + 1] - t.base[i];
            t.limit[i] = vec - 1;
            vec <<= 1;
        }
        for i in (min_len + 1) as usize..=max_len as usize {
            t.base[i] = ((t.limit[i - 1] + 1) << 1) - t.base[i];
        }
        t
    }
}

/// The group cursor of `GET_MTF_VAL` (decompress.c 74-102).
struct Groups<'t> {
    tables: &'t [Table],
    selector: &'t [u8],
    alpha_size: usize,
    no: i32,
    pos: i32,
    sel: usize,
}

/// The output cursor of `unRLE_obuf_to_output_FAST` (the `DState` fields it uses).
struct OutState {
    ch: u8,
    len: i32,
    used: i32,
    k0: i32,
    t_pos: u32,
    crc: u32,
    r_n_to_go: i32,
    r_t_pos: usize,
}

struct Dec<'a> {
    bits: Bits<'a>,
    out: Vec<u8>,
    room: usize,
    tt: Vec<u32>,
    block_size100k: u32,
    combined_crc: u32,
}

impl Dec<'_> {
    /// `BZ2_bzDecompress` (bzlib.c 808-860) driving `BZ2_decompress` to the stream's end.
    fn run(&mut self) -> S<()> {
        // BZ_X_MAGIC_1..4 (decompress.c 197-220)
        for m in [0x42, 0x5a, 0x68] {
            if self.bits.byte()? != m {
                return Err(MAGIC);
            }
        }
        let bs = self.bits.get(8)?;
        if !(0x31..=0x39).contains(&bs) {
            return Err(MAGIC);
        }
        self.block_size100k = bs - 0x30;
        self.tt = vec![0; self.block_size100k as usize * 100_000];
        loop {
            // BZ_X_BLKHDR_1..6 (222-235)
            let uc = self.bits.byte()?;
            if uc == 0x17 {
                return self.end();
            }
            if uc != 0x31 {
                return Err(DATA);
            }
            for m in [0x41, 0x59, 0x26, 0x53, 0x59] {
                if self.bits.byte()? != m {
                    return Err(DATA);
                }
            }
            let mut stored_crc = 0u32;
            for _ in 0..4 {
                stored_crc = (stored_crc << 8) | self.bits.byte()?;
            }
            let randomised = self.bits.get(1)? == 1;
            let mut orig_ptr = 0i32;
            for _ in 0..3 {
                orig_ptr = (orig_ptr << 8) | self.bits.byte()? as i32;
            }
            // origPtr < 0 cannot happen with 24 bits (261-264)
            if orig_ptr > 10 + 100_000 * self.block_size100k as i32 {
                return Err(DATA);
            }
            let nblock = self.block(orig_ptr)?;
            self.output(nblock, orig_ptr, randomised, stored_crc)?;
        }
    }

    /// `endhdr_2` (decompress.c 588-612) and the combined CRC check (bzlib.c 849-855).
    fn end(&mut self) -> S<()> {
        for m in [0x72, 0x45, 0x38, 0x50, 0x90] {
            if self.bits.byte()? != m {
                return Err(DATA);
            }
        }
        let mut stored = 0u32;
        for _ in 0..4 {
            stored = (stored << 8) | self.bits.byte()?;
        }
        if stored != self.combined_crc {
            return Err(DATA);
        }
        Ok(())
    }

    /// decompress.c 266-570: the tables, the MTF values into `tt` and T^(-1). Returns
    /// `nblock`.
    #[allow(clippy::too_many_lines)]
    fn block(&mut self, orig_ptr: i32) -> S<i32> {
        // the mapping table (266-284)
        let mut in_use16 = [false; 16];
        for u in &mut in_use16 {
            *u = self.bits.get(1)? == 1;
        }
        let mut in_use = [false; 256];
        for i in 0..16 {
            if in_use16[i] {
                for j in 0..16 {
                    if self.bits.get(1)? == 1 {
                        in_use[i * 16 + j] = true;
                    }
                }
            }
        }
        // makeMaps_d (27-36)
        let mut seq_to_unseq = [0u8; 256];
        let mut n_in_use = 0usize;
        for (i, &u) in in_use.iter().enumerate() {
            if u {
                seq_to_unseq[n_in_use] = i as u8;
                n_in_use += 1;
            }
        }
        if n_in_use == 0 {
            return Err(DATA);
        }
        let alpha_size = n_in_use + 2;

        // the selectors (287-320)
        let n_groups = self.bits.get(3)?;
        if !(2..=BZ_N_GROUPS).contains(&n_groups) {
            return Err(DATA);
        }
        let n_selectors = self.bits.get(15)? as usize;
        if n_selectors < 1 {
            return Err(DATA);
        }
        let mut selector_mtf = Vec::with_capacity(n_selectors.min(BZ_MAX_SELECTORS));
        for i in 0..n_selectors {
            let mut j = 0u8;
            while self.bits.get(1)? != 0 {
                j += 1;
                if u32::from(j) >= n_groups {
                    return Err(DATA);
                }
            }
            // 1.0.8 reads selectors past BZ_MAX_SELECTORS and drops them (299-306)
            if i < BZ_MAX_SELECTORS {
                selector_mtf.push(j);
            }
        }
        let mut pos = [0u8, 1, 2, 3, 4, 5];
        let selector: Vec<u8> = selector_mtf
            .iter()
            .map(|&v| {
                let v = usize::from(v);
                let tmp = pos[v];
                pos.copy_within(0..v, 1);
                pos[0] = tmp;
                tmp
            })
            .collect();

        // the coding tables (323-353)
        let mut tables = Vec::with_capacity(n_groups as usize);
        let mut len = [0i32; BZ_MAX_ALPHA_SIZE];
        for _ in 0..n_groups {
            let mut curr = self.bits.get(5)? as i32;
            for l in &mut len[..alpha_size] {
                loop {
                    if !(1..=20).contains(&curr) {
                        return Err(DATA);
                    }
                    if self.bits.get(1)? == 0 {
                        break;
                    }
                    if self.bits.get(1)? == 0 {
                        curr += 1;
                    } else {
                        curr -= 1;
                    }
                }
                *l = curr;
            }
            let lens = &len[..alpha_size];
            let min_len = lens.iter().copied().fold(32, i32::min);
            let max_len = lens.iter().copied().fold(0, i32::max);
            tables.push(Table::new(lens, min_len, max_len));
        }

        // the MTF values (357-492)
        let eob = n_in_use as i32 + 1;
        let nblock_max = 100_000 * self.block_size100k as i32;
        let mut g = Groups {
            tables: &tables,
            selector: &selector,
            alpha_size,
            no: -1,
            pos: 0,
            sel: 0,
        };
        let mut unzftab = [0i32; 256];
        // the MTF list; mtfa/mtfbase (364-376, 429-480) is a faster form of the same list
        let mut mtf: [u8; 256] = std::array::from_fn(|i| i as u8);
        let mut nblock = 0i32;
        let mut next_sym = self.mtf_val(&mut g)?;
        loop {
            if next_sym == eob {
                break;
            }
            if next_sym == BZ_RUNA || next_sym == BZ_RUNB {
                let mut es = -1i32;
                let mut n = 1i32;
                loop {
                    if n >= 2 * 1024 * 1024 {
                        return Err(DATA);
                    }
                    if next_sym == BZ_RUNA {
                        es += n;
                    } else {
                        es += 2 * n;
                    }
                    n *= 2;
                    next_sym = self.mtf_val(&mut g)?;
                    if next_sym != BZ_RUNA && next_sym != BZ_RUNB {
                        break;
                    }
                }
                es += 1;
                let uc = seq_to_unseq[usize::from(mtf[0])];
                unzftab[usize::from(uc)] += es;
                // one entry at a time against nblockMAX (416-421)
                if es > nblock_max - nblock {
                    return Err(DATA);
                }
                self.tt[nblock as usize..(nblock + es) as usize].fill(u32::from(uc));
                nblock += es;
                continue;
            }
            if nblock >= nblock_max {
                return Err(DATA);
            }
            // nextSym is 2..=nInUse here, so the list position is below nInUse
            let nn = (next_sym - 1) as usize;
            let uc = mtf[nn];
            mtf.copy_within(0..nn, 1);
            mtf[0] = uc;
            let b = seq_to_unseq[usize::from(uc)];
            unzftab[usize::from(b)] += 1;
            self.tt[nblock as usize] = u32::from(b);
            nblock += 1;
            next_sym = self.mtf_val(&mut g)?;
        }

        // 497-522
        if orig_ptr < 0 || orig_ptr >= nblock {
            return Err(DATA);
        }
        if unzftab.iter().any(|&u| u < 0 || u > nblock) {
            return Err(DATA);
        }
        let mut cftab = [0i32; 257];
        for i in 1..=256 {
            cftab[i] = unzftab[i - 1] + cftab[i - 1];
        }
        if cftab.iter().any(|&c| c < 0 || c > nblock) || cftab.windows(2).any(|w| w[0] > w[1]) {
            return Err(DATA);
        }
        // T^(-1) (566-570): cftab counts exactly the entries written, so every index is
        // below nblock
        for i in 0..nblock as usize {
            let uc = (self.tt[i] & 0xff) as usize;
            let c = cftab[uc] as usize;
            self.tt[c] |= (i as u32) << 8;
            cftab[uc] += 1;
        }
        Ok(nblock)
    }

    /// `GET_MTF_VAL` (decompress.c 74-102).
    fn mtf_val(&mut self, g: &mut Groups) -> S<i32> {
        if g.pos == 0 {
            g.no += 1;
            if g.no as usize >= g.selector.len() {
                return Err(DATA);
            }
            g.pos = BZ_G_SIZE;
            g.sel = usize::from(g.selector[g.no as usize]);
        }
        g.pos -= 1;
        let t = &g.tables[g.sel];
        let mut zn = t.min_len;
        let mut zvec = self.bits.get(zn as u32)? as i32;
        loop {
            if zn > 20 {
                return Err(DATA);
            }
            if zvec <= t.limit[zn as usize] {
                break;
            }
            zn += 1;
            let zj = self.bits.get(1)? as i32;
            zvec = (zvec << 1) | zj;
        }
        let k = zvec - t.base[zn as usize];
        if k < 0 || k >= BZ_MAX_ALPHA_SIZE as i32 {
            return Err(DATA);
        }
        if k as usize >= g.alpha_size {
            // perm[k] past alphaSize was never written for this table (huffman.c 180-183)
            return Err(Stop::Fail(Bz2Error::Undefined(
                "bzip2 Huffman index past the table's symbols",
            )));
        }
        Ok(t.perm[k as usize])
    }

    /// `BZ_GET_FAST` (bzlib_private.h 437-442); `None` is its `return True`.
    #[inline]
    fn get_fast(&self, t_pos: &mut u32) -> Option<u8> {
        if *t_pos >= 100_000 * self.block_size100k {
            return None;
        }
        *t_pos = self.tt[*t_pos as usize];
        let c = (*t_pos & 0xff) as u8;
        *t_pos >>= 8;
        Some(c)
    }

    /// `BZ_GET_FAST` then `BZ_RAND_UPD_MASK` and `^= BZ_RAND_MASK` (bzlib_private.h 141-150).
    #[inline]
    fn get_rand(&self, o: &mut OutState) -> Option<u8> {
        let c = self.get_fast(&mut o.t_pos)?;
        if o.r_n_to_go == 0 {
            o.r_n_to_go = BZ2_RNUMS[o.r_t_pos];
            o.r_t_pos += 1;
            if o.r_t_pos == 512 {
                o.r_t_pos = 0;
            }
        }
        o.r_n_to_go -= 1;
        Some(c ^ u8::from(o.r_n_to_go == 1))
    }

    #[inline]
    fn put(&mut self, o: &mut OutState) {
        self.out.push(o.ch);
        o.crc = bz2_crc_update(o.crc, o.ch);
    }

    /// No room for one more byte: `cs_avail_out == 0`, or no memory for it (C has allocated
    /// the whole `room` before the call; the output then ends short, which is an error).
    #[inline]
    fn full(&mut self) -> bool {
        self.out.len() >= self.room || !crate::room::grow(&mut self.out, 1)
    }

    /// decompress.c 524-582 (the first byte) and the `BZ_X_OUTPUT` step of
    /// `BZ2_bzDecompress` (bzlib.c 818-840).
    fn output(&mut self, nblock: i32, orig_ptr: i32, randomised: bool, stored: u32) -> S<()> {
        let mut o = OutState {
            ch: 0,
            len: 0,
            used: 0,
            k0: 0,
            t_pos: self.tt[orig_ptr as usize] >> 8,
            crc: 0xffff_ffff,
            r_n_to_go: 0,
            r_t_pos: 0,
        };
        let first = if randomised {
            self.get_rand(&mut o)
        } else {
            self.get_fast(&mut o.t_pos)
        };
        // BZ_GET_FAST's `return True` here would leave BZ2_decompress returning 1 with
        // its save area unwritten; t_pos is below nblock, so it cannot happen
        let Some(k0) = first else {
            return Err(Stop::Fail(Bz2Error::Undefined(
                "bzip2 block start outside the block table",
            )));
        };
        o.k0 = i32::from(k0);
        o.used = 1;
        let corrupt = if randomised {
            self.unrle_rand(&mut o, nblock)
        } else {
            self.unrle_fast(&mut o, nblock)
        };
        if corrupt {
            return Err(DATA);
        }
        if o.used == nblock + 1 && o.len == 0 {
            let crc = !o.crc;
            if crc != stored {
                return Err(DATA);
            }
            self.combined_crc = self.combined_crc.rotate_left(1) ^ crc;
            Ok(())
        } else {
            Err(Stop::Pause)
        }
    }

    /// The randomised half of `unRLE_obuf_to_output_FAST` (bzlib.c 541-585). True on a
    /// corrupt block.
    fn unrle_rand(&mut self, o: &mut OutState, save_nblock: i32) -> bool {
        let end = save_nblock + 1;
        loop {
            // try to finish the run
            loop {
                if self.full() {
                    return false;
                }
                if o.len == 0 {
                    break;
                }
                self.put(o);
                o.len -= 1;
            }
            if o.used == end {
                return false;
            }
            if o.used > end {
                return true;
            }
            o.len = 1;
            o.ch = o.k0 as u8;
            let mut stopped = false;
            for next_len in [2, 3] {
                let Some(k1) = self.get_rand(o) else {
                    return true;
                };
                o.used += 1;
                if o.used == end {
                    stopped = true;
                    break;
                }
                if i32::from(k1) != o.k0 {
                    o.k0 = i32::from(k1);
                    stopped = true;
                    break;
                }
                o.len = next_len;
            }
            if stopped {
                continue;
            }
            let Some(k1) = self.get_rand(o) else {
                return true;
            };
            o.used += 1;
            if o.used == end {
                continue;
            }
            if i32::from(k1) != o.k0 {
                o.k0 = i32::from(k1);
                continue;
            }
            let Some(k1) = self.get_rand(o) else {
                return true;
            };
            o.used += 1;
            o.len = i32::from(k1) + 4;
            let Some(k0) = self.get_rand(o) else {
                return true;
            };
            o.k0 = i32::from(k0);
            o.used += 1;
        }
    }

    /// The plain half of `unRLE_obuf_to_output_FAST` (bzlib.c 587-681). Its first test
    /// differs from the randomised half: a new byte is compared before the end is.
    fn unrle_fast(&mut self, o: &mut OutState, save_nblock: i32) -> bool {
        let end = save_nblock + 1;
        // `goto s_state_out_len_eq_one`
        let mut eq_one = false;
        loop {
            if eq_one || o.len > 0 {
                if !eq_one {
                    loop {
                        if self.full() {
                            return false;
                        }
                        if o.len == 1 {
                            break;
                        }
                        self.put(o);
                        o.len -= 1;
                    }
                }
                eq_one = false;
                if self.full() {
                    o.len = 1;
                    return false;
                }
                self.put(o);
            }
            if o.used > end {
                return true;
            }
            if o.used == end {
                o.len = 0;
                return false;
            }
            o.ch = o.k0 as u8;
            let Some(k1) = self.get_fast(&mut o.t_pos) else {
                return true;
            };
            o.used += 1;
            if i32::from(k1) != o.k0 {
                o.k0 = i32::from(k1);
                eq_one = true;
                continue;
            }
            if o.used == end {
                eq_one = true;
                continue;
            }
            o.len = 2;
            let Some(k1) = self.get_fast(&mut o.t_pos) else {
                return true;
            };
            o.used += 1;
            if o.used == end {
                continue;
            }
            if i32::from(k1) != o.k0 {
                o.k0 = i32::from(k1);
                continue;
            }
            o.len = 3;
            let Some(k1) = self.get_fast(&mut o.t_pos) else {
                return true;
            };
            o.used += 1;
            if o.used == end {
                continue;
            }
            if i32::from(k1) != o.k0 {
                o.k0 = i32::from(k1);
                continue;
            }
            let Some(k1) = self.get_fast(&mut o.t_pos) else {
                return true;
            };
            o.used += 1;
            o.len = i32::from(k1) + 4;
            let Some(k0) = self.get_fast(&mut o.t_pos) else {
                return true;
            };
            o.k0 = i32::from(k0);
            o.used += 1;
        }
    }
}

pub mod compress;
pub use compress::{bz2_compress, bz2_compress_cram, bz2_compress_like_tool, bz2_cram_room};

#[cfg(test)]
pub(crate) mod testwriter;

#[cfg(test)]
mod tests;
