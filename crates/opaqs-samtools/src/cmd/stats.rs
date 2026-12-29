//! `samtools stats` (stats.c, stats_isize.c): summary numbers, quality, GC, ACGT, indel,
//! insert size, read length, MAPQ, coverage and GC-depth distributions of the input, with
//! optional reference (`-r`: mismatches per cycle, GC of the reference), targets (`-t`) or
//! regions on the command line (through the index), read-group filter (`-I`), overlap
//! removal (`-p`), reference statistics (`--ref-stats`) and statistics split by a tag (`-S`).
//!
//! Built after `main_stats` (stats.c:2738), `collect_stats` (:1235), `output_stats` (:1567),
//! the coverage round buffer (:321-425), `remove_overlaps` (:1113), `init_regions` (:1985),
//! `replicate_regions` (:2135), `collect_refstats` (:2572) and the insert-size tables of
//! stats_isize.c (dense below `-i`, sparse with `-i 0`). The multi-region iterator is
//! `sam_itr_regarray` (sam.c:1777) with `hts_reglist_create` (region.c:177).
//!
//! Copied from C (not deviations): the round buffer's arithmetic as it is, including the
//! slot a whole flush leaves behind (`round_buffer_flush(-1)` flushes `size - 1` slots);
//! halving of every insert-size count (`(u64) (n * 0.5)`); the main-bulk loop that always
//! looks at insert size 1; GC-depth bins in `float` with `rint`, the last bin left unrounded
//! and unprinted; percentiles over `uint32_t` depths that wrap when a later bin is
//! shallower; `(long)` casts of every `%ld`; a quality of 255 (`*`) counted as a mismatch
//! of quality 0 (`uint8_t` + 1); `N` of the CIGAR not moving the reference in the mismatch
//! count; `-I` reads not counted as filtered; `-t` order checked against the first start of
//! each sequence only; `-t` warnings printed again for every new split group; `-I` and the
//! regions not applied to split statistics; `is sorted` not seeing a smaller reference id;
//! usage on standard output with exit status 1; the exit status of a failed read or
//! iterator is its negative return value; `RL` reads one count past the end of its array
//! when the longest read is one shorter than the buffer (0 on both builds).
//!
//! Ledger: D4 refused: a `-c` step that divides by zero, a coverage, insert-size, GC or
//! mismatch index outside its table, an assertion of C (`fai_gc_content`), a mapped read
//! without a reference name under `-r`, SEQ or QUAL read outside the record, `-S ''`, `-X`
//! without any operand, `--ref-stats-chunk` that cannot advance (C loops forever), a
//! GC-depth bin C would print forever, a read longer than C's `int` arithmetic. D5: Linux
//! (glibc) behaviour: 64-bit `long`, `-nan`, a folder given to `-t` reads as empty; the
//! model build prints `nan` and cuts `%ld` to 32 bits. D13: `-@` accepted and ignored. D15:
//! the coverage and insert-size tables are sparse (C's `calloc` of `-c` / `-i` sized tables
//! can fail on Windows with "Out of memory"); buffers for a read whose length passes 2^27
//! bases are not allocated (C's allocation failure message). D17 (t): split groups are keyed
//! by their own copy of the tag value (C keys its hash with a pointer into the record
//! buffer, so later records rename, merge and lose groups, exit status 0). D17 (u): each
//! statistics object has its own pair table for `-p` (C shares one between the split and
//! the overall statistics, so the overall overlap removal never fires under `-S`).
#![allow(
    // the conversions are C's: int, long, float and uint64_t as stats.c mixes them
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::cast_lossless
)]
use crate::cmd::bam_checksum::{Lines, scan_d};
use crate::cmd::bam_md::c_atoi;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno, resize_exact};
use crate::{Io, SAMTOOLS_COMPAT};
use opaqs_hts::bgzf::hts_crc32;
use opaqs_hts::faidx::{Faidx, hts_parse_region};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::itr::{
    HTS_IDX_NOCOOR, HTS_IDX_START, HTS_PARSE_THOUSANDS_SEP, HtsItr, RegList, sam_itr_next,
    sam_itr_regions_fp,
};
use opaqs_hts::khash::{KhStr, NameMap, kroundup32};
use opaqs_hts::kstring::put_f;
use opaqs_hts::log::Log;
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR,
    BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY,
    BAM_FUNMAP, Bam1, HTS_POS_MAX, bam_aux2i, bam_aux2z, cigar_type, str2flag, strtol,
};
use std::collections::{BTreeMap, HashSet};
use std::io::Write;

#[path = "stats_quick.rs"]
mod quick;
use quick::Quick;

const BWA_MIN_RDLEN: i32 = 35;
const DEFAULT_PAIR_MAX: u32 = 10000;
const ERROR_LIMIT: u32 = 200;
const REG_INC: usize = 100;
const ORDER_FIRST: u32 = 1;
const ORDER_LAST: u32 = 2;
/// The model of the Windows reference (32-bit `long`, `nan`).
const WIN: bool = cfg!(feature = "model-win32-long");
/// The largest buffer length (`nbases`) this port allocates (ledger D15): beyond it C's
/// allocation failure message is printed.
const NBASES_MAX: i64 = 1 << 27;

/// How a run ends early: the exit status (the message is written).
struct Stop(i32);
type R<T> = Result<T, Stop>;

/// Standard output (flushed before a samtools message) and the log on standard error.
struct Cx<'o, 'l> {
    out: &'o mut dyn Write,
    log: Log<'l>,
}

impl Cx<'_, '_> {
    fn eprint(&mut self, m: &[u8]) {
        let _ = self.log.err().write_all(m);
    }
    /// C's `error(fmt, ...)`: the message on standard error, exit status 1.
    fn fail(&mut self, m: impl AsRef<[u8]>) -> Stop {
        self.eprint(m.as_ref());
        Stop(1)
    }
    /// A refusal of this port (ledger D4): `samtools stats: MSG; refused`, exit status 1.
    fn refuse(&mut self, m: &str) -> Stop {
        print_error(
            &mut *self.out,
            self.log.err(),
            "stats",
            format!("{m}; refused").as_bytes(),
        );
        Stop(1)
    }
}

/// `(long) x` of a `uint64_t` as `%ld` prints it.
fn lg(v: u64) -> i64 {
    if WIN { i64::from(v as i32) } else { v as i64 }
}

/// `%.<prec>f` of glibc (the model build prints NaN as `nan`).
fn pf(o: &mut Vec<u8>, v: f64, prec: usize) {
    if v.is_nan() && WIN {
        o.extend_from_slice(b"nan");
        return;
    }
    put_f(v, prec, o);
}

/// `%e`: six digits after the point, an exponent of at least two digits.
fn pe(o: &mut Vec<u8>, v: f64) {
    if !v.is_finite() {
        pf(o, v, 6);
        return;
    }
    let s = format!("{v:.6e}");
    let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = e.parse().unwrap_or(0);
    o.extend_from_slice(m.as_bytes());
    let _ = write!(
        o,
        "e{}{:02}",
        if e < 0 { '-' } else { '+' },
        e.unsigned_abs()
    );
}

/// `sscanf("%ld")` at `s[i..]` (glibc: white space, a sign, decimal digits, `strtol`).
fn scan_ld(s: &[u8], mut i: usize) -> Option<(i64, usize)> {
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let st = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let ds = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    if i == ds {
        return None;
    }
    Some((strtol(&s[st..i], 10).0, i))
}

/// `sam_hdr_tid2name` as `%s` prints it.
fn tname(h: &SamHdr, tid: i32) -> String {
    h.tid2name(tid).map_or_else(
        || "(null)".to_string(),
        |n| String::from_utf8_lossy(n).into_owned(),
    )
}

/// `stats_info_t`.
struct Info {
    flag_require: i32,
    flag_filter: i32,
    fai: Option<Faidx<'static>>,
    argv: Vec<String>,
    gcd_bin_size: i32,
    nisize: i32,
    trim_qual: i32,
    isize_main_bulk: f32,
    cov_min: i32,
    cov_max: i32,
    cov_step: i32,
    filter_readlen: i32,
    split_tag: Option<String>,
    split_prefix: Option<String>,
    remove_overlaps: bool,
    cov_threshold: i32,
    ref_stats: bool,
    ref_chunksz: i32,
}

#[derive(Debug, Clone, Copy, Default)]
struct Acgtno {
    a: u64,
    c: u64,
    g: u64,
    t: u64,
    n: u64,
    other: u64,
}

impl Acgtno {
    const NONE: Self = Self {
        a: 0,
        c: 0,
        g: 0,
        t: 0,
        n: 0,
        other: 0,
    };

    #[inline]
    fn add(&mut self, x: &Self) {
        self.a += x.a;
        self.c += x.c;
        self.g += x.g;
        self.t += x.t;
        self.n += x.n;
        self.other += x.other;
    }
}

/// What a base (its `bam_seqi` code) adds to the counts of its cycle. The C has a `switch`
/// for every base, whose jumps cannot be predicted; adding six numbers takes no jump.
static OF_BASE: [Acgtno; 16] = {
    const N: Acgtno = Acgtno::NONE;
    let mut t = [Acgtno { other: 1, ..N }; 16];
    t[1] = Acgtno { a: 1, ..N };
    t[2] = Acgtno { c: 1, ..N };
    t[4] = Acgtno { g: 1, ..N };
    t[8] = Acgtno { t: 1, ..N };
    t[15] = Acgtno { n: 1, ..N };
    t
};

/// What it adds to `acgtno_revcomp`: the base of a forward read, the complement of the base of
/// a reverse one; nothing for what is not A, C, G or T.
static ON_STRAND: [[Acgtno; 16]; 2] = {
    let mut t = [[Acgtno::NONE; 16]; 2];
    let mut k = 0;
    while k < 4 {
        t[0][1 << k] = OF_BASE[1 << k];
        t[1][1 << k] = OF_BASE[8 >> k];
        k += 1;
    }
    t
};

/// `barcode_info_t`.
#[derive(Debug, Clone, Copy)]
struct Barcode {
    tag: [u8; 2],
    qual: [u8; 2],
    nbases: u32,
    tag_sep: i32,
    max_qual: i32,
    offset: u32,
}

/// `regions_t`: `npos` is `pos.len()`.
#[derive(Debug, Clone, Default)]
struct Reg {
    pos: Vec<(i64, i64)>,
    cpos: usize,
}

/// `gc_depth_t`.
#[derive(Debug, Clone, Copy, Default)]
struct Gcd {
    gc: f32,
    depth: u32,
}

/// `pair_t` of the overlap table.
#[derive(Debug, Clone)]
struct Pair {
    first: u32,
    chunks: Vec<(i64, i64)>,
}

/// stats_isize.c: the dense table (`bound` entries, `-i N`) or the sparse one (`-i 0`),
/// both kept sparse here (ledger D15).
#[derive(Debug, Clone)]
struct Isize {
    dense: Option<i32>,
    max: i32,
    m: BTreeMap<i32, [u64; 3]>,
    /// The counts of small sizes until [`Isize::fold`] puts them into `m`.
    near: Vec<[u64; 3]>,
}

impl Isize {
    fn new(bound: i32) -> Self {
        Isize {
            dense: (bound > 0).then_some(bound),
            max: 0,
            m: BTreeMap::new(),
            near: Vec::new(),
        }
    }
    /// Everything into `m`: it is read after this.
    fn fold(&mut self) {
        for (at, v) in (0..).zip(std::mem::take(&mut self.near)) {
            if v != [0; 3] {
                let e = self.m.entry(at).or_insert([0; 3]);
                for (e, v) in e.iter_mut().zip(v) {
                    *e = e.wrapping_add(v);
                }
            }
        }
    }
    /// `nitems`: the dense table's size, or the sparse table's `max + 1` (an `int`).
    fn nitems(&self) -> i32 {
        match self.dense {
            Some(b) => b,
            None => self.max.wrapping_add(1),
        }
    }
    fn get(&self, at: i32) -> [u64; 3] {
        self.m.get(&at).copied().unwrap_or([0; 3])
    }
    fn sum(&self, at: i32) -> u64 {
        let v = self.get(at);
        v[0].wrapping_add(v[1]).wrapping_add(v[2])
    }
    /// `inc_inward` / `inc_outward` / `inc_other`: `Err` where the dense array of C is
    /// written outside its bounds.
    fn inc(&mut self, at: i32, f: usize) -> Result<(), ()> {
        if let Some(b) = self.dense {
            if at < 0 || at >= b {
                return Err(());
            }
        } else {
            self.max = self.max.max(at);
        }
        let e = match quick::near(&mut self.near, at) {
            Some(e) => e,
            None => self.m.entry(at).or_insert([0; 3]),
        };
        e[f] = e[f].wrapping_add(1);
        Ok(())
    }
}

/// `round_buffer_t`.
#[derive(Debug, Clone)]
struct RoundBuf {
    pos: i64,
    size: i32,
    start: i32,
    buffer: Vec<i32>,
}

/// `round_buffer_lidx2ridx`: `None` where C's index would be negative.
fn lidx2ridx(offset: i32, size: i32, refpos: i64, pos: i64) -> Option<usize> {
    let s = i64::from(size);
    let ahead = pos.wrapping_sub(refpos);
    if size > 0 && size & (size - 1) == 0 && offset >= 0 && ahead >= 0 {
        // (the sizes are powers of two: no division)
        return Some(((i64::from(offset) + (ahead & (s - 1))) & (s - 1)) as usize);
    }
    let r = (i64::from(offset) + pos.wrapping_sub(refpos) % s) % s;
    usize::try_from(r as i32).ok()
}

impl RoundBuf {
    /// `round_buffer_resize`.
    fn resize(&mut self, needed: i64, cx: &mut Cx<'_, '_>) -> R<()> {
        if needed <= i64::from(self.size) {
            return Ok(());
        }
        if needed > i64::from(i32::MAX / 2) {
            return Err(cx.fail(format!("The coverage buffer would need {needed} entries\n")));
        }
        let mut new_size = if self.size > 0 { self.size } else { 1 };
        while i64::from(new_size) < needed {
            new_size *= 2;
        }
        let mut nbuf: Vec<i32> = Vec::new();
        if nbuf.try_reserve_exact(new_size as usize).is_err() {
            return Err(cx.fail("Could not allocate coverage distribution buffer\n"));
        }
        let st = self.start as usize;
        nbuf.extend_from_slice(&self.buffer[st..]);
        nbuf.extend_from_slice(&self.buffer[..st]);
        nbuf.resize(new_size as usize, 0);
        self.buffer = nbuf;
        self.size = new_size;
        self.start = 0;
        Ok(())
    }

    /// `round_buffer_insert_read`: [from, to), 0-based.
    fn insert(&mut self, from: i64, to: i64, cx: &mut Cx<'_, '_>) -> R<()> {
        if from < self.pos {
            return Err(cx.fail(format!(
                "The reads are not sorted ({from} comes after {}).\n",
                self.pos
            )));
        }
        if to.wrapping_sub(self.pos) > i64::from(self.size) {
            self.resize(to.wrapping_sub(self.pos), cx)?;
        }
        let (Some(mut ifrom), Some(ito)) = (
            lidx2ridx(self.start, self.size, self.pos, from),
            lidx2ridx(self.start, self.size, self.pos, to),
        ) else {
            return Err(cx.refuse("a coverage block lies before the coverage buffer (samtools 1.25 writes outside it)"));
        };
        if ifrom > ito {
            for v in &mut self.buffer[ifrom..] {
                *v = v.wrapping_add(1);
            }
            ifrom = 0;
        }
        for v in &mut self.buffer[ifrom..ito] {
            *v = v.wrapping_add(1);
        }
        Ok(())
    }
}

/// `refstats`.
#[derive(Debug, Clone, Default)]
struct RefStats {
    total: i32,
    count: i32,
    combinedlen: i64,
    minlen: i64,
    maxlen: i64,
    avglen: f32,
    avggc: f32,
    names: Vec<Option<Vec<u8>>>,
    reflen: Vec<i64>,
    refgc: Vec<f32>,
    refn: Vec<i64>,
}

/// `stats_t`.
struct Stats {
    nquals: i32,
    nbases: i32,
    ngc: i32,
    nindels: i32,
    quals_1st: Vec<Vec<u64>>,
    quals_2nd: Vec<Vec<u64>>,
    gc_1st: Vec<u64>,
    gc_2nd: Vec<u64>,
    acgtno_cycles_1st: Vec<Acgtno>,
    acgtno_cycles_2nd: Vec<Acgtno>,
    acgtno_revcomp: Vec<Acgtno>,
    read_lengths: Vec<u64>,
    read_lengths_1st: Vec<u64>,
    read_lengths_2nd: Vec<u64>,
    insertions: Vec<u64>,
    deletions: Vec<u64>,
    ins_cycles_1st: Vec<u64>,
    ins_cycles_2nd: Vec<u64>,
    del_cycles_1st: Vec<u64>,
    del_cycles_2nd: Vec<u64>,
    isize: Isize,
    mapping_qualities: Vec<u64>,
    max_len: i32,
    max_len_1st: i32,
    max_len_2nd: i32,
    max_qual: i32,
    max_qual_alloc: i32,
    is_sorted: bool,
    total_len: u64,
    total_len_1st: u64,
    total_len_2nd: u64,
    total_len_dup: u64,
    nreads_1st: u64,
    nreads_2nd: u64,
    nreads_other: u64,
    nreads_filtered: u64,
    nreads_dup: u64,
    nreads_unmapped: u64,
    nreads_single_mapped: u64,
    nreads_paired_and_mapped: u64,
    nreads_properly_paired: u64,
    nreads_paired_tech: u64,
    nreads_anomalous: u64,
    nreads_mq0: u64,
    nbases_mapped: u64,
    nbases_mapped_cigar: u64,
    nbases_trimmed: u64,
    nmismatches: u64,
    nreads_qcfailed: u64,
    nreads_secondary: u64,
    nreads_supplementary: u64,
    chk_names: u32,
    chk_reads: u32,
    chk_quals: u32,
    igcd: u32,
    /// `gcd[0..ngcd]` (`ngcd` is its length).
    gcd: Vec<Gcd>,
    tid: i32,
    gcd_pos: i64,
    pos: i64,
    ncov: i32,
    /// `cov[0..ncov]`, sparse (ledger D15).
    cov: BTreeMap<i32, u64>,
    cov_rbuf: RoundBuf,
    /// The fetched part of `rseq_buf` (`nrseq_buf` codes; C's zeros beyond are never read).
    rseq_buf: Vec<u8>,
    mrseq_buf: i32,
    rseq_pos: i64,
    nrseq_buf: i64,
    mpc_buf: Option<Vec<u64>>,
    reg_from: i64,
    reg_to: i64,
    /// `regions[0..nregions]`, `None` for C's NULL.
    regions: Option<Vec<Reg>>,
    /// The reads without a place were asked for (region `*`, ledger D17).
    unplaced: bool,
    sum_qual: f64,
    rg_hash: Option<HashSet<Vec<u8>>>,
    split_name: Option<Vec<u8>>,
    chunks: Vec<(i64, i64)>,
    nchunks: u32,
    pair_count: u32,
    target_count: u64,
    last_pair_tid: u32,
    last_read_flush: u32,
    acgtno_barcode: Vec<Acgtno>,
    quals_barcode: Vec<u64>,
    tags: [Barcode; 4],
    error_number: u32,
    rstat: Option<RefStats>,
    /// The overlap table of `-p`, one per statistics object (ledger D17 (u)).
    pairs: NameMap<Pair>,
    /// Counts that are not in the tables above yet.
    quick: Quick,
}

impl Stats {
    /// Puts what [`Quick`] holds into the tables that are printed.
    fn fold(&mut self) {
        self.quick.fold(
            [&mut self.acgtno_cycles_1st, &mut self.acgtno_cycles_2nd],
            &mut self.acgtno_revcomp,
            [&mut self.quals_1st, &mut self.quals_2nd],
            &mut self.sum_qual,
        );
        for (i, n) in (0..).zip(std::mem::take(&mut self.quick.cov)) {
            if n != 0 {
                let e = self.cov.entry(i).or_insert(0);
                *e = e.wrapping_add(n);
            }
        }
        self.isize.fold();
    }
}

/// `stats_init`.
fn stats_init() -> Stats {
    let bc = |t: &[u8; 2], q: &[u8; 2]| Barcode {
        tag: *t,
        qual: *q,
        nbases: 0,
        tag_sep: -1,
        max_qual: -1,
        offset: 0,
    };
    Stats {
        nquals: 257,
        nbases: 300,
        ngc: 200,
        nindels: 300,
        quals_1st: Vec::new(),
        quals_2nd: Vec::new(),
        gc_1st: Vec::new(),
        gc_2nd: Vec::new(),
        acgtno_cycles_1st: Vec::new(),
        acgtno_cycles_2nd: Vec::new(),
        acgtno_revcomp: Vec::new(),
        read_lengths: Vec::new(),
        read_lengths_1st: Vec::new(),
        read_lengths_2nd: Vec::new(),
        insertions: Vec::new(),
        deletions: Vec::new(),
        ins_cycles_1st: Vec::new(),
        ins_cycles_2nd: Vec::new(),
        del_cycles_1st: Vec::new(),
        del_cycles_2nd: Vec::new(),
        isize: Isize::new(0),
        mapping_qualities: Vec::new(),
        max_len: 0,
        max_len_1st: 0,
        max_len_2nd: 0,
        max_qual: 0,
        max_qual_alloc: 0,
        is_sorted: true,
        total_len: 0,
        total_len_1st: 0,
        total_len_2nd: 0,
        total_len_dup: 0,
        nreads_1st: 0,
        nreads_2nd: 0,
        nreads_other: 0,
        nreads_filtered: 0,
        nreads_dup: 0,
        nreads_unmapped: 0,
        nreads_single_mapped: 0,
        nreads_paired_and_mapped: 0,
        nreads_properly_paired: 0,
        nreads_paired_tech: 0,
        nreads_anomalous: 0,
        nreads_mq0: 0,
        nbases_mapped: 0,
        nbases_mapped_cigar: 0,
        nbases_trimmed: 0,
        nmismatches: 0,
        nreads_qcfailed: 0,
        nreads_secondary: 0,
        nreads_supplementary: 0,
        chk_names: 0,
        chk_reads: 0,
        chk_quals: 0,
        igcd: 0,
        gcd: Vec::new(),
        tid: -1,
        gcd_pos: -1,
        pos: 0,
        ncov: 0,
        cov: BTreeMap::new(),
        cov_rbuf: RoundBuf {
            pos: 0,
            size: 0,
            start: 0,
            buffer: Vec::new(),
        },
        rseq_buf: Vec::new(),
        mrseq_buf: 0,
        rseq_pos: -1,
        nrseq_buf: 0,
        mpc_buf: None,
        reg_from: 0,
        reg_to: 0,
        regions: None,
        unplaced: false,
        sum_qual: 0.0,
        rg_hash: None,
        split_name: None,
        chunks: Vec::new(),
        nchunks: 0,
        pair_count: 0,
        target_count: 0,
        last_pair_tid: (-2i32) as u32,
        last_read_flush: 0,
        acgtno_barcode: Vec::new(),
        quals_barcode: Vec::new(),
        tags: [
            bc(b"BC", b"QT"),
            bc(b"CR", b"CY"),
            bc(b"OX", b"BZ"),
            bc(b"RX", b"QX"),
        ],
        error_number: 0,
        rstat: None,
        pairs: NameMap::default(),
        quick: Quick::default(),
    }
}

/// `coverage_idx`: `None` where C's division traps.
fn coverage_idx(min: i32, max: i32, n: i32, step: i32, depth: i32) -> Option<i32> {
    if depth < min {
        return Some(0);
    }
    if depth > max {
        return Some(n.wrapping_sub(1));
    }
    let above = depth.wrapping_sub(min);
    if step == 1 {
        return Some(above.wrapping_add(1));
    }
    above.checked_div(step).map(|q| q.wrapping_add(1))
}

/// `stats->cov[idp]++`, refused where C writes outside `cov`.
fn cov_inc(st: &mut Stats, info: &Info, depth: i32, cx: &mut Cx<'_, '_>) -> R<()> {
    match coverage_idx(info.cov_min, info.cov_max, st.ncov, info.cov_step, depth) {
        Some(i) if i >= 0 && i < st.ncov => {
            let e = match quick::near(&mut st.quick.cov, i) {
                Some(e) => e,
                None => st.cov.entry(i).or_insert(0),
            };
            *e = e.wrapping_add(1);
            Ok(())
        }
        _ => Err(cx.refuse(&format!(
            "the depth {depth} falls outside the coverage table of -c {},{},{} (samtools 1.25 writes outside it)",
            info.cov_min, info.cov_max, info.cov_step
        ))),
    }
}

/// `round_buffer_flush`.
fn round_buffer_flush(st: &mut Stats, info: &Info, pos: i64, cx: &mut Cx<'_, '_>) -> R<()> {
    if pos == st.cov_rbuf.pos {
        return Ok(());
    }
    let new_pos = pos;
    let mut pos = pos;
    let size = st.cov_rbuf.size;
    if pos == -1 || pos.wrapping_sub(st.cov_rbuf.pos) >= i64::from(size) {
        pos = st.cov_rbuf.pos + i64::from(size) - 1;
    }
    if pos < st.cov_rbuf.pos {
        return Err(cx.fail(format!(
            "Expected coordinates in ascending order, got {pos} after {}\n",
            st.cov_rbuf.pos
        )));
    }
    let start = st.cov_rbuf.start;
    let Some(ito) = lidx2ridx(start, size, st.cov_rbuf.pos, pos - 1) else {
        return Err(cx.refuse(
            "the coverage buffer is flushed before its start (samtools 1.25 reads outside it)",
        ));
    };
    let mut ifrom = start as usize;
    let mut before = (0, 0);
    if ifrom > ito {
        before = (ifrom, size as usize);
        ifrom = 0;
    }
    for (a, b) in [before, (ifrom, ito + 1)] {
        for ibuf in a..b {
            let d = st.cov_rbuf.buffer[ibuf];
            if d == 0 {
                continue;
            }
            cov_inc(st, info, d, cx)?;
            st.cov_rbuf.buffer[ibuf] = 0;
        }
    }
    st.cov_rbuf.start = if new_pos == -1 {
        0
    } else {
        lidx2ridx(start, size, st.cov_rbuf.pos, pos).map_or(0, |v| v as i32)
    };
    st.cov_rbuf.pos = new_pos;
    Ok(())
}

/// `bwa_trim_read`.
fn bwa_trim_read(trim_qual: i32, quals: &[u8], len: i32, reverse: bool) -> i32 {
    if len < BWA_MIN_RDLEN {
        return 0;
    }
    let max_trimmed = len - BWA_MIN_RDLEN + 1;
    let (mut sum, mut max_sum, mut max_l) = (0i32, 0i32, 0i32);
    for l in 0..max_trimmed {
        let q = quals[if reverse { l } else { len - 1 - l } as usize];
        sum = sum.wrapping_add(trim_qual.wrapping_sub(i32::from(q)));
        if sum < 0 {
            break;
        }
        if sum > max_sum {
            max_sum = sum;
            max_l = l;
        }
    }
    max_l
}

fn read_order(b: &Bam1) -> u32 {
    let f = b.core.flag;
    if f & BAM_FPAIRED != 0 {
        (if f & BAM_FREAD1 != 0 { ORDER_FIRST } else { 0 })
            + (if f & BAM_FREAD2 != 0 { ORDER_LAST } else { 0 })
    } else {
        ORDER_FIRST
    }
}

fn cig(b: &Bam1, i: usize) -> (u32, i32) {
    let c = b.cigar_op(i);
    (c & 0xf, (c >> 4) as i32)
}

/// `count_indels`.
fn count_indels(st: &mut Stats, b: &Bam1, h: &SamHdr, cx: &mut Cx<'_, '_>) -> R<()> {
    let is_fwd = b.core.flag & BAM_FREVERSE == 0;
    let order = read_order(b);
    let mut icycle = 0i32;
    let read_len = b.core.l_qseq;
    for icig in 0..b.core.n_cigar as usize {
        let (op, ncig) = cig(b, icig);
        if ncig == 0 {
            continue;
        }
        if op == BAM_CINS {
            let idx = if is_fwd {
                icycle
            } else {
                read_len.wrapping_sub(icycle).wrapping_sub(ncig)
            };
            if idx < 0 {
                return Err(cx.fail(format!("FIXME: read_len={read_len} vs icycle={icycle}\n")));
            }
            if idx >= st.nbases {
                return Err(cx.fail(format!(
                    "FIXME: {idx} vs {}, {}:{} {}\n",
                    st.nbases,
                    tname(h, b.core.tid),
                    b.core.pos + 1,
                    String::from_utf8_lossy(b.qname())
                )));
            }
            if order == ORDER_FIRST {
                st.ins_cycles_1st[idx as usize] += 1;
            }
            if order == ORDER_LAST {
                st.ins_cycles_2nd[idx as usize] += 1;
            }
            icycle = icycle.wrapping_add(ncig);
            if ncig <= st.nindels {
                st.insertions[(ncig - 1) as usize] += 1;
            }
            continue;
        }
        if op == BAM_CDEL {
            let idx = if is_fwd {
                icycle.wrapping_sub(1)
            } else {
                read_len.wrapping_sub(icycle).wrapping_sub(1)
            };
            if idx < 0 {
                continue;
            }
            if idx >= st.nbases {
                return Err(cx.fail(format!("FIXME: {idx} vs {}\n", st.nbases)));
            }
            if order == ORDER_FIRST {
                st.del_cycles_1st[idx as usize] += 1;
            }
            if order == ORDER_LAST {
                st.del_cycles_2nd[idx as usize] += 1;
            }
            if ncig <= st.nindels {
                st.deletions[(ncig - 1) as usize] += 1;
            }
            continue;
        }
        if op != BAM_CREF_SKIP && op != BAM_CHARD_CLIP && op != BAM_CPAD {
            icycle = icycle.wrapping_add(ncig);
        }
    }
    Ok(())
}

/// `unclipped_length`.
fn unclipped_length(b: &Bam1) -> i32 {
    let mut read_len = b.core.l_qseq;
    for i in 0..b.core.n_cigar as usize {
        let (op, len) = cig(b, i);
        if op == BAM_CHARD_CLIP {
            read_len = read_len.wrapping_add(len);
        }
    }
    read_len
}

/// A byte of the record's data that C reads, refused when it lies outside the record.
fn data_at(b: &Bam1, off: i64, cx: &mut Cx<'_, '_>) -> R<u8> {
    match usize::try_from(off).ok().and_then(|o| b.data.get(o)) {
        Some(&v) => Ok(v),
        None => Err(cx.refuse(&format!(
            "the CIGAR of read {} runs past its SEQ and QUAL (samtools 1.25 reads outside the record)",
            String::from_utf8_lossy(b.qname())
        ))),
    }
}

/// `count_mismatches_per_cycle`.
fn count_mismatches_per_cycle(
    st: &mut Stats,
    b: &Bam1,
    read_len: i32,
    h: &SamHdr,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    let is_fwd = b.core.flag & BAM_FREVERSE == 0;
    let (mut iread, mut icycle) = (0i32, 0i32);
    let mut iref = b.core.pos.wrapping_sub(st.rseq_pos);
    let so = b.seq_offset() as i64;
    let qo = b.qual_offset() as i64;
    let qn = || String::from_utf8_lossy(b.qname()).into_owned();
    for icig in 0..b.core.n_cigar as usize {
        let (op, ncig) = cig(b, icig);
        match op {
            BAM_CINS => {
                iread = iread.wrapping_add(ncig);
                icycle = icycle.wrapping_add(ncig);
                continue;
            }
            BAM_CDEL => {
                iref = iref.wrapping_add(i64::from(ncig));
                continue;
            }
            BAM_CSOFT_CLIP => {
                icycle = icycle.wrapping_add(ncig);
                iread = iread.wrapping_add(ncig);
                continue;
            }
            BAM_CHARD_CLIP => {
                icycle = icycle.wrapping_add(ncig);
                continue;
            }
            _ => {}
        }
        if op == BAM_CREF_SKIP || op == BAM_CPAD {
            continue;
        }
        if op != BAM_CMATCH && op != BAM_CEQUAL && op != BAM_CDIFF {
            return Err(cx.fail(format!(
                "TODO: cigar {op}, {}:{} {}\n",
                tname(h, b.core.tid),
                b.core.pos + 1,
                qn()
            )));
        }
        if i64::from(ncig) + iref > st.nrseq_buf {
            return Err(cx.fail(format!(
                "FIXME: {ncig}+{iref} > {}, {}, {}:{}\n",
                st.nrseq_buf,
                qn(),
                tname(h, b.core.tid),
                b.core.pos + 1
            )));
        }
        let nq = st.nquals;
        let limit = nq.wrapping_mul(st.nbases);
        for _ in 0..ncig {
            if iref < 0 || iread < 0 {
                return Err(cx.refuse(
                    "a read starts before the reference buffer (samtools 1.25 reads outside it)",
                ));
            }
            let sb = data_at(b, so + i64::from(iread >> 1), cx)?;
            let cread = if iread & 1 == 0 { sb >> 4 } else { sb & 0xf };
            let cref = st.rseq_buf[iref as usize];
            let mut slot: Option<i32> = None;
            if cread == 15 {
                let idx = if is_fwd {
                    icycle
                } else {
                    read_len.wrapping_sub(icycle).wrapping_sub(1)
                };
                if idx > st.max_len {
                    return Err(cx.fail(format!("mpc: {idx}>{}\n", st.max_len)));
                }
                let idx = idx.wrapping_mul(nq);
                if idx >= limit {
                    return Err(cx.fail("FIXME: mpc_buf overflow\n"));
                }
                slot = Some(idx);
            } else if cref != 0 && cread != 0 && cref != cread {
                let qual = data_at(b, qo + i64::from(iread), cx)?.wrapping_add(1);
                let idx = if is_fwd {
                    icycle
                } else {
                    read_len.wrapping_sub(icycle).wrapping_sub(1)
                };
                if idx > st.max_len {
                    return Err(cx.fail(format!(
                        "mpc: {idx}>{} ({} {} {})\n",
                        st.max_len,
                        tname(h, b.core.tid),
                        b.core.pos + 1,
                        qn()
                    )));
                }
                let idx = idx.wrapping_mul(nq).wrapping_add(i32::from(qual));
                if idx >= limit {
                    return Err(cx.fail("FIXME: mpc_buf overflow\n"));
                }
                slot = Some(idx);
            }
            if let Some(idx) = slot {
                let Some(mpc) = st.mpc_buf.as_mut() else {
                    return Ok(());
                };
                let Some(v) = usize::try_from(idx).ok().and_then(|i| mpc.get_mut(i)) else {
                    return Err(cx.refuse(&format!(
                        "read {} gives a mismatch cycle outside the table (samtools 1.25 writes outside it)",
                        qn()
                    )));
                };
                *v += 1;
            }
            iref += 1;
            iread = iread.wrapping_add(1);
            icycle = icycle.wrapping_add(1);
        }
    }
    Ok(())
}

/// `read_ref_seq`.
fn read_ref_seq(
    st: &mut Stats,
    info: &mut Info,
    h: &SamHdr,
    tid: i32,
    pos: i64,
    end: i64,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    if end >= pos + i64::from(st.mrseq_buf) - 1 && i64::from(st.mrseq_buf) < end - pos {
        st.mrseq_buf = (end - pos) as i32;
    }
    let Some(name) = h.tid2name(tid).map(<[u8]>::to_vec) else {
        return Err(cx.refuse(&format!(
            "a mapped read has the reference id {tid}, which the header does not name (samtools 1.25 looks up a NULL name in the FASTA index)"
        )));
    };
    let Some(fai) = info.fai.as_mut() else {
        return Ok(());
    };
    let (seq, len) = fai.fetch_seq64(&name, pos, pos + i64::from(st.mrseq_buf) - 1, &mut cx.log);
    if len < 0 {
        return Err(cx.fail(format!(
            "Failed to fetch the sequence \"{}\"\n",
            String::from_utf8_lossy(&name)
        )));
    }
    let seq = seq.unwrap_or_default();
    st.rseq_buf.clear();
    st.rseq_buf
        .extend(seq.iter().take(len as usize).map(|&c| match c {
            b'A' | b'a' => 1,
            b'C' | b'c' => 2,
            b'G' | b'g' => 4,
            b'T' | b't' => 8,
            _ => 0,
        }));
    st.nrseq_buf = st.rseq_buf.len() as i64;
    st.rseq_pos = pos;
    st.tid = tid;
    Ok(())
}

/// `fai_gc_content`.
fn fai_gc_content(st: &Stats, pos: i64, len: i32, cx: &mut Cx<'_, '_>) -> R<f32> {
    let i = pos - st.rseq_pos;
    if i < 0 {
        return Err(cx.refuse(
            "a GC-depth bin starts before the reference buffer (samtools 1.25 fails the assertion i>=0 in fai_gc_content)",
        ));
    }
    let ito = (i + i64::from(len)).min(st.nrseq_buf);
    let (mut gc, mut count) = (0u32, 0u32);
    let mut k = i;
    while k < ito {
        match st.rseq_buf[k as usize] {
            2 | 4 => {
                gc = gc.wrapping_add(1);
                count = count.wrapping_add(1);
            }
            1 | 8 => count = count.wrapping_add(1),
            _ => {}
        }
        k += 1;
    }
    Ok(if count != 0 {
        gc as f32 / count as f32
    } else {
        0.0
    })
}

/// `realloc_rseq_buffer` (the length only: the buffer holds what is fetched).
fn realloc_rseq_buffer(st: &mut Stats, info: &Info) {
    let mut n = st.nbases.wrapping_mul(10);
    if info.gcd_bin_size > n {
        n = info.gcd_bin_size;
    }
    if st.mrseq_buf < n {
        st.mrseq_buf = n;
    }
}

/// `realloc_qual_buffers`: rows of `new_len + 1` counts for qualities 0..new_max_qual+1. Every
/// row has exactly its size, as C's `realloc` makes it: a `Vec` that grows by itself takes up to
/// twice as much, and ends the program when it does not get it.
fn realloc_qual_buffers(
    st: &mut Stats,
    new_len: i32,
    new_max_qual: i32,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    let n = (new_len + 1) as usize;
    let mq = (new_max_qual + 2) as usize;
    st.max_qual_alloc = mq as i32;
    for q in [&mut st.quals_1st, &mut st.quals_2nd] {
        q.resize_with(mq, Vec::new);
        for r in q.iter_mut() {
            if !resize_exact(r, n) {
                let n = new_len + 1;
                let bytes = (i64::from(n.wrapping_mul(st.nquals)) as u64).wrapping_mul(8);
                return Err(cx.fail(too_long(n, bytes)));
            }
        }
    }
    Ok(())
}

/// C's message for a buffer it cannot have (`"%d (%ld)"`).
fn too_long(n: i32, bytes: u64) -> String {
    format!(
        "Could not realloc buffers, the sequence too long: {n} ({})\n",
        lg(bytes)
    )
}

/// `realloc_buffers`.
fn realloc_buffers(st: &mut Stats, info: &Info, seq_len: i32, cx: &mut Cx<'_, '_>) -> R<()> {
    let n64 = 2 * (1 + i64::from(seq_len) - i64::from(st.nbases)) + i64::from(st.nbases);
    let n = 2i32
        .wrapping_mul(1i32.wrapping_add(seq_len).wrapping_sub(st.nbases))
        .wrapping_add(st.nbases);
    if n64 > NBASES_MAX || i64::from(n) != n64 {
        // the first allocation C makes for this length fails (realloc_qual_buffers)
        let n1 = n.wrapping_add(1);
        let sz = (i64::from(n1.wrapping_mul(st.nquals)) as u64).wrapping_mul(8);
        return Err(cx.fail(too_long(n1, sz)));
    }
    if st.mpc_buf.is_some() && i64::from(n) * i64::from(st.nquals) > i64::from(i32::MAX) {
        return Err(cx.refuse(&format!(
            "a read of {seq_len} bases needs a mismatch table beyond samtools 1.25's int arithmetic (it would allocate a wrapped size)"
        )));
    }
    realloc_qual_buffers(st, n, st.max_qual, cx)?;
    let nu = n as usize;
    let bytes = |count: i32, size: u64| (i64::from(count) as u64).wrapping_mul(size);
    let mut enough = Ok(());
    if let Some(m) = st.mpc_buf.as_mut()
        && !resize_exact(m, nu * st.nquals as usize)
    {
        enough = Err(bytes(n.wrapping_mul(st.nquals), 8));
    }
    for v in [
        &mut st.acgtno_cycles_1st,
        &mut st.acgtno_cycles_2nd,
        &mut st.acgtno_revcomp,
    ] {
        if enough.is_ok() && !resize_exact(v, nu) {
            enough = Err(bytes(n, 48));
        }
    }
    // one count more than C's arrays in the read lengths: RL reads one past the end (0 on both
    // builds)
    for (v, more, said) in [
        (&mut st.read_lengths, 1, 0),
        (&mut st.read_lengths_1st, 1, 0),
        (&mut st.read_lengths_2nd, 1, 0),
        (&mut st.insertions, 0, 0),
        (&mut st.deletions, 0, 0),
        (&mut st.ins_cycles_1st, 1, 1),
        (&mut st.ins_cycles_2nd, 1, 1),
        (&mut st.del_cycles_1st, 1, 1),
        (&mut st.del_cycles_2nd, 1, 1),
    ] {
        if enough.is_ok() && !resize_exact(v, nu + more) {
            enough = Err(bytes(n + said, 8));
        }
    }
    if let Err(size) = enough {
        return Err(cx.fail(too_long(seq_len, size)));
    }
    st.nbases = n;
    st.cov_rbuf.resize(i64::from(seq_len) * 5, cx)?;
    realloc_rseq_buffer(st, info);
    Ok(())
}

/// `update_checksum`.
fn update_checksum(b: &Bam1, st: &mut Stats) {
    st.chk_names = st.chk_names.wrapping_add(hts_crc32(0, b.qname()));
    let seq_len = b.core.l_qseq;
    if seq_len == 0 {
        return;
    }
    let so = b.seq_offset();
    let qo = b.qual_offset();
    let ls = ((seq_len + 1) / 2) as usize;
    if let Some(s) = b.data.get(so..so + ls) {
        st.chk_reads = st.chk_reads.wrapping_add(hts_crc32(0, s));
    }
    if let Some(q) = b.data.get(qo..qo + seq_len as usize) {
        st.chk_quals = st.chk_quals.wrapping_add(hts_crc32(0, q));
    }
}

/// `collect_barcode_stats`.
fn collect_barcode_stats(b: &Bam1, st: &mut Stats, cx: &mut Cx<'_, '_>) {
    let nq = st.nquals as usize;
    for tag in 0..st.tags.len() {
        let t = st.tags[tag];
        let Ok(Some(bo)) = b.aux_get(&t.tag, &mut cx.log) else {
            continue;
        };
        let Some(barcode) = bam_aux2z(&b.data, bo) else {
            continue;
        };
        let barcode = barcode.to_vec();
        let blen = barcode.len() as u32;
        if blen == 0 {
            continue;
        }
        if st.tags[tag].nbases == 0 {
            let offset: u32 = st.tags.iter().map(|x| x.nbases).sum();
            st.tags[tag].offset = offset;
            st.tags[tag].nbases = blen;
            let tot = (offset + blen) as usize;
            st.acgtno_barcode.resize(tot, Acgtno::default());
            st.quals_barcode.resize(tot * nq, 0);
        }
        let t = st.tags[tag];
        let qname = String::from_utf8_lossy(b.qname()).into_owned();
        let tname = String::from_utf8_lossy(&t.tag).into_owned();
        if blen > t.nbases {
            cx.eprint(
                format!("Barcodes with tag {tname} differ in length at sequence '{qname}'\n")
                    .as_bytes(),
            );
            continue;
        }
        let off = t.offset as usize;
        let mut error_flag = false;
        for (i, &c) in barcode.iter().enumerate() {
            let a = &mut st.acgtno_barcode[off + i];
            match c {
                b'A' => a.a += 1,
                b'C' => a.c += 1,
                b'G' => a.g += 1,
                b'T' => a.t += 1,
                b'N' => a.n += 1,
                _ => {
                    let sep = st.tags[tag].tag_sep;
                    if sep >= 0 {
                        if sep != i as i32 {
                            if st.error_number < ERROR_LIMIT {
                                let mut m = format!("Barcode separator for tag {tname} is in a different position or wrong barcode content('").into_bytes();
                                m.extend_from_slice(&barcode);
                                m.extend_from_slice(
                                    format!("') at sequence '{qname}'\n").as_bytes(),
                                );
                                cx.eprint(&m);
                                st.error_number += 1;
                            }
                            error_flag = true;
                        }
                    } else {
                        st.tags[tag].tag_sep = i as i32;
                    }
                }
            }
            if error_flag {
                break;
            }
        }
        if error_flag {
            continue;
        }
        let Ok(Some(qo)) = b.aux_get(&t.qual, &mut cx.log) else {
            continue;
        };
        let Some(barqual) = bam_aux2z(&b.data, qo) else {
            continue;
        };
        if barqual.len() as u32 == blen {
            for (i, &c) in barqual.iter().enumerate() {
                let qual = i32::from(c as i8) - 33;
                if qual >= 0 && qual < st.nquals {
                    st.quals_barcode[(off + i) * nq + qual as usize] += 1;
                    if qual > st.tags[tag].max_qual {
                        st.tags[tag].max_qual = qual;
                    }
                }
            }
        } else {
            let e = st.error_number;
            st.error_number = e.wrapping_add(1);
            if e < ERROR_LIMIT {
                let qn = String::from_utf8_lossy(&t.qual).into_owned();
                cx.eprint(
                    format!("{tname} length and {qn} length don't match for sequence '{qname}'\n")
                        .as_bytes(),
                );
            }
        }
    }
}

/// `collect_orig_read_stats`: the GC count of the read.
fn collect_orig_read_stats(
    b: &Bam1,
    st: &mut Stats,
    info: &Info,
    h: &SamHdr,
    cx: &mut Cx<'_, '_>,
) -> R<i32> {
    let seq_len = b.core.l_qseq;
    st.total_len = st.total_len.wrapping_add(seq_len as u64);
    let f = b.core.flag;
    if f & BAM_FQCFAIL != 0 {
        st.nreads_qcfailed += 1;
    }
    if f & BAM_FPAIRED != 0 {
        st.nreads_paired_tech += 1;
    }
    let order = read_order(b);
    let reverse = f & BAM_FREVERSE != 0;
    let so = b.seq_offset();
    let qo = b.qual_offset();
    let n = seq_len as usize;
    let seq = &b.data[so..so + n.div_ceil(2)];
    let quals = &b.data[qo..qo + n];
    let mut gc_count = 0i32;
    let short = n <= quick::CYCLES;
    if (order == ORDER_FIRST || order == ORDER_LAST) && short {
        if st.quick.full() {
            st.fold();
        }
        gc_count = st.quick.bases(order == ORDER_LAST, reverse, seq, n);
    } else if order == ORDER_FIRST || order == ORDER_LAST {
        let cycles = if order == ORDER_FIRST {
            &mut st.acgtno_cycles_1st[..n]
        } else {
            &mut st.acgtno_cycles_2nd[..n]
        };
        let revcomp = &mut st.acgtno_revcomp[..n];
        let strand = &ON_STRAND[usize::from(reverse)];
        for i in 0..n {
            let rc = if reverse { n - i - 1 } else { i };
            let base = usize::from((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf);
            cycles[rc].add(&OF_BASE[base]);
            revcomp[rc].add(&strand[base]);
            gc_count += i32::from(base == 2 || base == 4);
        }
    }
    let ngc1 = st.ngc - 1;
    let gc_idx_min = gc_count.wrapping_mul(ngc1) / seq_len;
    let mut gc_idx_max = gc_count.wrapping_add(1).wrapping_mul(ngc1) / seq_len;
    if gc_idx_max >= st.ngc {
        gc_idx_max = st.ngc - 1;
    }
    if gc_idx_min < 0 && gc_idx_min < gc_idx_max {
        return Err(
            cx.refuse("a read is too long for samtools 1.25's int arithmetic of the GC histogram")
        );
    }
    let first = match order {
        ORDER_FIRST => {
            st.nreads_1st += 1;
            st.total_len_1st = st.total_len_1st.wrapping_add(seq_len as u64);
            for i in gc_idx_min..gc_idx_max {
                st.gc_1st[i as usize] += 1;
            }
            Some(true)
        }
        ORDER_LAST => {
            st.nreads_2nd += 1;
            st.total_len_2nd = st.total_len_2nd.wrapping_add(seq_len as u64);
            for i in gc_idx_min..gc_idx_max {
                st.gc_2nd[i as usize] += 1;
            }
            Some(false)
        }
        _ => {
            st.nreads_other += 1;
            None
        }
    };
    if info.trim_qual > 0 {
        st.nbases_trimmed =
            st.nbases_trimmed
                .wrapping_add(bwa_trim_read(info.trim_qual, quals, seq_len, reverse) as u64);
    }
    let highest = quals.iter().copied().max().map_or(0, i32::from);
    if let Some(is_first) = first
        && highest <= st.max_qual
        && highest < st.nquals
        && short
        && (highest as usize) < quick::QUALS
    {
        st.quick.quals(!is_first, reverse, quals);
    } else if let Some(is_first) = first
        && highest <= st.max_qual
        && highest < st.nquals
    {
        // the loop below without its two tests, as neither can be true
        let table = if is_first {
            &mut st.quals_1st
        } else {
            &mut st.quals_2nd
        };
        let mut sum = 0u64;
        let mut count = |(i, &qual): (usize, &u8)| {
            table[usize::from(qual)][i] += 1;
            sum += u64::from(qual);
        };
        if reverse {
            quals.iter().rev().enumerate().for_each(&mut count);
        } else {
            quals.iter().enumerate().for_each(&mut count);
        }
        // a sum of integers, exact either way
        st.sum_qual += sum as f64;
    } else if let Some(is_first) = first {
        for i in 0..n {
            let qual = quals[if reverse { n - i - 1 } else { i }];
            if i32::from(qual) >= st.nquals {
                return Err(cx.fail(format!(
                    "TODO: quality too high {qual}>={} ({} {} {})\n",
                    st.nquals,
                    tname(h, b.core.tid),
                    b.core.pos + 1,
                    String::from_utf8_lossy(b.qname())
                )));
            }
            if i32::from(qual) > st.max_qual {
                realloc_qual_buffers(st, st.nbases, i32::from(qual), cx)?;
                st.max_qual = i32::from(qual);
            }
            let q = if is_first {
                &mut st.quals_1st
            } else {
                &mut st.quals_2nd
            };
            q[qual as usize][i] += 1;
            st.sum_qual += f64::from(qual);
        }
    }
    if order == ORDER_FIRST {
        collect_barcode_stats(b, st, cx);
    }
    if f & BAM_FUNMAP != 0 {
        st.nreads_unmapped += 1;
    } else {
        st.nbases_mapped = st.nbases_mapped.wrapping_add(seq_len as u64);
        if b.core.qual == 0 {
            st.nreads_mq0 += 1;
        }
        if f & BAM_FPAIRED == 0 || f & (BAM_FUNMAP | BAM_FMUNMAP) != 0 {
            st.nreads_single_mapped += 1;
        } else {
            st.nreads_paired_and_mapped += 1;
            if f & (BAM_FPAIRED | BAM_FPROPER_PAIR) == BAM_FPAIRED | BAM_FPROPER_PAIR {
                st.nreads_properly_paired += 1;
            }
            if b.core.tid != b.core.mtid {
                st.nreads_anomalous += 1;
            }
        }
    }
    Ok(gc_count)
}

/// `cleanup_overlaps`: the number of entries removed.
fn cleanup_overlaps(pairs: &mut NameMap<Pair>, max: i64) -> u32 {
    let before = pairs.len();
    pairs.retain(|_, v| v.chunks.last().is_some_and(|c| c.1 >= max));
    (before - pairs.len()) as u32
}

/// `remove_overlaps`: [pmin, pmax), 0-based; -1 ends the record.
fn remove_overlaps(
    b: &Bam1,
    st: &mut Stats,
    mut pmin: i64,
    pmax: i64,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    let f = b.core.flag;
    let order = (if f & BAM_FREAD1 != 0 { ORDER_FIRST } else { 0 })
        + (if f & BAM_FREAD2 != 0 { ORDER_LAST } else { 0 });
    if f & BAM_FPAIRED == 0
        || f & BAM_FMUNMAP != 0
        || b.core.isize.wrapping_abs() >= i64::from(2i32.wrapping_mul(b.core.l_qseq))
        || (order != ORDER_FIRST && order != ORDER_LAST)
    {
        if pmin >= 0 {
            st.cov_rbuf.insert(pmin, pmax, cx)?;
        }
        return Ok(());
    }
    let qname = b.qname();
    match st.pairs.get_mut(qname) {
        None => {
            if pmin == -1 {
                return Ok(());
            }
            st.pairs.insert(
                qname.to_vec(),
                Pair {
                    first: order,
                    chunks: vec![(pmin, pmax)],
                },
            );
            st.pair_count = st.pair_count.wrapping_add(1);
        }
        Some(pc) => {
            if order == pc.first {
                if pmin == -1 {
                    return Ok(());
                }
                pc.chunks.push((pmin, pmax));
            } else {
                if pmin == -1 {
                    st.pairs.remove(qname);
                    st.pair_count = st.pair_count.wrapping_sub(1);
                    return Ok(());
                }
                for &(beg, end) in &pc.chunks {
                    if pmin >= end {
                        continue;
                    }
                    if pmax <= beg {
                        break;
                    }
                    if pmin < beg {
                        st.cov_rbuf.insert(pmin, beg, cx)?;
                        pmin = beg;
                    }
                    if pmax <= end {
                        st.nbases_mapped_cigar =
                            st.nbases_mapped_cigar.wrapping_sub((pmax - pmin) as u64);
                        return Ok(());
                    }
                    st.nbases_mapped_cigar =
                        st.nbases_mapped_cigar.wrapping_sub((end - pmin) as u64);
                    pmin = end;
                }
            }
        }
    }
    st.cov_rbuf.insert(pmin, pmax, cx)
}

/// `is_in_regions`.
fn is_in_regions(b: &Bam1, st: &mut Stats, cx: &mut Cx<'_, '_>) -> R<bool> {
    let Some(regions) = st.regions.as_mut() else {
        return Ok(true);
    };
    let tid = b.core.tid;
    if tid < 0 && st.unplaced {
        // no place, so no piece of a target either
        st.chunks.clear();
        (st.nchunks, st.reg_from, st.reg_to) = (0, 0, 0);
        return Ok(true);
    }
    if tid < 0 || tid as usize >= regions.len() {
        return Ok(false);
    }
    if !st.is_sorted {
        return Err(cx.fail("The BAM must be sorted in order for -t to work.\n"));
    }
    let reg = &mut regions[tid as usize];
    if reg.cpos == reg.pos.len() {
        return Ok(false);
    }
    let pos = b.core.pos;
    let mut i = reg.cpos;
    while i < reg.pos.len() && reg.pos[i].1 <= pos {
        i += 1;
    }
    if i >= reg.pos.len() {
        reg.cpos = reg.pos.len();
        return Ok(false);
    }
    let endpos = b.endpos();
    if endpos < reg.pos[i].0 {
        return Ok(false);
    }
    reg.cpos = i;
    st.reg_from = reg.pos[i].0;
    st.reg_to = reg.pos[i].1;
    st.chunks.clear();
    while i < reg.pos.len() {
        if pos < reg.pos[i].1 && endpos >= reg.pos[i].0 {
            st.chunks
                .push(((pos + 1).max(reg.pos[i].0), endpos.min(reg.pos[i].1)));
        }
        i += 1;
    }
    st.nchunks = st.chunks.len() as u32;
    Ok(true)
}

/// `collect_stats`.
fn collect_stats(
    b: &Bam1,
    st: &mut Stats,
    info: &mut Info,
    h: &SamHdr,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    if !is_in_regions(b, st, cx)? {
        return Ok(());
    }
    if let Some(rg) = &st.rg_hash {
        let Ok(Some(o)) = b.aux_get(b"RG", &mut cx.log) else {
            return Ok(());
        };
        if b.data.get(o) != Some(&b'Z') {
            return Ok(());
        }
        let v = &b.data[o + 1..];
        let v = &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())];
        if !rg.contains(v) {
            return Ok(());
        }
    }
    let flag = i32::from(b.core.flag);
    if info.flag_require != 0 && flag & info.flag_require != info.flag_require {
        st.nreads_filtered += 1;
        return Ok(());
    }
    if info.flag_filter != 0 && flag & info.flag_filter != 0 {
        st.nreads_filtered += 1;
        return Ok(());
    }
    if info.filter_readlen != -1 && b.core.l_qseq != info.filter_readlen {
        return Ok(());
    }
    update_checksum(b, st);
    let f = b.core.flag;
    if f & BAM_FSECONDARY != 0 {
        st.nreads_secondary += 1;
        return Ok(());
    }
    if f & BAM_FSUPPLEMENTARY != 0 {
        st.nreads_supplementary += 1;
    }
    let seq_len = b.core.l_qseq;
    if seq_len == 0 {
        return Ok(());
    }
    let order = read_order(b);
    let read_len = unclipped_length(b);
    if read_len >= st.nbases {
        realloc_buffers(st, info, read_len, cx)?;
    }
    if read_len < 0 {
        return Err(cx.refuse(&format!(
            "the hard clips of read {} make its length negative in samtools 1.25's int arithmetic",
            String::from_utf8_lossy(b.qname())
        )));
    }
    if st.max_len < read_len {
        st.max_len = read_len;
    }
    if order == ORDER_FIRST && st.max_len_1st < read_len {
        st.max_len_1st = read_len;
    }
    if order == ORDER_LAST && st.max_len_2nd < read_len {
        st.max_len_2nd = read_len;
    }
    if f & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP) == 0 {
        st.mapping_qualities[b.core.qual as usize] += 1;
    }
    let original = f & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0;
    let mut gc_count = 0;
    if original {
        if f & BAM_FDUP != 0 {
            st.total_len_dup = st.total_len_dup.wrapping_add(seq_len as u64);
            st.nreads_dup += 1;
        }
        st.read_lengths[read_len as usize] += 1;
        if order == ORDER_FIRST {
            st.read_lengths_1st[read_len as usize] += 1;
        }
        if order == ORDER_LAST {
            st.read_lengths_2nd[read_len as usize] += 1;
        }
        gc_count = collect_orig_read_stats(b, st, info, h, cx)?;
    }
    if f & BAM_FUNMAP != 0 {
        return Ok(());
    }
    count_indels(st, b, h, cx)?;
    let paired_mapped = f & BAM_FPAIRED != 0 && f & (BAM_FUNMAP | BAM_FMUNMAP) == 0;
    if paired_mapped && original {
        let mut isize = b.core.isize as i32;
        if isize < 0 {
            isize = isize.wrapping_neg();
        }
        if info.nisize > 0 && isize > info.nisize {
            isize = info.nisize;
        }
        if isize > 0 || b.core.tid == b.core.mtid {
            let pos_fst = b.core.mpos.wrapping_sub(b.core.pos);
            let is_fst: i64 = if f & BAM_FREAD1 != 0 { 1 } else { -1 };
            let is_fwd: i64 = if f & BAM_FREVERSE != 0 { -1 } else { 1 };
            let is_mfwd: i64 = if f & BAM_FMREVERSE != 0 { -1 } else { 1 };
            let fp = is_fst.wrapping_mul(pos_fst);
            // 0 inward, 1 outward, 2 other
            let which = if is_fwd * is_mfwd > 0 {
                2
            } else if fp > 0 {
                usize::from(is_fst * is_fwd <= 0)
            } else if fp < 0 {
                usize::from(is_fst * is_fwd > 0)
            } else {
                0
            };
            if st.isize.inc(isize, which).is_err() {
                return Err(cx.refuse(&format!(
                    "the insert size {isize} of read {} falls outside the insert size table (samtools 1.25 writes outside it)",
                    String::from_utf8_lossy(b.qname())
                )));
            }
        }
    }
    if let Ok(Some(nm)) = b.aux_get(b"NM", &mut cx.log) {
        st.nmismatches = st.nmismatches.wrapping_add(bam_aux2i(&b.data, nm) as u64);
    }
    if b.core.n_cigar == 0 {
        return Err(cx.fail("FIXME: mapped read with no cigar?\n"));
    }
    let mut readlen = seq_len;
    if st.regions.is_some() {
        let mut iref = b.core.pos + 1;
        for i in 0..b.core.n_cigar as usize {
            let (op, oplen) = cig(b, i);
            let mut ncig = oplen;
            if ncig == 0 {
                continue;
            }
            if op == BAM_CDEL {
                readlen = readlen.wrapping_add(ncig);
            } else if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                if iref < st.reg_from {
                    ncig = (i64::from(ncig) - (st.reg_from - iref)) as i32;
                }
                if iref + i64::from(oplen) - 1 > st.reg_to {
                    ncig = (i64::from(ncig) - (iref + i64::from(oplen) - 1 - st.reg_to)) as i32;
                }
                if ncig < 0 {
                    ncig = 0;
                }
                st.nbases_mapped_cigar = st.nbases_mapped_cigar.wrapping_add(ncig as u64);
                iref += i64::from(oplen);
            } else if op == BAM_CINS {
                iref += i64::from(ncig);
                if iref >= st.reg_from && iref <= st.reg_to {
                    st.nbases_mapped_cigar = st.nbases_mapped_cigar.wrapping_add(ncig as u64);
                }
            }
        }
    } else {
        for i in 0..b.core.n_cigar as usize {
            let (op, oplen) = cig(b, i);
            if op == BAM_CMATCH || op == BAM_CINS || op == BAM_CEQUAL || op == BAM_CDIFF {
                st.nbases_mapped_cigar = st.nbases_mapped_cigar.wrapping_add(oplen as u64);
            }
            if op == BAM_CDEL {
                readlen = readlen.wrapping_add(oplen);
            }
        }
    }
    if st.tid == b.core.tid && b.core.pos < st.pos {
        st.is_sorted = false;
    }
    st.pos = b.core.pos;
    if !st.is_sorted {
        return Ok(());
    }
    let tid = b.core.tid;
    let pos = b.core.pos;
    if st.tid == -1 || st.tid != tid {
        round_buffer_flush(st, info, -1, cx)?;
    }
    st.last_read_flush = st.last_read_flush.wrapping_add(1);
    if st.pair_count > DEFAULT_PAIR_MAX && st.last_read_flush > DEFAULT_PAIR_MAX {
        let c = cleanup_overlaps(&mut st.pairs, pos);
        st.pair_count = st.pair_count.wrapping_sub(c);
        st.last_read_flush = 0;
    }
    if st.last_pair_tid != tid as u32 {
        let c = cleanup_overlaps(&mut st.pairs, i64::MAX - 1);
        st.pair_count = st.pair_count.wrapping_sub(c);
        st.last_pair_tid = tid as u32;
        st.last_read_flush = 0;
    }
    let bin = i64::from(info.gcd_bin_size);
    let rl = i64::from(readlen);
    if info.fai.is_some() {
        let mut inc_ref = 0i64;
        let mut inc_gcd = false;
        if st.rseq_pos == -1 || st.tid != tid || st.rseq_pos + st.nrseq_buf < pos + rl {
            inc_ref = pos + rl;
            inc_gcd = true;
        } else if st.gcd_pos + bin < pos + rl {
            inc_gcd = true;
            if st.rseq_pos + st.nrseq_buf < pos + bin {
                inc_ref = pos + bin;
            }
        }
        if inc_gcd {
            st.igcd = st.igcd.wrapping_add(1);
            if st.igcd as usize >= st.gcd.len() {
                realloc_gcd_buffer(st, info);
            }
            if inc_ref != 0 {
                read_ref_seq(st, info, h, tid, pos, inc_ref, cx)?;
            }
            st.gcd_pos = pos;
            let gc = fai_gc_content(st, st.gcd_pos, info.gcd_bin_size, cx)?;
            let i = st.igcd as usize;
            st.gcd[i].gc = gc;
        }
        count_mismatches_per_cycle(st, b, read_len, h, cx)?;
    } else if st.gcd_pos == -1 || st.tid != tid || pos - st.gcd_pos > bin {
        st.tid = tid;
        st.gcd_pos = pos;
        st.igcd = st.igcd.wrapping_add(1);
        if st.igcd as usize >= st.gcd.len() {
            realloc_gcd_buffer(st, info);
        }
    }
    let i = st.igcd as usize;
    st.gcd[i].depth = st.gcd[i].depth.wrapping_add(1);
    if info.fai.is_none() {
        st.gcd[i].gc += gc_count as f32 / seq_len as f32;
    }
    round_buffer_flush(st, info, pos, cx)?;
    let n_cigar = b.core.n_cigar as usize;
    if st.regions.is_some() {
        let mut p = pos;
        let (mut i, mut j) = (0usize, 0usize);
        while j < n_cigar && i < st.nchunks as usize {
            let (op, oplen) = cig(b, j);
            let (cb, ce) = st.chunks[i];
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                let pmin = p.max(cb - 1);
                let pmax = (p + i64::from(oplen)).min(ce);
                if pmax > pmin {
                    if info.remove_overlaps {
                        remove_overlaps(b, st, pmin, pmax, cx)?;
                    } else {
                        st.cov_rbuf.insert(pmin, pmax, cx)?;
                    }
                }
            }
            let pnew = p + if cigar_type(op) & 2 != 0 {
                i64::from(oplen)
            } else {
                0
            };
            if pnew >= ce {
                i += 1;
            } else {
                j += 1;
                p = pnew;
            }
        }
    } else {
        let mut p = pos;
        for j in 0..n_cigar {
            let (op, oplen) = cig(b, j);
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                if info.remove_overlaps {
                    remove_overlaps(b, st, p, p + i64::from(oplen), cx)?;
                } else {
                    st.cov_rbuf.insert(p, p + i64::from(oplen), cx)?;
                }
            }
            if cigar_type(op) & 2 != 0 {
                p += i64::from(oplen);
            }
        }
    }
    if info.remove_overlaps {
        remove_overlaps(b, st, -1, -1, cx)?;
    }
    Ok(())
}

/// `realloc_gcd_buffer`: `hts_expand0(gc_depth_t, igcd+1, ngcd, gcd)`.
fn realloc_gcd_buffer(st: &mut Stats, info: &Info) {
    let n = st.igcd.wrapping_add(1);
    if n as usize > st.gcd.len() {
        st.gcd.resize(kroundup32(n).max(n) as usize, Gcd::default());
    }
    realloc_rseq_buffer(st, info);
}

/// `gcd_percentile`.
fn gcd_percentile(gcd: &[Gcd], n: i32, p: i32) -> f32 {
    let nf = p as f32 * n.wrapping_add(1) as f32 / 100.0;
    let k = nf as i32;
    if k <= 0 {
        return gcd[0].depth as f32;
    }
    if k >= n {
        return gcd[(n - 1) as usize].depth as f32;
    }
    let d = nf - k as f32;
    let (a, b) = (gcd[(k - 1) as usize].depth, gcd[k as usize].depth);
    a as f32 + d * b.wrapping_sub(a) as f32
}

/// Where a report goes: a file of `-S`, or standard output. The report of a long read is large
/// (a line of 100 counts for every base), so it leaves as it is made, as C prints it.
#[derive(Default)]
struct Dest<'f> {
    file: Option<&'f mut std::fs::File>,
    err: Option<std::io::Error>,
}

impl Dest<'_> {
    /// Writes and empties `o`.
    fn write(&mut self, o: &mut Vec<u8>, cx: &mut Cx<'_, '_>) {
        match &mut self.file {
            Some(f) if self.err.is_none() => self.err = f.write_all(o).err(),
            Some(_) => {}
            None => {
                let _ = cx.out.write_all(o);
            }
        }
        o.clear();
    }

    /// After a line: [`Dest::write`] once enough has come together.
    fn line(&mut self, o: &mut Vec<u8>, cx: &mut Cx<'_, '_>) {
        o.push(b'\n');
        if o.len() >= 1 << 16 {
            self.write(o, cx);
        }
    }
}

/// `output_stats`.
fn output_stats(
    to: &mut Dest<'_>,
    st: &mut Stats,
    info: &Info,
    sparse: bool,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    let o = &mut Vec::new();
    st.fold();
    let nitems = st.isize.nitems();
    let (mut nisize, mut n_in, mut n_out, mut n_other) = (0u64, 0u64, 0u64, 0u64);
    if nitems > 0 {
        for v in st.isize.m.range_mut(0..nitems).map(|(_, v)| v) {
            for x in v.iter_mut() {
                *x = (*x as f64 * 0.5) as u64;
            }
            n_in = n_in.wrapping_add(v[0]);
            n_out = n_out.wrapping_add(v[1]);
            n_other = n_other.wrapping_add(v[2]);
            nisize = nisize.wrapping_add(v[0].wrapping_add(v[1]).wrapping_add(v[2]));
        }
    }
    let zero = st.isize.sum(0);
    nisize = nisize.saturating_sub(zero);
    let mut ibulk: i32 = i32::from(zero > 0);
    let (mut bulk, mut avg_isize, mut sd_isize) = (0f64, 0f64, 0f64);
    if nitems > 1 {
        // isize 1 always (the cut-off may fire on an empty bulk), then every non-empty one
        let mut keys: Vec<i32> = st
            .isize
            .m
            .range(1..nitems)
            .filter(|(_, v)| v[0].wrapping_add(v[1]).wrapping_add(v[2]) != 0)
            .map(|(&k, _)| k)
            .collect();
        if keys.first() != Some(&1) {
            keys.insert(0, 1);
        }
        for isz in keys {
            let num = st.isize.sum(isz);
            if num > 0 {
                ibulk = isz + 1;
            }
            bulk += num as f64;
            avg_isize += (isz as u64).wrapping_mul(num) as f64;
            if bulk / nisize as f64 > f64::from(info.isize_main_bulk) {
                ibulk = isz + 1;
                nisize = bulk as u64;
                break;
            }
        }
    }
    let nd = if nisize != 0 { nisize } else { 1 } as f64;
    avg_isize /= nd;
    if ibulk > 1 {
        for (&isz, v) in st.isize.m.range(1..ibulk) {
            let s = v[0].wrapping_add(v[1]).wrapping_add(v[2]);
            sd_isize += s as f64 * (isz as f64 - avg_isize) * (isz as f64 - avg_isize) / nd;
        }
    }
    sd_isize = sd_isize.sqrt();

    let _ = writeln!(
        o,
        "# This file was produced by samtools stats ({SAMTOOLS_COMPAT}+htslib-{SAMTOOLS_COMPAT}) and can be plotted using plot-bamstats"
    );
    if let Some(sn) = &st.split_name {
        o.extend_from_slice(b"# This file contains statistics only for reads with tag: ");
        o.extend_from_slice(info.split_tag.as_deref().unwrap_or("").as_bytes());
        o.push(b'=');
        o.extend_from_slice(sn);
        o.push(b'\n');
    } else {
        o.extend_from_slice(b"# This file contains statistics for all reads.\n");
    }
    let _ = write!(o, "# The command line was:  {}", info.argv[0]);
    for a in &info.argv[1..] {
        let _ = write!(o, " {a}");
    }
    o.push(b'\n');
    o.extend_from_slice(b"# CHK, Checksum\t[2]Read Names\t[3]Sequences\t[4]Qualities\n");
    o.extend_from_slice(
        b"# CHK, CRC32 of reads which passed filtering followed by addition (32bit overflow)\n",
    );
    let _ = writeln!(
        o,
        "CHK\t{:08x}\t{:08x}\t{:08x}",
        st.chk_names, st.chk_reads, st.chk_quals
    );
    o.extend_from_slice(b"# Summary Numbers. Use `grep ^SN | cut -f 2-` to extract this part.\n");
    let nseq = st
        .nreads_1st
        .wrapping_add(st.nreads_2nd)
        .wrapping_add(st.nreads_other);
    let _ = writeln!(
        o,
        "SN\traw total sequences:\t{}\t# excluding supplementary and secondary reads",
        lg(st.nreads_filtered.wrapping_add(nseq))
    );
    let _ = writeln!(o, "SN\tfiltered sequences:\t{}", lg(st.nreads_filtered));
    let _ = writeln!(o, "SN\tsequences:\t{}", lg(nseq));
    let _ = writeln!(
        o,
        "SN\tis sorted:\t{}\t# {} by coordinate",
        i32::from(st.is_sorted),
        if st.is_sorted { "sorted" } else { "not sorted" }
    );
    let _ = writeln!(o, "SN\t1st fragments:\t{}", lg(st.nreads_1st));
    let _ = writeln!(o, "SN\tlast fragments:\t{}", lg(st.nreads_2nd));
    let _ = writeln!(
        o,
        "SN\treads mapped:\t{}",
        lg(st
            .nreads_paired_and_mapped
            .wrapping_add(st.nreads_single_mapped))
    );
    let _ = writeln!(
        o,
        "SN\treads mapped and paired:\t{}\t# paired-end technology bit set + both mates mapped",
        lg(st.nreads_paired_and_mapped)
    );
    let _ = writeln!(o, "SN\treads unmapped:\t{}", lg(st.nreads_unmapped));
    let _ = writeln!(
        o,
        "SN\treads properly paired:\t{}\t# proper-pair bit set",
        lg(st.nreads_properly_paired)
    );
    let _ = writeln!(
        o,
        "SN\treads paired:\t{}\t# paired-end technology bit set",
        lg(st.nreads_paired_tech)
    );
    let _ = writeln!(
        o,
        "SN\treads duplicated:\t{}\t# PCR or optical duplicate bit set",
        lg(st.nreads_dup)
    );
    let _ = writeln!(
        o,
        "SN\treads MQ0:\t{}\t# mapped and MQ=0",
        lg(st.nreads_mq0)
    );
    let _ = writeln!(o, "SN\treads QC failed:\t{}", lg(st.nreads_qcfailed));
    let _ = writeln!(
        o,
        "SN\tnon-primary alignments:\t{}",
        lg(st.nreads_secondary)
    );
    let _ = writeln!(
        o,
        "SN\tsupplementary alignments:\t{}",
        lg(st.nreads_supplementary)
    );
    let _ = writeln!(
        o,
        "SN\ttotal length:\t{}\t# ignores clipping",
        lg(st.total_len)
    );
    let _ = writeln!(
        o,
        "SN\ttotal first fragment length:\t{}\t# ignores clipping",
        lg(st.total_len_1st)
    );
    let _ = writeln!(
        o,
        "SN\ttotal last fragment length:\t{}\t# ignores clipping",
        lg(st.total_len_2nd)
    );
    let _ = writeln!(
        o,
        "SN\tbases mapped:\t{}\t# ignores clipping",
        lg(st.nbases_mapped)
    );
    let _ = writeln!(
        o,
        "SN\tbases mapped (cigar):\t{}\t# more accurate",
        lg(st.nbases_mapped_cigar)
    );
    let _ = writeln!(o, "SN\tbases trimmed:\t{}", lg(st.nbases_trimmed));
    let _ = writeln!(o, "SN\tbases duplicated:\t{}", lg(st.total_len_dup));
    let _ = writeln!(
        o,
        "SN\tmismatches:\t{}\t# from NM fields",
        lg(st.nmismatches)
    );
    o.extend_from_slice(b"SN\terror rate:\t");
    let er = if st.nbases_mapped_cigar != 0 {
        st.nmismatches as f32 / st.nbases_mapped_cigar as f32
    } else {
        0.0
    };
    pe(o, f64::from(er));
    o.extend_from_slice(b"\t# mismatches / bases mapped (cigar)\n");
    let avg_read_length: f32 = if nseq != 0 {
        st.total_len as f32 / nseq as f32
    } else {
        0.0
    };
    o.extend_from_slice(b"SN\taverage length:\t");
    pf(o, f64::from(avg_read_length), 0);
    o.extend_from_slice(b"\nSN\taverage first fragment length:\t");
    let v: f32 = if st.nreads_1st != 0 {
        st.total_len_1st as f32 / st.nreads_1st as f32
    } else {
        0.0
    };
    pf(o, f64::from(v), 0);
    o.extend_from_slice(b"\nSN\taverage last fragment length:\t");
    let v: f32 = if st.nreads_2nd != 0 {
        st.total_len_2nd as f32 / st.nreads_2nd as f32
    } else {
        0.0
    };
    pf(o, f64::from(v), 0);
    let _ = write!(
        o,
        "\nSN\tmaximum length:\t{}\nSN\tmaximum first fragment length:\t{}\nSN\tmaximum last fragment length:\t{}\nSN\taverage quality:\t",
        st.max_len, st.max_len_1st, st.max_len_2nd
    );
    let v = if st.total_len != 0 {
        st.sum_qual / st.total_len as f64
    } else {
        0.0
    };
    pf(o, v, 1);
    o.extend_from_slice(b"\nSN\tinsert size average:\t");
    pf(o, avg_isize, 1);
    o.extend_from_slice(b"\nSN\tinsert size standard deviation:\t");
    pf(o, sd_isize, 1);
    let _ = write!(
        o,
        "\nSN\tinward oriented pairs:\t{}\nSN\toutward oriented pairs:\t{}\nSN\tpairs with other orientation:\t{}\nSN\tpairs on different chromosomes:\t{}\nSN\tpercentage of properly paired reads (%):\t",
        lg(n_in),
        lg(n_out),
        lg(n_other),
        lg(st.nreads_anomalous) / 2
    );
    let v: f32 = if nseq != 0 {
        100u64.wrapping_mul(st.nreads_properly_paired) as f32 / nseq as f32
    } else {
        0.0
    };
    pf(o, f64::from(v), 1);
    o.push(b'\n');
    if st.target_count != 0 {
        let _ = writeln!(o, "SN\tbases inside the target:\t{}", st.target_count);
        let mut cov_sum = 0u64;
        let from = info.cov_threshold.wrapping_add(1);
        if from < st.ncov {
            for (_, v) in st.cov.range(from..st.ncov) {
                cov_sum = cov_sum.wrapping_add(*v);
            }
        }
        let _ = write!(
            o,
            "SN\tpercentage of target genome with coverage > {} (%):\t",
            info.cov_threshold
        );
        let v = 100u64.wrapping_mul(cov_sum) as f32 / st.target_count as f32;
        pf(o, f64::from(v), 2);
        o.push(b'\n');
    }
    if st.max_len < st.nbases {
        st.max_len += 1;
    }
    if st.max_qual + 1 < st.nquals && st.max_qual < 255 {
        st.max_qual += 1;
    }
    let mq = st.max_qual as usize;
    o.extend_from_slice(
        b"# First Fragment Qualities. Use `grep ^FFQ | cut -f 2-` to extract this part.\n",
    );
    o.extend_from_slice(b"# Columns correspond to qualities and rows to cycles. First column is the cycle number.\n");
    for ibase in 0..st.max_len_1st as usize {
        let _ = write!(o, "FFQ\t{}", ibase + 1);
        for iq in 0..=mq {
            let _ = write!(o, "\t{}", lg(st.quals_1st[iq][ibase]));
        }
        to.line(o, cx);
    }
    o.extend_from_slice(
        b"# Last Fragment Qualities. Use `grep ^LFQ | cut -f 2-` to extract this part.\n",
    );
    o.extend_from_slice(b"# Columns correspond to qualities and rows to cycles. First column is the cycle number.\n");
    for ibase in 0..st.max_len_2nd as usize {
        let _ = write!(o, "LFQ\t{}", ibase + 1);
        for iq in 0..=mq {
            let _ = write!(o, "\t{}", lg(st.quals_2nd[iq][ibase]));
        }
        to.line(o, cx);
    }
    if let Some(mpc) = &st.mpc_buf {
        o.extend_from_slice(b"# Mismatches per cycle and quality. Use `grep ^MPC | cut -f 2-` to extract this part.\n");
        o.extend_from_slice(b"# Columns correspond to qualities, rows to cycles. First column is the cycle number, second\n");
        o.extend_from_slice(b"# is the number of N's and the rest is the number of mismatches\n");
        let nq = st.nquals as usize;
        for ibase in 0..st.max_len as usize {
            let _ = write!(o, "MPC\t{}", ibase + 1);
            for iq in 0..=mq {
                let _ = write!(o, "\t{}", lg(mpc[ibase * nq + iq]));
            }
            to.line(o, cx);
        }
    }
    let ngc1 = f64::from(st.ngc - 1);
    for (name, gc, head) in [
        (
            "GCF",
            &st.gc_1st,
            &b"# GC Content of first fragments. Use `grep ^GCF | cut -f 2-` to extract this part.\n"[..],
        ),
        (
            "GCL",
            &st.gc_2nd,
            &b"# GC Content of last fragments. Use `grep ^GCL | cut -f 2-` to extract this part.\n"[..],
        ),
    ] {
        o.extend_from_slice(head);
        let mut prev = 0usize;
        for ibase in 0..st.ngc as usize {
            if gc[ibase] == gc[prev] {
                continue;
            }
            let _ = write!(o, "{name}\t");
            pf(o, (ibase + prev) as f64 * 0.5 * 100. / ngc1, 2);
            let _ = writeln!(o, "\t{}", lg(gc[prev]));
            prev = ibase;
        }
    }
    let pct = |o: &mut Vec<u8>, v: u64, s: u64| {
        o.push(b'\t');
        pf(o, 100. * v as f64 / s as f64, 2);
    };
    o.extend_from_slice(b"# ACGT content per cycle. Use `grep ^GCC | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N and O counts as a percentage of all A/C/G/T bases [%]\n");
    for ibase in 0..st.max_len as usize {
        let (x, y) = (st.acgtno_cycles_1st[ibase], st.acgtno_cycles_2nd[ibase]);
        let s = [x.a, x.c, x.g, x.t, y.a, y.c, y.g, y.t]
            .iter()
            .fold(0u64, |a, &v| a.wrapping_add(v));
        if s == 0 {
            continue;
        }
        let _ = write!(o, "GCC\t{}", ibase + 1);
        for v in [
            x.a.wrapping_add(y.a),
            x.c.wrapping_add(y.c),
            x.g.wrapping_add(y.g),
            x.t.wrapping_add(y.t),
            x.n.wrapping_add(y.n),
            x.other.wrapping_add(y.other),
        ] {
            pct(o, v, s);
        }
        to.line(o, cx);
    }
    o.extend_from_slice(b"# ACGT content per cycle, read oriented. Use `grep ^GCT | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]\n");
    for ibase in 0..st.max_len as usize {
        let x = st.acgtno_revcomp[ibase];
        let s = x.a.wrapping_add(x.c).wrapping_add(x.g).wrapping_add(x.t);
        if s == 0 {
            continue;
        }
        let _ = write!(o, "GCT\t{}", ibase + 1);
        for v in [x.a, x.c, x.g, x.t] {
            pct(o, v, s);
        }
        to.line(o, cx);
    }
    for (first, name) in [(true, "F"), (false, "L")] {
        let _ = writeln!(
            o,
            "# ACGT content per cycle for {} fragments. Use `grep ^{name}BC | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N and O counts as a percentage of all A/C/G/T bases [%]",
            if first { "first" } else { "last" }
        );
        let (mut ta, mut tc, mut tg, mut tt, mut tn) = (0u64, 0u64, 0u64, 0u64, 0u64);
        for ibase in 0..st.max_len as usize {
            let x = if first {
                st.acgtno_cycles_1st[ibase]
            } else {
                st.acgtno_cycles_2nd[ibase]
            };
            let s = x.a.wrapping_add(x.c).wrapping_add(x.g).wrapping_add(x.t);
            ta = ta.wrapping_add(x.a);
            tc = tc.wrapping_add(x.c);
            tg = tg.wrapping_add(x.g);
            tt = tt.wrapping_add(x.t);
            tn = tn.wrapping_add(x.n);
            if s != 0 {
                let _ = write!(o, "{name}BC\t{}", ibase + 1);
                for v in [x.a, x.c, x.g, x.t, x.n, x.other] {
                    pct(o, v, s);
                }
                to.line(o, cx);
            }
        }
        let _ = writeln!(
            o,
            "# ACGT raw counters for {} fragments. Use `grep ^{name}TC | cut -f 2-` to extract this part. The columns are: A,C,G,T,N base counters",
            if first { "first" } else { "last" }
        );
        let _ = writeln!(
            o,
            "{name}TC\t{}\t{}\t{}\t{}\t{}",
            ta as i64, tc as i64, tg as i64, tt as i64, tn as i64
        );
    }
    let nq = st.nquals as usize;
    for t in st.tags {
        if t.nbases == 0 {
            continue;
        }
        let tag = String::from_utf8_lossy(&t.tag).into_owned();
        let qtag = String::from_utf8_lossy(&t.qual).into_owned();
        let _ = writeln!(
            o,
            "# ACGT content per cycle for barcodes. Use `grep ^{tag}C | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N counts as a percentage of all A/C/G/T bases [%]"
        );
        let part = |ibase: i32| -> (i32, i32) {
            if t.tag_sep < 0 || ibase < t.tag_sep {
                (1, ibase + 1)
            } else {
                (2, ibase - t.tag_sep)
            }
        };
        for ibase in 0..t.nbases as i32 {
            if ibase == t.tag_sep {
                continue;
            }
            let x = st.acgtno_barcode[t.offset as usize + ibase as usize];
            let s = x.a.wrapping_add(x.c).wrapping_add(x.g).wrapping_add(x.t);
            if s != 0 {
                let (p, c) = part(ibase);
                let _ = write!(o, "{tag}C{p}\t{c}");
                for v in [x.a, x.c, x.g, x.t, x.n] {
                    pct(o, v, s);
                }
                o.push(b'\n');
            }
        }
        let _ = writeln!(
            o,
            "# Barcode Qualities. Use `grep ^{qtag}Q | cut -f 2-` to extract this part."
        );
        o.extend_from_slice(b"# Columns correspond to qualities and rows to barcode cycles. First column is the cycle number.\n");
        for ibase in 0..t.nbases as i32 {
            if ibase == t.tag_sep {
                continue;
            }
            let (p, c) = part(ibase);
            let _ = write!(o, "{qtag}Q{p}\t{c}");
            for iq in 0..=t.max_qual {
                let _ = write!(
                    o,
                    "\t{}",
                    lg(st.quals_barcode[(t.offset as usize + ibase as usize) * nq + iq as usize])
                );
            }
            o.push(b'\n');
        }
    }
    o.extend_from_slice(b"# Insert sizes. Use `grep ^IS | cut -f 2-` to extract this part. The columns are: insert size, pairs total, inward oriented pairs, outward oriented pairs, other pairs\n");
    for isz in 0..ibulk.max(0) {
        let v = st.isize.get(isz);
        let (a, b, c) = (lg(v[0]), lg(v[1]), lg(v[2]));
        let tot = if WIN {
            i64::from((a as i32).wrapping_add(b as i32).wrapping_add(c as i32))
        } else {
            a.wrapping_add(b).wrapping_add(c)
        };
        if !sparse || tot > 0 {
            let _ = writeln!(o, "IS\t{isz}\t{tot}\t{a}\t{b}\t{c}");
        }
    }
    o.extend_from_slice(b"# Read lengths. Use `grep ^RL | cut -f 2-` to extract this part. The columns are: read length, count\n");
    for ilen in 0..st.max_len as usize {
        let v = st.read_lengths.get(ilen + 1).copied().unwrap_or(0);
        if v > 0 {
            let _ = writeln!(o, "RL\t{}\t{}", ilen + 1, lg(v));
        }
    }
    o.extend_from_slice(b"# Read lengths - first fragments. Use `grep ^FRL | cut -f 2-` to extract this part. The columns are: read length, count\n");
    for ilen in 0..st.max_len_1st as usize {
        let v = st.read_lengths_1st.get(ilen + 1).copied().unwrap_or(0);
        if v > 0 {
            let _ = writeln!(o, "FRL\t{}\t{}", ilen + 1, lg(v));
        }
    }
    o.extend_from_slice(b"# Read lengths - last fragments. Use `grep ^LRL | cut -f 2-` to extract this part. The columns are: read length, count\n");
    for ilen in 0..st.max_len_2nd as usize {
        let v = st.read_lengths_2nd.get(ilen + 1).copied().unwrap_or(0);
        if v > 0 {
            let _ = writeln!(o, "LRL\t{}\t{}", ilen + 1, lg(v));
        }
    }
    o.extend_from_slice(b"# Mapping qualities for reads !(UNMAP|SECOND|SUPPL|QCFAIL|DUP). Use `grep ^MAPQ | cut -f 2-` to extract this part. The columns are: mapq, count\n");
    for (q, &v) in st.mapping_qualities.iter().enumerate() {
        if v > 0 {
            let _ = writeln!(o, "MAPQ\t{q}\t{}", lg(v));
        }
    }
    o.extend_from_slice(b"# Indel distribution. Use `grep ^ID | cut -f 2-` to extract this part. The columns are: length, number of insertions, number of deletions\n");
    for ilen in 0..st.nindels as usize {
        let (a, b) = (st.insertions[ilen], st.deletions[ilen]);
        if a > 0 || b > 0 {
            let _ = writeln!(o, "ID\t{}\t{}\t{}", ilen + 1, lg(a), lg(b));
        }
    }
    o.extend_from_slice(b"# Indels per cycle. Use `grep ^IC | cut -f 2-` to extract this part. The columns are: cycle, number of insertions (fwd), .. (rev) , number of deletions (fwd), .. (rev)\n");
    for ilen in 0..=st.nbases as usize {
        let v = [
            st.ins_cycles_1st[ilen],
            st.ins_cycles_2nd[ilen],
            st.del_cycles_1st[ilen],
            st.del_cycles_2nd[ilen],
        ];
        if v.iter().any(|&x| x > 0) {
            let _ = writeln!(
                o,
                "IC\t{}\t{}\t{}\t{}\t{}",
                ilen + 1,
                lg(v[0]),
                lg(v[1]),
                lg(v[2]),
                lg(v[3])
            );
        }
    }
    if st.is_sorted {
        o.extend_from_slice(
            b"# Coverage distribution. Use `grep ^COV | cut -f 2-` to extract this part.\n",
        );
        if st.ncov <= 0 {
            return Err(cx.refuse(&format!(
                "-c {},{},{} gives an empty coverage table (samtools 1.25 reads outside it)",
                info.cov_min, info.cov_max, info.cov_step
            )));
        }
        let (cmin, cstep, n) = (info.cov_min, info.cov_step, st.ncov);
        let c0 = st.cov.get(&0).copied().unwrap_or(0);
        if c0 != 0 {
            let _ = writeln!(o, "COV\t[<{cmin}]\t{}\t{}", cmin.wrapping_sub(1), lg(c0));
        }
        if n > 2 {
            for (&icov, &v) in st.cov.range(1..n - 1) {
                if v != 0 {
                    let lo = cmin.wrapping_add((icov - 1).wrapping_mul(cstep));
                    let hi = cmin.wrapping_add(icov.wrapping_mul(cstep)).wrapping_sub(1);
                    let _ = writeln!(o, "COV\t[{lo}-{hi}]\t{hi}\t{}", lg(v));
                }
            }
        }
        let cl = st.cov.get(&(n - 1)).copied().unwrap_or(0);
        if cl != 0 {
            let x = cmin
                .wrapping_add((n - 2).wrapping_mul(cstep))
                .wrapping_sub(1);
            let _ = writeln!(o, "COV\t[{x}<]\t{x}\t{}", lg(cl));
        }
        o.extend_from_slice(b"# GC-depth. Use `grep ^GCD | cut -f 2-` to extract this part. The columns are: GC%, unique sequence percentiles, 10th, 25th, 50th, 75th and 90th depth percentile\n");
        let ig = st.igcd as usize;
        for g in st.gcd.iter_mut().take(ig) {
            if info.fai.is_some() {
                g.gc = (100. * f64::from(g.gc)).round_ties_even() as f32;
            } else if g.depth != 0 {
                g.gc = (100. * f64::from(g.gc) / f64::from(g.depth)).round_ties_even() as f32;
            }
        }
        if !st.gcd.is_empty() {
            st.gcd[..=ig].sort_by(|a, b| {
                a.gc.partial_cmp(&b.gc)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then(a.depth.cmp(&b.depth))
            });
        }
        let bin = info.gcd_bin_size as f32;
        let mut igcd = 0usize;
        while igcd < ig {
            let (mut nbins, mut itmp) = (0u32, igcd);
            let gc = st.gcd[igcd].gc;
            while itmp < ig && f64::from((st.gcd[itmp].gc - gc).abs()) < 0.1 {
                nbins += 1;
                itmp += 1;
            }
            if nbins == 0 {
                return Err(
                    cx.refuse("a GC-depth bin has no GC value (samtools 1.25 prints it forever)")
                );
            }
            o.extend_from_slice(b"GCD\t");
            pf(o, f64::from(gc), 1);
            o.push(b'\t');
            let u = (igcd as u32).wrapping_add(nbins).wrapping_add(1);
            pf(
                o,
                f64::from(u) * 100. / f64::from(st.igcd.wrapping_add(1)),
                3,
            );
            for p in [10, 25, 50, 75, 90] {
                o.push(b'\t');
                let v = gcd_percentile(&st.gcd[igcd..], nbins as i32, p) * avg_read_length / bin;
                pf(o, f64::from(v), 3);
            }
            o.push(b'\n');
            igcd += nbins as usize;
        }
    }
    if let Some(rs) = &st.rstat {
        o.extend_from_slice(
            b"# Reference statistics. Use `grep ^RFS | cut -f 2-` to extract this part.\n",
        );
        o.extend_from_slice(b"# Total count, Output count, Average GC, Min length, Max length, Average length, Total length in first row.\n");
        o.extend_from_slice(
            b"# Sequence name, Length, GC content, Unknown count in following rows.\n",
        );
        let _ = write!(o, "RFS\t{}\t{}\t", rs.total, rs.count);
        pf(o, f64::from(rs.avggc), 2);
        let _ = write!(o, "\t{}\t{}\t", rs.minlen, rs.maxlen);
        pf(o, f64::from(rs.avglen), 2);
        let _ = writeln!(o, "\t{}", rs.combinedlen);
        let mut pos = 0usize;
        for r in st.regions.iter().flatten() {
            for _ in 0..r.pos.len() {
                if let Some(Some(name)) = rs.names.get(pos) {
                    o.extend_from_slice(b"RFS\t");
                    o.extend_from_slice(name);
                    let _ = write!(o, "\t{}\t", rs.reflen[pos]);
                    pf(o, f64::from(rs.refgc[pos]), 2);
                    let _ = writeln!(o, "\t{}", rs.refn[pos]);
                }
                pos += 1;
            }
        }
    }
    to.write(o, cx);
    Ok(())
}

/// `init_regions`: the `-t` file.
fn init_regions(st: &mut Stats, file: &str, h: &mut SamHdr, cx: &mut Cx<'_, '_>) -> R<()> {
    let data = match std::fs::metadata(file) {
        // fopen of a folder succeeds on Linux and its first read fails: no lines (D5)
        Ok(m) if m.is_dir() => Vec::new(),
        _ => match std::fs::read(file) {
            Ok(d) => d,
            Err(e) => {
                let en = opaqs_hts::log::Errno::from_io(&e);
                return Err(cx.fail(format!("{file}: {}\n", en.strerror())));
            }
        },
    };
    let mut lines = Lines::new(&data);
    let mut line = Vec::new();
    let mut warned = false;
    let mut prev_tid = -1i32;
    let mut prev_pos = -1i64;
    let mut nchunks = 0usize;
    while lines.next_line(&mut line) {
        if line.first() == Some(&b'#') {
            continue;
        }
        let mut i = 0;
        while i < line.len() && !matches!(line[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
            i += 1;
        }
        if i >= line.len() {
            let mut m = format!("Could not parse the file: {file} [").into_bytes();
            m.extend_from_slice(&line);
            m.extend_from_slice(b"]\n");
            return Err(cx.fail(m));
        }
        let name = line[..i].to_vec();
        let tid = h.name2tid(&name, &mut cx.log);
        if tid < 0 {
            if !warned {
                let mut m = b"Warning: Some sequences not present in the BAM, e.g. \"".to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(b"\". This message is printed only once.\n");
                cx.eprint(&m);
            }
            warned = true;
            continue;
        }
        let regions = st.regions.get_or_insert_with(Vec::new);
        if tid as usize >= regions.len() {
            regions.resize(tid as usize + REG_INC, Reg::default());
        }
        let rest = &line[i + 1..];
        let parsed = scan_ld(rest, 0).and_then(|(b, j)| scan_ld(rest, j).map(|(e, _)| (b, e)));
        let Some((beg, end)) = parsed else {
            let mut m = b"Could not parse the region [".to_vec();
            m.extend_from_slice(rest);
            m.extend_from_slice(b"]\n");
            return Err(cx.fail(m));
        };
        if prev_tid == -1 || prev_tid != tid {
            prev_tid = tid;
            prev_pos = beg;
        }
        if prev_pos > beg {
            let mut m = b"The positions are not in chromosomal order (".to_vec();
            m.extend_from_slice(&name);
            m.extend_from_slice(format!(":{beg} comes after {prev_pos})\n").as_bytes());
            return Err(cx.fail(m));
        }
        let reg = &mut regions[tid as usize];
        reg.pos.push((beg, end));
        nchunks = nchunks.max(reg.pos.len());
    }
    let Some(regions) = st.regions.as_mut() else {
        return Err(cx.fail("Unable to map the -t sequences to the BAM sequences.\n"));
    };
    for (r, reg) in regions.iter_mut().enumerate() {
        if reg.pos.len() > 1 {
            reg.pos.sort_unstable();
            let mut new_p = 0usize;
            for p in 1..reg.pos.len() {
                if reg.pos[new_p].1 < reg.pos[p].0 {
                    new_p += 1;
                    reg.pos[new_p] = reg.pos[p];
                } else if reg.pos[new_p].1 < reg.pos[p].1 {
                    reg.pos[new_p].1 = reg.pos[p].1;
                }
            }
            reg.pos.truncate(new_p + 1);
        }
        for &(beg, end) in &reg.pos {
            st.target_count = st
                .target_count
                .wrapping_add(target_len(h, r as i32, beg, end));
        }
    }
    st.nchunks = nchunks as u32;
    Ok(())
}

/// The bases of a target [beg, end] (1-based) that `target_count` adds.
fn target_len(h: &SamHdr, tid: i32, beg: i64, end: i64) -> u64 {
    if end < HTS_POS_MAX {
        end.wrapping_sub(beg).wrapping_add(1) as u64
    } else {
        let hdr_end = h.tid2len(tid) as u64;
        if hdr_end != 0 {
            hdr_end.wrapping_sub(beg as u64).wrapping_add(1)
        } else {
            0
        }
    }
}

/// `replicate_regions`: the iterator's regions as the targets.
///
/// Ledger D17: C passes over `.` (the whole file) and `*` (the reads without a place), which
/// name no reference, and then finds none of their reads in a target: a full report of zeros,
/// exit status 0. Here `.` sets no targets and `*` lets the reads without a place in.
fn replicate_regions(st: &mut Stats, iter: &HtsItr, h: &SamHdr) {
    // (the iterator of a BAM has dropped its list then)
    let whole = iter.reg_list.is_empty() && iter.read_rest && !iter.finished;
    if whole || iter.reg_list.iter().any(|r| r.tid == HTS_IDX_START) {
        return;
    }
    st.unplaced = iter.reg_list.iter().any(|r| r.tid == HTS_IDX_NOCOOR);
    let mut regions = vec![Reg::default(); iter.reg_list.len()];
    for r in &iter.reg_list {
        let tid = r.tid;
        if tid < 0 {
            continue;
        }
        if tid as usize >= regions.len() {
            regions.resize(tid as usize + 10, Reg::default());
        }
        let reg = &mut regions[tid as usize];
        reg.pos = r.intervals.iter().map(|&(b, e)| (b + 1, e)).collect();
        for &(beg, end) in &reg.pos {
            st.target_count = st.target_count.wrapping_add(target_len(h, tid, beg, end));
        }
    }
    st.regions = Some(regions);
}

/// `init_group_id`: the read groups of `-I` (an ID or a sample name).
fn init_group_id(st: &mut Stats, h: &mut SamHdr, id: &str, cx: &mut Cx<'_, '_>) -> R<()> {
    let mut set = HashSet::new();
    let Ok(nrg) = h.count_lines(b"RG", &mut cx.log) else {
        return Err(cx.fail("Could not parse header\n"));
    };
    for i in 0..nrg {
        let Ok(Some(key)) = h.line_name(b"RG", i, &mut cx.log) else {
            continue;
        };
        if key == id.as_bytes() {
            set.insert(key);
        } else if let Ok(Some(sm)) = h.find_tag_pos(b"RG", i as i32, b"SM", &mut cx.log)
            && sm == id.as_bytes()
        {
            set.insert(key);
        }
    }
    st.rg_hash = Some(set);
    Ok(())
}

/// `init_stat_structs`.
fn init_stat_structs(
    st: &mut Stats,
    info: &mut Info,
    h: &mut SamHdr,
    group_id: Option<&str>,
    targets: Option<&str>,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    if info.cov_step > info.cov_max.wrapping_sub(info.cov_min).wrapping_add(1) {
        info.cov_step = info.cov_max.wrapping_sub(info.cov_min);
        if info.cov_step <= 0 {
            info.cov_step = 1;
        }
    }
    let Some(q) = info
        .cov_max
        .wrapping_sub(info.cov_min)
        .checked_div(info.cov_step)
    else {
        return Err(cx.refuse(&format!(
            "-c {},{},{}: samtools 1.25 divides by the step and traps",
            info.cov_min, info.cov_max, info.cov_step
        )));
    };
    st.ncov = 3i32.wrapping_add(q);
    info.cov_max = info
        .cov_min
        .wrapping_add(q.wrapping_add(1).wrapping_mul(info.cov_step))
        .wrapping_sub(1);
    if st.ncov < 0 {
        // calloc of a negative count
        return Err(cx.fail("Out of memory"));
    }
    st.cov_rbuf.size = st.nbases * 5;
    st.cov_rbuf.buffer = vec![0; st.cov_rbuf.size as usize];
    if let Some(g) = group_id {
        init_group_id(st, h, g, cx)?;
    }
    realloc_qual_buffers(st, st.nbases, 0, cx)?;
    st.gc_1st = vec![0; st.ngc as usize];
    st.gc_2nd = vec![0; st.ngc as usize];
    st.isize = Isize::new(if info.nisize != 0 {
        info.nisize.wrapping_add(1)
    } else {
        0
    });
    let nb = st.nbases as usize;
    if info.fai.is_some() {
        st.mpc_buf = Some(vec![0; st.nquals as usize * nb]);
    }
    st.acgtno_cycles_1st = vec![Acgtno::default(); nb];
    st.acgtno_cycles_2nd = vec![Acgtno::default(); nb];
    st.acgtno_revcomp = vec![Acgtno::default(); nb];
    st.read_lengths = vec![0; nb + 1];
    st.read_lengths_1st = vec![0; nb + 1];
    st.read_lengths_2nd = vec![0; nb + 1];
    st.insertions = vec![0; nb];
    st.deletions = vec![0; nb];
    st.ins_cycles_1st = vec![0; nb + 1];
    st.ins_cycles_2nd = vec![0; nb + 1];
    st.del_cycles_1st = vec![0; nb + 1];
    st.del_cycles_2nd = vec![0; nb + 1];
    st.mapping_qualities = vec![0; 256];
    realloc_rseq_buffer(st, info);
    if let Some(t) = targets {
        init_regions(st, t, h, cx)?;
    }
    Ok(())
}

/// `collect_refstats`.
fn collect_refstats(st: &mut Stats, info: &mut Info, h: &SamHdr, cx: &mut Cx<'_, '_>) -> R<()> {
    let mut rs = RefStats {
        total: h.nref() as i32,
        ..RefStats::default()
    };
    let nregions_zero = st.regions.as_ref().is_none_or(Vec::is_empty);
    let alltrgts = nregions_zero;
    if alltrgts {
        let n = rs.total.max(0) as usize;
        st.regions = Some(
            (0..n)
                .map(|_| Reg {
                    pos: vec![(1, HTS_POS_MAX)],
                    cpos: 0,
                })
                .collect(),
        );
        st.chunks.clear();
    }
    let regions = st.regions.clone().unwrap_or_default();
    let regcnt: usize = regions.iter().map(|r| r.pos.len()).sum();
    rs.names = vec![None; regcnt];
    rs.reflen = vec![0; regcnt];
    rs.refgc = vec![0.0; regcnt];
    rs.refn = vec![0; regcnt];
    let mut regcnt = 0usize;
    let mut warned = false;
    let mut gcsum: f32 = 0.0;
    for (i, reg) in regions.iter().enumerate() {
        if reg.pos.is_empty() {
            continue;
        }
        let Some(name) = h.tid2name(i as i32).map(<[u8]>::to_vec) else {
            continue;
        };
        for &(rbeg, rend) in &reg.pos {
            let mut start = rbeg;
            let mut end = rend;
            if end == HTS_POS_MAX {
                end = h.tid2len(i as i32);
            }
            if end < start {
                regcnt += 1;
                continue;
            }
            rs.count += 1;
            if alltrgts {
                rs.names[regcnt] = Some(name.clone());
                rs.reflen[regcnt] = h.tid2len(i as i32);
            } else {
                let tmp = h.tid2len(i as i32);
                let mut nm = name.clone();
                if !(rbeg == 1 && rend == HTS_POS_MAX) {
                    nm.extend_from_slice(format!(":{start}-{end}").as_bytes());
                }
                rs.names[regcnt] = Some(nm);
                let l = end.wrapping_sub(start).wrapping_add(1);
                rs.reflen[regcnt] = if l < tmp { l } else { tmp };
            }
            let l = rs.reflen[regcnt];
            rs.combinedlen = rs.combinedlen.wrapping_add(l);
            if rs.minlen == 0 {
                rs.minlen = l;
            }
            if rs.minlen > l {
                rs.minlen = l;
            }
            if rs.maxlen < l {
                rs.maxlen = l;
            }
            rs.refgc[regcnt] = -1.0;
            rs.refn[regcnt] = -1;
            let Some(fai) = info.fai.as_mut() else {
                gcsum = -1.0;
                regcnt += 1;
                continue;
            };
            start -= 1;
            let (mut gc, mut at, mut cnt_n) = (0i64, 0i64, 0i64);
            let mut rem = end.wrapping_sub(start);
            while rem > 0 {
                let chunk = i64::from(info.ref_chunksz);
                let tmpend = if rem > chunk { chunk } else { rem };
                let (buf, tmp) = fai.fetch_seq64(&name, start, start + tmpend - 1, &mut cx.log);
                let Some(buf) = buf.filter(|_| tmp >= 0) else {
                    if tmp == -2 {
                        if !warned {
                            let mut m =
                                b"Warning: Some sequences not present in the reference, e.g. \""
                                    .to_vec();
                            m.extend_from_slice(&name);
                            m.extend_from_slice(b"\".                             This message is printed only once.\n");
                            cx.eprint(&m);
                            warned = true;
                        }
                        break;
                    }
                    let mut m = b"Failed to fetch the sequence \"".to_vec();
                    m.extend_from_slice(&name);
                    m.extend_from_slice(b"\"\n");
                    return Err(cx.fail(m));
                };
                let mut bc = [0i64; 256];
                for &c in buf.iter().take(tmp as usize) {
                    bc[c as usize] += 1;
                }
                gc += bc[b'G' as usize] + bc[b'g' as usize] + bc[b'C' as usize] + bc[b'c' as usize];
                at += bc[b'A' as usize] + bc[b'a' as usize] + bc[b'T' as usize] + bc[b't' as usize];
                cnt_n += bc[b'N' as usize] + bc[b'n' as usize];
                if tmp < tmpend {
                    break;
                }
                if tmp == 0 {
                    return Err(cx.refuse(&format!(
                        "--ref-stats-chunk gives a chunk of {chunk} bytes (samtools 1.25 does not advance and loops forever)"
                    )));
                }
                start += tmp;
                rem -= tmp;
            }
            let tmp = gc + at;
            rs.refgc[regcnt] = if tmp != 0 {
                gc as f32 / tmp as f32
            } else {
                0.0
            };
            gcsum += rs.refgc[regcnt];
            rs.refn[regcnt] = cnt_n;
            regcnt += 1;
        }
    }
    if rs.count != 0 {
        rs.avglen = rs.combinedlen as f32 / rs.count as f32;
        rs.avggc = if gcsum < 0.0 {
            -1.0
        } else {
            gcsum / rs.count as f32
        };
    } else {
        rs.avglen = -1.0;
        rs.avggc = -1.0;
    }
    st.rstat = Some(rs);
    Ok(())
}

/// `get_curr_split_stats`: the index of the record's group in `splits`.
#[allow(clippy::too_many_arguments)]
fn get_curr_split_stats(
    b: &Bam1,
    hash: &mut KhStr<usize>,
    splits: &mut Vec<Stats>,
    info: &mut Info,
    h: &mut SamHdr,
    targets: Option<&str>,
    cx: &mut Cx<'_, '_>,
) -> R<usize> {
    let tag = info.split_tag.clone().unwrap_or_default();
    let tb = tag.as_bytes();
    let Some(&t0) = tb.first() else {
        return Err(cx.refuse(
            "-S '': samtools 1.25 compares the tag's second letter past the end of the empty name",
        ));
    };
    let key = [t0, tb.get(1).copied().unwrap_or(0)];
    let Ok(Some(o)) = b.aux_get(&key, &mut cx.log) else {
        return Err(cx.fail(format!("Tag '{tag}' not found in bam_line.\n")));
    };
    let Some(name) = bam_aux2z(&b.data, o).map(<[u8]>::to_vec) else {
        let mut m = format!("Tag '{tag}' on read ").into_bytes();
        m.extend_from_slice(b.qname());
        m.extend_from_slice(b" is type '");
        m.push(b.data[o]);
        m.extend_from_slice(b"', not 'Z' (string).\n");
        return Err(cx.fail(m));
    };
    let k = hash.get_key(&name);
    if k != hash.end() {
        return Ok(*hash.val(k));
    }
    let mut s = stats_init();
    init_stat_structs(&mut s, info, h, None, targets, cx)?;
    s.split_name = Some(name.clone());
    splits.push(s);
    let Ok((k, _)) = hash.put_key(name.clone()) else {
        let mut m = b"Failed to insert key '".to_vec();
        m.extend_from_slice(&name);
        m.extend_from_slice(b"' into split_hash");
        return Err(cx.fail(m));
    };
    *hash.val_mut(k) = splits.len() - 1;
    Ok(splits.len() - 1)
}

/// `output_split_stats`.
fn output_split_stats(
    hash: &KhStr<usize>,
    splits: &mut [Stats],
    bam_fname: &str,
    info: &Info,
    sparse: bool,
    cx: &mut Cx<'_, '_>,
) -> R<()> {
    for k in 0..hash.end() {
        if !hash.exist(k) {
            continue;
        }
        let st = &mut splits[*hash.val(k)];
        round_buffer_flush(st, info, -1, cx)?;
        let mut name = info
            .split_prefix
            .as_deref()
            .unwrap_or(bam_fname)
            .as_bytes()
            .to_vec();
        name.push(b'_');
        name.extend_from_slice(st.split_name.as_deref().unwrap_or_default());
        name.extend_from_slice(b".bamstat");
        let Ok(fname) = String::from_utf8(name) else {
            return Err(cx.refuse(
                "a split file name is not valid UTF-8, which is not supported in OpaqsRustySamtools",
            ));
        };
        // ledger D17 (f): `-P` and the tag's value can make the input's own name
        if let Some(i) = crate::util::output_is_an_input(&fname, [bam_fname]) {
            let m = crate::util::output_is_an_input_message(&fname, i);
            return Err(cx.fail([b"samtools stats: ", &m[..], b"\n"].concat()));
        }
        let Ok(mut f) = std::fs::File::create(&fname) else {
            return Err(cx.fail(format!("Could not open '{fname}' for writing.\n")));
        };
        let mut to = Dest {
            file: Some(&mut f),
            err: None,
        };
        output_stats(&mut to, st, info, sparse, cx)?;
        // C looks at no result of its writes or of fclose (ledger D17)
        if let Some(e) = to.err {
            let e = opaqs_hts::log::Errno::from_io(&e).strerror();
            return Err(cx.fail(format!("Could not write to '{fname}': {e}\n")));
        }
    }
    Ok(())
}

/// `sam_itr_regarray` with `hts_reglist_create` and `reg_compact` (region.c:86-264).
/// For a CRAM index the names are looked up in the reader's own header (`cram_name2id`).
fn sam_itr_regarray(
    idx: &opaqs_hts::index::Index,
    fp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    regs: &[String],
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    let names: &mut SamHdr = if idx.cram {
        &mut fp.cram_mut()?.header
    } else {
        &mut *h
    };
    let filled = names.hrecs.is_some() || names.fill_hrecs(log).is_ok();
    let names: &SamHdr = names;
    let mut lists: Vec<(i32, Vec<(i64, i64)>)> = Vec::new();
    for r in regs {
        let (tid, beg, end) = if r == "." {
            (HTS_IDX_START, 0, i64::MAX)
        } else if r == "*" {
            (HTS_IDX_NOCOOR, 0, i64::MAX)
        } else {
            let hh: &SamHdr = names;
            let getid = |n: &[u8]| if filled { hh.name2tid_parsed(n) } else { -2 };
            match hts_parse_region(r.as_bytes(), &getid, HTS_PARSE_THOUSANDS_SEP, log) {
                Ok((t, b, e, _)) => (t, b, e),
                Err(t) => {
                    if t < -1 {
                        log.error("hts_reglist_create", "Failed to parse header");
                        return None;
                    }
                    log.warning(
                        "hts_reglist_create",
                        format!(
                            "Region '{r}' specifies an unknown reference name. Continue anyway"
                        ),
                    );
                    continue;
                }
            }
        };
        match lists.iter_mut().find(|(t, _)| *t == tid) {
            Some((_, v)) => v.push((beg, end)),
            None => lists.push((tid, vec![(beg, end)])),
        }
    }
    let mut reglist = Vec::new();
    for (tid, mut a) in lists {
        a.sort_unstable();
        let mut new_n = 0usize;
        for j in 1..a.len() {
            if a[new_n].1 < a[j].0 {
                new_n += 1;
                a[new_n] = a[j];
            } else if a[new_n].1 < a[j].1 {
                a[new_n].1 = a[j].1;
            }
        }
        a.truncate(new_n + 1);
        reglist.push(RegList {
            reg: None,
            min_beg: a[0].0,
            max_end: a[a.len() - 1].1,
            intervals: a,
            tid,
        });
    }
    if reglist.is_empty() {
        return None;
    }
    sam_itr_regions_fp(idx, fp, h, reglist, log)
}

fn usage(fp: &mut dyn Write) -> i32 {
    let _ = fp.write_all(
        b"About: The program collects statistics from BAM files. The output can be visualized using plot-bamstats.\n\
Usage: samtools stats [OPTIONS] file.bam\n\
\x20      samtools stats [OPTIONS] file.bam chr:from-to\n\
Options:\n\
\x20   -c, --coverage <int>,<int>,<int>    Coverage distribution min,max,step [1,1000,1]\n\
\x20   -d, --remove-dups                   Exclude from statistics reads marked as duplicates\n\
\x20   -X, --customized-index              Use a customized index file\n\
\x20   -f, --required-flag  <str|int>      Required flag, 0 for unset. See also `samtools flags` [0]\n\
\x20   -F, --filtering-flag <str|int>      Filtering flag, 0 for unset. See also `samtools flags` [0]\n\
\x20       --GC-depth <float>              the size of GC-depth bins (decreasing bin size increases memory requirement) [2e4]\n\
\x20   -h, --help                          This help message\n\
\x20   -i, --insert-size <int>             Maximum insert size [8000]\n\
\x20   -I, --id <string>                   Include only listed read group or sample name\n\
\x20   -l, --read-length <int>             Include in the statistics only reads with the given read length [-1]\n\
\x20   -m, --most-inserts <float>          Report only the main part of inserts [0.99]\n\
\x20   -P, --split-prefix <str>            Path or string prefix for filepaths output by -S (default is input filename)\n\
\x20   -q, --trim-quality <int>            The BWA trimming parameter [0]\n\
\x20   -r, --ref-seq <file>                Reference sequence (required for GC-depth and mismatches-per-cycle calculation).\n\
\x20   -s, --sam                           Ignored (input format is auto-detected).\n\
\x20   -S, --split <tag>                   Also write statistics to separate files split by tagged field.\n\
\x20   -t, --target-regions <file>         Do stats in these regions only. Tab-delimited file chr,from,to, 1-based, inclusive.\n\
\x20   -x, --sparse                        Suppress outputting IS rows where there are no insertions.\n\
\x20   -p, --remove-overlaps               Remove overlaps of paired-end reads from coverage and base count computations.\n\
\x20   -g, --cov-threshold <int>           Only bases with coverage above this value will be included in the target percentage computation [0]\n\
\x20       --ref-stats                     Create statistics on reference data.\n\
\x20       --ref-stats-chunk <int>         Reference retrieval chunk size, in Mbs, for reference statistics [1].\n",
    );
    sam_global_opt_help(fp, "-.--.@-.");
    let _ = fp.write_all(b"\n");
    1
}

/// `main_stats`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut cx = Cx {
        out: &mut *io.stdout,
        log: Log::new(&mut *io.stderr),
    };
    match run(
        args,
        &mut io.stdin,
        io.stdin_is_tty,
        io.posixly_correct,
        &mut cx,
    ) {
        Ok(r) | Err(Stop(r)) => r,
    }
}

#[allow(clippy::too_many_lines)]
fn run(
    args: &[String],
    stdin: &mut crate::StdinSource<'_>,
    stdin_is_tty: bool,
    posixly_correct: bool,
    cx: &mut Cx<'_, '_>,
) -> R<i32> {
    let mut lopts = global_lopts(*b"-\0--\0@");
    lopts.extend([
        LongOpt::new("help", HasArg::No, i32::from(b'h')),
        LongOpt::new("remove-dups", HasArg::No, i32::from(b'd')),
        LongOpt::new("sam", HasArg::No, i32::from(b's')),
        LongOpt::new("customized-index", HasArg::No, i32::from(b'X')),
        LongOpt::new("ref-seq", HasArg::Required, i32::from(b'r')),
        LongOpt::new("coverage", HasArg::Required, i32::from(b'c')),
        LongOpt::new("read-length", HasArg::Required, i32::from(b'l')),
        LongOpt::new("insert-size", HasArg::Required, i32::from(b'i')),
        LongOpt::new("most-inserts", HasArg::Required, i32::from(b'm')),
        LongOpt::new("trim-quality", HasArg::Required, i32::from(b'q')),
        LongOpt::new("target-regions", HasArg::Required, i32::from(b't')),
        LongOpt::new("required-flag", HasArg::Required, i32::from(b'f')),
        LongOpt::new("filtering-flag", HasArg::Required, i32::from(b'F')),
        LongOpt::new("id", HasArg::Required, i32::from(b'I')),
        LongOpt::new("GC-depth", HasArg::Required, 1),
        LongOpt::new("sparse", HasArg::No, i32::from(b'x')),
        LongOpt::new("split", HasArg::Required, i32::from(b'S')),
        LongOpt::new("split-prefix", HasArg::Required, i32::from(b'P')),
        LongOpt::new("remove-overlaps", HasArg::No, i32::from(b'p')),
        LongOpt::new("cov-threshold", HasArg::Required, i32::from(b'g')),
        LongOpt::new("ref-stats", HasArg::No, 2),
        LongOpt::new("ref-stats-chunk", HasArg::Required, 3),
    ]);
    let mut info = Info {
        flag_require: 0,
        flag_filter: 0,
        fai: None,
        argv: Vec::new(),
        gcd_bin_size: 20000,
        nisize: 8000,
        trim_qual: 0,
        isize_main_bulk: 0.99,
        cov_min: 1,
        cov_max: 1000,
        cov_step: 1,
        filter_readlen: -1,
        split_tag: None,
        split_prefix: None,
        remove_overlaps: false,
        cov_threshold: 0,
        ref_stats: false,
        ref_chunksz: 1024 * 1024,
    };
    let mut ga = GlobalArgs::default();
    let (mut targets, mut group_id): (Option<String>, Option<String>) = (None, None);
    let (mut sparse, mut has_index_file) = (false, false);
    let mut g = Getopt::new(
        args,
        "?hdsXxpr:c:l:i:t:m:q:f:F:g:I:S:P:@:",
        &lopts,
        posixly_correct,
    );
    loop {
        let c = g.next(cx.log.err());
        if c == END || c <= 0 {
            break;
        }
        let arg = g.optarg.clone().unwrap_or_default();
        match c {
            1 => {
                info.gcd_bin_size =
                    opaqs_hts::cnum::c_int(opaqs_hts::sam::strtod(arg.as_bytes(), 0).0);
            }
            2 => info.ref_stats = true,
            3 => {
                info.ref_chunksz = c_atoi(&arg).0;
                if info.ref_chunksz <= 0 {
                    info.ref_chunksz = 1;
                }
                info.ref_chunksz = info.ref_chunksz.wrapping_mul(1024).wrapping_mul(1024);
            }
            _ => match u8::try_from(c).unwrap_or(0) {
                f @ (b'f' | b'F') => {
                    let v = str2flag(&arg);
                    if v < 0 {
                        print_error(
                            &mut *cx.out,
                            cx.log.err(),
                            "stats",
                            format!("Unknown flag '{arg}'").as_bytes(),
                        );
                        return Ok(1);
                    }
                    if f == b'f' {
                        info.flag_require = v;
                    } else {
                        info.flag_filter |= v;
                    }
                }
                b'd' => info.flag_filter |= i32::from(BAM_FDUP),
                b'X' => has_index_file = true,
                b's' => {}
                b'r' => {
                    info.fai = crate::cmd::bam_plcmd::fai_load(&arg, stdin, &mut cx.log);
                    if info.fai.is_none() {
                        return Err(cx.fail(format!("Could not load faidx: {arg}\n")));
                    }
                }
                b'c' => {
                    let s = arg.as_bytes();
                    let r = scan_d(s, 0).and_then(|(a, i)| {
                        (s.get(i) == Some(&b',')).then_some(())?;
                        let (b, j) = scan_d(s, i + 1)?;
                        (s.get(j) == Some(&b',')).then_some(())?;
                        let (c, _) = scan_d(s, j + 1)?;
                        Some((a, b, c))
                    });
                    let Some((a, b, c)) = r else {
                        return Err(cx.fail(format!("Unable to parse -c {arg}\n")));
                    };
                    (info.cov_min, info.cov_max, info.cov_step) = (a, b, c);
                }
                b'l' => info.filter_readlen = c_atoi(&arg).0,
                b'i' => info.nisize = c_atoi(&arg).0,
                b'm' => info.isize_main_bulk = opaqs_hts::sam::strtod(arg.as_bytes(), 0).0 as f32,
                b'q' => info.trim_qual = c_atoi(&arg).0,
                b't' => targets = Some(arg),
                b'I' => group_id = Some(arg),
                b'x' => sparse = true,
                b'S' => info.split_tag = Some(arg),
                b'P' => info.split_prefix = Some(arg),
                b'p' => info.remove_overlaps = true,
                b'g' => {
                    info.cov_threshold = c_atoi(&arg).0;
                    if info.cov_threshold < 0 || info.cov_threshold == i32::MAX {
                        return Err(cx.fail(format!(
                            "Unsupported value for coverage threshold {}\n",
                            info.cov_threshold
                        )));
                    }
                }
                b'?' | b'h' => return Err(Stop(usage(&mut *cx.out))),
                _ => {
                    if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log)
                        != 0
                    {
                        return Err(cx.fail(format!(
                            "Unknown argument: {}\n",
                            g.optarg.as_deref().unwrap_or("(null)")
                        )));
                    }
                }
            },
        }
    }
    info.argv = g.argv().to_vec();
    let ops = g.operands().to_vec();
    let mut opi = 0usize;
    let bam_fname = match ops.first() {
        Some(f) => {
            opi = 1;
            f.clone()
        }
        None => {
            if stdin_is_tty {
                return Err(Stop(usage(&mut *cx.out)));
            }
            "-".to_string()
        }
    };
    let mut fp: HtsFile<'_> =
        match crate::cmd::sam_open_in(&bam_fname, &ga, stdin.reborrow(), &mut cx.log) {
            Ok(f) => f,
            Err(e) => {
                print_error_errno(
                    &mut *cx.out,
                    cx.log.err(),
                    "stats",
                    format!("failed to open \"{bam_fname}\"").as_bytes(),
                    Some(e),
                );
                return Ok(1);
            }
        };
    let Ok(mut h) = fp.hdr_read(&mut cx.log) else {
        print_error(
            &mut *cx.out,
            cx.log.err(),
            "stats",
            format!("failed to read header for \"{bam_fname}\"").as_bytes(),
        );
        return Ok(1);
    };
    let mut bam_idx_fname: Option<String> = None;
    if has_index_file {
        if ops.is_empty() {
            return Err(cx.refuse(
                "-X without an input file: samtools 1.25 takes the index name from past the end of its arguments",
            ));
        }
        match ops.get(opi) {
            Some(x) => {
                bam_idx_fname = Some(x.clone());
                opi += 1;
            }
            None => {
                cx.eprint(b"No index file provided\n");
                return Ok(1);
            }
        }
    }
    let mut all = stats_init();
    let tg = targets.as_deref();
    init_stat_structs(&mut all, &mut info, &mut h, group_id.as_deref(), tg, cx)?;
    let mut hash: KhStr<usize> = KhStr::default();
    let mut splits: Vec<Stats> = Vec::new();
    let mut b = Bam1::default();
    if opi < ops.len() {
        // CRAM: "EOF marker is absent" comes from sam_close, by the reader's last state (a
        // multi-region read can leave the end of the file behind)
        fp.defer_eof_warning();
        let (idx, _) = opaqs_hts::index::sam_index_load_fp(
            &mut fp,
            &bam_fname,
            bam_idx_fname.as_deref(),
            false,
            &mut cx.log,
        );
        let Some(idx) = idx else {
            if let Some(x) = &bam_idx_fname {
                cx.eprint(format!("Invalid index file '{x}'\n").as_bytes());
            }
            cx.eprint(b"Random alignment retrieval only works for indexed files\n");
            return Ok(1);
        };
        let Some(mut iter) = sam_itr_regarray(&idx, &mut fp, &mut h, &ops[opi..], &mut cx.log)
        else {
            cx.eprint(b"Multi-region iterator could not be created\n");
            return Ok(1);
        };
        if tg.is_none() {
            all.nchunks = (ops.len() - opi) as u32;
            replicate_regions(&mut all, &iter, &h);
            if all.regions.is_none() && info.cov_threshold > 0 {
                cx.eprint(b"Coverage percentage calculation requires a list of target regions\n");
                fp.close_eof_warning(&mut cx.log);
                return Ok(1);
            }
        }
        if all.regions.as_ref().is_none_or(|r| !r.is_empty()) {
            loop {
                let ret = sam_itr_next(&mut fp, &mut iter, &mut h, &mut b, &mut cx.log);
                if ret < 0 {
                    if ret < -1 {
                        cx.eprint(b"Failure while running the iterator\n");
                        fp.close_eof_warning(&mut cx.log);
                        return Ok(ret);
                    }
                    break;
                }
                if info.split_tag.is_some() {
                    let i = get_curr_split_stats(
                        &b,
                        &mut hash,
                        &mut splits,
                        &mut info,
                        &mut h,
                        tg,
                        cx,
                    )?;
                    collect_stats(&b, &mut splits[i], &mut info, &h, cx)?;
                }
                collect_stats(&b, &mut all, &mut info, &h, cx)?;
            }
        }
    } else {
        if info.cov_threshold > 0 && tg.is_none() {
            cx.eprint(b"Coverage percentage calculation requires a list of target regions\n");
            return Ok(1);
        }
        loop {
            let ret = fp.read1(&mut h, &mut b, &mut cx.log);
            if ret < 0 {
                if ret < -1 {
                    cx.eprint(b"Failure while decoding file\n");
                    return Ok(ret);
                }
                break;
            }
            if info.split_tag.is_some() {
                let i =
                    get_curr_split_stats(&b, &mut hash, &mut splits, &mut info, &mut h, tg, cx)?;
                collect_stats(&b, &mut splits[i], &mut info, &h, cx)?;
            }
            collect_stats(&b, &mut all, &mut info, &h, cx)?;
        }
    }
    if info.ref_stats {
        collect_refstats(&mut all, &mut info, &h, cx)?;
    }
    round_buffer_flush(&mut all, &info, -1, cx)?;
    output_stats(&mut Dest::default(), &mut all, &info, sparse, cx)?;
    if info.split_tag.is_some() {
        output_split_stats(&hash, &mut splits, &bam_fname, &info, sparse, cx)?;
    }
    fp.close_eof_warning(&mut cx.log);
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn e(v: f64) -> String {
        let mut o = Vec::new();
        pe(&mut o, v);
        String::from_utf8(o).unwrap()
    }

    #[test]
    fn e_format_has_a_two_digit_exponent() {
        assert_eq!(e(0.0), "0.000000e+00");
        assert_eq!(e(0.012_345_678), "1.234568e-02");
        assert_eq!(e(123_456_789.0), "1.234568e+08");
        assert_eq!(e(1e-120), "1.000000e-120");
    }

    fn info() -> Info {
        Info {
            flag_require: 0,
            flag_filter: 0,
            fai: None,
            argv: vec![],
            gcd_bin_size: 1,
            nisize: 0,
            trim_qual: 0,
            isize_main_bulk: 0.99,
            cov_min: 1,
            cov_max: 3,
            cov_step: 1,
            filter_readlen: -1,
            split_tag: None,
            split_prefix: None,
            remove_overlaps: false,
            cov_threshold: 0,
            ref_stats: false,
            ref_chunksz: 1,
        }
    }

    #[test]
    fn a_whole_flush_leaves_the_last_slot() {
        let mut st = stats_init();
        st.ncov = 5;
        st.cov_rbuf = RoundBuf {
            pos: 0,
            size: 4,
            start: 0,
            buffer: vec![1, 2, 3, 4],
        };
        let info = info();
        let mut out = Vec::new();
        let mut err = Vec::new();
        let mut cx = Cx {
            out: &mut out,
            log: Log::new(&mut err),
        };
        assert!(round_buffer_flush(&mut st, &info, -1, &mut cx).is_ok());
        // depths 1, 2, 3 counted; the slot holding 4 stays
        assert_eq!(st.cov_rbuf.buffer, vec![0, 0, 0, 4]);
        st.fold();
        assert_eq!(
            st.cov.iter().map(|(&k, &v)| (k, v)).collect::<Vec<_>>(),
            vec![(1, 1), (2, 1), (3, 1)]
        );
        assert_eq!((st.cov_rbuf.pos, st.cov_rbuf.start), (-1, 0));
    }

    /// The buffers for a read of 5,000 bases, with room for allocations of `most` bytes: the
    /// message, and the room taken for one row of qualities.
    fn grown(most: usize, mismatches: bool) -> (String, usize) {
        let mut st = stats_init();
        let info = info();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let mut cx = Cx {
            out: &mut out,
            log: Log::new(&mut err),
        };
        let nbases = st.nbases;
        if mismatches {
            st.mpc_buf = Some(vec![0; (st.nquals * nbases) as usize]);
        }
        assert!(realloc_qual_buffers(&mut st, nbases, 0, &mut cx).is_ok());
        let r = crate::util::limit::with(most, || {
            // the second read is longer by one: C's formula then asks for two counts more
            realloc_buffers(&mut st, &info, 5_000, &mut cx)?;
            let nbases = st.nbases;
            realloc_buffers(&mut st, &info, nbases, &mut cx)
        });
        assert!(r.is_ok() || matches!(r, Err(Stop(1))));
        let room = st.quals_1st[0].capacity();
        assert!(r.is_err() || room < 11_000, "{room}");
        (String::from_utf8(err).unwrap(), room)
    }

    #[test]
    fn a_read_too_long_for_the_memory_gets_the_message_of_samtools() {
        // (300 bases to begin with: 2 * (1 + 5000 - 300) + 300 = 9702)
        let said = |n: i32, bytes: i64| {
            format!("Could not realloc buffers, the sequence too long: {n} ({bytes})\n")
        };
        assert_eq!(grown(usize::MAX, true).0, "");
        assert_eq!(grown(70_000, false).0, said(9703, 9703 * 257 * 8));
        assert_eq!(grown(80_000, true).0, said(5000, 9702 * 257 * 8));
        assert_eq!(grown(80_000, false).0, said(5000, 9702 * 48));
    }

    #[test]
    fn sparse_insert_sizes_wrap_their_item_count() {
        let mut s = Isize::new(0);
        assert!(s.inc(i32::MAX, 0).is_ok());
        assert_eq!(s.nitems(), i32::MIN);
        let mut d = Isize::new(11);
        assert!(d.inc(10, 1).is_ok());
        assert!(d.inc(-5, 1).is_err());
        assert_eq!(d.nitems(), 11);
    }

    #[test]
    fn percentiles_use_unsigned_depth_differences() {
        let g = [Gcd { gc: 1.0, depth: 5 }, Gcd { gc: 1.0, depth: 3 }];
        // n = 1.5, k = 1, d = 0.5: 5 + 0.5 * (uint32_t)(3 - 5)
        assert_eq!(gcd_percentile(&g, 2, 50), 5.0 + 0.5 * (u32::MAX - 1) as f32);
        assert_eq!(gcd_percentile(&g, 2, 10), 5.0);
        assert_eq!(gcd_percentile(&g, 2, 90), 3.0);
    }

    #[test]
    fn bwa_trimming_clips_one_base_less() {
        let q = [2u8; 40];
        // every base is below the threshold of 20
        assert_eq!(bwa_trim_read(20, &q, 40, false), 5);
        assert_eq!(bwa_trim_read(20, &q, 34, false), 0);
    }

    #[test]
    fn long_casts_and_nan_follow_the_build() {
        // D5: LP64 Linux keeps 64 bits, the Windows model cuts `%ld` to 32
        let want = if WIN { -1_294_967_293 } else { 3_000_000_003 };
        assert_eq!(lg(3_000_000_003), want);
        assert_eq!(lg(u64::MAX), -1);
        let mut o = Vec::new();
        let zero = std::hint::black_box(0.0f64);
        pf(&mut o, zero / zero, 3);
        assert_eq!(o, if WIN { &b"nan"[..] } else { &b"-nan"[..] });
    }

    #[test]
    fn ld_scanning_follows_sscanf() {
        assert_eq!(scan_ld(b"  12 34", 0), Some((12, 4)));
        assert_eq!(scan_ld(b"+5", 0), Some((5, 2)));
        assert_eq!(scan_ld(b"-", 0), None);
        assert_eq!(
            scan_ld(b"99999999999999999999", 0).map(|x| x.0),
            Some(i64::MAX)
        );
    }
}
