//! `samtools markdup` (bam_markdup.c and tmp_file.c, the whole files): duplicates of a
//! coordinate-sorted input that went through `fixmate -m`, marked (or removed) by the
//! unclipped 5' ends of the read and its mate, its orientation, barcode and read group;
//! optical duplicates from the coordinates in the read names; supplementary and secondary
//! reads of duplicates in a second pass through a temporary file (`-S`).
//!
//! * Every hash of C here (reads by key, duplicate names, read groups) is only asked for
//!   membership, filled and emptied: its bucket order reaches nothing, so standard maps
//!   stand for them. The barcode in the keys is C's 32-bit `one_at_a_time` hash of the
//!   barcode, so that two barcodes whose hashes collide are one barcode, as in C.
//! * The read queue is C's `klist`: a node leaves it when written. A chain of duplicates can
//!   still name a node that left (a single-end duplicate written before the pair read that
//!   took its place, and a later duplicate of that pair read); C then follows a pointer into
//!   its memory pool, to freed memory or another read: refused when it would be followed
//!   (ledger D4). A chain that would loop is refused as well (C would never end).
//! * `qsort` of the optical check list (bam_markdup.c:1293): `chain_sort` returns the
//!   difference of two `long` x coordinates cut to `int`, so it is no ordering when the
//!   coordinates are 2^31 apart; the order of equal elements never reaches the output (the
//!   pairs looked at are the same). The port sorts as glibc's `qsort` (a merge sort) does,
//!   and in the test-only model build as the Windows reference's UCRT `qsort` does
//!   (from the UCRT source, `ucrt/stdlib/qsort.cpp` of the Windows SDK), comparison by
//!   comparison, so that even such lists come out as in C.
//! * The temporary file of `-S` holds the records compressed with this crate's deflate
//!   (C: LZ4, not ported); its name, its exclusive creation and removal, and its messages
//!   are C's. On Windows it is opened delete-on-close, as C's `O_TEMPORARY` opens it; on
//!   other systems it is unlinked once open, as in C.
//! * An output, a statistics file (`-f`) that is the input or the output is refused before
//!   anything is opened for writing (ledger D17 (f)).
//! * `-@` is accepted and ignored (ledger D13).
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, auto_index, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::khash::{NameMap, Quick};
use opaqs_hts::log::Errno;
use opaqs_hts::record::{
    BAM_CIGAR_STR, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FQCFAIL, BAM_FREAD1,
    BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, bam_aux2i, bam_aux2z,
};
use opaqs_hts::regex::{Regex, regcomp};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Write;

// orientations (prime numbers to feed to the hashing algorithm)
const O_FF: i8 = 2;
const O_RR: i8 = 3;
const O_FR: i8 = 5;
const O_RF: i8 = 7;
// left or rightmost
const R_LE: i8 = 11;
const R_RI: i8 = 13;
const BMD_WARNING_MAX: i64 = 10;
const MD_MIN_QUALITY: u8 = 15;

/// `REG_NOMATCH`'s `regerror` text (glibc and TRE agree).
const REG_NOMATCH_TEXT: &str = "No match";

// ------------------------------------------------------------------ C `long`

/// A C `long` of this build: 64 bits (LP64, Linux); 32 bits in the test-only model of the
/// Windows reference (ledger D5 (e)). `v` wrapped to that width.
fn long_wrap(v: i64) -> i64 {
    if cfg!(feature = "model-win32-long") {
        i64::from(v as i32)
    } else {
        v
    }
}

fn long_sub(a: i64, b: i64) -> i64 {
    long_wrap(a.wrapping_sub(b))
}

/// `strtol(s, &end, 10)` with a `long` of this build: (value, bytes used, ERANGE).
fn c_strtol(s: &[u8]) -> (i64, usize, bool) {
    let (v, used, erange) = opaqs_hts::record::strtol_errno(s, 10);
    if cfg!(feature = "model-win32-long") {
        let c = v.clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        (c, used, erange || c != v)
    } else {
        (v, used, erange)
    }
}

/// `atoi`: `strtol` cut to `int` (glibc); ERANGE on a `long` overflow.
fn c_atoi(s: &str) -> (i32, bool) {
    let (v, _, e) = c_strtol(s.as_bytes());
    (v as i32, e)
}

// ------------------------------------------------------------------ keys

/// `key_data_t` as `key_equal` and `hash_key` see it: the fields of a single key only, the
/// others zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
struct Key {
    this_coord: i64,
    other_coord: i64,
    this_ref: i32,
    other_ref: i32,
    barcode: i32,
    read_group: i32,
    single: bool,
    leftmost: i8,
    orientation: i8,
}

/// The Bob Jenkins `one_at_a_time` hash.
fn do_hash(key: &[u8]) -> u32 {
    let mut hash: u32 = 0;
    for &k in key {
        hash = hash.wrapping_add(u32::from(k));
        hash = hash.wrapping_add(hash << 10);
        hash ^= hash >> 6;
    }
    hash = hash.wrapping_add(hash << 3);
    hash ^= hash >> 11;
    hash.wrapping_add(hash << 15)
}

// ------------------------------------------------------------------ parameters

#[allow(clippy::struct_excessive_bools)] // md_param_t's flags
struct Param {
    remove_dups: bool,
    max_length: i32,
    do_stats: bool,
    supp: bool,
    tag: bool,
    opt_dist: i32,
    no_pg: bool,
    clear: bool,
    seq_mode: bool,
    write_index: bool,
    include_fails: bool,
    check_chain: bool,
    stats_file: Option<String>,
    arg_list: String,
    out_fn: String,
    rgx: Option<Regex>,
    rgx_x: usize,
    rgx_y: usize,
    rgx_t: usize,
    barcode: Option<String>,
    bc_rgx: Option<Regex>,
    read_groups: bool,
    json: bool,
    dc: bool,
    move_umi: bool,
    umi_sep: u8,
    prefix: String,
}

// ------------------------------------------------------------------ the read queue

/// `read_queue_t`. Links are node numbers (C: pointers into the queue's nodes).
struct Rq {
    /// the key this read put into the pair hash (C: `pair_key.single == 0`)
    pair_key: Option<Key>,
    /// the key this read put into the single hash (C: `single_key.single == 1`)
    single_key: Option<Key>,
    b: Bam1,
    duplicate: Option<u64>,
    original: Option<u64>,
    dc: i32,
    pos: i64,
    dup_checked: bool,
    read_group: i32,
}

/// Why the run stops where C would not (or would never stop).
enum Stop {
    /// an error C reports; its messages are printed
    Fail,
}

struct Queue {
    order: std::collections::VecDeque<u64>,
    nodes: Nodes,
    next_id: u64,
}

/// The reads of the queue by number. The numbers rise and the oldest reads leave first, so
/// they are places in a row that moves along.
#[derive(Default)]
struct Nodes {
    row: std::collections::VecDeque<Option<Rq>>,
    /// The number of `row[0]`.
    first: u64,
    live: usize,
}

impl Nodes {
    fn at(&self, id: u64) -> Option<usize> {
        usize::try_from(id.checked_sub(self.first)?).ok()
    }
    fn get(&self, id: u64) -> Option<&Rq> {
        self.row.get(self.at(id)?)?.as_ref()
    }
    fn get_mut(&mut self, id: u64) -> Option<&mut Rq> {
        let at = self.at(id)?;
        self.row.get_mut(at)?.as_mut()
    }
    fn len(&self) -> usize {
        self.live
    }
    /// A new read behind all others, or one that was just taken out back into its place.
    fn insert(&mut self, id: u64, r: Rq) {
        if self.row.is_empty() {
            self.first = id;
        }
        while id < self.first {
            self.row.push_front(None);
            self.first -= 1;
        }
        let at = (id - self.first) as usize;
        while self.row.len() <= at {
            self.row.push_back(None);
        }
        if self.row[at].replace(r).is_none() {
            self.live += 1;
        }
    }
    fn remove(&mut self, id: u64) -> Option<Rq> {
        let at = self.at(id)?;
        let r = self.row.get_mut(at)?.take()?;
        self.live -= 1;
        while let Some(None) = self.row.front() {
            self.row.pop_front();
            self.first += 1;
        }
        Some(r)
    }
}

impl Queue {
    fn get(&self, id: u64) -> Option<&Rq> {
        self.nodes.get(id)
    }
    fn get_mut(&mut self, id: u64) -> Option<&mut Rq> {
        self.nodes.get_mut(id)
    }
}

/// `dup_map_t`.
struct DupMap {
    name: Option<Vec<u8>>,
    typ: u8,
    read_group: i32,
}

/// `check_t`.
#[derive(Clone)]
struct Check {
    b: u64,
    score: i64,
    mate_score: i64,
    x: i64,
    y: i64,
    opt: bool,
    beg: i32,
    end: i32,
    len: i32,
}

/// `stats_block_t` (C `long`s).
#[derive(Clone, Copy, Default)]
struct Stats {
    reading: i64,
    writing: i64,
    excluded: i64,
    duplicate: i64,
    single: i64,
    pair: i64,
    single_dup: i64,
    examined: i64,
    optical: i64,
    single_optical: i64,
    np_duplicate: i64,
    np_opt_duplicate: i64,
}

#[derive(Default)]
struct Warnings {
    bc: i64,
    opt: i64,
}

struct Hashes {
    pair: HashMap<Key, u64, Quick>,
    single: HashMap<Key, u64, Quick>,
    dup: NameMap<DupMap>,
    rg: NameMap<i32>,
}

/// The ledger D4 refusal of a link C would follow to a read it has already written.
fn d4_stale(cx: &mut Cx<'_, '_, '_>, from: &[u8]) {
    let mut m = b"error, the duplicate chain of read ".to_vec();
    m.extend_from_slice(from);
    m.extend_from_slice(
        b" names a read already written (samtools 1.25 follows a pointer to freed memory \
or to another read here); refused\n",
    );
    cx.perr("markdup", &m);
}

/// The refusal of a chain of duplicates that loops (C would never end).
fn d4_loop(cx: &mut Cx<'_, '_, '_>, from: &[u8]) {
    let mut m = b"error, the duplicate chain of read ".to_vec();
    m.extend_from_slice(from);
    m.extend_from_slice(b" loops (samtools 1.25 never ends here); refused\n");
    cx.perr("markdup", &m);
}

// ------------------------------------------------------------------ record helpers

fn qname_of(b: &Bam1) -> Vec<u8> {
    b.qname().to_vec()
}

/// The 2-byte tag C reads from a tag string (`tag[0]`, `tag[1]`; a NUL past its end).
fn tag2(s: &str) -> [u8; 2] {
    let b = s.as_bytes();
    [
        b.first().copied().unwrap_or(0),
        if b.is_empty() {
            0
        } else {
            b.get(1).copied().unwrap_or(0)
        },
    ]
}

/// `bam_aux2Z`: `EINVAL` for another type.
fn aux2z(cx: &mut Cx<'_, '_, '_>, b: &Bam1, s: usize) -> Option<Vec<u8>> {
    let r = bam_aux2z(&b.data, s).map(<[u8]>::to_vec);
    if r.is_none() {
        cx.errno = Some(Errno::Inval);
    }
    r
}

/// `bam_aux2i`: `EINVAL` for a type that is not an integer.
fn aux2i(cx: &mut Cx<'_, '_, '_>, b: &Bam1, s: usize) -> i64 {
    if !matches!(b.data.get(s), Some(b'c' | b'C' | b's' | b'S' | b'i' | b'I')) {
        cx.errno = Some(Errno::Inval);
    }
    bam_aux2i(&b.data, s)
}

/// `bam_aux_update_str(b, tag, strlen(data) + 1, data)`: 0, or -1.
fn aux_update_str(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], data: &[u8]) -> i32 {
    let Ok(found) = b.aux_get(&tag, &mut cx.log) else {
        cx.errno = Some(Errno::Inval);
        return -1;
    };
    // ln bytes with their NUL (need_nul is 0)
    let mut v = data.to_vec();
    v.push(0);
    match found {
        Some(s) => {
            let t = b.data[s];
            if t != b'Z' {
                cx.log.error(
                    "bam_aux_update_str",
                    format!(
                        "Called bam_aux_update_str for type '{}' instead of 'Z'",
                        char::from(t)
                    ),
                );
                cx.errno = Some(Errno::Inval);
                return -1;
            }
            let vs = s + 1;
            let old_end = b.data[vs..]
                .iter()
                .position(|&c| c == 0)
                .map_or(b.data.len(), |e| vs + e + 1);
            if b.data.len() - (old_end - vs) + v.len() > i32::MAX as usize {
                cx.errno = Some(Errno::NoMem);
                return -1;
            }
            b.data.splice(vs..old_end, v);
        }
        None => {
            if b.data.len() + 3 + v.len() > i32::MAX as usize {
                cx.errno = Some(Errno::NoMem);
                return -1;
            }
            // errno restored: the miss's ENOENT does not stay
            b.data.extend_from_slice(&tag);
            b.data.push(b'Z');
            b.data.extend_from_slice(&v);
        }
    }
    0
}

/// `bam_aux_get` + `bam_aux_del` of a tag when present.
fn aux_del_tag(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2]) {
    if let Some(s) = cx.aux_get(b, tag) {
        match b.aux_remove(s, &mut cx.log) {
            Ok(Some(_)) => {}
            Ok(None) => cx.errno = Some(Errno::NoEnt),
            Err(()) => cx.errno = Some(Errno::Inval),
        }
    }
}

/// `unclipped_start(b, 1)` (bam.c).
fn unclipped_start(b: &Bam1) -> i64 {
    let mut clipped: i64 = 0;
    for i in 0..b.core.n_cigar as usize {
        let op = b.cigar_op(i);
        let c = BAM_CIGAR_STR[(op & 0xf) as usize];
        if c == b'S' || c == b'H' {
            clipped += i64::from(op >> 4);
        } else {
            break;
        }
    }
    b.core.pos - clipped + 1
}

/// `unclipped_end(b, 1)`.
fn unclipped_end(b: &Bam1) -> i64 {
    let end_pos = b.endpos();
    let mut clipped: i64 = 0;
    for i in (0..b.core.n_cigar as usize).rev() {
        let op = b.cigar_op(i);
        let c = BAM_CIGAR_STR[(op & 0xf) as usize];
        if c == b'S' || c == b'H' {
            clipped += i64::from(op >> 4);
        } else {
            break;
        }
    }
    end_pos + clipped
}

/// `unclipped_other_start(op, cigar, 1)` over the `MC` value `c` (a C string); ERANGE of
/// its `strtol` in `erange`.
fn unclipped_other_start(op: i64, c: &[u8], erange: &mut bool) -> i64 {
    let at = |i: usize| c.get(i).copied().unwrap_or(0);
    let mut i = 0;
    let mut clipped: i64 = 0;
    while at(i) != 0 && at(i) != b'*' {
        let num = if at(i).is_ascii_digit() {
            let (v, used, e) = c_strtol(&c[i..]);
            *erange |= e;
            i += used;
            v
        } else {
            1
        };
        if at(i) == b'S' || at(i) == b'H' {
            clipped = clipped.wrapping_add(num);
        } else {
            break;
        }
        i += 1;
    }
    op.wrapping_sub(clipped).wrapping_add(1)
}

/// `unclipped_other_end(op, cigar, 1)`. `c` is the record data from the `MC` value to the
/// end of the record: a value that ends in digits makes C step past its NUL and read on
/// into the next tags; so does the port, stopping at the end of the record where C reads
/// past it (as `sort`'s copy of this function, ledger D4).
fn unclipped_other_end(op: i64, c: &[u8], erange: &mut bool) -> i64 {
    let at = |i: usize| c.get(i).copied().unwrap_or(0);
    let mut i = 0;
    let mut refpos: i64 = 0;
    let mut skip = true;
    while at(i) != 0 && at(i) != b'*' {
        let num = if at(i).is_ascii_digit() {
            let (v, used, e) = c_strtol(&c[i..]);
            *erange |= e;
            i += used;
            v
        } else {
            1
        };
        match at(i) {
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                refpos = refpos.wrapping_add(num);
                skip = false;
            }
            b'S' | b'H' if !skip => refpos = refpos.wrapping_add(num),
            _ => {}
        }
        i += 1;
    }
    op.wrapping_add(refpos)
}

fn is_rev(b: &Bam1) -> bool {
    b.core.flag & BAM_FREVERSE != 0
}

fn is_mrev(b: &Bam1) -> bool {
    b.core.flag & BAM_FMREVERSE != 0
}

/// `has_mate`.
fn has_mate(b: &Bam1) -> bool {
    b.core.flag & BAM_FPAIRED != 0
        && b.core.flag & BAM_FMUNMAP == 0
        && !(b.core.mtid == -1 && b.core.mpos == -1)
}

/// `calc_score`.
fn calc_score(b: &Bam1) -> i64 {
    let qo = b.qual_offset();
    let n = usize::try_from(b.core.l_qseq).unwrap_or(0);
    b.data[qo..qo + n]
        .iter()
        .filter(|&&q| q >= MD_MIN_QUALITY)
        .map(|&q| i64::from(q))
        .sum()
}

/// `get_mate_score`: the `ms` tag, -1 (with its message) when there is none.
fn get_mate_score(cx: &mut Cx<'_, '_, '_>, b: &Bam1) -> i64 {
    if let Some(s) = cx.aux_get(b, *b"ms") {
        aux2i(cx, b, s)
    } else {
        cx.perr(
            "markdup",
            b"error, no ms score tag. Please run samtools fixmate on file first.\n",
        );
        -1
    }
}

// ------------------------------------------------------------------ keys from reads

/// The barcode part of a key (`param->barcode` or `param->bc_rgx`).
#[allow(clippy::if_not_else)] // C's order of the branches
fn barcode_of(cx: &mut Cx<'_, '_, '_>, p: &Param, b: &Bam1, warnings: &mut i64) -> i32 {
    let mut barcode: u32 = 0;
    if let Some(bt) = &p.barcode {
        if let Some(s) = cx.aux_get(b, tag2(bt)) {
            match aux2z(cx, b, s) {
                Some(bar) => barcode = do_hash(&bar),
                None => {
                    *warnings += 1;
                    if *warnings <= BMD_WARNING_MAX {
                        cx.perr(
                            "markdup",
                            format!(
                                "warning, {bt} tag wrong type. Aux tag needs to be a string type.\n"
                            )
                            .as_bytes(),
                        );
                    }
                }
            }
        }
    } else if let Some(r) = &p.bc_rgx {
        let qname = b.qname();
        match r.exec(qname, 2) {
            Some(m) => {
                let (bs, be) = m[1];
                if bs != -1 {
                    barcode = do_hash(&qname[bs as usize..be as usize]);
                } else {
                    *warnings += 1;
                    if *warnings <= BMD_WARNING_MAX {
                        let mut msg =
                            b"warning, barcode regex unable to match substring on ".to_vec();
                        msg.extend_from_slice(qname);
                        msg.extend_from_slice(b".\n");
                        cx.perr("markdup", &msg);
                    }
                }
            }
            None => {
                *warnings += 1;
                if *warnings <= BMD_WARNING_MAX {
                    let mut msg =
                        format!("warning, barcode regex match error \"{REG_NOMATCH_TEXT}\" on ")
                            .into_bytes();
                    msg.extend_from_slice(qname);
                    msg.extend_from_slice(b".\n");
                    cx.perr("markdup", &msg);
                }
            }
        }
    }
    barcode as i32
}

fn barcode_warning_limit(cx: &mut Cx<'_, '_, '_>, incoming: i64, warnings: i64) {
    if warnings == BMD_WARNING_MAX && incoming != warnings {
        cx.perr(
            "markdup",
            format!(
                "warning, {warnings} barcode read warnings.  New warnings will not be reported.\n"
            )
            .as_bytes(),
        );
    }
}

/// `make_pair_key`: `None` (after its message) when the `MC` tag is missing or not a string.
fn make_pair_key(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    b: &Bam1,
    rg_num: i32,
    warnings: &mut i64,
) -> Option<Key> {
    let incoming = *warnings;
    let this_ref = b.core.tid.wrapping_add(1);
    let other_ref = b.core.mtid.wrapping_add(1);
    let mut this_coord = unclipped_start(b);
    let this_end = unclipped_end(b);
    let Some(mc) = cx.aux_get(b, *b"MC") else {
        cx.perr(
            "markdup",
            b"error, no MC tag. Please run samtools fixmate on file first.\n",
        );
        return None;
    };
    if aux2z(cx, b, mc).is_none() {
        cx.perr(
            "markdup",
            b"error, MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n",
        );
        return None;
    }
    let rest = &b.data[mc + 1..];
    let cig = crate::cmd::bam_sort::cstr(rest);
    let mut erange = false;
    let other_end = unclipped_other_end(b.core.mpos, rest, &mut erange);
    let mut other_coord = unclipped_other_start(b.core.mpos, cig, &mut erange);
    if erange {
        cx.errno = Some(Errno::Range);
    }
    let (rev, mrev) = (is_rev(b), is_mrev(b));
    let read1 = b.core.flag & BAM_FREAD1 != 0;
    let leftmost: bool;
    let orientation: i8;
    if p.seq_mode {
        let d: i64 = if this_ref != other_ref {
            i64::from(this_ref) - i64::from(other_ref)
        } else if rev == mrev {
            if rev {
                this_end.wrapping_sub(other_end)
            } else {
                this_coord.wrapping_sub(other_coord)
            }
        } else if rev {
            this_end.wrapping_sub(other_coord)
        } else {
            this_coord.wrapping_sub(other_end)
        };
        leftmost = match d.cmp(&0) {
            std::cmp::Ordering::Less => true,
            std::cmp::Ordering::Greater => false,
            // tie breaks
            std::cmp::Ordering::Equal => {
                if b.core.pos == b.core.mpos {
                    read1
                } else {
                    b.core.pos < b.core.mpos
                }
            }
        };
        orientation = match (leftmost, rev == mrev, rev) {
            (true, true, false) | (false, true, true) => O_FF,
            (true, true, true) | (false, true, false) => O_RR,
            (true, false, false) | (false, false, true) => O_FR,
            (true, false, true) | (false, false, false) => O_RF,
        };
        this_coord = if rev {
            unclipped_end(b)
        } else {
            unclipped_start(b)
        };
        let mut e2 = false;
        other_coord = if mrev {
            unclipped_other_end(b.core.mpos, rest, &mut e2)
        } else {
            unclipped_other_start(b.core.mpos, cig, &mut e2)
        };
        if e2 {
            cx.errno = Some(Errno::Range);
        }
    } else {
        leftmost = if this_ref != other_ref {
            this_ref < other_ref
        } else if rev == mrev {
            if rev {
                this_end <= other_end
            } else {
                this_coord <= other_coord
            }
        } else if rev {
            this_end <= other_coord
        } else {
            this_coord <= other_end
        };
        if leftmost {
            if rev == mrev {
                other_coord = other_end;
                orientation = if rev == read1 { O_RR } else { O_FF };
            } else if !rev {
                orientation = O_FR;
                other_coord = other_end;
            } else {
                orientation = O_RF;
                this_coord = this_end;
            }
        } else if rev == mrev {
            this_coord = this_end;
            orientation = if rev == read1 { O_FF } else { O_RR };
        } else if !rev {
            orientation = O_RF;
            other_coord = other_end;
        } else {
            orientation = O_FR;
            this_coord = this_end;
        }
    }
    let left_read = if leftmost { R_LE } else { R_RI };
    let barcode = barcode_of(cx, p, b, warnings);
    barcode_warning_limit(cx, incoming, *warnings);
    Some(Key {
        this_coord,
        other_coord,
        this_ref,
        other_ref,
        barcode,
        read_group: rg_num,
        single: false,
        leftmost: left_read,
        orientation,
    })
}

/// `make_single_key`.
fn make_single_key(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    b: &Bam1,
    rg_num: i32,
    warnings: &mut i64,
) -> Key {
    let incoming = *warnings;
    let this_ref = b.core.tid.wrapping_add(1);
    let (this_coord, orientation) = if is_rev(b) {
        (unclipped_end(b), O_RR)
    } else {
        (unclipped_start(b), O_FF)
    };
    let barcode = barcode_of(cx, p, b, warnings);
    barcode_warning_limit(cx, incoming, *warnings);
    Key {
        this_coord,
        this_ref,
        barcode,
        read_group: rg_num,
        single: true,
        orientation,
        ..Key::default()
    }
}

/// `move_umi_to_tag`: 0, or -1 (after its message).
fn move_umi_to_tag(cx: &mut Cx<'_, '_, '_>, p: &Param, b: &mut Bam1) -> i32 {
    let Some(r) = &p.bc_rgx else { return 0 };
    let Some(m) = r.exec(b.qname(), 2) else {
        return 0;
    };
    if m[1].0 == -1 {
        return 0;
    }
    let (bc_start, bc_end) = (m[1].0 as usize, m[1].1 as usize);
    let umi = b.data[bc_start..bc_end].to_vec();
    if aux_update_str(cx, b, *b"RX", &umi) != 0 {
        cx.perr("markdup", b"error, unable to add RX tag.\n");
        return -1;
    }
    let l_qname = usize::from(b.core.l_qname);
    let (mut r_start, mut r_end) = (bc_start, bc_end);
    if r_start > 0 && b.data[r_start - 1] == p.umi_sep {
        r_start -= 1;
    } else if r_end + 1 < l_qname && b.data[r_end] == p.umi_sep {
        r_end += 1;
    }
    let delta = r_end - r_start;
    if delta > 0 {
        let old_l_qname = l_qname;
        let old_l_extqname = l_qname - usize::from(b.core.l_extranul);
        // shift the characters of the name (r_end never passes old_l_extqname here)
        b.data
            .copy_within(r_end..old_l_extqname.max(r_end), r_start);
        let new_l_extqname = old_l_extqname - delta;
        let new_l_qname = (new_l_extqname + 3) & !3;
        for i in new_l_extqname..new_l_qname {
            b.data[i] = 0;
        }
        let pad_delta = old_l_qname as i64 - new_l_qname as i64;
        if pad_delta > 0 {
            b.data.drain(new_l_qname..old_l_qname);
            b.core.l_qname = new_l_qname as u16;
            b.core.l_extranul = (new_l_qname - new_l_extqname) as u8;
        } else {
            b.core.l_extranul = b.core.l_extranul.wrapping_add(delta as u8);
        }
    }
    0
}

// ------------------------------------------------------------------ optical duplicates

/// `get_coordinates_colons`: (t_beg, t_end, x, y), or `Err(1)` after its warning.
#[allow(clippy::match_same_arms)] // C's switch on the number of colons
fn get_coordinates_colons(
    cx: &mut Cx<'_, '_, '_>,
    qname: &[u8],
    warnings: &mut i64,
) -> Result<(i32, i32, i64, i64), i32> {
    let (mut sep, mut xpos, mut ypos) = (0, 0usize, 0usize);
    for (pos, &c) in qname.iter().enumerate() {
        if c == b':' {
            sep += 1;
            match sep {
                2 => xpos = pos + 1,
                3 => ypos = pos + 1,
                4 => {
                    // HiSeq style names
                    xpos = ypos;
                    ypos = pos + 1;
                }
                5 => xpos = pos + 1, // newer Illumina format
                6 => ypos = pos + 1,
                _ => {}
            }
        }
    }
    let warn = |cx: &mut Cx<'_, '_, '_>, w: &mut i64, a: &[u8], z: &[u8]| {
        *w += 1;
        if *w <= BMD_WARNING_MAX {
            let mut m = a.to_vec();
            m.extend_from_slice(qname);
            m.extend_from_slice(z);
            cx.perr("markdup", &m);
        }
    };
    if !matches!(sep, 3 | 4 | 6 | 7) {
        warn(
            cx,
            warnings,
            b"warning, cannot decipher read name ",
            b" for optical duplicate marking.\n",
        );
        return Err(1);
    }
    let (x, used, e) = c_strtol(&qname[xpos..]);
    if e {
        cx.errno = Some(Errno::Range);
    }
    if used == 0 {
        warn(
            cx,
            warnings,
            b"warning, cannot decipher x coordinate in ",
            b" .\n",
        );
        return Err(1);
    }
    let (y, used, e) = c_strtol(&qname[ypos..]);
    if e {
        cx.errno = Some(Errno::Range);
    }
    if used == 0 {
        warn(
            cx,
            warnings,
            b"warning, cannot decipher y coordinate in ",
            b" .\n",
        );
        return Err(1);
    }
    Ok((0, xpos as i32, x, y))
}

/// `get_coordinates_regex`: `Err(-1)` when the pattern does not match or a part is
/// missing, `Err(1)` after a warning.
fn get_coordinates_regex(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    r: &Regex,
    qname: &[u8],
    warnings: &mut i64,
) -> Result<(i32, i32, i64, i64), i32> {
    let nmatch = if p.rgx_t == 0 { 4 } else { 5 };
    let Some(m) = r.exec(qname, nmatch) else {
        return Err(-1);
    };
    let xpos = m[p.rgx_x].0;
    let ypos = m[p.rgx_y].0;
    let (t_beg, t_end) = if p.rgx_t != 0 {
        (m[p.rgx_t].0, m[p.rgx_t].1)
    } else {
        (0, 0)
    };
    if xpos == -1 || ypos == -1 || t_beg == -1 {
        return Err(-1);
    }
    let xend = m[p.rgx_x].1;
    let yend = m[p.rgx_y].1;
    let mut part = |cx: &mut Cx<'_, '_, '_>, beg: i64, end: i64, what: &str| -> Result<i64, i32> {
        let len = end - beg;
        if len > 254 {
            *warnings += 1;
            if *warnings <= BMD_WARNING_MAX {
                let mut msg = format!(
                    "warning, {what} coordinate string longer than allowed qname length in "
                )
                .into_bytes();
                msg.extend_from_slice(qname);
                msg.extend_from_slice(format!(" ({len} long).\n").as_bytes());
                cx.perr("markdup", &msg);
            }
            return Err(1);
        }
        // strncpy + NUL: the part, cut at a NUL (none in a name)
        let coord = &qname[beg as usize..end as usize];
        let (v, used, e) = c_strtol(coord);
        if e {
            cx.errno = Some(Errno::Range);
        }
        if used == 0 {
            *warnings += 1;
            if *warnings <= BMD_WARNING_MAX {
                let mut msg =
                    format!("warning, cannot decipher {what} coordinate in ").into_bytes();
                msg.extend_from_slice(qname);
                msg.extend_from_slice(b" (");
                msg.extend_from_slice(coord);
                msg.extend_from_slice(b").\n");
                cx.perr("markdup", &msg);
            }
            return Err(1);
        }
        Ok(v)
    };
    let x = part(cx, xpos, xend, "x")?;
    let y = part(cx, ypos, yend, "y")?;
    Ok((t_beg as i32, t_end as i32, x, y))
}

fn get_coordinates(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    name: &[u8],
    warnings: &mut i64,
) -> Result<(i32, i32, i64, i64), i32> {
    match &p.rgx {
        None => get_coordinates_colons(cx, name, warnings),
        Some(r) => get_coordinates_regex(cx, p, r, name, warnings),
    }
}

/// `memcmp(a + ab, b + bb, len) == 0` on two names (`len` >= 0).
fn parts_equal(a: &[u8], ab: i32, b: &[u8], bb: i32, len: i32) -> bool {
    let n = len as usize;
    let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    (0..n).all(|k| at(a, ab as usize + k) == at(b, bb as usize + k))
}

/// The x, y distance test of `is_optical_duplicate` / `optical_duplicate_partial`.
fn close_enough(ox: i64, oy: i64, dx: i64, dy: i64, max_dist: i64) -> bool {
    let xdiff = if ox > dx {
        long_sub(ox, dx)
    } else {
        long_sub(dx, ox)
    };
    if xdiff <= max_dist {
        let ydiff = if oy > dy {
            long_sub(oy, dy)
        } else {
            long_sub(dy, oy)
        };
        return ydiff <= max_dist;
    }
    false
}

/// `is_optical_duplicate`.
fn is_optical_duplicate(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    original: &[u8],
    duplicate: &[u8],
    warnings: &mut i64,
) -> bool {
    let Ok((o_beg, o_end, ox, oy)) = get_coordinates(cx, p, original, warnings) else {
        return false;
    };
    let Ok((d_beg, d_end, dx, dy)) = get_coordinates(cx, p, duplicate, warnings) else {
        return false;
    };
    let (o_len, d_len) = (o_end - o_beg, d_end - d_beg);
    o_len == d_len
        && parts_equal(original, o_beg, duplicate, d_beg, o_len)
        && close_enough(ox, oy, dx, dy, i64::from(p.opt_dist))
}

// ------------------------------------------------------------------ marking

/// `mark_duplicates`: the read `dup` of the queue is marked a duplicate of `ori_name`.
#[allow(clippy::too_many_arguments)]
fn mark_duplicates(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    dup_hash: &mut NameMap<DupMap>,
    ori_name: &[u8],
    dup: &mut Bam1,
    read_group: i32,
    optical: &mut i64,
    warn: &mut i64,
) -> Result<(), Stop> {
    let mut dup_type = 0u8;
    let incoming = *warn;
    dup.core.flag |= BAM_FDUP;
    if p.tag && aux_update_str(cx, dup, *b"do", ori_name) != 0 {
        cx.perr("markdup", b"error, unable to append 'do' tag.\n");
        return Err(Stop::Fail);
    }
    if p.opt_dist != 0 {
        let dn = qname_of(dup);
        if is_optical_duplicate(cx, p, ori_name, &dn, warn) {
            let _ = aux_update_str(cx, dup, *b"dt", b"SQ");
            dup_type = b'O';
            *optical += 1;
        } else {
            let _ = aux_update_str(cx, dup, *b"dt", b"LB");
        }
    }
    if *warn == BMD_WARNING_MAX && incoming != *warn {
        cx.perr(
            "markdup",
            format!(
                "warning, {} decipher read name warnings.  New warnings will not be reported.\n",
                *warn
            )
            .as_bytes(),
        );
    }
    if p.supp
        && (cx.aux_get(dup, *b"SA").is_some()
            || dup.core.flag & BAM_FMUNMAP != 0
            || cx.aux_get(dup, *b"XA").is_some())
    {
        let name = qname_of(dup);
        // add_duplicate: a name already there keeps its entry
        dup_hash.entry(name).or_insert(DupMap {
            name: p.tag.then(|| ori_name.to_vec()),
            typ: dup_type,
            read_group,
        });
    }
    Ok(())
}

/// `optical_retag`: Err after its message (the counts still change, as in C).
fn optical_retag(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    dup_hash: &mut NameMap<DupMap>,
    b: &mut Bam1,
    paired: bool,
    stats: &mut Stats,
) -> Result<(), ()> {
    let mut ret = Ok(());
    if aux_update_str(cx, b, *b"dt", b"SQ") != 0 {
        cx.perr("markdup", b"error, unable to update 'dt' tag.\n");
        ret = Err(());
    }
    if paired {
        stats.optical += 1;
    } else {
        stats.single_optical += 1;
    }
    if p.supp
        && (cx.aux_get(b, *b"SA").is_some()
            || b.core.flag & BAM_FMUNMAP != 0
            || cx.aux_get(b, *b"XA").is_some())
    {
        match dup_hash.get_mut(b.qname()) {
            None => {
                let mut m = b"error, duplicate name ".to_vec();
                m.extend_from_slice(b.qname());
                m.extend_from_slice(b" not found in hash.\n");
                cx.perr("markdup", &m);
                ret = Err(());
            }
            Some(d) => d.typ = b'O',
        }
    }
    ret
}

// ------------------------------------------------------------------ duplicate chains

/// The live read `id` of the queue, or the D4 refusal (C would follow a freed node).
fn live<'q>(cx: &mut Cx<'_, '_, '_>, q: &'q Queue, id: u64, from: &[u8]) -> Result<&'q Rq, Stop> {
    match q.get(id) {
        Some(r) => Ok(r),
        None => {
            d4_stale(cx, from);
            Err(Stop::Fail)
        }
    }
}

/// `check_chain_against_original`: Ok(0), Ok(n > 0) for a coordinate failure (the run goes
/// on), Err for a real error (after its messages).
fn check_chain_against_original(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    q: &mut Queue,
    h: &mut Hashes,
    ori: u64,
    list: &mut Vec<Check>,
    warn: &mut i64,
    stats: &mut Stats,
) -> Result<i32, Stop> {
    let ori_name = qname_of(&live(cx, q, ori, b"")?.b);
    let mut current = q.get(ori).and_then(|r| r.duplicate);
    let mut coord_fail = 0;
    let (mut t_beg, mut t_end, mut x, mut y) = (0, 0, 0, 0);
    if p.opt_dist != 0 {
        match get_coordinates(cx, p, &ori_name, warn) {
            Ok(v) => (t_beg, t_end, x, y) = v,
            Err(e) => coord_fail = e,
        }
    }
    list.clear();
    let mut ret = 0;
    let mut steps = 0usize;
    while let Some(cur) = current {
        steps += 1;
        if steps > q.nodes.len() + 1 {
            d4_loop(cx, &ori_name);
            return Err(Stop::Fail);
        }
        live(cx, q, cur, &ori_name)?;
        let mut c = Check {
            b: cur,
            score: 0,
            mate_score: 0,
            x: -1,
            y: -1,
            opt: false,
            beg: 0,
            end: 0,
            len: -1,
        };
        let node = q.get_mut(cur).ok_or(Stop::Fail)?;
        node.dup_checked = true;
        if p.tag {
            // at this stage all duplicates should have a do tag
            if let Some(s) = cx.aux_get(&node.b, *b"do") {
                match aux2z(cx, &node.b, s) {
                    Some(old) => {
                        if old != ori_name
                            && aux_update_str(cx, &mut node.b, *b"do", &ori_name) != 0
                        {
                            cx.perr("markdup", b"error, unable to update 'do' tag.\n");
                            ret = -1;
                            break;
                        }
                    }
                    None => {
                        let mut m = b"error, 'do' tag has wrong type for read ".to_vec();
                        m.extend_from_slice(node.b.qname());
                        m.extend_from_slice(b".\n");
                        cx.perr("markdup", &m);
                        ret = -1;
                        break;
                    }
                }
            }
        }
        if p.opt_dist != 0 && coord_fail == 0 {
            let current_paired = has_mate(&node.b);
            if let Some(s) = cx.aux_get(&node.b, *b"dt")
                && let Some(t) = aux2z(cx, &node.b, s)
                && t == b"SQ"
            {
                c.opt = true;
            }
            // optical_duplicate_partial: the duplicate's x and y for the chain check
            let dn = qname_of(&node.b);
            let mut is_opt = false;
            if let Ok((d_beg, d_end, dx, dy)) = get_coordinates(cx, p, &dn, warn) {
                let (o_len, d_len) = (t_end - t_beg, d_end - d_beg);
                is_opt = o_len == d_len
                    && parts_equal(&ori_name, t_beg, &dn, d_beg, o_len)
                    && close_enough(x, y, dx, dy, i64::from(p.opt_dist));
                c.x = dx;
                c.y = dy;
                c.beg = d_beg;
                c.end = d_end;
                c.len = d_end - d_beg;
            }
            if !c.opt && is_opt {
                if optical_retag(cx, p, &mut h.dup, &mut node.b, current_paired, stats).is_err() {
                    ret = -1;
                    break;
                }
                c.opt = true;
            }
            c.score = calc_score(&node.b);
            if current_paired {
                c.mate_score = get_mate_score(cx, &node.b);
                if c.mate_score == -1 {
                    cx.perr(
                        "markdup",
                        b"error, no ms score tag. Please run samtools fixmate on file first.\n",
                    );
                    ret = -1;
                    break;
                }
            }
        }
        current = node.duplicate;
        list.push(c);
    }
    if ret == 0 && coord_fail != 0 {
        ret = coord_fail;
    }
    if let Some(o) = q.get_mut(ori) {
        o.dup_checked = true;
    }
    if ret < 0 {
        return Err(Stop::Fail);
    }
    Ok(ret)
}

/// `chain_sort`: the comparison of two check entries, as C computes it (the x difference
/// is a `long` cut to `int`).
fn chain_cmp(q: &Queue, a: &Check, b: &Check) -> i32 {
    let r = a.len.wrapping_sub(b.len);
    if r != 0 {
        return r;
    }
    if a.len > 0 {
        let (an, bn) = (
            q.get(a.b).map_or(&[][..], |r| r.b.qname()),
            q.get(b.b).map_or(&[][..], |r| r.b.qname()),
        );
        let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
        for k in 0..a.len as usize {
            let (x, y) = (at(an, a.beg as usize + k), at(bn, b.beg as usize + k));
            if x != y {
                return i32::from(x) - i32::from(y);
            }
        }
    }
    long_sub(a.x, b.x) as i32
}

/// glibc `qsort` (`msort_with_tmp`: a top-down merge sort that takes from the left run
/// while `cmp(left, right) <= 0`; from knowledge of glibc `stdlib/msort.c`).
pub(crate) fn glibc_msort<T: Clone>(v: &mut [T], cmp: &mut dyn FnMut(&T, &T) -> i32) {
    let n = v.len();
    if n <= 1 {
        return;
    }
    let n1 = n / 2;
    glibc_msort(&mut v[..n1], cmp);
    glibc_msort(&mut v[n1..], cmp);
    let (mut i, mut j) = (0, n1);
    let mut out: Vec<T> = Vec::with_capacity(n);
    while i < n1 && j < n {
        if cmp(&v[i], &v[j]) <= 0 {
            out.push(v[i].clone());
            i += 1;
        } else {
            out.push(v[j].clone());
            j += 1;
        }
    }
    out.extend_from_slice(&v[i..n1]);
    out.extend_from_slice(&v[j..n]);
    v.clone_from_slice(&out);
}

/// The UCRT `qsort` of the Windows reference (`ucrt/stdlib/qsort.cpp`, Windows SDK
/// 10.0.22621): a quicksort with median-of-three, `shortsort` (selection by maximum) for
/// eight elements or fewer, and an explicit stack, step by step.
pub(crate) fn ucrt_qsort<T>(v: &mut [T], cmp: &mut dyn FnMut(&T, &T) -> i32) {
    const CUTOFF: usize = 8;
    let num = v.len();
    if num < 2 {
        return;
    }
    let shortsort = |v: &mut [T], lo: usize, mut hi: usize, cmp: &mut dyn FnMut(&T, &T) -> i32| {
        while hi > lo {
            let mut max = lo;
            for p in lo + 1..=hi {
                if cmp(&v[p], &v[max]) > 0 {
                    max = p;
                }
            }
            v.swap(max, hi);
            hi -= 1;
        }
    };
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let (mut lo, mut hi) = (0usize, num - 1);
    loop {
        let size = hi - lo + 1;
        let mut next: Option<(usize, usize)> = None;
        if size <= CUTOFF {
            shortsort(v, lo, hi, cmp);
        } else {
            let mut mid = lo + size / 2;
            if cmp(&v[lo], &v[mid]) > 0 {
                v.swap(lo, mid);
            }
            if cmp(&v[lo], &v[hi]) > 0 {
                v.swap(lo, hi);
            }
            if cmp(&v[mid], &v[hi]) > 0 {
                v.swap(mid, hi);
            }
            // indexes as signed values: `higuy` may step below `lo` (C: a pointer)
            let mut loguy = lo as isize;
            let mut higuy = hi as isize;
            let (lo_i, hi_i) = (lo as isize, hi as isize);
            loop {
                if (mid as isize) > loguy {
                    loop {
                        loguy += 1;
                        if !(loguy < mid as isize && cmp(&v[loguy as usize], &v[mid]) <= 0) {
                            break;
                        }
                    }
                }
                if (mid as isize) <= loguy {
                    loop {
                        loguy += 1;
                        if !(loguy <= hi_i && cmp(&v[loguy as usize], &v[mid]) <= 0) {
                            break;
                        }
                    }
                }
                loop {
                    higuy -= 1;
                    if !(higuy > mid as isize && cmp(&v[higuy as usize], &v[mid]) > 0) {
                        break;
                    }
                }
                if higuy < loguy {
                    break;
                }
                v.swap(loguy as usize, higuy as usize);
                if mid as isize == higuy {
                    mid = loguy as usize;
                }
            }
            higuy += 1;
            if (mid as isize) < higuy {
                loop {
                    higuy -= 1;
                    if !(higuy > mid as isize && cmp(&v[higuy as usize], &v[mid]) == 0) {
                        break;
                    }
                }
            }
            if (mid as isize) >= higuy {
                loop {
                    higuy -= 1;
                    if !(higuy > lo_i && cmp(&v[higuy as usize], &v[mid]) == 0) {
                        break;
                    }
                }
            }
            if higuy - lo_i >= hi_i - loguy {
                if lo_i < higuy {
                    stack.push((lo, higuy as usize));
                }
                if loguy < hi_i {
                    next = Some((loguy as usize, hi));
                }
            } else {
                if loguy < hi_i {
                    stack.push((loguy as usize, hi));
                }
                if lo_i < higuy {
                    next = Some((lo, higuy as usize));
                }
            }
        }
        match next.or_else(|| stack.pop()) {
            Some((l, h)) => (lo, hi) = (l, h),
            None => return,
        }
    }
}

/// `check_duplicate_chain`.
#[allow(clippy::if_not_else)] // C's order of the branches
fn check_duplicate_chain(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    q: &mut Queue,
    h: &mut Hashes,
    list: &mut [Check],
    stats: &mut Stats,
) -> Result<(), Stop> {
    {
        let qr: &Queue = q;
        let mut cmp = |a: &Check, b: &Check| chain_cmp(qr, a, b);
        if cfg!(feature = "model-win32-long") {
            ucrt_qsort(list, &mut cmp);
        } else {
            glibc_msort(list, &mut cmp);
        }
    }
    let n = list.len();
    let dist = i64::from(p.opt_dist);
    let mut curr = 0usize;
    // C: `curr < length - 1` on size_t; the list is never empty here
    while n > 0 && curr < n - 1 {
        let base = list[curr].clone();
        let base_name = q.get(base.b).map(|r| qname_of(&r.b)).unwrap_or_default();
        let mut end_name_match = curr;
        // find the end of the matching name parts
        loop {
            end_name_match += 1;
            if end_name_match >= n {
                break;
            }
            let chk = &list[end_name_match];
            let cn = q.get(chk.b).map(|r| qname_of(&r.b)).unwrap_or_default();
            if base.len != chk.len
                || (base.len > 0 && !parts_equal(&base_name, base.beg, &cn, chk.beg, base.len))
            {
                break;
            }
        }
        // reads without coordinates are never optical duplicates
        if base.len < 0 {
            curr = end_name_match;
            continue;
        }
        while curr < end_name_match {
            let mut count = curr;
            let cur_paired = q.get(list[curr].b).is_some_and(|r| has_mate(&r.b));
            loop {
                count += 1;
                if !(count < end_name_match && long_sub(list[count].x, list[curr].x) <= dist) {
                    break;
                }
                // while close enough along the x coordinate
                if list[curr].opt && list[count].opt {
                    continue;
                }
                let (cy, ky) = (list[curr].y, list[count].y);
                let ydiff = if cy > ky {
                    long_sub(cy, ky)
                } else {
                    long_sub(ky, cy)
                };
                if ydiff > dist {
                    continue;
                }
                // optical duplicates
                let (cid, kid) = (list[curr].b, list[count].b);
                let (cb, kb) = match (q.get(cid), q.get(kid)) {
                    (Some(a), Some(b)) => (&a.b, &b.b),
                    _ => return Err(Stop::Fail),
                };
                let chk_paired = has_mate(kb);
                let mut chk_dup = false;
                if cur_paired != chk_paired {
                    if !chk_paired {
                        // chk is single vs pair, this is a dup
                        chk_dup = true;
                    }
                } else {
                    let (cur_score, mut chk_score): (i64, i64);
                    if (cb.core.flag & BAM_FQCFAIL) != (kb.core.flag & BAM_FQCFAIL) {
                        if cb.core.flag & BAM_FQCFAIL != 0 {
                            (cur_score, chk_score) = (0, 1);
                        } else {
                            (cur_score, chk_score) = (1, 0);
                        }
                    } else {
                        let (mut a, mut k) = (list[curr].score, list[count].score);
                        if cur_paired {
                            // they are pairs so add mate scores
                            k = k.wrapping_add(list[count].mate_score);
                            a = a.wrapping_add(list[curr].mate_score);
                        }
                        (cur_score, chk_score) = (a, k);
                    }
                    if cur_score == chk_score {
                        if crate::cmd::bam_sort::strnum_cmp(kb.qname(), cb.qname(), false) < 0 {
                            chk_score += 1;
                        } else {
                            chk_score -= 1;
                        }
                    }
                    if cur_score > chk_score {
                        chk_dup = true;
                    }
                }
                let (target, idx, paired) = if chk_dup {
                    (kid, count, chk_paired)
                } else {
                    (cid, curr, cur_paired)
                };
                if !list[idx].opt {
                    let node = q.get_mut(target).ok_or(Stop::Fail)?;
                    if optical_retag(cx, p, &mut h.dup, &mut node.b, paired, stats).is_err() {
                        return Err(Stop::Fail);
                    }
                    list[idx].opt = true;
                }
            }
            curr += 1;
        }
    }
    Ok(())
}

/// `find_duplicate_chains`.
fn find_duplicate_chains(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    q: &mut Queue,
    h: &mut Hashes,
    start: u64,
    list: &mut Vec<Check>,
    warn: &mut i64,
    stat_array: &mut [Stats],
) -> Result<(), Stop> {
    let mut root = start;
    let from = q.get(start).map(|r| qname_of(&r.b)).unwrap_or_default();
    let mut steps = 0usize;
    loop {
        let r = live(cx, q, root, &from)?;
        let Some(o) = r.original else { break };
        steps += 1;
        if steps > q.nodes.len() + 1 {
            d4_loop(cx, &from);
            return Err(Stop::Fail);
        }
        root = o;
    }
    let rg = q.get(root).map_or(0, |r| r.read_group) as usize;
    let mut stats = stat_array[rg];
    let r = check_chain_against_original(cx, p, q, h, root, list, warn, &mut stats);
    let r = match r {
        Err(e) => Err(e),
        Ok(0) => {
            if p.opt_dist != 0 {
                check_duplicate_chain(cx, p, q, h, list, &mut stats)
            } else {
                Ok(())
            }
        }
        // a coordinate decoding error: the run goes on
        Ok(_) => Ok(()),
    };
    stat_array[rg] = stats;
    r
}

// ------------------------------------------------------------------ the temporary file

/// `tmp_file_t`: the records of `-S` between the two passes.
struct TmpFile {
    fp: std::fs::File,
    group: Vec<u8>,
    entries: usize,
    /// read side: the records of the group read last, and where the next one starts
    rgroup: Vec<u8>,
    rpos: usize,
}

const TMP_SAM_GROUP_SIZE: usize = 100;

impl TmpFile {
    /// `tmp_file_open_write(tmp, prefix, 1)`: `Err` after its message.
    fn open_write(cx: &mut Cx<'_, '_, '_>, prefix: &str) -> Result<TmpFile, ()> {
        let max_count = 100_000u32;
        let mut count = 1u32;
        while count < max_count {
            let name = format!("{prefix}.{count}");
            let mut o = std::fs::OpenOptions::new();
            o.read(true).write(true).create_new(true);
            #[cfg(windows)]
            {
                use std::os::windows::fs::OpenOptionsExt;
                // O_TEMPORARY: FILE_FLAG_DELETE_ON_CLOSE
                o.custom_flags(0x0400_0000);
            }
            match o.open(&name) {
                Ok(fp) => {
                    // should auto delete when closed on linux
                    #[cfg(not(windows))]
                    let _ = std::fs::remove_file(&name);
                    return Ok(TmpFile {
                        fp,
                        group: Vec::new(),
                        entries: 0,
                        rgroup: Vec::new(),
                        rpos: 0,
                    });
                }
                Err(e) => {
                    let en = Errno::from_io(&e);
                    cx.errno = Some(en);
                    if en != Errno::Exist {
                        cx.eprint(
                            format!("[tmp_file] Error: unable to create tmp file {name}.\n")
                                .as_bytes(),
                        );
                        return Err(());
                    }
                    count += 1;
                }
            }
        }
        cx.eprint(b"[tmp_file] Error: unable to create unique temp file.\n");
        Err(())
    }

    /// `tmp_file_write`.
    fn write(&mut self, cx: &mut Cx<'_, '_, '_>, b: &Bam1) -> Result<(), ()> {
        let c = &b.core;
        let g = &mut self.group;
        g.extend_from_slice(&c.pos.to_le_bytes());
        g.extend_from_slice(&c.tid.to_le_bytes());
        g.extend_from_slice(&c.bin.to_le_bytes());
        g.push(c.qual);
        g.push(c.l_extranul);
        g.extend_from_slice(&c.flag.to_le_bytes());
        g.extend_from_slice(&c.l_qname.to_le_bytes());
        g.extend_from_slice(&c.n_cigar.to_le_bytes());
        g.extend_from_slice(&c.l_qseq.to_le_bytes());
        g.extend_from_slice(&c.mtid.to_le_bytes());
        g.extend_from_slice(&c.mpos.to_le_bytes());
        g.extend_from_slice(&c.isize.to_le_bytes());
        g.extend_from_slice(&(b.data.len() as u64).to_le_bytes());
        g.extend_from_slice(&b.data);
        self.entries += 1;
        if self.entries == TMP_SAM_GROUP_SIZE {
            self.write_to_file(cx)?;
        }
        Ok(())
    }

    /// `tmp_file_write_to_file`: the group, compressed, after its size.
    fn write_to_file(&mut self, cx: &mut Cx<'_, '_, '_>) -> Result<(), ()> {
        use flate2::{Compress, Compression, FlushCompress};
        let mut z = Compress::new(Compression::new(1), false);
        let mut out = Vec::with_capacity(self.group.len() / 2 + 64);
        loop {
            let before = z.total_in() as usize;
            let r = z.compress_vec(&self.group[before..], &mut out, FlushCompress::Finish);
            match r {
                Ok(flate2::Status::StreamEnd) => break,
                Ok(_) => out.reserve(out.capacity().max(4096)),
                Err(_) => {
                    cx.eprint(b"[tmp_file] Error: compression failed.\n");
                    return Err(());
                }
            }
        }
        let mut rec = (out.len() as u64).to_le_bytes().to_vec();
        rec.extend_from_slice(&(self.group.len() as u64).to_le_bytes());
        if let Err(e) = self.fp.write_all(&rec) {
            cx.errno = Some(Errno::from_io(&e));
            cx.eprint(b"[tmp_file] Error: tmp file write size failed.\n");
            return Err(());
        }
        if let Err(e) = self.fp.write_all(&out) {
            cx.errno = Some(Errno::from_io(&e));
            cx.eprint(b"[tmp_file] Error: tmp file write data failed.\n");
            return Err(());
        }
        self.group.clear();
        self.entries = 0;
        Ok(())
    }

    /// `tmp_file_end_write`.
    fn end_write(&mut self, cx: &mut Cx<'_, '_, '_>) -> Result<(), ()> {
        if self.entries > 0 {
            self.write_to_file(cx)?;
        }
        if let Err(e) = self.fp.write_all(&0u64.to_le_bytes()) {
            cx.errno = Some(Errno::from_io(&e));
            cx.eprint(b"[tmp_file] Error: tmp file write terminator failed.\n");
            return Err(());
        }
        let _ = self.fp.flush();
        Ok(())
    }

    /// `tmp_file_begin_read`.
    fn begin_read(&mut self) -> Result<(), ()> {
        use std::io::Seek;
        self.fp.seek(std::io::SeekFrom::Start(0)).map_err(|_| ())?;
        self.rgroup.clear();
        self.rpos = 0;
        Ok(())
    }

    /// `tmp_file_read`: `Ok(None)` at the end.
    fn read(&mut self, cx: &mut Cx<'_, '_, '_>) -> Result<Option<Bam1>, ()> {
        use std::io::Read;
        if self.rpos >= self.rgroup.len() {
            let mut sz = [0u8; 8];
            if self.fp.read_exact(&mut sz).is_err() {
                return Ok(None);
            }
            let comp = u64::from_le_bytes(sz) as usize;
            if comp == 0 {
                return Ok(None);
            }
            if self.fp.read_exact(&mut sz).is_err() {
                cx.eprint(b"[tmp_file] Error: error reading compressed data.\n");
                return Err(());
            }
            let raw = u64::from_le_bytes(sz) as usize;
            let mut buf = vec![0u8; comp];
            if self.fp.read_exact(&mut buf).is_err() {
                cx.eprint(b"[tmp_file] Error: error reading compressed data.\n");
                return Err(());
            }
            let mut d = flate2::Decompress::new(false);
            let mut out = Vec::with_capacity(raw);
            match d.decompress_vec(&buf, &mut out, flate2::FlushDecompress::Finish) {
                Ok(_) if out.len() == raw => {}
                _ => {
                    cx.eprint(b"[tmp_file] Error: decompression failed.\n");
                    return Err(());
                }
            }
            self.rgroup = out;
            self.rpos = 0;
        }
        let g = &self.rgroup;
        let mut i = self.rpos;
        let mut take = |n: usize| -> Option<&[u8]> {
            let s = g.get(i..i + n)?;
            i += n;
            Some(s)
        };
        let mut b = Bam1::default();
        let mut ok = || -> Option<()> {
            let c = &mut b.core;
            c.pos = i64::from_le_bytes(take(8)?.try_into().ok()?);
            c.tid = i32::from_le_bytes(take(4)?.try_into().ok()?);
            c.bin = u16::from_le_bytes(take(2)?.try_into().ok()?);
            c.qual = take(1)?[0];
            c.l_extranul = take(1)?[0];
            c.flag = u16::from_le_bytes(take(2)?.try_into().ok()?);
            c.l_qname = u16::from_le_bytes(take(2)?.try_into().ok()?);
            c.n_cigar = u32::from_le_bytes(take(4)?.try_into().ok()?);
            c.l_qseq = i32::from_le_bytes(take(4)?.try_into().ok()?);
            c.mtid = i32::from_le_bytes(take(4)?.try_into().ok()?);
            c.mpos = i64::from_le_bytes(take(8)?.try_into().ok()?);
            c.isize = i64::from_le_bytes(take(8)?.try_into().ok()?);
            let n = u64::from_le_bytes(take(8)?.try_into().ok()?) as usize;
            b.data = take(n)?.to_vec();
            Some(())
        };
        if ok().is_none() {
            cx.eprint(b"[tmp_file] Error: wrong size of data returned.\n");
            return Err(());
        }
        self.rpos = i;
        Ok(Some(b))
    }
}

// ------------------------------------------------------------------ the run

/// `test_for_duplication`.
#[allow(clippy::too_many_lines, clippy::if_not_else)] // C's order of the branches
fn test_for_duplication(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    q: &mut Queue,
    h: &mut Hashes,
    id: u64,
    stats: &mut Stats,
    w: &mut Warnings,
) -> Result<(), Stop> {
    let (rg, paired) = {
        let r = q.get(id).ok_or(Stop::Fail)?;
        (r.read_group, has_mate(&r.b))
    };
    if paired {
        let pair_key = {
            let r = q.get(id).ok_or(Stop::Fail)?;
            make_pair_key(cx, p, &r.b, rg, &mut w.bc)
        };
        let Some(pair_key) = pair_key else {
            cx.perr("markdup", b"error, unable to assign pair hash key.\n");
            return Err(Stop::Fail);
        };
        let single_key = {
            let r = q.get(id).ok_or(Stop::Fail)?;
            make_single_key(cx, p, &r.b, rg, &mut w.bc)
        };
        stats.pair += 1;
        q.get_mut(id).ok_or(Stop::Fail)?.pos = single_key.this_coord; // cigar/orientation modified pos
        // put in singles hash for checking against non paired reads
        match h.single.get(&single_key).copied() {
            None => {
                h.single.insert(single_key, id);
                q.get_mut(id).ok_or(Stop::Fail)?.single_key = Some(single_key);
            }
            Some(holder) => {
                let hb_mate = has_mate(&live(cx, q, holder, b"")?.b);
                if !hb_mate {
                    // singleton will always be marked duplicate even if scores more than one
                    // read of the pair
                    if p.check_chain {
                        q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(holder);
                        q.get_mut(holder).ok_or(Stop::Fail)?.original = Some(id);
                    }
                    h.single.insert(single_key, id);
                    let ori_name = {
                        let r = q.get_mut(id).ok_or(Stop::Fail)?;
                        r.dc = r.dc.wrapping_add(1);
                        qname_of(&r.b)
                    };
                    let mut dup = std::mem::take(&mut q.get_mut(holder).ok_or(Stop::Fail)?.b);
                    let r = mark_duplicates(
                        cx,
                        p,
                        &mut h.dup,
                        &ori_name,
                        &mut dup,
                        rg,
                        &mut stats.single_optical,
                        &mut w.opt,
                    );
                    q.get_mut(holder).ok_or(Stop::Fail)?.b = dup;
                    r?;
                    stats.single_dup += 1;
                }
            }
        }
        // now do the pair
        match h.pair.get(&pair_key).copied() {
            None => {
                h.pair.insert(pair_key, id);
                q.get_mut(id).ok_or(Stop::Fail)?.pair_key = Some(pair_key);
            }
            Some(holder) => {
                live(cx, q, holder, b"")?;
                let (old_score, new_score);
                let (hq, nq) = (
                    q.get(holder).ok_or(Stop::Fail)?.b.core.flag & BAM_FQCFAIL,
                    q.get(id).ok_or(Stop::Fail)?.b.core.flag & BAM_FQCFAIL,
                );
                if hq != nq {
                    if hq != 0 {
                        (old_score, new_score) = (0i64, 1i64);
                    } else {
                        (old_score, new_score) = (1, 0);
                    }
                } else {
                    let hb = q.get(holder).ok_or(Stop::Fail)?.b.clone();
                    // int mate_tmp
                    let mate_tmp = get_mate_score(cx, &hb) as i32;
                    if mate_tmp == -1 {
                        cx.perr(
                            "markdup",
                            b"error, no ms score tag. Please run samtools fixmate on file first.\n",
                        );
                        return Err(Stop::Fail);
                    }
                    old_score = calc_score(&hb).wrapping_add(i64::from(mate_tmp));
                    let nb = q.get(id).ok_or(Stop::Fail)?.b.clone();
                    let mate_tmp = get_mate_score(cx, &nb) as i32;
                    if mate_tmp == -1 {
                        cx.perr(
                            "markdup",
                            b"error, no ms score tag. Please run samtools fixmate on file first.\n",
                        );
                        return Err(Stop::Fail);
                    }
                    new_score = calc_score(&nb).wrapping_add(i64::from(mate_tmp));
                }
                // choose the highest score as the original and add it to the pair hash,
                // mark the other as duplicate
                let mut tie_add = 0i64;
                if new_score == old_score {
                    let (nn, hn) = (
                        qname_of(&q.get(id).ok_or(Stop::Fail)?.b),
                        qname_of(&q.get(holder).ok_or(Stop::Fail)?.b),
                    );
                    tie_add = if crate::cmd::bam_sort::strnum_cmp(&nn, &hn, false) < 0 {
                        1
                    } else {
                        -1
                    };
                }
                let (winner, dup_id);
                if new_score.wrapping_add(tie_add) > old_score {
                    // swap reads
                    let hdc = q.get(holder).ok_or(Stop::Fail)?.dc;
                    let n = q.get_mut(id).ok_or(Stop::Fail)?;
                    n.dc = n.dc.wrapping_add(hdc);
                    if p.check_chain {
                        match q.get(id).ok_or(Stop::Fail)?.duplicate {
                            Some(first) => {
                                let last = chain_end(cx, q, first)?;
                                q.get_mut(last).ok_or(Stop::Fail)?.duplicate = Some(holder);
                            }
                            None => q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(holder),
                        }
                        q.get_mut(holder).ok_or(Stop::Fail)?.original = Some(id);
                    }
                    h.pair.insert(pair_key, id);
                    (winner, dup_id) = (id, holder);
                } else {
                    if p.check_chain {
                        if let Some(hd) = q.get(holder).ok_or(Stop::Fail)?.duplicate {
                            if let Some(nd) = q.get(id).ok_or(Stop::Fail)?.duplicate {
                                let last = chain_end(cx, q, hd)?;
                                q.get_mut(last).ok_or(Stop::Fail)?.duplicate = Some(nd);
                            }
                            q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(hd);
                        }
                        q.get_mut(holder).ok_or(Stop::Fail)?.duplicate = Some(id);
                        q.get_mut(id).ok_or(Stop::Fail)?.original = Some(holder);
                    }
                    let hn = q.get_mut(holder).ok_or(Stop::Fail)?;
                    hn.dc = hn.dc.wrapping_add(1);
                    (winner, dup_id) = (holder, id);
                }
                let ori_name = qname_of(&q.get(winner).ok_or(Stop::Fail)?.b);
                let mut dup = std::mem::take(&mut q.get_mut(dup_id).ok_or(Stop::Fail)?.b);
                let r = mark_duplicates(
                    cx,
                    p,
                    &mut h.dup,
                    &ori_name,
                    &mut dup,
                    rg,
                    &mut stats.optical,
                    &mut w.opt,
                );
                q.get_mut(dup_id).ok_or(Stop::Fail)?.b = dup;
                r?;
                stats.duplicate += 1;
            }
        }
    } else {
        // do the single (or effectively single) reads
        let single_key = {
            let r = q.get(id).ok_or(Stop::Fail)?;
            make_single_key(cx, p, &r.b, rg, &mut w.bc)
        };
        stats.single += 1;
        q.get_mut(id).ok_or(Stop::Fail)?.pos = single_key.this_coord;
        match h.single.get(&single_key).copied() {
            None => {
                h.single.insert(single_key, id);
                q.get_mut(id).ok_or(Stop::Fail)?.single_key = Some(single_key);
            }
            Some(holder) => {
                let hb_mate = has_mate(&live(cx, q, holder, b"")?.b);
                let (winner, dup_id);
                if hb_mate {
                    // if matched against one of a pair just mark as duplicate
                    if p.check_chain {
                        if let Some(hd) = q.get(holder).ok_or(Stop::Fail)?.duplicate {
                            q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(hd);
                        }
                        q.get_mut(holder).ok_or(Stop::Fail)?.duplicate = Some(id);
                        q.get_mut(id).ok_or(Stop::Fail)?.original = Some(holder);
                    }
                    let hn = q.get_mut(holder).ok_or(Stop::Fail)?;
                    hn.dc = hn.dc.wrapping_add(1);
                    (winner, dup_id) = (holder, id);
                } else {
                    let old_score = calc_score(&q.get(holder).ok_or(Stop::Fail)?.b);
                    let new_score = calc_score(&q.get(id).ok_or(Stop::Fail)?.b);
                    // choose the highest score as the original, add it to the single hash
                    // and mark the other as duplicate
                    if new_score > old_score {
                        let hdc = q.get(holder).ok_or(Stop::Fail)?.dc;
                        let n = q.get_mut(id).ok_or(Stop::Fail)?;
                        n.dc = n.dc.wrapping_add(hdc);
                        if p.check_chain {
                            q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(holder);
                            q.get_mut(holder).ok_or(Stop::Fail)?.original = Some(id);
                        }
                        h.single.insert(single_key, id);
                        (winner, dup_id) = (id, holder);
                    } else {
                        if p.check_chain {
                            if let Some(hd) = q.get(holder).ok_or(Stop::Fail)?.duplicate {
                                q.get_mut(id).ok_or(Stop::Fail)?.duplicate = Some(hd);
                            }
                            q.get_mut(holder).ok_or(Stop::Fail)?.duplicate = Some(id);
                            q.get_mut(id).ok_or(Stop::Fail)?.original = Some(holder);
                        }
                        let hn = q.get_mut(holder).ok_or(Stop::Fail)?;
                        hn.dc = hn.dc.wrapping_add(1);
                        (winner, dup_id) = (holder, id);
                    }
                }
                let ori_name = qname_of(&q.get(winner).ok_or(Stop::Fail)?.b);
                let mut dup = std::mem::take(&mut q.get_mut(dup_id).ok_or(Stop::Fail)?.b);
                let r = mark_duplicates(
                    cx,
                    p,
                    &mut h.dup,
                    &ori_name,
                    &mut dup,
                    rg,
                    &mut stats.single_optical,
                    &mut w.opt,
                );
                q.get_mut(dup_id).ok_or(Stop::Fail)?.b = dup;
                r?;
                stats.single_dup += 1;
            }
        }
    }
    Ok(())
}

/// The last read of a chain of duplicates from `first` (`while (current->duplicate)`).
fn chain_end(cx: &mut Cx<'_, '_, '_>, q: &Queue, first: u64) -> Result<u64, Stop> {
    let mut cur = first;
    let mut steps = 0usize;
    loop {
        let r = live(cx, q, cur, b"")?;
        let Some(n) = r.duplicate else {
            return Ok(cur);
        };
        steps += 1;
        if steps > q.nodes.len() + 1 {
            let from = qname_of(&r.b);
            d4_loop(cx, &from);
            return Err(Stop::Fail);
        }
        cur = n;
    }
}

/// Where the records go: the output, or the temporary file of `-S`.
struct Sinks<'o, 'w> {
    out: &'o mut SamOut<'w>,
    temp: Option<TmpFile>,
}

/// `write_single_read`.
fn write_single_read(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    header: &SamHdr,
    s: &mut Sinks<'_, '_>,
    r: &mut Rq,
    stat_array: &mut [Stats],
) -> Result<(), Stop> {
    if p.dc && r.b.core.flag & BAM_FDUP == 0 {
        let _ = crate::cmd::bam_mate::aux_update_int(cx, &mut r.b, *b"dc", i64::from(r.dc));
    }
    if p.move_umi && move_umi_to_tag(cx, p, &mut r.b) < 0 {
        return Err(Stop::Fail);
    }
    if let Some(t) = s.temp.as_mut() {
        if t.write(cx, &r.b).is_err() {
            cx.perr(
                "markdup",
                b"error, writing temp output failed on final write.\n",
            );
            return Err(Stop::Fail);
        }
    } else if let Err(e) = s.out.write1(header, &r.b, &mut cx.log) {
        if let Some(e) = e {
            cx.errno = Some(e);
        }
        cx.perr("markdup", b"error, writing output failed on final write.\n");
        return Err(Stop::Fail);
    }
    stat_array[r.read_group as usize].writing += 1;
    Ok(())
}

/// `write_out_of_scope_reads` (`end`: `write_out_end_of_list`, every read).
#[allow(clippy::too_many_arguments)]
fn write_out_reads(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    header: &SamHdr,
    s: &mut Sinks<'_, '_>,
    prev: Option<(i32, i64)>,
    q: &mut Queue,
    h: &mut Hashes,
    list: &mut Vec<Check>,
    stat_array: &mut [Stats],
    w: &mut Warnings,
) -> Result<(), Stop> {
    while let Some(&id) = q.order.front() {
        let r = q.get(id).ok_or(Stop::Fail)?;
        // keep a moving window of reads based on coordinates and max read length; any
        // unaligned reads should just be written as they cannot be matched as duplicates
        if let Some((prev_tid, prev_coord)) = prev
            && r.pos.wrapping_add(i64::from(p.max_length)) > prev_coord
            && r.b.core.tid == prev_tid
            && (prev_tid != -1 || prev_coord != -1)
        {
            break;
        }
        if p.check_chain && !r.dup_checked && (r.original.is_some() || r.duplicate.is_some()) {
            let mut wo = w.opt;
            let res = find_duplicate_chains(cx, p, q, h, id, list, &mut wo, stat_array);
            w.opt = wo;
            if res.is_err() {
                cx.perr("markdup", b"error, duplicate checking failed.\n");
                return Err(Stop::Fail);
            }
        }
        q.order.pop_front();
        let mut r = q.nodes.remove(id).ok_or(Stop::Fail)?;
        if !p.remove_dups || r.b.core.flag & BAM_FDUP == 0 {
            // C writes before it removes the read from the hashes; nothing in between
            // looks at them
            if let Err(e) = write_single_read(cx, p, header, s, &mut r, stat_array) {
                q.nodes.insert(id, r);
                q.order.push_front(id);
                return Err(e);
            }
        }
        // remove from hash
        if let Some(k) = r.pair_key {
            h.pair.remove(&k);
        }
        if let Some(k) = r.single_key {
            h.single.remove(&k);
        }
    }
    Ok(())
}

/// `write_everything_with_supplementary_reads`.
fn write_with_supplementary(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    header: &SamHdr,
    s: &mut Sinks<'_, '_>,
    h: &Hashes,
    stat_array: &mut [Stats],
) -> Result<(), Stop> {
    let Some(mut t) = s.temp.take() else {
        return Ok(());
    };
    let r = (|| -> Result<(), Stop> {
        if t.end_write(cx).is_err() {
            cx.perr("markdup", b"error, unable to end tmp writing.\n");
            return Err(Stop::Fail);
        }
        if t.begin_read().is_err() {
            return Err(Stop::Fail);
        }
        loop {
            let mut b = match t.read(cx) {
                Ok(Some(b)) => b,
                Ok(None) => break,
                Err(()) => {
                    cx.perr("markdup", b"error, failed to read tmp file.\n");
                    return Err(Stop::Fail);
                }
            };
            let f = b.core.flag;
            if f & (BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FSECONDARY) != 0
                && let Some(d) = h.dup.get(b.qname())
            {
                b.core.flag |= BAM_FDUP;
                stat_array[d.read_group as usize].np_duplicate += 1;
                if p.tag
                    && let Some(n) = &d.name
                    && aux_update_str(cx, &mut b, *b"do", n) != 0
                {
                    cx.perr(
                        "markdup",
                        b"error, unable to append supplementary 'do' tag.\n",
                    );
                    return Err(Stop::Fail);
                }
                if p.opt_dist != 0 {
                    if d.typ != 0 {
                        let _ = aux_update_str(cx, &mut b, *b"dt", b"SQ");
                        stat_array[d.read_group as usize].np_opt_duplicate += 1;
                    } else {
                        let _ = aux_update_str(cx, &mut b, *b"dt", b"LB");
                    }
                }
            }
            if !p.remove_dups || b.core.flag & BAM_FDUP == 0 {
                if p.dc && b.core.flag & BAM_FDUP != 0 {
                    aux_del_tag(cx, &mut b, *b"dc");
                }
                if let Err(e) = s.out.write1(header, &b, &mut cx.log) {
                    if let Some(e) = e {
                        cx.errno = Some(e);
                    }
                    cx.perr("markdup", b"error, writing final output failed.\n");
                    return Err(Stop::Fail);
                }
            }
        }
        Ok(())
    })();
    // tmp_file_destroy (on failure C leaves it to the process's end; the file goes with
    // its handle either way)
    drop(t);
    r
}

/// `estimate_library_size`, as C's `unsigned long`. `(m + M) / 2` is C's arithmetic
/// (not `f64::midpoint`, which is the same here but is not what C computes).
#[allow(clippy::manual_midpoint)]
fn estimate_library_size(
    cx: &mut Cx<'_, '_, '_>,
    paired_reads: i64,
    paired_duplicate_reads: i64,
    optical: i64,
) -> u64 {
    let ul = |v: i64| -> u64 {
        if cfg!(feature = "model-win32-long") {
            u64::from(v as u32)
        } else {
            v as u64
        }
    };
    let (pr, pd, op) = (ul(paired_reads), ul(paired_duplicate_reads), ul(optical));
    let wrap = |v: u64| -> u64 {
        if cfg!(feature = "model-win32-long") {
            v & 0xffff_ffff
        } else {
            v
        }
    };
    let non_optical_pairs = wrap(pr.wrapping_sub(op)) / 2;
    let unique_pairs = wrap(pr.wrapping_sub(pd)) / 2;
    let duplicate_pairs = wrap(pd.wrapping_sub(op)) / 2;
    if non_optical_pairs != 0
        && duplicate_pairs != 0
        && unique_pairs != 0
        && non_optical_pairs > duplicate_pairs
    {
        #[allow(clippy::cast_precision_loss)]
        let (u, n) = (unique_pairs as f64, non_optical_pairs as f64);
        let f = |x: f64| u / x - 1.0 + (-n / x).exp();
        let mut m = 1.0f64;
        let mut big_m = 100.0f64;
        if f(m * u) < 0.0 {
            cx.perr(
                "markdup",
                b"warning, unable to calculate estimated library size.\n",
            );
            return 0;
        }
        while f(big_m * u) > 0.0 {
            big_m *= 10.0;
        }
        for _ in 0..40 {
            let r = (m + big_m) / 2.0;
            let v = f(r * u);
            if v > 0.0 {
                m = r;
            } else if v < 0.0 {
                big_m = r;
            } else {
                break;
            }
        }
        let est = u * (m + big_m) / 2.0;
        if cfg!(feature = "model-win32-long") {
            // a double to a 32-bit unsigned long on x86-64: cvttsd2si into 64 bits, the low
            // half kept (from knowledge of the compiler's code; C leaves it undefined past
            // ULONG_MAX)
            u64::from((est as i64) as u32)
        } else {
            est as u64
        }
    } else {
        let sl = |v: u64| -> i64 {
            if cfg!(feature = "model-win32-long") {
                i64::from(v as u32 as i32)
            } else {
                v as i64
            }
        };
        cx.perr(
            "markdup",
            format!(
                "warning, unable to calculate estimated library size. Read pairs {} should be \
greater than duplicate pairs {}, which should both be non zero.\n",
                sl(non_optical_pairs),
                sl(duplicate_pairs)
            )
            .as_bytes(),
        );
        0
    }
}

/// `%ld` of an `unsigned long` estimate.
fn els_text(v: u64) -> String {
    if cfg!(feature = "model-win32-long") {
        (v as u32 as i32).to_string()
    } else {
        (v as i64).to_string()
    }
}

/// `%ld` of a `long`.
fn ld(v: i64) -> String {
    long_wrap(v).to_string()
}

fn write_stats(
    cx: &mut Cx<'_, '_, '_>,
    out: &mut Vec<u8>,
    title: &[u8],
    title_con: &[u8],
    s: &Stats,
) {
    let els = estimate_library_size(cx, s.pair, s.duplicate, s.optical);
    out.extend_from_slice(title);
    out.extend_from_slice(title_con);
    out.push(b'\n');
    let lines: [(&str, String); 15] = [
        ("READ", ld(s.reading)),
        ("WRITTEN", ld(s.writing)),
        ("EXCLUDED", ld(s.excluded)),
        ("EXAMINED", ld(s.examined)),
        ("PAIRED", ld(s.pair)),
        ("SINGLE", ld(s.single)),
        ("DUPLICATE PAIR", ld(s.duplicate)),
        ("DUPLICATE SINGLE", ld(s.single_dup)),
        ("DUPLICATE PAIR OPTICAL", ld(s.optical)),
        ("DUPLICATE SINGLE OPTICAL", ld(s.single_optical)),
        ("DUPLICATE NON PRIMARY", ld(s.np_duplicate)),
        ("DUPLICATE NON PRIMARY OPTICAL", ld(s.np_opt_duplicate)),
        (
            "DUPLICATE PRIMARY TOTAL",
            ld(s.single_dup.wrapping_add(s.duplicate)),
        ),
        (
            "DUPLICATE TOTAL",
            ld(s.single_dup
                .wrapping_add(s.duplicate)
                .wrapping_add(s.np_duplicate)),
        ),
        ("ESTIMATED_LIBRARY_SIZE", els_text(els)),
    ];
    for (k, v) in lines {
        out.extend_from_slice(format!("{k}: {v}\n").as_bytes());
    }
}

fn write_json_stats(
    cx: &mut Cx<'_, '_, '_>,
    out: &mut Vec<u8>,
    offset: &str,
    group_name: Option<&[u8]>,
    s: &Stats,
    end: &str,
) {
    let els = estimate_library_size(cx, s.pair, s.duplicate, s.optical);
    if let Some(g) = group_name {
        out.extend_from_slice(format!("{offset}\"READ GROUP\": \"").as_bytes());
        out.extend_from_slice(g);
        out.extend_from_slice(b"\",\n");
    }
    let lines: [(&str, String); 15] = [
        ("READ", ld(s.reading)),
        ("WRITTEN", ld(s.writing)),
        ("EXCLUDED", ld(s.excluded)),
        ("EXAMINED", ld(s.examined)),
        ("PAIRED", ld(s.pair)),
        ("SINGLE", ld(s.single)),
        ("DUPLICATE PAIR", ld(s.duplicate)),
        ("DUPLICATE SINGLE", ld(s.single_dup)),
        ("DUPLICATE PAIR OPTICAL", ld(s.optical)),
        ("DUPLICATE SINGLE OPTICAL", ld(s.single_optical)),
        ("DUPLICATE NON PRIMARY", ld(s.np_duplicate)),
        ("DUPLICATE NON PRIMARY OPTICAL", ld(s.np_opt_duplicate)),
        (
            "DUPLICATE PRIMARY TOTAL",
            ld(s.single_dup.wrapping_add(s.duplicate)),
        ),
        (
            "DUPLICATE TOTAL",
            ld(s.single_dup
                .wrapping_add(s.duplicate)
                .wrapping_add(s.np_duplicate)),
        ),
        ("ESTIMATED_LIBRARY_SIZE", els_text(els)),
    ];
    for (i, (k, v)) in lines.iter().enumerate() {
        out.extend_from_slice(format!("{offset}\"{k}\": {v}").as_bytes());
        if i + 1 < lines.len() {
            out.extend_from_slice(b",\n");
        }
    }
    out.extend_from_slice(end.as_bytes());
}

/// `sam_hdr_line_name(header, "RG", i)` as `%s` prints it (`(null)` for none).
fn rg_name(cx: &mut Cx<'_, '_, '_>, header: &mut SamHdr, i: usize) -> Vec<u8> {
    match header.line_name(b"RG", i, &mut cx.log) {
        Ok(Some(n)) => n,
        _ => b"(null)".to_vec(),
    }
}

/// `do_stats`: false when the named statistics file could not be written whole (C looks at no
/// result there, ledger D17; a file that does not open is its warning only).
fn do_stats(
    cx: &mut Cx<'_, '_, '_>,
    p: &Param,
    header: &mut SamHdr,
    stat_array: &[Stats],
    num_groups: usize,
) -> bool {
    let mut lost: Option<Errno> = None;
    let mut file: Option<std::fs::File> = None;
    if let Some(f) = &p.stats_file {
        match std::fs::File::create(f) {
            Ok(fp) => file = Some(fp),
            Err(e) => {
                cx.errno = Some(Errno::from_io(&e));
                cx.perr(
                    "markdup",
                    format!("warning, cannot write stats to {f}.\n").as_bytes(),
                );
            }
        }
    }
    let mut total = stat_array[0];
    if p.read_groups {
        for s in &stat_array[1..=num_groups] {
            total.reading = total.reading.wrapping_add(s.reading);
            total.writing = total.writing.wrapping_add(s.writing);
            total.excluded = total.excluded.wrapping_add(s.excluded);
            total.duplicate = total.duplicate.wrapping_add(s.duplicate);
            total.single = total.single.wrapping_add(s.single);
            total.pair = total.pair.wrapping_add(s.pair);
            total.single_dup = total.single_dup.wrapping_add(s.single_dup);
            total.examined = total.examined.wrapping_add(s.examined);
            total.optical = total.optical.wrapping_add(s.optical);
            total.single_optical = total.single_optical.wrapping_add(s.single_optical);
            total.np_duplicate = total.np_duplicate.wrapping_add(s.np_duplicate);
            total.np_opt_duplicate = total.np_opt_duplicate.wrapping_add(s.np_opt_duplicate);
        }
    }
    // the statistics go out piece by piece as C prints them: the warnings of
    // estimate_library_size come between (on stderr, also when the statistics go to a file)
    let mut emit =
        |cx: &mut Cx<'_, '_, '_>, file: &mut Option<std::fs::File>, buf: &mut Vec<u8>| {
            match file {
                Some(f) => {
                    if let Err(e) = f.write_all(buf) {
                        lost.get_or_insert(Errno::from_io(&e));
                    }
                }
                None => cx.eprint(buf),
            }
            buf.clear();
        };
    let mut buf = Vec::new();
    if p.json {
        buf.extend_from_slice(b"{\n");
        buf.extend_from_slice(b"    \"COMMAND\": \"");
        buf.extend_from_slice(p.arg_list.as_bytes());
        buf.extend_from_slice(b"\",\n");
        emit(cx, &mut file, &mut buf);
        let end = if p.read_groups { ",\n" } else { "\n" };
        write_json_stats(cx, &mut buf, "    ", None, &total, end);
        emit(cx, &mut file, &mut buf);
        if p.read_groups {
            buf.extend_from_slice(b"    \"READ GROUPS\": [\n");
            if stat_array[0].reading != 0 {
                buf.extend_from_slice(b"        {\n");
                emit(cx, &mut file, &mut buf);
                write_json_stats(
                    cx,
                    &mut buf,
                    "            ",
                    Some(b"ungrouped"),
                    &stat_array[0],
                    "\n",
                );
                buf.extend_from_slice(b"        },\n");
                emit(cx, &mut file, &mut buf);
            }
            for i in 0..num_groups {
                buf.extend_from_slice(b"        {\n");
                emit(cx, &mut file, &mut buf);
                let name = rg_name(cx, header, i);
                write_json_stats(
                    cx,
                    &mut buf,
                    "            ",
                    Some(&name),
                    &stat_array[i + 1],
                    "\n",
                );
                if i + 1 < num_groups {
                    buf.extend_from_slice(b"        },\n");
                } else {
                    buf.extend_from_slice(b"        }\n");
                }
                emit(cx, &mut file, &mut buf);
            }
            buf.extend_from_slice(b"    ]\n");
        }
        buf.extend_from_slice(b"}\n");
        emit(cx, &mut file, &mut buf);
    } else {
        write_stats(cx, &mut buf, b"COMMAND: ", p.arg_list.as_bytes(), &total);
        buf.push(b'\n');
        emit(cx, &mut file, &mut buf);
        if p.read_groups {
            if stat_array[0].reading != 0 {
                write_stats(cx, &mut buf, b"READ GROUP: ", b"ungrouped", &stat_array[0]);
                buf.push(b'\n');
                emit(cx, &mut file, &mut buf);
            }
            for i in 0..num_groups {
                let name = rg_name(cx, header, i);
                write_stats(cx, &mut buf, b"READ GROUP: ", &name, &stat_array[i + 1]);
                buf.push(b'\n');
                emit(cx, &mut file, &mut buf);
            }
        }
    }
    if lost.is_some() {
        cx.perr_errno(
            "markdup",
            format!(
                "error, writing stats to {} failed",
                p.stats_file.as_deref().unwrap_or_default()
            )
            .as_bytes(),
            lost,
        );
    }
    lost.is_none()
}

/// `populate_read_groups_hash`: the number of groups (0 when they will not be used).
fn populate_read_groups(
    cx: &mut Cx<'_, '_, '_>,
    p: &mut Param,
    header: &mut SamHdr,
    rg: &mut NameMap<i32>,
) -> usize {
    let num = header
        .count_lines(b"RG", &mut cx.log)
        .map_or(-1i64, |n| n as i64);
    let mut fail = false;
    if num > 0 {
        for i in 0..num as usize {
            match header.line_name(b"RG", i, &mut cx.log) {
                Ok(Some(k)) => {
                    if rg.contains_key(&k) {
                        let mut m = b"error, duplicate read group ids ".to_vec();
                        m.extend_from_slice(&k);
                        m.extend_from_slice(b".Read groups will not be used\n");
                        cx.perr("markdup", &m);
                        fail = true;
                        break;
                    }
                    rg.insert(k, i as i32 + 1);
                }
                _ => {
                    cx.perr(
                        "markdup",
                        format!(
                            "error, Unable to retrieve read group at position {i}.Read groups will not be used\n"
                        )
                        .as_bytes(),
                    );
                    fail = true;
                    break;
                }
            }
        }
    } else {
        cx.perr("markdup", b"error, no read groups found.\n");
        fail = true;
    }
    if fail {
        cx.perr("markdup", b"error, read groups will not be used.\n");
        p.read_groups = false;
        return 0;
    }
    num as usize
}

/// `bam_mark_duplicates`: 0, or 1.
#[allow(clippy::too_many_lines)]
fn bam_mark_duplicates(
    cx: &mut Cx<'_, '_, '_>,
    p: &mut Param,
    inp: &mut opaqs_hts::htsfile::HtsFile<'_>,
    out: &mut SamOut<'_>,
) -> i32 {
    let Ok(mut header) = inp.hdr_read(&mut cx.log) else {
        if let Some(e) = inp.errno() {
            cx.errno = Some(e);
        }
        cx.perr("markdup", b"error reading header\n");
        return 1;
    };
    if let Some(e) = inp.errno() {
        cx.errno = Some(e);
    }
    // accept unknown, unsorted or coordinate sort order, but error on queryname sorted
    if header
        .find_tag_id(b"HD", b"", b"", b"SO", &mut cx.log)
        .is_some_and(|v| v == b"queryname")
    {
        cx.perr(
            "markdup",
            b"error, queryname sorted, must be sorted by coordinate.\n",
        );
        return 1;
    }
    if add_pg_line(&mut header, Some(&p.arg_list), p.no_pg, &mut cx.log).is_err() {
        cx.perr("markdup", b"warning, unable to add @PG line to header.\n");
    }
    if let Err(e) = out.hdr_write_log(&header, &mut cx.log) {
        if let Some(e) = e {
            cx.errno = Some(e);
        }
        cx.perr("markdup", b"error writing header.\n");
        return 1;
    }
    if p.write_index && !auto_index(cx, out, &p.out_fn.clone(), &header) {
        return 1;
    }
    let mut hashes = Hashes {
        pair: HashMap::default(),
        single: HashMap::default(),
        dup: NameMap::default(),
        rg: NameMap::default(),
    };
    let mut num_groups = 0usize;
    if p.read_groups {
        num_groups = populate_read_groups(cx, p, &mut header, &mut hashes.rg);
    }
    // stat_array[0] will be for ungrouped reads
    let mut stat_array = vec![Stats::default(); num_groups + 1];
    // handling supplementary reads needs a temporary file
    let temp = if p.supp {
        match TmpFile::open_write(cx, &p.prefix) {
            Ok(t) => Some(t),
            Err(()) => {
                cx.perr(
                    "markdup",
                    format!("error, unable to open tmp file {}.\n", p.prefix).as_bytes(),
                );
                return 1;
            }
        }
    } else {
        None
    };
    if p.check_chain && !(p.tag || p.opt_dist != 0) {
        p.check_chain = false;
    }
    let p: &Param = p;
    let mut sinks = Sinks { out, temp };
    let mut q = Queue {
        order: std::collections::VecDeque::new(),
        nodes: Nodes::default(),
        next_id: 0,
    };
    let mut warnings = Warnings::default();
    let mut list: Vec<Check> = Vec::new();
    let mut prev_tid: i32 = 0;
    let mut prev_coord: i64 = 0;
    let exclude: u16 = if p.include_fails {
        BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP
    } else {
        BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FQCFAIL
    };
    let ret = loop {
        let mut b = Bam1::default();
        let r = inp.read1(&mut header, &mut b, &mut cx.log);
        cx.note_read(inp);
        if r < 0 {
            break r;
        }
        // do some basic coordinate order checks
        if b.core.tid >= 0
            && (b.core.tid < prev_tid || (b.core.tid == prev_tid && b.core.pos < prev_coord))
        {
            cx.perr("markdup", b"error, not in coordinate sorted order.\n");
            return 1;
        }
        prev_coord = b.core.pos;
        prev_tid = b.core.tid;
        let mut read_group = 0;
        if p.read_groups
            && let Some(s) = cx.aux_get(&b, *b"RG")
            && let Some(rg) = aux2z(cx, &b, s)
            && let Some(&g) = hashes.rg.get(&rg)
        {
            read_group = g;
        }
        let stats_i = read_group as usize;
        stat_array[stats_i].reading += 1;
        if p.clear && b.core.flag & BAM_FDUP != 0 {
            b.core.flag ^= BAM_FDUP;
            aux_del_tag(cx, &mut b, *b"dt");
            aux_del_tag(cx, &mut b, *b"do");
        }
        let id = q.next_id;
        q.next_id += 1;
        let flag = b.core.flag;
        q.nodes.insert(
            id,
            Rq {
                pair_key: None,
                single_key: None,
                pos: b.core.pos,
                b,
                duplicate: None,
                original: None,
                dc: 1,
                dup_checked: false,
                read_group,
            },
        );
        q.order.push_back(id);
        // read must not be secondary, supplementary, unmapped or (possibly) failed QC
        if flag & exclude == 0 {
            stat_array[stats_i].examined += 1;
            let mut st = stat_array[stats_i];
            let res = test_for_duplication(cx, p, &mut q, &mut hashes, id, &mut st, &mut warnings);
            stat_array[stats_i] = st;
            if res.is_err() {
                return 1;
            }
        } else {
            stat_array[stats_i].excluded += 1;
        }
        // loop through the stored reads and write out those we no longer need
        if write_out_reads(
            cx,
            p,
            &header,
            &mut sinks,
            Some((prev_tid, prev_coord)),
            &mut q,
            &mut hashes,
            &mut list,
            &mut stat_array,
            &mut warnings,
        )
        .is_err()
        {
            return 1;
        }
    };
    if ret < -1 {
        cx.perr("markdup", b"error, truncated input file.\n");
        return 1;
    }
    // write out the end of the list
    if write_out_reads(
        cx,
        p,
        &header,
        &mut sinks,
        None,
        &mut q,
        &mut hashes,
        &mut list,
        &mut stat_array,
        &mut warnings,
    )
    .is_err()
    {
        return 1;
    }
    if p.supp
        && write_with_supplementary(cx, p, &header, &mut sinks, &hashes, &mut stat_array).is_err()
    {
        return 1;
    }
    if warnings.opt != 0 {
        cx.perr(
            "markdup",
            format!(
                "warning, number of failed attempts to get coordinates from read names = {}\n",
                ld(warnings.opt)
            )
            .as_bytes(),
        );
    }
    if warnings.bc != 0 {
        cx.perr(
            "markdup",
            format!(
                "warning, number of failed attempts to get barcodes = {}\n",
                ld(warnings.bc)
            )
            .as_bytes(),
        );
    }
    if p.do_stats && !do_stats(cx, p, &mut header, &stat_array, num_groups) {
        return 1;
    }
    if p.write_index
        && let Err(e) = sinks.out.idx_save(&mut cx.log)
    {
        let e = e.or(cx.errno);
        cx.perr_errno("markdup", b"error, writing index failed", e);
        return 1;
    }
    0
}

fn markdup_usage(fp: &mut dyn Write) -> i32 {
    let _ = fp.write_all(
        b"\n\
Usage:  samtools markdup <input.bam> <output.bam>\n\n\
Option: \n\
\x20 -r                 Remove duplicate reads\n\
\x20 -l INT             Max read length (default 300 bases)\n\
\x20 -S                 Mark supplementary alignments of duplicates as duplicates (slower).\n\
\x20 -s                 Report stats.\n\
\x20 -f NAME            Write stats to named file.  Implies -s.\n\
\x20 --json             Output stats in JSON.  Also implies -s\n\
\x20 -T PREFIX          Write temporary files to PREFIX.samtools.nnnn.nnnn.tmp.\n\
\x20 -d INT             Optical distance (if set, marks with dt tag)\n\
\x20 -c                 Clear previous duplicate settings and tags.\n\
\x20 -m --mode TYPE     Duplicate decision method for paired reads.\n\
\x20                    TYPE = t measure positions based on template start/end (default).\n\
\x20                           s measure positions based on sequence start.\n\
\x20 -u                 Output uncompressed data\n\
\x20 --include-fails    Include quality check failed reads.\n\
\x20 --no-PG            Do not add a PG line\n\
\x20 --no-multi-dup     Reduced duplicates of duplicates checking.\n\
\x20 --read-coords STR  Regex for coords from read name.\n\
\x20 --coords-order STR Order of regex elements. txy (default).  With t being a part of\n\
\x20                    the read names that must be equal and x/y being coordinates.\n\
\x20 --barcode-tag STR  Use barcode a tag that duplicates much match.\n\
\x20 --barcode-name     Use the UMI/barcode in the read name (eighth colon-delimited part).\n\
\x20 --barcode-rgx STR  Regex for barcode in the readname (alternative to --barcode-name).\n\
\x20 --move-umi-to-tag  Move UMI from read name to RX tag (use with --barcode-name/--barcode-rgx).\n\
\x20 --umi-separator CHAR   Separator for UMI (default ':').\n\
\x20 --use-read-groups  Use the read group tags in duplicate matching.\n\
\x20 -t                 Mark primary duplicates with the name of the original in a 'do' tag. Mainly for information and debugging.\n\
\x20 --duplicate-count  Record the original primary read duplication count(include itself) in a 'dc' tag.\n",
    );
    sam_global_opt_help(fp, "-.O..@..");
    let _ = fp.write_all(
        b"\nThe input file must be coordinate sorted and must have gone through fixmates with the mate scoring option on.\n",
    );
    1
}

/// The ledger D17 (f) refusal of a statistics file that is the input or the output.
fn stats_file_refusal(f: &str, what: &str, other: &str) -> Vec<u8> {
    format!(
        "statistics file \"{f}\" is the same file as the {what} \"{other}\" (samtools 1.25 \
         overwrites it when it writes the statistics); refused"
    )
    .into_bytes()
}

/// `bam_markdup`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, b'O', 0, 0, b'@']);
    for (n, h, v) in [
        ("include-fails", No, 1001),
        ("no-PG", No, 1002),
        ("mode", Required, i32::from(b'm')),
        ("no-multi-dup", No, 1003),
        ("read-coords", Required, 1004),
        ("coords-order", Required, 1005),
        ("barcode-tag", Required, 1006),
        ("barcode-name", No, 1007),
        ("barcode-rgx", Required, 1008),
        ("use-read-groups", No, 1009),
        ("json", No, 1010),
        ("duplicate-count", No, 1011),
        ("move-umi-to-tag", No, 1012),
        ("umi-separator", Required, 1013),
    ] {
        lopts.push(LongOpt::new(n, h, v));
    }
    let mut ga = GlobalArgs::default();
    let mut bc_name = false;
    let mut tmpprefix = String::new();
    let mut uncompressed = false;
    let (mut regex, mut bc_regex): (Option<String>, Option<String>) = (None, None);
    let mut regex_order = "txy".to_string();
    let mut p = Param {
        remove_dups: false,
        max_length: 300,
        do_stats: false,
        supp: false,
        tag: false,
        opt_dist: 0,
        no_pg: false,
        clear: false,
        seq_mode: false,
        write_index: false,
        include_fails: false,
        check_chain: true,
        stats_file: None,
        arg_list: String::new(),
        out_fn: String::new(),
        rgx: None,
        rgx_x: 0,
        rgx_y: 0,
        rgx_t: 0,
        barcode: None,
        bc_rgx: None,
        read_groups: false,
        json: false,
        dc: false,
        move_umi: false,
        umi_sep: b':',
        prefix: String::new(),
    };
    let mut g = Getopt::new(argv, "rsl:StT:O:@:f:d:cm:u", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x72 => p.remove_dups = true, // 'r'
            0x6c => {
                // 'l'
                let (v, e) = c_atoi(&oa);
                if e {
                    cx.errno = Some(Errno::Range);
                }
                p.max_length = v;
            }
            0x73 => p.do_stats = true,       // 's'
            0x54 => tmpprefix.push_str(&oa), // 'T'
            0x53 => p.supp = true,           // 'S'
            0x74 => p.tag = true,            // 't'
            0x66 => {
                // 'f'
                p.stats_file = Some(oa);
                p.do_stats = true;
            }
            0x64 => {
                // 'd'
                let (v, e) = c_atoi(&oa);
                if e {
                    cx.errno = Some(Errno::Range);
                }
                p.opt_dist = v;
            }
            0x63 => p.clear = true, // 'c'
            0x6d => {
                // 'm'
                if oa == "t" {
                    p.seq_mode = false;
                } else if oa == "s" {
                    p.seq_mode = true;
                } else {
                    cx.perr(
                        "markdup",
                        format!("error, unknown mode '{oa}'.\n").as_bytes(),
                    );
                    return markdup_usage(cx.log.err());
                }
            }
            0x75 => uncompressed = true, // 'u'
            1001 => p.include_fails = true,
            1002 => p.no_pg = true,
            1003 => p.check_chain = false,
            1004 => regex = Some(oa),
            1005 => regex_order = oa,
            1006 => p.barcode = Some(oa),
            1007 => bc_name = true,
            1008 => {
                bc_name = true;
                bc_regex = Some(oa);
            }
            1009 => p.read_groups = true,
            1010 => {
                p.json = true;
                p.do_stats = true;
            }
            1011 => p.dc = true,
            1012 => p.move_umi = true,
            1013 => p.umi_sep = oa.as_bytes().first().copied().unwrap_or(0),
            0x3f => return markdup_usage(cx.log.err()),
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    return markdup_usage(cx.log.err());
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() < 2 {
        return markdup_usage(cx.log.err());
    }
    if p.barcode.is_some() && bc_name {
        cx.perr(
            "markdup",
            b"error, cannot specify --barcode-tag and --barcode-name (or --barcode-rgx) at same time.\n",
        );
        return 1;
    }
    if p.move_umi && !bc_name {
        cx.perr(
            "markdup",
            b"error, --move-umi-to-tag requires --barcode-name or --barcode-rgx.\n",
        );
        return 1;
    }
    if p.move_umi && p.barcode.is_some() {
        cx.perr(
            "markdup",
            b"error, --move-umi-to-tag cannot be used with --barcode-tag (UMI is already in a tag).\n",
        );
        return 1;
    }
    if p.opt_dist < 0 {
        p.opt_dist = 0;
    }
    if p.max_length < 0 {
        p.max_length = 300;
    }
    if let Some(re) = &regex {
        // the order the elements of the regex are assigned to
        let o = regex_order.as_bytes();
        let starts = |s: &[u8]| o.len() >= s.len() && &o[..s.len()] == s;
        if starts(b"txy") || starts(b"tyx") {
            (p.rgx_t, p.rgx_x, p.rgx_y) = (1, 2, 3);
        } else if starts(b"xyt") || starts(b"yxt") {
            (p.rgx_x, p.rgx_y, p.rgx_t) = (1, 2, 3);
        } else if starts(b"xty") || starts(b"ytx") {
            (p.rgx_x, p.rgx_t, p.rgx_y) = (1, 2, 3);
        } else if starts(b"xy") || starts(b"yx") {
            (p.rgx_x, p.rgx_y, p.rgx_t) = (1, 2, 0);
        } else {
            cx.perr(
                "markdup",
                format!("error,  could not recognise regex coordinate order \"{regex_order}\".\n")
                    .as_bytes(),
            );
            return 1;
        }
        match regcomp(re.as_bytes()) {
            Ok(r) => p.rgx = Some(r),
            Err(e) => {
                cx.perr(
                    "markdup",
                    format!("error, regex fail \"{}\"\n", e.message()).as_bytes(),
                );
                return 1;
            }
        }
    }
    if bc_name {
        // from Illumina UMI documentation: "The UMI sequence is located in the eighth
        // colon-delimited field of the read name (QNAME)"
        let rgx = bc_regex
            .clone()
            .unwrap_or_else(|| "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)".to_string());
        match regcomp(rgx.as_bytes()) {
            Ok(r) => p.bc_rgx = Some(r),
            Err(e) => {
                cx.perr(
                    "markdup",
                    format!("error, barcode regex fail \"{}\"\n", e.message()).as_bytes(),
                );
                return 1;
            }
        }
    }
    let (inname, outname) = (operands[0].clone(), operands[1].clone());
    let mut inp = match sam_open_in(&inname, &ga, io.stdin.reborrow(), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "markdup",
                format!("error, failed to open \"{inname}\" for input").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let mut wmode = "w".to_string();
    if uncompressed {
        wmode.push('0');
    }
    wmode.push_str(sam_open_mode(&outname).unwrap_or("b"));
    // ledger D17 (f): an output, or a statistics file, that is the input would be cut while
    // it is read (the statistics file also when it is the output)
    if let Some(m) = crate::util::refuse_output(&outname, ga.write_index, &[&inname]) {
        cx.perr("markdup", &m);
        let _ = inp.close();
        return 1;
    }
    if let Some(f) = &p.stats_file
        && crate::util::output_is_an_input(f, [inname.as_str()]).is_some()
    {
        cx.perr("markdup", &stats_file_refusal(f, "input", &inname));
        let _ = inp.close();
        return 1;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let mut out = match SamOut::open(
        &outname,
        &wmode,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno(
                "markdup",
                format!("error, failed to open \"{outname}\" for output").as_bytes(),
                e,
            );
            let _ = inp.close();
            return 1;
        }
    };
    // the statistics file named as the output (which exists now): C would cut the output
    // when it writes the statistics, while the output is still open (ledger D17 (f))
    if let Some(f) = &p.stats_file
        && outname != "-"
        && crate::util::output_is_an_input(f, [outname.as_str()]).is_some()
    {
        cx.perr("markdup", &stats_file_refusal(f, "output", &outname));
        let _ = inp.close();
        let _ = out.close_log(&mut cx.log);
        return 1;
    }
    // we need temp files so fix up the name here
    if tmpprefix.is_empty() {
        if outname == "-" {
            tmpprefix.push('.');
        } else {
            tmpprefix = format!("{outname}.");
        }
    }
    match std::fs::metadata(&tmpprefix) {
        Ok(m) => {
            if m.is_dir() && !tmpprefix.ends_with('/') {
                tmpprefix.push('/');
            }
        }
        Err(e) => cx.errno = Some(Errno::from_io(&e)),
    }
    // t = time(NULL) ^ clock(): clock() is the time the process has run, 0 here
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as u32;
    tmpprefix.push_str(&format!(
        "samtools.{}.{}.tmp",
        std::process::id() as i32,
        t % 10000
    ));
    p.prefix = tmpprefix;
    p.arg_list = stringify_argv(&args[0], g.argv());
    p.write_index = ga.write_index;
    p.out_fn = outname;
    let mut ret = bam_mark_duplicates(&mut cx, &mut p, &mut inp, &mut out);
    let _ = inp.close();
    if out.close_log(&mut cx.log) < 0 {
        cx.perr("markdup", b"error closing output file.\n");
        ret = 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::{Bam1, Nodes, Rq};
    use std::collections::BTreeMap;

    /// The row of reads answers as a map of numbers does, also for numbers that left or never
    /// came, and gives its memory back at the front.
    #[test]
    fn the_queue_is_a_map_of_numbers() {
        let mut x = 20_274_308u64;
        let mut next = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) % n
        };
        let rq = |pos: i64| Rq {
            pair_key: None,
            single_key: None,
            b: Bam1::default(),
            duplicate: None,
            original: None,
            dc: 1,
            pos,
            dup_checked: false,
            read_group: 0,
        };
        let (mut q, mut m) = (Nodes::default(), BTreeMap::new());
        let mut id = 5;
        for step in 0..50_000i64 {
            let any = id - next(60).min(id);
            match next(5) {
                0 | 1 => {
                    q.insert(id, rq(step));
                    m.insert(id, step);
                    id += 1;
                }
                2 => assert_eq!(q.remove(any).map(|r| r.pos), m.remove(&any)),
                3 => {
                    // out at the front and, after a failed write, in again
                    if let Some((&first, &pos)) = m.first_key_value() {
                        let r = q.remove(first).expect("the first read");
                        assert_eq!(r.pos, pos);
                        if next(2) == 0 {
                            q.insert(first, r);
                        } else {
                            m.remove(&first);
                        }
                    }
                }
                _ => {
                    if let Some(r) = q.get_mut(any) {
                        r.pos += 1;
                    }
                    if let Some(p) = m.get_mut(&any) {
                        *p += 1;
                    }
                }
            }
            assert_eq!(q.get(any).map(|r| r.pos), m.get(&any).copied());
            assert_eq!(q.len(), m.len());
            assert!(q.row.front().is_none_or(Option::is_some));
        }
    }
}
