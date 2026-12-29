//! `samtools sort` and `samtools merge` (bam_sort.c, the whole file): coordinate, natural
//! and ASCII name, tag, minimiser and template-coordinate orders; the temporary files of
//! `sort` (C's memory accounting, consolidation at `MAX_TMP_FILES`); `merge` with its header
//! translation (`trans_tbl_*`), regions and BED through the indexes.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored. `sort` accounts memory and sorts its
//!   blocks as C does with one thread; with `-@ N` the reference multiplies `-m` by N and
//!   sorts N blocks, which changes only the number of temporary files and its "merging from"
//!   line (every merge breaks ties by block and then by input order).
//! * The record buffers are not allocated as one `-m` block: records are kept as they are
//!   read and C's arithmetic (`sizeof(bam1_t)` + `l_data`, rounded up to 8 bytes) decides
//!   when a block is full.
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d).
use crate::Io;
use crate::bedidx::{ALL, BedReadError, bed_read, bed_reglist, bed_unify};
use crate::cmd::sam_open_in;
use crate::sam_opts::{
    GlobalArgs, global_lopts, parse_int_value, parse_long_value, parse_sam_global_opt,
    sam_global_opt_help,
};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{Format, HTS_IDX_DELIM, HtsFile};
use opaqs_hts::itr::{HTS_IDX_NONE, HtsItr, sam_itr_next, sam_itr_queryi_fp, sam_itr_regions_fp};
use opaqs_hts::ksort::{ks_heapadjust, ks_heapmake, ks_mergesort_threads};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::rand48::Rand48;
use opaqs_hts::record::{
    BAM_CIGAR_STR, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FREVERSE, BAM_FUNMAP, Bam1,
    HTS_POS_MAX, SEQ_NT16_STR, SEQ_NT16_TABLE, bam_aux2a, bam_aux2f, bam_aux2i, bam_aux2z,
    find_nul,
};
use opaqs_hts::samout::{OpenOutError, OutFmt, OutKind, SamOut};
use opaqs_hts::tpool::{Pool, for_each};
use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::io::Write;

/// `BAM_BLOCK_SIZE`: the `hFILE` buffer of every file sort and merge open.
pub(crate) const BAM_BLOCK_SIZE: usize = 2 * 1024 * 1024;
/// `MAX_TMP_FILES`.
const MAX_TMP_FILES: usize = 64;
/// `sizeof(bam1_t)` on LP64 (and on 64-bit Windows): `bam1_core_t` is 48 bytes (`pos` 8,
/// `tid` 4, `bin` 2, `qual` 1, `l_extranul` 1, `flag` 2, `l_qname` 2, `n_cigar` 4, `l_qseq`
/// 4, `mtid` 4 and 4 of padding, `mpos` 8, `isize` 8), then `id` 8, `data` 8, `l_data` 4,
/// `m_data` 4, the `mempolicy` bit field 4 and 4 of padding to the 8-byte alignment
/// (htslib/sam.h:214-260; the x86-64 struct layout rules are from knowledge).
const SIZEOF_BAM1_T: usize = 80;
/// `SORT_MIN_MEGS_PER_THREAD`, `SORT_DEFAULT_MEGS_PER_THREAD`.
const SORT_MIN_MEGS_PER_THREAD: usize = 1;
const SORT_DEFAULT_MEGS_PER_THREAD: usize = 768;
/// `HEAP_EMPTY` (`UINT64_MAX >> 1`), and the 63 bits of `heap1_t.pos`.
const HEAP_EMPTY: u64 = u64::MAX >> 1;
const POS_BITS: u64 = (1 << 63) - 1;
/// `SAM_FORMAT_VERSION`.
pub(crate) const SAM_FORMAT_VERSION: &[u8] = b"1.6";
/// The largest `-m` (bytes) whose `malloc` this port does not fail: larger than the 47-bit
/// user address space of x86-64 Linux and 64-bit Windows, where C's `malloc(max_mem)` fails
/// on every machine ("couldn't allocate memory for bam_mem"). Below it the outcome of the C
/// program depends on the machine (proposed ledger entry, as D15); this port allocates as it
/// reads and never fails there.
const MAX_MEM_ADDRESSABLE: u64 = 1 << 47;

/// `SamOrder`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SamOrder {
    Coordinate,
    QueryName,
    TagCoordinate,
    TagQueryName,
    MinHash,
    TemplateCoordinate,
}

/// The globals of bam_sort.c: `g_sam_order`, `natural_sort`, `g_sort_tag`.
#[derive(Debug, Clone, Copy)]
#[allow(clippy::struct_field_names)] // `order` is `g_sam_order`
pub(crate) struct Order {
    pub order: SamOrder,
    pub natural: bool,
    pub tag: [u8; 2],
}

impl Order {
    fn is_tag(self) -> bool {
        matches!(self.order, SamOrder::TagCoordinate | SamOrder::TagQueryName)
    }
}

/// A handle on the process's stdout that several writers share (as in `view`).
pub(crate) struct Sh<'c, 'w>(pub(crate) &'c RefCell<&'w mut dyn Write>);

impl Write for Sh<'_, '_> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().flush()
    }
}

/// What every step needs: stdout (shared), the diagnostics, C's `errno` as far as the
/// messages print it, and the sort order globals.
pub(crate) struct Cx<'s, 'o, 'e> {
    pub(crate) stdout: &'s RefCell<&'o mut dyn Write>,
    pub(crate) log: Log<'e>,
    pub(crate) errno: Option<Errno>,
    pub(crate) ord: Order,
}

impl<'s, 'o, 'e> Cx<'s, 'o, 'e> {
    /// The context of a command that has no sort order.
    pub(crate) fn plain(stdout: &'s RefCell<&'o mut dyn Write>, stderr: &'e mut dyn Write) -> Self {
        Cx {
            stdout,
            log: Log::new(stderr),
            errno: None,
            ord: Order {
                order: SamOrder::Coordinate,
                natural: true,
                tag: [0, 0],
            },
        }
    }
}

impl Cx<'_, '_, '_> {
    /// `print_error(sub, msg)`.
    pub(crate) fn perr(&mut self, sub: &str, msg: &[u8]) {
        let mut sh = Sh(self.stdout);
        crate::util::print_error(&mut sh, self.log.err(), sub, msg);
    }
    /// `print_error_errno(sub, msg)` with the `errno` C would hold.
    pub(crate) fn perr_errno(&mut self, sub: &str, msg: &[u8], e: Option<Errno>) {
        let mut sh = Sh(self.stdout);
        crate::util::print_error_errno(&mut sh, self.log.err(), sub, msg, e);
    }
    /// `fprintf(stderr, ...)`.
    pub(crate) fn eprint(&mut self, msg: &[u8]) {
        let _ = self.log.err().write_all(msg);
    }
    /// `bam_aux_get(b, tag)`: the type byte's offset; a miss leaves `ENOENT`, corrupt aux
    /// data `EINVAL` (logged).
    pub(crate) fn aux_get(&mut self, b: &Bam1, tag: [u8; 2]) -> Option<usize> {
        match b.aux_get(&tag, &mut self.log) {
            Ok(Some(o)) => Some(o),
            Ok(None) => {
                self.errno = Some(Errno::NoEnt);
                None
            }
            Err(()) => {
                self.errno = Some(Errno::Inval);
                None
            }
        }
    }
    /// The `errno` a read left behind.
    pub(crate) fn note_read(&mut self, fp: &mut HtsFile<'_>) {
        if let Some(e) = fp.errno_event.take() {
            self.errno = Some(e);
        }
    }
}

/// The C string at the start of `s` (up to its first NUL).
pub(crate) fn cstr(s: &[u8]) -> &[u8] {
    &s[..find_nul(s).unwrap_or(s.len())]
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    if n.is_empty() || h.len() < n.len() {
        return None;
    }
    h.windows(n.len()).position(|w| w == n)
}

/// C `strcmp` on two C strings: the sign of the first differing byte (unsigned).
fn c_strcmp(a: &[u8], b: &[u8]) -> i32 {
    let (a, b) = (cstr(a), cstr(b));
    let n = a.len().min(b.len());
    for i in 0..n {
        if a[i] != b[i] {
            return i32::from(a[i]) - i32::from(b[i]);
        }
    }
    a.len().cmp(&b.len()) as i32
}

/// Where `strnum_cmp` may start: the names of one flow cell share a long beginning, which the
/// C walks byte by byte with both pointers side by side and nothing decided. Here it is passed
/// in words of 8 bytes, up to the first word that differs or holds a NUL, and then back to
/// the start of the digits before it: a number is compared from its first digit on.
fn common_start(a: &[u8], b: &[u8]) -> usize {
    let mut n = 0;
    for (x, y) in a.as_chunks::<8>().0.iter().zip(b.as_chunks::<8>().0) {
        if x != y || x.contains(&0) {
            break;
        }
        n += 8;
    }
    while n > 0 && a[n - 1].is_ascii_digit() {
        n -= 1;
    }
    n
}

/// `bam_get_qname` with its NULs.
fn raw_qname(b: &Bam1) -> &[u8] {
    &b.data[..usize::from(b.core.l_qname).min(b.data.len())]
}

/// `strnum_cmp`: natural ("alphanumeric") order of two read names, or `strcmp` with `-N`.
pub(crate) fn strnum_cmp(a: &[u8], b: &[u8], natural: bool) -> i32 {
    if !natural {
        return c_strcmp(a, b);
    }
    // every loop below stops at a NUL, and reads one past the end
    let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    let dig = |c: u8| c.is_ascii_digit();
    let start = common_start(a, b);
    let (mut pa, mut pb) = (start, start);
    while at(a, pa) != 0 && at(b, pb) != 0 {
        if !dig(at(a, pa)) || !dig(at(b, pb)) {
            if at(a, pa) != at(b, pb) {
                return i32::from(at(a, pa)) - i32::from(at(b, pb));
            }
            pa += 1;
            pb += 1;
        } else {
            // skip leading zeros
            while at(a, pa) == b'0' {
                pa += 1;
            }
            while at(b, pb) == b'0' {
                pb += 1;
            }
            // skip matching digits
            while dig(at(a, pa)) && at(a, pa) == at(b, pb) {
                pa += 1;
                pb += 1;
            }
            // now mismatching: see which ends the number sooner
            let diff = i32::from(at(a, pa)) - i32::from(at(b, pb));
            while dig(at(a, pa)) && dig(at(b, pb)) {
                pa += 1;
                pb += 1;
            }
            if dig(at(a, pa)) {
                return 1;
            } else if dig(at(b, pb)) {
                return -1;
            } else if diff != 0 {
                return diff;
            }
        }
    }
    if at(a, pa) != 0 {
        1
    } else if at(b, pb) != 0 {
        -1
    } else {
        0
    }
}

/// The flag bits in the order READ1, READ2, (PRIMARY), SUPPLEMENTARY, SECONDARY.
fn name_flag_key(f: u16) -> i32 {
    let f = i32::from(f);
    ((f & 0xc0) << 8) | ((f & 0x100) << 3) | ((f & 0x800) >> 3)
}

/// `bam1_cmp_core`: name order (with the flags) or coordinate order.
fn cmp_core(a: &Bam1, b: &Bam1, ord: Order) -> i32 {
    if matches!(ord.order, SamOrder::QueryName | SamOrder::TagQueryName) {
        let t = strnum_cmp(raw_qname(a), raw_qname(b), ord.natural);
        if t != 0 {
            return t;
        }
        return name_flag_key(a.core.flag) - name_flag_key(b.core.flag);
    }
    // `pa = a->core.tid` (int32 -> uint64), then pos + 1, then the strand
    let (mut pa, mut pb) = (i64::from(a.core.tid) as u64, i64::from(b.core.tid) as u64);
    if pa == pb {
        pa = a.core.pos.wrapping_add(1) as u64;
        pb = b.core.pos.wrapping_add(1) as u64;
    }
    if pa == pb {
        pa = u64::from(a.core.flag & BAM_FREVERSE != 0);
        pb = u64::from(b.core.flag & BAM_FREVERSE != 0);
    }
    match pa.cmp(&pb) {
        std::cmp::Ordering::Less => -1,
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Equal => 0,
    }
}

/// `normalize_type`.
fn normalize_type(t: u8) -> u8 {
    match t {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => b'c',
        b'f' | b'd' => b'f',
        b'H' | b'Z' => b'H',
        t => t,
    }
}

/// `bam1_cmp_by_tag`: records without the tag first, then by type, then by value, then
/// [`cmp_core`].
fn cmp_by_tag(a: &Bam1, ta: Option<usize>, b: &Bam1, tb: Option<usize>, ord: Order) -> i32 {
    let (sa, sb) = match (ta, tb) {
        (None, Some(_)) => return -1,
        (Some(_), None) => return 1,
        (None, None) => return cmp_core(a, b, ord),
        (Some(x), Some(y)) => (x, y),
    };
    let (da, db) = (&a.data, &b.data);
    let mut a_type = normalize_type(da[sa]);
    let mut b_type = normalize_type(db[sb]);
    if a_type != b_type {
        // int to float comparisons read the int with bam_aux2f()
        if a_type == b'c' && b_type == b'f' {
            a_type = b'f';
        } else if a_type == b'f' && b_type == b'c' {
            b_type = b'f';
        } else {
            return if a_type < b_type { -1 } else { 1 };
        }
    }
    let _ = b_type;
    match a_type {
        b'c' => {
            let (va, vb) = (bam_aux2i(da, sa), bam_aux2i(db, sb));
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
            cmp_core(a, b, ord)
        }
        b'f' => {
            let (va, vb) = (bam_aux2f(da, sa), bam_aux2f(db, sb));
            #[allow(clippy::float_cmp)] // C compares the doubles exactly (NaN != NaN)
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
            cmp_core(a, b, ord)
        }
        b'A' => {
            let (va, vb) = (bam_aux2a(da, sa), bam_aux2a(db, sb));
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
            cmp_core(a, b, ord)
        }
        b'H' => {
            let t = c_strcmp(
                bam_aux2z(da, sa).unwrap_or(b""),
                bam_aux2z(db, sb).unwrap_or(b""),
            );
            if t != 0 {
                return t;
            }
            cmp_core(a, b, ord)
        }
        _ => cmp_core(a, b, ord),
    }
}

/// `bam1_cmp_by_minhash`: unplaced records by the hash kept in `pos`/`mpos`, then by its
/// place (`isize`, bigger first); everything else by [`cmp_core`].
fn cmp_by_minhash(a: &Bam1, b: &Bam1, ord: Order) -> i32 {
    if a.core.tid != -1 || b.core.tid != -1 {
        return cmp_core(a, b, ord);
    }
    let m_a = ((a.core.pos as u64) << 31) | u64::from(a.core.mpos as u32);
    let m_b = ((b.core.pos as u64) << 31) | u64::from(b.core.mpos as u32);
    if m_a < m_b {
        -1
    } else if m_a > m_b {
        1
    } else if a.core.isize > b.core.isize {
        -1
    } else if a.core.isize < b.core.isize {
        1
    } else {
        cmp_core(a, b, ord)
    }
}

/// `template_coordinate_key_t`. The strings are copies of what C points at (the record's
/// name and tag values, the library from the lookup); they are compared as C strings.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct TcKey {
    tid1: i32,
    tid2: i32,
    pos1: i64,
    pos2: i64,
    neg1: bool,
    neg2: bool,
    library: Vec<u8>,
    cid: Vec<u8>,
    mid: Vec<u8>,
    name: Vec<u8>,
    is_upper_of_pair: bool,
}

/// `template_coordinate_key_compare_mid`: a trailing `/X` is ignored.
fn compare_mid(m1: &[u8], m2: &[u8]) -> i32 {
    let mut len1 = m1.len();
    let mut len2 = m2.len();
    if len1 >= 2 && m1[len1 - 2] == b'/' {
        len1 -= 2;
    }
    if len2 >= 2 && m2[len2 - 2] == b'/' {
        len2 -= 2;
    }
    let shortest = len1.min(len2);
    let mut i = 0;
    while i < shortest && m1[i] == m2[i] {
        i += 1;
    }
    if i == len1 && i < len2 {
        return -1;
    }
    if i == len2 && i < len1 {
        return 1;
    }
    if i == len1 && i == len2 {
        return 0;
    }
    // `mid1[i] < mid2[i]` compares `char`, which is signed on x86 (from knowledge)
    if (m1[i] as i8) < (m2[i] as i8) { -1 } else { 1 }
}

/// `bam1_cmp_template_coordinate`. `key_a->tid1 - key_b->tid1` is a C `int` subtraction;
/// it wraps here as it does in the x86 code gcc emits (written from knowledge; reachable
/// only with a mapped read on `*`, tid -1, against the INT32_MAX of a missing coordinate).
fn cmp_template(ka: &TcKey, kb: &TcKey) -> i32 {
    let sign = |o: std::cmp::Ordering| o as i32;
    let mut r = ka.tid1.wrapping_sub(kb.tid1);
    if r == 0 {
        r = ka.tid2.wrapping_sub(kb.tid2);
    }
    if r == 0 {
        r = sign(ka.pos1.cmp(&kb.pos1));
    }
    if r == 0 {
        r = sign(ka.pos2.cmp(&kb.pos2));
    }
    if r == 0 {
        r = if ka.neg1 == kb.neg1 {
            0
        } else if ka.neg1 {
            -1
        } else {
            1
        };
    }
    if r == 0 {
        r = if ka.neg2 == kb.neg2 {
            0
        } else if ka.neg2 {
            -1
        } else {
            1
        };
    }
    if r == 0 {
        r = c_strcmp(&ka.library, &kb.library);
    }
    if r == 0 {
        r = c_strcmp(&ka.cid, &kb.cid);
    }
    if r == 0 {
        r = compare_mid(&ka.mid, &kb.mid);
    }
    if r == 0 {
        r = c_strcmp(&ka.name, &kb.name);
    }
    if r == 0 {
        r = if ka.is_upper_of_pair == kb.is_upper_of_pair {
            0
        } else if ka.is_upper_of_pair {
            1
        } else {
            -1
        };
    }
    r.signum()
}

/// `unclipped_start(b, 0)` (bam.c): soft clips only.
fn unclipped_start(b: &Bam1) -> i64 {
    let mut clipped: i64 = 0;
    for i in 0..b.core.n_cigar as usize {
        let op = b.cigar_op(i);
        let c = BAM_CIGAR_STR[(op & 0xf) as usize];
        if c == b'S' {
            clipped += i64::from(op >> 4);
        } else if c != b'H' {
            break;
        }
    }
    b.core.pos - clipped + 1
}

/// `unclipped_end(b, 0)`.
fn unclipped_end(b: &Bam1) -> i64 {
    let end_pos = b.endpos();
    let mut clipped: i64 = 0;
    for i in (0..b.core.n_cigar as usize).rev() {
        let op = b.cigar_op(i);
        let c = BAM_CIGAR_STR[(op & 0xf) as usize];
        if c == b'S' {
            clipped += i64::from(op >> 4);
        } else if c != b'H' {
            break;
        }
    }
    end_pos + clipped
}

/// `strtol(c, &c, 10)` on a run of digits: the value (saturating as a 64-bit `long`) and
/// the bytes used.
fn strtol_digits(s: &[u8], at: usize) -> (i64, usize) {
    let (v, used) = opaqs_hts::record::strtol(&s[at.min(s.len())..], 10);
    (v, used)
}

/// `unclipped_other_start(op, cigar, 0)` over the `MC` value `c` (a C string).
fn unclipped_other_start(op: i64, c: &[u8]) -> i64 {
    let at = |i: usize| c.get(i).copied().unwrap_or(0);
    let mut i = 0;
    let mut clipped: i64 = 0;
    while at(i) != 0 && at(i) != b'*' {
        let num = if at(i).is_ascii_digit() {
            let (v, used) = strtol_digits(c, i);
            i += used;
            v
        } else {
            1
        };
        if at(i) == b'S' {
            clipped = clipped.wrapping_add(num);
        } else if at(i) != b'H' {
            break;
        }
        i += 1;
    }
    op.wrapping_sub(clipped).wrapping_add(1)
}

/// `unclipped_other_end(op, cigar, 0)`. `c` is the record data from the `MC` value to the
/// end of the record: when the value ends in digits, C steps past its NUL and reads on into
/// the bytes that follow (the next tags); it does so here too, stopping at the end of the
/// record where C would read past it (ledger D4, proposed).
fn unclipped_other_end(op: i64, c: &[u8]) -> i64 {
    let at = |i: usize| c.get(i).copied().unwrap_or(0);
    let mut i = 0;
    let mut refpos: i64 = 0;
    let mut skip = true;
    while at(i) != 0 && at(i) != b'*' {
        let num = if at(i).is_ascii_digit() {
            let (v, used) = strtol_digits(c, i);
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
            b'S' if !skip => {
                refpos = refpos.wrapping_add(num);
            }
            _ => {}
        }
        i += 1;
    }
    op.wrapping_add(refpos)
}

/// RG -> LB (`lookup_libraries`).
type LibLookup = HashMap<Vec<u8>, Vec<u8>>;

/// `lookup_libraries(header)`: `Err` where C returns NULL (the header cannot be parsed).
fn lookup_libraries(h: &mut SamHdr, log: &mut Log<'_>) -> Result<LibLookup, ()> {
    let mut lib = LibLookup::new();
    let num_rg = h.count_lines(b"RG", log)?;
    for i in 0..num_rg {
        let Some(rg_id) = h.line_name(b"RG", i, log)? else {
            return Err(());
        };
        let Some(lb) = h.find_tag_pos(b"RG", i as i32, b"LB", log)? else {
            continue;
        };
        lib.entry(rg_id).or_insert(lb);
    }
    Ok(lib)
}

/// `template_coordinate_key(b, key, hdr, lib_lookup)`: `None` (message printed) when the
/// key cannot be made.
fn template_coordinate_key(cx: &mut Cx<'_, '_, '_>, b: &Bam1, lib: &LibLookup) -> Option<TcKey> {
    let mut key = TcKey {
        tid1: i32::MAX,
        tid2: i32::MAX,
        pos1: HTS_POS_MAX,
        pos2: HTS_POS_MAX,
        ..TcKey::default()
    };
    if let Some(rg) = cx.aux_get(b, *b"RG")
        && b.data[rg] == b'Z'
        && let Some(l) = lib.get(cstr(&b.data[rg + 1..]))
    {
        key.library.clone_from(l);
    }
    key.name = b.qname().to_vec();
    let flag = b.core.flag;
    if flag & BAM_FUNMAP == 0 {
        key.tid1 = b.core.tid;
        key.neg1 = flag & BAM_FREVERSE != 0;
        key.pos1 = if key.neg1 {
            unclipped_end(b)
        } else {
            unclipped_start(b)
        };
    }
    if flag & BAM_FPAIRED != 0 && flag & BAM_FMUNMAP == 0 {
        let Some(mc) = cx.aux_get(b, *b"MC") else {
            cx.eprint(b"[bam_sort] error: no MC tag. Please run samtools fixmate on file first.\n");
            return None;
        };
        if bam_aux2z(&b.data, mc).is_none() {
            cx.eprint(b"[bam_sort] error: MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n");
            return None;
        }
        let rest = &b.data[mc + 1..];
        key.tid2 = b.core.mtid;
        key.neg2 = flag & BAM_FMREVERSE != 0;
        key.pos2 = if key.neg2 {
            unclipped_other_end(b.core.mpos, rest)
        } else {
            unclipped_other_start(b.core.mpos, cstr(rest))
        };
    }
    if let Some(cb) = cx.aux_get(b, *b"CB") {
        match bam_aux2z(&b.data, cb) {
            Some(v) => key.cid = v.to_vec(),
            None => {
                cx.eprint(b"[bam_sort] error: CB tag wrong type (not a string).\n");
                return None;
            }
        }
    }
    if let Some(mi) = cx.aux_get(b, *b"MI") {
        match bam_aux2z(&b.data, mi) {
            Some(v) => key.mid = v.to_vec(),
            None => {
                cx.eprint(b"[bam_sort] error: MI tag wrong type (not a string).\n");
                return None;
            }
        }
    }
    if key.tid1 < key.tid2
        || (key.tid1 == key.tid2 && key.pos1 < key.pos2)
        || (key.tid1 == key.tid2 && key.pos1 == key.pos2 && !key.neg1)
    {
        key.is_upper_of_pair = false;
    } else {
        key.is_upper_of_pair = true;
        std::mem::swap(&mut key.tid1, &mut key.tid2);
        std::mem::swap(&mut key.pos1, &mut key.pos2);
        std::mem::swap(&mut key.neg1, &mut key.neg2);
    }
    Some(key)
}

/// `bam1_tag`: a record held in memory with its sort tag (offset of the type byte) or its
/// template-coordinate key.
#[derive(Debug, Clone, Default)]
struct Item {
    b: Bam1,
    tag: Option<usize>,
    key: Option<Box<TcKey>>,
}

/// `bam1_lt`.
fn item_lt(a: &Item, b: &Item, ord: Order) -> bool {
    match ord.order {
        SamOrder::Coordinate | SamOrder::QueryName => cmp_core(&a.b, &b.b, ord) < 0,
        SamOrder::TagQueryName | SamOrder::TagCoordinate => {
            cmp_by_tag(&a.b, a.tag, &b.b, b.tag, ord) < 0
        }
        SamOrder::MinHash => cmp_by_minhash(&a.b, &b.b, ord) < 0,
        SamOrder::TemplateCoordinate => match (&a.key, &b.key) {
            (Some(x), Some(y)) => cmp_template(x, y) < 0,
            _ => false,
        },
    }
}

/// What a name sort compares first: a piece of the record's name, and the record.
#[derive(Clone, Copy)]
struct NameKey {
    start: [u64; 2],
    i: u32,
}

/// `name` in a form whose order as plain bytes (a name that starts another one first) is that
/// of `strnum_cmp`: characters stay, a number becomes '0' (any digit compares with a character
/// that is not one as '0' does), the number of its digits without the leading zeros, and these
/// digits. A name has 255 bytes at most, so the count fits a byte, and the key, which has two
/// bytes more for each number, fits `out`. Returns its length.
fn natural_key(name: &[u8], out: &mut KeyBytes) -> usize {
    let mut n = 0;
    // where the count of the number stands that `name` is in; 0: in none
    let mut count = 0;
    for &c in name {
        if c.is_ascii_digit() {
            if count == 0 {
                [out[n], out[n + 1]] = [b'0', 0];
                count = n + 1;
                n += 2;
            }
            // leading zeros are passed over
            if c != b'0' || out[count] != 0 {
                out[n] = c;
                n += 1;
                out[count] += 1;
            }
        } else {
            out[n] = c;
            n += 1;
            count = 0;
        }
    }
    n
}

/// Room for a [`natural_key`]: 128 numbers of one digit with 127 characters between them.
type KeyBytes = [u8; 512];

/// The merge sort of a block by name, `keys` standing for all of it or a part.
///
/// The C compares two names in full each time, and each time finds them somewhere else in
/// memory, while most of a name is the same in many (instrument, run, flow cell). Here the
/// first 16 bytes in which these names differ at all are copied into the array that is sorted,
/// and the records that agree in them are sorted again by what follows. The order is that of
/// the C: a byte that all names have, with the same value, decides no comparison, and a merge
/// sort keeps equal records in the order they came in, so one result is right for every way of
/// getting there.
fn sort_names(keys: &mut [NameKey], items: &[Item], ord: Order, threads: usize) {
    let rec = |k: &NameKey| &items[k.i as usize].b;
    let in_full = |x: &NameKey, y: &NameKey| cmp_core(rec(x), rec(y), ord).cmp(&0);
    if keys.len() <= 16 {
        keys.sort_by(in_full);
        return;
    }
    let key = |b: &Bam1, out: &mut KeyBytes| {
        let name = cstr(raw_qname(b));
        if ord.natural {
            natural_key(name, out)
        } else {
            out[..name.len()].copy_from_slice(name);
            name.len()
        }
    };
    // a small group (names that agree in what was compared before) is not worth a thread
    let part = keys.len().div_ceil(threads * 4).max(4096);
    let mut first: KeyBytes = [0; 512];
    // up to the end of the shortest name: the bits in which a position differs
    let start = key(rec(&keys[0]), &mut first);
    let found = std::sync::Mutex::new((start, 0, [0u8; 512]));
    let add = |d: &mut KeyBytes, words: usize, of: &dyn Fn(usize) -> [u8; 8]| {
        for (w, d) in d.as_chunks_mut::<8>().0[..words].iter_mut().enumerate() {
            *d = (u64::from_ne_bytes(*d) | u64::from_ne_bytes(of(w))).to_ne_bytes();
        }
    };
    for_each(
        threads,
        keys.chunks(part).collect(),
        |keys: &[NameKey]| {
            let (mut shortest, mut longest) = (start, 0);
            let mut differs: KeyBytes = [0; 512];
            let mut k: KeyBytes = [0; 512];
            for x in keys {
                let n = key(rec(x), &mut k);
                longest = longest.max(n);
                shortest = shortest.min(n);
                let words = shortest.div_ceil(8);
                let all = differs.as_chunks_mut::<8>().0[..words].iter_mut();
                for ((d, x), y) in all.zip(first.as_chunks::<8>().0).zip(k.as_chunks::<8>().0) {
                    let new = u64::from_ne_bytes(*x) ^ u64::from_ne_bytes(*y);
                    *d = (u64::from_ne_bytes(*d) | new).to_ne_bytes();
                }
            }
            let mut f = found
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (f.0, f.1) = (f.0.min(shortest), f.1.max(longest));
            add(&mut f.2, shortest.div_ceil(8), &|w| {
                differs.as_chunks::<8>().0[w]
            });
        },
    );
    let (shortest, longest, differs) = found
        .into_inner()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let told_apart = (0..shortest).filter(|&c| differs[c] != 0);
    let mut at = [usize::MAX; 16];
    for (a, c) in at.iter_mut().zip(told_apart.chain(shortest..longest)) {
        *a = c;
    }
    if at[0] == usize::MAX {
        // one name: the flags decide
        keys.sort_by(in_full);
        return;
    }
    for_each(
        threads,
        keys.chunks_mut(part).collect(),
        |keys: &mut [NameKey]| {
            let mut k: KeyBytes = [0; 512];
            for x in keys {
                let end = key(rec(x), &mut k);
                // 0 past the end: less than any character and than the '0' of a number
                let byte =
                    |n: u64, &a: &usize| (n << 8) | u64::from(if a < end { k[a] } else { 0 });
                x.start = [at[..8].iter().fold(0, byte), at[8..].iter().fold(0, byte)];
            }
        },
    );
    ks_mergesort_threads(keys, threads, |x, y| x.start < y.start);
    for same in keys.chunk_by_mut(|x, y| x.start == y.start) {
        if same.len() > 1 {
            sort_names(same, items, ord, threads);
        }
    }
}

/// The records of a sorted block that are written next lie anywhere in memory. One byte of
/// each of their cache lines is read here, all in a row: the processor then fetches many of
/// them at the same time, where the writer would wait for one after the other.
fn fetch(items: &[Item], next: &[u32]) {
    let mut x = 0;
    for &k in next {
        x ^= items[k as usize].b.data.len() as u8;
    }
    for &k in next {
        let lines = items[k as usize].b.data.iter().step_by(64);
        x = lines.take(16).fold(x, |x, c| x ^ c);
    }
    std::hint::black_box(x);
}

/// The most memory a record may have for the next block to be read into it.
const LARGE: usize = 4096;

/// How many records [`fetch`] is asked for at a time.
const AHEAD: usize = 32;

/// `ks_radixsort(n, buf, h)`: least-significant-byte radix sort on (tid, pos + 1, strand),
/// unplaced records (tid -1) after every reference.
fn ks_radixsort(items: &[Item], nref: usize) -> Vec<u32> {
    let mut max_pos: u64 = 1;
    let mut max_tid: u32 = 1;
    let tid_of = |b: &Bam1| -> u32 {
        if b.core.tid == -1 {
            nref as u32
        } else {
            b.core.tid as u32
        }
    };
    let rev = |b: &Bam1| u64::from(b.core.flag & BAM_FREVERSE != 0);
    for it in items {
        let tid = tid_of(&it.b);
        let pos = ((it.b.core.pos.wrapping_add(1) as u64) << 1) | rev(&it.b);
        max_tid = max_tid.max(tid);
        max_pos = max_pos.max(pos);
    }
    let mut pos_bytes = 0u32;
    while max_pos > 0 {
        pos_bytes += 1;
        max_pos >>= 8;
    }
    let mut tid_bytes = 0u32;
    while max_tid > 0 {
        tid_bytes += 1;
        max_tid >>= 8;
    }
    let tid_shift_l = pos_bytes * 8;
    let tid_shift_r = 64 - tid_shift_l;
    // (key bytes, index): `bam1_tag.u.pos_tid` with the record it belongs to
    let mut a: Vec<([u8; 12], u32)> = items
        .iter()
        .enumerate()
        .map(|(i, it)| {
            let tid = tid_of(&it.b);
            let pos = rev(&it.b)
                | ((it.b.core.pos.wrapping_add(1) as u64) << 1)
                | if tid_shift_l < 64 {
                    u64::from(tid) << tid_shift_l
                } else {
                    0
                };
            let mut k = [0u8; 12];
            k[..8].copy_from_slice(&pos.to_le_bytes());
            let hi = if tid_shift_r < 32 {
                tid >> tid_shift_r
            } else {
                0
            };
            k[8..].copy_from_slice(&hi.to_le_bytes());
            (k, i as u32)
        })
        .collect();
    let mut b2 = a.clone();
    let nbytes = ((pos_bytes + tid_bytes) as usize).min(12);
    for byte in 0..nbytes {
        let mut remainders = [0usize; 256];
        for e in &a {
            remainders[e.0[byte] as usize] += 1;
        }
        for i in 1..256 {
            remainders[i] += remainders[i - 1];
        }
        for e in a.iter().rev() {
            let r = &mut remainders[e.0[byte] as usize];
            *r -= 1;
            b2[*r] = *e;
        }
        std::mem::swap(&mut a, &mut b2);
    }
    a.iter().map(|e| e.1).collect()
}

// ---------------------------------------------------------------- minimiser

/// `XOR`: punts homopolymers somewhere central in the hash space.
const XOR: u64 = 0xdead_7878_beef_7878;
const UNIQ_BIT: u32 = 60;
const UNIQ_MASK: u64 = (1u64 << UNIQ_BIT) - 1;
/// `L`: `bam_seqi` code to the forward 2-bit base.
const L_TAB: [u64; 16] = [0, 0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0];
/// `R` before its shift: the complement.
const R_TAB: [u64; 16] = [0, 3, 2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

/// The `-I` index (`kmer_h`): hash -> position with the not-unique bit.
type KmerIdx = HashMap<u64, u64>;

/// `bam_seqi(bam_get_seq(b), i)`.
fn seqi(b: &Bam1, i: i32) -> usize {
    let Ok(i) = usize::try_from(i) else {
        return 0;
    };
    let byte = b.data.get(b.seq_offset() + (i >> 1)).copied().unwrap_or(0);
    usize::from((byte >> ((!i & 1) << 2)) & 0xf)
}

/// `(1L << (2*kmer)) - 1` with a 64-bit `long` (ledger D5: the Windows build's 32-bit
/// `long` makes another mask for k-mers of 16 and more).
fn kmer_mask(kmer: i32) -> u64 {
    if cfg!(feature = "model-win32-long") {
        // The test-only model of the Windows reference (Cargo.toml): `1L << n` is a 32-bit
        // shift there, x86 takes the count modulo 32, and the `long` result is sign-extended
        // into the `uint64_t` (the machine's behaviour, from knowledge; C leaves a shift by
        // 32 or more undefined). Proved by the differential: with this mask the minimiser
        // sort equals the reference byte for byte for every k-mer size.
        let m = 1u32.wrapping_shl((2 * kmer) as u32).wrapping_sub(1);
        return i64::from(m as i32) as u64;
    }
    let s = (2 * kmer) as u32;
    if s >= 64 {
        0u64.wrapping_sub(1)
    } else {
        (1u64 << s).wrapping_sub(1)
    }
}

fn r_table(kmer: i32) -> [u64; 16] {
    let sh = (2 * (kmer - 1)).max(0) as u32;
    let mut r = R_TAB;
    for v in &mut r {
        *v = if sh >= 64 { 0 } else { *v << sh };
    }
    r
}

/// `minhash(b, kmer, window, &curr_pos, &end, &is_rev, try_fwd, try_rev, no_squash)`.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn minhash(
    b: &Bam1,
    kmer: i32,
    window: i32,
    curr_pos: &mut i32,
    end: Option<&mut bool>,
    is_rev: Option<&mut bool>,
    try_fwd: bool,
    try_rev: bool,
    no_squash: bool,
) -> u64 {
    let mut hashf: u64 = 0;
    let mut minhashf = u64::MAX;
    let mut minhashpf = *curr_pos;
    let mask = kmer_mask(kmer);
    let len = b.core.l_qseq;
    let xor = XOR & mask;
    let mut rev_out = false;
    let r = r_table(kmer);
    let i_start = *curr_pos;
    let i_end = i_start.wrapping_add(window).min(len);
    let mut last_base: i64 = -1;
    if try_fwd {
        let mut i = i_start;
        let mut j = 0;
        while j < kmer - 1 && i < i_end {
            let base = seqi(b, i);
            if no_squash || last_base != base as i64 {
                last_base = base as i64;
                hashf = (hashf << 2) | L_TAB[base];
                j += 1;
            }
            i += 1;
        }
        if no_squash {
            while i < i_end {
                let base = seqi(b, i);
                hashf = (hashf << 2) | L_TAB[base];
                let hashfx = (hashf ^ XOR) & mask;
                if minhashf > hashfx {
                    minhashf = hashfx;
                    minhashpf = i;
                }
                i += 1;
            }
        } else {
            while i < i_end {
                let base = seqi(b, i);
                if last_base != base as i64 {
                    last_base = base as i64;
                    hashf = (hashf << 2) | L_TAB[base];
                    let hashfx = (hashf ^ XOR) & mask;
                    if minhashf > hashfx {
                        minhashf = hashfx;
                        minhashpf = i;
                    }
                }
                i += 1;
            }
        }
    }
    if try_rev {
        let mut hashr: u64 = 0;
        let mut minhashr = u64::MAX;
        let mut minhashpr = *curr_pos;
        let mut last_base: i64 = -1;
        let mut i = i_start;
        let mut j = 0;
        while j < kmer - 1 && i < len {
            let base = seqi(b, i);
            if no_squash || last_base != base as i64 {
                last_base = base as i64;
                hashr = (hashr >> 2) | r[base];
                j += 1;
            }
            i += 1;
        }
        if no_squash {
            while i < i_end {
                let base = seqi(b, i);
                hashr = (hashr >> 2) | r[base];
                if minhashr > (hashr ^ xor) {
                    minhashr = hashr ^ xor;
                    minhashpr = len - i + kmer - 2;
                }
                i += 1;
            }
        } else {
            while i < i_end {
                let base = seqi(b, i);
                if last_base != base as i64 {
                    last_base = base as i64;
                    hashr = (hashr >> 2) | r[base];
                    if minhashr > (hashr ^ xor) {
                        minhashr = hashr ^ xor;
                        minhashpr = len - i + kmer - 2;
                    }
                }
                i += 1;
            }
        }
        if minhashr < minhashf {
            minhashf = minhashr;
            minhashpf = minhashpr;
            rev_out = true;
        }
    }
    if let Some(r) = is_rev {
        *r = rev_out;
    }
    *curr_pos = minhashpf.wrapping_sub(kmer - 1);
    if let Some(e) = end {
        *e = i_end == len;
    }
    minhashf
}

/// `minhash_with_idx` (`squash` false) and `minhash_with_idx_squash` (true): prefer keys
/// unique in the index, then keys in it, then the rest; the result is the key's place in
/// the indexed sequences when it is there.
fn minhash_with_idx(
    b: &Bam1,
    kmer: i32,
    kh: &KmerIdx,
    pos: &mut i32,
    rev: &mut bool,
    try_rev: bool,
    squash: bool,
) -> u64 {
    let mut hashf: u64 = 0;
    let mut minhashf = u64::MAX;
    let mut minhashfi = u64::MAX;
    let mut minhashfd = u64::MAX;
    let (mut minhashpf, mut minhashpfi, mut minhashpfd) = (0i32, 0i32, 0i32);
    let mask = kmer_mask(kmer);
    let len = b.core.l_qseq;
    let xor = XOR & mask;
    let r = r_table(kmer);
    let uniq = |v: u64| v & (1u64 << UNIQ_BIT) == 0;
    let mut i = 0i32;
    let mut j = 0;
    let mut last_base: i64 = -1;
    while j < kmer - 1 && i < len {
        let base = seqi(b, i);
        if squash {
            if base as i64 == last_base {
                i += 1;
                continue;
            }
            last_base = base as i64;
        }
        j += 1;
        hashf = (hashf << 2) | L_TAB[base];
        i += 1;
    }
    let mut found_f = 0;
    let mut found_r = 0;
    while i < len {
        let base = seqi(b, i);
        if squash {
            if base as i64 == last_base {
                i += 1;
                continue;
            }
            last_base = base as i64;
        }
        hashf = ((hashf << 2) | L_TAB[base]) & mask;
        let hashfx = hashf ^ xor;
        let mut index = 0;
        if (minhashfi > hashfx || (found_f < 2 && minhashfd > hashfx))
            && let Some(&v) = kh.get(&hashfx)
        {
            index = if uniq(v) { 2 } else { 1 };
        }
        found_f |= index;
        match index {
            2 => {
                minhashfi = hashfx;
                minhashpfi = i;
            }
            1 => {
                minhashfd = hashfx;
                minhashpfd = i;
            }
            _ => {
                if minhashf > hashfx {
                    minhashf = hashfx;
                    minhashpf = i;
                }
            }
        }
        i += 1;
    }
    if minhashfi != u64::MAX {
        minhashf = minhashfi;
        minhashpf = minhashpfi;
    } else if minhashfd != u64::MAX {
        minhashf = minhashfd;
        minhashpf = minhashpfd;
    }
    let mut dir = false;
    if try_rev {
        let mut hashr: u64 = 0;
        let mut minhashr = u64::MAX;
        let mut minhashri = u64::MAX;
        let mut minhashrd = u64::MAX;
        let (mut minhashpr, mut minhashpri, mut minhashprd) = (0i32, 0i32, 0i32);
        let mut last_base: i64 = -1;
        let mut i = 0i32;
        let mut j = 0;
        while j < kmer - 1 && i < len {
            let base = seqi(b, i);
            if squash {
                if base as i64 == last_base {
                    i += 1;
                    continue;
                }
                last_base = base as i64;
            }
            j += 1;
            hashr = (hashr >> 2) | r[base];
            i += 1;
        }
        while i < len {
            let base = seqi(b, i);
            if squash {
                if base as i64 == last_base {
                    i += 1;
                    continue;
                }
                last_base = base as i64;
            }
            hashr = (hashr >> 2) | r[base];
            let hashrx = hashr ^ xor;
            let mut index = 0;
            if (minhashri > hashrx || (found_r < 2 && minhashrd > hashrx))
                && let Some(&v) = kh.get(&hashrx)
            {
                index = if uniq(v) { 2 } else { 1 };
            }
            found_r |= index;
            match index {
                2 => {
                    minhashri = hashrx;
                    minhashpri = i;
                }
                1 => {
                    minhashrd = hashrx;
                    minhashprd = i;
                }
                _ => {
                    if minhashr > hashrx {
                        minhashr = hashrx;
                        minhashpr = i;
                    }
                }
            }
            i += 1;
        }
        if minhashri != u64::MAX {
            minhashr = minhashri;
            minhashpr = minhashpri;
        } else if minhashrd != u64::MAX {
            minhashr = minhashrd;
            minhashpr = minhashprd;
        }
        // pick reverse if a better mapping
        if (minhashf > minhashr || (found_f == 0 && found_r != 0)) && (found_f == 0 || found_r != 0)
        {
            minhashf = minhashr;
            minhashpf = b.core.l_qseq - minhashpr + kmer - 2;
            dir = true;
        }
    }
    if let Some(&v) = kh.get(&minhashf) {
        minhashf = v & UNIQ_MASK;
    }
    *rev = dir;
    *pos = minhashpf;
    if minhashf == u64::MAX { 0 } else { minhashf }
}

/// `build_minhash_index(fn, kmer, window, no_squash)` over the sequences of a SAM/BAM file
/// or of a FASTA file read as records (`fastq_parse1`).
fn build_minhash_index(
    cx: &mut Cx<'_, '_, '_>,
    fname: &str,
    kmer: i32,
    window: i32,
    no_squash: bool,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> Result<KmerIdx, ()> {
    let mut inp = match HtsFile::open(fname, Some(stdin), None, &mut cx.log) {
        Ok(f) => f,
        Err(opaqs_hts::htsfile::OpenError(e)) => {
            // perror(fn)
            cx.eprint(format!("{fname}: {}\n", e.strerror()).as_bytes());
            return Err(());
        }
    };
    let mut kh = KmerIdx::new();
    let Ok(mut h) = inp.hdr_read(&mut cx.log) else {
        return Err(());
    };
    let mut b = Bam1::default();
    let mut tpos: u64 = 0;
    let r = loop {
        let r = inp.read1(&mut h, &mut b, &mut cx.log);
        if r < 0 {
            break r;
        }
        if b.core.l_qseq < window {
            continue;
        }
        let mut pos: i32 = 0;
        let mut end = false;
        while !end {
            let last_pos = pos;
            let hashf = minhash(
                &b,
                kmer,
                window,
                &mut pos,
                Some(&mut end),
                None,
                true,
                false,
                no_squash,
            );
            let existed = kh.contains_key(&hashf);
            let v = tpos
                .wrapping_add(i64::from(pos) as u64)
                .wrapping_add(u64::from(existed) << UNIQ_BIT);
            kh.insert(hashf, v);
            pos = last_pos.wrapping_add(kmer).max(pos.wrapping_add(1));
        }
        tpos = tpos.wrapping_add(b.core.l_qseq as u64);
    };
    if r < -1 {
        return Err(());
    }
    Ok(kh)
}

/// `comp[]` of `reverse_complement`.
const COMP: [u8; 256] = {
    let mut t = [b'N'; 256];
    let row4 = *b"@TVGHEFCDIHMLKNO";
    let row5 = *b"PQYSAABWXYZ[\\[^_";
    let row6 = *b"`tvghefcdijmlkno";
    let row7 = *b"pqysaabwxyz{|}~\x7f";
    let mut i = 0;
    while i < 16 {
        t[0x40 + i] = row4[i];
        t[0x50 + i] = row5[i];
        t[0x60 + i] = row6[i];
        t[0x70 + i] = row7[i];
        i += 1;
    }
    t
};

/// `reverse_complement(b)`: the sequence complemented and reversed (through its letters),
/// the qualities reversed, the reverse flag toggled.
fn reverse_complement(b: &mut Bam1) {
    let len = usize::try_from(b.core.l_qseq).unwrap_or(0);
    let so = b.seq_offset();
    let qo = b.qual_offset();
    if so + len.div_ceil(2) > b.data.len() || qo + len > b.data.len() {
        return;
    }
    let mut seq: Vec<u8> = (0..len).map(|i| SEQ_NT16_STR[seqi(b, i as i32)]).collect();
    if len > 0 {
        let (mut i, mut j) = (0usize, len - 1);
        while i < j {
            let tmp = seq[i];
            seq[i] = COMP[seq[j] as usize];
            seq[j] = COMP[tmp as usize];
            b.data.swap(qo + i, qo + j);
            i += 1;
            j -= 1;
        }
        if i == j {
            seq[i] = COMP[seq[i] as usize];
        }
    }
    for (i, &c) in seq.iter().enumerate() {
        let v = SEQ_NT16_TABLE[c as usize];
        let p = so + (i >> 1);
        let sh = (!i & 1) << 2;
        b.data[p] = (b.data[p] & (0xf0u8 >> sh)) | (v << sh);
    }
    b.core.flag ^= 0x10;
}

/// `worker_minhash`: the hash of each unplaced record kept in `pos`, `mpos` and `isize`.
fn worker_minhash(
    items: &mut [Item],
    kmer: i32,
    kh: Option<&KmerIdx>,
    try_rev: bool,
    no_squash: bool,
) {
    for it in items {
        let b = &mut it.b;
        if b.core.tid != -1 {
            continue;
        }
        let mut pos: i32 = 0;
        let mut rev = false;
        let mut mh = match kh {
            Some(k) => minhash_with_idx(b, kmer, k, &mut pos, &mut rev, try_rev, !no_squash),
            None => {
                let l = b.core.l_qseq;
                minhash(
                    b,
                    kmer,
                    l,
                    &mut pos,
                    None,
                    Some(&mut rev),
                    true,
                    try_rev,
                    no_squash,
                )
            }
        };
        if rev {
            reverse_complement(b);
        }
        if kh.is_none() {
            mh = mh.wrapping_add(1u64 << 30);
            pos = if 65535 - pos >= 0 { 65535 - pos } else { 0 };
        } else {
            mh = mh.wrapping_sub(i64::from(pos) as u64);
            pos = 0;
        }
        b.core.pos = ((mh >> 31) & 0x7fff_ffff) as i64;
        b.core.mpos = (mh & 0x7fff_ffff) as i64;
        b.core.isize = i64::from(pos);
    }
}

/// `sort_blocks(k, buf, ...)`: the order of the block, the places of its records in `items`;
/// the in-memory region list is `[(0, k)]`. C moves the (small) entries of its array; here the
/// records stay where they are. C sorts one block for each thread and leaves their merging to
/// `bam_merge_simple`; here the threads work on one sort, whose result is that of one
/// thread (also where the comparison of the heap is not that of the sort).
fn sort_block(
    items: &mut [Item],
    ord: Order,
    nref: usize,
    mh: &MinHashOpts<'_>,
    threads: usize,
) -> Vec<u32> {
    match ord.order {
        SamOrder::Coordinate => ks_radixsort(items, nref),
        // a longer name does not come from a BAM file; the count of `natural_key` is a byte
        SamOrder::QueryName if items.iter().all(|it| it.b.core.l_qname <= 256) => {
            let mut keys: Vec<NameKey> = (0..items.len() as u32)
                .map(|i| NameKey { start: [0; 2], i })
                .collect();
            sort_names(&mut keys, items, ord, threads);
            keys.iter().map(|k| k.i).collect()
        }
        _ => {
            if ord.order == SamOrder::MinHash {
                let part = items.len().div_ceil(threads * 4).max(256);
                for_each(threads, items.chunks_mut(part).collect(), |it| {
                    worker_minhash(it, mh.kmer, mh.idx, mh.try_rev, mh.no_squash);
                });
            }
            let mut perm: Vec<u32> = (0..items.len() as u32).collect();
            {
                let it: &[Item] = items;
                ks_mergesort_threads(&mut perm, threads, |&x, &y| {
                    item_lt(&it[x as usize], &it[y as usize], ord)
                });
            }
            perm
        }
    }
}

/// How many in-memory blocks C's `sort_blocks` makes of `k` records with `-@ n`.
fn blocks_of(k: usize, threads: i32) -> i32 {
    if threads < 2 || k < threads as usize * 64 {
        1
    } else {
        threads
    }
}

/// The minimiser settings a block sort needs.
struct MinHashOpts<'a> {
    kmer: i32,
    idx: Option<&'a KmerIdx>,
    try_rev: bool,
    no_squash: bool,
}

// ---------------------------------------------------------------- heap merging

/// The record of a heap entry: owned (read from a file) or one of the in-memory block.
#[derive(Debug, Default)]
enum Rec {
    #[default]
    None,
    Own(Box<Bam1>),
    Mem(usize),
}

/// `heap1_t`.
#[derive(Debug, Default)]
struct HeapEnt {
    i: usize,
    tid: u32,
    /// `pos:63`.
    pos: u64,
    rev: bool,
    idx: u64,
    rec: Rec,
    tag: Option<usize>,
    /// The key of an owned record (an in-memory one keeps its key in the block).
    key: Option<TcKey>,
    /// By name: the record's name as plain bytes in the order of `strnum_cmp`
    /// ([`natural_key`]), or of `strcmp`; made once, where C goes through two names at every
    /// comparison of the heap. Not there for a name longer than BAM allows.
    name: Vec<u8>,
    named: bool,
}

fn ent_rec<'a>(e: &'a HeapEnt, buf: &'a [Item]) -> Option<&'a Bam1> {
    match &e.rec {
        Rec::None => None,
        Rec::Own(b) => Some(b),
        Rec::Mem(k) => buf.get(*k).map(|it| &it.b),
    }
}

fn ent_key<'a>(e: &'a HeapEnt, buf: &'a [Item]) -> Option<&'a TcKey> {
    match &e.rec {
        Rec::Mem(k) => buf.get(*k).and_then(|it| it.key.as_deref()),
        _ => e.key.as_ref(),
    }
}

/// `heap_lt(a, b)`: true when `a` comes after `b` (the heap's root is the next record).
fn heap_lt(a: &HeapEnt, b: &HeapEnt, ord: Order, buf: &[Item]) -> bool {
    let Some(ra) = ent_rec(a, buf) else {
        return true;
    };
    let Some(rb) = ent_rec(b, buf) else {
        return false;
    };
    match ord.order {
        SamOrder::Coordinate => {
            if a.tid != b.tid {
                return a.tid > b.tid;
            }
            if a.pos != b.pos {
                return a.pos > b.pos;
            }
            if a.rev != b.rev {
                return a.rev && !b.rev;
            }
        }
        SamOrder::QueryName => {
            let t = if a.named && b.named {
                a.name.cmp(&b.name) as i32
            } else {
                strnum_cmp(raw_qname(ra), raw_qname(rb), ord.natural)
            };
            if t != 0 {
                return t > 0;
            }
            let (fa, fb) = (name_flag_key(ra.core.flag), name_flag_key(rb.core.flag));
            if fa != fb {
                return fa > fb;
            }
        }
        SamOrder::TagQueryName | SamOrder::TagCoordinate => {
            let t = cmp_by_tag(ra, a.tag, rb, b.tag, ord);
            if t != 0 {
                return t > 0;
            }
        }
        SamOrder::MinHash => {
            let t = cmp_by_minhash(ra, rb, ord);
            if t != 0 {
                return t > 0;
            }
        }
        SamOrder::TemplateCoordinate => {
            if let (Some(ka), Some(kb)) = (ent_key(a, buf), ent_key(b, buf)) {
                let t = cmp_template(ka, kb);
                if t != 0 {
                    return t > 0;
                }
            }
        }
    }
    if a.i != b.i {
        return a.i > b.i;
    }
    a.idx > b.idx
}

/// Fill the heap fields from the entry's record.
fn ent_set_pos(e: &mut HeapEnt, c: &opaqs_hts::record::Core, idx: &mut u64) {
    e.tid = c.tid as u32;
    e.pos = (c.pos.wrapping_add(1) as u64) & POS_BITS;
    e.rev = c.flag & BAM_FREVERSE != 0;
    e.idx = *idx;
    *idx += 1;
}

/// The name's key of the record `b` of a heap entry, for a merge by name: `name` and `named`
/// of the entry.
fn name_for_heap(b: &Bam1, ord: Order, name: &mut Vec<u8>) -> bool {
    name.clear();
    if ord.order != SamOrder::QueryName {
        return false;
    }
    let own = cstr(raw_qname(b));
    if own.len() > 255 {
        return false;
    }
    if ord.natural {
        let mut k: KeyBytes = [0; 512];
        let n = natural_key(own, &mut k);
        name.extend_from_slice(&k[..n]);
    } else {
        name.extend_from_slice(own);
    }
    true
}

fn ent_empty(e: &mut HeapEnt) {
    e.pos = HEAP_EMPTY;
    e.rec = Rec::None;
    e.tag = None;
    e.key = None;
}

/// `samtools_add_pg_line(h, arg_list, no_pg)` (ledger D2: this program's name).
pub(crate) fn add_pg_line(
    h: &mut SamHdr,
    arg_list: Option<&str>,
    no_pg: bool,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    if no_pg {
        return Ok(());
    }
    let vn = crate::VERSION;
    match arg_list {
        Some(cl) => h.add_pg(
            b"OpaqsRustySamtools",
            &[(b"VN", vn.as_bytes()), (b"CL", cl.as_bytes())],
            log,
        ),
        None => h.add_pg(b"OpaqsRustySamtools", &[(b"VN", vn.as_bytes())], log),
    }
}

/// `auto_index(fp, fn, header)`: false where C returns NULL (a message only when the
/// index cannot be set up).
#[allow(clippy::case_sensitive_file_extension_comparisons)] // C strcmp
pub(crate) fn auto_index(
    cx: &mut Cx<'_, '_, '_>,
    out: &mut SamOut<'_>,
    f: &str,
    h: &SamHdr,
) -> bool {
    if f.is_empty() || f == "-" {
        return false;
    }
    let mut min_shift = 14;
    let fn_idx = match f.find(HTS_IDX_DELIM) {
        Some(p) => {
            let i = f[p + HTS_IDX_DELIM.len()..].to_string();
            if i.len() >= 4 && i.ends_with(".bai") {
                min_shift = 0;
            }
            i
        }
        // idx_suffix(fp): "csi" for SAM and BAM, "crai" for CRAM, NULL for anything else
        None if matches!(out.kind, OutKind::Other | OutKind::Fastx) => return false,
        None if out.kind == OutKind::Cram => format!("{f}.crai"),
        None => format!("{f}.csi"),
    };
    if out.idx_init(h, min_shift, &fn_idx, &mut cx.log) < 0 {
        // a CRAM index that does not open leaves the errno of its open
        if let Some(e) = out.errno_event.take() {
            cx.errno = Some(e);
        }
        let e = cx.errno;
        cx.perr_errno(
            "auto_index",
            format!("failed to open index \"{fn_idx}\" for writing").as_bytes(),
            e,
        );
        return false;
    }
    true
}

/// `hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, BAM_BLOCK_SIZE)` on an input just opened: formats
/// that `hts_hfile` has no `hFILE` for (an empty file, BED, ...) get its warning. (For the
/// others the read buffer grows to 2 MiB, which changes nothing that can be seen.)
pub(crate) fn input_blksize(cx: &mut Cx<'_, '_, '_>, fp: &HtsFile<'_>) {
    use Format::{Bam, Bcf, Binary, Cram, Fasta, Fastq, Sam, Text, Vcf};
    if !matches!(
        fp.format.format,
        Binary | Bcf | Bam | Cram | Text | Vcf | Fastq | Fasta | Sam
    ) {
        cx.log
            .warning("hts_set_opt", "Cannot change block size for this format");
    }
}

/// The output format options of `--output-fmt` as the writer takes them.
pub(crate) fn out_fmt_of(ga: &GlobalArgs) -> OutFmt {
    OutFmt {
        format: ga.out.format.clone(),
        bgzf: ga.out.bgzf
            || matches!(
                ga.out.format.as_str(),
                "sam.gz" | "bam" | "bcf" | "fastq.gz" | "fq.gz" | "fasta.gz" | "fa.gz"
            ),
        specific: ga
            .out
            .specific
            .iter()
            .map(|o| (o.key.clone(), o.val.clone()))
            .collect(),
        pool: ga.pool().cloned(),
    }
}

/// `sam_open(fn, mode)` for a temporary file: no format options, the command's threads.
pub(crate) fn tmp_fmt_of(ga: &GlobalArgs) -> OutFmt {
    OutFmt {
        pool: ga.pool().cloned(),
        ..OutFmt::default()
    }
}

/// Open an output (`sam_open_format` + `hts_set_opt(HTS_OPT_BLOCK_SIZE, BAM_BLOCK_SIZE)`);
/// `Err` leaves its `errno` in `cx`.
pub(crate) fn open_out<'a>(
    cx: &mut Cx<'_, '_, '_>,
    fname: &str,
    mode: &str,
    fmt: &OutFmt,
    stdout: &'a mut dyn Write,
) -> Result<SamOut<'a>, ()> {
    let cap = crate::util::stdout_hfile_capacity();
    match SamOut::open_ext(
        fname,
        mode,
        fmt,
        Some(stdout),
        cap,
        Some(BAM_BLOCK_SIZE),
        &mut cx.log,
    ) {
        Ok(o) => Ok(o),
        Err(OpenOutError::Errno(e)) => {
            if e.is_some() {
                cx.errno = e;
            }
            Err(())
        }
    }
}

/// The parameters of `bam_merge_simple` that stay the same for a whole sort.
struct SimpleCfg<'a> {
    ord: Order,
    lib: Option<&'a LibLookup>,
    /// The options of the command, for the worker threads of its temporary files.
    ga: &'a GlobalArgs,
}

/// `heap_add_read`: the next record of entry `e` (a file or an in-memory region).
#[allow(clippy::too_many_arguments)]
fn heap_add_read(
    cx: &mut Cx<'_, '_, '_>,
    e: &mut HeapEnt,
    nfiles: usize,
    fps: &mut [HtsFile<'_>],
    in_mem: &mut [(usize, usize)],
    buf: &[Item],
    order: &[u32],
    idx: &mut u64,
    hout: &mut SamHdr,
    cfg: &SimpleCfg<'_>,
) -> Result<(), ()> {
    let i = e.i;
    let ord = cfg.ord;
    let mut res;
    let named;
    if i < nfiles {
        let Rec::Own(b) = &mut e.rec else {
            return Err(());
        };
        res = fps[i].read1(hout, b, &mut cx.log);
        cx.note_read(&mut fps[i]);
        if res >= 0 && ord.order == SamOrder::TemplateCoordinate {
            let empty = LibLookup::new();
            match template_coordinate_key(cx, b, cfg.lib.unwrap_or(&empty)) {
                Some(k) => e.key = Some(k),
                // the key could not be made: taken as the end of this file
                None => res = -1,
            }
        }
    } else {
        let r = &mut in_mem[i - nfiles];
        if r.0 < r.1 {
            if r.0.is_multiple_of(AHEAD) {
                fetch(buf, &order[r.0..r.1.min(r.0 + AHEAD)]);
            }
            e.rec = Rec::Mem(order[r.0] as usize);
            r.0 += 1;
            res = 0;
        } else {
            res = -1;
        }
    }
    if res >= 0 {
        let mut name = std::mem::take(&mut e.name);
        let (core, tag) = {
            let Some(b) = ent_rec(e, buf) else {
                return Err(());
            };
            named = name_for_heap(b, ord, &mut name);
            (
                b.core,
                if ord.is_tag() {
                    cx.aux_get(b, ord.tag)
                } else {
                    None
                },
            )
        };
        ent_set_pos(e, &core, idx);
        (e.name, e.named) = (name, named);
        if ord.is_tag() {
            e.tag = tag;
        } else if ord.order != SamOrder::TemplateCoordinate {
            e.tag = None;
            e.key = None;
        }
    } else if res == -1 {
        ent_empty(e);
    } else {
        return Err(());
    }
    Ok(())
}

/// `bam_merge_simple`: merge sorted temporary files and the in-memory block(s) into `out`.
/// `Err` after the message (where C prints one).
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn merge_simple(
    cx: &mut Cx<'_, '_, '_>,
    cfg: &SimpleCfg<'_>,
    out: &str,
    mode: &str,
    hout: &mut SamHdr,
    fns: &[String],
    num_in_mem: usize,
    in_mem: &mut [(usize, usize)],
    buf: &[Item],
    order: &[u32],
    cmd: &str,
    in_ga: Option<&GlobalArgs>,
    out_fmt: Option<&OutFmt>,
    arg_list: Option<&str>,
    no_pg: bool,
    write_index: bool,
    final_out: bool,
) -> Result<(), ()> {
    let n = fns.len();
    let heap_size = n + num_in_mem;
    let default_ga = GlobalArgs::default();
    let ga = in_ga.unwrap_or(&default_ga);
    let mut fps: Vec<HtsFile<'_>> = Vec::with_capacity(n);
    let mut heap: Vec<HeapEnt> = Vec::with_capacity(heap_size);
    let mut idx: u64 = 0;
    let ord = cfg.ord;
    // open each file, read the header and put the first read into the heap
    for i in 0..heap_size {
        if i < n {
            let fp = match sam_open_in(
                &fns[i],
                ga,
                opaqs_hts::hfile::StdinSource::Closed,
                &mut cx.log,
            ) {
                Ok(f) => f,
                Err(e) => {
                    cx.errno = Some(e);
                    cx.perr_errno(
                        cmd,
                        format!("fail to open \"{}\"", fns[i]).as_bytes(),
                        Some(e),
                    );
                    return Err(());
                }
            };
            input_blksize(cx, &fp);
            fps.push(fp);
            fps[i].set_threads(cfg.ga.pool());
            if fps[i].hdr_read(&mut cx.log).is_err() {
                cx.perr(
                    cmd,
                    format!("failed to read header from \"{}\"", fns[i]).as_bytes(),
                );
                return Err(());
            }
        }
        let mut e = HeapEnt {
            i,
            rec: if i < n {
                Rec::Own(Box::default())
            } else {
                Rec::None
            },
            ..HeapEnt::default()
        };
        if heap_add_read(
            cx, &mut e, n, &mut fps, in_mem, buf, order, &mut idx, hout, cfg,
        )
        .is_err()
        {
            cx.perr(
                cmd,
                format!(
                    "failed to read first record from \"{}\"",
                    fns.get(i).map_or("", String::as_str)
                )
                .as_bytes(),
            );
            return Err(());
        }
        heap.push(e);
    }
    // open the output file and write the header
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let default_fmt = tmp_fmt_of(cfg.ga);
    let Ok(mut fpout) = open_out(cx, out, mode, out_fmt.unwrap_or(&default_fmt), &mut sh) else {
        let e = cx.errno;
        cx.perr_errno(cmd, format!("failed to create \"{out}\"").as_bytes(), e);
        return Err(());
    };
    if add_pg_line(hout, arg_list, no_pg, &mut cx.log).is_err() {
        cx.perr(
            cmd,
            format!("failed to add PG line to the header of \"{out}\"").as_bytes(),
        );
        let _ = fpout.close_log(&mut cx.log);
        return Err(());
    }
    if let Err(e) = fpout.hdr_write_log(hout, &mut cx.log) {
        if e.is_some() {
            cx.errno = e;
        }
        let e = cx.errno;
        cx.perr_errno(
            cmd,
            format!("failed to write header to \"{out}\"").as_bytes(),
            e,
        );
        let _ = fpout.close_log(&mut cx.log);
        return Err(());
    }
    if write_index && !auto_index(cx, &mut fpout, out, hout) {
        let _ = fpout.close_log(&mut cx.log);
        return Err(());
    }
    // the merge
    let mut lt = |a: &HeapEnt, b: &HeapEnt| heap_lt(a, b, ord, buf);
    ks_heapmake(&mut heap, &mut lt);
    let mut failed = false;
    // Ledger D17: C loops `while (heap->pos != HEAP_EMPTY)`, and a record whose `pos` is -2
    // (only a damaged BAM has one) has exactly that heap position: C stops there, writes
    // none of the records still waiting and exits 0. The port ends when the root holds no
    // record, which is what the sentinel stands for.
    while let Some(rec) = ent_rec(&heap[0], buf) {
        let w = if ord.order == SamOrder::MinHash && rec.core.tid == -1 && final_out {
            // remove the cached minhash value
            let mut c = rec.clone();
            c.core.pos = -1;
            c.core.mpos = -1;
            c.core.isize = 0;
            fpout.write1(hout, &c, &mut cx.log)
        } else {
            fpout.write1(hout, rec, &mut cx.log)
        };
        if let Err(e) = w {
            if e.is_some() {
                cx.errno = e;
            }
            let e = cx.errno;
            cx.perr_errno(cmd, format!("failed writing to \"{out}\"").as_bytes(), e);
            failed = true;
            break;
        }
        let hi = heap[0].i;
        if heap_add_read(
            cx,
            &mut heap[0],
            n,
            &mut fps,
            in_mem,
            buf,
            order,
            &mut idx,
            hout,
            cfg,
        )
        .is_err()
        {
            let e = cx
                .errno
                .map_or_else(|| "Success".to_string(), Errno::strerror);
            cx.perr(
                cmd,
                format!(
                    "Error reading \"{}\" : {e}",
                    fns.get(hi).map_or("", String::as_str)
                )
                .as_bytes(),
            );
            failed = true;
            break;
        }
        let mut lt = |a: &HeapEnt, b: &HeapEnt| heap_lt(a, b, ord, buf);
        ks_heapadjust(0, heap_size, &mut heap, &mut lt);
    }
    if !failed && let Err(e) = fpout.settle() {
        cx.errno = Some(e);
        cx.perr_errno(
            cmd,
            format!("failed writing to \"{out}\"").as_bytes(),
            Some(e),
        );
        failed = true;
    }
    if failed {
        let _ = fpout.close_log(&mut cx.log);
        return Err(());
    }
    // clean up and close
    for (i, fp) in fps.into_iter().enumerate() {
        if fp.close() != 0 {
            let e = cx
                .errno
                .map_or_else(|| "Success".to_string(), Errno::strerror);
            cx.perr(
                cmd,
                format!("Error on closing \"{}\" : {e}", fns[i]).as_bytes(),
            );
        }
    }
    if write_index && let Err(e) = fpout.idx_save(&mut cx.log) {
        if e.is_some() {
            cx.errno = e;
        }
        let e = cx.errno;
        cx.perr_errno("merge", b"writing index failed", e);
        let _ = fpout.close_log(&mut cx.log);
        return Err(());
    }
    if fpout.close_log(&mut cx.log) < 0 {
        let e = cx.errno;
        cx.perr_errno(
            cmd,
            format!("error closing output file \"{out}\"").as_bytes(),
            e,
        );
        return Err(());
    }
    Ok(())
}

/// `write_buffer(fn, mode, l, buf, h, ...)`: the single sorted block straight to the output.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn write_buffer(
    cx: &mut Cx<'_, '_, '_>,
    fname: &str,
    mode: &str,
    items: &mut [Item],
    order: &[u32],
    h: &mut SamHdr,
    fmt: &OutFmt,
    clear_minhash: bool,
    arg_list: Option<&str>,
    no_pg: bool,
    write_index: bool,
) -> Result<(), ()> {
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let mut fp = open_out(cx, fname, mode, fmt, &mut sh)?;
    let r = (|| -> Result<(), ()> {
        add_pg_line(h, arg_list, no_pg, &mut cx.log)?;
        if let Err(e) = fp.hdr_write_log(h, &mut cx.log) {
            if e.is_some() {
                cx.errno = e;
            }
            return Err(());
        }
        if write_index && !auto_index(cx, &mut fp, fname, h) {
            return Err(());
        }
        for (i, &k) in order.iter().enumerate() {
            if i.is_multiple_of(AHEAD) {
                fetch(items, &order[i..order.len().min(i + AHEAD)]);
            }
            let b = &mut items[k as usize].b;
            if clear_minhash && b.core.tid == -1 {
                // remove the cached minhash value
                b.core.pos = -1;
                b.core.mpos = -1;
                b.core.isize = 0;
            }
            if let Err(e) = fp.write1(h, b, &mut cx.log) {
                if e.is_some() {
                    cx.errno = e;
                }
                return Err(());
            }
        }
        if let Err(e) = fp.settle() {
            cx.errno = Some(e);
            return Err(());
        }
        if write_index && let Err(e) = fp.idx_save(&mut cx.log) {
            if e.is_some() {
                cx.errno = e;
            }
            let e = cx.errno;
            cx.perr_errno("merge", b"writing index failed", e);
            return Err(());
        }
        Ok(())
    })();
    if r.is_err() {
        let _ = fp.close_log(&mut cx.log);
        return Err(());
    }
    if fp.close_log(&mut cx.log) < 0 {
        return Err(());
    }
    Ok(())
}

/// `set_sort_order(h, mapped)`: `@HD SO`, `GO` and `SS` for the order.
fn set_sort_order(cx: &mut Cx<'_, '_, '_>, h: &mut SamHdr, mapped: bool) -> Result<(), ()> {
    let ord = cx.ord;
    let nat = |n: bool| -> &'static [u8] {
        if n {
            b"queryname:natural"
        } else {
            b"queryname:lexicographical"
        }
    };
    let sstag: Vec<u8>;
    let (new_so, new_go, new_ss): (&[u8], Option<&[u8]>, Option<&[u8]>) = match ord.order {
        SamOrder::Coordinate => (b"coordinate", None, None),
        SamOrder::QueryName => (b"queryname", None, Some(nat(ord.natural))),
        SamOrder::MinHash => (
            if mapped { b"coordinate" } else { b"unsorted" },
            None,
            Some(if mapped {
                b"coordinate:minhash"
            } else {
                b"unsorted:minhash"
            }),
        ),
        SamOrder::TagQueryName | SamOrder::TagCoordinate => {
            // snprintf(sstag, 64, "unsorted:%c%c:%s", ...): a NUL tag character ends it
            let mut s = b"unsorted:".to_vec();
            s.extend_from_slice(&ord.tag);
            s.push(b':');
            s.extend_from_slice(if ord.order == SamOrder::TagQueryName {
                nat(ord.natural)
            } else {
                b"coordinate"
            });
            sstag = cstr(&s).to_vec();
            (b"unsorted", None, Some(&sstag))
        }
        SamOrder::TemplateCoordinate => (
            b"unsorted",
            Some(b"query"),
            Some(b"unsorted:template-coordinate"),
        ),
    };
    let mut pairs: Vec<(&[u8], &[u8])> = vec![(b"SO", new_so)];
    if let Some(go) = new_go {
        pairs.push((b"GO", go));
    }
    if let Some(ss) = new_ss {
        pairs.push((b"SS", ss));
    }
    // sam_hdr_update_sort: update @HD, or add one with VN first
    if h.update_hd(&pairs, &mut cx.log).is_err() {
        let mut add: Vec<(&[u8], &[u8])> = vec![(b"VN", SAM_FORMAT_VERSION)];
        add.extend_from_slice(&pairs);
        if h.add_line(*b"HD", &add, &mut cx.log).is_err() {
            let s = |v: &[u8]| String::from_utf8_lossy(v).into_owned();
            let msg = match (new_go, new_ss) {
                (None, None) => {
                    format!("failed to change sort order header to 'SO:{}'\n", s(new_so))
                }
                (None, Some(ss)) => format!(
                    "failed to change sort order header to 'SO:{} SS:{}'\n",
                    s(new_so),
                    s(ss)
                ),
                (Some(go), None) => format!(
                    "failed to change sort order header to 'SO:{} GO:{}'\n",
                    s(new_so),
                    s(go)
                ),
                (Some(go), Some(ss)) => format!(
                    "failed to change sort order header to 'SO:{} GO:{} SS:{}'\n",
                    s(new_so),
                    s(go),
                    s(ss)
                ),
            };
            cx.perr("sort", msg.as_bytes());
            return Err(());
        }
    }
    if new_go.is_none()
        && h.remove_tag_id(b"HD", b"", b"", b"GO", &mut cx.log)
            .is_err()
    {
        cx.perr("sort", b"failed to delete group order in header\n");
        return Err(());
    }
    if new_ss.is_none()
        && h.remove_tag_id(b"HD", b"", b"", b"SS", &mut cx.log)
            .is_err()
    {
        cx.perr("sort", b"failed to delete sub sort in header\n");
        return Err(());
    }
    Ok(())
}

/// The arguments of `bam_sort_core_ext`.
#[allow(clippy::struct_excessive_bools)] // the C function's parameters
struct SortArgs<'a> {
    minimiser_kmer: i32,
    try_rev: bool,
    no_squash: bool,
    fn_in: String,
    prefix: String,
    fnout: String,
    modeout: String,
    max_mem: u64,
    ga: &'a GlobalArgs,
    arg_list: Option<String>,
    no_pg: bool,
    write_index: bool,
    kmer_idx: Option<&'a KmerIdx>,
}

/// The temporary-file name of block `counter` (`%s.%.4d.bam`, `%s.%.4d-%.3d.bam`).
fn tmp_name(prefix: &str, counter: i32, tries: i32) -> String {
    if tries > 0 {
        format!("{prefix}.{counter:04}-{tries:03}.bam")
    } else {
        format!("{prefix}.{counter:04}.bam")
    }
}

/// `bam_sort_core_ext`: 0, or -1 after the message.
fn sort_core(
    cx: &mut Cx<'_, '_, '_>,
    a: &SortArgs<'_>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> i32 {
    let ord = cx.ord;
    let max_mem = a.max_mem;
    let mut fns: Vec<String> = Vec::new();
    let mut fp = match sam_open_in(&a.fn_in, a.ga, stdin, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.errno = Some(e);
            cx.perr_errno(
                "sort",
                format!("can't open \"{}\"", a.fn_in).as_bytes(),
                Some(e),
            );
            return -1;
        }
    };
    let ret = sort_core_open(cx, a, &mut fp, &mut fns, ord, max_mem);
    // err: the temporary files go, whatever happened
    for f in &fns {
        let _ = std::fs::remove_file(f);
    }
    let _ = fp.close();
    ret
}

/// The body of `bam_sort_core_ext` once the input is open; `fns` are the temporary files
/// still on disk (the caller removes them).
fn sort_core_open(
    cx: &mut Cx<'_, '_, '_>,
    a: &SortArgs<'_>,
    fp: &mut HtsFile<'_>,
    fns: &mut Vec<String>,
    ord: Order,
    max_mem: u64,
) -> i32 {
    input_blksize(cx, fp);
    let Ok(mut header) = fp.hdr_read(&mut cx.log) else {
        cx.perr(
            "sort",
            format!("failed to read header from \"{}\"", a.fn_in).as_bytes(),
        );
        return -1;
    };
    if let Some(e) = fp.errno() {
        cx.errno = Some(e);
    }
    // a reference longer than INT32_MAX: temporary files as BGZF SAM
    let nref = header.nref();
    let large_pos = (0..nref).any(|i| header.tid2len(i as i32) > i64::from(i32::MAX));
    if large_pos {
        let f = a.ga.out.format.as_str();
        let m = a.modeout.as_bytes();
        let compatible = f == "sam"
            || f == "sam.gz"
            || (f.is_empty() && m.first() == Some(&b'w') && matches!(m.get(1), Some(b'z') | None));
        if !compatible {
            cx.perr(
                "sort",
                b"output format is not compatible with very large references",
            );
            return -1;
        }
    }
    let lib = if ord.order == SamOrder::TemplateCoordinate {
        match lookup_libraries(&mut header, &mut cx.log) {
            Ok(l) => Some(l),
            Err(()) => return -1,
        }
    } else {
        None
    };
    // malloc(max_mem)
    if max_mem > MAX_MEM_ADDRESSABLE {
        cx.perr("sort", b"couldn't allocate memory for bam_mem");
        return -1;
    }
    let mh = MinHashOpts {
        kmer: a.minimiser_kmer,
        idx: a.kmer_idx,
        try_rev: a.try_rev,
        no_squash: a.no_squash,
    };
    let cfg = SimpleCfg {
        ord,
        lib: lib.as_ref(),
        ga: a.ga,
    };
    // `_max_mem * n_threads`; C's malloc may refuse what is too much, here that is a bound
    let n_threads = a.ga.nthreads.max(1);
    let max_mem = max_mem
        .saturating_mul(n_threads as u64)
        .min(MAX_MEM_ADDRESSABLE);
    let sorters = a.ga.pool().map_or(1, Pool::threads);
    let empty_lib = LibLookup::new();
    let mut items: Vec<Item> = Vec::new();
    // the records of the block before, whose memory the next ones are read into (a large one
    // is given back: the limit of `-m` counts what a record holds, not what it could)
    let mut used = Vec::new().into_iter();
    let mut bam_mem_offset: u64 = 0;
    let mut n_big_files = 0usize;
    let mut fn_counter: i32 = 0;
    let mut placed = false;
    let res = loop {
        let mut b = (used.next().map(|it: Item| it.b))
            .filter(|b| b.data.capacity() <= LARGE)
            .unwrap_or_default();
        let res = fp.read1(&mut header, &mut b, &mut cx.log);
        cx.note_read(fp);
        if res < 0 {
            break res;
        }
        placed |= b.core.tid >= 0;
        // will the record fit in the memory limit?
        let need = bam_mem_offset + SIZEOF_BAM1_T as u64 + b.data.len() as u64;
        let mem_full = if need < max_mem {
            bam_mem_offset = (need + 7) & !7;
            false
        } else {
            true
        };
        let mut it = Item {
            b,
            tag: None,
            key: None,
        };
        match ord.order {
            SamOrder::TagQueryName | SamOrder::TagCoordinate => {
                it.tag = cx.aux_get(&it.b, ord.tag);
            }
            SamOrder::TemplateCoordinate => {
                let Some(k) =
                    template_coordinate_key(cx, &it.b, lib.as_ref().unwrap_or(&empty_lib))
                else {
                    return -1;
                };
                it.key = Some(Box::new(k));
            }
            _ => {}
        }
        items.push(it);
        if mem_full {
            let order = sort_block(&mut items, ord, nref, &mh, sorters);
            let n_files = fns.len();
            let mut consolidate_from = n_files;
            if n_files - n_big_files >= MAX_TMP_FILES / 2 {
                consolidate_from = n_big_files;
            } else if n_files >= MAX_TMP_FILES {
                consolidate_from = 0;
            }
            let mut tries = 0;
            let mut name;
            let mut ok = false;
            loop {
                // Ledger D17: C sets the block's range once (sort_blocks), not per attempt.
                // A failed attempt (a taken name, EEXIST) has already moved the first
                // in-memory record into its heap before the output was opened, so C's retry
                // starts one record later: samtools 1.25 loses one record for every taken
                // name and still exits 0. The port starts every attempt at the block's first
                // record and loses nothing.
                let mut in_mem = [(0usize, items.len())];
                name = tmp_name(&a.prefix, fn_counter, tries);
                let srcs: Vec<String> = fns[consolidate_from..].to_vec();
                let mode = if large_pos { "wzx1" } else { "wbx1" };
                if merge_simple(
                    cx,
                    &cfg,
                    &name,
                    mode,
                    &mut header,
                    &srcs,
                    1,
                    &mut in_mem,
                    &items,
                    &order,
                    "sort",
                    None,
                    None,
                    None,
                    true,
                    false,
                    false,
                )
                .is_ok()
                {
                    ok = true;
                    break;
                }
                if cx.errno == Some(Errno::Exist) && tries < 1000 {
                    tries += 1;
                } else {
                    break;
                }
            }
            fn_counter += 1;
            if !ok {
                if cx.errno != Some(Errno::Exist) {
                    let _ = std::fs::remove_file(&name);
                }
                return -1;
            }
            if consolidate_from < n_files {
                for f in fns.drain(consolidate_from..) {
                    let _ = std::fs::remove_file(&f);
                }
                n_big_files = consolidate_from + 1;
            }
            fns.push(name);
            used = std::mem::take(&mut items).into_iter();
            bam_mem_offset = 0;
        }
    };
    if res != -1 {
        cx.perr("sort", b"truncated file. Aborting");
        return -1;
    }
    // sort the last records
    drop(used);
    let order = sort_block(&mut items, ord, nref, &mh, sorters);
    let num_in_mem = usize::from(!items.is_empty());
    // what C, sorting a block for each thread, says it merges
    let said_in_mem = if items.is_empty() {
        0
    } else {
        blocks_of(items.len(), n_threads)
    };
    // the order goes in now: it needs to know whether anything was placed
    if set_sort_order(cx, &mut header, placed).is_err() {
        return -1;
    }
    let ofmt = out_fmt_of(a.ga);
    if (!fns.is_empty() || said_in_mem > 1) && cx.log.verbose >= 2 {
        cx.eprint(
            format!(
                "[bam_sort_core] merging from {} files and {said_in_mem} in-memory blocks...\n",
                fns.len()
            )
            .as_bytes(),
        );
    }
    if fns.is_empty() {
        if write_buffer(
            cx,
            &a.fnout,
            &a.modeout,
            &mut items,
            &order,
            &mut header,
            &ofmt,
            a.minimiser_kmer != 0,
            a.arg_list.as_deref(),
            a.no_pg,
            a.write_index,
        )
        .is_err()
        {
            let e = cx.errno;
            cx.perr_errno(
                "sort",
                format!("failed to create \"{}\"", a.fnout).as_bytes(),
                e,
            );
            return -1;
        }
    } else {
        let mut in_mem = [(0usize, items.len())];
        let srcs = fns.clone();
        // Ledger D17: C reopens its temp files with the input options (bam_sort.c:1920), so
        // `filter=` runs a second time, on records it has already passed, and with `-M` on
        // records whose pos / mpos / isize now hold the cached minimiser hash: samtools 1.25
        // drops records that passed the filter and still exits 0. The port reads its temp
        // files back without the input filter, for every order.
        let mut tmp_ga = a.ga.clone();
        tmp_ga
            .inp
            .specific
            .retain(|o| o.key != "filter" && o.key != "FILTER");
        if merge_simple(
            cx,
            &cfg,
            &a.fnout,
            &a.modeout,
            &mut header,
            &srcs,
            num_in_mem,
            &mut in_mem,
            &items,
            &order,
            "sort",
            Some(&tmp_ga),
            Some(&ofmt),
            a.arg_list.as_deref(),
            a.no_pg,
            a.write_index,
            true,
        )
        .is_err()
        {
            return -1;
        }
    }
    // The program ends here: giving back the memory of every single record takes longer than
    // the end of the process, which gives back all of it at once.
    std::mem::forget(items);
    0
}

fn sort_usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools sort [options...] [in.bam]\n\
Options:\n\
\x20 -l INT     Set compression level, from 0 (uncompressed) to 9 (best)\n\
\x20 -u         Output uncompressed data (equivalent to -l 0)\n\
\x20 -m INT     Set maximum memory per thread; suffix K/M/G recognized [768M]\n\
\x20 -M         Use minimiser for clustering unaligned/unplaced reads\n\
\x20 -R         Do not use reverse strand (only compatible with -M)\n\
\x20 -K INT     Kmer size to use for minimiser [20]\n\
\x20 -I FILE    Order minimisers by their position in FILE FASTA\n\
\x20 -w INT     Window size for minimiser indexing via -I ref.fa [100]\n\
\x20 -H         Squash homopolymers when computing minimiser\n\
\x20 -n         Sort by read name (natural): cannot be used with samtools index\n\
\x20 -N         Sort by read name (ASCII): cannot be used with samtools index\n\
\x20 -t TAG     Sort by value of TAG. Uses position as secondary index (or read name if -n is set)\n\
\x20 -o FILE    Write final output to FILE rather than standard output\n\
\x20 -T PREFIX  Write temporary files to PREFIX.nnnn.bam\n\
\x20     --no-PG\n\
\x20              Do not add a PG line\n\
\x20     --template-coordinate\n\
\x20              Sort by template-coordinate\n",
    );
    sam_global_opt_help(fp, "-.O..@..");
}

/// `complain_about_memory_setting`.
fn complain_about_memory_setting(cx: &mut Cx<'_, '_, '_>, max_mem: u64) {
    let mut m = max_mem;
    let mut suffix = "";
    let nine_k: u64 = 9 << 10;
    if m > nine_k {
        m >>= 10;
        suffix = "K";
    }
    if m > nine_k {
        m >>= 10;
        suffix = "M";
    }
    cx.eprint(
        format!(
            "[bam_sort] -m setting ({m}{suffix} bytes) is less than the minimum required ({SORT_MIN_MEGS_PER_THREAD}M).\n\n\
Trying to run with -m too small can lead to the creation of a very large number\n\
of temporary files.  This may make sort fail due to it exceeding limits on the\n\
number of files it can have open at the same time.\n\n\
Please check your -m parameter.  It should be an integer followed by one of the\n\
letters K (for kilobytes), M (megabytes) or G (gigabytes).  You should ensure it\n\
is at least the minimum above, and much higher if you are sorting a large file.\n"
        )
        .as_bytes(),
    );
}

/// `stringify_argv(argc + 1, argv - 1)`: the program name and the (permuted) arguments,
/// tabs turned into spaces.
pub(crate) fn stringify_argv(prog: &str, argv: &[String]) -> String {
    let mut parts = vec![prog.to_string()];
    parts.extend(argv.iter().cloned());
    parts.join(" ").replace('\t', " ")
}

/// `sam_open_mode(mode + 1, fn, NULL)` after `strcpy(mode, "wb")`: `wb`, or `w` and the
/// letters of a known extension.
fn out_mode_for(fnout: &str) -> String {
    match crate::cmd::view::sam_open_mode(fnout) {
        Some(m) => format!("w{m}"),
        None => "wb".to_string(),
    }
}

/// The `-T` prefix as `bam_sort` makes it: the given one (every `-T` appended), else next
/// to `-o` (`.tmp`), else `.`; a directory gets `/samtools.PID.T.tmp`. Also the `errno`
/// its `stat` leaves when the prefix is no existing name (C prints it later, wherever a
/// `print_error_errno` follows a failure that sets none of its own).
fn tmp_prefix(given: &str, fnout: &str) -> (String, Option<Errno>) {
    let mut p = given.to_string();
    if p.is_empty() {
        if fnout == "-" {
            p.push('.');
        } else {
            let end = fnout.find(HTS_IDX_DELIM).unwrap_or(fnout.len());
            p.push_str(&fnout[..end]);
            p.push_str(".tmp");
        }
    }
    let stat = std::fs::metadata(&p);
    let errno = stat
        .as_ref()
        .err()
        .map(|e| opaqs_hts::hfile::linux_open_errno(std::path::Path::new(&p), e, false));
    if stat.is_ok_and(|m| m.is_dir()) {
        // ((unsigned) time(NULL)) ^ ((unsigned) clock()): only its last four digits are
        // used; this name is never compared (written from knowledge of time/clock)
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_secs() as u32);
        let c = std::time::Instant::now().elapsed().as_micros() as u32;
        if !p.ends_with('/') {
            p.push('/');
        }
        p.push_str(&format!(
            "samtools.{}.{}.tmp",
            std::process::id() as i32,
            (t ^ c) % 10000
        ));
    }
    (p, errno)
}

/// `bam_sort`.
pub fn sort_main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx {
        stdout: &stdout_cell,
        log: Log::new(&mut *io.stderr),
        errno: None,
        ord: Order {
            order: SamOrder::Coordinate,
            natural: true,
            tag: [0, 0],
        },
    };
    let mut max_mem: u64 = (SORT_DEFAULT_MEGS_PER_THREAD << 20) as u64;
    let mut level: i32 = -1;
    let mut no_pg = false;
    let mut order = SamOrder::Coordinate;
    let mut by_tag = false;
    let mut minimiser_kmer: i32 = 20;
    let mut try_rev = true;
    let mut sort_tag: Option<String> = None;
    let mut fnout = "-".to_string();
    let mut tmpprefix = String::new();
    let mut ga = GlobalArgs::default();
    let mut window: i32 = 100;
    let mut minimiser_ref: Option<String> = None;
    let mut no_squash = true;
    let mut natural = true;
    let mut lopts = global_lopts([b'-', 0, b'O', 0, 0, b'@']);
    lopts.extend([
        LongOpt::new("threads", Required, i32::from(b'@')),
        LongOpt::new("no-PG", No, 1),
        LongOpt::new("template-coordinate", No, 2),
    ]);
    let mut g = Getopt::new(
        argv,
        "l:m:nNo:O:T:@:t:MI:K:uRw:H",
        &lopts,
        io.posixly_correct,
    );
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x6f => fnout.clone_from(&oa), // 'o'
            0x4e | 0x6e => {
                // 'N' falls through to 'n'
                if c == 0x4e {
                    natural = false;
                }
                order = SamOrder::QueryName;
            }
            0x74 => {
                // 't'
                by_tag = true;
                sort_tag = Some(oa.clone());
            }
            0x6d => {
                // 'm': strtol(optarg, &q, 0) and a K/M/G suffix
                let b = oa.as_bytes();
                let (v, used) = opaqs_hts::record::strtol(b, 0);
                let mut m = v as u64;
                match b.get(used) {
                    Some(b'k' | b'K') => m <<= 10,
                    Some(b'm' | b'M') => m <<= 20,
                    Some(b'g' | b'G') => m <<= 30,
                    _ => {}
                }
                max_mem = m;
            }
            0x54 => tmpprefix.push_str(&oa), // 'T'
            0x6c => match parse_int_value(&oa) {
                Some(v) => level = v,
                None => {
                    cx.eprint(b"Invalid compression level\n");
                    sort_usage(cx.log.err());
                    return 1;
                }
            },
            0x75 => level = 0, // 'u'
            1 => no_pg = true,
            2 => order = SamOrder::TemplateCoordinate,
            0x4d => order = SamOrder::MinHash, // 'M'
            0x49 => {
                // 'I'
                order = SamOrder::MinHash;
                minimiser_ref = Some(oa.clone());
            }
            0x48 => no_squash = false, // 'H'
            0x77 => match parse_int_value(&oa) {
                Some(v) => window = v,
                None => {
                    cx.eprint(b"Invalid window\n");
                    sort_usage(cx.log.err());
                    return 1;
                }
            },
            0x52 => try_rev = false, // 'R'
            0x4b => match parse_int_value(&oa) {
                Some(v) => minimiser_kmer = v.clamp(1, 31),
                None => {
                    cx.eprint(b"Invalid kmer\n");
                    sort_usage(cx.log.err());
                    return 1;
                }
            },
            0x3f => {
                sort_usage(cx.log.err());
                return 1;
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    sort_usage(cx.log.err());
                    return 1;
                }
            }
        }
    }
    cx.ord.natural = natural;
    let mut kmer_idx: Option<KmerIdx> = None;
    if let Some(r) = &minimiser_ref {
        cx.eprint(b"Building index ... ");
        match build_minhash_index(
            &mut cx,
            r,
            minimiser_kmer,
            window,
            no_squash,
            io.stdin.reborrow(),
        ) {
            Ok(k) => kmer_idx = Some(k),
            Err(()) => return 1,
        }
        cx.eprint(b"done\n");
    }
    if by_tag {
        order = if order == SamOrder::QueryName {
            SamOrder::TagQueryName
        } else {
            SamOrder::TagCoordinate
        };
    }
    let operands: Vec<String> = g.operands().to_vec();
    let permuted: Vec<String> = g.argv().to_vec();
    let nargs = operands.len();
    if nargs == 0 && io.stdin_is_tty {
        let mut sh = Sh(&stdout_cell);
        sort_usage(&mut sh);
        return 0;
    } else if nargs >= 2 {
        if nargs == 2 {
            cx.eprint(
                b"[bam_sort] Use -T PREFIX / -o FILE to specify temporary and final output files\n",
            );
        }
        sort_usage(cx.log.err());
        return 1;
    }
    if ga.write_index && order != SamOrder::Coordinate && order != SamOrder::MinHash {
        cx.eprint(
            b"[W::bam_sort] Ignoring --write-index as it only works for position sorted files.\n",
        );
        ga.write_index = false;
    }
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], &permuted));
    if max_mem < (SORT_MIN_MEGS_PER_THREAD << 20) as u64 {
        complain_about_memory_setting(&mut cx, max_mem);
        return 1;
    }
    let mut modeout = out_mode_for(&fnout);
    if level >= 0 {
        modeout.push_str(&level.min(9).to_string());
    }
    let (prefix, stat_errno) = tmp_prefix(&tmpprefix, &fnout);
    if stat_errno.is_some() {
        cx.errno = stat_errno;
    }
    let tag = sort_tag.as_deref().map_or([0, 0], |t| {
        let b = t.as_bytes();
        let t0 = b.first().copied().unwrap_or(0);
        [
            t0,
            if t0 != 0 {
                b.get(1).copied().unwrap_or(0)
            } else {
                0
            },
        ]
    });
    cx.ord = Order {
        order,
        natural,
        tag: if matches!(order, SamOrder::TagCoordinate | SamOrder::TagQueryName) {
            tag
        } else {
            [0, 0]
        },
    };
    let sa = SortArgs {
        minimiser_kmer: if order == SamOrder::MinHash {
            minimiser_kmer
        } else {
            0
        },
        try_rev,
        no_squash,
        fn_in: operands.first().cloned().unwrap_or_else(|| "-".to_string()),
        prefix,
        fnout,
        modeout,
        max_mem,
        ga: &ga,
        arg_list,
        no_pg,
        write_index: ga.write_index,
        kmer_idx: kmer_idx.as_ref(),
    };
    let ret = sort_core(&mut cx, &sa, io.stdin.reborrow());
    i32::from(ret < 0)
}

// ---------------------------------------------------------------- merge

/// `MERGE_*` flags.
const MERGE_RG: i32 = 1;
const MERGE_UNCOMP: i32 = 2;
const MERGE_LEVEL1: i32 = 4;
const MERGE_FORCE: i32 = 8;
const MERGE_COMBINE_RG: i32 = 16;
const MERGE_COMBINE_PG: i32 = 32;

/// `merged_header_t`.
pub(crate) struct MergedHeader {
    pub hdr: SamHdr,
    out_rg: Vec<u8>,
    out_pg: Vec<u8>,
    out_co: Vec<u8>,
    rg_ids: HashSet<Vec<u8>>,
    pg_ids: HashSet<Vec<u8>>,
    have_hd: bool,
}

impl MergedHeader {
    /// `init_merged_header`.
    pub(crate) fn new() -> Self {
        Self {
            hdr: SamHdr::new(),
            out_rg: Vec::new(),
            out_pg: Vec::new(),
            out_co: Vec::new(),
            rg_ids: HashSet::new(),
            pg_ids: HashSet::new(),
            have_hd: false,
        }
    }
}

/// `trans_tbl_t`. A value of `None` is C's NULL: the tag is dropped (an unknown ID that
/// was reported once).
#[derive(Debug, Default)]
pub(crate) struct TransTbl {
    pub n_targets: i32,
    pub tid_trans: Vec<i32>,
    pub rg_trans: HashMap<Vec<u8>, Option<Vec<u8>>>,
    pub pg_trans: HashMap<Vec<u8>, Option<Vec<u8>>>,
    pub lost_coord_sort: bool,
}

/// `gen_unique_id(prefix, existing_ids, always_add_suffix, dest)`.
fn gen_unique_id(
    prefix: &[u8],
    existing: &HashSet<Vec<u8>>,
    always: bool,
    rng: &mut Rand48,
) -> Vec<u8> {
    if !always && !existing.contains(prefix) {
        return prefix.to_vec();
    }
    loop {
        let mut d = prefix.to_vec();
        d.extend_from_slice(format!("-{:08X}", rng.lrand48()).as_bytes());
        if !existing.contains(&d) {
            return d;
        }
    }
}

/// `trans_tbl_add_hd`.
fn trans_tbl_add_hd(
    cx: &mut Cx<'_, '_, '_>,
    m: &mut MergedHeader,
    tr: &mut SamHdr,
) -> Result<(), ()> {
    if m.have_hd {
        return Ok(());
    }
    let line = match tr.find_line_id(b"HD", b"", b"", &mut cx.log) {
        Err(()) => {
            cx.perr("merge", b"failed to get @HD line from header");
            return Err(());
        }
        Ok(None) => return Ok(()),
        Ok(Some(l)) => l,
    };
    if m.hdr.add_lines(&line, &mut cx.log).is_err() {
        cx.perr("merge", b"failed to add @HD line to new header");
        return Err(());
    }
    m.have_hd = true;
    Ok(())
}

/// `trans_tbl_add_sq`.
fn trans_tbl_add_sq(
    cx: &mut Cx<'_, '_, '_>,
    m: &mut MergedHeader,
    tr: &mut SamHdr,
    tbl: &mut TransTbl,
) -> Result<(), ()> {
    let mut min_tid: i32 = -1;
    tbl.n_targets = tr.nref() as i32;
    tbl.tid_trans = vec![0; tr.nref().max(1)];
    for i in 0..tbl.n_targets {
        let Ok(Some(sn)) = tr.find_tag_pos(b"SQ", i, b"SN", &mut cx.log) else {
            cx.perr(
                "merge",
                format!("failed to get @SQ SN #{} from header", i + 1).as_bytes(),
            );
            return Err(());
        };
        let mut trans_tid = m.hdr.name2tid(&sn, &mut cx.log);
        if trans_tid < -1 {
            cx.perr("merge", b"failed to lookup ref");
            return Err(());
        }
        let sns = String::from_utf8_lossy(&sn).into_owned();
        if trans_tid < 0 {
            let Ok(Some(line)) = tr.find_line_id(b"SQ", b"SN", &sn, &mut cx.log) else {
                cx.perr(
                    "merge",
                    format!("failed to get @SQ SN:{sns} from header").as_bytes(),
                );
                return Err(());
            };
            trans_tid = m.hdr.nref() as i32;
            if m.hdr.add_lines(&line, &mut cx.log).is_err() {
                cx.perr(
                    "merge",
                    format!("failed to add @SQ SN:{sns} to new header").as_bytes(),
                );
                return Err(());
            }
        }
        tbl.tid_trans[i as usize] = trans_tid;
        if trans_tid > min_tid {
            min_tid = trans_tid;
        } else {
            tbl.lost_coord_sort = true;
        }
    }
    Ok(())
}

/// `trans_rg_pg`: the translated header lines (`None` where C returns NULL).
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn trans_rg_pg(
    cx: &mut Cx<'_, '_, '_>,
    is_rg: bool,
    tr: &mut SamHdr,
    merge: bool,
    known: &mut HashSet<Vec<u8>>,
    id_map: &mut HashMap<Vec<u8>, Option<Vec<u8>>>,
    override_: Option<&[u8]>,
    rng: &mut Rand48,
) -> Option<Vec<Vec<u8>>> {
    let rec_type: &[u8] = if is_rg { b"RG" } else { b"PG" };
    let mut lines: Vec<Vec<u8>> = Vec::new();
    let num_ids = tr.count_lines(rec_type, &mut cx.log).ok()?;
    for i in 0..num_ids {
        let Ok(Some(orig_id)) = tr.find_tag_pos(rec_type, i as i32, b"ID", &mut cx.log) else {
            return None;
        };
        let mut not_found = !known.contains(&orig_id);
        let transformed: Vec<u8>;
        let id_changed;
        if let Some(ov) = override_ {
            transformed = cstr(ov).to_vec();
            not_found = !known.contains(&transformed);
            id_changed = true;
        } else if not_found || merge {
            transformed = orig_id.clone();
            id_changed = false;
        } else {
            transformed = gen_unique_id(&orig_id, known, true, rng);
            id_changed = true;
            not_found = true;
        }
        if not_found {
            let Ok(Some(mut line)) = tr.find_line_id(rec_type, b"ID", &orig_id, &mut cx.log) else {
                return None;
            };
            if id_changed {
                let Some(p) = find(&line, b"\tID:") else {
                    cx.perr(
                        "merge",
                        format!(
                            "failed to find ID in \"{}\"\n",
                            String::from_utf8_lossy(&line)
                        )
                        .as_bytes(),
                    );
                    return None;
                };
                let idp = p + 4;
                // `for (id_end = idp; *id_end >= '\n'; id_end++)`
                let id_end = line[idp..]
                    .iter()
                    .position(|&c| c < b'\n')
                    .map_or(line.len(), |q| idp + q);
                line.splice(idp..id_end, transformed.iter().copied());
            }
            lines.push(line);
            known.insert(transformed.clone());
        }
        id_map.insert(orig_id, Some(transformed));
    }
    // no RG lines in the file and an override: add one
    if is_rg
        && lines.is_empty()
        && let Some(ov) = override_
    {
        let t = gen_unique_id(cstr(ov), known, false, rng);
        let mut line = b"@RG\tID:".to_vec();
        line.extend_from_slice(&t);
        lines.push(line);
        known.insert(t.clone());
        id_map.insert(Vec::new(), Some(t));
    }
    Some(lines)
}

/// `finish_rg_pg`: fix the `PG:` (of `@RG`) / `PP:` (of `@PG`) cross-references and append
/// the lines to `out`.
fn finish_rg_pg(
    cx: &mut Cx<'_, '_, '_>,
    is_rg: bool,
    lines: Vec<Vec<u8>>,
    pg_map: &HashMap<Vec<u8>, Option<Vec<u8>>>,
    out: &mut Vec<u8>,
) {
    let search: &[u8] = if is_rg { b"\tPG:" } else { b"\tPP:" };
    for line in lines {
        let mut pos1 = 0;
        let mut pos2 = 0;
        let mut new_id: Option<&[u8]> = None;
        if let Some(p) = find(&line, search) {
            let id = p + 4;
            let end = line[id..]
                .iter()
                .position(|&c| c == b'\t')
                .map_or(line.len(), |q| id + q);
            let val = cstr(&line[id..end]);
            match pg_map.get(val) {
                None => {
                    let mut m = b"[W::finish_rg_pg] Tag ".to_vec();
                    m.extend_from_slice(&search[1..]);
                    m.extend_from_slice(val);
                    m.extend_from_slice(b" not found in @PG records\n");
                    cx.eprint(&m);
                }
                Some(v) => {
                    new_id = v.as_deref();
                    pos1 = id;
                    pos2 = end;
                }
            }
        }
        if pos1 != 0 {
            out.extend_from_slice(&line[..pos1]);
        }
        if let Some(n) = new_id {
            out.extend_from_slice(cstr(n));
        }
        out.extend_from_slice(cstr(&line[pos2..]));
        out.push(b'\n');
    }
}

/// `trans_tbl_init`.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn trans_tbl_init(
    cx: &mut Cx<'_, '_, '_>,
    m: &mut MergedHeader,
    tr: &mut SamHdr,
    tbl: &mut TransTbl,
    merge_rg: bool,
    merge_pg: bool,
    copy_co: bool,
    rg_override: Option<&[u8]>,
    rng: &mut Rand48,
) -> Result<(), ()> {
    *tbl = TransTbl::default();
    trans_tbl_add_hd(cx, m, tr)?;
    trans_tbl_add_sq(cx, m, tr, tbl)?;
    let rg_list = trans_rg_pg(
        cx,
        true,
        tr,
        merge_rg,
        &mut m.rg_ids,
        &mut tbl.rg_trans,
        rg_override,
        rng,
    )
    .ok_or(())?;
    let pg_list = trans_rg_pg(
        cx,
        false,
        tr,
        merge_pg,
        &mut m.pg_ids,
        &mut tbl.pg_trans,
        None,
        rng,
    )
    .ok_or(())?;
    finish_rg_pg(cx, true, rg_list, &tbl.pg_trans, &mut m.out_rg);
    finish_rg_pg(cx, false, pg_list, &tbl.pg_trans, &mut m.out_pg);
    if copy_co {
        let num_co = tr.count_lines(b"CO", &mut cx.log)?;
        for i in 0..num_co {
            let Ok(Some(l)) = tr.find_line_pos(b"CO", i as i32, &mut cx.log) else {
                return Err(());
            };
            m.out_co.extend_from_slice(&l);
            m.out_co.push(b'\n');
        }
    }
    Ok(())
}

/// `finish_merged_header`.
fn finish_merged_header(
    cx: &mut Cx<'_, '_, '_>,
    m: &mut MergedHeader,
    resetorder: bool,
) -> Result<(), ()> {
    if resetorder && m.have_hd {
        // reset the sort order to unsorted and remove GO, SS
        m.hdr.remove_tag_id(b"HD", b"", b"", b"SS", &mut cx.log)?;
        m.hdr.remove_tag_id(b"HD", b"", b"", b"GO", &mut cx.log)?;
        m.hdr.update_hd(&[(b"SO", b"unsorted")], &mut cx.log)?;
    }
    let (rg, pg, co) = (
        std::mem::take(&mut m.out_rg),
        std::mem::take(&mut m.out_pg),
        std::mem::take(&mut m.out_co),
    );
    m.hdr.add_lines(&rg, &mut cx.log)?;
    m.hdr.add_lines(&pg, &mut cx.log)?;
    m.hdr.add_lines(&co, &mut cx.log)?;
    Ok(())
}

/// `warn_missing_tag`.
fn warn_missing_tag(
    cx: &mut Cx<'_, '_, '_>,
    tag_type: &str,
    val: &[u8],
    qname: &[u8],
    tbl: &mut HashMap<Vec<u8>, Option<Vec<u8>>>,
) {
    let mut m = format!("[bam_translate] {tag_type} tag \"").into_bytes();
    m.extend_from_slice(val);
    m.extend_from_slice(b"\" on read \"");
    m.extend_from_slice(qname);
    m.extend_from_slice(
        b"\" encountered with no corresponding entry in header, tag lost. Unknown tags are only reported once per input file for each tag ID.\n",
    );
    cx.eprint(&m);
    tbl.entry(val.to_vec()).or_insert(None);
}

/// Ledger D4 (proposed): a reference id beyond the input's translation table. C indexes
/// `tid_trans` with it and reads outside the array; reachable when a BAM's header text names
/// more references than its binary list and the text is parsed only after `n_targets` was
/// taken (the second and later inputs).
const D4_TID_TRANS: &[u8] = b"samtools merge: a reference id beyond the header's translation table (samtools 1.25 reads outside its array here); refused\n";

/// `bam_translate(b, tbl)`.
fn bam_translate(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tbl: &mut TransTbl) -> Result<(), ()> {
    for which in [0, 1] {
        let t = if which == 0 { b.core.tid } else { b.core.mtid };
        if t >= 0 {
            let Some(&n) = tbl
                .tid_trans
                .get(t as usize)
                .filter(|_| t < tbl.n_targets.max(1))
            else {
                cx.eprint(D4_TID_TRANS);
                return Err(());
            };
            if which == 0 {
                b.core.tid = n;
            } else {
                b.core.mtid = n;
            }
        }
    }
    for (tag, name, is_rg) in [(*b"RG", "RG", true), (*b"PG", "PG", false)] {
        let Some(s) = cx.aux_get(b, tag) else {
            continue;
        };
        let decoded = bam_aux2z(&b.data, s).map(<[u8]>::to_vec);
        let table = if is_rg {
            &mut tbl.rg_trans
        } else {
            &mut tbl.pg_trans
        };
        match decoded.as_ref().and_then(|d| table.get(d).cloned()) {
            Some(translate) => {
                let _ = b.aux_del(s, &mut cx.log);
                if let Some(t) = translate {
                    let mut v = cstr(&t).to_vec();
                    v.push(0);
                    if let Err(e) = b.aux_append(&tag, b'Z', &v) {
                        cx.errno = Some(e);
                        cx.perr_errno("merge", b"Couldn't update RG/PG tags", Some(e));
                        return Err(());
                    }
                }
            }
            None => {
                if let Some(d) = decoded {
                    let q = b.qname().to_vec();
                    warn_missing_tag(cx, name, &d, &q, table);
                    let _ = b.aux_del(s, &mut cx.log);
                }
            }
        }
    }
    Ok(())
}

/// `rtrans_build(n, n_targets, translation_tbl)`: input tid for each (file, output tid),
/// `INT32_MIN` where the file has no such reference.
fn rtrans_build(n: usize, n_targets: usize, tbls: &[TransTbl]) -> Vec<i32> {
    let mut r = vec![i32::MIN; n * n_targets];
    for (i, t) in tbls.iter().enumerate().take(n) {
        for j in 0..usize::try_from(t.n_targets).unwrap_or(0) {
            let tt = t.tid_trans.get(j).copied().unwrap_or(-1);
            if tt != -1
                && let Some(slot) = r.get_mut(i * n_targets + tt as usize)
            {
                *slot = j as i32;
            }
        }
    }
    r
}

/// The name `-r` attaches to the records of one input: the base name without `.bam`,
/// `.sam` or `.cram`.
fn rg_from_filename(s: &str) -> Vec<u8> {
    let b = cstr(s.as_bytes());
    let mut l = b.len();
    if l > 4 && (b.ends_with(b".bam") || b.ends_with(b".sam")) {
        l -= 4;
    }
    // strcmp(s + l - 5, ".cram"): the whole rest of the string from there
    if l > 5 && &b[l - 5..] == b".cram" {
        l -= 5;
    }
    let mut j = l;
    while j > 0 && b[j - 1] != b'/' {
        j -= 1;
    }
    b[j..l].to_vec()
}

/// The inputs of `bam_merge_core2`.
struct MergeArgs<'a> {
    order: SamOrder,
    out: String,
    mode: String,
    headers: Option<String>,
    fns: Vec<String>,
    fn_idx: Option<Vec<Option<String>>>,
    fn_bed: Option<String>,
    flag: i32,
    reg: Option<String>,
    ga: &'a GlobalArgs,
    arg_list: Option<String>,
    no_pg: bool,
}

/// `bam_merge_core2`: 0, or -1 after the message.
fn merge_core(
    cx: &mut Cx<'_, '_, '_>,
    a: &MergeArgs<'_>,
    stdin: &mut opaqs_hts::hfile::StdinSource<'_>,
    rng: &mut Rand48,
) -> i32 {
    let cmd = "merge";
    let flag = a.flag;
    let mut merged = MergedHeader::new();
    // a pre-prepared header for the output?
    if let Some(hf) = &a.headers {
        let r = {
            let mut fph = match HtsFile::open(hf, Some(stdin.reborrow()), None, &mut cx.log) {
                Ok(f) => f,
                Err(opaqs_hts::htsfile::OpenError(e)) => {
                    cx.errno = Some(e);
                    cx.perr_errno(cmd, format!("cannot open \"{hf}\"").as_bytes(), Some(e));
                    return -1;
                }
            };
            fph.hdr_read(&mut cx.log)
        };
        let Ok(mut hin) = r else {
            cx.perr(
                cmd,
                format!("couldn't read headers from \"{hf}\"").as_bytes(),
            );
            cx.perr(cmd, b"Out of memory");
            return -1;
        };
        let mut dummy = TransTbl::default();
        if trans_tbl_init(
            cx,
            &mut merged,
            &mut hin,
            &mut dummy,
            flag & MERGE_COMBINE_RG != 0,
            flag & MERGE_COMBINE_PG != 0,
            true,
            None,
            rng,
        )
        .is_err()
        {
            return -1;
        }
    }
    let n = a.fns.len();
    // RG tags from the file names
    let rg: Vec<Vec<u8>> = if flag & MERGE_RG != 0 {
        a.fns.iter().map(|f| rg_from_filename(f)).collect()
    } else {
        vec![Vec::new(); n]
    };
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let mut dups: Vec<std::fs::File> = Vec::new();
    let n_dash = a.fns.iter().filter(|f| *f == "-").count();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(stdin.reborrow());
    let mut fps: Vec<HtsFile<'_>> = Vec::with_capacity(n);
    let mut hdrs: Vec<SamHdr> = Vec::with_capacity(n);
    let mut tbls: Vec<TransTbl> = Vec::with_capacity(n);
    let mut resetorder = false;
    let mut shared: Option<opaqs_hts::cram::refs::SharedRefs> = None;
    let r = (|| -> Result<(), ()> {
        for i in 0..n {
            let src = if a.fns[i] == "-" {
                match stdin_first.take() {
                    Some(s) => s,
                    None => dup_iter.next().map_or(
                        opaqs_hts::hfile::StdinSource::Closed,
                        opaqs_hts::hfile::StdinSource::File,
                    ),
                }
            } else {
                opaqs_hts::hfile::StdinSource::Closed
            };
            let fp = match sam_open_in(&a.fns[i], a.ga, src, &mut cx.log) {
                Ok(f) => f,
                Err(e) => {
                    cx.errno = Some(e);
                    cx.perr_errno(
                        cmd,
                        format!("fail to open \"{}\"", a.fns[i]).as_bytes(),
                        Some(e),
                    );
                    return Err(());
                }
            };
            input_blksize(cx, &fp);
            fps.push(fp);
            let Ok(mut hin) = fps[i].hdr_read(&mut cx.log) else {
                cx.perr(
                    cmd,
                    format!("failed to read header from \"{}\"", a.fns[i]).as_bytes(),
                );
                return Err(());
            };
            if let Some(e) = fps[i].errno() {
                cx.errno = Some(e);
            }
            let mut tbl = TransTbl::default();
            trans_tbl_init(
                cx,
                &mut merged,
                &mut hin,
                &mut tbl,
                flag & MERGE_COMBINE_RG != 0,
                flag & MERGE_COMBINE_PG != 0,
                true,
                (flag & MERGE_RG != 0).then_some(rg[i].as_slice()),
                rng,
            )?;
            let mut order_ok = true;
            if tbl.lost_coord_sort && matches!(a.order, SamOrder::Coordinate | SamOrder::MinHash) {
                cx.eprint(
                    format!(
                        "[bam_merge_core] Order of targets in file {} caused coordinate sort to be lost\n",
                        a.fns[i]
                    )
                    .as_bytes(),
                );
                order_ok = false;
                resetorder = true;
            }
            // bam_sort.c:1270-1290: an input whose targets translate as the first one's
            // shares the first CRAM input's reference table (CRAM_OPT_SHARED_REF: whole
            // sequences); the output's share (refs_out) is CRAM writing
            if let Some(t0) = tbls.first() {
                let k = usize::try_from(t0.n_targets).unwrap_or(0);
                if tbl.n_targets != t0.n_targets || tbl.tid_trans.get(..k) != t0.tid_trans.get(..k)
                {
                    order_ok = false;
                }
            }
            if order_ok {
                if shared.is_none() {
                    shared = fps[i].cram_refs();
                }
                if let Some(r) = &shared {
                    fps[i].cram_share_refs(r);
                }
            } else {
                shared = None;
            }
            hdrs.push(hin);
            tbls.push(tbl);
        }
        Ok(())
    })();
    if r.is_err() {
        return -1;
    }
    if !merged.have_hd {
        cx.eprint(b"[W::bam_merge_core2] No @HD tag found.\n");
    }
    if finish_merged_header(cx, &mut merged, resetorder).is_err() {
        return -1;
    }
    let mut hout = merged.hdr;
    // regions: the iterators start there
    let mut iters: Vec<Option<HtsItr>> = (0..n).map(|_| None).collect();
    if a.fn_bed.is_some() || a.reg.is_some() {
        let mut lreg = Vec::new();
        let mut region: (i32, i64, i64) = (0, 0, 0);
        let mut rtrans = Vec::new();
        if let Some(bed) = &a.fn_bed {
            // `-L -` reads fd 0 (gzdopen), unless an input "-" has taken it already
            let src = stdin_first
                .take()
                .unwrap_or(opaqs_hts::hfile::StdinSource::Closed);
            let h = match bed_read(bed, Some(src), &mut cx.log) {
                Ok(h) => h,
                Err(BedReadError::Errno(_)) => {
                    cx.eprint(
                        format!("[bam_merge_core2] Could not read BED file: \"{bed}\"\n")
                            .as_bytes(),
                    );
                    return -1;
                }
            };
            // zlib 1.4 (the reference's) sets errno to 0 before every read of the file
            // behind a gzFile, and bed_read reads at least once: what `stat` of the missing
            // output left is gone here (seen on the reference: the same run with -R keeps it)
            cx.errno = None;
            let mut h = h;
            bed_unify(&mut h);
            match bed_reglist(&h, ALL) {
                Some(l) if !l.is_empty() => lreg = l,
                _ => {
                    cx.eprint(b"[bam_merge_core2] Null or empty region list\n");
                    return -1;
                }
            }
        } else if let Some(reg) = &a.reg {
            rtrans = rtrans_build(n, hout.nref(), &tbls);
            let hr: &SamHdr = &hout;
            let getid = |nm: &[u8]| hr.name2tid_parsed(nm);
            match opaqs_hts::faidx::hts_parse_region(reg.as_bytes(), &getid, 0, &mut cx.log) {
                Ok((t, b, e, _)) => region = (t, b, e),
                Err(_) => {
                    cx.eprint(
                        format!("[bam_merge_core2] Badly formatted region or unknown reference name: \"{reg}\"\n")
                            .as_bytes(),
                    );
                    return -1;
                }
            }
        }
        let nref_out = hout.nref();
        for i in 0..n {
            let fn_idx = a.fn_idx.as_ref().map(|v| v.get(i).cloned().flatten());
            if let Some(None) = fn_idx {
                // `-b` before `-X`: C reads an index name it never stored (ledger D4, proposed)
                cx.eprint(b"samtools merge: -b with -X: samtools 1.25 has no index name for the files of the list (it writes past its name array); refused\n");
                return -1;
            }
            if a.fn_bed.is_some() {
                // CRAM: "EOF marker is absent" comes from sam_close, by the reader's last
                // state (a multi-region read can leave the end of the file behind)
                fps[i].defer_eof_warning();
            }
            let (loaded, e) = opaqs_hts::index::sam_index_load_fp(
                &mut fps[i],
                &a.fns[i],
                fn_idx.flatten().as_deref(),
                false,
                &mut cx.log,
            );
            // the index search's failed stat() calls leave errno behind
            if e.is_some() {
                cx.errno = e;
            }
            let Some(ix) = loaded else {
                cx.eprint(
                    format!(
                        "[bam_merge_core2] failed to load index for {}. Random alignment retrieval only works for indexed BAM or CRAM files.\n",
                        a.fns[i]
                    )
                    .as_bytes(),
                );
                return -1;
            };
            let mut mapped_tid = i32::MIN;
            let it = if a.fn_bed.is_some() {
                sam_itr_regions_fp(&ix, &mut fps[i], &mut hdrs[i], lreg.clone(), &mut cx.log)
            } else {
                mapped_tid = rtrans
                    .get(i * nref_out + region.0 as usize)
                    .copied()
                    .unwrap_or(i32::MIN);
                if mapped_tid == i32::MIN {
                    sam_itr_queryi_fp(Some(&ix), &mut fps[i], HTS_IDX_NONE, 0, 0, &mut cx.log)
                } else {
                    sam_itr_queryi_fp(
                        Some(&ix),
                        &mut fps[i],
                        mapped_tid,
                        region.1,
                        region.2,
                        &mut cx.log,
                    )
                }
            };
            let Some(it) = it else {
                let m = if let Some(bed) = &a.fn_bed {
                    format!(
                        "[bam_merge_core2] failed to get multi-region iterator {{{}, {bed}}}\n",
                        a.fns[i]
                    )
                } else if mapped_tid != i32::MIN {
                    format!(
                        "[bam_merge_core2] failed to get iterator over {{{}, {mapped_tid}, {}, {}}}\n",
                        a.fns[i], region.1, region.2
                    )
                } else {
                    format!(
                        "[bam_merge_core2] failed to get iterator over {{{}, HTS_IDX_NONE, 0, 0}}\n",
                        a.fns[i]
                    )
                };
                cx.eprint(m.as_bytes());
                return -1;
            };
            opaqs_hts::index::hts_idx_destroy(&mut fps[i], ix);
            iters[i] = Some(it);
        }
    }
    let lib = if a.order == SamOrder::TemplateCoordinate {
        match lookup_libraries(&mut hout, &mut cx.log) {
            Ok(l) => Some(l),
            Err(()) => {
                cx.perr(cmd, b"Out of memory");
                return -1;
            }
        }
    } else {
        None
    };
    let ord = cx.ord;
    let empty_lib = LibLookup::new();
    // the first read of each file into the heap
    let mut heap: Vec<HeapEnt> = Vec::with_capacity(n);
    let mut idx: u64 = 0;
    for i in 0..n {
        let mut b = Box::<Bam1>::default();
        let res = match &mut iters[i] {
            Some(it) => sam_itr_next(&mut fps[i], it, &mut hdrs[i], &mut b, &mut cx.log),
            None => fps[i].read1(&mut hdrs[i], &mut b, &mut cx.log),
        };
        cx.note_read(&mut fps[i]);
        let mut e = HeapEnt {
            i,
            ..HeapEnt::default()
        };
        if res >= 0 {
            if bam_translate(cx, &mut b, &mut tbls[i]).is_err() {
                return -1;
            }
            ent_set_pos(&mut e, &b.core, &mut idx);
            e.named = name_for_heap(&b, ord, &mut e.name);
            if ord.is_tag() {
                e.tag = cx.aux_get(&b, ord.tag);
            } else if ord.order == SamOrder::TemplateCoordinate {
                let Some(k) = template_coordinate_key(cx, &b, lib.as_ref().unwrap_or(&empty_lib))
                else {
                    return -1;
                };
                e.key = Some(k);
            }
            e.rec = Rec::Own(b);
        } else if res == -1 && iters[i].as_ref().is_none_or(|it| it.finished) {
            ent_empty(&mut e);
        } else {
            cx.perr(
                cmd,
                format!("failed to read first record from \"{}\"", a.fns[i]).as_bytes(),
            );
            return -1;
        }
        heap.push(e);
    }
    // the output and its header. Ledger D17: `merge -f -o X X Y` truncates X while it is
    // still being read (C keeps a small X only by the chance of its read buffer)
    let names: Vec<&str> = a.fns.iter().map(String::as_str).collect();
    if let Some(m) = crate::util::refuse_output(&a.out, a.ga.write_index, &names) {
        cx.perr(cmd, &m);
        return -1;
    }
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let ofmt = out_fmt_of(a.ga);
    let Ok(mut fpout) = open_out(cx, &a.out, &a.mode, &ofmt, &mut sh) else {
        let e = cx.errno;
        cx.perr_errno(cmd, format!("failed to create \"{}\"", a.out).as_bytes(), e);
        return -1;
    };
    if add_pg_line(&mut hout, a.arg_list.as_deref(), a.no_pg, &mut cx.log).is_err() {
        cx.perr(
            cmd,
            format!("failed to add PG line to the header of \"{}\"", a.out).as_bytes(),
        );
        let _ = fpout.close_log(&mut cx.log);
        return -1;
    }
    if let Err(e) = fpout.hdr_write_log(&hout, &mut cx.log) {
        if e.is_some() {
            cx.errno = e;
        }
        let e = cx.errno;
        cx.perr_errno(
            cmd,
            format!("failed to write header to \"{}\"", a.out).as_bytes(),
            e,
        );
        let _ = fpout.close_log(&mut cx.log);
        return -1;
    }
    if a.ga.write_index && !auto_index(cx, &mut fpout, &a.out, &hout) {
        let _ = fpout.close_log(&mut cx.log);
        return -1;
    }
    let empty: [Item; 0] = [];
    let mut name = Vec::new();
    let mut lt = |x: &HeapEnt, y: &HeapEnt| heap_lt(x, y, ord, &empty);
    ks_heapmake(&mut heap, &mut lt);
    // ledger D17, as in merge_simple: the end is "no record at the root", not the heap
    // position a record with `pos == -2` shares with HEAP_EMPTY
    loop {
        let hi = heap[0].i;
        let Rec::Own(b) = &mut heap[0].rec else {
            break;
        };
        if flag & MERGE_RG != 0 {
            if let Some(s) = cx.aux_get(b, *b"RG") {
                let _ = b.aux_del(s, &mut cx.log);
            }
            let mut v = rg[hi].clone();
            v.push(0);
            let _ = b.aux_append(b"RG", b'Z', &v);
        }
        if let Err(e) = fpout.write1(&hout, b, &mut cx.log) {
            if e.is_some() {
                cx.errno = e;
            }
            let e = cx.errno;
            cx.perr_errno(
                cmd,
                format!("failed writing to \"{}\"", a.out).as_bytes(),
                e,
            );
            let _ = fpout.close_log(&mut cx.log);
            return -1;
        }
        let j = match &mut iters[hi] {
            Some(it) => sam_itr_next(&mut fps[hi], it, &mut hdrs[hi], b, &mut cx.log),
            None => fps[hi].read1(&mut hdrs[hi], b, &mut cx.log),
        };
        cx.note_read(&mut fps[hi]);
        if j >= 0 {
            if bam_translate(cx, b, &mut tbls[hi]).is_err() {
                // goto fail: the output is never closed
                return -1;
            }
            let tag = if ord.is_tag() {
                cx.aux_get(b, ord.tag)
            } else {
                None
            };
            let key = if ord.order == SamOrder::TemplateCoordinate {
                let Some(k) = template_coordinate_key(cx, b, lib.as_ref().unwrap_or(&empty_lib))
                else {
                    return -1;
                };
                Some(k)
            } else {
                None
            };
            let core = b.core;
            let named = name_for_heap(b, ord, &mut name);
            let e = &mut heap[0];
            ent_set_pos(e, &core, &mut idx);
            e.named = named;
            std::mem::swap(&mut e.name, &mut name);
            if ord.order == SamOrder::TemplateCoordinate {
                e.key = key;
            } else {
                e.tag = tag;
            }
        } else if j == -1 && iters[hi].as_ref().is_none_or(|it| it.finished) {
            ent_empty(&mut heap[0]);
        } else {
            cx.perr(cmd, format!("\"{}\" is truncated", a.fns[hi]).as_bytes());
            // goto fail: the output is never closed (C leaves what its buffers held unwritten)
            return -1;
        }
        let mut lt = |x: &HeapEnt, y: &HeapEnt| heap_lt(x, y, ord, &empty);
        ks_heapadjust(0, n, &mut heap, &mut lt);
    }
    if let Err(e) = fpout.settle() {
        cx.errno = Some(e);
        cx.perr_errno(
            cmd,
            format!("failed writing to \"{}\"", a.out).as_bytes(),
            Some(e),
        );
        let _ = fpout.close_log(&mut cx.log);
        return -1;
    }
    if a.ga.write_index
        && let Err(e) = fpout.idx_save(&mut cx.log)
    {
        if e.is_some() {
            cx.errno = e;
        }
        let e = cx.errno;
        cx.perr_errno("merge", b"writing index failed", e);
        // goto fail: the output is never closed
        return -1;
    }
    for f in &mut fps {
        f.close_eof_warning(&mut cx.log);
    }
    drop(fps);
    if fpout.close_log(&mut cx.log) < 0 {
        let e = cx.errno;
        cx.perr_errno(
            cmd,
            format!("error closing output file \"{}\"", a.out).as_bytes(),
            e,
        );
        return -1;
    }
    0
}

fn merge_usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools merge [options] -o <out.bam> [options] <in1.bam> ... <inN.bam>\n\
\x20  or: samtools merge [options] <out.bam> <in1.bam> ... <inN.bam>\n\
\n\
Options:\n\
\x20 -n         Input files are sorted by read name (natural)\n\
\x20 -N         Input files are sorted by read name (ASCII)\n\
\x20 -t TAG     Input files are sorted by TAG value\n\
\x20 -r         Attach RG tag (inferred from file names)\n\
\x20 -u         Uncompressed BAM output\n\
\x20 -f         Overwrite the output BAM if exist\n\
\x20 -o FILE    Specify output file via option instead of <out.bam> argument\n\
\x20 -1         Compress level 1\n\
\x20 -l INT     Compression level, from 0 to 9 [-1]\n\
\x20 -R STR     Merge file in the specified region STR [all]\n\
\x20 -h FILE    Copy the header in FILE to <out.bam> [in1.bam]\n\
\x20 -c         Combine @RG headers with colliding IDs [alter IDs to be distinct]\n\
\x20 -p         Combine @PG headers with colliding IDs [alter IDs to be distinct]\n\
\x20 -s VALUE   Override random seed\n\
\x20 -b FILE    List of input BAM filenames, one per line [null]\n\
\x20 -X         Use customized index files\n\
\x20 -L FILE    Specify a BED file for multiple region filtering [null]\n\
\x20 --no-PG    do not add a PG line\n\
\x20 --template-coordinate Input files are sorted by template-coordinate\n",
    );
    sam_global_opt_help(fp, "-.O..@..");
}

/// `hts_readlines(fn, &n)`: the non-empty lines of a file (cut at a NUL), or of `:a,b,c`
/// when no such file opens; `None` where C returns NULL.
pub(crate) fn hts_readlines(
    cx: &mut Cx<'_, '_, '_>,
    fname: &str,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> Option<Vec<String>> {
    // bgzf_open(fn, "r") = hopen + bgzf_read_init
    let opened = opaqs_hts::hfile::hopen(fname, Some(stdin), &mut cx.log)
        .ok()
        .and_then(|hf| opaqs_hts::bgzfio::BgzfReader::new(hf, Some(fname), &mut cx.log).ok());
    let mut out = Vec::new();
    if let Some(mut fp) = opened {
        let mut s = Vec::new();
        loop {
            let ret = fp.getline(&mut s, &mut cx.log);
            if ret < 0 {
                if ret < -1 {
                    return None;
                }
                break;
            }
            if s.is_empty() {
                continue;
            }
            if out.is_empty() && is_utf16_text(&s) {
                cx.log.warning(
                    "hts_readlines",
                    format!("'{fname}' appears to be encoded as UTF-16"),
                );
            }
            // Ledger D18: C keeps the bytes of a name as they are (the Windows build then
            // reads them in the system's code page). This program carries names as UTF-8
            // text; a name that is not UTF-8 is refused, never rewritten into another name.
            let Ok(name) = std::str::from_utf8(cstr(&s)) else {
                cx.log.error(
                    "hts_readlines",
                    format!(
                        "'{fname}': a file name that is not valid UTF-8 is not supported in OpaqsRustySamtools"
                    ),
                );
                return None;
            };
            out.push(name.to_string());
        }
    } else {
        // read from the string ":a,b,c" (no such file); anything else is NULL
        let rest = fname.strip_prefix(':')?;
        for p in rest.split(',') {
            out.push(p.to_string());
        }
    }
    Some(out)
}

/// `is_utf16_text` (hts.c).
fn is_utf16_text(u: &[u8]) -> bool {
    let alternate_zeros = |v: &[u8]| v.iter().step_by(2).all(|&c| c == 0);
    (u.len() >= 6
        && ((u[0] == 0xfe && u[1] == 0xff && alternate_zeros(&u[2..]))
            || (u[0] == 0xff && u[1] == 0xfe && alternate_zeros(&u[3..]))))
        || (u.len() >= 8 && (alternate_zeros(u) || alternate_zeros(&u[1..])))
}

/// `bam_merge`.
pub fn merge_main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx {
        stdout: &stdout_cell,
        log: Log::new(&mut *io.stderr),
        errno: None,
        ord: Order {
            order: SamOrder::Coordinate,
            natural: true,
            tag: [0, 0],
        },
    };
    if argv.len() == 1 {
        let mut sh = Sh(&stdout_cell);
        merge_usage(&mut sh);
        return 0;
    }
    let mut flag = 0;
    let mut level: i32 = -1;
    let mut has_index_file = false;
    let mut fn_headers: Option<String> = None;
    let mut reg: Option<String> = None;
    let mut sort_tag: Option<String> = None;
    let mut fnout: Option<String> = None;
    // (long) time(NULL); never compared
    let mut random_seed: i64 = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    // `fn` as C keeps it: NULL until a realloc gives memory (realloc(p, 0) frees p and
    // returns NULL in glibc, realloc(NULL, 0) is malloc(0): written from knowledge)
    let mut fns: Vec<String> = Vec::new();
    let mut fn_is_null = true;
    let mut fn_bed: Option<String> = None;
    let mut no_pg = false;
    let mut order = SamOrder::Coordinate;
    let mut natural = true;
    let mut ga = GlobalArgs::default();
    let mut lopts = global_lopts([b'-', 0, b'O', 0, 0, b'@']);
    lopts.extend([
        LongOpt::new("threads", Required, i32::from(b'@')),
        LongOpt::new("no-PG", No, 1),
        LongOpt::new("template-coordinate", No, 2),
    ]);
    let mut g = Getopt::new(
        argv,
        "h:nNru1R:o:f@:l:cps:b:O:t:XL:",
        &lopts,
        io.posixly_correct,
    );
    let mut ret = 0;
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x72 => flag |= MERGE_RG,
            0x66 => flag |= MERGE_FORCE,
            0x68 => fn_headers = Some(oa),
            0x4e | 0x6e => {
                if c == 0x4e {
                    natural = false;
                }
                order = SamOrder::QueryName;
            }
            0x6f => fnout = Some(oa),
            0x74 => sort_tag = Some(oa),
            0x31 => {
                flag |= MERGE_LEVEL1;
                level = 1;
            }
            0x75 => {
                flag |= MERGE_UNCOMP;
                level = 0;
            }
            0x52 => reg = Some(oa),
            0x6c => match parse_int_value(&oa) {
                Some(v) => level = v,
                None => {
                    cx.eprint(b"Invalid compression level\n");
                    return 1;
                }
            },
            0x63 => flag |= MERGE_COMBINE_RG,
            0x70 => flag |= MERGE_COMBINE_PG,
            0x73 => match parse_long_value(&oa, 10) {
                Some(v) => random_seed = v,
                None => {
                    cx.eprint(b"Invalid random seed\n");
                    return 1;
                }
            },
            0x58 => has_index_file = true,
            0x4c => fn_bed = Some(oa),
            0x62 => {
                if has_index_file {
                    cx.eprint(b"Error: The -b option cannot be combined with -X\n");
                    return 1;
                }
                match hts_readlines(&mut cx, &oa, io.stdin.reborrow()) {
                    Some(list) => {
                        // fn = realloc(fn, (fn_size + nfiles) * sizeof(char *))
                        if fns.is_empty() && list.is_empty() && !fn_is_null {
                            return 1;
                        }
                        fn_is_null = false;
                        fns.extend(list);
                    }
                    None => {
                        cx.perr("merge", format!("Invalid file list \"{oa}\"").as_bytes());
                        ret = 1;
                    }
                }
            }
            1 => no_pg = true,
            2 => order = SamOrder::TemplateCoordinate,
            0x3f => {
                merge_usage(cx.log.err());
                return 1;
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    merge_usage(cx.log.err());
                    return 1;
                }
            }
        }
    }
    if sort_tag.is_some() {
        order = if order == SamOrder::QueryName {
            SamOrder::TagQueryName
        } else {
            SamOrder::TagCoordinate
        };
    }
    let operands: Vec<String> = g.operands().to_vec();
    let permuted: Vec<String> = g.argv().to_vec();
    let mut ops = &operands[..];
    if fnout.is_none() && !ops.is_empty() {
        fnout = Some(ops[0].clone());
        ops = &ops[1..];
    }
    let Some(fnout) = fnout else {
        cx.perr("merge", b"You must at least specify the output file");
        merge_usage(cx.log.err());
        return 1;
    };
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], &permuted));
    let mut rng = Rand48::default();
    rng.srand48(random_seed);
    if flag & MERGE_FORCE == 0 && fnout != "-" {
        // stat(fnout): a name that does not exist leaves its errno (printed later by a
        // print_error_errno whose failure sets none, e.g. auto_index)
        let st = std::fs::metadata(&fnout);
        if let Err(e) = &st {
            cx.errno = Some(opaqs_hts::hfile::linux_open_errno(
                std::path::Path::new(&fnout),
                e,
                false,
            ));
        }
        if st.is_ok_and(|m| m.is_file()) {
            cx.eprint(
                format!(
                    "[bam_merge] File '{fnout}' exists. Please apply '-f' to overwrite. Abort.\n"
                )
                .as_bytes(),
            );
            return 1;
        }
    }
    let nargcfiles = if has_index_file {
        if !ops.len().is_multiple_of(2) {
            cx.eprint(
                b"Odd number of filenames detected! Each BAM file should have an index file\n",
            );
            return 1;
        }
        ops.len() / 2
    } else {
        ops.len()
    };
    let fn_size = fns.len();
    let mut fn_idx: Option<Vec<Option<String>>> = None;
    if nargcfiles > 0 {
        fns.extend(ops[..nargcfiles].iter().cloned());
        if has_index_file {
            // memcpy(fn_idx + fn_size, ...): the names of the -b files are never stored
            let mut v: Vec<Option<String>> = vec![None; fn_size];
            v.extend(ops[nargcfiles..].iter().map(|s| Some(s.clone())));
            fn_idx = Some(v);
        }
    }
    if fn_size + nargcfiles < 1 {
        cx.perr(
            "merge",
            b"You must specify at least one (and usually two or more) input files",
        );
        merge_usage(cx.log.err());
        return 1;
    }
    if reg.is_some() && fn_bed.is_some() {
        cx.perr("merge", b"You must specify either a BED file or a region");
        return 1;
    }
    let mut mode = out_mode_for(&fnout);
    if level >= 0 {
        mode.push_str(&level.min(9).to_string());
    }
    let tag = sort_tag.as_deref().map_or([0, 0], |t| {
        let b = t.as_bytes();
        let t0 = b.first().copied().unwrap_or(0);
        [
            t0,
            if t0 != 0 {
                b.get(1).copied().unwrap_or(0)
            } else {
                0
            },
        ]
    });
    cx.ord = Order {
        order,
        natural,
        tag: if matches!(order, SamOrder::TagCoordinate | SamOrder::TagQueryName) {
            tag
        } else {
            [0, 0]
        },
    };
    let ma = MergeArgs {
        order,
        out: fnout,
        mode,
        headers: fn_headers,
        fns,
        fn_idx,
        fn_bed,
        flag,
        reg,
        ga: &ga,
        arg_list,
        no_pg,
    };
    // C: `if (bam_merge_core2(...) < 0) ret = 1;` and `return ret`: a list that could not be
    // read (`-b`, "Invalid file list") has set `ret` to 1 long before, and the merge of the
    // remaining inputs, even when it succeeds, does not take that back
    if merge_core(&mut cx, &ma, &mut io.stdin, &mut rng) < 0 {
        ret = 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `natural_key` in byte order is `strnum_cmp`, and `sort_names` gives the permutation of
    /// the C's merge sort: names with long common beginnings, numbers with leading zeros,
    /// bytes above 127, one name many times, names that start others. The first block is large
    /// enough for several threads. A heap entry's key decides as the names themselves do.
    #[test]
    fn name_keys_give_the_order_of_the_c_comparison() {
        let mut s = 0x2545_F491_4F6C_DD1Du64;
        let mut rnd = |n: usize| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as usize % n
        };
        for round in 0..40 {
            let starts: [&[u8]; 4] = [b"", b"A0091:121:HG:1:", b"A0091:121:HG:01:", b"CL100L2C0"];
            let alphabet: &[u8] = b"00012:9:/a\xc3~";
            let n = if round == 0 { 20_000 } else { rnd(400) + 2 };
            let items: Vec<Item> = (0..n)
                .map(|_| {
                    let mut name = starts[rnd(1 + round % 4)].to_vec();
                    name.extend((0..rnd(3 + round)).map(|_| alphabet[rnd(alphabet.len())]));
                    let extranul = 3 - name.len() % 4;
                    name.resize(name.len() + 1 + extranul, 0);
                    let mut it = Item::default();
                    it.b.core.l_qname = name.len() as u16;
                    it.b.core.l_extranul = extranul as u8;
                    it.b.core.flag = [0, 0x40, 0x80, 0x100, 0x900][rnd(5)];
                    it.b.data = name;
                    it
                })
                .collect();
            for natural in [true, false] {
                let ord = Order {
                    order: SamOrder::QueryName,
                    natural,
                    tag: [0; 2],
                };
                let mut want: Vec<u32> = (0..items.len() as u32).collect();
                ks_mergesort_threads(&mut want, 1, |&x, &y| {
                    item_lt(&items[x as usize], &items[y as usize], ord)
                });
                for threads in [1, 4] {
                    let mut keys: Vec<NameKey> = (0..items.len() as u32)
                        .map(|i| NameKey { start: [0; 2], i })
                        .collect();
                    sort_names(&mut keys, &items, ord, threads);
                    let got: Vec<u32> = keys.iter().map(|k| k.i).collect();
                    assert_eq!(got, want, "round {round}, natural {natural}, {threads}");
                }
                let ent = |k: usize, keyed: bool| {
                    let mut e = HeapEnt {
                        i: k,
                        rec: Rec::Mem(k),
                        ..HeapEnt::default()
                    };
                    e.named = keyed && name_for_heap(&items[k].b, ord, &mut e.name);
                    e
                };
                for k in 1..items.len().min(400) {
                    for (x, y) in [(k - 1, k), (k, k - 1), (0, k)] {
                        assert_eq!(
                            heap_lt(&ent(x, true), &ent(y, true), ord, &items),
                            heap_lt(&ent(x, false), &ent(y, false), ord, &items),
                            "{:?} {:?}",
                            items[x].b.qname(),
                            items[y].b.qname()
                        );
                    }
                }
            }
            for w in items.windows(2) {
                let (a, b) = (w[0].b.qname(), w[1].b.qname());
                let (mut ka, mut kb): (KeyBytes, KeyBytes) = ([0xFF; 512], [0xFF; 512]);
                let na = natural_key(a, &mut ka);
                let nb = natural_key(b, &mut kb);
                assert_eq!(
                    strnum_cmp(a, b, true).signum(),
                    ka[..na].cmp(&kb[..nb]) as i32,
                    "{a:?} {b:?}"
                );
            }
        }
    }

    #[test]
    fn natural_order_of_names() {
        let lt = |a: &str, b: &str| strnum_cmp(a.as_bytes(), b.as_bytes(), true) < 0;
        assert!(lt("a7b", "a12b"));
        assert!(lt("r1", "r01x"));
        assert!(lt("x", "x1"));
        assert_eq!(strnum_cmp(b"a007", b"a7", true), 0);
        assert!(lt("a07", "a8"));
        assert!(strnum_cmp(b"a12b", b"a7b", false) < 0);
        assert!(lt("AB", "Ab"));
    }

    #[test]
    fn molecular_identifiers_ignore_a_trailing_slash_letter() {
        assert_eq!(compare_mid(b"12/A", b"12/B"), 0);
        assert_eq!(compare_mid(b"12/A", b"12"), 0);
        assert_eq!(compare_mid(b"1", b"12"), -1);
        assert_eq!(compare_mid(b"13", b"12/A"), 1);
    }

    #[test]
    fn rg_names_come_from_the_base_name() {
        assert_eq!(rg_from_filename("a/b/c.bam"), b"c");
        assert_eq!(rg_from_filename("x.sam"), b"x");
        assert_eq!(rg_from_filename("d/y.cram"), b"y");
        assert_eq!(rg_from_filename("z.cram.bam"), b"z.cram");
        assert_eq!(rg_from_filename(".bam"), b".bam");
        assert_eq!(rg_from_filename("w\\v.bam"), b"w\\v");
    }

    #[test]
    fn mc_tags_give_the_mates_unclipped_ends() {
        assert_eq!(unclipped_other_start(100, b"5S10M"), 96);
        assert_eq!(unclipped_other_start(100, b"3H5S10M"), 96);
        assert_eq!(unclipped_other_end(100, b"5S10M3S\0"), 113);
        assert_eq!(unclipped_other_end(100, b"10M2D3S\0"), 115);
        // a value ending in digits: C reads on past the NUL (here: into the next tag, whose
        // 'X' and 'M' count one each)
        assert_eq!(unclipped_other_end(100, b"10M5\0XAZM\0"), 112);
    }

    fn cx_run<R>(f: impl FnOnce(&mut Cx<'_, '_, '_>) -> R) -> (R, String) {
        let mut out: Vec<u8> = Vec::new();
        let mut err: Vec<u8> = Vec::new();
        let r = {
            let cell: RefCell<&mut dyn Write> = RefCell::new(&mut out);
            let mut cx = Cx {
                stdout: &cell,
                log: Log::new(&mut err),
                errno: None,
                ord: Order {
                    order: SamOrder::Coordinate,
                    natural: true,
                    tag: [0, 0],
                },
            };
            f(&mut cx)
        };
        (r, String::from_utf8_lossy(&err).into_owned())
    }

    fn hdr_of(text: &str, log: &mut Log<'_>) -> SamHdr {
        let mut h = SamHdr::new();
        h.add_lines(text.as_bytes(), log).expect("header");
        h
    }

    // ---- test/merge/test_trans_tbl_init.c, the six cases

    const INIT_TEXT: &str = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\tSP:frog";

    /// setup_test + trans_tbl_init + finish_merged_header: (translate's text, nref, out's
    /// text, nref, the table).
    fn trans_case(
        init: &str,
        trans: &str,
        rg_override: Option<&[u8]>,
    ) -> (String, usize, String, usize, TransTbl) {
        let (r, err) = cx_run(|cx| {
            let mut rng = Rand48::default();
            rng.srand48(0x1234_330e);
            let mut m = MergedHeader::new();
            let mut bam0 = hdr_of(init, &mut cx.log);
            let mut dummy = TransTbl::default();
            trans_tbl_init(
                cx, &mut m, &mut bam0, &mut dummy, false, false, true, None, &mut rng,
            )
            .expect("populate");
            let mut tr = hdr_of(trans, &mut cx.log);
            let mut tbl = TransTbl::default();
            trans_tbl_init(
                cx,
                &mut m,
                &mut tr,
                &mut tbl,
                false,
                false,
                true,
                rg_override,
                &mut rng,
            )
            .expect("trans_tbl_init");
            finish_merged_header(cx, &mut m, false).expect("finish");
            let t = String::from_utf8_lossy(tr.str().expect("text")).into_owned();
            let o = String::from_utf8_lossy(m.hdr.str().expect("text")).into_owned();
            (t, tr.nref(), o, m.hdr.nref(), tbl)
        });
        assert_eq!(err, "", "stderr");
        r
    }

    #[test]
    fn c_test_trans_tbl_init_1() {
        let t1 = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\n";
        let (t, tn, o, on, tbl) = trans_case(INIT_TEXT, t1, None);
        assert_eq!((t.as_str(), tn), (t1, 1));
        assert_eq!(
            o,
            "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\tSP:frog\n"
        );
        assert_eq!(on, 1);
        assert_eq!(
            (tbl.n_targets, tbl.tid_trans[0], tbl.lost_coord_sort),
            (1, 0, false)
        );
    }

    #[test]
    fn c_test_trans_tbl_init_2() {
        let t2 = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:donkey\tLN:133\n@SQ\tSN:fish\tLN:133\n";
        let (t, tn, o, on, tbl) = trans_case(INIT_TEXT, t2, None);
        assert_eq!((t.as_str(), tn), (t2, 2));
        assert_eq!(
            o,
            "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\tSP:frog\n@SQ\tSN:donkey\tLN:133\n"
        );
        assert_eq!(on, 2);
        assert_eq!(
            (tbl.n_targets, tbl.tid_trans[0], tbl.tid_trans[1]),
            (2, 1, 0)
        );
        // not in the C test: donkey (new, 1) then fish (0) loses the coordinate order
        assert!(tbl.lost_coord_sort);
    }

    #[test]
    fn c_test_trans_tbl_init_3_to_6_leave_the_input_unchanged() {
        let t3 = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:donkey\tLN:133\n@SQ\tSN:fish\tLN:133\n@RG\tID:fish\tPU:trans\n";
        let (t, tn, o, _, _) = trans_case(INIT_TEXT, t3, None);
        assert_eq!((t.as_str(), tn), (t3, 2));
        assert!(o.ends_with("@RG\tID:fish\tPU:trans\n"), "{o}");
        // 4: an @RG of the same ID already in the output gets a random suffix
        let init4 =
            "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\tSP:frog\n@RG\tID:fish\tPU:out\n";
        let (t, tn, o, _, tbl) = trans_case(init4, t3, None);
        assert_eq!((t.as_str(), tn), (t3, 2));
        let new_id = tbl.rg_trans[&b"fish".to_vec()].clone().expect("mapped");
        assert!(
            new_id.starts_with(b"fish-") && new_id.len() == 13,
            "{new_id:?}"
        );
        assert!(o.contains("@RG\tID:fish\tPU:out\n@RG\tID:fish-"), "{o}");
        // 5: @PG lines and their PP: links follow the new IDs
        let t5 = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:donkey\tLN:133\n@SQ\tSN:fish\tLN:133\n@RG\tID:fish\tPU:trans\n@PG\tXX:dummy\tID:fish\tDS:trans\n@PG\tPP:fish\tID:hook\tDS:trans\n";
        let init5 = "@HD\tVN:1.4\tSO:unknown\n@SQ\tSN:fish\tLN:133\tSP:frog\n@RG\tID:fish\tPU:out\n@PG\tXX:dummyx\tID:fish\tDS:out\n@PG\tPP:fish\tID:hook\tDS:out\n";
        let (t, tn, o, _, tbl) = trans_case(init5, t5, None);
        assert_eq!((t.as_str(), tn), (t5, 2));
        let fish =
            String::from_utf8(tbl.pg_trans[&b"fish".to_vec()].clone().expect("pg")).expect("utf8");
        let hook =
            String::from_utf8(tbl.pg_trans[&b"hook".to_vec()].clone().expect("pg")).expect("utf8");
        assert!(
            o.contains(&format!("@PG\tXX:dummy\tID:{fish}\tDS:trans\n")),
            "{o}"
        );
        assert!(
            o.contains(&format!("@PG\tPP:{fish}\tID:{hook}\tDS:trans\n")),
            "{o}"
        );
        // 6: an RG override (merge -r)
        let (t, tn, o, _, tbl) = trans_case(INIT_TEXT, t5, Some(b"filename"));
        assert_eq!((t.as_str(), tn), (t5, 2));
        assert!(o.contains("@RG\tID:filename\tPU:trans\n"), "{o}");
        assert_eq!(tbl.rg_trans[&b"fish".to_vec()], Some(b"filename".to_vec()));
    }

    // ---- test/merge/test_bam_translate.c, the six cases

    fn translate_rec(aux: &[u8]) -> Bam1 {
        let mut data = b"123456789\0".to_vec();
        data.extend_from_slice(b"\x00\x00\x00\xA0");
        data.extend_from_slice(&[0; 5]);
        data.extend_from_slice(&[0xff; 10]);
        data.extend_from_slice(aux);
        Bam1 {
            core: opaqs_hts::record::Core {
                tid: 0,
                pos: 1334,
                qual: 10,
                l_qname: 10,
                n_cigar: 1,
                l_qseq: 10,
                mtid: -1,
                isize: -1,
                ..Default::default()
            },
            data,
        }
    }

    fn translate_tbl(rg: &[(&str, &str)], pg: &[(&str, &str)]) -> TransTbl {
        TransTbl {
            n_targets: 4,
            tid_trans: vec![5, 6, 7, 8],
            rg_trans: rg
                .iter()
                .map(|(k, v)| (k.as_bytes().to_vec(), Some(v.as_bytes().to_vec())))
                .collect(),
            pg_trans: pg
                .iter()
                .map(|(k, v)| (k.as_bytes().to_vec(), Some(v.as_bytes().to_vec())))
                .collect(),
            lost_coord_sort: false,
        }
    }

    fn translate(aux: &[u8], tbl: &mut TransTbl) -> (Bam1, String) {
        let mut b = translate_rec(aux);
        let (r, err) = cx_run(|cx| bam_translate(cx, &mut b, tbl));
        assert!(r.is_ok());
        (b, err)
    }

    #[test]
    fn c_test_bam_translate() {
        // 1: the tid is translated, nothing printed
        let (b, e) = translate(b"", &mut translate_tbl(&[], &[]));
        assert_eq!((b.core.tid, b.core.mtid, e.as_str()), (5, -1, ""));
        // 2: RG known
        let (b, e) = translate(
            b"RGZhello\0",
            &mut translate_tbl(&[("hello", "goodbye")], &[]),
        );
        assert_eq!((b.aux(), e.as_str()), (&b"RGZgoodbye\0"[..], ""));
        // 3: PG known
        let (b, e) = translate(
            b"PGZhello\0",
            &mut translate_tbl(&[], &[("hello", "goodbye")]),
        );
        assert_eq!((b.aux(), e.as_str()), (&b"PGZgoodbye\0"[..], ""));
        // 4: RG unknown: reported once, tag lost
        let mut t = translate_tbl(&[], &[]);
        let (b, e) = translate(b"RGZrg4hello\0", &mut t);
        assert_eq!(
            e,
            "[bam_translate] RG tag \"rg4hello\" on read \"123456789\" encountered with no corresponding entry in header, tag lost. Unknown tags are only reported once per input file for each tag ID.\n"
        );
        assert_eq!(b.aux(), b"");
        let (_, e) = translate(b"RGZrg4hello\0", &mut t);
        assert_eq!(e, "", "reported once");
        // 5: PG unknown
        let (b, e) = translate(b"PGZpg5hello\0", &mut translate_tbl(&[], &[]));
        assert!(e.starts_with("[bam_translate] PG tag \"pg5hello\" on read \"123456789\""));
        assert_eq!(b.aux(), b"");
        // 6: both known
        let (b, e) = translate(
            b"RGZhello\0PGZquail\0",
            &mut translate_tbl(&[("hello", "goodbye")], &[("quail", "bird")]),
        );
        assert_eq!((b.aux(), e.as_str()), (&b"RGZgoodbye\0PGZbird\0"[..], ""));
    }

    // ---- test/merge/test_rtrans_build.c

    #[test]
    fn c_test_rtrans_build() {
        let tbl = [
            TransTbl {
                n_targets: 2,
                tid_trans: vec![0, 1],
                ..TransTbl::default()
            },
            TransTbl {
                n_targets: 2,
                tid_trans: vec![1, 2],
                ..TransTbl::default()
            },
        ];
        let r = rtrans_build(2, 3, &tbl);
        assert_eq!(r, vec![0, 1, i32::MIN, i32::MIN, 0, 1]);
    }

    #[test]
    fn unique_ids_follow_lrand48() {
        let mut rng = Rand48::default();
        rng.srand48(1);
        let mut known = HashSet::new();
        known.insert(b"x".to_vec());
        let id = gen_unique_id(b"x", &known, false, &mut rng);
        let mut r2 = Rand48::default();
        r2.srand48(1);
        assert_eq!(id, format!("x-{:08X}", r2.lrand48()).into_bytes());
        assert_eq!(gen_unique_id(b"y", &known, false, &mut rng), b"y");
    }

    #[test]
    fn memory_accounting_rounds_records_to_eight_bytes() {
        // two records of l_data 20 under -m 210: 80+20 -> 104, then 104+80+20 = 204 < 210
        let mut off: u64 = 0;
        let mut fits = |l: u64, max: u64| {
            let need = off + SIZEOF_BAM1_T as u64 + l;
            if need < max {
                off = (need + 7) & !7;
                true
            } else {
                false
            }
        };
        assert!(fits(20, 210));
        assert!(fits(20, 210));
        assert!(!fits(1, 210));
    }
}
