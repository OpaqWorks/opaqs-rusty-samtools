//! Region iterators over an indexed BAM / BGZF SAM (htslib 1.25 `hts.c`: `hts_itr_off`,
//! `reg2bins`, `hts_itr_query`, `hts_itr_querys`, `hts_itr_next`, `reg2intervals`,
//! `hts_itr_multi_bam`, `hts_itr_regions`, `hts_itr_multi_next`, `hts_parse_reg64`,
//! `hts_parse_reg`; `sam.c`: `sam_itr_queryi`, `sam_itr_querys`, `sam_itr_regions`,
//! `sam_readrec`, `sam_itr_next`).
//!
//! The chunk lists are sorted with htslib's own `ks_introsort` (not stable), so equal keys
//! end up in the order the C program sees them; the region list is sorted with a stable
//! sort, as glibc's `qsort` (a merge sort) sorts it.
use crate::faidx::hts_parse_region;
use crate::header::SamHdr;
use crate::htsfile::HtsFile;
use crate::idxbuild::{Bins, IdxBuild, bin_first, bin_level, bin_parent, introsort_by};
use crate::index::Index;
use crate::khash::KhInt;
use crate::log::{Errno, Log};
use crate::record::{Bam1, HTS_POS_MAX};

/// `HTS_IDX_NOCOOR`.
pub const HTS_IDX_NOCOOR: i32 = -2;
/// `HTS_IDX_START`.
pub const HTS_IDX_START: i32 = -3;
/// `HTS_IDX_REST`.
pub const HTS_IDX_REST: i32 = -4;
/// `HTS_IDX_NONE`.
pub const HTS_IDX_NONE: i32 = -5;

/// `HTS_PARSE_THOUSANDS_SEP`.
pub const HTS_PARSE_THOUSANDS_SEP: i32 = 1;

/// `hts_pair64_max_t`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OffMax {
    pub u: u64,
    pub v: u64,
    pub max: u64,
}

/// `hts_reglist_t`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RegList {
    /// The region's name (`reg`), `None` when only `tid` is set.
    pub reg: Option<Vec<u8>>,
    /// `intervals` as (beg, end).
    pub intervals: Vec<(i64, i64)>,
    pub tid: i32,
    pub min_beg: i64,
    pub max_end: i64,
}

/// `hts_itr_t`.
#[derive(Debug, Clone, Default)]
pub struct HtsItr {
    /// `is_cram`: the iterator reads a CRAM file through its reader's range.
    pub is_cram: bool,
    pub read_rest: bool,
    pub finished: bool,
    pub multi: bool,
    pub nocoor: bool,
    pub tid: i32,
    pub beg: i64,
    pub end: i64,
    pub curr_tid: i32,
    pub curr_beg: i64,
    pub curr_end: i64,
    pub curr_reg: i32,
    pub curr_intv: i32,
    pub curr_off: u64,
    pub nocoor_off: u64,
    pub i: i32,
    pub off: Vec<OffMax>,
    /// `bins.a[0..bins.n]`.
    pub bins: Vec<i32>,
    pub reg_list: Vec<RegList>,
}

/// `META_BIN(idx)`.
fn meta_bin(idx: &IdxBuild) -> u32 {
    idx.n_bins.wrapping_add(1) as u32
}

fn bidx(idx: &IdxBuild, tid: i32) -> Option<&KhInt<Bins>> {
    let t = usize::try_from(tid).ok()?;
    idx.bidx.get(t)?.as_ref()
}

/// `hts_idx_maxpos`.
fn idx_maxpos(idx: &IdxBuild) -> i64 {
    crate::idxbuild::bin_maxpos(idx.min_shift, idx.n_lvls)
}

/// `hts_itr_off(idx, tid)`.
pub fn hts_itr_off(idx: &IdxBuild, tid: i32) -> u64 {
    let n = usize::try_from(idx.n).unwrap_or(0);
    let mb = meta_bin(idx);
    let mut off0 = u64::MAX;
    match tid {
        HTS_IDX_START => {
            for i in 0..n {
                let Some(b) = idx.bidx.get(i).and_then(Option::as_ref) else {
                    // kh_get on a NULL table returns 0 == kh_end
                    continue;
                };
                let k = b.get(mb);
                if k == b.end() || b.val(k).list.is_empty() {
                    continue;
                }
                if off0 > b.val(k).list[0].u {
                    off0 = b.val(k).list[0].u;
                }
            }
            if off0 == u64::MAX && idx.n_no_coor != 0 {
                off0 = 0;
            }
        }
        HTS_IDX_NOCOOR => {
            for i in 0..n {
                let Some(b) = idx.bidx.get(i).and_then(Option::as_ref) else {
                    continue;
                };
                let k = b.get(mb);
                if k != b.end()
                    && !b.val(k).list.is_empty()
                    && (off0 == u64::MAX || off0 < b.val(k).list[0].v)
                {
                    off0 = b.val(k).list[0].v;
                }
            }
            if off0 == u64::MAX && idx.n_no_coor != 0 {
                off0 = 0;
            }
        }
        HTS_IDX_REST | HTS_IDX_NONE => off0 = 0,
        _ => {}
    }
    off0
}

/// `reg2bins` (narrow and wide forms): the bins of `bidx` that overlap [beg, end).
pub fn reg2bins(
    beg: i64,
    end: i64,
    itr: &mut HtsItr,
    min_shift: i32,
    n_lvls: i32,
    bidx: &KhInt<Bins>,
) -> i32 {
    let mut s = min_shift + (n_lvls << 1) + n_lvls;
    let mut end = end;
    if end >= 1i64.wrapping_shl(s as u32) {
        end = 1i64.wrapping_shl(s as u32);
    }
    if beg >= end {
        return 0;
    }
    let end1 = end - 1;
    let mut reg_bin_count: u64 = 0;
    for _ in 0..=n_lvls {
        reg_bin_count = reg_bin_count
            .wrapping_add((end1.wrapping_shr(s as u32) - beg.wrapping_shr(s as u32) + 1) as u64);
        s -= 3;
    }
    let hash_bin_count = u64::from(bidx.end());
    if reg_bin_count < hash_bin_count {
        // reg2bins_narrow
        let mut s = min_shift + (n_lvls << 1) + n_lvls;
        let end = end - 1;
        let mut t: i32 = 0;
        for l in 0..=n_lvls {
            let b = i64::from(t) + beg.wrapping_shr(s as u32);
            let e = i64::from(t) + end.wrapping_shr(s as u32);
            // `int i` in C
            let mut i = b as i32;
            while i64::from(i) <= e {
                if bidx.get(i as u32) != bidx.end() {
                    itr.bins.push(i);
                }
                i += 1;
            }
            s -= 3;
            t += 1i32.wrapping_shl(((l << 1) + l) as u32);
        }
    } else {
        // reg2bins_wide
        let max_shift = i64::from(3 * n_lvls + min_shift);
        let end = end - 1;
        let beg = beg.max(0);
        for i in 0..bidx.end() {
            if !bidx.exist(i) {
                continue;
            }
            let bin = i64::from(bidx.key(i));
            let level = bin_level(bin as i32);
            if level > n_lvls {
                continue;
            }
            let first = i64::from(bin_first(level));
            let sh = (max_shift - 3 * i64::from(level)) as u32;
            let beg_at_level = first + beg.wrapping_shr(sh);
            let end_at_level = first + end.wrapping_shr(sh);
            if beg_at_level <= bin && bin <= end_at_level {
                itr.bins.push(bin as i32);
            }
        }
    }
    itr.bins.len() as i32
}

/// The `min_off` / `max_off` computation shared by `hts_itr_query` and
/// `hts_itr_multi_bam`.
fn min_max_off(idx: &IdxBuild, tid: i32, bidx: &KhInt<Bins>, beg: i64, end: i64) -> (u64, u64) {
    let mb = meta_bin(idx);
    let k = bidx.get(mb);
    let unmapped: u32 = if k != bidx.end() && bidx.val(k).list.len() > 1 {
        bidx.val(k).list[1].v as u32
    } else {
        1
    };
    let idx_maxpos = idx_maxpos(idx);
    let rel_off = (beg.wrapping_shr(idx.min_shift as u32)) as u32;
    // compute min_off
    let mut bin = bin_first(idx.n_lvls).wrapping_add(rel_off as i32);
    let mut k;
    loop {
        k = bidx.get(bin as u32);
        // (at bin 0 at once: an index without levels that lacks it; C goes on below 0)
        if k != bidx.end() || bin <= 0 {
            break;
        }
        let first = (bin_parent(bin) << 3) + 1;
        if bin > first {
            bin -= 1;
        } else {
            bin = bin_parent(bin);
        }
        if bin == 0 {
            break;
        }
    }
    if bin == 0 {
        k = bidx.get(0);
    }
    let mut min_off = if k == bidx.end() { 0 } else { bidx.val(k).loff };
    let lidx = &idx.lidx[tid as usize];
    if !lidx.offset.is_empty() && i64::from(rel_off) < lidx.n {
        let lo = &lidx.offset;
        if min_off < lo[rel_off as usize] {
            min_off = lo[rel_off as usize];
        }
        if unmapped != 0 {
            // unmapped reads are not covered by the linear index, so search backwards
            // for a smaller offset (`int tmp_off`)
            let mut tmp_off = rel_off as i32 - 1;
            while tmp_off >= 0 {
                if lo[tmp_off as usize] < min_off {
                    min_off = lo[tmp_off as usize];
                    break;
                }
                tmp_off -= 1;
            }
            if k != bidx.end() && (min_off < bidx.val(k).loff || tmp_off < 0) {
                min_off = bidx.val(k).loff;
            }
        }
    } else if unmapped != 0 && k != bidx.end() {
        // CSI index
        min_off = bidx.val(k).loff;
    }
    // compute max_off: a virtual offset from a bin to the right of end
    let max_off;
    if end <= idx_maxpos {
        let mut bin = (i64::from(bin_first(idx.n_lvls))
            + (end - 1).wrapping_shr(idx.min_shift as u32)
            + 1) as i32;
        if bin >= idx.n_bins {
            bin = 0;
        }
        loop {
            while bin % 8 == 1 {
                bin = bin_parent(bin);
            }
            if bin == 0 {
                max_off = u64::MAX;
                break;
            }
            let k = bidx.get(bin as u32);
            if k != bidx.end() && !bidx.val(k).list.is_empty() {
                max_off = bidx.val(k).list[0].u;
                break;
            }
            bin += 1;
        }
    } else {
        max_off = u64::MAX;
    }
    (min_off, max_off)
}

fn off_max_lt(a: &OffMax, b: &OffMax) -> bool {
    a.u < b.u || (a.u == b.u && a.max < b.max)
}

/// `hts_itr_query(idx, tid, beg, end, readrec)`: `None` where C returns NULL (`errno`
/// `EINVAL` without an index).
pub fn hts_itr_query(idx: Option<&IdxBuild>, tid: i32, beg: i64, end: i64) -> Option<HtsItr> {
    if idx.is_none() && !(tid == HTS_IDX_REST || tid == HTS_IDX_NONE) {
        return None;
    }
    let mut iter = HtsItr::default();
    if tid < 0 {
        let off = match idx {
            Some(ix) => hts_itr_off(ix, tid),
            None => 0,
        };
        if off == u64::MAX {
            return None;
        }
        iter.read_rest = true;
        iter.curr_off = off;
        if tid == HTS_IDX_NONE {
            iter.finished = true;
        }
        return Some(iter);
    }
    let idx = idx?;
    let Some(bidx) = (tid < idx.n).then(|| bidx(idx, tid)).flatten() else {
        iter.finished = true;
        return Some(iter);
    };
    let beg = beg.max(0);
    if end < beg {
        return None;
    }
    iter.tid = tid;
    iter.beg = beg;
    iter.end = end;
    iter.i = -1;
    if bidx.size() == 0 {
        iter.finished = true;
        return Some(iter);
    }
    if beg >= idx_maxpos(idx) {
        iter.finished = true;
        return Some(iter);
    }
    let (min_off, max_off) = min_max_off(idx, tid, bidx, beg, end);
    // retrieve bins
    reg2bins(beg, end, &mut iter, idx.min_shift, idx.n_lvls, bidx);
    let mut off: Vec<OffMax> = Vec::new();
    for &b in &iter.bins {
        let k = bidx.get(b as u32);
        if k == bidx.end() {
            continue;
        }
        for (j, c) in bidx.val(k).list.iter().enumerate() {
            if c.v > min_off && c.u < max_off {
                off.push(OffMax {
                    u: min_off.max(c.u),
                    v: max_off.min(c.v),
                    max: ((tid as u64) << 32) | j as u64,
                });
            }
        }
    }
    if off.is_empty() {
        iter.finished = true;
        return Some(iter);
    }
    introsort_by(&mut off, &off_max_lt);
    let n_off = off.len();
    // resolve completely contained adjacent blocks
    let mut l = 0;
    for i in 1..n_off {
        if off[l].v < off[i].v {
            l += 1;
            off[l] = off[i];
        }
    }
    let n_off = l + 1;
    // resolve overlaps between adjacent blocks; this may happen due to the merge in indexing
    for i in 1..n_off {
        if off[i - 1].v >= off[i].u {
            off[i - 1].v = off[i].u;
        }
    }
    // merge adjacent blocks
    let mut l = 0;
    for i in 1..n_off {
        if off[l].v >> 16 == off[i].u >> 16 {
            off[l].v = off[i].v;
        } else {
            l += 1;
            off[l] = off[i];
        }
    }
    off.truncate(l + 1);
    iter.off = off;
    Some(iter)
}

/// `reg2intervals`: add the chunks of one interval; -1 when the reference has no bins.
fn reg2intervals(
    iter: &mut HtsItr,
    idx: &IdxBuild,
    tid: i32,
    beg: i64,
    end: i64,
    interval: u32,
    min_off: u64,
    max_off: u64,
) -> i32 {
    let Some(bidx) = bidx(idx, tid) else {
        return -1;
    };
    if beg > end {
        return -1;
    }
    let (min_shift, n_lvls) = (idx.min_shift, idx.n_lvls);
    let hash_bin_count = u64::from(bidx.end());
    let mut s = min_shift + (n_lvls << 1) + n_lvls;
    let mut end = end;
    if end >= 1i64.wrapping_shl(s as u32) {
        end = 1i64.wrapping_shl(s as u32);
    }
    let end1 = end - 1;
    let mut reg_bin_count: u64 = 0;
    for _ in 0..=n_lvls {
        reg_bin_count = reg_bin_count
            .wrapping_add((end1.wrapping_shr(s as u32) - beg.wrapping_shr(s as u32) + 1) as u64);
        s -= 3;
    }
    let start_n_off = iter.off.len();
    let add = |iter: &mut HtsItr, bin: &Bins| {
        for c in &bin.list {
            if c.v > min_off && c.u < max_off {
                iter.off.push(OffMax {
                    u: min_off.max(c.u),
                    v: max_off.min(c.v),
                    max: ((tid as u64) << 32) | u64::from(interval),
                });
            }
        }
    };
    if reg_bin_count < hash_bin_count {
        // reg2intervals_narrow
        let mut s = min_shift + n_lvls * 3;
        let end = end - 1;
        let mut t: i32 = 0;
        for l in 0..=n_lvls {
            let b = i64::from(t) + beg.wrapping_shr(s as u32);
            let e = i64::from(t) + end.wrapping_shr(s as u32);
            let mut i = b;
            while i <= e {
                let k = bidx.get(i as u32);
                if k != bidx.end() {
                    add(iter, bidx.val(k));
                }
                i += 1;
            }
            s -= 3;
            t += 1i32.wrapping_shl(((l << 1) + l) as u32);
        }
    } else {
        // reg2intervals_wide
        let max_shift = i64::from(3 * n_lvls + min_shift);
        let end = end - 1;
        let beg = beg.max(0);
        for i in 0..bidx.end() {
            if !bidx.exist(i) {
                continue;
            }
            let bin = i64::from(bidx.key(i));
            let level = bin_level(bin as i32);
            if level > n_lvls {
                continue;
            }
            let first = i64::from(bin_first(level));
            let sh = (max_shift - 3 * i64::from(level)) as u32;
            if first + beg.wrapping_shr(sh) <= bin && bin <= first + end.wrapping_shr(sh) {
                add(iter, bidx.val(i));
            }
        }
    }
    if iter.off.len() - start_n_off > 1 {
        introsort_by(&mut iter.off[start_n_off..], &off_max_lt);
        let mut i = start_n_off;
        for j in start_n_off + 1..iter.off.len() {
            if iter.off[i].v >= iter.off[j].u {
                if iter.off[i].v < iter.off[j].v {
                    iter.off[i].v = iter.off[j].v;
                }
            } else {
                i += 1;
                if i < j {
                    iter.off[i] = iter.off[j];
                }
            }
        }
        iter.off.truncate(i + 1);
    }
    iter.off.len() as i32
}

/// `hts_itr_multi_bam(idx, iter)`: 0, or -1.
pub fn hts_itr_multi_bam(idx: &IdxBuild, iter: &mut HtsItr) -> i32 {
    iter.i = -1;
    let mut ri = 0;
    while ri < iter.reg_list.len() {
        let tid = iter.reg_list[ri].tid;
        if tid < 0 {
            let t_off = hts_itr_off(idx, tid);
            if t_off != u64::MAX {
                match tid {
                    HTS_IDX_NONE | HTS_IDX_START | HTS_IDX_REST => {
                        if tid == HTS_IDX_NONE {
                            iter.finished = true;
                        }
                        iter.curr_off = t_off;
                        // reglist is no longer needed
                        iter.reg_list.clear();
                        iter.read_rest = true;
                        return 0;
                    }
                    HTS_IDX_NOCOOR => {
                        iter.nocoor = true;
                        iter.nocoor_off = t_off;
                    }
                    _ => {}
                }
            }
        } else {
            let usable = tid < idx.n && bidx(idx, tid).is_some_and(|b| b.size() != 0);
            if usable {
                let Some(bx) = bidx(idx, tid) else {
                    ri += 1;
                    continue;
                };
                let idx_maxpos = idx_maxpos(idx);
                let intervals = iter.reg_list[ri].intervals.clone();
                for (j, &(ib, ie)) in intervals.iter().enumerate() {
                    if ie < ib {
                        continue;
                    }
                    let beg = ib.max(0);
                    let end = ie;
                    if beg >= idx_maxpos || end < beg {
                        continue;
                    }
                    let (min_off, max_off) = min_max_off(idx, tid, bx, beg, end);
                    if reg2intervals(iter, idx, tid, beg, end, j as u32, min_off, max_off) < 0 {
                        return -1;
                    }
                }
            }
        }
        ri += 1;
    }
    if iter.off.len() > 1 {
        introsort_by(&mut iter.off, &off_max_lt);
    }
    if iter.off.is_empty() && !iter.nocoor {
        iter.finished = true;
    }
    0
}

/// `compare_regions`.
fn compare_regions(a: i32, b: i32) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    if a < 0 && b >= 0 {
        Ordering::Greater
    } else if a >= 0 && b < 0 {
        Ordering::Less
    } else {
        a.wrapping_sub(b).cmp(&0)
    }
}

/// `bsearch(&key, reg_list, n, size, compare_regions)` as glibc runs it (from knowledge of
/// glibc `bsearch`: halve `[l, u)`, compare the key with the middle element).
fn bsearch_tid(list: &[RegList], tid: i32) -> Option<usize> {
    let (mut l, mut u) = (0usize, list.len());
    while l < u {
        let idx = usize::midpoint(l, u);
        match compare_regions(tid, list[idx].tid) {
            std::cmp::Ordering::Less => u = idx,
            std::cmp::Ordering::Greater => l = idx + 1,
            std::cmp::Ordering::Equal => return Some(idx),
        }
    }
    None
}

/// `hts_itr_regions(idx, reglist, count, getid, hdr, hts_itr_multi_bam, ...)` as
/// `sam_itr_regions` calls it. `None` where C returns NULL (messages logged).
pub fn sam_itr_regions(
    idx: &IdxBuild,
    hdr: &mut SamHdr,
    mut reglist: Vec<RegList>,
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    for r in &mut reglist {
        let Some(reg) = r.reg.clone() else {
            continue;
        };
        if reg == b"." {
            r.tid = HTS_IDX_START;
            continue;
        }
        if reg == b"*" {
            r.tid = HTS_IDX_NOCOOR;
            continue;
        }
        r.tid = hdr.name2tid(&reg, log);
        if r.tid < 0 {
            if r.tid < -1 {
                log.error("hts_itr_regions", "Failed to parse header");
                return None;
            }
            let mut m = b"Region '".to_vec();
            m.extend_from_slice(&reg);
            m.extend_from_slice(b"' specifies an unknown reference name. Continue anyway");
            log.warning("hts_itr_regions", m);
        }
    }
    reglist.sort_by(|a, b| compare_regions(a.tid, b.tid));
    let mut itr = HtsItr {
        reg_list: reglist,
        multi: true,
        ..HtsItr::default()
    };
    if hts_itr_multi_bam(idx, &mut itr) != 0 {
        log.error(
            "hts_itr_regions",
            "Failed to create the multi-region iterator!",
        );
        return None;
    }
    Some(itr)
}

/// `hts_parse_decimal(str, NULL, flags)`: the value, with the warnings C prints when no
/// end pointer is asked for.
fn parse_decimal_noend(s: &[u8], flags: i32, log: &mut Log<'_>) -> i64 {
    let (v, used) = crate::faidx::hts_parse_decimal(s, flags, log);
    let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
    let mut st = 0;
    while st < s.len() && matches!(s[st], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        st += 1;
    }
    if used == 0 {
        // "%.8s[truncated]"
        let mut m = b"Invalid numeric value ".to_vec();
        m.extend_from_slice(&s[st..(st + 8).min(s.len())]);
        m.extend_from_slice(b"[truncated]");
        log.warning("hts_parse_decimal", m);
    } else if used < s.len() {
        let c = s[used];
        if flags & HTS_PARSE_THOUSANDS_SEP != 0 || c != b',' {
            let mut m = b"Ignoring unknown characters after ".to_vec();
            m.extend_from_slice(&s[st..used]);
            m.push(b'[');
            m.extend_from_slice(&s[used..]);
            m.push(b']');
            log.warning("hts_parse_decimal", m);
        }
    }
    v
}

/// `hts_parse_reg64(s, &beg, &end)`: `Some((name length, beg, end))` (the name is
/// `s[..len]`, up to the last ':'), `None` where C returns NULL.
pub fn hts_parse_reg64(s: &[u8], log: &mut Log<'_>) -> Option<(usize, i64, i64)> {
    let (r, beg, end) = hts_parse_reg64_partial(s, 0, log);
    r.map(|n| (n, beg, end))
}

/// `hts_parse_reg64(s, &beg, &end)` with the values it leaves in `*beg` / `*end` on every
/// path, failures included: (`Some(name length)` or `None` for NULL, beg, end). `end0`
/// is what the caller's variable held before the call (a failure after the begin is parsed
/// leaves `*end` untouched).
fn hts_parse_reg64_partial(s: &[u8], end0: i64, log: &mut Log<'_>) -> (Option<usize>, i64, i64) {
    let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
    let Some(colon) = s.iter().rposition(|&c| c == b':') else {
        return (Some(s.len()), 0, HTS_POS_MAX);
    };
    let post = &s[colon + 1..];
    let (b, used) = crate::faidx::hts_parse_decimal(post, HTS_PARSE_THOUSANDS_SEP, log);
    let mut beg = b.wrapping_sub(1);
    if beg < 0 {
        beg = 0;
    }
    let end = match post.get(used) {
        None => HTS_POS_MAX,
        Some(b'-') => parse_decimal_noend(&post[used + 1..], HTS_PARSE_THOUSANDS_SEP, log),
        // `else return NULL;`: *beg set, *end as it was
        Some(_) => return (None, beg, end0),
    };
    if beg >= end {
        return (None, beg, end);
    }
    (Some(colon), beg, end)
}

/// `hts_parse_reg(s, &beg, &end)` with `int` positions (hts.c:4289). Its two "too large"
/// checks run on whatever `hts_parse_reg64` left in `beg64` / `end64` (both start at 0),
/// also when that returned NULL.
pub fn hts_parse_reg(s: &[u8], log: &mut Log<'_>) -> Option<(usize, i32, i32)> {
    let (r, beg64, mut end64) = hts_parse_reg64_partial(s, 0, log);
    if beg64 > i64::from(i32::MAX) {
        log.error("hts_parse_reg", format!("Position {beg64} too large"));
        return None;
    }
    if end64 > i64::from(i32::MAX) {
        if end64 == HTS_POS_MAX {
            end64 = i64::from(i32::MAX);
        } else {
            log.error("hts_parse_reg", format!("Position {end64} too large"));
            return None;
        }
    }
    let n = r?;
    Some((n, beg64 as i32, end64 as i32))
}

/// `sam_itr_querys(idx, hdr, region)`: `None` where C returns NULL (an invalid region or an
/// unknown reference; messages logged by the parser).
pub fn sam_itr_querys(
    idx: &IdxBuild,
    hdr: &mut SamHdr,
    region: &[u8],
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    let region = &region[..region.iter().position(|&c| c == 0).unwrap_or(region.len())];
    if region == b"." {
        return hts_itr_query(Some(idx), HTS_IDX_START, 0, 0);
    }
    if region == b"*" {
        return hts_itr_query(Some(idx), HTS_IDX_NOCOOR, 0, 0);
    }
    // bam_name2id_wrapper: sam_hdr_name2tid, which fills the parsed header first
    let filled = hdr.hrecs.is_some() || hdr.fill_hrecs(log).is_ok();
    let h: &SamHdr = hdr;
    let getid = |n: &[u8]| {
        if filled { h.name2tid_parsed(n) } else { -2 }
    };
    let (tid, beg, end, _) = hts_parse_region(region, &getid, HTS_PARSE_THOUSANDS_SEP, log).ok()?;
    hts_itr_query(Some(idx), tid, beg, end)
}

/// The `tid`, `beg`, `end` locals of the C iterators: `sam_readrec` sets them only for a
/// record it read, so after a failed read they keep the last record's values (C's locals
/// are uninitialised before the first read; this port starts them at -1, 0, 0).
#[derive(Debug, Clone, Copy)]
struct Pos {
    tid: i32,
    beg: i64,
    end: i64,
}

impl Default for Pos {
    fn default() -> Self {
        Self {
            tid: -1,
            beg: 0,
            end: 0,
        }
    }
}

/// `sam_readrec`: `fp->line.l = 0; sam_read1(fp, header, b)`.
fn readrec(
    fp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    b: &mut Bam1,
    p: &mut Pos,
    log: &mut Log<'_>,
) -> i32 {
    fp.clear_line();
    let ret = fp.read1(h, b, log);
    if ret >= 0 {
        *p = Pos {
            tid: b.core.tid,
            beg: b.core.pos,
            end: b.endpos(),
        };
    }
    ret
}

/// The "Failed to seek" message of `hts_itr_next`.
fn seek_failed(log: &mut Log<'_>, off: u64, e: Option<Errno>) {
    let tail = e.map_or_else(String::new, |e| format!(": {}", e.strerror()));
    log.error(
        "hts_itr_next",
        format!("Failed to seek to offset {off}{tail}"),
    );
}

/// `sam_itr_next(fp, itr, b)`: >= 0 a record, -1 the end, < -1 an error.
pub fn sam_itr_next(
    fp: &mut HtsFile<'_>,
    iter: &mut HtsItr,
    h: &mut SamHdr,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> i32 {
    if !fp.is_bgzf() && !fp.is_cram() {
        log.error("sam_itr_next", format!("{} not BGZF compressed", fp.fn_));
        return -2;
    }
    if iter.multi && iter.is_cram {
        hts_itr_multi_next_cram(fp, iter, h, b, log)
    } else if iter.multi {
        hts_itr_multi_next(fp, iter, h, b, log)
    } else {
        hts_itr_next(fp, iter, h, b, log)
    }
}

/// `hts_itr_next(fp, iter, r, data)` with `sam_readrec`.
pub fn hts_itr_next(
    fp: &mut HtsFile<'_>,
    iter: &mut HtsItr,
    h: &mut SamHdr,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> i32 {
    if iter.finished {
        return -1;
    }
    if iter.read_rest {
        if iter.curr_off != 0 {
            if let Err(e) = fp.bgzf_seek(iter.curr_off) {
                seek_failed(log, iter.curr_off, e);
                return -2;
            }
            iter.curr_off = 0;
        }
        // C: `int tid` is left uninitialised when readrec fails; the reference build
        // reads 0 there ("retrieval of region #0 failed"), so a failed read keeps 0
        let mut p = Pos {
            tid: 0,
            ..Pos::default()
        };
        let ret = readrec(fp, h, b, &mut p, log);
        if ret < 0 {
            iter.finished = true;
        }
        iter.curr_tid = p.tid;
        iter.curr_beg = p.beg;
        iter.curr_end = p.end;
        return ret;
    }
    let mut ret;
    let mut p = Pos::default();
    loop {
        let i = iter.i;
        if iter.curr_off == 0 || (i >= 0 && iter.curr_off >= iter.off[i as usize].v) {
            // jump to the next chunk
            if iter.i == iter.off.len() as i32 - 1 {
                ret = -1;
                break;
            }
            let next = (iter.i + 1) as usize;
            if iter.i < 0 || iter.off[iter.i as usize].v != iter.off[next].u {
                if let Err(e) = fp.bgzf_seek(iter.off[next].u) {
                    seek_failed(log, iter.off[next].u, e);
                    return -2;
                }
                iter.curr_off = fp.tell();
            }
            iter.i += 1;
        }
        ret = readrec(fp, h, b, &mut p, log);
        if ret >= 0 {
            iter.curr_off = fp.tell();
            if p.tid != iter.tid || p.beg >= iter.end {
                ret = -1;
                break;
            } else if p.end > iter.beg && iter.end > p.beg {
                iter.curr_tid = p.tid;
                iter.curr_beg = p.beg;
                iter.curr_end = p.end;
                return ret;
            }
        } else {
            break;
        }
    }
    iter.finished = true;
    ret
}

fn multi_seek_failed(log: &mut Log<'_>, off: u64) {
    log.error(
        "hts_itr_multi_next",
        format!("Seek at offset {off} failed."),
    );
}

/// `hts_itr_multi_next(fd, iter, r)` (the BAM / BGZF-SAM branch).
pub fn hts_itr_multi_next(
    fp: &mut HtsFile<'_>,
    iter: &mut HtsItr,
    h: &mut SamHdr,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> i32 {
    if iter.finished {
        return -1;
    }
    if iter.read_rest {
        if iter.curr_off != 0 {
            if fp.bgzf_seek(iter.curr_off).is_err() {
                multi_seek_failed(log, iter.curr_off);
                return -2;
            }
            iter.curr_off = 0;
        }
        let mut p = Pos::default();
        let ret = readrec(fp, h, b, &mut p, log);
        if ret < 0 {
            iter.finished = true;
        }
        iter.curr_tid = p.tid;
        iter.curr_beg = p.beg;
        iter.curr_end = p.end;
        return ret;
    }
    let mut p = Pos::default();
    let n_off = iter.off.len() as i32;
    let skip = |iter: &HtsItr| {
        let o = &iter.off[iter.i as usize];
        iter.curr_off >= o.v
            || ((o.max >> 32) as i32 == iter.curr_tid
                && ((o.max & 0xffff_ffff) as u32) < iter.curr_intv as u32)
    };
    let mut ret;
    loop {
        let need_jump = iter.curr_off == 0 || iter.i >= n_off || iter.i < 0 || skip(iter);
        if need_jump {
            // jump to the next chunk; more than one may be skipped as the list can hold
            // overlapping entries
            loop {
                iter.i += 1;
                if !(iter.i < n_off && skip(iter)) {
                    break;
                }
            }
            if iter.i >= n_off {
                // no more chunks, except NOCOORs
                if iter.nocoor {
                    if fp.bgzf_seek(iter.nocoor_off).is_err() {
                        multi_seek_failed(log, iter.nocoor_off);
                        return -2;
                    }
                    // the first slice covering the unmapped reads might contain a few
                    // mapped reads, so scroll forward until the first unmapped read
                    let mut r;
                    loop {
                        r = readrec(fp, h, b, &mut p, log);
                        if !(p.tid >= 0 && r >= 0) {
                            break;
                        }
                    }
                    if r < 0 {
                        iter.finished = true;
                    } else {
                        iter.read_rest = true;
                    }
                    iter.curr_off = 0;
                    iter.curr_tid = p.tid;
                    iter.curr_beg = p.beg;
                    iter.curr_end = p.end;
                    return r;
                }
                ret = -1;
                break;
            }
            // the new chunk may overlap the last one: only seek forwards
            let u = iter.off[iter.i as usize].u;
            if iter.curr_off < u {
                iter.curr_off = u;
                if fp.bgzf_seek(iter.curr_off).is_err() {
                    multi_seek_failed(log, iter.curr_off);
                    return -2;
                }
            }
        }
        ret = readrec(fp, h, b, &mut p, log);
        if ret < 0 {
            break;
        }
        iter.curr_off = fp.tell();
        let (tid, beg, end) = (p.tid, p.beg, p.end);
        if tid != iter.curr_tid {
            let Some(found) = bsearch_tid(&iter.reg_list, tid) else {
                continue;
            };
            iter.curr_reg = found as i32;
            iter.curr_tid = tid;
            iter.curr_intv = 0;
        }
        let cr = iter.curr_reg as usize;
        let ci = iter.curr_intv;
        let count = iter.reg_list[cr].intervals.len() as i32;
        let mut i = ci;
        while i < count {
            let (ib, ie) = iter.reg_list[cr].intervals[i as usize];
            if end > ib && ie > beg {
                iter.curr_beg = beg;
                iter.curr_end = end;
                iter.curr_intv = i;
                return ret;
            }
            // the read starts beyond intervals[i].end: that interval is finished
            if beg > ie {
                iter.curr_intv = i + 1;
            }
            // no need to keep searching if the read ends before intervals[i].beg
            if end < ib {
                break;
            }
            i += 1;
        }
    }
    iter.finished = true;
    ret
}

/// The C `abort()` of `cram_itr_query` for a `tid` it has no case for (sam.c:1735): the
/// message C logs, then the refusal (ledger D4).
fn cram_tid_refused(log: &mut Log<'_>, func: &str, tid: i32) {
    log.error(
        func,
        format!("Query with tid={tid} not implemented for CRAM files"),
    );
    log.error(func, "htslib 1.25 aborts the program here; refused");
}

/// `cram_itr_query(idx, tid, beg, end, readrec)` (sam.c:1693): the reader is given the
/// range (`CRAM_OPT_RANGE`, which seeks to its first container); the iterator only reads
/// on. `None` where C returns NULL, and for the `tid` values C aborts on (refused).
pub fn cram_itr_query(
    fp: &mut HtsFile<'_>,
    tid: i32,
    beg: i64,
    end: i64,
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    let mut iter = HtsItr {
        is_cram: true,
        read_rest: true,
        ..HtsItr::default()
    };
    if tid >= 0 || tid == HTS_IDX_NOCOOR || tid == HTS_IDX_START {
        let r = crate::cram::CramRange {
            refid: tid,
            start: beg.wrapping_add(1),
            end,
        };
        let ret = fp.cram_mut()?.set_range(r, log);
        iter.curr_off = 0;
        iter.tid = tid;
        iter.beg = beg;
        iter.end = end;
        match ret {
            0 => {}
            // no data on this reference: the iterator is done (as HTS_IDX_NONE)
            -2 => iter.finished = true,
            _ => return None,
        }
    } else {
        match tid {
            HTS_IDX_REST => iter.curr_off = 0,
            HTS_IDX_NONE => {
                iter.curr_off = 0;
                iter.finished = true;
            }
            _ => {
                cram_tid_refused(log, "cram_itr_query", tid);
                return None;
            }
        }
    }
    Some(iter)
}

/// `sam_itr_queryi(idx, tid, beg, end)`: by the index's kind (`hts_itr_query` without an
/// index or for BAM / SAM, `cram_itr_query` for CRAM).
pub fn sam_itr_queryi_fp(
    idx: Option<&Index>,
    fp: &mut HtsFile<'_>,
    tid: i32,
    beg: i64,
    end: i64,
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    match idx {
        None => hts_itr_query(None, tid, beg, end),
        Some(i) if i.cram => cram_itr_query(fp, tid, beg, end, log),
        Some(i) => hts_itr_query(Some(&i.idx), tid, beg, end),
    }
}

/// `sam_itr_querys(idx, hdr, region)` for any index: names are looked up in `hdr` (the
/// caller's header, `bam_name2id_wrapper`), for CRAM too.
pub fn sam_itr_querys_fp(
    idx: &Index,
    fp: &mut HtsFile<'_>,
    hdr: &mut SamHdr,
    region: &[u8],
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    if !idx.cram {
        return sam_itr_querys(&idx.idx, hdr, region, log);
    }
    let region = &region[..region.iter().position(|&c| c == 0).unwrap_or(region.len())];
    if region == b"." {
        return cram_itr_query(fp, HTS_IDX_START, 0, 0, log);
    }
    if region == b"*" {
        return cram_itr_query(fp, HTS_IDX_NOCOOR, 0, 0, log);
    }
    let filled = hdr.hrecs.is_some() || hdr.fill_hrecs(log).is_ok();
    let h: &SamHdr = hdr;
    let getid = |n: &[u8]| {
        if filled { h.name2tid_parsed(n) } else { -2 }
    };
    let (tid, beg, end, _) = hts_parse_region(region, &getid, HTS_PARSE_THOUSANDS_SEP, log).ok()?;
    cram_itr_query(fp, tid, beg, end, log)
}

/// `sam_itr_regions(idx, hdr, reglist, count)` for any index. For CRAM the names are
/// looked up in the reader's own header (`cram_name2id`) and the iterator is built by
/// `hts_itr_multi_cram`.
pub fn sam_itr_regions_fp(
    idx: &Index,
    fp: &mut HtsFile<'_>,
    hdr: &mut SamHdr,
    mut reglist: Vec<RegList>,
    log: &mut Log<'_>,
) -> Option<HtsItr> {
    if !idx.cram {
        return sam_itr_regions(&idx.idx, hdr, reglist, log);
    }
    let cram = fp.cram_mut()?;
    for r in &mut reglist {
        let Some(reg) = r.reg.clone() else {
            continue;
        };
        if reg == b"." {
            r.tid = HTS_IDX_START;
            continue;
        }
        if reg == b"*" {
            r.tid = HTS_IDX_NOCOOR;
            continue;
        }
        r.tid = cram.header.name2tid(&reg, log);
        if r.tid < 0 {
            if r.tid < -1 {
                log.error("hts_itr_regions", "Failed to parse header");
                return None;
            }
            let mut m = b"Region '".to_vec();
            m.extend_from_slice(&reg);
            m.extend_from_slice(b"' specifies an unknown reference name. Continue anyway");
            log.warning("hts_itr_regions", m);
        }
    }
    reglist.sort_by(|a, b| compare_regions(a.tid, b.tid));
    let mut itr = HtsItr {
        reg_list: reglist,
        multi: true,
        ..HtsItr::default()
    };
    if hts_itr_multi_cram(cram, &mut itr, log) != 0 {
        log.error(
            "hts_itr_regions",
            "Failed to create the multi-region iterator!",
        );
        return None;
    }
    Some(itr)
}

/// `hts_itr_multi_cram(idx, iter)` (hts.c:3855): the file ranges of every interval from the
/// `.crai`. 0, or -1 when a walk of the index was refused (ledger D4).
fn hts_itr_multi_cram(
    cram: &crate::cram::CramReader<'_>,
    iter: &mut HtsItr,
    log: &mut Log<'_>,
) -> i32 {
    iter.is_cram = true;
    iter.read_rest = false;
    iter.off.clear();
    iter.curr_off = 0;
    iter.i = -1;
    let Some(ix) = cram.index.as_ref() else {
        return -1;
    };
    let mut off: Vec<OffMax> = Vec::new();
    for ri in 0..iter.reg_list.len() {
        let tid = iter.reg_list[ri].tid;
        if tid >= 0 {
            for (j, &(beg, end)) in iter.reg_list[ri].intervals.iter().enumerate() {
                if end < beg {
                    continue;
                }
                // the container holding 'beg' gives u; the one holding 'end' gives v (the
                // end of its slice, or the next entry's offset)
                let Ok(e) = ix.query(tid, beg.wrapping_add(1), None, log) else {
                    return -1;
                };
                let Some(e) = e else {
                    continue;
                };
                let u = ix.entry(e).offset as u64;
                let max = ((tid as u64) << 32) | j as u64;
                let last = if end >= HTS_POS_MAX {
                    ix.last(tid, log)
                } else {
                    ix.query_last(tid, end.wrapping_add(1), log)
                };
                let Ok(last) = last else {
                    return -1;
                };
                let Some(l) = last else {
                    log.warning(
                        "hts_itr_multi_cram",
                        format!("Could not set offset end for region {tid}:{beg}-{end}. Skipping"),
                    );
                    continue;
                };
                let Ok(next) = ix.next(l, log) else {
                    return -1;
                };
                let v = match next {
                    Some(n) => ix.entry(n).offset,
                    None => {
                        let x = ix.entry(l);
                        let Some(v) = x
                            .offset
                            .checked_add(i64::from(x.slice))
                            .and_then(|v| v.checked_add(i64::from(x.len)))
                        else {
                            log.error(
                                "hts_itr_multi_cram",
                                "Index entry end offset does not fit an int64_t (htslib 1.25 \
                                 has undefined behaviour here); refused",
                            );
                            return -1;
                        };
                        v
                    }
                };
                off.push(OffMax {
                    u,
                    v: v as u64,
                    max,
                });
            }
        } else {
            match tid {
                HTS_IDX_NOCOOR => match ix.query(tid, 1, None, log) {
                    Ok(Some(e)) => {
                        iter.nocoor = true;
                        iter.nocoor_off = ix.entry(e).offset as u64;
                    }
                    Ok(None) => {
                        log.warning("hts_itr_multi_cram", "No index entry for NOCOOR region");
                    }
                    Err(_) => return -1,
                },
                HTS_IDX_START => match ix.query(tid, 1, None, log) {
                    Ok(Some(e)) => {
                        // realloc(off, sizeof(*off)): the list shrinks to its first slot
                        iter.read_rest = true;
                        let max = off.first().map_or(0, |o| o.max);
                        off = vec![OffMax {
                            u: ix.entry(e).offset as u64,
                            v: 0,
                            max,
                        }];
                    }
                    Ok(None) => log.warning("hts_itr_multi_cram", "No index entries"),
                    Err(_) => return -1,
                },
                HTS_IDX_REST => {}
                HTS_IDX_NONE => iter.finished = true,
                _ => log.error(
                    "hts_itr_multi_cram",
                    format!("Query with tid={tid} not implemented for CRAM files"),
                ),
            }
        }
    }
    if !off.is_empty() {
        introsort_by(&mut off, &off_max_lt);
        iter.off = off;
    }
    if iter.off.is_empty() && !iter.nocoor {
        iter.finished = true;
    }
    0
}

/// `cram_pseek` through the file: < 0 on failure.
fn cram_pseek(fp: &mut HtsFile<'_>, off: u64) -> i32 {
    fp.cram_mut().map_or(-1, |c| c.pseek(off as i64))
}

/// `hts_itr_multi_next(fd, iter, r)`, the CRAM branch (`cram_readrec`, `cram_pseek`,
/// `cram_ptell`, ranges set with `CRAM_OPT_RANGE_NOSEEK`).
#[allow(clippy::too_many_lines)]
fn hts_itr_multi_next_cram(
    fp: &mut HtsFile<'_>,
    iter: &mut HtsItr,
    h: &mut SamHdr,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> i32 {
    if iter.finished {
        return -1;
    }
    let mut p = Pos::default();
    if iter.read_rest {
        if iter.curr_off != 0 {
            if cram_pseek(fp, iter.curr_off) < 0 {
                multi_seek_failed(log, iter.curr_off);
                return -2;
            }
            iter.curr_off = 0;
        }
        let ret = readrec(fp, h, b, &mut p, log);
        if ret < 0 {
            iter.finished = true;
        }
        iter.curr_tid = p.tid;
        iter.curr_beg = p.beg;
        iter.curr_end = p.end;
        return ret;
    }
    let n_off = iter.off.len() as i32;
    let n_reg = iter.reg_list.len() as i32;
    let skip = |iter: &HtsItr| {
        let o = &iter.off[iter.i as usize];
        iter.curr_off >= o.v
            || ((o.max >> 32) as i32 == iter.curr_tid
                && ((o.max & 0xffff_ffff) as u32) < iter.curr_intv as u32)
    };
    let mut next_range = false;
    let mut ret;
    loop {
        let need_jump =
            next_range || iter.curr_off == 0 || iter.i >= n_off || iter.i < 0 || skip(iter);
        if need_jump {
            loop {
                iter.i += 1;
                if !(iter.i < n_off && skip(iter)) {
                    break;
                }
            }
            if iter.i < n_off {
                // CRAM: make curr_reg follow the chunk (an end of range moves on to the
                // next offset without reading the record that would)
                let want_tid = (iter.off[iter.i as usize].max >> 32) as i32;
                let cr = iter.curr_reg;
                if !(cr < n_reg && cr >= 0 && iter.reg_list[cr as usize].tid == want_tid) {
                    let Some(j) = iter.reg_list.iter().position(|r| r.tid == want_tid) else {
                        return -1;
                    };
                    iter.curr_reg = j as i32;
                    iter.curr_tid = iter.reg_list[j].tid;
                }
                iter.curr_intv = (iter.off[iter.i as usize].max & 0xffff_ffff) as i32;
            }
            if iter.i >= n_off {
                // no more chunks, except NOCOORs
                if iter.nocoor {
                    if cram_pseek(fp, iter.nocoor_off) < 0 {
                        multi_seek_failed(log, iter.nocoor_off);
                        return -2;
                    }
                    if let Some(c) = fp.cram_mut() {
                        c.set_range_noseek(crate::cram::CramRange {
                            refid: HTS_IDX_NOCOOR,
                            start: 0,
                            end: 0,
                        });
                    }
                    // the first slice covering the unmapped reads might contain a few
                    // mapped reads, so scroll forward until the first unmapped read
                    let mut r;
                    loop {
                        r = readrec(fp, h, b, &mut p, log);
                        if !(p.tid >= 0 && r >= 0) {
                            break;
                        }
                    }
                    if r < 0 {
                        iter.finished = true;
                    } else {
                        iter.read_rest = true;
                    }
                    iter.curr_off = 0;
                    iter.curr_tid = p.tid;
                    iter.curr_beg = p.beg;
                    iter.curr_end = p.end;
                    return r;
                }
                ret = -1;
                break;
            }
            let i = iter.i as usize;
            if iter.curr_off < iter.off[i].u || next_range {
                iter.curr_off = iter.off[i].u;
                // a range set with the seek; the next offsets it already covers are read
                // on without one
                if next_range || iter.curr_off >= iter.end as u64 {
                    if cram_pseek(fp, iter.curr_off) < 0 {
                        multi_seek_failed(log, iter.curr_off);
                        return -2;
                    }
                    let rl = &iter.reg_list[iter.curr_reg as usize];
                    let (ib, ie) = rl.intervals[iter.curr_intv as usize];
                    // widen it over the neighbouring intervals; across references (or a
                    // multi-reference slice) there is no range limit (HTS_IDX_START)
                    let mut tid = rl.tid;
                    let mut end = ie;
                    let mut v = iter.off[i].v;
                    let mut j = i + 1;
                    while j < iter.off.len() {
                        if iter.off[j].u > v {
                            break;
                        }
                        let max = iter.off[j].max;
                        if (max >> 32) == i64::from(tid) as u64 {
                            let e = rl.intervals[(max & 0xffff_ffff) as usize].1;
                            if end < e {
                                end = e;
                            }
                        } else {
                            tid = HTS_IDX_START;
                        }
                        if v < iter.off[j].v {
                            v = iter.off[j].v;
                        }
                        j += 1;
                    }
                    // the largest v, kept in `end` (unused by a multi-region iterator)
                    iter.end = v as i64;
                    if let Some(c) = fp.cram_mut() {
                        c.set_range_noseek(crate::cram::CramRange {
                            refid: tid,
                            start: ib,
                            end,
                        });
                    }
                    next_range = false;
                }
            }
        }
        ret = readrec(fp, h, b, &mut p, log);
        if ret < 0 {
            if fp.cram_mut().is_some_and(|c| c.eof != 0) {
                // the end of the range: on to the next offset, with a seek
                iter.curr_off = iter.off[iter.i as usize].v;
                next_range = true;
                iter.curr_intv += 1;
                let cr = iter.curr_reg as usize;
                if iter.curr_intv >= iter.reg_list[cr].intervals.len() as i32 {
                    iter.curr_reg += 1;
                    if iter.curr_reg >= n_reg {
                        break;
                    }
                    iter.curr_intv = 0;
                    iter.curr_tid = iter.reg_list[iter.curr_reg as usize].tid;
                }
                continue;
            }
            break;
        }
        iter.curr_off = fp.cram_mut().map_or(0, |c| c.ptell() as u64);
        let (tid, beg, end) = (p.tid, p.beg, p.end);
        if tid != iter.curr_tid {
            let Some(found) = bsearch_tid(&iter.reg_list, tid) else {
                continue;
            };
            iter.curr_reg = found as i32;
            iter.curr_tid = tid;
            iter.curr_intv = 0;
        }
        let cr = iter.curr_reg as usize;
        let ci = iter.curr_intv;
        let count = iter.reg_list[cr].intervals.len() as i32;
        let mut i = ci;
        while i < count {
            let (ib, ie) = iter.reg_list[cr].intervals[i as usize];
            if end > ib && ie > beg {
                iter.curr_beg = beg;
                iter.curr_end = end;
                iter.curr_intv = i;
                return ret;
            }
            if beg > ie {
                iter.curr_intv = i + 1;
            }
            if end < ib {
                break;
            }
            i += 1;
        }
    }
    iter.finished = true;
    ret
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::IdxFmt;

    /// An index with the given bins on reference 0 (empty chunk lists unless given).
    fn idx_with_bins(bins: &[(u32, Vec<(u64, u64)>)], linear: &[u64]) -> IdxBuild {
        let mut idx = IdxBuild::new(1, IdxFmt::Bai, 0, 14, 5);
        let mut h: KhInt<Bins> = KhInt::new();
        for (b, list) in bins {
            let (k, _) = h.put(*b).expect("put");
            *h.val_mut(k) = Bins {
                loff: 0,
                list: list
                    .iter()
                    .map(|&(u, v)| crate::idxbuild::Pair { u, v })
                    .collect(),
            };
        }
        idx.bidx[0] = Some(h);
        idx.lidx[0] = crate::idxbuild::Lidx {
            n: linear.len() as i64,
            offset: linear.to_vec(),
        };
        idx
    }

    /// reg2bins, worked from hts.c: [0, 1) lies in bins 0, 1, 9, 73, 585, 4681; with only
    /// some of them in the index the narrow form returns those, level by level.
    #[test]
    fn reg2bins_lists_the_bins_of_a_region() {
        let idx = idx_with_bins(
            &[
                (0, vec![]),
                (1, vec![]),
                (73, vec![]),
                (4681, vec![]),
                (4682, vec![]),
            ],
            &[],
        );
        let b = idx.bidx[0].as_ref().expect("bins");
        let mut it = HtsItr::default();
        assert_eq!(reg2bins(0, 1, &mut it, 14, 5, b), 4);
        assert_eq!(it.bins, vec![0, 1, 73, 4681]);
        // 16384..16385 is in 4682 (second bottom bin), its parents 585, 73, 9, 1, 0
        let mut it = HtsItr::default();
        reg2bins(16384, 16385, &mut it, 14, 5, b);
        assert_eq!(it.bins, vec![0, 1, 73, 4682]);
        // beg >= end: nothing
        let mut it = HtsItr::default();
        assert_eq!(reg2bins(5, 5, &mut it, 14, 5, b), 0);
    }

    /// The chunk merge of hts_itr_query: contained chunks dropped, overlaps cut, chunks in
    /// the same BGZF block joined.
    #[test]
    fn query_merges_chunks_like_hts_itr_query() {
        // bin 4681 (first 16 kb): chunks (0x10000..0x20000) and (0x18000..0x1F000, contained)
        // and (0x20010..0x30000) which starts in the block where the first ends
        let idx = idx_with_bins(
            &[(
                4681,
                vec![
                    (0x1_0000, 0x2_0010),
                    (0x1_8000, 0x1_F000),
                    (0x2_0010, 0x3_0000),
                ],
            )],
            &[0x1_0000],
        );
        let it = hts_itr_query(Some(&idx), 0, 0, 100).expect("itr");
        assert!(!it.finished);
        assert_eq!(
            it.off.iter().map(|o| (o.u, o.v)).collect::<Vec<_>>(),
            vec![(0x1_0000, 0x3_0000)]
        );
        // a reference past the end of the index: finished at once
        let it = hts_itr_query(Some(&idx), 3, 0, 100).expect("itr");
        assert!(it.finished);
        // end < beg: NULL
        assert!(hts_itr_query(Some(&idx), 0, 50, 10).is_none());
    }

    /// reg2intervals / hts_itr_multi_bam keep the interval number in `max` and sort by
    /// (u, max).
    #[test]
    fn multi_region_intervals_carry_their_number() {
        let idx = idx_with_bins(
            &[
                (4681, vec![(0x1_0000, 0x2_0000)]),
                (4682, vec![(0x5_0000, 0x6_0000)]),
            ],
            &[0x1_0000, 0x5_0000],
        );
        let mut it = HtsItr {
            multi: true,
            reg_list: vec![RegList {
                reg: None,
                intervals: vec![(16384, 16400), (0, 10)],
                tid: 0,
                min_beg: 0,
                max_end: 16400,
            }],
            ..HtsItr::default()
        };
        assert_eq!(hts_itr_multi_bam(&idx, &mut it), 0);
        assert_eq!(
            it.off.iter().map(|o| (o.u, o.max)).collect::<Vec<_>>(),
            vec![(0x1_0000, 1), (0x5_0000, 0)]
        );
    }

    #[test]
    fn parse_reg_follows_hts_parse_reg64() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        assert_eq!(
            hts_parse_reg64(b"chr1", &mut log),
            Some((4, 0, HTS_POS_MAX))
        );
        assert_eq!(
            hts_parse_reg64(b"chr1:100-200", &mut log),
            Some((4, 99, 200))
        );
        assert_eq!(
            hts_parse_reg64(b"chr1:1,000", &mut log),
            Some((4, 999, HTS_POS_MAX))
        );
        assert_eq!(hts_parse_reg64(b"a:b:5-", &mut log), None);
        assert_eq!(hts_parse_reg64(b"chr1:x", &mut log), None);
        assert_eq!(hts_parse_reg64(b"chr1:0-0", &mut log), None);
        assert_eq!(hts_parse_reg(b"c:1-3000000000", &mut log), None);
        assert_eq!(hts_parse_reg(b"c:5", &mut log), Some((1, 4, i32::MAX)));
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[W::hts_parse_decimal] Invalid numeric value [truncated]\n\
             [E::hts_parse_reg] Position 3000000000 too large\n"
        );
    }

    /// C2: `hts_parse_reg` checks what `hts_parse_reg64` left in `beg64` / `end64` also
    /// when it returned NULL (beg >= end, a stray character after the begin: then `end64`
    /// is still 0).
    #[test]
    fn parse_reg_checks_the_partial_values_of_a_failed_parse() {
        for r in [
            &b"a:3000000000-1"[..],
            b"a:3000000000z",
            b"a:3000000000-",
            b"m:n:3000000000-2",
        ] {
            let mut e = Vec::new();
            assert_eq!(hts_parse_reg(r, &mut Log::new(&mut e)), None);
            assert!(
                String::from_utf8_lossy(&e)
                    .ends_with("[E::hts_parse_reg] Position 2999999999 too large\n"),
                "{}: {}",
                String::from_utf8_lossy(r),
                String::from_utf8_lossy(&e)
            );
        }
        // a stray character after a small begin: no message, NULL
        let mut e = Vec::new();
        assert_eq!(hts_parse_reg(b"a:5z", &mut Log::new(&mut e)), None);
        assert_eq!(e, b"");
    }
}
