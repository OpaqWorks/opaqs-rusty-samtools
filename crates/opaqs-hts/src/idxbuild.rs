//! Building `.bai` / `.csi` indexes as htslib 1.25 does it (hts.c: `hts_idx_init`,
//! `hts_idx_push`, `hts_idx_finish` with `update_loff` and `compress_binning`,
//! `hts_adjust_csi_settings`, `hts_idx_save_as` / `idx_save_core`; sam.c: `sam_index`,
//! `sam_index_build3`).
//!
//! The bins of a reference live in a [`KhInt`] exactly as in htslib, because the index is
//! written in hash-bucket order; chunk lists are sorted with htslib's own `ks_introsort`
//! (not stable), so equal starts end up in the same order too.
//!
//! Shifts: C shifts a 64-bit `hts_pos_t` by `min_shift + 3 * n_lvls`, which a large
//! `-m` value pushes past 63 (undefined in C). x86-64 masks the count to 6 bits (5 for an
//! `int`), which is what the release builds do; the `wrapping_sh*` calls below do the same.
use crate::bgzfio::BgzfWriter;
use crate::hfile::{StdinSource, write_capacity};
use crate::htsfile::{Compression, Format, HtsFile, OpenError};
use crate::index::IdxFmt;
use crate::khash::{KhInt, kroundup32};
use crate::log::{Errno, Log};
use crate::record::{BAM_FUNMAP, Bam1};
use crate::tpool::Pool;
use std::io::Write;

/// `HTS_MIN_MARKER_DIST`.
const HTS_MIN_MARKER_DIST: u64 = 0x10000;

/// `hts_pair64_t`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Pair {
    pub u: u64,
    pub v: u64,
}

/// `bins_t`.
#[derive(Debug, Clone, Default)]
pub struct Bins {
    pub loff: u64,
    pub list: Vec<Pair>,
}

/// `lidx_t`: `n` entries in use; the vector is the allocation (`m`), unused slots -1.
#[derive(Debug, Clone, Default)]
pub(crate) struct Lidx {
    pub(crate) n: i64,
    pub(crate) offset: Vec<u64>,
}

fn lt(a: &Pair, b: &Pair) -> bool {
    a.u < b.u
}

/// `__ks_insertsort` (ksort.h).
fn insertsort<T: Copy>(a: &mut [T], lt: &impl Fn(&T, &T) -> bool) {
    for i in 1..a.len() {
        let mut j = i;
        while j > 0 && lt(&a[j], &a[j - 1]) {
            a.swap(j, j - 1);
            j -= 1;
        }
    }
}

/// `ks_combsort` (ksort.h).
fn combsort<T: Copy>(a: &mut [T], lt: &impl Fn(&T, &T) -> bool) {
    const SHRINK: f64 = 1.247_330_950_103_978_7;
    let n = a.len();
    let mut gap = n;
    loop {
        if gap > 2 {
            gap = (gap as f64 / SHRINK) as usize;
            if gap == 9 || gap == 10 {
                gap = 11;
            }
        }
        let mut do_swap = false;
        for i in 0..n.saturating_sub(gap) {
            let j = i + gap;
            if lt(&a[j], &a[i]) {
                a.swap(i, j);
                do_swap = true;
            }
        }
        if !(do_swap || gap > 2) {
            break;
        }
    }
    if gap != 1 {
        insertsort(a, lt);
    }
}

/// `ks_introsort(_off, n, a)` with `pair64_lt` (ksort.h), index for pointer.
pub fn introsort(a: &mut [Pair]) {
    introsort_by(a, &lt);
}

/// `ks_introsort` (ksort.h) for any element type and `lt`, index for pointer. Not stable:
/// equal elements end up exactly where the C sort puts them.
pub fn introsort_by<T: Copy>(a: &mut [T], lt: &impl Fn(&T, &T) -> bool) {
    let n = a.len();
    if n < 1 {
        return;
    } else if n == 2 {
        if lt(&a[1], &a[0]) {
            a.swap(0, 1);
        }
        return;
    }
    let mut d: i32 = 2;
    while (1usize << d) < n {
        d += 1;
    }
    let mut stack: Vec<(isize, isize, i32)> = Vec::new();
    let mut s: isize = 0;
    let mut t: isize = n as isize - 1;
    d <<= 1;
    let at = |i: isize| i as usize;
    loop {
        if s < t {
            d -= 1;
            if d == 0 {
                combsort(&mut a[at(s)..=at(t)], lt);
                t = s;
                continue;
            }
            let mut i = s;
            let mut j = t;
            let mut k = i + ((j - i) >> 1) + 1;
            if lt(&a[at(k)], &a[at(i)]) {
                if lt(&a[at(k)], &a[at(j)]) {
                    k = j;
                }
            } else {
                k = if lt(&a[at(j)], &a[at(i)]) { i } else { j };
            }
            let rp = a[at(k)];
            if k != t {
                a.swap(at(k), at(t));
            }
            loop {
                loop {
                    i += 1;
                    if !lt(&a[at(i)], &rp) {
                        break;
                    }
                }
                loop {
                    j -= 1;
                    if !(i <= j && lt(&rp, &a[at(j)])) {
                        break;
                    }
                }
                if j <= i {
                    break;
                }
                a.swap(at(i), at(j));
            }
            a.swap(at(i), at(t));
            if i - s > t - i {
                if i - s > 16 {
                    stack.push((s, i - 1, d));
                }
                s = if t - i > 16 { i + 1 } else { t };
            } else {
                if t - i > 16 {
                    stack.push((i + 1, t, d));
                }
                t = if i - s > 16 { i - 1 } else { s };
            }
        } else if let Some((l, r, dd)) = stack.pop() {
            s = l;
            t = r;
            d = dd;
        } else {
            insertsort(a, lt);
            return;
        }
    }
}

/// `hts_bin_first(l)` (an `int`).
pub(crate) fn bin_first(l: i32) -> i32 {
    (1i32.wrapping_shl(((l << 1) + l) as u32) - 1) / 7
}

/// `hts_bin_parent(b)`.
pub(crate) fn bin_parent(b: i32) -> i32 {
    (b - 1) >> 3
}

/// `hts_bin_level`.
pub(crate) fn bin_level(bin: i32) -> i32 {
    let mut l = 0;
    let mut b = bin;
    while b != 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

/// `hts_bin_bot`.
fn bin_bot(bin: i32, n_lvls: i32) -> i32 {
    let l = bin_level(bin);
    (bin - bin_first(l)).wrapping_shl(((n_lvls - l) * 3) as u32)
}

/// `hts_bin_maxpos(min_shift, n_lvls)`.
pub fn bin_maxpos(min_shift: i32, n_lvls: i32) -> i64 {
    1i64.wrapping_shl(min_shift.wrapping_add(n_lvls.wrapping_mul(3)) as u32)
}

/// `hts_reg2bin` with x86 shift semantics (see the module notes).
pub fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let mut s = min_shift;
    let mut t: i32 = (1i32.wrapping_shl(((n_lvls << 1) + n_lvls) as u32) - 1) / 7;
    let end = end.wrapping_sub(1);
    let mut l = n_lvls;
    while l > 0 {
        let (bs, es) = (beg.wrapping_shr(s as u32), end.wrapping_shr(s as u32));
        if bs == es {
            return i64::from(t).wrapping_add(bs) as i32;
        }
        l -= 1;
        s = s.wrapping_add(3);
        t = t.wrapping_sub(1i32.wrapping_shl(((l << 1) + l) as u32));
    }
    0
}

/// `hts_adjust_csi_settings`. `Err(())` where the C loop never ends (`maxpos` reaches zero
/// or below before it covers the longest reference; see the deviation request in the
/// phase report) instead of hanging.
pub fn adjust_csi_settings(
    max_len_in: i64,
    min_shift_: &mut i32,
    n_lvls_: &mut i32,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    const MAX_N_LVLS: i32 = 9;
    let mut min_shift = *min_shift_;
    let mut n_lvls = *n_lvls_;
    let max_len = max_len_in.wrapping_add(256);
    if max_len <= bin_maxpos(min_shift, MAX_N_LVLS) {
        let mut maxpos = bin_maxpos(min_shift, n_lvls);
        while max_len > maxpos {
            if maxpos <= 0 {
                return Err(());
            }
            n_lvls = n_lvls.wrapping_add(1);
            maxpos = maxpos.wrapping_mul(8);
        }
        *n_lvls_ = n_lvls;
    } else {
        n_lvls = MAX_N_LVLS;
        let mut maxpos = bin_maxpos(min_shift, n_lvls);
        while max_len > maxpos {
            if maxpos <= 0 {
                return Err(());
            }
            min_shift = min_shift.wrapping_add(1);
            maxpos = maxpos.wrapping_mul(2);
        }
        log.warning(
            "hts_adjust_csi_settings",
            format!(
                "Adjusted min_shift from {} to {min_shift} due to longest reference of {max_len_in} bases.",
                *min_shift_
            ),
        );
        *n_lvls_ = n_lvls;
        *min_shift_ = min_shift;
    }
    Ok(())
}

/// `hts_idx_t.z`.
#[derive(Debug, Clone)]
struct Z {
    last_bin: u32,
    save_bin: u32,
    last_coor: i64,
    last_tid: i32,
    save_tid: i32,
    finished: bool,
    last_off: u64,
    save_off: u64,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
    /// Where the window of the linear index ends that the last record lies in, if it lies in
    /// one: another record of the reference that does so too, and does not start before it,
    /// changes no bin and no linear offset. `i64::MIN` otherwise.
    window_end: i64,
}

/// An `hts_idx_t` being built.
#[derive(Debug, Clone)]
pub struct IdxBuild {
    pub fmt: IdxFmt,
    pub min_shift: i32,
    pub n_lvls: i32,
    pub n_bins: i32,
    pub meta: Vec<u8>,
    pub(crate) n: i32,
    pub n_no_coor: u64,
    pub(crate) bidx: Vec<Option<KhInt<Bins>>>,
    pub(crate) lidx: Vec<Lidx>,
    z: Z,
}

/// Why `hts_idx_push` failed (already logged): the `errno` it set, if any.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PushError(pub Option<Errno>);

/// `insert_to_b`.
fn insert_to_b(b: &mut KhInt<Bins>, bin: i32, beg: u64, end: u64) -> Result<(), ()> {
    let (k, absent) = b.put(bin as u32)?;
    let l = b.val_mut(k);
    if absent != 0 {
        *l = Bins::default();
    }
    l.list.push(Pair { u: beg, v: end });
    Ok(())
}

/// `insert_to_l`.
fn insert_to_l(l: &mut Lidx, beg: i64, end: i64, offset: u64, min_shift: i32) -> Result<(), ()> {
    let beg = beg.wrapping_shr(min_shift as u32);
    let end = end.wrapping_sub(1).wrapping_shr(min_shift as u32);
    let m = l.offset.len() as i64;
    if m < end + 1 {
        let new_m = if m * 2 > end + 1 { m * 2 } else { end + 1 };
        let new_m = usize::try_from(new_m).map_err(|_| ())?;
        l.offset
            .try_reserve(new_m - l.offset.len())
            .map_err(|_| ())?;
        l.offset.resize(new_m, u64::MAX);
    }
    // `for (i = beg; i <= end; ++i)` with an int `i`
    let mut i = beg as i32;
    while i64::from(i) <= end {
        let slot = &mut l.offset[i as usize];
        if *slot == u64::MAX {
            *slot = offset;
        }
        i += 1;
    }
    if l.n < end + 1 {
        l.n = end + 1;
    }
    Ok(())
}

impl IdxBuild {
    /// `hts_idx_init(n, fmt, offset0, min_shift, n_lvls)`.
    pub fn new(n: i32, fmt: IdxFmt, offset0: u64, min_shift: i32, n_lvls: i32) -> Self {
        let n_bins = (1i32.wrapping_shl(n_lvls.wrapping_mul(3).wrapping_add(3) as u32) - 1) / 7;
        let nn = usize::try_from(n).unwrap_or(0);
        Self {
            fmt,
            min_shift,
            n_lvls,
            n_bins,
            meta: Vec::new(),
            n: n.max(0),
            n_no_coor: 0,
            bidx: vec![None; nn],
            lidx: vec![Lidx::default(); nn],
            z: Z {
                last_bin: 0xffff_ffff,
                save_bin: 0xffff_ffff,
                last_coor: 0xffff_ffff,
                last_tid: -1,
                save_tid: -1,
                finished: false,
                last_off: offset0,
                save_off: offset0,
                off_beg: offset0,
                off_end: offset0,
                n_mapped: 0,
                n_unmapped: 0,
                window_end: i64::MIN,
            },
        }
    }

    /// `META_BIN(idx)`.
    fn meta_bin(&self) -> i32 {
        self.n_bins.wrapping_add(1)
    }

    /// `hts_idx_check_range`.
    fn check_range(&self, tid: i32, beg: i64, end: i64, log: &mut Log<'_>) -> Result<(), ()> {
        let maxpos = bin_maxpos(self.min_shift, self.n_lvls);
        if tid < 0 || (beg <= maxpos && end <= maxpos) {
            return Ok(());
        }
        if self.fmt == IdxFmt::Csi {
            log.error(
                "hts_idx_check_range",
                format!(
                    "Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"
                ),
            );
        } else {
            let name = match self.fmt {
                IdxFmt::Bai => "bai",
                IdxFmt::Tbi => "tbi",
                IdxFmt::Csi => "csi",
            };
            log.error(
                "hts_idx_check_range",
                format!(
                    "Region {beg}..{end} cannot be stored in a {name} index. Try using a csi index"
                ),
            );
        }
        Err(())
    }

    fn save_bins(&mut self) -> Option<&mut KhInt<Bins>> {
        let t = usize::try_from(self.z.save_tid).ok()?;
        self.bidx.get_mut(t)?.as_mut()
    }

    /// `hts_idx_push(idx, tid, beg, end, offset, is_mapped)`.
    pub fn push(
        &mut self,
        tid: i32,
        mut beg: i64,
        mut end: i64,
        offset: u64,
        is_mapped: bool,
        log: &mut Log<'_>,
    ) -> Result<(), PushError> {
        // what the steps below come to for a record in the window of the last one: the bin
        // is that window's, the offset of its linear slot is there
        if end <= self.z.window_end
            && beg < end
            && tid == self.z.last_tid
            && beg >= self.z.last_coor
        {
            if is_mapped {
                self.z.n_mapped += 1;
            } else {
                self.z.n_unmapped += 1;
            }
            self.z.last_off = offset;
            self.z.last_coor = beg;
            return Ok(());
        }
        let oom = PushError(Some(Errno::NoMem));
        if tid < 0 {
            beg = -1;
            end = 0;
        }
        if self.check_range(tid, beg, end, log).is_err() {
            return Err(PushError(Some(Errno::Range)));
        }
        if tid >= 0 && tid as usize >= self.bidx.len() {
            // enlarge the index
            let m = self.bidx.len();
            let new_m = if m * 2 > tid as usize + 1 {
                m * 2
            } else {
                tid as usize + 1
            };
            self.bidx.resize(new_m, None);
            self.lidx.resize(new_m, Lidx::default());
        }
        if self.n < tid + 1 {
            self.n = tid + 1;
        }
        if self.z.finished {
            return Ok(());
        }
        if self.z.last_tid != tid || (self.z.last_tid >= 0 && tid < 0) {
            // change of chromosome
            if tid >= 0 && self.n_no_coor != 0 {
                log.error(
                    "hts_idx_push",
                    format!(
                        "NO_COOR reads not in a single block at the end {tid} {}",
                        self.z.last_tid
                    ),
                );
                return Err(PushError(None));
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                log.error("hts_idx_push", "Chromosome blocks not continuous");
                return Err(PushError(None));
            }
            self.z.last_tid = tid;
            self.z.last_bin = 0xffff_ffff;
        } else if tid >= 0 && self.z.last_coor > beg {
            // test if positions are out of order
            log.error(
                "hts_idx_push",
                format!(
                    "Unsorted positions on sequence #{}: {} followed by {}",
                    tid + 1,
                    self.z.last_coor + 1,
                    beg + 1
                ),
            );
            return Err(PushError(None));
        }
        if end < beg {
            log.error(
                "hts_idx_push",
                format!(
                    "Invalid record on sequence #{}: end {end} < begin {}",
                    tid + 1,
                    beg + 1
                ),
            );
            return Err(PushError(None));
        }
        if tid >= 0 {
            let t = tid as usize;
            if self.bidx[t].is_none() {
                self.bidx[t] = Some(KhInt::new());
            }
            // shoehorn [-1,0) (VCF POS=0) into the leftmost bottom-level bin
            if beg < 0 {
                beg = 0;
            }
            if end <= 0 {
                end = 1;
            }
            // idx->z.last_off points to the start of the current record
            insert_to_l(&mut self.lidx[t], beg, end, self.z.last_off, self.min_shift)
                .map_err(|()| oom)?;
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.z.last_bin as i32 != bin {
            // then possibly write the binning index
            if self.z.save_bin != 0xffff_ffff {
                // save_bin == 0xffffffffu only happens to the first record
                let (sb, so, lo) = (self.z.save_bin, self.z.save_off, self.z.last_off);
                let b = self.save_bins().ok_or(PushError(None))?;
                insert_to_b(b, sb as i32, so, lo).map_err(|()| oom)?;
            }
            if self.z.last_bin == 0xffff_ffff && self.z.save_bin != 0xffff_ffff {
                // change of chr; keep meta information
                self.z.off_end = self.z.last_off;
                let mb = self.meta_bin();
                let (ob, oe, nm, nu) = (
                    self.z.off_beg,
                    self.z.off_end,
                    self.z.n_mapped,
                    self.z.n_unmapped,
                );
                let b = self.save_bins().ok_or(PushError(None))?;
                insert_to_b(b, mb, ob, oe).map_err(|()| oom)?;
                insert_to_b(b, mb, nm, nu).map_err(|()| oom)?;
                self.z.n_mapped = 0;
                self.z.n_unmapped = 0;
                self.z.off_beg = self.z.off_end;
            }
            self.z.save_off = self.z.last_off;
            self.z.save_bin = bin as u32;
            self.z.last_bin = bin as u32;
            self.z.save_tid = tid;
        }
        if is_mapped {
            self.z.n_mapped += 1;
        } else {
            self.z.n_unmapped += 1;
        }
        self.z.last_off = offset;
        self.z.last_coor = beg;
        let slot = beg.wrapping_shr(self.min_shift as u32);
        let one = tid >= 0 && slot == (end - 1).wrapping_shr(self.min_shift as u32);
        let after = (slot + 1).wrapping_shl(self.min_shift as u32);
        self.z.window_end = if one && after <= bin_maxpos(self.min_shift, self.n_lvls) {
            after
        } else {
            i64::MIN
        };
        Ok(())
    }

    /// `hts_idx_amend_last(idx, offset)`.
    pub fn amend_last(&mut self, offset: u64) {
        self.z.last_off = offset;
    }

    /// Replaces every virtual offset pushed so far by its true value. For a writer with
    /// threads, which numbers its blocks until they are written (C keeps the pushes back
    /// instead, `bgzf_idx_push`). [`IdxBuild::push`] only stores offsets and never looks
    /// into them; what does ([`IdxBuild::finish`]) comes after this.
    pub fn resolve_offsets(&mut self, resolve: impl Fn(u64) -> u64) {
        let meta = self.meta_bin() as u32;
        for b in self.bidx.iter_mut().flatten() {
            for k in 0..b.end() {
                if !b.exist(k) {
                    continue;
                }
                // the second pair of the meta bin holds two counts
                let pairs = if b.key(k) == meta { 1 } else { usize::MAX };
                for p in b.val_mut(k).list.iter_mut().take(pairs) {
                    p.u = resolve(p.u);
                    p.v = resolve(p.v);
                }
            }
        }
        for l in &mut self.lidx {
            for o in l.offset.iter_mut().filter(|o| **o != u64::MAX) {
                *o = resolve(*o);
            }
        }
        for o in [
            &mut self.z.last_off,
            &mut self.z.save_off,
            &mut self.z.off_beg,
            &mut self.z.off_end,
        ] {
            *o = resolve(*o);
        }
    }

    /// `update_loff(idx, i, free_lidx)`.
    pub(crate) fn update_loff(&mut self, i: usize, free_lidx: bool) {
        let n_bins = self.n_bins;
        let n_lvls = self.n_lvls;
        let lidx = &mut self.lidx[i];
        // the last entry is always valid
        let mut l = lidx.n - 2;
        while l >= 0 {
            let u = l as usize;
            if lidx.offset[u] == u64::MAX {
                lidx.offset[u] = lidx.offset[u + 1];
            }
            l -= 1;
        }
        if let Some(bidx) = self.bidx[i].as_mut() {
            for k in 0..bidx.end() {
                if !bidx.exist(k) {
                    continue;
                }
                let key = bidx.key(k);
                let loff = if key < n_bins as u32 {
                    let bot = bin_bot(key as i32, n_lvls);
                    // disable linear index if bot_bin out of bounds
                    if i64::from(bot) < lidx.n {
                        lidx.offset[bot as usize]
                    } else {
                        0
                    }
                } else {
                    0
                };
                bidx.val_mut(k).loff = loff;
            }
        }
        if free_lidx {
            *lidx = Lidx::default();
        }
    }

    /// `compress_binning(idx, i)`.
    fn compress_binning(&mut self, i: usize) -> Result<(), ()> {
        let n_bins = self.n_bins;
        let Some(bidx) = self.bidx[i].as_mut() else {
            return Ok(());
        };
        // merge a bin to its parent if the bin is too small
        let mut l = self.n_lvls;
        while l > 0 {
            let start = bin_first(l) as u32;
            for k in 0..bidx.end() {
                if !bidx.exist(k) || bidx.key(k) >= n_bins as u32 || bidx.key(k) < start {
                    continue;
                }
                let key = bidx.key(k);
                {
                    let p = bidx.val_mut(k);
                    if l < self.n_lvls && p.list.len() > 1 {
                        introsort(&mut p.list);
                    }
                }
                let p = bidx.val(k);
                let span = (p.list[p.list.len() - 1].v >> 16).wrapping_sub(p.list[0].u >> 16);
                if span < HTS_MIN_MARKER_DIST {
                    let kp = bidx.get(bin_parent(key as i32) as u32);
                    if kp == bidx.end() {
                        continue;
                    }
                    let moved = std::mem::take(&mut bidx.val_mut(k).list);
                    let q = bidx.val_mut(kp);
                    // C: kroundup32(q->n + p->n) > INT32_MAX fails (limited by the index format);
                    // C checks only when the list must grow, which it then must at this size
                    if kroundup32(u32::try_from(q.list.len() + moved.len()).unwrap_or(u32::MAX))
                        > i32::MAX as u32
                    {
                        return Err(());
                    }
                    q.list.extend_from_slice(&moved);
                    bidx.del(k);
                }
            }
            l -= 1;
        }
        let k = bidx.get(0);
        if k != bidx.end() {
            introsort(&mut bidx.val_mut(k).list);
        }
        // merge adjacent chunks that start from the same BGZF block
        for k in 0..bidx.end() {
            if !bidx.exist(k) || bidx.key(k) >= n_bins as u32 {
                continue;
            }
            let p = &mut bidx.val_mut(k).list;
            let mut m = 0usize;
            for l in 1..p.len() {
                if p[m].v >> 16 >= p[l].u >> 16 {
                    if p[m].v < p[l].v {
                        p[m].v = p[l].v;
                    }
                } else {
                    m += 1;
                    p[m] = p[l];
                }
            }
            p.truncate(m + 1);
        }
        Ok(())
    }

    /// `hts_idx_finish(idx, final_offset)`: 0, or -1 when something could not be stored.
    pub fn finish(&mut self, final_offset: u64) -> i32 {
        if self.z.finished {
            return 0;
        }
        let mut ret = 0;
        if self.z.save_tid >= 0 {
            let (sb, so) = (self.z.save_bin, self.z.save_off);
            let mb = self.meta_bin();
            let (ob, nm, nu) = (self.z.off_beg, self.z.n_mapped, self.z.n_unmapped);
            if let Some(b) = self.save_bins() {
                for (bin, u, v) in [
                    (sb as i32, so, final_offset),
                    (mb, ob, final_offset),
                    (mb, nm, nu),
                ] {
                    if insert_to_b(b, bin, u, v).is_err() {
                        ret = -1;
                    }
                }
            }
        }
        let csi = self.fmt == IdxFmt::Csi;
        for i in 0..usize::try_from(self.n).unwrap_or(0) {
            self.update_loff(i, csi);
            if self.compress_binning(i).is_err() {
                ret = -1;
            }
        }
        self.z.finished = true;
        self.z.window_end = i64::MIN;
        ret
    }

    /// `hts_idx_set_meta(idx, l_meta, meta, is_copy)`.
    pub fn set_meta(&mut self, meta: &[u8]) {
        self.meta = meta.to_vec();
    }

    /// The bytes `hts_idx_write_out` passes to `bgzf_write` (`idx_save_core` included).
    /// Every C write is a plain `bgzf_write`, which fills blocks the same whatever the call
    /// sizes, so one buffer gives the same blocks.
    pub fn serialize(&self, fmt: IdxFmt) -> Vec<u8> {
        let mut o = Vec::new();
        match fmt {
            IdxFmt::Csi => {
                o.extend_from_slice(b"CSI\x01");
                o.extend_from_slice(&self.min_shift.to_le_bytes());
                o.extend_from_slice(&self.n_lvls.to_le_bytes());
                o.extend_from_slice(&(self.meta.len() as u32).to_le_bytes());
                o.extend_from_slice(&self.meta);
            }
            IdxFmt::Tbi => o.extend_from_slice(b"TBI\x01"),
            IdxFmt::Bai => o.extend_from_slice(b"BAI\x01"),
        }
        // TBX_VCF meta (tabix VCF) writes ids of covered references only
        let n = usize::try_from(self.n).unwrap_or(0);
        let tbx_vcf = self.meta.len() >= 4
            && u32::from_le_bytes([self.meta[0], self.meta[1], self.meta[2], self.meta[3]]) == 2;
        let nids = if tbx_vcf {
            self.bidx[..n].iter().filter(|b| b.is_some()).count()
        } else {
            n
        };
        o.extend_from_slice(&(nids as i32).to_le_bytes());
        if fmt == IdxFmt::Tbi && !self.meta.is_empty() {
            o.extend_from_slice(&self.meta);
        }
        for i in 0..n {
            let bidx = self.bidx[i].as_ref();
            if nids == n || bidx.is_some() {
                let size = bidx.map_or(0, KhInt::size);
                o.extend_from_slice(&(size as i32).to_le_bytes());
            }
            if let Some(b) = bidx {
                for k in 0..b.end() {
                    if !b.exist(k) {
                        continue;
                    }
                    let p = b.val(k);
                    o.extend_from_slice(&b.key(k).to_le_bytes());
                    if fmt == IdxFmt::Csi {
                        o.extend_from_slice(&p.loff.to_le_bytes());
                    }
                    o.extend_from_slice(&(p.list.len() as i32).to_le_bytes());
                    for c in &p.list {
                        o.extend_from_slice(&c.u.to_le_bytes());
                        o.extend_from_slice(&c.v.to_le_bytes());
                    }
                }
            }
            if fmt != IdxFmt::Csi {
                let l = &self.lidx[i];
                o.extend_from_slice(&(l.n as i32).to_le_bytes());
                for j in 0..usize::try_from(l.n).unwrap_or(0) {
                    o.extend_from_slice(&l.offset[j].to_le_bytes());
                }
            }
        }
        o.extend_from_slice(&self.n_no_coor.to_le_bytes());
        o
    }
}

/// `hts_idx_save_as(idx, fn, fnidx, fmt)`: `fnidx` `None` = `fn` + `.bai`/`.csi`; `"-"` is
/// standard output (`hopen("-", "w")`). Err = -1 (nothing is logged on this path).
pub fn idx_save_as(
    idx: &IdxBuild,
    fname: &str,
    fnidx: Option<&str>,
    fmt: IdxFmt,
    stdout: &mut dyn Write,
    log: &mut Log<'_>,
) -> Result<(), Errno> {
    let path = match fnidx {
        Some(p) => p.to_string(),
        None => {
            let ext = match fmt {
                IdxFmt::Bai => ".bai",
                IdxFmt::Csi => ".csi",
                IdxFmt::Tbi => ".tbi",
            };
            format!("{fname}{ext}")
        }
    };
    // bgzf_open(fnidx, fmt == BAI ? "wu" : "w") = hopen: URL schemes, "-" is standard
    // output (hdopen(STDOUT_FILENO): blksize(1); a stream lent by the caller has no fstat)
    let hf = crate::hfile::hopen_w(&path, Some((stdout, write_capacity(None))), log)?;
    let level = if fmt == IdxFmt::Bai { -2 } else { -1 };
    let mut w = BgzfWriter::new(Box::new(hf), level);
    let data = idx.serialize(fmt);
    w.write(&data)?;
    w.close()
}

/// The outcome of `sam_index_build3`: its return value and the `errno` it leaves (`None`:
/// left as it was before the call), which the caller's `print_error_errno` reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuildOutcome {
    pub ret: i32,
    pub errno: Option<Errno>,
}

/// `sam_index(fp, min_shift)`: the finished index, or `Err(errno)` (-1 for the caller).
fn sam_index(
    fp: &mut HtsFile<'_>,
    mut min_shift: i32,
    log: &mut Log<'_>,
) -> Result<(IdxBuild, IdxFmt), Option<Errno>> {
    let Ok(mut h) = fp.hdr_read(log) else {
        return Err(fp.errno());
    };
    let (n_lvls, fmt) = if min_shift > 0 {
        let mut max_len: i64 = 0;
        for i in 0..h.n_targets() {
            let len = h.tid2len(i as i32);
            if max_len < len {
                max_len = len;
            }
        }
        let mut n_lvls = 0;
        if adjust_csi_settings(max_len, &mut min_shift, &mut n_lvls, log).is_err() {
            return Err(Some(Errno::Inval));
        }
        (n_lvls, IdxFmt::Csi)
    } else {
        min_shift = 14;
        (5, IdxFmt::Bai)
    };
    let n_targets = i32::try_from(h.n_targets()).unwrap_or(i32::MAX);
    let mut idx = IdxBuild::new(
        n_targets,
        fmt,
        fp.bgzf_tell().unwrap_or(0),
        min_shift,
        n_lvls,
    );
    let mut b = Bam1::default();
    let ret = loop {
        let (r, end) = fp.read1_head(&mut h, &mut b, log);
        if r < 0 {
            break r;
        }
        let off = fp.bgzf_tell().unwrap_or(0);
        if let Err(PushError(e)) = idx.push(
            b.core.tid,
            b.core.pos,
            end,
            off,
            b.core.flag & BAM_FUNMAP == 0,
            log,
        ) {
            // unsorted or doesn't fit
            let mut m = b"Read '".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(b"' with ref_name='");
            // printf("%s", NULL) prints "(null)" in glibc (and in the Windows CRT)
            m.extend_from_slice(h.tid2name(b.core.tid).unwrap_or(b"(null)"));
            m.extend_from_slice(
                format!(
                    "', ref_length={}, flags={}, pos={} cannot be indexed",
                    h.tid2len(b.core.tid),
                    b.core.flag,
                    b.core.pos + 1
                )
                .as_bytes(),
            );
            log.error("sam_index", m);
            return Err(e.or(fp.errno()));
        }
    };
    if ret < -1 {
        // corrupted BAM file
        return Err(fp.errno());
    }
    let _ = idx.finish(fp.bgzf_tell().unwrap_or(0));
    Ok((idx, fmt))
}

/// `sam_index_build3(fn, fnidx, min_shift, nthreads)`: 0 ok, -1 indexing failed, -2 open
/// failed (also a CRAM whose containers are out of order: `cram_index_build`'s -2), -3
/// format cannot be indexed, -4 index not written. `nthreads` worker threads inflate the
/// input; the index is the same with and without them. A CRAM input gets its `.crai`
/// ([`crate::cram::CramReader::index_build`]; `min_shift` does not apply) and
/// `hts_close`'s "EOF marker is absent" warning when the file ends without its EOF
/// container. `prior` is C's global `errno` before the call (`samtools index`'s legacy
/// synopsis leaves ENOENT from probing a missing index name): an open failure that sets
/// none of its own prints and returns that one, as `hts_open_format` does.
#[allow(clippy::too_many_arguments)] // C's four, the two streams, errno and the log
pub fn sam_index_build3(
    fname: &str,
    fnidx: Option<&str>,
    min_shift: i32,
    nthreads: i32,
    prior: Option<Errno>,
    stdin: StdinSource<'_>,
    stdout: &mut dyn Write,
    log: &mut Log<'_>,
) -> BuildOutcome {
    let mut fp = match HtsFile::open_after(fname, Some(stdin), None, prior, log) {
        Ok(f) => f,
        Err(OpenError(e)) => {
            return BuildOutcome {
                ret: -2,
                // Errno::Other(0): no errno at all (none set, none before)
                errno: (e != Errno::Other(0)).then_some(e),
            };
        }
    };
    fp.set_threads(Pool::new(nthreads).as_ref());
    let fmt = fp.get_format();
    let out = match fmt.format {
        Format::Bam | Format::Sam => {
            if fmt.compression == Compression::Bgzf {
                match sam_index(&mut fp, min_shift, log) {
                    Ok((idx, f)) => {
                        let save = if min_shift > 0 {
                            IdxFmt::Csi
                        } else {
                            IdxFmt::Bai
                        };
                        debug_assert_eq!(f, save);
                        match idx_save_as(&idx, fname, fnidx, save, stdout, log) {
                            Ok(()) => BuildOutcome {
                                ret: 0,
                                errno: fp.errno(),
                            },
                            Err(e) => BuildOutcome {
                                ret: -4,
                                errno: Some(e),
                            },
                        }
                    }
                    Err(e) => BuildOutcome { ret: -1, errno: e },
                }
            } else {
                log.error(
                    "sam_index_build3",
                    format!(
                        "{} file \"{fname}\" not BGZF compressed",
                        if fmt.format == Format::Bam {
                            "BAM"
                        } else {
                            "SAM"
                        }
                    ),
                );
                BuildOutcome {
                    ret: -1,
                    errno: fp.errno(),
                }
            }
        }
        Format::Cram => {
            let ret = match fp.cram_mut() {
                Some(c) => c.index_build(fname, fnidx, stdout, log),
                None => -3,
            };
            fp.defer_eof_warning();
            let out = BuildOutcome {
                ret,
                errno: fp.errno(),
            };
            let _ = fp.close_log(log);
            return out;
        }
        _ => BuildOutcome {
            ret: -3,
            errno: fp.errno(),
        },
    };
    let _ = fp.close();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_and_levels() {
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(-1, 0, 14, 5), 4680);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(bin_first(5), 4681);
        assert_eq!(bin_bot(585, 5), 0);
        assert_eq!(bin_bot(4682, 5), 1);
        assert_eq!(bin_level(37448), 5);
        assert_eq!(bin_level(37449), 6);
        assert_eq!(bin_maxpos(14, 5), 1 << 29);
        // x86 masks a 64-bit shift count to 6 bits: 40 + 27 = 67 -> 3
        assert_eq!(bin_maxpos(40, 9), 8);
    }

    #[test]
    fn csi_levels_grow_with_the_longest_reference() {
        let adj = |len: i64, ms: i32| {
            let mut e = Vec::new();
            let (mut ms, mut nl) = (ms, 0);
            let r = adjust_csi_settings(len, &mut ms, &mut nl, &mut Log::new(&mut e));
            (
                r.map(|()| (ms, nl)),
                String::from_utf8_lossy(&e).into_owned(),
            )
        };
        assert_eq!(adj(1000, 14), (Ok((14, 0)), String::new()));
        assert_eq!(adj(1 << 29, 14), (Ok((14, 6)), String::new()));
        assert_eq!(adj(541_556_283, 14), (Ok((14, 6)), String::new()));
        // beyond 9 levels: min_shift is raised, with a warning
        assert_eq!(
            adj(1 << 40, 1),
            (
                Ok((14, 9)),
                "[W::hts_adjust_csi_settings] Adjusted min_shift from 1 to 14 due to longest reference of 1099511627776 bases.\n"
                    .into()
            )
        );
        // 36 + 27 = 63: maxpos is negative, the C loop never ends
        assert_eq!(adj(1000, 36).0, Err(()));
    }
    #[test]
    fn introsort_sorts_by_start_like_ksort() {
        let mut v: Vec<Pair> = (0..200u64)
            .map(|i| Pair {
                u: (i * 7919) % 101,
                v: i,
            })
            .collect();
        let mut w = v.clone();
        introsort(&mut v);
        assert!(v.windows(2).all(|p| p[0].u <= p[1].u));
        w.sort_by_key(|p| p.u);
        assert_eq!(
            v.iter().map(|p| p.u).collect::<Vec<_>>(),
            w.iter().map(|p| p.u).collect::<Vec<_>>()
        );
    }

    /// A record in the window of the last one is pushed without the long way round: the same
    /// index, results and messages as when every push takes it.
    #[test]
    fn the_short_way_of_a_push_changes_nothing() {
        let mut state = 0x2027_4105u64;
        let mut to = |n: i64| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            ((state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 20) % n.max(1) as u64) as i64
        };
        let (mut short, mut errors) = (0, 0);
        for round in 0..600 {
            let (fmt, min_shift, n_lvls) = match round % 6 {
                0 => (IdxFmt::Csi, 14, 0),
                1 => (IdxFmt::Csi, 8, 3),
                2 => (IdxFmt::Csi, 1 + to(30) as i32, to(9) as i32),
                _ => (IdxFmt::Bai, 14, 5),
            };
            let (mut e1, mut e2) = (Vec::new(), Vec::new());
            let (mut l1, mut l2) = (Log::new(&mut e1), Log::new(&mut e2));
            let mut a = IdxBuild::new(3, fmt, 77, min_shift, n_lvls);
            let mut b = a.clone();
            let (mut tid, mut beg, mut off) = (0i32, to(1000), 100u64);
            let step = [3, 300, 20_000][to(3) as usize];
            for _ in 0..300 {
                match to(60) {
                    0 => (tid, beg) = (tid + 1, to(5) - 1),
                    1 => beg = beg / (1 << 14) * (1 << 14) + (1 << 14) - to(3),
                    2 if round % 2 == 0 => beg -= to(4),
                    3 if round % 2 == 0 => tid = -1,
                    _ => beg += to(step),
                }
                let len = match to(30) {
                    0 => 0,
                    1 => to(100_000),
                    2 if round % 10 == 0 => -1,
                    _ => 1 + to(200),
                };
                off += to(1000) as u64;
                let mapped = to(4) != 0;
                short += usize::from(beg + len <= a.z.window_end);
                b.z.window_end = i64::MIN;
                let r = a.push(tid, beg, beg + len, off, mapped, &mut l1);
                assert_eq!(r, b.push(tid, beg, beg + len, off, mapped, &mut l2));
                if r.is_err() {
                    errors += 1;
                    break;
                }
            }
            assert_eq!(a.finish(off + 5), b.finish(off + 5));
            assert!(a.push(0, 1, 2, 3, true, &mut l1).is_ok());
            assert_eq!(a.serialize(fmt), b.serialize(fmt), "round {round}");
            assert_eq!(e1, e2);
        }
        assert!(short > 10_000 && errors > 50, "{short} {errors}");
    }

    /// Two records in one bin and one unplaced read, pushed by hand: the bytes of the
    /// `.bai`, worked from hts.c.
    #[test]
    fn a_small_bai_by_hand() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut idx = IdxBuild::new(1, IdxFmt::Bai, 100 << 16, 14, 5);
        idx.push(0, 10, 20, (100 << 16) + 50, true, &mut log)
            .expect("1");
        idx.push(0, 15, 25, (100 << 16) + 90, false, &mut log)
            .expect("2");
        idx.push(-1, -1, 0, (100 << 16) + 130, false, &mut log)
            .expect("3");
        idx.finish(200 << 16);
        let b = idx.serialize(IdxFmt::Bai);
        let mut want = b"BAI\x01".to_vec();
        want.extend_from_slice(&1i32.to_le_bytes());
        want.extend_from_slice(&2i32.to_le_bytes());
        // khash: 4681 -> bucket 1, 37450 -> bucket 2 of 4
        want.extend_from_slice(&4681u32.to_le_bytes());
        want.extend_from_slice(&1i32.to_le_bytes());
        want.extend_from_slice(&(100u64 << 16).to_le_bytes());
        want.extend_from_slice(&((100u64 << 16) + 90).to_le_bytes());
        want.extend_from_slice(&37450u32.to_le_bytes());
        want.extend_from_slice(&2i32.to_le_bytes());
        want.extend_from_slice(&(100u64 << 16).to_le_bytes());
        want.extend_from_slice(&((100u64 << 16) + 90).to_le_bytes());
        want.extend_from_slice(&1u64.to_le_bytes());
        want.extend_from_slice(&1u64.to_le_bytes());
        want.extend_from_slice(&1i32.to_le_bytes());
        want.extend_from_slice(&(100u64 << 16).to_le_bytes());
        want.extend_from_slice(&1u64.to_le_bytes());
        assert_eq!(b, want);
        // unsorted, then a new reference after unplaced reads
        let mut idx = IdxBuild::new(2, IdxFmt::Bai, 0, 14, 5);
        idx.push(0, 10, 20, 1, true, &mut log).expect("1");
        assert_eq!(idx.push(0, 5, 20, 2, true, &mut log), Err(PushError(None)));
        let mut idx = IdxBuild::new(2, IdxFmt::Bai, 0, 14, 5);
        idx.push(-1, -1, 0, 1, false, &mut log).expect("1");
        assert_eq!(idx.push(1, 5, 20, 2, true, &mut log), Err(PushError(None)));
        assert_eq!(
            idx.push(1, 1 << 29, (1 << 29) + 1, 2, true, &mut log),
            Err(PushError(Some(Errno::Range)))
        );
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::hts_idx_push] Unsorted positions on sequence #1: 11 followed by 6\n\
             [E::hts_idx_push] NO_COOR reads not in a single block at the end 1 -1\n\
             [E::hts_idx_check_range] Region 536870912..536870913 cannot be stored in a bai index. Try using a csi index\n"
        );
    }
}
