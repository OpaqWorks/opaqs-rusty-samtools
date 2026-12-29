//! samtools `bedidx.c`: BED / position-list reading (`bed_read`), the linear index over the
//! sorted intervals (`bed_index`, `bed_index_core`, `bed_minoff`), `bed_overlap`,
//! `bed_unify`, the command-line region merge (`bed_hash_regions`, `bed_insert`,
//! `bed_filter`) and `bed_reglist`.
//!
//! The table is htslib's `KHASH_MAP_INIT_STR` (FNV-1a), so `bed_reglist` produces the
//! regions in the bucket order the C program sees.
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::idxbuild::introsort_by;
use opaqs_hts::itr::{RegList, hts_parse_reg};
use opaqs_hts::khash::KhStr;
use opaqs_hts::kseq::{GzFile, KLines};
use opaqs_hts::log::{Errno, Log};
use std::io::Read;

/// `LIDX_SHIFT`.
const LIDX_SHIFT: u32 = 13;
/// `ALL`.
pub const ALL: i32 = 0;
/// `FILTERED`.
pub const FILTERED: i32 = 1;

/// The largest linear index this port allocates (entries); beyond it `bed_index_core`
/// fails with `ENOMEM`, which is what the C program does when `realloc` cannot give the
/// memory (1 GiB of `int`s here).
const MAX_LIDX: i64 = 1 << 28;

/// `bed_reglist_t`.
#[derive(Debug, Clone, Default)]
pub struct BedRegList {
    /// `a[0..n]` as (beg, end).
    pub a: Vec<(i64, i64)>,
    /// `idx` (empty = NULL).
    idx: Vec<i32>,
    pub filter: i32,
    max_idx: i64,
}

/// The region hash (`reghash_t`).
pub type RegHash = KhStr<BedRegList>;

fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `bed_index_core`: `Err(ENOMEM)` when the index would be too large.
fn bed_index_core(r: &mut BedRegList) -> Result<(), Errno> {
    let mut idx: Vec<i32> = Vec::new();
    let mut last_end: i64 = 0;
    for (i, &(b, e)) in r.a.iter().enumerate() {
        let beg = if b >= 0 { b >> LIDX_SHIFT } else { 0 };
        let end = if e >= 0 { e >> LIDX_SHIFT } else { 0 };
        if end < last_end {
            // can happen for a containment
            continue;
        }
        if end + 1 > MAX_LIDX {
            return Err(Errno::NoMem);
        }
        // (grown as `Vec` grows: a list of regions extends it again and again)
        let more = ((end + 1) as usize).saturating_sub(idx.len());
        if more > 0 {
            idx.try_reserve(more).map_err(|_| Errno::NoMem)?;
            idx.resize((end + 1) as usize, 0);
        }
        // fill any gap before this region by pointing to the previous one; not past the end of
        // the index, where C writes on when the end of a region is 2^63 or more (`-1` in the
        // file) and so lies before its start (ledger D4)
        let mut j = last_end;
        while j < beg.min(end + 1) {
            idx[j as usize] = if i > 0 { i as i32 - 1 } else { 0 };
            j += 1;
        }
        while j <= end {
            idx[j as usize] = i as i32;
            j += 1;
        }
        last_end = end + 1;
    }
    r.idx = idx;
    r.max_idx = last_end;
    Ok(())
}

fn lt_pair_pos(a: &(i64, i64), b: &(i64, i64)) -> bool {
    if a.0 == b.0 { a.1 < b.1 } else { a.0 < b.0 }
}

/// `bed_index`.
fn bed_index(h: &mut RegHash) -> Result<(), Errno> {
    for k in 0..h.end() {
        if h.exist(k) {
            let p = h.val_mut(k);
            p.idx.clear();
            introsort_by(&mut p.a, &lt_pair_pos);
            bed_index_core(p)?;
        }
    }
    Ok(())
}

/// `bed_minoff`.
fn bed_minoff(p: &BedRegList, beg: i64) -> usize {
    if !p.idx.is_empty() && p.max_idx > 0 && beg >= 0 {
        let i = beg >> LIDX_SHIFT;
        let v = if i >= p.max_idx {
            p.idx[(p.max_idx - 1) as usize]
        } else {
            p.idx[i as usize]
        };
        return usize::try_from(v).unwrap_or(0);
    }
    0
}

/// `bed_overlap(h, chr, beg, end)`.
pub fn bed_overlap(h: &RegHash, chr: &[u8], beg: i64, end: i64) -> bool {
    let chr = &chr[..chr.iter().position(|&c| c == 0).unwrap_or(chr.len())];
    let k = h.get_key(&chr.to_vec());
    if k == h.end() {
        return false;
    }
    let p = h.val(k);
    if p.a.is_empty() {
        return false;
    }
    for &(b, e) in p.a.get(bed_minoff(p, beg)..).unwrap_or(&[]) {
        if b >= end {
            break;
        }
        if e > beg && b < end {
            return true;
        }
    }
    false
}

/// `bed_unify`: drop contained intervals and merge overlapping ones (the list is sorted).
///
/// Ledger D17: the linear index is made anew for a list that became shorter. C keeps the old one,
/// whose numbers then lie too far right: `view -P` with regions that overlap or touch drops reads
/// inside them, exit status 0.
pub fn bed_unify(h: &mut RegHash) {
    for k in 0..h.end() {
        if !h.exist(k) {
            continue;
        }
        let p = h.val_mut(k);
        if p.a.is_empty() {
            continue;
        }
        let mut new_n = 0;
        for j in 1..p.a.len() {
            if p.a[new_n].1 < p.a[j].0 {
                new_n += 1;
                p.a[new_n] = p.a[j];
            } else if p.a[new_n].1 < p.a[j].1 {
                p.a[new_n].1 = p.a[j].1;
            }
        }
        if new_n + 1 < p.a.len() {
            p.a.truncate(new_n + 1);
            if !p.idx.is_empty() && bed_index_core(p).is_err() {
                p.idx.clear();
            }
        }
    }
}

/// The outcome of `bed_read`.
#[derive(Debug)]
pub enum BedReadError {
    /// `errno` for `print_error_errno` (`None` = 0: a parse error already reported).
    Errno(Option<Errno>),
}

/// `bed_read(fn)`: the region hash, or the error (the parse error message is written to
/// `err`, as `fprintf(stderr, ...)`).
pub fn bed_read(
    fname: &str,
    stdin: Option<StdinSource<'_>>,
    log: &mut Log<'_>,
) -> Result<RegHash, BedReadError> {
    let mut h = RegHash::new();
    // fp = strcmp(fn, "-") ? gzopen(fn, "r") : gzdopen(fileno(stdin), "r")
    // gzclose of the gzdopen'ed fd 0 closes it: the caller marks standard input closed
    // after this (StdinSource::Closed)
    let src: Box<dyn Read + '_> = if fname == "-" {
        match stdin {
            // fd 0 already closed by an earlier "-" list: every read fails (kseq sees the
            // end of the input), then gzclose's close(0) fails with EBADF
            None | Some(StdinSource::Closed) => {
                return Err(BedReadError::Errno(Some(Errno::BadF)));
            }
            Some(s) => s.into_reader(),
        }
    } else {
        if std::fs::metadata(fname).is_ok_and(|m| m.is_dir()) {
            // Linux: open(2) of a directory succeeds and the first read fails (EISDIR);
            // ks_getuntil stops, gzclose reports Z_OK: an empty list, so no read at all, exit
            // status 0. Refused (ledger D17)
            return Err(BedReadError::Errno(Some(Errno::IsDir)));
        }
        match opaqs_hts::hfile::open_file(std::path::Path::new(fname)) {
            Ok(f) => Box::new(f),
            Err(e) => return Err(BedReadError::Errno(Some(e))),
        }
    };
    let mut ks = KLines::new(GzFile::new(src), 8192);
    let mut line: u32 = 0;
    let mut s = Vec::new();
    loop {
        let ks_len = ks.getline(&mut s);
        if ks_len < 0 {
            break;
        }
        if ks_len == 0 {
            continue;
        }
        line = line.wrapping_add(1);
        let cs = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
        let mut r = 0;
        while r < cs.len() && isspace(cs[r]) {
            r += 1;
        }
        if r == cs.len() || cs[r] == b'#' {
            continue;
        }
        let mut re = r;
        while re < cs.len() && !isspace(cs[re]) {
            re += 1;
        }
        let name = cs[r..re].to_vec();
        let (mut beg, mut end) = (0u64, 0u64);
        let mut num = 0;
        if re < cs.len() {
            let (n, v) = opaqs_hts::faidx::sscanf_u64(&cs[re + 1..], 2);
            num = n;
            if !v.is_empty() {
                beg = v[0];
            }
            if v.len() > 1 {
                end = v[1];
            }
        }
        if num == 1 {
            // VCF-style: counts from 1
            end = beg;
            beg = beg.wrapping_sub(1);
        }
        if num < 1 || end < beg {
            if name == b"browser" || name == b"track" {
                continue;
            }
            let m = if num < 1 {
                format!("[bed_read] Parse error reading \"{fname}\" at line {line}\n")
            } else {
                format!(
                    "[bed_read] Parse error reading \"{fname}\" at line {line} : end ({end}) must not be less than start ({beg})\n"
                )
            };
            let _ = log.err().write_all(m.as_bytes());
            return Err(BedReadError::Errno(None));
        }
        // put reg in the hash table if not already there: `kh_get` first, `kh_put` only for
        // a new name (bedidx.c 319-330). `kh_put` grows a full table before it looks the key
        // up, so putting every line would grow it on a repeated name and change the bucket
        // order that `bed_reglist` hands out
        let mut k = h.get_key(&name);
        if k == h.end() {
            let (kk, _) = h
                .put_key(name)
                .map_err(|()| BedReadError::Errno(Some(Errno::NoMem)))?;
            *h.val_mut(kk) = BedRegList::default();
            k = kk;
        }
        h.val_mut(k).a.push((beg as i64, end as i64));
    }
    if ks.file().damaged() {
        // gzclose returned Z_BUF_ERROR (the gzip data ended early); errno as left by zlib,
        // taken as unset (written from knowledge). After a data error gzclose says Z_OK and C
        // goes on with the regions in front of the damage (bedidx.c:361, "FIXME: Need to check
        // for errors in ks_getuntil"): refused (ledger D17)
        return Err(BedReadError::Errno(ks.file().errno));
    }
    bed_index(&mut h).map_err(|e| BedReadError::Errno(Some(e)))?;
    Ok(h)
}

/// `bed_insert(h, reg, beg, end)`.
fn bed_insert(h: &mut RegHash, reg: &[u8], beg: i64, end: i64) {
    let key = reg.to_vec();
    let mut k = h.get_key(&key);
    if k == h.end() {
        let Ok((kk, _)) = h.put_key(key) else {
            return;
        };
        *h.val_mut(kk) = BedRegList::default();
        k = kk;
    }
    h.val_mut(k).a.push((beg, end));
}

/// `bed_filter(h, t)`: keep in `h` only what overlaps `t`.
fn bed_filter(h: &mut RegHash, t: &RegHash) {
    for l in 0..t.end() {
        if !t.exist(l) || t.val(l).a.is_empty() {
            continue;
        }
        let reg = t.key_ref(l).clone();
        let k = h.get_key(&reg);
        if k == h.end() || h.val(k).a.is_empty() {
            continue;
        }
        let q = t.val(l).a.clone();
        let p = h.val(k).clone();
        let mut new_a = Vec::new();
        for &(beg, end) in &q {
            let min_off = bed_minoff(&p, beg);
            for &(pb, pe) in p.a.get(min_off..).unwrap_or(&[]) {
                if pb >= end {
                    break;
                }
                if pe > beg && pb < end {
                    new_a.push((pb.max(beg), pe.min(end)));
                }
            }
        }
        let pv = h.val_mut(k);
        if new_a.is_empty() {
            pv.filter = ALL;
        } else {
            pv.a = new_a;
            pv.filter = FILTERED;
        }
    }
}

/// `bed_hash_regions(reg_hash, regs, 0, n, &op)`: insert the command-line regions (no BED
/// file: `op` set to 1) or filter the BED file's intervals with them (`op` stays 0).
/// `Err(errno)` where C returns NULL.
pub fn bed_hash_regions(
    reg_hash: Option<RegHash>,
    regs: &[String],
    op: &mut i32,
    log: &mut Log<'_>,
) -> Result<RegHash, Option<Errno>> {
    let had = reg_hash.is_some();
    let mut h = reg_hash.unwrap_or_else(|| {
        *op = 1;
        RegHash::new()
    });
    let mut t = RegHash::new();
    for r in regs {
        let rb = r.as_bytes();
        let rb = &rb[..rb.iter().position(|&c| c == 0).unwrap_or(rb.len())];
        let (name, beg, end) = match hts_parse_reg(rb, log) {
            Some((n, beg, end)) => {
                if n + 1 > 1024 {
                    let _ = log.err().write_all(
                        format!("Region name '{r}' is too long (bigger than 1024).\n").as_bytes(),
                    );
                    continue;
                }
                (rb[..n].to_vec(), beg, end)
            }
            None => {
                if rb.len() + 1 > 1024 {
                    let _ = log.err().write_all(
                        format!("Region name '{r}' is too long (bigger than 1024).\n").as_bytes(),
                    );
                    continue;
                }
                (rb.to_vec(), 0, i32::MAX)
            }
        };
        if *op != 0 {
            bed_insert(&mut h, &name, i64::from(beg), i64::from(end));
        } else {
            bed_insert(&mut t, &name, i64::from(beg), i64::from(end));
        }
    }
    if *op == 0 {
        bed_index(&mut t).map_err(Some)?;
        bed_unify(&mut t);
        bed_filter(&mut h, &t);
    }
    let _ = had;
    bed_index(&mut h).map_err(Some)?;
    bed_unify(&mut h);
    Ok(h)
}

/// `bed_reglist(h, filter, &n)`: the regions in bucket order (`None` when there are none).
pub fn bed_reglist(h: &RegHash, filter: i32) -> Option<Vec<RegList>> {
    let mut out = Vec::new();
    for i in 0..h.end() {
        if !h.exist(i) || h.val(i).filter < filter {
            continue;
        }
        let p = h.val(i);
        let max_end = p.a.iter().map(|&(_, e)| e).fold(0, i64::max);
        out.push(RegList {
            reg: Some(h.key_ref(i).clone()),
            intervals: p.a.clone(),
            tid: 0,
            min_beg: 0,
            max_end,
        });
    }
    (!out.is_empty()).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &[u8]) -> (Result<RegHash, BedReadError>, String) {
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.bed");
        std::fs::write(&p, text).expect("write");
        let mut e = Vec::new();
        let r = bed_read(&p.to_string_lossy(), None, &mut Log::new(&mut e));
        (
            r,
            String::from_utf8_lossy(&e).replace(&*p.to_string_lossy(), "F"),
        )
    }

    fn list(h: &RegHash, name: &str) -> Vec<(i64, i64)> {
        let k = h.get_key(&name.as_bytes().to_vec());
        if k == h.end() {
            vec![]
        } else {
            h.val(k).a.clone()
        }
    }

    /// BED and the 1-based two-column form, comments, browser/track lines, CRLF, sorting.
    #[test]
    fn bed_lines_follow_bed_read() {
        let (r, e) = read(b"# c\r\nbrowser x\ntrack y\nchr1\t100\t200\r\n  chr1 5 6 name\nchr2 10\n\n\r\nchr1\t0\t1\n");
        let h = r.expect("bed");
        assert_eq!(e, "");
        assert_eq!(list(&h, "chr1"), vec![(0, 1), (5, 6), (100, 200)]);
        assert_eq!(list(&h, "chr2"), vec![(9, 10)]);
        assert!(bed_overlap(&h, b"chr1", 150, 151));
        assert!(!bed_overlap(&h, b"chr1", 200, 300));
        assert!(!bed_overlap(&h, b"chr9", 0, 10));
        let (r, e) = read(b"chr1 5 1\n");
        assert!(matches!(r, Err(BedReadError::Errno(None))));
        assert_eq!(
            e,
            "[bed_read] Parse error reading \"F\" at line 1 : end (1) must not be less than start (5)\n"
        );
        let (_, e) = read(b"\nchr1\nchr2 0\n");
        assert_eq!(e, "[bed_read] Parse error reading \"F\" at line 1\n");
        let (_, e) = read(b"chr1 1\nchr2 0\n");
        assert_eq!(
            e,
            "[bed_read] Parse error reading \"F\" at line 2 : end (0) must not be less than start (18446744073709551615)\n"
        );
    }

    /// The end `-1` is 2^64 - 1 for `%llu`: a region that holds nothing, and the ones around it
    /// stay what they are.
    #[test]
    fn a_region_that_ends_before_it_starts_is_no_region() {
        let (r, _) = read(b"c\t16384\t18446744073709551615\n");
        assert!(!bed_overlap(&r.expect("bed"), b"c", 0, 1 << 40));
        let (r, _) = read(b"c\t100000\t-1\nc\t5\t10\nc\t120000\t130000\n");
        let h = r.expect("bed");
        for (beg, end, hit) in [
            (0, 5, false),
            (0, 6, true),
            (9, 10, true),
            (10, 100_500, false),
            (110_000, 120_001, true),
            (129_999, 200_000, true),
            (130_000, 200_000, false),
        ] {
            assert_eq!(bed_overlap(&h, b"c", beg, end), hit, "{beg}-{end}");
        }
    }

    /// Ledger D17: C keeps the linear index of the longer list, finds nothing in the last bin of
    /// the merged region and takes a filter there for one of nothing.
    #[test]
    fn the_index_follows_the_merged_list() {
        let (r, _) = read(b"chr1\t0\t10000\nchr1\t9000\t20000\nchr1\t19000\t30000\n");
        let mut h = r.expect("bed");
        bed_unify(&mut h);
        assert_eq!(list(&h, "chr1"), vec![(0, 30000)]);
        assert!(bed_overlap(&h, b"chr1", 100, 200));
        // bin 3 (24576..) was entry 2 of the longer list
        assert!(bed_overlap(&h, b"chr1", 25000, 25001));
        assert!(!bed_overlap(&h, b"chr1", 30000, 30001));
        let mut t = RegHash::new();
        bed_insert(&mut t, b"chr1", 25000, 25010);
        bed_index(&mut t).expect("index");
        bed_filter(&mut h, &t);
        assert_eq!(h.val(h.get_key(&b"chr1".to_vec())).filter, FILTERED);
        assert_eq!(list(&h, "chr1"), vec![(25000, 25010)]);
    }

    /// bed_hash_regions: regions alone are inserted and unified; with a BED file they
    /// filter it, and only filtered entries reach the region list.
    #[test]
    fn region_merging_follows_bed_hash_regions() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut op = 0;
        let regs: Vec<String> = ["c1:10-20", "c1:15-30", "c2", "c1:100-"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        let h = bed_hash_regions(None, &regs, &mut op, &mut log).expect("hash");
        assert_eq!(op, 1);
        // "c1:100-" does not parse (an empty end is 0, beg >= end): taken as a name
        assert_eq!(list(&h, "c1"), vec![(9, 30)]);
        assert_eq!(list(&h, "c1:100-"), vec![(0, i64::from(i32::MAX))]);
        assert_eq!(list(&h, "c2"), vec![(0, i64::from(i32::MAX))]);
        let mut bed = RegHash::new();
        bed_insert(&mut bed, b"c1", 0, 12);
        bed_insert(&mut bed, b"c1", 25, 50);
        bed_insert(&mut bed, b"c3", 0, 5);
        let mut op = 0;
        let regs: Vec<String> = vec!["c1:5-30".into()];
        let h = bed_hash_regions(Some(bed), &regs, &mut op, &mut log).expect("hash");
        assert_eq!(op, 0);
        assert_eq!(list(&h, "c1"), vec![(4, 12), (25, 30)]);
        let rl = bed_reglist(&h, FILTERED).expect("list");
        assert_eq!(rl.len(), 1);
        assert_eq!(rl[0].reg.as_deref(), Some(&b"c1"[..]));
        assert_eq!(rl[0].max_end, 30);
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[W::hts_parse_decimal] Invalid numeric value [truncated]\n"
        );
    }
}
