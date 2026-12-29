//! Loading `.bai` / `.csi` (and `.tbi`) indexes as `hts_idx_load3` does (`idx_read`,
//! `idx_read_core` with the linear-index fill-in and `update_loff`): the whole index is kept
//! for region queries (see `itr`), plus the per-reference counts `idxstats` reads.
use crate::bgzfio::BgzfReader;
use crate::htsfile::HTS_IDX_DELIM;
use crate::idxbuild::{Bins, IdxBuild, Lidx, Pair};
use crate::khash::KhInt;
use crate::log::{Errno, Log};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IdxFmt {
    Bai,
    Csi,
    Tbi,
}

/// A loaded `hts_idx_t`: the bins and linear index of every reference (`idx`), plus the
/// per-reference statistics `idxstats` reads.
#[derive(Debug, Clone)]
pub struct Index {
    pub fmt: IdxFmt,
    pub min_shift: i32,
    pub n_lvls: i32,
    /// Per reference: the (mapped, unmapped) of the metadata pseudo-bin when it has >1 chunk.
    pub meta: Vec<Option<(u64, u64)>>,
    pub n_no_coor: u64,
    /// The index itself (bins in khash bucket order, linear index, `n_no_coor`).
    pub idx: IdxBuild,
    /// `fmt == HTS_FMT_CRAI`: the `hts_cram_idx_t` stand-in `index_load` makes for a CRAM
    /// file. The `.crai` itself lives in the file's reader (`fd->index`); `idx` is empty.
    pub cram: bool,
}

impl Index {
    /// `hts_idx_get_stat`: `None` where htslib returns -1 (`idxstats` then prints whatever
    /// its uninitialised variables hold; see the ledger).
    pub fn get_stat(&self, tid: usize) -> Option<(u64, u64)> {
        self.meta.get(tid).copied().flatten()
    }
}
/// `hts_idx_init`'s `n_bins` with C `int` shift semantics on x86 (shift count mod 32).
#[cfg(test)]
fn n_bins(n_lvls: i32) -> u32 {
    let sh = (3i32.wrapping_mul(n_lvls).wrapping_add(3)) as u32;
    (1i32.wrapping_shl(sh).wrapping_sub(1) / 7) as u32
}

struct Rd<'a, 'l, 'w> {
    fp: BgzfReader<'a>,
    log: &'l mut Log<'w>,
}

/// The refusal of an index that cannot be right (ledger D17, D12): samtools 1.25 leaves out the
/// reads of a bin it does not know, exit status 0, or looks for it for ever.
fn damaged(log: &mut Log<'_>, what: &str) {
    log.error(
        "idx_read",
        format!(
            "The index is damaged: {what}, which no index of this kind can have. Make it again \
             with 'index'"
        ),
    );
}

impl Rd<'_, '_, '_> {
    fn bytes<const N: usize>(&mut self) -> Option<[u8; N]> {
        let mut b = [0u8; N];
        (self.fp.read(&mut b, self.log) == N as i64).then_some(b)
    }
    fn u32(&mut self) -> Option<u32> {
        self.bytes::<4>().map(u32::from_le_bytes)
    }
    fn u64(&mut self) -> Option<u64> {
        self.bytes::<8>().map(u64::from_le_bytes)
    }
    fn skip(&mut self, mut n: u64) -> Option<()> {
        let mut buf = vec![0u8; 1 << 16];
        while n > 0 {
            let k = n.min(buf.len() as u64) as usize;
            if self.fp.read(&mut buf[..k], self.log) != k as i64 {
                return None;
            }
            n -= k as u64;
        }
        Some(())
    }
}

/// `idx_read_core` for `n` references: `Err(())` for every failure (htslib's -1/-2/-3 all
/// fail the load). Nothing is allocated from a count before its data has been read: the
/// per-reference tables grow one reference at a time (C `calloc`s them for the claimed
/// count, untouched pages it never commits, and then fails at the end of the file), the
/// bins one by one, chunks and linear entries in bounded steps.
fn read_core(r: &mut Rd<'_, '_, '_>, idx: &mut IdxBuild, fmt: IdxFmt, n: i32) -> Result<(), ()> {
    idx.bidx.clear();
    idx.lidx.clear();
    idx.n = n;
    for i in 0..usize::try_from(n).unwrap_or(0) {
        idx.bidx.push(None);
        idx.lidx.push(Lidx::default());
        let mut h: KhInt<Bins> = KhInt::new();
        let nb = r.u32().ok_or(())? as i32;
        if nb < 0 {
            return Err(());
        }
        for _ in 0..nb {
            let key = r.u32().ok_or(())?;
            // the last one is the bin of the counts (META_BIN); with 10 levels C's number of bins
            // is no longer an `int`, and any bin can be
            if idx.n_lvls < 10 && key > idx.n_bins.wrapping_add(1) as u32 {
                damaged(r.log, &format!("reference {i} has a bin number {key}"));
                return Err(());
            }
            let (k, absent) = h.put(key)?;
            if absent == 0 {
                // duplicate bin number
                return Err(());
            }
            let loff = if fmt == IdxFmt::Csi {
                r.u64().ok_or(())?
            } else {
                0
            };
            let nc = r.u32().ok_or(())? as i32;
            if nc < 0 {
                return Err(());
            }
            // the chunks arrive in one read; grow with what really comes in
            let mut list = Vec::with_capacity((nc as usize).min(1 << 16));
            for _ in 0..nc {
                let u = r.u64().ok_or(())?;
                let v = r.u64().ok_or(())?;
                list.push(Pair { u, v });
            }
            *h.val_mut(k) = Bins { loff, list };
        }
        idx.bidx[i] = Some(h);
        if fmt != IdxFmt::Csi {
            // load linear index
            let x = r.u32().ok_or(())? as i32;
            if x < 0 {
                return Err(());
            }
            let mut off = Vec::with_capacity((x as usize).min(1 << 20));
            for _ in 0..x {
                off.push(r.u64().ok_or(())?);
            }
            // stop at the first non-zero entry, then fill missing values (older samtools
            // and tabix leave zeros)
            let ln = off.len();
            let mut k = 0;
            while k < ln && off[k] == 0 {
                k += 1;
            }
            let mut j = ln.saturating_sub(1);
            while j > k {
                if off[j - 1] == 0 {
                    off[j - 1] = off[j];
                }
                j -= 1;
            }
            idx.lidx[i] = Lidx {
                n: i64::from(x),
                offset: off,
            };
            idx.update_loff(i, false);
        }
    }
    idx.n_no_coor = r.u64().unwrap_or(0);
    Ok(())
}

/// The idxstats view of a loaded index: (mapped, unmapped) of each reference's pseudo-bin.
fn meta_of(idx: &IdxBuild) -> Vec<Option<(u64, u64)>> {
    let mb = idx.n_bins.wrapping_add(1) as u32;
    let n = usize::try_from(idx.n).unwrap_or(0);
    (0..n)
        .map(|i| {
            let h = idx.bidx[i].as_ref()?;
            let k = h.get(mb);
            if k == h.end() {
                return None;
            }
            let p = h.val(k);
            (p.list.len() > 1).then(|| (p.list[1].u, p.list[1].v))
        })
        .collect()
}

fn finish_load(fmt: IdxFmt, idx: IdxBuild) -> Index {
    Index {
        fmt,
        min_shift: idx.min_shift,
        n_lvls: idx.n_lvls,
        meta: meta_of(&idx),
        n_no_coor: idx.n_no_coor,
        idx,
        cram: false,
    }
}

impl Index {
    /// An index with no references (what a caller holds where C would have none).
    pub fn empty() -> Self {
        finish_load(IdxFmt::Bai, IdxBuild::new(0, IdxFmt::Bai, 0, 14, 5))
    }

    /// The `hts_cram_idx_t` of `index_load` (sam.c:1665): it only points at the reader.
    pub fn crai() -> Self {
        let mut i = finish_load(IdxFmt::Csi, IdxBuild::new(0, IdxFmt::Csi, 0, 14, 5));
        i.cram = true;
        i
    }
}

/// `sam_index_load2(fp, fn, fnidx)` (`silent` false) or `sam_index_load3(fp, fn, fnidx,
/// HTS_IDX_SILENT_FAIL)` (`silent` true): by the file's format, `hts_idx_load3` for BAM and
/// SAM, `cram_index_load` into the reader for CRAM (which ignores `silent`), nothing for
/// other formats. The `errno` the search left behind comes back too (`None`: unchanged).
pub fn sam_index_load_fp(
    fp: &mut crate::htsfile::HtsFile<'_>,
    fname: &str,
    fnidx: Option<&str>,
    silent: bool,
    log: &mut Log<'_>,
) -> (Option<Index>, Option<Errno>) {
    use crate::htsfile::Format;
    let mut errno: Option<Errno> = None;
    match fp.format.format {
        Format::Bam | Format::Sam => {
            let i = idx_load3(fname, fnidx, silent, log, &mut errno);
            (i, errno)
        }
        Format::Cram => {
            let ok = fp
                .cram_mut()
                .is_some_and(|c| c.index_load(fname, fnidx, log, &mut errno));
            (ok.then(Index::crai), errno)
        }
        _ => (None, None),
    }
}

/// `hts_idx_destroy(idx)`: for the `hts_cram_idx_t` of a CRAM file, `cram_index_free` of the
/// reader (a later `sam_index_load` reads the `.crai` again); other indexes are dropped.
pub fn hts_idx_destroy(fp: &mut crate::htsfile::HtsFile<'_>, idx: Index) {
    let cram = idx.cram;
    drop(idx);
    if cram && let Some(c) = fp.cram_mut() {
        c.index_free();
    }
}

/// `idx_read(fn)`: `Err(errno)` when the index cannot be used (errno as far as known).
fn idx_read(fnidx: &str, log: &mut Log<'_>) -> Result<Index, Option<Errno>> {
    // bgzf_open(fn, "r") = hopen(fn, "r") (URL schemes included), then bgzf_read_init with
    // the index's own name
    let hf = crate::hfile::hopen(fnidx, None, log).map_err(Some)?;
    let fp = BgzfReader::new(hf, Some(fnidx), log).map_err(Some)?;
    let mut r = Rd { fp, log };
    let magic = r.bytes::<4>().ok_or(None)?;
    match &magic {
        b"CSI\x01" => {
            let min_shift = r.u32().ok_or(None)? as i32;
            let n_lvls = r.u32().ok_or(None)? as i32;
            let l_meta = r.u32().ok_or(None)?;
            let mut meta = vec![0u8; 0];
            if l_meta > 0 {
                let mut left = u64::from(l_meta);
                let mut buf = vec![0u8; 1 << 16];
                while left > 0 {
                    let k = left.min(buf.len() as u64) as usize;
                    if r.fp.read(&mut buf[..k], r.log) != k as i64 {
                        return Err(None);
                    }
                    meta.extend_from_slice(&buf[..k]);
                    left -= k as u64;
                }
            }
            let n = r.u32().ok_or(None)?;
            if n > i32::MAX as u32 {
                return Err(None);
            }
            // htslib writes 0 to 10 levels (10: `tabix -C -m 1` to `-m 3`), and beside them any
            // `min_shift` that an option names, raised until the longest contig fits: more than
            // 64 bits of position too (`index -c -m 40` gives 55 with 9 levels)
            if !(0..=10).contains(&n_lvls) || !(0..=1 << 16).contains(&min_shift) {
                let m = format!("it has a min_shift of {min_shift} and {n_lvls} levels");
                damaged(r.log, &m);
                return Err(None);
            }
            let mut idx = IdxBuild::new(0, IdxFmt::Csi, 0, min_shift, n_lvls);
            idx.set_meta(&meta);
            read_core(&mut r, &mut idx, IdxFmt::Csi, n as i32).map_err(|()| None)?;
            Ok(finish_load(IdxFmt::Csi, idx))
        }
        b"TBI\x01" => {
            let x = r.bytes::<32>().ok_or(None)?;
            let n = u32::from_le_bytes([x[0], x[1], x[2], x[3]]);
            if n > i32::MAX as u32 {
                return Err(None);
            }
            let mut idx = IdxBuild::new(0, IdxFmt::Tbi, 0, 14, 5);
            let l_nm = u32::from_le_bytes([x[28], x[29], x[30], x[31]]);
            if l_nm > u32::MAX - 29 {
                return Err(None);
            }
            r.skip(u64::from(l_nm)).ok_or(None)?;
            read_core(&mut r, &mut idx, IdxFmt::Tbi, n as i32).map_err(|()| None)?;
            Ok(finish_load(IdxFmt::Tbi, idx))
        }
        b"BAI\x01" => {
            let n = r.u32().ok_or(None)?;
            if n > i32::MAX as u32 {
                return Err(None);
            }
            let mut idx = IdxBuild::new(0, IdxFmt::Bai, 0, 14, 5);
            read_core(&mut r, &mut idx, IdxFmt::Bai, n as i32).map_err(|()| None)?;
            Ok(finish_load(IdxFmt::Bai, idx))
        }
        _ => Err(Some(Errno::Inval)),
    }
}
fn mtime_secs(p: &str) -> Option<i64> {
    let m = std::fs::metadata(p).ok()?.modified().ok()?;
    Some(match m.duration_since(std::time::UNIX_EPOCH) {
        Ok(d) => d.as_secs() as i64,
        Err(e) => -(e.duration().as_secs() as i64) - i64::from(e.duration().subsec_nanos() > 0),
    })
}

fn exists(p: &str) -> bool {
    std::fs::metadata(p).is_ok()
}

/// `hts_idx_check_local(fn, HTS_FMT_BAI, &fnidx)`: the first of `fn.csi`, `fn` with its
/// extension replaced by `.csi`, `fn.bai`, `fn` with `.bai` that exists.
fn check_local(fname: &str, log: &mut Log<'_>, errno: &mut Option<Errno>) -> Option<String> {
    check_local_exts(fname, [".csi", ".bai"], log, errno)
}

/// `hts_idx_check_local(fn, HTS_FMT_CRAI, &fnidx)`: `fn.csi`, `fn` with `.csi`, `fn.crai`,
/// `fn` with `.crai`.
pub(crate) fn check_local_crai(
    fname: &str,
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> Option<String> {
    check_local_exts(fname, [".csi", ".crai"], log, errno)
}

/// The local file name `hts_idx_check_local` works on: a `file://localhost/` or `file:///`
/// prefix dropped (keeping the `/`). The `_WIN32` rule that then drops the `/` before a
/// `C:/` drive is not taken, as `hopen` does not take it for the file itself (ledger D5).
fn local_fn(fname: &str) -> &str {
    if fname.starts_with("file://localhost/") {
        &fname[16..]
    } else if fname.starts_with("file:///") {
        &fname[7..]
    } else {
        fname
    }
}

fn check_local_exts(
    fname: &str,
    exts: [&str; 2],
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> Option<String> {
    let f = local_fn(fname);
    log.info("hts_idx_check_local", format!("Using alignment file '{f}'"));
    let b = f.as_bytes();
    let last_dot = (1..b.len()).rev().find(|&i| b[i] == b'.');
    for ext in exts {
        let a = format!("{f}{ext}");
        if exists(&a) {
            return Some(a);
        }
        *errno = Some(Errno::NoEnt);
        if let Some(i) = last_dot {
            let c = format!("{}{ext}", &f[..i]);
            if exists(&c) {
                return Some(c);
            }
        }
    }
    None
}

/// `sam_index_load2(fp, fn, fnidx)` for a BAM/SAM file (`hts_idx_load3(..., HTS_FMT_BAI,
/// HTS_IDX_SAVE_REMOTE)`). Errors are logged as htslib logs them.
pub fn sam_index_load2(fname: &str, fnidx: Option<&str>, log: &mut Log<'_>) -> Option<Index> {
    sam_index_load2_errno(fname, fnidx, log).0
}

/// [`sam_index_load2`] and the `errno` the search left behind (`None`: unchanged), as a
/// failed `stat` of a missing `fn.csi` leaves ENOENT even when the `.bai` is then found.
pub fn sam_index_load2_errno(
    fname: &str,
    fnidx: Option<&str>,
    log: &mut Log<'_>,
) -> (Option<Index>, Option<Errno>) {
    let mut errno: Option<Errno> = None;
    let i = idx_load3(fname, fnidx, false, log, &mut errno);
    (i, errno)
}

/// `hts_idx_load3(fn, fnidx, HTS_FMT_BAI, HTS_IDX_SILENT_FAIL)` (what `sam_index_load3`
/// with that flag does for SAM and BAM): no "Could not retrieve" / "Could not load local
/// index file" line when there is no index or it does not load; other messages stay.
pub fn sam_index_load3_silent(
    fname: &str,
    fnidx: Option<&str>,
    log: &mut Log<'_>,
) -> Option<Index> {
    let mut errno: Option<Errno> = None;
    idx_load3(fname, fnidx, true, log, &mut errno)
}

fn idx_load3(
    fname: &str,
    fnidx: Option<&str>,
    silent: bool,
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> Option<Index> {
    let Some(fnidx) = fnidx else {
        // idx_find_and_load
        if let Some(p) = fname.find(HTS_IDX_DELIM) {
            let main = &fname[..p];
            let idx = &fname[p + HTS_IDX_DELIM.len()..];
            return idx_load3(main, Some(idx), silent, log, errno);
        }
        let Some(found) = check_local(fname, log, errno) else {
            if silent {
                return None;
            }
            log.error(
                "idx_find_and_load",
                format!("Could not retrieve index file for '{fname}'"),
            );
            return None;
        };
        return idx_load3(fname, Some(&found), silent, log, errno);
    };
    if let (Some(m), Some(i)) = (mtime_secs(fname), mtime_secs(fnidx))
        && i < m
    {
        log.warning(
            "hts_idx_load3",
            format!("The index file is older than the data file: {fnidx}"),
        );
    }
    match idx_read(fnidx, log) {
        Ok(i) => Some(i),
        Err(_) if silent => None,
        Err(e) => {
            let e = e.or(*errno);
            let tail = e.map_or_else(String::new, |e| format!(" : {}", e.strerror()));
            log.error(
                "hts_idx_load3",
                format!("Could not load local index file '{fnidx}'{tail}"),
            );
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_razf_index_is_refused_by_bgzf_read_init() {
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.bam.csi");
        let mut v = vec![
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'R', b'A', b'Z', b'F', 0, 0,
        ];
        // USIZE 0, CSIZE beyond the file: razf_info's validity check fails -> "no sizes"
        v.extend_from_slice(&[0u8; 8]);
        v.extend_from_slice(&[0xffu8; 8]);
        std::fs::write(&p, v).expect("write");
        let ps = p.to_string_lossy().into_owned();
        let mut e = Vec::new();
        let r = sam_index_load2("no-such-data.bam", Some(&ps), &mut Log::new(&mut e));
        assert!(r.is_none());
        assert_eq!(
            String::from_utf8_lossy(&e),
            format!(
                "[E::bgzf_read_init] Cannot decompress legacy RAZF format\n\
                 [E::razf_info] To decompress this file, use the following command:\n    gunzip {ps}\n\
                 This will likely produce a \"trailing garbage ignored\" message, which can\n\
                 usually be safely ignored.\n\
                 [E::hts_idx_load3] Could not load local index file '{ps}' : Exec format error\n"
            )
        );
    }

    /// C3: a damaged index claiming huge counts fails at the end of the file, as C does
    /// (its `calloc`s of the claimed count are never touched), without allocating from the
    /// counts: references, bins, chunks, linear entries, CSI metadata.
    #[test]
    fn huge_counts_fail_at_eof_without_allocating() {
        let dir = tempfile::tempdir().expect("tmp");
        let big: &[u8] = &0x7fff_ffffu32.to_le_bytes();
        let one: &[u8] = &1u32.to_le_bytes();
        let zero: &[u8] = &[0; 4];
        let (bai, csi): (&[u8], &[u8]) = (b"BAI\x01", b"CSI\x01");
        let (ms, nl): (&[u8], &[u8]) = (&14u32.to_le_bytes(), &5u32.to_le_bytes());
        let cases: Vec<(&str, Vec<u8>)> = vec![
            ("n_ref", [bai, big].concat()),
            ("n_bin", [bai, one, big].concat()),
            ("n_chunk", [bai, one, one, one, big].concat()),
            ("n_intv", [bai, one, zero, big].concat()),
            ("l_meta", [csi, ms, nl, big].concat()),
            ("csi n_ref", [csi, ms, nl, zero, big].concat()),
        ];
        for (what, body) in cases {
            let p = dir.path().join("x.bai");
            // read through BGZF, which takes an uncompressed file as it is (a .bai is one)
            std::fs::write(&p, &body).expect("write");
            let ps = p.to_string_lossy().into_owned();
            let mut e = Vec::new();
            let r = sam_index_load2("no-such-data.bam", Some(&ps), &mut Log::new(&mut e));
            assert!(r.is_none(), "{what}");
            assert_eq!(
                String::from_utf8_lossy(&e),
                format!("[E::hts_idx_load3] Could not load local index file '{ps}'\n"),
                "{what}"
            );
        }
    }

    #[test]
    fn meta_bin_numbers() {
        assert_eq!(n_bins(5) + 1, 37450);
        assert_eq!(n_bins(6) + 1, 299_594);
    }
}
