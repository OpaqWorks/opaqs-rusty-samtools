//! CRAM references for reading (cram_io.c:2211-3370): the `.fai` table, the entries made
//! from the @SQ lines, whole-sequence and portion loads, the reference counts that decide
//! between them, and the `UR` fallback of `cram_populate_ref`.
//!
//! The M5 lookup through `REF_CACHE` and `REF_PATH` (and `RAWDATA`) is in [`super::m5`]:
//! local files only; what it does not find sends the code on to the `UR` tag as in C.

use super::decode::RefView;
use super::m5;
use crate::bgzfio::BgzfReader;
use crate::header::{Hrecs, SamHdr};
use crate::log::{Errno, Log};
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc;

/// `ref_entry`.
#[derive(Debug, Clone, Default)]
pub struct RefEntry {
    pub name: Vec<u8>,
    /// The FASTA it is read from (or the M5 string of an @SQ line not yet populated).
    pub fn_: Option<Vec<u8>>,
    /// 0: not loaded yet.
    pub length: i64,
    /// `LN_length`: the @SQ line's `LN` (`strtoll(.., 0)`, negative as 0), for the reference
    /// a writer builds from the reads. `None` for an entry of a `.fai`, which C allocates
    /// with `malloc` and never sets this field of (cram_io.c:2339): the embed_ref=2 clamp
    /// that reads it (cram_encode.c:1986) goes by `length` alone then (D6).
    pub ln_length: Option<i64>,
    pub offset: i64,
    pub bases_per_line: i32,
    pub line_length: i32,
    pub count: i64,
    pub seq: Option<Arc<Vec<u8>>>,
    /// Found through the M5 search: a raw sequence file (no `.fai` is built for it), whose
    /// length is forgotten when its sequence is freed, so that it is searched for again.
    pub is_md5: bool,
    /// `validated_md5`: the M5 check of the writer is done (or not wanted: a sequence found
    /// through the M5 search is taken as checked, cram_io.c:2784 and 2807).
    pub validated_md5: bool,
}

/// `refs_t`: the entries live in an arena; `h_meta` maps names to them and `ref_id` maps
/// reference ids (header order after `refs2id`) to them.
#[derive(Default)]
pub struct Refs {
    entries: Vec<RefEntry>,
    h_meta: HashMap<Vec<u8>, usize>,
    pub ref_id: Vec<Option<usize>>,
    pub fn_: Option<Vec<u8>>,
    fp: Option<BgzfReader<'static>>,
    last: Option<usize>,
    last_id: i32,
    /// The `errno` the last failed load left.
    pub errno: Option<Errno>,
    /// C's global `errno` when the current read began (what a short read reports when it
    /// sets none of its own).
    pub base_errno: Option<Errno>,
}

fn isspace_c(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

pub(super) fn perror(log: &mut Log<'_>, what: &[u8], e: Option<Errno>) {
    let mut m = what.to_vec();
    m.extend_from_slice(b": ");
    m.extend_from_slice(e.unwrap_or(Errno::Other(0)).strerror().as_bytes());
    m.push(b'\n');
    let _ = log.err().write_all(&m);
}

/// A file name from the CRAM header or the command line as the file system takes it.
fn as_path(f: &[u8]) -> Option<&str> {
    std::str::from_utf8(f).ok()
}

/// Whether a file name makes Windows look outside its own drives: a UNC name
/// (`\\host\share`, also written with `/`), the device forms `\\?\` and `\\.\` among them, or
/// an NT name (`\??\`). Opening one contacts the host it names and offers it the user's
/// logon, so such a name is never taken from a file header (the names the user gives are not
/// looked at here). `file:` and `preload:` in front of it are taken off as the openers take
/// them off (a pile of them counts as such a name), and both halves of `a##idx##b` count.
pub(crate) fn names_network_or_device(name: &[u8]) -> bool {
    fn half(mut n: &[u8]) -> bool {
        let sep = |c: Option<&u8>| matches!(c, Some(b'/' | b'\\'));
        for _ in 0..4 {
            if sep(n.first()) {
                return sep(n.get(1)) || (n.get(1..3) == Some(b"??") && sep(n.get(3)));
            }
            let scheme = |s: &[u8]| n.len() >= s.len() && n[..s.len()].eq_ignore_ascii_case(s);
            n = if scheme(b"file:") {
                &n[5..]
            } else if scheme(b"preload:") {
                &n[8..]
            } else {
                return false;
            };
        }
        true
    }
    match name.windows(7).position(|w| w == b"##idx##") {
        Some(p) => half(&name[..p]) || half(&name[p + 7..]),
        None => half(name),
    }
}

/// `bgzf_open_ref(fn, "r", is_md5)`: builds a missing `.fai` (as htslib does, next to the
/// FASTA) unless the file came from the M5 search, opens the file, and loads the `.gzi` of
/// a compressed one. `en` is C's `errno`: what the caller knows of it, then what the calls
/// here leave (the failed look for a `.fai` leaves `ENOENT`, also when it is built then).
fn bgzf_open_ref(
    fname: &[u8],
    is_md5: bool,
    en: &mut Option<Errno>,
    log: &mut Log<'_>,
) -> Option<BgzfReader<'static>> {
    let f = fname.strip_prefix(b"file://").unwrap_or(fname);
    let Some(fs) = as_path(f) else {
        *en = Some(Errno::NoEnt);
        perror(log, f, *en);
        return None;
    };
    if !is_md5 && !crate::hfile::hisremote(fs) {
        let fai = format!("{fs}.fai");
        if let Err(e) = std::fs::metadata(&fai) {
            *en = Some(Errno::from_io(&e));
            let mut left = *en;
            if crate::faidx::fai_build3(fs, None, None, None, None, log, &mut left).is_err() {
                *en = left;
                return None;
            }
        }
    }
    let opened =
        crate::hfile::hopen(fs, None, log).and_then(|hf| BgzfReader::new(hf, Some(fs), log));
    let mut fp = match opened {
        Ok(b) => b,
        Err(e) => {
            *en = Some(e);
            perror(log, f, *en);
            return None;
        }
    };
    if fp.is_compressed {
        match crate::faidx::bgzf_index_load(&format!("{fs}.gzi"), None, log, en) {
            Some(ix) => fp.idx = Some(ix),
            None => {
                log.error(
                    "bgzf_open_ref",
                    format!("Unable to load .gzi index '{fs}.gzi'"),
                );
                return None;
            }
        }
    }
    Some(fp)
}

/// `load_ref_portion(fp, e, start, end)`: bases `start..=end` (1-based) upper-cased, `None`
/// on failure (logged as C logs it).
fn load_ref_portion(
    fp: &mut BgzfReader<'_>,
    e: &RefEntry,
    start: i64,
    end: i64,
    prev: Option<Errno>,
    log: &mut Log<'_>,
) -> Option<Vec<u8>> {
    let end = end.max(start);
    let (ll, bpl) = (i64::from(e.line_length), i64::from(e.bases_per_line));
    if ll != 0 && (bpl <= 0 || bpl > ll) {
        log.error(
            "load_ref_portion",
            "Reference index line lengths are invalid (htslib 1.25 divides by zero or reads \
             outside its buffer here); refused",
        );
        return None;
    }
    let at = |p: i64| -> i64 {
        if ll != 0 {
            e.offset
                .wrapping_add((p - 1) / bpl * ll)
                .wrapping_add((p - 1) % bpl)
        } else {
            p - 1
        }
    };
    let offset = at(start);
    let len = at(end).wrapping_sub(offset).wrapping_add(1);
    if fp.useek(offset as u64, log) < 0 {
        // only the hseek() of a plain file sets errno; a bgzip offset past the data
        // (bgzf.c:2635) leaves the global as it was
        perror(
            log,
            b"bgzf_useek() on reference file",
            fp.last_errno().or(prev),
        );
        return None;
    }
    if len <= 0 {
        return None;
    }
    // read what is there, never allocating from the index's count alone (ledger D15)
    let want = len as u64;
    let mut seq: Vec<u8> = Vec::new();
    let mut chunk = vec![0u8; 1 << 20];
    while (seq.len() as u64) < want {
        let n = usize::try_from((want - seq.len() as u64).min(1 << 20)).unwrap_or(1 << 20);
        let r = fp.read(&mut chunk[..n], log);
        if r <= 0 {
            break;
        }
        seq.extend_from_slice(&chunk[..r as usize]);
        if (r as usize) < n {
            break;
        }
    }
    if seq.len() as u64 != want {
        // a short read sets no errno: perror() prints whatever the global holds
        // (cram_io.c:3008-3009)
        perror(
            log,
            b"bgzf_read() on reference file",
            fp.last_errno().or(prev),
        );
        return None;
    }
    let want_bases = end - start + 1;
    if len == want_bases {
        seq.make_ascii_uppercase();
    } else {
        let cp = &mut seq;
        let n = cp.len();
        let (mut i, mut j) = (0usize, 0usize);
        while i < n {
            if isspace_c(cp[i]) {
                break;
            }
            cp[j] = cp[i] & !0x20;
            j += 1;
            i += 1;
        }
        while i < n && isspace_c(cp[i]) {
            i += 1;
        }
        let (ll_u, bpl_u) = (ll as usize, bpl as usize);
        while (i as i64) < n as i64 - ll {
            if i + bpl_u > n {
                break;
            }
            for _ in 0..bpl_u {
                cp[j] = cp[i] & !0x20;
                j += 1;
                i += 1;
            }
            i += ll_u - bpl_u;
        }
        while i < n {
            if !isspace_c(cp[i]) {
                cp[j] = cp[i] & !0x20;
                j += 1;
            }
            i += 1;
        }
        if j as i64 != want_bases {
            log.error("load_ref_portion", "Malformed reference file");
            return None;
        }
        cp.truncate(j);
    }
    Some(seq)
}

impl Refs {
    /// `refs_create`.
    pub fn new() -> Self {
        Self {
            last_id: -1,
            ..Self::default()
        }
    }

    pub fn nref(&self) -> i32 {
        self.ref_id.len() as i32
    }

    /// `fd->refs->ref_id[id]`.
    pub fn entry(&self, id: i32) -> Option<&RefEntry> {
        let k = (*self.ref_id.get(usize::try_from(id).ok()?)?)?;
        self.entries.get(k)
    }

    /// `fd->refs->ref_id[id]`, to change.
    pub fn entry_mut(&mut self, id: i32) -> Option<&mut RefEntry> {
        let k = (*self.ref_id.get(usize::try_from(id).ok()?)?)?;
        self.entries.get_mut(k)
    }

    /// `refs_load_fai(r, fn, is_err)` on an existing table: false on failure (the table is
    /// left as C leaves it then, partly changed).
    pub fn load_fai(&mut self, fname: &[u8], is_err: bool, log: &mut Log<'_>) -> bool {
        self.fp = None;
        let fai_fn: Vec<u8> = if let Some(p) = fname.windows(7).position(|w| w == b"##idx##") {
            self.fn_ = Some(fname[..p].to_vec());
            fname[p + 7..].to_vec()
        } else if fname.len() > 4 && fname.ends_with(b".fai") {
            if self.fn_.is_none() {
                self.fn_ = Some(fname[..fname.len() - 4].to_vec());
            }
            fname.to_vec()
        } else {
            self.fn_ = Some(fname.to_vec());
            let mut f = fname.to_vec();
            f.extend_from_slice(b".fai");
            f
        };
        let rfn = self.fn_.clone().unwrap_or_default();
        let before = self.errno.or(self.base_errno);
        let mut en = before;
        self.fp = bgzf_open_ref(&rfn, false, &mut en, log);
        if en != before {
            self.errno = en;
        }
        if self.fp.is_none() {
            self.errno = en;
            let mut m = b"Failed to open reference file '".to_vec();
            m.extend_from_slice(&rfn);
            m.push(b'\'');
            log.error("refs_load_fai", m);
            return false;
        }
        let opened = match as_path(&fai_fn) {
            Some(p) => crate::hfile::hopen(p, None, log),
            None => Err(Errno::NoEnt),
        };
        let mut hf = match opened {
            Ok(h) => h,
            Err(e) => {
                self.errno = Some(e);
                let mut m = b"Failed to open index file '".to_vec();
                m.extend_from_slice(&fai_fn);
                m.push(b'\'');
                log.error("refs_load_fai", m);
                if is_err {
                    perror(log, &fai_fn, Some(e));
                }
                return false;
            }
        };
        let mut first = true;
        let mut line = Vec::new();
        loop {
            line.clear();
            match hf.getln(&mut line) {
                Ok(0) => break,
                Ok(_) => {}
                Err(e) => {
                    self.errno = Some(e);
                    return false;
                }
            }
            // hgets(line, 8192, fp): a longer line arrives in pieces of 8191 bytes
            for piece in line.chunks(8191) {
                if !self.fai_line(piece, &mut first, log) {
                    return false;
                }
            }
        }
        if hf.err.is_some() {
            return false;
        }
        true
    }

    /// One `hgets` line of `refs_load_fai`.
    fn fai_line(&mut self, piece: &[u8], first: &mut bool, log: &mut Log<'_>) -> bool {
        // the line as a C string: the bytes, then hgets' terminating NUL
        let mut buf = piece.to_vec();
        buf.push(0);
        let mut cp = 0;
        while buf[cp] != 0 && !isspace_c(buf[cp]) {
            cp += 1;
        }
        if cp == piece.len() {
            log.error(
                "refs_load_fai",
                "Reference index line holds only a name (htslib 1.25 reads past the line \
                 here); refused",
            );
            return false;
        }
        let name = buf[..cp].to_vec();
        cp += 1;
        let num = |cp: &mut usize| -> i64 {
            while buf[*cp] != 0 && isspace_c(buf[*cp]) {
                *cp += 1;
            }
            let end = buf[*cp..]
                .iter()
                .position(|&c| c == 0)
                .map_or(buf.len(), |p| *cp + p);
            let (v, used) = crate::record::strtol(&buf[*cp..end], 10);
            *cp += used;
            v
        };
        let length = num(&mut cp);
        let offset = num(&mut cp);
        let bases_per_line = num(&mut cp) as i32;
        let line_length = num(&mut cp) as i32;
        let e = RefEntry {
            name: name.clone(),
            fn_: self.fn_.clone(),
            length,
            offset,
            bases_per_line,
            line_length,
            // malloc'd in C: LN_length is never set for a .fai entry (read only by the
            // embed_ref=2 clamp, cram_encode.c:1986)
            ln_length: None,
            count: 0,
            seq: None,
            is_md5: false,
            validated_md5: false,
        };
        let idx = match self.h_meta.get(&name) {
            None => {
                self.entries.push(e);
                let k = self.entries.len() - 1;
                self.h_meta.insert(name, k);
                k
            }
            Some(&k) => {
                let re = &self.entries[k];
                if re.count == 0 && re.length == 0 {
                    // replace the old entry (ids pointing at it are remade by refs2id)
                    self.entries[k] = e;
                }
                k
            }
        };
        if *first {
            *first = false;
            self.ref_id.clear();
        }
        self.ref_id.push(Some(idx));
        true
    }

    /// `refs_from_header`: an empty entry for each @SQ line not known yet, its file name
    /// the M5 tag.
    pub fn from_header(&mut self, hrecs: &Hrecs) {
        if hrecs.nref() == 0 {
            return;
        }
        let mut j = self.ref_id.len();
        self.ref_id.resize(j.max(hrecs.nref()), None);
        for r in &hrecs.refs {
            if self.h_meta.contains_key(&r.name) {
                continue;
            }
            let tag = |k: &[u8; 2]| {
                r.line.and_then(|l| {
                    hrecs
                        .line(l)
                        .tags
                        .iter()
                        .find(|t| t.starts_with(k))
                        .map(|t| t.get(3..).unwrap_or_default().to_vec())
                })
            };
            // the M5 string is opened as a file name when nothing better is found
            let m5 = tag(b"M5").filter(|m| m5::is_md5(m));
            let ln_length = Some(tag(b"LN").map_or(0, |v| crate::record::strtol(&v, 0).0.max(0)));
            self.entries.push(RefEntry {
                name: r.name.clone(),
                fn_: m5,
                ln_length,
                ..RefEntry::default()
            });
            let k = self.entries.len() - 1;
            self.h_meta.insert(r.name.clone(), k);
            if j < self.ref_id.len() {
                self.ref_id[j] = Some(k);
            } else {
                self.ref_id.push(Some(k));
            }
            j += 1;
        }
        self.ref_id.truncate(j);
    }

    /// `refs2id`: entries in the header's order.
    pub fn refs2id(&mut self, hrecs: &Hrecs, log: &mut Log<'_>) {
        self.last = None;
        self.ref_id = hrecs
            .refs
            .iter()
            .map(|r| {
                let k = self.h_meta.get(&r.name).copied();
                if k.is_none() {
                    let mut m = b"Unable to find ref name '".to_vec();
                    m.extend_from_slice(&r.name);
                    m.push(b'\'');
                    log.warning("refs2id", m);
                }
                k
            })
            .collect();
    }

    /// `sanitise_SQ_lines`: an @SQ length that differs from the `.fai` one is replaced by it.
    pub fn sanitise_sq_lines(&self, hrecs: &mut Hrecs, log: &mut Log<'_>) {
        for r in &mut hrecs.refs {
            let Some(&k) = self.h_meta.get(&r.name) else {
                continue;
            };
            let e = &self.entries[k];
            if e.length != 0 && e.length != r.len {
                let mut m = b"Header @SQ length mismatch for ref ".to_vec();
                m.extend_from_slice(&e.name);
                m.extend_from_slice(format!(", {} vs {}", r.len, e.length as i32).as_bytes());
                log.warning("sanitise_SQ_lines", m);
                r.len = e.length;
            }
        }
    }

    /// `cram_ref_incr_locked`.
    pub fn incr(&mut self, id: i32) {
        let Some(k) = self.loaded(id) else { return };
        if self.last_id == id {
            self.last_id = -1;
        }
        self.entries[k].count += 1;
    }

    /// `cram_ref_decr_locked`.
    pub fn decr(&mut self, id: i32) {
        let Some(k) = self.loaded(id) else { return };
        self.entries[k].count -= 1;
        if self.entries[k].count <= 0 {
            if self.last_id >= 0
                && let Some(l) = self.ref_id.get(self.last_id as usize).copied().flatten()
                && self.entries[l].count <= 0
                && self.entries[l].seq.is_some()
            {
                self.entries[l].seq = None;
                if self.entries[l].is_md5 {
                    self.entries[l].length = 0;
                }
            }
            self.last_id = id;
        }
    }

    /// The entry of `id` when its sequence is in memory.
    fn loaded(&self, id: i32) -> Option<usize> {
        let k = (*self.ref_id.get(usize::try_from(id).ok()?)?)?;
        self.entries[k].seq.is_some().then_some(k)
    }

    /// `cram_ref_load(r, id, 0)`: the whole sequence of `id` in memory.
    fn ref_load(&mut self, id: i32, log: &mut Log<'_>) -> bool {
        let Some(k) = self.ref_id.get(id as usize).copied().flatten() else {
            return false;
        };
        if self.entries[k].seq.is_some() {
            return true;
        }
        if let Some(l) = self.last {
            self.entries[l].count -= 1;
            if self.entries[l].count <= 0 {
                self.entries[l].seq = None;
            }
        }
        let Some(rfn) = self.fn_.clone() else {
            return false;
        };
        if Some(&rfn) != self.entries[k].fn_.as_ref() || self.fp.is_none() {
            self.fp = None;
            self.fn_.clone_from(&self.entries[k].fn_);
            let f = self.fn_.clone().unwrap_or_default();
            let mut en = self.errno.or(self.base_errno);
            self.fp = bgzf_open_ref(&f, self.entries[k].is_md5, &mut en, log);
            if self.fp.is_none() {
                return false;
            }
        }
        let e = self.entries[k].clone();
        let Some(fp) = self.fp.as_mut() else {
            return false;
        };
        let prev = self.errno.or(self.base_errno);
        let Some(seq) = load_ref_portion(fp, &e, 1, e.length, prev, log) else {
            return false;
        };
        let e = &mut self.entries[k];
        e.seq = Some(Arc::new(seq));
        e.count += 2;
        self.last = Some(k);
        true
    }
}

/// A `refs_t` that several readers may hold (`cram_get_refs` + `CRAM_OPT_SHARED_REF`):
/// the entries, their loaded sequences and the open reference file are common to them.
pub type SharedRefs = Rc<RefCell<Refs>>;

/// The reference side of a CRAM reader: `fd->refs`, `fd->ref_fn`, `fd->unsorted`,
/// `fd->shared_ref` and the portion `fd->ref_free`.
pub struct RefStore {
    pub refs: SharedRefs,
    pub ref_fn: Option<Vec<u8>>,
    pub unsorted: bool,
    pub shared_ref: bool,
    portion: Option<Arc<Vec<u8>>>,
}

impl RefStore {
    /// The table made at open (`refs_create` + `refs_from_header`).
    pub fn new(hrecs: Option<&Hrecs>) -> Self {
        let mut refs = Refs::new();
        if let Some(h) = hrecs {
            refs.from_header(h);
        }
        Self {
            refs: Rc::new(RefCell::new(refs)),
            ref_fn: None,
            unsorted: false,
            shared_ref: false,
            portion: None,
        }
    }

    /// `hts_set_opt(fp, CRAM_OPT_SHARED_REF, refs)` (cram_io.c:5500-5509): whole sequences
    /// from now on, and `refs` in place of this reader's own table unless it is that one.
    pub fn share(&mut self, refs: &SharedRefs) {
        self.shared_ref = true;
        if !Rc::ptr_eq(&self.refs, refs) {
            self.refs = Rc::clone(refs);
        }
    }

    /// `cram_load_reference(fd, fn)`: `Err(errno)` on failure (logged).
    pub fn load_reference(
        &mut self,
        hdr: &mut SamHdr,
        fname: Option<&[u8]>,
        is_err: bool,
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        let mut ok = true;
        let mut errno = None;
        let mut have_refs = true;
        let mut fname = fname.map(<[u8]>::to_vec);
        if let Some(f) = &fname {
            let mut refs = self.refs.borrow_mut();
            if refs.load_fai(f, is_err, log) {
                fname.clone_from(&refs.fn_);
            } else {
                errno = refs.errno;
                have_refs = false;
                fname = None;
            }
            if fname.is_none() {
                ok = false;
            }
            if have_refs && let Some(h) = hdr.hrecs.as_mut() {
                refs.sanitise_sq_lines(h, log);
            }
        }
        self.ref_fn.clone_from(&fname);
        if !have_refs || (self.refs.borrow().nref() == 0 && fname.is_none()) {
            // refs_free + refs_create: a table of this reader's own
            let mut refs = Refs::new();
            if let Some(h) = &hdr.hrecs {
                refs.from_header(h);
            }
            self.refs = Rc::new(RefCell::new(refs));
        }
        if let Some(h) = &hdr.hrecs {
            self.refs.borrow_mut().refs2id(h, log);
        }
        if ok { Ok(()) } else { Err(errno) }
    }

    /// Whether `v` is the portion C holds in `fd->ref_free` (`s->ref == fd->ref_free`).
    pub fn is_portion(&self, v: Option<&RefView>) -> bool {
        match (v, &self.portion) {
            (None, None) => true,
            (Some(v), Some(p)) => Arc::ptr_eq(&v.data, p) && v.base == 0,
            _ => false,
        }
    }

    /// `cram_populate_ref(fd, id, r)`: -1 or 0.
    /// The M5 part of `cram_populate_ref` (cram_io.c:2743-2911): `Some(0)` / `Some(-1)` as
    /// the function returns, `None` to go on to the `UR` tag. The `errno` the search's
    /// failed calls leave (C's global) is kept in `refs.errno`.
    fn populate_m5(&mut self, id: i32, md5: &[u8], log: &mut Log<'_>) -> Option<i32> {
        let mut refs = self.refs.borrow_mut();
        let ref_path = m5::getenv("REF_PATH");
        let local_cache = m5::getenv("REF_CACHE").filter(|c| !c.is_empty());
        let mut errno: Option<Errno> = None;
        let mut q = b"Querying ref ".to_vec();
        q.extend_from_slice(md5);
        log.info("cram_populate_ref", q);
        let mut local_path: Option<Vec<u8>> = None;
        if let Some(cache) = &local_cache {
            match m5::expand_cache_path(cache, md5, log) {
                Ok(p) => match m5::stat(&p) {
                    Ok(_) => local_path = Some(p),
                    Err(e) => errno = Some(e),
                },
                Err(m5::CacheErr::TooLong) => {}
                Err(m5::CacheErr::Refused) => return Some(-1),
            }
        }
        // !HAVE_MMAP: local REF_PATH files are opened as above
        if local_path.is_none()
            && let Some(p) = m5::find_path(md5, ref_path.as_deref(), &mut errno)
            && !p.is_empty()
            && p.len() < m5::PATH_MAX
        {
            local_path = Some(p);
        }
        if let Some(p) = local_path {
            match m5::stat(&p) {
                Ok(m) if m.is_file() => {
                    let ps = String::from_utf8_lossy(&p).into_owned();
                    let opened = crate::hfile::hopen(&ps, None, log)
                        .and_then(|hf| BgzfReader::new(hf, Some(&ps), log));
                    match opened {
                        Ok(fp) => {
                            if errno.is_some() {
                                refs.errno = errno;
                            }
                            if let Some(old) = refs.fp.take()
                                && (old.errcode != 0
                                    || old.hf.err.is_some()
                                    || old.hf.seek_err.is_some())
                            {
                                return Some(-1);
                            }
                            let k = refs.ref_id.get(id as usize).copied().flatten()?;
                            let e = &mut refs.entries[k];
                            e.length = m.len() as i64;
                            e.offset = 0;
                            e.line_length = 0;
                            e.bases_per_line = 0;
                            e.fn_ = Some(p.clone());
                            e.is_md5 = true;
                            e.validated_md5 = true;
                            refs.fp = Some(fp);
                            refs.fn_ = Some(p);
                            return Some(0);
                        }
                        Err(e) => errno = Some(e),
                    }
                }
                Ok(_) => {}
                Err(e) => errno = Some(e),
            }
        }
        // the whole REF_PATH, files loaded whole (on this build only URL= elements can
        // give one)
        let found = m5::open_path_mfile(md5, ref_path.as_deref(), log, &mut errno);
        if errno.is_some() {
            refs.errno = errno;
        }
        let (data, is_local) = found?;
        let k = refs.ref_id.get(id as usize).copied().flatten()?;
        let e = &mut refs.entries[k];
        e.length = data.len() as i64;
        e.is_md5 = true;
        e.validated_md5 = true;
        let data = Arc::new(data);
        e.seq = Some(Arc::clone(&data));
        if !is_local && let Some(cache) = &local_cache {
            let mut errno = None;
            let r = m5::write_cache(cache, md5, &data, log, &mut errno);
            if errno.is_some() {
                refs.errno = errno;
            }
            return Some(r);
        }
        Some(0)
    }

    fn populate(&mut self, hdr: &mut SamHdr, id: i32, name: &[u8], log: &mut Log<'_>) -> i32 {
        let Some(hr) = hdr.hrecs.as_ref() else {
            return -1;
        };
        let Some(line) = hr.find_type_id(b"SQ", b"SN", name) else {
            return -1;
        };
        let tags = &hr.line(line).tags;
        let m5 = tags
            .iter()
            .find(|t| t.starts_with(b"M5"))
            .map(|t| t.get(3..).unwrap_or_default().to_vec());
        let ur = tags
            .iter()
            .find(|t| t.starts_with(b"UR"))
            .map(|t| t.get(3..).unwrap_or_default().to_vec());
        if let Some(md5) = m5 {
            if m5::is_md5(&md5) {
                if let Some(r) = self.populate_m5(id, &md5, log) {
                    return r;
                }
            } else {
                // C puts any text into the search path, a file or network name too
                let mut m = b"The M5 tag of @SQ ".to_vec();
                m.extend_from_slice(name);
                m.extend_from_slice(b" is not an MD5; no reference is looked up by it");
                log.warning("cram_populate_ref", m);
            }
        }
        // no_M5:
        let Some(v) = ur else {
            return -1;
        };
        if v.windows(3).any(|w| w == b"://") && !v.starts_with(b"file:") {
            log.error(
                "cram_populate_ref",
                "UR tags pointing to remote files are not supported",
            );
            return -1;
        }
        // on other systems `//x` and `\\x` are ordinary local names
        if cfg!(windows) && names_network_or_device(&v) {
            let mut m = b"The UR tag of @SQ ".to_vec();
            m.extend_from_slice(name);
            m.extend_from_slice(b" names a network or device path (\"");
            m.extend_from_slice(&v);
            m.extend_from_slice(
                b"\"); a name from a file header is not opened there (treated as not found; \
                  give the reference with -T)",
            );
            log.error("cram_populate_ref", m);
            return -1;
        }
        let f = v.strip_prefix(b"file:").unwrap_or(&v).to_vec();
        let mut refs = self.refs.borrow_mut();
        refs.fp = None;
        if !refs.load_fai(&f, false, log) {
            return -1;
        }
        if let Some(h) = hdr.hrecs.as_mut() {
            refs.sanitise_sq_lines(h, log);
        }
        refs.fp = None;
        if refs.fn_.is_none() {
            return -1;
        }
        if let Some(h) = &hdr.hrecs {
            refs.refs2id(h, log);
        }
        if refs.entry(id).is_none() {
            return -1;
        }
        0
    }

    /// `cram_get_ref(fd, id, start, end)`: `None` for C's NULL (logged as C logs it).
    pub fn get_ref(
        &mut self,
        hdr: &mut SamHdr,
        id: i32,
        start: i64,
        end: i64,
        log: &mut Log<'_>,
    ) -> Option<RefView> {
        self.get_ref_given(hdr, id, start, end, None, log)
    }

    /// [`RefStore::get_ref`]; when it comes to loading a part of a sequence, `given` is that
    /// part, loaded already ([`Fetch::view`]).
    pub fn get_ref_given(
        &mut self,
        hdr: &mut SamHdr,
        id: i32,
        start: i64,
        end: i64,
        given: Option<Arc<Vec<u8>>>,
        log: &mut Log<'_>,
    ) -> Option<RefView> {
        let ostart = start;
        if id == -1 || start < 1 {
            return None;
        }
        if self.unsorted {
            self.shared_ref = true;
        }
        let Some((length, name)) = self
            .refs
            .borrow()
            .entry(id)
            .map(|e| (e.length, e.name.clone()))
        else {
            log.error("cram_get_ref", format!("No reference found for id {id}"));
            return None;
        };
        if length == 0 {
            if self.ref_fn.is_some() {
                let mut m = b"Reference file given, but ref '".to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(b"' not present");
                log.warning("cram_get_ref", m);
            }
            if self.populate(hdr, id, &name, log) == -1 {
                let mut m = b"Failed to populate reference \"".to_vec();
                m.extend_from_slice(&name);
                m.push(b'"');
                log.warning("cram_get_ref", m);
                log.warning(
                    "cram_get_ref",
                    "See https://www.htslib.org/doc/reference_seqs.html for further suggestions",
                );
                return None;
            }
            if self.unsorted {
                self.refs.borrow_mut().incr(id);
            }
        }
        let rc = Rc::clone(&self.refs);
        let mut refs = rc.borrow_mut();
        let e = refs.entry(id)?.clone();
        let len = e.length;
        let (start, end) = extent(start, end, len, self.shared_ref);
        if self.shared_ref || e.seq.is_some() || (start == 1 && end == len) {
            if e.seq.is_some() {
                refs.incr(id);
            } else {
                if !refs.ref_load(id, log) {
                    return None;
                }
                if self.unsorted {
                    refs.incr(id);
                }
            }
            let data = refs.entry(id)?.seq.clone()?;
            return Some(RefView {
                data,
                base: ostart - 1,
            });
        }
        let Some(rfn) = refs.fn_.clone() else {
            self.portion = None;
            return None;
        };
        if Some(&rfn) != e.fn_.as_ref() || refs.fp.is_none() {
            refs.fp = None;
            refs.fn_.clone_from(&e.fn_);
            let f = refs.fn_.clone().unwrap_or_default();
            let mut en = refs.errno.or(refs.base_errno);
            refs.fp = bgzf_open_ref(&f, e.is_md5, &mut en, log);
        }
        let prev = refs.errno.or(refs.base_errno);
        let fp = refs.fp.as_mut()?;
        let p = match given {
            Some(p) => p,
            None => Arc::new(load_ref_portion(fp, &e, start, end, prev, log)?),
        };
        self.portion = Some(Arc::clone(&p));
        Some(RefView {
            data: p,
            base: ostart - start,
        })
    }

    /// What [`RefStore::get_ref`] would answer from, when it could do so now and without
    /// loading a whole sequence; nothing changes. `unsorted`: as if it were set.
    pub(super) fn peek(&self, id: i32, start: i64, end: i64, unsorted: bool) -> Option<Fetch> {
        if id == -1 || start < 1 {
            return None;
        }
        let refs = self.refs.borrow();
        let e = refs.entry(id).filter(|e| e.length != 0)?;
        if let Some(s) = &e.seq {
            return Some(Fetch {
                length: e.length,
                base: start - 1,
                from: From::Memory(Arc::clone(s)),
            });
        }
        let whole = self.shared_ref || self.unsorted || unsorted;
        let (first, last) = extent(start, end, e.length, whole);
        if whole || (first == 1 && last == e.length) || refs.fn_.is_none() {
            return None;
        }
        Some(Fetch {
            length: e.length,
            base: start - first,
            from: From::File(Box::new(e.clone()), first, last),
        })
    }
}

/// The part of a sequence of length `len` that `cram_get_ref` loads for `start..=end`: the
/// whole when it is wanted or the part is half of it.
fn extent(start: i64, end: i64, len: i64, whole: bool) -> (i64, i64) {
    let end = if end < 1 { len } else { end.min(len) };
    if whole || (end - start) as f64 >= 0.5 * len as f64 {
        return (1, len);
    }
    (start, end)
}

/// Where [`RefStore::get_ref`] has the bases from.
#[derive(Clone)]
enum From {
    Memory(Arc<Vec<u8>>),
    /// Bases `.1..=.2` of the sequence in the file this entry describes.
    File(Box<RefEntry>, i64, i64),
}

/// A request to [`RefStore::get_ref`] that a worker thread can answer.
#[derive(Clone)]
pub(super) struct Fetch {
    /// The length of the whole sequence.
    length: i64,
    base: i64,
    from: From,
}

impl Fetch {
    /// Whether both give the same bases.
    pub fn same(&self, o: &Self) -> bool {
        let entry = |e: &RefEntry| (e.offset, e.bases_per_line, e.line_length, e.is_md5);
        (self.length, self.base) == (o.length, o.base)
            && match (&self.from, &o.from) {
                (From::Memory(a), From::Memory(b)) => Arc::ptr_eq(a, b),
                (From::File(a, s, e), From::File(b, t, f)) => {
                    (s, e) == (t, f) && entry(a) == entry(b) && a.fn_ == b.fn_
                }
                _ => false,
            }
    }

    /// The bases. The file is opened once more for them: nothing is shared. `None` when
    /// they are not simply there.
    pub fn view(&self, log: &mut Log<'_>) -> Option<RefView> {
        let data = match &self.from {
            From::Memory(s) => Arc::clone(s),
            From::File(e, start, end) => {
                let name = e.fn_.as_deref()?;
                // a `.fai` that is not there would be built
                let fai = as_path(name.strip_prefix(b"file://").unwrap_or(name))?;
                if !e.is_md5 && std::fs::metadata(format!("{fai}.fai")).is_err() {
                    return None;
                }
                let mut fp = bgzf_open_ref(name, e.is_md5, &mut None, log)?;
                Arc::new(load_ref_portion(&mut fp, e, *start, *end, None, log)?)
            }
        };
        Some(RefView {
            data,
            base: self.base,
        })
    }
}

impl std::fmt::Debug for Refs {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Refs").finish_non_exhaustive()
    }
}

impl std::fmt::Debug for RefStore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RefStore").finish_non_exhaustive()
    }
}

#[cfg(test)]
mod tests {
    use super::names_network_or_device;

    #[test]
    fn network_and_device_names_are_told_from_local_ones() {
        for n in [
            r"\\host\share\x.fa",
            "//host/share/x.fa",
            r"\/host\share\x.fa",
            r"\\?\C:\x.fa",
            r"\\?\UNC\host\share\x.fa",
            r"\\.\PhysicalDrive0",
            r"\??\UNC\host\share\x.fa",
            r"file:\\host\share\x.fa",
            "file://host/share/x.fa",
            "FILE:preload://host/share/x.fa",
            r"x.fa##idx##\\host\share\x.fa.fai",
            r"\\host\share\x.fa##idx##x.fa.fai",
            "preload:preload:preload:preload:preload:x.fa",
        ] {
            assert!(names_network_or_device(n.as_bytes()), "{n}");
        }
        for n in [
            "x.fa",
            "/data/x.fa",
            r"\data\x.fa",
            r"C:\data\x.fa",
            "C:/data//x.fa",
            r"C:\data\\x.fa",
            "file:/data/x.fa",
            "file:x.fa",
            "x.fa##idx##y.fai",
            "/?x",
            "",
        ] {
            assert!(!names_network_or_device(n.as_bytes()), "{n}");
        }
    }
}
