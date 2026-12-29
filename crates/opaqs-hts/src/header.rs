//! `sam_hdr_t` and its parsed form `sam_hrecs_t` (htslib 1.25 `header.c`, `sam.c`).
//!
//! A header holds its text, the binary target arrays (`target_name`/`target_len`) and,
//! once something needs it, the parsed lines. SAM input always has the parsed form; a BAM
//! header gets it only when a reference name has to be looked up (as in htslib).
use crate::kstring::kputll;
use crate::log::Log;
use std::collections::HashMap;

/// One header line: its two-letter type and its tags as stored (`"SN:chr1"`; for `@CO`
/// the single tag is the comment text).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HLine {
    pub typ: [u8; 2],
    pub tags: Vec<Vec<u8>>,
}

/// `sam_hrec_sq_t`.
#[derive(Debug, Clone)]
pub struct HRef {
    pub name: Vec<u8>,
    pub len: i64,
    /// The `@SQ` line (`ty`), `None` for a stub made from the binary target list.
    pub line: Option<usize>,
}

#[derive(Debug, Clone)]
struct HPg {
    name: Vec<u8>,
    line: usize,
    prev_id: i32,
}

/// `sam_hrecs_t`.
#[derive(Debug, Clone, Default)]
pub struct Hrecs {
    lines: Vec<Option<HLine>>,
    /// Global line order as htslib keeps it: a circular doubly linked list (`first_line`,
    /// `global_next`, `global_prev`), so that inserting a line is O(1).
    first: Option<usize>,
    gnext: Vec<usize>,
    gprev: Vec<usize>,
    /// The last line of each type (`prev` of the first line in the type's ring).
    last_of: HashMap<[u8; 2], usize>,
    pub refs: Vec<HRef>,
    ref_hash: HashMap<Vec<u8>, usize>,
    rg: Vec<(Vec<u8>, usize)>,
    rg_hash: HashMap<Vec<u8>, usize>,
    pg: Vec<HPg>,
    pg_hash: HashMap<Vec<u8>, usize>,
    pg_end: Vec<usize>,
    pub refs_changed: i32,
    pub dirty: bool,
    pub pgs_changed: bool,
    /// `ID_cnt` of `sam_hdr_pg_id` (starts at 1).
    id_cnt: i32,
}

fn typekey(l: &HLine) -> [u8; 2] {
    l.typ
}

/// `sam_hrecs_error`: message, line number and at most 320 bytes of the line (to `\n`),
/// printed with `%.*s`, which also stops at the first NUL.
pub fn hrecs_error(log: &mut Log<'_>, msg: &str, line: &[u8], lno: usize) {
    let len = line.len().min(320);
    let j = line[..len].iter().position(|&c| c == b'\n').unwrap_or(len);
    let shown = &line[..j];
    let shown = &shown[..shown.iter().position(|&c| c == 0).unwrap_or(j)];
    let mut m = format!("{msg} at line {lno}: \"").into_bytes();
    m.extend_from_slice(shown);
    m.push(b'"');
    log.error("sam_hrecs_error", m);
}

fn memmem(h: &[u8], n: &[u8]) -> bool {
    h.windows(n.len()).any(|w| w == n)
}

/// `warn_if_known_stderr`.
pub fn warn_if_known_stderr(line: &[u8], log: &mut Log<'_>) {
    let known = |log: &mut Log<'_>, tool: &str, advice: &str| {
        log.warning(
            "known_stderr",
            format!("SAM file corrupted by embedded {tool} error/log message"),
        );
        log.warning("known_stderr", advice);
    };
    if memmem(line, b"M::bwa_idx_load_from_disk") {
        known(
            log,
            "bwa",
            "Use `bwa mem -o file.sam ...` or `bwa sampe -f file.sam ...` instead of `bwa ... > file.sam`",
        );
    } else if memmem(line, b"M::mem_pestat") {
        known(
            log,
            "bwa",
            "Use `bwa mem -o file.sam ...` instead of `bwa mem ... > file.sam`",
        );
    } else if memmem(line, b"loaded/built the index") {
        known(
            log,
            "minimap2",
            "Use `minimap2 -o file.sam ...` instead of `minimap2 ... > file.sam`",
        );
    }
}

/// `strtoll(s, NULL, 10)` (leading space, sign, saturating).
fn strtoll10(s: &[u8]) -> i64 {
    crate::record::strtol(s, 10).0
}

impl Hrecs {
    pub fn new() -> Self {
        Self {
            refs_changed: -1,
            id_cnt: 1,
            ..Self::default()
        }
    }

    pub fn nref(&self) -> usize {
        self.refs.len()
    }

    pub fn line(&self, id: usize) -> &HLine {
        self.lines[id].as_ref().expect("live header line")
    }

    /// Lines in their global order.
    pub fn lines_in_order(&self) -> impl Iterator<Item = &HLine> + '_ {
        let first = self.first;
        let mut cur = first;
        std::iter::from_fn(move || {
            let id = cur?;
            let next = self.gnext[id];
            cur = if Some(next) == first {
                None
            } else {
                Some(next)
            };
            Some(self.line(id))
        })
    }

    /// Store a new line (and its place in its type's ring); returns its id.
    fn push_line(&mut self, l: HLine) -> usize {
        let id = self.lines.len();
        self.last_of.insert(l.typ, id);
        self.lines.push(Some(l));
        self.gnext.push(id);
        self.gprev.push(id);
        id
    }

    /// `sam_hrecs_global_list_add`.
    fn global_add(&mut self, id: usize, after: Option<usize>) {
        let Some(first) = self.first else {
            self.first = Some(id);
            self.gnext[id] = id;
            self.gprev[id] = id;
            return;
        };
        let mut after = after;
        let mut update_first = false;
        // @HD goes at the top (unless there's one already)
        if self.line(id).typ == *b"HD" && self.line(first).typ != *b"HD" {
            after = Some(self.gprev[first]);
            update_first = true;
        }
        // If no instructions given, put it at the end
        let after = after.unwrap_or(self.gprev[first]);
        let next = self.gnext[after];
        self.gprev[id] = after;
        self.gnext[id] = next;
        self.gnext[after] = id;
        self.gprev[next] = id;
        if update_first {
            self.first = Some(id);
        }
    }

    /// `sam_hrecs_parse_single_line`: returns (line id, length of the parsed line).
    pub fn parse_single_line(
        &mut self,
        hdr: &[u8],
        lno: usize,
        sq_count: &mut usize,
        an_count: &mut usize,
        log: &mut Log<'_>,
    ) -> Option<(usize, usize)> {
        let at = |k: usize| hdr.get(k).copied().unwrap_or(0);
        if at(0) != b'@' {
            hrecs_error(log, "Header line does not start with '@'", hdr, lno);
            return None;
        }
        if !at(1).is_ascii_alphabetic() || !at(2).is_ascii_alphabetic() {
            hrecs_error(
                log,
                "Header line does not have a two character key",
                hdr,
                lno,
            );
            return None;
        }
        let typ = [at(1), at(2)];
        if hdr.len() < 3 || at(3) == b'\n' {
            return None;
        }
        let rest = &hdr[3..];
        let (tags, line_len) = if typ == *b"CO" {
            // parse_comment_line
            if rest.is_empty() || rest[0] != b'\t' {
                hrecs_error(log, "Missing tab", rest, lno);
                warn_if_known_stderr(rest, log);
                return None;
            }
            let mut j = 1;
            while j < rest.len() && rest[j] != 0 && rest[j] != b'\n' {
                j += 1;
            }
            (vec![rest[1..j].to_vec()], j)
        } else {
            // parse_noncomment_line
            let is_sq = typ == *b"SQ";
            if is_sq {
                *sq_count += 1;
            }
            let len = rest.len();
            let mut tags = Vec::new();
            let mut i = 0;
            loop {
                if i == len || rest[i] != b'\t' {
                    hrecs_error(log, "Missing tab", rest, lno);
                    warn_if_known_stderr(rest, log);
                    return None;
                }
                i += 1;
                let mut j = i;
                while j < len && rest[j] != 0 && rest[j] != b'\n' && rest[j] != b'\t' {
                    j += 1;
                }
                if j - i < 3 || rest[i + 2] != b':' {
                    hrecs_error(log, "Malformed key:value pair", rest, lno);
                    warn_if_known_stderr(rest, log);
                    return None;
                }
                if is_sq && rest[i] == b'A' && rest[i + 1] == b'N' {
                    *an_count += 1;
                    *an_count += rest[i + 2..j].iter().filter(|&&c| c == b',').count();
                }
                tags.push(rest[i..j].to_vec());
                i = j;
                if !(i < len && rest[i] != 0 && rest[i] != b'\n') {
                    break;
                }
            }
            (tags, i)
        };
        let id = self.push_line(HLine { typ, tags });
        self.global_add(id, None);
        Some((id, line_len + 3))
    }

    /// `sam_hrecs_parse_lines`.
    pub fn parse_lines(&mut self, hdr: &[u8], log: &mut Log<'_>) -> Result<(), ()> {
        let len = hdr.len();
        if len == 0 {
            return Ok(());
        }
        if len < 3 {
            if hdr[0] == 0 {
                return Ok(());
            }
            hrecs_error(log, "Header line too short", hdr, 1);
            return Err(());
        }
        let mut new_ids = Vec::new();
        let mut sq = 0;
        let mut an = 0;
        let mut i = 0;
        let mut lno = 1;
        while i < len - 3 && hdr[i] != 0 {
            let Some((id, l)) = self.parse_single_line(&hdr[i..len], lno, &mut sq, &mut an, log)
            else {
                return Err(());
            };
            i += l + 1;
            lno += 1;
            new_ids.push(id);
        }
        for id in new_ids {
            if self.line(id).typ != *b"HD" {
                self.update_hashes(id, log)?;
            }
        }
        Ok(())
    }

    fn find_key(&self, id: usize, key: [u8; 2]) -> Option<usize> {
        self.line(id)
            .tags
            .iter()
            .position(|t| t.len() >= 2 && t[0] == key[0] && t[1] == key[1])
    }

    /// `sam_hrecs_update(hrecs, type, key, value, NULL)`.
    fn update_tag(&mut self, id: usize, key: [u8; 2], val: &[u8]) {
        let mut t = key.to_vec();
        t.push(b':');
        t.extend_from_slice(val);
        let pos = self.find_key(id, key);
        let line = self.lines[id].as_mut().expect("live header line");
        match pos {
            Some(p) => line.tags[p] = t,
            None => line.tags.push(t),
        }
        self.dirty = true;
    }

    fn add_ref_altnames(&mut self, nref: usize, list: Option<&[u8]>, log: &mut Log<'_>) {
        let Some(list) = list else { return };
        for tok in list.split(|&c| c == b',') {
            if tok.is_empty() {
                continue;
            }
            match self.ref_hash.get(tok) {
                None => {
                    self.ref_hash.insert(tok.to_vec(), nref);
                }
                Some(&v) if v != nref => {
                    let mut m = b"Duplicate entry AN:\"".to_vec();
                    m.extend_from_slice(tok);
                    m.extend_from_slice(b"\" in sam header");
                    log.warning("sam_hrecs_add_ref_altnames", m);
                }
                Some(_) => {}
            }
        }
    }

    /// `sam_hrecs_update_hashes` for one line.
    pub fn update_hashes(&mut self, id: usize, log: &mut Log<'_>) -> Result<(), ()> {
        let typ = typekey(self.line(id));
        if typ == *b"SQ" {
            let mut name: Option<Vec<u8>> = None;
            let mut alt: Option<Vec<u8>> = None;
            let mut len: i64 = -1;
            let mut inv_ln = false;
            for t in &self.line(id).tags {
                let v = cut_nul(&t[3.min(t.len())..]);
                if t[0] == b'S' && t[1] == b'N' {
                    name = Some(v.to_vec());
                } else if t[0] == b'L' && t[1] == b'N' {
                    let tmp = len;
                    len = strtoll10(v);
                    if tmp != -1 && tmp != len {
                        inv_ln = true;
                    }
                } else if t[0] == b'A' && t[1] == b'N' {
                    alt = Some(v.to_vec());
                }
            }
            let Some(name) = name else {
                log.error(
                    "sam_hrecs_update_hashes",
                    "Header includes @SQ line with no SN: tag",
                );
                return Err(());
            };
            if len <= 0 {
                let mut m = b"Header includes @SQ line \"".to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(b"\" with invalid or no LN: tag");
                log.error("sam_hrecs_update_hashes", m);
                return Err(());
            }
            if inv_ln {
                let mut m = b"Header includes @SQ line \"".to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(b"\" with multiple LN: tag with different values.");
                log.error("sam_hrecs_update_hashes", m);
                return Err(());
            }
            let mut nref = self.refs.len();
            if let Some(&k) = self.ref_hash.get(&name) {
                nref = k;
                let mut changed = false;
                if self.refs[nref].line.is_none() {
                    // attach the line to a stub made from the target array
                    self.refs[nref].line = Some(id);
                    if len != self.refs[nref].len {
                        let mut tmp = Vec::new();
                        kputll(self.refs[nref].len, &mut tmp);
                        self.update_tag(id, *b"LN", &tmp);
                        changed = true;
                    }
                    self.add_ref_altnames(nref, alt.as_deref(), log);
                    if changed && (self.refs_changed < 0 || self.refs_changed > nref as i32) {
                        self.refs_changed = nref as i32;
                    }
                    return Ok(());
                }
                if self.refs[nref].line == Some(id) {
                    if self.refs[nref].len != len {
                        self.refs[nref].len = len;
                        changed = true;
                    }
                    if self.refs[nref].name != name {
                        self.refs[nref].name.clone_from(&name);
                        changed = true;
                    }
                    self.add_ref_altnames(nref, alt.as_deref(), log);
                    if changed && (self.refs_changed < 0 || self.refs_changed > nref as i32) {
                        self.refs_changed = nref as i32;
                    }
                    return Ok(());
                }
                if self.refs[nref].name == name {
                    let mut m = b"Duplicate entry \"".to_vec();
                    m.extend_from_slice(&name);
                    m.extend_from_slice(b"\" in sam header");
                    log.error("sam_hrecs_update_hashes", m);
                    return Err(());
                }
                let mut m = b"Ref name SN:\"".to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(b"\" is a duplicate of an existing AN key");
                log.warning("sam_hrecs_update_hashes", m);
                nref = self.refs.len();
            }
            let r = HRef {
                name: name.clone(),
                len,
                line: Some(id),
            };
            if nref == self.refs.len() {
                self.refs.push(r);
            } else {
                self.refs[nref] = r;
            }
            self.ref_hash.insert(name, nref);
            self.add_ref_altnames(nref, alt.as_deref(), log);
            let cur = (self.refs.len() - 1) as i32;
            if self.refs_changed < 0 || self.refs_changed > cur {
                self.refs_changed = cur;
            }
        }
        if typ == *b"RG" {
            let Some(k) = self.find_key(id, *b"ID") else {
                log.error(
                    "sam_hrecs_update_hashes",
                    "Header includes @RG line with no ID: tag",
                );
                return Err(());
            };
            let rgname = cut_nul(&self.line(id).tags[k][3..]).to_vec();
            if let Some(&nrg) = self.rg_hash.get(&rgname) {
                if self.rg[nrg].1 == id {
                    self.rg[nrg].0 = rgname;
                } else {
                    let mut m = b"Duplicate entry \"".to_vec();
                    m.extend_from_slice(&rgname);
                    m.extend_from_slice(b"\" in sam header");
                    log.warning("sam_hrecs_update_hashes", m);
                }
                return Ok(());
            }
            self.rg_hash.insert(rgname.clone(), self.rg.len());
            self.rg.push((rgname, id));
        }
        if typ == *b"PG" {
            let npg = self.pg.len();
            let mut name: Option<Vec<u8>> = None;
            let mut prev_id = -1;
            let tags = self.line(id).tags.clone();
            for t in &tags {
                if t[0] == b'I' && t[1] == b'D' {
                    if let Some(n) = &name {
                        let mut m = b"PG line with multiple ID tags. The first encountered was preferred - ID:"
                            .to_vec();
                        m.extend_from_slice(n);
                        log.warning("sam_hrecs_update_hashes", m);
                    } else {
                        name = Some(cut_nul(&t[3..]).to_vec());
                    }
                } else if t[0] == b'P' && t[1] == b'P' {
                    let pp = cut_nul(&t[3..]);
                    if let Some(&p_id) = self.pg_hash.get(pp) {
                        prev_id = p_id as i32;
                        if self.pg_end.last() == Some(&p_id) {
                            self.pg_end.pop();
                        } else {
                            self.pg_end.retain(|&e| e != p_id);
                        }
                    } else {
                        prev_id = -1;
                    }
                }
            }
            let Some(name) = name else {
                return Err(());
            };
            self.pg_hash.insert(name.clone(), npg);
            self.pg_end.push(npg);
            self.pg.push(HPg {
                name,
                line: id,
                prev_id,
            });
        }
        Ok(())
    }

    /// `sam_hrecs_add(hrecs, "SQ", "SN", name, "LN", len, NULL)` for a stub reference.
    ///
    /// The pairs travel in the `ap` list, i.e. the second loop of `sam_hrecs_vadd`
    /// (`header.c:643-674`), which has no empty-value skip: an empty target name still
    /// becomes an `SN:` tag with an empty value, and `sam_hrecs_update_hashes` then finds
    /// the stub under the name "".
    fn add_sq_stub(&mut self, name: &[u8], len: i64, log: &mut Log<'_>) -> Result<(), ()> {
        let mut tags = Vec::new();
        let mut t = b"SN:".to_vec();
        t.extend_from_slice(name);
        tags.push(t);
        let mut t = b"LN:".to_vec();
        kputll(len, &mut t);
        tags.push(t);
        // after any existing line of the same type, or at the end
        let after = self.last_of.get(b"SQ").copied();
        let id = self.push_line(HLine { typ: *b"SQ", tags });
        self.global_add(id, after);
        self.update_hashes(id, log)?;
        self.dirty = true;
        Ok(())
    }

    /// `sam_hrecs_rebuild_text`.
    pub fn rebuild_text(&self) -> Vec<u8> {
        let mut ks = Vec::new();
        for l in self.lines_in_order() {
            ks.push(b'@');
            ks.extend_from_slice(&l.typ);
            for t in &l.tags {
                ks.push(b'\t');
                ks.extend_from_slice(t);
            }
            ks.push(b'\n');
        }
        ks
    }

    /// The ids of the live lines of one type in their ring order (insertion order from the
    /// oldest one left: `vadd` and the parser append, removal keeps the order).
    fn type_lines(&self, typ: &[u8]) -> Vec<usize> {
        (0..self.lines.len())
            .filter(|&i| {
                self.lines[i]
                    .as_ref()
                    .is_some_and(|l| typ.len() >= 2 && l.typ == [typ[0], typ[1]])
            })
            .collect()
    }

    /// `sam_hrecs_find_type_id(hrecs, type, ID_key, ID_value)`.
    pub fn find_type_id(&self, typ: &[u8], id_key: &[u8], id_value: &[u8]) -> Option<usize> {
        let id_value = cut_nul(id_value);
        if id_key.len() >= 2 && typ.len() >= 2 {
            match (&typ[..2], &id_key[..2]) {
                (b"SQ", b"SN") => {
                    let &k = self.ref_hash.get(id_value)?;
                    return self.refs.get(k)?.line;
                }
                (b"RG", b"ID") => {
                    let &k = self.rg_hash.get(id_value)?;
                    return self.rg.get(k).map(|r| r.1);
                }
                (b"PG", b"ID") => {
                    let &k = self.pg_hash.get(id_value)?;
                    return self.pg.get(k).map(|p| p.line);
                }
                _ => {}
            }
        }
        let ids = self.type_lines(typ);
        if id_key.is_empty() {
            return ids.first().copied();
        }
        for id in ids {
            for t in &self.line(id).tags {
                if t.len() >= 2
                    && t[0] == id_key[0]
                    && t[1] == id_key[1]
                    && cut_nul(&t[3.min(t.len())..]) == id_value
                {
                    return Some(id);
                }
            }
        }
        None
    }

    /// `sam_hrecs_vadd(hrecs, type, ap, ...)` for a new line (not `@HD`): `first` are the
    /// `...` pairs (an empty value is skipped), `rest` the `va_list` pairs (kept even when
    /// empty); for `@CO` each entry of `rest` is one comment text.
    pub fn vadd(
        &mut self,
        typ: [u8; 2],
        first: &[(&[u8], &[u8])],
        rest: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let after = self.type_lines(&typ).last().copied();
        let mut tags = Vec::new();
        let is_co = typ == *b"CO";
        for &(k, v) in first {
            if v.is_empty() {
                continue;
            }
            let mut t = k[..2.min(k.len())].to_vec();
            t.push(b':');
            t.extend_from_slice(cut_nul(v));
            tags.push(t);
        }
        for &(k, v) in rest {
            if is_co {
                tags.push(cut_nul(k).to_vec());
            } else {
                let mut t = k[..2.min(k.len())].to_vec();
                t.push(b':');
                t.extend_from_slice(cut_nul(v));
                tags.push(t);
            }
        }
        let id = self.push_line(HLine { typ, tags });
        self.global_add(id, after);
        self.update_hashes(id, log)?;
        if typ == *b"PG" {
            self.pgs_changed = true;
        }
        self.dirty = true;
        Ok(())
    }

    /// `sam_hdr_link_pg`.
    fn link_pg(&mut self, log: &mut Log<'_>) {
        let npg = self.pg.len();
        if !self.pgs_changed || npg == 0 {
            return;
        }
        let old_npg_end = self.pg_end.len();
        let mut pg_end: Vec<i64> = (0..npg as i64).collect();
        let mut chain_size = vec![0i32; npg];
        for i in 0..npg {
            let line = self.pg[i].line;
            let Some(pp) = self
                .line(line)
                .tags
                .iter()
                .find(|t| t.len() >= 2 && t[0] == b'P' && t[1] == b'P')
                .cloned()
            else {
                // chain start point
                continue;
            };
            let target = cut_nul(&pp[3.min(pp.len())..]).to_vec();
            let Some(&pp_idx) = self.pg_hash.get(&target) else {
                let mut m = b"PG line with ID:".to_vec();
                m.extend_from_slice(&self.pg[i].name);
                m.extend_from_slice(b" has a PP link to missing program '");
                m.extend_from_slice(&target);
                m.push(b'\'');
                log.warning("sam_hdr_link_pg", m);
                continue;
            };
            if pp_idx == i {
                let mut m = b"PG line with ID:".to_vec();
                m.extend_from_slice(&self.pg[i].name);
                m.extend_from_slice(b" has a PP link to itself");
                log.warning("sam_hdr_link_pg", m);
                continue;
            }
            self.pg[i].prev_id = pp_idx as i32;
            pg_end[pp_idx] = -1;
            chain_size[i] = chain_size[pp_idx] + 1;
        }
        let mut ends = Vec::new();
        let mut last_end = -1i64;
        for i in 0..npg {
            if pg_end[i] != -1 {
                last_end = pg_end[i];
                if chain_size[i] > 0 {
                    ends.push(pg_end[i] as usize);
                }
            }
        }
        // only leaves? choose the last one
        if ends.is_empty() && old_npg_end > 0 && last_end >= 0 {
            ends.push(last_end as usize);
        }
        self.pg_end = ends;
        self.pgs_changed = false;
        self.dirty = true;
    }

    /// `sam_hdr_pg_id(h, name)`: a unique `@PG` ID from a base name.
    fn pg_id(&mut self, name: &[u8]) -> Vec<u8> {
        if !self.pg_hash.contains_key(name) {
            return name.to_vec();
        }
        let base = &name[..name.len().min(1000)];
        loop {
            let mut id = base.to_vec();
            id.extend_from_slice(format!(".{}", self.id_cnt).as_bytes());
            self.id_cnt = self.id_cnt.wrapping_add(1);
            if !self.pg_hash.contains_key(&id) {
                return id;
            }
        }
    }

    /// `sam_hdr_add_pg(h, name, pairs..., NULL)` for pairs that name no `ID`, `PN` or `PP`
    /// (what `samtools_add_pg_line` passes).
    pub fn add_pg(
        &mut self,
        name: &[u8],
        pairs: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        self.pgs_changed = true;
        self.link_pg(log);
        if self.pg_end.is_empty() {
            let id = self.pg_id(name);
            self.vadd(*b"PG", &[(b"ID", &id), (b"PN", name)], pairs, log)?;
        } else {
            let ends = self.pg_end.clone();
            for e in ends {
                let id = self.pg_id(name);
                let pp = self.pg[e].name.clone();
                self.vadd(
                    *b"PG",
                    &[(b"ID", &id), (b"PN", name), (b"PP", &pp)],
                    pairs,
                    log,
                )?;
            }
        }
        self.dirty = true;
        Ok(())
    }

    /// `sam_hrecs_remove_line(hrecs, type, line, 0)`: unlink a line (no hash update).
    fn remove_line(&mut self, id: usize) {
        if self.first == Some(id) {
            self.first = (self.gnext[id] != id).then_some(self.gnext[id]);
        }
        let (n, p) = (self.gnext[id], self.gprev[id]);
        self.gprev[n] = p;
        self.gnext[p] = n;
        self.lines[id] = None;
        self.dirty = true;
    }

    /// `sam_hdr_remove_lines(h, "RG", "ID", keep)`: drop the `@RG` lines whose `ID` is not
    /// in `keep` (lines without an `ID` stay), then rebuild the read-group hash.
    pub fn remove_rg_lines_except(
        &mut self,
        keep: &std::collections::HashSet<Vec<u8>>,
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        for id in self.type_lines(b"RG") {
            let tag = self
                .line(id)
                .tags
                .iter()
                .find(|t| t.len() >= 2 && t[0] == b'I' && t[1] == b'D')
                .cloned();
            if let Some(t) = tag
                && t.len() >= 3
                && !keep.contains(cut_nul(&t[3..]))
            {
                self.remove_line(id);
            }
        }
        // rebuild_hash(hrecs, "RG")
        self.rg.clear();
        self.rg_hash.clear();
        for id in self.type_lines(b"RG") {
            self.update_hashes(id, log)?;
        }
        Ok(())
    }

    /// `sam_hrecs_remove_hash_entry` for `@RG` (header.c:465-490): the first `ID` tag of the
    /// line names the read-group entry that goes (the later entries move down by one).
    fn remove_rg_hash_entry(&mut self, id: usize) {
        let Some(t) = self
            .line(id)
            .tags
            .iter()
            .find(|t| t.len() >= 2 && t[0] == b'I' && t[1] == b'D')
            .cloned()
        else {
            return;
        };
        let key = cut_nul(&t[3.min(t.len())..]).to_vec();
        if let Some(idx) = self.rg_hash.remove(&key) {
            self.rg.remove(idx);
            for v in self.rg_hash.values_mut() {
                if *v > idx {
                    *v -= 1;
                }
            }
        }
    }

    /// `rebuild_hash(hrecs, "RG")` (header.c:1993-2022): the read-group array made again
    /// from the type's lines in their ring order (a duplicate `ID` warns again).
    fn rebuild_rg_hash(&mut self, log: &mut Log<'_>) -> Result<(), ()> {
        self.rg.clear();
        self.rg_hash.clear();
        for id in self.type_lines(b"RG") {
            if self.update_hashes(id, log).is_err() {
                log.error("rebuild_hash", "Unable to rebuild hashes");
                return Err(());
            }
        }
        Ok(())
    }

    /// `sam_hdr_remove_line_id(h, type, ID_key, ID_value)` on the parsed lines
    /// (header.c:1793-1823): 0 (also when no line matches), -1 for `@PG` (warned). Only
    /// `@RG` keeps a hash here; `@SQ` lines are not removed by the ported callers.
    pub fn remove_line_id(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_value: &[u8],
        log: &mut Log<'_>,
    ) -> i32 {
        if typ.starts_with(b"PG") {
            log.warning(
                "sam_hdr_remove_line_id",
                "Removing PG lines is not supported!",
            );
            return -1;
        }
        let Some(id) = self.find_type_id(typ, id_key, id_value) else {
            return 0;
        };
        if typ.starts_with(b"RG") {
            self.remove_rg_hash_entry(id);
        }
        self.remove_line(id);
        0
    }

    /// `sam_hdr_remove_except(h, type, ID_key, ID_value)` on the parsed lines
    /// (header.c:2024-2078): every line of the type but the one found goes; when none is
    /// found (or `id_key` is `None`, as `sam_hdr_remove_lines(.., NULL)` asks) all of them
    /// go. The `@RG` hash is rebuilt afterwards. -1 for `@PG` / `@CO` (warned).
    pub fn remove_except(
        &mut self,
        typ: &[u8],
        id_key: Option<&[u8]>,
        id_value: &[u8],
        log: &mut Log<'_>,
    ) -> i32 {
        if typ.starts_with(b"PG") || typ.starts_with(b"CO") {
            log.warning(
                "sam_hdr_remove_except",
                "Removing PG or CO lines is not supported!",
            );
            return -1;
        }
        // sam_hrecs_find_type_id with a NULL key finds the first line of the type
        let found = self.find_type_id(typ, id_key.unwrap_or(b""), id_value);
        let keep = if id_key.is_some() { found } else { None };
        for id in self.type_lines(typ) {
            if Some(id) != keep {
                self.remove_line(id);
            }
        }
        if typ.starts_with(b"RG") && self.rebuild_rg_hash(log).is_err() {
            return -1;
        }
        0
    }

    /// The read groups by name, with the places [`Hrecs::rg_index`] gives.
    pub fn groups(&self) -> HashMap<Vec<u8>, usize> {
        self.rg_hash.clone()
    }

    /// `sam_hdr_line_index(h, "RG", key)`: the read group's index, -1 when absent.
    pub fn rg_index(&self, key: &[u8]) -> i32 {
        self.rg_hash.get(cut_nul(key)).map_or(-1, |&i| i as i32)
    }

    /// `sam_hdr_remove_tag_all(h, "SQ", key)`: remove the first `key` tag of every line of
    /// the type; the number of lines changed.
    pub fn remove_tag_all(&mut self, typ: &[u8], key: &[u8]) -> usize {
        let mut deleted = 0;
        for id in self.type_lines(typ) {
            if let Some(p) = self.find_key(id, [key[0], key[1]]) {
                let line = self.lines[id].as_mut().expect("live header line");
                line.tags.remove(p);
                self.dirty = true;
                deleted += 1;
            }
        }
        deleted
    }

    /// `hrecs->nrg`.
    pub fn nrg(&self) -> usize {
        self.rg.len()
    }

    /// `hrecs->rg[i].name`.
    pub fn rg_name(&self, i: usize) -> Option<&[u8]> {
        self.rg.get(i).map(|r| r.0.as_slice())
    }

    /// The values of the `SO` tags of the first `@HD` line, in order (what
    /// `sam_hrecs_sort_order` reads).
    pub fn hd_sort_orders(&self) -> Vec<Vec<u8>> {
        let Some(&id) = self.type_lines(b"HD").first() else {
            return Vec::new();
        };
        self.line(id)
            .tags
            .iter()
            .filter(|t| t.starts_with(b"SO"))
            .map(|t| {
                let v = t.get(3..).unwrap_or_default();
                v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())].to_vec()
            })
            .collect()
    }

    /// `hrecs->npg`.
    pub fn npg(&self) -> usize {
        self.pg.len()
    }

    /// `sam_hrecs_find_type_pos(hrecs, type, idx)`: `@SQ`, `@RG` and `@PG` by their
    /// position in the hashed arrays, other types by their place in the type's ring.
    pub fn find_type_pos(&self, typ: &[u8], idx: i32) -> Option<usize> {
        let i = usize::try_from(idx).ok()?;
        match (typ.first(), typ.get(1)) {
            (Some(b'S'), Some(b'Q')) => self.refs.get(i)?.line,
            (Some(b'R'), Some(b'G')) => self.rg.get(i).map(|r| r.1),
            (Some(b'P'), Some(b'G')) => self.pg.get(i).map(|p| p.line),
            _ => self.type_lines(typ).get(i).copied(),
        }
    }

    /// `build_header_line(ty, ks)`: `@XX` and the tags, no newline.
    pub fn build_line(&self, id: usize) -> Vec<u8> {
        let l = self.line(id);
        let mut ks = vec![b'@'];
        ks.extend_from_slice(&l.typ);
        for t in &l.tags {
            ks.push(b'\t');
            ks.extend_from_slice(t);
        }
        ks
    }

    /// The tag `key` of a line as `sam_hrecs_find_key` finds it (the first one).
    pub fn find_tag(&self, id: usize, key: &[u8]) -> Option<&[u8]> {
        let k = [key[0], key.get(1).copied().unwrap_or(0)];
        self.find_key(id, k)
            .map(|p| self.line(id).tags[p].as_slice())
    }

    /// `sam_hrecs_vupdate(hrecs, type, ap)`: set (or append) each `key:value`.
    pub fn vupdate(&mut self, id: usize, pairs: &[(&[u8], &[u8])]) {
        for &(k, v) in pairs {
            let key = [k[0], k.get(1).copied().unwrap_or(0)];
            self.update_tag(id, key, cut_nul(v));
        }
        self.dirty = true;
    }

    /// `sam_hrecs_remove_key(hrecs, type, key)`: 1 removed, 0 not there. (The `@SQ` `AN`
    /// branch, which also drops the alternative names from the reference hash, is not
    /// ported: sort and merge remove keys of `@HD` only.)
    pub fn remove_key(&mut self, id: usize, key: &[u8]) -> i32 {
        let k = [key[0], key.get(1).copied().unwrap_or(0)];
        let Some(p) = self.find_key(id, k) else {
            return 0;
        };
        let line = self.lines[id].as_mut().expect("live header line");
        line.tags.remove(p);
        self.dirty = true;
        1
    }

    /// `sam_hrecs_vadd(hrecs, "HD", ap, NULL)` / any type: an existing `@HD` is updated
    /// (`sam_hrecs_vupdate`), any other type gets a new line with `pairs` in the `va_list`
    /// (an empty value is kept).
    pub fn add_line(
        &mut self,
        typ: [u8; 2],
        pairs: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        if typ == *b"HD"
            && let Some(id) = self.find_type_id(b"HD", b"", b"")
        {
            self.vupdate(id, pairs);
            return Ok(());
        }
        self.vadd(typ, &[], pairs, log)
    }

    /// Names and previous-ids of the `@PG` records.
    pub fn pg_chain(&self) -> Vec<(Vec<u8>, usize, i32)> {
        self.pg
            .iter()
            .map(|p| (p.name.clone(), p.line, p.prev_id))
            .collect()
    }
}

fn cut_nul(v: &[u8]) -> &[u8] {
    &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())]
}

/// `sam_hdr_t`.
#[derive(Debug, Clone, Default)]
pub struct SamHdr {
    /// Header text (`l_text` = `text.len()`), `None` when `text` is NULL.
    pub text: Option<Vec<u8>>,
    pub target_name: Vec<Vec<u8>>,
    pub target_len: Vec<u32>,
    pub hrecs: Option<Hrecs>,
    /// Real lengths of references longer than `u32` (SAM input).
    pub sdict: HashMap<Vec<u8>, i64>,
    pub ignore_sam_err: bool,
}

impl SamHdr {
    /// `sam_hdr_init`.
    pub fn new() -> Self {
        Self::default()
    }

    pub fn n_targets(&self) -> usize {
        self.target_name.len()
    }

    /// `sam_hdr_nref`.
    pub fn nref(&self) -> usize {
        self.hrecs
            .as_ref()
            .map_or(self.target_name.len(), Hrecs::nref)
    }

    /// `h->target_name[tid]` (callers check the range, as htslib's callers do).
    pub fn target_name(&self, tid: usize) -> &[u8] {
        &self.target_name[tid]
    }

    /// `sam_hdr_tid2name`.
    pub fn tid2name(&self, tid: i32) -> Option<&[u8]> {
        let t = usize::try_from(tid).ok()?;
        if let Some(h) = &self.hrecs
            && t < h.nref()
        {
            return Some(&h.refs[t].name);
        }
        self.target_name.get(t).map(Vec::as_slice)
    }

    /// `sam_hdr_tid2len`.
    pub fn tid2len(&self, tid: i32) -> i64 {
        let Ok(t) = usize::try_from(tid) else {
            return 0;
        };
        if let Some(h) = &self.hrecs
            && t < h.nref()
        {
            return h.refs[t].len;
        }
        if t < self.target_name.len() {
            if self.target_len[t] < u32::MAX || self.sdict.is_empty() {
                return i64::from(self.target_len[t]);
            }
            return self
                .sdict
                .get(&self.target_name[t])
                .copied()
                .unwrap_or(i64::from(u32::MAX));
        }
        0
    }

    /// `sam_hdr_fill_hrecs`.
    pub fn fill_hrecs(&mut self, log: &mut Log<'_>) -> Result<(), ()> {
        let mut h = Hrecs::new();
        if !self.target_name.is_empty() {
            for (tid, name) in self.target_name.iter().enumerate() {
                let len = if self.target_len[tid] < u32::MAX || self.sdict.is_empty() {
                    i64::from(self.target_len[tid])
                } else {
                    self.sdict.get(name).copied().unwrap_or(i64::from(u32::MAX))
                };
                if h.ref_hash.contains_key(name) {
                    let mut m = b"Duplicate entry \"".to_vec();
                    m.extend_from_slice(name);
                    m.extend_from_slice(b"\" in target list");
                    log.error("sam_hrecs_refs_from_targets_array", m);
                    return Err(());
                }
                h.ref_hash.insert(name.clone(), tid);
                h.refs.push(HRef {
                    name: name.clone(),
                    len,
                    line: None,
                });
            }
        }
        if let Some(t) = &self.text
            && !t.is_empty()
        {
            h.parse_lines(t, log)?;
        }
        // add_stub_ref_sq_lines
        for tid in 0..h.refs.len() {
            if h.refs[tid].line.is_none() {
                let (n, l) = (h.refs[tid].name.clone(), h.refs[tid].len);
                h.add_sq_stub(&n, l, log)?;
                if h.refs[tid].line.is_none() {
                    let mut m = format!("Reference stub with tid={tid}, name=\"").into_bytes();
                    m.extend_from_slice(&n);
                    m.extend_from_slice(format!("\", len={l} could not be filled").as_bytes());
                    log.error("add_stub_ref_sq_lines", m);
                    return Err(());
                }
            }
        }
        self.hrecs = Some(h);
        if self.hrecs.as_ref().is_some_and(|h| h.refs_changed >= 0) {
            self.rebuild_target_arrays();
        }
        Ok(())
    }

    /// `sam_hdr_update_target_arrays(bh, hrecs, refs_changed)`.
    pub fn update_target_arrays(&mut self, refs_changed: i32) {
        let Some(h) = &self.hrecs else { return };
        if refs_changed < 0 {
            return;
        }
        let nref = h.refs.len();
        let mut names = std::mem::take(&mut self.target_name);
        let mut lens = std::mem::take(&mut self.target_len);
        let from = (refs_changed as usize).min(names.len());
        for i in from..nref {
            let r = &h.refs[i];
            if i < names.len() {
                names[i].clone_from(&r.name);
            } else {
                names.push(r.name.clone());
                lens.push(0);
            }
            if r.len < i64::from(u32::MAX) {
                lens[i] = r.len as u32;
                self.sdict.remove(&names[i]);
            } else {
                lens[i] = u32::MAX;
            }
        }
        names.truncate(nref);
        lens.truncate(nref);
        self.target_name = names;
        self.target_len = lens;
    }

    fn rebuild_target_arrays(&mut self) {
        let rc = self.hrecs.as_ref().map_or(-1, |h| h.refs_changed);
        if rc < 0 {
            return;
        }
        self.update_target_arrays(rc);
        if let Some(h) = &mut self.hrecs {
            h.refs_changed = -1;
        }
    }

    /// `sam_hdr_rebuild`: bring `text` up to date with the parsed lines.
    pub fn rebuild(&mut self) -> Result<(), ()> {
        if self.hrecs.is_none() {
            return if self.text.is_some() { Ok(()) } else { Err(()) };
        }
        self.rebuild_target_arrays();
        let Some(h) = &mut self.hrecs else {
            return Err(());
        };
        if !h.dirty {
            return Ok(());
        }
        let t = h.rebuild_text();
        h.dirty = false;
        self.text = Some(t);
        Ok(())
    }

    /// `sam_hdr_str`.
    pub fn str(&mut self) -> Option<&[u8]> {
        self.rebuild().ok()?;
        self.text.as_deref()
    }

    /// `sam_hdr_name2tid`: tid, -1 if unknown, -2 if the header could not be parsed.
    pub fn name2tid(&mut self, name: &[u8], log: &mut Log<'_>) -> i32 {
        if self.hrecs.is_none() && self.fill_hrecs(log).is_err() {
            return -2;
        }
        let Some(h) = &self.hrecs else { return -2 };
        h.ref_hash.get(name).map_or(-1, |&t| t as i32)
    }

    /// `sam_hdr_find_tag_id(h, type, ID_key, ID_value, key, &ks)`: the value of `key` on
    /// the line found (`None` for -1 and -2).
    pub fn find_tag_id(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_value: &[u8],
        key: &[u8],
        log: &mut Log<'_>,
    ) -> Option<Vec<u8>> {
        if self.hrecs.is_none() && self.fill_hrecs(log).is_err() {
            return None;
        }
        let h = self.hrecs.as_ref()?;
        let id = h.find_type_id(typ, id_key, id_value)?;
        let t = h
            .line(id)
            .tags
            .iter()
            .find(|t| t.len() >= 2 && t[0] == key[0] && t[1] == key[1])?;
        if t.len() < 4 {
            return None;
        }
        Some(t[3..].to_vec())
    }

    /// The parsed form, made first if needed (`sam_hdr_fill_hrecs`).
    fn hrecs_mut(&mut self, log: &mut Log<'_>) -> Result<&mut Hrecs, ()> {
        if self.hrecs.is_none() {
            self.fill_hrecs(log)?;
        }
        self.hrecs.as_mut().ok_or(())
    }

    /// `sam_hdr_add_line(h, "CO", text, NULL)`.
    pub fn add_co(&mut self, text: &[u8], log: &mut Log<'_>) -> Result<(), ()> {
        let h = self.hrecs_mut(log)?;
        h.vadd(*b"CO", &[], &[(text, b"")], log)?;
        self.rebuild_target_arrays();
        if self.hrecs.as_ref().is_some_and(|h| h.dirty) {
            self.text = None;
        }
        Ok(())
    }

    /// `sam_hdr_add_pg(h, name, pairs..., NULL)`.
    pub fn add_pg(
        &mut self,
        name: &[u8],
        pairs: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let h = self.hrecs_mut(log)?;
        if h.add_pg(name, pairs, log).is_err() {
            return Err(());
        }
        self.text = None;
        Ok(())
    }

    /// `sam_hdr_remove_lines(h, "RG", "ID", keep)`.
    pub fn remove_rg_except(
        &mut self,
        keep: &std::collections::HashSet<Vec<u8>>,
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let h = self.hrecs_mut(log)?;
        h.remove_rg_lines_except(keep, log)?;
        if self.hrecs.as_ref().is_some_and(|h| h.dirty) {
            self.text = None;
        }
        Ok(())
    }

    /// `sam_hdr_remove_tag_all(h, type, key)`: lines changed, or `Err` when the header
    /// cannot be parsed.
    pub fn remove_tag_all(
        &mut self,
        typ: &[u8],
        key: &[u8],
        log: &mut Log<'_>,
    ) -> Result<usize, ()> {
        let h = self.hrecs_mut(log)?;
        Ok(h.remove_tag_all(typ, key))
    }

    /// `sam_hdr_dup(h0)` (sam.c:171-229): a header with no parsed form; from a parsed one the
    /// text is rebuilt and the target arrays come from its references, otherwise the target
    /// arrays, the long-reference lengths and the text are copied.
    #[must_use]
    pub fn dup(&self) -> SamHdr {
        let mut h = SamHdr {
            ignore_sam_err: self.ignore_sam_err,
            ..SamHdr::default()
        };
        if let Some(hr) = &self.hrecs {
            h.text = Some(hr.rebuild_text());
            // sam_hdr_update_target_arrays(h, h0->hrecs, 0)
            for r in &hr.refs {
                h.target_name.push(r.name.clone());
                if r.len < i64::from(u32::MAX) {
                    h.target_len.push(r.len as u32);
                } else {
                    h.target_len.push(u32::MAX);
                    h.sdict.insert(r.name.clone(), r.len);
                }
            }
        } else {
            h.target_name.clone_from(&self.target_name);
            h.target_len.clone_from(&self.target_len);
            h.sdict.clone_from(&self.sdict);
            h.text = Some(self.text.clone().unwrap_or_default());
        }
        h
    }

    /// `sam_hdr_remove_line_id(h, type, ID_key, ID_value)`: 0 or -1.
    pub fn remove_line_id(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_value: &[u8],
        log: &mut Log<'_>,
    ) -> i32 {
        let Ok(h) = self.hrecs_mut(log) else {
            return -1;
        };
        let r = h.remove_line_id(typ, id_key, id_value, log);
        if r == 0 {
            self.rebuild_target_arrays();
            if self.hrecs.as_ref().is_some_and(|h| h.dirty) {
                self.text = None;
            }
        }
        r
    }

    /// `sam_hdr_remove_except(h, type, ID_key, ID_value)` (`None` key: all lines of the
    /// type, `sam_hdr_remove_lines(h, type, id, NULL)`): 0 or -1.
    pub fn remove_except(
        &mut self,
        typ: &[u8],
        id_key: Option<&[u8]>,
        id_value: &[u8],
        log: &mut Log<'_>,
    ) -> i32 {
        let Ok(h) = self.hrecs_mut(log) else {
            return -1;
        };
        let r = h.remove_except(typ, id_key, id_value, log);
        if r == 0 && self.hrecs.as_ref().is_some_and(|h| h.dirty) {
            self.text = None;
        }
        r
    }

    /// `sam_hdr_line_index(h, "RG", key)`: index, -1 when absent, -2 when the header cannot
    /// be parsed.
    pub fn rg_line_index(&mut self, key: &[u8], log: &mut Log<'_>) -> i32 {
        match self.hrecs_mut(log) {
            Ok(h) => h.rg_index(key),
            Err(()) => -2,
        }
    }

    /// `sam_hdr_add_lines(h, lines, len)`: parse and append header lines (the parsed form is
    /// made first if needed). An empty `lines` is a no-op.
    pub fn add_lines(&mut self, lines: &[u8], log: &mut Log<'_>) -> Result<(), ()> {
        if lines.is_empty() {
            return Ok(());
        }
        let h = self.hrecs_mut(log)?;
        h.parse_lines(lines, log)?;
        self.rebuild_target_arrays();
        if let Some(h) = &mut self.hrecs {
            h.dirty = true;
        }
        self.text = None;
        Ok(())
    }

    /// `sam_hdr_add_line(h, type, pairs..., NULL)` (the pairs travel in the `va_list`).
    pub fn add_line(
        &mut self,
        typ: [u8; 2],
        pairs: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let h = self.hrecs_mut(log)?;
        h.add_line(typ, pairs, log)?;
        self.rebuild_target_arrays();
        if self.hrecs.as_ref().is_some_and(|h| h.dirty) {
            self.text = None;
        }
        Ok(())
    }

    /// `sam_hdr_find_line_id(h, type, ID_key, ID_val, &ks)` (an empty `id_key` is NULL: the
    /// first line of the type): `Ok(Some(line))` 0, `Ok(None)` -1, `Err` -2.
    pub fn find_line_id(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_val: &[u8],
        log: &mut Log<'_>,
    ) -> Result<Option<Vec<u8>>, ()> {
        let h = self.hrecs_mut(log)?;
        Ok(h.find_type_id(typ, id_key, id_val)
            .map(|id| h.build_line(id)))
    }

    /// `sam_hdr_find_line_pos(h, type, pos, &ks)`: as [`SamHdr::find_line_id`].
    pub fn find_line_pos(
        &mut self,
        typ: &[u8],
        pos: i32,
        log: &mut Log<'_>,
    ) -> Result<Option<Vec<u8>>, ()> {
        let h = self.hrecs_mut(log)?;
        Ok(h.find_type_pos(typ, pos).map(|id| h.build_line(id)))
    }

    /// `sam_hdr_find_tag_pos(h, type, pos, key, &ks)`: the value (`Ok(None)` for -1: no such
    /// line, no such tag, or an empty value), `Err` for -2.
    pub fn find_tag_pos(
        &mut self,
        typ: &[u8],
        pos: i32,
        key: &[u8],
        log: &mut Log<'_>,
    ) -> Result<Option<Vec<u8>>, ()> {
        let h = self.hrecs_mut(log)?;
        let Some(id) = h.find_type_pos(typ, pos) else {
            return Ok(None);
        };
        Ok(h.find_tag(id, key)
            .filter(|t| t.len() >= 4)
            .map(|t| t[3..].to_vec()))
    }

    /// `sam_hdr_count_lines(h, type)`: `@SQ`, `@RG`, `@PG` from their hashes, others by
    /// counting; `Err` (-1) when the header cannot be parsed.
    pub fn count_lines(&mut self, typ: &[u8], log: &mut Log<'_>) -> Result<usize, ()> {
        let h = self.hrecs_mut(log)?;
        Ok(match (typ.first(), typ.get(1)) {
            (Some(b'S'), Some(b'Q')) => h.nref(),
            (Some(b'R'), Some(b'G')) => h.nrg(),
            (Some(b'P'), Some(b'G')) => h.npg(),
            _ => h.type_lines(typ).len(),
        })
    }

    /// `sam_hdr_line_name(h, "RG"/"PG"/"SQ", pos)`: the hashed name at `pos` (`Ok(None)`
    /// past the end), `Err` when the header cannot be parsed. (C's warning for other types
    /// is not reachable from the ported callers.)
    pub fn line_name(
        &mut self,
        typ: &[u8],
        pos: usize,
        log: &mut Log<'_>,
    ) -> Result<Option<Vec<u8>>, ()> {
        let h = self.hrecs_mut(log)?;
        Ok(match (typ.first(), typ.get(1)) {
            (Some(b'S'), Some(b'Q')) => h.refs.get(pos).map(|r| r.name.clone()),
            (Some(b'R'), Some(b'G')) => h.rg.get(pos).map(|r| r.0.clone()),
            (Some(b'P'), Some(b'G')) => h.pg.get(pos).map(|p| p.name.clone()),
            _ => None,
        })
    }

    /// `sam_hdr_remove_tag_id(h, type, ID_key, ID_value, key)` (empty `id_key` = NULL): 1
    /// removed, 0 not there, `Err` (-1) for no such line or an unparsable header.
    pub fn remove_tag_id(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_val: &[u8],
        key: &[u8],
        log: &mut Log<'_>,
    ) -> Result<i32, ()> {
        let h = self.hrecs_mut(log)?;
        let id = h.find_type_id(typ, id_key, id_val).ok_or(())?;
        let r = h.remove_key(id, key);
        if r == 0 && h.dirty {
            self.text = None;
        }
        if r == 1 {
            self.text = None;
        }
        Ok(r)
    }

    /// `sam_hdr_update_line(h, "HD", NULL, NULL, pairs..., NULL)`: `Err` (-1) when there is
    /// no `@HD` line or the header cannot be parsed. (`@HD` has no name to rename, so the
    /// rename checks of C do not apply.)
    pub fn update_hd(&mut self, pairs: &[(&[u8], &[u8])], log: &mut Log<'_>) -> Result<(), ()> {
        let h = self.hrecs_mut(log)?;
        let id = h.find_type_id(b"HD", b"", b"").ok_or(())?;
        h.vupdate(id, pairs);
        self.rebuild_target_arrays();
        self.text = None;
        Ok(())
    }

    /// `sam_hdr_update_line(h, type, ID_key, ID_value, pairs..., NULL)` for pairs that do
    /// not rename the line (no `SN`/`AN` of `@SQ`, no `ID` of `@RG`/`@PG` among them:
    /// `check_for_name_update` then finds nothing to do): `Err` (-1) when the line is not
    /// there or the header cannot be parsed or its hashes refuse the new values.
    pub fn update_line(
        &mut self,
        typ: &[u8],
        id_key: &[u8],
        id_val: &[u8],
        pairs: &[(&[u8], &[u8])],
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        debug_assert!(
            pairs
                .iter()
                .all(|(k, _)| !matches!(*k, b"SN" | b"AN" | b"ID")),
            "renames are not ported"
        );
        let h = self.hrecs_mut(log)?;
        let id = h.find_type_id(typ, id_key, id_val).ok_or(())?;
        h.vupdate(id, pairs);
        h.update_hashes(id, log)?;
        self.rebuild_target_arrays();
        if self.hrecs.as_ref().is_some_and(|h| h.dirty) {
            self.text = None;
        }
        Ok(())
    }

    /// `sam_hdr_name2tid` on a header whose parsed form exists already (-2 otherwise).
    pub fn name2tid_parsed(&self, name: &[u8]) -> i32 {
        let Some(h) = &self.hrecs else { return -2 };
        h.ref_hash.get(name).map_or(-1, |&t| t as i32)
    }

    /// `sam_hdr_sanitise`: `None` (after logging) when the text is not a SAM header.
    pub fn sanitise(mut self, log: &mut Log<'_>) -> Option<Self> {
        let Some(text) = self.text.as_mut() else {
            return Some(self);
        };
        let l_text = text.len();
        if l_text == 0 {
            return Some(self);
        }
        let mut lnum: u32 = 0;
        let mut last = b'\n';
        let mut i = 0;
        while i < l_text {
            if text[i] == 0 {
                break;
            }
            if last == b'\n' {
                lnum += 1;
                if text[i] != b'@' {
                    log.error(
                        "sam_hdr_sanitise",
                        format!("Malformed SAM header at line {lnum}"),
                    );
                    return None;
                }
            }
            last = text[i];
            i += 1;
        }
        if i < l_text {
            let mut j = i;
            while j < l_text && text[j] == 0 {
                j += 1;
            }
            if j < l_text {
                log.warning(
                    "sam_hdr_sanitise",
                    "Unexpected NUL character in header. Possibly truncated",
                );
            }
        }
        if last != b'\n' {
            log.warning(
                "sam_hdr_sanitise",
                "Missing trailing newline on SAM header. Possibly truncated",
            );
            if i >= text.len() {
                text.push(b'\n');
            } else {
                text[i] = b'\n';
            }
        }
        Some(self)
    }

    /// The bytes `sam_hdr_write` puts in front of a SAM file.
    pub fn sam_text_for_write(&self) -> Option<Vec<u8>> {
        if self.hrecs.is_none() && self.text.is_none() {
            return None;
        }
        if let Some(h) = &self.hrecs {
            return Some(h.rebuild_text());
        }
        let text = self.text.clone().unwrap_or_default();
        // C string search: stops at the first NUL
        let cs = cut_nul(&text);
        let mut no_sq = true;
        let mut from = 0;
        while let Some(p) = find(&cs[from..], b"@SQ\t").map(|k| k + from) {
            if p == 0 || cs[p - 1] == b'\n' {
                no_sq = false;
                break;
            }
            from = p + 4;
        }
        let mut out = text;
        if no_sq {
            for (i, name) in self.target_name.iter().enumerate() {
                out.extend_from_slice(b"@SQ\tSN:");
                out.extend_from_slice(cut_nul(name));
                out.extend_from_slice(b"\tLN:");
                crate::kstring::kputw(self.target_len[i] as i32, &mut out);
                out.push(b'\n');
            }
        }
        Some(out)
    }

    /// The header text `bam_hdr_write` stores (rebuilt from the parsed lines if present).
    pub fn bam_text_for_write(&self) -> Vec<u8> {
        if let Some(h) = &self.hrecs {
            return h.rebuild_text();
        }
        self.text.clone().unwrap_or_default()
    }
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parsed(text: &[u8]) -> (Result<(), ()>, Hrecs, String) {
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let mut h = Hrecs::new();
        let r = h.parse_lines(text, &mut log);
        (r, h, String::from_utf8_lossy(&err).into_owned())
    }

    #[test]
    fn hd_moves_to_the_front_when_rebuilt() {
        let (r, h, e) = parsed(b"@SQ\tSN:a\tLN:5\n@HD\tVN:1.6\n@CO\tx y\n");
        assert!(r.is_ok(), "{e}");
        assert_eq!(
            h.rebuild_text(),
            b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:5\n@CO\tx y\n"
        );
    }

    #[test]
    fn sq_errors_are_htslibs() {
        let (r, _, e) = parsed(b"@SQ\tLN:5\n");
        assert!(r.is_err());
        assert_eq!(
            e,
            "[E::sam_hrecs_update_hashes] Header includes @SQ line with no SN: tag\n"
        );
        let (r, _, e) = parsed(b"@SQ\tSN:a\tLN:5\n@SQ\tSN:a\tLN:5\n");
        assert!(r.is_err());
        assert_eq!(
            e,
            "[E::sam_hrecs_update_hashes] Duplicate entry \"a\" in sam header\n"
        );
        let (r, _, e) = parsed(b"@SQ\tSN:a\tLN:0\n");
        assert!(r.is_err());
        assert!(e.contains("with invalid or no LN: tag"));
        let (r, _, e) = parsed(b"@SQ\tSN:a\tLN:5\tbad\n");
        assert!(r.is_err());
        assert_eq!(
            e,
            "[E::sam_hrecs_error] Malformed key:value pair at line 1: \"\tSN:a\tLN:5\tbad\"\n"
        );
    }

    #[test]
    fn add_pg_follows_the_chain_end_and_numbers_ids_from_one() {
        let (r, mut h, e) = parsed(
            b"@PG\tID:samtools\tPN:samtools\n@PG\tID:samtools.1\tPN:samtools\tPP:samtools\n\
              @PG\tID:samtools.2\tPN:samtools\tPP:samtools.1\n@PG\tID:bwa\tPN:bwa\n",
        );
        assert!(r.is_ok(), "{e}");
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        assert!(h.add_pg(b"samtools", &[(b"CL", b"x")], &mut log).is_ok());
        let text = String::from_utf8_lossy(&h.rebuild_text()).into_owned();
        assert_eq!(
            text.lines().skip(4).collect::<Vec<_>>(),
            vec!["@PG\tID:samtools.3\tPN:samtools\tPP:samtools.2\tCL:x"]
        );
    }

    #[test]
    fn hrecs_error_quotes_up_to_the_first_nul() {
        // "%.*s" stops at a NUL inside the quoted span
        let (r, _, e) = parsed(b"@SQ\tSN:a\tbad\x00zz\n");
        assert!(r.is_err());
        assert_eq!(
            e,
            "[E::sam_hrecs_error] Malformed key:value pair at line 1: \"\tSN:a\tbad\"\n"
        );
    }

    #[test]
    fn header_building_is_linear_in_the_number_of_references() {
        const N: usize = 300_000;
        // from header text
        let mut text = Vec::new();
        for i in 0..N {
            text.extend_from_slice(format!("@SQ\tSN:c{i}\tLN:{}\n", i + 1).as_bytes());
        }
        let mut h = SamHdr {
            text: Some(text),
            ..SamHdr::default()
        };
        let t = std::time::Instant::now();
        let mut e = Vec::new();
        assert!(h.fill_hrecs(&mut Log::new(&mut e)).is_ok());
        let from_text = t.elapsed();
        assert_eq!(h.nref(), N);
        // from a binary header with no text: every @SQ line is a stub added after the
        // last @SQ line
        let mut h = SamHdr {
            text: None,
            target_name: (0..N).map(|i| format!("c{i}").into_bytes()).collect(),
            target_len: (1..=N as u32).collect(),
            ..SamHdr::default()
        };
        let t = std::time::Instant::now();
        assert!(h.fill_hrecs(&mut Log::new(&mut e)).is_ok());
        let from_bin = t.elapsed();
        assert_eq!(h.nref(), N);
        let txt = h.str().expect("text").to_vec();
        assert!(txt.starts_with(b"@SQ\tSN:c0\tLN:1\n@SQ\tSN:c1\tLN:2\n"));
        assert!(txt.ends_with(format!("@SQ\tSN:c{}\tLN:{N}\n", N - 1).as_bytes()));
        eprintln!("300k refs: text {from_text:?}, binary {from_bin:?}");
        assert!(
            from_text.as_secs() < 20 && from_bin.as_secs() < 20,
            "text {from_text:?}, binary {from_bin:?}"
        );
    }

    #[test]
    fn stubs_go_after_the_last_sq_and_hd_to_the_front() {
        let mut h = SamHdr {
            text: Some(b"@CO\tc1\n@SQ\tSN:a\tLN:5\n@CO\tc2\n@HD\tVN:1.6\n".to_vec()),
            target_name: vec![b"a".to_vec(), b"b".to_vec(), b"c".to_vec()],
            target_len: vec![5, 6, 7],
            ..SamHdr::default()
        };
        let mut e = Vec::new();
        assert!(h.fill_hrecs(&mut Log::new(&mut e)).is_ok());
        assert_eq!(
            h.str().expect("text"),
            b"@HD\tVN:1.6\n@CO\tc1\n@SQ\tSN:a\tLN:5\n@SQ\tSN:b\tLN:6\n@SQ\tSN:c\tLN:7\n@CO\tc2\n"
        );
    }

    #[test]
    fn empty_target_name_gets_an_sn_tag_with_an_empty_value() {
        // sam_hrecs_add passes SN/LN in the ap list (second loop of sam_hrecs_vadd), which
        // keeps an empty value; the stub is then found under the name ""
        let mut h = SamHdr {
            text: None,
            target_name: vec![b"a".to_vec(), Vec::new(), b"c".to_vec()],
            target_len: vec![5, 6, 7],
            ..SamHdr::default()
        };
        let mut e = Vec::new();
        assert!(h.fill_hrecs(&mut Log::new(&mut e)).is_ok());
        assert_eq!(String::from_utf8_lossy(&e), "");
        assert_eq!(
            h.str().expect("text"),
            b"@SQ\tSN:a\tLN:5\n@SQ\tSN:\tLN:6\n@SQ\tSN:c\tLN:7\n"
        );
        assert_eq!(h.nref(), 3);
        assert_eq!(h.tid2name(1), Some(&b""[..]));
        assert_eq!(h.tid2len(1), 6);
    }

    #[test]
    fn missing_sq_lines_are_synthesised_for_sam_output() {
        let h = SamHdr {
            text: Some(b"@HD\tVN:1.6\n".to_vec()),
            target_name: vec![b"c1".to_vec()],
            target_len: vec![10],
            ..SamHdr::default()
        };
        assert_eq!(
            h.sam_text_for_write().expect("text"),
            b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10\n"
        );
    }
}
