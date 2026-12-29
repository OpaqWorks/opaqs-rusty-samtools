//! `.crai` indexes (htslib 1.25 `cram/cram_index.c`): `cram_index_load` (gzip text, six
//! numbers a line, kept as a nested containment list and threaded into one linked list by
//! `link_index`), and the queries the region iterators make: `cram_index_query`,
//! `cram_index_last`, `cram_index_query_last`.
//!
//! Where C runs into undefined behaviour the port refuses with a message (ledger D4): a
//! number of the file that overflows `int32_t` / `int64_t` in `kget_int32` / `kget_int64`,
//! an end (`start + span - 1`) that overflows `int`, and the `e_next` link of an entry with
//! offset 0, which `link_index` never sets (C reads an uninitialised pointer there).

use crate::log::Log;

/// `HTS_IDX_NOCOOR`, `HTS_IDX_START`, `HTS_IDX_REST`, `HTS_IDX_NONE`.
const NOCOOR: i32 = -2;
const START: i32 = -3;
const REST: i32 = -4;
const NONE: i32 = -5;

/// The `e_next` pointer of an entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Link {
    Null,
    /// Never written: C leaves the stack garbage of the loader there.
    Unset,
    To(usize),
}

/// A `cram_index` entry.
#[derive(Debug, Clone)]
pub struct Entry {
    pub refid: i32,
    pub start: i32,
    pub end: i32,
    pub slice: i32,
    pub len: i32,
    pub offset: i64,
    children: Vec<usize>,
    next: Link,
}

/// A loaded `.crai` (`fd->index`, `fd->index_sz` entries at the top).
#[derive(Debug, Clone, Default)]
pub struct CraiIndex {
    nodes: Vec<Entry>,
    top: Vec<usize>,
}

/// Why a load or a query stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CraiError {
    /// C's `goto fail` / NULL (any message logged).
    Fail,
    /// Ledger D4: C's behaviour is undefined here; the refusal is logged.
    Refused,
}

fn refuse(log: &mut Log<'_>, what: &str) -> CraiError {
    log.error(
        "cram_index_load",
        format!("{what} (htslib 1.25 has undefined behaviour here); refused"),
    );
    CraiError::Refused
}

/// `kget_int32` / `kget_int64`: `Ok(None)` where C returns -1 (no number at `pos`),
/// `Err` on an overflow (C's signed overflow, refused).
fn kget(k: &[u8], pos: &mut usize, max: i64) -> Result<Option<i64>, ()> {
    let mut p = *pos;
    while p < k.len() && (k[p] == b' ' || k[p] == b'\t') {
        p += 1;
    }
    let mut sign = 1i64;
    if p < k.len() && k[p] == b'-' {
        sign = -1;
        p += 1;
    }
    if p >= k.len() || !k[p].is_ascii_digit() {
        return Ok(None);
    }
    let mut val: i64 = 0;
    while p < k.len() && k[p].is_ascii_digit() {
        let d = i64::from(k[p] - b'0');
        val = val
            .checked_mul(10)
            .and_then(|v| v.checked_add(d))
            .filter(|&v| v <= max)
            .ok_or(())?;
        p += 1;
    }
    *pos = p;
    Ok(Some(sign * val))
}

impl CraiIndex {
    fn new_node(&mut self, e: Entry) -> usize {
        self.nodes.push(e);
        self.nodes.len() - 1
    }

    fn top_entry(refid: i32) -> Entry {
        Entry {
            refid,
            start: i32::MIN,
            end: i32::MAX,
            slice: 0,
            len: 0,
            offset: 0,
            children: Vec::new(),
            next: Link::Null,
        }
    }

    /// The parse of `cram_index_load` after the file is in memory (`kstr`); `nref` is
    /// `sam_hdr_nref(fd->header)`.
    pub fn parse(k: &[u8], nref: i32, log: &mut Log<'_>) -> Result<Self, CraiError> {
        let mut ix = CraiIndex::default();
        if k.is_empty() {
            return Err(CraiError::Fail);
        }
        let t0 = ix.new_node(Self::top_entry(-1));
        ix.top.push(t0);
        let mut stack: Vec<usize> = vec![t0];
        let mut idx = t0;
        let mut pos = 0usize;
        let i32max = i64::from(i32::MAX);
        while pos < k.len() {
            let mut num = |max: i64, log: &mut Log<'_>| -> Result<i64, CraiError> {
                match kget(k, &mut pos, max) {
                    Ok(Some(v)) => Ok(v),
                    Ok(None) => Err(CraiError::Fail),
                    Err(()) => Err(refuse(log, "Index number does not fit its integer type")),
                }
            };
            let refid = num(i32max, log)? as i32;
            let start = num(i32max, log)? as i32;
            let span = num(i32max, log)? as i32;
            let offset = num(i64::MAX, log)?;
            let slice = num(i32max, log)? as i32;
            let len = num(i32max, log)? as i32;
            // e.end += e.start-1
            let Some(end) = start.checked_sub(1).and_then(|s1| span.checked_add(s1)) else {
                return Err(refuse(log, "Index entry end does not fit an int"));
            };
            if refid < -1 || refid >= nref {
                log.error(
                    "cram_index_load",
                    format!("Malformed index file, refid {refid}"),
                );
                return Err(CraiError::Fail);
            }
            if refid != ix.nodes[idx].refid {
                // refid >= -1 here
                let want = (refid + 2) as usize;
                while ix.top.len() < want {
                    // the memset of the grown array: refid 0, start 0, end 0
                    let n = ix.new_node(Entry {
                        refid: 0,
                        start: 0,
                        end: 0,
                        slice: 0,
                        len: 0,
                        offset: 0,
                        children: Vec::new(),
                        next: Link::Null,
                    });
                    ix.top.push(n);
                }
                idx = ix.top[(refid + 1) as usize];
                if !ix.nodes[idx].children.is_empty() {
                    log.error("cram_index_load", "Index is not sorted");
                    return Err(CraiError::Fail);
                }
                let t = &mut ix.nodes[idx];
                t.refid = refid;
                t.start = i32::MIN;
                t.end = i32::MAX;
                stack.clear();
                stack.push(idx);
            }
            loop {
                let n = &ix.nodes[idx];
                let contains = start >= n.start && end <= n.end;
                if contains && !(n.start == 0 && n.refid == -1) {
                    break;
                }
                // the bottom of the stack (start INT_MIN, end INT_MAX) always contains
                stack.pop();
                idx = *stack.last().expect("the top entry contains every entry");
            }
            let e = ix.new_node(Entry {
                refid,
                start,
                end,
                slice,
                len,
                offset,
                children: Vec::new(),
                next: Link::Unset,
            });
            ix.nodes[idx].children.push(e);
            idx = e;
            stack.push(idx);
            while pos < k.len() && k[pos] != b'\n' {
                pos += 1;
            }
            pos += 1;
        }
        ix.link();
        Ok(ix)
    }

    /// `link_index`: every entry with a non-zero offset, depth first, joined by `e_next`.
    fn link(&mut self) {
        let mut last: Option<usize> = None;
        let mut todo: Vec<usize> = self.top.iter().rev().copied().collect();
        while let Some(e) = todo.pop() {
            if let Some(l) = last {
                self.nodes[l].next = Link::To(e);
            }
            if self.nodes[e].offset != 0 {
                last = Some(e);
            }
            todo.extend(self.nodes[e].children.iter().rev());
        }
        if let Some(l) = last {
            self.nodes[l].next = Link::Null;
        }
    }

    /// The entry `id`.
    pub fn entry(&self, id: usize) -> &Entry {
        &self.nodes[id]
    }

    /// `e->e_next`.
    pub fn next(&self, id: usize, log: &mut Log<'_>) -> Result<Option<usize>, CraiError> {
        match self.nodes[id].next {
            Link::Null => Ok(None),
            Link::To(n) => Ok(Some(n)),
            Link::Unset => {
                log.error(
                    "cram_index_query",
                    "Index entry with offset 0 has no link to the next entry (htslib 1.25 \
                     reads an uninitialised pointer here); refused",
                );
                Err(CraiError::Refused)
            }
        }
    }

    /// `cram_index_query(fd, refid, pos, from)`.
    pub fn query(
        &self,
        refid: i32,
        pos: i64,
        from: Option<usize>,
        log: &mut Log<'_>,
    ) -> Result<Option<usize>, CraiError> {
        if let Some(f) = from {
            let refid = if refid == NOCOOR { -1 } else { refid };
            return Ok(self.next(f, log)?.filter(|&n| {
                let e = &self.nodes[n];
                e.refid == refid && i64::from(e.start) <= pos
            }));
        }
        let (refid, pos) = match refid {
            NONE | REST => return Ok(None),
            -1 | NOCOOR => (-1, -1),
            START => {
                let mut min_idx = i64::MAX;
                let mut j: Option<usize> = None;
                for &t in &self.top {
                    if let Some(&c) = self.nodes[t].children.first()
                        && self.nodes[c].offset < min_idx
                    {
                        min_idx = self.nodes[c].offset;
                        j = Some(c);
                    }
                }
                return Ok(j);
            }
            _ => {
                if refid < NONE || i64::from(refid) + 1 >= self.top.len() as i64 {
                    return Ok(None);
                }
                (refid, pos)
            }
        };
        let fr = &self.nodes[self.top[(refid + 1) as usize]];
        if fr.children.is_empty() {
            return Ok(None);
        }
        let e = |k: i64| &self.nodes[fr.children[k as usize]];
        let nslice = fr.children.len() as i64;
        let (mut i, mut j) = (0i64, nslice - 1);
        let mut k = j / 2;
        while k != i {
            let ek = e(k);
            if ek.refid > refid {
                j = k;
            } else if ek.refid < refid {
                i = k;
            } else if i64::from(ek.start) >= pos {
                j = k;
            } else {
                i = k;
            }
            k = (j - i) / 2 + i;
        }
        if j >= 0 && i64::from(e(j).start) < pos && e(j).refid == refid {
            i = j;
        }
        while i > 0 && i64::from(e(i - 1).end) >= pos {
            i -= 1;
        }
        while i + 1 < nslice && (e(i).refid < refid || i64::from(e(i).end) < pos) {
            i += 1;
        }
        Ok(Some(fr.children[i as usize]))
    }

    /// `cram_index_last(fd, refid, NULL)`: the last entry of `refid`'s list, then every
    /// `e_next` after it (to the end of the whole list, as C walks it).
    pub fn last(&self, refid: i32, log: &mut Log<'_>) -> Result<Option<usize>, CraiError> {
        let r1 = i64::from(refid) + 1;
        if r1 < 0 || r1 >= self.top.len() as i64 {
            return Ok(None);
        }
        let fr = &self.nodes[self.top[r1 as usize]];
        let Some(&tail) = fr.children.last() else {
            return Ok(None);
        };
        let mut e = tail;
        while let Some(n) = self.next(e, log)? {
            e = n;
        }
        Ok(Some(e))
    }

    /// `cram_index_query_last(fd, refid, end)`.
    pub fn query_last(
        &self,
        refid: i32,
        end: i64,
        log: &mut Log<'_>,
    ) -> Result<Option<usize>, CraiError> {
        let mut e: Option<usize> = None;
        let mut prev_e;
        loop {
            prev_e = e;
            e = self.query(refid, end, prev_e, log)?;
            if e.is_none() {
                break;
            }
        }
        let Some(mut e) = prev_e else {
            return Ok(None);
        };
        loop {
            let prev = e;
            match self.next(prev, log)? {
                Some(n) if self.nodes[n].offset == self.nodes[prev].offset => e = n,
                _ => return Ok(Some(prev)),
            }
        }
    }

    /// The number of top-level lists (`fd->index_sz`).
    pub fn index_sz(&self) -> usize {
        self.top.len()
    }

    /// The top-level lists in the order the container walks take them: `fd->index[i + 1]`
    /// for every `i`, the last one (`i + 1 == index_sz`) mapped to `fd->index[0]` ("*" to
    /// the end).
    fn walk_order(&self) -> impl Iterator<Item = usize> + '_ {
        let n = self.top.len();
        (0..n).map(move |i| self.top[if i + 1 == n { 0 } else { i + 1 }])
    }

    /// `cram_num_containers_between_` (cram_index.c:860).
    fn between_(
        &self,
        e: usize,
        last_pos: &mut i64,
        nct: i64,
        span: (i64, i64),
        first: &mut i64,
        last: &mut i64,
    ) -> i64 {
        let (cstart, cend) = span;
        let mut nc = 0;
        let off = self.nodes[e].offset;
        if off != 0 {
            if off != *last_pos {
                if off >= cstart && (cend == 0 || off <= cend) {
                    if *first < 0 {
                        *first = nct;
                    }
                    *last = nct;
                }
                nc += 1;
            }
            *last_pos = off;
        }
        for &k in &self.nodes[e].children {
            nc += self.between_(k, last_pos, nc + nct, span, first, last);
        }
        nc
    }

    /// `cram_num_containers_between(fd, cstart, cend, &first, &last)`: (the number of
    /// containers, `last - first + 1`; first; last), the container numbers counted from 0,
    /// -1 when none.
    pub fn num_containers_between(&self, cstart: i64, cend: i64) -> (i64, i64, i64) {
        let mut nc = 0;
        let mut last_pos = -99;
        let (mut first, mut last) = (-1, -1);
        for j in self.walk_order() {
            nc += self.between_(j, &mut last_pos, nc, (cstart, cend), &mut first, &mut last);
        }
        (last - first + 1, first, last)
    }

    /// `cram_num_containers(fd)`.
    pub fn num_containers(&self) -> i64 {
        self.num_containers_between(0, 0).0
    }

    /// `cram_container_num2offset_` / `cram_container_offset2num_` (cram_index.c:931,
    /// :974): the first entry whose distinct-offset count reaches `num` (`Num`) or whose
    /// offset is at least `pos` (`Pos`).
    fn find_(&self, e: usize, want: Find, last_pos: &mut i64, nc: &mut i32) -> Option<usize> {
        let off = self.nodes[e].offset;
        if off != 0 {
            if off != *last_pos {
                let hit = match want {
                    Find::Num(num) => i64::from(*nc) == num,
                    Find::Pos(pos) => off >= pos,
                };
                if hit {
                    return Some(e);
                }
                // int nc: C's counter is an int (wraps past 2^31 containers: not met)
                *nc = nc.wrapping_add(1);
            }
            *last_pos = off;
        }
        self.nodes[e]
            .children
            .iter()
            .find_map(|&k| self.find_(k, want, last_pos, nc))
    }

    fn find(&self, want: Find) -> Option<(usize, i32)> {
        let mut nc = 0;
        let mut last_pos = -9;
        for j in self.walk_order() {
            if self.nodes[j].children.is_empty() {
                continue;
            }
            if let Some(e) = self.find_(j, want, &mut last_pos, &mut nc) {
                return Some((e, nc));
            }
        }
        None
    }

    /// `cram_container_num2offset(fd, num)`: the offset of container `num`, -1 when there
    /// is none.
    pub fn container_num2offset(&self, num: i64) -> i64 {
        self.find(Find::Num(num))
            .map_or(-1, |(e, _)| self.nodes[e].offset)
    }

    /// `cram_container_offset2num(fd, pos)`: the number of the first container at an
    /// offset `>= pos`, -1 when there is none.
    pub fn container_offset2num(&self, pos: i64) -> i64 {
        self.find(Find::Pos(pos))
            .map_or(-1, |(_, nc)| i64::from(nc))
    }
}

/// What [`CraiIndex::find`] looks for.
#[derive(Clone, Copy)]
enum Find {
    Num(i64),
    Pos(i64),
}

#[cfg(test)]
mod tests {
    use super::*;

    fn load(text: &str, nref: i32) -> (Result<CraiIndex, CraiError>, String) {
        let mut e = Vec::new();
        let r = CraiIndex::parse(text.as_bytes(), nref, &mut Log::new(&mut e));
        (r, String::from_utf8_lossy(&e).into_owned())
    }

    /// Lines nest by containment, refids switch lists, and the linked list follows the
    /// depth-first order without the offset-0 top entries.
    #[test]
    fn entries_nest_and_link_in_order() {
        let t = "0\t1\t100\t500\t10\t50\n0\t20\t10\t600\t10\t50\n0\t150\t100\t700\t10\t50\n\
                 1\t1\t50\t800\t10\t50\n-1\t0\t0\t900\t10\t50\n";
        let (r, e) = load(t, 2);
        assert_eq!(e, "");
        let ix = r.expect("index");
        assert_eq!(ix.index_sz(), 3);
        let mut log_buf = Vec::new();
        let mut log = Log::new(&mut log_buf);
        // ref 0 at 30: the first entry (1-100), whose child 20-29 follows it in the list
        let q = ix.query(0, 30, None, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(q).offset, 500);
        let n = ix.next(q, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(n).offset, 600);
        // query_last at 200 on ref 0: the 150-249 entry, end of its run of offsets
        let l = ix.query_last(0, 200, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(l).offset, 700);
        // cram_index_last walks to the end of the whole list, which link_index threads
        // from fd->index[0] (refid -1, offset 900) up: the last entry of ref 1
        let l = ix.last(0, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(l).offset, 800);
        let l = ix.last(-1, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(l).offset, 800);
        // START: the smallest first offset of any list
        let s = ix.query(START, 0, None, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(s).offset, 500);
        // NOCOOR: the refid -1 list
        let s = ix.query(NOCOOR, 0, None, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(s).offset, 900);
        // a refid past the index: none
        assert_eq!(ix.query(5, 1, None, &mut log).unwrap(), None);
    }

    #[test]
    fn malformed_unsorted_short_and_overflowing_lines() {
        let (r, e) = load("3\t1\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "[E::cram_index_load] Malformed index file, refid 3\n");
        let (r, e) = load("0\t1\t1\t1\t1\t1\n1\t1\t1\t1\t1\t1\n0\t5\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "[E::cram_index_load] Index is not sorted\n");
        // five numbers: the sixth read meets the newline, no message
        let (r, e) = load("0\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "");
        let (r, e) = load("", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "");
        let (r, e) = load("0\t2147483648\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Refused);
        assert!(e.ends_with("; refused\n"), "{e}");
        let (r, _) = load("0\t2147483647\t2\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Refused);
        // 2147483647 itself fits
        let (r, _) = load("0\t2147483647\t1\t1\t1\t1\n", 2);
        assert!(r.is_ok());
    }

    /// The bounds of `cram_index_load` and `cram_index_query` (cram_index.c:270, 303,
    /// 469, 484), each case worked by hand through the C: the refid limits; an entry with the
    /// same start as the open one nests in it (`e.start >= idx->start`); the search after the
    /// binary search steps back over an entry that ends at `pos` (`e[i-1].end >= pos`); and on
    /// a list out of start order (a damaged `.crai`, starts are not checked) the binary search
    /// moves left on an entry that starts at `pos` (`e[k].start >= pos`).
    #[test]
    fn load_and_query_bounds_follow_the_c() {
        let mut log_buf = Vec::new();
        let mut log = Log::new(&mut log_buf);
        let mut at = |t: &str, pos: i64| {
            let (r, e) = load(t, 1);
            assert_eq!(e, "", "{t}");
            let ix = r.expect("index");
            let q = ix.query(0, pos, None, &mut log).unwrap().unwrap();
            ix.entry(q).offset
        };
        // refid nref and -2 are malformed, nref - 1 and -1 are not
        let (r, e) = load("2\t1\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "[E::cram_index_load] Malformed index file, refid 2\n");
        let (r, e) = load("-2\t1\t1\t1\t1\t1\n", 2);
        assert_eq!(r.unwrap_err(), CraiError::Fail);
        assert_eq!(e, "[E::cram_index_load] Malformed index file, refid -2\n");
        let (r, e) = load("1\t1\t1\t1\t1\t1\n", 2);
        assert!(r.is_ok());
        assert_eq!(e, "");
        let (r, e) = load("-1\t0\t0\t1\t1\t1\n", 2);
        assert!(r.is_ok());
        assert_eq!(e, "");
        // 1-1 then 1-1: the second nests in the first, so the list holds one entry, which a
        // query past its end still returns (a sibling would be returned instead)
        assert_eq!(at("0\t1\t1\t100\t1\t1\n0\t1\t1\t200\t1\t1\n", 2), 100);
        // 1-2 then 1-7 (siblings): at 2 the search lands on 1-7 and steps back to 1-2,
        // which ends at 2
        assert_eq!(at("0\t1\t2\t100\t1\t1\n0\t1\t7\t200\t1\t1\n", 2), 100);
        // siblings 5-8, 1-1, 2-8, 1-4: at 2 the binary search moves left on 2-8 (it starts
        // at 2), stops on 1-1 and steps back to 5-8
        assert_eq!(
            at(
                "0\t5\t4\t100\t1\t1\n0\t1\t1\t200\t1\t1\n0\t2\t7\t300\t1\t1\n0\t1\t4\t400\t1\t1\n",
                2
            ),
            100
        );
    }

    /// An entry with offset 0 is left out of the list; following its own link is refused.
    #[test]
    fn offset_zero_entries_are_skipped_and_their_link_refused() {
        let (r, _) = load("0\t1\t10\t0\t1\t1\n0\t20\t10\t700\t1\t1\n", 1);
        let ix = r.unwrap();
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let q = ix.query(0, 1, None, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(q).offset, 0);
        assert_eq!(ix.next(q, &mut log), Err(CraiError::Refused));
        let q = ix.query(0, 25, None, &mut log).unwrap().unwrap();
        assert_eq!(ix.entry(q).offset, 700);
        assert_eq!(ix.next(q, &mut log), Ok(None));
    }
}
