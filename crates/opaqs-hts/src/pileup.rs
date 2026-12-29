//! The pileup engine of htslib's `sam.c` (`bam_plp_*`, `bam_mplp_*`), ported literally.
//!
//! * The memory pool (`mempool_t`) is an arena of nodes with a LIFO free list, as C's
//!   `mp_alloc` / `mp_free`: a reused node keeps the record and the start it held before,
//!   which is observable through the sentinel tail node (`bam_plp64_next` compares
//!   `iter->head->b.core.tid` also when the list is empty).
//! * `iter->func` / `iter->data` and the constructor / destructor callbacks are the trait
//!   [`PlpSource`]; shared state that C reaches through global pointers (a reference cache,
//!   a statistics array) travels as the `ctx` argument.
//! * A pileup entry ([`Pileup1`], `bam_pileup1_t`) names its record by node index; the record
//!   and the client data (`cd`) are read through [`Plp::rec`] / [`Plp::cd_mut`].
//! * Overlap removal (`bam_plp_init_overlaps`, `tweak_overlap_quality`) works on the qualities
//!   inside the record. Where C reads or writes a byte outside the record's data (a CIGAR
//!   that runs past SEQ), the port stops with an error (ledger D4): C's result there is
//!   whatever memory follows the record.
use crate::khash::{NameMap, wang_hash, x31_hash_string};
use crate::log::Log;
use crate::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FREVERSE, BAM_FUNMAP, Bam1,
    cigar_len, cigar_type,
};

/// `HTS_POS_MAX`.
pub const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

const NIL: usize = usize::MAX;

const MEX: i32 = (1 << BAM_CMATCH) | (1 << BAM_CEQUAL) | (1 << BAM_CDIFF);
const MEXDN: i32 = MEX | (1 << BAM_CDEL) | (1 << BAM_CREF_SKIP);
const IS: i32 = (1 << BAM_CINS) | (1 << BAM_CSOFT_CLIP);

/// `cstate_t`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct CState {
    k: i32,
    x: i64,
    y: i64,
    end: i64,
}

/// `g_cstate_null`.
const CSTATE_NULL: CState = CState {
    k: -1,
    x: 0,
    y: 0,
    end: 0,
};

/// `lbnode_t`: the record, its CIGAR state and the client data. What the walk over the list
/// needs at every position is in [`Hot`], under the same index.
struct Node<C> {
    b: Bam1,
    s: CState,
    cd: C,
}

/// The part of a node that every position reads (`beg`, `end`, `next` of `lbnode_t`, the
/// record's `tid`), and the answer of [`resolve_cigar2`] for the rest of a match: at a later
/// position below `run_end` only `qpos` changes, and it is the position plus `q0`. Kept apart
/// from the records, so that a deep pileup walks over a small array.
#[derive(Clone, Copy, Default)]
#[repr(align(64))]
struct Hot {
    beg: i64,
    end: i64,
    run_end: i64,
    q0: i64,
    next: usize,
    tid: i32,
    k: i32,
    /// Where QUAL starts in the record's data, and `l_qseq`.
    quals: u32,
    l_qseq: i32,
    /// The read lies on the reverse strand.
    rev: bool,
}

/// `bam_pileup1_t`: one read at the pileup position. `node` names the record
/// ([`Plp::rec`]); `level` and `aux` are not set by the engine (C leaves them as they were).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Pileup1 {
    pub node: usize,
    pub qpos: i32,
    pub indel: i32,
    pub level: i32,
    pub is_del: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub is_refskip: bool,
    pub cigar_ind: i32,
}

/// What `bam_plp_init(func, data)` and the constructor / destructor callbacks are given.
pub trait PlpSource {
    /// State shared with the caller and the other sources of an [`Mplp`].
    type Ctx;
    /// `bam_pileup_cd`: client data of one record in the pileup.
    type Cd: Default;
    /// `func(data, b)`: the next record (>= 0), -1 at the end, < -1 on error.
    fn read(&mut self, ctx: &mut Self::Ctx, b: &mut Bam1, log: &mut Log<'_>) -> i32;
    /// The constructor (`bam_plp_constructor`), called when a record enters the buffer;
    /// `cd` is the node's data, reset to its default first. < 0 is an error.
    fn construct(&mut self, _ctx: &mut Self::Ctx, _b: &Bam1, _cd: &mut Self::Cd) -> i32 {
        0
    }
    /// The destructor (`bam_plp_destructor`), called when a record leaves the buffer.
    fn destruct(&mut self, _ctx: &mut Self::Ctx, _b: &Bam1, _cd: &mut Self::Cd) -> i32 {
        0
    }
}

/// `struct bam_plp_s`.
pub struct Plp<R: PlpSource> {
    nodes: Vec<Node<R::Cd>>,
    /// The small part of `nodes[i]`.
    hot: Vec<Hot>,
    /// `mp->buf[0..mp->n]`: freed nodes, reused last-in first-out.
    free: Vec<usize>,
    /// `mp->cnt`: nodes handed out (the tail sentinel included).
    cnt: i32,
    head: usize,
    tail: usize,
    tid: i32,
    max_tid: i32,
    pos: i64,
    max_pos: i64,
    is_eof: bool,
    /// `iter->error`.
    pub error: i32,
    maxcnt: i32,
    id: u64,
    pl: Vec<Pileup1>,
    /// `iter->b` of the auto interface.
    b: Bam1,
    /// `iter->data`.
    pub src: R,
    /// `iter->overlaps`: qname -> node of the read that waits for its mate.
    overlaps: Option<NameMap<usize>>,
}

/// One position from [`Plp::next`] / [`Plp::auto`]: `n` reads (`*_n_plp`; -1 on error),
/// `has` = the returned pointer is not NULL.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlpPos {
    pub has: bool,
    pub tid: i32,
    pub pos: i64,
    pub n: i32,
}

impl<R: PlpSource> Plp<R> {
    /// `bam_plp_init(func, data)` (with `func` set).
    pub fn new(src: R) -> Self {
        let mut p = Self {
            nodes: Vec::new(),
            hot: Vec::new(),
            free: Vec::new(),
            cnt: 0,
            head: NIL,
            tail: NIL,
            tid: 0,
            max_tid: -1,
            pos: 0,
            max_pos: -1,
            is_eof: false,
            error: 0,
            maxcnt: 8000,
            id: 0,
            pl: Vec::new(),
            b: Bam1::default(),
            src,
            overlaps: None,
        };
        let n = p.mp_alloc();
        p.head = n;
        p.tail = n;
        p
    }

    /// `bam_plp_init_overlaps`.
    pub fn init_overlaps(&mut self) {
        self.overlaps = Some(NameMap::default());
    }

    /// `bam_plp_set_maxcnt`.
    pub fn set_maxcnt(&mut self, maxcnt: i32) {
        self.maxcnt = maxcnt;
    }

    /// The pileup buffer (`iter->plp`): its first `n` entries (the count [`Plp::auto`]
    /// returned) are those of the last position; the rest are left from earlier ones.
    pub fn entries(&self) -> &[Pileup1] {
        &self.pl
    }

    /// The record of a pileup entry (`p->b`).
    pub fn rec(&self, node: usize) -> &Bam1 {
        &self.nodes[node].b
    }

    /// `bam_get_qual(p->b)[p->qpos]` of an entry; `None` when `qpos` is not below `l_qseq`.
    #[inline]
    pub fn qual(&self, e: &Pileup1) -> Option<u8> {
        let h = &self.hot[e.node];
        if e.qpos >= h.l_qseq {
            return None;
        }
        Some(self.nodes[e.node].b.data[h.quals as usize + e.qpos as usize])
    }

    /// The base of an entry that has one: its quality, its BAM code and whether the read lies
    /// on the reverse strand; 0 and 15 (`N`) when `qpos` is not below `l_qseq`.
    #[inline]
    pub fn base(&self, e: &Pileup1) -> (u8, u8, bool) {
        let h = &self.hot[e.node];
        if e.qpos >= h.l_qseq {
            return (0, 15, h.rev);
        }
        let data = &self.nodes[e.node].b.data;
        let (quals, i) = (h.quals as usize, e.qpos as usize);
        // SEQ ends where QUAL starts
        let seq = quals - ((h.l_qseq as usize + 1) >> 1);
        let code = (data[seq + (i >> 1)] >> ((!i & 1) << 2)) & 0xf;
        (data[quals + i], code, h.rev)
    }

    /// The record and the client data of a pileup entry (`p->b`, `p->cd`).
    pub fn rec_cd_mut(&mut self, node: usize) -> (&Bam1, &mut R::Cd) {
        let n = &mut self.nodes[node];
        (&n.b, &mut n.cd)
    }

    /// The source and the client data of a node, for callers that need both.
    pub fn src_and_node(&mut self, node: usize) -> (&mut R, &Bam1, &mut R::Cd) {
        let n = &mut self.nodes[node];
        (&mut self.src, &n.b, &mut n.cd)
    }

    fn mp_alloc(&mut self) -> usize {
        self.cnt += 1;
        if let Some(i) = self.free.pop() {
            i
        } else {
            self.nodes.push(Node {
                b: Bam1::default(),
                s: CState::default(),
                cd: R::Cd::default(),
            });
            self.hot.push(Hot {
                next: NIL,
                ..Hot::default()
            });
            self.nodes.len() - 1
        }
    }

    fn mp_free(&mut self, p: usize) {
        self.cnt -= 1;
        self.hot[p].next = NIL;
        self.free.push(p);
    }

    /// `overlap_remove(iter, b)`; `None` removes every entry.
    fn overlap_remove(&mut self, b: Option<&Bam1>) {
        let Some(ov) = self.overlaps.as_mut() else {
            return;
        };
        match b {
            Some(b) => {
                if b.core.flag & BAM_FUNMAP != 0 || b.core.flag & BAM_FPROPER_PAIR == 0 {
                    return;
                }
                ov.remove(b.qname());
            }
            None => ov.clear(),
        }
    }

    /// `overlap_push(iter, node)`: 0, or -1 on failure.
    fn overlap_push(&mut self, node: usize, log: &mut Log<'_>) -> i32 {
        if self.overlaps.is_none() {
            return 0;
        }
        let (flag, tid, mtid, isize, l_qseq, mpos, pos, end) = {
            let n = &self.nodes[node];
            let c = &n.b.core;
            (
                c.flag,
                c.tid,
                c.mtid,
                c.isize,
                c.l_qseq,
                c.mpos,
                c.pos,
                self.hot[node].end,
            )
        };
        // mapped mates and paired reads only
        if flag & BAM_FMUNMAP != 0 || flag & BAM_FPROPER_PAIR == 0 {
            return 0;
        }
        // no overlap possible, unless some wild cigar
        // llabs(INT64_MIN) is INT64_MIN on x86-64; 2*l_qseq is an int product
        if (mtid >= 0 && tid != mtid)
            || (isize.wrapping_abs() >= i64::from(l_qseq.wrapping_mul(2)) && mpos >= end)
        {
            return 0;
        }
        let name = self.nodes[node].b.qname().to_vec();
        let found = self.overlaps.as_ref().and_then(|ov| ov.get(&name).copied());
        match found {
            None => {
                // only add reads where the mate is still to arrive
                if (mpos >= pos || (flag & BAM_FPAIRED != 0 && mpos == -1))
                    && let Some(ov) = self.overlaps.as_mut()
                {
                    ov.insert(name, node);
                }
                0
            }
            Some(a) => {
                // a and node are different nodes: node is the tail, a is in the list
                let mut bb = std::mem::take(&mut self.nodes[node].b);
                let err = tweak_overlap_quality(&mut self.nodes[a].b, &mut bb, log);
                self.nodes[node].b = bb;
                if let Some(ov) = self.overlaps.as_mut() {
                    ov.remove(&name);
                }
                err
            }
        }
    }

    /// `bam_plp64_next`.
    pub fn next(&mut self, ctx: &mut R::Ctx, log: &mut Log<'_>) -> PlpPos {
        let mut out = PlpPos {
            has: false,
            tid: 0,
            pos: 0,
            n: 0,
        };
        if self.error != 0 {
            out.n = -1;
            return out;
        }
        if self.is_eof && self.head == self.tail {
            return out;
        }
        while self.is_eof
            || self.max_tid > self.tid
            || (self.max_tid == self.tid && self.max_pos > self.pos)
        {
            let mut n_plp = 0usize;
            // write iter->plp at iter->pos
            let mut prev = NIL;
            let mut cur = self.head;
            let (tid, pos, tail) = (self.tid, self.pos, self.tail);
            while cur != tail {
                let h = &self.hot[cur];
                let next = h.next;
                if pos < h.run_end && h.tid == tid {
                    // inside a match: the rest of resolve_cigar2 is known already. (Neither
                    // the first position of the read, which it has answered, nor the last,
                    // which is the last of its operation.)
                    if n_plp == self.pl.len() {
                        self.pl.push(Pileup1::default());
                    }
                    let e = &mut self.pl[n_plp];
                    *e = Pileup1 {
                        node: cur,
                        qpos: (pos + h.q0) as i32,
                        indel: 0,
                        level: e.level,
                        is_del: false,
                        is_head: false,
                        is_tail: false,
                        is_refskip: false,
                        cigar_ind: h.k,
                    };
                    n_plp += 1;
                    prev = cur;
                    cur = next;
                    continue;
                }
                let h = *h;
                if h.tid < self.tid || (h.tid == self.tid && h.end <= self.pos) {
                    // then remove
                    let b = std::mem::take(&mut self.nodes[cur].b);
                    self.overlap_remove(Some(&b));
                    let mut cd = std::mem::take(&mut self.nodes[cur].cd);
                    self.src.destruct(ctx, &b, &mut cd);
                    self.nodes[cur].cd = cd;
                    self.nodes[cur].b = b;
                    if prev == NIL {
                        self.head = next;
                    } else {
                        self.hot[prev].next = next;
                    }
                    self.mp_free(cur);
                } else {
                    if h.tid == self.tid && h.beg <= self.pos {
                        // here: p->end > pos; then add to pileup
                        if n_plp == self.pl.len() {
                            self.pl.push(Pileup1::default());
                        }
                        let e = &mut self.pl[n_plp];
                        e.node = cur;
                        let node = &mut self.nodes[cur];
                        if resolve_cigar2(e, &node.b, pos, &mut node.s) {
                            let h = &mut self.hot[cur];
                            (h.run_end, h.q0, h.k) = match_run(&node.b, &node.s);
                            n_plp += 1;
                        } else {
                            log.error("bam_plp64_next", "Excessive element size in CIGAR");
                            self.error = 1;
                            out.n = -1;
                            return out;
                        }
                    }
                    prev = cur;
                }
                cur = next;
            }
            out.n = n_plp as i32;
            out.tid = self.tid;
            out.pos = self.pos;
            // update iter->tid and iter->pos
            let head_tid = self.hot[self.head].tid;
            if self.head != self.tail && self.tid > head_tid {
                log.error("bam_plp64_next", "Unsorted input. Pileup aborts");
                self.error = 1;
                out.n = -1;
                return out;
            }
            let head_beg = self.hot[self.head].beg;
            if self.tid < head_tid {
                // come to a new reference sequence
                self.tid = head_tid;
                self.pos = head_beg;
            } else if self.pos < head_beg {
                // here: tid == head->b.core.tid
                self.pos = head_beg;
            } else {
                self.pos += 1;
            }
            if n_plp > 0 {
                out.has = true;
                return out;
            }
            if self.is_eof && self.head == self.tail {
                break;
            }
        }
        out.has = false;
        out
    }

    /// `bam_plp_push(iter, b)`; `None` = end of input.
    pub fn push(&mut self, ctx: &mut R::Ctx, b: Option<&Bam1>, log: &mut Log<'_>) -> i32 {
        if self.error != 0 {
            return -1;
        }
        let Some(b) = b else {
            self.is_eof = true;
            return 0;
        };
        let mut own = std::mem::take(&mut self.b);
        own.clone_from(b);
        let r = self.push_own(ctx, &mut own, log);
        self.b = own;
        r
    }

    /// [`Plp::push`] of a record that the caller does not need any more: it gets another one
    /// (of no meaning) back when the pileup keeps it.
    fn push_own(&mut self, ctx: &mut R::Ctx, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        if self.error != 0 {
            return -1;
        }
        if b.core.tid < 0 {
            self.overlap_remove(Some(b));
            return 0;
        }
        // skip only unmapped reads here, any additional filtering must be done in func
        if b.core.flag & BAM_FUNMAP != 0 {
            self.overlap_remove(Some(b));
            return 0;
        }
        if self.tid == b.core.tid && self.pos == b.core.pos && self.cnt > self.maxcnt {
            self.overlap_remove(Some(b));
            return 0;
        }
        let t = self.tail;
        self.id += 1;
        let (tid, beg) = (b.core.tid, b.core.pos);
        // raw rlen rather than bam_endpos(), which adjusts rlen=0 to rlen=1
        let end = beg.wrapping_add(cigar_len(b.cigar_ops(), 2));
        self.hot[t] = Hot {
            beg,
            end,
            run_end: i64::MIN,
            q0: 0,
            next: self.hot[t].next,
            tid,
            k: 0,
            quals: b.qual_offset() as u32,
            l_qseq: b.core.l_qseq,
            rev: b.core.flag & BAM_FREVERSE != 0,
        };
        // C copies the record; its owner reads the next one over it, so the two change places
        std::mem::swap(&mut self.nodes[t].b, b);
        self.nodes[t].s = CSTATE_NULL;
        self.nodes[t].s.end = end.wrapping_sub(1);
        if tid < self.max_tid {
            log.error(
                "bam_plp_push",
                "The input is not sorted (chromosomes out of order)",
            );
            self.error = 1;
            return -1;
        }
        if tid == self.max_tid && beg < self.max_pos {
            log.error(
                "bam_plp_push",
                "The input is not sorted (reads out of order)",
            );
            self.error = 1;
            return -1;
        }
        self.max_tid = tid;
        self.max_pos = beg;
        if end > self.pos || tid > self.tid {
            let next = self.mp_alloc();
            // the constructor fills fresh client data (C: it overwrites `cd` in full)
            let bt = std::mem::take(&mut self.nodes[t].b);
            let mut cd = R::Cd::default();
            let r = self.src.construct(ctx, &bt, &mut cd);
            self.nodes[t].b = bt;
            self.nodes[t].cd = cd;
            if r < 0 {
                self.mp_free(next);
                self.error = 1;
                return -1;
            }
            if self.overlap_push(t, log) < 0 {
                self.mp_free(next);
                self.error = 1;
                return -1;
            }
            self.hot[t].next = next;
            self.tail = next;
        }
        0
    }

    /// `bam_plp64_auto`.
    pub fn auto(&mut self, ctx: &mut R::Ctx, log: &mut Log<'_>) -> PlpPos {
        let none = |n: i32| PlpPos {
            has: false,
            tid: 0,
            pos: 0,
            n,
        };
        if self.error != 0 {
            return none(-1);
        }
        let r = self.next(ctx, log);
        if r.has {
            return r;
        }
        // no pileup line can be obtained (*_n_plp = 0, also after an error); read alignments
        if self.is_eof {
            return none(0);
        }
        let ret = loop {
            let mut b = std::mem::take(&mut self.b);
            let ret = self.src.read(ctx, &mut b, log);
            if ret < 0 {
                self.b = b;
                break ret;
            }
            let pr = self.push_own(ctx, &mut b, log);
            self.b = b;
            if pr < 0 {
                return none(-1);
            }
            let r = self.next(ctx, log);
            if r.has {
                return r;
            }
            // otherwise no pileup line can be returned; read the next alignment
        };
        if ret < -1 {
            self.error = ret;
            return none(-1);
        }
        if self.push(ctx, None, log) < 0 {
            return none(-1);
        }
        let r = self.next(ctx, log);
        if r.has {
            return r;
        }
        PlpPos { has: false, ..r }
    }

    /// `bam_plp_reset`.
    pub fn reset(&mut self) {
        self.overlap_remove(None);
        self.max_tid = -1;
        self.max_pos = -1;
        self.tid = 0;
        self.pos = 0;
        self.is_eof = false;
        while self.head != self.tail {
            let p = self.head;
            self.head = self.hot[p].next;
            self.mp_free(p);
        }
    }

    /// `bam_plp_destroy`: the destructor for every record still buffered.
    pub fn destroy(mut self, ctx: &mut R::Ctx) -> R {
        let mut p = self.head;
        while p != NIL {
            let pnext = self.hot[p].next;
            if p != self.tail {
                let b = std::mem::take(&mut self.nodes[p].b);
                let mut cd = std::mem::take(&mut self.nodes[p].cd);
                self.src.destruct(ctx, &b, &mut cd);
            }
            p = pnext;
        }
        self.src
    }

    /// `bam_plp_auto` (32-bit positions): as [`Plp::auto`]; a position at or beyond
    /// `INT_MAX` is an error ("Position ... too large") that also stops the iterator.
    pub fn auto32(&mut self, ctx: &mut R::Ctx, log: &mut Log<'_>) -> PlpPos {
        let r = self.auto(ctx, log);
        if r.pos < i64::from(i32::MAX) {
            return r;
        }
        log.error("bam_plp_auto", format!("Position {} too large", r.pos));
        self.error = 1;
        PlpPos {
            has: false,
            tid: r.tid,
            pos: i64::from(i32::MAX),
            n: -1,
        }
    }
}

/// How far the state [`resolve_cigar2`] has just left answers by itself: `(end, q0, k)`. The
/// later positions below `end` lie in the same M, = or X operation, before its last base
/// (which looks at the next operation), and `qpos` is the position plus `q0` there. `end` is
/// `i64::MIN` when there are none.
fn match_run(b: &Bam1, s: &CState) -> (i64, i64, i32) {
    let c = if s.k >= 0 && s.k < b.core.n_cigar as i32 {
        b.cigar_op(s.k as usize)
    } else {
        0
    };
    if c == 0 || MEX & (1 << (c & 0xf)) == 0 {
        return (i64::MIN, 0, s.k);
    }
    (s.x + i64::from(c >> 4) - 1, s.y - s.x, s.k)
}

/// `resolve_cigar2(p, pos, s)`: false on an overflow ("Excessive element size in CIGAR").
fn resolve_cigar2(p: &mut Pileup1, b: &Bam1, pos: i64, s: &mut CState) -> bool {
    let c = &b.core;
    let n_cigar = c.n_cigar as i32;
    // C asserts that k stays inside the CIGAR (it does for every read in the pileup: it
    // consumes the reference at pos); an index outside reads as a 0M here, never as memory
    let cig = |k: i32| {
        if k >= 0 && k < n_cigar {
            b.cigar_op(k as usize)
        } else {
            0
        }
    };
    let cop = |x: u32| (x & 0xf) as i32;
    let cln = |x: u32| i64::from(x >> 4);
    let mut indel: i64;
    // determine the current CIGAR operation
    if s.k == -1 {
        // never processed
        p.qpos = 0;
        if n_cigar == 1 && MEX & (1 << cop(cig(0))) != 0 {
            // just one M/=/X operation, save a loop
            s.k = 0;
            s.x = c.pos;
            s.y = 0;
        } else {
            // find the first reference base (match, mismatch or deletion)
            let mut k = 0;
            s.x = c.pos;
            s.y = 0;
            while k < n_cigar {
                let op = cop(cig(k)) as u32;
                if cigar_type(op) & 2 != 0 {
                    break;
                } else if cigar_type(op) & 1 != 0 {
                    s.y += cln(cig(k));
                }
                k += 1;
            }
            // assert(k < c->n_cigar): a read in the pileup consumes the reference
            s.k = k;
        }
    } else {
        // the read has been processed before
        let l = cln(cig(s.k));
        if pos - s.x >= l {
            // jump to the next operation
            if MEX & (1 << cop(cig(s.k))) != 0 {
                s.y += l;
            }
            s.x += l;
            if MEXDN & (1 << cop(cig(s.k + 1))) != 0 {
                // next op consumes ref
                s.k += 1;
            } else {
                // find the next M/D/N/=/X
                let mut k = s.k + 1;
                while k < n_cigar {
                    let op = cop(cig(k));
                    if MEXDN & (1 << op) != 0 {
                        break;
                    } else if IS & (1 << op) != 0 {
                        s.y += cln(cig(k));
                    }
                    k += 1;
                }
                s.k = k;
            }
        }
    }
    // collect pileup information
    {
        let op = cop(cig(s.k));
        let l = cln(cig(s.k));
        p.is_del = false;
        p.is_refskip = false;
        indel = 0;
        // peek the next operation
        if s.x + l - 1 == pos && s.k + 1 < n_cigar {
            let op_next = cop(cig(s.k + 1));
            let l_next = cln(cig(s.k + 1));
            if op_next == BAM_CDEL as i32 && op != BAM_CDEL as i32 {
                // at start of a new deletion, merge e.g. 1D2D to 3D
                indel = -l_next;
                let mut k = s.k + 2;
                while k < n_cigar {
                    let op2 = cop(cig(k));
                    if op2 == BAM_CDEL as i32 {
                        indel -= cln(cig(k));
                    } else {
                        break;
                    }
                    k += 1;
                }
            } else if op_next == BAM_CINS as i32 {
                indel = l_next;
                let mut k = s.k + 2;
                while k < n_cigar {
                    let op2 = cop(cig(k));
                    if op2 == BAM_CINS as i32 {
                        indel += cln(cig(k));
                    } else if op2 != BAM_CPAD as i32 {
                        break;
                    }
                    k += 1;
                }
            } else if op_next == BAM_CPAD as i32 && s.k + 2 < n_cigar {
                let mut k = s.k + 2;
                while k < n_cigar {
                    let op2 = cop(cig(k));
                    if op2 == BAM_CINS as i32 {
                        indel += cln(cig(k));
                    } else if cigar_type(op2 as u32) & 2 != 0 {
                        // consumes ref
                        break;
                    }
                    k += 1;
                }
            }
        }
        if MEX & (1 << op) != 0 {
            p.qpos = (s.y + (pos - s.x)) as i32;
        } else if op == BAM_CDEL as i32 || op == BAM_CREF_SKIP as i32 {
            p.is_del = true;
            p.qpos = s.y as i32;
            p.is_refskip = op == BAM_CREF_SKIP as i32;
        }
        p.is_head = pos == c.pos;
        p.is_tail = pos == s.end;
    }
    p.cigar_ind = s.k;
    // check for overflows and write the 64-bit values back to their 32-bit locations
    let mut ret = true;
    if s.y > i64::from(i32::MAX) {
        ret = false;
    }
    if let Ok(v) = i32::try_from(indel) {
        p.indel = v;
    } else {
        ret = false;
    }
    ret
}

/// `cigar_iref2iseq_set`: `BAM_CMATCH`, -1 when not covered, -2 on error (logged).
fn cigar_iref2iseq_set(
    cig: &[u32],
    ci: &mut usize,
    icig: &mut i64,
    iseq: &mut i64,
    iref: &mut i64,
    log: &mut Log<'_>,
) -> i32 {
    let mut pos = *iref;
    if pos < 0 {
        return -1;
    }
    *icig = 0;
    *iseq = 0;
    *iref = 0;
    while *ci < cig.len() {
        let c = (cig[*ci] & 0xf) as i32;
        let ncig = i64::from((cig[*ci] >> 4) as i32);
        if c == BAM_CSOFT_CLIP as i32 {
            *ci += 1;
            *iseq += ncig;
            *icig = 0;
            continue;
        }
        if c == BAM_CHARD_CLIP as i32 || c == BAM_CPAD as i32 {
            *ci += 1;
            *icig = 0;
            continue;
        }
        if c == BAM_CMATCH as i32 || c == BAM_CEQUAL as i32 || c == BAM_CDIFF as i32 {
            pos -= ncig;
            if pos < 0 {
                *icig = ncig + pos;
                *iseq += *icig;
                *iref += *icig;
                return BAM_CMATCH as i32;
            }
            *ci += 1;
            *iseq += ncig;
            *icig = 0;
            *iref += ncig;
            continue;
        }
        if c == BAM_CINS as i32 {
            *ci += 1;
            *iseq += ncig;
            *icig = 0;
            continue;
        }
        if c == BAM_CDEL as i32 || c == BAM_CREF_SKIP as i32 {
            pos -= ncig;
            if pos < 0 {
                pos = 0;
            }
            *ci += 1;
            *icig = 0;
            *iref += ncig;
            continue;
        }
        log.error("cigar_iref2iseq_set", format!("Unexpected cigar {c}"));
        return -2;
    }
    *iseq = -1;
    -1
}

/// `cigar_iref2iseq_next`.
fn cigar_iref2iseq_next(
    cig: &[u32],
    ci: &mut usize,
    icig: &mut i64,
    iseq: &mut i64,
    iref: &mut i64,
    log: &mut Log<'_>,
) -> i32 {
    while *ci < cig.len() {
        let c = (cig[*ci] & 0xf) as i32;
        let ncig = i64::from((cig[*ci] >> 4) as i32);
        if c == BAM_CMATCH as i32 || c == BAM_CEQUAL as i32 || c == BAM_CDIFF as i32 {
            if *icig >= ncig - 1 {
                *icig = -1;
                *ci += 1;
                continue;
            }
            *iseq += 1;
            *icig += 1;
            *iref += 1;
            return BAM_CMATCH as i32;
        }
        if c == BAM_CDEL as i32 || c == BAM_CREF_SKIP as i32 {
            *ci += 1;
            *iref += ncig;
            *icig = -1;
            continue;
        }
        if c == BAM_CINS as i32 || c == BAM_CSOFT_CLIP as i32 {
            *ci += 1;
            *iseq += ncig;
            *icig = -1;
            continue;
        }
        if c == BAM_CHARD_CLIP as i32 || c == BAM_CPAD as i32 {
            *ci += 1;
            *icig = -1;
            continue;
        }
        log.error("cigar_iref2iseq_next", format!("Unexpected cigar {c}"));
        return -2;
    }
    *iseq = -1;
    *iref = -1;
    -1
}

/// The quality and sequence bytes of a record as `tweak_overlap_quality` reaches them
/// (`bam_get_qual(b)[i]`, `bam_seqi(bam_get_seq(b), i)`), checked against the record's data.
struct QualView {
    qual: usize,
    seq: usize,
}

impl QualView {
    fn of(b: &Bam1) -> Self {
        Self {
            qual: b.qual_offset(),
            seq: b.seq_offset(),
        }
    }
    fn q(&self, b: &Bam1, i: i64) -> Option<u8> {
        let o = usize::try_from(i).ok()?.checked_add(self.qual)?;
        b.data.get(o).copied()
    }
    fn set_q(&self, b: &mut Bam1, i: i64, v: u8) -> Option<()> {
        let o = usize::try_from(i).ok()?.checked_add(self.qual)?;
        *b.data.get_mut(o)? = v;
        Some(())
    }
    fn seqi(&self, b: &Bam1, i: i64) -> Option<u8> {
        let i = usize::try_from(i).ok()?;
        let byte = *b.data.get(self.seq.checked_add(i >> 1)?)?;
        Some((byte >> ((!i & 1) << 2)) & 0xf)
    }
}

/// The message of ledger D4 for a read whose overlap removal leaves its data.
fn d4_outside(log: &mut Log<'_>, b: &Bam1) {
    let mut m = b"Read ".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(
        b": its CIGAR runs past SEQ/QUAL where the overlap with its mate is removed \
          (samtools 1.25 reads and writes outside the record here); refused",
    );
    log.error("tweak_overlap_quality", m);
}

/// `tweak_overlap_quality(a, b)`: 0 on success, -1 on failure.
fn tweak_overlap_quality(a: &mut Bam1, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
    let a_cig = a.cigar();
    let b_cig = b.cigar();
    let (mut a_ci, mut b_ci) = (0usize, 0usize);
    let (mut a_icig, mut a_iseq) = (0i64, 0i64);
    let (mut b_icig, mut b_iseq) = (0i64, 0i64);
    let av = QualView::of(a);
    let bv = QualView::of(b);
    let mut iref = b.core.pos;
    let mut a_iref = iref - a.core.pos;
    let mut b_iref = iref - b.core.pos;

    let mut a_ret = cigar_iref2iseq_set(
        &a_cig,
        &mut a_ci,
        &mut a_icig,
        &mut a_iseq,
        &mut a_iref,
        log,
    );
    if a_ret < 0 {
        // no overlap or error
        return if a_ret < -1 { -1 } else { 0 };
    }
    let mut b_ret = cigar_iref2iseq_set(
        &b_cig,
        &mut b_ci,
        &mut b_icig,
        &mut b_iseq,
        &mut b_iref,
        log,
    );
    if b_ret < 0 {
        return if b_ret < -1 { -1 } else { 0 };
    }
    // determine which seq is the one getting modified qualities
    let (amul, bmul): (u8, u8) = if wang_hash(x31_hash_string(a.qname())) & 1 != 0 {
        (1, 0)
    } else {
        (0, 1)
    };
    let scale = |q: u8, mul: u8| -> u8 {
        if mul != 0 {
            (f64::from(q) * 0.8) as u8
        } else {
            0
        }
    };
    // loop over the overlapping region nulling qualities in either seq a or b
    let err;
    loop {
        // step to next matching reference position in a and b
        while a_ret >= 0 && a_iref >= 0 && a_iref < iref - a.core.pos {
            a_ret = cigar_iref2iseq_next(
                &a_cig,
                &mut a_ci,
                &mut a_icig,
                &mut a_iseq,
                &mut a_iref,
                log,
            );
        }
        if a_ret < 0 {
            err = if a_ret < -1 { -1 } else { 0 };
            break;
        }
        while b_ret >= 0 && b_iref >= 0 && b_iref < iref - b.core.pos {
            b_ret = cigar_iref2iseq_next(
                &b_cig,
                &mut b_ci,
                &mut b_icig,
                &mut b_iseq,
                &mut b_iref,
                log,
            );
        }
        if b_ret < 0 {
            err = if b_ret < -1 { -1 } else { 0 };
            break;
        }
        if iref < a_iref + a.core.pos {
            iref = a_iref + a.core.pos;
        }
        if iref < b_iref + b.core.pos {
            iref = b_iref + b.core.pos;
        }
        iref += 1;

        // if A or B has a deletion then we catch up the other to this point
        if a_iref + a.core.pos != b_iref + b.core.pos {
            if a_iref + a.core.pos < b_iref + b.core.pos
                && b_ci > 0
                && b_cig[b_ci - 1] & 0xf == BAM_CDEL
            {
                // del in B means it's moved on further than A
                loop {
                    let Some(q) = av.q(a, a_iseq) else {
                        d4_outside(log, a);
                        return -1;
                    };
                    if av.set_q(a, a_iseq, scale(q, amul)).is_none() {
                        d4_outside(log, a);
                        return -1;
                    }
                    a_ret = cigar_iref2iseq_next(
                        &a_cig,
                        &mut a_ci,
                        &mut a_icig,
                        &mut a_iseq,
                        &mut a_iref,
                        log,
                    );
                    if a_ret < 0 {
                        return -i32::from(a_ret < -1);
                    }
                    if a_iref + a.core.pos >= b_iref + b.core.pos {
                        break;
                    }
                }
            } else if a_ci > 0 && a_cig[a_ci - 1] & 0xf == BAM_CDEL {
                // del in A means it's moved on further than B
                loop {
                    let Some(q) = bv.q(b, b_iseq) else {
                        d4_outside(log, b);
                        return -1;
                    };
                    if bv.set_q(b, b_iseq, scale(q, bmul)).is_none() {
                        d4_outside(log, b);
                        return -1;
                    }
                    b_ret = cigar_iref2iseq_next(
                        &b_cig,
                        &mut b_ci,
                        &mut b_icig,
                        &mut b_iseq,
                        &mut b_iref,
                        log,
                    );
                    if b_ret < 0 {
                        return -i32::from(b_ret < -1);
                    }
                    if b_iref + b.core.pos >= a_iref + a.core.pos {
                        break;
                    }
                }
            } else {
                // anything else, eg ref-skip, we don't support here
                continue;
            }
        }

        if a_iseq > i64::from(a.core.l_qseq) || b_iseq > i64::from(b.core.l_qseq) {
            // fell off end of sequence, bad CIGAR?
            return -1;
        }
        // we're finally at the same ref base in both a and b
        let (Some(sa), Some(sb), Some(qa), Some(qb)) = (
            av.seqi(a, a_iseq),
            bv.seqi(b, b_iseq),
            av.q(a, a_iseq),
            bv.q(b, b_iseq),
        ) else {
            let who = if av.q(a, a_iseq).is_none() || av.seqi(a, a_iseq).is_none() {
                &*a
            } else {
                &*b
            };
            d4_outside(log, who);
            return -1;
        };
        let (na, nb) = if sa == sb {
            // very confident about this base: use the sum of quals
            let qual = i32::from(qa) + i32::from(qb);
            let capped = if qual > 200 { 200 } else { qual };
            (
                (i32::from(amul) * capped) as u8,
                (i32::from(bmul) * capped) as u8,
            )
        } else if qa > qb {
            // A highest qual base; keep
            ((0.8 * f64::from(qa)) as u8, 0)
        } else if qa < qb {
            // B highest qual base; keep
            (0, (0.8 * f64::from(qb)) as u8)
        } else {
            // both equal, so pick randomly
            (
                (f64::from(amul) * 0.8 * f64::from(qa)) as u8,
                (f64::from(bmul) * 0.8 * f64::from(qb)) as u8,
            )
        };
        if av.set_q(a, a_iseq, na).is_none() || bv.set_q(b, b_iseq, nb).is_none() {
            d4_outside(log, a);
            return -1;
        }
    }
    err
}

/// `bam_plp_insertion_mod(p, m, ins, del_len)`: the padded insertion sequence after the
/// position of `p` into `ins` (cleared first); the number of inserted bases (pads included),
/// -1 on failure. With `m`, base modifications of the inserted bases follow each in
/// brackets.
pub fn plp_insertion_mod(
    p: &Pileup1,
    b: &Bam1,
    mut m: Option<&mut crate::mods::ModState>,
    ins: &mut Vec<u8>,
    del_len: Option<&mut i32>,
) -> i32 {
    ins.clear();
    if p.indel <= 0 {
        return 0;
    }
    let mut del_len = del_len;
    if let Some(d) = del_len.as_deref_mut() {
        *d = 0;
    }
    let n_cigar = b.core.n_cigar as usize;
    // measure indel length including pads
    let mut indel: i64 = 0;
    let mut k = (p.cigar_ind + 1) as usize;
    while k < n_cigar {
        let c = b.cigar_op(k);
        match c & 0xf {
            BAM_CPAD | BAM_CINS => indel += i64::from(c >> 4),
            _ => k = n_cigar,
        }
        k += 1;
    }
    let nb = indel as i32;
    // produce sequence
    let seq_off = b.seq_offset();
    let seqi = |i: i64| -> u8 {
        let i = i as usize;
        (b.data[seq_off + (i >> 1)] >> ((!i & 1) << 2)) & 0xf
    };
    let mut k = (p.cigar_ind + 1) as usize;
    let mut j: i64 = 1;
    let mut mods = None;
    while k < n_cigar {
        let c = b.cigar_op(k);
        match c & 0xf {
            BAM_CPAD => {
                for _ in 0..(c >> 4) {
                    ins.push(b'*');
                }
            }
            BAM_CINS => {
                for _ in 0..(c >> 4) {
                    let qp = i64::from(p.qpos) + j - i64::from(p.is_del);
                    let ch = if qp < i64::from(b.core.l_qseq) {
                        crate::record::SEQ_NT16_STR[usize::from(seqi(qp))]
                    } else {
                        b'N'
                    };
                    ins.push(ch);
                    if let Some(ms) = m.as_deref_mut() {
                        let mods =
                            mods.get_or_insert_with(|| [crate::mods::BaseMod::default(); 256]);
                        let nm = crate::mods::bam_mods_at_qpos(b, qp as i32, ms, mods);
                        if nm > 0 {
                            ins.push(b'[');
                            for md in mods.iter().take(nm as usize) {
                                put_mod(md, ins);
                            }
                            ins.push(b']');
                        }
                    }
                    j += 1;
                }
            }
            BAM_CDEL => {
                // eg cigar 1M2I1D gives mpileup output in T+2AA-1C style
                if let Some(d) = del_len.as_deref_mut() {
                    let mut len64 = u64::from(c >> 4);
                    while k + 1 < n_cigar && b.cigar_op(k + 1) & 0xf == BAM_CDEL {
                        k += 1;
                        len64 += u64::from(b.cigar_op(k) >> 4);
                    }
                    if len64 < i32::MAX as u64 {
                        *d = len64 as i32;
                    } else {
                        return -1;
                    }
                }
                k = n_cigar;
            }
            _ => k = n_cigar,
        }
        k += 1;
    }
    nb
}

/// One modification as `pileup_seq` / `bam_plp_insertion_mod` print it: `+m20`, `-h`,
/// `+(76792)7` (a ChEBI code).
pub fn put_mod(md: &crate::mods::BaseMod, out: &mut Vec<u8>) {
    out.push(if md.strand != 0 { b'-' } else { b'+' });
    if md.modified_base < 0 {
        out.push(b'(');
        out.extend_from_slice((-i64::from(md.modified_base)).to_string().as_bytes());
        out.push(b')');
    } else {
        // "%c" of an int: its low byte
        out.push(md.modified_base as u8);
    }
    if md.qual >= 0 {
        out.extend_from_slice(md.qual.to_string().as_bytes());
    }
}

/// `struct bam_mplp_s`.
pub struct Mplp<R: PlpSource> {
    iters: Vec<Plp<R>>,
    min_tid: i32,
    min_pos: i64,
    tid: Vec<i32>,
    pos: Vec<i64>,
    n_plp: Vec<i32>,
    has: Vec<bool>,
    /// The `n_plp[]` the caller receives (0 for files not at the position).
    out_n: Vec<i32>,
}

impl<R: PlpSource> Mplp<R> {
    /// `bam_mplp_init(n, func, data)`.
    pub fn new(srcs: Vec<R>) -> Self {
        let n = srcs.len();
        Self {
            iters: srcs.into_iter().map(Plp::new).collect(),
            min_tid: -1,
            min_pos: HTS_POS_MAX,
            tid: vec![-1; n],
            pos: vec![HTS_POS_MAX; n],
            n_plp: vec![0; n],
            has: vec![false; n],
            out_n: vec![0; n],
        }
    }

    pub fn len(&self) -> usize {
        self.iters.len()
    }

    pub fn is_empty(&self) -> bool {
        self.iters.is_empty()
    }

    /// `bam_mplp_init_overlaps`.
    pub fn init_overlaps(&mut self) {
        for it in &mut self.iters {
            it.init_overlaps();
        }
    }

    /// `bam_mplp_set_maxcnt`.
    pub fn set_maxcnt(&mut self, maxcnt: i32) {
        for it in &mut self.iters {
            it.maxcnt = maxcnt;
        }
    }

    pub fn file(&self, i: usize) -> &Plp<R> {
        &self.iters[i]
    }

    pub fn file_mut(&mut self, i: usize) -> &mut Plp<R> {
        &mut self.iters[i]
    }

    /// `n_plp[i]` of the last call of [`Mplp::auto`].
    pub fn n_plp(&self, i: usize) -> i32 {
        self.out_n[i]
    }

    /// `plp[i][0..n_plp[i]]` of the last call of [`Mplp::auto`].
    pub fn plp(&self, i: usize) -> &[Pileup1] {
        let n = usize::try_from(self.out_n[i]).unwrap_or(0);
        &self.iters[i].pl[..n]
    }

    /// `bam_mplp64_auto`: the number of files at the position (> 0), 0 at the end, -1 on
    /// error; `(tid, pos)` of the position.
    pub fn auto(&mut self, ctx: &mut R::Ctx, log: &mut Log<'_>) -> (i32, i32, i64) {
        let mut ret = 0;
        let mut new_min_pos = HTS_POS_MAX;
        // uint32_t new_min_tid = (uint32_t)-1, compared with the int32 tids as unsigned
        let mut new_min_tid: u32 = u32::MAX;
        for i in 0..self.iters.len() {
            if self.pos[i] == self.min_pos && self.tid[i] == self.min_tid {
                let r = self.iters[i].auto(ctx, log);
                self.has[i] = r.has;
                self.n_plp[i] = r.n;
                if self.iters[i].error != 0 {
                    return (-1, 0, 0);
                }
                if r.has {
                    self.tid[i] = r.tid;
                    self.pos[i] = r.pos;
                } else {
                    self.tid[i] = 0;
                    self.pos[i] = 0;
                }
            }
            if self.has[i] {
                let t = self.tid[i] as u32;
                if t < new_min_tid {
                    new_min_tid = t;
                    new_min_pos = self.pos[i];
                } else if t == new_min_tid && self.pos[i] < new_min_pos {
                    new_min_pos = self.pos[i];
                }
            }
        }
        self.min_pos = new_min_pos;
        self.min_tid = new_min_tid as i32;
        if new_min_pos == HTS_POS_MAX {
            return (0, 0, 0);
        }
        for i in 0..self.iters.len() {
            if self.pos[i] == self.min_pos && self.tid[i] == self.min_tid {
                self.out_n[i] = self.n_plp[i];
                ret += 1;
            } else {
                self.out_n[i] = 0;
            }
        }
        (ret, new_min_tid as i32, new_min_pos)
    }

    /// `bam_mplp_auto` (32-bit positions): as [`Mplp::auto`], but a position at or beyond
    /// `INT_MAX` is an error ("Position ... too large").
    pub fn auto32(&mut self, ctx: &mut R::Ctx, log: &mut Log<'_>) -> (i32, i32, i32) {
        let (ret, tid, pos64) = self.auto(ctx, log);
        if ret >= 0 {
            if pos64 < i64::from(i32::MAX) {
                return (ret, tid, pos64 as i32);
            }
            log.error("bam_mplp_auto", format!("Position {pos64} too large"));
            return (-1, tid, i32::MAX);
        }
        (ret, tid, 0)
    }

    /// `bam_mplp_reset`.
    pub fn reset(&mut self) {
        self.min_pos = HTS_POS_MAX;
        self.min_tid = -1;
        for i in 0..self.iters.len() {
            self.iters[i].reset();
            self.pos[i] = HTS_POS_MAX;
            self.tid[i] = -1;
            self.n_plp[i] = 0;
            self.has[i] = false;
        }
    }

    /// `bam_mplp_destroy`: the sources back.
    pub fn destroy(self, ctx: &mut R::Ctx) -> Vec<R> {
        self.iters.into_iter().map(|it| it.destroy(ctx)).collect()
    }
}

impl<R: PlpSource> std::fmt::Debug for Plp<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Plp")
            .field("tid", &self.tid)
            .field("pos", &self.pos)
            .field("cnt", &self.cnt)
            .field("error", &self.error)
            .finish_non_exhaustive()
    }
}

impl<R: PlpSource> std::fmt::Debug for Mplp<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Mplp")
            .field("n", &self.iters.len())
            .field("min_tid", &self.min_tid)
            .field("min_pos", &self.min_pos)
            .finish_non_exhaustive()
    }
}
