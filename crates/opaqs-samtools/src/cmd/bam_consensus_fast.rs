//! The quick way through `consensus`: what a base adds to the likelihoods of a column,
//! worked out once and looked up afterwards.
//!
//! The Bayesian caller (`calculate_consensus_gap5`) computes for every base of every column
//! a quality from the base quality, the mapping quality and the mismatches around the base,
//! then nine differences of table values, and adds them to 15 sums. The quality depends on
//! three small numbers and the nine differences on two, so both are tables here. The sums are
//! the same additions in the same order: a sum of doubles is not the same in another order.
//!
//! Whatever has no place in the tables (a quality above 100, an option that leads out of a
//! table) makes the column `odd`, and the caller does it with the literal code, which also
//! has the messages.
use super::{LMAP, MQUAL_POW_1M, Q2P, ph_log};
use opaqs_hts::cnum::c_int;

/// `CONS` codes of a pileup base (`p->base` and `p->base4`, which C always sets together):
/// 0 to 15 are the BAM codes, then a deletion or padding, a reference skip, and a node that
/// never saw a base.
pub(super) const CODE_PAD: u8 = 16;
pub(super) const CODE_SKIP: u8 = 17;
pub(super) const CODE_NONE: u8 = 18;
/// `p->base` of a code.
pub(super) const CODE_BASE: [u8; 19] = *b"NACMGRSVTWYHKDBN*.\0";

/// The base of a code in `ACGT*N` order (`LMAP` of `p->base4`).
const CODE_CLASS: [u8; 256] = {
    let mut t = [5u8; 256];
    let mut i = 0;
    while i < 16 {
        t[i] = LMAP[i];
        i += 1;
    }
    t[CODE_PAD as usize] = LMAP[16];
    // `base4` of a skip and of a new node is 0
    t[CODE_SKIP as usize] = LMAP[0];
    t[CODE_NONE as usize] = LMAP[0];
    t
};

/// What a base brings to its column. Cell `k` of a read is the base `k - 1` of the read with
/// the mismatch cost and the homopolymer length C takes for it, those of base `k`
/// (`nm_local` and `poly_len` are asked for the position after the base).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Cell {
    /// Ten times the value `nm_local` returns.
    pub nm: u32,
    /// The BAM code of the base.
    pub code: u8,
    /// Its quality in the record.
    pub raw: u8,
    /// `poly_len`.
    pub poly: i8,
    /// The mapping quality of the base in a column of 30 reads or more ([`Tables::mapq`]).
    pub mi: u8,
}

/// A base of the column at hand: its place in the tables.
#[derive(Debug, Clone, Copy)]
pub(super) struct Ent {
    row: u16,
    class: u8,
}

/// What a base adds: `[p_mm, pxm, pxm, pxm, po_m, pox, pox, pox, poo]`, each less `pxx`; the
/// tenth value is not 0 where a table ends.
type Row = [f64; 10];
/// What a deletion adds: `[puu, pum, pmm]`, each less `pxx`; the fourth as above.
type DelRow = [f64; 4];

/// The sums a base of the class A, C, G or T adds to, in the order of [`Row`].
const PLACE: [[usize; 9]; 4] = [
    [0, 1, 2, 3, 4, 8, 11, 13, 14],
    [5, 1, 6, 7, 8, 4, 11, 13, 14],
    [9, 2, 6, 10, 11, 4, 8, 13, 14],
    [12, 3, 7, 10, 13, 4, 8, 11, 14],
];

const NM_ROW: usize = 1024;
/// The size of the tables by quality (1 to 100) and homopolymer length (0 to 100).
const ROWS: usize = 128 * 128;

/// The tables of one set of probabilities (`cons_probs`).
pub(super) struct Sums {
    base: Vec<Row>,
    del: Vec<DelRow>,
}

impl Sums {
    pub(super) fn new(cp: &super::ConsProbs) -> Self {
        let mut base = vec![[0.0; 10]; ROWS];
        let mut del = vec![[0.0; 4]; ROWS];
        for q in 1..=100usize {
            for poly in 0..=100usize {
                let q2x = q as f64 - (poly as f64 - 2.0) * cp.poly_mul;
                let q2 = c_int(if 1.0 > q2x { 1.0 } else { q2x });
                let at = q << 7 | poly;
                let Some(q2) = usize::try_from(q2).ok().filter(|&q2| q2 <= 100) else {
                    base[at][9] = 1.0;
                    del[at][3] = 1.0;
                    continue;
                };
                let xx = cp.pxx[q];
                let mm = cp.p_mm[q] - xx;
                let x_m = cp.px_m[q] - xx;
                let oo = cp.poo[q2] - xx;
                let o_m = cp.po_m[q2] - xx;
                let ox = cp.pox[q2] - xx;
                base[at] = [mm, x_m, x_m, x_m, o_m, ox, ox, ox, oo, 0.0];
                del[at] = [cp.puu[q2] - xx, cp.pum[q2] - xx, cp.pmm[q2] - xx, 0.0];
            }
        }
        Self { base, del }
    }

    /// The 15 sums of a column and how many of its bases are none of `ACGT*`; `None` where a
    /// table ends.
    pub(super) fn add(&self, ents: &[Ent]) -> Option<([f64; 15], i32)> {
        let mask = ROWS - 1;
        let (base, del) = (&self.base[..=mask], &self.del[..=mask]);
        let mut s = [0.0f64; 16];
        let mut bad = 0.0;
        let mut none = 0;
        let mut i = 0;
        while i < ents.len() {
            let class = ents[i].class;
            let n = ents[i..].iter().take_while(|e| e.class == class).count();
            let run = &ents[i..i + n];
            i += n;
            match class {
                0..=3 => {
                    // the nine sums of this class, held apart while the class lasts
                    let place = &PLACE[usize::from(class)];
                    let mut a = [0.0f64; 10];
                    for (v, &p) in a.iter_mut().zip(place) {
                        *v = s[p & 15];
                    }
                    for e in run {
                        let r = &base[usize::from(e.row) & mask];
                        for (v, &x) in a.iter_mut().zip(r) {
                            *v += x;
                        }
                    }
                    for (&v, &p) in a.iter().zip(place) {
                        s[p & 15] = v;
                    }
                    bad += a[9];
                }
                4 => {
                    for e in run {
                        let [uu, um, mm, b] = del[usize::from(e.row) & mask];
                        let r = [
                            uu, uu, uu, uu, um, uu, uu, uu, um, uu, uu, um, uu, um, mm, b,
                        ];
                        for (v, &x) in s.iter_mut().zip(&r) {
                            *v += x;
                        }
                    }
                }
                _ => {
                    none += n as i32;
                    for e in run {
                        let r = &base[usize::from(e.row) & mask];
                        let (mm, om, oo, b) = (r[0], r[4], r[8], r[9]);
                        let r = [
                            mm, mm, mm, mm, om, mm, mm, mm, om, mm, mm, om, mm, om, oo, b,
                        ];
                        for (v, &x) in s.iter_mut().zip(&r) {
                            *v += x;
                        }
                    }
                }
            }
        }
        if bad + s[15] != 0.0 {
            return None;
        }
        let mut r = [0.0; 15];
        r.copy_from_slice(&s[..15]);
        Some((r, none))
    }
}

/// The options that go into the quality of a base.
#[derive(Debug, Clone, Copy)]
pub(super) struct QualOpts {
    /// `use_mqual` (`CONS_MQUAL`).
    pub use_mqual: bool,
    pub nm_adjust: bool,
    pub scale: f64,
    pub low: i32,
    pub high: i32,
    pub default_qual: i32,
    pub min_qual: i32,
}

/// The quality tables, and the column they are filled into.
pub(super) struct Tables {
    o: QualOpts,
    /// The options lead into the tables.
    ok: bool,
    /// By base quality and mapping quality of the base: the quality it counts with, 0 where
    /// it has no row.
    qual: Vec<u8>,
    /// By depth (up to 30) and mapping quality of the read: the mapping quality of the base
    /// for each mismatch cost under [`NM_ROW`]. Filled when first asked for.
    mapq: Vec<Vec<u8>>,
    pub ents: Vec<Ent>,
    /// A base of the column has no place in the tables.
    pub odd: bool,
}

/// `mqual` of `calculate_consensus_gap5` for a read of mapping quality `mapq` in a column of
/// `td` reads.
fn base_mapq(o: &QualOpts, mapq: u8, td: usize, nm: u32) -> f64 {
    let mut mqual = f64::from(mapq);
    if o.nm_adjust {
        mqual /= f64::from(nm) / 10.0 + 1.0;
        mqual *= 1.0 + 2.0 * (0.5 - f64::from(td.min(30) as i32) / 60.0);
    }
    mqual *= o.scale;
    if mqual < f64::from(o.low) {
        mqual = f64::from(o.low);
    }
    if mqual > f64::from(o.high) {
        mqual = f64::from(o.high);
    }
    mqual
}

/// The quality a base counts with: 1 to 100, 0 where C's tables have no such value.
fn counted_qual(qual: u8, mm: f64) -> u8 {
    let Some(&pq) = Q2P.get(usize::from(qual)) else {
        return 0;
    };
    let q = c_int(ph_log(pq + 0.75 * mm - pq * mm)) as u8;
    let q = q.max(1);
    if q > 100 { 0 } else { q }
}

impl Tables {
    /// For a caller that has no use for them.
    pub(super) fn none() -> Self {
        Self {
            o: QualOpts {
                use_mqual: false,
                nm_adjust: false,
                scale: 1.0,
                low: 0,
                high: 0,
                default_qual: 0,
                min_qual: 0,
            },
            ok: false,
            qual: Vec::new(),
            mapq: Vec::new(),
            ents: Vec::new(),
            odd: true,
        }
    }

    pub(super) fn new(o: QualOpts) -> Self {
        let in_table = |v: i32| (0..=255).contains(&v);
        let ok = !o.use_mqual || (in_table(o.low) && in_table(o.high) && o.scale.is_finite());
        let mut qual = vec![0u8; if ok { 1 << 16 } else { 0 }];
        for (raw, row) in qual.as_chunks_mut::<256>().0.iter_mut().enumerate() {
            let q = if raw == 255 {
                o.default_qual as u8
            } else {
                raw as u8
            };
            if o.use_mqual {
                for (v, &mm) in row.iter_mut().zip(&MQUAL_POW_1M) {
                    *v = counted_qual(q, mm);
                }
            } else {
                row.fill(if q > 100 { 0 } else { q.max(1) });
            }
        }
        Self {
            o,
            ok,
            qual,
            mapq: vec![Vec::new(); 31 * 256],
            ents: Vec::new(),
            odd: false,
        }
    }

    /// The mapping quality of a base: `c_int(mqual)`, which `ok` keeps in 0 to 255.
    pub(super) fn mapq(&mut self, td: usize, mapq: u8, nm: u32) -> u8 {
        if !self.ok || !self.o.use_mqual {
            return 0;
        }
        match self.mapq_row(td, mapq).get(nm as usize) {
            Some(&v) => v,
            None => c_int(base_mapq(&self.o, mapq, td, nm)) as u8,
        }
    }

    /// [`Tables::mapq`] of the mismatch costs under [`NM_ROW`].
    fn mapq_row(&mut self, td: usize, mapq: u8) -> &[u8] {
        let o = self.o;
        let row = &mut self.mapq[td.min(30) << 8 | usize::from(mapq)];
        if row.is_empty() {
            row.extend((0..NM_ROW as u32).map(|nm| c_int(base_mapq(&o, mapq, td, nm)) as u8));
        }
        row
    }

    /// Fills the `mi` of the cells of a read.
    pub(super) fn set_mapq(&mut self, mapq: u8, cells: &mut [Cell]) {
        if !self.ok || !self.o.use_mqual {
            return;
        }
        let o = self.o;
        let row: &[u8; NM_ROW] = self
            .mapq_row(30, mapq)
            .try_into()
            .expect("a row of that length");
        for c in cells {
            c.mi = match row.get(c.nm as usize) {
                Some(&v) => v,
                None => c_int(base_mapq(&o, mapq, 30, c.nm)) as u8,
            };
        }
    }

    /// A new column of `depth` reads.
    pub(super) fn begin(&mut self, depth: usize) -> bool {
        self.ents.clear();
        self.ents.reserve(depth);
        self.odd = !self.ok;
        self.ok && self.o.use_mqual && self.o.nm_adjust && depth < 30
    }

    /// A base joins the column: `c` with its code and quality (`zero` stands for a quality of
    /// 0). `shallow`: what [`Tables::begin`] said, with the depth and the read's `mapq`.
    #[inline]
    pub(super) fn push(&mut self, c: Cell, zero: u8, mapq: u8, shallow: Option<usize>) {
        if i32::from(c.raw) < self.o.min_qual || self.odd {
            return;
        }
        let raw = if c.raw == 0 { zero } else { c.raw };
        let mi = match shallow {
            None => c.mi,
            Some(td) => self.mapq(td, mapq, c.nm),
        };
        let q = self.qual[usize::from(raw) << 8 | usize::from(mi)];
        let poly = c.poly as u8;
        if q == 0 || poly > 100 {
            self.odd = true;
            return;
        }
        self.ents.push(Ent {
            row: u16::from(q) << 7 | u16::from(poly),
            class: CODE_CLASS[usize::from(c.code)],
        });
    }
}

/// The buffers of [`super::nm_init`].
#[derive(Default)]
pub(super) struct Scratch {
    /// The bases of the read, one BAM code a byte.
    pub seq: Vec<u8>,
    /// `local_nm`: empty where C leaves the node without client data.
    pub nm: Vec<i32>,
}

impl Scratch {
    /// The bases of a read of `n` bases, from the packed `seq`.
    pub(super) fn unpack(&mut self, seq: &[u8], n: usize) {
        self.seq.clear();
        self.seq.resize(n.next_multiple_of(2), 0);
        for (two, &b) in self.seq.as_chunks_mut::<2>().0.iter_mut().zip(seq) {
            *two = [b >> 4, b & 15];
        }
        self.seq.truncate(n);
    }

    /// The cells of a read, `quals` its qualities; what `local_nm` says of a place outside the
    /// read is what `nm_local` and `poly_len` do there.
    pub(super) fn cells(&self, quals: &[u8], cells: &mut Vec<Cell>) {
        const LOW: i32 = (1 << 24) - 1;
        cells.clear();
        cells.reserve(quals.len() + 1);
        let mut last = Cell::default();
        if self.nm.is_empty() {
            cells.push(last);
            cells.extend(self.seq.iter().zip(quals).map(|(&code, &raw)| Cell {
                code,
                raw,
                ..Cell::default()
            }));
            return;
        }
        let mut before = (0, 0);
        for ((&nm, &code), &raw) in self.nm.iter().zip(&self.seq).zip(quals) {
            cells.push(Cell {
                nm: (nm & LOW) as u32,
                code: before.0,
                raw: before.1,
                poly: (nm >> 24) as i8,
                mi: 0,
            });
            before = (code, raw);
            last.nm = (nm & LOW) as u32 * 10;
        }
        (last.code, last.raw) = before;
        cells.push(last);
    }
}

/// `v[a..b] += by`, wrapping, for the parts of the range inside `v`; the place where C's
/// `for (; i < b && i < len; i++)` stops.
pub(super) fn add_up_to(v: &mut [i32], i: usize, b: i32, by: i32) -> usize {
    let b = usize::try_from(b).unwrap_or(0).min(v.len());
    if b <= i {
        return i;
    }
    for x in &mut v[i..b] {
        *x = x.wrapping_add(by);
    }
    b
}

/// The likelihoods of the column in `t`, or `None` when the literal code must do it.
/// (The sums, how many bases, and how many of them are none of `ACGT*`.)
pub(super) fn sums(t: &Tables, m: &Sums) -> Option<([f64; 15], i32, i32)> {
    if t.odd {
        return None;
    }
    m.add(&t.ents)
        .map(|(s, none)| (s, t.ents.len() as i32, none))
}
