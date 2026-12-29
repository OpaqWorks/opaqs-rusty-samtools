//! `probaln.c`: probabilistic banded glocal alignment (the HMM behind BAQ), the optimised
//! (non-`PROBALN_ORIG`) code path that htslib compiles.
//!
//! Floating point follows C exactly: `probaln_par_t` holds `float d, e`, so `1 - c->d - c->d`
//! and `(1 - c->d) / l_ref` are `float` arithmetic and only then widened; the quality table
//! is `float`; every other expression is `double` in C's order and association; no fused
//! multiply-add. `pow` and `log` are the platform's C library functions (through `f64`'s
//! methods). `(int)` of a `double` is [`crate::cnum::c_int`] (x86 `cvttsd2si`).
//!
//! C keeps the three states of a cell side by side in two matrices that it takes from
//! `calloc` for every read. Here each state has its own row, the loops run over slices of the
//! band's length (so that the compiler can do two cells at a time where C's formulas allow
//! it), the memory stays from read to read, and of the backward matrix there are only the
//! two rows that are in use: the posterior of a row is taken as soon as the row is there. A
//! cell that C reads without having written it is 0 there; the cells on both sides of a row's
//! band are set to 0 here. The tests hold it against the literal code.
use crate::cnum::c_int;
use crate::log::Errno;
use crate::room::{grow, zeros};
use std::cell::RefCell;

const EI: f64 = 0.25;
const EM: f64 = 0.333_333_333_33;

/// `probaln_par_t`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProbalnPar {
    pub d: f32,
    pub e: f32,
    pub bw: i32,
}

/// `g_qual2prob[i] = pow(10, -i/10.)`, stored as `float`.
fn qual2prob() -> &'static [f32; 256] {
    static T: std::sync::OnceLock<[f32; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0f32; 256];
        for (i, v) in t.iter_mut().enumerate() {
            *v = 10f64.powf(-(i as f64) / 10.) as f32;
        }
        t
    })
}

/// The memory of [`probaln_glocal`], kept for the next read of the thread.
#[derive(Default)]
struct Room {
    /// The forward matrix without its row 0, which nothing reads: of each row the matches,
    /// then the insertions.
    f: Vec<f64>,
    /// The deletions of the forward row before and of the row at hand.
    d: [Vec<f64>; 2],
    /// Matches and insertions of the backward row at hand and of the row behind it.
    b: [Vec<f64>; 4],
    /// Per cell of a row: the emission probability and two sums.
    t: [Vec<f64>; 3],
    s: Vec<f64>,
    /// The bases of the reference, as doubles.
    r: Vec<f64>,
}

thread_local!(static ROOM: RefCell<Room> = RefCell::default());

/// What a matrix may take of the memory that is kept. A read that needs more asks for what C
/// asks for, so that it fails where C fails, and gives it back.
const KEPT: usize = 64 << 20;

/// The first `n` elements of `v`, whatever they are; `None` when there is no room.
fn at_least(v: &mut Vec<f64>, n: usize) -> Option<&mut [f64]> {
    if v.len() < n {
        // (what is in it is of no use: the old memory first)
        *v = Vec::new();
        *v = zeros(n)?;
    }
    Some(&mut v[..n])
}

/// The band of row `i`.
#[derive(Clone, Copy)]
struct Band {
    /// The first position of the reference in it, from 1.
    beg: usize,
    /// How many there are.
    n: usize,
    /// The place of `beg` in a row (`set_u(u, bw, i, beg)`, `u` being thrice this).
    at: usize,
    /// What place 1 of the row stands for.
    x: usize,
}

impl Band {
    fn new(bw: usize, l_ref: usize, i: usize) -> Self {
        let x = i.saturating_sub(bw);
        let beg = x.max(1);
        let end = l_ref.min(i + bw);
        Self {
            beg,
            n: end + 1 - beg,
            at: beg - x + 1,
            x,
        }
    }
}

/// The emission probabilities of a query base.
#[derive(Clone, Copy)]
struct Emission {
    /// The query base, as the reference has it.
    q: f64,
    same: f64,
    other: f64,
    /// For an `N` in the reference; for an `N` in the query all three are 1.
    none: f64,
}

impl Emission {
    /// For the base `q` with the error probability `qli`.
    fn new(q: u8, qli: f64) -> Self {
        let n = q > 3;
        Self {
            q: f64::from(q),
            same: if n { 1. } else { 1. - qli },
            other: if n { 1. } else { qli * EM },
            none: 1.,
        }
    }

    /// The probabilities of 15 bases of the reference that are no `N`.
    #[inline]
    #[allow(clippy::float_cmp)] // whole numbers
    fn row_15(self, r: &[f64; 15]) -> [f64; 15] {
        // all bits or none, so that no value is taken by its address
        let (same, other) = (self.same.to_bits(), self.other.to_bits());
        r.map(|r| {
            let is = u64::from(r == self.q).wrapping_neg();
            f64::from_bits(same & is | other & !is)
        })
    }

    /// `e[j] = P(r[j]) * by[j]`. `ns`: there may be an `N` in the reference. (Comparisons of
    /// doubles, so that two cells go through at once.)
    #[inline]
    #[allow(clippy::float_cmp)] // whole numbers
    fn row(self, e: &mut [f64], r: &[f64], ns: bool, by: impl Fn(usize) -> f64) {
        let r = &r[..e.len()];
        for j in 0..e.len() {
            let same = r[j] == self.q;
            e[j] = if same { self.same } else { self.other } * by(j);
        }
        if ns {
            for j in 0..e.len() {
                if r[j] > 3. {
                    e[j] = self.none * by(j);
                }
            }
        }
    }
}

/// `v[at - 1]` and `v[at + n]` (when the row is that long) become 0.
fn zero_sides(v: &mut [f64], b: Band) {
    v[b.at - 1] = 0.;
    if let Some(v) = v.get_mut(b.at + b.n) {
        *v = 0.;
    }
}

/// `probaln_glocal(ref, l_ref, query, l_query, iqual, c, state, q)`: the phred-scaled
/// likelihood, `Err(errno)` where C returns `INT_MIN` with `errno` set; `Ok(i32::MIN)` is
/// C's `INT_MIN` from the cast of a non-finite score (also a failure for the caller).
/// `state` and `q` (both of length `l_query`) are filled when given.
#[allow(clippy::too_many_arguments)]
pub fn probaln_glocal(
    reff: &[u8],
    l_ref: i32,
    query: &[u8],
    l_query: i32,
    iqual: Option<&[u8]>,
    c: &ProbalnPar,
    state: Option<&mut [i32]>,
    q: Option<&mut [u8]>,
) -> Result<i32, Errno> {
    if l_ref < 0 || !(0..i32::MAX - 2).contains(&l_query) {
        return Err(Errno::Inval);
    }
    if l_ref == 0 || l_query == 0 {
        // C returns here without touching state[] and q[]
        return Ok(0);
    }
    // initialization
    let mut bw = if l_ref > l_query { l_ref } else { l_query };
    if bw > c.bw {
        bw = c.bw;
    }
    if bw < (l_ref - l_query).abs() {
        bw = (l_ref - l_query).abs();
    }
    let bw2 = bw * 2 + 1;
    let i_dim: usize = if bw2 < l_ref {
        bw2 as usize * 3 + 6
    } else {
        l_ref as usize * 3 + 6
    };
    let lq = l_query as usize;
    let Some(cells) = (lq + 1).checked_mul(i_dim) else {
        return Err(Errno::NoMem);
    };
    let Some(bytes) = cells.checked_mul(8) else {
        return Err(Errno::NoMem);
    };
    let both = state.is_some() && q.is_some();
    let run = |room: &mut Room| {
        let (reff, query) = (&reff[..l_ref as usize], &query[..lq]);
        let out = state.zip(q).map(|(s, q)| (&mut s[..lq], &mut q[..lq]));
        glocal(room, reff, query, iqual, c, bw as usize, out)
    };
    if bytes <= KEPT {
        return ROOM.with(|room| run(&mut room.borrow_mut()));
    }
    // (a long read with a wide band needs more than any PC has, 122 GB for a Nanopore read of
    // HG002: C's `calloc` fails, the read keeps its qualities and the command goes on; what the
    // reads before it have left here must not be the reason)
    ROOM.with(|room| *room.borrow_mut() = Room::default());
    {
        let (mut f, mut b): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
        if !grow(&mut f, cells) || (both && !grow(&mut b, cells)) {
            return Err(Errno::NoMem);
        }
    }
    run(&mut Room::default())
}

/// [`probaln_glocal`] on lengths above 0 and a band `bw` that reaches from corner to corner.
#[allow(clippy::too_many_lines, clippy::needless_range_loop)] // one index for several rows
fn glocal(
    room: &mut Room,
    reff: &[u8],
    query: &[u8],
    iqual: Option<&[u8]>,
    c: &ProbalnPar,
    bw: usize,
    out: Option<(&mut [i32], &mut [u8])>,
) -> Result<i32, Errno> {
    let (l_ref, lq) = (reff.len(), query.len());
    // the places of a row, `i_dim / 3`
    let w = l_ref.min(bw * 2 + 1) + 2;
    let q2p = qual2prob();
    let qual = |i: usize| f64::from(q2p[usize::from(iqual.map_or(30, |iq| iq[i]))]);
    let band = |i: usize| Band::new(bw, l_ref, i);

    let Room { f, d, b, t, s, r } = room;
    let f = at_least(f, lq * 2 * w).ok_or(Errno::NoMem)?;
    let s = at_least(s, lq + 2).ok_or(Errno::NoMem)?;
    let [d0, d1] = d;
    let mut d_before = at_least(d0, w).ok_or(Errno::NoMem)?;
    let mut d_row = at_least(d1, w).ok_or(Errno::NoMem)?;
    let [t0, t1, t2] = t;
    let emit = at_least(t0, w).ok_or(Errno::NoMem)?;
    let t1 = at_least(t1, w).ok_or(Errno::NoMem)?;
    let t2 = at_least(t2, w).ok_or(Errno::NoMem)?;
    let r = at_least(r, l_ref).ok_or(Errno::NoMem)?;
    let mut ns = 0;
    for (r, &base) in r.iter_mut().zip(reff) {
        *r = f64::from(base);
        ns |= base;
    }
    let (r, ns) = (&*r, ns > 3);

    // initialize transition probability
    let s_m = 1. / f64::from(2 * lq as i32 + 2);
    let s_i = s_m;
    let m1 = f64::from(c.d) * (1. - s_m);
    let step = Step {
        m0: f64::from(1f32 - c.d - c.d) * (1. - s_m),
        m1,
        m2: m1,
        m3: f64::from(1f32 - c.e) * (1. - s_i),
        m4: f64::from(c.e) * (1. - s_i),
        m6: f64::from(1f32 - c.e),
        m8: f64::from(c.e),
    };
    // float / int: float arithmetic
    let b_m = f64::from((1f32 - c.d) / l_ref as i32 as f32);
    let b_i = f64::from(c.d / l_ref as i32 as f32);

    // forward
    s[0] = 1.;
    {
        // f[1]
        let a = band(1);
        let (fm, fi) = f[..2 * w].split_at_mut(w);
        {
            let fm = &mut fm[a.at..a.at + a.n];
            Emission::new(query[0], qual(0)).row(fm, r, ns, |_| b_m);
        }
        fi[a.at..a.at + a.n].fill(EI * b_i);
        let mut sum = 0.;
        for j in a.at..a.at + a.n {
            sum += fm[j] + fi[j];
        }
        zero_sides(fm, a);
        zero_sides(fi, a);
        d_before[a.at - 1..(a.at + a.n + 1).min(w)].fill(0.);
        s[1] = sum;
    }
    // f[2..l_query]
    for i in 2..=lq {
        let a = band(i);
        let (before, row) = f[(i - 2) * 2 * w..i * 2 * w].split_at_mut(2 * w);
        let (pm, pi) = before.split_at(w);
        let (fm, fi) = row.split_at_mut(w);
        // the place of beg - 1 in the row before
        let p = a.beg - band(i - 1).x;
        let row = Forward {
            mm: 1. / s[i - 1],
            e: Emission::new(query[i - 1], qual(i - 1)),
            ns,
            r: &r[a.beg - 1..],
            before: [&pm[p..], &pi[p..], &d_before[p..]],
            row: [&mut fm[a.at..], &mut fi[a.at..], &mut d_row[a.at..]],
        };
        // (the band of nearly every read: a loop of known length)
        s[i] = match a.n {
            15 => row.fill(15, &step),
            n => row.fill(n, &step),
        };
        zero_sides(fm, a);
        zero_sides(fi, a);
        zero_sides(d_row, a);
        std::mem::swap(&mut d_before, &mut d_row);
    }
    let last = band(lq);
    {
        // f[l_query+1]: C looks at every place of the row, the ones past the band hold 0
        let mm = 1. / s[lq];
        let (fm, fi) = f[(lq - 1) * 2 * w..].split_at(w);
        let mut sum = 0.;
        for j in last.at..last.at + last.n {
            sum += mm * fm[j] * s_m + mm * fi[j] * s_i;
        }
        if last.beg + last.n <= l_ref && last.at + last.n < w {
            sum += mm * 0. * s_m + mm * 0. * s_i;
        }
        s[lq + 1] = sum;
    }
    let pr = {
        // compute likelihood
        let mut p = 1.;
        let mut pr1 = 0.;
        for &s in &s[..=lq + 1] {
            p *= s;
            if p < 1e-100 {
                pr1 += -4.343 * p.ln();
                p = 1.;
            }
        }
        pr1 += -4.343 * (p * f64::from(l_ref as i32) * f64::from(lq as i32)).ln();
        c_int(pr1 + 0.499)
    };
    let Some((state, qq)) = out else {
        return Ok(pr);
    };

    let [b0, b1, b2, b3] = b;
    let mut bm = at_least(b0, w).ok_or(Errno::NoMem)?;
    let mut bi = at_least(b1, w).ok_or(Errno::NoMem)?;
    let mut nm = at_least(b2, w).ok_or(Errno::NoMem)?;
    let mut ni = at_least(b3, w).ok_or(Errno::NoMem)?;
    // backward, and the maximum a posteriori of each row
    // b[l_query] (b[l_query+1][0]=1 and thus \tilde{b}[][]=1/s[l_query+1])
    bm[last.at..last.at + last.n].fill(s_m / s[lq] / s[lq + 1]);
    bi[last.at..last.at + last.n].fill(s_i / s[lq] / s[lq + 1]);
    for i in (1..=lq).rev() {
        let a = band(i);
        let n = 1. / s[i];
        if i < lq {
            // b[l_query-1..1]
            std::mem::swap(&mut bm, &mut nm);
            std::mem::swap(&mut bi, &mut ni);
            // the place of beg in the row behind
            let p = a.beg + 1 - band(i + 1).x;
            let row = Backward {
                n,
                first: i == 1,
                e: Emission::new(query[i], qual(i)),
                ns,
                r: &r[a.beg..],
                // (the insertions of the row behind have a 0 beside their band)
                behind: [&nm[p + 1..], &ni[p..]],
                row: [&mut bm[a.at..], &mut bi[a.at..]],
                emit,
                room: [t1, t2],
            };
            // nothing follows the last base of the reference
            match (a.n, l_ref - a.beg) {
                (15, 15..) => row.fill(15, 15, &step),
                (n, after) => row.fill(n, n.min(after), &step),
            }
        }
        bi[a.at - 1] = 0.;

        // MAP
        let (fm, fi) = f[(i - 1) * 2 * w..i * 2 * w].split_at(w);
        let row = Posterior {
            mm: n,
            f: [&fm[a.at..], &fi[a.at..]],
            b: [&bm[a.at..], &bi[a.at..]],
            room: [t1, t2],
        };
        let (best, max) = match a.n {
            15 => row.best(15),
            n => row.best(n),
        };
        state[i - 1] = match best {
            Some((j, which)) => ((a.beg + j - 1) as i32) << 2 | i32::from(which),
            None => -1,
        };
        qq[i - 1] = phred(max);
    }
    Ok(pr)
}

/// The transition probabilities, `m[]` of C.
struct Step {
    m0: f64,
    m1: f64,
    m2: f64,
    m3: f64,
    m4: f64,
    m6: f64,
    m8: f64,
}

/// A row of the forward matrix: matches, insertions, deletions.
struct Forward<'a> {
    /// One by the sum of the row before.
    mm: f64,
    e: Emission,
    ns: bool,
    /// The reference from the first cell on.
    r: &'a [f64],
    /// The row before, from the cell in front of the first one on.
    before: [&'a [f64]; 3],
    row: [&'a mut [f64]; 3],
}

impl Forward<'_> {
    /// Fills the `n` cells of the row and gives their sum.
    fn fill(self, n: usize, t: &Step) -> f64 {
        let x = [
            self.mm * t.m0,
            self.mm * t.m3,
            self.mm * t.m6,
            EI * self.mm * t.m1,
            EI * self.mm * t.m4,
        ];
        let [pm, pi, pd] = self.before;
        let [fm, fi, fd] = self.row;
        // (the band of nearly every read: loops of known length)
        if !self.ns
            && n == 15
            && let (Some(pm), Some(pi)) = (pm.first_chunk::<16>(), pi.first_chunk::<16>())
            && let (Some(pd), Some(r)) = (pd.first_chunk::<15>(), self.r.first_chunk::<15>())
            && let (Some(fm), Some(fi)) = (fm.first_chunk_mut(), fi.first_chunk_mut())
            && let Some(fd) = fd.first_chunk_mut()
        {
            forward_15(self.e, r, x, pm, pi, pd, fm, fi);
            return forward_dels(fm, fi, fd, t);
        }
        let (fm, fi, fd) = (&mut fm[..n], &mut fi[..n], &mut fd[..n]);
        self.e.row(fm, self.r, self.ns, |_| 1.);
        forward_any(x, &pm[..=n], &pi[..=n], &pd[..n], fm, fi);
        let mut sum = 0.;
        let mut del = 0.;
        for j in 0..n {
            fd[j] = del;
            sum += fm[j] + fi[j] + del;
            del = t.m2 * fm[j] + t.m8 * del;
        }
        sum
    }
}

// The loops over a row stand in functions of their own: only there does the compiler know that
// the rows are apart from each other, and does two cells at a time.

/// The matches and insertions of a row, from the cells before and above; `fm` comes with the
/// emission probabilities.
#[inline(never)]
fn forward_any(x: [f64; 5], pm: &[f64], pi: &[f64], pd: &[f64], fm: &mut [f64], fi: &mut [f64]) {
    let n = fm.len();
    let (m, i, d) = (&pm[..n], &pi[..n], &pd[..n]);
    for j in 0..n {
        fm[j] *= x[0] * m[j] + x[1] * i[j] + x[2] * d[j];
    }
    let (m, i, fi) = (&pm[1..=n], &pi[1..=n], &mut fi[..n]);
    for j in 0..n {
        fi[j] = x[3] * m[j] + x[4] * i[j];
    }
}

/// The emission probabilities and [`forward_any`] for 15 cells.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn forward_15(
    e: Emission,
    r: &[f64; 15],
    x: [f64; 5],
    pm: &[f64; 16],
    pi: &[f64; 16],
    pd: &[f64; 15],
    fm: &mut [f64; 15],
    fi: &mut [f64; 15],
) {
    let p = e.row_15(r);
    let [x0, x1, x2, x3, x4] = x;
    for j in 0..15 {
        fm[j] = p[j] * (x0 * pm[j] + x1 * pi[j] + x2 * pd[j]);
    }
    for j in 0..15 {
        fi[j] = x3 * pm[j + 1] + x4 * pi[j + 1];
    }
}

/// The deletions and the sum of 15 cells.
#[inline(never)]
fn forward_dels(fm: &[f64; 15], fi: &[f64; 15], fd: &mut [f64; 15], t: &Step) -> f64 {
    let mut sum = 0.;
    let mut del = 0.;
    for j in 0..15 {
        fd[j] = del;
        sum += fm[j] + fi[j] + del;
        del = t.m2 * fm[j] + t.m8 * del;
    }
    sum
}

/// A row of the backward matrix: matches and insertions (nothing outside a row reads its
/// deletions).
struct Backward<'a> {
    /// One by the sum of the forward row.
    n: f64,
    /// The row of the first base.
    first: bool,
    e: Emission,
    ns: bool,
    /// The reference behind the first cell.
    r: &'a [f64],
    /// The matches of the row behind from the cell after the first one on, and its insertions
    /// from the first one on.
    behind: [&'a [f64]; 2],
    row: [&'a mut [f64]; 2],
    emit: &'a mut [f64],
    room: [&'a mut [f64]; 2],
}

impl Backward<'_> {
    /// Fills the `n` cells of the row; `inner` of them have a base of the reference behind
    /// them.
    fn fill(self, n: usize, inner: usize, t: &Step) {
        let [m, i] = self.behind;
        let [bm, bi] = self.row;
        if !self.ns
            && !self.first
            && (n, inner) == (15, 15)
            && let (Some(m), Some(i)) = (m.first_chunk(), i.first_chunk())
            && let (Some(bm), Some(bi)) = (bm.first_chunk_mut(), bi.first_chunk_mut())
            && let Some(r) = self.r.first_chunk()
        {
            backward_15(self.e, r, self.n, t, m, i, bm, bi);
            return;
        }
        let (e1, e4) = (EI * t.m1, EI * t.m4);
        let (bm, bi) = (&mut bm[..n], &mut bi[..n]);
        let [gm, gd] = self.room;
        let (gm, gd) = (&mut gm[..n], &mut gd[..n]);
        let e = &mut self.emit[..n];
        let (m, i) = (&m[..inner], &i[..n]);
        self.e.row(&mut e[..inner], self.r, self.ns, |j| m[j]);
        e[inner..].fill(0.);
        for j in 0..n {
            gm[j] = e[j] * t.m0 + e1 * i[j];
        }
        for j in 0..n {
            gd[j] = e[j] * t.m6;
        }
        for j in 0..n {
            bi[j] = (e[j] * t.m3 + e4 * i[j]) * self.n;
        }
        let mut del = 0.;
        if self.first {
            // y = 0: no deletion in front of the first base
            for j in (0..n).rev() {
                bm[j] = (gm[j] + t.m2 * del) * self.n;
                del = (gd[j] + t.m8 * del) * 0.;
            }
            return;
        }
        // (two cells at a time, so that the next row finds them stored together)
        if n % 2 == 1 {
            bm[n - 1] = (gm[n - 1] + t.m2 * del) * self.n;
            del = gd[n - 1] + t.m8 * del;
        }
        let (gm, gd) = (gm.as_chunks::<2>().0, gd.as_chunks::<2>().0);
        let bm = bm.as_chunks_mut::<2>().0;
        for j in (0..n / 2).rev() {
            let d1 = del;
            let d0 = gd[j][1] + t.m8 * d1;
            del = gd[j][0] + t.m8 * d0;
            bm[j] = [
                (gm[j][0] + t.m2 * d0) * self.n,
                (gm[j][1] + t.m2 * d1) * self.n,
            ];
        }
    }
}

/// 15 cells of a row between the first and the last.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn backward_15(
    e: Emission,
    r: &[f64; 15],
    n: f64,
    t: &Step,
    m: &[f64; 15],
    i: &[f64; 15],
    bm: &mut [f64; 15],
    bi: &mut [f64; 15],
) {
    let (e1, e4) = (EI * t.m1, EI * t.m4);
    let mut p = e.row_15(r);
    for j in 0..15 {
        p[j] *= m[j];
    }
    for j in 0..15 {
        bi[j] = (p[j] * t.m3 + e4 * i[j]) * n;
    }
    // the deletions, from the last cell to the first: what each finds in the cell after it
    let mut after = [0.; 15];
    let mut del = 0.;
    for j in (0..15).rev() {
        after[j] = del;
        del = p[j] * t.m6 + t.m8 * del;
    }
    for j in 0..15 {
        bm[j] = (p[j] * t.m0 + e1 * i[j] + t.m2 * after[j]) * n;
    }
}

/// The posterior of a row.
struct Posterior<'a> {
    mm: f64,
    /// Matches and insertions of the forward and the backward row.
    f: [&'a [f64]; 2],
    b: [&'a [f64]; 2],
    room: [&'a mut [f64]; 2],
}

impl Posterior<'_> {
    /// The most likely of the `n` cells and whether as an insertion, and its probability.
    fn best(self, n: usize) -> (Option<(usize, bool)>, f64) {
        let ([fm, fi], [bm, bi]) = (self.f, self.b);
        if n == 15
            && let (Some(fm), Some(fi)) = (fm.first_chunk(), fi.first_chunk())
            && let (Some(bm), Some(bi)) = (bm.first_chunk(), bi.first_chunk())
        {
            return best_15(self.mm, fm, fi, bm, bi);
        }
        let (fm, fi, bm, bi) = (&fm[..n], &fi[..n], &bm[..n], &bi[..n]);
        let [z1, z2] = self.room;
        let (z1, z2) = (&mut z1[..n], &mut z2[..n]);
        for j in 0..n {
            z1[j] = self.mm * fm[j] * bm[j];
        }
        for j in 0..n {
            z2[j] = self.mm * fi[j] * bi[j];
        }
        let mut sum = 0.;
        let mut max = 0.;
        let mut best = usize::MAX;
        for j in 0..n {
            let zm = if z2[j] > z1[j] { z2[j] } else { z1[j] };
            let more = zm > max;
            max = if more { zm } else { max };
            best = if more { j } else { best };
            sum += z1[j] + z2[j];
        }
        let best = (best < n).then(|| (best, z2[best] > z1[best]));
        (best, max / sum)
    }
}

/// [`Posterior::best`] of 15 cells.
#[inline(never)]
fn best_15(
    mm: f64,
    fm: &[f64; 15],
    fi: &[f64; 15],
    bm: &[f64; 15],
    bi: &[f64; 15],
) -> (Option<(usize, bool)>, f64) {
    let mut z1 = [0.; 15];
    let mut z2 = [0.; 15];
    for j in 0..15 {
        z1[j] = mm * fm[j] * bm[j];
    }
    for j in 0..15 {
        z2[j] = mm * fi[j] * bi[j];
    }
    let mut both = [0.; 15];
    let mut high = [0.; 16];
    for j in 0..15 {
        both[j] = z1[j] + z2[j];
    }
    for j in 0..15 {
        high[j] = if z2[j] > z1[j] { z2[j] } else { z1[j] };
    }
    let mut sum = 0.;
    for &z in &both {
        sum += z;
    }
    // the highest first, then the first cell that has it: the one C's running maximum stops at
    // (what is not a number is never higher, here and there)
    let mut top = [0.; 2];
    for h in high.as_chunks::<2>().0 {
        for k in 0..2 {
            top[k] = if h[k] > top[k] { h[k] } else { top[k] };
        }
    }
    let max = if top[1] > top[0] { top[1] } else { top[0] };
    // (none is above `max`: the first that is not below it)
    let best = high.iter().position(|&h| h >= max && max > 0.);
    let best = best.map(|j| (j, z2.get(j) > z1.get(j)));
    (best, max / sum)
}

/// The quality of a base from the posterior of its best cell: `(int)(-4.343 * log(1 - max) +
/// 0.499)`, 99 for everything above 100. The logarithm is asked for only near the places where
/// the quality changes: the table has the quality of every stretch of numbers (a 32nd of a
/// power of two) that has only one.
fn phred(max: f64) -> u8 {
    const ASK: u8 = 255;
    const FIRST: usize = (1023 - 63) << 5;
    static T: std::sync::OnceLock<Vec<u8>> = std::sync::OnceLock::new();
    let of = |v: f64| {
        let k = c_int(-4.343 * v.ln() + 0.499);
        if k > 100 { 99 } else { k as u8 }
    };
    let left = 1. - max;
    let t = T.get_or_init(|| {
        let edge = |i: usize| f64::from_bits(((FIRST + i) as u64) << 47);
        (0..63 << 5)
            .map(|i| {
                // well inside: no rounding of a logarithm reaches from one to the next
                let high = -4.343 * edge(i).ln() + 0.499 + 1e-6;
                let low = -4.343 * edge(i + 1).ln() + 0.499 - 1e-6;
                if low > 0. && c_int(low) == c_int(high) {
                    of(edge(i))
                } else {
                    ASK
                }
            })
            .collect()
    });
    match t.get(((left.to_bits() >> 47) as usize).wrapping_sub(FIRST)) {
        Some(&k) if k != ASK => k,
        _ => of(left),
    }
}

/// `set_u(u, b, i, k)`.
#[cfg(test)]
fn set_u(b: i32, i: i32, k: i32) -> i32 {
    let mut x = i - b;
    x = if x > 0 { x } else { 0 };
    (k - x + 1) * 3
}

/// [`probaln_glocal`] line by line as C has it, with its matrices, for the tests.
#[cfg(test)]
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn literal_glocal(
    reff: &[u8],
    l_ref: i32,
    query: &[u8],
    l_query: i32,
    iqual: Option<&[u8]>,
    c: &ProbalnPar,
    mut state: Option<&mut [i32]>,
    mut q: Option<&mut [u8]>,
) -> Result<i32, Errno> {
    if l_ref < 0 || !(0..i32::MAX - 2).contains(&l_query) {
        return Err(Errno::Inval);
    }
    if l_ref == 0 || l_query == 0 {
        // C returns here without touching state[] and q[]
        return Ok(0);
    }
    // initialization
    let is_backward = state.is_some() && q.is_some();
    let mut bw = if l_ref > l_query { l_ref } else { l_query };
    if bw > c.bw {
        bw = c.bw;
    }
    if bw < (l_ref - l_query).abs() {
        bw = (l_ref - l_query).abs();
    }
    let bw2 = bw * 2 + 1;
    let i_dim: usize = if bw2 < l_ref {
        bw2 as usize * 3 + 6
    } else {
        l_ref as usize * 3 + 6
    };
    let lq = l_query as usize;
    let Some(cells) = (lq + 1).checked_mul(i_dim) else {
        return Err(Errno::NoMem);
    };
    if cells.checked_mul(8).is_none() {
        return Err(Errno::NoMem);
    }
    // (a long read with a wide band needs more than any PC has, 122 GB for a Nanopore read of
    // HG002: C's `calloc` fails, the read keeps its qualities and the command goes on)
    let mut f: Vec<f64> = zeros(cells).ok_or(Errno::NoMem)?;
    let mut bmat: Vec<f64> = zeros(if is_backward { cells } else { 0 }).ok_or(Errno::NoMem)?;
    let mut s: Vec<f64> = zeros(lq + 2).ok_or(Errno::NoMem)?;
    let q2p = qual2prob();
    let mut qual: Vec<f32> = zeros(lq).ok_or(Errno::NoMem)?;
    for (i, v) in qual.iter_mut().enumerate() {
        *v = q2p[usize::from(iqual.map_or(30, |iq| iq[i]))];
    }
    let rf = |k: i32| reff[k as usize];
    let qy = |i: i32| query[i as usize];

    // initialize transition probability
    let s_m = 1. / f64::from(2 * l_query + 2);
    let s_i = s_m;
    let mut m = [0f64; 9];
    m[0] = f64::from(1f32 - c.d - c.d) * (1. - s_m);
    m[1] = f64::from(c.d) * (1. - s_m);
    m[2] = m[1];
    m[3] = f64::from(1f32 - c.e) * (1. - s_i);
    m[4] = f64::from(c.e) * (1. - s_i);
    m[5] = 0.;
    m[6] = f64::from(1f32 - c.e);
    m[7] = 0.;
    m[8] = f64::from(c.e);
    // float / int: float arithmetic
    let b_m = f64::from((1f32 - c.d) / l_ref as f32);
    let b_i = f64::from(c.d / l_ref as f32);

    // forward
    // f[0]
    let k0 = set_u(bw, 0, 0) as usize;
    f[k0] = 1.;
    s[0] = 1.;
    {
        // f[1]
        let fi = i_dim;
        let beg = 1;
        let end = if l_ref < bw + 1 { l_ref } else { bw + 1 };
        let mut sum = 0.;
        let mut k = beg;
        while k <= end {
            let e = if rf(k - 1) > 3 || qy(0) > 3 {
                1.
            } else if rf(k - 1) == qy(0) {
                1. - f64::from(qual[0])
            } else {
                f64::from(qual[0]) * EM
            };
            let u = set_u(bw, 1, k) as usize;
            f[fi + u] = e * b_m;
            f[fi + u + 1] = EI * b_i;
            sum += f[fi + u] + f[fi + u + 1];
            k += 1;
        }
        s[1] = sum;
    }
    // f[2..l_query]
    for i in 2..=l_query {
        let fi = i as usize * i_dim;
        let fi1 = (i - 1) as usize * i_dim;
        let qli = f64::from(qual[(i - 1) as usize]);
        let qyi = qy(i - 1);
        let mut beg = 1;
        let mut end = l_ref;
        let x = i - bw;
        beg = if beg > x { beg } else { x };
        let x = i + bw;
        end = if end < x { end } else { x };
        let e_tab = [qli * EM, 1. - qli, 1., 1.];
        let mm = 1. / s[(i - 1) as usize];
        let xm = [
            mm * m[0],
            mm * m[3],
            mm * m[6],
            EI * mm * m[1],
            EI * mm * m[4],
        ];
        let u = set_u(bw, i, beg) as usize;
        let v11 = set_u(bw, i - 1, beg - 1) as usize;
        let mut xi = fi + u;
        let mut yi = fi1 + v11;
        let mut l_x0 = m[2] * f[xi];
        let mut l_x2 = m[8] * f[xi + 2];
        let mut sum = 0.;
        let mut k = beg;
        while k <= end {
            let r = rf(k - 1);
            let cond = usize::from(r > 3 || qyi > 3) * 2 + usize::from(r == qyi);
            let z0 = xm[0] * f[yi];
            let z1 = xm[1] * f[yi + 1];
            let z2 = xm[2] * f[yi + 2];
            let z3 = xm[3] * f[yi + 3];
            let z4 = xm[4] * f[yi + 4];
            f[xi] = e_tab[cond] * (z0 + z1 + z2);
            f[xi + 1] = z3 + z4;
            f[xi + 2] = l_x0 + l_x2;
            sum += f[xi] + f[xi + 1] + f[xi + 2];
            l_x0 = m[2] * f[xi];
            l_x2 = m[8] * f[xi + 2];
            k += 1;
            xi += 3;
            yi += 3;
        }
        s[i as usize] = sum;
    }
    {
        // f[l_query+1]
        let mm = 1. / s[lq];
        let mut sum = 0.;
        for k in 1..=l_ref {
            let u = set_u(bw, l_query, k);
            if u < 3 || u as usize >= i_dim {
                continue;
            }
            let u = u as usize;
            sum += mm * f[lq * i_dim + u] * s_m + mm * f[lq * i_dim + u + 1] * s_i;
        }
        s[lq + 1] = sum;
    }
    let pr;
    {
        // compute likelihood
        let mut p = 1.;
        let mut pr1 = 0.;
        for i in 0..=lq + 1 {
            p *= s[i];
            if p < 1e-100 {
                pr1 += -4.343 * p.ln();
                p = 1.;
            }
        }
        pr1 += -4.343 * (p * f64::from(l_ref) * f64::from(l_query)).ln();
        pr = c_int(pr1 + 0.499);
        if !is_backward {
            return Ok(pr);
        }
    }
    let b = &mut bmat;
    // backward
    // b[l_query] (b[l_query+1][0]=1 and thus \tilde{b}[][]=1/s[l_query+1])
    for k in 1..=l_ref {
        let bi = lq * i_dim;
        let u = set_u(bw, l_query, k);
        if u < 3 || u as usize >= i_dim {
            continue;
        }
        let u = u as usize;
        b[bi + u] = s_m / s[lq] / s[lq + 1];
        b[bi + u + 1] = s_i / s[lq] / s[lq + 1];
    }
    // b[l_query-1..1]
    let mut i = l_query - 1;
    while i >= 1 {
        let mut beg = 1;
        let mut end = l_ref;
        let bi = i as usize * i_dim;
        let bi1 = (i + 1) as usize * i_dim;
        let y = if i > 1 { 1. } else { 0. };
        let qli1 = f64::from(qual[i as usize]);
        let qyi1 = qy(i);
        let x = i - bw;
        beg = if beg > x { beg } else { x };
        let x = i + bw;
        end = if end < x { end } else { x };
        let e_tab = [qli1 * EM, 1. - qli1, 1., 1.];
        let u = set_u(bw, i, end) as usize;
        let v10 = set_u(bw, i + 1, end) as usize;
        let mut xi = bi + u;
        let mut yi = bi1 + v10;
        let mut xi_5 = b[xi + 5];
        let e1 = EI * m[1];
        let e4 = EI * m[4];
        let n = 1. / s[i as usize];
        let mut k = end;
        while k >= beg {
            let e = if k >= l_ref {
                0.
            } else {
                let r = rf(k);
                e_tab[usize::from(r > 3 || qyi1 > 3) * 2 + usize::from(r == qyi1)] * b[yi + 3]
            };
            b[xi + 1] = e * m[3] + e4 * b[yi + 1];
            b[xi] = e * m[0] + e1 * b[yi + 1] + m[2] * xi_5;
            b[xi + 2] = (e * m[6] + m[8] * xi_5) * y;
            // bi[u+2] from this iter becomes bi[v01+2] in the next iter
            xi_5 = b[xi + 2];
            // rescale
            b[xi + 1] *= n;
            b[xi] *= n;
            b[xi + 2] *= n;
            k -= 1;
            // the pointers step back by 3; at the last iteration they may leave the row
            xi = xi.wrapping_sub(3);
            yi = yi.wrapping_sub(3);
        }
        i -= 1;
    }
    {
        // b[0]
        let beg = 1;
        let end = if l_ref < bw + 1 { l_ref } else { bw + 1 };
        let mut sum = 0.;
        let mut k = end;
        while k >= beg {
            let e = if rf(k - 1) > 3 || qy(0) > 3 {
                1.
            } else if rf(k - 1) == qy(0) {
                1. - f64::from(qual[0])
            } else {
                f64::from(qual[0]) * EM
            };
            let u = set_u(bw, 1, k);
            k -= 1;
            if u < 3 || u as usize >= i_dim {
                continue;
            }
            let u = u as usize;
            sum += e * b[i_dim + u] * b_m + EI * b[i_dim + u + 1] * b_i;
        }
        let k = set_u(bw, 0, 0) as usize;
        b[k] = sum / s[0];
    }
    // MAP
    for i in 1..=l_query {
        let mut sum = 0.;
        let fi = i as usize * i_dim;
        let bi = i as usize * i_dim;
        let mut max = 0.;
        let mut beg = 1;
        let mut end = l_ref;
        let mut max_k: i32 = -1;
        let x = i - bw;
        beg = if beg > x { beg } else { x };
        let x = i + bw;
        end = if end < x { end } else { x };
        let mm = 1. / s[i as usize];
        let mut u = set_u(bw, i, beg) as usize;
        let mut k = beg;
        while k <= end {
            let z1 = mm * f[fi + u] * b[bi + u];
            let z2 = mm * f[fi + u + 1] * b[bi + u + 1];
            let which = i32::from(z2 > z1);
            let zm = if which != 0 { z2 } else { z1 };
            if zm > max {
                max = zm;
                max_k = ((k - 1) << 2) | which;
            }
            sum += z1 + z2;
            k += 1;
            u += 3;
        }
        max /= sum;
        if let Some(st) = state.as_deref_mut() {
            st[(i - 1) as usize] = max_k;
        }
        if let Some(qq) = q.as_deref_mut() {
            let k = c_int(-4.343 * (1. - max).ln() + 0.499);
            qq[(i - 1) as usize] = if k > 100 { 99 } else { k as u8 };
        }
    }
    Ok(pr)
}

#[cfg(test)]
mod tests {
    use super::{KEPT, ProbalnPar, ROOM, literal_glocal, probaln_glocal};
    use crate::log::Errno;

    /// Numbers for the tests (xorshift).
    struct Rng(u64);

    impl Rng {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as usize % n
        }
    }

    type Glocal = fn(
        &[u8],
        i32,
        &[u8],
        i32,
        Option<&[u8]>,
        &ProbalnPar,
        Option<&mut [i32]>,
        Option<&mut [u8]>,
    ) -> Result<i32, Errno>;

    /// A read that asks for more than what is kept finds nothing kept: near the limit of the
    /// memory it would lose its BAQ for the reads before it.
    #[test]
    fn a_large_read_gets_the_memory_of_the_small_ones() {
        let par = ProbalnPar {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        let kept = || ROOM.with(|r| r.borrow().f.capacity() + r.borrow().r.capacity());
        let read = |lq: usize, bw: i32| {
            let bases = vec![1u8; lq];
            let (mut state, mut q) = (vec![0; lq], vec![0; lq]);
            let l = lq as i32;
            let par = ProbalnPar { bw, ..par };
            let r = probaln_glocal(
                &bases,
                l,
                &bases,
                l,
                None,
                &par,
                Some(&mut state),
                Some(&mut q),
            );
            assert!(r.is_ok());
        };
        read(200, 10);
        assert!(kept() > 0);
        // (1701 rows of 5106 numbers)
        const { assert!(1701 * 5106 * 8 > KEPT) };
        read(1700, 1700);
        assert_eq!(kept(), 0);
    }

    /// Score, states and qualities are those of the literal code, for alignments of every
    /// shape: short and long, a band wider than the read or than the reference, a reference
    /// longer or shorter than the read, `N`s, qualities that are 0 or the same everywhere,
    /// probabilities that make the sums run out of numbers.
    #[test]
    fn the_rows_give_what_the_matrices_give() {
        let mut g = Rng(20_274_300);
        let mut finite = 0;
        for round in 0..6000 {
            let lq = match round % 5 {
                0 => 1 + g.below(12),
                4 => 1 + g.below(700),
                _ => 1 + g.below(160),
            };
            let lr = match round % 7 {
                0 => 1 + g.below(12),
                1 => 1 + g.below(lq * 2),
                _ => (lq + g.below(24)).saturating_sub(8).max(1),
            };
            let codes = if round % 3 == 0 { 7 } else { 4 };
            let reff: Vec<u8> = (0..lr).map(|_| g.below(codes) as u8).collect();
            // a read that follows the reference, with changes
            let wild = g.below(4) * 10;
            let shift = g.below(5);
            let query: Vec<u8> = (0..lq)
                .map(|i| match reff.get(i + shift) {
                    Some(&r) if g.below(100) >= wild => r,
                    _ => g.below(codes) as u8,
                })
                .collect();
            let flat = [0u8, 1, 40, 93, 255][g.below(5)];
            let quals: Vec<u8> = (0..lq)
                .map(|_| match round % 4 {
                    0 => flat,
                    1 => g.below(256) as u8,
                    _ => 2 + g.below(40) as u8,
                })
                .collect();
            let c = match round % 6 {
                0 => ProbalnPar {
                    d: 1e-7,
                    e: 0.1,
                    bw: g.below(30) as i32,
                },
                1 => ProbalnPar {
                    d: 0.5,
                    e: 1.0,
                    bw: g.below(400) as i32 - 3,
                },
                2 => ProbalnPar {
                    d: 0.0,
                    e: 0.0,
                    bw: 7,
                },
                _ => ProbalnPar {
                    d: 0.001,
                    e: 0.1,
                    bw: 7 + g.below(9) as i32,
                },
            };
            let iqual = (round % 11 != 0).then_some(quals.as_slice());
            let run = |f: Glocal, with: bool| {
                let (mut st, mut q) = (vec![-7i32; lq], vec![77u8; lq]);
                let (lr, lq) = (lr as i32, lq as i32);
                let (a, b) = if with {
                    (Some(st.as_mut_slice()), Some(q.as_mut_slice()))
                } else {
                    (None, None)
                };
                let r = f(&reff, lr, &query, lq, iqual, &c, a, b);
                (r, st, q)
            };
            let want = run(literal_glocal, true);
            let got = run(probaln_glocal, true);
            assert_eq!(got, want, "round {round} {lq} {lr} {c:?}");
            assert_eq!(run(probaln_glocal, false).0, want.0, "round {round}");
            finite += usize::from(want.0 != Ok(i32::MIN));
        }
        // both kinds were there
        assert!((3000..6000).contains(&finite), "{finite}");
    }

    /// The table and the logarithm agree: on random probabilities of every size, on both sides
    /// of every stretch of the table, and on what is no probability.
    #[test]
    fn the_quality_table_is_the_logarithm() {
        let plain = |max: f64| {
            let k = crate::cnum::c_int(-4.343 * (1. - max).ln() + 0.499);
            if k > 100 { 99 } else { k as u8 }
        };
        let mut g = Rng(20_274_301);
        let ask = |max: f64| assert_eq!(super::phred(max), plain(max), "{max:e}");
        for _ in 0..400_000 {
            let u = g.below(1 << 52) as f64 / (1u64 << 52) as f64;
            ask(1. - u);
            ask(1. - u * 10f64.powi(-(g.below(17) as i32)));
        }
        for i in 0..=64 * 32 {
            let edge = f64::from_bits(((1023 - 63) * 32 + i) << 47);
            for by in [-2, -1, 0, 1, 2] {
                ask(1. - f64::from_bits(edge.to_bits().wrapping_add_signed(by)));
            }
        }
        for v in [0., 1., 2., 1e300, f64::NAN, f64::INFINITY] {
            ask(v);
            ask(-v);
        }
    }

    /// A band that does not fit the memory (real Nanopore reads: 122 GB) is an error for the
    /// caller, who goes on without BAQ, and never the end of the program.
    #[test]
    fn a_band_without_room_is_an_error() {
        let c = ProbalnPar {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        let (reff, query) = (vec![0u8; 4000], vec![0u8; 900]);
        let run = || {
            let (mut st, mut q) = (vec![0i32; 900], vec![0u8; 900]);
            probaln_glocal(
                &reff,
                4000,
                &query,
                900,
                None,
                &c,
                Some(&mut st),
                Some(&mut q),
            )
        };
        assert!(run().is_ok());
        assert_eq!(crate::room::limit::with(1 << 20, run), Err(Errno::NoMem));
    }
}
