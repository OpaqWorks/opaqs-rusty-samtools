//! `fqzcomp_qual.c` (htscodecs 1.6.7 as bundled in htslib 1.25): the fqzcomp quality codec
//! of CRAM 3.1 (block method 7), decode and encode, byte for byte. The range coder and the
//! adaptive frequency models are those of `c_range_coder.h` and `c_simple_model.h`, shared
//! with [`super::arith`].
//!
//! The encoder takes the per-record quality lengths and BAM flags C reads from the slice
//! (`fqz_slice`): CRAM passes the distance from one record's qualities to the next and
//! `bam_flag` (cram_io.c 1552-1566). `vers` is the CRAM major version (3 reverses the
//! qualities of reverse-strand reads, 4 does not), `strat` the preset (0 to 3, CRAM's
//! FQZ, FQZ_b, FQZ_c, FQZ_d; 4 and above are C's all-zero custom row).
//!
//! Only `fqz_qual_stats` with `one_param == -1` is ported (the only value
//! `fqz_pick_parameters` passes; the others serve the test program's manual parameters).

use super::arith::{Dec, Enc, Model};
use super::varint::{var_get_u32, var_put_u32};
use super::{CodecError, R, rd, wr, zeroed};
use std::f64::consts::LN_2;

/// `CTX_SIZE` (16 context bits).
const CTX_SIZE: usize = 1 << 16;
/// `QMAX`: the quality alphabet of the models.
const QMAX: usize = 256;
/// `FQZ_FREVERSE` and `FQZ_FREAD2` (fqzcomp_qual.h 44-45), the BAM flag bits C reads.
pub const FQZ_FREVERSE: u32 = 16;
/// See [`FQZ_FREVERSE`].
pub const FQZ_FREAD2: u32 = 128;
/// `FQZ_VERS`.
const FQZ_VERS: u32 = 5;
const GFLAG_MULTI_PARAM: u32 = 1;
const GFLAG_HAVE_STAB: u32 = 2;
const GFLAG_DO_REV: u32 = 4;
const PFLAG_DO_DEDUP: u32 = 2;
const PFLAG_DO_LEN: u32 = 4;
const PFLAG_DO_SEL: u32 = 8;
const PFLAG_HAVE_QMAP: u32 = 16;
const PFLAG_HAVE_PTAB: u32 = 32;
const PFLAG_HAVE_DTAB: u32 = 64;
const PFLAG_HAVE_QTAB: u32 = 128;
const INT_MAX: u32 = i32::MAX as u32;
/// `NP` of `fqz_qual_stats`: positions are binned by `remaining & 31`.
const NP: usize = 32;

/// `strat_opts` (fqzcomp_qual.c 195-202): qbits qshift pbits pshift dbits dshift qloc sloc
/// ploc dloc do_r2 do_qa.
const STRAT_OPTS: [[i32; 12]; 5] = [
    [10, 5, 4, -1, 2, 1, 0, 14, 10, 14, 0, -1],
    [8, 5, 7, 0, 0, 0, 0, 14, 8, 14, 1, -1],
    [12, 6, 2, 0, 2, 3, 0, 9, 12, 14, 0, 0],
    [12, 6, 0, 0, 0, 0, 0, 12, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
];

/// `dsqr` of `fqz_pick_parameters` (743-748).
const DSQR: [u32; 64] = [
    0, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5,
    5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
];

/// `fqz_param`.
#[derive(Clone)]
struct Param {
    context: u16,
    pflags: u32,
    do_sel: u32,
    do_dedup: u32,
    store_qmap: u32,
    fixed_len: u32,
    use_qtab: u32,
    use_dtab: u32,
    use_ptab: u32,
    qbits: u32,
    qloc: u32,
    pbits: u32,
    ploc: u32,
    dbits: u32,
    dloc: u32,
    sloc: u32,
    max_sym: i32,
    nsym: i32,
    max_sel: i32,
    qmap: [u32; 256],
    qtab: [u32; 256],
    ptab: [u32; 1024],
    dtab: [u32; 256],
    qshift: i32,
    pshift: i32,
    dshift: i32,
    qmask: u32,
    do_r2: i32,
    do_qa: i32,
}

impl Param {
    /// `calloc(1, sizeof(fqz_param))`.
    fn zero() -> Self {
        Param {
            context: 0,
            pflags: 0,
            do_sel: 0,
            do_dedup: 0,
            store_qmap: 0,
            fixed_len: 0,
            use_qtab: 0,
            use_dtab: 0,
            use_ptab: 0,
            qbits: 0,
            qloc: 0,
            pbits: 0,
            ploc: 0,
            dbits: 0,
            dloc: 0,
            sloc: 0,
            max_sym: 0,
            nsym: 0,
            max_sel: 0,
            qmap: [0; 256],
            qtab: [0; 256],
            ptab: [0; 1024],
            dtab: [0; 256],
            qshift: 0,
            pshift: 0,
            dshift: 0,
            qmask: 0,
            do_r2: 0,
            do_qa: 0,
        }
    }
}

/// `fqz_gparams`.
struct Gparams {
    gflags: u32,
    nparam: usize,
    max_sel: i32,
    stab: [u32; 256],
    max_sym: i32,
    p: Vec<Param>,
}

/// `fqz_state` (the fields C reads).
#[derive(Default)]
struct State {
    qctx: u32,
    p: u32,
    delta: u32,
    prevq: u32,
    s: u32,
    first_len: u32,
    last_len: u32,
    rec: usize,
    ctx: u32,
}

/// `fqz_model`: the 65,536 quality models are made on first use (C initialises them all
/// to the same state up front; a model nobody touches is never seen).
struct Models {
    idx: Vec<u32>,
    arena: Vec<Model>,
    qual_syms: usize,
    len: [Model; 4],
    revcomp: Model,
    sel: Option<Model>,
    dup: Model,
}

impl Models {
    /// `fqz_create_models` (320-338): `sel` exists only when `gp->max_sel > 0`.
    fn new(gp: &Gparams) -> R<Self> {
        let qual_syms = usize::try_from(gp.max_sym + 1).map_err(|_| BAD_MODEL)?;
        if qual_syms > QMAX {
            return Err(BAD_MODEL);
        }
        let sel = if gp.max_sel > 0 {
            let n = usize::try_from(gp.max_sel + 1).map_err(|_| BAD_MODEL)?;
            if n > 256 {
                // SIMPLE_MODEL(256,_init) with more symbols than the model has
                return Err(CodecError::Undefined(
                    "selector model initialised with more than 256 symbols",
                ));
            }
            Some(Model::new(256, n))
        } else {
            None
        };
        Ok(Models {
            idx: vec![u32::MAX; CTX_SIZE],
            arena: Vec::new(),
            qual_syms,
            len: [
                Model::new(256, 256),
                Model::new(256, 256),
                Model::new(256, 256),
                Model::new(256, 256),
            ],
            revcomp: Model::new(2, 2),
            sel,
            dup: Model::new(2, 2),
        })
    }

    /// `&model->qual[ctx]`.
    #[inline]
    fn qual(&mut self, ctx: usize) -> &mut Model {
        let mut k = self.idx[ctx];
        if k == u32::MAX {
            k = self.arena.len() as u32;
            self.idx[ctx] = k;
            self.arena.push(Model::new(QMAX, self.qual_syms));
        }
        &mut self.arena[k as usize]
    }

    /// Brings the model of a context that is needed next out of memory while the processor is
    /// busy with the one before it. The models are far more than the caches hold.
    #[inline]
    fn fetch(&self, ctx: usize) {
        if let Some(m) = self.arena.get(self.idx[ctx] as usize) {
            std::hint::black_box(m.first());
        }
    }

    /// `&model->sel`, which C leaves uninitialised when `gp->max_sel` is 0.
    fn sel(&mut self) -> R<&mut Model> {
        self.sel.as_mut().ok_or(CodecError::Undefined(
            "selector model never initialised (max_sel 0)",
        ))
    }
}

const BAD_MODEL: CodecError = CodecError::Undefined("quality model with more than 256 symbols");

/// `fqz_update_ctx` (344-386); the table shifts are folded in already.
#[inline]
fn update_ctx(pm: &Param, st: &mut State, q: u32) -> usize {
    st.qctx = (st.qctx << pm.qshift).wrapping_add(pm.qtab[q as usize]);
    let mut last = (st.qctx & pm.qmask) << pm.qloc;
    last = last.wrapping_add(pm.ptab[st.p.min(1023) as usize]);
    last = last.wrapping_add(pm.dtab[st.delta.min(255) as usize]);
    last = last.wrapping_add(st.s << pm.sloc);
    st.delta = st.delta.wrapping_add(u32::from(st.prevq != q));
    st.prevq = q;
    st.p = st.p.wrapping_sub(1);
    (last & (CTX_SIZE as u32 - 1)) as usize
}

// ---------------------------------------------------------------------------------------
// the stored tables

/// `store_array` (102-144): run lengths of the values 0, 1, 2, ... then a run-length pass
/// over those. The tables C stores (`stab`, `ptab`, `dtab`) never decrease.
fn store_array(out: &mut [u8], at: usize, array: &[u32]) -> R<usize> {
    let size = array.len();
    let mut tmp = [0u8; 2048];
    let (mut i, mut j, mut k) = (0usize, 0u32, 0usize);
    while i < size {
        let start = i;
        while i < size && array[i] == j {
            i += 1;
        }
        let mut run_len = i - start;
        loop {
            let r = run_len.min(255);
            *tmp.get_mut(k).ok_or(super::OOB_WRITE)? = r as u8;
            k += 1;
            run_len -= r;
            if r != 255 {
                break;
            }
        }
        j += 1;
        if j > 1 << 20 {
            // a table that decreases: C counts j up for ever and runs off tmp[]
            return Err(super::OOB_WRITE);
        }
    }
    let mut last = -1i32;
    let (mut i, mut j) = (0usize, 0usize);
    while j < k {
        let v = tmp[j];
        j += 1;
        wr(out, at + i, v)?;
        if i32::from(v) == last {
            let n = j;
            while j < k && i32::from(tmp[j]) == last {
                j += 1;
            }
            i += 1;
            wr(out, at + i, (j - n) as u8)?;
        } else {
            last = i32::from(v);
        }
        i += 1;
    }
    Ok(i)
}

/// `read_array` (146-190): the bytes used, or -1.
fn read_array(inp: &[u8], array: &mut [u32], size: i32) -> i32 {
    let mut r = [0u8; 1024];
    let size = size.min(1024);
    let in_size = inp.len();
    let (mut i, mut j, mut z) = (0usize, 0usize, 0i32);
    let mut last = -1i32;
    while z < size && i < in_size {
        let run = i32::from(inp[i]);
        r[j] = run as u8;
        j += 1;
        z += run;
        if run == last {
            if i + 1 >= in_size {
                return -1;
            }
            i += 1;
            let mut copy = i32::from(inp[i]);
            z += run * copy;
            loop {
                let c = copy;
                copy -= 1;
                if c == 0 || z > size || j >= 1024 {
                    break;
                }
                r[j] = run as u8;
                j += 1;
            }
        }
        if j >= 1024 {
            return -1;
        }
        last = run;
        i += 1;
    }
    let nb = i as i32;
    let r_max = j;
    let (mut v, mut j, mut z) = (0u32, 0usize, 0usize);
    let size = size as usize;
    while j < size {
        let mut run_len = 0i32;
        let mut run_part;
        if z >= r_max {
            return -1;
        }
        loop {
            run_part = i32::from(r[z]);
            z += 1;
            run_len += run_part;
            if !(run_part == 255 && z < r_max) {
                break;
            }
        }
        if run_part == 255 {
            return -1;
        }
        while run_len != 0 && j < size {
            run_len -= 1;
            array[j] = v;
            j += 1;
        }
        v += 1;
    }
    nb
}

// ---------------------------------------------------------------------------------------
// the encoder's statistics and parameters

/// `fqz_qual_stats` (392-672) with `one_param == -1`. Sets `nsym`, `max_sym`, `do_dedup`,
/// `do_sel`, `max_sel` and may move the context bits; may put selectors in `flags >> 16`.
fn qual_stats(
    lens: &[u32],
    flags: &mut [u32],
    input: &[u8],
    pm: &mut Param,
    qhist: &mut [u32; 256],
) {
    let n = lens.len();
    let in_size = input.len();
    let mut qhistb = vec![[0u32; 256]; NP];
    let mut qhist1 = vec![[0u32; 256]; NP];
    let mut qhist2 = vec![[0u32; 256]; NP];
    let mut t1 = [0u64; NP];
    let mut t2 = [0u64; NP];
    let mut avg = vec![0u32; 2560];

    let mut num_rec = 0i32;
    let mut max_sel = 0i32;
    let mut has_r2 = false;
    for &f in flags.iter() {
        num_rec += 1;
        if max_sel < (f >> 16) as i32 {
            max_sel = (f >> 16) as i32;
        }
        if f & FQZ_FREAD2 != 0 {
            has_r2 = true;
        }
    }

    let mut avg_qual = vec![0i32; n + 1];
    let (mut rec, mut i) = (0usize, 0usize);
    let mut last_len = 0i32;
    let mut do_dedup = 0i32;
    while i < in_size {
        let (mut j, dir) = if rec < n {
            let j = lens[rec] as usize;
            if i > 0
                && j as u64 == i64::from(last_len) as u64
                && input[i - last_len as usize..i] == input[i..i + j]
            {
                do_dedup += 1;
            }
            (j, flags[rec] & FQZ_FREAD2 != 0)
        } else {
            (in_size - i, false)
        };
        last_len = j as i32;
        let (qh, th) = if dir {
            (&mut qhist2, &mut t2)
        } else {
            (&mut qhist1, &mut t1)
        };
        let mut tot = 0u32;
        while i < in_size && j > 0 {
            let q = usize::from(input[i]);
            tot = tot.wrapping_add(u32::from(input[i]));
            qhist[q] += 1;
            qhistb[j & (NP - 1)][q] += 1;
            qh[j & (NP - 1)][q] += 1;
            th[j & (NP - 1)] += 1;
            i += 1;
            j -= 1;
        }
        let tot = if last_len != 0 {
            ((f64::from(tot) * 10.0) / f64::from(last_len) + 0.5) as u32
        } else {
            0
        };
        avg_qual[rec] = tot as i32;
        avg[tot.min(2559) as usize] += 1;
        rec += 1;
    }
    // size_t division of the records seen by the duplicates found
    pm.do_dedup = u32::from((rec as u64 + 1) / ((i64::from(do_dedup) + 1) as u64) < 500);

    pm.max_sym = 0;
    pm.nsym = 0;
    for (k, &c) in qhist.iter().enumerate() {
        if c != 0 {
            pm.max_sym = k as i32;
            pm.nsym += 1;
        }
    }

    if pm.do_qa != 0 {
        let (qf0, qf1, qf2) = if pm.nsym > 8 {
            (0.2, 0.5, 0.8)
        } else {
            (0.05, 0.22, 0.60)
        };
        let nr = f64::from(num_rec);
        let mut total = 0i32;
        let mut k = 0usize;
        // a bin where a loop stops is added again by the next loop (C as written)
        while k < 2560 {
            total = total.wrapping_add(avg[k] as i32);
            if f64::from(total) > qf0 * nr {
                break;
            }
            avg[k] = 0;
            k += 1;
        }
        while k < 2560 {
            total = total.wrapping_add(avg[k] as i32);
            if f64::from(total) > qf1 * nr {
                break;
            }
            avg[k] = 1;
            k += 1;
        }
        while k < 2560 {
            total = total.wrapping_add(avg[k] as i32);
            if f64::from(total) > qf2 * nr {
                break;
            }
            avg[k] = 2;
            k += 1;
        }
        while k < 2560 {
            avg[k] = 3;
            k += 1;
        }

        let mut qbin4 = vec![vec![[0i32; 256]; NP]; 4];
        let mut qbin2 = vec![vec![[0i32; 256]; NP]; 2];
        let mut qbin1 = vec![[0i32; 256]; NP];
        let mut qcnt4 = [[0i32; NP]; 4];
        let mut qcnt2 = [[0i32; NP]; 4];
        let mut qcnt1 = [0i32; NP];
        let (mut rec, mut i) = (0usize, 0usize);
        while i < in_size {
            if rec & 7 != 0 && rec < n {
                // subsample for speed
                i += lens[rec] as usize;
                rec += 1;
                continue;
            }
            let mut j = if rec < n {
                lens[rec] as usize
            } else {
                in_size - i
            };
            let tot = avg_qual[rec] as u32;
            let qb4 = avg[tot.min(2559) as usize] as usize;
            let qb2 = qb4 / 2;
            while i < in_size && j > 0 {
                let x = j & (NP - 1);
                let q = usize::from(input[i]);
                qbin4[qb4][x][q] += 1;
                qcnt4[qb4][x] += 1;
                qbin2[qb2][x][q] += 1;
                qcnt2[qb2][x] += 1;
                qbin1[x][q] += 1;
                qcnt1[x] += 1;
                i += 1;
                j -= 1;
            }
            rec += 1;
        }

        let term =
            |b: i32, c: i32| f64::from(b) * super::utils::fast_log(f64::from(b) / f64::from(c));
        let (mut e1, mut e2, mut e4) = (0f64, 0f64, 0f64);
        for j in 0..NP {
            for q in 0..256 {
                if qbin1[j][q] != 0 {
                    e1 += term(qbin1[j][q], qcnt1[j]);
                }
                if qbin2[0][j][q] != 0 {
                    e2 += term(qbin2[0][j][q], qcnt2[0][j]);
                }
                if qbin2[1][j][q] != 0 {
                    e2 += term(qbin2[1][j][q], qcnt2[1][j]);
                }
                for b in 0..4 {
                    if qbin4[b][j][q] != 0 {
                        e4 += term(qbin4[b][j][q], qcnt4[b][j]);
                    }
                }
            }
        }
        e1 /= -LN_2 / 8.0;
        e2 /= -LN_2 / 8.0;
        e4 /= -LN_2 / 8.0;

        let nrec = n as i32;
        let qm = if pm.do_qa > 0 { 1.0 } else { 0.98 };
        let n4 = f64::from(nrec / 4);
        let n8 = f64::from(nrec / 8);
        if (pm.do_qa == -1 || pm.do_qa >= 4) && e4 + n4 < e2 * qm + n8 && e4 + n4 < e1 * qm {
            for k in 0..n {
                flags[k] |= avg[(avg_qual[k] as u32).min(2559) as usize] << 16;
            }
            pm.do_sel = 1;
            max_sel = 3;
        } else if (pm.do_qa == -1 || pm.do_qa >= 2) && e2 + n8 < e1 * qm {
            for k in 0..n {
                flags[k] |= (avg[(avg_qual[k] as u32).min(2559) as usize] >> 1) << 16;
            }
            pm.do_sel = 1;
            max_sel = 1;
        }

        if pm.do_qa == -1 {
            // assume qual, pos, delta in that order
            if pm.pbits > 0 && pm.dbits > 0 {
                pm.sloc = pm.dloc.wrapping_sub(1);
                pm.pbits -= 1;
                pm.dbits -= 1;
                pm.dloc += 1;
            } else if pm.dbits >= 2 {
                pm.sloc = pm.dloc;
                pm.dbits -= 2;
                pm.dloc += 2;
            } else if pm.qbits >= 2 {
                pm.qbits -= 2;
                pm.ploc = pm.ploc.wrapping_sub(2);
                pm.sloc = (16 - 2 - pm.do_r2) as u32;
                if pm.qbits == 6 && pm.qshift == 5 {
                    pm.qbits -= 1;
                }
            }
            pm.do_qa = 4;
        }
    }

    if has_r2 || pm.do_r2 != 0 {
        let (mut e1, mut e2) = (0f64, 0f64);
        for j in 0..NP {
            if t1[j] == 0 || t2[j] == 0 {
                continue;
            }
            for q in 0..256 {
                if qhistb[j][q] == 0 {
                    continue;
                }
                let b = f64::from(qhistb[j][q]);
                e1 -= b * (b / (t1[j] + t2[j]) as f64).ln();
                if qhist1[j][q] != 0 {
                    let h = f64::from(qhist1[j][q]);
                    e2 -= h * (h / t1[j] as f64).ln();
                }
                if qhist2[j][q] != 0 {
                    let h = f64::from(qhist2[j][q]);
                    e2 -= h * (h / t2[j] as f64).ln();
                }
            }
        }
        e1 /= LN_2 * 8.0;
        e2 /= LN_2 * 8.0;
        let qm = if pm.do_r2 > 0 { 1.0 } else { 0.95 };
        if e2 + f64::from(8 + n as i32 / 8) < e1 * qm {
            for f in flags.iter_mut() {
                let sel = (*f >> 16) as i32;
                *f = (*f & 0xffff)
                    | if *f & FQZ_FREAD2 != 0 {
                        ((sel * 2 + 1) << 16) as u32
                    } else {
                        ((sel * 2) << 16) as u32
                    };
                if max_sel < (*f >> 16) as i32 {
                    max_sel = (*f >> 16) as i32;
                }
            }
        }
    }

    if max_sel > 0 {
        pm.do_sel = 1;
        pm.max_sel = max_sel;
    }
}

/// `fqz_pick_parameters` (735-924).
fn pick_parameters(
    vers: i32,
    strat: usize,
    lens: &mut [u32],
    flags: &mut [u32],
    input: &[u8],
) -> Gparams {
    let strat = strat.min(STRAT_OPTS.len() - 1);
    let in_size = input.len();
    let mut gp = Gparams {
        gflags: if vers == 3 { GFLAG_DO_REV } else { 0 },
        nparam: 1,
        max_sel: 0,
        stab: [0; 256],
        max_sym: 0,
        p: vec![Param::zero()],
    };
    let mut pm = Param::zero();
    let so = STRAT_OPTS[strat];
    pm.qbits = so[0] as u32;
    pm.qshift = so[1];
    pm.pbits = so[2] as u32;
    pm.pshift = so[3];
    pm.dbits = so[4] as u32;
    pm.dshift = so[5];
    pm.qloc = so[6] as u32;
    pm.sloc = so[7] as u32;
    pm.ploc = so[8] as u32;
    pm.dloc = so[9] as u32;
    pm.do_r2 = so[10];
    pm.do_qa = so[11];

    // the lengths are made to cover the buffer exactly
    let mut tlen = 0usize;
    for l in lens.iter_mut() {
        if tlen + *l as usize > in_size {
            *l = (in_size - tlen) as u32;
        }
        tlen += *l as usize;
    }
    if !lens.is_empty() && tlen < in_size {
        let k = lens.len() - 1;
        lens[k] = lens[k].wrapping_add((in_size - tlen) as u32);
    }

    let mut qhist = [0u32; 256];
    qual_stats(lens, flags, input, &mut pm, &mut qhist);

    pm.store_qmap = u32::from(pm.nsym <= 8 && pm.nsym * 2 < pm.max_sym);
    let first_len = lens[0];
    pm.fixed_len = u32::from(lens.iter().all(|&l| l == first_len));
    pm.use_qtab = 0;

    let mut dsqr = DSQR;
    if strat < STRAT_OPTS.len() - 1 {
        if pm.pshift < 0 {
            let v = (f64::from(first_len) / f64::from(1u32 << pm.pbits)).ln() / LN_2 + 0.5;
            pm.pshift = crate::cnum::c_int(if 0.0 > v { 0.0 } else { v });
        }
        if pm.nsym <= 4 {
            // NovaSeq
            pm.qshift = 2;
            if in_size < 5_000_000 {
                pm.pbits = 2;
                pm.pshift = 5;
            }
        } else if pm.nsym <= 8 {
            // HiSeqX
            pm.qbits = pm.qbits.min(9);
            pm.qshift = 3;
            if in_size < 5_000_000 {
                pm.qbits = 6;
            }
        }
        if in_size < 300_000 {
            pm.qbits = pm.qshift as u32;
            pm.dbits = 2;
        }
    }

    // manually_set:
    let dmax = (1u32 << pm.dbits) - 1;
    for d in &mut dsqr {
        if *d > dmax {
            *d = dmax;
        }
    }
    if pm.store_qmap != 0 {
        let mut j = 0u32;
        for k in 0..256 {
            if qhist[k] != 0 {
                pm.qmap[k] = j;
                j += 1;
            } else {
                pm.qmap[k] = INT_MAX;
            }
        }
        pm.max_sym = pm.nsym;
    } else {
        pm.nsym = 255;
        for k in 0..256 {
            pm.qmap[k] = k as u32;
        }
    }
    if gp.max_sym < pm.max_sym {
        gp.max_sym = pm.max_sym;
    }
    if pm.qbits != 0 {
        for k in 0..256 {
            pm.qtab[k] = k as u32;
        }
    }
    pm.qmask = (1u32 << pm.qbits).wrapping_sub(1);
    if pm.pbits != 0 {
        let top = (1u64 << pm.pbits) - 1;
        for k in 0..1024u64 {
            pm.ptab[k as usize] = top.min(k >> pm.pshift) as u32;
        }
    }
    if pm.dbits != 0 {
        for k in 0..256usize {
            pm.dtab[k] = dsqr[63.min(k >> pm.dshift)];
        }
    }
    pm.use_ptab = u32::from(pm.pbits > 0);
    pm.use_dtab = u32::from(pm.dbits > 0);
    pm.pflags = (if pm.use_qtab != 0 { PFLAG_HAVE_QTAB } else { 0 })
        | (if pm.use_dtab != 0 { PFLAG_HAVE_DTAB } else { 0 })
        | (if pm.use_ptab != 0 { PFLAG_HAVE_PTAB } else { 0 })
        | (if pm.do_sel != 0 { PFLAG_DO_SEL } else { 0 })
        | (if pm.fixed_len != 0 { PFLAG_DO_LEN } else { 0 })
        | (if pm.do_dedup != 0 { PFLAG_DO_DEDUP } else { 0 })
        | (if pm.store_qmap != 0 {
            PFLAG_HAVE_QMAP
        } else {
            0
        });

    gp.max_sel = 0;
    if pm.do_sel != 0 {
        // 2 selector values, 1 parameter block; stab stays all zero
        gp.max_sel = 1;
        gp.gflags |= GFLAG_HAVE_STAB;
    }
    if gp.max_sel != 0 && !flags.is_empty() {
        let mut max = 0i32;
        for &f in flags.iter() {
            if max < (f >> 16) as i32 {
                max = (f >> 16) as i32;
            }
        }
        gp.max_sel = max;
    }
    gp.p[0] = pm;
    gp
}

/// `fqz_store_parameters1` (675-708) and `fqz_store_parameters` (711-731).
fn store_parameters(gp: &Gparams, comp: &mut [u8], at: usize) -> R<usize> {
    let mut idx = at;
    let put = |c: &mut [u8], i: &mut usize, v: u32| -> R<()> {
        wr(c, *i, v as u8)?;
        *i += 1;
        Ok(())
    };
    put(comp, &mut idx, FQZ_VERS)?;
    put(comp, &mut idx, gp.gflags)?;
    if gp.gflags & GFLAG_MULTI_PARAM != 0 {
        put(comp, &mut idx, gp.nparam as u32)?;
    }
    if gp.gflags & GFLAG_HAVE_STAB != 0 {
        put(comp, &mut idx, gp.max_sel as u32)?;
        idx += store_array(comp, idx, &gp.stab)?;
    }
    for pm in &gp.p {
        put(comp, &mut idx, u32::from(pm.context))?;
        put(comp, &mut idx, u32::from(pm.context) >> 8)?;
        put(comp, &mut idx, pm.pflags)?;
        put(comp, &mut idx, pm.max_sym as u32)?;
        put(comp, &mut idx, (pm.qbits << 4) | pm.qshift as u32)?;
        put(comp, &mut idx, (pm.qloc << 4) | pm.sloc)?;
        put(comp, &mut idx, (pm.ploc << 4) | pm.dloc)?;
        if pm.store_qmap != 0 {
            for k in 0..256 {
                if pm.qmap[k] != INT_MAX {
                    put(comp, &mut idx, k as u32)?;
                }
            }
        }
        if pm.qbits != 0 && pm.use_qtab != 0 {
            idx += store_array(comp, idx, &pm.qtab)?;
        }
        if pm.pbits != 0 && pm.use_ptab != 0 {
            idx += store_array(comp, idx, &pm.ptab)?;
        }
        if pm.dbits != 0 && pm.use_dtab != 0 {
            idx += store_array(comp, idx, &pm.dtab)?;
        }
    }
    Ok(idx - at)
}

/// The loop optimisation of 1066-1074 and 1489-1496: `ptab <<= ploc`, `dtab <<= dloc`.
fn shift_tables(gp: &mut Gparams) -> R<()> {
    for pm in &mut gp.p {
        if pm.ploc >= 32 || pm.dloc >= 32 || pm.qloc >= 32 || pm.sloc >= 32 || pm.qshift >= 32 {
            return Err(CodecError::Undefined("context shift of 32 bits or more"));
        }
        for v in &mut pm.ptab {
            *v <<= pm.ploc;
        }
        for v in &mut pm.dtab {
            *v <<= pm.dloc;
        }
    }
    Ok(())
}

/// Reverses each record whose flags say reverse (1087-1109, 1195-1217): the last record
/// (and any after it) takes the rest of the buffer.
fn reverse_records(buf: &mut [u8], lens: &[u32], flags: &[u32]) -> R<()> {
    let in_size = buf.len();
    let n = lens.len() as i64;
    let (mut i, mut rec) = (0usize, 0usize);
    while i < in_size {
        let len = if (rec as i64) < n - 1 {
            lens[rec] as usize
        } else {
            in_size - i
        };
        let f = *flags.get(rec).ok_or(super::OOB_READ)?;
        if f & FQZ_FREVERSE != 0 {
            buf.get_mut(i..i + len).ok_or(super::OOB_WRITE)?.reverse();
        }
        i += len;
        rec += 1;
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------
// encode

/// `fqz_compress` (1615-1624) with `gp == NULL`: `lens[i]` and `flags[i]` per record (the
/// lengths need not add up to the input: C clips and extends them, 785-795).
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL (input over `INT_MAX`, a record of length
/// 0 reached, the output buffer full). [`CodecError::Undefined`] where C's behaviour is
/// undefined: no records (C reads `len[0]`), a negative strategy, a selector model C never
/// initialised.
pub fn fqz_compress(
    vers: i32,
    lens: &[u32],
    flags: &[u32],
    input: &[u8],
    strat: i32,
) -> R<Vec<u8>> {
    if input.len() > INT_MAX as usize {
        return Err(CodecError::Failed("input over INT_MAX"));
    }
    if lens.len() != flags.len() {
        return Err(CodecError::Failed("as many lengths as flags are needed"));
    }
    if lens.len() > INT_MAX as usize {
        return Err(CodecError::Failed("over INT_MAX records"));
    }
    let Ok(strat) = usize::try_from(strat) else {
        return Err(CodecError::Undefined("negative strategy (strat_opts[-1])"));
    };
    if lens.is_empty() {
        return Err(CodecError::Undefined(
            "no records: C reads len[0] of an empty slice",
        ));
    }
    let n = lens.len();
    let mut lens = lens.to_vec();
    let mut flags = flags.to_vec();
    let mut gp = pick_parameters(vers, strat, &mut lens, &mut flags, input);
    let in_size = input.len();

    // the output buffer (1045-1057)
    let mut sel_bits = 0u32;
    let mut sel = gp.max_sel;
    while sel != 0 {
        sel_bits += 1;
        sel >>= 1;
    }
    let mut len_sz = if gp.p[0].fixed_len != 0 { 0.25 } else { 4.25 };
    len_sz += f64::from(sel_bits) / 8.0;
    let comp_sz = ((f64::from(n as i32) * len_sz + in_size as f64) * 1.1 + 10000.0) as usize;
    let mut comp = vec![0u8; comp_sz];
    let mut comp_idx = var_put_u32(&mut comp, 0, Some(comp_sz), in_size as u32)?;
    comp_idx += store_parameters(&gp, &mut comp, comp_idx)?;
    shift_tables(&mut gp)?;

    let mut model = Models::new(&gp)?;
    let mut rc = Enc::at(&mut comp, comp_idx);

    let mut buf = input.to_vec();
    if gp.gflags & GFLAG_DO_REV != 0 {
        reverse_records(&mut buf, &lens, &flags)?;
    }

    let pm0 = &gp.p[0];
    let mut st = State {
        first_len: 1,
        ..State::default()
    };
    let mut i = 0usize;
    while i < in_size {
        // every record is taken whole: state.p is 0 here
        let rec = st.rec;
        if rec >= n || lens[rec] == 0 {
            return Err(CodecError::Failed("records exhausted or of length 0"));
        }
        // compress_new_read (930-1001)
        if pm0.do_sel != 0 || gp.gflags & GFLAG_MULTI_PARAM != 0 {
            st.s = flags[rec] >> 16;
            model.sel()?.encode(&mut rc, st.s as u16)?;
        } else {
            st.s = 0;
        }
        let x = if gp.gflags & GFLAG_HAVE_STAB != 0 {
            *gp.stab.get(st.s as usize).ok_or(super::OOB_READ)? as usize
        } else {
            st.s as usize
        };
        let pm = gp.p.get(x).ok_or(super::OOB_READ)?;
        let len = lens[rec];
        if pm.fixed_len == 0 || st.first_len != 0 {
            for b in 0..4 {
                model.len[b].encode(&mut rc, ((len >> (8 * b)) & 0xff) as u16)?;
            }
            st.first_len = 0;
        }
        if gp.gflags & GFLAG_DO_REV != 0 {
            let r = u16::from(flags[rec] & FQZ_FREVERSE != 0);
            model.revcomp.encode(&mut rc, r)?;
        }
        st.rec += 1;
        st.p = len;
        st.delta = 0;
        st.qctx = 0;
        st.prevq = 0;
        let mut last = usize::from(pm.context);
        let l = len as usize;
        if pm.do_dedup != 0 {
            let ll = st.last_len as usize;
            let dup = i != 0
                && len == st.last_len
                && buf.get(i - ll..i) == buf.get(i..i + l)
                && i + l <= in_size;
            model.dup.encode(&mut rc, u16::from(dup))?;
            if dup {
                i += l;
                continue;
            }
            st.last_len = len;
        }
        // the qualities (1146-1182), one model per context
        for k in 0..l {
            let qm = pm0.qmap[usize::from(rd(&buf, i + k)?)] as u8;
            let l1 = last;
            last = update_ctx(pm0, &mut st, u32::from(qm));
            model.fetch(last);
            model.qual(l1).encode(&mut rc, u16::from(qm))?;
        }
        i += l;
    }
    let Some(total) = rc.finish()? else {
        return Err(CodecError::Failed("fqzcomp output buffer full"));
    };
    comp.truncate(total);
    Ok(comp)
}

// ---------------------------------------------------------------------------------------
// decode

/// `fqz_read_parameters1` (1240-1317): the bytes used.
fn read_parameters1(inp: &[u8]) -> Option<(Param, usize)> {
    let in_size = inp.len();
    if in_size < 7 {
        return None;
    }
    let mut pm = Param::zero();
    pm.context = u16::from(inp[0]) | (u16::from(inp[1]) << 8);
    pm.pflags = u32::from(inp[2]);
    pm.use_qtab = pm.pflags & PFLAG_HAVE_QTAB;
    pm.use_dtab = pm.pflags & PFLAG_HAVE_DTAB;
    pm.use_ptab = pm.pflags & PFLAG_HAVE_PTAB;
    pm.do_sel = pm.pflags & PFLAG_DO_SEL;
    pm.fixed_len = pm.pflags & PFLAG_DO_LEN;
    pm.do_dedup = pm.pflags & PFLAG_DO_DEDUP;
    pm.store_qmap = pm.pflags & PFLAG_HAVE_QMAP;
    pm.max_sym = i32::from(inp[3]);
    pm.qbits = u32::from(inp[4] >> 4);
    pm.qmask = (1u32 << pm.qbits) - 1;
    pm.qshift = i32::from(inp[4] & 15);
    pm.qloc = u32::from(inp[5] >> 4);
    pm.sloc = u32::from(inp[5] & 15);
    pm.ploc = u32::from(inp[6] >> 4);
    pm.dloc = u32::from(inp[6] & 15);
    let mut idx = 7usize;
    if pm.store_qmap != 0 {
        pm.qmap = [INT_MAX; 256];
        let m = pm.max_sym as usize;
        if idx + m > in_size {
            return None;
        }
        for k in 0..m {
            pm.qmap[k] = u32::from(inp[idx]);
            idx += 1;
        }
    } else {
        for k in 0..256 {
            pm.qmap[k] = k as u32;
        }
    }
    // with qbits 0 C leaves qtab unset: qmask 0 hides it, zeros are as good
    if pm.qbits != 0 {
        if pm.use_qtab != 0 {
            let used = read_array(&inp[idx..], &mut pm.qtab, 256);
            if used < 0 {
                return None;
            }
            idx += used as usize;
        } else {
            for k in 0..256 {
                pm.qtab[k] = k as u32;
            }
        }
    }
    if pm.use_ptab != 0 {
        let used = read_array(&inp[idx..], &mut pm.ptab, 1024);
        if used < 0 {
            return None;
        }
        idx += used as usize;
    }
    if pm.use_dtab != 0 {
        let used = read_array(&inp[idx..], &mut pm.dtab, 256);
        if used < 0 {
            return None;
        }
        idx += used as usize;
    }
    Some((pm, idx))
}

/// `fqz_read_parameters` (1319-1378): the parameters and the bytes used.
fn read_parameters(inp: &[u8]) -> Option<(Gparams, usize)> {
    let in_size = inp.len();
    if in_size < 10 {
        return None;
    }
    let mut idx = 0usize;
    if u32::from(inp[idx]) != FQZ_VERS {
        return None;
    }
    idx += 1;
    let gflags = u32::from(inp[idx]);
    idx += 1;
    let nparam = if gflags & GFLAG_MULTI_PARAM != 0 {
        idx += 1;
        usize::from(inp[idx - 1])
    } else {
        1
    };
    if nparam == 0 {
        return None;
    }
    let mut max_sel = if nparam > 1 { nparam as i32 } else { 0 };
    let mut stab = [0u32; 256];
    if gflags & GFLAG_HAVE_STAB != 0 {
        max_sel = i32::from(inp[idx]);
        idx += 1;
        let used = read_array(&inp[idx..], &mut stab, 256);
        if used < 0 {
            return None;
        }
        idx += used as usize;
    } else {
        for (k, s) in stab.iter_mut().enumerate() {
            *s = if k < nparam { k } else { nparam - 1 } as u32;
        }
    }
    let mut p = Vec::with_capacity(nparam);
    let mut max_sym = 0;
    for _ in 0..nparam {
        let (pm, e) = read_parameters1(&inp[idx..])?;
        if pm.do_sel != 0 && max_sel == 0 {
            return None; // inconsistent
        }
        idx += e;
        if max_sym < pm.max_sym {
            max_sym = pm.max_sym;
        }
        p.push(pm);
    }
    Some((
        Gparams {
            gflags,
            nparam,
            max_sel,
            stab,
            max_sym,
            p,
        },
        idx,
    ))
}

/// What [`fqz_decompress`] gives: the qualities and the length of each record (C's
/// `lengths` array, filled for every record, duplicates included).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FqzDecoded {
    /// The concatenated qualities.
    pub data: Vec<u8>,
    /// The length of each record, in order.
    pub lengths: Vec<u32>,
}

/// `fqz_decompress` (1626-1630, `uncompress_block_fqz2f` 1455-1613). The size comes from
/// the stream (CRAM's own size is not compared, cram_io.c 1428-1438); it must not exceed
/// `max_out` (D15).
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL, [`CodecError::TooLarge`] above `max_out`,
/// [`CodecError::Undefined`] where C's behaviour is undefined.
pub fn fqz_decompress(input: &[u8], max_out: usize) -> R<FqzDecoded> {
    const BAD: CodecError = CodecError::Failed("malformed fqzcomp stream");
    let in_size = input.len();
    let (len, mut in_idx) = var_get_u32(input, 0, Some(in_size))?;
    let (mut gp, used) = read_parameters(&input[in_idx..]).ok_or(BAD)?;
    in_idx += used;
    shift_tables(&mut gp)?;
    let mut model = Models::new(&gp)?;
    let mut rc = Dec::new(&input[in_idx..]);
    let len = len as usize;
    if len > max_out {
        return Err(CodecError::TooLarge);
    }
    let mut out = zeroed(len)?;
    let mut lengths = Vec::new();
    let mut rev_a: Vec<bool> = Vec::new();
    let mut len_a: Vec<u32> = Vec::new();

    let pm0 = &gp.p[0];
    let mut st = State {
        first_len: 1,
        ..State::default()
    };
    let mut last = 0usize;
    let mut i = 0usize;
    while i < len {
        if st.p == 0 {
            // decompress_new_read (1381-1452)
            st.s = if pm0.do_sel != 0 {
                u32::from(model.sel()?.decode(&mut rc))
            } else {
                0
            };
            let x = if gp.gflags & GFLAG_HAVE_STAB != 0 {
                gp.stab[st.s.min(255) as usize] as usize
            } else {
                st.s as usize
            };
            if x >= gp.nparam {
                return Err(BAD);
            }
            let pm = &gp.p[x];
            let mut rlen = st.last_len;
            if pm.fixed_len == 0 || st.first_len != 0 {
                rlen = 0;
                for b in 0..4 {
                    rlen |= u32::from(model.len[b].decode(&mut rc)) << (8 * b);
                }
                st.first_len = 0;
                st.last_len = rlen;
            }
            if rlen as usize > len - i || rlen == 0 {
                return Err(BAD);
            }
            lengths.push(rlen);
            if gp.gflags & GFLAG_DO_REV != 0 {
                rev_a.push(model.revcomp.decode(&mut rc) != 0);
                len_a.push(rlen);
            }
            let rl = rlen as usize;
            if pm.do_dedup != 0 && model.dup.decode(&mut rc) != 0 {
                // a copy of the last record
                if rl > i {
                    return Err(BAD);
                }
                out.copy_within(i - rl..i, i);
                i += rl;
                st.p = 0;
                st.rec += 1;
                continue;
            }
            st.rec += 1;
            st.p = rlen;
            st.delta = 0;
            st.prevq = 0;
            st.qctx = 0;
            st.ctx = u32::from(pm.context);
            last = st.ctx as usize;
        }
        loop {
            let q = model.qual(last).decode(&mut rc) as u8;
            last = update_ctx(pm0, &mut st, u32::from(q));
            out[i] = pm0.qmap[usize::from(q)] as u8;
            i += 1;
            if st.p == 0 || i >= len {
                break;
            }
        }
    }
    if gp.gflags & GFLAG_DO_REV != 0 {
        let mut at = 0usize;
        for (&r, &l) in rev_a.iter().zip(&len_a) {
            if at >= len {
                break;
            }
            let l = l as usize;
            if r {
                out.get_mut(at..at + l).ok_or(super::OOB_WRITE)?.reverse();
            }
            at += l;
        }
    }
    if rc.err {
        return Err(BAD);
    }
    Ok(FqzDecoded { data: out, lengths })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn store_and_read_arrays() {
        let mut ptab = [0u32; 1024];
        for (k, v) in ptab.iter_mut().enumerate() {
            *v = 3.min(k as u32 >> 5);
        }
        let mut out = [0u8; 64];
        let n = store_array(&mut out, 0, &ptab).unwrap();
        // runs 32 32 32 then 928 = 255 255 255 163; repeats folded (C 125-136)
        assert_eq!(&out[..n], &[32, 32, 1, 255, 255, 1, 163]);
        let mut back = [9u32; 1024];
        assert_eq!(read_array(&out[..n], &mut back, 1024), n as i32);
        assert_eq!(back, ptab);
        let stab = [0u32; 256];
        let n = store_array(&mut out, 0, &stab).unwrap();
        assert_eq!(&out[..n], &[255, 1]);
        // a damaged array: a run that never ends
        assert_eq!(read_array(&[255], &mut back, 256), -1);
        assert_eq!(read_array(&[], &mut back, 256), -1);
    }
}
