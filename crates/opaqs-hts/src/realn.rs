//! `realn.c`: BAQ (`sam_prob_realn`) and the mapping-quality cap (`sam_cap_mapq`).
//!
//! The reference is a byte slice `ref[0..ref_len]` (C: a NUL-terminated buffer of that
//! length); C stops at `x >= ref_len || ref[x] == '\0'`, the port reads a position outside the
//! slice (also a negative one, which C would read before the buffer) as that NUL.
#![allow(clippy::needless_range_loop)] // C's index loops, kept
use crate::log::{LOG_ERROR, LOG_WARNING, Log};
use crate::probaln::{ProbalnPar, probaln_glocal};
use crate::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FUNMAP, Bam1,
};

/// `BAQ_APPLY`, `BAQ_EXTEND`, `BAQ_REDO`.
pub const BAQ_APPLY: i32 = 1;
pub const BAQ_EXTEND: i32 = 2;
pub const BAQ_REDO: i32 = 4;
/// `BAQ_ILLUMINA`.
pub const BAQ_ILLUMINA: i32 = 1 << 3;

/// `seq_nt16_table[]` of hts.c: the letters of the codes in both cases, `U` as `T`, and the
/// digits `0` to `3` as `A C G T`; 15 for the rest.
pub const SEQ_NT16_TABLE: [u8; 256] = {
    let mut t = [15; 256];
    let mut i = 0;
    while i < 15 {
        let c = b"=ACMGRSVTWYHKDB"[i];
        t[c as usize] = i as u8;
        t[c.to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    let mut i = 0;
    while i < 4 {
        t[b'0' as usize + i] = 1 << i;
        i += 1;
    }
    t
};

/// `seq_nt16_table[c]`.
#[inline]
pub fn seq_nt16_table(c: u8) -> u8 {
    SEQ_NT16_TABLE[usize::from(c)]
}

/// `seq_nt16_int[]`: A=0 C=1 G=2 T=3, everything else 4.
pub const SEQ_NT16_INT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

/// `seq_nt16_int[seq_nt16_table[c]]`.
const REF_CODE: [u8; 256] = {
    let mut t = [0; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = SEQ_NT16_INT[SEQ_NT16_TABLE[i] as usize];
        i += 1;
    }
    t
};

/// The memory of [`sam_prob_realn`], kept for the next read of the thread.
#[derive(Default)]
struct Buffers {
    bqv: Vec<u8>,
    qv: Vec<u8>,
    tseq: Vec<u8>,
    tref: Vec<u8>,
    state: Vec<i32>,
}

thread_local!(static BUFFERS: std::cell::Cell<Buffers> = std::cell::Cell::default());

/// The longest read or stretch of the reference whose memory is kept.
const MOST_KEPT: usize = 1 << 20;

/// `n` zeros in `v`, from the system when they are many (C's `calloc`).
fn zero_len(v: &mut Vec<u8>, n: usize) {
    if n > MOST_KEPT {
        *v = vec![0; n];
    } else {
        v.clear();
        v.resize(n, 0);
    }
}

fn ref_at(r: &[u8], ref_len: i64, x: i64) -> u8 {
    if x >= ref_len || x < 0 {
        return 0;
    }
    usize::try_from(x)
        .ok()
        .and_then(|i| r.get(i).copied())
        .unwrap_or(0)
}

/// What a BAQ step can do to a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutsideRecord {
    /// C reads outside the record's data here (ledger D4): the read's CIGAR covers more query
    /// bases than SEQ/QUAL hold.
    Read,
    /// C uses its pointer to the `BQ` or `ZQ` tag after the other of the two tags, which lay
    /// before it, was deleted: the pointer then names the bytes that moved into its place.
    StaleTag,
    /// C indexes the reference with a negative position (a mapped read at position -1,
    /// which only a BAM can hold): `ref[-1]` is the byte before the buffer.
    NegativePos,
    /// No reference base lies under the read (it starts past the end of the sequence, or
    /// there is no sequence of its name): C's `probaln_glocal` returns at once and the BAQ
    /// is computed from `state` and `q` memory that was never set.
    NoRefBases,
}

impl OutsideRecord {
    /// The message (after the read name) of the refusal.
    pub fn text(self) -> &'static str {
        match self {
            Self::Read => {
                "its CIGAR covers more bases than SEQ/QUAL hold (samtools 1.25 reads outside \
                 the record here); refused"
            }
            Self::NegativePos => {
                "it is mapped before the first base of its reference (samtools 1.25 reads the \
                 byte in front of the reference sequence here); refused"
            }
            Self::NoRefBases => {
                "no reference base lies under it (samtools 1.25 then computes BAQ from memory \
                 it never set); refused"
            }
            Self::StaleTag => {
                "it has both a BQ and a ZQ tag, ZQ first (samtools 1.25 then reads the BQ \
                 values from where the tag was before ZQ was removed); refused"
            }
        }
    }
}

fn seqi(b: &Bam1, i: i64) -> Option<u8> {
    let i = usize::try_from(i).ok()?;
    let byte = *b.data.get(b.seq_offset().checked_add(i >> 1)?)?;
    Some((byte >> ((!i & 1) << 2)) & 0xf)
}

fn qual(b: &Bam1, i: i64) -> Option<u8> {
    let i = usize::try_from(i).ok()?;
    b.data.get(b.qual_offset().checked_add(i)?).copied()
}

/// `sam_cap_mapq(b, ref, ref_len, thres)`: the capped mapping quality, -1 when the read is
/// to be skipped. `Err` where C would read outside the record (ledger D4).
pub fn sam_cap_mapq(b: &Bam1, r: &[u8], ref_len: i64, thres: i32) -> Result<i32, OutsideRecord> {
    let c = &b.core;
    let mut thres = thres;
    if thres < 0 {
        thres = 40; // set the default
    }
    let (mut mm, mut q, mut len, mut clip_l, mut clip_q) = (0i32, 0i32, 0i32, 0i32, 0i32);
    let mut y: i32 = 0;
    let mut x: i64 = c.pos;
    for i in 0..c.n_cigar as usize {
        let cg = b.cigar_op(i);
        let l = (cg >> 4) as i32;
        let op = cg & 0xf;
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            let mut j = 0;
            while j < l {
                let z = y.wrapping_add(j);
                let rx = x + i64::from(j);
                if rx < 0 && rx < ref_len {
                    // realn.c:55 reads ref[x+j] (ledger D4)
                    return Err(OutsideRecord::NegativePos);
                }
                if rx >= ref_len || ref_at(r, ref_len, rx) == 0 {
                    break; // out of bounds
                }
                let c1 = seqi(b, i64::from(z)).ok_or(OutsideRecord::Read)?;
                let c2 = seq_nt16_table(ref_at(r, ref_len, rx));
                let qz = qual(b, i64::from(z)).ok_or(OutsideRecord::Read)?;
                if c2 != 15 && c1 != 15 && qz >= 13 {
                    // not ambiguous
                    len += 1;
                    if c1 != 0 && c1 != c2 && qz >= 13 {
                        // mismatch
                        mm += 1;
                        q += if qz > 33 { 33 } else { i32::from(qz) };
                    }
                }
                j += 1;
            }
            if j < l {
                break;
            }
            x += i64::from(l);
            y = y.wrapping_add(l);
            len = len.wrapping_add(l);
        } else if op == BAM_CDEL {
            let mut j = 0;
            while j < l {
                let rx = x + i64::from(j);
                if rx < 0 && rx < ref_len {
                    // realn.c:69 reads ref[x+j] (ledger D4)
                    return Err(OutsideRecord::NegativePos);
                }
                if rx >= ref_len || ref_at(r, ref_len, rx) == 0 {
                    break;
                }
                j += 1;
            }
            if j < l {
                break;
            }
            x += i64::from(l);
        } else if op == BAM_CSOFT_CLIP {
            for j in 0..l {
                let qz = qual(b, i64::from(y.wrapping_add(j))).ok_or(OutsideRecord::Read)?;
                clip_q = clip_q.wrapping_add(i32::from(qz));
            }
            clip_l = clip_l.wrapping_add(l);
            y = y.wrapping_add(l);
        } else if op == BAM_CHARD_CLIP {
            clip_q = clip_q.wrapping_add(13i32.wrapping_mul(l));
            clip_l = clip_l.wrapping_add(l);
        } else if op == BAM_CINS {
            y = y.wrapping_add(l);
        } else if op == BAM_CREF_SKIP {
            x += i64::from(l);
        }
    }
    let _ = clip_l;
    let mut t: f64 = 1.;
    for i in 0..mm {
        t *= f64::from(len) / f64::from(i + 1);
    }
    t = f64::from(q) - 4.343 * t.ln() + f64::from(clip_q) / 5.;
    if t > f64::from(thres) {
        return Ok(-1);
    }
    if t < 0. {
        t = 0.;
    }
    t = ((f64::from(thres) - t) / f64::from(thres)).sqrt() * f64::from(thres);
    Ok(crate::cnum::c_int(t + 0.499))
}

/// `realn_check_tag(tg, severity, type, b)`: 0, or -1 (logged at `severity`).
fn realn_check_tag(b: &Bam1, tg: usize, severity: i32, typ: &str, log: &mut Log<'_>) -> i32 {
    if b.data[tg] != b'Z' {
        let mut m = b"Incorrect ".to_vec();
        m.extend_from_slice(typ.as_bytes());
        m.extend_from_slice(b" tag type (");
        // "%c" of the byte itself
        m.push(b.data[tg]);
        m.extend_from_slice(b") for read ");
        m.extend_from_slice(b.qname());
        log.log(severity, "realn_check_tag", &m);
        return -1;
    }
    let v = &b.data[tg + 1..];
    let slen = v.iter().position(|&c| c == 0).unwrap_or(v.len());
    if b.core.l_qseq as usize != slen || b.core.l_qseq < 0 {
        let mut m = b"Read ".to_vec();
        m.extend_from_slice(b.qname());
        m.extend_from_slice(format!(" {typ} tag is wrong length").as_bytes());
        log.log(severity, "realn_check_tag", &m);
        return -1;
    }
    0
}

/// `sam_prob_realn(b, ref, ref_len, flag)`: 0 when BAQ was applied, -1/-3 when nothing was
/// done, -4 on failure. `Err` where C would read outside the record (ledger D4).
pub fn sam_prob_realn(
    b: &mut Bam1,
    r: &[u8],
    ref_len: i64,
    flag: i32,
    log: &mut Log<'_>,
) -> Result<i32, OutsideRecord> {
    sam_prob_realn_errno(b, r, ref_len, flag, log, &mut None)
}

/// [`sam_prob_realn`] with the assignments to `errno` of realn.c and probaln.c in `errno`
/// (`None`: none happened): `ENOMEM` of the size check, `EINVAL` / `ENOMEM` of
/// `probaln_glocal` (a negative reference length, which the `int` arithmetic on positions
/// beyond 2^31 gives), and the `ENOENT` of `bam_aux_get` misses and of `bam_aux_del` of a
/// last tag (the BQ/ZQ handling, in C's order).
pub fn sam_prob_realn_errno(
    b: &mut Bam1,
    r: &[u8],
    ref_len: i64,
    flag: i32,
    log: &mut Log<'_>,
    errno: &mut Option<crate::log::Errno>,
) -> Result<i32, OutsideRecord> {
    use crate::log::Errno;
    let apply_baq = flag & BAQ_APPLY != 0;
    let extend_baq = flag & BAQ_EXTEND != 0;
    let redo_baq = flag & BAQ_REDO != 0;
    let system = flag & (0xff << 3);
    let mut fix_bq = false;
    // d(I) e(M) band
    let mut conf = ProbalnPar {
        d: 0.001,
        e: 0.1,
        bw: 10,
    }; // Illumina
    if b.core.l_qseq > 1000 || system > BAQ_ILLUMINA {
        conf.d = 1e-7;
        conf.e = 1e-1;
    }
    let l_qseq = b.core.l_qseq;
    if b.core.flag & BAM_FUNMAP != 0 || l_qseq == 0 {
        return Ok(-1); // do nothing
    }
    match qual(b, 0) {
        Some(0xff) => return Ok(-1),
        Some(_) => {}
        None => return Err(OutsideRecord::Read),
    }
    // test if BQ or ZQ is present, and make sanity checks
    let mut bq = match b.aux_get_errno(b"BQ", log) {
        Ok(o) => Some(o),
        Err(e) => {
            *errno = Some(e);
            None
        }
    };
    if let Some(t) = bq
        && !redo_baq
        && realn_check_tag(b, t, LOG_WARNING, "BQ", log) < 0
    {
        fix_bq = true;
    }
    let mut zq = match b.aux_get_errno(b"ZQ", log) {
        Ok(o) => Some(o),
        Err(e) => {
            *errno = Some(e);
            None
        }
    };
    if let Some(t) = zq
        && realn_check_tag(b, t, LOG_ERROR, "ZQ", log) < 0
    {
        return Ok(-4);
    }
    // C keeps its pointers bq and zq across bam_aux_del: a tag after the deleted one has
    // moved, and the pointer then names other bytes (ledger D4: refused where it is used)
    let (mut bq_stale, mut zq_stale) = (false, false);
    // bam_aux_del of the record's last tag leaves ENOENT, of corrupt aux data EINVAL
    // (sam.c bam_aux_remove)
    let del = |b: &mut Bam1, t: usize, log: &mut Log<'_>, errno: &mut Option<Errno>| match b
        .aux_remove(t, log)
    {
        Ok(Some(_)) => {}
        Ok(None) => *errno = Some(Errno::NoEnt),
        Err(()) => *errno = Some(Errno::Inval),
    };
    if let (Some(t), true) = (bq, redo_baq) {
        del(b, t, log, errno);
        bq = None;
        zq_stale = zq.is_some_and(|z| z > t);
    }
    if let (Some(bt), Some(t)) = (bq, zq) {
        // remove the ZQ tag
        del(b, t, log, errno);
        zq = None;
        bq_stale = bt > t;
    }
    if zq.is_none() && fix_bq {
        // need to fix an invalid BQ tag (by realigning)
        if let Some(t) = bq {
            if bq_stale {
                return Err(OutsideRecord::StaleTag);
            }
            del(b, t, log, errno);
        }
        bq = None;
    }
    if bq.is_some() || zq.is_some() {
        if (apply_baq && zq.is_some()) || (!apply_baq && bq.is_some()) {
            return Ok(-3); // in both cases, do nothing
        }
        if (bq.is_some() && bq_stale) || (zq.is_some() && zq_stale) {
            return Err(OutsideRecord::StaleTag);
        }
        let qo = b.qual_offset();
        if let (Some(t), true) = (bq, apply_baq) {
            // then convert BQ to ZQ
            for i in 0..l_qseq as usize {
                let qi = b.data[qo + i];
                let bqi = b.data[t + 1 + i];
                b.data[qo + i] = if i32::from(qi) + 64 < i32::from(bqi) {
                    0
                } else {
                    (i32::from(qi) - (i32::from(bqi) - 64)) as u8
                };
            }
            b.data[t - 2] = b'Z';
        } else if let (Some(t), false) = (zq, apply_baq) {
            // then convert ZQ to BQ
            for i in 0..l_qseq as usize {
                let qi = b.data[qo + i];
                let zqi = b.data[t + 1 + i];
                b.data[qo + i] = (i32::from(qi) + (i32::from(zqi) - 64)) as u8;
            }
            b.data[t - 2] = b'B';
        }
        return Ok(0);
    }
    // find the start and end of the alignment
    let pos = b.core.pos;
    let mut x: i64 = pos;
    let mut y: i32 = 0;
    let (mut yb, mut ye, mut xb, mut xe) = (-1i32, -1i32, -1i32, -1i32);
    let n_cigar = b.core.n_cigar as usize;
    for k in 0..n_cigar {
        let cg = b.cigar_op(k);
        let op = cg & 0xf;
        let l = (cg >> 4) as i32;
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            if yb < 0 {
                yb = y;
            }
            if xb < 0 {
                xb = x as i32;
            }
            ye = y.wrapping_add(l);
            xe = (x + i64::from(l)) as i32;
            x += i64::from(l);
            y = y.wrapping_add(l);
        } else if op == BAM_CSOFT_CLIP || op == BAM_CINS {
            y = y.wrapping_add(l);
        } else if op == BAM_CDEL {
            x += i64::from(l);
        } else if op == BAM_CREF_SKIP {
            return Ok(-1); // do nothing if there is a reference skip
        }
    }
    if xb == -1 {
        // no matches in CIGAR
        return Ok(-1);
    }
    // set bandwidth and the start and the end
    let mut bw: i32 = 7;
    let dd = (xe.wrapping_sub(xb)).wrapping_sub(ye.wrapping_sub(yb));
    if dd.wrapping_abs() > bw {
        bw = dd.wrapping_abs().wrapping_add(3);
    }
    conf.bw = bw;
    xb = xb.wrapping_sub(yb.wrapping_add(bw / 2));
    if xb < 0 {
        xb = 0;
    }
    xe = xe.wrapping_add(l_qseq.wrapping_sub(ye).wrapping_add(bw / 2));
    if xe.wrapping_sub(xb).wrapping_sub(l_qseq) > bw {
        let d = xe.wrapping_sub(xb).wrapping_sub(l_qseq).wrapping_sub(bw) / 2;
        xb = xb.wrapping_add(d);
        let d2 = xe.wrapping_sub(xb).wrapping_sub(l_qseq).wrapping_sub(bw) / 2;
        xe = xe.wrapping_sub(d2);
    }
    // glocal
    let lq = l_qseq as usize;
    // size_t lref = xe > xb ? xe - xb : 1 (an int difference, sign-extended)
    let mut lref: usize = if xe > xb {
        i64::from(xe.wrapping_sub(xb)) as usize
    } else {
        1
    };
    if extend_baq && lref < lq {
        lref = lq; // so we can recycle tseq,tref for left,rght below
    }
    let align_lqseq = ((lq + 1) | 0xf) + 1;
    // overflow check: 3 for *bq, sizeof(int) for *state
    if (usize::MAX - lref) / (3 + 4) < align_lqseq {
        *errno = Some(Errno::NoMem);
        return Ok(-4);
    }
    // (the memory of the read before; an early return leaves it behind)
    let mut kept = BUFFERS.take();
    let Buffers {
        bqv,
        qv,
        tseq,
        tref,
        state,
    } = &mut kept;
    for v in [&mut *bqv, &mut *qv, &mut *tseq] {
        zero_len(v, align_lqseq);
    }
    zero_len(tref, lref.max(1));
    state.clear();
    state.resize(lq, 0);
    let qo = b.qual_offset();
    if qo + lq > b.data.len() {
        return Err(OutsideRecord::Read);
    }
    bqv[..lq].copy_from_slice(&b.data[qo..qo + lq]);
    let packed = &b.data[b.seq_offset()..qo];
    for (two, &s) in tseq.as_chunks_mut::<2>().0.iter_mut().zip(packed) {
        *two = [
            SEQ_NT16_INT[usize::from(s >> 4)],
            SEQ_NT16_INT[usize::from(s & 0xf)],
        ];
    }
    if xb < xe {
        // the reference under the read, up to its end or a NUL
        let from = xb as usize;
        let to = usize::try_from(ref_len).unwrap_or(0).min(r.len());
        let under = r.get(from..to.min(xe as usize)).unwrap_or(&[]);
        let n = under
            .iter()
            .zip(&mut *tref)
            .take_while(|(c, _)| **c != 0)
            .map(|(&c, t)| *t = REF_CODE[usize::from(c)])
            .count();
        // (positions beyond 2^31 can leave `xb` below 0: no reference there)
        if n < xe.wrapping_sub(xb) as usize {
            xe = xb + n as i32;
        }
    }
    let l_ref = xe.wrapping_sub(xb);
    if l_ref == 0 {
        // probaln.c:90 returns before it fills state[] and q[] (ledger D4)
        return Err(OutsideRecord::NoRefBases);
    }
    match probaln_glocal(
        tref,
        l_ref,
        tseq,
        l_qseq,
        Some(&b.data[qo..qo + lq]),
        &conf,
        Some(state),
        Some(&mut qv[..lq]),
    ) {
        Err(e) => {
            *errno = Some(e);
            return Ok(-4);
        }
        Ok(i32::MIN) => return Ok(-4),
        Ok(_) => {}
    }
    if extend_baq {
        // bq[] is BAQ that can be larger than qual[]; tseq,tref are reused as left,rght
        let left = tseq;
        let rght = tref;
        if rght.len() < align_lqseq {
            rght.resize(align_lqseq, 0);
        }
        let mut len: i32 = 0;
        let mut x: i64 = pos;
        let mut y: i32 = 0;
        for k in 0..n_cigar {
            let cg = b.cigar_op(k);
            let op = cg & 0xf;
            let mut l = (cg >> 4) as i32;
            // concatenate alignment matches (including sequence (mis)matches)
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                if k + 1 < n_cigar {
                    let next_op = b.cigar_op(k + 1) & 0xf;
                    if next_op == BAM_CMATCH || next_op == BAM_CEQUAL || next_op == BAM_CDIFF {
                        len = len.wrapping_add(l);
                        continue;
                    }
                }
                // last of M/X/= ops
                l = l.wrapping_add(len);
                len = 0;
            }
            if l == 0 {
                continue;
            }
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                // sanity check running off the end of the sequence
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                let part = y as usize..y as usize + l as usize;
                let bq = &mut bqv[part.clone()];
                let (left, rght) = (&mut left[part.clone()], &mut rght[part.clone()]);
                // the highest quality up to here from the left, then from the right
                let mut most = 0;
                let aligned = state[part.clone()].iter().zip(&qv[part]);
                let places = x - i64::from(xb)..;
                let cells = bq.iter_mut().zip(left.iter_mut()).zip(aligned);
                for (((bq, left), (&st, &q)), at) in cells.zip(places) {
                    *bq = if (st & 3) != 0 || i64::from(st >> 2) != at {
                        0
                    } else {
                        q
                    };
                    most = most.max(*bq);
                    *left = most;
                }
                most = 0;
                for (&bq, rght) in bq.iter().zip(rght.iter_mut()).rev() {
                    most = most.max(bq);
                    *rght = most;
                }
                for (bq, (&l, &r)) in bq.iter_mut().zip(left.iter().zip(&*rght)) {
                    *bq = l.min(r);
                }
                x += i64::from(l);
                y += l;
            } else if op == BAM_CSOFT_CLIP || op == BAM_CINS {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                y += l;
            } else if op == BAM_CDEL {
                x += i64::from(l);
            }
        }
        // finalize BQ
        for (bq, &q) in bqv.iter_mut().zip(&b.data[qo..qo + lq]) {
            // (uint8_t)(64 + (qual <= bq ? 0 : qual - bq))
            *bq = q.saturating_sub(*bq).wrapping_add(64);
        }
    } else {
        // bq[] is capped by base quality qual[]
        let mut x: i64 = pos;
        let mut y: i32 = 0;
        for k in 0..n_cigar {
            let cg = b.cigar_op(k);
            let op = cg & 0xf;
            let mut l = (cg >> 4) as i32;
            if l == 0 {
                continue;
            }
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                let (yu, lu) = (y as usize, l as usize);
                for i in yu..yu + lu {
                    let st = state[i];
                    if (st & 3) != 0 || i64::from(st >> 2) != x - i64::from(xb) + (i - yu) as i64 {
                        bqv[i] = 0;
                    } else {
                        bqv[i] = if bqv[i] < qv[i] { bqv[i] } else { qv[i] };
                    }
                }
                x += i64::from(l);
                y += l;
            } else if op == BAM_CSOFT_CLIP || op == BAM_CINS {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                y += l;
            } else if op == BAM_CDEL {
                x += i64::from(l);
            }
        }
        // finalize BQ
        for (bq, &q) in bqv.iter_mut().zip(&b.data[qo..qo + lq]) {
            *bq = q.wrapping_sub(*bq).wrapping_add(64);
        }
    }
    let tag: &[u8; 2] = if apply_baq {
        for (q, &bq) in b.data[qo..qo + lq].iter_mut().zip(&*bqv) {
            // qual[i] -= bq[i] - 64 (uint8_t arithmetic)
            *q = q.wrapping_sub(bq.wrapping_sub(64));
        }
        b"ZQ"
    } else {
        b"BQ"
    };
    let _ = b.aux_append(tag, b'Z', &bqv[..=lq]);
    if lref.max(lq) <= MOST_KEPT {
        BUFFERS.set(kept);
    }
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::{REF_CODE, SEQ_NT16_TABLE};

    /// The rows of `seq_nt16_table` in hts.c that are not all 15; the digits `0` to `3` stand
    /// for `A C G T` in a reference (`calmd` and `mpileup` took them for `N` before).
    #[test]
    fn the_table_of_bases_is_that_of_hts_c() {
        let mut want = [15u8; 256];
        let letters = [
            15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15, //
            15, 15, 5, 6, 8, 8, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15,
        ];
        want[48..52].copy_from_slice(&[1, 2, 4, 8]);
        want[61] = 0;
        want[64..96].copy_from_slice(&letters);
        want[96..128].copy_from_slice(&letters);
        assert_eq!(SEQ_NT16_TABLE, want);
        let codes: Vec<u8> = b"acgtUN03R="
            .iter()
            .map(|&c| REF_CODE[usize::from(c)])
            .collect();
        assert_eq!(codes, [0, 1, 2, 3, 3, 4, 0, 3, 4, 4]);
    }
}
