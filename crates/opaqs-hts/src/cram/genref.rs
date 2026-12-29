//! The reference a CRAM writer builds from the reads of a slice for `embed_ref=2`
//! (htslib 1.25 cram_encode.c:1407-1750: `next_cigar_op`, `extend_ref`,
//! `cram_add_to_ref_MD`, `cram_add_to_ref`, `cram_generate_reference`).
//!
//! The buffer is kept as C keeps it, the byte past the consensus included (zero, or a
//! letter an MD:Z walk wrote there): the encoder reads up to that byte, because C sets the
//! container's reference end one past the consensus (cram_encode.c:1741).

use super::bases::unpack;
use crate::log::Log;
use crate::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP, BAM_CSOFT_CLIP, Bam1,
    cigar_type, cigar2rlen,
};

/// A reference built for one slice: `data[0]` is 0-based position `start`; `end` is C's
/// `ref_end` (0-based, exclusive) of the consensus.
#[derive(Debug, Clone)]
pub struct GenRef {
    pub data: Vec<u8>,
    pub start: i64,
    pub end: i64,
}

/// `ref`, `hist`, `ref_start`, `ref_end` and `ref_end_alloc` of `cram_generate_reference`.
struct Build {
    seq: Vec<u8>,
    /// C's six counters of a place as the bytes of one number.
    hist: Vec<u64>,
    start: i64,
    end: i64,
    end_alloc: i64,
}

/// `cig_skip` of `cram_add_to_ref_MD`: INS, REF_SKIP, the clips, PAD and BACK.
const CIG_SKIP: [bool; 16] = [
    false, true, false, true, true, true, true, false, false, true, true, true, true, true, true,
    true,
];

/// `L16` of `cram_add_to_ref`: an nt16 code as A C G T 0-3, anything else 4.
const L16: [usize; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

/// The CIGAR walk of `next_cigar_op` (its `cig_ind`, `cig_op`, `cig_len`).
struct CigWalk<'a> {
    cigar: &'a [u32],
    ind: usize,
    op: u32,
    len: u32,
}

impl CigWalk<'_> {
    /// `next_cigar_op(cigar, ncigar, skip, &spos, ...)`: the next operation that is not
    /// skipped (skipped ones that consume the query move `spos`), or `None` at the end.
    fn next(&mut self, spos: &mut i32) -> Option<u32> {
        loop {
            while self.len == 0 {
                let c = *self.cigar.get(self.ind)?;
                self.op = c & 0xf;
                self.len = c >> 4;
                self.ind += 1;
            }
            if CIG_SKIP[self.op as usize] {
                // `*spos += (bam_cigar_type(op)&1) * cig_len` (int += unsigned)
                *spos = (*spos as u32).wrapping_add((cigar_type(self.op) & 1) * self.len) as i32;
                self.len = 0;
                continue;
            }
            self.len -= 1;
            return Some(self.op);
        }
    }
}

/// What a base adds to a cell of the counts, for the two of each packed byte: one of the
/// lowest five bytes (A, C, G, T, other) and the sixth, the number of them all.
static ADDS: [[u64; 2]; 256] = {
    let mut t = [[0u64; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [
            (1 << 40) + (1 << (8 * L16[i >> 4])),
            (1 << 40) + (1 << (8 * L16[i & 15])),
        ];
        i += 1;
    }
    t
};

/// Counts the bases `from..` of a packed sequence into `cells`, one each; a cell that has 255
/// stays as it is. False when `packed` ends before them.
fn count(cells: &mut [u64], packed: &[u8], from: usize) -> bool {
    if (from + cells.len()).div_ceil(2) > packed.len() {
        return false;
    }
    let add = |c: &mut u64, v: u64| *c += if *c < 255 << 40 { v } else { 0 };
    let mut packed = &packed[from / 2..];
    let (first, cells) = cells.split_at_mut((from % 2).min(cells.len()));
    if let [c] = first {
        add(c, ADDS[usize::from(packed[0])][1]);
        packed = &packed[1..];
    }
    let (pairs, one) = cells.as_chunks_mut::<2>();
    for ([a, b], &p) in pairs.iter_mut().zip(packed) {
        let v = &ADDS[usize::from(p)];
        add(a, v[0]);
        add(b, v[1]);
    }
    if let [c] = one {
        add(c, ADDS[usize::from(packed[pairs.len()])][0]);
    }
    true
}

/// An index C would take outside its buffer, which the port refuses (ledger D4; C's own
/// failures, -1 and the -2 of `extend_ref`, are `Ok(false)` / `Ok(None)`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fail {
    Outside,
}

impl Build {
    /// `extend_ref(&ref, &hist, pos, ref_start, &ref_end, &ref_end_alloc)`: 0, -1 or -2.
    fn extend(&mut self, pos: i64) -> i32 {
        if self.end < pos && pos < self.end_alloc {
            self.end = pos;
        }
        if pos < self.start {
            return -1;
        }
        if pos < self.end_alloc {
            return 0;
        }
        if pos - self.start > i64::from(u32::MAX) {
            return -2;
        }
        // hts_pos_t new_end = ref_start + 1000 + (pos-ref_start)*1.5;
        let new_end = ((self.start + 1000) as f64 + (pos - self.start) as f64 * 1.5) as i64;
        // UINT_MAX/sizeof(**hist)/8, compared as size_t
        if (new_end - self.start) as u64 > u64::from(u32::MAX) / 6 / 8 {
            return -2;
        }
        let n = (new_end - self.start) as usize;
        // realloc to new_end-ref_start+1 bytes; [old_end, new_end) zeroed, the last byte
        // never read
        self.seq.resize(n + 1, 0);
        self.hist.resize(n, 0);
        self.end_alloc = new_end;
        if self.end < pos {
            self.end = pos;
        }
        0
    }

    fn put(&mut self, iref: i64, v: u8) -> Result<(), Fail> {
        let slot = usize::try_from(iref)
            .ok()
            .and_then(|i| self.seq.get_mut(i))
            .ok_or(Fail::Outside)?;
        *slot = v;
        Ok(())
    }

    /// `cram_add_to_ref_MD(b, ..., MD)`: `Ok(true)` for C's 1, `Ok(false)` for -1.
    fn add_md(&mut self, b: &Bam1, md: &[u8], log: &mut Log<'_>) -> Result<bool, Fail> {
        let cigar = b.cigar();
        let at = |k: usize| md.get(k).copied().unwrap_or(0);
        let rlen = cigar2rlen(&cigar);
        let l_qseq = b.core.l_qseq;
        let rseq_end = b.core.pos + if rlen != 0 { rlen } else { i64::from(l_qseq) };
        if l_qseq == 0 && self.extend(rseq_end) < 0 {
            return Ok(false);
        }
        let mut walk = CigWalk {
            cigar: &cigar,
            ind: 0,
            op: 0,
            len: 0,
        };
        let mut iseq: i32 = 0;
        let mut iref = b.core.pos - self.start;
        let mut m = 0usize;
        while iseq < l_qseq && at(m) != 0 {
            if at(m).is_ascii_digit() {
                let mut overflow = false;
                let (v, e) = crate::sam::str2uint(md, m, 31, &mut overflow);
                m = e;
                let mut len = v as i32;
                if overflow || self.extend(iref + self.start + i64::from(len)) < 0 {
                    return Ok(false);
                }
                while iseq < l_qseq && len != 0 {
                    let Some(op) = walk.next(&mut iseq) else {
                        return Ok(false);
                    };
                    if op != BAM_CMATCH && op != BAM_CEQUAL {
                        let mut t = b"MD:Z and CIGAR are incompatible for record ".to_vec();
                        t.extend_from_slice(b.qname());
                        log.info("cram_add_to_ref_MD", t);
                        return Ok(false);
                    }
                    // the short cut over one CIGAR operation: the base just asked for and
                    // those after it, to the end of the operation, the read or the number
                    let n = (i64::from(walk.len) + 1).min(i64::from(l_qseq - iseq));
                    // C looks at the end of the read behind the first base only
                    let n = n.min(i64::from(len)).max(1);
                    let to = usize::try_from(iref)
                        .ok()
                        .and_then(|i| self.seq.get_mut(i..i + n as usize));
                    let packed = b.data.get(b.seq_offset()..);
                    let from = usize::try_from(iseq).ok();
                    let (Some(to), Some(packed), Some(from)) = (to, packed, from) else {
                        return Err(Fail::Outside);
                    };
                    if !unpack(packed, from, to) {
                        return Err(Fail::Outside);
                    }
                    walk.len -= n as u32 - 1;
                    iref += n;
                    iseq += n as i32;
                    len -= n as i32;
                }
                if len > 0 {
                    return Ok(false);
                }
            } else if at(m) == b'^' {
                m += 1;
                while at(m).is_ascii_alphabetic() {
                    if self.extend(iref + self.start) < 0 {
                        return Ok(false);
                    }
                    let Some(op) = walk.next(&mut iseq) else {
                        return Ok(false);
                    };
                    if op != BAM_CDEL {
                        log.info("cram_add_to_ref_MD", "MD:Z and CIGAR are incompatible");
                        return Ok(false);
                    }
                    self.put(iref, at(m) & !0x20)?;
                    iref += 1;
                    m += 1;
                }
            } else {
                if self.extend(iref + self.start) < 0 {
                    return Ok(false);
                }
                let Some(op) = walk.next(&mut iseq) else {
                    return Ok(false);
                };
                if op != BAM_CMATCH && op != BAM_CDIFF {
                    log.info("cram_add_to_ref_MD", "MD:Z and CIGAR are incompatible");
                    return Ok(false);
                }
                self.put(iref, at(m) & !0x20)?;
                iref += 1;
                m += 1;
                iseq += 1;
            }
        }
        Ok(true)
    }

    /// `cram_add_to_ref(b, ...)`: `Ok(false)` for C's -1. An MD:Z walk that fails leaves
    /// what it wrote: C's `ret` that would clear it is shadowed (cram_encode.c:1600-1637).
    fn add(&mut self, b: &Bam1, log: &mut Log<'_>) -> Result<bool, Fail> {
        // bam_aux_get(b, "MD"): its messages as the encoder's later lookup gives them
        if let Ok(Some(o)) = b.aux_get(b"MD", log)
            && b.data.get(o) == Some(&b'Z')
        {
            let v = &b.data[o + 1..];
            let v = &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())];
            if self.add_md(b, v, log)? {
                return Ok(true);
            }
        }
        let mut iseq: i64 = 0;
        let mut iref = b.core.pos - self.start;
        let l_qseq = i64::from(b.core.l_qseq);
        for c in b.cigar_ops() {
            let op = c & 0xf;
            let len = i64::from(c >> 4);
            match op {
                BAM_CSOFT_CLIP | BAM_CINS => iseq += len,
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    if self.extend(iref + self.start + len) < 0 {
                        return Ok(false);
                    }
                    if iseq + len <= l_qseq {
                        let cells = usize::try_from(iref)
                            .ok()
                            .zip(usize::try_from(len).ok())
                            .and_then(|(i, n)| self.hist.get_mut(i..i + n))
                            .ok_or(Fail::Outside)?;
                        let packed = b.data.get(b.seq_offset()..).ok_or(Fail::Outside)?;
                        let from = usize::try_from(iseq).map_err(|_| Fail::Outside)?;
                        if !count(cells, packed, from) {
                            return Err(Fail::Outside);
                        }
                        iref += len;
                        iseq += len;
                    } else {
                        // probably a secondary read with SEQ "*"
                        iseq += len;
                        iref += len;
                    }
                }
                BAM_CDEL | BAM_CREF_SKIP => {
                    if self.extend(iref + self.start + len) < 0 {
                        return Ok(false);
                    }
                    iref += len;
                }
                _ => {}
            }
        }
        Ok(true)
    }
}

/// `cram_generate_reference(c, s, r1)` for the `nrec` records `bams[r1..]` of a slice:
/// `Ok(None)` for C's -1 (the caller falls back to `no_ref` or fails), `Err(())` where C
/// would index outside its buffers (refused and logged, ledger D4).
pub fn generate(
    bams: &[Bam1],
    r1: usize,
    nrec: usize,
    log: &mut Log<'_>,
) -> Result<Option<GenRef>, ()> {
    match generate_inner(bams, r1, nrec, log) {
        Ok(r) => Ok(r),
        Err(Fail::Outside) => {
            log.error(
                "cram_generate_reference",
                "The reference built from the reads would be read or written outside its \
                 buffer (refused, ledger D4)",
            );
            Err(())
        }
    }
}

fn generate_inner(
    bams: &[Bam1],
    r1: usize,
    nrec: usize,
    log: &mut Log<'_>,
) -> Result<Option<GenRef>, Fail> {
    let Some(first) = bams.get(r1) else {
        return Err(Fail::Outside);
    };
    let ref_start = first.core.pos;
    if ref_start < 0 {
        return Ok(None);
    }
    let mut g = Build {
        seq: Vec::new(),
        hist: Vec::new(),
        start: ref_start,
        end: 0,
        end_alloc: 0,
    };
    let last = bams.get((r1 + nrec).wrapping_sub(1)).ok_or(Fail::Outside)?;
    if g.extend(last.core.pos + i64::from(last.core.l_qseq)) < 0 {
        return Ok(None);
    }
    let mut nbase: u64 = 0;
    let mut last_pos: i64 = -1;
    for b in bams.iter().skip(r1).take(nrec) {
        if b.core.pos < last_pos {
            log.error(
                "cram_generate_reference",
                "Cannot build reference with unsorted data",
            );
            return Ok(None);
        }
        last_pos = b.core.pos;
        nbase = nbase.wrapping_add(b.core.l_qseq as u64);
        if !g.add(b, log)? {
            return Ok(None);
        }
    }
    // skip if the reference would be mostly N
    if (nbase as f64) < 0.01 * ((g.end - g.start) as f64) {
        return Ok(None);
    }
    let n = usize::try_from(g.end - g.start).unwrap_or(0);
    for i in 0..n {
        if g.seq[i] == 0 {
            let (mut max_v, mut max_j) = (0u8, 4usize);
            let h = g.hist[i].to_le_bytes();
            for (j, &v) in h[..4].iter().enumerate() {
                // don't call N (j == 4) unless no coverage
                if max_v < v {
                    max_v = v;
                    max_j = j;
                }
            }
            g.seq[i] = b"ACGTN"[max_j];
        }
    }
    Ok(Some(GenRef {
        data: g.seq,
        start: g.start,
        end: g.end,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extend_ref_grows_as_c_does() {
        let mut g = Build {
            seq: Vec::new(),
            hist: Vec::new(),
            start: 100,
            end: 0,
            end_alloc: 0,
        };
        assert_eq!(g.extend(150), 0);
        // new_end = 100 + 1000 + 50*1.5
        assert_eq!(g.end_alloc, 1175);
        assert_eq!(g.end, 150);
        assert_eq!(g.seq.len(), 1076);
        assert_eq!(g.hist.len(), 1075);
        assert_eq!(g.extend(120), 0);
        assert_eq!(g.end, 150);
        assert_eq!(g.extend(99), -1);
        assert_eq!(g.extend(100 + 60_000_000), -2);
    }
}
