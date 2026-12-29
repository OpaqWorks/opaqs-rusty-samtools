//! The record sanitizer of samtools `bam_mate.c`: `bam_sanitize_options` (the `-z` /
//! `--sanitize` keyword list), `bam_sanitize`, and its helpers `clear_cigar` and
//! `bam_trim`. Used by `view -z`; `fixmate` and `markdup` reuse it later.
use opaqs_hts::header::SamHdr;
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CMATCH, BAM_CSOFT_CLIP, BAM_FPROPER_PAIR,
    BAM_FUNMAP, Bam1, cigar_type, skip_aux,
};
use std::io::Write;

// samtools.h
pub const FIX_POS: i32 = 2;
pub const FIX_MQUAL: i32 = 4;
pub const FIX_UNMAP: i32 = 8;
pub const FIX_CIGAR: i32 = 16;
pub const FIX_AUX: i32 = 32;
pub const FIX_CIGDUP: i32 = 64;
pub const FIX_CIGARX: i32 = 128;
/// `FIX_ALL` is 127 in samtools.h: "all" does not include `FIX_CIGARX`.
pub const FIX_ALL: i32 = 127;

/// `bam_sanitize_options(str)` (bam_mate.c:372): the flags, or -1 (reported). Each keyword
/// is matched with `strncmp` against the rest of the string, as C does.
pub fn bam_sanitize_options(out: &mut dyn Write, err: &mut dyn Write, s: &[u8]) -> i32 {
    let mut opt = 0;
    let mut i = 0;
    while i < s.len() {
        while i < s.len() && s[i] == b',' {
            i += 1;
        }
        let st = i;
        while i < s.len() && s[i] != b',' {
            i += 1;
        }
        let w = &s[st..];
        let sw = |p: &[u8]| w.len() >= p.len() && &w[..p.len()] == p;
        if sw(b"all") || w.first() == Some(&b'*') {
            opt = FIX_ALL;
        } else if sw(b"none") || sw(b"off") {
            opt = 0;
        } else if sw(b"on") {
            // default for position sorted data
            opt = FIX_MQUAL | FIX_UNMAP | FIX_CIGAR | FIX_AUX;
        } else if sw(b"pos") {
            opt |= FIX_POS;
        } else if sw(b"mqual") {
            opt |= FIX_MQUAL;
        } else if sw(b"unmap") {
            opt |= FIX_UNMAP;
        } else if sw(b"cigdup") {
            opt |= FIX_CIGDUP;
        } else if sw(b"cigarx") {
            opt |= FIX_CIGARX | FIX_CIGDUP;
        } else if sw(b"cigar") {
            opt |= FIX_CIGAR;
        } else if sw(b"aux") {
            opt |= FIX_AUX;
        } else {
            let mut m = b"Unrecognised keyword ".to_vec();
            m.extend_from_slice(&s[st..i]);
            m.push(b'\n');
            crate::util::print_error(out, err, "sanitize", &m);
            return -1;
        }
    }
    opt
}

/// `bam_cigar_gen(l, o)`: `l << 4 | o` stored in a `uint32_t` (a negative `l`, which
/// `FIX_CIGDUP` can make, wraps as two's complement).
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
fn cigar_gen(l: i64, op: u32) -> u32 {
    ((l as u32) << 4) | op
}

/// Replace `cigar` (the record's whole CIGAR) by `new`, moving SEQ, QUAL and aux.
fn set_cigar(b: &mut Bam1, new: &[u32]) {
    let co = b.cigar_offset();
    let so = b.seq_offset();
    let mut d = Vec::with_capacity(b.data.len() + 4 * new.len());
    d.extend_from_slice(&b.data[..co]);
    for c in new {
        d.extend_from_slice(&c.to_le_bytes());
    }
    d.extend_from_slice(&b.data[so..]);
    b.data = d;
    b.core.n_cigar = u32::try_from(new.len()).unwrap_or(u32::MAX);
}

/// `clear_cigar`: delete the CIGAR field.
fn clear_cigar(b: &mut Bam1) {
    set_cigar(b, &[]);
}

/// `bam_trim(b, end)`: trim the CIGAR to end on reference position `end`; the remaining
/// bases become soft clips. A read entirely past `end` is marked unmapped.
///
/// Ledger D17: only the operations that use bases of the read count for the clip. C counts
/// every one, so `5M8D5M` cut three positions into its deletion becomes `5M3D10S` with ten
/// bases, a record samtools itself will not read back ("CIGAR and query sequence lengths
/// differ") and with it the rest of the file; here it is `5M3D5S`. A hard clip inside the
/// clipped part (no aligner writes one there) stays a hard clip: `4M2H1P` cut after two bases is
/// `2M2S2H`. C turns it into a soft clip of bases that the read does not have.
fn bam_trim(b: &mut Bam1, end: i64) {
    let bases = |op: u32, len: i64| if cigar_type(op) & 1 != 0 { len } else { 0 };
    let mut cigar = b.cigar();
    let n = cigar.len();
    let mut pos = b.core.pos;
    let (mut op, mut oplen) = (0u32, 0i64);
    let mut i = 0;
    while i < n {
        op = cigar[i] & 0xf;
        oplen = i64::from(cigar[i] >> 4);
        if cigar_type(op) & 2 != 0 {
            pos += oplen;
            if pos > end {
                break;
            }
        }
        i += 1;
    }
    if i == n {
        // looks fine already
        return;
    }
    let mut old_i = i;
    let mut new_cigar: Vec<u32> = Vec::new();
    if pos - oplen < end {
        // partial CIGAR op: split it
        cigar[old_i] = cigar_gen(end - (pos - oplen), op);
        old_i += 1;
        new_cigar.push(cigar_gen(bases(op, pos - end), BAM_CSOFT_CLIP));
    } else if pos > end {
        // entirely off the chromosome; this will trigger CIGAR *, MQUAL 0
        b.core.flag |= BAM_FUNMAP;
        b.core.flag &= !BAM_FPROPER_PAIR;
    } else {
        // CIGAR op started on the trim junction
        new_cigar.push(cigar_gen(bases(op, oplen), BAM_CSOFT_CLIP));
    }
    // replace the trailing elements: one soft clip, the hard clips behind it
    for &c in &cigar[i + 1..] {
        let (op, oplen) = (c & 0xf, i64::from(c >> 4));
        if op == BAM_CHARD_CLIP {
            new_cigar.push(c);
        } else if let Some(clip) = new_cigar.first_mut()
            && *clip & 0xf == BAM_CSOFT_CLIP
        {
            *clip = cigar_gen(i64::from(*clip >> 4) + bases(op, oplen), BAM_CSOFT_CLIP);
        }
    }
    // a clip without bases (`10M5N` cut in its skip) is no operation at all
    new_cigar.retain(|&c| c != cigar_gen(0, BAM_CSOFT_CLIP));
    let mut whole = cigar[..old_i].to_vec();
    whole.extend_from_slice(&new_cigar);
    set_cigar(b, &whole);
}

/// The "corrupted aux data" error of `bam_aux_next`.
fn corrupt_aux(b: &Bam1, log: &mut Log<'_>) {
    let mut m = b"Corrupted aux data for read ".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(format!(" flag {}", b.core.flag).as_bytes());
    log.error("bam_aux_next", m);
}

/// `bam_sanitize(h, b, flags)` (bam_mate.c:414): `Err(errno)` where C returns -1 (corrupt
/// aux data: EINVAL, logged). `Ok(Some(errno))` is what a call that succeeds leaves in C's
/// `errno`: the tag loop of an unmapped read always ends on the `ENOENT` of `bam_aux_first`
/// or `bam_aux_next` (sam.c:4841, 4850), and a later message of the caller shows it.
pub fn bam_sanitize(
    h: &SamHdr,
    b: &mut Bam1,
    flags: i32,
    log: &mut Log<'_>,
) -> Result<Option<Errno>, Errno> {
    let mut left = None;
    if flags & FIX_POS != 0 && b.core.tid < 0 {
        // RNAME * => pos 0. NB can break alignment chr/pos sort order
        b.core.pos = -1;
        if flags & FIX_UNMAP != 0 {
            b.core.flag |= BAM_FUNMAP;
        }
    }
    if flags & FIX_CIGAR != 0 && b.core.flag & BAM_FUNMAP == 0 {
        // mapped => unmapped correction
        if b.core.pos < 0 && flags & FIX_UNMAP != 0 {
            b.core.flag |= BAM_FUNMAP;
        } else {
            let rlen = h.tid2len(b.core.tid);
            if b.core.pos >= rlen && flags & FIX_UNMAP != 0 {
                b.core.flag |= BAM_FUNMAP;
                if flags & FIX_POS != 0 {
                    b.core.tid = -1;
                    b.core.pos = -1;
                }
            } else if b.endpos() > rlen {
                bam_trim(b, rlen);
            }
        }
    }
    if b.core.flag & BAM_FUNMAP != 0 {
        // unmapped -> cigar/qual corrections
        if flags & FIX_CIGAR != 0 && b.core.n_cigar > 0 {
            clear_cigar(b);
        }
        if flags & FIX_MQUAL != 0 {
            b.core.qual = 0;
        }
        // remove NM, MD, CG, SM tags
        if flags & FIX_AUX != 0 {
            let end = b.data.len();
            let a = b.aux_offset();
            // bam_aux_first: NULL (ENOENT) unless more than 2 bytes follow
            let mut from = (end > a + 2).then_some(a + 2);
            let mut to = from.map_or(end, |f| f - 2);
            while let Some(f) = from {
                // bam_aux_next
                let next = match skip_aux(&b.data, f, end) {
                    None => {
                        corrupt_aux(b, log);
                        return Err(Errno::Inval);
                    }
                    Some(nx) => (end > nx + 2).then_some(nx + 2),
                };
                let f = f - 2;
                let key = [b.data[f], b.data[f + 1]];
                if !matches!(&key, b"NM" | b"MD" | b"CG" | b"SM") {
                    let len = next.map_or(end, |n| n - 2) - f;
                    b.data.copy_within(f..f + len, to);
                    to += len;
                }
                from = next;
            }
            b.data.truncate(to);
            left = Some(Errno::NoEnt);
        }
    }
    if flags & FIX_CIGARX != 0 && b.core.flag & BAM_FUNMAP == 0 {
        // CIGAR = and X become M; CIGDUP then merges them (10=1X9= becomes 20M)
        let cig: Vec<u32> = b
            .cigar()
            .into_iter()
            .map(|c| {
                let op = c & 0xf;
                if op == BAM_CEQUAL || op == BAM_CDIFF {
                    cigar_gen(i64::from(c >> 4), BAM_CMATCH)
                } else {
                    c
                }
            })
            .collect();
        let co = b.cigar_offset();
        for (k, c) in cig.iter().enumerate() {
            b.data[co + 4 * k..co + 4 * k + 4].copy_from_slice(&c.to_le_bytes());
        }
    }
    if flags & FIX_CIGDUP != 0 && b.core.flag & BAM_FUNMAP == 0 {
        // canonicalise: xMyM becomes (x+y)M; zero-length operations are dropped
        let cigf = b.cigar();
        let mut cigt: Vec<u32> = Vec::with_capacity(cigf.len());
        // uint32_t last_op = -1, last_len = 0
        let (mut last_op, mut last_len) = (u32::MAX, 0u32);
        for &c in &cigf {
            let op = c & 0xf;
            // int len
            let mut len = i64::from(c >> 4);
            if op == last_op {
                // last_len + len in unsigned arithmetic
                if u64::from(last_len) + len.unsigned_abs() >= 1 << 28 {
                    let j = cigt.len();
                    cigt[j - 1] = cigar_gen((1 << 28) - 1, op);
                    // `len -= (1<<28)-1` on the operation's own length, as C has it
                    len -= (1 << 28) - 1;
                    cigt.push(cigar_gen(len, op));
                } else {
                    len += i64::from(last_len);
                    let j = cigt.len();
                    cigt[j - 1] = cigar_gen(len, op);
                }
            } else if len > 0 {
                cigt.push(c);
            }
            if len > 0 {
                last_op = op;
                last_len = u32::try_from(len).unwrap_or(u32::MAX);
            }
        }
        if cigt.len() == cigf.len() {
            let co = b.cigar_offset();
            for (k, c) in cigt.iter().enumerate() {
                b.data[co + 4 * k..co + 4 * k + 4].copy_from_slice(&c.to_le_bytes());
            }
        } else {
            // collapsed CIGAR: move the data down
            set_cigar(b, &cigt);
        }
    }
    Ok(left)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(pos: i64, cigar: &[u32], seq_len: usize, aux: &[u8]) -> Bam1 {
        let mut b = Bam1::default();
        b.core.l_qname = 2;
        b.core.pos = pos;
        b.core.n_cigar = u32::try_from(cigar.len()).expect("small");
        b.core.l_qseq = i32::try_from(seq_len).expect("small");
        b.data = b"r\0".to_vec();
        for c in cigar {
            b.data.extend_from_slice(&c.to_le_bytes());
        }
        b.data
            .extend(std::iter::repeat_n(0x11, seq_len.div_ceil(2)));
        b.data.extend(std::iter::repeat_n(30, seq_len));
        b.data.extend_from_slice(aux);
        b
    }

    fn hdr(len: u32) -> SamHdr {
        SamHdr {
            text: Some(format!("@SQ\tSN:c\tLN:{len}\n").into_bytes()),
            target_name: vec![b"c".to_vec()],
            target_len: vec![len],
            ..SamHdr::default()
        }
    }

    /// `bam_trim`: 10M ending 4 past the reference end becomes 6M4S; `FIX_CIGDUP` merges
    /// and drops zero-length operations; `FIX_CIGARX` turns =/X into M; "all" is 127.
    #[test]
    fn sanitize_trims_merges_and_cleans() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let h = hdr(100);
        let mut b = rec(94, &[10 << 4], 10, b"");
        bam_sanitize(&h, &mut b, FIX_CIGAR, &mut log).expect("ok");
        assert_eq!(b.cigar(), vec![6 << 4, (4 << 4) | BAM_CSOFT_CLIP]);
        let mut b = rec(
            0,
            &[(3 << 4) | 7, (1 << 4) | 8, (2 << 4) | 7, 0, 4 << 4],
            10,
            b"",
        );
        bam_sanitize(&h, &mut b, FIX_CIGARX | FIX_CIGDUP, &mut log).expect("ok");
        assert_eq!(b.cigar(), vec![10 << 4]);
        assert_eq!(b.data.len(), 2 + 4 + 5 + 10);
        // unmapped: CIGAR cleared, MAPQ 0, NM/MD/CG/SM removed
        let mut b = rec(-1, &[4 << 4], 4, b"NMi\x01\0\0\0XXAzMDZ4\0");
        b.core.qual = 60;
        bam_sanitize(&h, &mut b, FIX_ALL, &mut log).expect("ok");
        assert_ne!(b.core.flag & BAM_FUNMAP, 0);
        assert_eq!((b.core.n_cigar, b.core.qual), (0, 0));
        assert_eq!(b.aux(), b"XXAz");
        // corrupt aux data: EINVAL, logged
        let mut b = rec(-1, &[], 0, b"XXBc\x09\0\0\0\x01");
        assert_eq!(
            bam_sanitize(&h, &mut b, FIX_ALL, &mut log),
            Err(Errno::Inval)
        );
        let mut o = Vec::new();
        let mut w = Vec::new();
        assert_eq!(bam_sanitize_options(&mut o, &mut w, b"all"), 127);
        assert_eq!(
            bam_sanitize_options(&mut o, &mut w, b"pos,cigarx"),
            2 | 128 | 64
        );
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::bam_aux_next] Corrupted aux data for read r flag 4\n"
        );
    }
}
