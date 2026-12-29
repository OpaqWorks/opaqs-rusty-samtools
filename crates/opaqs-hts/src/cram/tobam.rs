//! `bam_set1` and the tags behind it for the usual record of a slice, in one go.

use crate::codecs::utils::find_byte;
use crate::record::{Bam1, SEQ_NT16_TABLE, SetAln, cigar2qlen, cigar2rlen, reg2bin};

/// `HTS_POS_MAX`.
const POS_MAX: i64 = ((i32::MAX as i64) << 32) + i32::MAX as i64;
const FUNMAP: u16 = 4;
/// No part of a record done here is longer.
const MOST: usize = 1 << 27;

/// The packed byte of two bases, by their two bytes as a little-endian number.
static PAIR: [u8; 1 << 16] = {
    let mut t = [0u8; 1 << 16];
    let mut i = 0;
    while i < t.len() {
        t[i] = (SEQ_NT16_TABLE[i & 0xff] << 4) | SEQ_NT16_TABLE[i >> 8];
        i += 1;
    }
    t
};

/// The record in `b`, its tags and its read group (`RG:Z:rg`) included; false, with nothing
/// said, for a record that `bam_set1` would refuse or shorten: it is asked then. The first
/// `from` bytes of the data stay, they are other records'.
#[allow(clippy::too_many_arguments)]
pub(super) fn set_record(
    b: &mut Bam1,
    from: usize,
    name: &[u8],
    a: &SetAln<'_>,
    seq: &[u8],
    qual: Option<&[u8]>,
    aux: &[u8],
    rg: Option<&[u8]>,
) -> bool {
    let (l_name, l_seq) = (name.len(), seq.len());
    let l_rg = rg.map_or(0, <[u8]>::len);
    if l_name == 0
        || l_name > 254
        || find_byte(name, 0).is_some()
        || l_seq > MOST
        || aux.len() > MOST
        || l_rg > MOST
        || a.cigar.len() > MOST / 4
        || qual.is_some_and(|q| q.len() != l_seq)
    {
        return false;
    }
    let mut rlen = 0;
    if a.flag & FUNMAP == 0 {
        rlen = cigar2rlen(a.cigar);
        if l_seq > 0 && (a.cigar.is_empty() || l_seq as i64 != cigar2qlen(a.cigar)) {
            return false;
        }
    }
    if rlen == 0 {
        rlen = 1;
    }
    if POS_MAX - rlen <= a.pos {
        return false;
    }
    let nuls = 4 - l_name % 4;
    let d = &mut b.data;
    d.truncate(from);
    let all = l_name + nuls + a.cigar.len() * 4 + l_seq.div_ceil(2) + l_seq + aux.len() + l_rg + 4;
    if !crate::room::grow(d, all) {
        return false;
    }
    d.extend_from_slice(name);
    d.extend_from_slice(&[0u8; 4][..nuls]);
    for c in a.cigar {
        d.extend_from_slice(&c.to_le_bytes());
    }
    let (two, one) = seq.as_chunks::<2>();
    d.extend(
        two.iter()
            .map(|&p| PAIR[usize::from(u16::from_le_bytes(p))]),
    );
    if let [x] = one {
        d.push(SEQ_NT16_TABLE[usize::from(*x)] << 4);
    }
    match qual {
        Some(q) => d.extend_from_slice(q),
        None => d.resize(d.len() + l_seq, 0xff),
    }
    d.extend_from_slice(aux);
    if let Some(n) = rg {
        d.extend_from_slice(b"RGZ");
        d.extend_from_slice(n);
        d.push(0);
    }
    let c = &mut b.core;
    c.pos = a.pos;
    c.tid = a.tid;
    c.bin = reg2bin(a.pos, a.pos + rlen, 14, 5) as u16;
    c.qual = a.mapq;
    c.l_extranul = (nuls - 1) as u8;
    c.flag = a.flag;
    c.l_qname = (l_name + nuls) as u16;
    c.n_cigar = a.cigar.len() as u32;
    c.l_qseq = l_seq as i32;
    c.mtid = a.mtid;
    c.mpos = a.mpos;
    c.isize = a.isize;
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::log::Log;
    use crate::record::bam_set1;

    /// The same record, or none where `bam_set1` has something to say.
    #[test]
    fn same_as_bam_set1() {
        let mut x = 0x2027_4201u64;
        let mut rnd = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 8) % n
        };
        let mut done = 0;
        for _ in 0..4000 {
            let l_seq = [0, 1, 2, 5, 31, 150][rnd(6) as usize];
            let name: Vec<u8> = match rnd(12) {
                0 => Vec::new(),
                1 => vec![b'n'; 254 + rnd(3) as usize],
                2 => b"ab\0c".to_vec(),
                _ => (0..=rnd(40)).map(|_| 33 + rnd(94) as u8).collect(),
            };
            let seq: Vec<u8> = (0..l_seq).map(|_| rnd(256) as u8).collect();
            let qual: Vec<u8> = (0..l_seq).map(|_| rnd(94) as u8).collect();
            let mut cigar = Vec::new();
            let mut left = l_seq as u64;
            while left > 0 {
                let n = 1 + rnd(left);
                cigar.push(((n as u32) << 4) | [0, 1, 4, 7, 8][rnd(5) as usize]);
                left -= n;
                if rnd(3) == 0 {
                    cigar.push(((1 + rnd(1000) as u32) << 4) | [2, 3, 5, 6][rnd(4) as usize]);
                }
            }
            if rnd(20) == 0 {
                cigar.push(16);
            }
            if rnd(20) == 0 {
                cigar.clear();
            }
            let a = SetAln {
                flag: rnd(4096) as u16,
                tid: rnd(30) as i32 - 1,
                pos: match rnd(20) {
                    0 => POS_MAX - rnd(3) as i64,
                    1 => -1,
                    _ => rnd(1 << 29) as i64,
                },
                mapq: rnd(256) as u8,
                cigar: &cigar,
                mtid: rnd(30) as i32 - 1,
                mpos: rnd(1 << 29) as i64 - 1,
                isize: rnd(2000) as i64 - 1000,
            };
            let q = (rnd(4) != 0).then_some(qual.as_slice());
            let aux: Vec<u8> = (0..rnd(50)).map(|_| rnd(256) as u8).collect();
            let rg = (rnd(2) == 0).then_some(&b"group"[..]);
            let (mut got, mut want) = (Bam1::default(), Bam1::default());
            got.data.resize(rnd(300) as usize, 7);
            let from = rnd(1 + got.data.len() as u64) as usize;
            let ok = set_record(&mut got, from, &name, &a, &seq, q, &aux, rg);
            assert!(got.data.drain(..from).all(|b| b == 7));
            let mut said = Vec::new();
            let r = {
                let mut log = Log::new(&mut said);
                bam_set1(&mut want, &name, &a, &seq, q, aux.len(), &mut log)
            };
            if !ok {
                assert!(r.is_err() || name.is_empty() || name.contains(&0));
                continue;
            }
            assert!(r.is_ok());
            want.data.extend_from_slice(&aux);
            if let Some(n) = rg {
                want.data.extend_from_slice(b"RGZ");
                want.data.extend_from_slice(n);
                want.data.push(0);
            }
            assert_eq!(got, want);
            done += 1;
        }
        assert!(done > 2000);
    }
}
