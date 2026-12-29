//! `bam1_t`: one alignment record in htslib's in-memory layout, with the helpers of `sam.c`
//! that work on it (`bam_cigar2qlen/rlen`, `bam_endpos`, `hts_reg2bin`, `bam_aux_get`,
//! `bam_tag2cigar`, `bam_flag2str`, `bam_str2flag`).
use crate::log::{Errno, Log};

pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;
pub const BAM_FMREVERSE: u16 = 32;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

pub const BAM_CMATCH: u32 = 0;
pub const BAM_CINS: u32 = 1;
pub const BAM_CDEL: u32 = 2;
pub const BAM_CREF_SKIP: u32 = 3;
pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CHARD_CLIP: u32 = 5;
pub const BAM_CPAD: u32 = 6;
pub const BAM_CEQUAL: u32 = 7;
pub const BAM_CDIFF: u32 = 8;
pub const BAM_CBACK: u32 = 9;
/// `BAM_CIGAR_STR`.
pub const BAM_CIGAR_STR: &[u8; 16] = b"MIDNSHP=XB??????";
/// `BAM_CIGAR_TYPE`: bit 1 = consumes query, bit 2 = consumes reference.
const BAM_CIGAR_TYPE: u32 = 0x3C1A7;
/// `HTS_POS_MAX`.
pub const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;
/// `BAM_MAX_QNAME_LEN`... the SAM spec limit plus NUL is enforced by the writers.
pub const BAM_MAX_QNAME_LEN: usize = 254;

thread_local! {
    /// The largest `l_data` a record may reach: `INT32_MAX`. Tests lower it to reach the
    /// limit checks without gigabytes of input.
    static DATA_LIMIT: std::cell::Cell<usize> = const { std::cell::Cell::new(i32::MAX as usize) };
}

/// `possibly_expand_bam_data(b, bytes)` (`sam_internal.h:53`): `Err` when the record data
/// would grow past `INT32_MAX` bytes (C: `errno = ENOMEM`, return -1; no message of its
/// own, and no caller of this phase prints that errno). Only the size check is modelled:
/// the allocation itself is the `Vec`'s.
pub fn possibly_expand(l_data: usize, bytes: usize) -> Result<(), ()> {
    match l_data.checked_add(bytes) {
        Some(n) if n <= DATA_LIMIT.with(std::cell::Cell::get) => Ok(()),
        _ => Err(()),
    }
}

/// Run `f` with the record-data limit lowered to `limit` (tests only).
#[cfg(test)]
pub(crate) fn with_data_limit<R>(limit: usize, f: impl FnOnce() -> R) -> R {
    let old = DATA_LIMIT.with(|c| c.replace(limit));
    let r = f();
    DATA_LIMIT.with(|c| c.set(old));
    r
}

/// `seq_nt16_str`.
pub const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// `seq_nt16_table` (hts.c): ASCII -> 4-bit code; `0123` are ACGT (colour space), `U` is T.
pub static SEQ_NT16_TABLE: [u8; 256] = {
    const ROWS: [[u8; 16]; 8] = [
        [15; 16],
        [15; 16],
        [15; 16],
        [1, 2, 4, 8, 15, 15, 15, 15, 15, 15, 15, 15, 15, 0, 15, 15],
        [15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15],
        [15, 15, 5, 6, 8, 8, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15],
        [15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15],
        [15, 15, 5, 6, 8, 8, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15],
    ];
    let mut t = [15u8; 256];
    let mut r = 0;
    while r < 8 {
        let mut c = 0;
        while c < 16 {
            t[r * 16 + c] = ROWS[r][c];
            c += 1;
        }
        r += 1;
    }
    t
};

/// `bam_cigar_table`: CIGAR operator character -> op code, -1 if invalid.
pub fn cigar_op_of(c: u8) -> i32 {
    match c {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        b'X' => 8,
        b'B' => 9,
        _ => -1,
    }
}

/// `bam_cigar_type(op)`.
pub fn cigar_type(op: u32) -> u32 {
    (BAM_CIGAR_TYPE >> ((op & 0xf) << 1)) & 3
}

/// `bam1_core_t`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Core {
    pub pos: i64,
    pub tid: i32,
    pub bin: u16,
    pub qual: u8,
    pub l_extranul: u8,
    pub flag: u16,
    pub l_qname: u16,
    pub n_cigar: u32,
    pub l_qseq: i32,
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i64,
}

/// `bam1_t`: core fields plus `data` (qname incl. NUL padding, cigar, seq, qual, aux).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Bam1 {
    pub core: Core,
    pub data: Vec<u8>,
}

impl Bam1 {
    pub fn l_data(&self) -> usize {
        self.data.len()
    }
    /// `bam_get_qname` up to its first NUL.
    pub fn qname(&self) -> &[u8] {
        let q = &self.data[..usize::from(self.core.l_qname).min(self.data.len())];
        &q[..find_nul(q).unwrap_or(q.len())]
    }
    pub fn cigar_offset(&self) -> usize {
        usize::from(self.core.l_qname)
    }
    /// CIGAR operation `i`.
    pub fn cigar_op(&self, i: usize) -> u32 {
        let o = self.cigar_offset() + 4 * i;
        u32::from_le_bytes(self.data[o..o + 4].try_into().expect("4 bytes"))
    }
    /// The CIGAR operations in place (`bam_get_cigar`).
    pub fn cigar_ops(&self) -> impl ExactSizeIterator<Item = u32> + Clone + '_ {
        let d: &[u8] = match self.core.n_cigar as usize {
            0 => &[],
            n => &self.data[self.cigar_offset()..self.cigar_offset() + 4 * n],
        };
        d.as_chunks::<4>().0.iter().map(|w| u32::from_le_bytes(*w))
    }
    pub fn cigar(&self) -> Vec<u32> {
        self.cigar_ops().collect()
    }
    pub fn seq_offset(&self) -> usize {
        self.cigar_offset() + 4 * self.core.n_cigar as usize
    }
    pub fn qual_offset(&self) -> usize {
        self.seq_offset() + ((self.core.l_qseq as usize + 1) >> 1)
    }
    pub fn aux_offset(&self) -> usize {
        self.qual_offset() + self.core.l_qseq as usize
    }
    pub fn aux(&self) -> &[u8] {
        &self.data[self.aux_offset().min(self.data.len())..]
    }

    /// `bam_endpos`.
    pub fn endpos(&self) -> i64 {
        let mut rlen = if self.core.flag & BAM_FUNMAP != 0 {
            0
        } else {
            cigar_len(self.cigar_ops(), 2)
        };
        if rlen == 0 {
            rlen = 1;
        }
        self.core.pos + rlen
    }

    /// `bam_aux_get(b, tag)`: offset in `data` of the type byte, `Ok(None)` when absent
    /// (`errno == ENOENT`), `Err(())` on corrupt aux data (logged as htslib does).
    pub fn aux_get(&self, tag: &[u8; 2], log: &mut Log<'_>) -> Result<Option<usize>, ()> {
        let end = self.data.len();
        let first = self.aux_offset();
        // bam_aux_first
        if (end as i64) - (first as i64) <= 2 {
            return Ok(None);
        }
        let mut s = first + 2;
        loop {
            if self.data[s - 2] == tag[0] && self.data[s - 1] == tag[1] {
                let Some(e) = skip_aux(&self.data, s, end) else {
                    self.corrupt(log, "bam_aux_get");
                    return Err(());
                };
                if (self.data[s] == b'Z' || self.data[s] == b'H') && self.data[e - 1] != 0 {
                    self.corrupt(log, "bam_aux_get");
                    return Err(());
                }
                return Ok(Some(s));
            }
            // bam_aux_next
            let Some(next) = skip_aux(&self.data, s, end) else {
                self.corrupt(log, "bam_aux_next");
                return Err(());
            };
            if (end as i64) - (next as i64) <= 2 {
                return Ok(None);
            }
            s = next + 2;
        }
    }

    /// [`Bam1::aux_get`] with the `errno` C's `bam_aux_get` leaves when it returns NULL
    /// (sam.c:4837-4881): `ENOENT` from `bam_aux_first` / `bam_aux_next` when the tag is
    /// absent, `EINVAL` when the aux data is corrupt (logged).
    pub fn aux_get_errno(&self, tag: &[u8; 2], log: &mut Log<'_>) -> Result<usize, Errno> {
        match self.aux_get(tag, log) {
            Ok(Some(o)) => Ok(o),
            Ok(None) => Err(Errno::NoEnt),
            Err(()) => Err(Errno::Inval),
        }
    }

    fn corrupt(&self, log: &mut Log<'_>, func: &str) {
        let mut m = b"Corrupted aux data for read ".to_vec();
        m.extend_from_slice(self.qname());
        m.extend_from_slice(format!(" flag {}", self.core.flag).as_bytes());
        log.error(func, m);
    }

    /// `bam_tag2cigar(b, recal_bin, give_warning)`: 0 untouched, 1 CIGAR taken from `CG`,
    /// -1 on error.
    pub fn tag2cigar(&mut self, recal_bin: bool, give_warning: bool, log: &mut Log<'_>) -> i32 {
        self.tag2cigar_errno(recal_bin, give_warning, log).0
    }

    /// [Bam1::tag2cigar] with the `errno` it leaves: `EINVAL` for bad aux data
    /// (`bam_aux_get`), `ENOMEM` when the record cannot grow, `ENOENT` when the CIGAR is the
    /// placeholder and there is no `CG` tag (result 0), unchanged otherwise.
    pub fn tag2cigar_errno(
        &mut self,
        recal_bin: bool,
        give_warning: bool,
        log: &mut Log<'_>,
    ) -> (i32, Option<crate::log::Errno>) {
        use crate::log::Errno;
        let c = self.core;
        if c.n_cigar == 0 {
            return (0, None);
        }
        let test_cg = BAM_CSOFT_CLIP | ((c.l_qseq as u32) << 4);
        if test_cg != self.cigar_op(0) {
            return (0, None);
        }
        if c.tid < 0 || c.pos < 0 {
            return (0, None);
        }
        let cg = match self.aux_get(b"CG", log) {
            Err(()) => return (-1, Some(Errno::Inval)),
            // `bam_aux_get` sets ENOENT when the tag is not there, and nothing clears it:
            // a later read error of the same run prints it ("...: No such file or
            // directory"; phase 1 fuzz, seed 20270101)
            Ok(None) => return (0, Some(Errno::NoEnt)),
            Ok(Some(o)) => o,
        };
        if self.data[cg] != b'B' || !(self.data[cg + 1] == b'I' || self.data[cg + 1] == b'i') {
            return (0, None);
        }
        let cg_len = u32::from_le_bytes([
            self.data[cg + 2],
            self.data[cg + 3],
            self.data[cg + 4],
            self.data[cg + 5],
        ]);
        if cg_len < c.n_cigar || cg_len >= 1 << 29 {
            return (0, None);
        }
        // move the CG array into the CIGAR slot and drop the tag
        let cigar_st = self.cigar_offset();
        let fake = 4 * c.n_cigar as usize;
        let n4 = 4 * cg_len as usize;
        let cg_st = cg - 2;
        let cg_en = cg_st + 8 + n4;
        // possibly_expand_bam_data(b, n_cigar4 - fake_bytes) (C has already set
        // c->n_cigar = CG_len; the record is refused either way)
        if possibly_expand(self.data.len(), n4 - fake).is_err() {
            self.core.n_cigar = cg_len;
            return (-1, Some(Errno::NoMem));
        }
        let real: Vec<u8> = self.data[cg_st + 8..cg_en].to_vec();
        let mut nd = Vec::with_capacity(self.data.len() + n4);
        nd.extend_from_slice(&self.data[..cigar_st]);
        nd.extend_from_slice(&real);
        nd.extend_from_slice(&self.data[cigar_st + fake..cg_st]);
        nd.extend_from_slice(&self.data[cg_en..]);
        self.data = nd;
        self.core.n_cigar = cg_len;
        if recal_bin {
            self.core.bin = reg2bin(self.core.pos, self.endpos(), 14, 5) as u16;
        }
        if give_warning {
            let mut m = self.qname().to_vec();
            m.extend_from_slice(
                format!(
                    " encodes a CIGAR with {} operators at the CG tag",
                    self.core.n_cigar
                )
                .as_bytes(),
            );
            log.warning("bam_tag2cigar", m);
        }
        if self.core.l_qseq != 0 && self.core.n_cigar != 0 {
            let ql = cigar_len(self.cigar_ops(), 1);
            if ql != i64::from(self.core.l_qseq) {
                log.error(
                    "bam_tag2cigar",
                    "CIGAR and query sequence are of different length",
                );
                return (-1, None);
            }
        }
        (1, None)
    }
}

/// The bytes of an aux value starting at `s` (after the type byte), zero-filled past the
/// end of the data (a value found by [`Bam1::aux_get`] is always complete).
fn aux_bytes<const N: usize>(d: &[u8], s: usize) -> [u8; N] {
    let mut v = [0u8; N];
    for (k, x) in v.iter_mut().enumerate() {
        *x = d.get(s + k).copied().unwrap_or(0);
    }
    v
}

/// `get_int_aux_val(type, s, 0)`: 0 for a type that is not an integer (C: `errno = EINVAL`).
fn int_aux_val(t: u8, d: &[u8], s: usize) -> i64 {
    match t {
        b'c' => i64::from(aux_bytes::<1>(d, s)[0] as i8),
        b'C' => i64::from(aux_bytes::<1>(d, s)[0]),
        b's' => i64::from(i16::from_le_bytes(aux_bytes(d, s))),
        b'S' => i64::from(u16::from_le_bytes(aux_bytes(d, s))),
        b'i' => i64::from(i32::from_le_bytes(aux_bytes(d, s))),
        b'I' => i64::from(u32::from_le_bytes(aux_bytes(d, s))),
        _ => 0,
    }
}

/// `bam_aux2i(s)`: `s` is the offset of the type byte in `d`.
pub fn bam_aux2i(d: &[u8], s: usize) -> i64 {
    int_aux_val(d.get(s).copied().unwrap_or(0), d, s + 1)
}

/// `bam_aux2f(s)`.
pub fn bam_aux2f(d: &[u8], s: usize) -> f64 {
    match d.get(s).copied().unwrap_or(0) {
        b'd' => f64::from_le_bytes(aux_bytes(d, s + 1)),
        b'f' => f64::from(f32::from_le_bytes(aux_bytes(d, s + 1))),
        // an integer as a double (`get_int_aux_val`)
        #[allow(clippy::cast_precision_loss)]
        t => int_aux_val(t, d, s + 1) as f64,
    }
}

/// `bam_aux2A(s)`: the character, 0 when the type is not `A` (C: `errno = EINVAL`).
pub fn bam_aux2a(d: &[u8], s: usize) -> u8 {
    if d.get(s) == Some(&b'A') {
        d.get(s + 1).copied().unwrap_or(0)
    } else {
        0
    }
}

/// `bam_aux2Z(s)`: the C string of a `Z` or `H` value (up to its NUL), `None` for any other
/// type (C: NULL, `errno = EINVAL`).
pub fn bam_aux2z(d: &[u8], s: usize) -> Option<&[u8]> {
    match d.get(s) {
        Some(b'Z' | b'H') => {
            let v = &d[s + 1..];
            Some(&v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())])
        }
        _ => None,
    }
}

impl Bam1 {
    /// `bam_aux_del(b, s)` with `s` the offset of a tag's type byte: 0, or -1 for corrupt
    /// aux data (logged as `bam_aux_remove` logs it).
    pub fn aux_del(&mut self, s: usize, log: &mut Log<'_>) -> i32 {
        let end = self.data.len();
        let Some(next) = skip_aux(&self.data, s, end) else {
            self.corrupt(log, "bam_aux_remove");
            return -1;
        };
        self.data.drain(s - 2..next);
        0
    }

    /// `bam_aux_append(b, tag, type, len, data)`: `Err(ENOMEM)` when the record would grow
    /// past `INT32_MAX` bytes.
    pub fn aux_append(&mut self, tag: &[u8; 2], typ: u8, data: &[u8]) -> Result<(), Errno> {
        let new_len = self.data.len() as u64 + 3 + data.len() as u64;
        if new_len > i32::MAX as u64 {
            return Err(Errno::NoMem);
        }
        self.data.extend_from_slice(tag);
        self.data.push(typ);
        self.data.extend_from_slice(data);
        Ok(())
    }

    /// `bam_aux_first(b)`: the offset of the first tag's type byte, `None` when there is no
    /// tag (`ENOENT`).
    pub fn aux_first(&self) -> Option<usize> {
        let s = self.aux_offset();
        let end = self.data.len();
        if (end as i64) - (s as i64) <= 2 {
            return None;
        }
        Some(s + 2)
    }

    /// `bam_aux_next(b, s)`: the next tag after the one at `s`; `Ok(None)` at the end
    /// (`ENOENT`), `Err(())` for corrupt aux data (logged, `EINVAL`).
    pub fn aux_next(&self, s: usize, log: &mut Log<'_>) -> Result<Option<usize>, ()> {
        let end = self.data.len();
        let Some(next) = skip_aux(&self.data, s, end) else {
            self.corrupt(log, "bam_aux_next");
            return Err(());
        };
        if (end as i64) - (next as i64) <= 2 {
            return Ok(None);
        }
        Ok(Some(next + 2))
    }

    /// `bam_aux_remove(b, s)`: remove the tag at `s`; the offset of the tag that moved into
    /// its place, `Ok(None)` when it was the last (`ENOENT`), `Err(())` for corrupt aux data
    /// (logged, `EINVAL`; nothing removed).
    pub fn aux_remove(&mut self, s: usize, log: &mut Log<'_>) -> Result<Option<usize>, ()> {
        let end = self.data.len();
        let Some(next) = skip_aux(&self.data, s, end) else {
            self.corrupt(log, "bam_aux_remove");
            return Err(());
        };
        self.data.drain(s - 2..next);
        if next >= end {
            return Ok(None);
        }
        Ok(Some(s))
    }
}

/// The parameters of `bam_set1` that describe the alignment.
#[derive(Debug, Clone, Copy)]
pub struct SetAln<'a> {
    pub flag: u16,
    pub tid: i32,
    pub pos: i64,
    pub mapq: u8,
    pub cigar: &'a [u32],
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i64,
}

/// `bam_set1(bam, l_qname, qname, ..., l_seq, seq, qual, l_aux)` (sam.c:533-660): `b` is
/// rebuilt with room for `l_aux` aux bytes that the caller appends (its data ends before
/// them, as `l_data` does in C). `Err(())` after the log line, `errno` = `EINVAL`.
/// `seq` must hold `l_seq` bytes; `qual` `None` is a NULL pointer (all 0xff).
pub fn bam_set1(
    b: &mut Bam1,
    qname: &[u8],
    a: &SetAln<'_>,
    seq: &[u8],
    qual: Option<&[u8]>,
    l_aux: usize,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    // use a default qname "*" if none is provided
    let qname: &[u8] = if qname.is_empty() { b"*" } else { qname };
    let l_qname = qname.len();
    let qname_nuls = 4 - l_qname % 4;
    let (mut rlen, mut qlen) = (0i64, 0i64);
    if a.flag & BAM_FUNMAP == 0 {
        rlen = cigar2rlen(a.cigar);
        qlen = cigar2qlen(a.cigar);
    }
    if rlen == 0 {
        rlen = 1;
    }
    let l_seq = seq.len();
    let fail = |log: &mut Log<'_>, m: &str| {
        log.error("bam_set1", m);
        Err(())
    };
    if l_seq > i32::MAX as usize {
        return fail(log, "Sequence length too long");
    }
    if l_qname > 254 {
        return fail(log, "Query name too long");
    }
    if HTS_POS_MAX - rlen <= a.pos {
        return fail(log, "Read ends beyond highest supported position");
    }
    if a.flag & BAM_FUNMAP == 0 && l_seq > 0 && a.cigar.is_empty() {
        return fail(log, "Mapped query must have a CIGAR");
    }
    if a.flag & BAM_FUNMAP == 0 && l_seq > 0 && l_seq as i64 != qlen {
        return fail(log, "CIGAR and query sequence are of different length");
    }
    let parts = [
        l_qname + qname_nuls,
        a.cigar.len() * 4,
        l_seq.div_ceil(2),
        l_seq,
        l_aux,
    ];
    let mut limit = i32::MAX as usize;
    let mut u = false;
    for p in parts {
        if p <= limit {
            limit -= p;
        } else {
            u = true;
        }
    }
    if u {
        return fail(log, "Size overflow");
    }
    // `realloc_bam_data`: -1 and no message when there is no memory
    b.data.clear();
    if !crate::room::grow(&mut b.data, parts.iter().sum()) {
        return Err(());
    }
    b.core.pos = a.pos;
    b.core.tid = a.tid;
    b.core.bin = reg2bin(a.pos, a.pos + rlen, 14, 5) as u16;
    b.core.qual = a.mapq;
    b.core.l_extranul = (qname_nuls - 1) as u8;
    b.core.flag = a.flag;
    b.core.l_qname = (l_qname + qname_nuls) as u16;
    b.core.n_cigar = a.cigar.len() as u32;
    b.core.l_qseq = l_seq as i32;
    b.core.mtid = a.mtid;
    b.core.mpos = a.mpos;
    b.core.isize = a.isize;
    let d = &mut b.data;
    d.clear();
    // strncpy(cp, qname, l_qname): stops at a NUL and pads with NULs
    let cut = qname.iter().position(|&c| c == 0).unwrap_or(l_qname);
    d.extend_from_slice(&qname[..cut]);
    d.resize(l_qname + qname_nuls, 0);
    for c in a.cigar {
        d.extend_from_slice(&c.to_le_bytes());
    }
    let mut i = 0;
    while i + 1 < l_seq {
        d.push(
            (SEQ_NT16_TABLE[usize::from(seq[i])] << 4) | SEQ_NT16_TABLE[usize::from(seq[i + 1])],
        );
        i += 2;
    }
    if i < l_seq {
        d.push(SEQ_NT16_TABLE[usize::from(seq[i])] << 4);
    }
    match qual {
        Some(q) => d.extend_from_slice(&q[..l_seq]),
        None => d.resize(d.len() + l_seq, 0xff),
    }
    Ok(())
}

/// `aux_type2size`.
pub fn aux_type2size(t: u8) -> u32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => u32::from(t),
        _ => 0,
    }
}

/// `skip_aux(s, end)` with `s` at a type byte: offset after the value, `None` if corrupt.
pub fn skip_aux(d: &[u8], s: usize, end: usize) -> Option<usize> {
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(d[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => {
            // 'Z', 'H'
            Some(find_nul(&d[s..end]).map_or(end, |i| s + i + 1))
        }
        0x42 => {
            // 'B'
            if (end as i64) - (s as i64) < 5 {
                return None;
            }
            let sz = aux_type2size(d[s]);
            let s = s + 1;
            let n = u32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]);
            let s = s + 4;
            // `size * n` is unsigned 32-bit arithmetic in htslib
            let bytes = sz.wrapping_mul(n);
            if sz == 0 || (end as i64) - (s as i64) < i64::from(bytes) {
                return None;
            }
            Some(s + bytes as usize)
        }
        0 => None,
        sz => {
            if (end as i64) - (s as i64) < i64::from(sz) {
                return None;
            }
            Some(s + sz as usize)
        }
    }
}

/// `memchr(d, 0, len)`.
pub fn find_nul(d: &[u8]) -> Option<usize> {
    find_nul_or(d, 0)
}

/// `memchr(d, c, len)`, as [`find_nul_or`].
pub fn find_byte(d: &[u8], c: u8) -> Option<usize> {
    let mut at = 0;
    loop {
        // a NUL that is not looked for is passed by
        let n = at + find_nul_or(&d[at..], c)?;
        if d[n] == c {
            return Some(n);
        }
        at = n + 1;
    }
}

/// The first NUL or `c` in `d`, in words of 8 bytes: the lowest zero byte of `w` is the
/// lowest byte whose top bit `(w - 0x01..) & !w & 0x80..` sets.
#[inline]
pub fn find_nul_or(d: &[u8], c: u8) -> Option<usize> {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let zero_bytes = |w: u64| w.wrapping_sub(ONES) & !w & (ONES << 7);
    let (words, rest) = d.as_chunks::<8>();
    let mut at = 0;
    for w in words {
        let w = u64::from_le_bytes(*w);
        let z = zero_bytes(w) | zero_bytes(w ^ (ONES * u64::from(c)));
        if z != 0 {
            return Some(at + (z.trailing_zeros() >> 3) as usize);
        }
        at += 8;
    }
    let r = rest.iter().position(|&x| x == 0 || x == c)?;
    Some(at + r)
}

/// The sum of the lengths of the operations that consume the query (`which` 1) or the
/// reference (2); the filter is an AND, as whether an operation counts is not predictable.
pub fn cigar_len(ops: impl Iterator<Item = u32>, which: u32) -> i64 {
    ops.map(|x| {
        let counts = u32::from(cigar_type(x) & which != 0).wrapping_neg();
        i64::from((x >> 4) & counts)
    })
    .sum()
}

/// [`cigar_len`] for both, in one pass (`bam_cigar2rqlens`): the query, the reference.
#[inline]
pub fn cigar_lens(ops: impl Iterator<Item = u32>) -> (i64, i64) {
    let (mut q, mut r) = (0, 0);
    for x in ops {
        let (t, len) = (cigar_type(x), x >> 4);
        q += i64::from(len & (t & 1).wrapping_neg());
        r += i64::from(len & (t >> 1).wrapping_neg());
    }
    (q, r)
}

/// `bam_cigar2qlen`.
pub fn cigar2qlen(c: &[u32]) -> i64 {
    cigar_len(c.iter().copied(), 1)
}

/// `bam_cigar2rlen`.
pub fn cigar2rlen(c: &[u32]) -> i64 {
    cigar_len(c.iter().copied(), 2)
}

/// `hts_reg2bin(beg, end, min_shift, n_lvls)` (the `int` result, as C computes it).
pub fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let mut s = min_shift;
    let mut t: i32 = (1i32.wrapping_shl((n_lvls * 3) as u32) - 1) / 7;
    let end = end - 1;
    let mut l = n_lvls;
    while l > 0 {
        if (beg >> s) == (end >> s) {
            return (i64::from(t) + (beg >> s)) as i32;
        }
        l -= 1;
        s += 3;
        t -= 1i32.wrapping_shl((l * 3) as u32);
    }
    0
}

/// `bam_flag2str`.
pub fn flag2str(flag: i32) -> String {
    const NAMES: [(i32, &str); 12] = [
        (1, "PAIRED"),
        (2, "PROPER_PAIR"),
        (4, "UNMAP"),
        (8, "MUNMAP"),
        (16, "REVERSE"),
        (32, "MREVERSE"),
        (64, "READ1"),
        (128, "READ2"),
        (256, "SECONDARY"),
        (512, "QCFAIL"),
        (1024, "DUP"),
        (2048, "SUPPLEMENTARY"),
    ];
    let mut s = String::new();
    for (bit, name) in NAMES {
        if flag & bit != 0 {
            if !s.is_empty() {
                s.push(',');
            }
            s.push_str(name);
        }
    }
    s
}

/// C `strtol(str, &end, base)` on a 64-bit `long`: (value, bytes consumed). `base` 0, 10
/// or 16.
pub fn strtol(s: &[u8], base: u32) -> (i64, usize) {
    let (v, used, _) = strtol_errno(s, base);
    (v, used)
}

/// glibc `strtol` with its `errno`: (value, bytes consumed, `errno == ERANGE`). Out of
/// range, the value is `LONG_MAX` / `LONG_MIN` and ERANGE is set; `LONG_MAX`,
/// `-LONG_MAX - 1` and every value between are valid, whatever the base or prefix
/// (`0x7fffffffffffffff` and `-0x8000000000000000` included). glibc `strtol` sets EINVAL
/// only for a bad base, which no caller passes, and no digits is end = start, not an errno
/// (from knowledge of glibc `stdlib/strtol_l.c`).
pub fn strtol_errno(s: &[u8], base: u32) -> (i64, usize, bool) {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut b = base;
    if (b == 0 || b == 16)
        && i + 1 < s.len()
        && s[i] == b'0'
        && (s[i + 1] == b'x' || s[i + 1] == b'X')
        && s.get(i + 2).is_some_and(u8::is_ascii_hexdigit)
    {
        i += 2;
        b = 16;
    } else if b == 0 {
        b = if i < s.len() && s[i] == b'0' { 8 } else { 10 };
    }
    let start = i;
    let mut acc: u64 = 0;
    let mut overflow = false;
    while i < s.len() {
        let d = match s[i] {
            c @ b'0'..=b'9' => u32::from(c - b'0'),
            c @ b'a'..=b'z' => u32::from(c - b'a') + 10,
            c @ b'A'..=b'Z' => u32::from(c - b'A') + 10,
            _ => break,
        };
        if d >= b {
            break;
        }
        match acc
            .checked_mul(u64::from(b))
            .and_then(|v| v.checked_add(u64::from(d)))
        {
            Some(v) => acc = v,
            None => overflow = true,
        }
        i += 1;
    }
    if i == start {
        return (0, 0, false);
    }
    let lim = if neg { 1u64 << 63 } else { (1u64 << 63) - 1 };
    if overflow || acc > lim {
        return (if neg { i64::MIN } else { i64::MAX }, i, true);
    }
    let v = if neg {
        (acc as i64).wrapping_neg()
    } else {
        acc as i64
    };
    (v, i, false)
}

/// C `strtoul(str, &end, 0)` on a 64-bit `unsigned long`: (value, bytes consumed).
pub fn strtoul(s: &[u8]) -> (u64, usize) {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut b = 10u64;
    if i + 1 < s.len()
        && s[i] == b'0'
        && (s[i + 1] == b'x' || s[i + 1] == b'X')
        && s.get(i + 2).is_some_and(u8::is_ascii_hexdigit)
    {
        i += 2;
        b = 16;
    } else if i < s.len() && s[i] == b'0' {
        b = 8;
    }
    let start = i;
    let mut acc: u64 = 0;
    let mut overflow = false;
    while i < s.len() {
        let d = match s[i] {
            c @ b'0'..=b'9' => u64::from(c - b'0'),
            c @ b'a'..=b'z' => u64::from(c - b'a') + 10,
            c @ b'A'..=b'Z' => u64::from(c - b'A') + 10,
            _ => break,
        };
        if d >= b {
            break;
        }
        match acc.checked_mul(b).and_then(|v| v.checked_add(d)) {
            Some(v) => acc = v,
            None => overflow = true,
        }
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    if overflow {
        return (u64::MAX, i);
    }
    (if neg { acc.wrapping_neg() } else { acc }, i)
}

/// `bam_str2flag`: -1 when the text is neither a number nor a list of flag names.
pub fn str2flag(s: &str) -> i32 {
    const NAMES: [(&str, i32); 12] = [
        ("PAIRED", 1),
        ("PROPER_PAIR", 2),
        ("UNMAP", 4),
        ("MUNMAP", 8),
        ("REVERSE", 16),
        ("MREVERSE", 32),
        ("READ1", 64),
        ("READ2", 128),
        ("SECONDARY", 256),
        ("QCFAIL", 512),
        ("DUP", 1024),
        ("SUPPLEMENTARY", 2048),
    ];
    let b = s.as_bytes();
    let (v, used) = strtol(b, 0);
    if used != 0 {
        // `return flag;` converts the long to int
        return v as i32;
    }
    let mut flag = 0;
    if b.is_empty() {
        return 0;
    }
    let mut beg = 0;
    loop {
        let mut end = beg;
        while end < b.len() && b[end] != b',' {
            end += 1;
        }
        let tok = &b[beg..end];
        let Some(&(_, bit)) = NAMES
            .iter()
            .find(|(n, _)| n.len() == tok.len() && n.as_bytes().eq_ignore_ascii_case(tok))
        else {
            return -1;
        };
        flag |= bit;
        if end >= b.len() {
            break;
        }
        beg = end + 1;
    }
    flag
}

#[cfg(test)]
mod tests {
    use super::*;

    /// B9: the errno `bam_aux_get` leaves: ENOENT for an absent tag (also after a `Z`
    /// value with no NUL, which `skip_aux` ends at `end`), EINVAL for corrupt aux data.
    #[test]
    fn aux_get_leaves_enoent_or_einval() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut b = Bam1::default();
        b.core.l_qname = 2;
        b.data = b"r\0XXZab".to_vec();
        assert_eq!(b.aux_get_errno(b"XX", &mut log), Err(Errno::Inval));
        assert_eq!(b.aux_get_errno(b"YY", &mut log), Err(Errno::NoEnt));
        // a B array claiming more elements than there are bytes
        b.data = b"r\0XXBc\x09\0\0\0\x01YYA!".to_vec();
        assert_eq!(b.aux_get_errno(b"YY", &mut log), Err(Errno::Inval));
        b.data = b"r\0XXA!YYA?".to_vec();
        assert_eq!(b.aux_get_errno(b"YY", &mut log), Ok(8));
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::bam_aux_get] Corrupted aux data for read r flag 0\n\
             [E::bam_aux_next] Corrupted aux data for read r flag 0\n"
        );
    }

    #[test]
    fn reg2bin_matches_known_bins() {
        assert_eq!(reg2bin(-1, 0, 14, 5), 4680);
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
    }

    #[test]
    fn str2flag_follows_strtol_and_names() {
        assert_eq!(str2flag("0x10"), 16);
        assert_eq!(str2flag("010"), 8);
        assert_eq!(str2flag("12abc"), 12);
        assert_eq!(str2flag("paired,Dup"), 1025);
        assert_eq!(str2flag("PAIRED,"), -1);
        assert_eq!(str2flag("PAIRED,,DUP"), -1);
        assert_eq!(str2flag(""), 0);
        assert_eq!(str2flag("4294967296"), 0);
        assert_eq!(str2flag("-1"), -1);
        assert_eq!(str2flag(" 7"), 7);
        assert_eq!(str2flag("0x"), 0);
    }

    #[test]
    fn flag2str_lists_known_bits_in_order() {
        assert_eq!(
            flag2str(0xfff | 0x1000),
            "PAIRED,PROPER_PAIR,UNMAP,MUNMAP,REVERSE,MREVERSE,READ1,READ2,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
        );
        assert_eq!(flag2str(0), "");
    }

    #[test]
    fn nt16_table_is_htslibs() {
        assert_eq!(SEQ_NT16_TABLE[b'a' as usize], 1);
        assert_eq!(SEQ_NT16_TABLE[b'=' as usize], 0);
        assert_eq!(SEQ_NT16_TABLE[b'.' as usize], 15);
        assert_eq!(SEQ_NT16_TABLE[b'u' as usize], 8);
        assert_eq!(SEQ_NT16_TABLE[b'*' as usize], 15);
        assert_eq!(SEQ_NT16_TABLE[b'0' as usize], 1);
        assert_eq!(SEQ_NT16_TABLE[b'3' as usize], 8);
    }
}
