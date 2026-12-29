//! BAM reading without samtools: header, `.bai` index, record views and an ordered record stream.
use crate::bgzf::{SeqReader, Stream};
use anyhow::{Context, Result, bail};
use std::borrow::Cow;
use std::path::{Path, PathBuf};

pub const FPAIRED: u16 = 0x1;
pub const FPROPER: u16 = 0x2;
pub const FUNMAP: u16 = 0x4;
pub const FMUNMAP: u16 = 0x8;
pub const FREVERSE: u16 = 0x10;
pub const FSECONDARY: u16 = 0x100;
pub const FQCFAIL: u16 = 0x200;
pub const FDUP: u16 = 0x400;

pub const CMATCH: u32 = 0;
pub const CINS: u32 = 1;
pub const CDEL: u32 = 2;
pub const CREF_SKIP: u32 = 3;
pub const CSOFT_CLIP: u32 = 4;
pub const CHARD_CLIP: u32 = 5;
pub const CPAD: u32 = 6;
pub const CEQUAL: u32 = 7;
pub const CDIFF: u32 = 8;
const CIGAR_CHARS: &[u8; 9] = b"MIDNSHP=X";

/// Operations that consume the reference (M, D, N, =, X).
pub fn consumes_ref(op: u32) -> bool {
    matches!(op, CMATCH | CDEL | CREF_SKIP | CEQUAL | CDIFF)
}
pub fn cigar_char(op: u32) -> char {
    CIGAR_CHARS.get(op as usize).map_or('?', |&c| c as char)
}
/// Operations that consume the query (M, I, S, =, X).
pub fn consumes_query(op: u32) -> bool {
    matches!(op, CMATCH | CINS | CSOFT_CLIP | CEQUAL | CDIFF)
}
/// Reference length of a CIGAR (htslib `bam_cigar2rlen`).
pub fn rlen(cigar: &[u32]) -> i64 {
    cigar
        .iter()
        .filter(|&&c| consumes_ref(c & 0xf))
        .map(|&c| i64::from(c >> 4))
        .sum()
}

#[derive(Debug, Clone)]
pub struct Header {
    pub text: String,
    pub refs: Vec<(String, u64)>,
}
impl Header {
    pub fn tid(&self, name: &str) -> Option<usize> {
        self.refs.iter().position(|(n, _)| n == name)
    }
}

pub fn read_header(path: &Path) -> Result<Header> {
    let mut r = SeqReader::open(path, 0)?;
    if r.read_exact_vec(4)? != b"BAM\x01" {
        bail!(
            "{} is not a BAM file (CRAM and SAM are not supported)",
            path.display()
        );
    }
    let l_text = le_u32(&r.read_exact_vec(4)?) as usize;
    let text = String::from_utf8_lossy(&r.read_exact_vec(l_text)?)
        .trim_end_matches('\0')
        .to_string();
    let n_ref = le_u32(&r.read_exact_vec(4)?) as usize;
    let mut refs = Vec::with_capacity(n_ref.min(1 << 16));
    for _ in 0..n_ref {
        let l_name = le_u32(&r.read_exact_vec(4)?) as usize;
        let name = r.read_exact_vec(l_name)?;
        let name = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
        let name = String::from_utf8_lossy(name).into_owned();
        let len = u64::from(le_u32(&r.read_exact_vec(4)?));
        refs.push((name, len));
    }
    Ok(Header { text, refs })
}

fn le_u32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
fn le_u64(b: &[u8]) -> u64 {
    u64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

/// What the `.bai` says about one reference sequence.
#[derive(Debug, Clone, Default)]
pub struct RefIndex {
    /// Virtual offset of its first record.
    pub beg: Option<u64>,
    /// The index carried htslib's metadata pseudo-bin, so `mapped + unmapped` is the exact
    /// number of records of this reference.
    pub has_meta: bool,
    pub mapped: u64,
    pub unmapped: u64,
    /// Linear index: smallest virtual offset of a record overlapping each 16 kb window.
    pub ioffsets: Vec<u64>,
}

#[derive(Debug, Clone)]
pub struct Bai {
    pub refs: Vec<RefIndex>,
    pub no_coor: u64,
}

/// `<bam>.bai`, else the BAM name with `.bai` in place of `.bam`.
pub fn find_bai(bam: &Path) -> Option<PathBuf> {
    let a = PathBuf::from(format!("{}.bai", bam.display()));
    let b = bam.with_extension("bai");
    [a, b].into_iter().find(|p| p.exists())
}

pub fn read_bai(path: &Path) -> Result<Bai> {
    let d = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut c = Cursor { d: &d, i: 0 };
    if c.take(4)? != b"BAI" {
        bail!("{} is not a BAM index (.bai)", path.display());
    }
    let n_ref = c.u32()? as usize;
    let refs = parse_refs(&mut c, n_ref)?;
    let no_coor = c.u64().unwrap_or(0);
    Ok(Bai { refs, no_coor })
}

/// The per-reference part shared by `.bai` and `.tbi`: bins (with the 37450 metadata pseudo-bin)
/// and the linear index.
fn parse_refs(c: &mut Cursor<'_>, n_ref: usize) -> Result<Vec<RefIndex>> {
    // every reference takes at least 8 bytes, so the file bounds the count we believe
    let mut refs = Vec::with_capacity(n_ref.min(c.d.len() / 8));
    for _ in 0..n_ref {
        let mut r = RefIndex::default();
        let mut min_chunk: Option<u64> = None;
        let n_bin = c.u32()?;
        for _ in 0..n_bin {
            let bin = c.u32()?;
            let n_chunk = c.u32()?;
            if bin == 37450 && n_chunk == 2 {
                r.beg = Some(c.u64()?);
                c.u64()?;
                r.mapped = c.u64()?;
                r.unmapped = c.u64()?;
                r.has_meta = true;
            } else {
                for _ in 0..n_chunk {
                    let beg = c.u64()?;
                    c.u64()?;
                    min_chunk = Some(min_chunk.map_or(beg, |m| m.min(beg)));
                }
            }
        }
        // An empty reference has no chunks; some writers still emit a pseudo-bin for it with
        // offset 0 (the BAM header), which must not be taken as "records start here".
        if r.beg.is_none() || (r.has_meta && r.mapped + r.unmapped == 0) {
            r.beg = min_chunk;
        }
        let n_intv = c.u32()? as usize;
        r.ioffsets = (0..n_intv).map(|_| c.u64()).collect::<Result<_>>()?;
        refs.push(r);
    }
    Ok(refs)
}

/// A tabix index (`.tbi`): sequence names and where each one starts.
#[derive(Debug, Clone)]
pub struct Tbi {
    pub names: Vec<String>,
    pub refs: Vec<RefIndex>,
}

pub fn read_tbi(path: &Path) -> Result<Tbi> {
    let raw = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let (ranges, _) = crate::bgzf::split_blocks(&raw)?;
    let d = crate::bgzf::inflate_blocks(&raw, &ranges)?;
    let mut c = Cursor { d: &d, i: 0 };
    if c.take(4)? != b"TBI" {
        bail!("{} is not a tabix index (.tbi)", path.display());
    }
    let n_ref = c.u32()? as usize;
    for _ in 0..6 {
        c.u32()?; // format, col_seq, col_beg, col_end, meta, skip
    }
    let l_nm = c.u32()? as usize;
    let names = c
        .take(l_nm)?
        .split(|&b| b == 0)
        .filter(|n| !n.is_empty())
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .collect();
    let refs = parse_refs(&mut c, n_ref)?;
    Ok(Tbi { names, refs })
}

struct Cursor<'a> {
    d: &'a [u8],
    i: usize,
}
impl Cursor<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        let s = self
            .d
            .get(self.i..self.i + n)
            .context("truncated .bai index")?;
        self.i += n;
        Ok(s)
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(le_u32(self.take(4)?))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(le_u64(self.take(8)?))
    }
}

/// A view of one BAM record (the bytes after its 4-byte length).
#[derive(Debug, Clone, Copy)]
pub struct Rec<'a> {
    b: &'a [u8],
    l_name: usize,
    n_cigar: usize,
    l_seq: usize,
    /// Byte offset and op count of a `CG:B,I` long CIGAR that replaces the placeholder.
    cg: Option<(usize, usize)>,
}

impl<'a> Rec<'a> {
    pub fn parse(b: &'a [u8]) -> Result<Self> {
        if b.len() < 32 {
            bail!("corrupt BAM record (shorter than its fixed fields)");
        }
        let l_name = usize::from(b[8]);
        let n_cigar = usize::from(u16::from_le_bytes([b[12], b[13]]));
        let l_seq = i32::from_le_bytes([b[16], b[17], b[18], b[19]]);
        let Ok(l_seq) = usize::try_from(l_seq) else {
            bail!("corrupt BAM record (negative sequence length)");
        };
        if 32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq > b.len() || l_name == 0 {
            bail!("corrupt BAM record (fields overrun the record)");
        }
        let mut r = Self {
            b,
            l_name,
            n_cigar,
            l_seq,
            cg: None,
        };
        r.cg = r.find_cg()?;
        // htslib `bam_read1`: a mapped read's CIGAR must account for every base of SEQ, or the
        // record is refused (samtools stops with "CIGAR and query sequence lengths differ").
        if r.flag() & FUNMAP == 0 && r.l_seq > 0 && r.n_ops() > 0 {
            let q = r.qlen();
            if q != r.l_seq as i64 {
                bail!(
                    "corrupt BAM record {}: its CIGAR covers {q} query bases but SEQ has {}",
                    String::from_utf8_lossy(r.name()),
                    r.l_seq
                );
            }
        }
        Ok(r)
    }
    /// Number of CIGAR operations as htslib sees them (after a `CG` tag replaced the placeholder).
    fn n_ops(&self) -> usize {
        self.cg.map_or(self.n_cigar, |(_, n)| n)
    }
    fn ops(&self) -> impl Iterator<Item = u32> + 'a {
        let raw = match self.cg {
            Some((o, n)) => &self.b[o..o + 4 * n],
            None => self.cigar_raw(),
        };
        raw.as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
    }
    /// `bam_cigar2qlen`.
    pub fn qlen(&self) -> i64 {
        self.ops()
            .filter(|&c| consumes_query(c & 0xf))
            .map(|c| i64::from(c >> 4))
            .sum()
    }
    fn i32_at(&self, o: usize) -> i32 {
        i32::from_le_bytes([self.b[o], self.b[o + 1], self.b[o + 2], self.b[o + 3]])
    }
    pub fn tid(&self) -> i32 {
        self.i32_at(0)
    }
    pub fn pos(&self) -> i64 {
        i64::from(self.i32_at(4))
    }
    pub fn mapq(&self) -> u8 {
        self.b[9]
    }
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.b[14], self.b[15]])
    }
    pub fn l_seq(&self) -> usize {
        self.l_seq
    }
    pub fn mtid(&self) -> i32 {
        self.i32_at(20)
    }
    pub fn mpos(&self) -> i64 {
        i64::from(self.i32_at(24))
    }
    pub fn isize(&self) -> i64 {
        i64::from(self.i32_at(28))
    }
    /// Read name as htslib's `bam_get_qname` sees it: up to the first NUL (all of the field when
    /// a writer left the NUL out).
    pub fn name(&self) -> &'a [u8] {
        let q = self.raw_qname();
        &q[..q.iter().position(|&c| c == 0).unwrap_or(q.len())]
    }
    /// The QNAME field as stored, NULs included.
    pub fn raw_qname(&self) -> &'a [u8] {
        &self.b[32..32 + self.l_name]
    }
    fn cigar_raw(&self) -> &'a [u8] {
        let o = 32 + self.l_name;
        &self.b[o..o + 4 * self.n_cigar]
    }
    /// Packed 4-bit sequence.
    pub fn seq(&self) -> &'a [u8] {
        let o = 32 + self.l_name + 4 * self.n_cigar;
        &self.b[o..o + self.l_seq.div_ceil(2)]
    }
    pub fn qual(&self) -> &'a [u8] {
        let o = 32 + self.l_name + 4 * self.n_cigar + self.l_seq.div_ceil(2);
        &self.b[o..o + self.l_seq]
    }
    /// The aux bytes as htslib holds them in memory (a `CG` tag that replaced the CIGAR is
    /// taken out, as `bam_tag2cigar` does).
    pub fn aux_in_memory(&self, out: &mut Vec<u8>) {
        out.clear();
        let start = 32 + self.l_name + 4 * self.n_cigar + self.l_seq.div_ceil(2) + self.l_seq;
        match self.cg {
            None => out.extend_from_slice(&self.b[start..]),
            Some((o, n)) => {
                // "CG" 'B' 'I' <u32 count> precede the ops
                out.extend_from_slice(&self.b[start..o - 8]);
                out.extend_from_slice(&self.b[o + 4 * n..]);
            }
        }
    }
    /// CIGAR as htslib sees it: a long CIGAR kept in the `CG` tag replaces the placeholder.
    pub fn cigar(&self) -> Cow<'a, [u32]> {
        Cow::Owned(self.ops().collect())
    }
    /// The CIGAR into a reusable buffer.
    pub fn cigar_into(&self, out: &mut Vec<u32>) {
        out.clear();
        out.extend(self.ops());
    }
    /// `bam_cigar2rlen` without building the CIGAR.
    pub fn rlen(&self) -> i64 {
        self.ops()
            .filter(|&c| consumes_ref(c & 0xf))
            .map(|c| i64::from(c >> 4))
            .sum()
    }
    /// htslib `bam_tag2cigar`: the first op is the `<l_seq>S` placeholder of a mapped read and
    /// the first `CG` tag is a `B,I`/`B,i` array at least as long as the placeholder CIGAR and
    /// under 2^29 ops. A `CG` of another shape leaves the placeholder in place; damaged aux
    /// data before the tag is an error, as in htslib.
    fn find_cg(&self) -> Result<Option<(usize, usize)>> {
        let raw = self.cigar_raw();
        if raw.len() < 4 || self.tid() < 0 || self.pos() < 0 {
            return Ok(None);
        }
        let placeholder = CSOFT_CLIP | ((self.l_seq as u32) << 4);
        if le_u32(raw) != placeholder {
            return Ok(None);
        }
        let start = 32 + self.l_name + 4 * self.n_cigar + self.l_seq.div_ceil(2) + self.l_seq;
        let a = &self.b[start..];
        let bad = || anyhow::anyhow!("corrupt BAM record (damaged aux fields)");
        let mut i = 0;
        while i < a.len() {
            if i + 3 > a.len() {
                return Err(bad());
            }
            let (tag, ty) = (&a[i..i + 2], a[i + 2]);
            let body = i + 3;
            if tag == b"CG" {
                if ty != b'B' || !matches!(a.get(body), Some(b'I' | b'i')) {
                    return Ok(None);
                }
                let n = le_u32(a.get(body + 1..body + 5).ok_or_else(bad)?) as usize;
                if n < self.n_cigar || n >= 1 << 29 {
                    return Ok(None);
                }
                if body + 5 + 4 * n > a.len() {
                    return Err(bad());
                }
                return Ok(Some((start + body + 5, n)));
            }
            let size = match ty {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                b'd' => 8,
                b'Z' | b'H' => a[body..].iter().position(|&x| x == 0).ok_or_else(bad)? + 1,
                b'B' => {
                    let sub = *a.get(body).ok_or_else(bad)?;
                    let n = le_u32(a.get(body + 1..body + 5).ok_or_else(bad)?) as usize;
                    let w = match sub {
                        b'c' | b'C' => 1,
                        b's' | b'S' => 2,
                        b'i' | b'I' | b'f' => 4,
                        _ => return Err(bad()),
                    };
                    5 + n * w
                }
                _ => return Err(bad()),
            };
            i = body + size;
            if i > a.len() {
                return Err(bad());
            }
        }
        Ok(None)
    }
    /// SAM text of the CIGAR ("*" when empty), as `samtools view` prints it.
    pub fn cigar_string(&self) -> String {
        let c = self.cigar();
        if c.is_empty() {
            return "*".into();
        }
        c.iter()
            .map(|&x| format!("{}{}", x >> 4, cigar_char(x & 0xf)))
            .collect()
    }
    /// `bam_endpos`: end of the alignment, at least pos+1.
    pub fn endpos(&self, cigar: &[u32]) -> i64 {
        let r = if self.flag() & FUNMAP != 0 {
            0
        } else {
            rlen(cigar)
        };
        self.pos() + r.max(1)
    }
}

/// 4-bit base code at query position `i` of a packed sequence.
pub fn seqi(seq: &[u8], i: usize) -> u8 {
    let b = seq[i >> 1];
    if i & 1 == 0 { b >> 4 } else { b & 0xf }
}
pub const NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// A record's `block_size`, refused as htslib refuses it (under 32 or over `INT_MAX`).
fn record_len(b: &[u8]) -> Result<usize> {
    let bs = le_u32(b);
    if bs < 32 || bs > i32::MAX as u32 {
        bail!("corrupt BAM record (length field {bs})");
    }
    Ok(bs as usize)
}

/// Ordered BAM records from a virtual offset onward (one sequential pass, parallel inflate).
#[derive(Debug)]
pub struct RecordReader {
    s: Stream,
    cur: Vec<u8>,
    off: usize,
    straddle: Vec<u8>,
    last: Option<(bool, usize, usize)>,
    held: bool,
}

impl RecordReader {
    pub fn open(path: &Path, voffset: u64) -> Result<Self> {
        let mut s = Stream::open(path, voffset >> 16)?;
        let cur = s.next_batch()?.unwrap_or_default();
        let off = (voffset & 0xffff) as usize;
        if off > cur.len() {
            bail!("index offset points past the data (stale .bai?)");
        }
        Ok(Self {
            s,
            cur,
            off,
            straddle: Vec::new(),
            last: None,
            held: false,
        })
    }

    /// Make the next `next_record()` return the record it returned last time.
    pub fn hold(&mut self) {
        self.held = true;
    }

    fn slice(&self, (in_straddle, s, e): (bool, usize, usize)) -> &[u8] {
        if in_straddle {
            &self.straddle[s..e]
        } else {
            &self.cur[s..e]
        }
    }

    /// Bytes of the next record (without its length prefix), or `None` at end of file.
    pub fn next_record(&mut self) -> Result<Option<&[u8]>> {
        if self.held {
            self.held = false;
            return Ok(self.last.map(|l| self.slice(l)));
        }
        let avail = self.cur.len() - self.off;
        if avail >= 4 {
            let bs = record_len(&self.cur[self.off..])?;
            if avail >= 4 + bs {
                let s = self.off + 4;
                self.off = s + bs;
                self.last = Some((false, s, s + bs));
                return Ok(self.last.map(|l| self.slice(l)));
            }
        }
        // The record continues in the next batch: assemble just this record.
        let mut rec = std::mem::take(&mut self.straddle);
        rec.clear();
        rec.extend_from_slice(&self.cur[self.off..]);
        self.off = self.cur.len();
        loop {
            // Exactly `need` bytes are ever copied, so `rec` never overshoots the record.
            let need = if rec.len() >= 4 {
                4 + record_len(&rec)?
            } else {
                4
            };
            if rec.len() >= 4 && rec.len() == need {
                break;
            }
            if self.off >= self.cur.len() {
                match self.s.next_batch()? {
                    Some(b) => {
                        let old = std::mem::replace(&mut self.cur, b);
                        self.s.recycle(old);
                        self.off = 0;
                    }
                    None => {
                        if rec.is_empty() {
                            self.straddle = rec;
                            self.last = None;
                            return Ok(None);
                        }
                        bail!("BAM file ends inside a record (truncated file)");
                    }
                }
            }
            let take = (need - rec.len()).min(self.cur.len() - self.off);
            rec.extend_from_slice(&self.cur[self.off..self.off + take]);
            self.off += take;
        }
        let total = 4 + le_u32(&rec) as usize;
        self.straddle = rec;
        self.last = Some((true, 4, total));
        Ok(self.last.map(|l| self.slice(l)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rlen_counts_reference_ops_only() {
        // 5S 10M 2I 3D 4N 6M
        let c = [
            5 << 4 | CSOFT_CLIP,
            10 << 4 | CMATCH,
            2 << 4 | CINS,
            3 << 4 | CDEL,
            4 << 4 | CREF_SKIP,
            6 << 4 | CMATCH,
        ];
        assert_eq!(rlen(&c), 23);
    }

    #[test]
    fn seqi_unpacks_high_then_low_nibble() {
        let s = [0x12, 0x48];
        assert_eq!(
            (0..4)
                .map(|i| NT16_STR[seqi(&s, i) as usize])
                .collect::<Vec<_>>(),
            b"ACGT"
        );
    }

    /// A raw record (the bytes after block_size) with the given name bytes as stored.
    fn raw(name: &[u8], flag: u16, cigar: &[u32], seq_len: usize, aux: &[u8]) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(&10i32.to_le_bytes());
        b.push(u8::try_from(name.len()).expect("name"));
        b.push(60);
        b.extend_from_slice(&0u16.to_le_bytes());
        b.extend_from_slice(&u16::try_from(cigar.len()).expect("cigar").to_le_bytes());
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&i32::try_from(seq_len).expect("seq").to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name);
        for c in cigar {
            b.extend_from_slice(&c.to_le_bytes());
        }
        b.extend(std::iter::repeat_n(0x11u8, seq_len.div_ceil(2)));
        b.extend(std::iter::repeat_n(30u8, seq_len));
        b.extend_from_slice(aux);
        b
    }

    #[test]
    fn cigar_and_seq_lengths_must_agree_for_mapped_reads() {
        let ok = raw(b"r\0", 0, &[4 << 4 | CMATCH], 4, b"");
        assert!(Rec::parse(&ok).is_ok());
        let bad = raw(b"r\0", 0, &[5 << 4 | CMATCH], 4, b"");
        let e = Rec::parse(&bad).expect_err("htslib refuses this record");
        assert!(format!("{e:#}").contains("query bases"), "{e:#}");
        // unmapped, or no SEQ: htslib does not check
        assert!(Rec::parse(&raw(b"r\0", FUNMAP, &[5 << 4 | CMATCH], 4, b"")).is_ok());
        assert!(Rec::parse(&raw(b"r\0", 0, &[5 << 4 | CMATCH], 0, b"")).is_ok());
    }

    #[test]
    fn name_is_kept_whole_when_its_nul_is_missing() {
        assert_eq!(
            Rec::parse(&raw(b"abc\0", 0, &[], 0, b""))
                .expect("r")
                .name(),
            b"abc"
        );
        assert_eq!(
            Rec::parse(&raw(b"abc", 0, &[], 0, b"")).expect("r").name(),
            b"abc"
        );
    }

    #[test]
    fn cg_tag_follows_htslib_rules() {
        let place = [4 << 4 | CSOFT_CLIP, 9 << 4 | CREF_SKIP];
        let ops = [
            1 << 4 | CMATCH,
            1 << 4 | CINS,
            1 << 4 | CMATCH,
            1 << 4 | CINS,
        ];
        let cg = |ty: u8, sub: u8, v: &[u32]| {
            let mut a = b"CG".to_vec();
            a.push(ty);
            a.push(sub);
            a.extend_from_slice(&u32::try_from(v.len()).expect("n").to_le_bytes());
            for x in v {
                a.extend_from_slice(&x.to_le_bytes());
            }
            a
        };
        let r = raw(b"r\0", 0, &place, 4, &cg(b'B', b'I', &ops));
        assert_eq!(Rec::parse(&r).expect("r").cigar().as_ref(), &ops);
        // a CG of another element type, or shorter than the placeholder, is left alone
        let r = raw(b"r\0", 0, &place, 4, &cg(b'B', b'S', &ops));
        assert_eq!(Rec::parse(&r).expect("r").cigar().as_ref(), &place);
        let r = raw(b"r\0", FUNMAP, &place, 4, &cg(b'B', b'I', &ops[..1]));
        assert_eq!(Rec::parse(&r).expect("r").cigar().as_ref(), &place);
        // damaged aux in front of the tag is an error, as in htslib
        let mut a = b"XXq".to_vec();
        a.extend(cg(b'B', b'I', &ops));
        assert!(Rec::parse(&raw(b"r\0", 0, &place, 4, &a)).is_err());
    }

    #[test]
    fn record_lengths_from_the_file_are_bounded() {
        assert!(record_len(&31u32.to_le_bytes()).is_err());
        assert!(record_len(&32u32.to_le_bytes()).is_ok());
        assert!(record_len(&u32::MAX.to_le_bytes()).is_err());
    }
}
