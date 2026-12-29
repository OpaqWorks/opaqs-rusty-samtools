//! `kseq.h` (`KSEQ_INIT(gzFile, gzread)`: `ks_getc`, `ks_getuntil2`, `kseq_read`) over a
//! model of zlib's `gzFile` reading (`gzopen` / `gzdopen` + `gzread`), as `samtools dict`
//! uses them.
//!
//! zlib is not in this tree: the `gzread` model is written from knowledge of zlib 1.2/1.3
//! (`gzread.c`: `gz_look`, `gz_avail`, `gz_decomp`, `gz_fetch`, `gz_read`, input buffer
//! 8192 bytes, output buffer 16384) and checked against the reference by the differential
//! test. What it reproduces: plain input is copied; gzip members are inflated back to back
//! (BGZF is a series of members); bytes after the last member that do not start another
//! one are ignored; an input that ends inside a member ends the data quietly; a data error
//! makes the call that meets it return -1, losing the bytes that call had gathered.
use crate::log::Errno;
use flate2::{Decompress, FlushDecompress, Status};
use std::io::Read;

const GZ_IN: usize = 8192;
const GZ_OUT: usize = 16384;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum How {
    Look,
    Copy,
    Gzip,
}

/// A `gzFile` open for reading.
pub struct GzFile<'a> {
    src: Box<dyn Read + 'a>,
    inbuf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
    eof: bool,
    how: How,
    direct: bool,
    /// `state->x`: decoded bytes waiting in the output buffer.
    out: Vec<u8>,
    out_pos: usize,
    d: Decompress,
    /// A serious error (`Z_DATA_ERROR`, `Z_ERRNO`): every later read fails.
    pub err: bool,
    /// `errno` of a failed `read`.
    pub errno: Option<Errno>,
    /// `state->err == Z_BUF_ERROR` (the input ended inside a gzip member): `gzclose` on a
    /// reader then returns `Z_BUF_ERROR` instead of `Z_OK` (zlib `gzclose_r`, written
    /// from knowledge).
    pub buf_error: bool,
}

impl std::fmt::Debug for GzFile<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("GzFile")
            .field("how", &self.how)
            .field("err", &self.err)
            .finish_non_exhaustive()
    }
}

impl<'a> GzFile<'a> {
    /// `gzdopen` / `gzopen` on an open byte source.
    pub fn new(src: Box<dyn Read + 'a>) -> Self {
        Self {
            src,
            inbuf: vec![0u8; GZ_IN],
            in_pos: 0,
            in_len: 0,
            eof: false,
            how: How::Look,
            direct: true,
            out: Vec::new(),
            out_pos: 0,
            d: Decompress::new_gzip(15),
            err: false,
            errno: None,
            buf_error: false,
        }
    }

    /// Not everything of the file has been read, whatever the reader above says: a data or read
    /// error, or gzip data that ends inside a member (ledger D17: the callers in C ask neither
    /// `gzerror` nor `gzclose`).
    pub fn damaged(&self) -> bool {
        self.err || self.buf_error
    }

    fn avail_in(&self) -> usize {
        self.in_len - self.in_pos
    }

    /// `gz_load` into `buf`: read until full or end of input.
    fn load(&mut self, buf: &mut [u8]) -> Result<usize, ()> {
        let mut got = 0;
        while got < buf.len() {
            match self.src.read(&mut buf[got..]) {
                Ok(0) => {
                    self.eof = true;
                    break;
                }
                Ok(n) => got += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => {
                    self.errno = Some(Errno::from_io(&e));
                    self.err = true;
                    return Err(());
                }
            }
        }
        Ok(got)
    }

    /// `gz_avail`: top up the input buffer.
    fn gz_avail(&mut self) -> Result<(), ()> {
        if self.err {
            return Err(());
        }
        if !self.eof {
            if self.avail_in() > 0 && self.in_pos > 0 {
                self.inbuf.copy_within(self.in_pos..self.in_len, 0);
            }
            let have = self.avail_in();
            self.in_pos = 0;
            self.in_len = have;
            let mut tmp = std::mem::take(&mut self.inbuf);
            let r = self.load(&mut tmp[have..GZ_IN]);
            self.inbuf = tmp;
            let got = r?;
            self.in_len = have + got;
        }
        Ok(())
    }

    /// `gz_look`.
    fn gz_look(&mut self) -> Result<(), ()> {
        if self.avail_in() < 2 {
            self.gz_avail()?;
            if self.avail_in() == 0 {
                return Ok(());
            }
        }
        if self.avail_in() > 1
            && self.inbuf[self.in_pos] == 31
            && self.inbuf[self.in_pos + 1] == 139
        {
            self.d = Decompress::new_gzip(15);
            self.how = How::Gzip;
            self.direct = false;
            return Ok(());
        }
        if !self.direct {
            // trailing garbage after gzip data is ignored
            self.in_pos = self.in_len;
            self.eof = true;
            self.out.clear();
            self.out_pos = 0;
            return Ok(());
        }
        self.out.clear();
        self.out
            .extend_from_slice(&self.inbuf[self.in_pos..self.in_len]);
        self.out_pos = 0;
        self.in_pos = self.in_len;
        self.how = How::Copy;
        self.direct = true;
        Ok(())
    }

    /// `gz_decomp` into `dst` (at most `dst.len()` bytes): the bytes produced.
    fn gz_decomp(&mut self, dst: &mut [u8]) -> Result<usize, ()> {
        let mut produced = 0;
        loop {
            if self.avail_in() == 0 {
                self.gz_avail()?;
            }
            if self.avail_in() == 0 {
                // "unexpected end of file" (Z_BUF_ERROR): not a serious error
                self.buf_error = true;
                break;
            }
            let (bi, bo) = (self.d.total_in(), self.d.total_out());
            let r = self.d.decompress(
                &self.inbuf[self.in_pos..self.in_len],
                &mut dst[produced..],
                FlushDecompress::None,
            );
            self.in_pos += (self.d.total_in() - bi) as usize;
            produced += (self.d.total_out() - bo) as usize;
            match r {
                Err(_) => {
                    // what was inflated before the bad data is delivered; the error ends
                    // the stream at the next read (measured against the reference)
                    self.err = true;
                    break;
                }
                Ok(Status::StreamEnd) => {
                    self.how = How::Look;
                    break;
                }
                Ok(_) => {}
            }
            if produced == dst.len() {
                break;
            }
        }
        Ok(produced)
    }

    /// `gz_fetch`: fill the output buffer.
    fn gz_fetch(&mut self) -> Result<(), ()> {
        loop {
            match self.how {
                How::Look => {
                    self.gz_look()?;
                    if self.how == How::Look {
                        return Ok(());
                    }
                }
                How::Copy => {
                    let mut tmp = vec![0u8; GZ_OUT];
                    let n = self.load(&mut tmp)?;
                    tmp.truncate(n);
                    self.out = tmp;
                    self.out_pos = 0;
                    return Ok(());
                }
                How::Gzip => {
                    let mut tmp = vec![0u8; GZ_OUT];
                    let n = self.gz_decomp(&mut tmp)?;
                    tmp.truncate(n);
                    self.out = tmp;
                    self.out_pos = 0;
                    if self.err {
                        // zlib gz_decomp returns -1 on Z_DATA_ERROR: gz_fetch stops here
                        return Ok(());
                    }
                }
            }
            if self.out_pos < self.out.len() || (self.eof && self.avail_in() == 0) {
                return Ok(());
            }
        }
    }

    /// `gzread(file, buf, len)`: bytes read, 0 at end, -1 on a serious error.
    pub fn gzread(&mut self, buf: &mut [u8]) -> i64 {
        // (the bytes before an inflate error are delivered, the error ends the stream)
        if self.err {
            return -1;
        }
        let len = buf.len();
        let mut got = 0;
        while got < len {
            let n = len - got;
            if self.out_pos < self.out.len() {
                let k = n.min(self.out.len() - self.out_pos);
                buf[got..got + k].copy_from_slice(&self.out[self.out_pos..self.out_pos + k]);
                self.out_pos += k;
                got += k;
            } else if self.err {
                // an inflate error met in this call: the bytes gathered so far count
                break;
            } else if self.eof && self.avail_in() == 0 {
                break;
            } else if self.how == How::Look || n < GZ_OUT {
                if self.gz_fetch().is_err() {
                    return -1;
                }
            } else if self.how == How::Copy {
                // gz_load straight into the caller's buffer
                let k = if self.avail_in() > 0 {
                    let k = n.min(self.avail_in());
                    buf[got..got + k].copy_from_slice(&self.inbuf[self.in_pos..self.in_pos + k]);
                    self.in_pos += k;
                    k
                } else {
                    match self.load(&mut buf[got..]) {
                        Ok(m) => m,
                        Err(()) => return -1,
                    }
                };
                got += k;
            } else {
                match self.gz_decomp(&mut buf[got..]) {
                    Ok(m) => got += m,
                    Err(()) => return -1,
                }
            }
        }
        // zlib gzread: nothing read with state->err set (not Z_BUF_ERROR) is -1
        if got == 0 && self.err {
            return -1;
        }
        got as i64
    }
}

/// `kstream_t` over a [`GzFile`] with a 16384-byte buffer.
#[derive(Debug)]
struct KStream<'a> {
    f: GzFile<'a>,
    buf: Vec<u8>,
    begin: usize,
    /// -1 = read error (`ks_err`).
    end: i64,
    is_eof: bool,
}

/// `KS_SEP_SPACE`.
const KS_SEP_SPACE: i32 = 0;
/// `KS_SEP_LINE`.
const KS_SEP_LINE: i32 = 2;

fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

impl KStream<'_> {
    fn refill(&mut self) {
        self.begin = 0;
        let mut b = std::mem::take(&mut self.buf);
        self.end = self.f.gzread(&mut b);
        self.buf = b;
    }

    /// `ks_getc`.
    fn getc(&mut self) -> i32 {
        if self.end == -1 {
            return -3;
        }
        if self.is_eof && self.begin as i64 >= self.end {
            return -1;
        }
        if self.begin as i64 >= self.end {
            self.refill();
            if self.end == 0 {
                self.is_eof = true;
                return -1;
            }
            if self.end == -1 {
                self.is_eof = true;
                return -3;
            }
        }
        let c = self.buf[self.begin];
        self.begin += 1;
        i32::from(c)
    }

    /// `ks_getuntil2(ks, delimiter, str, &dret, append)`.
    fn getuntil2(&mut self, delimiter: i32, s: &mut Vec<u8>, dret: &mut i32, append: bool) -> i64 {
        let mut gotany = false;
        *dret = 0;
        if !append {
            s.clear();
        }
        loop {
            if self.end == -1 {
                return -3;
            }
            if self.begin as i64 >= self.end {
                if self.is_eof {
                    break;
                }
                self.refill();
                if self.end == 0 {
                    self.is_eof = true;
                    break;
                }
                if self.end == -1 {
                    self.is_eof = true;
                    return -3;
                }
            }
            let end = self.end as usize;
            let avail = &self.buf[self.begin..end];
            let i = self.begin
                + match delimiter {
                    KS_SEP_LINE => avail.iter().position(|&c| c == b'\n'),
                    KS_SEP_SPACE => avail.iter().position(|&c| isspace(c)),
                    _ => avail.iter().position(|&c| isspace(c) && c != b' '),
                }
                .unwrap_or(avail.len());
            gotany = true;
            s.extend_from_slice(&self.buf[self.begin..i]);
            self.begin = i + 1;
            if i < end {
                *dret = i32::from(self.buf[i]);
                break;
            }
        }
        if !gotany && self.is_eof && self.begin as i64 >= self.end {
            return -1;
        }
        if delimiter == KS_SEP_LINE && s.len() > 1 && s.last() == Some(&b'\r') {
            s.pop();
        }
        s.len() as i64
    }
}

/// A bare `kstream_t` read line by line (`KSTREAM_INIT(gzFile, gzread, bufsize)` +
/// `ks_getuntil(ks, KS_SEP_LINE, &str, &dret)`), as samtools `bed_read` uses it.
#[derive(Debug)]
pub struct KLines<'a> {
    f: KStream<'a>,
}

impl<'a> KLines<'a> {
    /// `ks_init(fp)` with a buffer of `bufsize` bytes.
    pub fn new(f: GzFile<'a>, bufsize: usize) -> Self {
        Self {
            f: KStream {
                f,
                buf: vec![0u8; bufsize],
                begin: 0,
                end: 0,
                is_eof: false,
            },
        }
    }

    /// `ks_getuntil(ks, KS_SEP_LINE, s, &dret)`: the line (a final "\r" removed when the
    /// line is longer than one byte), its length; -1 at end, -3 on a read error.
    pub fn getline(&mut self, s: &mut Vec<u8>) -> i64 {
        let mut dret = 0;
        self.f.getuntil2(KS_SEP_LINE, s, &mut dret, false)
    }

    /// `ks_getuntil(ks, KS_SEP_SPACE, s, &dret)`: the next word (up to any white space,
    /// which is consumed and put in `dret`; 0 at the end of the data), its length; -1 at
    /// end, -3 on a read error.
    pub fn getword(&mut self, s: &mut Vec<u8>, dret: &mut i32) -> i64 {
        self.f.getuntil2(KS_SEP_SPACE, s, dret, false)
    }

    /// `ks_getc`: the next byte; -1 at end, -3 on a read error.
    pub fn getc(&mut self) -> i32 {
        self.f.getc()
    }

    /// The `gzFile` underneath (for `gzclose`'s result).
    pub fn file(&self) -> &GzFile<'a> {
        &self.f.f
    }
}

/// `kseq_t`.
#[derive(Debug)]
pub struct KSeq<'a> {
    f: KStream<'a>,
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    last_char: i32,
}

impl<'a> KSeq<'a> {
    /// `kseq_init(fd)`.
    pub fn new(f: GzFile<'a>) -> Self {
        Self {
            f: KStream {
                f,
                buf: vec![0u8; 16384],
                begin: 0,
                end: 0,
                is_eof: false,
            },
            name: Vec::new(),
            comment: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            last_char: 0,
        }
    }

    /// The `gzFile` underneath.
    pub fn file(&self) -> &GzFile<'a> {
        &self.f.f
    }

    /// `kseq_read`: the sequence length (capped to `INT_MAX`), -1 end of file, -2 truncated
    /// quality, -3 read error.
    pub fn read(&mut self) -> i64 {
        let ks = &mut self.f;
        let mut c;
        if self.last_char == 0 {
            // jump to the next header line
            loop {
                c = ks.getc();
                if c < 0 || c == i32::from(b'>') || c == i32::from(b'@') {
                    break;
                }
            }
            if c < 0 {
                return i64::from(c);
            }
            self.last_char = c;
        }
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        let mut dret = 0;
        let r = ks.getuntil2(KS_SEP_SPACE, &mut self.name, &mut dret, false);
        if r < 0 {
            return r;
        }
        if dret != i32::from(b'\n') {
            let mut d2 = 0;
            let r = ks.getuntil2(KS_SEP_LINE, &mut self.comment, &mut d2, false);
            if r < -1 {
                return r;
            }
        }
        loop {
            c = ks.getc();
            if c < 0 || c == i32::from(b'>') || c == i32::from(b'+') || c == i32::from(b'@') {
                break;
            }
            if c == i32::from(b'\n') {
                // skip empty lines
                continue;
            }
            self.seq.push(c as u8);
            let mut d2 = 0;
            let r = ks.getuntil2(KS_SEP_LINE, &mut self.seq, &mut d2, true);
            if r < -1 {
                return r;
            }
        }
        if c < -1 {
            return i64::from(c);
        }
        if c == i32::from(b'>') || c == i32::from(b'@') {
            self.last_char = c;
        }
        if c != i32::from(b'+') {
            return self.seq.len() as i64;
        }
        // skip the rest of the '+' line
        loop {
            c = ks.getc();
            if c < 0 || c == i32::from(b'\n') {
                break;
            }
        }
        if c < -1 {
            return i64::from(c);
        }
        if c == -1 {
            return -2;
        }
        let mut r;
        loop {
            let mut d2 = 0;
            r = ks.getuntil2(KS_SEP_LINE, &mut self.qual, &mut d2, true);
            if r < 0 || self.qual.len() >= self.seq.len() {
                break;
            }
        }
        if r <= -3 {
            return r;
        }
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return -2;
        }
        (self.seq.len() as i64).min(i64::from(i32::MAX))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn records(data: &[u8]) -> Vec<(i64, String, String)> {
        let src: Box<dyn Read> = Box::new(std::io::Cursor::new(data.to_vec()));
        let mut k = KSeq::new(GzFile::new(src));
        let mut v = Vec::new();
        loop {
            let l = k.read();
            if l < 0 {
                v.push((l, String::new(), String::new()));
                break;
            }
            v.push((
                l,
                String::from_utf8_lossy(&k.name).into_owned(),
                String::from_utf8_lossy(&k.seq).into_owned(),
            ));
        }
        v
    }

    #[test]
    fn fasta_and_fastq_records() {
        let r = records(b"junk\n>a desc\nAC\r\nGT\n\n>b\n>c\tx\nTT\n@q\nAA\n+\nII\n");
        assert_eq!(
            r,
            vec![
                (4, "a".into(), "ACGT".into()),
                (0, "b".into(), String::new()),
                (2, "c".into(), "TT".into()),
                (2, "q".into(), "AA".into()),
                (-1, String::new(), String::new()),
            ]
        );
        // a quality shorter than its sequence
        assert_eq!(records(b"@q\nAAA\n+\nII\n").last().map(|x| x.0), Some(-2));
    }

    #[test]
    fn gzip_members_and_trailing_garbage() {
        let gz = |d: &[u8]| {
            let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
            e.write_all(d).expect("gz");
            e.finish().expect("gz")
        };
        let mut data = gz(b">a\nAC");
        data.extend(gz(b"GT\n>b\nT\n"));
        data.extend_from_slice(b"garbage >c\nGGG\n");
        let r = records(&data);
        assert_eq!(r[0], (4, "a".into(), "ACGT".into()));
        assert_eq!(r[1], (1, "b".into(), "T".into()));
        assert_eq!(r[2].0, -1);
        // cut inside a member: what was inflated is kept, then end of file
        let full = gz(b">a\nACGTACGTACGT\n");
        let r = records(&full[..full.len() - 8]);
        assert_eq!(r[0], (12, "a".into(), "ACGTACGTACGT".into()));
    }

    #[test]
    fn inflate_error_before_any_output_is_a_read_error() {
        // gzip header + a final block of the reserved type 3: Z_DATA_ERROR at once
        // (this spun forever in gz_fetch before; zlib's gzread returns -1)
        let mut data = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff, 0x07];
        data.extend_from_slice(&[0x55; 64]);
        assert_eq!(records(&data), vec![(-3, String::new(), String::new())]);
    }
}
