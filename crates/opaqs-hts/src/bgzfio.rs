//! The `BGZF` stream of htslib's `bgzf.c`: a reader that takes BGZF, plain gzip (one or many
//! members) or uncompressed input exactly as the single-threaded `bgzf_read_block` does (with
//! worker threads too: [`BgzfReader::set_threads`], [`BgzfWriter::set_threads`]), and a
//! writer that fills blocks by htslib's rule (`BGZF_BLOCK_SIZE` = 0xff00 bytes of payload,
//! `bgzf_flush_try` before each record) and ends the file with the standard EOF block. A
//! writer in gzip mode (`bgzf_open(fn, "wg")`, [`BgzfWriter::new_gzip`]) deflates the same
//! blocks into one gzip stream with the zlib 1.4 port ([`crate::zlib`]), byte for byte.
//!
//! Compressed bytes come from zlib-rs instead of zlib/libdeflate (ledger D1): the inflated
//! bytes and the block payload boundaries are identical, the deflate streams are not. BGZF
//! blocks are inflated with libdeflate's decisions, damaged ones included (ledger D7,
//! [`crate::ldinflate`]).
use crate::bgzf_mt::{Buffer, Buffers, ReadAhead, WriteBehind, own};
use crate::header::SamHdr;
use crate::hfile::HFile;
use crate::ldinflate::{AHEAD, Inflater, WINDOW, window};
use crate::log::{Errno, Log};
use crate::record::Bam1;
use crate::tpool::Pool;
use flate2::{Decompress, FlushDecompress, Status};
use std::io::Write;

/// `BGZF_BLOCK_SIZE`: payload bytes a writer puts in one block.
pub const BGZF_BLOCK_SIZE: usize = 0xff00;
/// `BGZF_MAX_BLOCK_SIZE`.
pub const BGZF_MAX_BLOCK_SIZE: usize = 0x10000;
const BLOCK_HEADER_LENGTH: usize = 18;
const BLOCK_FOOTER_LENGTH: usize = 8;
/// What a stored block has before its payload: the block header, the deflate block's type,
/// LEN and NLEN.
const STORED_FRONT: usize = BLOCK_HEADER_LENGTH + 5;

pub const BGZF_ERR_ZLIB: i32 = 1;
pub const BGZF_ERR_HEADER: i32 = 2;
pub const BGZF_ERR_IO: i32 = 4;
pub const BGZF_ERR_MISUSE: i32 = 8;
pub const BGZF_ERR_CRC: i32 = 32;

/// The 28-byte empty block that ends every BGZF file.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

const G_MAGIC: [u8; 16] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0,
];

struct Gz {
    d: Decompress,
    inbuf: Vec<u8>,
    in_pos: usize,
    in_len: usize,
}

/// A BGZF reader (`bgzf_read_init` + `bgzf_read_block` & co.).
pub struct BgzfReader<'a> {
    pub hf: HFile<'a>,
    pub is_compressed: bool,
    pub is_gzip: bool,
    gz: Option<Gz>,
    /// `uncompressed_block`: the first `BGZF_MAX_BLOCK_SIZE` bytes, and the room behind them
    /// that the inflater asks for.
    block: Buffer,
    inflater: Inflater,
    pub block_offset: usize,
    pub block_length: usize,
    pub block_address: u64,
    pub last_block_eof: bool,
    pub no_eof_block: bool,
    pub errcode: i32,
    pub uncompressed_address: u64,
    /// The `errno` a failed system call or htslib check left behind (C's global `errno`;
    /// only the values later messages read are tracked: seeks of `bgzf_check_EOF`, the
    /// `EINVAL` of bad aux data in `bam_read1`, `ERANGE` of `sam_read1_bam`).
    pub errno: Option<Errno>,
    /// `bgzf_index_build_init`: record every block read (`.gzi`).
    pub idx_build_otf: bool,
    /// `fp->idx`: (compressed, uncompressed) start of each block.
    pub idx: Option<Gzi>,
    /// The worker threads' side of the reading (`fp->mt`).
    ahead: Option<Box<ReadAhead>>,
}

/// `bgzidx_t`: (`caddr`, `uaddr`) per block, and the next block's uncompressed start.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Gzi {
    pub offs: Vec<(u64, u64)>,
    pub ublock_addr: u64,
}

impl std::fmt::Debug for BgzfReader<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BgzfReader")
            .field("is_compressed", &self.is_compressed)
            .field("is_gzip", &self.is_gzip)
            .field("errcode", &self.errcode)
            .finish_non_exhaustive()
    }
}

fn check_header(h: &[u8]) -> i32 {
    if h[0] != 31 || h[1] != 139 || h[2] != 8 {
        return -2;
    }
    if (h[3] & 4) != 0
        && u16::from_le_bytes([h[10], h[11]]) == 6
        && h[12] == b'B'
        && h[13] == b'C'
        && u16::from_le_bytes([h[14], h[15]]) == 2
    {
        0
    } else {
        -1
    }
}

/// The chain of BGZF blocks in bytes that are copied as they are (`cat`, `reheader`): is every
/// block whole? Fed with what follows a block border, in pieces of any size.
#[derive(Debug, Default)]
pub struct BlockChain {
    /// Bytes of the current block still to come.
    left: usize,
    header: [u8; BLOCK_HEADER_LENGTH],
    /// Bytes of the next header already here.
    have: usize,
}

impl BlockChain {
    /// Follows `bytes`; `false` where a block should start and none does.
    pub fn feed(&mut self, mut bytes: &[u8]) -> bool {
        while !bytes.is_empty() {
            let n = self.left.min(bytes.len());
            self.left -= n;
            bytes = &bytes[n..];
            let n = (BLOCK_HEADER_LENGTH - self.have).min(bytes.len());
            self.header[self.have..self.have + n].copy_from_slice(&bytes[..n]);
            self.have += n;
            bytes = &bytes[n..];
            if self.have == BLOCK_HEADER_LENGTH {
                let size = usize::from(u16::from_le_bytes([self.header[16], self.header[17]])) + 1;
                if check_header(&self.header) != 0 || size < BLOCK_HEADER_LENGTH {
                    return false;
                }
                self.left = size - BLOCK_HEADER_LENGTH;
                self.have = 0;
            }
        }
        true
    }

    /// No block is open: the bytes may end here.
    pub fn at_border(&self) -> bool {
        self.left == 0 && self.have == 0
    }
}

/// Output space per inflate call for plain gzip (see `inflate_gzip_block`): below
/// zlib-rs's `INFLATE_FAST_MIN_LEFT` (260).
const GZIP_OUT_STEP: usize = 259;

/// `decompress_peek_gz`: inflate (multi-member gzip) the first bytes of a peek of up to
/// 2048 compressed bytes into at most `destsize` bytes; whatever came out before an error.
pub fn decompress_peek_gz(peeked: &[u8], destsize: usize) -> Vec<u8> {
    let mut out = vec![0u8; destsize];
    let mut d = Decompress::new_gzip(15);
    let mut in_pos = 0usize;
    let mut out_pos = 0usize;
    let mut last_in = 0usize;
    while out_pos < destsize {
        let bi = d.total_in();
        let bo = d.total_out();
        let r = d.decompress(
            &peeked[in_pos..],
            &mut out[out_pos..],
            FlushDecompress::Sync,
        );
        in_pos += (d.total_in() - bi) as usize;
        out_pos += (d.total_out() - bo) as usize;
        match r {
            Ok(Status::StreamEnd) => {
                if last_in == in_pos {
                    break;
                }
                last_in = in_pos;
                d = Decompress::new_gzip(15);
            }
            Ok(Status::Ok) => {}
            Ok(Status::BufError) | Err(_) => break,
        }
    }
    out.truncate(out_pos);
    out
}

/// `razf_info`: how to recover a legacy RAZF file (logged after the refusal).
fn razf_info(hf: &mut HFile<'_>, filename: Option<&str>, log: &mut Log<'_>) {
    let filename = match filename {
        None | Some("-") => "FILE",
        Some(f) => f,
    };
    // RAZF files end with USIZE,CSIZE stored as big-endian uint64_t
    let sizes = (|| {
        let sizes_pos = hf.seek(std::io::SeekFrom::End(-16)).ok()?;
        let mut b = [0u8; 16];
        if hf.read(&mut b[..8]) != Ok(8) || hf.read(&mut b[8..]) != Ok(8) {
            return None;
        }
        let usize_ = u64::from_be_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]]);
        let csize = u64::from_be_bytes([b[8], b[9], b[10], b[11], b[12], b[13], b[14], b[15]]);
        (csize < sizes_pos).then_some((usize_, csize))
    })();
    match sizes {
        Some((usize_, csize)) => log.error(
            "razf_info",
            format!(
                "To decompress this file, use the following commands:\n    truncate -s {csize} {filename}\n    gunzip {filename}\nThe resulting uncompressed file should be {usize_} bytes in length.\nIf you do not have a truncate command, skip that step (though gunzip will\nlikely produce a \"trailing garbage ignored\" message, which can be ignored)."
            ),
        ),
        None => log.error(
            "razf_info",
            format!(
                "To decompress this file, use the following command:\n    gunzip {filename}\nThis will likely produce a \"trailing garbage ignored\" message, which can\nusually be safely ignored."
            ),
        ),
    }
}

impl<'a> BgzfReader<'a> {
    /// `bgzf_read_init(hfile, filename)` (`bgzf_hopen` passes no name, `bgzf_open` the
    /// path). Every BGZF reader is made here, so legacy RAZF is refused on every path
    /// (`EFTYPE`, which htslib defines as `ENOEXEC` on Linux).
    pub fn new(
        mut hf: HFile<'a>,
        filename: Option<&str>,
        log: &mut Log<'_>,
    ) -> Result<Self, Errno> {
        let magic = hf.peek(18)?.to_vec();
        let n = magic.len();
        let is_compressed = n == 18 && magic[0] == 0x1f && magic[1] == 0x8b;
        let is_bgzf_magic = n == 18 && (magic[3] & 4) != 0 && &magic[12..16] == b"BC\x02\x00";
        let is_gzip = is_compressed && !is_bgzf_magic;
        if is_compressed && (magic[3] & 4) != 0 && &magic[12..16] == b"RAZF" {
            log.error("bgzf_read_init", "Cannot decompress legacy RAZF format");
            razf_info(&mut hf, filename, log);
            return Err(Errno::NoExec);
        }
        Ok(Self {
            hf,
            is_compressed,
            is_gzip,
            gz: None,
            block: window().into(),
            inflater: Inflater::new(),
            block_offset: 0,
            block_length: 0,
            block_address: 0,
            last_block_eof: false,
            no_eof_block: false,
            errcode: 0,
            uncompressed_address: 0,
            errno: None,
            idx_build_otf: false,
            idx: None,
            ahead: None,
        })
    }

    /// `bgzf_thread_pool(fp, pool, qsize)` for a reader: from here on the pool's workers
    /// inflate the blocks ahead of the reader. What the reader gives, says and does stays
    /// the same. Nothing changes for uncompressed input and for plain gzip, which has no
    /// blocks to hand out.
    pub fn set_threads(&mut self, pool: &Pool) {
        if self.is_compressed && !self.is_gzip && self.ahead.is_none() {
            self.ahead = Some(Box::new(ReadAhead::new(pool)));
        }
    }

    /// The file is SAM text: the workers, if there are any, parse its lines as well, for
    /// [`BgzfReader::take_line`].
    pub(crate) fn parse_lines(&mut self) {
        if let Some(ra) = &mut self.ahead {
            ra.parse_lines();
        }
    }

    /// The file is a BAM and SAM text will be made of it: the workers, if there are any,
    /// mark its records for [`BgzfReader::marked`].
    pub(crate) fn mark_records(&mut self) {
        if let Some(ra) = &mut self.ahead {
            ra.mark_records();
        }
    }

    /// Whether the record that starts here is one the workers have marked
    /// ([`crate::htsfile::plain_records`]).
    #[inline]
    pub(crate) fn marked(&mut self) -> bool {
        let at = (self.block_address, self.block_offset);
        at.1 < self.block_length && self.ahead.as_mut().is_some_and(|ra| ra.is_marked(at))
    }

    /// The bytes of the block at hand, the offset in it, and where the buffer goes when it
    /// is done with (with worker threads only).
    pub(crate) fn block_at_hand(&self) -> Option<(&Buffer, usize, &Buffers)> {
        let home = self.ahead.as_ref()?.home();
        Some((&self.block, self.block_offset, home))
    }

    /// The record of the next line, when a worker has parsed it: then the reader stands
    /// where [`BgzfReader::getline`] would have left it. `false`: nothing happened, the line
    /// is to be read (always so at the start of a block that is not loaded yet, as only
    /// `getline` can say what there is to say about loading it).
    pub(crate) fn take_line(&mut self, h: &SamHdr, b: &mut Bam1) -> bool {
        if self.block_offset >= self.block_length {
            return false;
        }
        let at = (self.block_address, self.block_offset);
        let Some(n) = self.ahead.as_mut().and_then(|ra| ra.take_line(at, h, b)) else {
            return false;
        };
        self.block_offset += n;
        if self.block_offset >= self.block_length {
            self.block_address = self.hf.tell();
            self.block_offset = 0;
            self.block_length = 0;
        }
        self.uncompressed_address = self.uncompressed_address.wrapping_add(n as u64);
        true
    }

    fn inflate_gzip_block(&mut self, log: &mut Log<'_>) -> i64 {
        let mut input_eof = false;
        let mut out_pos = self.block_offset;
        let Some(mut gz) = self.gz.take() else {
            return -1;
        };
        let ret = loop {
            if out_pos >= BGZF_MAX_BLOCK_SIZE {
                break (BGZF_MAX_BLOCK_SIZE) as i64;
            }
            if !input_eof && gz.in_pos == gz.in_len {
                gz.inbuf.resize(BGZF_BLOCK_SIZE, 0);
                match self.hf.read(&mut gz.inbuf[..BGZF_BLOCK_SIZE]) {
                    Err(_) => break -1,
                    Ok(n) => {
                        gz.in_pos = 0;
                        gz.in_len = n;
                        if n < BGZF_BLOCK_SIZE {
                            input_eof = true;
                        }
                    }
                }
            }
            let bi = gz.d.total_in();
            let bo = gz.d.total_out();
            // at most GZIP_OUT_STEP bytes of output per call: zlib-rs (0.6.8) overwrites the
            // message of an error found in its fast path (inflate_fast: "invalid distance
            // too far back", "invalid distance code", "invalid literal/length code") with
            // "repeated call with bad state"; below 260 bytes of output space the fast path
            // is not taken and the error comes back with zlib's own message
            let end = (out_pos + GZIP_OUT_STEP).min(BGZF_MAX_BLOCK_SIZE);
            let r = gz.d.decompress(
                &gz.inbuf[gz.in_pos..gz.in_len],
                &mut own(&mut self.block)[out_pos..end],
                FlushDecompress::Sync,
            );
            gz.in_pos += (gz.d.total_in() - bi) as usize;
            out_pos += (gz.d.total_out() - bo) as usize;
            match r {
                Err(e) => {
                    log.error(
                        "inflate_gzip_block",
                        format!("Inflate operation failed: {}", zerr_msg(&e)),
                    );
                    self.errcode |= BGZF_ERR_ZLIB;
                    break -1;
                }
                Ok(Status::StreamEnd) => {
                    let more = gz.in_pos < gz.in_len || self.hf.peek(1).is_ok_and(|p| p.len() == 1);
                    if more {
                        gz.d = Decompress::new_gzip(15);
                    } else {
                        break out_pos as i64;
                    }
                }
                Ok(Status::BufError) if input_eof && out_pos < BGZF_MAX_BLOCK_SIZE => {
                    log.error("inflate_gzip_block", "Gzip file truncated");
                    self.errcode |= BGZF_ERR_IO;
                    break -1;
                }
                Ok(_) => {}
            }
        };
        self.gz = Some(gz);
        ret
    }

    /// `bgzf_read_block`: 0 on success (block_length 0 at end of file), -1 on error.
    pub fn read_block(&mut self, log: &mut Log<'_>) -> i32 {
        if self.errcode != 0 {
            return -1;
        }
        let mut block_address = self.hf.tell();
        if !self.is_compressed {
            match self
                .hf
                .read(&mut own(&mut self.block)[..BGZF_MAX_BLOCK_SIZE])
            {
                Err(e) => {
                    log.error(
                        "bgzf_read_block",
                        format!(
                            "Failed to read uncompressed data at offset {block_address}: {}",
                            e.strerror()
                        ),
                    );
                    self.errcode |= BGZF_ERR_IO;
                    return -1;
                }
                Ok(0) => {
                    self.block_length = 0;
                    return 0;
                }
                Ok(n) => {
                    if self.block_length != 0 {
                        self.block_offset = 0;
                    }
                    self.block_address = block_address;
                    self.block_length = n;
                    return 0;
                }
            }
        }
        if self.is_gzip && self.gz.is_some() {
            let count = self.inflate_gzip_block(log);
            if count < 0 {
                log.error(
                    "bgzf_read_block",
                    format!("Reading GZIP stream failed at offset {block_address}"),
                );
                self.errcode |= BGZF_ERR_ZLIB;
                return -1;
            }
            self.block_length = count as usize;
            self.block_address = block_address;
            return 0;
        }
        let count;
        loop {
            // a block the workers have inflated already; anything else goes the usual way
            if let Some(ra) = &mut self.ahead
                && let Some(c) = ra.take(&mut self.hf, &mut self.block)
            {
                self.last_block_eof = c == 0;
                if c != 0 {
                    count = c;
                    break;
                }
                block_address = self.hf.tell();
                continue;
            }
            // a block that is there as a whole is inflated where it lies; anything else is
            // read step by step below, from the same address
            let room = BLOCK_HEADER_LENGTH + AHEAD;
            if let Some((len, data)) = self.hf.peek_unit(BLOCK_HEADER_LENGTH, block_len, room) {
                let r = inflate_block(data, len, own(&mut self.block), &mut self.inflater, log);
                self.hf.skip(len);
                match r {
                    Ok(0) => {
                        self.last_block_eof = true;
                        block_address = self.hf.tell();
                        continue;
                    }
                    Ok(c) => {
                        self.last_block_eof = false;
                        count = c;
                        break;
                    }
                    Err(code) => {
                        self.errcode |= code | BGZF_ERR_ZLIB;
                        return -1;
                    }
                }
            }
            let mut header = [0u8; BLOCK_HEADER_LENGTH];
            let n = self.hf.read(&mut header);
            let c = match n {
                Ok(c) => c,
                Err(_) => usize::MAX,
            };
            if c == 0 {
                if !self.last_block_eof && !self.no_eof_block && !self.is_gzip {
                    self.no_eof_block = true;
                    log.warning(
                        "bgzf_read_block",
                        "EOF marker is absent. The input may be truncated",
                    );
                }
                self.block_length = 0;
                return 0;
            }
            let mut ret = 0;
            if c != BLOCK_HEADER_LENGTH || {
                ret = check_header(&header);
                ret == -2
            } {
                self.errcode |= BGZF_ERR_HEADER;
                log.error(
                    "bgzf_read_block",
                    format!(
                        "{} BGZF header at offset {block_address}",
                        if ret != 0 {
                            "Invalid"
                        } else {
                            "Failed to read"
                        }
                    ),
                );
                return -1;
            }
            if ret == -1 {
                // GZIP, not BGZF
                let mut inbuf = vec![0u8; BGZF_BLOCK_SIZE];
                inbuf[..BLOCK_HEADER_LENGTH].copy_from_slice(&header);
                let more = self
                    .hf
                    .read(&mut inbuf[BLOCK_HEADER_LENGTH..BGZF_BLOCK_SIZE])
                    .unwrap_or(0);
                self.is_gzip = true;
                self.gz = Some(Gz {
                    d: Decompress::new_gzip(15),
                    inbuf,
                    in_pos: 0,
                    in_len: more + BLOCK_HEADER_LENGTH,
                });
                let count = self.inflate_gzip_block(log);
                if count < 0 {
                    log.error(
                        "bgzf_read_block",
                        format!("Reading GZIP stream failed at offset {block_address}"),
                    );
                    self.errcode |= BGZF_ERR_ZLIB;
                    return -1;
                }
                self.block_length = count as usize;
                self.block_address = block_address;
                if self.idx_build_otf {
                    // cannot build index for gzip
                    return -1;
                }
                return 0;
            }
            let block_length = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
            if block_length < BLOCK_HEADER_LENGTH {
                log.error(
                    "bgzf_read_block",
                    format!("Invalid BGZF block length at offset {block_address}"),
                );
                self.errcode |= BGZF_ERR_HEADER;
                return -1;
            }
            let mut cblock = vec![0u8; block_length];
            cblock[..BLOCK_HEADER_LENGTH].copy_from_slice(&header);
            let remaining = block_length - BLOCK_HEADER_LENGTH;
            let got = self.hf.read(&mut cblock[BLOCK_HEADER_LENGTH..]);
            let gotn: i64 = match got {
                Ok(g) => g as i64,
                Err(_) => -1,
            };
            if gotn != remaining as i64 {
                log.error(
                    "bgzf_read_block",
                    format!(
                        "Failed to read BGZF block data at offset {block_address} expected {remaining} bytes; hread returned {gotn}"
                    ),
                );
                self.errcode |= BGZF_ERR_IO;
                return -1;
            }
            let (block, d) = (own(&mut self.block), &mut self.inflater);
            let c = match inflate_block(&cblock, block_length, block, d, log) {
                Ok(c) => c,
                Err(code) => {
                    self.errcode |= code;
                    self.errcode |= BGZF_ERR_ZLIB;
                    return -1;
                }
            };
            self.last_block_eof = c == 0;
            if c != 0 {
                count = c;
                break;
            }
            block_address = self.hf.tell();
        }
        if self.block_length != 0 {
            self.block_offset = 0;
        }
        self.block_address = block_address;
        self.block_length = count;
        if self.idx_build_otf {
            let ix = self.idx.get_or_insert_with(Gzi::default);
            ix.offs.push((block_address, ix.ublock_addr));
            ix.ublock_addr += count as u64;
        }
        0
    }

    /// The next `n` bytes in place when the block at hand has them and more, as most reads
    /// find it (`bgzf_read_small`); `None`, and nothing done, otherwise.
    #[inline]
    pub fn read_in_block(&mut self, n: usize) -> Option<&[u8]> {
        if n >= self.block_length.saturating_sub(self.block_offset) {
            return None;
        }
        let at = self.block_offset;
        self.block_offset += n;
        self.uncompressed_address = self.uncompressed_address.wrapping_add(n as u64);
        self.block.get(at..at + n)
    }

    /// What follows here when it is a length (4 bytes, little-endian) and as many bytes, all
    /// in the block at hand and with more behind them: these bytes, in place. Nothing is
    /// read; [`BgzfReader::pass`] moves on.
    #[inline]
    pub(crate) fn peek_sized(&self) -> Option<&[u8]> {
        let rest = self.block.get(self.block_offset..self.block_length)?;
        let (len, rest) = rest.split_first_chunk::<4>()?;
        let len = u32::from_le_bytes(*len) as usize;
        (len < rest.len()).then(|| &rest[..len])
    }

    /// Moves over `n` bytes of the block at hand, which must have more than that left.
    #[inline]
    pub(crate) fn pass(&mut self, n: usize) {
        self.block_offset += n;
        self.uncompressed_address = self.uncompressed_address.wrapping_add(n as u64);
    }

    /// `bgzf_read`: number of bytes read (short at end of file), -1 on error.
    #[inline]
    pub fn read(&mut self, out: &mut [u8], log: &mut Log<'_>) -> i64 {
        if let Some(s) = self.read_in_block(out.len()) {
            out.copy_from_slice(s);
            return out.len() as i64;
        }
        self.read_blocks(out, log)
    }

    /// [`BgzfReader::read`] where the bytes end the block or go past it.
    fn read_blocks(&mut self, out: &mut [u8], log: &mut Log<'_>) -> i64 {
        let length = out.len();
        let mut bytes_read = 0usize;
        if length == 0 {
            return 0;
        }
        while bytes_read < length {
            let mut available = self.block_length as i64 - self.block_offset as i64;
            if available <= 0 {
                if self.read_block(log) != 0 {
                    log.error(
                        "bgzf_read",
                        format!(
                            "Read block operation failed with error {} after {bytes_read} of {length} bytes",
                            self.errcode
                        ),
                    );
                    self.errcode |= BGZF_ERR_ZLIB;
                    return -1;
                }
                available = self.block_length as i64 - self.block_offset as i64;
                if available == 0 {
                    if self.block_length == 0 {
                        break;
                    }
                    self.block_address = self.hf.tell();
                    self.block_offset = 0;
                    self.block_length = 0;
                    continue;
                } else if available < 0 {
                    log.error(
                        "bgzf_read",
                        format!(
                            "BGZF block offset {} set beyond block size {}",
                            self.block_offset, self.block_length
                        ),
                    );
                    self.errcode |= BGZF_ERR_MISUSE;
                    return -1;
                }
            }
            let copy = (length - bytes_read).min(available as usize);
            out[bytes_read..bytes_read + copy]
                .copy_from_slice(&self.block[self.block_offset..self.block_offset + copy]);
            self.block_offset += copy;
            bytes_read += copy;
            if self.block_offset == self.block_length {
                self.block_address = self.hf.tell();
                self.block_offset = 0;
                self.block_length = 0;
            }
        }
        self.uncompressed_address = self.uncompressed_address.wrapping_add(bytes_read as u64);
        bytes_read as i64
    }

    /// `bgzf_peek`: next byte, -1 at end of file, -2 on error.
    pub fn peek(&mut self, log: &mut Log<'_>) -> i32 {
        let available = self.block_length as i64 - self.block_offset as i64;
        if available <= 0 && self.read_block(log) < 0 {
            log.error(
                "bgzf_peek",
                format!("Read block operation failed with error {}", self.errcode),
            );
            self.errcode = BGZF_ERR_ZLIB;
            return -2;
        }
        if self.block_length > self.block_offset {
            return i32::from(self.block[self.block_offset]);
        }
        -1
    }

    /// `bgzf_getline(fp, '\n', str)`: length of the line, -1 at end, < -1 on error.
    pub fn getline(&mut self, s: &mut Vec<u8>, log: &mut Log<'_>) -> i32 {
        s.clear();
        let mut state = 0;
        loop {
            if self.block_offset >= self.block_length {
                if self.read_block(log) != 0 {
                    state = -2;
                    break;
                }
                if self.block_length == 0 {
                    state = -1;
                    break;
                }
            }
            // a virtual offset of a damaged index may lie behind the end of its block: C's
            // memchr then runs through whatever the buffer holds; here the block is over
            let start = self.block_offset.min(self.block_length);
            let buf = &self.block[start..self.block_length];
            let l = match buf.iter().position(|&c| c == b'\n') {
                Some(i) => {
                    state = 1;
                    i
                }
                None => buf.len(),
            };
            s.extend_from_slice(&buf[..l]);
            self.block_offset += l + 1;
            if self.block_offset >= self.block_length {
                self.block_address = self.hf.tell();
                self.block_offset = 0;
                self.block_length = 0;
            }
            if state != 0 {
                break;
            }
        }
        if state < -1 {
            return state;
        }
        if s.is_empty() && state < 0 {
            return state;
        }
        self.uncompressed_address = self.uncompressed_address.wrapping_add(s.len() as u64 + 1);
        if s.last() == Some(&b'\r') {
            s.pop();
        }
        i32::try_from(s.len()).unwrap_or(i32::MAX)
    }

    /// `bgzf_check_EOF`: 1 = EOF block present, 0 = absent, 2 = cannot tell (not seekable),
    /// -1 = error.
    pub fn check_eof(&mut self) -> i32 {
        let has_eof = self.check_eof_common();
        // known to be missing: bgzf_read_block need not warn again at the end
        self.no_eof_block = has_eof == 0;
        has_eof
    }

    /// `bgzf_compression`: 0 none, 1 gzip, 2 BGZF.
    pub fn compression(&self) -> i32 {
        if !self.is_compressed {
            0
        } else if self.is_gzip {
            1
        } else {
            2
        }
    }

    /// `bgzf_getc`: a byte, -1 at end of file, -2 on error.
    pub fn getc(&mut self, log: &mut Log<'_>) -> i32 {
        if self.block_offset + 1 < self.block_length {
            self.uncompressed_address = self.uncompressed_address.wrapping_add(1);
            let c = self.block[self.block_offset];
            self.block_offset += 1;
            return i32::from(c);
        }
        if self.block_offset >= self.block_length {
            if self.read_block(log) != 0 {
                return -2;
            }
            if self.block_length == 0 {
                return -1;
            }
        }
        let c = self.block[self.block_offset];
        self.block_offset += 1;
        if self.block_offset == self.block_length {
            self.block_address = self.hf.tell();
            self.block_offset = 0;
            self.block_length = 0;
        }
        self.uncompressed_address = self.uncompressed_address.wrapping_add(1);
        i32::from(c)
    }

    /// `uncompressed_block + block_offset .. block_length`: what is left of the current block.
    pub fn block_rest(&self) -> &[u8] {
        if self.block_offset < self.block_length {
            &self.block[self.block_offset..self.block_length]
        } else {
            &[]
        }
    }

    /// `bgzf_raw_read(fp, data, length)`: compressed bytes past the current block, as
    /// `hread` gives them (short only at the end of the file); -1 on a read error
    /// (`errcode |= BGZF_ERR_IO`).
    pub fn raw_read(&mut self, out: &mut [u8]) -> i64 {
        match self.hf.read(out) {
            Ok(n) => n as i64,
            Err(_) => {
                self.errcode |= BGZF_ERR_IO;
                -1
            }
        }
    }

    /// `bgzf_utell`.
    pub fn utell(&self) -> u64 {
        self.uncompressed_address
    }

    /// `bgzf_seek_common(fp, int64_t block_address, block_offset)` (no threads). A negative
    /// address is `hseek(fp, negative, SEEK_SET)`: the read-buffer shortcut does not apply
    /// (`offset >= fp->offset` is false) and `lseek` fails with EINVAL.
    fn seek_common(&mut self, block_address: i64, block_offset: usize) -> Result<(), ()> {
        let r = match u64::try_from(block_address) {
            Ok(a) => self.hf.seek(std::io::SeekFrom::Start(a)),
            Err(_) => Err(Errno::Inval),
        };
        let a = match r {
            Ok(a) => a,
            Err(e) => {
                self.errno = Some(e);
                self.errcode |= BGZF_ERR_IO;
                return Err(());
            }
        };
        self.block_length = 0;
        self.block_address = a;
        self.block_offset = block_offset;
        Ok(())
    }

    /// `bgzf_seek(fp, int64_t pos, SEEK_SET)` (no threads): 0, or -1 (`errcode` set; `errno`
    /// in [`BgzfReader::errno`] when the `hseek` failed). The virtual offset is signed in
    /// C: with bit 63 set, `pos >> 16` (arithmetic) is a negative block address.
    #[allow(clippy::cast_possible_wrap)] // uint64_t to int64_t, as the C call converts it
    pub fn seek(&mut self, pos: u64) -> i32 {
        if self.is_gzip {
            self.errcode |= BGZF_ERR_MISUSE;
            return -1;
        }
        let pos = pos as i64;
        if self
            .seek_common(pos >> 16, (pos & 0xffff) as usize)
            .is_err()
        {
            return -1;
        }
        0
    }

    /// `bgzf_useek(fp, uoffset, SEEK_SET)`: 0, or -1 (`errcode` set).
    pub fn useek(&mut self, uoffset: u64, log: &mut Log<'_>) -> i32 {
        if self.is_gzip {
            self.errcode |= BGZF_ERR_MISUSE;
            return -1;
        }
        // C: `off_t uoffset` and `int64_t uncompressed_address` are signed (a .fai offset
        // of -5 or 2^64-1 arrives as a negative off_t); the comparisons are int64 ones
        #[allow(clippy::cast_possible_wrap)]
        let (ua, uo) = (
            i128::from(self.uncompressed_address as i64),
            i128::from(uoffset as i64),
        );
        let (bo, bl) = (self.block_offset as i128, self.block_length as i128);
        if uo >= ua - bo && uo < ua + bl - bo {
            // can seek into existing data
            self.block_offset = (bo + uo - ua) as usize;
            self.uncompressed_address = uoffset;
            return 0;
        }
        if !self.is_compressed {
            // hseek(fp->fp, (off_t) uoffset, SEEK_SET): negative from 2^63 on, EINVAL
            let r = if i64::try_from(uoffset).is_ok() {
                self.hf.seek(std::io::SeekFrom::Start(uoffset))
            } else {
                Err(Errno::Inval)
            };
            if let Err(e) = r {
                self.errno = Some(e);
                self.errcode |= BGZF_ERR_IO;
                return -1;
            }
            self.block_length = 0;
            self.block_address = uoffset;
            self.block_offset = 0;
            if self.read_block(log) < 0 {
                self.errcode |= BGZF_ERR_IO;
                return -1;
            }
            self.uncompressed_address = uoffset;
            return 0;
        }
        let Some(ix) = &self.idx else {
            self.errcode |= BGZF_ERR_IO;
            return -1;
        };
        // binary search (size_t arithmetic as in C)
        let mut ilo: usize = 0;
        let mut ihi: usize = ix.offs.len().wrapping_sub(1);
        while ilo <= ihi && ihi != usize::MAX {
            let i = ilo + (ihi - ilo) / 2;
            if uoffset < ix.offs[i].1 {
                ihi = i.wrapping_sub(1);
            } else {
                ilo = i + 1;
            }
        }
        let i = ilo.saturating_sub(1);
        let (caddr, uaddr) = ix.offs[i];
        // the uint64_t caddr passed as bgzf_seek_common's int64_t
        #[allow(clippy::cast_possible_wrap)]
        let caddr = caddr as i64;
        if self.seek_common(caddr, 0).is_err() {
            return -1;
        }
        if self.read_block(log) < 0 {
            self.errcode |= BGZF_ERR_IO;
            return -1;
        }
        // bgzf.c:2633 `off_t offset = uoffset - fp->idx->offs[i].uaddr`: the subtraction is
        // done in uint64_t (uaddr is unsigned) and wraps; the result is read back as off_t
        #[allow(clippy::cast_possible_wrap)]
        let offset = uoffset.wrapping_sub(uaddr) as i64;
        if offset > 0 {
            if offset > self.block_length as i64 {
                self.errcode |= BGZF_ERR_IO;
                return -1;
            }
            self.block_offset = offset as usize;
        }
        self.uncompressed_address = uoffset;
        0
    }
    /// `bgzf_tell`: the virtual offset `block_address << 16 | block_offset`.
    pub fn tell(&self) -> u64 {
        (self.block_address << 16) | (self.block_offset as u64 & 0xffff)
    }

    /// The `errno` C would see now: a read error of the `hFILE` (the latest failing call),
    /// else what [`BgzfReader::errno`] recorded.
    pub fn last_errno(&self) -> Option<Errno> {
        self.hf.err.or(self.errno)
    }

    /// `bgzf_check_EOF_common`, the non-`_WIN32` branch (this port follows the Linux build):
    /// `ESPIPE` -> 2, `EINVAL` (a file shorter than 28 bytes) -> 0, other seek errors -> -1.
    fn check_eof_common(&mut self) -> i32 {
        use std::io::SeekFrom;
        let offset = self.hf.tell();
        match self.hf.seek(SeekFrom::End(-28)) {
            Ok(_) => {}
            // hclearerr clears the hFILE's error, not errno
            Err(Errno::SPipe) => {
                self.errno = Some(Errno::SPipe);
                return 2;
            }
            Err(Errno::Inval) => {
                self.errno = Some(Errno::Inval);
                return 0;
            }
            Err(e) => {
                self.errno = Some(e);
                self.hf.seek_err = Some(e);
                return -1;
            }
        }
        let mut buf = [0u8; 28];
        if self.hf.read(&mut buf) != Ok(28) {
            return -1;
        }
        if let Err(e) = self.hf.seek(SeekFrom::Start(offset)) {
            self.hf.seek_err = Some(e);
            return -1;
        }
        i32::from(buf == EOF_BLOCK)
    }
}

/// Why a BGZF block was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Refused {
    /// libdeflate's error number.
    Inflate(i32),
    Crc,
}

/// `bgzf_uncompress` (the libdeflate build) without its messages: the length of the payload,
/// now in `block`. The input runs from the end of the header to the end of the block, footer
/// included, as in htslib; only the CRC of the footer is checked, not its ISIZE. The block is
/// the first `bl` bytes of `data` ([`Inflater::bgzf_block`] has a use for the rest).
pub(crate) fn try_inflate_block(
    data: &[u8],
    bl: usize,
    block: &mut [u8; WINDOW],
    d: &mut Inflater,
) -> Result<usize, Refused> {
    let cblock = &data[..bl];
    let crc = u32::from_le_bytes([
        cblock[bl - 8],
        cblock[bl - 7],
        cblock[bl - 6],
        cblock[bl - 5],
    ]);
    let produced = d
        .bgzf_block(
            &data[BLOCK_HEADER_LENGTH..],
            bl - BLOCK_HEADER_LENGTH,
            block,
        )
        .map_err(Refused::Inflate)?;
    if crc32fast::hash(&block[..produced]) != crc {
        return Err(Refused::Crc);
    }
    Ok(produced)
}

/// `inflate_block` + `bgzf_uncompress` (libdeflate build: errors are reported by number).
fn inflate_block(
    data: &[u8],
    bl: usize,
    block: &mut [u8; WINDOW],
    d: &mut Inflater,
    log: &mut Log<'_>,
) -> Result<usize, i32> {
    try_inflate_block(data, bl, block, d).map_err(|e| match e {
        Refused::Inflate(code) => {
            log.error(
                "bgzf_uncompress",
                format!("Inflate operation failed: {code}"),
            );
            0
        }
        Refused::Crc => {
            log.error("bgzf_uncompress", "CRC32 checksum mismatch");
            BGZF_ERR_CRC
        }
    })
}

/// The length of the BGZF block with the header `h`, if it is one that `bgzf_read_block`
/// takes.
fn block_len(h: &[u8]) -> Option<usize> {
    if check_header(h) != 0 {
        return None;
    }
    let len = usize::from(u16::from_le_bytes([h[16], h[17]])) + 1;
    (len >= BLOCK_HEADER_LENGTH).then_some(len)
}

/// The length of the BGZF block `data` starts with, if all of it is there and its header is
/// one that `bgzf_read_block` takes.
pub(crate) fn whole_block_len(data: &[u8]) -> Option<usize> {
    let len = block_len(data.get(..BLOCK_HEADER_LENGTH)?)?;
    (len <= data.len()).then_some(len)
}

fn zerr_msg(e: &flate2::DecompressError) -> String {
    e.message()
        .map_or_else(|| "invalid or incomplete IO".to_string(), str::to_string)
}

/// A BGZF writer (`bgzf_write_init` + `bgzf_write` / `bgzf_flush` / `bgzf_close`).
pub struct BgzfWriter<'a> {
    out: Box<dyn Write + 'a>,
    /// `fp->uncompressed_block`: the payload being filled, behind `front` bytes.
    block: Vec<u8>,
    /// [`STORED_FRONT`] at level 0: a stored block is its payload with a few bytes around
    /// it, so it is made where the payload lies. 0 otherwise.
    front: usize,
    /// `fp->compressed_block`: the memory of the block written last.
    cbuf: Vec<u8>,
    /// zlib level; -1 = default (6), -2 = uncompressed pass-through ("u" mode).
    pub compress_level: i32,
    pub is_compressed: bool,
    pub block_address: u64,
    pub errcode: i32,
    /// `bgzf_index_build_init` on a writer: the blocks written (`.gzi`).
    pub idx: Option<Gzi>,
    /// `fp->gz_stream` of a writer in gzip mode: one deflate stream over all the blocks.
    gz: Option<Box<crate::zlib::Deflate>>,
    /// The message C logs (`hts_log_error`, with its function) when the gzip stream
    /// fails; [`BgzfWriter::log_zlib_error`] logs it.
    zlib_error: Option<(&'static str, String)>,
    /// The worker threads' side of the writing (`fp->mt`): the blocks filled and not
    /// written yet. `block_address` is the address of the oldest of them.
    behind: Option<Box<WriteBehind>>,
    numbered: Option<Numbered>,
}

/// While an index is built on a writer with threads, virtual offsets carry the number of
/// their block, since its address is known only when it is written.
struct Numbered {
    /// Blocks filled since the numbering began.
    filled: u64,
    /// The address of each of them that has been written.
    addr: Vec<u64>,
}

/// The addresses behind the numbered virtual offsets of an index
/// ([`BgzfWriter::number_blocks`]).
#[derive(Debug)]
pub struct BlockAddresses {
    addr: Vec<u64>,
    /// The address behind the last block.
    end: u64,
}

impl BlockAddresses {
    /// The true virtual offset of a numbered one.
    pub fn resolve(&self, off: u64) -> u64 {
        let block = usize::try_from(off >> 16).unwrap_or(usize::MAX);
        let a = self.addr.get(block).copied().unwrap_or(self.end);
        (a << 16) | (off & 0xffff)
    }
}

impl std::fmt::Debug for BgzfWriter<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BgzfWriter")
            .field("compress_level", &self.compress_level)
            .field("pending", &self.block_offset())
            .finish_non_exhaustive()
    }
}

impl<'a> BgzfWriter<'a> {
    /// `level`: 0-9, -1 for the default, -2 for uncompressed output.
    pub fn new(out: Box<dyn Write + 'a>, level: i32) -> Self {
        let is_compressed = level != -2;
        let mut lvl = if level < 0 { -1 } else { level };
        if lvl > 9 {
            lvl = -1;
        }
        let front = if lvl == 0 { STORED_FRONT } else { 0 };
        let mut block = Vec::with_capacity(front + BGZF_BLOCK_SIZE + BLOCK_FOOTER_LENGTH);
        block.resize(front, 0);
        Self {
            out,
            block,
            front,
            cbuf: Vec::new(),
            compress_level: lvl,
            is_compressed,
            block_address: 0,
            errcode: 0,
            idx: None,
            gz: None,
            zlib_error: None,
            behind: None,
            numbered: None,
        }
    }

    /// `bgzf_thread_pool(fp, pool, qsize)` for a writer: from here on the pool's workers
    /// compress the blocks. The bytes written stay the same; a write error comes back from
    /// a later call than it would without threads, at the latest from
    /// [`BgzfWriter::flush`] or the close. Nothing changes for uncompressed output, for
    /// gzip (one stream) and for level 0, whose stored blocks cost less than handing them
    /// over.
    pub fn set_threads(&mut self, pool: &Pool) {
        if self.is_compressed
            && self.gz.is_none()
            && self.compress_level != 0
            && self.behind.is_none()
        {
            self.behind = Some(Box::new(WriteBehind::new(pool)));
        }
    }

    /// Before an index is built on this writer. With threads [`BgzfWriter::tell`] gives
    /// numbered offsets from now on, to be resolved with [`BgzfWriter::block_addresses`]
    /// once everything is written; without, nothing changes.
    pub fn number_blocks(&mut self) -> Result<(), Errno> {
        if self.behind.is_some() {
            self.collect(true)?;
            self.numbered = Some(Numbered {
                filled: 0,
                addr: Vec::new(),
            });
        }
        Ok(())
    }

    /// The end of the numbering: after [`BgzfWriter::flush`]. `None` when offsets were
    /// true ones all along.
    pub fn block_addresses(&mut self) -> Option<BlockAddresses> {
        let end = self.block_address;
        self.numbered
            .take()
            .map(|n| BlockAddresses { addr: n.addr, end })
    }

    /// `bgzf_write_init` for the mode `wg` (gzip output at the default level, the only gzip
    /// mode htslib opens a file with): `deflateInit2(-1, Z_DEFLATED, 15|16, 8,
    /// Z_DEFAULT_STRATEGY)`.
    pub fn new_gzip(out: Box<dyn Write + 'a>) -> Self {
        let mut w = Self::new(out, -1);
        // valid parameters: no Z_STREAM_ERROR here
        w.gz = crate::zlib::Deflate::init2(-1, 15 | 16, 8, crate::zlib::Z_DEFAULT_STRATEGY)
            .ok()
            .map(Box::new);
        w
    }

    /// Is this a writer in gzip mode (`fp->is_gzip`)?
    pub fn is_gzip(&self) -> bool {
        self.gz.is_some()
    }

    /// Logs the message of a failed gzip stream, where C logged it (once).
    pub fn log_zlib_error(&mut self, log: &mut Log<'_>) {
        if let Some((ctx, m)) = self.zlib_error.take() {
            log.error(ctx, m);
        }
    }

    /// `bgzf_gzip_compress` (bgzf.c 703-724): one `deflate()` call with the block as input
    /// and `BGZF_MAX_BLOCK_SIZE` bytes of room, `Z_PARTIAL_FLUSH` for a block and
    /// `Z_FINISH` for none (the close). Output that does not fit stays in the stream and
    /// comes out at the next call (it cannot happen: a block of 65280 bytes deflates to at
    /// most 65318 with the gzip header). `Err` is C's -1, its message logged by C.
    fn gzip_compress(gz: &mut crate::zlib::Deflate, src: &[u8]) -> Result<(i32, Vec<u8>), String> {
        use crate::zlib::{Z_FINISH, Z_PARTIAL_FLUSH, Z_STREAM_ERROR};
        let flush = if src.is_empty() {
            Z_FINISH
        } else {
            Z_PARTIAL_FLUSH
        };
        let mut dst = vec![0u8; BGZF_MAX_BLOCK_SIZE];
        let (ret, used, n) = gz.deflate(src, &mut dst, flush);
        if ret == Z_STREAM_ERROR {
            return Err(
                "Deflate operation failed: invalid parameter/compression level, \
                 or inconsistent stream state"
                    .to_string(),
            );
        }
        if used != src.len() {
            return Err("Deflate block too large for output buffer".to_string());
        }
        dst.truncate(n);
        Ok((ret, dst))
    }

    /// Bytes pending in the current block (`block_offset`).
    #[inline]
    pub fn block_offset(&self) -> usize {
        self.block.len() - self.front
    }

    /// `bgzf_tell` of a writer: `block_address << 16 | block_offset` (with threads: true
    /// right after [`BgzfWriter::flush`]; see [`BgzfWriter::number_blocks`]).
    pub fn tell(&self) -> u64 {
        let block = match &self.numbered {
            Some(n) => n.filled,
            None => self.block_address,
        };
        (block << 16) | (self.block_offset() as u64 & 0xffff)
    }

    /// `bgzf_compress` of one block payload (bgzf.c 573-628, the libdeflate build): level 0
    /// is one stored block, any other level is libdeflate at `bgzf_libdeflate_level(level)`
    /// with the room of a BGZF block. `None` is C's -1 ("Call to libdeflate_deflate_compress
    /// failed"); it cannot happen for a payload of at most `BGZF_BLOCK_SIZE` bytes, whose
    /// stored form (libdeflate's fallback) is 65 285 bytes at most.
    pub fn compress_block(src: &[u8], level: i32) -> Option<Vec<u8>> {
        let mut dst = Vec::new();
        Self::compress_block_to(src, level, &mut dst).then_some(dst)
    }

    /// [`BgzfWriter::compress_block`] into `dst`, whose memory a writer without threads uses
    /// for one block after the other; false for `None`.
    fn compress_block_to(src: &[u8], level: i32, dst: &mut Vec<u8>) -> bool {
        let cap = BGZF_MAX_BLOCK_SIZE - BLOCK_HEADER_LENGTH - BLOCK_FOOTER_LENGTH;
        dst.clear();
        dst.reserve(BLOCK_HEADER_LENGTH + src.len() + 5 + BLOCK_FOOTER_LENGTH);
        dst.extend_from_slice(&G_MAGIC);
        dst.extend_from_slice(&[0, 0]); // BSIZE, set below
        if level == 0 {
            if src.len() + 5 > cap {
                return false;
            }
            dst.push(1);
            dst.extend_from_slice(&(src.len() as u16).to_le_bytes());
            dst.extend_from_slice(&(!(src.len() as u16)).to_le_bytes());
            dst.extend_from_slice(src);
        } else {
            let level = crate::deflate::bgzf_libdeflate_level(level);
            if !crate::deflate::deflate_append(level, src, cap, dst) {
                return false;
            }
        }
        let dlen = dst.len() + BLOCK_FOOTER_LENGTH;
        dst[16..18].copy_from_slice(&((dlen - 1) as u16).to_le_bytes());
        dst.extend_from_slice(&crate::deflate::crc32(0, src).to_le_bytes());
        dst.extend_from_slice(&(src.len() as u32).to_le_bytes());
        true
    }

    /// `bgzf_flush`: the block being filled ends here, and everything up to here is written.
    pub fn flush(&mut self) -> Result<(), Errno> {
        self.end_block()?;
        self.collect(true)
    }

    /// Waits until every block filled so far is written, and so for the write error that
    /// the run without threads would have met by now. Nothing to do without threads.
    pub fn settle(&mut self) -> Result<(), Errno> {
        self.collect(true)
    }

    /// Writes the blocks the workers are done with, in order (`bgzf_mt_writer`); with `all`
    /// waits for every one.
    fn collect(&mut self, all: bool) -> Result<(), Errno> {
        let Some(wb) = &mut self.behind else {
            return Ok(());
        };
        while let Some((b, payload)) = wb.next(all) {
            if let Some(ix) = &mut self.idx {
                ix.offs.push((self.block_address, ix.ublock_addr));
                ix.ublock_addr += payload as u64;
            }
            let Some(b) = b else {
                wb.fail();
                self.block.clear();
                self.errcode |= BGZF_ERR_ZLIB;
                return Err(Errno::Inval);
            };
            if let Err(e) = self.out.write_all(&b) {
                wb.fail();
                self.block.clear();
                self.errcode |= BGZF_ERR_IO;
                return Err(Errno::from_io(&e));
            }
            if let Some(n) = &mut self.numbered {
                n.addr.push(self.block_address);
            }
            self.block_address += b.len() as u64;
        }
        Ok(())
    }

    /// Ends the block being filled: writes it, or hands it to the workers.
    fn end_block(&mut self) -> Result<(), Errno> {
        if !self.is_compressed {
            return self.out.flush().map_err(|e| Errno::from_io(&e));
        }
        if self.block_offset() != 0 {
            if self.front != 0 {
                return self.end_stored_block();
            }
            if let Some(wb) = &mut self.behind {
                if wb.has_failed() {
                    // the caller knows since the call that said so
                    self.block.clear();
                    return Err(Errno::Io);
                }
                let next = Vec::with_capacity(BGZF_BLOCK_SIZE);
                let payload = std::mem::replace(&mut self.block, next);
                wb.submit(payload, self.compress_level);
                if let Some(n) = &mut self.numbered {
                    n.filled += 1;
                }
                return self.collect(false);
            }
            if let Some(ix) = &mut self.idx {
                ix.offs.push((self.block_address, ix.ublock_addr));
                ix.ublock_addr += self.block.len() as u64;
            }
            let b = if let Some(gz) = &mut self.gz {
                match Self::gzip_compress(gz, &self.block) {
                    Ok((_, b)) => b,
                    Err(m) => {
                        // deflate_block: errcode, then bgzf_flush returns -1
                        self.zlib_error.get_or_insert(("bgzf_gzip_compress", m));
                        self.errcode |= BGZF_ERR_ZLIB;
                        return Err(Errno::Inval);
                    }
                }
            } else if Self::compress_block_to(&self.block, self.compress_level, &mut self.cbuf) {
                std::mem::take(&mut self.cbuf)
            } else {
                // bgzf_flush: "Deflate block operation failed" (unreachable, see above)
                self.errcode |= BGZF_ERR_ZLIB;
                return Err(Errno::Inval);
            };
            self.block.clear();
            if let Err(e) = self.out.write_all(&b) {
                self.errcode |= BGZF_ERR_IO;
                return Err(Errno::from_io(&e));
            }
            self.block_address += b.len() as u64;
            self.cbuf = b;
        }
        Ok(())
    }

    /// [`BgzfWriter::end_block`] at level 0: what `compress_block` makes of the payload.
    fn end_stored_block(&mut self) -> Result<(), Errno> {
        let n = self.block_offset();
        if let Some(ix) = &mut self.idx {
            ix.offs.push((self.block_address, ix.ublock_addr));
            ix.ublock_addr += n as u64;
        }
        let crc = crate::deflate::crc32(0, &self.block[STORED_FRONT..]);
        let len = (n as u16).to_le_bytes();
        let not = (!(n as u16)).to_le_bytes();
        let size = ((STORED_FRONT + n + BLOCK_FOOTER_LENGTH - 1) as u16).to_le_bytes();
        self.block[..16].copy_from_slice(&G_MAGIC);
        self.block[16..STORED_FRONT]
            .copy_from_slice(&[size[0], size[1], 1, len[0], len[1], not[0], not[1]]);
        self.block.extend_from_slice(&crc.to_le_bytes());
        self.block.extend_from_slice(&(n as u32).to_le_bytes());
        let r = self.out.write_all(&self.block);
        let written = self.block.len();
        self.block.truncate(STORED_FRONT);
        if let Err(e) = r {
            self.errcode |= BGZF_ERR_IO;
            return Err(Errno::from_io(&e));
        }
        self.block_address += written as u64;
        Ok(())
    }

    /// `bgzf_flush_try`: flush first if `size` more bytes would overflow the block.
    pub fn flush_try(&mut self, size: usize) -> Result<(), Errno> {
        if self.block_offset() + size > BGZF_BLOCK_SIZE {
            return self.end_block();
        }
        Ok(())
    }

    /// `bgzf_write`.
    #[inline]
    pub fn write(&mut self, data: &[u8]) -> Result<(), Errno> {
        // most writes end inside the block (`bgzf_write_small`)
        if self.is_compressed && self.block_offset() + data.len() < BGZF_BLOCK_SIZE {
            self.block.extend_from_slice(data);
            return Ok(());
        }
        self.write_blocks(data)
    }

    /// [`BgzfWriter::write`] where the bytes end the block or go past it.
    fn write_blocks(&mut self, mut data: &[u8]) -> Result<(), Errno> {
        if !self.is_compressed {
            self.block_address += data.len() as u64;
            return self.out.write_all(data).map_err(|e| Errno::from_io(&e));
        }
        while !data.is_empty() {
            let copy = (BGZF_BLOCK_SIZE - self.block_offset()).min(data.len());
            self.block.extend_from_slice(&data[..copy]);
            data = &data[copy..];
            if self.block_offset() == BGZF_BLOCK_SIZE {
                self.end_block()?;
            }
        }
        Ok(())
    }

    /// `bgzf_raw_write(fp, data, length)`: the bytes as they are, past the block buffer,
    /// straight to the `hFILE` (`errcode |= BGZF_ERR_IO` on failure).
    pub fn raw_write(&mut self, data: &[u8]) -> Result<(), Errno> {
        self.collect(true)?;
        if let Err(e) = self.out.write_all(data) {
            self.errcode |= BGZF_ERR_IO;
            return Err(Errno::from_io(&e));
        }
        Ok(())
    }

    /// `bgzf_close` for a writer: flush and write the EOF block (in gzip mode: the end of
    /// the deflate stream, `deflate(Z_FINISH)` with no input, then `deflateEnd`).
    pub fn close(mut self) -> Result<(), Errno> {
        self.close_inner()
    }

    /// [`BgzfWriter::close`], then the message of a failed gzip stream as C logs it.
    pub fn close_log(mut self, log: &mut Log<'_>) -> Result<(), Errno> {
        let r = self.close_inner();
        self.log_zlib_error(log);
        r
    }

    fn close_inner(&mut self) -> Result<(), Errno> {
        if self.is_compressed {
            self.flush()?;
            if let Some(mut gz) = self.gz.take() {
                // deflate_block(fp, 0); C makes this one call and drops what does not fit
                // its 64 KiB (it cannot happen, see gzip_compress); the port asks again
                // while the room comes back full, so nothing could be lost (ledger D17)
                loop {
                    let (ret, b) = match Self::gzip_compress(&mut gz, &[]) {
                        Ok(r) => r,
                        Err(m) => {
                            self.zlib_error.get_or_insert(("bgzf_gzip_compress", m));
                            self.errcode |= BGZF_ERR_ZLIB;
                            return Err(Errno::Inval);
                        }
                    };
                    if let Err(e) = self.out.write_all(&b) {
                        self.errcode |= BGZF_ERR_IO;
                        return Err(Errno::from_io(&e));
                    }
                    if ret != crate::zlib::Z_OK || b.len() < BGZF_MAX_BLOCK_SIZE {
                        break;
                    }
                }
                // deflateEnd: Z_DATA_ERROR only for a stream left unfinished (logged by C,
                // the close still succeeds)
                if gz.end() != crate::zlib::Z_OK {
                    self.zlib_error.get_or_insert_with(|| {
                        (
                            "bgzf_close",
                            "Call to inflateEnd/deflateEnd failed: invalid or incomplete IO"
                                .to_string(),
                        )
                    });
                }
            } else {
                self.out
                    .write_all(&EOF_BLOCK)
                    .map_err(|e| Errno::from_io(&e))?;
            }
        }
        self.out.flush().map_err(|e| Errno::from_io(&e))?;
        if self.errcode != 0 {
            return Err(Errno::Io);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The libdeflate result for blocks that do not inflate into 64 KiB, as the reference
    /// prints it (measured): a stream that stops short after exactly 65535 or 65536 bytes is
    /// BAD_DATA (1); one that goes on past the block is INSUFFICIENT_SPACE (3), also when
    /// junk follows. The input ends with the block's CRC32 and ISIZE, as in a BGZF block.
    #[test]
    fn inflate_failure_numbers_follow_libdeflate() {
        use std::io::Write as _;
        let line = b"r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n";
        for (n, sync_code, final_code) in [
            (65_535usize, 1, None),
            (65_536, 1, None),
            (65_537, 3, Some(3)),
            (70_000, 3, Some(3)),
        ] {
            let data: Vec<u8> = line.iter().copied().cycle().take(n).collect();
            let mut e = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::new(6));
            e.write_all(&data).expect("deflate");
            e.flush().expect("sync flush");
            let sync = e.get_ref().clone();
            let fin = e.finish().expect("deflate");
            let footer = [
                crc32fast::hash(&data).to_le_bytes(),
                (n as u32).to_le_bytes(),
            ]
            .concat();
            let with_footer = |z: &[u8]| [z, &footer[..]].concat();
            let mut block = window();
            let mut d = Inflater::new();
            let mut e = Vec::new();
            let mut cblock = vec![0u8; BLOCK_HEADER_LENGTH];
            cblock.extend(with_footer(&sync));
            let bl = cblock.len();
            let r = inflate_block(&cblock, bl, &mut block, &mut d, &mut Log::new(&mut e));
            assert_eq!(r, Err(0), "sync {n}");
            assert_eq!(
                String::from_utf8_lossy(&e),
                format!("[E::bgzf_uncompress] Inflate operation failed: {sync_code}\n"),
                "sync {n}"
            );
            let verdict =
                |src: &[u8]| crate::ldinflate::decompress(src, &mut vec![0u8; BGZF_MAX_BLOCK_SIZE]);
            assert_eq!(
                verdict(&with_footer(&[&sync[..], b"\xff\xff"].concat())),
                Err(sync_code)
            );
            match final_code {
                Some(code) => assert_eq!(verdict(&with_footer(&fin)), Err(code)),
                None => {
                    let mut cblock = vec![0u8; BLOCK_HEADER_LENGTH];
                    cblock.extend(with_footer(&fin));
                    let mut e = Vec::new();
                    let bl = cblock.len();
                    let r = inflate_block(&cblock, bl, &mut block, &mut d, &mut Log::new(&mut e));
                    assert_eq!(r, Ok(n));
                }
            }
        }
    }

    #[test]
    fn writer_blocks_round_trip_through_the_reader() {
        let mut sink = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut sink), -1);
            let data: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
            w.write(&data).expect("write");
            w.close().expect("close");
        }
        assert_eq!(&sink[sink.len() - 28..], &EOF_BLOCK);
        let mut src: &[u8] = &sink;
        let hf = HFile::stream(&mut src);
        let mut errw = Vec::new();
        let mut log = Log::new(&mut errw);
        let mut r = BgzfReader::new(hf, None, &mut log).expect("open");
        let mut out = vec![0u8; 250_000];
        let n = r.read(&mut out, &mut log);
        assert_eq!(n, 200_000);
        assert!((0..200_000usize).all(|i| out[i] == (i % 251) as u8));
        assert!(errw.is_empty(), "{}", String::from_utf8_lossy(&errw));
    }

    #[test]
    fn missing_eof_block_is_reported_once() {
        // bgzf_check_EOF records the result in no_eof_block, so bgzf_read_block does not
        // warn a second time when it reaches the end
        let mut data = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut data), -1);
            w.write(b"abc").expect("write");
            w.close().expect("close");
        }
        data.truncate(data.len() - 28);
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.gz");
        std::fs::write(&p, &data).expect("write");
        let mut sink = Vec::new();
        let mut r = BgzfReader::new(
            HFile::open(&p).expect("open"),
            None,
            &mut Log::new(&mut sink),
        )
        .expect("bgzf");
        assert_eq!(r.check_eof(), 0);
        let mut errw = Vec::new();
        let mut log = Log::new(&mut errw);
        let mut out = [0u8; 10];
        assert_eq!(r.read(&mut out, &mut log), 3);
        assert_eq!(r.read(&mut out, &mut log), 0);
        assert!(errw.is_empty(), "{}", String::from_utf8_lossy(&errw));
        // without the check, the end of the data is where the warning comes from
        let mut errw = Vec::new();
        let mut log = Log::new(&mut errw);
        let mut r = BgzfReader::new(HFile::open(&p).expect("open"), None, &mut log).expect("bgzf");
        assert_eq!(r.read(&mut out, &mut log), 3);
        assert_eq!(
            String::from_utf8_lossy(&errw),
            "[W::bgzf_read_block] EOF marker is absent. The input may be truncated\n"
        );
    }

    /// C1: `bgzf_seek` takes an `int64_t`: a virtual offset with bit 63 set is a negative
    /// block address, and `hseek` fails with EINVAL (no seek far past the end); the same
    /// for `bgzf_useek`'s `off_t` on an uncompressed file.
    #[test]
    fn virtual_offsets_with_bit_63_are_negative() {
        let mut data = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut data), -1);
            w.write(b"abcdef").expect("write");
            w.close().expect("close");
        }
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.gz");
        std::fs::write(&p, &data).expect("write");
        let mut sink = Vec::new();
        let mut log = Log::new(&mut sink);
        let mut r = BgzfReader::new(HFile::open(&p).expect("open"), None, &mut log).expect("bgzf");
        assert_eq!(r.seek((1u64 << 63) | 2), -1);
        assert_eq!(r.errno, Some(Errno::Inval));
        assert_ne!(r.errcode & BGZF_ERR_IO, 0);
        let q = dir.path().join("plain");
        std::fs::write(&q, b"plain bytes").expect("write");
        let mut u = BgzfReader::new(HFile::open(&q).expect("open"), None, &mut log).expect("raw");
        assert_eq!(u.useek(1u64 << 63, &mut log), -1);
        assert_eq!(u.errno, Some(Errno::Inval));
    }

    /// G6: `bgzf_useek` on an indexed BGZF file with C's types: `off_t uoffset - uint64_t
    /// uaddr` wraps (bgzf.c:2633), and `uncompressed_address` is a signed `int64_t`, so a
    /// negative offset (a `.fai` offset of -5) seeks to the block start, and seeking to 0
    /// afterwards is "inside the loaded data" (block offset 5).
    #[test]
    fn useek_uses_cs_signed_wrapping_arithmetic() {
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.gz");
        std::fs::write(&p, bgzf_of(b"abcdef", true)).expect("write");
        let mut sink = Vec::new();
        let mut log = Log::new(&mut sink);
        let mut r = BgzfReader::new(HFile::open(&p).expect("open"), None, &mut log).expect("bgzf");
        r.idx = Some(Gzi {
            offs: vec![(0, 0)],
            ublock_addr: 0,
        });
        let mut out = [0u8; 10];
        assert_eq!(r.useek((-5i64).cast_unsigned(), &mut log), 0);
        assert_eq!(r.read(&mut out, &mut log), 6);
        assert_eq!(&out[..6], b"abcdef");
        assert_eq!(r.useek((-5i64).cast_unsigned(), &mut log), 0);
        assert_eq!(r.useek(0, &mut log), 0);
        assert_eq!(r.read(&mut out, &mut log), 1);
        assert_eq!(out[0], b'f');
    }

    #[test]
    fn stored_block_when_deflate_does_not_fit() {
        let b = BgzfWriter::compress_block(&[7u8; 10], 0).expect("fits");
        assert_eq!(b.len(), 10 + 5 + 26);
        assert_eq!(b[18], 1);
    }

    /// Level 0 makes its blocks in place: the same blocks as `compress_block` makes, cut at
    /// the same places as those of any other level, and the same offsets on the way.
    #[test]
    fn stored_blocks_made_in_place_are_those_of_compress_block() {
        let data: Vec<u8> = (0..400_000u64).map(|i| ((i * i) >> 7) as u8).collect();
        let (mut stored, mut other) = (Vec::new(), Vec::new());
        let mut cuts = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut stored), 0);
            let mut o = BgzfWriter::new(Box::new(&mut other), 1);
            w.idx = Some(Gzi::default());
            o.idx = Some(Gzi::default());
            let (mut at, mut start) = (0, 0);
            for k in 0..400usize {
                let n = [0, 1, 36, 700, 65_279, 65_280, 65_281, 3000][k * 7 % 8].min(k * 40 + 1);
                let part = &data[at..(at + n).min(data.len())];
                if k % 3 == 0 {
                    w.flush_try(n).expect("write");
                    o.flush_try(n).expect("write");
                }
                w.write(part).expect("write");
                o.write(part).expect("write");
                at += part.len();
                if k % 50 == 49 {
                    w.flush().expect("write");
                    o.flush().expect("write");
                }
                assert_eq!(w.block_offset(), o.block_offset());
                assert_eq!(w.tell() & 0xffff, o.tell() & 0xffff);
            }
            w.write(&data[at..]).expect("write");
            w.flush().expect("write");
            let ix = w.idx.clone().expect("index");
            for (k, &(c, u)) in ix.offs.iter().enumerate() {
                let end = ix.offs.get(k + 1).map_or(data.len() as u64, |x| x.1);
                cuts.push((c as usize, u as usize, end as usize));
                assert_eq!(u, start);
                start = end;
            }
            let written = o.idx.as_ref().expect("index").offs.clone();
            assert!(written.iter().zip(&ix.offs).all(|(a, b)| a.1 == b.1));
            w.close().expect("close");
        }
        let mut want = Vec::new();
        for (c, from, to) in cuts {
            assert_eq!(c, want.len());
            want.extend(BgzfWriter::compress_block(&data[from..to], 0).expect("fits"));
        }
        want.extend_from_slice(&EOF_BLOCK);
        assert!(stored.eq(&want), "other blocks");
    }

    #[test]
    fn plain_gzip_members_are_read_back_to_back() {
        use std::io::Write as _;
        let mut all = Vec::new();
        for part in [b"hello ".as_slice(), b"world\n".as_slice()] {
            let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(part).expect("gz");
            all.extend(e.finish().expect("gz"));
        }
        let mut src: &[u8] = &all;
        let mut errw = Vec::new();
        let mut log = Log::new(&mut errw);
        let mut r = BgzfReader::new(HFile::stream(&mut src), None, &mut log).expect("open");
        assert!(r.is_gzip);
        let mut line = Vec::new();
        assert_eq!(r.getline(&mut line, &mut log), 11);
        assert_eq!(line, b"hello world");
        assert_eq!(r.getline(&mut line, &mut log), -1);
    }

    fn bgzf_of(data: &[u8], with_eof: bool) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut out), -1);
            w.write(data).expect("write");
            w.close().expect("close");
        }
        if !with_eof {
            out.truncate(out.len() - 28);
        }
        out
    }

    fn eof_of(hf: HFile<'_>) -> i32 {
        let mut e = Vec::new();
        let mut r = BgzfReader::new(hf, None, &mut Log::new(&mut e)).expect("bgzf");
        r.check_eof()
    }

    #[test]
    fn check_eof_follows_bgzf_check_eof_common() {
        use crate::hfile::StdinSource;
        let dir = tempfile::tempdir().expect("tmp");
        // stdin redirected from a regular file is seekable, as fd 0 is in C
        let p = dir.path().join("trunc.gz");
        std::fs::write(&p, bgzf_of(b"hello", false)).expect("write");
        let mut f = std::fs::File::open(&p).expect("open");
        assert_eq!(eof_of(HFile::stdin(StdinSource::File(&mut f))), 0);
        let p2 = dir.path().join("ok.gz");
        std::fs::write(&p2, bgzf_of(b"hello", true)).expect("write");
        let mut f = std::fs::File::open(&p2).expect("open");
        assert_eq!(eof_of(HFile::stdin(StdinSource::File(&mut f))), 1);
        assert_eq!(eof_of(HFile::open(&p2).expect("open")), 1);
        // a file shorter than 28 bytes: EINVAL -> "no EOF block" (Linux branch)
        let p3 = dir.path().join("short.gz");
        std::fs::write(&p3, &bgzf_of(b"", true)[..20]).expect("write");
        assert_eq!(eof_of(HFile::open(&p3).expect("open")), 0);
        // an injected stream cannot seek: ESPIPE -> 2
        let data = bgzf_of(b"hello", true);
        let mut s: &[u8] = &data;
        assert_eq!(eof_of(HFile::stream(&mut s)), 2);
        // a real pipe behind a file handle: ESPIPE -> 2, not an error
        let (r, mut w) = std::io::pipe().expect("pipe");
        std::io::Write::write_all(&mut w, &data).expect("pipe write");
        drop(w);
        #[cfg(windows)]
        let mut f = std::fs::File::from(std::os::windows::io::OwnedHandle::from(r));
        #[cfg(unix)]
        let mut f = std::fs::File::from(std::os::fd::OwnedFd::from(r));
        assert_eq!(eof_of(HFile::stdin(StdinSource::File(&mut f))), 2);
    }

    /// A gzip member with the RAZF extra field (`bgzf_read_init`'s test: FEXTRA and "RAZF"
    /// at offset 12), followed by `tail`.
    fn razf(tail: &[u8]) -> Vec<u8> {
        let mut v = vec![
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'R', b'A', b'Z', b'F', 0, 0,
        ];
        v.extend_from_slice(&[0u8; 30]);
        v.extend_from_slice(tail);
        v
    }

    #[test]
    fn razf_is_refused_by_every_reader_with_razf_info() {
        // a stream (bgzf_hopen: no file name, cannot seek for the sizes)
        let data = razf(b"");
        let mut s: &[u8] = &data;
        let mut e = Vec::new();
        let r = BgzfReader::new(HFile::stream(&mut s), None, &mut Log::new(&mut e));
        assert_eq!(r.err(), Some(Errno::NoExec));
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::bgzf_read_init] Cannot decompress legacy RAZF format\n\
             [E::razf_info] To decompress this file, use the following command:\n    gunzip FILE\n\
             This will likely produce a \"trailing garbage ignored\" message, which can\n\
             usually be safely ignored.\n"
        );
        // a named file whose last 16 bytes are USIZE,CSIZE (big-endian)
        let mut tail = 1000u64.to_be_bytes().to_vec();
        tail.extend_from_slice(&40u64.to_be_bytes());
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("x.razf");
        std::fs::write(&p, razf(&tail)).expect("write");
        let mut e = Vec::new();
        let r = BgzfReader::new(
            HFile::open(&p).expect("open"),
            Some("x.razf"),
            &mut Log::new(&mut e),
        );
        assert_eq!(r.err(), Some(Errno::NoExec));
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::bgzf_read_init] Cannot decompress legacy RAZF format\n\
             [E::razf_info] To decompress this file, use the following commands:\n    truncate -s 40 x.razf\n    gunzip x.razf\n\
             The resulting uncompressed file should be 1000 bytes in length.\n\
             If you do not have a truncate command, skip that step (though gunzip will\n\
             likely produce a \"trailing garbage ignored\" message, which can be ignored).\n"
        );
    }
}
