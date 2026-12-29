//! CRAM byte-level reading (cram_io.c): ITF-8 / LTF-8 numbers, blocks, container headers,
//! the file definition and the header container, and block decompression.

use crate::hfile::HFile;
use crate::log::Log;

// block compression methods (cram_structs.h `enum cram_block_method_int`)
pub const RAW: u8 = 0;
pub const GZIP: u8 = 1;
pub const BZIP2: u8 = 2;
pub const LZMA: u8 = 3;
pub const RANS: u8 = 4;
pub const RANS_PR0: u8 = 5;
pub const ARITH_PR0: u8 = 6;
pub const FQZ: u8 = 7;
pub const TOK3: u8 = 8;

// block content types (`enum cram_content_type`)
pub const COMPRESSION_HEADER: u8 = 1;
pub const MAPPED_SLICE: u8 = 2;
pub const UNMAPPED_SLICE: u8 = 3;
pub const EXTERNAL: u8 = 4;
pub const CORE: u8 = 5;

/// `cram_content_type2str`.
pub fn content_type_str(t: u8) -> &'static str {
    match t {
        0 => "FILE_HEADER",
        1 => "COMPRESSION_HEADER",
        2 => "MAPPED_SLICE",
        3 => "UNMAPPED_SLICE",
        4 => "EXTERNAL",
        5 => "CORE",
        _ => "?",
    }
}

pub const ITF8_BYTES: [usize; 16] = [1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 5];

pub fn ltf8_bytes(b: u8) -> usize {
    match b {
        0..=0x7f => 1,
        0x80..=0xbf => 2,
        0xc0..=0xdf => 3,
        0xe0..=0xef => 4,
        0xf0..=0xf7 => 5,
        0xf8..=0xfb => 6,
        0xfc..=0xfd => 7,
        0xfe => 8,
        0xff => 9,
    }
}

/// `safe_itf8_get(&cp, endp, &err)` over `buf[..endp]`: on a short buffer `err` is set, 0
/// is returned and `cp` does not move.
pub fn itf8_get(buf: &[u8], cp: &mut usize, endp: usize, err: &mut bool) -> i32 {
    let p = *cp;
    let endp = endp.min(buf.len());
    if endp.saturating_sub(p) < 5 && (p >= endp || endp - p < ITF8_BYTES[usize::from(buf[p] >> 4)])
    {
        *err = true;
        return 0;
    }
    let u = |i: usize| u32::from(buf[p + i]);
    let b0 = buf[p];
    if b0 < 0x80 {
        *cp += 1;
        i32::from(b0)
    } else if b0 < 0xc0 {
        *cp += 2;
        (((u(0) << 8) | u(1)) & 0x3fff) as i32
    } else if b0 < 0xe0 {
        *cp += 3;
        (((u(0) << 16) | (u(1) << 8) | u(2)) & 0x1f_ffff) as i32
    } else if b0 < 0xf0 {
        *cp += 4;
        (((u(0) << 24) | (u(1) << 16) | (u(2) << 8) | u(3)) & 0x0fff_ffff) as i32
    } else {
        *cp += 5;
        (((u(0) & 0x0f) << 28) | (u(1) << 20) | (u(2) << 12) | (u(3) << 4) | (u(4) & 0x0f)) as i32
    }
}

/// `safe_ltf8_get(&cp, endp, &err)`.
pub fn ltf8_get(buf: &[u8], cp: &mut usize, endp: usize, err: &mut bool) -> i64 {
    let p = *cp;
    let endp = endp.min(buf.len());
    if endp.saturating_sub(p) < 9 && (p >= endp || endp - p < ltf8_bytes(buf[p])) {
        *err = true;
        return 0;
    }
    let n = ltf8_bytes(buf[p]);
    *cp += n;
    let mut v: u64 = 0;
    if n == 9 {
        for i in 1..9 {
            v = (v << 8) | u64::from(buf[p + i]);
        }
        return v as i64;
    }
    for i in 0..n {
        v = (v << 8) | u64::from(buf[p + i]);
    }
    // the first byte keeps 8 - n value bits (7 for one byte)
    let bits = if n == 1 { 7 } else { (8 - n) + 8 * (n - 1) };
    (v & ((1u64 << bits) - 1)) as i64
}

/// `itf8_size(v)`.
pub fn itf8_size(v: i32) -> i64 {
    let v = v as u32;
    if v & !0x7f == 0 {
        1
    } else if v & !0x3fff == 0 {
        2
    } else if v & !0x1f_ffff == 0 {
        3
    } else if v & !0x0fff_ffff == 0 {
        4
    } else {
        5
    }
}

/// `hgetc`: the byte, or `None` at the end or on an error.
fn hgetc(hf: &mut HFile<'_>) -> Option<u8> {
    let mut b = [0u8; 1];
    match hf.read(&mut b) {
        Ok(1) => Some(b[0]),
        _ => None,
    }
}

/// `hread(fp, buf, n) == n`.
fn hread_exact(hf: &mut HFile<'_>, buf: &mut [u8]) -> bool {
    matches!(hf.read(buf), Ok(n) if n == buf.len())
}

/// `hread` of `n` bytes from the file into a new buffer, `None` when fewer are there. The
/// buffer grows with the bytes read, never by the count alone (ledger D15).
pub fn hread_vec(hf: &mut HFile<'_>, n: usize) -> Option<Vec<u8>> {
    const STEP: usize = 1 << 20;
    let mut v = Vec::with_capacity(n.min(STEP));
    while v.len() < n {
        let k = (n - v.len()).min(STEP);
        let at = v.len();
        if !crate::room::grow(&mut v, k) {
            return None;
        }
        v.resize(at + k, 0);
        if !hread_exact(hf, &mut v[at..]) {
            return None;
        }
    }
    Some(v)
}

/// `itf8_decode_crc`: the value and its size in bytes, the bytes added to `crc`.
pub fn itf8_decode_crc(hf: &mut HFile<'_>, crc: &mut crc32fast::Hasher) -> Option<(i32, i64)> {
    let b0 = hgetc(hf)?;
    let n = ITF8_BYTES[usize::from(b0 >> 4)];
    let mut c = [b0, 0, 0, 0, 0];
    if n > 1 && !hread_exact(hf, &mut c[1..n]) {
        return None;
    }
    let mut cp = 0;
    let mut err = false;
    let v = itf8_get(&c[..n], &mut cp, n, &mut err);
    crc.update(&c[..n]);
    Some((v, n as i64))
}

/// `ltf8_decode_crc`.
pub fn ltf8_decode_crc(hf: &mut HFile<'_>, crc: &mut crc32fast::Hasher) -> Option<(i64, i64)> {
    let b0 = hgetc(hf)?;
    let n = ltf8_bytes(b0);
    let mut c = [0u8; 9];
    c[0] = b0;
    if n > 1 && !hread_exact(hf, &mut c[1..n]) {
        return None;
    }
    let mut cp = 0;
    let mut err = false;
    let v = ltf8_get(&c[..n], &mut cp, n, &mut err);
    crc.update(&c[..n]);
    Some((v, n as i64))
}

/// `int32_decode`.
pub fn int32_decode(hf: &mut HFile<'_>) -> Option<i32> {
    let mut b = [0u8; 4];
    hread_exact(hf, &mut b).then(|| i32::from_le_bytes(b))
}

/// A `cram_block`.
#[derive(Debug, Clone, Default)]
pub struct Block {
    pub method: u8,
    pub orig_method: u8,
    pub content_type: u8,
    pub content_id: i32,
    pub comp_size: i32,
    pub uncomp_size: i32,
    pub crc32: u32,
    /// The CRC of the block header bytes (CRAM 3 and later).
    pub crc_part: u32,
    pub crc32_checked: bool,
    /// `data` with `alloc` = its length.
    pub data: Vec<u8>,
    /// Byte cursor of the EXTERNAL decoders.
    pub idx: usize,
    /// Bit cursor of the CORE decoders.
    pub byte: usize,
    pub bit: i32,
    /// The uncompressing, if a worker thread has it in hand.
    pub early: super::ahead::Early,
}

/// `cram_read_block`: `None` on a short read or a bad header (only an unknown method is
/// logged).
pub fn read_block(
    hf: &mut HFile<'_>,
    major: u8,
    ignore_md5: bool,
    log: &mut Log<'_>,
) -> Option<Block> {
    let mut crc = crc32fast::Hasher::new();
    let method = hgetc(hf)?;
    if method > TOK3 {
        log.error(
            "cram_read_block",
            format!("Unknown block compression method {method}"),
        );
        return None;
    }
    crc.update(&[method]);
    let content_type = hgetc(hf)?;
    crc.update(&[content_type]);
    let (content_id, _) = itf8_decode_crc(hf, &mut crc)?;
    let (comp_size, _) = itf8_decode_crc(hf, &mut crc)?;
    let (uncomp_size, _) = itf8_decode_crc(hf, &mut crc)?;
    let data = if method == RAW {
        if uncomp_size < 0 || comp_size != uncomp_size {
            return None;
        }
        hread_vec(hf, uncomp_size as usize)?
    } else {
        if comp_size < 0 || uncomp_size < 0 {
            return None;
        }
        hread_vec(hf, comp_size as usize)?
    };
    let (crc32, crc32_checked) = if major >= 3 {
        (int32_decode(hf)? as u32, ignore_md5)
    } else {
        (0, true)
    };
    Some(Block {
        method,
        orig_method: method,
        content_type,
        content_id,
        comp_size,
        uncomp_size,
        crc32,
        crc_part: crc.finalize(),
        crc32_checked,
        data,
        idx: 0,
        byte: 0,
        bit: 7,
        early: super::ahead::Early::default(),
    })
}

/// [`gzip_decompress`] had no memory for its output (`zlib_mem_inflate`'s failed `malloc`,
/// which logs nothing).
pub const NO_MEMORY: i32 = -1;

/// `libdeflate_gzip_decompress(d, in, n, out, room, &actual)` (libdeflate 1.26): the output,
/// or libdeflate's result code (1 bad data, 3 insufficient space; [`NO_MEMORY`] when the
/// output has no room in memory).
pub fn gzip_decompress(inp: &[u8], room: usize) -> Result<Vec<u8>, i32> {
    const BAD: i32 = 1;
    let end = inp.len();
    if end < 18 || inp[0] != 0x1f || inp[1] != 0x8b || inp[2] != 8 {
        return Err(BAD);
    }
    let flg = inp[3];
    let mut p = 10;
    if flg & 0xe0 != 0 {
        return Err(BAD);
    }
    if flg & 4 != 0 {
        let xlen = usize::from(u16::from_le_bytes([inp[p], inp[p + 1]]));
        p += 2;
        if end - p < xlen + 8 {
            return Err(BAD);
        }
        p += xlen;
    }
    for f in [8u8, 16] {
        if flg & f != 0 {
            loop {
                let c = inp[p];
                p += 1;
                if c == 0 || p == end {
                    break;
                }
            }
            if end - p < 8 {
                return Err(BAD);
            }
        }
    }
    if flg & 2 != 0 {
        p += 2;
        if end - p < 8 {
            return Err(BAD);
        }
    }
    let src = &inp[p..end - 8];
    let mut out = crate::room::zeroed(room).ok_or(NO_MEMORY)?;
    let (n, used) = crate::ldinflate::decompress_ex(src, &mut out)?;
    out.truncate(n);
    let q = p + used;
    let le = |i: usize| u32::from_le_bytes([inp[i], inp[i + 1], inp[i + 2], inp[i + 3]]);
    if crc32fast::hash(&out) != le(q) || n as u32 != le(q + 4) {
        return Err(BAD);
    }
    Ok(out)
}

/// Whether a block's stored CRC32 (CRAM 3) matches its bytes as read: true when it has none
/// or it was checked already (`crc32_checked`).
pub fn block_crc_ok(b: &Block) -> bool {
    if b.crc32_checked {
        return true;
    }
    let mut h = crc32fast::Hasher::new_with_initial(b.crc_part);
    h.update(&b.data);
    h.finalize() == b.crc32
}

/// `cram_uncompress_block`: Err when C returns -1 (anything worth saying is logged).
pub fn uncompress_block(b: &mut Block, log: &mut Log<'_>) -> Result<(), ()> {
    if b.method != RAW
        && let Some(done) = b.early.take()
    {
        b.crc32_checked = done.crc32_checked;
        b.method = done.method;
        b.orig_method = done.orig_method;
        b.uncomp_size = done.uncomp_size;
        b.data = done.data;
        return Ok(());
    }
    if !b.crc32_checked {
        let mut h = crc32fast::Hasher::new_with_initial(b.crc_part);
        h.update(&b.data);
        b.crc32_checked = true;
        if h.finalize() != b.crc32 {
            log.error("cram_uncompress_block", "Block CRC32 failure");
            return Err(());
        }
    }
    if b.uncomp_size == 0 {
        b.method = RAW;
        return Ok(());
    }
    let usize_ = b.uncomp_size as usize;
    let out = match b.method {
        RAW => return Ok(()),
        GZIP => {
            if b.uncomp_size / 2048 > b.comp_size {
                log.error(
                    "cram_uncompress_block",
                    "GZIP cram block has impossibly large compression ratio",
                );
                return Err(());
            }
            match gzip_decompress(&b.data, usize_) {
                Ok(o) if o.len() == usize_ => o,
                Ok(_) | Err(NO_MEMORY) => return Err(()),
                Err(code) => {
                    log.error(
                        "zlib_mem_inflate",
                        format!("Inflate operation failed: {code}"),
                    );
                    return Err(());
                }
            }
        }
        BZIP2 => {
            let o = crate::codecs::bz2_decompress(&b.data, usize_).map_err(|_| ())?;
            b.uncomp_size = o.len() as i32;
            o
        }
        LZMA => match crate::codecs::xz_decompress(&b.data, usize_) {
            // cram_io.c 1390-1402: the decoded size must be the declared one (no message)
            Ok(o) if o.len() == usize_ => o,
            Ok(_) | Err(crate::codecs::XzError::Longer(_)) => return Err(()),
            Err(e) => {
                log.error("lzma_mem_inflate", e.to_string());
                return Err(());
            }
        },
        RANS => sized(crate::codecs::rans_uncompress(&b.data, usize_), usize_)?,
        RANS_PR0 => {
            let o = sized(crate::codecs::rans_uncompress_4x16(&b.data, usize_), usize_)?;
            b.orig_method = RANS_PR0;
            o
        }
        ARITH_PR0 => {
            let o = sized(crate::codecs::arith_uncompress(&b.data, usize_), usize_)?;
            b.orig_method = ARITH_PR0;
            o
        }
        FQZ => {
            // the size comes from the stream; capped (ledger D15)
            let o = crate::codecs::fqz_decompress(&b.data, usize_.max(FREE_SIZE_CAP))
                .map_err(|_| ())?
                .data;
            b.uncomp_size = o.len() as i32;
            o
        }
        TOK3 => {
            let o = crate::codecs::tok3_decode_names(&b.data, usize_.max(FREE_SIZE_CAP))
                .map_err(|_| ())?;
            b.orig_method = TOK3;
            b.uncomp_size = o.len() as i32;
            o
        }
        _ => return Err(()),
    };
    b.data = out;
    b.method = RAW;
    Ok(())
}

/// The output limit of the two codecs whose size C takes from the stream, not from the
/// block header (FQZ, TOK3). C allocates what the stream declares; the port caps it here
/// (ledger D15). Larger than any block htslib writes.
const FREE_SIZE_CAP: usize = 1 << 28;

fn sized(r: Result<Vec<u8>, crate::codecs::CodecError>, want: usize) -> Result<Vec<u8>, ()> {
    match r {
        Ok(o) if o.len() == want => Ok(o),
        _ => Err(()),
    }
}

/// A container header (`cram_container` as read by `cram_read_container`).
#[derive(Debug, Clone, Default)]
pub struct ContainerHdr {
    pub length: i32,
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    pub record_counter: i64,
    pub num_bases: i64,
    pub num_blocks: i32,
    pub num_landmarks: i32,
    /// The slice offsets, from the end of the container header (`c->landmark`).
    pub landmarks: Vec<i32>,
    /// Bytes of the header itself.
    pub offset: i64,
}

/// What a failed `cram_read_container` leaves in `fd->eof`.
pub enum ContainerRead {
    Ok(ContainerHdr),
    /// No container: `fd->eof` becomes the value (1 after the EOF container or in CRAM
    /// 2.0, else 2), when the length could not be read.
    End(i32),
    /// Damaged or short (`fd->eof` stays 0).
    Fail,
}

/// `cram_read_container` for CRAM 2.x and later (the ITF-8 / LTF-8 forms).
pub fn read_container(
    hf: &mut HFile<'_>,
    major: u8,
    minor: u8,
    empty_container: bool,
    log: &mut Log<'_>,
) -> ContainerRead {
    let mut crc = crc32fast::Hasher::new();
    let mut rd: i64 = 0;
    // CRAM 4 (a draft in htslib 1.25) has no length here: C leaves it 0
    let length = if major >= 4 {
        0
    } else {
        let Some(length) = int32_decode(hf) else {
            let eof = if (major == 2 && minor == 0) || empty_container {
                1
            } else {
                2
            };
            return ContainerRead::End(eof);
        };
        rd += 4;
        crc.update(&length.to_le_bytes());
        length
    };
    macro_rules! itf8 {
        () => {
            match itf8_decode_crc(hf, &mut crc) {
                Some((v, n)) => {
                    rd += n;
                    v
                }
                None => return ContainerRead::Fail,
            }
        };
    }
    macro_rules! ltf8 {
        () => {
            match ltf8_decode_crc(hf, &mut crc) {
                Some((v, n)) => {
                    rd += n;
                    v
                }
                None => return ContainerRead::Fail,
            }
        };
    }
    let ref_seq_id = itf8!();
    let ref_seq_start = i64::from(itf8!());
    let ref_seq_span = i64::from(itf8!());
    let num_records = itf8!();
    let record_counter = if major >= 3 {
        ltf8!()
    } else {
        i64::from(itf8!())
    };
    let num_bases = ltf8!();
    let num_blocks = itf8!();
    let num_landmarks = itf8!();
    if !(0..=1_000_000).contains(&num_landmarks) {
        return ContainerRead::Fail;
    }
    // usize: num_landmarks is 0..=1_000_000 here
    let mut landmarks = Vec::with_capacity(num_landmarks as usize);
    for _ in 0..num_landmarks {
        landmarks.push(itf8!());
    }
    if major >= 3 {
        let Some(c) = int32_decode(hf) else {
            return ContainerRead::Fail;
        };
        rd += 4;
        if crc.finalize() != c as u32 {
            log.error("cram_read_container", "Container header CRC32 failure");
            return ContainerRead::Fail;
        }
    }
    ContainerRead::Ok(ContainerHdr {
        length,
        ref_seq_id,
        ref_seq_start,
        ref_seq_span,
        num_records,
        record_counter,
        num_bases,
        num_blocks,
        num_landmarks,
        landmarks,
        offset: rd,
    })
}

/// `cram_read_file_def`: (major, minor), `None` when C returns NULL (logged where C logs).
pub fn read_file_def(hf: &mut HFile<'_>, log: &mut Log<'_>) -> Option<(u8, u8)> {
    let mut def = [0u8; 26];
    if !hread_exact(hf, &mut def) || &def[..4] != b"CRAM" {
        return None;
    }
    if def[4] > 4 {
        log.error(
            "cram_read_file_def",
            format!(
                "CRAM version number mismatch. Expected 1.x, 2.x, 3.x or 4.x, got {}.{}",
                def[4], def[5]
            ),
        );
        return None;
    }
    Some((def[4], def[5]))
}

/// `cram_read_SAM_hdr` for CRAM 2.x and later: the header text (`header_len` bytes) and
/// the bytes the header container takes (`c->length + c->offset`, which C adds to
/// `fd->first_container`), or `None` when C returns NULL. A container whose length cannot
/// be read leaves `fd->eof` as C's read would; the caller does not need it (the open fails).
pub fn read_sam_hdr(
    hf: &mut HFile<'_>,
    major: u8,
    minor: u8,
    log: &mut Log<'_>,
) -> Option<(Vec<u8>, i64)> {
    let ContainerRead::Ok(c) = read_container(hf, major, minor, false, log) else {
        return None;
    };
    let cbytes = i64::from(c.length) + c.offset;
    if c.num_blocks < 1 {
        return None;
    }
    // ignore_md5 is still 0 here: the CRC of the first block is checked
    let mut b = read_block(hf, major, false, log)?;
    uncompress_block(&mut b, log).ok()?;
    let bsize = |b: &Block| {
        i64::from(b.comp_size)
            + 2
            + 4 * i64::from(major >= 3)
            + itf8_size(b.content_id)
            + itf8_size(b.uncomp_size)
            + itf8_size(b.comp_size)
    };
    let mut len = bsize(&b);
    // int32_get_blk: four bytes must be there
    if b.uncomp_size < 4 || b.data.len() < 4 {
        return None;
    }
    let header_len = i32::from_le_bytes([b.data[0], b.data[1], b.data[2], b.data[3]]);
    if header_len < 0 || b.uncomp_size - 4 < header_len {
        return None;
    }
    let header = b.data.get(4..4 + header_len as usize)?.to_vec();
    for _ in 1..c.num_blocks {
        let b = read_block(hf, major, false, log)?;
        len += bsize(&b);
    }
    let clen = i64::from(c.length);
    if clen > 0 && len > 0 && clen > len {
        hread_vec(hf, (clen - len) as usize)?;
    }
    Some((header, cbytes))
}

/// `cram_check_EOF` (`hts_check_EOF` on a CRAM file).
pub fn check_eof(hf: &mut HFile<'_>, major: u8, minor: u8) -> i32 {
    const TEMPLATE_2_1: [u8; 30] = [
        0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
    ];
    const TEMPLATE_3: [u8; 38] = [
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
        0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
    ];
    let template: &[u8] = if major < 2 || (major == 2 && minor == 0) {
        return 3;
    } else if major == 2 && minor == 1 {
        &TEMPLATE_2_1
    } else {
        &TEMPLATE_3
    };
    let offset = hf.tell();
    if let Err(e) = hf.seek(std::io::SeekFrom::End(-(template.len() as i64))) {
        return if e == crate::log::Errno::SPipe { 2 } else { -1 };
    }
    let mut buf = vec![0u8; template.len()];
    if !hread_exact(hf, &mut buf) {
        return -1;
    }
    if hf.seek(std::io::SeekFrom::Start(offset)).is_err() {
        return -1;
    }
    buf[8] &= 0x0f;
    i32::from(buf == template)
}

impl std::fmt::Debug for ContainerRead {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ContainerRead").finish_non_exhaustive()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_forms_and_short_buffers() {
        let mut err = false;
        let mut cp = 0;
        assert_eq!(itf8_get(&[0x7f], &mut cp, 1, &mut err), 0x7f);
        let mut cp = 0;
        assert_eq!(itf8_get(&[0x81, 0x02], &mut cp, 2, &mut err), 0x102);
        assert_eq!(cp, 2);
        let mut cp = 0;
        assert_eq!(
            itf8_get(&[0xff, 0xff, 0xff, 0xff, 0x0f], &mut cp, 5, &mut err),
            -1
        );
        assert!(!err);
        let mut cp = 0;
        assert_eq!(itf8_get(&[0xe0, 1], &mut cp, 2, &mut err), 0);
        assert!(err);
        assert_eq!(cp, 0);
        let mut err = false;
        let mut cp = 0;
        assert_eq!(ltf8_get(&[0xc1, 2, 3], &mut cp, 3, &mut err), 0x10203);
        let mut cp = 0;
        let v = ltf8_get(&[0xff, 1, 2, 3, 4, 5, 6, 7, 8], &mut cp, 9, &mut err);
        assert_eq!(v, 0x0102_0304_0506_0708);
        assert!(!err);
    }

    #[test]
    fn gzip_of_a_wrong_size_or_footer_is_refused_as_libdeflate_does() {
        use std::io::Write;
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(b"hello hello hello").unwrap();
        let gz = e.finish().unwrap();
        assert_eq!(gzip_decompress(&gz, 17).unwrap(), b"hello hello hello");
        assert_eq!(gzip_decompress(&gz, 100).unwrap().len(), 17);
        assert_eq!(gzip_decompress(&gz, 5), Err(3));
        let mut bad = gz.clone();
        let n = bad.len();
        bad[n - 1] ^= 1;
        assert_eq!(gzip_decompress(&bad, 17), Err(1));
        assert_eq!(gzip_decompress(&gz[..17], 17), Err(1));
    }
}
