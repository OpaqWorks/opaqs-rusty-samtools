//! The .xz container: `stream_decoder.c`, `stream_flags_decoder.c`,
//! `stream_flags_common.c`, `block_decoder.c`, `block_header_decoder.c`, `block_util.c`,
//! `filter_flags_decoder.c`, `filter_decoder.c` (`lzma_properties_decode`),
//! `filter_common.c` (`lzma_validate_chain`, `lzma_raw_coder_memusage`), `index_hash.c`
//! and `vli_decoder.c`.

use super::check::{CheckState, Sha256, check_is_supported, check_size, crc32};
use super::filters::{BcjKind, Coder, Delta, Simple};
use super::lz::LzDecoder;
use super::{
    Action, BCJ_MEMUSAGE, CONCATENATED, DELTA_MEMUSAGE, IGNORE_CHECK, LZMA2_FIXED, MEMUSAGE_BASE,
    Ret, TELL_ANY_CHECK, TELL_NO_CHECK, TELL_UNSUPPORTED_CHECK, VLI_MAX, VLI_UNKNOWN, bufcpy,
};

/// `LZMA_STREAM_HEADER_SIZE`
const HEADER_SIZE: usize = 12;
/// `LZMA_BLOCK_HEADER_SIZE_MAX`
const BLOCK_HEADER_SIZE_MAX: usize = 1024;
/// `UNPADDED_SIZE_MIN`, `UNPADDED_SIZE_MAX` (index.h 24-27)
const UNPADDED_SIZE_MIN: u64 = 5;
const UNPADDED_SIZE_MAX: u64 = VLI_MAX & !3;
/// `LZMA_BACKWARD_SIZE_MAX`
const BACKWARD_SIZE_MAX: u64 = 1 << 34;
/// `LZMA_FILTER_RESERVED_START`
const FILTER_RESERVED_START: u64 = 1 << 62;
/// `LZMA_VLI_BYTES_MAX`
const VLI_BYTES_MAX: usize = 9;
const HEADER_MAGIC: [u8; 6] = [0xFD, 0x37, 0x7A, 0x58, 0x5A, 0x00];
const FOOTER_MAGIC: [u8; 2] = [0x59, 0x5A];

fn rd32le(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

/// `lzma_vli_decode` in single-call mode (`vli_pos == NULL`, vli_decoder.c 14-85): the
/// value, or the C's error.
fn vli_single(inp: &[u8], in_pos: &mut usize, in_size: usize) -> Result<u64, Ret> {
    if *in_pos >= in_size {
        return Err(Ret::DataError);
    }
    let mut v = 0u64;
    let mut n = 0usize;
    loop {
        let byte = inp[*in_pos];
        *in_pos += 1;
        v += u64::from(byte & 0x7F) << (n * 7);
        n += 1;
        if byte & 0x80 == 0 {
            if byte == 0 && n > 1 {
                return Err(Ret::DataError);
            }
            return Ok(v);
        }
        if n == VLI_BYTES_MAX {
            return Err(Ret::DataError);
        }
        if *in_pos >= in_size {
            return Err(Ret::DataError);
        }
    }
}

/// `lzma_vli_decode` in multi-call mode: `Ok` (more input wanted), `StreamEnd` (done) or
/// an error.
fn vli_multi(v: &mut u64, pos: &mut usize, inp: &[u8], in_pos: &mut usize, in_size: usize) -> Ret {
    if *pos == 0 {
        *v = 0;
    }
    if *pos >= VLI_BYTES_MAX || (*v >> (*pos * 7)) != 0 {
        return Ret::ProgError;
    }
    if *in_pos >= in_size {
        return Ret::BufError;
    }
    loop {
        let byte = inp[*in_pos];
        *in_pos += 1;
        *v += u64::from(byte & 0x7F) << (*pos * 7);
        *pos += 1;
        if byte & 0x80 == 0 {
            if byte == 0 && *pos > 1 {
                return Ret::DataError;
            }
            return Ret::StreamEnd;
        }
        if *pos == VLI_BYTES_MAX {
            return Ret::DataError;
        }
        if *in_pos >= in_size {
            return Ret::Ok;
        }
    }
}

/// `lzma_vli_size`
fn vli_size(v: u64) -> u64 {
    let mut n = 0;
    let mut v = v;
    loop {
        v >>= 7;
        n += 1;
        if v == 0 {
            return n;
        }
    }
}

/// A filter of a Block Header as `lzma_properties_decode` gives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Filter {
    Lzma2(u32),
    Delta(usize),
    Bcj(BcjKind, u32),
}

/// `lzma_properties_decode` (filter_decoder.c 189-212) for the decoders the reference
/// build has (LZMA1 IDs are refused earlier, at `LZMA_FILTER_RESERVED_START`).
fn properties_decode(id: u64, props: &[u8]) -> Result<Filter, Ret> {
    match id {
        0x21 => {
            // lzma_lzma2_props_decode (lzma2_decoder.c 304-331)
            if props.len() != 1 || props[0] & 0xC0 != 0 || props[0] > 40 {
                return Err(Ret::OptionsError);
            }
            let d = if props[0] == 40 {
                u32::MAX
            } else {
                (2 | (u32::from(props[0]) & 1)) << (props[0] / 2 + 11)
            };
            Ok(Filter::Lzma2(d))
        }
        0x03 => {
            // lzma_delta_props_decode (delta_decoder.c 70-87)
            if props.len() != 1 {
                return Err(Ret::OptionsError);
            }
            Ok(Filter::Delta(usize::from(props[0]) + 1))
        }
        _ => {
            let kind = BcjKind::of(id).ok_or(Ret::OptionsError)?;
            // lzma_simple_props_decode (simple_coder.c 268-293)
            match props.len() {
                0 => Ok(Filter::Bcj(kind, 0)),
                4 => Ok(Filter::Bcj(kind, rd32le(props))),
                _ => Err(Ret::OptionsError),
            }
        }
    }
}

/// `lzma_filter_flags_decode` (filter_flags_decoder.c 15-45).
fn filter_flags_decode(inp: &[u8], in_pos: &mut usize, in_size: usize) -> Result<Filter, Ret> {
    let id = vli_single(inp, in_pos, in_size)?;
    if id >= FILTER_RESERVED_START {
        return Err(Ret::DataError);
    }
    let props_size = vli_single(inp, in_pos, in_size)?;
    if ((in_size - *in_pos) as u64) < props_size {
        return Err(Ret::DataError);
    }
    let n = props_size as usize;
    let r = properties_decode(id, &inp[*in_pos..*in_pos + n]);
    *in_pos += n;
    r
}

/// The parts of `lzma_block` the decoder uses.
#[derive(Debug, Clone, Copy)]
struct BlockOpts {
    header_size: usize,
    check: u8,
    compressed_size: u64,
    uncompressed_size: u64,
}

/// `lzma_block_unpadded_size` (block_util.c 51-79): 0 where the block is invalid.
fn unpadded_size(b: &BlockOpts) -> u64 {
    if !(8..=BLOCK_HEADER_SIZE_MAX).contains(&b.header_size)
        || b.header_size & 3 != 0
        || !(b.compressed_size <= VLI_MAX || b.compressed_size == VLI_UNKNOWN)
        || b.compressed_size == 0
        || b.check > 15
    {
        return 0;
    }
    if b.compressed_size == VLI_UNKNOWN {
        return VLI_UNKNOWN;
    }
    let u = b.compressed_size + b.header_size as u64 + check_size(b.check) as u64;
    if u > UNPADDED_SIZE_MAX { 0 } else { u }
}

/// `lzma_block_header_decode` (block_header_decoder.c 17-114) of a header of
/// `b.header_size` bytes: fills the sizes and returns the filters.
fn block_header_decode(b: &mut BlockOpts, inp: &[u8]) -> Result<Vec<Filter>, Ret> {
    let in_size = b.header_size - 4;
    if crc32(&inp[..in_size]) != rd32le(&inp[in_size..]) {
        return Err(Ret::DataError);
    }
    if inp[1] & 0x3C != 0 {
        return Err(Ret::OptionsError);
    }
    let mut p = 2usize;
    if inp[1] & 0x40 != 0 {
        b.compressed_size = vli_single(inp, &mut p, in_size)?;
        if unpadded_size(b) == 0 {
            return Err(Ret::DataError);
        }
    } else {
        b.compressed_size = VLI_UNKNOWN;
    }
    b.uncompressed_size = if inp[1] & 0x80 != 0 {
        vli_single(inp, &mut p, in_size)?
    } else {
        VLI_UNKNOWN
    };
    let count = usize::from(inp[1] & 3) + 1;
    let mut filters = Vec::with_capacity(count);
    for _ in 0..count {
        filters.push(filter_flags_decode(inp, &mut p, in_size)?);
    }
    while p < in_size {
        if inp[p] != 0 {
            return Err(Ret::OptionsError);
        }
        p += 1;
    }
    Ok(filters)
}

/// `lzma_raw_decoder_memusage` (filter_common.c 350-393, with `lzma_validate_chain`
/// 250-294): `None` where the C returns `UINT64_MAX` (only LZMA2 may be last, and last).
pub(super) fn chain_memusage(filters: &[Filter]) -> Option<u64> {
    let mut non_last_ok = true;
    let mut last_ok = false;
    let mut total = 0u64;
    for f in filters {
        if !non_last_ok {
            return None;
        }
        let lzma2 = matches!(f, Filter::Lzma2(_));
        non_last_ok = !lzma2;
        last_ok = lzma2;
        total += match *f {
            Filter::Lzma2(d) => LZMA2_FIXED + u64::from(d),
            Filter::Delta(_) => DELTA_MEMUSAGE,
            Filter::Bcj(..) => BCJ_MEMUSAGE,
        };
    }
    if filters.len() > 4 || !last_ok {
        return None;
    }
    Some(total + MEMUSAGE_BASE)
}

/// `lzma_raw_decoder_init` for a valid chain: the coders from the last (LZMA2) out.
/// `Err(Ret::OptionsError)` for a BCJ start offset off its alignment
/// (simple_coder.c 262-266).
fn build_chain(filters: &[Filter]) -> Result<Coder, Ret> {
    for f in filters {
        if let Filter::Bcj(kind, start) = *f {
            let (_, align) = kind.unfiltered_max_alignment();
            if start & (align - 1) != 0 {
                return Err(Ret::OptionsError);
            }
        }
    }
    let mut c: Option<Coder> = None;
    for f in filters.iter().rev() {
        c = Some(match (*f, c.take()) {
            (Filter::Lzma2(d), _) => Coder::Lz(Box::new(LzDecoder::new(d))),
            (Filter::Delta(dist), Some(next)) => Coder::Delta(Box::new(Delta::new(dist, next))),
            (Filter::Bcj(k, s), Some(next)) => Coder::Simple(Box::new(Simple::new(k, s, next))),
            _ => return Err(Ret::ProgError),
        });
    }
    c.ok_or(Ret::ProgError)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BlockSeq {
    Code,
    Padding,
    Check,
}

/// `lzma_block_coder` (block_decoder.c 18-48).
struct BlockDecoder {
    seq: BlockSeq,
    next: Coder,
    opts: BlockOpts,
    compressed_size: u64,
    uncompressed_size: u64,
    compressed_limit: u64,
    uncompressed_limit: u64,
    check_pos: usize,
    check: CheckState,
    raw_check: [u8; 64],
    ignore_check: bool,
}

impl BlockDecoder {
    /// `lzma_block_decoder_init` (block_decoder.c 229-279) after the filters were built.
    fn new(opts: BlockOpts, next: Coder, ignore_check: bool) -> Self {
        Self {
            seq: BlockSeq::Code,
            next,
            opts,
            compressed_size: 0,
            uncompressed_size: 0,
            compressed_limit: if opts.compressed_size == VLI_UNKNOWN {
                (VLI_MAX & !3) - opts.header_size as u64 - check_size(opts.check) as u64
            } else {
                opts.compressed_size
            },
            uncompressed_limit: if opts.uncompressed_size == VLI_UNKNOWN {
                VLI_MAX
            } else {
                opts.uncompressed_size
            },
            check_pos: 0,
            check: CheckState::new(opts.check),
            raw_check: [0; 64],
            ignore_check,
        }
    }

    /// `block_decode` (block_decoder.c 58-188).
    #[allow(clippy::too_many_arguments)]
    fn code(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        if self.seq == BlockSeq::Code {
            let in_start = *in_pos;
            let out_start = *out_pos;
            let in_stop = *in_pos
                + ((in_size - *in_pos) as u64).min(self.compressed_limit - self.compressed_size)
                    as usize;
            let out_stop = *out_pos
                + ((out_size - *out_pos) as u64)
                    .min(self.uncompressed_limit - self.uncompressed_size)
                    as usize;
            let ret = self
                .next
                .code(inp, in_pos, in_stop, out, out_pos, out_stop, action);
            let in_used = *in_pos - in_start;
            let out_used = *out_pos - out_start;
            self.compressed_size += in_used as u64;
            self.uncompressed_size += out_used as u64;
            if ret == Ret::Ok {
                let comp_done = self.compressed_size == self.opts.compressed_size;
                let uncomp_done = self.uncompressed_size == self.opts.uncompressed_size;
                if comp_done && uncomp_done {
                    return Ret::DataError;
                }
                if comp_done && *out_pos < out_size {
                    return Ret::DataError;
                }
                if uncomp_done && *in_pos < in_size {
                    return Ret::DataError;
                }
            }
            if !self.ignore_check && out_used > 0 {
                self.check.update(&out[out_start..*out_pos]);
            }
            if ret != Ret::StreamEnd {
                return ret;
            }
            let valid = |size: u64, reference: u64| reference == VLI_UNKNOWN || reference == size;
            if !valid(self.compressed_size, self.opts.compressed_size)
                || !valid(self.uncompressed_size, self.opts.uncompressed_size)
            {
                return Ret::DataError;
            }
            self.opts.compressed_size = self.compressed_size;
            self.opts.uncompressed_size = self.uncompressed_size;
            self.seq = BlockSeq::Padding;
        }
        if self.seq == BlockSeq::Padding {
            while self.compressed_size & 3 != 0 {
                if *in_pos >= in_size {
                    return Ret::Ok;
                }
                self.compressed_size += 1;
                let b = inp[*in_pos];
                *in_pos += 1;
                if b != 0 {
                    return Ret::DataError;
                }
            }
            if self.opts.check == 0 {
                return Ret::StreamEnd;
            }
            self.seq = BlockSeq::Check;
        }
        let size = check_size(self.opts.check);
        bufcpy(
            inp,
            in_pos,
            in_size,
            &mut self.raw_check,
            &mut self.check_pos,
            size,
        );
        if self.check_pos < size {
            return Ret::Ok;
        }
        if !self.ignore_check
            && check_is_supported(self.opts.check)
            && self.raw_check[..size] != self.check.finish()[..]
        {
            return Ret::DataError;
        }
        Ret::StreamEnd
    }
}

/// `lzma_index_hash_info`
#[derive(Default, Clone)]
struct HashInfo {
    blocks_size: u64,
    uncompressed_size: u64,
    count: u64,
    index_list_size: u64,
    check: Sha256,
}

impl HashInfo {
    /// `hash_append` (index_hash.c 119-138); the sums wrap as the C's `lzma_vli` does.
    fn append(&mut self, unpadded: u64, uncompressed: u64) {
        self.blocks_size = self.blocks_size.wrapping_add((unpadded + 3) & !3);
        self.uncompressed_size = self.uncompressed_size.wrapping_add(uncompressed);
        self.index_list_size = self
            .index_list_size
            .wrapping_add(vli_size(unpadded) + vli_size(uncompressed));
        self.count += 1;
        let mut b = [0u8; 16];
        b[..8].copy_from_slice(&unpadded.to_le_bytes());
        b[8..].copy_from_slice(&uncompressed.to_le_bytes());
        self.check.update(&b);
    }
}

/// `index_size_unpadded` (index.h): indicator + count + records + CRC32.
fn index_size_unpadded(count: u64, list: u64) -> u64 {
    (1 + vli_size(count)).wrapping_add(list).wrapping_add(4)
}

/// `index_size`
fn index_size(count: u64, list: u64) -> u64 {
    index_size_unpadded(count, list).wrapping_add(3) & !3
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum IdxSeq {
    Block,
    Count,
    Unpadded,
    Uncompressed,
    PaddingInit,
    Padding,
    Crc32,
}

/// `lzma_index_hash` (index_hash.c 30-60).
struct IndexHash {
    seq: IdxSeq,
    blocks: HashInfo,
    records: HashInfo,
    remaining: u64,
    unpadded_size: u64,
    uncompressed_size: u64,
    pos: usize,
    crc32: crc32fast::Hasher,
    crc_value: u32,
}

impl IndexHash {
    fn new() -> Self {
        Self {
            seq: IdxSeq::Block,
            blocks: HashInfo::default(),
            records: HashInfo::default(),
            remaining: 0,
            unpadded_size: 0,
            uncompressed_size: 0,
            pos: 0,
            crc32: crc32fast::Hasher::new(),
            crc_value: 0,
        }
    }

    /// `lzma_index_hash_size`
    fn size(&self) -> u64 {
        index_size(self.blocks.count, self.blocks.index_list_size)
    }

    /// `lzma_index_hash_append` (index_hash.c 141-170).
    fn append(&mut self, unpadded: u64, uncompressed: u64) -> Ret {
        if self.seq != IdxSeq::Block
            || !(UNPADDED_SIZE_MIN..=UNPADDED_SIZE_MAX).contains(&unpadded)
            || uncompressed > VLI_MAX
        {
            return Ret::ProgError;
        }
        self.blocks.append(unpadded, uncompressed);
        let b = &self.blocks;
        let stream_size = (2 * HEADER_SIZE as u64)
            .wrapping_add(b.blocks_size)
            .wrapping_add(index_size(b.count, b.index_list_size));
        if b.blocks_size > VLI_MAX
            || b.uncompressed_size > VLI_MAX
            || index_size(b.count, b.index_list_size) > BACKWARD_SIZE_MAX
            || stream_size > VLI_MAX
        {
            return Ret::DataError;
        }
        Ret::Ok
    }

    /// `lzma_index_hash_decode` (index_hash.c 173-341).
    fn decode(&mut self, inp: &[u8], in_pos: &mut usize, in_size: usize) -> Ret {
        if *in_pos >= in_size {
            return Ret::BufError;
        }
        let in_start = *in_pos;
        let mut ret = Ret::Ok;
        'out: while *in_pos < in_size {
            match self.seq {
                IdxSeq::Block => {
                    let b = inp[*in_pos];
                    *in_pos += 1;
                    if b != 0 {
                        return Ret::DataError;
                    }
                    self.seq = IdxSeq::Count;
                }
                IdxSeq::Count => {
                    ret = vli_multi(&mut self.remaining, &mut self.pos, inp, in_pos, in_size);
                    if ret != Ret::StreamEnd {
                        break 'out;
                    }
                    if self.remaining != self.blocks.count {
                        return Ret::DataError;
                    }
                    ret = Ret::Ok;
                    self.pos = 0;
                    self.seq = if self.remaining == 0 {
                        IdxSeq::PaddingInit
                    } else {
                        IdxSeq::Unpadded
                    };
                }
                IdxSeq::Unpadded | IdxSeq::Uncompressed => {
                    let unp = self.seq == IdxSeq::Unpadded;
                    let v = if unp {
                        &mut self.unpadded_size
                    } else {
                        &mut self.uncompressed_size
                    };
                    ret = vli_multi(v, &mut self.pos, inp, in_pos, in_size);
                    if ret != Ret::StreamEnd {
                        break 'out;
                    }
                    ret = Ret::Ok;
                    self.pos = 0;
                    if unp {
                        if !(UNPADDED_SIZE_MIN..=UNPADDED_SIZE_MAX).contains(&self.unpadded_size) {
                            return Ret::DataError;
                        }
                        self.seq = IdxSeq::Uncompressed;
                    } else {
                        self.records
                            .append(self.unpadded_size, self.uncompressed_size);
                        if self.blocks.blocks_size < self.records.blocks_size
                            || self.blocks.uncompressed_size < self.records.uncompressed_size
                            || self.blocks.index_list_size < self.records.index_list_size
                        {
                            return Ret::DataError;
                        }
                        self.remaining -= 1;
                        self.seq = if self.remaining == 0 {
                            IdxSeq::PaddingInit
                        } else {
                            IdxSeq::Unpadded
                        };
                    }
                }
                IdxSeq::PaddingInit | IdxSeq::Padding => {
                    if self.seq == IdxSeq::PaddingInit {
                        self.pos = (4u64.wrapping_sub(index_size_unpadded(
                            self.records.count,
                            self.records.index_list_size,
                        )) & 3) as usize;
                        self.seq = IdxSeq::Padding;
                    }
                    if self.pos > 0 {
                        self.pos -= 1;
                        let b = inp[*in_pos];
                        *in_pos += 1;
                        if b != 0 {
                            return Ret::DataError;
                        }
                        continue;
                    }
                    if self.blocks.blocks_size != self.records.blocks_size
                        || self.blocks.uncompressed_size != self.records.uncompressed_size
                        || self.blocks.index_list_size != self.records.index_list_size
                    {
                        return Ret::DataError;
                    }
                    if self.blocks.check.clone().finish() != self.records.check.clone().finish() {
                        return Ret::DataError;
                    }
                    self.crc32.update(&inp[in_start..*in_pos]);
                    self.crc_value = self.crc32.clone().finalize();
                    self.seq = IdxSeq::Crc32;
                    return self.crc_bytes(inp, in_pos, in_size);
                }
                IdxSeq::Crc32 => return self.crc_bytes(inp, in_pos, in_size),
            }
        }
        // out:
        if *in_pos > in_start {
            self.crc32.update(&inp[in_start..*in_pos]);
        }
        ret
    }

    /// `case SEQ_CRC32` (index_hash.c 318-334).
    fn crc_bytes(&mut self, inp: &[u8], in_pos: &mut usize, in_size: usize) -> Ret {
        loop {
            if *in_pos == in_size {
                return Ret::Ok;
            }
            let b = inp[*in_pos];
            *in_pos += 1;
            if ((self.crc_value >> (self.pos * 8)) & 0xFF) as u8 != b {
                return Ret::DataError;
            }
            self.pos += 1;
            if self.pos >= 4 {
                return Ret::StreamEnd;
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Seq {
    StreamHeader,
    BlockHeader,
    BlockInit,
    BlockRun,
    Index,
    StreamFooter,
    StreamPadding,
}

/// `lzma_stream_coder` (stream_decoder.c 20-80).
pub(super) struct StreamDecoder {
    seq: Seq,
    block: Option<BlockDecoder>,
    block_opts: BlockOpts,
    index_hash: IndexHash,
    check: u8,
    memlimit: u64,
    tell_no_check: bool,
    tell_unsupported_check: bool,
    tell_any_check: bool,
    ignore_check: bool,
    concatenated: bool,
    first_stream: bool,
    pos: usize,
    buffer: Vec<u8>,
}

/// `stream_flags_decode` (stream_flags_decoder.c 15-25): the check ID, `None` for reserved
/// bits.
fn stream_flags(b: &[u8]) -> Option<u8> {
    (b[0] == 0 && b[1] & 0xF0 == 0).then_some(b[1] & 0x0F)
}

impl StreamDecoder {
    /// `lzma_stream_decoder_init` (stream_decoder.c 430-469).
    pub(super) fn new(memlimit: u64, flags: u32) -> Self {
        Self {
            seq: Seq::StreamHeader,
            block: None,
            block_opts: BlockOpts {
                header_size: 0,
                check: 0,
                compressed_size: 0,
                uncompressed_size: 0,
            },
            index_hash: IndexHash::new(),
            check: 0,
            memlimit,
            tell_no_check: flags & TELL_NO_CHECK != 0,
            tell_unsupported_check: flags & TELL_UNSUPPORTED_CHECK != 0,
            tell_any_check: flags & TELL_ANY_CHECK != 0,
            ignore_check: flags & IGNORE_CHECK != 0,
            concatenated: flags & CONCATENATED != 0,
            first_stream: true,
            pos: 0,
            buffer: vec![0; BLOCK_HEADER_SIZE_MAX],
        }
    }

    /// `stream_decode` (stream_decoder.c 96-378).
    #[allow(clippy::too_many_arguments, clippy::too_many_lines)]
    pub(super) fn decode(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        loop {
            match self.seq {
                Seq::StreamHeader => {
                    bufcpy(
                        inp,
                        in_pos,
                        in_size,
                        &mut self.buffer,
                        &mut self.pos,
                        HEADER_SIZE,
                    );
                    if self.pos < HEADER_SIZE {
                        return Ret::Ok;
                    }
                    self.pos = 0;
                    // lzma_stream_header_decode (stream_flags_decoder.c 28-56)
                    let h = &self.buffer[..HEADER_SIZE];
                    let r = if h[..6] != HEADER_MAGIC {
                        Ret::FormatError
                    } else if crc32(&h[6..8]) != rd32le(&h[8..12]) {
                        Ret::DataError
                    } else if let Some(c) = stream_flags(&h[6..8]) {
                        self.check = c;
                        Ret::Ok
                    } else {
                        Ret::OptionsError
                    };
                    if r != Ret::Ok {
                        return if r == Ret::FormatError && !self.first_stream {
                            Ret::DataError
                        } else {
                            r
                        };
                    }
                    self.first_stream = false;
                    self.block_opts.check = self.check;
                    self.seq = Seq::BlockHeader;
                    if self.tell_no_check && self.check == 0 {
                        return Ret::NoCheck;
                    }
                    if self.tell_unsupported_check && !check_is_supported(self.check) {
                        return Ret::UnsupportedCheck;
                    }
                    if self.tell_any_check {
                        return Ret::GetCheck;
                    }
                }
                Seq::BlockHeader => {
                    if *in_pos >= in_size {
                        return Ret::Ok;
                    }
                    if self.pos == 0 {
                        if inp[*in_pos] == 0 {
                            self.seq = Seq::Index;
                            continue;
                        }
                        self.block_opts.header_size = (usize::from(inp[*in_pos]) + 1) * 4;
                    }
                    let hs = self.block_opts.header_size;
                    bufcpy(inp, in_pos, in_size, &mut self.buffer, &mut self.pos, hs);
                    if self.pos < hs {
                        return Ret::Ok;
                    }
                    self.pos = 0;
                    self.seq = Seq::BlockInit;
                }
                Seq::BlockInit => {
                    let hs = self.block_opts.header_size;
                    let filters =
                        match block_header_decode(&mut self.block_opts, &self.buffer[..hs]) {
                            Ok(f) => f,
                            Err(r) => return r,
                        };
                    let ret = match chain_memusage(&filters) {
                        None => Ret::OptionsError,
                        Some(m) if m > self.memlimit => Ret::MemlimitError,
                        Some(_) => {
                            // lzma_block_decoder_init (block_decoder.c 229-279)
                            if unpadded_size(&self.block_opts) == 0
                                || !(self.block_opts.uncompressed_size <= VLI_MAX
                                    || self.block_opts.uncompressed_size == VLI_UNKNOWN)
                            {
                                Ret::ProgError
                            } else {
                                match build_chain(&filters) {
                                    Ok(c) => {
                                        self.block = Some(BlockDecoder::new(
                                            self.block_opts,
                                            c,
                                            self.ignore_check,
                                        ));
                                        Ret::Ok
                                    }
                                    Err(r) => r,
                                }
                            }
                        }
                    };
                    if ret != Ret::Ok {
                        return ret;
                    }
                    self.seq = Seq::BlockRun;
                }
                Seq::BlockRun => {
                    let Some(b) = self.block.as_mut() else {
                        return Ret::ProgError;
                    };
                    let ret = b.code(inp, in_pos, in_size, out, out_pos, out_size, action);
                    if ret != Ret::StreamEnd {
                        return ret;
                    }
                    let (u, c) = (unpadded_size(&b.opts), b.opts.uncompressed_size);
                    self.block = None;
                    let r = self.index_hash.append(u, c);
                    if r != Ret::Ok {
                        return r;
                    }
                    self.seq = Seq::BlockHeader;
                }
                Seq::Index => {
                    if *in_pos >= in_size {
                        return Ret::Ok;
                    }
                    let ret = self.index_hash.decode(inp, in_pos, in_size);
                    if ret != Ret::StreamEnd {
                        return ret;
                    }
                    self.seq = Seq::StreamFooter;
                }
                Seq::StreamFooter => {
                    bufcpy(
                        inp,
                        in_pos,
                        in_size,
                        &mut self.buffer,
                        &mut self.pos,
                        HEADER_SIZE,
                    );
                    if self.pos < HEADER_SIZE {
                        return Ret::Ok;
                    }
                    self.pos = 0;
                    // lzma_stream_footer_decode (stream_flags_decoder.c 59-87)
                    let f = &self.buffer[..HEADER_SIZE];
                    if f[10..12] != FOOTER_MAGIC {
                        return Ret::DataError;
                    }
                    if crc32(&f[4..10]) != rd32le(&f[..4]) {
                        return Ret::DataError;
                    }
                    let Some(fcheck) = stream_flags(&f[8..10]) else {
                        return Ret::OptionsError;
                    };
                    let backward = (u64::from(rd32le(&f[4..8])) + 1) * 4;
                    if self.index_hash.size() != backward {
                        return Ret::DataError;
                    }
                    // lzma_stream_flags_compare (stream_flags_common.c 18-46); the header's
                    // backward size is unknown, so only the checks are compared
                    if self.check != fcheck {
                        return Ret::DataError;
                    }
                    if !self.concatenated {
                        return Ret::StreamEnd;
                    }
                    self.seq = Seq::StreamPadding;
                }
                Seq::StreamPadding => {
                    loop {
                        if *in_pos >= in_size {
                            if action != Action::Finish {
                                return Ret::Ok;
                            }
                            return if self.pos == 0 {
                                Ret::StreamEnd
                            } else {
                                Ret::DataError
                            };
                        }
                        if inp[*in_pos] != 0 {
                            break;
                        }
                        *in_pos += 1;
                        self.pos = (self.pos + 1) & 3;
                    }
                    if self.pos != 0 {
                        *in_pos += 1;
                        return Ret::DataError;
                    }
                    // stream_decoder_reset (stream_decoder.c 82-93)
                    self.index_hash = IndexHash::new();
                    self.seq = Seq::StreamHeader;
                    self.pos = 0;
                }
            }
        }
    }
}
