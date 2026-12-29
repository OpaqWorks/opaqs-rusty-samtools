//! The CRAM data-series codecs, decoders only (cram_codecs.c): NULL, EXTERNAL, HUFFMAN,
//! BYTE_ARRAY_LEN, BYTE_ARRAY_STOP, BETA, SUBEXP and GAMMA. GOLOMB and GOLOMB_RICE have no
//! decoder in htslib 1.25 either ("Unimplemented codec").

use super::io::{Block, EXTERNAL, ITF8_BYTES, TOK3, itf8_get, ltf8_bytes, ltf8_get};
use crate::codecs::utils::find_byte;
use crate::log::Log;

pub const E_NULL: i32 = 0;
pub const E_EXTERNAL: i32 = 1;
pub const E_HUFFMAN: i32 = 3;
pub const E_BYTE_ARRAY_LEN: i32 = 4;
pub const E_BYTE_ARRAY_STOP: i32 = 5;
pub const E_BETA: i32 = 6;
pub const E_SUBEXP: i32 = 7;
pub const E_GAMMA: i32 = 9;

/// How many BYTE_ARRAY_LEN encodings may lie inside each other. A real file has one, its
/// length and its bytes EXTERNAL or HUFFMAN.
const MAX_NESTED: u32 = 4;

/// `enum cram_external_type`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ty {
    Int,
    Long,
    Byte,
    ByteArray,
    ByteArrayBlock,
}

fn encoding_str(e: i32) -> &'static str {
    match e {
        0 => "NULL",
        1 => "EXTERNAL",
        2 => "GOLOMB",
        3 => "HUFFMAN",
        4 => "BYTE_ARRAY_LEN",
        5 => "BYTE_ARRAY_STOP",
        6 => "BETA",
        7 => "SUBEXP",
        8 => "GOLOMB_RICE",
        9 => "GAMMA",
        _ => "?",
    }
}

#[derive(Debug, Clone, Copy)]
pub struct HCode {
    pub symbol: i64,
    pub len: i32,
    pub code: i32,
    pub p: i32,
}

/// A decoder (`cram_codec`).
#[derive(Debug, Clone)]
pub enum Codec {
    External {
        id: i32,
        ty: Ty,
    },
    /// `ncodes == 0`: `cram_huffman_decode_null`.
    HuffmanNull,
    Huffman {
        codes: Vec<HCode>,
        ty: Ty,
    },
    ByteArrayLen {
        len: Box<Codec>,
        val: Box<Codec>,
    },
    ByteArrayStop {
        stop: u8,
        id: i32,
        block: bool,
    },
    Beta {
        offset: i32,
        nbits: i32,
        ty: Ty,
    },
    Subexp {
        offset: i32,
        k: i32,
    },
    Gamma {
        offset: i32,
    },
}

/// Where a decoded value goes (the `char *out` of the C decoders, typed).
pub enum Out<'o> {
    Int(&'o mut i32),
    Long(&'o mut i64),
    /// `None`: C's NULL (consume, write nothing).
    Bytes(Option<&'o mut [u8]>),
    Block(&'o mut Vec<u8>),
}

/// The blocks of a slice and `block_by_id`.
pub struct SliceBlocks {
    pub blocks: Vec<Block>,
    by_id: Vec<Option<usize>>,
}

impl SliceBlocks {
    pub fn new(blocks: Vec<Block>) -> Self {
        let mut by_id = vec![None; 512];
        for (i, b) in blocks.iter().enumerate() {
            if b.content_type != EXTERNAL {
                continue;
            }
            let mut v = b.content_id as u32;
            if v >= 256 {
                v = 256 + v % 251;
            }
            by_id[v as usize] = Some(i);
        }
        Self { blocks, by_id }
    }

    /// `cram_get_block_by_id`.
    pub fn by_id(&self, id: i32) -> Option<usize> {
        let v = id as u32;
        if v < 256 {
            return self.by_id[v as usize];
        }
        let h = (256 + v % 251) as usize;
        if let Some(i) = self.by_id[h]
            && self.blocks[i].content_id == id
        {
            return Some(i);
        }
        self.blocks
            .iter()
            .position(|b| b.content_type == EXTERNAL && b.content_id == id)
    }
}

/// A read past the bytes a block really holds: C reads outside its buffer here (a block
/// left compressed is read as if it were not). Refused (ledger D4).
fn past_block(log: &mut Log<'_>, what: &str) -> i32 {
    log.error(
        what,
        "CRAM block read past the data it holds (htslib 1.25 reads outside the buffer here); \
         refused",
    );
    -1
}

impl Codec {
    /// `cram_decoder_init(hdr, codec, data, size, option, version, vv)`.
    pub fn init(encoding: i32, data: &[u8], ty: Ty, major: u8, log: &mut Log<'_>) -> Option<Self> {
        Self::init_at(encoding, data, ty, major, 0, log)
    }

    /// [`Codec::init`] inside `depth` BYTE_ARRAY_LEN encodings. C has no limit: a header of
    /// a few kilobytes that nests them all the way down overflows its stack. From
    /// [`MAX_NESTED`] on another one is an encoding the reader does not know.
    fn init_at(
        encoding: i32,
        data: &[u8],
        ty: Ty,
        major: u8,
        depth: u32,
        log: &mut Log<'_>,
    ) -> Option<Self> {
        match encoding {
            E_EXTERNAL => external_init(data, ty, log),
            E_HUFFMAN => huffman_init(data, ty, log),
            E_BYTE_ARRAY_LEN if depth < MAX_NESTED => {
                byte_array_len_init(data, ty, major, depth + 1, log)
            }
            E_BYTE_ARRAY_STOP => byte_array_stop_init(data, ty, major, log),
            E_BETA => beta_init(data, ty, log),
            E_SUBEXP => subexp_init(data, ty, log),
            E_GAMMA => gamma_init(data, ty, log),
            _ => {
                log.error(
                    "cram_decoder_init",
                    format!("Unimplemented codec of type {}", encoding_str(encoding)),
                );
                None
            }
        }
    }

    /// `c->codec`.
    pub fn encoding(&self) -> i32 {
        match self {
            Codec::External { .. } => E_EXTERNAL,
            Codec::HuffmanNull | Codec::Huffman { .. } => E_HUFFMAN,
            Codec::ByteArrayLen { .. } => E_BYTE_ARRAY_LEN,
            Codec::ByteArrayStop { .. } => E_BYTE_ARRAY_STOP,
            Codec::Beta { .. } => E_BETA,
            Codec::Subexp { .. } => E_SUBEXP,
            Codec::Gamma { .. } => E_GAMMA,
        }
    }

    /// `cram_codec_to_id(c, &id2)`: (bnum1, bnum2); -1 the CORE block, -2 none.
    pub fn to_id(&self) -> (i32, i32) {
        match self {
            Codec::Huffman { codes, .. } if codes.len() == 1 => (-2, -2),
            Codec::HuffmanNull
            | Codec::Huffman { .. }
            | Codec::Beta { .. }
            | Codec::Subexp { .. }
            | Codec::Gamma { .. } => (-1, -2),
            Codec::External { id, .. } | Codec::ByteArrayStop { id, .. } => (*id, -2),
            Codec::ByteArrayLen { len, val } => (len.to_id().0, val.to_id().0),
        }
    }

    /// `c->decode(slice, c, in = s->block[0], out, &out_size)`: 0, or -1 on failure.
    pub fn decode(
        &self,
        sb: &mut SliceBlocks,
        out: Out<'_>,
        out_size: &mut i32,
        log: &mut Log<'_>,
    ) -> i32 {
        match self {
            Codec::External { id, ty } => external_decode(sb, *id, *ty, out, out_size, log),
            Codec::HuffmanNull => -1,
            Codec::Huffman { codes, ty } => huffman_decode(sb, codes, *ty, out, *out_size, log),
            Codec::ByteArrayLen { len, val } => {
                let mut l: i32 = 0;
                let mut one = 1;
                let r = len.decode(sb, Out::Int(&mut l), &mut one, log);
                let val_is_block = matches!(
                    **val,
                    Codec::External {
                        ty: Ty::ByteArrayBlock,
                        ..
                    }
                );
                if l < 0 || (l > *out_size && !val_is_block) {
                    let _ = log
                        .err()
                        .write_all(b"Error: overflow in cram_byte_array_len_decode.\n");
                    return -1;
                }
                if r != 0 {
                    return -1;
                }
                let r = val.decode(sb, out, &mut l, log);
                *out_size = l;
                r
            }
            Codec::ByteArrayStop { stop, id, block } => {
                stop_decode(sb, *stop, *id, *block, out, out_size, log)
            }
            Codec::Beta { offset, nbits, ty } => beta_decode(
                &mut sb.blocks[0],
                (*offset, *nbits),
                *ty,
                out,
                *out_size,
                log,
            ),
            Codec::Subexp { offset, k } => {
                let Out::Int(o) = out else { return -1 };
                subexp_decode(&mut sb.blocks[0], *offset, *k, o, *out_size)
            }
            Codec::Gamma { offset } => {
                let Out::Int(o) = out else { return -1 };
                gamma_decode(&mut sb.blocks[0], *offset, o, *out_size)
            }
        }
    }
}

fn external_init(data: &[u8], ty: Ty, log: &mut Log<'_>) -> Option<Codec> {
    let malformed = |log: &mut Log<'_>| {
        log.error(
            "cram_external_decode_init",
            "Malformed external header stream",
        );
        None
    };
    if data.is_empty() {
        return malformed(log);
    }
    let mut cp = 0;
    let mut err = false;
    let id = itf8_get(data, &mut cp, data.len(), &mut err);
    if cp != data.len() {
        return malformed(log);
    }
    Some(Codec::External { id, ty })
}

fn external_decode(
    sb: &mut SliceBlocks,
    id: i32,
    ty: Ty,
    out: Out<'_>,
    out_size: &mut i32,
    log: &mut Log<'_>,
) -> i32 {
    let Some(bi) = sb.by_id(id) else {
        return if *out_size != 0 { -1 } else { 0 };
    };
    let b = &mut sb.blocks[bi];
    let endp = b.uncomp_size.max(0) as usize;
    match ty {
        Ty::Int | Ty::Long => {
            if varint_reads_past(b, endp, ty == Ty::Long) {
                return past_block(log, "cram_external_decode_int");
            }
            let mut err = false;
            let mut cp = b.idx;
            match (ty, out) {
                (Ty::Int, Out::Int(o)) => *o = itf8_get(&b.data, &mut cp, endp, &mut err),
                (Ty::Long, Out::Long(o)) => *o = ltf8_get(&b.data, &mut cp, endp, &mut err),
                (Ty::Int, Out::Long(o)) => {
                    *o = i64::from(itf8_get(&b.data, &mut cp, endp, &mut err));
                }
                _ => return -1,
            }
            b.idx = cp;
            *out_size = 1;
            if err { -1 } else { 0 }
        }
        Ty::Byte | Ty::ByteArray | Ty::ByteArrayBlock => {
            let size = *out_size;
            if size < 0 {
                return past_block(log, "cram_extract_block");
            }
            let from = b.idx;
            b.idx += size as usize;
            if b.idx > endp {
                return -1;
            }
            let Some(src) = b.data.get(from..b.idx) else {
                return past_block(log, "cram_extract_block");
            };
            match out {
                Out::Bytes(Some(o)) => match o.get_mut(..src.len()) {
                    Some(d) => d.copy_from_slice(src),
                    None => return past_block(log, "cram_external_decode_char"),
                },
                Out::Bytes(None) => {}
                Out::Block(v) => {
                    if !crate::room::grow(v, src.len()) {
                        return -1;
                    }
                    v.extend_from_slice(src);
                }
                _ => return -1,
            }
            0
        }
    }
}

/// Whether `safe_itf8_get` / `safe_ltf8_get` at the block's cursor, with the end C gives
/// it (`data + uncomp_size`), would read past the bytes the block holds (a block C left
/// compressed holds fewer).
fn varint_reads_past(b: &Block, endp: usize, long: bool) -> bool {
    let (real, p) = (b.data.len(), b.idx);
    if endp <= real || p >= endp {
        return false;
    }
    if p >= real {
        return true;
    }
    let need = if long {
        ltf8_bytes(b.data[p])
    } else {
        ITF8_BYTES[usize::from(b.data[p] >> 4)]
    };
    p + need > real && endp - p >= need
}

/// `cram_not_enough_bits(blk, nbits)`.
fn not_enough_bits(b: &Block, nbits: u64) -> bool {
    let u = i64::from(b.uncomp_size) as u64;
    let byte = b.byte as u64;
    (byte >= u && nbits > 0)
        || (u.wrapping_sub(byte) <= (i32::MAX as u64) / 8 + 1
            && u.wrapping_sub(byte)
                .wrapping_mul(8)
                .wrapping_add(b.bit as u64)
                .wrapping_sub(7)
                < nbits)
}

/// `GET_BIT_MSB`. A byte outside the block reads as 0: callers check the length first,
/// as C's do, so it is not reached on a block holding its bytes.
fn get_bit(b: &mut Block) -> u32 {
    let v = b.data.get(b.byte).map_or(0, |&x| u32::from(x >> b.bit) & 1);
    b.bit -= 1;
    if b.bit < 0 {
        b.byte += 1;
    }
    b.bit &= 7;
    v
}

fn get_bits(b: &mut Block, nbits: i32) -> u64 {
    let mut v: u64 = 0;
    for _ in 0..nbits {
        v = (v << 1) | u64::from(get_bit(b));
    }
    v
}

/// `get_one_bits_MSB` (`ones`) / `get_zero_bits_MSB`.
fn get_run(b: &mut Block, ones: bool) -> i32 {
    let u = b.uncomp_size.max(0) as usize;
    if b.byte >= u {
        return -1;
    }
    let mut n = 0;
    loop {
        let x = b.data.get(b.byte).map_or(0, |&x| x >> b.bit);
        b.bit -= 1;
        if b.bit == -1 {
            b.bit = 7;
            b.byte += 1;
            if b.byte == u && ((x & 1 == 1) == ones) {
                return -1;
            }
        }
        n += 1;
        if (x & 1 == 1) != ones {
            break;
        }
    }
    n - 1
}

fn huffman_init(data: &[u8], ty: Ty, log: &mut Log<'_>) -> Option<Codec> {
    let ctx = "cram_huffman_decode_init";
    if ty == Ty::ByteArrayBlock {
        log.error(ctx, "BYTE_ARRAYs not supported by this codec");
        return None;
    }
    let end = data.len();
    let mut cp = 0;
    let mut err = false;
    let ncodes = itf8_get(data, &mut cp, end, &mut err);
    if ncodes < 0 {
        log.error(ctx, "Invalid number of symbols in huffman stream");
        return None;
    }
    if ncodes >= 1_000_000 {
        return None;
    }
    let malformed = |log: &mut Log<'_>| {
        log.error(ctx, "Malformed huffman header stream");
        None
    };
    // each symbol takes a byte at least: no more codes than bytes are kept (ledger D15)
    let n = ncodes as usize;
    let mut codes: Vec<HCode> = Vec::with_capacity(n.min(end));
    match ty {
        Ty::Long => {
            for _ in 0..n {
                let s = ltf8_get(data, &mut cp, end, &mut err);
                if err {
                    break;
                }
                codes.push(HCode {
                    symbol: s,
                    len: 0,
                    code: 0,
                    p: 0,
                });
            }
        }
        Ty::Int | Ty::Byte => {
            for _ in 0..n {
                let s = itf8_get(data, &mut cp, end, &mut err);
                if err {
                    break;
                }
                codes.push(HCode {
                    symbol: i64::from(s),
                    len: 0,
                    code: 0,
                    p: 0,
                });
            }
        }
        _ => return malformed(log),
    }
    if err {
        return malformed(log);
    }
    if itf8_get(data, &mut cp, end, &mut err) != ncodes {
        return malformed(log);
    }
    if ncodes == 0 {
        return Some(Codec::HuffmanNull);
    }
    let mut max_len = 0;
    for c in &mut codes {
        c.len = itf8_get(data, &mut cp, end, &mut err);
        if err {
            break;
        }
        if c.len < 0 {
            log.error(ctx, format!("Huffman code length ({}) is negative", c.len));
            return malformed(log);
        }
        max_len = max_len.max(c.len);
    }
    if err || cp != end || max_len >= ncodes {
        return malformed(log);
    }
    if max_len > 31 {
        log.error(
            ctx,
            format!("Huffman code length ({max_len}) is greater than maximum supported (31)"),
        );
        return malformed(log);
    }
    codes.sort_by(|a, b| a.len.cmp(&b.len).then(a.symbol.cmp(&b.symbol)));
    let (mut val, mut last_len, mut max_val): (i64, i32, i64) = (-1, 0, 0);
    for c in &mut codes {
        val += 1;
        if val > max_val {
            return malformed(log);
        }
        if c.len > last_len {
            val <<= c.len - last_len;
            last_len = c.len;
            max_val = (1i64 << c.len) - 1;
        }
        c.code = val as i32;
    }
    let (mut j, mut last_len) = (0, 0);
    for (i, c) in codes.iter_mut().enumerate() {
        if c.len > last_len {
            j = c.code - i as i32;
            last_len = c.len;
        }
        c.p = j;
    }
    Some(Codec::Huffman { codes, ty })
}

fn huffman_decode(
    sb: &mut SliceBlocks,
    codes: &[HCode],
    ty: Ty,
    out: Out<'_>,
    n: i32,
    log: &mut Log<'_>,
) -> i32 {
    let blk = &mut sb.blocks[0];
    let ncodes = codes.len() as i32;
    let mut out = out;
    for i in 0..n.max(0) as usize {
        let sym = if codes[0].len == 0 {
            codes[0].symbol
        } else {
            let (mut idx, mut val, mut len, mut last_len) = (0usize, 0i32, 0i32, 0i32);
            loop {
                let dlen = codes[idx].len - last_len;
                if not_enough_bits(blk, i64::from(dlen) as u64) {
                    return -1;
                }
                len += dlen;
                last_len = len;
                for _ in 0..dlen {
                    val = (val << 1) | get_bit(blk) as i32;
                }
                let k = val.wrapping_sub(codes[idx].p);
                if k >= ncodes || k < 0 {
                    return -1;
                }
                idx = k as usize;
                if codes[idx].code == val && codes[idx].len == len {
                    break codes[idx].symbol;
                }
            }
        };
        match (&mut out, ty) {
            (Out::Bytes(None), _) if codes[0].len == 0 => return 0,
            (Out::Bytes(o), Ty::Byte | Ty::ByteArray) => {
                if let Some(o) = o {
                    match o.get_mut(i) {
                        Some(d) => *d = sym as u8,
                        None => return past_block(log, "cram_huffman_decode_char"),
                    }
                }
            }
            (Out::Int(o), Ty::Int) if i == 0 => **o = sym as i32,
            (Out::Long(o), Ty::Long) if i == 0 => **o = sym,
            _ => return past_block(log, "cram_huffman_decode"),
        }
    }
    0
}

fn byte_array_len_init(
    data: &[u8],
    ty: Ty,
    major: u8,
    depth: u32,
    log: &mut Log<'_>,
) -> Option<Codec> {
    let ctx = "cram_byte_array_len_decode_init";
    let end = data.len();
    let mut cp = 0;
    let mut err = false;
    let malformed = |log: &mut Log<'_>| {
        log.error(ctx, "Malformed byte_array_len header stream");
        None
    };
    let mut sub = |cp: &mut usize, ty: Ty, log: &mut Log<'_>| -> Result<Codec, bool> {
        let enc = itf8_get(data, cp, end, &mut err);
        let size = itf8_get(data, cp, end, &mut err);
        if size < 0 || end - *cp < size as usize {
            return Err(true);
        }
        let part = &data[*cp..*cp + size as usize];
        let c = Codec::init_at(enc, part, ty, major, depth, log).ok_or(false)?;
        *cp += size as usize;
        Ok(c)
    };
    let len = match sub(&mut cp, Ty::Int, log) {
        Ok(c) => c,
        Err(true) => return malformed(log),
        Err(false) => return None,
    };
    let val = match sub(&mut cp, ty, log) {
        Ok(c) => c,
        Err(true) => return malformed(log),
        Err(false) => return None,
    };
    if cp != end {
        return malformed(log);
    }
    Some(Codec::ByteArrayLen {
        len: Box::new(len),
        val: Box::new(val),
    })
}

fn byte_array_stop_init(data: &[u8], ty: Ty, major: u8, log: &mut Log<'_>) -> Option<Codec> {
    let ctx = "cram_byte_array_stop_decode_init";
    let malformed = |log: &mut Log<'_>| {
        log.error(ctx, "Malformed byte_array_stop header stream");
        None
    };
    if data.len() < if major == 1 { 5 } else { 2 } {
        return malformed(log);
    }
    let block = match ty {
        Ty::ByteArrayBlock => true,
        Ty::ByteArray => false,
        _ => {
            log.error(ctx, "The byte_array_stop codec only supports BYTE_ARRAYs");
            return None;
        }
    };
    let stop = data[0];
    let mut cp = 1;
    let mut err = false;
    let id = itf8_get(data, &mut cp, data.len(), &mut err);
    if cp != data.len() || err {
        return malformed(log);
    }
    Some(Codec::ByteArrayStop { stop, id, block })
}

fn stop_decode(
    sb: &mut SliceBlocks,
    stop: u8,
    id: i32,
    block: bool,
    out: Out<'_>,
    out_size: &mut i32,
    log: &mut Log<'_>,
) -> i32 {
    let Some(bi) = sb.by_id(id) else {
        return if *out_size != 0 { -1 } else { 0 };
    };
    let b = &mut sb.blocks[bi];
    let u = b.uncomp_size.max(0) as usize;
    if b.idx >= u {
        return -1;
    }
    if u > b.data.len() {
        return past_block(log, "cram_byte_array_stop_decode");
    }
    let start = b.idx;
    if block {
        let stop = if b.orig_method == TOK3 { 0 } else { stop };
        let Out::Block(o) = out else { return -1 };
        let cp = find_byte(&b.data[start..u], stop).map_or(u, |n| start + n);
        if !crate::room::grow(o, cp - start) {
            return -1;
        }
        o.extend_from_slice(&b.data[start..cp]);
        *out_size = (cp - start) as i32;
        b.idx = cp + 1;
        return 0;
    }
    let cp = match out {
        Out::Bytes(Some(o)) => {
            let text = &b.data[start..u];
            let text = &text[..text.len().min((*out_size).max(0) as usize)];
            let text = &text[..find_byte(text, stop).unwrap_or(text.len())];
            match o.get_mut(..text.len()) {
                Some(d) => d.copy_from_slice(text),
                None => return past_block(log, "cram_byte_array_stop_decode_char"),
            }
            start + text.len()
        }
        Out::Bytes(None) => find_byte(&b.data[start..u], stop).map_or(u, |n| start + n),
        _ => return -1,
    };
    if cp >= u || b.data[cp] != stop {
        return -1;
    }
    *out_size = (cp - start) as i32;
    b.idx = cp + 1;
    0
}

fn beta_init(data: &[u8], ty: Ty, log: &mut Log<'_>) -> Option<Codec> {
    let ctx = "cram_beta_decode_init";
    if ty == Ty::ByteArrayBlock {
        log.error(ctx, "BYTE_ARRAYs not supported by this codec");
        return None;
    }
    let mut cp = 0;
    let mut err = false;
    let offset = itf8_get(data, &mut cp, data.len(), &mut err);
    let mut nbits = -1;
    if cp < data.len() {
        nbits = itf8_get(data, &mut cp, data.len(), &mut err);
    }
    if cp != data.len() || !(0..=32).contains(&nbits) {
        log.error(ctx, "Malformed beta header stream");
        return None;
    }
    Some(Codec::Beta { offset, nbits, ty })
}

fn beta_decode(
    blk: &mut Block,
    (offset, nbits): (i32, i32),
    ty: Ty,
    out: Out<'_>,
    n: i32,
    log: &mut Log<'_>,
) -> i32 {
    let n = n as u32;
    if nbits != 0 && not_enough_bits(blk, nbits as u64 * u64::from(n)) {
        return -1;
    }
    let next = |blk: &mut Block| {
        if nbits != 0 {
            (get_bits(blk, nbits) as i64).wrapping_sub(i64::from(offset))
        } else {
            -i64::from(offset)
        }
    };
    match (out, ty) {
        (Out::Int(o), Ty::Int) if n <= 1 => {
            if n == 1 {
                *o = next(blk) as i32;
            }
        }
        (Out::Long(o), Ty::Long) if n <= 1 => {
            if n == 1 {
                *o = next(blk);
            }
        }
        (Out::Bytes(Some(o)), Ty::Byte | Ty::ByteArray) => {
            if o.len() < n as usize {
                return past_block(log, "cram_beta_decode_char");
            }
            for d in o.iter_mut().take(n as usize) {
                *d = next(blk) as u8;
            }
        }
        (Out::Bytes(None), Ty::Byte | Ty::ByteArray) => {
            if nbits != 0 {
                for _ in 0..n {
                    get_bits(blk, nbits);
                }
            }
        }
        _ => return past_block(log, "cram_beta_decode"),
    }
    0
}

fn subexp_init(data: &[u8], ty: Ty, log: &mut Log<'_>) -> Option<Codec> {
    let ctx = "cram_subexp_decode_init";
    if ty != Ty::Int {
        log.error(ctx, "This codec only supports INT encodings");
        return None;
    }
    let mut cp = 0;
    let mut err = false;
    let offset = itf8_get(data, &mut cp, data.len(), &mut err);
    let k = itf8_get(data, &mut cp, data.len(), &mut err);
    if cp != data.len() || !(0..=31).contains(&k) {
        log.error(ctx, "Malformed subexp header stream");
        return None;
    }
    Some(Codec::Subexp { offset, k })
}

fn subexp_decode(blk: &mut Block, offset: i32, k: i32, o: &mut i32, n: i32) -> i32 {
    for count in 0..n.max(0) {
        let u = get_run(blk, true);
        if u < 0 || not_enough_bits(blk, if u > 0 { (u + k - 1) as u64 } else { k as u64 }) {
            return -1;
        }
        let mut val: i32 = 0;
        if u != 0 {
            if u > 31 - k {
                return -1;
            }
            for _ in 0..u + k - 1 {
                val = (val << 1) | get_bit(blk) as i32;
            }
            val = val.wrapping_add(1 << (u + k - 1));
        } else {
            for _ in 0..k {
                val = (val << 1) | get_bit(blk) as i32;
            }
        }
        if count == 0 {
            *o = val.wrapping_sub(offset);
        }
    }
    0
}

fn gamma_init(data: &[u8], ty: Ty, log: &mut Log<'_>) -> Option<Codec> {
    let ctx = "cram_gamma_decode_init";
    if ty != Ty::Int {
        log.error(ctx, "This codec only supports INT encodings");
        return None;
    }
    let mut cp = 0;
    let mut err = false;
    let offset = if data.is_empty() {
        None
    } else {
        Some(itf8_get(data, &mut cp, data.len(), &mut err))
    };
    match offset {
        Some(offset) if cp == data.len() => Some(Codec::Gamma { offset }),
        _ => {
            log.error(ctx, "Malformed gamma header stream");
            None
        }
    }
}

fn gamma_decode(blk: &mut Block, offset: i32, o: &mut i32, n: i32) -> i32 {
    for i in 0..n.max(0) {
        let mut nz = get_run(blk, false);
        if not_enough_bits(blk, i64::from(nz) as u64) {
            return -1;
        }
        let mut val: i32 = 1;
        while nz > 0 {
            val = (val << 1) | get_bit(blk) as i32;
            nz -= 1;
        }
        if i == 0 {
            *o = val.wrapping_sub(offset);
        }
    }
    0
}

impl std::fmt::Debug for Out<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Out").finish_non_exhaustive()
    }
}

impl std::fmt::Debug for SliceBlocks {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SliceBlocks").finish_non_exhaustive()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn core(bytes: &[u8]) -> SliceBlocks {
        SliceBlocks::new(vec![Block {
            content_type: super::super::io::CORE,
            uncomp_size: bytes.len() as i32,
            data: bytes.to_vec(),
            bit: 7,
            ..Block::default()
        }])
    }

    #[test]
    fn canonical_huffman_decodes_msb_first() {
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        // symbols 10 (len 1), 20 (len 2), 30 (len 2): codes 0, 10, 11
        let data = [3, 10, 20, 30, 3, 1, 2, 2];
        let c = Codec::init(E_HUFFMAN, &data, Ty::Int, 3, &mut log).unwrap();
        let mut sb = core(&[0b0101_1000]);
        let mut v = 0;
        let mut one = 1;
        let mut got = Vec::new();
        for _ in 0..3 {
            assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), 0);
            got.push(v);
        }
        assert_eq!(got, [10, 20, 30]);
    }

    #[test]
    fn beta_reads_bits_and_runs_out() {
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let c = Codec::init(E_BETA, &[0, 4], Ty::Int, 3, &mut log).unwrap();
        let mut sb = core(&[0xa5]);
        let mut v = 0;
        let mut one = 1;
        assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), 0);
        assert_eq!(v, 0xa);
        assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), 0);
        assert_eq!(v, 0x5);
        assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), -1);
    }

    /// `cram_beta_decode_int` returns the bits minus the offset (cram_codecs.c:629); htslib's
    /// own writer always stores offset 0 (cram_encode.c:2177), so only this test sees it.
    #[test]
    fn beta_subtracts_its_offset() {
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let c = Codec::init(E_BETA, &[5, 4], Ty::Int, 3, &mut log).unwrap();
        let mut sb = core(&[0xa5]);
        let mut v = 0;
        let mut one = 1;
        assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), 0);
        assert_eq!(v, 5);
        assert_eq!(c.decode(&mut sb, Out::Int(&mut v), &mut one, &mut log), 0);
        assert_eq!(v, 0);
    }
}
