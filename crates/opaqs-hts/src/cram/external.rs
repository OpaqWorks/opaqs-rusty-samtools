//! The parts of cram_external.c (and the `describe` / `cram_codec_to_id` functions of
//! cram_codecs.c) that `samtools cram-size` uses: the walk over the codecs of a compression
//! header (`cram_codec_iter_init` / `cram_codec_iter_next`), `cram_describe_encodings`, the
//! content-id to data-series map (`cram_update_cid2ds_map`, `cram_cid2ds_query`) and
//! `cram_expand_method`.

use super::codecs::Codec;
use super::decode::{self, CompHdr};
use std::collections::HashMap;
use std::fmt::Write as _;

/// The data series the decoder keeps, in `enum cram_DS_ID` order (the order
/// `cram_codec_iter_next` visits `hdr->codecs[]`), with their keys (`cram_ds_to_key`).
pub(super) const DS_KEYS: [(usize, [u8; 2]); 30] = [
    (decode::RN, *b"RN"),
    (decode::QS, *b"QS"),
    (decode::IN, *b"IN"),
    (decode::SC, *b"SC"),
    (decode::BF, *b"BF"),
    (decode::CF, *b"CF"),
    (decode::AP, *b"AP"),
    (decode::RG, *b"RG"),
    (decode::MQ, *b"MQ"),
    (decode::NS, *b"NS"),
    (decode::MF, *b"MF"),
    (decode::TS, *b"TS"),
    (decode::NP, *b"NP"),
    (decode::NF, *b"NF"),
    (decode::RL, *b"RL"),
    (decode::FN, *b"FN"),
    (decode::FC, *b"FC"),
    (decode::FP, *b"FP"),
    (decode::DL, *b"DL"),
    (decode::BA, *b"BA"),
    (decode::BS, *b"BS"),
    (decode::TL, *b"TL"),
    (decode::RI, *b"RI"),
    (decode::RS, *b"RS"),
    (decode::PD, *b"PD"),
    (decode::HC, *b"HC"),
    (decode::BB, *b"BB"),
    (decode::QQ, *b"QQ"),
    (decode::TN, *b"TN"),
    (decode::TC, *b"TC"),
];

/// Every codec of a compression header with its key, as `cram_codec_iter_next` gives them:
/// the data series first (`256 * c0 + c1`), then the tag codecs bucket by bucket
/// (`CRAM_MAP`), each bucket newest first, keyed by the tag key as read.
pub fn codecs(h: &CompHdr) -> Vec<(i32, &Codec)> {
    let mut v = Vec::new();
    for (ds, k) in DS_KEYS {
        if let Some(Some(c)) = h.codecs.get(ds) {
            v.push((256 * i32::from(k[0]) + i32::from(k[1]), c));
        }
    }
    for bucket in &h.tag_map {
        for (key, c) in bucket.iter().rev() {
            v.push((*key, c));
        }
    }
    v
}

impl Codec {
    /// `cram_codec_describe(c, ks)`: the codec's `describe`, or `?` for one without (the
    /// HUFFMAN decoder of no code). `BYTE_ARRAY_LEN` has no closing parenthesis in C.
    pub fn describe(&self, ks: &mut Vec<u8>) {
        let s = match self {
            Codec::External { id, .. } => format!("EXTERNAL(id={id})"),
            Codec::HuffmanNull => "?".to_string(),
            Codec::Huffman { codes, .. } => {
                let mut s = String::from("HUFFMAN(codes={");
                for (n, c) in codes.iter().enumerate() {
                    let _ = write!(s, "{}{}", if n > 0 { "," } else { "" }, c.symbol);
                }
                s.push_str("},lengths={");
                for (n, c) in codes.iter().enumerate() {
                    let _ = write!(s, "{}{}", if n > 0 { "," } else { "" }, c.len);
                }
                s.push_str("})");
                s
            }
            Codec::ByteArrayLen { len, val } => {
                ks.extend_from_slice(b"BYTE_ARRAY_LEN(len_codec={");
                len.describe(ks);
                ks.extend_from_slice(b"},val_codec={");
                val.describe(ks);
                ks.push(b'}');
                return;
            }
            Codec::ByteArrayStop { stop, id, .. } => {
                format!("BYTE_ARRAY_STOP(stop={stop},id={id})")
            }
            Codec::Beta { offset, nbits, .. } => format!("BETA(offset={offset}, nbits={nbits})"),
            Codec::Subexp { offset, k } => format!("SUBEXP(offset={offset},k={k})"),
            Codec::Gamma { offset } => format!("GAMMA(offset={offset})"),
        };
        ks.extend_from_slice(s.as_bytes());
    }
}

/// Why a decoded codec cannot be written back.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StoreErr {
    /// `cram_codec_decoder2encoder` gives -1 (NULL, SUBEXP, GAMMA, a HUFFMAN of no code).
    NoEncoder,
    /// The encoder's `store` gives -1 (a HUFFMAN of byte arrays).
    Store,
}

impl Codec {
    /// Whether `cram_codec_decoder2encoder` converts the codec (and its sub-codecs).
    pub fn has_encoder(&self) -> bool {
        match self {
            Codec::External { .. }
            | Codec::Huffman { .. }
            | Codec::Beta { .. }
            | Codec::ByteArrayStop { .. } => true,
            Codec::ByteArrayLen { len, val } => len.has_encoder() && val.has_encoder(),
            Codec::HuffmanNull | Codec::Subexp { .. } | Codec::Gamma { .. } => false,
        }
    }

    /// `c->store(c, b, prefix, version)` after `cram_codec_decoder2encoder` (CRAM 2 and 3:
    /// ITF-8 numbers): the codec id, the length of its parameters and the parameters. The
    /// prefix is written first, also when the store then fails, as in C.
    pub fn store_decoded(&self, out: &mut Vec<u8>, prefix: Option<&[u8]>) -> Result<(), StoreErr> {
        use super::codecs::{E_BETA, E_BYTE_ARRAY_LEN, E_BYTE_ARRAY_STOP, E_EXTERNAL, E_HUFFMAN};
        use super::enc::{itf8_put, itf8_size, ltf8_put};
        if let Some(p) = prefix {
            out.extend_from_slice(p);
        }
        let mut params = Vec::new();
        let id = match self {
            Codec::External { id, .. } => {
                itf8_put(&mut params, *id);
                E_EXTERNAL
            }
            Codec::Huffman { codes, ty } => {
                itf8_put(&mut params, codes.len() as i32);
                match ty {
                    super::codecs::Ty::Long => {
                        for c in codes {
                            ltf8_put(&mut params, c.symbol);
                        }
                    }
                    super::codecs::Ty::Int | super::codecs::Ty::Byte => {
                        for c in codes {
                            itf8_put(&mut params, c.symbol as i32);
                        }
                    }
                    _ => return Err(StoreErr::Store),
                }
                itf8_put(&mut params, codes.len() as i32);
                for c in codes {
                    itf8_put(&mut params, c.len);
                }
                E_HUFFMAN
            }
            Codec::Beta { offset, nbits, .. } => {
                // the length is the sum of the sizes, then the two numbers
                let n = itf8_size(i64::from(*offset)) + itf8_size(i64::from(*nbits));
                itf8_put(out, E_BETA);
                itf8_put(out, n);
                itf8_put(out, *offset);
                itf8_put(out, *nbits);
                return Ok(());
            }
            Codec::ByteArrayStop { stop, id, .. } => {
                params.push(*stop);
                itf8_put(&mut params, *id);
                E_BYTE_ARRAY_STOP
            }
            Codec::ByteArrayLen { len, val } => {
                len.store_decoded(&mut params, None)?;
                val.store_decoded(&mut params, None)?;
                E_BYTE_ARRAY_LEN
            }
            Codec::HuffmanNull | Codec::Subexp { .. } | Codec::Gamma { .. } => {
                return Err(StoreErr::NoEncoder);
            }
        };
        itf8_put(out, id);
        itf8_put(out, params.len() as i32);
        out.extend_from_slice(&params);
        Ok(())
    }
}

/// `cram_describe_encodings(hdr, ks)`: one line per codec, `\t<key>\t<description>`. The
/// key is up to three characters as `%s` prints them (it stops at a zero byte).
pub fn describe_encodings(h: &CompHdr) -> Vec<u8> {
    let mut ks = Vec::new();
    for (key, c) in codecs(h) {
        let mut key_s = Vec::with_capacity(3);
        if key >> 16 != 0 {
            key_s.push((key >> 16) as u8);
        }
        key_s.push((key >> 8) as u8);
        key_s.push(key as u8);
        let n = key_s.iter().position(|&b| b == 0).unwrap_or(key_s.len());
        ks.push(b'\t');
        ks.extend_from_slice(&key_s[..n]);
        ks.push(b'\t');
        c.describe(&mut ks);
        ks.push(b'\n');
    }
    ks
}

/// `cram_cid2ds_t`: for each content id the data series that use it, as a list threaded
/// through one array (newest first).
#[derive(Debug, Default)]
pub struct Cid2Ds {
    /// (`data_series`, `next`).
    ds: Vec<(i32, i32)>,
    hash: HashMap<i32, i32>,
}

impl Cid2Ds {
    /// `cram_update_cid2ds_map(hdr, c2d)`.
    pub fn update(&mut self, h: &CompHdr) {
        for (key, c) in codecs(h) {
            let (b0, b1) = c.to_id();
            for bnum in [b0, b1] {
                if bnum <= -2 {
                    continue;
                }
                let idx = self.ds.len() as i32;
                match self.hash.get(&bnum).copied() {
                    Some(head) => {
                        let mut dsi = head;
                        while dsi >= 0 {
                            let (d, next) = self.ds[dsi as usize];
                            if d == key {
                                break;
                            }
                            dsi = next;
                        }
                        if dsi == -1 {
                            self.ds.push((key, head));
                            self.hash.insert(bnum, idx);
                        }
                    }
                    None => {
                        self.ds.push((key, -1));
                        self.hash.insert(bnum, idx);
                    }
                }
            }
        }
    }

    /// `cram_cid2ds_query(c2d, content_id, &n)`: the data series of a content id.
    pub fn query(&self, content_id: i32) -> Vec<i32> {
        let mut v = Vec::new();
        let Some(&head) = self.hash.get(&content_id) else {
            return v;
        };
        let mut dsi = head;
        while dsi >= 0 {
            let (d, next) = self.ds[dsi as usize];
            v.push(d);
            dsi = next;
        }
        v
    }
}

/// `cram_method_details`.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct MethodDetails {
    pub method: i32,
    pub level: i32,
    pub order: i32,
    pub nway: i32,
    pub rle: bool,
    pub pack: bool,
    pub cat: bool,
    pub stripe: bool,
    pub nosz: bool,
    pub ext: bool,
}

// htscodecs rANS_static4x16.h
const RANS_ORDER_X32: u8 = 0x04;
const RANS_ORDER_STRIPE: u8 = 0x08;
const RANS_ORDER_NOSZ: u8 = 0x10;
const RANS_ORDER_CAT: u8 = 0x20;
const RANS_ORDER_RLE: u8 = 0x40;
const RANS_ORDER_PACK: u8 = 0x80;

/// `cram_expand_method(data, size, comp)` for a block method as read (0 to 8): the
/// parameters read from the first bytes of the compressed data.
pub fn expand_method(data: &[u8], size: i32, method: u8) -> MethodDetails {
    let mut cm = MethodDetails {
        method: i32::from(method),
        ..MethodDetails::default()
    };
    let at = |i: usize| data.get(i).copied().unwrap_or(0);
    match method {
        super::io::GZIP if size > 8 => {
            cm.level = match at(8) {
                4 => 1,
                2 => 9,
                _ => 5,
            };
        }
        super::io::BZIP2 if size > 3 && (b'1'..=b'9').contains(&at(3)) => {
            cm.level = i32::from(at(3) - b'0');
        }
        super::io::RANS => {
            cm.nway = 4;
            cm.order = i32::from(size > 0 && at(0) == 1);
        }
        super::io::RANS_PR0 if size > 0 => {
            let d = at(0);
            cm.order = i32::from(d & 1);
            cm.nway = if d & RANS_ORDER_X32 != 0 { 32 } else { 4 };
            cm.rle = d & RANS_ORDER_RLE != 0;
            cm.pack = d & RANS_ORDER_PACK != 0;
            cm.cat = d & RANS_ORDER_CAT != 0;
            cm.stripe = d & RANS_ORDER_STRIPE != 0;
            cm.nosz = d & RANS_ORDER_NOSZ != 0;
        }
        super::io::ARITH_PR0 if size > 0 => {
            let d = at(0);
            cm.order = i32::from(d & 3);
            cm.rle = d & RANS_ORDER_RLE != 0;
            cm.pack = d & RANS_ORDER_PACK != 0;
            cm.cat = d & RANS_ORDER_CAT != 0;
            cm.stripe = d & RANS_ORDER_STRIPE != 0;
            cm.nosz = d & RANS_ORDER_NOSZ != 0;
            cm.ext = d & 4 != 0;
        }
        super::io::TOK3 if size > 8 => {
            cm.level = match at(8) {
                1 => 11,
                0 => 1,
                _ => 0,
            };
        }
        _ => {}
    }
    cm
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The map keeps one entry per (content id, data series), newest first, and skips -2.
    #[test]
    fn cid2ds_lists_newest_first_without_repeats() {
        let mut h = CompHdr::new();
        h.codecs[decode::BF] = Some(Codec::External {
            id: 3,
            ty: super::super::codecs::Ty::Int,
        });
        h.codecs[decode::RL] = Some(Codec::External {
            id: 3,
            ty: super::super::codecs::Ty::Int,
        });
        h.codecs[decode::QS] = Some(Codec::Huffman {
            codes: vec![super::super::codecs::HCode {
                symbol: 7,
                len: 0,
                code: 0,
                p: 0,
            }],
            ty: super::super::codecs::Ty::Byte,
        });
        let mut m = Cid2Ds::default();
        m.update(&h);
        m.update(&h);
        let bf = 256 * i32::from(b'B') + i32::from(b'F');
        let rl = 256 * i32::from(b'R') + i32::from(b'L');
        assert_eq!(m.query(3), vec![rl, bf]);
        assert_eq!(m.query(-2), Vec::<i32>::new());
        assert_eq!(m.query(-1), Vec::<i32>::new());
        let mut ks = Vec::new();
        h.codecs[decode::QS].as_ref().unwrap().describe(&mut ks);
        assert_eq!(ks, b"HUFFMAN(codes={7},lengths={0})");
        assert_eq!(
            describe_encodings(&h),
            b"\tQS\tHUFFMAN(codes={7},lengths={0})\n\tBF\tEXTERNAL(id=3)\n\tRL\tEXTERNAL(id=3)\n"
        );
    }

    #[test]
    fn expand_method_reads_the_stream_flags() {
        assert_eq!(
            expand_method(&[0xC1], 1, super::super::io::RANS_PR0).order,
            1
        );
        let m = expand_method(&[0xC5], 1, super::super::io::RANS_PR0);
        assert!(m.rle && m.pack && m.nway == 32);
        assert_eq!(expand_method(&[0; 9], 9, super::super::io::GZIP).level, 5);
        let mut g = [0u8; 10];
        g[8] = 4;
        assert_eq!(expand_method(&g, 10, super::super::io::GZIP).level, 1);
        assert_eq!(expand_method(b"BZh9", 4, super::super::io::BZIP2).level, 9);
        assert_eq!(expand_method(&g, 8, super::super::io::GZIP).level, 0);
    }
}
