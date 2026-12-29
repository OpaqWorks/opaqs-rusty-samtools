//! CRAM record decoding (cram_decode.c): the compression header, slice headers, the data
//! series a read needs, the per-record decode with sequence, CIGAR, MD/NM and mate
//! rebuilding, and the BAM record made from it.

use super::codecs::{Codec, Out, SliceBlocks, Ty};
use super::early::RefSide;
use super::io::{self, Block};
use super::quick::{Kind, Quick, Tag};
use crate::codecs::utils::{find_byte, push_decimal};
use crate::log::Log;
use crate::room;
use std::sync::Arc;

// data-series indices in `i_to_id` order (cram_decode.c:555): bit `1 << i` of the
// slice's data_series, as C tests them
pub const BF: usize = 0;
pub const AP: usize = 1;
pub const FP: usize = 2;
pub const RL: usize = 3;
pub const DL: usize = 4;
pub const NF: usize = 5;
pub const BA: usize = 6;
pub const QS: usize = 7;
pub const FC: usize = 8;
pub const FN: usize = 9;
pub const BS: usize = 10;
pub const IN: usize = 11;
pub const RG: usize = 12;
pub const MQ: usize = 13;
pub const TL: usize = 14;
pub const RN: usize = 15;
pub const NS: usize = 16;
pub const NP: usize = 17;
pub const TS: usize = 18;
pub const MF: usize = 19;
pub const CF: usize = 20;
pub const RI: usize = 21;
pub const RS: usize = 22;
pub const PD: usize = 23;
pub const HC: usize = 24;
pub const SC: usize = 25;
pub const BB: usize = 26;
pub const QQ: usize = 27;
pub const TC: usize = 28;
pub const TN: usize = 29;
const N_DS: usize = 30;

// `enum cram_fields` (cram_structs.h:885)
pub const C_BF: u32 = 1;
pub const C_AP: u32 = 2;
pub const C_FP: u32 = 4;
pub const C_RL: u32 = 8;
pub const C_DL: u32 = 0x10;
pub const C_NF: u32 = 0x20;
pub const C_BA: u32 = 0x40;
pub const C_QS: u32 = 0x80;
pub const C_FC: u32 = 0x100;
pub const C_FN: u32 = 0x200;
pub const C_BS: u32 = 0x400;
pub const C_IN: u32 = 0x800;
pub const C_RG: u32 = 0x1000;
pub const C_MQ: u32 = 0x2000;
pub const C_TL: u32 = 0x4000;
pub const C_RN: u32 = 0x8000;
pub const C_NS: u32 = 0x1_0000;
pub const C_NP: u32 = 0x2_0000;
pub const C_TS: u32 = 0x4_0000;
pub const C_MF: u32 = 0x8_0000;
pub const C_CF: u32 = 0x10_0000;
pub const C_RI: u32 = 0x20_0000;
pub const C_RS: u32 = 0x40_0000;
pub const C_PD: u32 = 0x80_0000;
pub const C_HC: u32 = 0x100_0000;
pub const C_SC: u32 = 0x200_0000;
pub const C_BB: u32 = 0x400_0000;
pub const C_QQ: u32 = 0x1000_0000;
pub const C_AUX: u32 = 0x4000_0000;
pub const C_ALL: u32 = 0x7fff_ffff;
const C_CIGAR: u32 = C_FN | C_FP | C_FC | C_DL | C_IN | C_SC | C_HC | C_PD | C_RS | C_RL | C_BF;
const C_SEQ: u32 = C_CIGAR | C_BA | C_BS | C_RL | C_AP | C_BB;
const C_QUAL: u32 = C_CIGAR | C_RL | C_AP | C_QS | C_QQ;

// SAM_* required-field bits (sam.h)
pub const SAM_QNAME: i32 = 1;
pub const SAM_FLAG: i32 = 2;
pub const SAM_RNAME: i32 = 4;
pub const SAM_POS: i32 = 8;
pub const SAM_MAPQ: i32 = 0x10;
pub const SAM_CIGAR: i32 = 0x20;
pub const SAM_RNEXT: i32 = 0x40;
pub const SAM_PNEXT: i32 = 0x80;
pub const SAM_TLEN: i32 = 0x100;
pub const SAM_SEQ: i32 = 0x200;
pub const SAM_QUAL: i32 = 0x400;
pub const SAM_AUX: i32 = 0x800;
pub const SAM_RGAUX: i32 = 0x1000;

// CRAM_FLAG_* (cram_structs.h:959)
const F_PRESERVE_QUAL: i32 = 1;
const F_DETACHED: i32 = 2;
const F_MATE_DOWNSTREAM: i32 = 4;
const F_NO_SEQ: i32 = 8;
const F_EXPLICIT_TLEN: i32 = 16;

const BAM_FPAIRED: i32 = 1;
const BAM_FUNMAP: i32 = 4;
const BAM_FMUNMAP: i32 = 8;
const BAM_FREVERSE: i32 = 16;
const BAM_FMREVERSE: i32 = 32;
const BAM_FREAD1: i32 = 64;

const CMATCH: u32 = 0;
const CINS: u32 = 1;
const CDEL: u32 = 2;
const CREF_SKIP: u32 = 3;
const CSOFT_CLIP: u32 = 4;
const CHARD_CLIP: u32 = 5;
const CPAD: u32 = 6;

/// `fd->L1`.
fn l1(c: u8) -> usize {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// A container's compression header (`cram_block_compression_hdr`).
#[derive(Debug)]
pub struct CompHdr {
    pub read_names_included: bool,
    pub ap_delta: bool,
    pub no_ref: bool,
    pub qs_seq_orient: bool,
    pub sub_matrix: [[u8; 4]; 5],
    /// `TL[]`: the tag lists of the dictionary.
    pub tl: Vec<Vec<u8>>,
    pub codecs: Vec<Option<Codec>>,
    /// `tag_encoding_map` buckets (`CRAM_MAP`), entries in insertion order (C walks them
    /// newest first).
    pub tag_map: Vec<Vec<(i32, Codec)>>,
}

fn cram_map(a: u8, b: u8) -> usize {
    (usize::from(a) * 3 + usize::from(b)) & 31
}

impl CompHdr {
    /// The header `cram_decode_compression_header` starts from.
    pub(crate) fn new() -> Self {
        CompHdr {
            read_names_included: false,
            ap_delta: true,
            no_ref: false,
            qs_seq_orient: true,
            sub_matrix: [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"],
            tl: Vec::new(),
            codecs: vec![None; N_DS].into_iter().collect(),
            tag_map: vec![Vec::new(); 32],
        }
    }

    /// `map_find(tag_encoding_map, key, id)`.
    fn tag_codec(&self, key: [u8; 3]) -> Option<&Codec> {
        let id = (i32::from(key[0]) << 16) | (i32::from(key[1]) << 8) | i32::from(key[2]);
        self.tag_map[cram_map(key[0], key[1])]
            .iter()
            .rev()
            .find(|(k, _)| *k == id)
            .map(|(_, c)| c)
    }
}

/// `cram_decode_TD`: the bytes consumed, `None` on failure.
fn decode_td(
    data: &[u8],
    cp: usize,
    endp: usize,
    h: &mut CompHdr,
    log: &mut Log<'_>,
) -> Option<usize> {
    let op = cp;
    let mut cp = cp;
    if !h.tl.is_empty() {
        log.warning(
            "cram_decode_TD",
            "More than one TD block found in compression header",
        );
        h.tl.clear();
    }
    let mut err = false;
    let blk_size = io::itf8_get(data, &mut cp, endp, &mut err);
    if blk_size == 0 {
        return Some(cp - op);
    }
    if err || blk_size < 0 || endp - cp < blk_size as usize {
        return None;
    }
    let mut b = room::copy(&data[cp..cp + blk_size as usize], 1)?;
    cp += blk_size as usize;
    if b.last() != Some(&0) {
        b.push(0);
    }
    let mut i = 0;
    while i < b.len() {
        let start = i;
        while b[i] != 0 {
            i += 1;
        }
        // one byte of the dictionary can be a whole (empty) list: C's `calloc` of `TL`
        if !room::grow(&mut h.tl, 1) {
            return None;
        }
        h.tl.push(b[start..i].to_vec());
        i += 1;
    }
    Some(cp - op)
}

/// `cram_decode_compression_header`.
pub fn decode_compression_header(b: &mut Block, major: u8, log: &mut Log<'_>) -> Option<CompHdr> {
    if b.method != io::RAW {
        io::uncompress_block(b, log).ok()?;
    }
    let data = &b.data;
    let endp = (b.uncomp_size.max(0) as usize).min(data.len());
    let mut h = CompHdr::new();
    let mut cp = 0usize;
    let mut err = false;
    // preservation map
    let map_size = io::itf8_get(data, &mut cp, endp, &mut err);
    let cp_copy = cp;
    let map_count = io::itf8_get(data, &mut cp, endp, &mut err);
    for _ in 0..map_count.max(0) {
        if endp.saturating_sub(cp) < 3 {
            return None;
        }
        let key = [data[cp], data[cp + 1]];
        cp += 2;
        match &key {
            b"MI" | b"UI" | b"PI" => cp += 1,
            b"RN" => {
                h.read_names_included = data[cp] != 0;
                cp += 1;
            }
            b"AP" => {
                h.ap_delta = data[cp] != 0;
                cp += 1;
            }
            b"RR" => {
                h.no_ref = data[cp] == 0;
                cp += 1;
            }
            b"QO" => {
                h.qs_seq_orient = data[cp] != 0;
                cp += 1;
            }
            b"SM" => {
                if endp - cp < 5 {
                    return None;
                }
                let rows: [&[u8; 4]; 5] = [b"CGTN", b"AGTN", b"ACTN", b"ACGN", b"ACGT"];
                for (r, letters) in rows.iter().enumerate() {
                    let x = data[cp + r];
                    for (k, &l) in letters.iter().enumerate() {
                        h.sub_matrix[r][usize::from((x >> (6 - 2 * k)) & 3)] = l;
                    }
                }
                cp += 5;
            }
            b"TD" => {
                let sz = decode_td(data, cp, endp, &mut h, log)?;
                cp += sz;
            }
            _ => {
                // (C prints these two with `%c`, a NUL included)
                let mut m = b"Unrecognised preservation map key ".to_vec();
                m.extend_from_slice(&key);
                log.warning("cram_decode_compression_header", m);
                cp += 1;
            }
        }
    }
    if cp as i64 - cp_copy as i64 != i64::from(map_size) {
        return None;
    }
    // record encoding map
    let map_size = io::itf8_get(data, &mut cp, endp, &mut err);
    let cp_copy = cp;
    let map_count = io::itf8_get(data, &mut cp, endp, &mut err);
    for _ in 0..map_count.max(0) {
        if endp.saturating_sub(cp) < 4 {
            return None;
        }
        let key = [data[cp], data[cp + 1]];
        cp += 2;
        let encoding = io::itf8_get(data, &mut cp, endp, &mut err);
        let size = io::itf8_get(data, &mut cp, endp, &mut err);
        if encoding == super::codecs::E_NULL {
            continue;
        }
        if size < 0 || endp - cp < size as usize {
            return None;
        }
        let (ds, ty) = match &key {
            b"BF" => (Some(BF), Ty::Int),
            b"CF" => (Some(CF), Ty::Int),
            b"RI" => (Some(RI), Ty::Int),
            b"RL" => (Some(RL), Ty::Int),
            b"AP" => (Some(AP), Ty::Int),
            b"RG" => (Some(RG), Ty::Int),
            b"MF" => (Some(MF), Ty::Int),
            b"NS" => (Some(NS), Ty::Int),
            b"NP" => (Some(NP), Ty::Int),
            b"TS" => (Some(TS), Ty::Int),
            b"NF" => (Some(NF), Ty::Int),
            b"TC" => (Some(TC), Ty::Byte),
            b"TN" => (Some(TN), Ty::Int),
            b"FN" => (Some(FN), Ty::Int),
            b"FC" => (Some(FC), Ty::Byte),
            b"FP" => (Some(FP), Ty::Int),
            b"BS" => (Some(BS), Ty::Byte),
            b"IN" => (Some(IN), Ty::ByteArray),
            b"SC" => (Some(SC), Ty::ByteArray),
            b"DL" => (Some(DL), Ty::Int),
            b"BA" => (Some(BA), Ty::Byte),
            b"BB" => (Some(BB), Ty::ByteArray),
            b"RS" => (Some(RS), Ty::Int),
            b"PD" => (Some(PD), Ty::Int),
            b"HC" => (Some(HC), Ty::Int),
            b"MQ" => (Some(MQ), Ty::Int),
            b"RN" => (Some(RN), Ty::ByteArrayBlock),
            b"QS" => (Some(QS), Ty::Byte),
            b"QQ" => (Some(QQ), Ty::ByteArray),
            b"TL" => (Some(TL), Ty::Int),
            b"TM" | b"TV" => (None, Ty::Int),
            _ => {
                let mut m = b"Unrecognised key: ".to_vec();
                // C's `%.2s` ends at a NUL
                m.extend(key.iter().take_while(|&&b| b != 0));
                log.warning("cram_decode_compression_header", m);
                (None, Ty::Int)
            }
        };
        if let Some(ds) = ds {
            if h.codecs[ds].is_some() {
                let mut m = b"Codec for key ".to_vec();
                // C's `%.2s` ends at a NUL
                m.extend(key.iter().take_while(|&&b| b != 0));
                m.extend_from_slice(b" defined more than once");
                log.warning("cram_decode_compression_header", m);
            }
            let c = Codec::init(encoding, &data[cp..cp + size as usize], ty, major, log)?;
            h.codecs[ds] = Some(c);
        }
        cp += size as usize;
    }
    if cp as i64 - cp_copy as i64 != i64::from(map_size) {
        return None;
    }
    // tag encoding map
    let map_size = io::itf8_get(data, &mut cp, endp, &mut err);
    let cp_copy = cp;
    let map_count = io::itf8_get(data, &mut cp, endp, &mut err);
    for _ in 0..map_count.max(0) {
        if endp.saturating_sub(cp) < 6 {
            return None;
        }
        let key = io::itf8_get(data, &mut cp, endp, &mut err);
        let encoding = io::itf8_get(data, &mut cp, endp, &mut err);
        let size = io::itf8_get(data, &mut cp, endp, &mut err);
        if size < 0 || endp - cp < size as usize {
            return None;
        }
        let c = Codec::init(
            encoding,
            &data[cp..cp + size as usize],
            Ty::ByteArrayBlock,
            major,
            log,
        )?;
        cp += size as usize;
        h.tag_map[cram_map((key >> 16) as u8, (key >> 8) as u8)].push((key, c));
    }
    if err || cp as i64 - cp_copy as i64 != i64::from(map_size) {
        return None;
    }
    Some(h)
}

/// A slice header (`cram_block_slice_hdr`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SliceHdr {
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    pub record_counter: i64,
    pub num_blocks: i32,
    pub ref_base_id: i32,
    pub md5: [u8; 16],
}

/// `cram_decode_slice_header`.
pub(crate) fn decode_slice_header(b: &mut Block, major: u8, log: &mut Log<'_>) -> Option<SliceHdr> {
    if b.method != io::RAW {
        io::uncompress_block(b, log).ok()?;
    }
    let data = &b.data;
    let end = (b.uncomp_size.max(0) as usize).min(data.len());
    if b.content_type != io::MAPPED_SLICE && b.content_type != io::UNMAPPED_SLICE {
        return None;
    }
    let mapped = b.content_type == io::MAPPED_SLICE;
    let mut h = SliceHdr::default();
    let mut cp = 0;
    let mut err = false;
    if mapped {
        h.ref_seq_id = io::itf8_get(data, &mut cp, end, &mut err);
        h.ref_seq_start = i64::from(io::itf8_get(data, &mut cp, end, &mut err));
        h.ref_seq_span = i64::from(io::itf8_get(data, &mut cp, end, &mut err));
        if h.ref_seq_start < 0 || h.ref_seq_span < 0 {
            log.error(
                "cram_decode_slice_header",
                "Negative values not permitted for header sequence start or span fields",
            );
            return None;
        }
    }
    h.num_records = io::itf8_get(data, &mut cp, end, &mut err);
    h.record_counter = if major == 2 {
        i64::from(io::itf8_get(data, &mut cp, end, &mut err))
    } else {
        io::ltf8_get(data, &mut cp, end, &mut err)
    };
    h.num_blocks = io::itf8_get(data, &mut cp, end, &mut err);
    let num_content_ids = io::itf8_get(data, &mut cp, end, &mut err);
    if !(1..10000).contains(&num_content_ids) || !(1..10000).contains(&h.num_blocks) {
        return None;
    }
    for _ in 0..num_content_ids {
        io::itf8_get(data, &mut cp, end, &mut err);
    }
    if err {
        return None;
    }
    if mapped {
        h.ref_base_id = io::itf8_get(data, &mut cp, end, &mut err);
    }
    if end.saturating_sub(cp) < 16 {
        return None;
    }
    h.md5.copy_from_slice(&data[cp..cp + 16]);
    if err { None } else { Some(h) }
}

/// One decoded record (`cram_record`); offsets point into the slice's buffers.
#[derive(Debug, Clone, Default)]
pub struct CramRecord {
    pub flags: i32,
    pub cram_flags: i32,
    pub ref_id: i32,
    pub len: i32,
    pub apos: i64,
    pub aend: i64,
    pub rg: i32,
    pub name: usize,
    pub name_len: i32,
    /// Where `name` points: 0 into the slice's names, `i + 1` into its block `i`.
    pub name_src: u32,
    /// The same for `qual`.
    pub qual_src: u32,
    pub mate_pos: i64,
    pub mate_line: i32,
    pub mate_ref_id: i32,
    pub mate_flags: i32,
    pub tlen: i64,
    pub explicit_tlen: i64,
    pub aux: usize,
    pub aux_size: i32,
    pub has_cg: i32,
    pub seq: usize,
    pub qual: usize,
    pub cigar: usize,
    pub ncigar: u32,
    pub mqual: i32,
}

/// The reference a slice reads (`s->ref`): `data[base + i]` is `s->ref[i]`.
#[derive(Clone)]
pub struct RefView {
    pub data: Arc<Vec<u8>>,
    pub base: i64,
}

impl RefView {
    fn get(&self, i: i64) -> Option<u8> {
        usize::try_from(self.base + i)
            .ok()
            .and_then(|k| self.data.get(k).copied())
    }

    fn slice(&self, i: i64, n: i64) -> Option<&[u8]> {
        let a = usize::try_from(self.base + i).ok()?;
        let n = usize::try_from(n).ok()?;
        self.data.get(a..a.checked_add(n)?)
    }
}

/// A slice being read (`cram_slice`).
pub struct Slice {
    pub hdr: SliceHdr,
    pub sb: SliceBlocks,
    pub crecs: Vec<CramRecord>,
    pub cigar: Vec<u32>,
    pub seqs: Vec<u8>,
    pub quals: Vec<u8>,
    pub names: Vec<u8>,
    pub aux: Vec<u8>,
    pub curr_rec: usize,
    pub max_rec: usize,
    pub data_series: u32,
    pub decode_md: i32,
    pub last_apos: i64,
    pub rf: Option<RefView>,
    pub ref_start: i64,
    pub ref_end: i64,
    /// The reference between those two is known to have no `N`.
    pub no_n: bool,
    /// Its reads, made by the worker that decoded it; the buffers above are then empty, all
    /// but `crecs`.
    pub(super) built: Option<super::ready::Built>,
}

impl Slice {
    /// A slice that is read and not decoded.
    pub(super) fn new(hdr: SliceHdr, blocks: Vec<Block>, decode_md: i32) -> Self {
        Self {
            last_apos: hdr.ref_seq_start,
            max_rec: 0,
            hdr,
            sb: SliceBlocks::new(blocks),
            crecs: Vec::new(),
            cigar: Vec::new(),
            seqs: Vec::new(),
            quals: Vec::new(),
            names: Vec::new(),
            aux: Vec::new(),
            curr_rec: 0,
            data_series: 0,
            decode_md,
            rf: None,
            ref_start: 0,
            ref_end: 0,
            no_n: false,
            built: None,
        }
    }

    /// The bytes a name or the qualities of a record point into (`CramRecord::name_src`,
    /// `qual_src`).
    pub fn source<'s>(&'s self, src: u32, own: &'s [u8]) -> &'s [u8] {
        match src.checked_sub(1) {
            None => own,
            Some(i) => self.sb.blocks.get(i as usize).map_or(&[], |b| &b.data),
        }
    }
}

/// `cram_read_slice`.
pub(super) fn read_slice(
    hf: &mut crate::hfile::HFile<'_>,
    major: u8,
    ignore_md5: bool,
    decode_md: i32,
    ahead: &mut Option<Box<super::ahead::Ahead>>,
    log: &mut Log<'_>,
) -> Option<Slice> {
    let mut b = io::read_block(hf, major, ignore_md5, log)?;
    let hdr = match b.content_type {
        io::MAPPED_SLICE | io::UNMAPPED_SLICE => decode_slice_header(&mut b, major, log)?,
        t => {
            log.error(
                "cram_read_slice",
                format!("Unexpected block of type {}", io::content_type_str(t)),
            );
            return None;
        }
    };
    if hdr.num_blocks < 1 {
        log.error("cram_read_slice", "Slice does not include any data blocks");
        return None;
    }
    let mut blocks = Vec::with_capacity(hdr.num_blocks as usize);
    for _ in 0..hdr.num_blocks {
        let mut b = io::read_block(hf, major, ignore_md5, log)?;
        if let Some(a) = ahead {
            let behind = b.data.len() as u64 + if major >= 3 { 4 } else { 0 };
            a.claim(hf.tell() - behind, &mut b);
        }
        blocks.push(b);
    }
    Some(Slice::new(hdr, blocks, decode_md))
}

/// `cram_dependent_data_series`: Err when a block fails to uncompress.
pub fn dependent_data_series(
    required_fields: i32,
    hdr: &CompHdr,
    s: &mut Slice,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let rf = required_fields;
    if rf == 0 || rf == i32::MAX {
        s.data_series = C_ALL;
        for b in &mut s.sb.blocks {
            io::uncompress_block(b, log)?;
        }
        return Ok(());
    }
    let mut ds = 0u32;
    if rf & SAM_QNAME != 0 {
        ds |= C_RN;
    }
    if rf & SAM_FLAG != 0 {
        ds |= C_BF;
    }
    if rf & SAM_RNAME != 0 {
        ds |= C_RI | C_BF;
    }
    if rf & SAM_POS != 0 {
        ds |= C_AP | C_BF;
    }
    if rf & SAM_MAPQ != 0 {
        ds |= C_MQ;
    }
    if rf & SAM_CIGAR != 0 {
        ds |= C_CIGAR;
    }
    if rf & SAM_RNEXT != 0 {
        ds |= C_CF | C_NF | C_RI | C_NS | C_BF;
    }
    if rf & SAM_PNEXT != 0 {
        ds |= C_CF | C_NF | C_AP | C_NP | C_BF;
    }
    if rf & SAM_TLEN != 0 {
        ds |= C_CF | C_NF | C_AP | C_TS | C_BF | C_MF | C_RI | C_CIGAR;
    }
    if rf & SAM_SEQ != 0 {
        ds |= C_SEQ;
    }
    if rf & SAM_AUX == 0 {
        s.decode_md = 0;
    }
    if rf & SAM_QUAL != 0 {
        ds |= C_QUAL;
    }
    if rf & SAM_AUX != 0 {
        ds |= C_RG | C_TL | C_AUX;
    }
    if rf & SAM_RGAUX != 0 {
        ds |= C_RG | C_BF;
    }
    io::uncompress_block(&mut s.sb.blocks[0], log)?;
    let nb = s.sb.blocks.len();
    let mut used = vec![false; nb];
    let mut core_used = false;
    // the blocks a codec reads: `cram_codec_to_id` and its second pass
    let ids = |c: &Codec| -> Vec<i32> {
        let (b1, b2) = c.to_id();
        if b2 == -2 || b1 == b2 {
            vec![b1]
        } else {
            vec![b1, b2]
        }
    };
    let tag_codecs: Vec<&Codec> = hdr
        .tag_map
        .iter()
        .flat_map(|bucket| bucket.iter().rev().map(|(_, c)| c))
        .collect();
    loop {
        if ds & (C_RS | C_PD | C_HC | C_QS | C_IN | C_SC | C_BS | C_DL | C_BA | C_BB | C_QQ) != 0 {
            ds |= C_FC | C_FP;
        }
        if ds & (C_SEQ | C_CIGAR) != 0 {
            ds |= C_RL;
        }
        if ds & C_FP != 0 {
            ds |= C_FC;
        }
        if ds & C_FC != 0 {
            ds |= C_FN;
        }
        if ds & C_AUX != 0 {
            ds |= C_TL;
        }
        if ds & C_MF != 0 {
            ds |= C_CF;
        }
        if ds & C_MQ != 0 {
            ds |= C_BF;
        }
        if ds & C_BS != 0 {
            ds |= C_RI;
        }
        if ds & (C_MF | C_NS | C_NP | C_TS | C_NF) != 0 {
            ds |= C_CF;
        }
        if !hdr.read_names_included && ds & C_RN != 0 {
            ds |= C_CF | C_NF;
        }
        if ds & (C_BA | C_QS | C_BB | C_QQ) != 0 {
            ds |= C_BF | C_CF | C_RL;
        }
        if ds & C_FN != 0 {
            ds |= C_SC | C_IN | C_BB;
        }
        let orig = ds;
        let mut mark =
            |id: i32, core_used: &mut bool, sb: &mut SliceBlocks, log: &mut Log<'_>| match id {
                -2 => Ok(()),
                -1 => {
                    *core_used = true;
                    Ok(())
                }
                _ => {
                    for (j, b) in sb.blocks.iter_mut().enumerate() {
                        if b.content_type == io::EXTERNAL && b.content_id == id {
                            used[j] = true;
                            io::uncompress_block(b, log)?;
                        }
                    }
                    Ok(())
                }
            };
        for i in 0..28 {
            if ds & (1 << i) == 0 {
                continue;
            }
            let Some(c) = &hdr.codecs[i] else { continue };
            for id in ids(c) {
                mark(id, &mut core_used, &mut s.sb, log)?;
            }
        }
        if rf & SAM_AUX != 0 || ds & C_AUX != 0 {
            for c in &tag_codecs {
                for id in ids(c) {
                    mark(id, &mut core_used, &mut s.sb, log)?;
                }
            }
        }
        let uses = |id: i32, sb: &SliceBlocks, used: &[bool]| match id {
            -2 => false,
            -1 => core_used,
            _ => sb
                .blocks
                .iter()
                .enumerate()
                .any(|(j, b)| b.content_type == io::EXTERNAL && b.content_id == id && used[j]),
        };
        for i in 0..28 {
            let Some(c) = &hdr.codecs[i] else { continue };
            if ids(c).into_iter().any(|id| uses(id, &s.sb, &used)) {
                ds |= 1 << i;
            }
        }
        for c in &tag_codecs {
            let hit = ids(c).into_iter().any(|id| match id {
                -1 => true,
                _ => uses(id, &s.sb, &used),
            });
            if hit {
                ds |= C_AUX;
            }
        }
        if orig == ds {
            break;
        }
    }
    s.data_series = ds;
    Ok(())
}

/// What `cram_decode_slice` needs from the reader.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DecodeCtx {
    pub major: u8,
    pub required_fields: i32,
    pub ignore_md5: bool,
    /// `bfd->nrg` and whether the last read group is "UNKNOWN".
    pub nrg: i32,
    pub unknown_rg: i32,
    /// `fd->range.refid` (-2: no range).
    pub range_refid: i32,
}

fn md5_hex(d: &[u8]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

/// D4 refusal: a read of the reference outside the bytes C has for this slice.
fn ref_outside(log: &mut Log<'_>) {
    log.error(
        "cram_decode_seq",
        "CRAM reference read outside the sequence loaded for the slice (htslib 1.25 reads \
         outside its buffer here); refused",
    );
}

/// The NULL `ref_id` entry C dereferences: refused (ledger D4).
fn ref_entry_missing(log: &mut Log<'_>) -> i32 {
    log.error(
        "cram_decode_slice",
        "CRAM reference entry missing (htslib 1.25 dereferences NULL here); refused",
    );
    -1
}

/// `cram_decode_slice`: 0, or -1 on failure.
pub fn decode_slice(
    ctx: &DecodeCtx,
    refs: &mut dyn RefSide,
    comp: &CompHdr,
    cont_ref_seq_start: i64,
    s: &mut Slice,
    log: &mut Log<'_>,
) -> i32 {
    if dependent_data_series(ctx.required_fields, comp, s, log).is_err() {
        return -1;
    }
    s.sb.blocks[0].bit = 7;
    if s.sb.blocks[0].content_type != io::CORE {
        return -1;
    }
    let nrec = s.hdr.num_records.max(0) as usize;
    // the records are made as they are decoded, never from the count alone (ledger D15)
    s.crecs = Vec::with_capacity(nrec.min(1 << 16));
    let ref_id = s.hdr.ref_seq_id;
    let embed_ref = s.hdr.ref_base_id >= 0;
    let rf = ctx.required_fields;
    let span_end = s.hdr.ref_seq_start + s.hdr.ref_seq_span - 1;
    if ref_id >= 0 {
        if embed_ref {
            let Some(bi) = s.sb.by_id(s.hdr.ref_base_id) else {
                return -1;
            };
            if io::uncompress_block(&mut s.sb.blocks[bi], log).is_err() {
                return -1;
            }
            let b = &s.sb.blocks[bi];
            let Some(data) = room::copy(&b.data, 0) else {
                return no_memory(log);
            };
            s.rf = Some(RefView {
                data: Arc::new(data),
                base: 0,
            });
            s.ref_start = s.hdr.ref_seq_start;
            s.ref_end = span_end;
            if s.hdr.ref_seq_span > i64::from(b.uncomp_size) {
                log.error(
                    "cram_decode_slice",
                    format!(
                        "Embedded reference is too small at #{ref_id}:{}-{}",
                        s.ref_start, s.ref_end
                    ),
                );
                return -1;
            }
        } else if !comp.no_ref {
            if rf & SAM_SEQ != 0 {
                s.rf = refs.get(ref_id, s.hdr.ref_seq_start, span_end, log);
            }
            s.ref_start = s.hdr.ref_seq_start;
            s.ref_end = span_end;
            if rf & SAM_SEQ != 0 && ref_id < refs.nref() {
                match refs.entry_len(ref_id) {
                    Some(length) => {
                        if s.ref_end > length {
                            s.ref_end = length;
                        }
                    }
                    None => return ref_entry_missing(log),
                }
            }
        }
    }
    if rf & SAM_SEQ != 0 && s.rf.is_none() && ref_id >= 0 && !comp.no_ref {
        let Some((_, store)) = refs.live() else {
            return -1;
        };
        let name = if ref_id < store.refs.borrow().nref() {
            let name = store.refs.borrow().entry(ref_id).map(|e| e.name.clone());
            match name {
                Some(name) => name,
                None => return ref_entry_missing(log),
            }
        } else {
            b"unknown".to_vec()
        };
        let mut m = b"Unable to fetch reference ".to_vec();
        m.extend_from_slice(&name);
        m.extend_from_slice(format!(":{}-{}", s.hdr.ref_seq_start, span_end).as_bytes());
        log.error("cram_decode_slice", m);
        return -1;
    }
    if ctx.major != 1
        && rf & SAM_SEQ != 0
        && ref_id >= 0
        && !ctx.ignore_md5
        && s.hdr.md5 != [0u8; 16]
    {
        let mut digest = None;
        if let Some(r) = &s.rf {
            let start = if s.hdr.ref_seq_start >= s.ref_start {
                s.hdr.ref_seq_start - s.ref_start
            } else {
                log.warning(
                    "cram_decode_slice",
                    format!(
                        "Slice starts before base 1 at #{ref_id}:{}-{}",
                        s.ref_start, s.ref_end
                    ),
                );
                0
            };
            let mut len = if s.hdr.ref_seq_span <= s.ref_end - s.ref_start + 1 {
                s.hdr.ref_seq_span
            } else {
                log.warning(
                    "cram_decode_slice",
                    format!(
                        "Slice ends beyond reference end at #{ref_id}:{}-{}",
                        s.ref_start, s.ref_end
                    ),
                );
                s.ref_end - s.ref_start + 1
            };
            // C's start and len are int
            let (start, mut l32) = (start as i32, len as i32);
            if i64::from(start) + i64::from(l32) > s.ref_end - s.ref_start + 1 {
                l32 = (s.ref_end - s.ref_start + 1 - i64::from(start)) as i32;
            }
            len = i64::from(l32);
            let mut md5 = crate::md5::Md5::new();
            if len >= 0 {
                let Some(bytes) = r.slice(i64::from(start), len) else {
                    ref_outside(log);
                    return -1;
                };
                md5.update(bytes);
            }
            digest = Some(md5.finish());
        }
        if !comp.no_ref && digest.is_none_or(|d| d != s.hdr.md5) {
            let Some(d) = digest else {
                // C prints an uninitialised digest here; unreachable with a reference
                ref_outside(log);
                return -1;
            };
            let Some((hdr, _)) = refs.live() else {
                return -1;
            };
            let rname = hdr
                .tid2name(ref_id)
                .map_or_else(|| b"?".to_vec(), <[u8]>::to_vec);
            let mut m = b"MD5 checksum reference mismatch at ".to_vec();
            m.extend_from_slice(&rname);
            m.extend_from_slice(format!(":{}-{}", s.ref_start, s.ref_end).as_bytes());
            log.error("cram_decode_slice", m);
            log.error(
                "cram_decode_slice",
                format!("CRAM  : {}", md5_hex(&s.hdr.md5)),
            );
            log.error("cram_decode_slice", format!("Ref   : {}", md5_hex(&d)));
            if let Some(m5) = hdr.find_tag_id(b"SQ", b"SN", &rname, b"M5", log) {
                let mut m = b"@SQ M5: ".to_vec();
                m.extend_from_slice(&m5);
                log.error("cram_decode_slice", m);
            }
            log.error(
                "cram_decode_slice",
                "Please check the reference given is correct",
            );
            return -1;
        }
    }
    if s.hdr.num_records < 0 {
        // hts_malloc_p of a negative count fails
        return -1;
    }
    // MD and NM ask every match for an N: once for all of them, unless the slice is long for
    // its reads
    let span = s.ref_end - s.ref_start + 1;
    if ref_id >= 0
        && (0..=(nrec as i64 + 1).saturating_mul(1024)).contains(&span)
        && let Some(bases) = s.rf.as_ref().and_then(|r| r.slice(0, span))
    {
        s.no_n = find_byte(bases, b'N').is_none();
    }
    let mut loaded: Vec<i32> = Vec::new();
    let mut last_ref_id = -9;
    let r = decode_records(
        ctx,
        refs,
        comp,
        cont_ref_seq_start,
        s,
        &mut loaded,
        &mut last_ref_id,
        log,
    );
    if ref_id == -2 {
        // block_err and the normal end both drop the whole-sequence references held
        for id in loaded {
            refs.decr(id);
        }
    } else if r == 0 && ref_id >= 0 && !embed_ref {
        refs.release(ref_id, s.rf.as_ref());
    }
    if r != 0 {
        return -1;
    }
    let rf2 = ctx.required_fields;
    decode_slice_xref(s, rf2, log)
}

#[allow(clippy::too_many_arguments, unused_assignments)]
fn decode_records(
    ctx: &DecodeCtx,
    refs: &mut dyn RefSide,
    comp: &CompHdr,
    cont_ref_seq_start: i64,
    s: &mut Slice,
    loaded: &mut Vec<i32>,
    last_ref_id: &mut i32,
    log: &mut Log<'_>,
) -> i32 {
    let nref_hdr = refs.hdr_nref();
    let worker = refs.live().is_none();
    let ds = s.data_series;
    let rf = ctx.required_fields;
    let ref_id = s.hdr.ref_seq_id;
    let has = |bit: u32| ds & bit != 0;
    let mut refs_held: std::collections::HashMap<i32, Option<RefView>> =
        std::collections::HashMap::default();
    let mut quick = Series::new(comp, &s.sb);
    // nobody asks for the bases or the qualities: all records use the same bytes for them
    let no_bases = rf & (SAM_SEQ | SAM_QUAL) == 0;
    for rec in 0..s.hdr.num_records.max(0) {
        let mut cr = CramRecord::default();
        let mut one = 1;
        macro_rules! codec {
            ($ds:expr) => {
                match &comp.codecs[$ds] {
                    Some(c) => c,
                    None => return -1,
                }
            };
        }
        macro_rules! dec_int {
            ($ds:expr, $dst:expr) => {{
                if let Some(v) = quick.ds[$ds].int(&mut s.sb) {
                    $dst = v;
                    0
                } else {
                    let c = codec!($ds);
                    let mut v: i32 = 0;
                    one = 1;
                    let r = c.decode(&mut s.sb, Out::Int(&mut v), &mut one, log);
                    $dst = v;
                    r
                }
            }};
        }
        let bf;
        if has(C_BF) {
            let mut v = 0;
            let r = dec_int!(BF, v);
            if r != 0 || !(0..0x1000).contains(&v) {
                return -1;
            }
            bf = v;
            cr.flags = v;
        } else {
            bf = 4;
            cr.flags = 4;
        }
        let cf;
        if has(C_CF) {
            if dec_int!(CF, cr.cram_flags) != 0 {
                return -1;
            }
            cf = cr.cram_flags;
        } else {
            cf = 0;
            cr.cram_flags = 0;
        }
        if ctx.major != 1 && ref_id == -2 {
            if has(C_RI) {
                if dec_int!(RI, cr.ref_id) != 0 {
                    return -1;
                }
                if cr.ref_id < -1 || cr.ref_id >= nref_hdr {
                    log.error(
                        "cram_decode_slice",
                        format!("Requested unknown reference ID {}", cr.ref_id),
                    );
                    return -1;
                }
                if rf & (SAM_SEQ | SAM_TLEN) != 0 && cr.ref_id >= 0 && cr.ref_id != *last_ref_id {
                    if !comp.no_ref {
                        let id = cr.ref_id;
                        // a range query needs only the references of its own refid
                        // (cram_decode.c:2645)
                        let rr = ctx.range_refid;
                        if rr == -2 || id == rr {
                            if !refs_held.get(&id).is_some_and(Option::is_some) {
                                let v = refs.get(id, 1, 0, log);
                                if v.is_some() {
                                    loaded.push(id);
                                }
                                refs_held.insert(id, v);
                            }
                            s.rf = refs_held.get(&id).cloned().flatten();
                            if s.rf.is_none() {
                                return -1;
                            }
                        } else {
                            s.rf = None;
                        }
                        let discard = *last_ref_id >= 0
                            && refs_held.get(last_ref_id).is_some_and(Option::is_some)
                            && (rr == -2 || *last_ref_id == rr)
                            && !refs.unsorted();
                        if discard {
                            refs.decr(*last_ref_id);
                            loaded.retain(|x| x != last_ref_id);
                            refs_held.remove(last_ref_id);
                        }
                    }
                    s.ref_start = 1;
                    match refs.entry_len(cr.ref_id) {
                        Some(length) => s.ref_end = length,
                        None => return ref_entry_missing(log),
                    }
                    *last_ref_id = cr.ref_id;
                }
            } else {
                cr.ref_id = -1;
            }
        } else {
            cr.ref_id = ref_id;
        }
        if cr.ref_id < -1 || cr.ref_id >= nref_hdr {
            log.error(
                "cram_decode_slice",
                format!("Requested unknown reference ID {}", cr.ref_id),
            );
            return -1;
        }
        if has(C_RL) {
            if dec_int!(RL, cr.len) != 0 {
                return -1;
            }
            if cr.len < 0 {
                log.error("cram_decode_slice", "Read has negative length");
                return -1;
            }
        }
        if has(C_AP) {
            let mut v = 0;
            let r = dec_int!(AP, v);
            cr.apos = i64::from(v);
            if r != 0 {
                return -1;
            }
            if comp.ap_delta {
                if cr.apos < 0 {
                    refs.set_unsorted();
                }
                cr.apos += s.last_apos;
            }
            s.last_apos = cr.apos;
            if s.hdr.ref_seq_id >= 0 && cr.apos < s.hdr.ref_seq_start {
                return -1;
            }
        } else {
            cr.apos = cont_ref_seq_start;
        }
        if has(C_RG) {
            if dec_int!(RG, cr.rg) != 0 {
                return -1;
            }
            if cr.rg == ctx.unknown_rg {
                cr.rg = -1;
            }
        } else {
            cr.rg = -1;
        }
        cr.name_len = 0;
        let read_name = |cr: &mut CramRecord, s: &mut Slice, log: &mut Log<'_>| -> i32 {
            let mut out_sz2 = 1;
            cr.name = s.names.len();
            if has(C_RN) {
                if let Some((bi, from, n)) = quick.ds[RN].text(&mut s.sb) {
                    if n > 254 {
                        log.error("cram_decode_slice", "Read name too long");
                        return -1;
                    }
                    // read where it lies
                    (cr.name, cr.name_len, cr.name_src) = (from, n as i32, bi as u32 + 1);
                    return 0;
                }
                let Some(c) = &comp.codecs[RN] else { return -1 };
                if c.decode(&mut s.sb, Out::Block(&mut s.names), &mut out_sz2, log) != 0 {
                    return -1;
                }
                if out_sz2 > 254 {
                    log.error("cram_decode_slice", "Read name too long");
                    return -1;
                }
                cr.name_len = out_sz2;
            }
            0
        };
        if comp.read_names_included && read_name(&mut cr, s, log) != 0 {
            return -1;
        }
        cr.mate_pos = 0;
        cr.mate_line = -1;
        cr.mate_ref_id = -1;
        cr.explicit_tlen = i64::MIN;
        if has(C_CF) && cf & F_DETACHED != 0 {
            if has(C_MF) {
                if dec_int!(MF, cr.mate_flags) != 0 {
                    return -1;
                }
            } else {
                cr.mate_flags = 0;
            }
            if !comp.read_names_included && read_name(&mut cr, s, log) != 0 {
                return -1;
            }
            if has(C_NS) {
                if dec_int!(NS, cr.mate_ref_id) != 0 {
                    return -1;
                }
                if cr.mate_ref_id < -1 || cr.mate_ref_id >= nref_hdr {
                    log.error(
                        "cram_decode_slice",
                        format!("Requested unknown mate reference ID {}", cr.mate_ref_id),
                    );
                    return -1;
                }
            }
            if has(C_NP) {
                let _ = codec!(NP);
                if ctx.major < 4 {
                    let mut v = 0;
                    let r = dec_int!(NP, v);
                    cr.mate_pos = i64::from(v);
                    if r != 0 {
                        return -1;
                    }
                }
            }
            if has(C_TS) {
                let _ = codec!(TS);
                if decode_tlen(ctx.major, comp, s, &mut cr.tlen, log) != 0 {
                    return -1;
                }
            } else {
                cr.tlen = i64::MIN;
            }
        } else if has(C_CF) && cf & F_MATE_DOWNSTREAM != 0 {
            if has(C_NF) {
                if dec_int!(NF, cr.mate_line) != 0 {
                    return -1;
                }
                cr.mate_line = cr.mate_line.wrapping_add(rec + 1);
                cr.mate_ref_id = -1;
                cr.tlen = i64::MIN;
                cr.mate_pos = 0;
            } else {
                cr.mate_flags = 0;
                cr.tlen = i64::MIN;
            }
            if cf & F_EXPLICIT_TLEN != 0 {
                if has(C_TS) {
                    if decode_tlen(ctx.major, comp, s, &mut cr.explicit_tlen, log) != 0 {
                        return -1;
                    }
                } else {
                    cr.mate_flags = 0;
                    cr.tlen = i64::MIN;
                }
            }
        } else if has(C_CF) && cf & F_EXPLICIT_TLEN != 0 {
            if has(C_TS) {
                if decode_tlen(ctx.major, comp, s, &mut cr.explicit_tlen, log) != 0 {
                    return -1;
                }
            } else {
                cr.mate_flags = 0;
                cr.tlen = i64::MIN;
            }
        } else {
            cr.mate_flags = 0;
            cr.tlen = i64::MIN;
        }
        let (mut has_md, mut has_nm) = (0i64, 0i64);
        if decode_aux(comp, &mut quick, s, &mut cr, &mut has_md, &mut has_nm, log) != 0 {
            return -1;
        }
        // The qualities of the whole read are the next bytes of a block, in the order asked
        // for: they are used where they lie
        let quals_lie = cf & F_PRESERVE_QUAL != 0
            && has(C_CF)
            && has(C_QS)
            && has(C_RL)
            && comp.qs_seq_orient
            && matches!(quick.ds[QS], Quick::Bytes(_));
        if has(C_RL) {
            // BLOCK_GROW: a length that a zero-bit codec gives costs the file nothing, so a
            // failed allocation is an answer here, not the end of the program (ledger D15)
            let len = cr.len as usize;
            if no_bases {
                (cr.seq, cr.qual) = (0, 0);
                for v in [&mut s.seqs, &mut s.quals] {
                    if v.len() < len {
                        let more = len - v.len();
                        if !room::grow(v, more) {
                            return no_memory(log);
                        }
                        v.resize(len, 0);
                    }
                }
            } else {
                if !room::grow(&mut s.seqs, len) || !(quals_lie || room::grow(&mut s.quals, len)) {
                    return no_memory(log);
                }
                cr.seq = s.seqs.len();
                s.seqs
                    .resize(cr.seq + len, if s.rf.is_none() { b'=' } else { 0 });
                cr.qual = s.quals.len();
                if !quals_lie {
                    s.quals.resize(cr.qual + len, 0);
                }
            }
        }
        if bf & BAM_FUNMAP == 0 {
            if has(C_AP) && cr.apos <= 0 {
                log.error(
                    "cram_decode_slice",
                    format!(
                        "Read has alignment position {} but no unmapped flag",
                        cr.apos
                    ),
                );
                return -1;
            }
            if ds & (C_SEQ | C_MQ) != 0 {
                let rlen = refs.hdr_len(cr.ref_id);
                let hdr = (rlen, worker);
                // the reference is out of the slice while the read is made from it
                let rf = s.rf.take();
                let ds = (&quick.ds, quals_lie, no_bases);
                let md = (has_md, has_nm);
                let r = decode_seq(hdr, comp, ds, rf.as_ref(), s, &mut cr, cf, md, log);
                s.rf = rf;
                if r != 0 {
                    return -1;
                }
            } else {
                cr.cigar = 0;
                cr.ncigar = 0;
                cr.aend = cr.apos;
                cr.mqual = 0;
            }
        } else {
            let mut out_sz2 = cr.len;
            cr.cigar = 0;
            cr.ncigar = 0;
            cr.aend = cr.apos;
            cr.mqual = 0;
            if has(C_BA) && cr.len != 0 {
                let c = codec!(BA);
                let (a, n) = (cr.seq, cr.len as usize);
                let Some(dst) = s.seqs.get_mut(a..a + n) else {
                    return -1;
                };
                if c.decode(&mut s.sb, Out::Bytes(Some(dst)), &mut out_sz2, log) != 0 {
                    return -1;
                }
            }
            if has(C_CF) && cf & F_PRESERVE_QUAL != 0 {
                out_sz2 = cr.len;
                if quals_lie {
                    let n = cr.len as usize;
                    if let Some((bi, from)) = quick.ds[QS].bytes(n, &mut s.sb) {
                        (cr.qual, cr.qual_src) = (from, bi as u32 + 1);
                    } else if codec!(QS).decode(&mut s.sb, Out::Bytes(None), &mut out_sz2, log) != 0
                    {
                        return -1;
                    }
                } else if has(C_QS) && cr.len >= 0 {
                    let c = codec!(QS);
                    let (a, n) = (cr.qual, cr.len as usize);
                    let Some(dst) = s.quals.get_mut(a..a + n) else {
                        return -1;
                    };
                    if c.decode(&mut s.sb, Out::Bytes(Some(dst)), &mut out_sz2, log) != 0 {
                        return -1;
                    }
                }
            } else if has(C_RL) {
                let a = cr.qual;
                s.quals[a..a + cr.len as usize].fill(255);
            }
        }
        if !comp.qs_seq_orient && has(C_QS) && cr.flags & BAM_FREVERSE != 0 {
            let a = cr.qual;
            if let Some(q) = s.quals.get_mut(a..a + cr.len.max(0) as usize) {
                q.reverse();
            }
        }
        if !room::grow(&mut s.crecs, 1) {
            return no_memory(log);
        }
        s.crecs.push(cr);
    }
    0
}

/// C's failed `malloc` or `realloc` while a slice is decoded: the slice fails. C says
/// nothing; the port says why.
fn no_memory(log: &mut Log<'_>) -> i32 {
    log.error(
        "cram_decode_slice",
        "Not enough memory for the records this slice declares",
    );
    -1
}

/// `cram_decode_tlen`.
fn decode_tlen(major: u8, comp: &CompHdr, s: &mut Slice, tlen: &mut i64, log: &mut Log<'_>) -> i32 {
    let Some(c) = &comp.codecs[TS] else { return -1 };
    if major < 4 {
        let mut v: i32 = 0;
        let mut one = 1;
        let r = c.decode(&mut s.sb, Out::Int(&mut v), &mut one, log);
        *tlen = i64::from(v);
        return r;
    }
    0
}

fn aux_ele_size(t: u8) -> i32 {
    match t {
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        _ => 1,
    }
}

/// The quick ways to the values of a slice ([`super::quick`]).
struct Series<'c> {
    ds: [Quick; N_DS],
    /// The lines of the tag dictionary met so far; none are kept of a dictionary longer than
    /// [`MOST_LINES`].
    lines: Vec<Option<Vec<Tag<'c>>>>,
}

const MOST_LINES: usize = 4096;

impl<'c> Series<'c> {
    fn new(comp: &'c CompHdr, sb: &SliceBlocks) -> Self {
        let kept = if comp.tl.len() <= MOST_LINES {
            comp.tl.len()
        } else {
            0
        };
        let mut lines = Vec::new();
        lines.resize_with(kept, || None);
        Series {
            ds: std::array::from_fn(|i| Quick::of(comp.codecs[i].as_ref(), sb)),
            lines,
        }
    }
}

/// The tags of a dictionary line.
fn tags_of<'c>(comp: &'c CompHdr, tl: usize, sb: &SliceBlocks) -> Vec<Tag<'c>> {
    let (keys, _) = comp.tl[tl].as_chunks::<3>();
    keys.iter()
        .map(|&k| Tag::of(k, comp.tag_codec(k), sb))
        .collect()
}

/// `cram_decode_aux`.
#[allow(clippy::too_many_arguments)]
fn decode_aux<'c>(
    comp: &'c CompHdr,
    quick: &mut Series<'c>,
    s: &mut Slice,
    cr: &mut CramRecord,
    has_md: &mut i64,
    has_nm: &mut i64,
    log: &mut Log<'_>,
) -> i32 {
    let ds = s.data_series;
    cr.has_cg = 0;
    if ds & (C_TL | C_AUX) == 0 {
        cr.aux = 0;
        cr.aux_size = 0;
        return 0;
    }
    let Some(tlc) = &comp.codecs[TL] else {
        return -1;
    };
    let mut tl: i32 = 0;
    let mut one = 1;
    let r = match quick.ds[TL].int(&mut s.sb) {
        Some(v) => {
            tl = v;
            0
        }
        None => tlc.decode(&mut s.sb, Out::Int(&mut tl), &mut one, log),
    };
    if r != 0 || tl < 0 || tl as usize >= comp.tl.len() {
        return -1;
    }
    let tl = tl as usize;
    cr.aux_size = 0;
    cr.aux = s.aux.len();
    if ds & C_AUX == 0 {
        return 0;
    }
    let once;
    let tags = match quick.lines.get_mut(tl) {
        Some(line) => &*line.get_or_insert_with(|| tags_of(comp, tl, &s.sb)),
        None => {
            once = tags_of(comp, tl, &s.sb);
            &once
        }
    };
    for tag in tags {
        let t = tag.key;
        let star = if t[2] == b'*' { -1 } else { 1 };
        match tag.kind {
            Kind::Md => *has_md = (s.aux.len() as i64 + 3) * star,
            Kind::Nm => *has_nm = (s.aux.len() as i64 + 3) * star,
            Kind::Cg => cr.has_cg = 1,
            Kind::Plain | Kind::Flags => {}
        }
        if tag.kind != Kind::Flags
            && let Some(n) = tag.append(&mut s.sb, &mut s.aux)
        {
            cr.aux_size += n + 3;
            if s.aux.len() > 1 << 31 {
                log.error("cram_decode_aux", "CRAM->BAM aux block size overflow");
                return -1;
            }
            continue;
        }
        let Some(c) = tag.codec else {
            return -1;
        };
        if !room::grow(&mut s.aux, t.len()) {
            return no_memory(log);
        }
        s.aux.extend_from_slice(&t);
        let mut out_sz: i32 = 1;
        if matches!(
            c.encoding(),
            super::codecs::E_BYTE_ARRAY_LEN | super::codecs::E_BYTE_ARRAY_STOP
        ) {
            out_sz *= aux_ele_size(t[2]);
        }
        if c.decode(&mut s.sb, Out::Block(&mut s.aux), &mut out_sz, log) != 0 {
            return -1;
        }
        cr.aux_size += out_sz + 3;
        if &t == b"cFC" && out_sz == 1 {
            let cf = *s.aux.last().unwrap_or(&0);
            let n = s.aux.len() - 4;
            s.aux.truncate(n);
            cr.aux_size -= 4;
            if cf & 1 != 0 && *has_md == 0 {
                *has_md = 1;
            }
            if cf & 2 != 0 && *has_nm == 0 {
                *has_nm = 1;
            }
        }
        if s.aux.len() > 1 << 31 {
            log.error("cram_decode_aux", "CRAM->BAM aux block size overflow");
            return -1;
        }
    }
    0
}

/// `BLOCK_APPEND_UINT`.
#[inline]
fn append_uint(v: &mut Vec<u8>, i: i32) {
    push_decimal(v, i as u32);
}

/// Which of its two warnings `cram_decode_seq` has given.
struct Whinged([std::sync::atomic::AtomicBool; 2]);

impl Whinged {
    const fn none() -> Self {
        Self([const { std::sync::atomic::AtomicBool::new(false) }; 2])
    }

    /// Was it given before? `worker`: it is not given now either.
    fn before(&self, which: usize, worker: bool) -> bool {
        use std::sync::atomic::Ordering::Relaxed;
        if worker {
            self.0[which].load(Relaxed)
        } else {
            self.0[which].swap(true, Relaxed)
        }
    }
}

#[cfg(not(test))]
static WHINGED: Whinged = Whinged::none();

// the unit tests are many runs in one process, side by side: each reader has its own
#[cfg(test)]
thread_local!(static WHINGED: Whinged = const { Whinged::none() });

/// A test begins what is a run of its own.
#[cfg(test)]
pub(super) fn a_new_run() {
    WHINGED.with(|w| {
        for f in &w.0 {
            f.store(false, std::sync::atomic::Ordering::Relaxed);
        }
    });
}

/// Once in a run. What a worker says is never heard: it leaves the once to the reader, who
/// then decodes the slice.
fn whinge(which: usize, worker: bool, log: &mut Log<'_>) {
    #[cfg(not(test))]
    let said = WHINGED.before(which, worker);
    #[cfg(test)]
    let said = WHINGED.with(|w| w.before(which, worker));
    if !said {
        log.warning(
            "cram_decode_seq",
            "Ref pos outside of ref sequence boundary",
        );
    }
}

/// `cram_decode_seq`. `rlen_hdr`: `bfd->ref[cr->ref_id].len`; `worker`: this is a worker
/// thread; `rf`: `s->ref`, which `s` does not have meanwhile; `quals_lie`: the qualities of
/// the read are the next bytes of the QS block and get no room of their own, unless a
/// feature writes one (or `no_bases`: there is room for them already).
#[allow(clippy::too_many_arguments)]
fn decode_seq(
    (rlen_hdr, worker): (i64, bool),
    comp: &CompHdr,
    (quick, quals_lie, no_bases): (&[Quick; N_DS], bool, bool),
    rf: Option<&RefView>,
    s: &mut Slice,
    cr: &mut CramRecord,
    cf: i32,
    (has_md, mut has_nm): (i64, i64),
    log: &mut Log<'_>,
) -> i32 {
    let ds = s.data_series;
    let has = |bit: u32| ds & bit != 0;
    let mut prev_pos: i32 = 0;
    let mut seq_pos: i32 = 1;
    let mut cig_len: u32 = 0;
    let mut ref_pos: i64 = cr.apos;
    let mut cig_op = CMATCH;
    let mut nm: u32 = 0;
    let mut md_dist: i32 = 0;
    let mut orig_aux = 0usize;
    let do_md = s.decode_md != 0;
    let have_ref = rf.is_some() && cr.ref_id >= 0;
    let mut decode_md = have_ref && ((do_md && has_md == 0) || has_md < 0);
    let mut decode_nm = have_ref && ((do_md && has_nm == 0) || has_nm < 0);
    let len = cr.len;
    let (seq0, mut qual0) = (cr.seq, cr.qual);
    let mut no_quals = quals_lie && !no_bases;
    // a feature writes a quality of its own, which those of the whole read will replace
    macro_rules! quals_room {
        () => {
            if no_quals {
                qual0 = s.quals.len();
                if !room::grow(&mut s.quals, len as usize) {
                    return no_memory(log);
                }
                s.quals.resize(qual0 + len as usize, 0);
                no_quals = false;
            }
        };
    }
    if has(C_QS) && cf & F_PRESERVE_QUAL == 0 {
        s.quals[qual0..qual0 + len as usize].fill(255);
    }
    if cr.cram_flags & F_NO_SEQ != 0 {
        decode_md = false;
        decode_nm = false;
    }
    if decode_md {
        orig_aux = s.aux.len();
        if has_md == 0 {
            s.aux.extend_from_slice(b"MDZ");
        }
    }
    let mut fnum: i32 = 0;
    if has(C_FN) {
        if let Some(v) = quick[FN].int(&mut s.sb) {
            fnum = v;
        } else {
            let Some(c) = &comp.codecs[FN] else { return -1 };
            let mut one = 1;
            let r = c.decode(&mut s.sb, Out::Int(&mut fnum), &mut one, log);
            if r != 0 {
                return r;
            }
        }
    }
    ref_pos -= 1;
    cr.cigar = s.cigar.len();
    let (ref_start, ref_end) = (s.ref_start, s.ref_end);
    let refb = |k: i64| rf.and_then(|r| r.get(k));
    // whether these bases of the reference, the `k`th on, may have an `N`
    let no_n = s.no_n;
    let has_n = |bases: &[u8], k: i64| !(no_n && k >= 0) && find_byte(bases, b'N').is_some();
    macro_rules! flush_unless {
        ($op:expr) => {
            if cig_len != 0 && cig_op != $op {
                s.cigar.push((cig_len << 4) + cig_op);
                cig_len = 0;
            }
        };
    }
    // C's `realloc` of the CIGAR and `BLOCK_GROW` of the MD text: more than one feature (or
    // the end of the record) adds, and `$n` bytes of the reference. The number of features
    // is a count of the file that can cost it no bytes (ledger D15)
    macro_rules! room_for {
        ($n:expr) => {
            if !room::grow(&mut s.cigar, 8) || !room::grow(&mut s.aux, 128 + $n) {
                return no_memory(log);
            }
        };
    }
    room_for!(0);
    macro_rules! beyond_slice {
        () => {{
            log.error(
                "cram_decode_seq",
                "CRAM CIGAR extends beyond slice reference extents",
            );
            return -1;
        }};
    }
    macro_rules! seq_slice {
        ($from:expr, $n:expr) => {
            match s.seqs.get_mut(seq0 + $from..seq0 + $from + $n) {
                Some(x) => x,
                None => {
                    ref_outside(log);
                    return -1;
                }
            }
        };
    }
    let mut skip_cigar = !has(C_FC | C_FP);
    if !skip_cigar && fnum != 0 {
        if has(C_FC) && comp.codecs[FC].is_none() {
            return -1;
        }
        if has(C_FP) && comp.codecs[FP].is_none() {
            return -1;
        }
    }
    let mut f = 0;
    while !skip_cigar && f < fnum {
        f += 1;
        room_for!(0);
        let mut pos: i32 = 0;
        let mut op: u8 = 0;
        if has(C_FC) {
            if let Some(b) = quick[FC].byte(&mut s.sb) {
                op = b;
            } else {
                let c = comp.codecs[FC].as_ref().unwrap_or_else(|| unreachable!());
                let mut one = 1;
                let mut b = [0u8; 1];
                let r = c.decode(&mut s.sb, Out::Bytes(Some(&mut b)), &mut one, log);
                if r != 0 {
                    return r;
                }
                op = b[0];
            }
        }
        if !has(C_FP) {
            continue;
        }
        if let Some(v) = quick[FP].int(&mut s.sb) {
            pos = v;
        } else {
            let c = comp.codecs[FP].as_ref().unwrap_or_else(|| unreachable!());
            let mut one = 1;
            let r = c.decode(&mut s.sb, Out::Int(&mut pos), &mut one, log);
            if r != 0 {
                return r;
            }
        }
        pos = pos.wrapping_add(prev_pos);
        if pos <= 0 {
            log.error(
                "cram_decode_seq",
                format!("Feature position {pos} before start of read"),
            );
            return -1;
        }
        if len != 0 && pos > len {
            let valid_end = if matches!(op, b'N' | b'P' | b'H' | b'D') {
                len + 1
            } else {
                len
            };
            if pos > valid_end {
                log.error(
                    "cram_decode_seq",
                    format!("Feature position {pos} after end of read"),
                );
                return -1;
            }
        }
        if pos > seq_pos {
            let frag = pos - seq_pos;
            if have_ref {
                if ref_pos + i64::from(frag) > rlen_hdr {
                    whinge(0, worker, log);
                    let rlen = (rlen_hdr - ref_pos) as i32;
                    if rlen > 0 {
                        if ref_pos + i64::from(rlen) > ref_end {
                            beyond_slice!();
                        }
                        if len != 0 {
                            let k = ref_pos - ref_start + 1;
                            let Some(src) = rf.and_then(|r| r.slice(k, i64::from(rlen))) else {
                                ref_outside(log);
                                return -1;
                            };
                            seq_slice!((seq_pos - 1) as usize, rlen as usize).copy_from_slice(src);
                            if frag - rlen > 0 {
                                seq_slice!((seq_pos - 1 + rlen) as usize, (frag - rlen) as usize)
                                    .fill(b'N');
                            }
                        }
                    } else if len != 0 {
                        let n = (len - seq_pos + 1).max(0) as usize;
                        seq_slice!((seq_pos - 1) as usize, n).fill(b'N');
                    }
                    if md_dist >= 0 {
                        md_dist = md_dist.wrapping_add(frag);
                    }
                } else {
                    if ref_pos + i64::from(frag) > ref_end {
                        beyond_slice!();
                    }
                    let k = ref_pos - ref_start + 1;
                    let Some(refp) = rf.and_then(|r| r.slice(k, i64::from(frag))) else {
                        ref_outside(log);
                        return -1;
                    };
                    if decode_md || decode_nm {
                        if has_n(refp, k) {
                            for &base in refp {
                                if base == b'N' {
                                    if decode_md {
                                        append_uint(&mut s.aux, md_dist);
                                        s.aux.push(b'N');
                                        md_dist = 0;
                                    }
                                    nm = nm.wrapping_add(1);
                                } else {
                                    md_dist = md_dist.wrapping_add(1);
                                }
                            }
                        } else {
                            md_dist = md_dist.wrapping_add(frag);
                        }
                    }
                    if len != 0 {
                        seq_slice!((seq_pos - 1) as usize, frag as usize).copy_from_slice(refp);
                    }
                }
            }
            flush_unless!(CMATCH);
            cig_op = CMATCH;
            cig_len = cig_len.wrapping_add(frag as u32);
            ref_pos += i64::from(frag);
            seq_pos = pos;
        }
        prev_pos = pos;
        if !has(C_FC) {
            skip_cigar = true;
            break;
        }
        // the decode target of the byte-array features: seq[pos-1..] or C's NULL
        let tail = |pos: i32| -> usize { (len - (pos - 1)).max(0) as usize };
        match op {
            b'S' => {
                let mut out_sz2: i32 = if len != 0 { len - (pos - 1) } else { 1 };
                let mut have_sc = false;
                if cig_len != 0 {
                    s.cigar.push((cig_len << 4) + cig_op);
                    cig_len = 0;
                }
                let mut r = 0;
                if has(C_SC) {
                    if let Some(c) = &comp.codecs[SC] {
                        let dst = if len != 0 {
                            Some(seq_slice!((pos - 1) as usize, tail(pos)))
                        } else {
                            None
                        };
                        r = c.decode(&mut s.sb, Out::Bytes(dst), &mut out_sz2, log);
                    } else {
                        if len != 0 {
                            seq_slice!((pos - 1) as usize, 1)[0] = b'N';
                        }
                        out_sz2 = 1;
                    }
                    have_sc = true;
                }
                if have_sc {
                    if r != 0 {
                        return r;
                    }
                    s.cigar.push(((out_sz2 as u32) << 4) + CSOFT_CLIP);
                    cig_op = CSOFT_CLIP;
                    seq_pos = seq_pos.wrapping_add(out_sz2);
                }
            }
            b'X' => {
                flush_unless!(CMATCH);
                if has(C_BS) {
                    let mut b = [0u8; 1];
                    if let Some(v) = quick[BS].byte(&mut s.sb) {
                        b[0] = v;
                    } else {
                        let Some(c) = &comp.codecs[BS] else { return -1 };
                        let mut one = 1;
                        if c.decode(&mut s.sb, Out::Bytes(Some(&mut b)), &mut one, log) != 0 {
                            return -1;
                        }
                    }
                    let base = usize::from(b[0]);
                    if base > 3 {
                        log.error(
                            "cram_decode_seq",
                            format!(
                                "CRAM substitution code {base} is outside the substitution \
                                 matrix (htslib 1.25 reads outside it here); refused"
                            ),
                        );
                        return -1;
                    }
                    if cr.ref_id < 0 || ref_pos >= rlen_hdr || rf.is_none() {
                        if pos - 1 < len {
                            seq_slice!((pos - 1) as usize, 1)[0] = comp.sub_matrix[4][base];
                        }
                        if decode_md || decode_nm {
                            if md_dist >= 0 && decode_md {
                                append_uint(&mut s.aux, md_dist);
                            }
                            md_dist = -1;
                            nm = nm.wrapping_sub(1);
                        }
                    } else {
                        let ref_call = if ref_pos < ref_end {
                            match refb(ref_pos - ref_start + 1) {
                                Some(x) => x,
                                None => {
                                    ref_outside(log);
                                    return -1;
                                }
                            }
                        } else {
                            b'N'
                        };
                        if pos - 1 < len {
                            seq_slice!((pos - 1) as usize, 1)[0] =
                                comp.sub_matrix[l1(ref_call)][base];
                        }
                        if decode_md {
                            append_uint(&mut s.aux, md_dist);
                            s.aux.push(ref_call);
                            md_dist = 0;
                        }
                    }
                }
                cig_op = CMATCH;
                nm = nm.wrapping_add(1);
                cig_len = cig_len.wrapping_add(1);
                seq_pos += 1;
                ref_pos += 1;
            }
            b'D' => {
                flush_unless!(CDEL);
                if has(C_DL) {
                    let Some(c) = &comp.codecs[DL] else { return -1 };
                    let mut i32v: i32 = 0;
                    let mut one = 1;
                    let r = c.decode(&mut s.sb, Out::Int(&mut i32v), &mut one, log);
                    if r != 0 {
                        return r;
                    }
                    if i32v < 0 {
                        beyond_slice!();
                    }
                    if decode_md || decode_nm {
                        if ref_pos + i64::from(i32v) > ref_end {
                            beyond_slice!();
                        }
                        if md_dist >= 0 && decode_md {
                            append_uint(&mut s.aux, md_dist);
                        }
                        if ref_pos + i64::from(i32v) <= rlen_hdr {
                            if decode_md {
                                s.aux.push(b'^');
                                let Some(src) = rf.and_then(|r| {
                                    r.slice(ref_pos - ref_start + 1, i64::from(i32v))
                                }) else {
                                    ref_outside(log);
                                    return -1;
                                };
                                room_for!(src.len());
                                s.aux.extend_from_slice(src);
                                md_dist = 0;
                            }
                            nm = nm.wrapping_add(i32v as u32);
                        } else {
                            let dlen: u32;
                            if rlen_hdr >= ref_pos {
                                if decode_md {
                                    s.aux.push(b'^');
                                    let Some(src) = rf.and_then(|r| {
                                        r.slice(ref_pos - ref_start + 1, rlen_hdr - ref_pos)
                                    }) else {
                                        ref_outside(log);
                                        return -1;
                                    };
                                    room_for!(src.len());
                                    s.aux.extend_from_slice(src);
                                    s.aux.push(b'0');
                                }
                                dlen = (i32v as u32).wrapping_sub((rlen_hdr - ref_pos) as u32);
                                nm = nm.wrapping_add((i32v as u32).wrapping_sub(dlen));
                            }
                            md_dist = -1;
                        }
                    }
                    cig_op = CDEL;
                    cig_len = cig_len.wrapping_add(i32v as u32);
                    ref_pos += i64::from(i32v);
                }
            }
            b'I' => {
                let mut out_sz2: i32 = if len != 0 { len - (pos - 1) } else { 1 };
                flush_unless!(CINS);
                if has(C_IN) {
                    let Some(c) = &comp.codecs[IN] else { return -1 };
                    let dst = if len != 0 {
                        Some(seq_slice!((pos - 1) as usize, tail(pos)))
                    } else {
                        None
                    };
                    let r = c.decode(&mut s.sb, Out::Bytes(dst), &mut out_sz2, log);
                    if r != 0 {
                        return r;
                    }
                    cig_op = CINS;
                    cig_len = cig_len.wrapping_add(out_sz2 as u32);
                    seq_pos = seq_pos.wrapping_add(out_sz2);
                    nm = nm.wrapping_add(out_sz2 as u32);
                }
            }
            b'i' => {
                flush_unless!(CINS);
                if has(C_BA) {
                    let Some(c) = &comp.codecs[BA] else { return -1 };
                    let dst = if len != 0 {
                        Some(seq_slice!((pos - 1) as usize, 1))
                    } else {
                        None
                    };
                    let mut one = 1;
                    let r = c.decode(&mut s.sb, Out::Bytes(dst), &mut one, log);
                    if r != 0 {
                        return r;
                    }
                }
                cig_op = CINS;
                cig_len = cig_len.wrapping_add(1);
                seq_pos += 1;
                nm = nm.wrapping_add(1);
            }
            b'b' => {
                let mut blen: i32 = if len != 0 { len - (pos - 1) } else { 1 };
                flush_unless!(CMATCH);
                if has(C_BB) {
                    let Some(c) = &comp.codecs[BB] else { return -1 };
                    let dst = if len != 0 {
                        Some(seq_slice!((pos - 1) as usize, tail(pos)))
                    } else {
                        None
                    };
                    let r = c.decode(&mut s.sb, Out::Bytes(dst), &mut blen, log);
                    if r != 0 {
                        return r;
                    }
                    if decode_md || decode_nm {
                        if md_dist >= 0 && decode_md {
                            append_uint(&mut s.aux, md_dist);
                        }
                        let mut x = 0;
                        while x < blen {
                            if x != 0 && decode_md {
                                s.aux.push(b'0');
                            }
                            // C sets md_dist to -1 here; the 0 below overwrites it
                            if ref_pos + i64::from(x) >= rlen_hdr || rf.is_none() {
                                break;
                            }
                            if decode_md {
                                if ref_pos + i64::from(x) >= ref_end {
                                    beyond_slice!();
                                }
                                match refb(ref_pos + i64::from(x) - ref_start + 1) {
                                    Some(b) => s.aux.push(b),
                                    None => {
                                        ref_outside(log);
                                        return -1;
                                    }
                                }
                            }
                            x += 1;
                        }
                        nm = nm.wrapping_add(x as u32);
                        md_dist = 0;
                    }
                }
                cig_op = CMATCH;
                cig_len = cig_len.wrapping_add(blen as u32);
                seq_pos = seq_pos.wrapping_add(blen);
                ref_pos += i64::from(blen);
            }
            b'q' => {
                let mut qlen: i32 = if len != 0 { len - (pos - 1) } else { 1 };
                flush_unless!(CMATCH);
                if has(C_QQ) {
                    let Some(c) = &comp.codecs[QQ] else { return -1 };
                    quals_room!();
                    if has(C_QS) && cf & F_PRESERVE_QUAL == 0 && len > 0 && s.quals[qual0] == 255 {
                        s.quals[qual0..qual0 + len as usize].fill(30);
                    }
                    let dst = if len != 0 {
                        match s
                            .quals
                            .get_mut(qual0 + (pos - 1) as usize..qual0 + len as usize)
                        {
                            Some(x) => Some(x),
                            None => {
                                ref_outside(log);
                                return -1;
                            }
                        }
                    } else {
                        None
                    };
                    let r = c.decode(&mut s.sb, Out::Bytes(dst), &mut qlen, log);
                    if r != 0 {
                        return r;
                    }
                }
                cig_op = CMATCH;
            }
            b'B' => {
                flush_unless!(CMATCH);
                let mut r = 0;
                if has(C_BA) {
                    let Some(c) = &comp.codecs[BA] else { return -1 };
                    let dst = if len != 0 {
                        Some(seq_slice!((pos - 1) as usize, 1))
                    } else {
                        None
                    };
                    let mut one = 1;
                    r |= c.decode(&mut s.sb, Out::Bytes(dst), &mut one, log);
                    if decode_md || decode_nm {
                        if md_dist >= 0 && decode_md {
                            append_uint(&mut s.aux, md_dist);
                        }
                        if ref_pos >= rlen_hdr || rf.is_none() {
                            md_dist = -1;
                        } else {
                            if decode_md {
                                if ref_pos >= ref_end {
                                    beyond_slice!();
                                }
                                match refb(ref_pos - ref_start + 1) {
                                    Some(b) => s.aux.push(b),
                                    None => {
                                        ref_outside(log);
                                        return -1;
                                    }
                                }
                            }
                            nm = nm.wrapping_add(1);
                            md_dist = 0;
                        }
                    }
                }
                if has(C_QS) {
                    let Some(c) = &comp.codecs[QS] else { return -1 };
                    quals_room!();
                    if cf & F_PRESERVE_QUAL == 0 && len > 0 && s.quals[qual0] == 255 {
                        s.quals[qual0..qual0 + len as usize].fill(30);
                    }
                    let dst = if len != 0 {
                        match s
                            .quals
                            .get_mut(qual0 + (pos - 1) as usize..qual0 + pos as usize)
                        {
                            Some(x) => Some(x),
                            None => {
                                ref_outside(log);
                                return -1;
                            }
                        }
                    } else {
                        None
                    };
                    let mut one = 1;
                    r |= c.decode(&mut s.sb, Out::Bytes(dst), &mut one, log);
                }
                if r != 0 {
                    return -1;
                }
                cig_op = CMATCH;
                cig_len = cig_len.wrapping_add(1);
                seq_pos += 1;
                ref_pos += 1;
            }
            b'Q' => {
                if has(C_QS) {
                    let Some(c) = &comp.codecs[QS] else { return -1 };
                    quals_room!();
                    if cf & F_PRESERVE_QUAL == 0 && len > 0 && s.quals[qual0] == 255 {
                        s.quals[qual0..qual0 + len as usize].fill(30);
                    }
                    let dst = if len != 0 {
                        match s
                            .quals
                            .get_mut(qual0 + (pos - 1) as usize..qual0 + pos as usize)
                        {
                            Some(x) => Some(x),
                            None => {
                                ref_outside(log);
                                return -1;
                            }
                        }
                    } else {
                        None
                    };
                    let mut one = 1;
                    if c.decode(&mut s.sb, Out::Bytes(dst), &mut one, log) != 0 {
                        return -1;
                    }
                }
            }
            b'H' | b'P' | b'N' => {
                let (cop, dsi, bit) = match op {
                    b'H' => (CHARD_CLIP, HC, C_HC),
                    b'P' => (CPAD, PD, C_PD),
                    _ => (CREF_SKIP, RS, C_RS),
                };
                flush_unless!(cop);
                if has(bit) {
                    let Some(c) = &comp.codecs[dsi] else {
                        return -1;
                    };
                    let mut i32v: i32 = 0;
                    let mut one = 1;
                    let r = c.decode(&mut s.sb, Out::Int(&mut i32v), &mut one, log);
                    if r != 0 {
                        return r;
                    }
                    if i32v < 0 {
                        beyond_slice!();
                    }
                    cig_op = cop;
                    cig_len = cig_len.wrapping_add(i32v as u32);
                    if op == b'N' {
                        ref_pos += i64::from(i32v);
                    }
                }
            }
            _ => {
                let mut m = b"Unknown feature code '".to_vec();
                m.push(op);
                m.push(b'\'');
                log.error("cram_decode_seq", m);
                return -1;
            }
        }
    }
    if !skip_cigar && has(C_FN) && len >= seq_pos {
        let rest = len - seq_pos + 1;
        if have_ref {
            if ref_pos + i64::from(rest) > rlen_hdr {
                whinge(1, worker, log);
                let rlen = (rlen_hdr - ref_pos) as i32;
                if rlen > 0 {
                    if ref_pos + i64::from(rlen) > ref_end {
                        beyond_slice!();
                    }
                    if seq_pos - 1 + rlen < len {
                        let Some(src) =
                            rf.and_then(|r| r.slice(ref_pos - ref_start + 1, i64::from(rlen)))
                        else {
                            ref_outside(log);
                            return -1;
                        };
                        seq_slice!((seq_pos - 1) as usize, rlen as usize).copy_from_slice(src);
                    }
                    if rest - rlen > 0 {
                        seq_slice!((seq_pos - 1 + rlen) as usize, (rest - rlen) as usize)
                            .fill(b'N');
                    }
                } else if rest > 0 {
                    seq_slice!((seq_pos - 1) as usize, rest as usize).fill(b'N');
                }
                if md_dist >= 0 {
                    md_dist = md_dist.wrapping_add(rest);
                }
            } else {
                if rest > 0 {
                    if ref_pos + i64::from(rest) > ref_end {
                        beyond_slice!();
                    }
                    let j = ref_pos - ref_start + 1;
                    let Some(src) = rf.and_then(|r| r.slice(j, i64::from(rest))) else {
                        ref_outside(log);
                        return -1;
                    };
                    if decode_md || decode_nm {
                        match has_n(src, j).then(|| find_byte(src, b'N').unwrap_or(0)) {
                            None => md_dist = md_dist.wrapping_add(rest),
                            Some(n0) => {
                                md_dist = md_dist.wrapping_add(n0 as i32);
                                for &base in &src[n0..] {
                                    if base == b'N' {
                                        if decode_md {
                                            append_uint(&mut s.aux, md_dist);
                                            s.aux.push(b'N');
                                            md_dist = 0;
                                        }
                                        nm = nm.wrapping_add(1);
                                    } else {
                                        md_dist = md_dist.wrapping_add(1);
                                    }
                                }
                            }
                        }
                    }
                    seq_slice!((seq_pos - 1) as usize, rest as usize).copy_from_slice(src);
                }
                ref_pos += i64::from(rest);
            }
        } else if cr.ref_id >= 0 {
            ref_pos += i64::from(rest);
        }
        flush_unless!(CMATCH);
        cig_op = CMATCH;
        cig_len = cig_len.wrapping_add(rest as u32);
    }
    // skip_cigar:
    if has(C_FN) && decode_md && md_dist >= 0 {
        append_uint(&mut s.aux, md_dist);
    }
    if cig_len != 0 {
        s.cigar.push((cig_len << 4) + cig_op);
    }
    cr.ncigar = (s.cigar.len() - cr.cigar) as u32;
    cr.aend = if ref_pos > cr.apos { ref_pos } else { cr.apos };
    let mut r = 0;
    if has(C_MQ) {
        if let Some(v) = quick[MQ].int(&mut s.sb) {
            cr.mqual = v;
        } else {
            let Some(c) = &comp.codecs[MQ] else { return -1 };
            let mut one = 1;
            r |= c.decode(&mut s.sb, Out::Int(&mut cr.mqual), &mut one, log);
        }
    } else {
        cr.mqual = 40;
    }
    if has(C_QS) && cf & F_PRESERVE_QUAL != 0 {
        let mut out_sz2 = len;
        let Some(c) = &comp.codecs[QS] else { return -1 };
        if quals_lie {
            if let Some((bi, from)) = quick[QS].bytes(len as usize, &mut s.sb) {
                (cr.qual, cr.qual_src) = (from, bi as u32 + 1);
            } else {
                r |= c.decode(&mut s.sb, Out::Bytes(None), &mut out_sz2, log);
            }
        } else {
            let dst = &mut s.quals[qual0..qual0 + len as usize];
            r |= c.decode(&mut s.sb, Out::Bytes(Some(dst)), &mut out_sz2, log);
        }
    }
    if cr.cram_flags & F_NO_SEQ != 0 {
        cr.len = 0;
    }
    if decode_md {
        s.aux.push(0);
        let sz = s.aux.len() - orig_aux;
        if has_md < 0 {
            let at = (-has_md) as usize;
            if at > orig_aux {
                ref_outside(log);
                return -1;
            }
            let md: Vec<u8> = s.aux[orig_aux..].to_vec();
            s.aux.truncate(orig_aux);
            s.aux.splice(at..at, md);
            if -has_nm > -has_md {
                has_nm -= sz as i64;
            }
        }
        cr.aux_size += sz as i32;
    }
    if decode_nm {
        if has_nm == 0 {
            s.aux.extend_from_slice(b"NM");
            if nm <= 255 {
                s.aux.push(b'C');
                s.aux.push(nm as u8);
                cr.aux_size += 4;
            } else if nm <= 65535 {
                s.aux.push(b'S');
                s.aux.extend_from_slice(&(nm as u16).to_le_bytes());
                cr.aux_size += 5;
            } else {
                s.aux.push(b'I');
                s.aux.extend_from_slice(&nm.to_le_bytes());
                cr.aux_size += 7;
            }
        } else {
            let at = (-has_nm) as usize;
            match s.aux.get_mut(at..at + 4) {
                Some(d) => d.copy_from_slice(&nm.to_le_bytes()),
                None => {
                    ref_outside(log);
                    return -1;
                }
            }
        }
    }
    r
}

/// `cram_decode_slice_xref`: 0, or -1 on a broken mate chain.
fn decode_slice_xref(s: &mut Slice, required_fields: i32, log: &mut Log<'_>) -> i32 {
    let n = s.crecs.len();
    if required_fields & (SAM_RNEXT | SAM_PNEXT | SAM_TLEN) == 0 {
        for cr in &mut s.crecs {
            cr.tlen = 0;
            cr.mate_pos = 0;
            cr.mate_ref_id = -1;
        }
        return 0;
    }
    let num = s.hdr.num_records;
    for rec in 0..n {
        let ml = s.crecs[rec].mate_line;
        if ml >= 0 {
            if ml < num && (ml as usize) < n {
                if s.crecs[rec].tlen == i64::MIN {
                    let id1 = rec;
                    let mut id2 = rec;
                    let mut aleft = s.crecs[rec].apos;
                    let mut aright = s.crecs[rec].aend;
                    let mut refi = s.crecs[rec].ref_id;
                    let (mut left_cnt, mut right_cnt) = (0, 0);
                    loop {
                        let c2 = &s.crecs[id2];
                        if aleft > c2.apos {
                            aleft = c2.apos;
                            left_cnt = 1;
                        } else if aleft == c2.apos {
                            left_cnt += 1;
                        }
                        if aright < c2.aend {
                            aright = c2.aend;
                            right_cnt = 1;
                        } else if aright == c2.aend {
                            right_cnt += 1;
                        }
                        if c2.mate_line == -1 {
                            s.crecs[id2].mate_line = rec as i32;
                            break;
                        }
                        let m = c2.mate_line;
                        if i64::from(m) <= id2 as i64 || m >= num || m as usize >= n {
                            return -1;
                        }
                        id2 = m as usize;
                        if s.crecs[id2].ref_id != refi {
                            refi = -1;
                        }
                        if id2 == id1 {
                            break;
                        }
                    }
                    if refi == -1 {
                        s.crecs[id1].tlen = 0;
                        let mut k = s.crecs[id1].mate_line as usize;
                        while k != id1 {
                            s.crecs[k].tlen = 0;
                            k = s.crecs[k].mate_line as usize;
                        }
                    } else {
                        let mut tlen = aright - aleft + 1;
                        let c1 = &s.crecs[id1];
                        if c1.apos == aleft && (c1.aend < aright || left_cnt <= 1) {
                            s.crecs[id1].tlen = tlen;
                            tlen = -tlen;
                        } else if c1.apos == aleft
                            && c1.aend == aright
                            && left_cnt > 1
                            && right_cnt > 1
                        {
                            if c1.flags & BAM_FREAD1 != 0 {
                                s.crecs[id1].tlen = tlen;
                                tlen = -tlen;
                            } else {
                                s.crecs[id1].tlen = -tlen;
                            }
                        } else {
                            s.crecs[id1].tlen = -tlen;
                        }
                        let mut k = s.crecs[id1].mate_line as usize;
                        while k != id1 {
                            s.crecs[k].tlen = tlen;
                            k = s.crecs[k].mate_line as usize;
                        }
                    }
                }
                let ml = s.crecs[rec].mate_line as usize;
                let (mpos, mref, mflags) =
                    (s.crecs[ml].apos, s.crecs[ml].ref_id, s.crecs[ml].flags);
                let cr = &mut s.crecs[rec];
                cr.mate_pos = mpos;
                cr.mate_ref_id = mref;
                cr.flags |= BAM_FPAIRED;
                if mflags & BAM_FUNMAP != 0 {
                    cr.flags |= BAM_FMUNMAP;
                    cr.tlen = 0;
                }
                if cr.flags & BAM_FUNMAP != 0 {
                    cr.tlen = 0;
                }
                if mflags & BAM_FREVERSE != 0 {
                    cr.flags |= BAM_FMREVERSE;
                }
            } else {
                log.error(
                    "cram_decode_slice_xref",
                    format!("Mate line out of bounds: {ml} vs [0, {}]", num - 1),
                );
            }
        } else {
            let cr = &mut s.crecs[rec];
            if cr.mate_flags & 1 != 0 {
                cr.flags |= BAM_FPAIRED | BAM_FMREVERSE;
            }
            if cr.mate_flags & 2 != 0 {
                cr.flags |= BAM_FMUNMAP;
            }
            if cr.flags & BAM_FPAIRED == 0 {
                cr.mate_ref_id = -1;
            }
        }
        if s.crecs[rec].tlen == i64::MIN {
            s.crecs[rec].tlen = 0;
        }
    }
    for cr in &mut s.crecs {
        if cr.explicit_tlen != i64::MIN {
            cr.tlen = cr.explicit_tlen;
        }
    }
    0
}

impl std::fmt::Debug for RefView {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RefView").finish_non_exhaustive()
    }
}

impl std::fmt::Debug for Slice {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Slice").finish_non_exhaustive()
    }
}
