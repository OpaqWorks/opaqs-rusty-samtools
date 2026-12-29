//! The CRAM record encoder (htslib 1.25 `cram_encode.c`): records turned into CRAM
//! records and features (`process_one_read`, `cram_add_*`, `cram_encode_aux`), the slices
//! and containers they fill (`cram_encode_container`, `cram_encode_slice`,
//! `cram_encode_slice_read`, `cram_compress_slice`), and the compression and slice headers
//! (`cram_encode_compression_header`, `cram_encode_slice_header`).
//!
//! Where C would lose data without a word or read outside a buffer, the port differs and
//! says so at the place (ledger D17 for the losses, D4 for the reads): such a record is
//! refused with a message, or a mate pair C would chain is kept detached.

use super::bases::{same_bases, unpack};
use super::enc::{
    Ctx, EBlock, Enc, FqzInput, M_ARITH_PR0, M_ARITH_PR1, M_ARITH_PR9, M_ARITH_PR64, M_ARITH_PR128,
    M_ARITH_PR129, M_ARITH_PR192, M_ARITH_PR193, M_BZIP2, M_FQZ, M_FQZ_B, M_FQZ_C, M_FQZ_D, M_GZIP,
    M_GZIP_1, M_GZIP_RLE, M_LZMA, M_RANS_PR0, M_RANS_PR1, M_RANS_PR9, M_RANS_PR64, M_RANS_PR128,
    M_RANS_PR129, M_RANS_PR192, M_RANS_PR193, M_RANS0, M_RANS1, M_TOK3, M_TOKA, Metrics, Opt,
    Outlook, Stats, block_size, compress_block, itf8_put, ltf8_put,
};
use super::io::{COMPRESSION_HEADER, CORE, EXTERNAL, MAPPED_SLICE};
use super::quick::{FastMap, Names};
use super::refs::RefStore;
use crate::codecs::utils::find_byte;
use crate::header::SamHdr;
use crate::khash::{KhInt, KhStr};
use crate::log::{Errno, LOG_ERROR, Log};
use crate::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, cigar_type,
};
use crate::tpool::Pool;
use std::collections::HashMap;
use std::sync::Arc;

mod workers;
#[cfg(test)]
pub use workers::watch;
pub use workers::{Before, Encoded, Sent};

/// The bases the CIGAR of `b` uses (`bam_cigar2qlen`).
fn query_length(b: &Bam1) -> i64 {
    b.cigar_ops()
        .filter(|c| cigar_type(c & 0xf) & 1 != 0)
        .map(|c| i64::from(c >> 4))
        .sum()
}

// The data series (`enum cram_DS_ID`, cram_structs.h).
pub const DS_CORE: usize = 0;
pub const DS_REF: usize = 10;
pub const DS_RN: usize = 11;
pub const DS_QS: usize = 12;
pub const DS_IN: usize = 13;
pub const DS_SC: usize = 14;
pub const DS_BF: usize = 15;
pub const DS_CF: usize = 16;
pub const DS_AP: usize = 17;
pub const DS_RG: usize = 18;
pub const DS_MQ: usize = 19;
pub const DS_NS: usize = 20;
pub const DS_MF: usize = 21;
pub const DS_TS: usize = 22;
pub const DS_NP: usize = 23;
pub const DS_NF: usize = 24;
pub const DS_RL: usize = 25;
pub const DS_FN: usize = 26;
pub const DS_FC: usize = 27;
pub const DS_FP: usize = 28;
pub const DS_DL: usize = 29;
pub const DS_BA: usize = 30;
pub const DS_BS: usize = 31;
pub const DS_TL: usize = 32;
pub const DS_RI: usize = 33;
pub const DS_RS: usize = 34;
pub const DS_PD: usize = 35;
pub const DS_HC: usize = 36;
pub const DS_BB: usize = 37;
pub const DS_QQ: usize = 38;
pub const DS_TN: usize = 39;
pub const DS_BB_LEN: usize = 42;
pub const DS_END: usize = 47;

// `cram_record.cram_flags` (cram_structs.h:959-968).
const CF_PRESERVE_QUAL: u32 = 1;
const CF_DETACHED: u32 = 2;
const CF_MATE_DOWNSTREAM: u32 = 4;
const CF_NO_SEQ: u32 = 8;
const CF_MASK: u32 = 0x1f;
const CF_STATS_ADDED: u32 = 1 << 30;
const CF_DISCARD_NAME: u32 = 1 << 31;

// `cram_record.mate_flags`.
const M_REVERSE: i32 = 1;
const M_UNMAP: i32 = 2;

/// `CRAM_SUBST_MATRIX` as the preservation map stores it (`SM`, cram_encode.c:183-220).
const SM_BYTES: [u8; 5] = [0x1b, 0x87, 0x4b, 0x93, 0x1b];

/// `fd->L2`: A C G T as 0-3, N as 4, the rest 5.
fn l2(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        b'N' | b'n' => 4,
        _ => 5,
    }
}

/// `fd->cram_sub_matrix[ref & 0x1f][base & 0x1f]` as `cram_init_tables` fills it.
fn sub_code(r: u8, b: u8) -> u8 {
    const SUBST: &[u8; 20] = b"CGTNGTANCATNGCANACGT";
    let (ri, bi) = (r & 0x1f, b & 0x1f);
    if let Some(k) = b"ACGTN".iter().position(|&x| x & 0x1f == ri) {
        if let Some(j) = SUBST[4 * k..4 * k + 4].iter().position(|&x| x & 0x1f == bi) {
            return j as u8;
        }
        return if bi <= 20 { 3 } else { 4 };
    }
    match bi {
        1 => 0,
        3 => 1,
        7 => 2,
        20 => 3,
        _ => 4,
    }
}

/// One feature of a read (`cram_feature`): the fields the encoder writes.
#[derive(Debug, Clone, Copy, Default)]
struct Feature {
    code: u8,
    pos: i32,
    base: u8,
    len: i32,
    seq_idx: usize,
}

/// `cram_record` as the encoder fills it.
#[derive(Debug, Clone, Default)]
struct CRec {
    flags: i32,
    cram_flags: u32,
    len: i32,
    apos: i64,
    aend: i64,
    /// The end the decoder will compute (`cram_decode_seq`), for the D17 pairing check.
    dec_aend: i64,
    rg: i32,
    name_len: i32,
    mate_line: i32,
    ref_id: i32,
    mate_ref_id: i32,
    mate_pos: i64,
    tlen: i64,
    tl: i32,
    seq: usize,
    qual: usize,
    mqual: i32,
    feature: usize,
    nfeature: i32,
    mate_flags: i32,
    /// The tags the decoder makes for this record: [`MAKES_MD`], [`MAKES_NM`].
    made: u8,
    /// `c->ref_end`: the bases of its contig the read was compared with.
    limit: i64,
}

/// `CRec::made`: neither an `MD` tag nor the mark of a missing one (`cF:C`, bit 0) is stored.
const MAKES_MD: u8 = 1;
/// `CRec::made`: neither an `NM` tag nor the mark of a missing one (`cF:C`, bit 1) is stored.
const MAKES_NM: u8 = 2;

/// `cram_block_slice_hdr`.
#[derive(Debug, Clone, Default)]
pub struct SliceHdr {
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    pub record_counter: i64,
    pub num_blocks: i32,
    pub content_ids: Vec<i32>,
    pub ref_base_id: i32,
    pub md5: [u8; 16],
}

/// The blocks of a slice by data series, then those of its tags with their metrics, and how
/// they are to be compressed.
#[derive(Debug, Clone)]
struct RawBlocks {
    blocks: Vec<Option<EBlock>>,
    aux_m: Vec<Option<usize>>,
    num_blocks: usize,
    how: Methods,
}

/// What `cram_compress_slice` tries on the blocks of a slice.
#[derive(Debug, Clone)]
struct Methods {
    /// The series that get methods or a level of their own, in the order they are done.
    first: Vec<(usize, u32, i32)>,
    /// For the tags, and for the other series.
    method: u32,
    method_f: u32,
    core_too: bool,
    fqz: Arc<FqzInput>,
}

/// What it takes to write a container again without its reference.
#[derive(Debug)]
pub struct Again {
    c: Container,
    /// The record that cannot be read back.
    read: usize,
    /// The tags known before the container was encoded.
    tags_used: KhInt<usize>,
    n_tags: usize,
    /// The metrics as they were then, if the blocks were compressed at once.
    metrics: Option<(Vec<Metrics>, Vec<Metrics>)>,
}

/// `cram_slice` being filled.
#[derive(Debug, Clone, Default)]
pub struct Slice {
    pub hdr: SliceHdr,
    last_apos: i64,
    crecs: Vec<CRec>,
    features: Vec<Feature>,
    seqs_blk: Vec<u8>,
    qual_blk: Vec<u8>,
    name_blk: Vec<u8>,
    base_blk: Vec<u8>,
    soft_blk: Vec<u8>,
    /// `s->pair[2]`: name to `rnum | READ1 << 30 | READ2 << 31`.
    pair: [Names; 2],
    /// The tag blocks of this slice, with the metrics they are compressed with.
    aux_blocks: Vec<(EBlock, Option<usize>)>,
    /// The blocks before [`EncFd::finish_container`] compresses them.
    raw: Option<Box<RawBlocks>>,
    /// The written blocks (CORE first) and the slice header block.
    pub blocks: Vec<EBlock>,
    pub hdr_block: Option<EBlock>,
    /// The reference built from this slice's reads (`embed_ref=2`) and the 1-based position
    /// of its first byte. C keeps only the last slice's (ledger D4/D17: the port hashes and
    /// embeds each slice's own).
    own_ref: Option<(Arc<Vec<u8>>, i64)>,
    /// `CRAM_FLAG_DISCARD_NAME` of each record (`lossy_read_names`).
    discard: Vec<bool>,
    /// A slice of one contig in the form of a multi-reference one
    /// ([`EncFd::encode_container`]).
    one_contig: bool,
}

impl Slice {
    /// `cram_index_slice(fd, c, s, fp, cpos, spos, sz)` of a writer (`fd->mode == 'w'`):
    /// the `.crai` lines of this written slice appended to `out`. A slice on one reference
    /// is one line from its header; a multi-reference slice (`ref_seq_id` -2) is
    /// `cram_index_build_multiref` over the records in memory. 0, or C's -1 (a slice above
    /// `INT_MAX` bytes) and -2 (records that go back on one reference, after the lines
    /// before them).
    pub fn crai_lines(
        &self,
        cpos: i64,
        spos: i64,
        sz: i64,
        out: &mut Vec<u8>,
        log: &mut Log<'_>,
    ) -> i32 {
        if sz > i64::from(i32::MAX) {
            log.error(
                "cram_index_slice",
                format!("CRAM slice is too big ({sz} bytes)"),
            );
            return -1;
        }
        // (int)spos, (int)sz
        let (landmark, sz) = (spos as i32, sz as i32);
        if self.hdr.ref_seq_id != -2 {
            out.extend_from_slice(
                super::build::crai_line(
                    self.hdr.ref_seq_id,
                    self.hdr.ref_seq_start,
                    self.hdr.ref_seq_span,
                    cpos,
                    landmark,
                    sz,
                )
                .as_bytes(),
            );
            return 0;
        }
        let line = |r: i32, ref_start: i64, ref_end: i64| {
            let span = ref_end.wrapping_sub(ref_start).wrapping_add(1);
            super::build::crai_line(r, ref_start, span, cpos, landmark, sz)
        };
        if self.one_contig {
            // one line, as for a slice on one reference, whatever the order of the reads
            // (an unmapped read ends where it starts, as in the decoder)
            let start = self.crecs.iter().map(|cr| cr.apos).min();
            let end = self.crecs.iter().map(|cr| cr.aend.max(cr.apos)).max();
            if let (Some(cr), Some(start), Some(end)) = (self.crecs.first(), start, end) {
                out.extend_from_slice(line(cr.ref_id, start, end).as_bytes());
            }
            return 0;
        }
        let mut r: i32 = -2;
        let (mut ref_start, mut ref_end) = (0i64, i64::from(i32::MIN));
        let (mut last_ref, mut last_pos) = (-9i32, -9i32);
        let n = usize::try_from(self.hdr.num_records)
            .unwrap_or(0)
            .min(self.crecs.len());
        for cr in &self.crecs[..n] {
            if cr.ref_id == last_ref && cr.apos < i64::from(last_pos) {
                log.error(
                    "cram_index_build_multiref",
                    "CRAM file is not sorted by chromosome / position",
                );
                return -2;
            }
            last_ref = cr.ref_id;
            // int32_t last_pos = apos (hts_pos_t): the low 32 bits
            last_pos = cr.apos as i32;
            if cr.ref_id == r {
                ref_end = ref_end.max(cr.aend);
                continue;
            }
            if r != -2 {
                out.extend_from_slice(line(r, ref_start, ref_end).as_bytes());
            }
            r = cr.ref_id;
            ref_start = cr.apos;
            ref_end = cr.aend;
        }
        if r != -2 {
            out.extend_from_slice(line(r, ref_start, ref_end).as_bytes());
        }
        0
    }
}

/// A tag's codec and its block in the current slice (`cram_tag_map`).
#[derive(Debug, Clone, Default)]
struct TagMap {
    codec: Option<Enc>,
    blk: Option<EBlock>,
    m: Option<usize>,
}

/// `cram_container` being filled and encoded.
#[derive(Debug, Clone)]
pub struct Container {
    pub max_rec: i32,
    pub max_slice: i32,
    pub max_c_rec: i32,
    pub curr_rec: i32,
    pub curr_c_rec: i32,
    pub curr_slice: i32,
    pub slice_rec: i32,
    pub curr_ref: i32,
    pub record_counter: i64,
    pub num_bases: i64,
    pub s_num_bases: i64,
    pub s_aux_bytes: i64,
    pub n_mapped: i32,
    pub pos_sorted: bool,
    pub max_apos: i64,
    pub multi_seq: bool,
    pub no_ref: bool,
    pub embed_ref: i32,
    pub first_base: i64,
    pub last_base: i64,
    pub last_pos: i64,
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    ref_id: i32,
    ref_data: Option<Arc<Vec<u8>>>,
    ref_start: i64,
    ref_end: i64,
    /// `c->ref_free`: the reference is one built from the reads (no reference count).
    ref_free: bool,
    pub refs_used: Option<Vec<i32>>,
    /// What the main thread knows about the records, for the worker threads.
    look: workers::Look,
    /// `c->slices`; the last is `c->slice` while one is open.
    pub slices: Vec<Slice>,
    pub bams: Vec<Bam1>,
    stats: Vec<Stats>,
    tags_used: KhInt<TagMap>,
    /// Tag keys and their places in `tags_used` (no key is 0).
    tag_at: [(u32, u32); 64],
    td_blk: Vec<u8>,
    td_hash: FastMap<Vec<u8>, i32>,
    ntl: i32,
    pub num_records: i32,
    pub num_blocks: i32,
    pub length: i32,
    pub landmarks: Vec<i32>,
    pub comp_hdr_block: Option<EBlock>,
    codecs: Vec<Option<Enc>>,
}

impl Slice {
    /// `s->last_apos` of a new slice.
    pub fn set_last_apos(&mut self, v: i64) {
        self.last_apos = v;
    }
}

impl Container {
    /// `cram_new_container(nrec, nslice)`.
    pub fn new(nrec: i32, nslice: i32) -> Self {
        Self {
            max_rec: nrec,
            max_slice: nslice,
            max_c_rec: nrec.wrapping_mul(nslice),
            curr_rec: 0,
            curr_c_rec: 0,
            curr_slice: 0,
            slice_rec: 0,
            curr_ref: -2,
            record_counter: 0,
            num_bases: 0,
            s_num_bases: 0,
            s_aux_bytes: 0,
            n_mapped: 0,
            pos_sorted: true,
            max_apos: 0,
            multi_seq: false,
            no_ref: false,
            embed_ref: -1,
            first_base: 0,
            last_base: 0,
            last_pos: 0,
            ref_seq_id: 0,
            ref_seq_start: 0,
            ref_seq_span: 0,
            ref_id: 0,
            ref_data: None,
            ref_start: 0,
            ref_end: 0,
            ref_free: false,
            refs_used: None,
            look: workers::Look::default(),
            slices: Vec::new(),
            bams: Vec::new(),
            stats: (0..DS_END).map(|_| Stats::default()).collect(),
            tags_used: KhInt::new(),
            tag_at: [(0, 0); 64],
            td_blk: Vec::new(),
            td_hash: FastMap::default(),
            ntl: 0,
            num_records: 0,
            num_blocks: 0,
            length: 0,
            landmarks: Vec::new(),
            comp_hdr_block: None,
            codecs: vec![None; DS_END],
        }
    }

    /// `cram_new_slice(MAPPED_SLICE, c->max_rec)` made the current slice.
    pub fn new_slice(&mut self) {
        self.slices.push(Slice::default());
    }

    /// The open slice (`c->slice`).
    pub fn slice_mut(&mut self) -> Option<&mut Slice> {
        self.slices.last_mut()
    }
}

/// The part of the writer's state that turning records into blocks needs. A worker thread has
/// one of its own for each container it encodes ([`EncFd::send`]).
#[derive(Clone)]
pub struct RecFd {
    pub major: u8,
    pub minor: u8,
    pub level: i32,
    pub use_bz2: bool,
    pub use_rans: bool,
    pub use_tok: bool,
    pub use_lzma: bool,
    pub use_fqz: bool,
    pub use_arith: bool,
    pub store_md: bool,
    pub store_nm: bool,
    pub ap_delta: bool,
    /// `fd->lossy_read_names`, also C's `tlen_approx` and `tlen_zero` (see `can_attach`).
    pub lossy_names: i32,
    pub last_ri_count: i32,
    /// C's `errno` as the encoder leaves it, and whether it changed since last taken.
    pub errno: Option<Errno>,
    pub errno_changed: bool,
    /// The read groups of the header by name.
    groups: Option<Arc<HashMap<Vec<u8>, usize>>>,
    /// `fd->tags_used`: tag key to its metrics (`tag_metrics`).
    tags_used: KhInt<usize>,
    tag_metrics: Vec<Metrics>,
    /// In a worker: the tags of the container in the order they were met. A place in this
    /// list stands for the metrics until [`EncFd::receive`] knows them.
    met: Option<Vec<u32>>,
    /// The container being encoded is one [`EncFd::encode_container`] takes off the
    /// reference (ledger D17).
    off_ref: bool,
    /// The bases, the CIGAR and the tags of the read at hand, kept for their room.
    seq: Vec<u8>,
    cigar: Vec<u32>,
    tags: Vec<u8>,
}

impl std::fmt::Debug for RecFd {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RecFd")
            .field("major", &self.major)
            .field("minor", &self.minor)
            .field("level", &self.level)
            .finish_non_exhaustive()
    }
}

/// The writer's state the encoder reads and updates (the `cram_fd` of a writer).
pub struct EncFd {
    rec: RecFd,
    pub remove_ur: bool,
    pub ignore_md5: bool,
    pub embed_ref: i32,
    pub no_ref: bool,
    pub multi_seq: i32,
    pub multi_seq_user: i32,
    pub seqs_per_slice: i32,
    pub bases_per_slice: i32,
    pub slices_per_container: i32,
    /// `fd->header`.
    pub header: SamHdr,
    pub refs: RefStore,
    /// `fd->m[DS_END]`.
    pub m: Vec<Metrics>,
    pub last_slice: i32,
    pub last_mapped: i32,
    pub record_counter: i64,
    /// `fd->no_ref_counter`: failed `embed_ref=2` containers (5 make the switch to
    /// `no_ref` permanent).
    pub no_ref_counter: i32,
    /// The warning about such containers was given (once per file).
    off_ref_told: bool,
    /// Records of containers that are done, kept for their room ([`EncFd::copy_of`]).
    spare: Vec<Vec<Bam1>>,
    last_group: workers::LastGroup,
    /// The worker threads that encode the containers and compress their blocks (`fd->pool`).
    pub pool: Option<Pool>,
    /// Each slice is compressed as soon as it is encoded, as C does it, and not by
    /// [`EncFd::finish_container`]: the messages of level "info" about the blocks come
    /// where C has them.
    pub at_once: bool,
}

/// `bams` without the large ones, for [`EncFd::keep`].
fn small(mut bams: Vec<Bam1>) -> Vec<Bam1> {
    const LARGE: usize = 4096;
    bams.retain(|b| b.data.capacity() <= LARGE);
    bams
}

/// What the record loop of `cram_encode_container` refused or failed on.
type Res = Result<(), ()>;

impl EncFd {
    pub fn new(header: SamHdr, refs: RefStore) -> Self {
        Self {
            rec: RecFd {
                major: 3,
                minor: 1,
                level: 5,
                use_bz2: false,
                use_rans: true,
                use_tok: true,
                use_lzma: false,
                use_fqz: false,
                use_arith: false,
                store_md: false,
                store_nm: false,
                ap_delta: false,
                lossy_names: 0,
                last_ri_count: 0,
                errno: None,
                errno_changed: false,
                groups: None,
                tags_used: KhInt::new(),
                tag_metrics: Vec::new(),
                met: None,
                off_ref: false,
                seq: Vec::new(),
                cigar: Vec::new(),
                tags: Vec::new(),
            },
            remove_ur: false,
            ignore_md5: false,
            embed_ref: -1,
            no_ref: false,
            multi_seq: -1,
            multi_seq_user: -1,
            seqs_per_slice: 10_000,
            bases_per_slice: 5_000_000,
            slices_per_container: 1,
            header,
            refs,
            m: (0..DS_END).map(|_| Metrics::default()).collect(),
            last_slice: 0,
            last_mapped: 0,
            record_counter: 0,
            no_ref_counter: 0,
            off_ref_told: false,
            spare: Vec::new(),
            last_group: workers::LastGroup::default(),
            pool: None,
            at_once: true,
        }
    }
}

impl std::ops::Deref for EncFd {
    type Target = RecFd;
    fn deref(&self) -> &RecFd {
        &self.rec
    }
}

impl std::ops::DerefMut for EncFd {
    fn deref_mut(&mut self) -> &mut RecFd {
        &mut self.rec
    }
}

impl RecFd {
    pub fn set_errno(&mut self, e: Errno) {
        self.errno = Some(e);
        self.errno_changed = true;
    }

    pub fn ctx(&self) -> Ctx {
        Ctx {
            level: self.level,
            major: self.major,
            use_bz2: self.use_bz2,
            use_lzma: self.use_lzma,
        }
    }

    pub fn v31(&self) -> bool {
        (u32::from(self.major) << 8) + u32::from(self.minor) > (3 << 8)
    }
}

impl EncFd {
    fn nref(&self) -> i32 {
        self.refs.refs.borrow().nref()
    }

    /// `cram_get_ref(fd, id, 1, 0)`: the whole sequence and its length.
    fn get_ref_whole(&mut self, id: i32, log: &mut Log<'_>) -> Option<(Arc<Vec<u8>>, i64)> {
        let v = self.refs.get_ref(&mut self.header, id, 1, 0, log)?;
        let len = self.refs.refs.borrow().entry(id).map_or(0, |e| e.length);
        Some((v.data, len))
    }

    /// `validate_md5(fd, ref_id)` (cram_encode.c:1753-1798).
    fn validate_md5(&mut self, id: i32, log: &mut Log<'_>) -> Res {
        if self.ignore_md5 || id < 0 || id >= self.nref() {
            return Ok(());
        }
        let refs = self.refs.refs.borrow();
        if refs.entry(id).is_none_or(|e| e.validated_md5) {
            return Ok(());
        }
        let Some(hr) = self.header.hrecs.as_ref() else {
            return Ok(());
        };
        let Some(name) = hr.refs.get(id as usize).map(|r| r.name.clone()) else {
            return Ok(());
        };
        let Some(line) = hr.find_type_id(b"SQ", b"SN", &name) else {
            return Ok(());
        };
        let Some(tag) = hr.find_tag(line, b"M5") else {
            return Ok(());
        };
        let want = tag.get(3..).unwrap_or_default().to_vec();
        let Some(e) = refs.entry(id) else {
            return Ok(());
        };
        let seq = e.seq.clone().unwrap_or_default();
        let len = usize::try_from(e.length).unwrap_or(0).min(seq.len());
        drop(refs);
        let mut md5 = crate::md5::Md5::new();
        md5.update(&seq[..len]);
        let hex = crate::md5::hex(&md5.finish());
        // strcmp(m5tag->str+3, buf2): up to the first NUL of the tag value
        let want = &want[..want.iter().position(|&c| c == 0).unwrap_or(want.len())];
        if want != hex.as_bytes() {
            let mut m = b"SQ header M5 tag discrepancy for reference '".to_vec();
            m.extend_from_slice(&name);
            m.push(b'\'');
            log.error("validate_md5", m);
            log.error(
                "validate_md5",
                "Please use the correct reference, or consider using embed_ref=2",
            );
            return Err(());
        }
        if let Some(e) = self.refs.refs.borrow_mut().entry_mut(id) {
            e.validated_md5 = true;
        }
        Ok(())
    }

    /// `cram_ref_incr(fd->refs, id)` / `cram_ref_decr`.
    fn ref_incr(&self, id: i32) {
        self.refs.refs.borrow_mut().incr(id);
    }
    fn ref_decr(&self, id: i32) {
        self.refs.refs.borrow_mut().decr(id);
    }
}

/// The record bases of `b` (`nibble2base`) in `out`.
fn seq_of(b: &Bam1, out: &mut Vec<u8>) {
    out.resize(b.core.l_qseq.max(0) as usize, 0);
    assert!(
        unpack(&b.data[b.seq_offset()..], 0, out),
        "a record holds its bases"
    );
}

/// The length C's `bam_name_len` gives (the name and its NUL, without the extra NULs).
fn name_len(b: &Bam1) -> usize {
    usize::from(b.core.l_qname).saturating_sub(usize::from(b.core.l_extranul))
}

// ---------------------------------------------------------------- features

/// The parts of a container `process_one_read` adds to (the statistics and the slice).
struct Ctr<'a> {
    stats: &'a mut [Stats],
}

impl Ctr<'_> {
    fn add(&mut self, ds: usize, v: i64) {
        self.stats[ds].add(v);
    }

    /// `cram_add_feature`.
    fn feature(&mut self, s: &mut Slice, r: &mut CRec, f: Feature) {
        if r.nfeature == 0 {
            r.feature = s.features.len();
            self.add(DS_FP, i64::from(f.pos));
        } else {
            let prev = s.features[r.feature + r.nfeature as usize - 1].pos;
            self.add(DS_FP, i64::from(f.pos) - i64::from(prev));
        }
        r.nfeature += 1;
        self.add(DS_FC, i64::from(f.code));
        s.features.push(f);
    }

    /// `cram_add_substitution`.
    fn substitution(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, base: u8, qual: u8, rb: u8) {
        let pos = (pos as i32).wrapping_add(1);
        let f = if l2(base) < 4 || (l2(base) < 5 && l2(rb) < 4) {
            let code = sub_code(rb, base);
            self.add(DS_BS, i64::from(code));
            Feature {
                code: b'X',
                pos,
                base: code,
                ..Feature::default()
            }
        } else {
            self.add(DS_BA, i64::from(base as i8));
            self.add(DS_QS, i64::from(qual as i8));
            s.qual_blk.push(qual);
            Feature {
                code: b'B',
                pos,
                base,
                ..Feature::default()
            }
        };
        self.feature(s, r, f);
    }

    /// `cram_add_bases`.
    fn bases(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, len: i64, seq_idx: usize) {
        let f = Feature {
            code: b'b',
            pos: (pos as i32).wrapping_add(1),
            len: len as i32,
            seq_idx,
            ..Feature::default()
        };
        self.feature(s, r, f);
    }

    /// `cram_add_base`.
    fn base(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, base: u8, qual: u8) {
        self.add(DS_BA, i64::from(base as i8));
        self.add(DS_QS, i64::from(qual as i8));
        s.qual_blk.push(qual);
        let f = Feature {
            code: b'B',
            pos: (pos as i32).wrapping_add(1),
            base,
            ..Feature::default()
        };
        self.feature(s, r, f);
    }

    /// `cram_add_quality`.
    fn quality(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, qual: u8) {
        self.add(DS_QS, i64::from(qual as i8));
        s.qual_blk.push(qual);
        let f = Feature {
            code: b'Q',
            pos: (pos as i32).wrapping_add(1),
            ..Feature::default()
        };
        self.feature(s, r, f);
    }

    /// `cram_add_deletion`, `cram_add_skip`, `cram_add_pad`, `cram_add_hardclip`.
    fn len_feature(&mut self, s: &mut Slice, r: &mut CRec, code: u8, pos: i64, len: u32) {
        let ds = match code {
            b'D' => DS_DL,
            b'N' => DS_RS,
            b'P' => DS_PD,
            _ => DS_HC,
        };
        self.add(ds, i64::from(len as i32));
        let f = Feature {
            code,
            pos: (pos as i32).wrapping_add(1),
            len: len as i32,
            ..Feature::default()
        };
        self.feature(s, r, f);
    }

    /// `cram_add_softclip` (CRAM 2 and 3: the bases go to the soft-clip block).
    fn softclip(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, bases: Option<&[u8]>, len: u32) {
        let seq_idx = s.soft_blk.len();
        match bases {
            Some(b) => s.soft_blk.extend_from_slice(b),
            None => s.soft_blk.extend(std::iter::repeat_n(b'N', len as usize)),
        }
        s.soft_blk.push(0);
        let f = Feature {
            code: b'S',
            pos: (pos as i32).wrapping_add(1),
            len: len as i32,
            seq_idx,
            ..Feature::default()
        };
        self.feature(s, r, f);
    }

    /// `cram_add_insertion`.
    fn insertion(&mut self, s: &mut Slice, r: &mut CRec, pos: i64, bases: Option<&[u8]>, len: u32) {
        let pos = (pos as i32).wrapping_add(1);
        let f = if len == 1 {
            let b = bases.map_or(b'N', |x| x[0]);
            self.add(DS_BA, i64::from(b as i8));
            Feature {
                code: b'i',
                pos,
                base: b,
                ..Feature::default()
            }
        } else {
            let seq_idx = s.base_blk.len();
            match bases {
                Some(b) => s.base_blk.extend_from_slice(b),
                None => s.base_blk.extend(std::iter::repeat_n(b'N', len as usize)),
            }
            s.base_blk.push(0);
            Feature {
                code: b'I',
                pos,
                len: len as i32,
                seq_idx,
                ..Feature::default()
            }
        };
        self.feature(s, r, f);
    }
}

/// `CIGAR and query sequence are of different length`: C's own message, also given where C
/// would read past the sequence or cut the CIGAR to it (ledger D4 / D17).
fn cigar_seq_mismatch(log: &mut Log<'_>) {
    log.error(
        "process_one_read",
        "CIGAR and query sequence are of different length",
    );
}

/// The pieces of a container that `process_one_read` reads (C's `c->ref` and friends).
struct RefCtx {
    data: Option<Arc<Vec<u8>>>,
    ref_start: i64,
    ref_end: i64,
}

impl RefCtx {
    /// `ref[pos]` where `ref = c->ref - (c->ref_start - 1)`.
    fn at(&self, pos: i64) -> u8 {
        let d = self.data.as_ref().expect("reference present");
        let i = pos - (self.ref_start - 1);
        d[i as usize]
    }

    /// How many of `bases` are the reference's from `pos` on, an `N` never counted with
    /// `n_too`; the reference may end before them.
    fn same_from(&self, pos: i64, bases: &[u8], n_too: bool) -> i64 {
        let d = self.data.as_ref().expect("reference present");
        let i = pos - (self.ref_start - 1);
        let here = d.get(i as usize..).unwrap_or_default();
        same_bases(bases, here, n_too) as i64
    }
}

impl RecFd {
    /// `process_one_read` (cram_encode.c:3301-3961) for record `rnum` of slice `s`.
    #[allow(clippy::too_many_arguments)]
    fn process_one_read(
        &mut self,
        ctr: &mut Container,
        s: &mut Slice,
        rnum: usize,
        b: &Bam1,
        rc: &RefCtx,
        embed_ref: i32,
        no_ref: bool,
        log: &mut Log<'_>,
    ) -> Res {
        let mut seq = std::mem::take(&mut self.seq);
        seq_of(b, &mut seq);
        let r = self.process_with(ctr, s, rnum, b, &seq, rc, embed_ref, no_ref, log);
        self.seq = seq;
        r
    }

    /// [`RecFd::process_one_read`] with the read's bases at hand.
    #[allow(clippy::too_many_arguments)]
    fn process_with(
        &mut self,
        ctr: &mut Container,
        s: &mut Slice,
        rnum: usize,
        b: &Bam1,
        seq: &[u8],
        rc: &RefCtx,
        embed_ref: i32,
        no_ref: bool,
        log: &mut Log<'_>,
    ) -> Res {
        let mut cr = CRec::default();
        // lossy_read_names set the flags of every record first
        if s.discard.get(rnum).copied().unwrap_or(false) {
            cr.cram_flags = CF_DISCARD_NAME;
        }
        let fake_qual: i64;
        let mut nm: i32 = 0;
        let mut verbatim_nm = self.store_nm;
        let mut verbatim_md = self.store_md;
        cr.flags = i32::from(b.core.flag);
        cr.len = b.core.l_qseq;
        let mut md: Option<Vec<u8>> = match b.aux_get(b"MD", log) {
            Ok(Some(_)) => Some(Vec::new()),
            Ok(None) => {
                self.set_errno(Errno::NoEnt);
                None
            }
            Err(()) => {
                self.set_errno(Errno::Inval);
                None
            }
        };
        // cF:C, the decoder's switches for MD and NM (cram_encode.c:3329-3332)
        let mut cf_tag = 0u8;
        if embed_ref == 2 {
            cf_tag = u8::from(md.is_none());
            match b.aux_get(b"NM", log) {
                Ok(Some(_)) => {}
                Ok(None) => {
                    self.set_errno(Errno::NoEnt);
                    cf_tag |= 2;
                }
                Err(()) => {
                    self.set_errno(Errno::Inval);
                    cf_tag |= 2;
                }
            }
        }
        let have_ref = rc.data.is_some();
        cr.ref_id = b.core.tid;
        cr.limit = rc.ref_end;
        let mut st = Ctr {
            stats: &mut ctr.stats,
        };
        st.add(DS_RI, i64::from(cr.ref_id));
        st.add(DS_BF, i64::from(cr.flags & 0xfff));
        // D17: without a reference a CRAM 2 keeps the qualities base by base, and a missing
        // QUAL comes back as `?` and spaces (cram_decode.c:1604, 1626). C's own no_ref files
        // stay as C writes them; a container the port takes off the reference keeps it whole
        let no_qual = self.off_ref && b.data.get(b.qual_offset()) == Some(&0xff);
        if !no_ref || self.major >= 3 || (no_qual && cr.len > 0) {
            cr.cram_flags |= CF_PRESERVE_QUAL;
        }
        if cr.len <= 0 && self.major >= 3 {
            cr.cram_flags |= CF_NO_SEQ;
        }
        ctr.num_bases += i64::from(cr.len);
        cr.apos = b.core.pos + 1;
        if cr.apos < 0 || cr.apos > i64::MAX / 2 {
            return Err(());
        }
        let mut st = Ctr {
            stats: &mut ctr.stats,
        };
        if ctr.pos_sorted {
            if cr.apos < s.last_apos && !self.ap_delta {
                ctr.pos_sorted = false;
            } else {
                st.add(DS_AP, cr.apos - s.last_apos);
                s.last_apos = cr.apos;
            }
        }
        ctr.max_apos = ctr.max_apos.max(cr.apos);
        cr.seq = s.seqs_blk.len();
        cr.qual = s.qual_blk.len();
        s.seqs_blk.extend_from_slice(seq);
        // an N on both sides has something to say below; most reads have none
        let has_n = find_byte(seq, b'N').is_some();
        let qo = b.qual_offset();
        let len = i64::from(cr.len.max(0));
        let qual = &b.data[qo..qo + len as usize];
        let mut st = Ctr {
            stats: &mut ctr.stats,
        };
        if cr.flags & i32::from(BAM_FUNMAP) == 0 {
            let mut apos = cr.apos - 1;
            let mut spos: i64 = 0;
            let mut md_last = apos;
            if apos < 0 {
                log.error(
                    "process_one_read",
                    "Mapped read with position <= 0 is disallowed",
                );
                return Err(());
            }
            // D17: a mapped read of no reference (RNAME '*') in a multi-reference
            // container is compared with the last loaded reference by C, and decoded
            // against none; it is stored as C stores it in any other container
            let (rc_ref, ref_end) = if cr.ref_id < 0 && ctr.multi_seq && !no_ref {
                (false, 0)
            } else {
                (have_ref, rc.ref_end)
            };
            cr.feature = 0;
            cr.nfeature = 0;
            let mut cigar = std::mem::take(&mut self.cigar);
            cigar.clear();
            cigar.extend(b.cigar_ops());
            let mut reflen: i64 = 0;
            for &c in &cigar {
                let op = c & 0xf;
                let cig_len = c >> 4;
                match op {
                    BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                        reflen += i64::from(cig_len);
                        let mut l: i64 = 0;
                        if !no_ref && cr.len != 0 {
                            let end64 = if i64::from(cig_len) + apos < ref_end {
                                i64::from(cig_len)
                            } else {
                                ref_end - apos
                            };
                            let end = end64 as i32;
                            if end > cr.len {
                                cigar_seq_mismatch(log);
                                return Err(());
                            }
                            // D4: C reads the sequence past its end here
                            if end > 0 && spos + i64::from(end) > len {
                                cigar_seq_mismatch(log);
                                return Err(());
                            }
                            let mut l2i = 0i64;
                            while l2i < i64::from(end) {
                                // on to the next base that is not the reference's
                                l2i += rc.same_from(
                                    apos + l2i,
                                    &seq[(spos + l2i) as usize..(spos + i64::from(end)) as usize],
                                    has_n,
                                );
                                if l2i >= i64::from(end) {
                                    break;
                                }
                                let sp = seq[(spos + l2i) as usize];
                                let rp = rc.at(apos + l2i);
                                if rp == b'N' && sp == b'N' {
                                    verbatim_nm = true;
                                    verbatim_md = true;
                                }
                                if rp != sp {
                                    if let Some(m) = md.as_mut()
                                        && rc_ref
                                    {
                                        crate::kstring::kputuw((apos + l2i - md_last) as u32, m);
                                        m.push(rp);
                                        md_last = apos + l2i + 1;
                                    }
                                    nm += 1;
                                    let qp = qual[(spos + l2i) as usize];
                                    st.substitution(s, &mut cr, spos + l2i, sp, qp, rp);
                                }
                                l2i += 1;
                            }
                            l = l2i.max(0);
                            spos += l;
                            apos += l;
                        }
                        if l < i64::from(cig_len) && cr.len != 0 {
                            if no_ref {
                                if self.major == 3 {
                                    let n = i64::from(cig_len) - l;
                                    let idx = cr.seq + spos as usize;
                                    st.bases(s, &mut cr, spos, n, idx);
                                    spos += n;
                                } else {
                                    while l < i64::from(cig_len) {
                                        // D4: C reads the sequence past its end here
                                        if spos >= len {
                                            cigar_seq_mismatch(log);
                                            return Err(());
                                        }
                                        let sb = seq[spos as usize];
                                        st.base(s, &mut cr, spos, sb, qual[spos as usize]);
                                        l += 1;
                                        spos += 1;
                                    }
                                }
                            } else {
                                verbatim_nm = true;
                                verbatim_md = true;
                                while l < i64::from(cig_len) {
                                    if spos >= len {
                                        cigar_seq_mismatch(log);
                                        return Err(());
                                    }
                                    let sb = seq[spos as usize];
                                    st.base(s, &mut cr, spos, sb, qual[spos as usize]);
                                    l += 1;
                                    spos += 1;
                                }
                            }
                            apos += i64::from(cig_len);
                        } else if cr.len == 0 {
                            verbatim_nm = true;
                            verbatim_md = true;
                            apos += i64::from(cig_len);
                            spos += i64::from(cig_len);
                        }
                    }
                    BAM_CDEL => {
                        reflen += i64::from(cig_len);
                        if let Some(m) = md.as_mut()
                            && rc_ref
                        {
                            crate::kstring::kputuw((apos - md_last) as u32, m);
                            if apos < ref_end {
                                m.push(b'^');
                                let n = (ref_end - apos).min(i64::from(cig_len));
                                for k in 0..n {
                                    m.push(rc.at(apos + k));
                                }
                            }
                        }
                        nm = nm.wrapping_add(cig_len as i32);
                        st.len_feature(s, &mut cr, b'D', spos, cig_len);
                        apos += i64::from(cig_len);
                        md_last = apos;
                    }
                    BAM_CREF_SKIP => {
                        reflen += i64::from(cig_len);
                        st.len_feature(s, &mut cr, b'N', spos, cig_len);
                        apos += i64::from(cig_len);
                        md_last += i64::from(cig_len);
                    }
                    // ledger D17: an operation of no bases behind the last base (`10M0I`, also of
                    // a read without SEQ, whose `cr.len` is still 0 here). C stores it, and every
                    // reader then refuses the whole slice for it
                    BAM_CINS | BAM_CSOFT_CLIP
                        if cig_len == 0 && spos > 0 && spos == query_length(b) => {}
                    BAM_CINS | BAM_CSOFT_CLIP => {
                        if cr.len != 0 && spos + i64::from(cig_len) > i64::from(cr.len) {
                            if i64::from(cr.len) >= spos {
                                // D17: C cuts the operation to the sequence left and
                                // stores a CIGAR the input does not have
                                cigar_seq_mismatch(log);
                            }
                            return Err(());
                        }
                        let bases = (cr.len != 0)
                            .then(|| &seq[spos as usize..(spos + i64::from(cig_len)) as usize]);
                        if op == BAM_CINS {
                            st.insertion(s, &mut cr, spos, bases, cig_len);
                            if no_ref && cr.len != 0 {
                                for _ in 0..cig_len {
                                    st.quality(s, &mut cr, spos, qual[spos as usize]);
                                    spos += 1;
                                }
                            } else {
                                spos += i64::from(cig_len);
                            }
                            nm = nm.wrapping_add(cig_len as i32);
                        } else {
                            st.softclip(s, &mut cr, spos, bases, cig_len);
                            if no_ref && cr.cram_flags & CF_PRESERVE_QUAL == 0 {
                                for _ in 0..cig_len {
                                    let q = if cr.len != 0 {
                                        qual[spos as usize]
                                    } else {
                                        0xff
                                    };
                                    st.quality(s, &mut cr, spos, q);
                                    spos += 1;
                                }
                            } else {
                                spos += i64::from(cig_len);
                            }
                        }
                    }
                    BAM_CHARD_CLIP => st.len_feature(s, &mut cr, b'H', spos, cig_len),
                    BAM_CPAD => st.len_feature(s, &mut cr, b'P', spos, cig_len),
                    _ => {
                        log.error("process_one_read", format!("Unknown CIGAR op code {op}"));
                        return Err(());
                    }
                }
            }
            self.cigar = cigar;
            if cr.len != 0 && spos != i64::from(cr.len) {
                cigar_seq_mismatch(log);
                return Err(());
            }
            fake_qual = spos;
            cr.aend = if no_ref {
                apos
            } else {
                apos.min(ref_end.max(0))
            };
            cr.dec_aend = (cr.apos - 1 + reflen).max(cr.apos);
            st.add(DS_FN, i64::from(cr.nfeature));
            if let Some(m) = md.as_mut()
                && rc_ref
            {
                crate::kstring::kputuw((apos - md_last) as u32, m);
            }
        } else {
            cr.cram_flags |= CF_PRESERVE_QUAL;
            cr.nfeature = 0;
            cr.aend = cr.apos.min(rc.ref_end);
            cr.dec_aend = cr.apos;
            st.stats[DS_BA].add_bytes(seq);
            fake_qual = 0;
        }
        // C compares the MD tag with the string it built; with no reference none was built
        // for this read (MD->s is that of an earlier read or NULL)
        let md_cmp = if have_ref
            && !(cr.ref_id < 0 && ctr.multi_seq && !no_ref && cr.flags & i32::from(BAM_FUNMAP) == 0)
        {
            md.as_deref()
        } else {
            None
        };
        let brg = self.encode_aux(
            ctr,
            b,
            &cr,
            (verbatim_nm, verbatim_md),
            nm,
            md_cmp,
            cf_tag,
            no_ref,
            log,
        )?;
        let mut st = Ctr {
            stats: &mut ctr.stats,
        };
        cr.tl = brg.1;
        cr.rg = brg.0;
        cr.made = brg.2 & !cf_tag;
        st.add(DS_RG, i64::from(cr.rg));
        if cr.cram_flags & CF_PRESERVE_QUAL != 0 {
            if cr.len == 0 {
                cr.len = fake_qual as i32;
                s.qual_blk
                    .extend(std::iter::repeat_n(0xffu8, cr.len.max(0) as usize));
            } else {
                s.qual_blk.extend_from_slice(qual);
            }
        } else if cr.len == 0 {
            cr.len = if fake_qual >= 0 {
                fake_qual as i32
            } else {
                (cr.aend - cr.apos + 1) as i32
            };
        }
        st.add(DS_RL, i64::from(cr.len));
        // mate pairs: an unpaired read, and one that is not attached, take the detached
        // branch (C: `new = 1` for an unpaired read)
        let mut attached = false;
        if cr.flags & i32::from(BAM_FPAIRED) != 0 {
            let sec = usize::from(cr.flags & i32::from(BAM_FSECONDARY) != 0);
            let key = b.qname();
            let r12 = |f: i32| -> u32 {
                (u32::from(f & i32::from(BAM_FREAD1) != 0) << 30)
                    | (u32::from(f & i32::from(BAM_FREAD2) != 0) << 31)
            };
            match s.pair[sec].get(key).copied() {
                None => {
                    s.pair[sec].insert(key, rnum as u32 | r12(cr.flags));
                }
                Some(val) => {
                    let pidx = (val & ((1 << 30) - 1)) as usize;
                    if Self::can_attach(&cr, &s.crecs[pidx], val, b, self.lossy_names) {
                        Self::attach(ctr, s, &mut cr, pidx, rnum, val, key, log);
                        attached = true;
                    }
                }
            }
        }
        if !attached {
            let st = &mut ctr.stats;
            cr.mate_flags = 0;
            if b.core.flag & BAM_FMUNMAP != 0 {
                cr.mate_flags |= M_UNMAP;
            }
            if b.core.flag & BAM_FMREVERSE != 0 {
                cr.mate_flags |= M_REVERSE;
            }
            st[DS_MF].add(i64::from(cr.mate_flags));
            cr.mate_pos = (b.core.mpos + 1).max(0);
            st[DS_NP].add(cr.mate_pos);
            cr.tlen = b.core.isize;
            st[DS_TS].add(cr.tlen);
            cr.cram_flags |= CF_DETACHED;
            st[DS_CF].add(i64::from(cr.cram_flags & CF_MASK));
            st[DS_NS].add(i64::from(b.core.mtid));
            cr.cram_flags |= CF_STATS_ADDED;
        }
        cr.mqual = i32::from(b.core.qual);
        ctr.stats[DS_MQ].add(i64::from(cr.mqual));
        cr.mate_ref_id = b.core.mtid;
        if cr.flags & i32::from(BAM_FUNMAP) == 0 {
            if ctr.first_base > cr.apos {
                ctr.first_base = cr.apos;
            }
            if ctr.last_base < cr.aend {
                ctr.last_base = cr.aend;
            }
        }
        s.crecs.push(cr);
        Ok(())
    }

    /// The checks of `process_one_read` that decide whether `cr` is stored as the mate of
    /// the earlier read `p` (cram_encode.c:3760-3841), and those this port adds (D17).
    ///
    /// `lossy` is `fd->lossy_read_names`; C sets `tlen_zero` and `tlen_approx` from it
    /// (cram_io.c:5472-5473), which let a pair attach whatever cr's PNEXT says, with p's
    /// PNEXT 0, p unplaced, a TLEN of 0 or a TLEN `lossy` away from the span. The decoder
    /// then rebuilds PNEXT, RNEXT, TLEN and the mate flags from the pair (cram_decode.c
    /// 2120-2245), so some of those pairs come back changed although only the read names
    /// were asked to go (`samtools.1`: "templates ... will have their read names removed").
    /// Ledger D17: the port attaches what C attaches when the decoder gives every field
    /// back as it was, and keeps the rest detached.
    fn can_attach(cr: &CRec, p: &CRec, val: u32, b: &Bam1, lossy: i32) -> bool {
        let tlen_zero = lossy != 0;
        let tlen_approx = i64::from(lossy);
        let flag = i32::from(b.core.flag);
        let has_r1 = val & (1 << 30) != 0;
        let has_r2 = val & (1 << 31) != 0;
        if (has_r1 && cr.flags & i32::from(BAM_FREAD1) != 0)
            || (has_r2 && cr.flags & i32::from(BAM_FREAD2) != 0)
        {
            return false;
        }
        // (!tlen_zero && MAX(mpos+1, 0) != p->apos) && !(tlen_zero && mpos == 0)
        if !tlen_zero && (b.core.mpos + 1).max(0) != p.apos {
            return false;
        }
        if (flag & i32::from(BAM_FMUNMAP) != 0) != (p.flags & i32::from(BAM_FUNMAP) != 0) {
            return false;
        }
        if (flag & i32::from(BAM_FMREVERSE) != 0) != (p.flags & i32::from(BAM_FREVERSE) != 0) {
            return false;
        }
        if p.ref_id != cr.ref_id && !(tlen_zero && p.ref_id == -1) {
            return false;
        }
        if p.mate_pos != cr.apos && !(tlen_zero && p.mate_pos == 0) {
            return false;
        }
        if (p.flags & i32::from(BAM_FMUNMAP) != 0) != (p.mate_flags & M_UNMAP != 0) {
            return false;
        }
        if (p.flags & i32::from(BAM_FMREVERSE) != 0) != (p.mate_flags & M_REVERSE != 0) {
            return false;
        }
        if (cr.flags | p.flags) & i32::from(BAM_FSUPPLEMENTARY) != 0 {
            return false;
        }
        // a read whose name is stored must be detached
        if tlen_zero
            && (cr.cram_flags & CF_DISCARD_NAME == 0 || p.cram_flags & CF_DISCARD_NAME == 0)
        {
            return false;
        }
        let (sign, span) = pair_sign_span(cr, p);
        let isize = b.core.isize;
        // cram_encode.c:3834-3841
        let tflag1 =
            (isize != 0 && (isize - sign * span).abs() > tlen_approx) || (isize == 0 && !tlen_zero);
        let tflag2 = (p.tlen != 0 && (p.tlen + sign * span).abs() > tlen_approx)
            || (p.tlen == 0 && !tlen_zero);
        if tflag1 || tflag2 {
            return false;
        }
        // D17: what C attaches here the decoder must give back as it was; C also chains a
        // third read to an attached pair
        if p.cram_flags & CF_DETACHED == 0 {
            return false;
        }
        if !tlen_zero {
            // C links unmapped reads (their TLEN comes back 0, and C asked for one that is
            // not), and does not compare RNEXT or the strand bits the decoder sets
            if (cr.flags | p.flags) & i32::from(BAM_FUNMAP) != 0 || cr.ref_id < 0 {
                return false;
            }
            if b.core.mtid != p.ref_id || p.mate_ref_id != cr.ref_id {
                return false;
            }
            if cr.flags & i32::from(BAM_FREVERSE) != 0 && p.flags & i32::from(BAM_FMREVERSE) == 0 {
                return false;
            }
            let (dp, dc) = decoded_tlens(p, cr);
            return dp == p.tlen && dc == isize;
        }
        // lossy names: every field the decoder rebuilds (cram_decode.c:2215-2232) as given
        if b.core.mpos + 1 != p.apos || b.core.mtid != p.ref_id {
            return false;
        }
        if p.mate_pos != cr.apos || p.mate_ref_id != cr.ref_id {
            return false;
        }
        if cr.flags & i32::from(BAM_FREVERSE) != 0 && p.flags & i32::from(BAM_FMREVERSE) == 0 {
            return false;
        }
        if cr.flags & i32::from(BAM_FUNMAP) != 0 && p.flags & i32::from(BAM_FMUNMAP) == 0 {
            return false;
        }
        let unmapped = (cr.flags | p.flags) & i32::from(BAM_FUNMAP) != 0;
        let (dp, dc) = if unmapped || p.ref_id != cr.ref_id {
            (0, 0)
        } else {
            decoded_tlens(p, cr)
        };
        dp == p.tlen && dc == isize
    }

    /// The attached branch of `process_one_read` (cram_encode.c:3828-3895).
    #[allow(clippy::too_many_arguments)]
    fn attach(
        ctr: &mut Container,
        s: &mut Slice,
        cr: &mut CRec,
        pidx: usize,
        rnum: usize,
        val: u32,
        key: &[u8],
        log: &mut Log<'_>,
    ) {
        let (sign, span) = pair_sign_span(cr, &s.crecs[pidx]);
        let st = &mut ctr.stats;
        let p = &mut s.crecs[pidx];
        cr.mate_pos = p.apos;
        st[DS_NP].add(cr.mate_pos);
        cr.tlen = sign * span;
        st[DS_TS].add(cr.tlen);
        cr.mate_flags = i32::from(p.flags & i32::from(BAM_FMUNMAP) == i32::from(BAM_FMUNMAP))
            * M_UNMAP
            + i32::from(p.flags & i32::from(BAM_FMREVERSE) == i32::from(BAM_FMREVERSE)) * M_REVERSE;
        if p.cram_flags & CF_STATS_ADDED != 0 {
            st[DS_NP].del(p.mate_pos, log);
            st[DS_MF].del(i64::from(p.mate_flags), log);
            st[DS_TS].del(p.tlen, log);
            st[DS_NS].del(i64::from(p.mate_ref_id), log);
        }
        cr.cram_flags &= !CF_DETACHED;
        st[DS_CF].add(i64::from(cr.cram_flags & CF_MASK));
        if p.cram_flags & CF_STATS_ADDED != 0 {
            st[DS_CF].del(i64::from(p.cram_flags & CF_MASK), log);
            p.cram_flags &= !CF_STATS_ADDED;
        }
        p.cram_flags &= !CF_DETACHED;
        p.cram_flags |= CF_MATE_DOWNSTREAM;
        st[DS_CF].add(i64::from(p.cram_flags & CF_MASK));
        p.mate_line = rnum as i32 - (pidx as i32 + 1);
        st[DS_NF].add(i64::from(p.mate_line));
        let r12_flags = val & (3 << 30);
        let sec = usize::from(cr.flags & i32::from(BAM_FSECONDARY) != 0);
        let nv = rnum as u32
            | r12_flags
            | (u32::from(cr.flags & i32::from(BAM_FREAD1) != 0) << 30)
            | (u32::from(cr.flags & i32::from(BAM_FREAD2) != 0) << 31);
        s.pair[sec].insert(key, nv);
    }
}

/// `sign` and `aright - aleft + 1` of the encoder's pairing (cram_encode.c:3762-3775).
fn pair_sign_span(cr: &CRec, p: &CRec) -> (i64, i64) {
    let aleft = cr.apos.min(p.apos);
    let aright = cr.aend.max(p.aend);
    let sign = if cr.apos < p.apos {
        1
    } else if cr.apos > p.apos {
        -1
    } else if cr.flags & i32::from(BAM_FREAD1) != 0 {
        1
    } else {
        -1
    };
    (sign, aright - aleft + 1)
}

/// The TLENs `cram_decode_slice_xref` gives a pair whose first read is `p` (cram_decode.c
/// 2120-2200), from the ends the decoder computes.
fn decoded_tlens(p: &CRec, cr: &CRec) -> (i64, i64) {
    let mut aleft = p.apos;
    let mut aright = p.dec_aend;
    let (mut left_cnt, mut right_cnt) = (1, 1);
    if aleft > cr.apos {
        aleft = cr.apos;
        left_cnt = 1;
    } else if aleft == cr.apos {
        left_cnt += 1;
    }
    if aright < cr.dec_aend {
        aright = cr.dec_aend;
        right_cnt = 1;
    } else if aright == cr.dec_aend {
        right_cnt += 1;
    }
    let tlen = aright - aleft + 1;
    if p.apos == aleft && (p.dec_aend < aright || left_cnt <= 1) {
        (tlen, -tlen)
    } else if p.apos == aleft && p.dec_aend == aright && left_cnt > 1 && right_cnt > 1 {
        if p.flags & i32::from(BAM_FREAD1) != 0 {
            (tlen, -tlen)
        } else {
            (-tlen, tlen)
        }
    } else {
        (-tlen, tlen)
    }
}

// ---------------------------------------------------------------- aux tags

impl RecFd {
    /// `cram_encode_aux` (cram_encode.c:2726-3165): the tags into their blocks and the tag
    /// line (`TL`). `(read group index or -1, TL, the tags left to the decoder)`.
    #[allow(clippy::too_many_arguments)]
    fn encode_aux(
        &mut self,
        ctr: &mut Container,
        b: &Bam1,
        cr: &CRec,
        (verbatim_nm, verbatim_md): (bool, bool),
        nm: i32,
        md: Option<&[u8]>,
        cf_tag: u8,
        no_ref: bool,
        log: &mut Log<'_>,
    ) -> Result<(i32, i32, u8), ()> {
        // cF:C is appended to a copy of the tags (cram_encode.c:2749-2762)
        let mut with_cf = std::mem::take(&mut self.tags);
        let (d, start) = if cf_tag != 0 {
            with_cf.clear();
            with_cf.extend_from_slice(&b.data[b.aux_offset().min(b.data.len())..]);
            with_cf.extend_from_slice(&[b'c', b'F', b'C', cf_tag]);
            (&with_cf, 0)
        } else {
            (&b.data, b.aux_offset().min(b.data.len()))
        };
        let end = d.len();
        let aux_size = (end - start) as i64;
        let td_start = ctr.td_blk.len();
        let mut brg: i32 = -1;
        let mut rg_found = 0;
        let mut a = start;
        let name = b.qname();
        let named = |m: &str| -> Vec<u8> {
            let mut v = m.as_bytes().to_vec();
            v.extend_from_slice(name);
            v.push(b'"');
            v
        };
        while end - a >= 1 && d[a] != 0 {
            if (a - start) as i64 >= aux_size - 3 {
                return Err(());
            }
            if d[a] == b'R' && d[a + 1] == b'G' && d[a + 2] == b'Z' {
                let rg = a + 3;
                let mut p = rg;
                while p < end {
                    p += 1;
                    if d[p - 1] == 0 {
                        break;
                    }
                }
                if p == end && d[p - 1] != 0 {
                    log.error(
                        "cram_encode_aux",
                        named("Unterminated RG:Z tag for read \""),
                    );
                    return Err(());
                }
                let val = &d[rg..p - 1];
                let idx = self.group(val);
                if idx >= 0 {
                    rg_found += 1;
                    if rg_found > 1 {
                        // D17: C keeps the last read group and drops this one
                        log.error(
                            "cram_encode_aux",
                            named(
                                "More than one RG:Z tag of a known read group (CRAM keeps one, \
                                 htslib drops the others; ledger D17) for read \"",
                            ),
                        );
                        return Err(());
                    }
                    brg = idx;
                    a = p;
                    continue;
                }
                let mut m = b"Missing @RG header for RG \"".to_vec();
                m.extend_from_slice(&val[..val.iter().position(|&c| c == 0).unwrap_or(val.len())]);
                m.push(b'"');
                log.warning("cram_encode_aux", m);
            }
            if d[a] == b'M'
                && d[a + 1] == b'D'
                && d[a + 2] == b'Z'
                && cr.len != 0
                && !no_ref
                && cr.flags & i32::from(BAM_FUNMAP) == 0
                && !verbatim_md
                && let Some(m) = md
                && strncasecmp(m, &d[a + 3..end])
            {
                let mut p = a;
                while p < end {
                    p += 1;
                    if d[p - 1] == 0 {
                        break;
                    }
                }
                if p == end && d[p - 1] != 0 {
                    log.error(
                        "cram_encode_aux",
                        named("Unterminated MD:Z tag for read \""),
                    );
                    return Err(());
                }
                a = p;
                continue;
            }
            if d[a] == b'N'
                && d[a + 1] == b'M'
                && cr.len != 0
                && !no_ref
                && cr.flags & i32::from(BAM_FUNMAP) == 0
                && !verbatim_nm
            {
                let nm_ = self.aux2i_end(&d[a + 2..end]);
                if nm_ == nm {
                    match d[a + 2] {
                        // D17: C drops an NM:A or NM:f equal to the count too; the decoder
                        // gives back an integer NM, so these are kept
                        b'A' | b'f' => {}
                        b'C' | b'c' => {
                            a += 4;
                            continue;
                        }
                        b'S' | b's' => {
                            a += 5;
                            continue;
                        }
                        b'I' | b'i' => {
                            a += 7;
                            continue;
                        }
                        _ => {
                            log.error("cram_encode_aux", "Unhandled type code for NM tag");
                            return Err(());
                        }
                    }
                }
            }
            if d[a + 1] == 0 {
                // D17: the tag line is NUL-separated; C writes a broken one here
                log.error(
                    "cram_encode_aux",
                    named("Tag name with a NUL byte (refused, ledger D17) in read \""),
                );
                return Err(());
            }
            ctr.td_blk.extend_from_slice(&d[a..a + 3]);
            let ty = d[a + 2];
            let key = (u32::from(d[a]) << 16) | (u32::from(d[a + 1]) << 8) | u32::from(ty);
            // where this tag was found last, as long as none has come since
            let seen = &mut ctr.tag_at[((key ^ (key >> 7) ^ (key >> 13)) & 63) as usize];
            let (k, r) = if seen.0 == key {
                (seen.1, 0)
            } else {
                let (k, r) = ctr.tags_used.put(key)?;
                if r == 0 {
                    *seen = (key, k);
                } else {
                    ctr.tag_at = [(0, 0); 64];
                }
                (k, r)
            };
            if r != 0 {
                *ctr.tags_used.val_mut(k) = TagMap::default();
            }
            if r == 1 {
                let metrics = if let Some(met) = &mut self.met {
                    met.push(key);
                    Some(met.len() - 1)
                } else {
                    self.metrics_of(key)?
                };
                let ik = key as i32;
                let codec = match ty {
                    b'Z' | b'H' => Enc::ByteArrayStop {
                        stop: b'\t',
                        id: ik,
                    },
                    b'A' | b'c' | b'C' => tag_len_codec(1, ik),
                    b's' | b'S' => tag_len_codec(2, ik),
                    b'i' | b'I' | b'f' => tag_len_codec(4, ik),
                    b'B' => Enc::ByteArrayLen {
                        len: Box::new(Enc::External {
                            id: ik,
                            opt: Opt::Int,
                        }),
                        val: Box::new(Enc::External {
                            id: ik,
                            opt: Opt::Byte,
                        }),
                    },
                    _ => {
                        log.error(
                            "cram_encode_aux",
                            format!("Unsupported SAM aux type '{}'", char::from(ty)),
                        );
                        return Err(());
                    }
                };
                let tm = ctr.tags_used.val_mut(k);
                tm.codec = Some(codec);
                tm.m = metrics;
            }
            let tm = ctr.tags_used.val_mut(k);
            if tm.codec.is_none() {
                return Err(());
            }
            let left = end - a;
            let blk = tm
                .blk
                .get_or_insert_with(|| EBlock::new(EXTERNAL, key as i32));
            match ty {
                b'A' | b'C' | b'c' => {
                    if left < 4 {
                        return Err(());
                    }
                    blk.data.push(d[a + 3]);
                    a += 4;
                }
                b'S' | b's' => {
                    if left < 5 {
                        return Err(());
                    }
                    blk.data.extend_from_slice(&d[a + 3..a + 5]);
                    a += 5;
                }
                b'I' | b'i' | b'f' => {
                    if left < 7 {
                        return Err(());
                    }
                    blk.data.extend_from_slice(&d[a + 3..a + 7]);
                    a += 7;
                }
                b'Z' | b'H' => {
                    let vs = a + 3;
                    let p = d
                        .get(vs..end)
                        .map_or(vs, |v| find_byte(v, 0).map_or(end, |n| vs + n + 1));
                    if p == end && d[p - 1] != 0 {
                        let mut m = format!(
                            "Unterminated {}{}:{} tag for read \"",
                            char::from(d[a]),
                            char::from(d[a + 1]),
                            char::from(ty)
                        )
                        .into_bytes();
                        m.extend_from_slice(name);
                        m.push(b'"');
                        log.error("cram_encode_aux", m);
                        return Err(());
                    }
                    if find_byte(&d[vs..p], b'\t').is_some() {
                        // D17: the value ends at the stop byte TAB when decoded
                        log.error(
                            "cram_encode_aux",
                            named(
                                "Z or H tag value with a TAB byte (refused, ledger D17) in read \"",
                            ),
                        );
                        return Err(());
                    }
                    blk.data.extend_from_slice(&d[vs..p]);
                    blk.data.push(b'\t');
                    a = p;
                }
                b'B' => {
                    if left < 8 {
                        return Err(());
                    }
                    let sub = d[a + 3];
                    let count =
                        u64::from(u32::from_le_bytes([d[a + 4], d[a + 5], d[a + 6], d[a + 7]]));
                    let blen = match sub {
                        b'c' | b'C' => count,
                        b's' | b'S' => 2 * count,
                        b'i' | b'I' | b'f' => 4 * count,
                        _ => {
                            log.error(
                                "cram_encode_aux",
                                format!("Unknown sub-type '{}' for aux type 'B'", char::from(sub)),
                            );
                            return Err(());
                        }
                    } + 5;
                    a += 3;
                    if ((end - a) as u64) < blen || blen > i32::MAX as u64 {
                        return Err(());
                    }
                    itf8_put(&mut blk.data, blen as i32);
                    blk.data.extend_from_slice(&d[a..a + blen as usize]);
                    a += blen as usize;
                }
                _ => {
                    let c = if end - a < 2 { '?' } else { char::from(ty) };
                    log.error("cram_encode_aux", format!("Unknown aux type '{c}'"));
                    return Err(());
                }
            }
        }
        if a < end {
            // D17: C stops at a tag whose name starts with a NUL byte and drops the rest
            log.error(
                "cram_encode_aux",
                named("Tag name with a NUL byte (refused, ledger D17) in read \""),
            );
            return Err(());
        }
        ctr.td_blk.push(0);
        let tdk = &ctr.td_blk[td_start..];
        let tdk = &tdk[..tdk.iter().position(|&c| c == 0).unwrap_or(tdk.len())];
        let has = |tag: &[u8]| tdk.chunks(3).any(|t| t.starts_with(tag));
        let made = if has(b"MD") { 0 } else { MAKES_MD } | if has(b"NM") { 0 } else { MAKES_NM };
        let tl = if let Some(&v) = ctr.td_hash.get(tdk) {
            ctr.td_blk.truncate(td_start);
            v
        } else {
            ctr.td_hash.insert(tdk.to_vec(), ctr.ntl);
            ctr.ntl += 1;
            ctr.ntl - 1
        };
        ctr.stats[DS_TL].add(i64::from(tl));
        self.tags = with_cf;
        Ok((brg, tl, made))
    }

    /// The metrics of tag `key`, a new one's made (cram_encode.c:2899-2912).
    fn metrics_of(&mut self, key: u32) -> Result<Option<usize>, ()> {
        let (kg, rg) = self.tags_used.put(key)?;
        if rg >= 1 {
            self.tag_metrics.push(Metrics::default());
            *self.tags_used.val_mut(kg) = self.tag_metrics.len() - 1;
        }
        // C: k_global ? kh_val(fd->tags_used, k_global) : NULL
        Ok((kg != 0).then(|| *self.tags_used.val(kg)))
    }

    /// `sam_hrecs_find_rg(hrecs, name)`: the place of a read group in the header, or -1.
    fn group(&self, name: &[u8]) -> i32 {
        let name = &name[..find_byte(name, 0).unwrap_or(name.len())];
        let i = self.groups.as_ref().and_then(|g| g.get(name));
        i.map_or(-1, |&i| i as i32)
    }

    /// `bam_aux2i_end(aux + 2, aux_end)` (cram_encode.c:1189-1235), setting `errno` as C
    /// does.
    fn aux2i_end(&mut self, a: &[u8]) -> i32 {
        let ty = a[0];
        let v = &a[1..];
        let need = match ty {
            b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' => 4,
            _ => {
                self.set_errno(Errno::Inval);
                return 0;
            }
        };
        if v.len() < need {
            self.set_errno(Errno::Inval);
            return 0;
        }
        match ty {
            b'c' => i32::from(v[0] as i8),
            b'C' => i32::from(v[0]),
            b's' => i32::from(i16::from_le_bytes([v[0], v[1]])),
            b'S' => i32::from(u16::from_le_bytes([v[0], v[1]])),
            b'i' => i32::from_le_bytes([v[0], v[1], v[2], v[3]]),
            _ => u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i32,
        }
    }
}

/// The codec of a fixed-size tag: its length by a one-symbol HUFFMAN, its bytes EXTERNAL.
fn tag_len_codec(n: i32, key: i32) -> Enc {
    Enc::ByteArrayLen {
        len: Box::new(Enc::Huffman { symbol: n }),
        val: Box::new(Enc::External {
            id: key,
            opt: Opt::Byte,
        }),
    }
}

/// `strncasecmp(md, aux + 3, rest) == 0` with `md` NUL-terminated.
fn strncasecmp(md: &[u8], rest: &[u8]) -> bool {
    for (i, &b) in rest.iter().enumerate() {
        let a = md.get(i).copied().unwrap_or(0);
        if !a.eq_ignore_ascii_case(&b) {
            return false;
        }
        if a == 0 {
            return true;
        }
    }
    true
}

// ---------------------------------------------------------------- the container

/// The data series in the order `cram_encode_compression_header` writes them
/// (cram_encode.c:263-443); `TC` is CRAM 1 only and never set.
pub(super) const DS_ORDER: [(usize, &[u8; 2]); 30] = [
    (DS_BF, b"BF"),
    (DS_CF, b"CF"),
    (DS_RL, b"RL"),
    (DS_AP, b"AP"),
    (DS_RG, b"RG"),
    (DS_MF, b"MF"),
    (DS_NS, b"NS"),
    (DS_NP, b"NP"),
    (DS_TS, b"TS"),
    (DS_NF, b"NF"),
    (44, b"TC"),
    (DS_TN, b"TN"),
    (DS_TL, b"TL"),
    (DS_FN, b"FN"),
    (DS_FC, b"FC"),
    (DS_FP, b"FP"),
    (DS_BS, b"BS"),
    (DS_IN, b"IN"),
    (DS_DL, b"DL"),
    (DS_BA, b"BA"),
    (DS_BB, b"BB"),
    (DS_MQ, b"MQ"),
    (DS_RN, b"RN"),
    (DS_QS, b"QS"),
    (DS_QQ, b"QQ"),
    (DS_RI, b"RI"),
    (DS_SC, b"SC"),
    (DS_RS, b"RS"),
    (DS_PD, b"PD"),
    (DS_HC, b"HC"),
];

/// The containers C writes against a reference and its decoder does not give back (ledger
/// D17).
impl EncFd {
    /// `cram_encode_container`, and the one place where the port leaves it: a container that
    /// [`EncFd::unreadable`] finds is written again without a reference, in the form C gives
    /// it with `no_ref=1,multi_seq_per_slice=1`.
    ///
    /// Without a reference alone it would harm the rest of the file: at the end of a slice of
    /// one contig without a reference, samtools 1.25 gives back a use of that contig's
    /// sequence it never took (cram_decode.c:3005, when an earlier slice has loaded a part of
    /// a sequence), and dies of an assertion at the next one (cram_io.c:2944). For a slice of
    /// several contigs it counts what it took.
    ///
    /// C's encoding runs first in any case: what it leaves (the compression metrics, the
    /// `no_ref_counter`, the switches of `embed_ref`) decides the bytes of later containers,
    /// which stay C's.
    ///
    /// Everything but the compressing (unless [`EncFd::at_once`]), which
    /// [`EncFd::finish_container`] does: that has nothing to say below the level "info" and
    /// cannot fail over the records, so it can wait for the worker threads while later
    /// containers are filled. `Some`: the container is one to be
    /// written again, by [`EncFd::encode_again`] when all before it are finished.
    ///
    /// `before`: [`EncFd::send`] has looked for the reference already.
    pub fn encode_container(
        &mut self,
        c: &mut Container,
        before: Option<Box<Before>>,
        log: &mut Log<'_>,
    ) -> Result<Option<Box<Again>>, ()> {
        let (before, refs) = before.map_or((None, None), |b| (Some(b.c), Some(b.refs)));
        // a container after a failed embed_ref=2 (-2) may go back to a reference
        let as_it_was = before.as_ref().unwrap_or(c);
        if as_it_was.no_ref && as_it_was.embed_ref != -2 {
            self.encode_as_c(c, refs, log)?;
            return Ok(None);
        }
        let bams = std::mem::take(&mut c.bams);
        let mut again = Box::new(Again {
            c: before.unwrap_or_else(|| c.clone()),
            read: 0,
            tags_used: self.tags_used.clone(),
            n_tags: self.tag_metrics.len(),
            metrics: (self.at_once).then(|| (self.m.clone(), self.tag_metrics.clone())),
        });
        c.bams = bams;
        self.encode_as_c(c, refs, log)?;
        let lengths = |id, limit| self.reader_lengths(id, limit, c.embed_ref);
        let Some(i) = Self::unreadable(c, lengths) else {
            self.keep(small(std::mem::take(&mut c.bams)));
            return Ok(None);
        };
        again.read = i;
        again.c.bams = std::mem::take(&mut c.bams);
        Ok(Some(again))
    }

    /// Records nobody needs any more, for [`EncFd::copy_of`]: those of a container or two,
    /// all of them [`small`].
    fn keep(&mut self, bams: Vec<Bam1>) {
        if self.spare.len() < 2 && bams.len() <= 20_000 {
            self.spare.push(bams);
        }
    }

    /// A copy of `b`, in the room of a record that is done if there is one.
    pub fn copy_of(&mut self, b: &Bam1) -> Bam1 {
        let mut c = loop {
            match self.spare.last_mut().map(Vec::pop) {
                Some(Some(c)) => break c,
                Some(None) => self.spare.truncate(self.spare.len() - 1),
                None => break Bam1::default(),
            }
        };
        c.core = b.core;
        c.data.clear();
        c.data.extend_from_slice(&b.data);
        c
    }

    /// The second half of [`EncFd::encode_container`] for a container that cannot be read
    /// back: C's encoding is finished for what it leaves behind, then `c` is encoded and
    /// finished without a reference.
    pub fn encode_again(&mut self, c: &mut Container, again: Again, log: &mut Log<'_>) -> Res {
        let (m, tag_metrics) = again.metrics.unwrap_or_else(|| {
            let of_tags = self.tag_metrics[..again.n_tags].to_vec();
            (self.m.clone(), of_tags)
        });
        let metrics = (m, again.tags_used, tag_metrics);
        let (mut again, i) = (again.c, again.read);
        self.finish_container(c, log)?;
        if !self.off_ref_told {
            self.off_ref_told = true;
            let b = &again.bams[i];
            let mut m = b"Read \"".to_vec();
            m.extend_from_slice(b.qname());
            if c.multi_seq && c.embed_ref > 0 {
                m.extend_from_slice(b"\" is compared with a reference the file would not hold");
            } else {
                m.extend_from_slice(b"\" reaches past the reference of ");
                if let Some(r) = self.sq(b.core.tid) {
                    m.extend_from_slice(&r.name);
                }
            }
            m.extend_from_slice(
                b": its container, and any other with such a read, is written without a \
                  reference, because it could not be read back",
            );
            log.warning("cram_encode_container", m);
        }
        again.no_ref = true;
        again.embed_ref = 0;
        if !again.multi_seq {
            // as `cram_put_bam_seq` and `cram_next_container` start such a container
            again.multi_seq = true;
            again.pos_sorted = false;
            for s in &mut again.slices {
                s.set_last_apos(1);
                s.one_contig = true;
            }
        }
        let after_c = (
            std::mem::replace(&mut self.m, metrics.0),
            std::mem::replace(&mut self.tags_used, metrics.1),
            std::mem::replace(&mut self.tag_metrics, metrics.2),
            (self.errno, self.errno_changed),
        );
        let verbose = log.verbose;
        // C's encoding gave its messages already
        log.verbose = verbose.min(LOG_ERROR);
        self.off_ref = true;
        let res = self
            .encode_as_c(&mut again, None, log)
            .and_then(|()| self.finish_container(&mut again, log));
        self.off_ref = false;
        log.verbose = verbose;
        (self.m, self.tags_used, self.tag_metrics) = (after_c.0, after_c.1, after_c.2);
        (self.errno, self.errno_changed) = after_c.3;
        *c = again;
        res
    }

    /// The parsed `@SQ` line of contig `id`.
    fn sq(&self, id: i32) -> Option<&crate::header::HRef> {
        let hr = self.header.hrecs.as_ref()?;
        hr.refs.get(usize::try_from(id).ok()?)
    }

    /// The length of the reference contig `id` was compared with (`limit`, as
    /// [`CRec::limit`] has it, but of the whole contig when the reference was built from the
    /// reads), and the length its reader goes by. A reader that loads a FASTA file takes
    /// that file's length for a wrong `LN` (`sanitise_SQ_lines`); one that has the reference
    /// from inside the CRAM, or finds it by its M5 (as this writer did), goes by `LN`.
    fn reader_lengths(&self, id: i32, limit: i64, embed_ref: i32) -> (i64, i64) {
        let (length, by_m5) = {
            let refs = self.refs.refs.borrow();
            refs.entry(id).map_or((0, false), |e| (e.length, e.is_md5))
        };
        let ln = || -> Option<i64> {
            let hr = self.header.hrecs.as_ref()?;
            let r = self.sq(id)?;
            let v = r.line.and_then(|l| hr.find_tag(l, b"LN"));
            Some(v.map_or(r.len, |v| {
                crate::record::strtol(v.get(3..).unwrap_or_default(), 10).0
            }))
        };
        let used = match embed_ref {
            2 if length > 0 => length,
            2 => ln().unwrap_or(0),
            _ => limit,
        };
        if embed_ref > 0 || by_m5 {
            (used, ln().unwrap_or(used))
        } else {
            (used, used)
        }
    }

    /// The first read of the encoded container `c`, by its place in `c.bams`, for which a
    /// default read (`decode_md=1`) of its slice fails or gives other bases:
    ///
    /// * a deletion that ends behind the slice's reference ("CRAM CIGAR extends beyond slice
    ///   reference extents", cram_decode.c:1409). The decoder looks only where it makes an MD
    ///   or NM of its own, and a contig's last base is the usual end; a reference built from
    ///   the reads (`embed_ref=2`) can end earlier, before a deletion that ends a read;
    /// * a base there that the decoder believes to lie on the contig (1592; without SEQ
    ///   1213, 1230), or bases it believes to lie behind it and fills with N (1217, 1720).
    ///   Both take an `LN` that is not the length of the reference used;
    /// * a slice of a reference in a file that starts behind the contig's last base: the
    ///   reader finds whatever follows in the file, or nothing ("Unable to fetch reference",
    ///   2496). Unmapped reads with a position make such slices too;
    /// * a slice of several contigs with `embed_ref=2`: C goes back to that mode after a failed
    ///   build (cram_encode.c:1825) although it has begun to pack several contigs into a
    ///   container meanwhile (4028). The reads are compared with a reference built for them,
    ///   or with the one of the file, but such a slice embeds none and names none: every base
    ///   that agrees comes back as `=` (cram_decode.c:2932), and MD and NM are gone.
    ///
    /// Any other base behind the last one is stored as it is and read back (`40M` hanging
    /// over the end), so those containers stay C's.
    ///
    /// `lengths` is [`EncFd::reader_lengths`] for the container.
    fn unreadable(c: &Container, lengths: impl Fn(i32, i64) -> (i64, i64)) -> Option<usize> {
        if c.no_ref {
            return None;
        }
        let embedded = c.embed_ref > 0;
        let mut at = (-1, (0, 0));
        let mut start = 0usize;
        for s in &c.slices {
            let h = &s.hdr;
            let mut slice_end = h.ref_seq_start + h.ref_seq_span - 1;
            if h.ref_seq_id >= 0
                && !embedded
                && let Some(cr) = s.crecs.first()
            {
                if h.ref_seq_start > cr.limit {
                    return Some(start);
                }
                slice_end = slice_end.min(cr.limit);
            }
            // a slice without a reference: no contig, or an embedded one of no bases
            let bare = h.ref_seq_id == -1 || (h.ref_seq_id >= 0 && embedded && h.ref_seq_span <= 0);
            for (i, (cr, b)) in s.crecs.iter().zip(c.bams.get(start..)?).enumerate() {
                if bare || cr.ref_id < 0 || b.core.flag & BAM_FUNMAP != 0 {
                    continue;
                }
                if at.0 != cr.ref_id {
                    at = (cr.ref_id, lengths(cr.ref_id, cr.limit));
                }
                let (used, ln) = at.1;
                let end = if h.ref_seq_id == -2 { used } else { slice_end };
                let no_seq = b.core.l_qseq == 0;
                // CRAM_FLAG_NO_SEQ turns both off
                let makes = |tag: u8| cr.made & tag != 0 && cr.cram_flags & CF_NO_SEQ == 0;
                let gone = embedded && h.ref_seq_id == -2;
                if gone && (makes(MAKES_MD) || makes(MAKES_NM)) {
                    return Some(start + i);
                }
                let mut pos = b.core.pos;
                for k in 0..b.core.n_cigar as usize {
                    let op = b.cigar_op(k);
                    let to = pos.saturating_add(i64::from(op >> 4));
                    let fails = match op & 0xf {
                        BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                            ((no_seq || makes(MAKES_MD)) && pos.max(end) < to.min(ln))
                                || (!no_seq && ln < used && to > ln)
                                || (gone && !no_seq && to > pos)
                        }
                        BAM_CDEL => (makes(MAKES_MD) || makes(MAKES_NM)) && to > end,
                        BAM_CREF_SKIP => false,
                        _ => continue,
                    };
                    if fails {
                        return Some(start + i);
                    }
                    pos = to;
                }
            }
            start += s.crecs.len();
        }
        None
    }

    /// Hands the blocks of encoded containers to the worker threads, if there are any. The
    /// containers are all that are not finished yet, in the order of the file, with whether
    /// the metrics are reset before one. Which methods the blocks are compressed with is a
    /// guess here, by what the containers finished so far have shown;
    /// [`EncFd::finish_container`] does not depend on it. False when there are blocks that
    /// have to wait for the end of a trial: the containers are to come again when one more
    /// is finished.
    pub fn hand_out<'c>(&self, all: impl Iterator<Item = (&'c mut Container, bool)>) -> bool {
        let mut o = self.outlook();
        let mut known = true;
        for (c, reset) in all {
            if reset {
                o.0.iter_mut().for_each(Outlook::reset);
            }
            for s in &mut c.slices {
                if let Some(raw) = &mut s.raw {
                    known &= self.hand_out_slice(raw, &mut o);
                }
                // in the blocks by now
                (s.crecs, s.features) = (Vec::new(), Vec::new());
            }
        }
        known
    }

    /// The metrics of the series and those of the tags as they are now.
    fn outlook(&self) -> (Vec<Outlook>, Vec<Outlook>) {
        let of = |m: &[Metrics]| m.iter().map(Outlook::of).collect();
        (of(&self.m), of(&self.tag_metrics))
    }

    /// Has the first container all it takes to be finished, but for the main thread?
    pub fn is_ready(c: &Container) -> bool {
        let raw = c.slices.iter().filter_map(|s| s.raw.as_ref());
        raw.flat_map(|r| r.blocks.iter().flatten())
            .all(EBlock::is_ready)
    }

    /// The end of `cram_encode_container`: the blocks are compressed, each by the method its
    /// metrics choose, which goes by the containers before: they are finished in their
    /// order in the file. Then the sizes in the container's header are known.
    pub fn finish_container(&mut self, c: &mut Container, log: &mut Log<'_>) -> Res {
        let major = self.major;
        let Some(hdr) = &c.comp_hdr_block else {
            return Err(());
        };
        let mut slice_offset = block_size(hdr, major);
        c.landmarks.clear();
        for s in &mut c.slices[..c.curr_slice as usize] {
            if let Some(raw) = s.raw.take() {
                s.blocks = self.compress_slice(*raw, log)?;
            }
            c.landmarks.push(slice_offset);
            let Some(h) = &s.hdr_block else {
                return Err(());
            };
            slice_offset += block_size(h, major);
            for b in &s.blocks {
                slice_offset += block_size(b, major);
            }
        }
        c.length += slice_offset;
        Ok(())
    }

    /// `cram_encode_container(fd, c)` (cram_encode.c:1805-2507) but for what
    /// [`EncFd::finish_container`] does. `refs`: what `container_reference` has found, if it
    /// was asked already.
    fn encode_as_c(
        &mut self,
        c: &mut Container,
        mut refs: Option<(i32, bool)>,
        log: &mut Log<'_>,
    ) -> Res {
        self.learn_groups();
        // don't try embed_ref=2 again if it failed repeatedly (cram_encode.c:1822-1834; a new
        // container's ref_id is 0, calloc's)
        let failed_embed = self.no_ref_counter >= 5;
        if !failed_embed && c.embed_ref == -2 && c.ref_id >= 0 {
            log.warning(
                "cram_encode_container",
                format!("Retrying embed_ref=2 mode for #{}/5", self.no_ref_counter),
            );
            self.no_ref = false;
            c.no_ref = false;
            self.embed_ref = 2;
            c.embed_ref = 2;
        } else if failed_embed && c.embed_ref == -2 {
            log.warning("cram_encode_container", "Keeping non-ref mode from now on");
            self.embed_ref = 0;
            c.embed_ref = 0;
        }
        let (embed_ref, no_ref) = loop {
            // restart:
            let (embed_ref, mut no_ref) = match refs.take() {
                Some(r) => r,
                None => self.container_reference(c, log)?,
            };
            let nref = self.nref();
            if !no_ref && let Some(used) = c.refs_used.clone() {
                for i in 0..nref {
                    if used.get(i as usize).copied().unwrap_or(0) != 0 {
                        if self.get_ref_whole(i, log).is_some() {
                            self.validate_md5(i, log)?;
                        } else {
                            log.warning(
                                "cram_encode_container",
                                "Failed to find reference, switching to non-ref mode",
                            );
                            no_ref = true;
                            c.no_ref = true;
                        }
                    }
                }
            }
            if self.records_to_slices(c, embed_ref, no_ref, log)? {
                break (embed_ref, no_ref);
            }
        };
        if c.multi_seq && !no_ref && c.ref_seq_id >= 0 {
            self.ref_decr(c.ref_seq_id);
        }
        self.begin_blocks(c, log)?;
        for i in 0..c.curr_slice as usize {
            self.encode_slice(c, i, embed_ref, log)?;
            if self.at_once
                && let Some(raw) = c.slices[i].raw.take()
            {
                c.slices[i].blocks = self.compress_slice(*raw, log)?;
            }
            c.slices[i].hdr_block = Some(self.encode_slice_header(&c.slices[i], log)?);
        }
        self.end_blocks(c, embed_ref, log)?;
        if c.ref_seq_id >= 0 && !c.ref_free {
            self.ref_decr(c.ref_seq_id);
        }
        if !no_ref && let Some(used) = &c.refs_used {
            for i in 0..self.nref() {
                if used.get(i as usize).copied().unwrap_or(0) != 0 {
                    self.ref_decr(i);
                }
            }
        }
        Ok(())
    }

    /// The read groups of the header, for the encoder of the records.
    fn learn_groups(&mut self) {
        if self.groups.is_none()
            && let Some(h) = self.header.hrecs.as_ref()
        {
            self.rec.groups = Some(Arc::new(h.groups()));
        }
    }
}

impl RecFd {
    /// `cram_encode_container` between the records and the slices.
    fn begin_blocks(&mut self, c: &mut Container, log: &mut Log<'_>) -> Res {
        // multi-reference detection
        let _ = c.stats[DS_RI].encoding();
        let multi_ref = c.stats[DS_RI].nvals > 1;
        self.last_ri_count = c.stats[DS_RI].nvals;
        if multi_ref {
            log.info("cram_encode_container", "Multi-ref container");
            c.ref_seq_id = -2;
            c.ref_seq_start = 0;
            c.ref_seq_span = 0;
        }
        // MD5s, each slice over its own reference (C: the last slice's for every slice
        // with embed_ref=2, cram_encode.c:2123-2135; ledger D4)
        let no_ref = c.no_ref;
        for s in &mut c.slices[..c.curr_slice as usize] {
            if s.hdr.ref_seq_id >= 0 && !c.multi_seq && !no_ref {
                let span = s.hdr.ref_seq_span;
                let Some(r) = Self::slice_ref(c.ref_data.as_ref(), c.ref_start, s, span, log)?
                else {
                    return Err(());
                };
                let mut md5 = crate::md5::Md5::new();
                md5.update(r);
                s.hdr.md5 = md5.finish();
            } else {
                s.hdr.md5 = [0; 16];
            }
        }
        c.num_records = 0;
        c.num_blocks = 1;
        c.length = 0;
        self.make_codecs(c, log)
    }

    /// `cram_encode_container` after the slices: the compression header, and what the
    /// container's own header says.
    fn end_blocks(&mut self, c: &mut Container, embed_ref: i32, log: &mut Log<'_>) -> Res {
        let hdr = Self::encode_compression_header(c, embed_ref, self.lossy_names != 0, log)?;
        c.ref_seq_id = c.slices[0].hdr.ref_seq_id;
        if c.ref_seq_id == -1 && self.v31() {
            c.ref_seq_start = 0;
            c.ref_seq_span = 0;
        } else {
            c.ref_seq_start = c.slices[0].hdr.ref_seq_start;
            c.ref_seq_span = c.slices[0].hdr.ref_seq_span;
        }
        for s in &c.slices[..c.curr_slice as usize] {
            c.num_blocks += s.hdr.num_blocks + 1;
            if s.hdr.ref_seq_start + s.hdr.ref_seq_span > c.ref_seq_start + c.ref_seq_span {
                c.ref_seq_span = s.hdr.ref_seq_start + s.hdr.ref_seq_span - c.ref_seq_start;
            }
        }
        c.comp_hdr_block = Some(hdr);
        Ok(())
    }

    /// The reference bases of slice `s` (`c->ref + s->hdr->ref_seq_start - c->ref_start`,
    /// `span` bytes): the slice's own built reference, else the container's. `Ok(None)`
    /// when there is no reference at all, `Err` (logged) where C reads outside it (D4).
    fn slice_ref<'r>(
        data: Option<&'r Arc<Vec<u8>>>,
        start: i64,
        s: &'r Slice,
        span: i64,
        log: &mut Log<'_>,
    ) -> Result<Option<&'r [u8]>, ()> {
        let (data, start) = match &s.own_ref {
            Some((d, st)) => (d, *st),
            None => match data {
                Some(d) => (d, start),
                None if span <= 0 => return Ok(Some(&[])),
                None => return Ok(None),
            },
        };
        if span <= 0 {
            return Ok(Some(&[]));
        }
        let off = s.hdr.ref_seq_start - start;
        if off < 0 || off + span > data.len() as i64 {
            // D4: C hashes or copies bytes outside the reference here
            log.error(
                "cram_encode_container",
                "Slice reaches outside the reference (C reads outside it; refused, ledger D4)",
            );
            return Err(());
        }
        Ok(Some(&data[off as usize..(off + span) as usize]))
    }
}

impl EncFd {
    /// The reference part of `cram_encode_container` (cram_encode.c:1836-1917), from the
    /// `restart` label: `(embed_ref, no_ref)` of the container.
    fn container_reference(
        &mut self,
        c: &mut Container,
        log: &mut Log<'_>,
    ) -> Result<(i32, bool), ()> {
        loop {
            let mut embed_ref = c.embed_ref;
            let mut no_ref = c.no_ref;
            if no_ref {
                c.ref_id = c.bams.first().map_or(-1, |b| b.core.tid);
                self.ref_incr(c.ref_id);
                c.ref_seq_id = c.ref_id;
                return Ok((embed_ref, no_ref));
            }
            if c.bams.is_empty() || c.curr_c_rec == 0 {
                return Err(());
            }
            let b0 = c.bams[0].core.tid;
            let mut auto_ref = embed_ref > 1;
            if !auto_ref {
                let r = self.get_ref_whole(b0, log);
                if r.is_none() && b0 >= 0 {
                    if !c.pos_sorted {
                        log.warning(
                            "cram_encode_container",
                            format!("Failed to load reference #{b0}"),
                        );
                        log.warning("cram_encode_container", "Switching to non-ref mode");
                        c.embed_ref = 0;
                        self.embed_ref = 0;
                        c.no_ref = true;
                        self.no_ref = true;
                        continue;
                    }
                    if c.multi_seq || embed_ref == 0 {
                        log.error(
                            "cram_encode_container",
                            format!("Failed to load reference #{b0}"),
                        );
                        return Err(());
                    }
                    log.warning(
                        "cram_encode_container",
                        format!("Failed to load reference #{b0}"),
                    );
                    log.warning(
                        "cram_encode_container",
                        "Enabling embed_ref=2 mode to auto-generate reference",
                    );
                    if embed_ref <= 0 {
                        log.warning(
                            "cram_encode_container",
                            "NOTE: the CRAM file will be bigger than using an external reference",
                        );
                    }
                    embed_ref = 2;
                    c.embed_ref = 2;
                    self.embed_ref = 2;
                    auto_ref = true;
                } else {
                    if r.is_some() {
                        self.validate_md5(c.ref_seq_id, log)?;
                    }
                    c.ref_id = b0;
                    if let Some((data, len)) = r
                        && b0 >= 0
                    {
                        c.ref_seq_id = b0;
                        c.ref_data = Some(data);
                        c.ref_start = 1;
                        c.ref_end = len;
                    }
                }
            }
            if auto_ref {
                // the reference is built per slice from the reads, for mapped data only
                c.ref_id = b0;
                if b0 >= 0 {
                    c.ref_data = None;
                    c.ref_free = true;
                } else {
                    embed_ref = 0;
                    no_ref = true;
                    c.no_ref = true;
                }
            }
            c.ref_seq_id = c.ref_id;
            return Ok((embed_ref, no_ref));
        }
    }
}

impl RecFd {
    /// `lossy_read_names(fd, c, s, bam_start)` (cram_encode.c:1276-1356): the records of the
    /// slice whose template is complete in it lose their names.
    fn lossy_read_names(&mut self, bams: &[Bam1], s: &mut Slice, start: usize, log: &mut Log<'_>) {
        // (expected, observed) as C's union of two int32 in a uint64: 0 = "keep", -1 = all
        // present
        #[derive(Clone, Copy, PartialEq)]
        enum Seen {
            Count(i32, i32),
            Bad,
            Complete,
        }
        let n = s.hdr.num_records.max(0) as usize;
        s.discard = vec![false; n];
        if self.lossy_names == 0 {
            return;
        }
        let mut names: HashMap<Vec<u8>, Seen> = HashMap::new();
        for b in bams.iter().skip(start).take(n) {
            let e = self.expected_template_count(b, log);
            match names.get_mut(b.qname()) {
                None => {
                    names.insert(b.qname().to_vec(), Seen::Count(e, 1));
                }
                Some(v) => {
                    *v = match *v {
                        Seen::Count(ve, c) if ve == e => {
                            if e == c + 1 {
                                Seen::Complete
                            } else {
                                Seen::Count(ve, c + 1)
                            }
                        }
                        _ => Seen::Bad,
                    };
                }
            }
        }
        for (i, b) in bams.iter().skip(start).take(n).enumerate() {
            s.discard[i] = names.get(b.qname()) == Some(&Seen::Complete);
        }
    }

    /// `expected_template_count(b)` (cram_encode.c:1237-1255).
    fn expected_template_count(&mut self, b: &Bam1, log: &mut Log<'_>) -> i32 {
        let mut expected = if b.core.flag & BAM_FPAIRED != 0 { 2 } else { 1 };
        let tc = match b.aux_get(b"TC", log) {
            Ok(Some(o)) => Some(o),
            Ok(None) => {
                self.set_errno(Errno::NoEnt);
                None
            }
            Err(()) => {
                self.set_errno(Errno::Inval);
                None
            }
        };
        if let Some(o) = tc {
            let n = self.aux2i_end(&b.data[o..]);
            if expected < n {
                expected = n;
            }
        } else {
            match b.aux_get(b"SA", log) {
                Ok(Some(_)) => expected = i32::MAX,
                Ok(None) => self.set_errno(Errno::NoEnt),
                Err(()) => self.set_errno(Errno::Inval),
            }
        }
        expected
    }

    /// The start of slice `s`, whose first read is `bams[start]`.
    fn begin_slice(
        &mut self,
        c: &Container,
        s: &mut Slice,
        bams: &[Bam1],
        start: usize,
        log: &mut Log<'_>,
    ) {
        if c.ref_id == -1 && !c.multi_seq && self.v31() {
            // D17: the header of such a slice says 0 (below), and the reads are
            // written from there, but C counts the first step from the first read's
            // POS (cram_encode.c:3250): when no other step differs, POS comes back
            // as 0, and a mapped read then makes the slice unreadable. POS is 0 for
            // every read without a contig but odd ones, and then nothing changes
            s.last_apos = 0;
        }
        self.lossy_read_names(bams, s, start, log);
    }

    /// [`RecFd::process_one_read`], and what the slice has to know about the read: `base` are
    /// the slice's first and last base.
    #[allow(clippy::too_many_arguments)]
    fn read(
        &mut self,
        c: &mut Container,
        s: &mut Slice,
        rnum: usize,
        b: &Bam1,
        rc: &RefCtx,
        (embed_ref, no_ref): (i32, bool),
        base: &mut (i64, i64),
        log: &mut Log<'_>,
    ) -> Res {
        if name_len(b) != b.qname().len() + 1 {
            // D17: the names block is NUL-separated
            let mut m = b"Read name with a NUL byte (refused, ledger D17): \"".to_vec();
            m.extend_from_slice(b.qname());
            m.push(b'"');
            log.error("process_one_read", m);
            return Err(());
        }
        self.process_one_read(c, s, rnum, b, rc, embed_ref, no_ref, log)?;
        let cr = s.crecs.last().ok_or(())?;
        *base = (base.0.min(cr.apos), base.1.max(cr.aend));
        Ok(())
    }

    /// The end of slice `s`: the names of its reads (`bams` from its first one on), its place
    /// and its tag blocks.
    fn end_slice(&self, c: &mut Container, s: &mut Slice, bams: &[Bam1], base: (i64, i64)) {
        // add_read_names: a name is kept when the read is detached or names are
        // not lossy
        let keep_names = self.lossy_names == 0;
        for (b, cr) in bams.iter().zip(&mut s.crecs) {
            if cr.cram_flags & CF_DETACHED != 0 || keep_names {
                let n = name_len(b);
                s.name_blk.extend_from_slice(&b.data[..n]);
                cr.name_len = n as i32;
            } else {
                cr.name_len = 0;
            }
            c.stats[DS_RN].add(i64::from(cr.name_len));
        }
        if c.multi_seq {
            s.hdr.ref_seq_id = -2;
            s.hdr.ref_seq_start = 0;
            s.hdr.ref_seq_span = 0;
        } else if c.ref_id == -1 && self.v31() {
            s.hdr.ref_seq_id = -1;
            s.hdr.ref_seq_start = 0;
            s.hdr.ref_seq_span = 0;
        } else {
            s.hdr.ref_seq_id = c.ref_id;
            s.hdr.ref_seq_start = base.0;
            s.hdr.ref_seq_span = (base.1.wrapping_sub(base.0) + 1).max(0);
        }
        if c.tags_used.size() > 0 {
            for k in 0..c.tags_used.end() {
                if !c.tags_used.exist(k) {
                    continue;
                }
                let tm = c.tags_used.val_mut(k);
                if let Some(blk) = tm.blk.take() {
                    s.aux_blocks.push((blk, tm.m));
                }
            }
        }
    }
}

impl RecFd {
    /// The reference of slice `s` made from its reads, the first of `bams` (`embed_ref=2`),
    /// for a contig of `length` bases (0: not known). `None`: there is none to be made.
    fn build_reference(
        c: &mut Container,
        s: &mut Slice,
        bams: &[Bam1],
        length: i64,
        log: &mut Log<'_>,
    ) -> Result<Option<RefCtx>, ()> {
        if c.ref_id < 0 {
            return Ok(None);
        }
        let n = s.hdr.num_records.max(0) as usize;
        let Some(g) = super::genref::generate(bams, 0, n, log)? else {
            return Ok(None);
        };
        let start = g.start + 1;
        let mut end = g.end + 1;
        if end > length && length != 0 {
            end = length;
        }
        let data = Arc::new(g.data);
        c.ref_data = Some(data.clone());
        c.ref_start = start;
        c.ref_end = end;
        s.own_ref = Some((data.clone(), start));
        Ok(Some(RefCtx {
            data: Some(data),
            ref_start: start,
            ref_end: end,
        }))
    }
}

impl EncFd {
    /// The length a reference made from the reads is cut to.
    fn contig_length(&self, id: i32) -> i64 {
        let refs = self.refs.refs.borrow();
        let (ln, length) = refs
            .entry(id)
            .map_or((Some(0), 0), |e| (e.ln_length, e.length));
        // D6: a .fai entry has no LN_length in C (cram_io.c:2339, never set), so
        // `MAX(LN_length, length)` depends on what malloc left there. The port
        // takes `length`, which is C's value whenever that is not larger. It
        // counts only when the reads reach the last base (the built reference
        // ends one past the consensus, cram_encode.c:1741)
        ln.unwrap_or(0).max(length)
    }

    /// The record loop of `cram_encode_container` (cram_encode.c:1934-2092): `Ok(false)`
    /// for C's `goto restart` (no reference could be built for the first slice).
    fn records_to_slices(
        &mut self,
        c: &mut Container,
        embed_ref: i32,
        no_ref: bool,
        log: &mut Log<'_>,
    ) -> Result<bool, ()> {
        let mut slices = std::mem::take(&mut c.slices);
        let bams = std::mem::take(&mut c.bams);
        let mut r1 = 0usize;
        let mut sn = 0usize;
        let curr_c_rec = c.curr_c_rec as usize;
        let mut rc = RefCtx {
            data: c.ref_data.clone(),
            ref_start: c.ref_start,
            ref_end: c.ref_end,
        };
        let res = (|| -> Result<bool, ()> {
            while r1 < curr_c_rec {
                let s = slices.get_mut(sn).ok_or(())?;
                let r1_start = r1;
                let mut base = (i64::MAX, i64::MIN);
                self.begin_slice(c, s, &bams, r1_start, log);
                if embed_ref == 2 {
                    let length = self.contig_length(c.ref_id);
                    let Some(built) = RecFd::build_reference(c, s, &bams[r1..], length, log)?
                    else {
                        if sn > 0 {
                            log.error(
                                "cram_encode_container",
                                "Failed to build reference, switching to non-ref mode",
                            );
                            return Err(());
                        }
                        log.warning(
                            "cram_encode_container",
                            "Failed to build reference, switching to non-ref mode",
                        );
                        c.embed_ref = -2;
                        self.embed_ref = -2;
                        c.no_ref = true;
                        self.no_ref = true;
                        self.no_ref_counter += 1;
                        return Ok(false);
                    };
                    self.no_ref_counter -= i32::from(self.no_ref_counter > 0);
                    rc = built;
                }
                let nrec = s.hdr.num_records as usize;
                let mut r2 = 0usize;
                while r1 < curr_c_rec && r2 < nrec {
                    let b = &bams[r1];
                    let tid = b.core.tid;
                    if c.multi_seq && !no_ref && tid != c.ref_seq_id && tid >= 0 {
                        if c.ref_seq_id >= 0 {
                            self.ref_decr(c.ref_seq_id);
                        }
                        let Some((data, len)) = self.get_ref_whole(tid, log) else {
                            log.error(
                                "cram_encode_container",
                                format!("Failed to load reference #{tid}"),
                            );
                            return Err(());
                        };
                        self.validate_md5(tid, log)?;
                        c.ref_seq_id = tid;
                        c.ref_data = Some(data);
                        c.ref_start = 1;
                        c.ref_end = len;
                        rc = RefCtx {
                            data: c.ref_data.clone(),
                            ref_start: 1,
                            ref_end: len,
                        };
                    }
                    self.read(c, s, r2, b, &rc, (embed_ref, no_ref), &mut base, log)?;
                    r1 += 1;
                    r2 += 1;
                }
                s.hdr.num_records = r2 as i32;
                self.end_slice(c, s, &bams[r1_start..curr_c_rec], base);
                sn += 1;
            }
            Ok(true)
        })();
        c.slices = slices;
        // for C's `goto restart`, and for `encode_container` to look at (C hands them to its
        // list of spare records here)
        c.bams = bams;
        res
    }
}

impl RecFd {
    /// The codecs of the data series (cram_encode.c:2138-2386).
    fn make_codecs(&mut self, c: &mut Container, log: &mut Log<'_>) -> Res {
        let stat_codec = |c: &mut Container, ds: usize, opt: Opt, log: &mut Log<'_>| -> Res {
            let st = &mut c.stats[ds];
            let codec = st.encoding();
            let e = Enc::from_stats(codec, st, opt, ds as i32, log).map_err(|_| ())?;
            c.codecs[ds] = e;
            Ok(())
        };
        stat_codec(c, DS_BF, Opt::Int, log)?;
        stat_codec(c, DS_CF, Opt::Int, log)?;
        if c.pos_sorted {
            stat_codec(c, DS_AP, Opt::Int, log)?;
        } else {
            c.codecs[DS_AP] = Some(Enc::beta((0, c.max_apos), Opt::Int, log).map_err(|_| ())?);
        }
        if c.codecs[DS_AP].is_none() {
            return Err(());
        }
        for (ds, opt) in [
            (DS_RG, Opt::Int),
            (DS_MQ, Opt::Int),
            (DS_NS, Opt::Int),
            (DS_MF, Opt::Int),
            (DS_TS, Opt::Int),
            (DS_NP, Opt::Int),
            (DS_NF, Opt::Int),
            (DS_RL, Opt::Int),
            (DS_FN, Opt::Int),
            (DS_FC, Opt::Byte),
            (DS_FP, Opt::Int),
            (DS_DL, Opt::Int),
            (DS_BA, Opt::Byte),
        ] {
            stat_codec(c, ds, opt, log)?;
        }
        c.codecs[DS_BB] = (self.major >= 3).then(|| Enc::ByteArrayLen {
            len: Box::new(Enc::External {
                id: DS_BB_LEN as i32,
                opt: Opt::Int,
            }),
            val: Box::new(Enc::External {
                id: DS_BB as i32,
                opt: Opt::Byte,
            }),
        });
        stat_codec(c, DS_BS, Opt::Byte, log)?;
        c.codecs[44] = None; // DS_TC
        c.codecs[DS_TN] = None;
        for ds in [DS_TL, DS_RI, DS_RS, DS_PD, DS_HC] {
            stat_codec(c, ds, Opt::Int, log)?;
        }
        c.codecs[DS_SC] = Some(Enc::ByteArrayStop {
            stop: 0,
            id: DS_SC as i32,
        });
        c.codecs[DS_IN] = Some(Enc::ByteArrayStop {
            stop: 0,
            id: DS_IN as i32,
        });
        c.codecs[DS_QS] = Some(Enc::External {
            id: DS_QS as i32,
            opt: Opt::Byte,
        });
        c.codecs[DS_RN] = Some(Enc::ByteArrayStop {
            stop: 0,
            id: DS_RN as i32,
        });
        Ok(())
    }

    /// `cram_encode_slice(fd, c, h, s, embed_ref)` (cram_encode.c:1027-1180), but for the
    /// compressing and the slice header.
    fn encode_slice(
        &mut self,
        c: &mut Container,
        si: usize,
        embed_ref: i32,
        log: &mut Log<'_>,
    ) -> Res {
        log.info("cram_encode_container", format!("Encode slice {si}"));
        let embed_ref = embed_ref > 0 && c.slices[si].hdr.ref_seq_id != -1;
        let mut s = std::mem::take(&mut c.slices[si]);
        let r = self.encode_slice_inner(c, &mut s, embed_ref, log);
        c.slices[si] = s;
        r
    }

    fn encode_slice_inner(
        &mut self,
        c: &mut Container,
        s: &mut Slice,
        embed_ref: bool,
        log: &mut Log<'_>,
    ) -> Res {
        s.hdr.ref_base_id = if embed_ref && s.hdr.ref_seq_span > 0 {
            DS_REF as i32
        } else {
            -1
        };
        s.hdr.record_counter = i64::from(c.num_records) + c.record_counter;
        c.num_records += s.hdr.num_records;
        let mut blocks: Vec<Option<EBlock>> = vec![None; DS_END];
        blocks[DS_CORE] = Some(EBlock::new(CORE, 0));
        if embed_ref {
            // the embedded reference: this slice's span of its own reference (C copies the
            // last slice's buffer for every slice with embed_ref=2, cram_encode.c:1081-1083)
            let span = s.hdr.ref_seq_span;
            let Some(r) = Self::slice_ref(c.ref_data.as_ref(), c.ref_start, s, span, log)? else {
                log.error(
                    "cram_encode_slice",
                    "embed_ref=1 with no reference to embed (C copies from a NULL pointer; refused, ledger D4)",
                );
                return Err(());
            };
            let mut b = EBlock::new(EXTERNAL, DS_REF as i32);
            b.data = r.to_vec();
            blocks[DS_REF] = Some(b);
        }
        for id in DS_QS..DS_TN {
            allocate_block(c.codecs[id].as_ref(), &mut blocks, id);
        }
        let aux: Vec<(EBlock, Option<usize>)> = std::mem::take(&mut s.aux_blocks);
        let mut aux_m: Vec<Option<usize>> = Vec::new();
        for (b, m) in aux {
            blocks.push(Some(b));
            aux_m.push(m);
        }
        let num_blocks = blocks.len();
        // the reads
        let mut last_pos = s.hdr.ref_seq_start;
        let crecs = std::mem::take(&mut s.crecs);
        let mut res = Ok(());
        for cr in &crecs {
            res = Self::encode_slice_read(c, s, cr, &mut last_pos, &mut blocks, log);
            if res.is_err() {
                break;
            }
        }
        s.crecs = crecs;
        res?;
        if let Some(core) = blocks[DS_CORE].as_mut() {
            core.finish_bits();
        }
        let mut put = |id: usize, data: Vec<u8>| {
            let mut b = EBlock::new(EXTERNAL, id as i32);
            b.data = data;
            blocks[id] = Some(b);
        };
        put(DS_IN, std::mem::take(&mut s.base_blk));
        put(DS_QS, std::mem::take(&mut s.qual_blk));
        put(DS_RN, std::mem::take(&mut s.name_blk));
        put(DS_SC, std::mem::take(&mut s.soft_blk));
        for b in blocks.iter_mut().skip(1).flatten() {
            if b.uncomp_size == 0 {
                b.uplen();
            }
        }
        // the blocks that will be written, CORE first (`compress_slice` leaves out the others)
        let filled = blocks.iter().skip(1).flatten();
        s.hdr.content_ids = filled
            .filter(|b| b.uncomp_size != 0)
            .map(|b| b.content_id)
            .collect();
        s.hdr.num_blocks =
            (s.hdr.content_ids.len() + usize::from(blocks[DS_CORE].is_some())) as i32;
        let how = self.methods(s, &blocks);
        s.raw = Some(Box::new(RawBlocks {
            blocks,
            aux_m,
            num_blocks,
            how,
        }));
        Ok(())
    }

    /// `cram_encode_slice_read` (cram_encode.c:562-760).
    fn encode_slice_read(
        c: &Container,
        s: &Slice,
        cr: &CRec,
        last_pos: &mut i64,
        blocks: &mut [Option<EBlock>],
        log: &mut Log<'_>,
    ) -> Res {
        let mut e = Encoder {
            codecs: &c.codecs,
            blocks,
        };
        e.int(DS_BF, cr.flags & 0xfff)?;
        e.int(DS_CF, (cr.cram_flags & CF_MASK) as i32)?;
        if s.hdr.ref_seq_id == -2 {
            e.int(DS_RI, cr.ref_id)?;
        }
        e.int(DS_RL, cr.len)?;
        let ap = if c.pos_sorted {
            let v = cr.apos - *last_pos;
            *last_pos = cr.apos;
            v
        } else {
            cr.apos
        };
        e.int(DS_AP, fit32(ap, cr, s, log)?)?;
        e.int(DS_RG, cr.rg)?;
        if cr.cram_flags & CF_DETACHED != 0 {
            e.int(DS_MF, cr.mate_flags)?;
            e.int(DS_NS, cr.mate_ref_id)?;
            e.int(DS_NP, fit32(cr.mate_pos, cr, s, log)?)?;
            e.int(DS_TS, fit32(cr.tlen, cr, s, log)?)?;
        } else if cr.cram_flags & CF_MATE_DOWNSTREAM != 0 {
            e.int(DS_NF, cr.mate_line)?;
        }
        e.int(DS_TL, cr.tl)?;
        if cr.flags & i32::from(BAM_FUNMAP) == 0 {
            e.int(DS_FN, cr.nfeature)?;
            let mut prev = 0i32;
            for f in &s.features[cr.feature..cr.feature + cr.nfeature as usize] {
                e.bytes(DS_FC, &[f.code])?;
                e.int(DS_FP, f.pos.wrapping_sub(prev))?;
                prev = f.pos;
                match f.code {
                    b'X' => e.bytes(DS_BS, &[f.base])?,
                    b'S' | b'I' | b'Q' => {}
                    b'i' | b'B' => e.bytes(DS_BA, &[f.base])?,
                    b'D' => e.int(DS_DL, f.len)?,
                    b'b' => {
                        let n = f.len.max(0) as usize;
                        e.bytes(DS_BB, &s.seqs_blk[f.seq_idx..f.seq_idx + n])?;
                    }
                    b'N' => e.int(DS_RS, f.len)?,
                    b'P' => e.int(DS_PD, f.len)?,
                    b'H' => e.int(DS_HC, f.len)?,
                    x => {
                        log.error(
                            "cram_encode_slice_read",
                            format!("Unhandled feature code {}", char::from(x)),
                        );
                        return Err(());
                    }
                }
            }
            e.int(DS_MQ, cr.mqual)?;
        } else if cr.len != 0 {
            let n = cr.len.max(0) as usize;
            e.bytes(DS_BA, &s.seqs_blk[cr.seq..cr.seq + n])?;
        }
        Ok(())
    }

    /// `cram_compress_slice` (cram_encode.c:769-955).
    fn methods(&self, s: &Slice, blocks: &[Option<EBlock>]) -> Methods {
        let level = self.level;
        let v31 = self.v31();
        let bit = |m: u32| 1u32 << m;
        let mut method = bit(M_GZIP) | bit(M_GZIP_RLE);
        let core_too = level > 5;
        if self.use_bz2 {
            method |= bit(M_BZIP2);
        }
        let method_rans = bit(M_RANS0) | bit(M_RANS1);
        let mut method_ranspr = method_rans;
        if self.use_rans {
            method_ranspr = bit(M_RANS_PR0) | bit(M_RANS_PR1);
            if level > 1 {
                method_ranspr |=
                    bit(M_RANS_PR64) | bit(M_RANS_PR9) | bit(M_RANS_PR128) | bit(M_RANS_PR193);
            }
            if level > 5 {
                method_ranspr |= bit(M_RANS_PR129) | bit(M_RANS_PR192);
            }
        }
        if self.use_rans {
            method |= if v31 { method_ranspr } else { method_rans };
        }
        let mut method_arith = 0;
        if self.use_arith {
            method_arith = bit(M_ARITH_PR0) | bit(M_ARITH_PR1);
            if level > 1 {
                method_arith |= bit(M_ARITH_PR64)
                    | bit(M_ARITH_PR9)
                    | bit(M_ARITH_PR128)
                    | bit(M_ARITH_PR129)
                    | bit(M_ARITH_PR192)
                    | bit(M_ARITH_PR193);
            }
        }
        if self.use_arith && v31 {
            method |= method_arith;
        }
        if self.use_lzma {
            method |= bit(M_LZMA);
        }
        let mut method_f = method & !(bit(M_GZIP) | bit(M_BZIP2) | bit(M_LZMA));
        if level >= 5 {
            method |= bit(M_GZIP_1);
            method_f = method;
        }
        if level == 1 {
            method &= !bit(M_GZIP);
            method |= bit(M_GZIP_1);
            method_f = method;
        }
        let mut qmethod = method;
        let mut qmethod_f = method;
        if v31 && self.use_fqz {
            qmethod |= bit(M_FQZ);
            qmethod_f |= bit(M_FQZ);
            if self.level > 4 {
                qmethod |= bit(M_FQZ_B);
                qmethod_f |= bit(M_FQZ_B);
            }
            if self.level > 6 {
                qmethod |= bit(M_FQZ_C) | bit(M_FQZ_D);
                qmethod_f |= bit(M_FQZ_C) | bit(M_FQZ_D);
            }
        }
        // the FQZ input: each record's quality length and flags
        let qs_size = blocks[DS_QS].as_ref().map_or(0, |b| b.uncomp_size);
        let n = s.crecs.len();
        let fqz = FqzInput {
            flags: s.crecs.iter().map(|r| r.flags as u32).collect(),
            lens: (0..n)
                .map(|i| {
                    let next = if i + 1 < n {
                        s.crecs[i + 1].qual as u32
                    } else {
                        qs_size as u32
                    };
                    next.wrapping_sub(s.crecs[i].qual as u32)
                })
                .collect(),
        };
        // the series that get methods or a level of their own, in this order
        let mut first: Vec<(usize, u32, i32)> = vec![(DS_IN, method, level)];
        if self.level == 0 {
            // nothing
        } else if self.level == 1 {
            first.push((DS_QS, qmethod_f, 1));
        } else {
            let lvl = if self.level < 3 { 1 } else { level };
            first.extend([
                (DS_QS, qmethod, lvl),
                (DS_BA, method, lvl),
                (DS_BB, method, lvl),
            ]);
        }
        let mut method_rn = method & !(method_rans | method_ranspr | bit(M_GZIP_RLE));
        if v31 && self.use_tok {
            method_rn |= if self.use_arith {
                bit(M_TOKA)
            } else {
                bit(M_TOK3)
            };
        }
        first.extend([(DS_RN, method_rn, level), (DS_NS, method, level)]);
        let core_too = core_too
            && blocks[DS_CORE]
                .as_ref()
                .is_some_and(|b| b.uncomp_size > 500);
        Methods {
            first,
            method,
            method_f,
            core_too,
            fqz: Arc::new(fqz),
        }
    }
}

impl EncFd {
    /// The calls of [`EncFd::compress_slice`], all at once, by the worker threads: no two of
    /// them share a block or its metrics, but for a block of `first` that stays as it is and
    /// is tried again further down (that one is done there). False when some have to wait.
    fn hand_out_slice(&self, raw: &mut RawBlocks, o: &mut (Vec<Outlook>, Vec<Outlook>)) -> bool {
        let Some(pool) = &self.pool else {
            return true;
        };
        let (level, ctx, how, blocks) = (self.level, self.ctx(), &raw.how, &mut raw.blocks);
        let mut known = true;
        let mut hand = |b: &mut Option<EBlock>, x: Option<&mut Outlook>, meth: u32, lvl: i32| {
            if let Some(b) = b {
                known &= b.hand_out(pool, &ctx, &how.fqz, x, meth as i32, lvl);
            }
        };
        for &(id, meth, lvl) in &how.first {
            hand(&mut blocks[id], Some(&mut o.0[id]), meth, lvl);
        }
        for (b, m) in (blocks[DS_END..raw.num_blocks].iter_mut()).zip(&raw.aux_m) {
            hand(b, m.map(|k| &mut o.1[k]), how.method, level);
        }
        let series = blocks.iter_mut().zip(&mut o.0).enumerate();
        for (i, (b, x)) in series.take(raw.num_blocks.min(DS_END)).skip(1) {
            if !how.first.iter().any(|f| f.0 == i) {
                hand(b, Some(x), how.method_f, level);
            }
        }
        if how.core_too {
            hand(&mut blocks[DS_CORE], None, 1 << M_GZIP, 1);
        }
        known
    }

    /// `cram_compress_slice`; the blocks to be written.
    fn compress_slice(&mut self, mut raw: RawBlocks, log: &mut Log<'_>) -> Result<Vec<EBlock>, ()> {
        // again, now that the metrics are what they will be
        if self.pool.is_some() {
            self.hand_out_slice(&mut raw, &mut self.outlook());
        }
        let (level, ctx) = (self.level, self.ctx());
        let RawBlocks {
            mut blocks,
            aux_m,
            num_blocks,
            how,
        } = raw;
        let (method, method_f) = (how.method, how.method_f);
        if how.core_too
            && let Some(core) = blocks[DS_CORE].as_mut()
        {
            compress_block(&ctx, None, core, None, 1 << M_GZIP, 1, log).map_err(|_| ())?;
        }
        let (first, fqz) = (how.first, Some(&*how.fqz));
        for (id, meth, lvl) in first {
            if let Some(b) = blocks[id].as_mut() {
                let x = Some(&mut self.m[id]);
                compress_block(&ctx, fqz, b, x, meth as i32, lvl, log).map_err(|_| ())?;
            }
        }
        for i in DS_END..num_blocks {
            let Some(b) = blocks[i].as_mut() else {
                continue;
            };
            if b.method != 0 {
                continue;
            }
            let mi = aux_m[i - DS_END];
            let tm = match mi {
                Some(k) => Some(&mut self.tag_metrics[k]),
                None => None,
            };
            compress_block(&ctx, fqz, b, tm, method as i32, level, log).map_err(|_| ())?;
        }
        let m = &mut self.m;
        for i in 1..num_blocks.min(DS_END) {
            let Some(b) = blocks[i].as_mut() else {
                continue;
            };
            if b.method != 0 {
                continue;
            }
            compress_block(&ctx, fqz, b, Some(&mut m[i]), method_f as i32, level, log)
                .map_err(|_| ())?;
        }
        // compact the blocks, CORE first
        let mut it = blocks.into_iter();
        let core = it.next().flatten();
        let filled = it.flatten().filter(|b| b.uncomp_size != 0);
        let mut done: Vec<EBlock> = core.into_iter().chain(filled).collect();
        done.iter_mut().for_each(EBlock::settled);
        Ok(done)
    }
}

impl RecFd {
    /// `cram_encode_compression_header(fd, c, h, embed_ref)` (cram_encode.c:84-500).
    fn encode_compression_header(
        c: &Container,
        embed_ref: i32,
        lossy_names: bool,
        log: &mut Log<'_>,
    ) -> Result<EBlock, ()> {
        let mut cb = EBlock::new(COMPRESSION_HEADER, 0);
        let (mut map, mut mc) = if c.num_records > 0 {
            preservation_map(
                u8::from(!lossy_names),
                u8::from(c.pos_sorted),
                c.no_ref || embed_ref > 0,
                false,
                SM_BYTES,
                &c.td_blk,
            )?
        } else {
            (Vec::new(), 0)
        };
        let put_map = |cb: &mut EBlock, map: &[u8], mc: i32| {
            itf8_put(
                &mut cb.data,
                map.len() as i32 + super::enc::itf8_size(i64::from(mc)),
            );
            itf8_put(&mut cb.data, mc);
            cb.data.extend_from_slice(map);
        };
        put_map(&mut cb, &map, mc);
        // the data series
        map.clear();
        mc = 0;
        for (ds, name) in DS_ORDER {
            if let Some(e) = &c.codecs[ds] {
                e.store(&mut map, Some(name));
                mc += 1;
            }
        }
        // TM and TV (45, 46) are never set by the writer
        put_map(&mut cb, &map, mc);
        // the tags
        map.clear();
        mc = 0;
        for k in 0..c.tags_used.end() {
            if !c.tags_used.exist(k) {
                continue;
            }
            let key = c.tags_used.key(k);
            itf8_put(&mut map, key as i32);
            let Some(cd) = &c.tags_used.val(k).codec else {
                return Err(());
            };
            cd.store(&mut map, None);
            mc += 1;
        }
        put_map(&mut cb, &map, mc);
        log.info(
            "cram_encode_compression_header",
            format!("Wrote compression block header in {} bytes", cb.data.len()),
        );
        cb.uplen();
        Ok(cb)
    }

    /// `cram_encode_slice_header` (cram_encode.c:506-556).
    fn encode_slice_header(&self, s: &Slice, log: &mut Log<'_>) -> Result<EBlock, ()> {
        let h = &s.hdr;
        let mut b = EBlock::new(MAPPED_SLICE, 0);
        let o = &mut b.data;
        itf8_put(o, h.ref_seq_id);
        if h.ref_seq_start < 0 || h.ref_seq_start > i64::from(i32::MAX) {
            log.error(
                "cram_encode_slice_header",
                "Reference position too large for CRAM 3",
            );
            return Err(());
        }
        itf8_put(o, h.ref_seq_start as i32);
        itf8_put(o, h.ref_seq_span as i32);
        itf8_put(o, h.num_records);
        if self.major == 2 {
            itf8_put(o, h.record_counter as i32);
        } else {
            ltf8_put(o, h.record_counter);
        }
        itf8_put(o, h.num_blocks);
        itf8_put(o, h.content_ids.len() as i32);
        for &id in &h.content_ids {
            itf8_put(o, id);
        }
        itf8_put(o, h.ref_base_id);
        o.extend_from_slice(&h.md5);
        b.uplen();
        Ok(b)
    }
}

/// A value C stores as 32 bits: refused when it does not fit (D17: C cuts it).
fn fit32(v: i64, cr: &CRec, s: &Slice, log: &mut Log<'_>) -> Result<i32, ()> {
    let _ = s;
    i32::try_from(v).map_err(|_| {
        log.error(
            "cram_encode_slice_read",
            format!(
                "A position or template length of {v} (read at {}) does not fit the 32 bits \
                 CRAM stores (htslib cuts it; refused, ledger D17)",
                cr.apos
            ),
        );
    })
}

/// `cram_allocate_block(codec, s, ds_id)` (cram_encode.c:971-1020).
fn allocate_block(codec: Option<&Enc>, blocks: &mut [Option<EBlock>], ds: usize) {
    match codec {
        Some(Enc::External { .. } | Enc::ByteArrayStop { .. }) => {
            blocks[ds] = Some(EBlock::new(EXTERNAL, ds as i32));
        }
        Some(Enc::ByteArrayLen { len, val }) => {
            for sub in [len, val] {
                if let Enc::External { id, .. } = **sub {
                    allocate_block(Some(sub), blocks, id as usize);
                }
            }
        }
        _ => {}
    }
}

/// The codecs' `encode` calls of one slice: values into the CORE block or the external
/// blocks.
struct Encoder<'a> {
    codecs: &'a [Option<Enc>],
    blocks: &'a mut [Option<EBlock>],
}

impl Encoder<'_> {
    fn int(&mut self, ds: usize, v: i32) -> Res {
        let Some(e) = &self.codecs[ds] else {
            return Err(());
        };
        enc_int(e, self.blocks, v)
    }

    fn bytes(&mut self, ds: usize, v: &[u8]) -> Res {
        let Some(e) = &self.codecs[ds] else {
            return Err(());
        };
        enc_bytes(e, self.blocks, v)
    }
}

fn enc_int(e: &Enc, blocks: &mut [Option<EBlock>], v: i32) -> Res {
    match e {
        Enc::External { id, .. } => {
            let b = blocks
                .get_mut(*id as usize)
                .and_then(Option::as_mut)
                .ok_or(())?;
            itf8_put(&mut b.data, v);
        }
        Enc::Huffman { .. } => {}
        Enc::Beta { offset, nbits } => {
            let b = blocks[DS_CORE].as_mut().ok_or(())?;
            b.store_bits(i64::from(v.wrapping_add(*offset)) as u64, *nbits);
        }
        _ => return Err(()),
    }
    Ok(())
}

fn enc_bytes(e: &Enc, blocks: &mut [Option<EBlock>], v: &[u8]) -> Res {
    match e {
        Enc::External { id, .. } => {
            let b = blocks
                .get_mut(*id as usize)
                .and_then(Option::as_mut)
                .ok_or(())?;
            b.data.extend_from_slice(v);
        }
        Enc::Huffman { .. } => {}
        Enc::ByteArrayLen { len, val } => {
            enc_int(len, blocks, v.len() as i32)?;
            enc_bytes(val, blocks, v)?;
        }
        Enc::ByteArrayStop { stop, id } => {
            let b = blocks
                .get_mut(*id as usize)
                .and_then(Option::as_mut)
                .ok_or(())?;
            b.data.extend_from_slice(v);
            b.data.push(*stop);
        }
        Enc::Beta { offset, nbits } => {
            let b = blocks[DS_CORE].as_mut().ok_or(())?;
            for &x in v {
                b.store_bits(
                    i64::from(i32::from(x as i8).wrapping_add(*offset)) as u64,
                    *nbits,
                );
            }
        }
    }
    Ok(())
}

/// The preservation map of `cram_encode_compression_header` (cram_encode.c:122-250) for a
/// container of records: the keys in `khash` order, and their count. `sm` is the five
/// substitution bytes, `td` the tag dictionary block.
pub(super) fn preservation_map(
    rn: u8,
    ap: u8,
    rr: bool,
    qo: bool,
    sm: [u8; 5],
    td: &[u8],
) -> Result<(Vec<u8>, i32), ()> {
    let mut pm: KhStr<u8> = KhStr::new();
    let mut put = |k: &[u8], v: u8| -> Res {
        let (b, _) = pm.put_key(k.to_vec())?;
        *pm.val_mut(b) = v;
        Ok(())
    };
    put(b"RN", rn)?;
    put(b"SM", 0)?;
    put(b"TD", 0)?;
    put(b"AP", ap)?;
    if rr {
        put(b"RR", 0)?;
    }
    if qo {
        put(b"QO", 0)?;
    }
    let mut map = Vec::new();
    let mut mc = 0;
    for k in 0..pm.end() {
        if !pm.exist(k) {
            continue;
        }
        let key = pm.key_ref(k).clone();
        map.extend_from_slice(&key);
        match key.as_slice() {
            b"SM" => map.extend_from_slice(&sm),
            b"TD" => {
                itf8_put(&mut map, td.len() as i32);
                map.extend_from_slice(td);
            }
            _ => map.push(*pm.val(k)),
        }
        mc += 1;
    }
    Ok((map, mc))
}

/// `cram_write_container(fd, c)` (cram_io.c:1158-1215): the container header's bytes.
pub fn container_bytes(c: &Container, major: u8) -> Vec<u8> {
    let mut o = Vec::new();
    o.extend_from_slice(&c.length.to_le_bytes());
    if c.multi_seq {
        itf8_put(&mut o, -2);
        itf8_put(&mut o, 0);
        itf8_put(&mut o, 0);
    } else {
        itf8_put(&mut o, c.ref_seq_id);
        itf8_put(&mut o, c.ref_seq_start as i32);
        itf8_put(&mut o, c.ref_seq_span as i32);
    }
    itf8_put(&mut o, c.num_records);
    if major >= 3 {
        ltf8_put(&mut o, c.record_counter);
    } else {
        itf8_put(&mut o, c.record_counter as i32);
    }
    ltf8_put(&mut o, c.num_bases);
    itf8_put(&mut o, c.num_blocks);
    itf8_put(&mut o, c.landmarks.len() as i32);
    for &l in &c.landmarks {
        itf8_put(&mut o, l);
    }
    if major >= 3 {
        let crc = crate::deflate::crc32(0, &o);
        o.extend_from_slice(&crc.to_le_bytes());
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn substitution_codes_follow_the_matrix() {
        // CRAM_SUBST_MATRIX "CGTN GTAN CATN GCAN ACGT"
        assert_eq!(sub_code(b'A', b'C'), 0);
        assert_eq!(sub_code(b'A', b'N'), 3);
        assert_eq!(sub_code(b'C', b'A'), 2);
        assert_eq!(sub_code(b'G', b'T'), 2);
        assert_eq!(sub_code(b'T', b'G'), 0);
        assert_eq!(sub_code(b'N', b'T'), 3);
        // a reference base outside ACGTN: the generic row
        assert_eq!(sub_code(b'R', b'A'), 0);
        assert_eq!(sub_code(b'R', b'T'), 3);
        assert_eq!(sub_code(b'r', b'G'), 2);
    }

    #[test]
    fn decoder_tlen_rule_for_a_pair() {
        let mk = |apos, dec_aend, flags| CRec {
            flags,
            apos,
            dec_aend,
            ..CRec::default()
        };
        // first read leftmost
        assert_eq!(
            decoded_tlens(&mk(100, 150, 64), &mk(120, 200, 128)),
            (101, -101)
        );
        // same start, first read ends first: + to the first, whatever READ1 says
        assert_eq!(
            decoded_tlens(&mk(100, 150, 128), &mk(100, 200, 64)),
            (101, -101)
        );
        // same start and end: READ1 decides
        assert_eq!(
            decoded_tlens(&mk(100, 200, 128), &mk(100, 200, 64)),
            (-101, 101)
        );
        assert_eq!(
            decoded_tlens(&mk(100, 200, 64), &mk(100, 200, 128)),
            (101, -101)
        );
        // second read leftmost
        assert_eq!(
            decoded_tlens(&mk(120, 200, 64), &mk(100, 150, 128)),
            (-101, 101)
        );
    }

    /// A reference of 120 bases for an `@SQ` line of `LN:100`: its reader takes the length
    /// of a FASTA file, but goes by `LN` when it finds the reference by M5, as this writer
    /// did, and fills in N behind it. Measured on samtools 1.25 with a local `REF_PATH`,
    /// which no differential test sets.
    #[test]
    fn a_reference_found_by_m5_is_read_by_ln() {
        for (by_m5, end, off) in [(true, 101, true), (true, 100, false), (false, 101, false)] {
            let mut err = Vec::new();
            let mut log = Log::new(&mut err);
            let mut h = SamHdr::new();
            h.add_lines(b"@SQ\tSN:c1\tLN:100\n", &mut log)
                .expect("header");
            h.fill_hrecs(&mut log).expect("header lines");
            let (pos, seq) = (end - 19, "C".repeat(20));
            let line = format!("r\t0\tc1\t{pos}\t30\t20M\t*\t0\t0\t{seq}\t*");
            let mut b = Bam1::default();
            assert!(crate::sam::sam_parse1(line.as_bytes(), &mut h, &mut b, &mut log) >= 0);
            let mut store = RefStore::new(h.hrecs.as_ref());
            let lines = h.hrecs.as_ref().expect("lines");
            store.refs.borrow_mut().refs2id(lines, &mut log);
            // loaded, and held by another user
            if let Some(e) = store.refs.borrow_mut().entry_mut(0) {
                e.seq = Some(Arc::new(vec![b'A'; 120]));
                (e.length, e.is_md5, e.validated_md5, e.count) = (120, by_m5, true, 1);
            }
            store.shared_ref = true;
            let mut fd = EncFd::new(h, store);
            let mut c = Container::new(10, 1);
            c.new_slice();
            c.slices[0].hdr.num_records = 1;
            (c.curr_slice, c.curr_rec, c.curr_c_rec) = (1, 1, 1);
            c.bams.push(b);
            let again = fd
                .encode_container(&mut c, None, &mut log)
                .expect("encoded");
            let done = match again {
                Some(a) => fd.encode_again(&mut c, *a, &mut log),
                None => fd.finish_container(&mut c, &mut log),
            };
            let err = String::from_utf8_lossy(&err).into_owned();
            assert_eq!((done, c.no_ref), (Ok(()), off), "{by_m5} {end}: {err}");
            assert_eq!(err.contains("without a reference"), off, "{err}");
        }
    }

    #[test]
    fn md_compare_is_case_blind_and_stops_at_nul() {
        assert!(strncasecmp(b"10A5", b"10a5\0rest"));
        assert!(!strncasecmp(b"10A5", b"10A6\0"));
        assert!(!strncasecmp(b"10A", b"10A5\0"));
        assert!(strncasecmp(b"10A5", b"10A5"));
    }
}
