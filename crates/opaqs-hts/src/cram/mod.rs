//! CRAM reading and writing (htslib 1.25 `cram/`): CRAM 2.0, 2.1, 3.0 and 3.1 decoded to BAM
//! records as `sam_read1` gives them with no thread pool, and written. Worker threads
//! uncompress blocks and decode whole slices ahead of the reader (`ahead`, `early`) and
//! compress the blocks of several containers side by side ([`write`], [`encode`]).
//!
//! * [`io`]: varints, blocks and their compression methods, containers, the file
//!   definition and the header container, the EOF check.
//! * [`codecs`]: the CRAM encodings (EXTERNAL, HUFFMAN, BETA, SUBEXP, GAMMA, BYTE_ARRAY_LEN,
//!   BYTE_ARRAY_STOP).
//! * [`decode`]: compression header, slices, records, MD/NM, mates.
//! * [`refs`]: the reference sequences a slice needs, with the M5 lookup through
//!   `REF_CACHE` / `REF_PATH` (local folders only).
//! * [`index`]: `.crai` loading and queries; the reader keeps the index, the range of a
//!   region query (`fd->range`) and the seeks of the iterators (`cram_seek_to_refpos`,
//!   `cram_pseek`, `cram_ptell`).
//! * [`build`]: `.crai` building (`cram_index_build`), written through BGZF's gzip mode.
//! * [`enc`], [`encode`], [`write`]: CRAM 2.0, 2.1, 3.0 and 3.1 writing: block
//!   compression and the codec choice, records to slices and containers, the file
//!   definition, the header container, the containers and the EOF container (phases 7d-1 and
//!   7d-2: `embed_ref`, `lossy_names`, `--write-index`).
//! * [`cat`], [`reheader`]: the container copies of `samtools cat` (`cram_cat`,
//!   `cram_transcode_rg`) and `samtools reheader` (`cram_reheader`, in place for CRAM 2 and 3)
//!
//! Not here: CRAM 1.x input; CRAM 1.0 output.

mod ahead;
mod bases;
pub mod build;
pub mod cat;
pub mod codecs;
pub mod decode;
mod early;
pub mod enc;
pub mod encode;
pub mod external;
pub mod genref;
#[cfg(test)]
mod hostile;
pub mod index;
pub mod io;
pub mod m5;
mod quick;
pub mod refs;
pub mod reheader;
mod tobam;
pub mod write;

use crate::header::SamHdr;
use crate::hfile::HFile;
use crate::log::{Errno, Log};
use crate::record::{Bam1, SetAln, bam_set1};
use decode::{CompHdr, DecodeCtx, Slice};
use early::Live;
use quick::Few;
use refs::RefStore;
use std::sync::Arc;

/// `cram_range`: `refid` -2 means no range (the whole file), -1 the unmapped reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CramRange {
    pub refid: i32,
    pub start: i64,
    pub end: i64,
}

/// `HTS_IDX_NOCOOR`, `HTS_IDX_START`, `HTS_IDX_REST`, `HTS_IDX_NONE`.
const IDX_NOCOOR: i32 = -2;
const IDX_START: i32 = -3;
const IDX_REST: i32 = -4;
const IDX_NONE: i32 = -5;

/// What [`CramReader::walk_slices`] meets.
#[derive(Debug)]
pub enum WalkEvent<'b> {
    /// A slice header (`cram_slice_hdr_get_coords`, `cram_slice_hdr_get_embed_ref_id`).
    Slice(&'b decode::SliceHdr),
    /// A block of that slice holding its embedded reference; `uncompressed` false when
    /// `cram_uncompress_block` failed (the data are then as read).
    Block {
        slice: &'b decode::SliceHdr,
        block: &'b io::Block,
        uncompressed: bool,
    },
}

/// What [`CramReader::size_walk`] meets (samtools cram_size.c, `cram_size`).
#[derive(Debug, Clone, Copy)]
pub enum SizeEvent<'b> {
    /// A container with records (not an empty one), before its compression header is read.
    Container(&'b io::ContainerHdr),
    /// Its decoded compression header.
    CompHdr(&'b CompHdr),
    /// A slice header (`cram_decode_slice_header`).
    Slice(&'b decode::SliceHdr),
    /// A data block of that slice, as read (not uncompressed).
    Block(&'b io::Block),
}

/// A container being read (`cram_container`).
struct Container {
    hdr: io::ContainerHdr,
    comp: Option<Arc<CompHdr>>,
    curr_slice: i32,
    curr_slice_mt: i32,
    max_slice: i32,
    slice: Option<Slice>,
}

/// A CRAM file open for reading (`cram_fd`).
pub struct CramReader<'a> {
    hf: HFile<'a>,
    pub major: u8,
    pub minor: u8,
    /// `fd->header`: the header as the file holds it, @SQ lengths fixed by a `.fai`.
    pub header: SamHdr,
    /// `fd->eof`: 1 at open and after the EOF container, 2 when the file ends without it,
    /// 0 while reading.
    pub eof: i32,
    empty_container: bool,
    pub decode_md: i32,
    pub required_fields: i32,
    pub ignore_md5: bool,
    pub prefix: Vec<u8>,
    pub embed_ref: i32,
    pub store: RefStore,
    /// `errno` as the C reader leaves it (`ERANGE` after the open: `hts_hopen` sets
    /// `decode_md` to -1 through `CHECK_RANGE`).
    pub errno: Option<Errno>,
    /// An `errno` a system call of the last read set (C's global, which the callers'
    /// read loops do not reset): moved to `HtsFile::errno_event`.
    pub errno_event: Option<Errno>,
    /// The "EOF marker is absent" warning is `hts_close`'s: logged by
    /// `HtsFile::close_log` when set, else when the read that meets the end returns.
    pub defer_eof_warning: bool,
    pool: bool,
    /// The worker threads' side of the reading.
    ahead: Option<Box<ahead::Ahead>>,
    /// The `SO` of the first @HD line: is it `coordinate`, and the unknown values that
    /// `sam_hrecs_sort_order` logs each time it is asked.
    so_coord: bool,
    so_unknown: Vec<Vec<u8>>,
    containers: Few<Container>,
    next_id: u64,
    ctr: Option<u64>,
    ctr_mt: Option<u64>,
    pub eof_warned: bool,
    /// `fd->index`: a loaded `.crai`.
    pub index: Option<index::CraiIndex>,
    /// `fd->range`.
    pub range: CramRange,
    /// `fd->ooc`: out of containers (a range query met its end).
    ooc: bool,
    /// `fd->first_container` and `fd->curr_position` (`cram_pseek`, `cram_ptell`).
    pub first_container: i64,
    pub curr_position: i64,
}

/// What a failed open logs after `[E::hts_hopen] Failed to open file`: `errno` (C prints
/// it only when it is not 0).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CramOpenError(pub Option<Errno>);

impl<'a> CramReader<'a> {
    /// `cram_dopen(fp, filename, "r")`, then `decode_md = -1` as `hts_hopen` sets it.
    pub fn open(
        mut hf: HFile<'a>,
        filename: &str,
        log: &mut Log<'_>,
    ) -> Result<Self, CramOpenError> {
        let Some((major, minor)) = io::read_file_def(&mut hf, log) else {
            return Err(CramOpenError(hf.err));
        };
        if !(2..4).contains(&major) {
            log.error(
                "cram_dopen",
                format!(
                    "CRAM version {major}.{minor} input is not yet ported in OpaqsRustySamtools"
                ),
            );
            return Err(CramOpenError(Some(Errno::NotPorted)));
        }
        let Some((text, hdr_bytes)) = io::read_sam_hdr(&mut hf, major, minor, log) else {
            return Err(CramOpenError(hf.err));
        };
        let first_container = 26 + hdr_bytes;
        let mut header = SamHdr::new();
        if !text.is_empty() && header.add_lines(&text, log).is_err() {
            return Err(CramOpenError(hf.err));
        }
        if header.hrecs.is_none() && header.fill_hrecs(log).is_err() {
            return Err(CramOpenError(hf.err));
        }
        let prefix = match filename.rfind('/') {
            Some(p) => filename.as_bytes()[p + 1..].to_vec(),
            None => filename.as_bytes().to_vec(),
        };
        let store = RefStore::new(header.hrecs.as_ref());
        let (so_coord, so_unknown) = sort_order(&header);
        Ok(Self {
            hf,
            major,
            minor,
            header,
            eof: 1,
            empty_container: false,
            decode_md: -1,
            required_fields: i32::MAX,
            ignore_md5: false,
            prefix,
            embed_ref: -1,
            store,
            errno: Some(Errno::Range),
            errno_event: None,
            defer_eof_warning: false,
            pool: false,
            ahead: None,
            so_coord,
            so_unknown,
            containers: Few::new(),
            next_id: 0,
            ctr: None,
            ctr_mt: None,
            eof_warned: false,
            index: None,
            range: CramRange {
                refid: -2,
                start: 0,
                end: 0,
            },
            ooc: false,
            first_container,
            curr_position: first_container,
        })
    }

    /// `cram_seek(fd, offset, SEEK_SET)`: 0, or -1 (the failure stays on the stream for
    /// `hclose`, as `hseek` records it in `has_errno`).
    fn seek_set(&mut self, offset: i64) -> i32 {
        self.ooc = false;
        self.hseek_set(offset)
    }

    /// `hseek(fd->fp, offset, SEEK_SET)`.
    fn hseek_set(&mut self, offset: i64) -> i32 {
        let r = if offset < 0 {
            Err(Errno::Inval)
        } else {
            self.hf
                .seek(std::io::SeekFrom::Start(offset as u64))
                .map(|_| ())
        };
        match r {
            Ok(()) => 0,
            Err(e) => {
                self.hf.seek_err = Some(e);
                self.errno = Some(e);
                -1
            }
        }
    }

    /// `hseek(fd->fp, offset, SEEK_CUR)`: relative to the stream's position (`htell`).
    fn hseek_cur(&mut self, offset: i64) -> i32 {
        let cur = self.hf.tell() as i64;
        match cur.checked_add(offset).filter(|&p| p >= 0) {
            Some(p) => self.hseek_set(p),
            None => {
                let e = if offset < 0 {
                    Errno::Inval
                } else {
                    Errno::Overflow
                };
                self.hf.seek_err = Some(e);
                self.errno = Some(e);
                -1
            }
        }
    }

    /// `cram_seek(fd, offset, SEEK_CUR)`.
    fn seek_cur(&mut self, offset: i64) -> i32 {
        self.ooc = false;
        self.hseek_cur(offset)
    }

    /// Frees `fd->ctr` and `fd->ctr_mt` when there is a current container, as
    /// `cram_seek_to_refpos` and `cram_pseek` do; true when there was one.
    fn drop_containers(&mut self) -> bool {
        let Some(c) = self.ctr else {
            return false;
        };
        self.containers.remove(&c);
        if let Some(m) = self.ctr_mt
            && m != c
        {
            self.containers.remove(&m);
        }
        self.ctr = None;
        self.ctr_mt = None;
        self.ooc = false;
        true
    }

    /// `cram_seek_to_refpos(fd, r)`: 0, -1 on failure, -2 when the index has nothing there.
    fn seek_to_refpos(&mut self, r: CramRange, log: &mut Log<'_>) -> i32 {
        if r.refid == IDX_NONE {
            self.range = r;
            return -2;
        }
        let e = match &self.index {
            Some(ix) => ix.query(r.refid, r.start, None, log),
            None => Ok(None),
        };
        match e {
            Ok(Some(id)) => {
                let off = self.index.as_ref().map_or(0, |ix| ix.entry(id).offset);
                if self.seek_set(off) != 0 {
                    self.range = r;
                    return -1;
                }
            }
            Ok(None) => {
                self.range = r;
                return -2;
            }
            Err(_) => {
                self.range = r;
                return -1;
            }
        }
        self.range = r;
        if r.refid == IDX_NOCOOR {
            self.range.refid = -1;
            self.range.start = 0;
        } else if r.refid == IDX_START || r.refid == IDX_REST {
            self.range.refid = -2;
        }
        if self.drop_containers() {
            self.eof = 0;
        }
        0
    }

    /// `cram_set_option(fd, CRAM_OPT_RANGE, &r)`: the seek to the first container of the
    /// range, then `required_fields |= SAM_POS` while a range is set.
    pub fn set_range(&mut self, r: CramRange, log: &mut Log<'_>) -> i32 {
        let ret = self.seek_to_refpos(r, log);
        if self.range.refid != -2 {
            self.required_fields |= decode::SAM_POS;
        }
        ret
    }

    /// `cram_set_option(fd, CRAM_OPT_RANGE_NOSEEK, &r)`.
    pub fn set_range_noseek(&mut self, r: CramRange) {
        self.range = r;
        if r.refid == IDX_NOCOOR {
            self.range.refid = -1;
            self.range.start = 0;
        } else if r.refid == IDX_START || r.refid == IDX_REST {
            self.range.refid = -2;
        }
        if self.range.refid != -2 {
            self.required_fields |= decode::SAM_POS;
        }
        self.ooc = false;
        self.eof = 0;
    }

    /// `cram_pseek(fd, offset, SEEK_SET)`: 0, or -1.
    pub fn pseek(&mut self, offset: i64) -> i32 {
        if self.seek_set(offset) != 0
            && self.seek_cur(offset.wrapping_sub(self.first_container)) != 0
        {
            return -1;
        }
        self.curr_position = offset;
        self.drop_containers();
        0
    }

    /// `cram_ptell(fd)`: `fd->curr_position`, moved past the current container once its
    /// last record has been read.
    pub fn ptell(&mut self) -> i64 {
        if let Some(c) = self.ctr
            && let Some(ct) = self.containers.get(&c)
            && let Some(s) = &ct.slice
            && s.max_rec != 0
            && i64::from(ct.curr_slice) + (s.curr_rec / s.max_rec) as i64 > i64::from(ct.max_slice)
        {
            self.curr_position += ct.hdr.offset + i64::from(ct.hdr.length);
        }
        self.curr_position
    }

    /// `cram_index_load(fd, fn, fn_idx)`: true when an index is loaded (or already was).
    /// `errno` gets what the search for the index file leaves.
    pub fn index_load(
        &mut self,
        fname: &str,
        fn_idx: Option<&str>,
        log: &mut Log<'_>,
        errno: &mut Option<Errno>,
    ) -> bool {
        if self.index.is_some() {
            return true;
        }
        // C's errno is global: what the reader left (ERANGE after the open) is what a
        // failure here reports unless a call below sets it
        if errno.is_none() {
            *errno = self.errno;
        }
        let delim = crate::htsfile::HTS_IDX_DELIM;
        let found;
        let fn_idx = match fn_idx {
            Some(f) => f,
            None => {
                if let Some(p) = fname.find(delim) {
                    &fname[p + delim.len()..]
                } else {
                    match crate::index::check_local_crai(fname, log, errno) {
                        Some(f) => {
                            found = f;
                            found.as_str()
                        }
                        None => {
                            log.error(
                                "cram_index_load",
                                format!("Could not retrieve index file for '{fname}'"),
                            );
                            return false;
                        }
                    }
                }
            }
        };
        let opened = crate::hfile::hopen(fn_idx, None, log)
            .and_then(|hf| crate::bgzfio::BgzfReader::new(hf, Some(fn_idx), log));
        let mut fp = match opened {
            Ok(f) => f,
            Err(e) => {
                *errno = Some(e);
                log.error(
                    "cram_index_load",
                    format!("Could not open index file '{fn_idx}'"),
                );
                return false;
            }
        };
        let mut kstr: Vec<u8> = Vec::new();
        let mut buf = vec![0u8; 65536];
        let len = loop {
            let n = fp.read(&mut buf, log);
            if n <= 0 {
                break n;
            }
            kstr.extend_from_slice(&buf[..n as usize]);
        };
        if len < 0 || kstr.is_empty() {
            return false;
        }
        if fp.errcode != 0 || fp.hf.err.is_some() || fp.hf.seek_err.is_some() {
            return false;
        }
        let nref = self.header.n_targets() as i32;
        match index::CraiIndex::parse(&kstr, nref, log) {
            Ok(ix) => {
                self.index = Some(ix);
                true
            }
            Err(_) => false,
        }
    }

    /// `cram_index_free(fd)` (what `hts_idx_destroy` does to a CRAM index).
    pub fn index_free(&mut self) {
        self.index = None;
    }

    /// The reading stream (for its error state).
    pub fn hfile(&self) -> &HFile<'a> {
        &self.hf
    }

    /// `cram_check_EOF`.
    pub fn check_eof(&mut self) -> i32 {
        io::check_eof(&mut self.hf, self.major, self.minor)
    }

    /// `cram_set_voption` for an option a reader can be given, by its `hts_opt_add` name
    /// (lower case); `ival` is its integer value, `sval` the text. `Err(errno)` on failure,
    /// after the messages C logs.
    pub fn set_option(
        &mut self,
        key: &str,
        ival: i64,
        sval: &[u8],
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        let range = |v: i64, lo: i64, hi: i64| -> Result<(), Option<Errno>> {
            if v < lo || v > hi {
                Err(Some(Errno::Range))
            } else {
                Ok(())
            }
        };
        let iv = ival as i32;
        match key {
            "decode_md" => {
                self.decode_md = iv;
                range(i64::from(iv), 0, 1)?;
            }
            "name_prefix" => self.prefix = sval.to_vec(),
            "embed_ref" => {
                self.embed_ref = iv;
                range(i64::from(iv), -1, 2)?;
            }
            "ignore_md5" => {
                self.ignore_md5 = iv != 0;
                range(i64::from(iv), 0, 1)?;
            }
            "required_fields" => {
                self.required_fields = iv;
                range(i64::from(iv), 0, 0x8000 * 2 - 1)?;
                if self.range.refid != -2 {
                    self.required_fields |= decode::SAM_POS;
                }
            }
            "reference" => {
                let is_err = self.embed_ref <= 0;
                self.store.refs.borrow_mut().base_errno = self.errno;
                if let Err(e) = self
                    .store
                    .load_reference(&mut self.header, Some(sval), is_err, log)
                {
                    self.errno = e.or(self.errno);
                    return Err(self.errno);
                }
                // what the look for a missing `.fai` left, now that it is built: it stays C's
                // errno until a call that fails, and is no error of the first read
                let left = self.store.refs.borrow_mut().errno.take();
                self.errno = left.or(self.errno);
            }
            "version" => {
                // sscanf(s, "%d.%d", &major, &minor) == 2
                let (ma, u1) = crate::record::strtol(sval, 10);
                let parsed = if u1 > 0 && sval.get(u1) == Some(&b'.') {
                    let (mi, u2) = crate::record::strtol(&sval[u1 + 1..], 10);
                    (u2 > 0).then_some((ma as i32, mi as i32))
                } else {
                    None
                };
                let Some((ma, mi)) = parsed else {
                    let mut m = b"Malformed version string ".to_vec();
                    m.extend_from_slice(sval);
                    log.error("cram_set_voption", m);
                    return Err(self.errno);
                };
                let ok = matches!((ma, mi), (1..=3, 0) | (2..=3, 1));
                if !ok {
                    log.error(
                        "cram_set_voption",
                        "Unknown version string; use 1.0, 2.0, 2.1, 3.0 or 3.1",
                    );
                    self.errno = Some(Errno::Inval);
                    return Err(self.errno);
                }
                self.major = ma as u8;
                self.minor = mi as u8;
            }
            "nthreads" => {
                if self.pool {
                    return Err(self.errno);
                }
                if iv >= 1 {
                    self.pool = true;
                    self.store.shared_ref = true;
                }
            }
            // writer settings, the level and the profiles: stored by C, unused by a reader
            _ => {}
        }
        Ok(())
    }

    fn new_container(&mut self, hdr: io::ContainerHdr) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        self.containers.insert(
            id,
            Container {
                curr_slice: 0,
                curr_slice_mt: 0,
                max_slice: hdr.num_landmarks,
                hdr,
                comp: None,
                slice: None,
            },
        );
        id
    }

    /// `cram_read_container`: the new container's id.
    fn read_container(&mut self, log: &mut Log<'_>) -> Option<u64> {
        let h = self.read_container_hdr(log)?;
        Some(self.new_container(h))
    }

    /// `cram_set_option(fd, CRAM_OPT_THREAD_POOL, &p)`, for the uncompressing: from here on
    /// the pool's workers do the blocks of the coming slices. What the reader gives, says
    /// and does stays the same.
    pub fn set_threads(&mut self, pool: &crate::tpool::Pool) {
        if self.ahead.is_none() {
            self.ahead = Some(Box::new(ahead::Ahead::new(pool)));
        }
    }

    /// `cram_read_container`, the header only (`fd->eof` and `fd->empty_container` set).
    fn read_container_hdr(&mut self, log: &mut Log<'_>) -> Option<io::ContainerHdr> {
        self.eof = 0;
        let head = self.hf.tell();
        match io::read_container(
            &mut self.hf,
            self.major,
            self.minor,
            self.empty_container,
            log,
        ) {
            io::ContainerRead::Ok(h) => {
                self.empty_container =
                    h.num_records == 0 && h.ref_seq_id == -1 && h.ref_seq_start == 0x0045_4f46;
                if let Some(a) = &mut self.ahead {
                    let body = self.hf.tell();
                    let end = body + u64::try_from(h.length).unwrap_or(0);
                    a.container(head, (body, end), h.ref_seq_start);
                }
                Some(h)
            }
            io::ContainerRead::End(e) => {
                self.eof = e;
                None
            }
            io::ContainerRead::Fail => None,
        }
    }

    /// The container walk of `samtools reference -e` (reference.c `cram2ref`, :183-272), from
    /// where the file stands (after the header, or where a region query sought): each
    /// `cram_read_container`; the one block of an empty container; else the compression
    /// header block, then for each landmark a slice header block (`cram_decode_slice_header`)
    /// and its `num_blocks` blocks. `f` is told each slice header ([`WalkEvent::Slice`];
    /// `Ok(false)` is the end of the region and stops the walk) and each block of the slice
    /// whose content id is the slice's embedded reference id ([`WalkEvent::Block`], after
    /// `cram_uncompress_block`, whose result C ignores). `Err(None)` is C's `goto err` (a
    /// block or a slice header that does not read), and here also a container header that does
    /// not read, which C takes for the end of the file ([`CramReader::ended`]).
    pub fn walk_slices<E>(
        &mut self,
        log: &mut Log<'_>,
        mut f: impl FnMut(WalkEvent<'_>, &mut Log<'_>) -> Result<bool, E>,
    ) -> Result<(), Option<E>> {
        let (major, ignore_md5) = (self.major, self.ignore_md5);
        while let Some(c) = self.read_container_hdr(log) {
            if self.empty_container {
                io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(None)?;
                continue;
            }
            // the compression header, read and dropped
            io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(None)?;
            for _ in 0..c.num_landmarks {
                let mut b = io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(None)?;
                let h = decode::decode_slice_header(&mut b, major, log).ok_or(None)?;
                if !f(WalkEvent::Slice(&h), log).map_err(Some)? {
                    return Ok(());
                }
                for _ in 0..h.num_blocks {
                    let mut b = io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(None)?;
                    if b.content_id == h.ref_base_id {
                        let uncompressed = io::uncompress_block(&mut b, log).is_ok();
                        f(
                            WalkEvent::Block {
                                slice: &h,
                                block: &b,
                                uncompressed,
                            },
                            log,
                        )
                        .map_err(Some)?;
                    }
                }
            }
        }
        self.ended(log).map_err(|()| None)
    }

    /// `Ok` when a walk over the containers stopped at the end of the file; `Err`, logged,
    /// when a container header did not read: C stops there too and goes on as if the file
    /// had ended, exit status 0 (ledger D17).
    fn ended(&self, log: &mut Log<'_>) -> Result<(), ()> {
        if self.eof != 0 && self.hf.err.is_none() {
            return Ok(());
        }
        log.error(
            "cram_read_container",
            "A container header does not read: the file is damaged or cut short",
        );
        Err(())
    }

    /// The container walk of `samtools cram-size` (cram_size.c `cram_size`, :436-552): each
    /// `cram_read_container`; the one block of an empty container (read and dropped); else
    /// the compression header block, decoded; for each landmark the slice header block and
    /// its `num_blocks` blocks. `Err(())` is C's `goto err` (a block, the compression header
    /// or a slice header that does not read, or `f` failing), and here also a container
    /// header that does not read ([`CramReader::ended`]).
    pub fn size_walk(
        &mut self,
        log: &mut Log<'_>,
        mut f: impl FnMut(SizeEvent<'_>, &mut Log<'_>) -> Result<(), ()>,
    ) -> Result<(), ()> {
        let (major, ignore_md5) = (self.major, self.ignore_md5);
        while let Some(c) = self.read_container_hdr(log) {
            if self.empty_container {
                io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(())?;
                continue;
            }
            f(SizeEvent::Container(&c), log)?;
            let mut b = io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(())?;
            let comp = decode::decode_compression_header(&mut b, major, log).ok_or(())?;
            f(SizeEvent::CompHdr(&comp), log)?;
            for _ in 0..c.num_landmarks {
                let mut b = io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(())?;
                let h = decode::decode_slice_header(&mut b, major, log).ok_or(())?;
                f(SizeEvent::Slice(&h), log)?;
                for _ in 0..h.num_blocks {
                    let b = io::read_block(&mut self.hf, major, ignore_md5, log).ok_or(())?;
                    f(SizeEvent::Block(&b), log)?;
                }
            }
        }
        self.ended(log)
    }

    /// The container step of `samtools cat` (bam_cat.c `cram_cat`, :497-512): the next
    /// container that is not empty (the one block of an empty container is read and
    /// dropped). `Ok(None)` when no container is left (`cram_eof`), `Err` when one or its
    /// block does not read. A read error at a container boundary is C's end of the file (its
    /// `fd->eof` is set by any length that does not read); here it is an error (ledger D17).
    pub fn cat_next_container(
        &mut self,
        log: &mut Log<'_>,
    ) -> Result<Option<io::ContainerHdr>, ()> {
        loop {
            let Some(c) = self.read_container_hdr(log) else {
                if let Some(e) = self.hf.err {
                    log.error(
                        "cram_read_container",
                        format!("Error reading the input: {}", e.strerror()),
                    );
                    return Err(());
                }
                return if self.eof != 0 { Ok(None) } else { Err(()) };
            };
            if self.empty_container {
                io::read_block(&mut self.hf, self.major, self.ignore_md5, log).ok_or(())?;
                continue;
            }
            return Ok(Some(c));
        }
    }

    /// `cram_read_container(fd)`, the header only, empty containers included (`None` at the
    /// end or on a failure: [`CramReader::eof_state`] says which).
    pub fn read_any_container(&mut self, log: &mut Log<'_>) -> Option<io::ContainerHdr> {
        self.read_container_hdr(log)
    }

    /// `cram_eof(fd)`: 0 while reading, 1 after the EOF container (or the end of CRAM 2.0), 2
    /// at the end of a file without one.
    pub fn eof_state(&self) -> i32 {
        self.eof
    }

    /// `hseek(fd->fp, offset, SEEK_SET)` (0 or -1; a failure stays on the stream for
    /// `hclose`).
    pub fn hseek_abs(&mut self, offset: i64) -> i32 {
        self.hseek_set(offset)
    }

    /// `cram_read_block(fd)`: the next block as stored.
    pub fn read_raw_block(&mut self, log: &mut Log<'_>) -> Option<io::Block> {
        io::read_block(&mut self.hf, self.major, self.ignore_md5, log)
    }

    /// `htell(fd->fp)`: where the reader stands in the file.
    pub fn htell(&self) -> u64 {
        self.hf.tell()
    }

    /// Reads and decodes a container's compression header block; false as C's NULL.
    fn read_comp_header(&mut self, id: u64, log: &mut Log<'_>) -> bool {
        let Some(mut b) = io::read_block(&mut self.hf, self.major, self.ignore_md5, log) else {
            return false;
        };
        if b.content_type != io::COMPRESSION_HEADER {
            return false;
        }
        let Some(comp) = decode::decode_compression_header(&mut b, self.major, log) else {
            return false;
        };
        if !comp.ap_delta {
            for v in &self.so_unknown {
                let mut m = b"Unknown sort order field: ".to_vec();
                m.extend_from_slice(v);
                log.error("sam_hrecs_sort_order", m);
            }
            if !self.so_coord {
                self.store.unsorted = true;
            }
        }
        let comp = Arc::new(comp);
        if let Some(a) = &mut self.ahead {
            a.comp_header(self.hf.tell(), &comp);
        }
        if let Some(c) = self.containers.get_mut(&id) {
            c.comp = Some(comp);
        }
        true
    }

    /// Whether a container lies before the range (`cram_first_slice`'s skip test).
    fn before_range(&self, h: &io::ContainerHdr) -> bool {
        let r = self.range;
        h.ref_seq_id != -2
            && (h.ref_seq_id < r.refid
                || (r.refid >= 0
                    && h.ref_seq_id == r.refid
                    && h.ref_seq_start + h.ref_seq_span - 1 < r.start))
    }

    /// `cram_first_slice`.
    fn first_slice(&mut self, log: &mut Log<'_>) -> Option<u64> {
        let mut c;
        loop {
            if let Some(old) = self.ctr.take() {
                self.containers.remove(&old);
            }
            let id = self.read_container(log)?;
            self.ctr = Some(id);
            if self.containers[&id].hdr.length != 0 {
                c = id;
                break;
            }
        }
        if self.range.refid != -2 {
            // the first container may still lie before the range (missing index entries)
            while self.before_range(&self.containers[&c].hdr) {
                let len = i64::from(self.containers[&c].hdr.length);
                if goes_back(len, log) || self.seek_cur(len) != 0 {
                    return None;
                }
                self.containers.remove(&c);
                self.ctr = None;
                loop {
                    let id = self.read_container(log)?;
                    self.ctr = Some(id);
                    if self.containers[&id].hdr.length != 0 {
                        c = id;
                        break;
                    }
                    // C leaks the empty container here; nothing reads it again
                    self.containers.remove(&id);
                }
            }
            let rid = self.containers[&c].hdr.ref_seq_id;
            if rid != -2 && rid != self.range.refid {
                self.eof = 1;
                return None;
            }
        }
        if !self.read_comp_header(c, log) {
            return None;
        }
        Some(c)
    }

    /// The range test of `cram_next_slice` for a new container or slice header: `Some(true)`
    /// out of containers (past the range), `Some(false)` before the range (skip it),
    /// `None` inside.
    fn range_test(&self, ref_seq_id: i32, start: i64, span: i64) -> Option<bool> {
        Self::range_test_of(self.range, ref_seq_id, start, span)
    }

    fn range_test_of(r: CramRange, ref_seq_id: i32, start: i64, span: i64) -> Option<bool> {
        if r.refid == -2 || ref_seq_id == -2 {
            return None;
        }
        if ref_seq_id != r.refid || (r.refid != -1 && start > r.end) {
            return Some(true);
        }
        if r.refid != -1 && start + span - 1 < r.start {
            return Some(false);
        }
        None
    }

    /// `cram_next_slice` without a thread pool: true when a decoded slice is current.
    #[allow(clippy::too_many_lines)]
    fn next_slice(&mut self, log: &mut Log<'_>) -> bool {
        let c0 = match self.ctr.filter(|c| self.containers.contains_key(c)) {
            Some(c) => c,
            None => match self.first_slice(log) {
                Some(c) => c,
                None => return false,
            },
        };
        let mut c_curr = Some(c0);
        let done = {
            let c = self.containers.get_mut(&c0).expect("current container");
            c.slice = None;
            c.curr_slice == c.max_slice
        };
        if done {
            if self.ctr == Some(c0) {
                self.ctr = None;
            }
            if self.ctr_mt == Some(c0) {
                self.ctr_mt = None;
            }
            self.containers.remove(&c0);
            c_curr = None;
        }
        if self
            .ctr_mt
            .is_none_or(|c| !self.containers.contains_key(&c))
        {
            self.ctr_mt = c_curr;
        }
        let mut s_curr: Option<(u64, Slice, i32)> = None;
        'outer: loop {
            let mut c_next = self.ctr_mt;
            if self.ooc {
                break;
            }
            // empty_container:
            let cn = loop {
                let need_new = match c_next {
                    None => true,
                    Some(c) => {
                        let c = &self.containers[&c];
                        c.curr_slice_mt == c.max_slice
                    }
                };
                if need_new {
                    let id = loop {
                        let Some(id) = self.read_container(log) else {
                            return false;
                        };
                        if self.containers[&id].hdr.length != 0 {
                            break id;
                        }
                        self.containers.remove(&id);
                    };
                    c_next = Some(id);
                    let h = &self.containers[&id].hdr;
                    match self.range_test(h.ref_seq_id, h.ref_seq_start, h.ref_seq_span) {
                        Some(true) => {
                            self.containers.remove(&id);
                            self.ctr_mt = None;
                            self.ooc = true;
                            break 'outer;
                        }
                        Some(false) => {
                            // before the range: skip the container with hseek (not
                            // cram_seek)
                            let skip = i64::from(h.length);
                            self.containers.remove(&id);
                            self.ooc = false;
                            if goes_back(skip, log) || self.hseek_cur(skip) < 0 {
                                return false;
                            }
                            continue 'outer;
                        }
                        None => {}
                    }
                    self.ctr_mt = Some(id);
                    if !self.read_comp_header(id, log) {
                        return false;
                    }
                }
                let cn = c_next.expect("a container");
                if self.containers[&cn].hdr.num_records == 0 {
                    if self.ctr == Some(cn) {
                        self.ctr = None;
                    }
                    if c_curr == Some(cn) {
                        c_curr = None;
                    }
                    if self.ctr_mt == Some(cn) {
                        self.ctr_mt = None;
                    }
                    self.containers.remove(&cn);
                    c_next = None;
                    continue;
                }
                break cn;
            };
            let decode_md = self.decode_md;
            let all = matches!(self.required_fields, 0 | i32::MAX);
            let at = self.hf.tell();
            let mut early = None;
            if self.ahead.is_some() {
                let range = self.range;
                let reader = early::Planner {
                    ctx: self.decode_ctx(),
                    decode_md,
                    hdr: &self.header,
                    store: &self.store,
                    so_coord: self.so_coord,
                    inside: &|id, start, span| {
                        Self::range_test_of(range, id, start, span).is_none()
                    },
                };
                if let Some(a) = &mut self.ahead {
                    a.top_up(&mut self.hf, (self.major, self.minor), all, &reader);
                    early = a.slice_at(at);
                }
            }
            // a slice that a worker has, or is about to have, is read and checked by it
            let early = early.and_then(|t| t.wait().ok().flatten());
            let (given, early) = early
                .and_then(|e| Some((e.read(&mut self.hf, decode_md)?, e)))
                .unzip();
            let mut s = if let Some(s) = given {
                s
            } else if let Some(s) = decode::read_slice(
                &mut self.hf,
                self.major,
                self.ignore_md5,
                decode_md,
                &mut self.ahead,
                log,
            ) {
                s
            } else {
                return false;
            };
            let slice_num = {
                let c = self.containers.get_mut(&cn).expect("next container");
                c.slice = None;
                c.curr_slice_mt += 1;
                c.curr_slice_mt
            };
            s.curr_rec = 0;
            s.max_rec = s.hdr.num_records.max(0) as usize;
            s.last_apos = s.hdr.ref_seq_start;
            match self.range_test(s.hdr.ref_seq_id, s.hdr.ref_seq_start, s.hdr.ref_seq_span) {
                Some(true) => {
                    self.ooc = true;
                    break;
                }
                Some(false) => continue,
                None => {}
            }
            let mut done = None;
            if let Some(e) = early {
                let ctx = self.decode_ctx();
                let (hdr, store) = (&mut self.header, &mut self.store);
                let mut live = Live { hdr, store };
                if e.holds(&ctx, &live) {
                    done = Some(e.adopt(&mut s, &mut live, log));
                } else if let Some(whole) = e.blocks_again() {
                    (s.hdr, s.sb) = (whole.hdr, whole.sb);
                } else {
                    // it was read by the worker, from the same bytes
                    return false;
                }
            }
            let r = done.unwrap_or_else(|| {
                if let Some(a) = &self.ahead {
                    a.hand_out(&mut s.sb.blocks, all);
                }
                self.decode_slice(cn, &mut s, log)
            });
            if r != 0 {
                log.error("cram_next_slice", "Failure to decode slice");
                return false;
            }
            if let Some(a) = &mut self.ahead {
                a.learn(&s.sb.blocks);
            }
            c_curr = Some(cn);
            s_curr = Some((cn, s, slice_num));
            break;
        }
        self.ctr = c_curr;
        match s_curr {
            Some((cn, mut s, slice_num)) => {
                s.curr_rec = 0;
                let c = self.containers.get_mut(&cn).expect("next container");
                c.curr_slice = slice_num;
                c.slice = Some(s);
                true
            }
            None => {
                if let Some(c) = c_curr.and_then(|c| self.containers.get_mut(&c)) {
                    c.slice = None;
                }
                self.eof = 1;
                false
            }
        }
    }

    /// `cram_decode_slice`.
    fn decode_slice(&mut self, cn: u64, s: &mut Slice, log: &mut Log<'_>) -> i32 {
        let c = self.containers.get(&cn).expect("container");
        let Some(comp) = c.comp.clone() else {
            return -1;
        };
        let cont_start = c.hdr.ref_seq_start;
        self.decode_slice_in(&comp, cont_start, s, log)
    }

    /// `cram_decode_slice` of a slice whose container (`comp`, its compression header, and
    /// `cont_start`, its `ref_seq_start`) the caller holds.
    fn decode_slice_in(
        &mut self,
        comp: &CompHdr,
        cont_start: i64,
        s: &mut Slice,
        log: &mut Log<'_>,
    ) -> i32 {
        let ctx = self.decode_ctx();
        let (hdr, store) = (&mut self.header, &mut self.store);
        decode::decode_slice(&ctx, &mut Live { hdr, store }, comp, cont_start, s, log)
    }

    /// The decoding context of `cram_decode_slice`: the reader's settings, `bfd->nrg` and
    /// whether the last read group is "UNKNOWN".
    fn decode_ctx(&self) -> DecodeCtx {
        let h = self.header.hrecs.as_ref();
        let nrg = h.map_or(0, crate::header::Hrecs::nrg);
        let unknown = h
            .filter(|_| nrg > 0)
            .and_then(|h| h.rg_name(nrg - 1))
            .is_some_and(|n| n == b"UNKNOWN");
        DecodeCtx {
            major: self.major,
            required_fields: self.required_fields,
            ignore_md5: self.ignore_md5,
            nrg: nrg as i32,
            unknown_rg: if unknown { nrg as i32 - 1 } else { -1 },
            range_refid: self.range.refid,
        }
    }

    /// `cram_get_seq`: the container and record index of the next record (records outside
    /// a range are skipped; the first one past it ends the range with `eof = 1`).
    fn get_seq(&mut self, log: &mut Log<'_>) -> Option<(u64, usize)> {
        loop {
            let cur = self.ctr.filter(|c| {
                self.containers
                    .get(c)
                    .and_then(|ct| ct.slice.as_ref())
                    .is_some_and(|s| s.curr_rec < s.max_rec)
            });
            let Some(c) = cur else {
                if !self.next_slice(log) {
                    return None;
                }
                continue;
            };
            let r = self.range;
            let ct = self.containers.get_mut(&c).expect("current container");
            let s = ct.slice.as_mut().expect("current slice");
            if r.refid != -2 {
                let cr = &s.crecs[s.curr_rec];
                // unmapped records sought at the end: skip mapped ones mixed in
                if r.refid == -1 && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id < r.refid && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id != r.refid || (r.refid != -1 && cr.apos > r.end) {
                    self.eof = 1;
                    ct.slice = None;
                    return None;
                }
                if r.refid != -1 && cr.aend < r.start {
                    s.curr_rec += 1;
                    continue;
                }
            }
            let rec = s.curr_rec;
            s.curr_rec += 1;
            return Some((c, rec));
        }
    }

    /// `sam_read1` on a CRAM file: >= 0 a record, -1 end of file, -2 an error. The
    /// "EOF marker is absent" warning `hts_close` gives is logged when the end is met.
    pub fn read1(&mut self, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        if self.major < 2 {
            // `version=1.0` on a reader rewrites fd->version; that layout is not ported
            log.error(
                "cram_next_slice",
                format!(
                    "CRAM version {}.{} input is not yet ported in OpaqsRustySamtools",
                    self.major, self.minor
                ),
            );
            return -2;
        }
        self.store.refs.borrow_mut().base_errno = self.errno;
        let ret = match self.get_seq(log) {
            Some((c, rec)) => self.cram_to_bam(c, rec, b, log),
            None => -1,
        };
        if self.hf.err.is_some() {
            self.errno = self.hf.err;
        }
        // a failed reference load (or the M5 lookup before a good one) leaves its errno
        // behind (the C errno is global)
        let left = self.store.refs.borrow_mut().errno.take();
        if let Some(e) = left {
            self.errno = Some(e);
            self.errno_event = Some(e);
        }
        if ret >= 0 {
            return ret;
        }
        if self.eof != 0 {
            if self.eof == 2 && !self.eof_warned && !self.defer_eof_warning {
                self.eof_warned = true;
                log.warning(
                    "hts_close",
                    "EOF marker is absent. The input is probably truncated",
                );
            }
            -1
        } else {
            -2
        }
    }

    /// `cram_to_bam`: the record's `l_data`, or < 0.
    fn cram_to_bam(&mut self, cn: u64, rec: usize, bam: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let rf = self.required_fields;
        let hrecs = self.header.hrecs.as_ref();
        let nrg = hrecs.map_or(0, crate::header::Hrecs::nrg) as i32;
        let prefix = &self.prefix;
        let Some(s) = self.containers.get_mut(&cn).and_then(|c| c.slice.as_mut()) else {
            return -1;
        };
        let cr = &s.crecs[rec];
        let mut made: Vec<u8>;
        let name: &[u8];
        if rf & decode::SAM_QNAME != 0 {
            if cr.name_len != 0 {
                name = &s.source(cr.name_src, &s.names)[cr.name..cr.name + cr.name_len as usize];
            } else {
                let ml = cr.mate_line;
                let mate = usize::try_from(ml)
                    .ok()
                    .filter(|&m| m < s.max_rec)
                    .map(|m| &s.crecs[m]);
                if let Some(m) = mate.filter(|m| m.name_len > 0) {
                    if m.name_len > 254 {
                        log.error("cram_to_bam", "Mate name too long");
                        return -1;
                    }
                    name = &s.source(m.name_src, &s.names)[m.name..m.name + m.name_len as usize];
                } else {
                    let n = prefix.len().min(254 - 21);
                    made = prefix[..n].to_vec();
                    made.push(b':');
                    let k = if ml >= 0 && (ml as usize) < rec {
                        i64::from(ml)
                    } else {
                        rec as i64
                    };
                    let v = s.hdr.record_counter.wrapping_add(k).wrapping_add(1) as u64;
                    made.extend_from_slice(v.to_string().as_bytes());
                    name = &made;
                }
            }
        } else {
            name = b"?";
        }
        if cr.rg < -1 || cr.rg >= nrg {
            return -1;
        }
        let rg_name: Option<&[u8]> = if cr.rg == -1 {
            None
        } else {
            hrecs.and_then(|h| h.rg_name(cr.rg as usize))
        };
        let mut len = cr.len.max(0) as usize;
        let no_bases = rf & (decode::SAM_SEQ | decode::SAM_QUAL) == 0;
        let seq: &[u8] = if no_bases {
            len = 0;
            b""
        } else {
            match s.seqs.get(cr.seq..cr.seq + len) {
                Some(x) => x,
                None => return refuse_buffer(log),
            }
        };
        let qual: Option<&[u8]> = if rf & decode::SAM_QUAL != 0 {
            match s.source(cr.qual_src, &s.quals).get(cr.qual..cr.qual + len) {
                Some(x) => Some(x),
                None => return refuse_buffer(log),
            }
        } else {
            None
        };
        let Some(cigar) = s.cigar.get(cr.cigar..cr.cigar + cr.ncigar as usize) else {
            return refuse_buffer(log);
        };
        let aln = SetAln {
            flag: cr.flags as u16,
            tid: cr.ref_id,
            pos: cr.apos - 1,
            mapq: cr.mqual as u8,
            cigar,
            mtid: cr.mate_ref_id,
            mpos: cr.mate_pos - 1,
            isize: cr.tlen,
        };
        let aux_size = cr.aux_size.max(0) as usize;
        let aux = if aux_size == 0 {
            Some(&b""[..])
        } else {
            s.aux.get(cr.aux..cr.aux + aux_size)
        };
        if aux.is_none_or(|a| !tobam::set_record(bam, name, &aln, seq, qual, a, rg_name)) {
            let rg_len = rg_name.map_or(0, |n| n.len() + 4);
            if bam_set1(bam, name, &aln, seq, qual, aux_size + rg_len, log).is_err() {
                return -1;
            }
            let Some(aux) = aux else {
                return refuse_buffer(log);
            };
            bam.data.extend_from_slice(aux);
            if let Some(n) = rg_name {
                bam.data.extend_from_slice(b"RGZ");
                bam.data.extend_from_slice(n);
                bam.data.push(0);
            }
        }
        let has_cg = cr.has_cg != 0;
        if no_bases {
            s.crecs[rec].len = 0;
        }
        if has_cg && bam.tag2cigar(true, true, log) < 0 {
            return -1;
        }
        i32::try_from(bam.data.len()).unwrap_or(i32::MAX)
    }
}

/// Whether the length of a container to step over is negative (logged). htslib 1.25 seeks
/// back by it, reads the same container again and never ends (cram_decode.c:3434); here the
/// read fails.
fn goes_back(len: i64, log: &mut Log<'_>) -> bool {
    if len < 0 {
        log.error(
            "cram_next_slice",
            format!("Container header with a negative length ({len}): the file is damaged"),
        );
    }
    len < 0
}

/// D4: a record pointing outside the data its slice decoded.
fn refuse_buffer(log: &mut Log<'_>) -> i32 {
    log.error(
        "cram_to_bam",
        "CRAM record points outside its slice's data (htslib 1.25 reads outside its buffer \
         here); refused",
    );
    -1
}

/// `sam_hrecs_sort_order` on the first @HD line: (is it `coordinate`, the values it logs as
/// unknown).
fn sort_order(h: &SamHdr) -> (bool, Vec<Vec<u8>>) {
    let Some(hr) = h.hrecs.as_ref() else {
        return (false, Vec::new());
    };
    let mut coord = false;
    let mut unknown = Vec::new();
    for v in hr.hd_sort_orders() {
        match v.as_slice() {
            b"unsorted" | b"queryname" => coord = false,
            b"coordinate" => coord = true,
            b"unknown" => {}
            _ => unknown.push(v),
        }
    }
    (coord, unknown)
}

impl std::fmt::Debug for CramReader<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramReader").finish_non_exhaustive()
    }
}
