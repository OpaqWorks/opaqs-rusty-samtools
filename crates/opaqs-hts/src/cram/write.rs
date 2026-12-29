//! The CRAM writer (htslib 1.25): `cram_dopen` for writing, the options of
//! `cram_set_voption` a writer reads, `cram_load_reference`, `cram_set_header2`,
//! `cram_write_SAM_hdr`, `cram_put_bam_seq` with `cram_next_container` and
//! `cram_update_curr_slice`, `cram_flush_container_mt` / `cram_flush_container2`,
//! `cram_flush`, `cram_close` and `cram_write_eof_block` (cram_io.c, cram_encode.c).
//!
//! Versions 2.0, 2.1, 3.0 and 3.1 are written, with an external, embedded (`embed_ref=1`)
//! or built (`embed_ref=2`) reference, or none. The xz codec of ledger D8 and version 1.0
//! are refused when they are asked for, with a message that says so.

use super::enc::{EBlock, compress_block, itf8_put, itf8_size};
use super::encode::{Before, Container, EncFd, Encoded, Sent, container_bytes};
use super::io::COMPRESSION_HEADER;
use super::refs::RefStore;
use crate::bgzfio::BgzfWriter;
use crate::header::SamHdr;
use crate::hfile::HFileW;
use crate::log::{Errno, LOG_INFO, Log};
use crate::record::{BAM_FUNMAP, Bam1, cigar2qlen};
use crate::tpool::Ticket;
use std::collections::VecDeque;

/// `SEQS_PER_SLICE`, `BASES_PER_SLICE`, `SLICE_PER_CNT`, `CRAM_DEFAULT_LEVEL`.
const SEQS_PER_SLICE: i32 = 10_000;
const BASES_PER_SLICE: i32 = SEQS_PER_SLICE * 500;
const SLICE_PER_CNT: i32 = 1;
const CRAM_DEFAULT_LEVEL: i32 = 5;

/// `FILE_HEADER`, the content type of the SAM header block.
const FILE_HEADER: u8 = 0;

/// `PATH_MAX` of `full_path` (Linux, ledger D5).
const PATH_MAX: usize = 4096;

/// A CRAM file open for writing (`cram_fd` with `mode == 'w'`).
pub struct CramWriter<'a> {
    hf: HFileW<'a>,
    /// `file_def->file_id`: the first 20 bytes of the file name.
    file_id: [u8; 20],
    /// `file_def->major_version != 0`: the file definition is written.
    def_written: bool,
    pub fd: EncFd,
    /// `fd->ctr`.
    ctr: Option<Container>,
    /// `fd->idxfp`: the `.crai` written as the containers are (`--write-index`).
    idxfp: Option<BgzfWriter<'a>>,
    /// Containers the worker threads encode, in the order of the file; those in `behind` come
    /// before them.
    away: VecDeque<(Ticket<Encoded>, bool)>,
    /// Encoded containers whose blocks the worker threads compress, in the order of the
    /// file, and whether the metrics are reset before each.
    behind: VecDeque<(Container, bool)>,
    /// Some of their blocks wait for a trial of the methods to end ([`EncFd::hand_out`]).
    waits: bool,
    /// Writing one of them failed: there is nothing more to write.
    failed: bool,
    /// What [`CramWriter::settle`] had to say, for the close.
    unsaid: Vec<u8>,
}

impl std::fmt::Debug for CramWriter<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CramWriter")
            .field("def_written", &self.def_written)
            .finish_non_exhaustive()
    }
}

impl std::fmt::Debug for EncFd {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EncFd")
            .field("major", &self.major)
            .field("minor", &self.minor)
            .field("level", &self.level)
            .finish_non_exhaustive()
    }
}

/// A value outside the range `CHECK_RANGE` allows: `errno = ERANGE`, -1.
fn check_range(v: i64, min: i64, max: i64) -> Result<i32, Option<Errno>> {
    if v < min || v > max {
        return Err(Some(Errno::Range));
    }
    Ok(v as i32)
}

/// `sscanf(s, "%d.%d", &major, &minor) == 2`.
fn scan_version(s: &[u8]) -> Option<(i64, i64)> {
    fn int(s: &[u8], i: &mut usize) -> Option<i64> {
        while *i < s.len() && matches!(s[*i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
            *i += 1;
        }
        let neg = match s.get(*i) {
            Some(b'-') => {
                *i += 1;
                true
            }
            Some(b'+') => {
                *i += 1;
                false
            }
            _ => false,
        };
        let start = *i;
        let mut v: i64 = 0;
        while *i < s.len() && s[*i].is_ascii_digit() {
            v = v.saturating_mul(10).saturating_add(i64::from(s[*i] - b'0'));
            *i += 1;
        }
        if *i == start {
            return None;
        }
        Some(if neg { -v } else { v })
    }
    let mut i = 0;
    let major = int(s, &mut i)?;
    if s.get(i) != Some(&b'.') {
        return None;
    }
    i += 1;
    let minor = int(s, &mut i)?;
    Some((major, minor))
}

/// `full_path(out, in)` (cram_io.c:4584-4616): a local name made absolute with the current
/// folder. `None` where C leaves `out` unset (a remote name longer than `PATH_MAX`).
fn full_path(inp: &[u8], log: &mut Log<'_>) -> Option<Vec<u8>> {
    let cut = |v: &[u8]| v[..v.len().min(PATH_MAX - 1)].to_vec();
    if crate::hfile::hisremote(&String::from_utf8_lossy(inp)) {
        if inp.len() > PATH_MAX {
            log.error(
                "full_path",
                format!("Reference path is longer than {PATH_MAX}"),
            );
            return None;
        }
        return Some(cut(inp));
    }
    let l = inp.len();
    if inp.first() == Some(&b'/')
        || (l > 3
            && inp[0].to_ascii_uppercase().is_ascii_uppercase()
            && inp[1] == b':'
            && (inp[2] == b'/' || inp[2] == b'\\'))
    {
        return Some(cut(inp));
    }
    let Ok(cwd) = std::env::current_dir() else {
        return Some(cut(inp));
    };
    let cwd = cwd.to_string_lossy().into_owned().into_bytes();
    if cwd.len() + 1 + l >= PATH_MAX {
        return Some(cut(inp));
    }
    let mut out = cwd;
    out.push(b'/');
    out.extend_from_slice(inp);
    Some(out)
}

/// The message of a writer feature this port does not write.
fn not_ported(log: &mut Log<'_>, what: &str) -> Option<Errno> {
    log.error(
        "cram_set_voption",
        format!("{what} is not yet ported in OpaqsRustySamtools"),
    );
    None
}

impl<'a> CramWriter<'a> {
    /// `cram_dopen(fp, filename, mode)` for writing: the level is the first digit of the
    /// mode (5 without one).
    pub fn new(hf: HFileW<'a>, filename: &str, mode: &[u8]) -> Self {
        let mut fd = EncFd::new(SamHdr::new(), RefStore::new(None));
        fd.level = mode
            .iter()
            .find(|c| c.is_ascii_digit())
            .map_or(CRAM_DEFAULT_LEVEL, |&d| i32::from(d - b'0'));
        fd.seqs_per_slice = SEQS_PER_SLICE;
        fd.bases_per_slice = BASES_PER_SLICE;
        fd.slices_per_container = SLICE_PER_CNT;
        let mut file_id = [0u8; 20];
        let name = filename.as_bytes();
        let name = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
        let n = name.len().min(20);
        file_id[..n].copy_from_slice(&name[..n]);
        Self {
            hf,
            file_id,
            def_written: false,
            fd,
            ctr: None,
            idxfp: None,
            away: VecDeque::new(),
            behind: VecDeque::new(),
            waits: false,
            failed: false,
            unsaid: Vec::new(),
        }
    }

    /// `sam_idx_init` of a CRAM writer: `fd->idxfp = bgzf_open(fnidx, "wg")`; `Err(errno)`
    /// of the open when it fails (no message, as `bgzf_open` gives none).
    pub fn idx_open(&mut self, fnidx: &str, log: &mut Log<'_>) -> Result<(), Errno> {
        let hf = crate::hfile::hopen_w(fnidx, None, log)?;
        self.idxfp = Some(BgzfWriter::new_gzip(Box::new(hf)));
        Ok(())
    }

    /// `hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, n)` on the writer's `hFILE`.
    pub fn set_blksize(&mut self, n: usize) -> Result<(), ()> {
        self.hf.set_blksize(n)
    }

    /// The `errno` the encoder left since it was last taken (C's global, for messages).
    pub fn take_errno_event(&mut self) -> Option<Errno> {
        if std::mem::take(&mut self.fd.errno_changed) {
            self.fd.errno
        } else {
            None
        }
    }

    /// One option of `hts_opt_apply` as `hts_set_opt` and `cram_set_voption` apply it to a
    /// writer (`key` as `hts_opt_add` accepted it, either case): `Err(errno)` for C's -1.
    pub fn apply_opt(
        &mut self,
        key: &str,
        val: &str,
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        let key = key.to_ascii_lowercase();
        let iv = || crate::record::strtol(val.as_bytes(), 10).0;
        let im = i64::from(i32::MAX);
        let fd = &mut self.fd;
        match key.as_str() {
            "level" => fd.level = check_range(iv(), -1, im)?,
            "fast" | "normal" | "small" | "archive" => {
                match key.as_str() {
                    "fast" => {
                        if fd.level == CRAM_DEFAULT_LEVEL {
                            fd.level = 1;
                        }
                        fd.use_tok = false;
                        fd.seqs_per_slice = 10_000;
                    }
                    "small" => {
                        if fd.level == CRAM_DEFAULT_LEVEL {
                            fd.level = 6;
                        }
                        fd.use_bz2 = true;
                        fd.use_fqz = true;
                        fd.seqs_per_slice = 25_000;
                    }
                    "archive" => {
                        if fd.level == CRAM_DEFAULT_LEVEL {
                            fd.level = 7;
                        }
                        fd.use_bz2 = true;
                        fd.use_fqz = true;
                        fd.use_arith = true;
                        if fd.level > 7 {
                            return Err(refuse_lzma(log));
                        }
                        fd.seqs_per_slice = 100_000;
                    }
                    _ => {}
                }
                if fd.bases_per_slice == BASES_PER_SLICE {
                    fd.bases_per_slice = fd.seqs_per_slice.wrapping_mul(500);
                }
            }
            "seqs_per_slice" => {
                fd.seqs_per_slice = check_range(iv(), 1, im / 512)?;
                if fd.bases_per_slice == BASES_PER_SLICE {
                    fd.bases_per_slice = fd.seqs_per_slice * 500;
                }
            }
            "bases_per_slice" => fd.bases_per_slice = check_range(iv(), 1, im)?,
            "slices_per_container" => fd.slices_per_container = check_range(iv(), 1, 512)?,
            "embed_ref" => fd.embed_ref = check_range(iv(), -1, 2)?,
            "no_ref" => fd.no_ref = check_range(iv(), 0, 1)? != 0,
            "pos_delta" => fd.ap_delta = check_range(iv(), 0, 1)? != 0,
            "ignore_md5" => fd.ignore_md5 = check_range(iv(), 0, 1)? != 0,
            "lossy_names" => fd.lossy_names = check_range(iv(), 0, im)?,
            "use_bzip2" => fd.use_bz2 = check_range(iv(), 0, 1)? != 0,
            "use_rans" => fd.use_rans = check_range(iv(), 0, 1)? != 0,
            "use_tok" => fd.use_tok = check_range(iv(), 0, 1)? != 0,
            "use_fqz" => fd.use_fqz = check_range(iv(), 0, 1)? != 0,
            "use_arith" => fd.use_arith = check_range(iv(), 0, 1)? != 0,
            "use_lzma" => {
                if check_range(iv(), 0, 1)? != 0 {
                    return Err(refuse_lzma(log));
                }
                fd.use_lzma = false;
            }
            "multi_seq_per_slice" => {
                let v = check_range(iv(), -1, 1)?;
                fd.multi_seq_user = v;
                fd.multi_seq = v;
            }
            "store_md" => fd.store_md = check_range(iv(), 0, 1)? != 0,
            "store_nm" => fd.store_nm = check_range(iv(), 0, 1)? != 0,
            "remove_ur" => fd.remove_ur = check_range(iv(), 0, 1)? != 0,
            "decode_md" => {
                check_range(iv(), 0, 1)?;
            }
            "required_fields" => {
                check_range(iv(), 0, 0x8000 * 2 - 1)?;
            }
            "reference" => return self.load_reference(val.as_bytes(), log),
            "version" => return self.set_version(val, log),
            // nthreads: ledger D13 (accepted and ignored); verbosity, name_prefix,
            // cache_size, filter and the fastq_* options change nothing in a CRAM writer
            _ => {}
        }
        Ok(())
    }

    /// `CRAM_OPT_VERSION`.
    fn set_version(&mut self, s: &str, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let Some((major, minor)) = scan_version(s.as_bytes()) else {
            log.error("cram_set_voption", format!("Malformed version string {s}"));
            return Err(None);
        };
        if !((major == 1 && minor == 0)
            || (major == 2 && (minor == 0 || minor == 1))
            || (major == 3 && (minor == 0 || minor == 1)))
        {
            log.error(
                "cram_set_voption",
                "Unknown version string; use 1.0, 2.0, 2.1, 3.0 or 3.1",
            );
            return Err(Some(Errno::Inval));
        }
        if major == 1 {
            // C writes a CRAM 1 header, then fails at the first container
            // (cram_encode.c:1816)
            return Err(not_ported(log, "Writing CRAM 1.0"));
        }
        let fd = &mut self.fd;
        fd.major = major as u8;
        fd.minor = minor as u8;
        fd.use_rans = major >= 3;
        fd.use_tok = major == 3 && minor >= 1;
        Ok(())
    }

    /// `cram_load_reference(fd, fn)`: `Err(errno)` when the reference cannot be used.
    pub fn load_reference(&mut self, fname: &[u8], log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let fd = &mut self.fd;
        fd.refs
            .load_reference(&mut fd.header, Some(fname), true, log)
    }

    /// `refs_from_header(fd)`.
    fn refs_from_header(&mut self, log: &mut Log<'_>) -> Result<(), ()> {
        let fd = &mut self.fd;
        if fd.header.hrecs.is_none() {
            fd.header.fill_hrecs(log)?;
        }
        if let Some(h) = &fd.header.hrecs {
            fd.refs.refs.borrow_mut().from_header(h);
        }
        Ok(())
    }

    fn hwrite(&mut self, data: &[u8]) -> Result<(), Option<Errno>> {
        match self.hf.hwrite(data) {
            Ok(_) => Ok(()),
            Err(e) => {
                self.fd.set_errno(e);
                Err(Some(e))
            }
        }
    }

    /// `cram_write_block(fd, b)` (cram_io.c:1248-1300), in C's `hputc` / `hwrite` steps.
    fn write_block(&mut self, b: &EBlock) -> Result<(), Option<Errno>> {
        let major = self.fd.major;
        let mut head = vec![b.method as u8, b.content_type];
        itf8_put(&mut head, b.content_id);
        itf8_put(&mut head, b.comp_size);
        itf8_put(&mut head, b.uncomp_size);
        self.hwrite(&head[..1])?;
        self.hwrite(&head[1..2])?;
        self.hwrite(&head[2..])?;
        self.hwrite(&b.data)?;
        if major >= 3 {
            let crc = crate::deflate::crc32(crate::deflate::crc32(0, &head), &b.data);
            self.hwrite(&crc.to_le_bytes())?;
        }
        Ok(())
    }

    /// `cram_write_container(fd, c)` for a container header as `cram_read_container` read
    /// it (`samtools cat`): a multi-reference container (`ref_seq_id == -2`) is written
    /// with start and span 0, as C's `c->multi_seq` does.
    pub fn write_read_container(
        &mut self,
        h: &super::io::ContainerHdr,
    ) -> Result<(), Option<Errno>> {
        let mut c = Container::new(0, 0);
        c.length = h.length;
        c.multi_seq = h.ref_seq_id == -2;
        c.ref_seq_id = h.ref_seq_id;
        c.ref_seq_start = h.ref_seq_start;
        c.ref_seq_span = h.ref_seq_span;
        c.num_records = h.num_records;
        c.record_counter = h.record_counter;
        c.num_bases = h.num_bases;
        c.num_blocks = h.num_blocks;
        c.landmarks.clone_from(&h.landmarks);
        let bytes = container_bytes(&c, self.fd.major);
        self.hwrite(&bytes)
    }

    /// `cram_write_block(fd, b)` for a block as `cram_read_block` read it (and perhaps
    /// `cram_uncompress_block` left it). C asserts `method != RAW || comp_size ==
    /// uncomp_size` and aborts; that block is refused here (ledger D4): it is a slice
    /// header block that was stored compressed and was uncompressed to be decoded.
    pub fn write_read_block(
        &mut self,
        b: &super::io::Block,
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        if b.method == super::io::RAW && b.comp_size != b.uncomp_size {
            log.error(
                "cram_write_block",
                format!(
                    "Cannot copy a compressed slice header block (content id {}, {} bytes \
                     stored, {} uncompressed): htslib 1.25 aborts on an assertion here \
                     (ledger D4)",
                    b.content_id, b.comp_size, b.uncomp_size
                ),
            );
            return Err(None);
        }
        let n = if b.method == super::io::RAW {
            b.uncomp_size
        } else {
            b.comp_size
        };
        let n = (n.max(0) as usize).min(b.data.len());
        let mut head = vec![b.method, b.content_type];
        itf8_put(&mut head, b.content_id);
        itf8_put(&mut head, b.comp_size);
        itf8_put(&mut head, b.uncomp_size);
        self.hwrite(&head[..1])?;
        self.hwrite(&head[1..2])?;
        self.hwrite(&head[2..])?;
        self.hwrite(&b.data[..n])?;
        if self.fd.major >= 3 {
            let crc = crate::deflate::crc32(crate::deflate::crc32(0, &head), &b.data[..n]);
            self.hwrite(&crc.to_le_bytes())?;
        }
        Ok(())
    }

    /// `sam_hdr_write` of a CRAM file: `cram_set_header2`, the reference of `fn_aux`
    /// (`hts_set_fai_filename` / `reference=`; its result ignored, as in C), then
    /// `cram_write_SAM_hdr`.
    pub fn write_header(
        &mut self,
        h: &SamHdr,
        fn_aux: Option<&[u8]>,
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        self.fd.header = h.dup();
        self.refs_from_header(log).map_err(|()| None)?;
        if let Some(f) = fn_aux {
            let _ = self.load_reference(f, log);
        }
        self.write_sam_hdr(log)
    }

    /// `cram_write_SAM_hdr(fd, fd->header)` (cram_io.c:4623-4838).
    #[allow(clippy::too_many_lines)]
    fn write_sam_hdr(&mut self, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let major = self.fd.major;
        let is3 = major >= 3;
        if !self.def_written {
            self.def_written = true;
            let mut def = b"CRAM".to_vec();
            def.push(major);
            def.push(self.fd.minor);
            def.extend_from_slice(&self.file_id);
            self.hwrite(&def)?;
        }
        self.refs_from_header(log).map_err(|()| None)?;
        {
            let fd = &mut self.fd;
            if let Some(h) = &fd.header.hrecs {
                fd.refs.refs.borrow_mut().refs2id(h, log);
            }
        }
        if !self.fd.no_ref && self.fd.embed_ref <= 1 {
            let nref = self.fd.header.hrecs.as_ref().map_or(0, |h| h.refs.len());
            for i in 0..nref {
                let fd = &mut self.fd;
                let Some(h) = fd.header.hrecs.as_ref() else {
                    return Err(None);
                };
                let name = h.refs[i].name.clone();
                let Some(line) = h.find_type_id(b"SQ", b"SN", &name) else {
                    return Err(None);
                };
                let has_m5 = h.find_tag(line, b"M5").is_some();
                let id = i as i32;
                if !has_m5 {
                    let rlen = {
                        let refs = fd.refs.refs.borrow();
                        let Some(e) = refs.entry(id) else {
                            return Err(None);
                        };
                        e.length
                    };
                    let Some(v) = fd.refs.get_ref(&mut fd.header, id, 1, rlen, log) else {
                        if fd.embed_ref == -1 {
                            log.warning(
                                "cram_write_SAM_hdr",
                                "No M5 tags present and could not find reference",
                            );
                            log.warning("cram_write_SAM_hdr", "Enabling embed_ref=2 option");
                            log.warning(
                                "cram_write_SAM_hdr",
                                "NOTE: the CRAM file will be bigger than using an external \
                                 reference",
                            );
                            fd.embed_ref = 2;
                            break;
                        }
                        return Err(None);
                    };
                    let rlen = fd.refs.refs.borrow().entry(id).map_or(0, |e| e.length);
                    let a = usize::try_from(v.base).unwrap_or(0);
                    let n = usize::try_from(rlen).unwrap_or(0);
                    let Some(seq) = v.data.get(a..a + n) else {
                        log.error(
                            "cram_write_SAM_hdr",
                            "The reference is shorter than its index says (C reads past it; \
                             refused, ledger D4)",
                        );
                        return Err(None);
                    };
                    let mut md5 = crate::md5::Md5::new();
                    md5.update(seq);
                    let hex = crate::md5::hex(&md5.finish());
                    fd.refs.refs.borrow_mut().decr(id);
                    if let Some(e) = fd.refs.refs.borrow_mut().entry_mut(id) {
                        e.validated_md5 = true;
                    }
                    fd.header
                        .update_line(b"SQ", b"SN", &name, &[(b"M5", hex.as_bytes())], log)
                        .map_err(|()| None)?;
                }
                if let Some(rf) = fd.refs.ref_fn.clone() {
                    let Some(p) = full_path(&rf, log) else {
                        log.error(
                            "cram_write_SAM_hdr",
                            "UR would be an uninitialised buffer in C (refused, ledger D4)",
                        );
                        return Err(None);
                    };
                    fd.header
                        .update_line(b"SQ", b"SN", &name, &[(b"UR", &p)], log)
                        .map_err(|()| None)?;
                }
            }
        }
        if self.fd.remove_ur && self.fd.header.remove_tag_all(b"SQ", b"UR", log).is_err() {
            log.error("cram_write_SAM_hdr", "Unable to remove UR tags");
            return Err(None);
        }
        let text = match self.fd.header.str() {
            Some(t) if i32::try_from(t.len()).is_ok() => t.to_vec(),
            _ => {
                log.error("cram_write_SAM_hdr", "Header is too long for CRAM format");
                return Err(None);
            }
        };
        let mut b = EBlock::new(FILE_HEADER, 0);
        b.data.extend_from_slice(&(text.len() as i32).to_le_bytes());
        b.data.extend_from_slice(&text);
        b.uplen();
        if is3 {
            let ctx = self.fd.ctx();
            compress_block(&ctx, None, &mut b, None, -1, -1, log).map_err(|_| None)?;
        }
        let mut c = Container::new(0, 0);
        let varsz = |v: i32| itf8_size(i64::from(v));
        let padded;
        if is3 {
            c.length = b.comp_size
                + 2
                + 4
                + varsz(b.content_id)
                + varsz(b.uncomp_size)
                + varsz(b.comp_size);
            c.num_blocks = 2;
            c.landmarks = vec![0, c.length];
            padded = (f64::from(c.length) * 0.5).min(10_000.0) as i32;
            c.length += padded + 2 + 4 + varsz(b.content_id) + varsz(padded) * 2;
        } else {
            c.num_blocks = 1;
            c.landmarks = vec![0];
            // MAX(c->length*1.5, 10000) - c->length with c->length still 0
            padded = 10_000;
            c.length = b.comp_size
                + padded
                + 2
                + varsz(b.content_id)
                + varsz(b.uncomp_size)
                + varsz(b.comp_size);
            b.data.resize(b.data.len() + padded as usize, 0);
            b.uplen();
        }
        let hdr = container_bytes(&c, major);
        self.hwrite(&hdr)?;
        self.write_block(&b)?;
        if is3 {
            b.data = vec![0; padded as usize];
            b.uplen();
            b.method = 0;
            self.write_block(&b)?;
        }
        self.hf.hflush().map_err(|e| {
            self.fd.set_errno(e);
            Some(e)
        })
    }

    /// `cram_put_bam_seq(fd, b)` (cram_encode.c:3968-4178): `Err(errno)` for C's -1 (`None`
    /// where the failure sets no `errno` of its own).
    pub fn put(&mut self, b: &Bam1, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let ref_id = b.core.tid;
        let nref = self.fd.refs.refs.borrow().nref();
        if ref_id < -1 || (ref_id >= 0 && ref_id >= nref) {
            log.error(
                "cram_put_bam_seq",
                format!("Reference id {ref_id} is outside the header range"),
            );
            self.fd.set_errno(Errno::Inval);
            return Err(Some(Errno::Inval));
        }
        if self.ctr.is_none() {
            let mut c = Container::new(self.fd.seqs_per_slice, self.fd.slices_per_container);
            c.record_counter = self.fd.record_counter;
            c.no_ref = self.fd.no_ref;
            c.embed_ref = self.fd.embed_ref;
            self.ctr = Some(c);
        }
        let bps = i64::from(self.fd.bases_per_slice);
        let (start_slice, embed_ref, has_slice, curr_ref0) = {
            let c = self.ctr.as_ref().ok_or(None)?;
            (
                c.slices.is_empty()
                    || c.curr_rec == c.max_rec
                    || (ref_id != c.curr_ref && c.curr_ref >= -1)
                    || c.s_num_bases + c.s_aux_bytes >= bps,
                c.embed_ref,
                !c.slices.is_empty(),
                c.curr_ref,
            )
        };
        if start_slice {
            if self.fd.multi_seq == 1 {
                // `last_ri_count` counts below
                self.come_back(true, log)?;
            }
            let mut multi_seq = self.fd.multi_seq == 1;
            let curr_ref = if has_slice { curr_ref0 } else { ref_id };
            let (c_multi, max_rec, max_slice, slice_rec, curr_rec, s_bytes) = {
                let c = self.ctr.as_ref().ok_or(None)?;
                (
                    c.multi_seq,
                    c.max_rec,
                    c.max_slice,
                    c.slice_rec,
                    c.curr_rec,
                    c.s_num_bases + c.s_aux_bytes,
                )
            };
            if self.fd.multi_seq == -1
                && curr_rec + 8 < (max_rec + 8) / 4
                && self.fd.last_slice != 0
                && self.fd.last_slice + 8 < (max_rec + 8) / 4
                && embed_ref <= 0
            {
                if !c_multi {
                    log.info("cram_put_bam_seq", "Multi-ref enabled for next container");
                }
                multi_seq = true;
            } else if self.fd.multi_seq == 1
                && self.fd.last_ri_count <= max_slice
                && self.fd.multi_seq_user != 1
            {
                multi_seq = false;
                log.info("cram_put_bam_seq", "Multi-ref disabled for next container");
            }
            if (curr_rec == max_rec || self.fd.multi_seq != 1 || !has_slice || s_bytes >= bps)
                && self.next_container(b, log).is_err()
            {
                // prevent cram_close attempting to flush
                self.ctr = None;
                return Err(None);
            }
            let fd = &mut self.fd;
            let c = self.ctr.as_mut().ok_or(None)?;
            if !multi_seq && fd.multi_seq == 1 && fd.multi_seq_user == -1 {
                fd.multi_seq = -1;
            } else if multi_seq {
                fd.multi_seq = 1;
                c.multi_seq = true;
                c.pos_sorted = false;
                if fd.embed_ref > 0 && c.curr_rec == 0 && c.curr_slice == 0 {
                    log.warning("cram_put_bam_seq", "Changing from embed_ref to no_ref mode");
                    c.embed_ref = 0;
                    fd.embed_ref = 0;
                    c.no_ref = true;
                    fd.no_ref = true;
                }
                if c.refs_used.is_none() {
                    c.refs_used = Some(vec![0; nref.max(0) as usize]);
                }
            }
            fd.last_slice = curr_rec - slice_rec;
            c.slice_rec = c.curr_rec;
            if ref_id >= 0
                && curr_ref >= 0
                && ref_id != curr_ref
                && embed_ref <= 0
                && !fd.refs.unsorted
                && multi_seq
            {
                match &c.refs_used {
                    None => c.refs_used = Some(vec![0; nref.max(0) as usize]),
                    Some(u) => {
                        if u.get(ref_id as usize).copied().unwrap_or(0) != 0 {
                            fd.refs.unsorted = true;
                            fd.multi_seq = 1;
                        }
                    }
                }
            }
            c.curr_ref = ref_id;
            if c.curr_ref >= 0
                && let Some(u) = c.refs_used.as_mut()
                && let Some(x) = u.get_mut(c.curr_ref as usize)
            {
                *x += 1;
            }
        }
        let c = self.ctr.as_mut().ok_or(None)?;
        if b.core.l_qseq != 0 {
            c.s_num_bases += i64::from(b.core.l_qseq);
        } else {
            let qlen = cigar2qlen(&b.cigar());
            if qlen > 100_000_000 {
                let mut m = format!("CIGAR query length {qlen} for read \"").into_bytes();
                m.extend_from_slice(b.qname());
                m.push(b'"');
                log.error("cram_put_bam_seq", m);
                return Err(None);
            }
            c.s_num_bases += qlen;
        }
        self.fd.look(c, b);
        c.bams.push(self.fd.copy_of(b));
        c.curr_rec += 1;
        c.curr_c_rec += 1;
        c.s_aux_bytes += b.data.len().saturating_sub(b.aux_offset()) as i64;
        c.n_mapped += i32::from(b.core.flag & BAM_FUNMAP == 0);
        self.fd.record_counter += 1;
        Ok(())
    }

    /// `cram_update_curr_slice(c, version)`.
    fn update_curr_slice(c: &mut Container, v31: bool) {
        let (multi, curr_ref, first, last, curr_rec) = (
            c.multi_seq,
            c.curr_ref,
            c.first_base,
            c.last_base,
            c.curr_rec,
        );
        let Some(s) = c.slices.last_mut() else { return };
        if multi {
            s.hdr.ref_seq_id = -2;
            s.hdr.ref_seq_start = 0;
            s.hdr.ref_seq_span = 0;
        } else if curr_ref == -1 && v31 {
            s.hdr.ref_seq_id = -1;
            s.hdr.ref_seq_start = 0;
            s.hdr.ref_seq_span = 0;
        } else {
            s.hdr.ref_seq_id = curr_ref;
            s.hdr.ref_seq_start = first;
            s.hdr.ref_seq_span = (last - first + 1).max(0);
        }
        s.hdr.num_records = curr_rec;
        let sid = s.hdr.ref_seq_id;
        if c.curr_slice == 0 {
            c.ref_seq_id = sid;
            c.ref_seq_start = first;
        }
        c.curr_slice += 1;
    }

    /// `cram_next_container(fd, b)` (cram_encode.c:3210-3290): the next slice, after the
    /// container it ends is flushed when it is full or the reference changes.
    fn next_container(&mut self, b: &Bam1, log: &mut Log<'_>) -> Result<(), ()> {
        let v31 = self.fd.v31();
        let tid = b.core.tid;
        let flush = {
            let c = self.ctr.as_mut().ok_or(())?;
            if c.curr_ref == -2 {
                c.curr_ref = tid;
            }
            if !c.slices.is_empty() {
                Self::update_curr_slice(c, v31);
            }
            c.curr_slice == c.max_slice || (tid != c.curr_ref && !c.multi_seq)
        };
        if flush {
            let mut c = self.ctr.take().ok_or(())?;
            // fd->last_base is never set by a writer: -1
            c.ref_seq_span = -1 - c.ref_seq_start + 1;
            log.info(
                "cram_next_container",
                format!(
                    "Flush container {}/{}..{}",
                    c.ref_seq_id,
                    c.ref_seq_start,
                    c.ref_seq_start + c.ref_seq_span - 1
                ),
            );
            self.flush_container_mt(c, log)?;
            let mut n = Container::new(self.fd.seqs_per_slice, self.fd.slices_per_container);
            n.no_ref = self.fd.no_ref;
            n.embed_ref = self.fd.embed_ref;
            n.record_counter = self.fd.record_counter;
            n.curr_ref = tid;
            self.ctr = Some(n);
        }
        let c = self.ctr.as_mut().ok_or(())?;
        let p1 = b.core.pos + 1;
        c.last_pos = p1;
        c.first_base = p1;
        c.last_base = p1;
        c.new_slice();
        let multi = c.multi_seq;
        let s = c.slice_mut().ok_or(())?;
        if multi {
            s.hdr.ref_seq_id = -2;
            s.hdr.ref_seq_start = 0;
            s.set_last_apos(1);
        } else {
            s.hdr.ref_seq_id = tid;
            s.hdr.ref_seq_start = p1;
            s.set_last_apos(p1);
        }
        c.curr_rec = 0;
        c.s_num_bases = 0;
        c.n_mapped = 0;
        Ok(())
    }

    /// `cram_flush_container_mt(fd, c)` without a thread pool: the metrics reset at a
    /// change from mapped to unmapped data, then `cram_encode_container` and
    /// `cram_flush_container2`.
    ///
    /// With worker threads a container that gives nothing to say is encoded by one of them
    /// ([`EncFd::send`]). Any other is encoded here all the same, so that what there is to
    /// say about its records is said now. The compressing and the writing wait their turn in
    /// `behind`.
    fn flush_container_mt(&mut self, c: Container, log: &mut Log<'_>) -> Result<(), ()> {
        let fd = &mut self.fd;
        let reset = f64::from(c.n_mapped) < 0.3 * f64::from(c.curr_rec)
            && f64::from(fd.last_mapped) > 0.7 * f64::from(c.max_rec);
        // int arithmetic as C does it (a product past INT_MAX wraps in the reference binary
        // only with more than 46340 reads per slice)
        fd.last_mapped = c
            .n_mapped
            .wrapping_mul(c.max_rec.wrapping_add(1))
            .checked_div(c.curr_rec.wrapping_add(1))
            .unwrap_or(0);
        // the index wants to know where each container begins, and may have something to
        // say; the compressing says what it did at the level "info"
        let wait = fd.pool.is_some() && self.idxfp.is_none() && log.verbose < LOG_INFO;
        if !wait || !fd.can_send(&c) {
            return self.encode_here(c, None, (wait, reset), log);
        }
        match fd.send(c, log)? {
            Sent::Away(_) if self.failed => Err(()),
            Sent::Away(t) => {
                self.away.push_back((t, reset));
                self.collect(false, log).map_err(|_| ())
            }
            Sent::Back(b) => self.encode_here(b.0, Some(b.1), (wait, reset), log),
        }
    }

    /// Encodes a container on this thread. `wait`: its blocks go to the workers.
    fn encode_here(
        &mut self,
        mut c: Container,
        before: Option<Box<Before>>,
        (wait, reset): (bool, bool),
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        // what the containers before it leave counts for this one
        self.come_back(true, log).map_err(|_| ())?;
        self.fd.at_once = !wait;
        if !wait {
            self.collect(true, log).map_err(|_| ())?;
            self.reset_metrics(reset);
        }
        let again = self.fd.encode_container(&mut c, before, log)?;
        if self.failed {
            return Err(());
        }
        if let Some(again) = again {
            self.collect(true, log).map_err(|_| ())?;
            self.reset_metrics(reset && wait);
            self.fd.encode_again(&mut c, *again, log)?;
            return self.flush_container2(&c, log).map_err(|_| ());
        }
        if !wait {
            self.fd.finish_container(&mut c, log)?;
            return self.flush_container2(&c, log).map_err(|_| ());
        }
        self.behind.push_back((c, reset));
        self.hand_out();
        self.collect(false, log).map_err(|_| ())
    }

    /// Hands the workers what they can do of the containers in `behind`.
    fn hand_out(&mut self) {
        let all = self.behind.iter_mut().map(|(c, reset)| (c, *reset));
        self.waits = !self.fd.hand_out(all);
    }

    fn reset_metrics(&mut self, reset: bool) {
        if reset {
            for m in &mut self.fd.m {
                m.reset();
            }
        }
    }

    /// Takes back containers the workers have encoded, in the order of the file, and has their
    /// blocks compressed: all of them, or those that are ready and as many as are too many
    /// to have away.
    fn come_back(&mut self, all: bool, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let most = self
            .fd
            .pool
            .as_ref()
            .map_or(0, |p| p.threads().clamp(2, 16));
        while let Some((t, _)) = self.away.front()
            && (all || self.away.len() > most || t.is_ready())
            && let Some((t, reset)) = self.away.pop_front()
        {
            let r = match t.wait() {
                Ok(done) => match self.fd.receive(done) {
                    Ok(c) => {
                        self.behind.push_back((c, reset));
                        self.hand_out();
                        self.finish(false, log)
                    }
                    Err(b) => {
                        // never expected: the old way, and those after it wait
                        let later = std::mem::take(&mut self.away);
                        let r = self.encode_here(b.0, Some(b.1), (true, reset), log);
                        self.away = later;
                        r.map_err(|()| None)
                    }
                },
                Err(_) => Err(None),
            };
            if r.is_err() {
                self.away.clear();
                self.failed = true;
                return r;
            }
        }
        Ok(())
    }

    /// Moves on with the containers under way, or (`all`) writes all of them.
    fn collect(&mut self, all: bool, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        self.come_back(all, log)?;
        self.finish(all, log)
    }

    /// Finishes and writes the containers in `behind`: all of them, or as many as are too
    /// many to have under way; and those that are done while others wait for what they show.
    fn finish(&mut self, all: bool, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let most = self.fd.pool.as_ref().map_or(0, |p| p.threads().clamp(2, 8));
        while let Some((first, _)) = self.behind.front()
            && (all || self.behind.len() > most || (self.waits && EncFd::is_ready(first)))
            && let Some((mut c, reset)) = self.behind.pop_front()
        {
            self.reset_metrics(reset);
            let r = match self.fd.finish_container(&mut c, log) {
                Ok(()) => self.flush_container2(&c, log),
                Err(()) => Err(None),
            };
            if r.is_err() {
                self.behind.clear();
                self.away.clear();
                self.failed = true;
                return r;
            }
            if self.waits {
                self.hand_out();
            }
        }
        Ok(())
    }

    /// Waits until every full container is written, and so for the write error that the run
    /// without threads would have met by now.
    pub fn settle(&mut self) -> Result<(), Errno> {
        let mut said = Vec::new();
        let r = self.collect(true, &mut Log::new(&mut said));
        self.unsaid.append(&mut said);
        r.map_err(|e| e.unwrap_or(Errno::Io))
    }

    /// `cram_flush_container2(fd, c)`: the container header, the compression header and
    /// each slice's header and blocks, each slice indexed after it is written when an
    /// index is open (`cram_index_slice` with the container's offset, the slice's offset
    /// after the container header and its size, all from `htell`).
    fn flush_container2(&mut self, c: &Container, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let major = self.fd.major;
        let tell = |w: &Self| i64::try_from(w.hf.tell()).unwrap_or(i64::MAX);
        let c_offset = tell(self);
        self.hwrite(&container_bytes(c, major))?;
        let hdr_size = tell(self) - c_offset;
        let Some(h) = &c.comp_hdr_block else {
            return Err(None);
        };
        self.write_block(h)?;
        let mut file_offset = tell(self);
        for s in &c.slices[..c.curr_slice.max(0) as usize] {
            let spos = file_offset - c_offset - hdr_size;
            let Some(h) = &s.hdr_block else {
                return Err(None);
            };
            self.write_block(h)?;
            for b in &s.blocks {
                self.write_block(b)?;
            }
            file_offset = tell(self);
            let sz = file_offset - c_offset - hdr_size - spos;
            if let Some(fp) = self.idxfp.as_mut() {
                let mut lines = Vec::new();
                let r = s.crai_lines(c_offset, spos, sz, &mut lines, log);
                // the lines before a failure are written, as C's bgzf_write calls are
                if fp.write(&lines).is_err() || r < 0 {
                    return Err(None);
                }
            }
        }
        Ok(())
    }

    /// `cram_flush(fd)` (`hts_flush`): the open container is encoded and written (the
    /// `hFILE` itself is not flushed). `Err` for C's -1.
    pub fn flush(&mut self, log: &mut Log<'_>) -> Result<(), ()> {
        if let Some(mut c) = self.ctr.take() {
            let v31 = self.fd.v31();
            if !c.slices.is_empty() {
                Self::update_curr_slice(&mut c, v31);
            }
            let r = self.flush_container_mt(c, log);
            if r.is_err() {
                // those before it are written, as they would be by now
                let _ = self.collect(true, log);
                return r;
            }
        }
        self.collect(true, log).map_err(|_| ())
    }

    /// `cram_write_eof_block(fd)`.
    fn write_eof(&mut self, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        let major = self.fd.major;
        let mut b = EBlock::new(COMPRESSION_HEADER, 0);
        // empty preservation map, data series map and tag map
        b.data = vec![1, 0, 1, 0, 1, 0];
        b.uplen();
        log.info(
            "cram_encode_compression_header",
            format!("Wrote compression block header in {} bytes", b.data.len()),
        );
        let mut c = Container::new(0, 0);
        c.ref_seq_id = -1;
        c.ref_seq_start = 0x0045_4f46;
        c.num_blocks = 1;
        c.length = b.uncomp_size + 5 + if major >= 3 { 4 } else { 0 };
        self.hwrite(&container_bytes(&c, major))?;
        self.write_block(&b)
    }

    /// `cram_close(fd)` of a writer: the open container, the EOF container (only when
    /// everything before succeeded), then `hclose`. `Err` for C's -1.
    pub fn close(mut self, log: &mut Log<'_>) -> Result<(), ()> {
        let _ = log.err().write_all(&std::mem::take(&mut self.unsaid));
        let mut ok = self.flush(log).is_ok();
        if ok && self.write_eof(log).is_err() {
            ok = false;
        }
        if self.hf.close().is_err() {
            ok = false;
        }
        if let Some(i) = self.idxfp.take()
            && i.close().is_err()
        {
            ok = false;
        }
        if ok { Ok(()) } else { Err(()) }
    }
}

/// `use_lzma=1` (and the archive profile above level 7): the xz encoder is not ported.
fn refuse_lzma(log: &mut Log<'_>) -> Option<Errno> {
    log.error(
        "cram_set_voption",
        "use_lzma (xz-compressed CRAM blocks) is not supported by OpaqsRustySamtools: \
         the xz encoder is not ported (ledger D8)",
    );
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn version_strings_scan_as_sscanf_does() {
        assert_eq!(scan_version(b"3.1"), Some((3, 1)));
        assert_eq!(scan_version(b" 3. 0x"), Some((3, 0)));
        assert_eq!(scan_version(b"+2.-1"), Some((2, -1)));
        assert_eq!(scan_version(b"3"), None);
        assert_eq!(scan_version(b"3,1"), None);
        assert_eq!(scan_version(b"x3.1"), None);
    }

    #[test]
    fn eof_container_matches_the_templates() {
        let mut sink = std::io::sink();
        let mut log = Log::new(&mut sink);
        for (major, minor, want) in [
            (
                3u8,
                0u8,
                &[
                    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46,
                    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00,
                    0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
                ][..],
            ),
            (
                2,
                1,
                &[
                    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46,
                    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
                    0x01, 0x00, 0x01, 0x00,
                ][..],
            ),
        ] {
            let mut out: Vec<u8> = Vec::new();
            {
                let hf = HFileW::shared(&mut out, 4096);
                let mut w = CramWriter::new(hf, "x.cram", b"wc");
                w.fd.major = major;
                w.fd.minor = minor;
                w.close(&mut log).expect("close");
            }
            assert_eq!(out, want, "CRAM {major}.{minor}");
        }
    }
}
