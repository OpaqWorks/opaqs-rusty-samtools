//! `.crai` building as htslib 1.25 does it (cram_index.c: `cram_index_build`,
//! `cram_index_container`, `cram_index_slice`, `cram_index_build_multiref`).
//!
//! The index is one text line per slice (`ref start span container slice size`), or per
//! reference of a slice that holds several (`ref_seq_id` -2, decoded for its records'
//! references), written to `<file>.crai` (or the name given) through BGZF's gzip mode:
//! one zlib deflate stream, [`crate::zlib`], the bytes of the reference.
//!
//! What C returns: 0; -1 for a read failure, also for a slice that does not decode, a
//! multi-reference slice whose records go back, and a line that does not write (all three
//! end in `goto err` with `ret` still -1); -2 for containers out of order; -4 when the
//! index cannot be opened or closed. On failure the index written so far is closed (a
//! finished gzip stream) and kept. One failure is the port's own (ledger D17): a container
//! header that is damaged or cut is -1 with no index left, where C ends as if the file did.

use super::decode::{self, CompHdr, Slice};
use super::{CramReader, io, refs};
use crate::bgzfio::BgzfWriter;
use crate::hfile::write_capacity;
use crate::log::Log;
use std::io::Write;

/// One `.crai` line (`"%d\t%"PRId64"\t%"PRId64"\t%"PRId64"\t%d\t%d\n"`).
pub(super) fn crai_line(
    ref_id: i32,
    start: i64,
    span: i64,
    cpos: i64,
    landmark: i32,
    sz: i32,
) -> String {
    format!("{ref_id}\t{start}\t{span}\t{cpos}\t{landmark}\t{sz}\n")
}

impl CramReader<'_> {
    /// `cram_index_build(fd, fn_base, fn_idx)`: indexes the containers from where the file
    /// stands (after the header) to its end. `fn_idx` defaults to `fn_base` + ".crai"; "-"
    /// is `stdout`. The return values are C's (see the module).
    pub fn index_build(
        &mut self,
        fn_base: &str,
        fn_idx: Option<&str>,
        stdout: &mut dyn Write,
        log: &mut Log<'_>,
    ) -> i32 {
        // useful for cram_index_build_multiref; the value is in range, no failure
        let _ = self.set_option(
            "required_fields",
            i64::from(decode::SAM_RNAME | decode::SAM_POS | decode::SAM_CIGAR),
            b"",
            log,
        );
        let owned;
        let fn_idx = if let Some(f) = fn_idx {
            f
        } else {
            owned = format!("{fn_base}.crai");
            owned.as_str()
        };
        // bgzf_open(fn_idx, "wg"): perror(fn_idx) when the file does not open
        let hf = match crate::hfile::hopen_w(fn_idx, Some((stdout, write_capacity(None))), log) {
            Ok(h) => h,
            Err(e) => {
                refs::perror(log, fn_idx.as_bytes(), Some(e));
                return -4;
            }
        };
        let mut fp = BgzfWriter::new_gzip(Box::new(hf));
        let mut cpos = self.hf.tell() as i64;
        let (mut last_ref, mut last_start) = (-9i64, -9i64);
        let mut ret = -1;
        let mut damaged = false;
        // `fd->err` (C's "Cram container read" perror) is only set by a failed allocation
        let ok = loop {
            let start = self.hf.tell();
            let Some(c) = self.read_container_hdr(log) else {
                // ledger D17: C takes a container header that does not read, or that is cut,
                // for the end of the file and leaves a short index with exit status 0. One to
                // three bytes are a cut header, but not after the EOF container
                let cut = self.hf.tell() != start && !self.empty_container;
                damaged = self.eof == 0 || cut || self.hf.err.is_some();
                if damaged {
                    log.error(
                        "cram_index_build",
                        format!(
                            "The container header at offset {start} is damaged or cut short: \
                             no index is made"
                        ),
                    );
                }
                break !damaged;
            };
            let hpos = self.hf.tell() as i64;
            let Some(mut b) = io::read_block(&mut self.hf, self.major, self.ignore_md5, log) else {
                break false;
            };
            if b.content_type != io::COMPRESSION_HEADER {
                log.error(
                    "cram_index_build",
                    format!("Expected a compression header block at pos {hpos}"),
                );
                break false;
            }
            let Some(comp) = decode::decode_compression_header(&mut b, self.major, log) else {
                break false;
            };
            if i64::from(c.ref_seq_id) == last_ref && c.ref_seq_start < last_start {
                log.error(
                    "cram_index_build",
                    "CRAM file is not sorted by chromosome / position",
                );
                ret = -2;
                break false;
            }
            last_ref = i64::from(c.ref_seq_id);
            last_start = c.ref_seq_start;
            if self.index_container(&c, &comp, &mut fp, cpos, log) < 0 {
                break false;
            }
            let next_cpos = self.hf.tell() as i64;
            if next_cpos != hpos + i64::from(c.length) {
                log.error(
                    "cram_index_build",
                    format!(
                        "Length {} in container header at offset {cpos} does not match block \
                         lengths ({})",
                        c.length,
                        next_cpos - hpos
                    ),
                );
                break false;
            }
            cpos = next_cpos;
        };
        if ok {
            if fp.close_log(log).is_ok() { 0 } else { -4 }
        } else {
            let _ = fp.close_log(log);
            if damaged
                && let Some(p) = crate::hfile::local_path(fn_idx)
                && std::fs::metadata(p).is_ok_and(|m| m.is_file())
            {
                let _ = std::fs::remove_file(p);
            }
            ret
        }
    }

    /// `cram_index_container`: each slice of the container (`c->landmark`), checked to
    /// start where its landmark says.
    fn index_container(
        &mut self,
        c: &io::ContainerHdr,
        comp: &CompHdr,
        fp: &mut BgzfWriter<'_>,
        cpos: i64,
        log: &mut Log<'_>,
    ) -> i32 {
        for (j, &landmark) in c.landmarks.iter().enumerate() {
            let spos = self.hf.tell() as i64;
            let at = spos - cpos - c.offset;
            if at != i64::from(landmark) {
                log.error(
                    "cram_index_container",
                    format!(
                        "CRAM slice offset {at} does not match landmark {j} in container \
                         header ({landmark})"
                    ),
                );
                return -1;
            }
            let Some(mut s) = decode::read_slice(
                &mut self.hf,
                self.major,
                self.ignore_md5,
                self.decode_md,
                &mut None,
                log,
            ) else {
                return -1;
            };
            let sz = self.hf.tell() as i64 - spos;
            let ret = self.index_slice(c, comp, &mut s, fp, (cpos, landmark, sz), log);
            if ret < 0 {
                return ret;
            }
        }
        0
    }

    /// `cram_index_slice`: one line for the slice, or one per reference of a
    /// multi-reference slice. `at` is (container offset, landmark, slice size).
    fn index_slice(
        &mut self,
        c: &io::ContainerHdr,
        comp: &CompHdr,
        s: &mut Slice,
        fp: &mut BgzfWriter<'_>,
        at: (i64, i32, i64),
        log: &mut Log<'_>,
    ) -> i32 {
        let (cpos, landmark, sz) = at;
        let Ok(sz) = i32::try_from(sz) else {
            log.error(
                "cram_index_slice",
                format!("CRAM slice is too big ({sz} bytes)"),
            );
            return -1;
        };
        if s.hdr.ref_seq_id == -2 {
            return self.index_multiref(comp, c.ref_seq_start, s, fp, (cpos, landmark, sz), log);
        }
        let line = crai_line(
            s.hdr.ref_seq_id,
            s.hdr.ref_seq_start,
            s.hdr.ref_seq_span,
            cpos,
            landmark,
            sz,
        );
        if fp.write(line.as_bytes()).is_ok() {
            0
        } else {
            -4
        }
    }

    /// `cram_index_build_multiref`: the slice decoded, one line per run of records on one
    /// reference (its first position to the furthest end), each written when it is
    /// complete. C keeps the last position in an `int32_t` for the order check; so does
    /// the port. `at` is (container offset, landmark, slice size).
    fn index_multiref(
        &mut self,
        comp: &CompHdr,
        cont_start: i64,
        s: &mut Slice,
        fp: &mut BgzfWriter<'_>,
        at: (i64, i32, i32),
        log: &mut Log<'_>,
    ) -> i32 {
        let (cpos, landmark, sz) = at;
        if self.decode_slice_in(comp, cont_start, s, log) != 0 {
            return -1;
        }
        let mut r: i32 = -2;
        let (mut ref_start, mut ref_end) = (0i64, i64::from(i32::MIN));
        let (mut last_ref, mut last_pos) = (-9i32, -9i32);
        let line = |r: i32, ref_start: i64, ref_end: i64| {
            let span = ref_end.wrapping_sub(ref_start).wrapping_add(1);
            crai_line(r, ref_start, span, cpos, landmark, sz)
        };
        for cr in &s.crecs {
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
            if r != -2 && fp.write(line(r, ref_start, ref_end).as_bytes()).is_err() {
                return -4;
            }
            r = cr.ref_id;
            ref_start = cr.apos;
            ref_end = cr.aend;
        }
        if r != -2 && fp.write(line(r, ref_start, ref_end).as_bytes()).is_err() {
            return -4;
        }
        0
    }
}
