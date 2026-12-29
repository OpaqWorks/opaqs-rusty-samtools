//! The container copy of `samtools cat` for CRAM input (cram_external.c `cram_copy_slice`,
//! `cram_transcode_rg` with `cram_block_compression_hdr_set_rg` and
//! `cram_block_compression_hdr_decoder2encoder`; bam_cat.c `cram_cat`, :497-656). Blocks
//! are copied as they were read; only the container header (whose CRC is computed again)
//! and, when a read group must be renumbered, the compression header are written anew.
//! For the region options (`-r`), `cram_filter_container` (cram_external.c:777-899): a
//! container is skipped, copied whole, or decoded and its records in the range written
//! again through the writer.

use super::CramReader;
use super::decode;
use super::enc::itf8_size;
use super::encode::{DS_ORDER, preservation_map};
use super::external::{DS_KEYS, StoreErr};
use super::io::{self, Block, ContainerHdr};
use super::write::CramWriter;
use crate::log::Log;
use crate::record::Bam1;

/// How a container copy failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CopyErr {
    /// C's `goto closefiles` with no message of samtools' own.
    Fail,
    /// `cram_transcode_rg` gave < 0: samtools says "Cannot change RG number".
    Transcode,
}

/// `cram_block_size(b)`: the bytes of a block in the file (its CRC counted for every
/// version, as C counts it).
fn block_size(b: &Block) -> i64 {
    let data = if b.method == io::RAW {
        b.uncomp_size
    } else {
        b.comp_size
    };
    2 + i64::from(itf8_size(i64::from(b.content_id)))
        + i64::from(itf8_size(i64::from(b.comp_size)))
        + i64::from(itf8_size(i64::from(b.uncomp_size)))
        + 4
        + i64::from(data)
}

/// `cram_write_block(out, b)` of a block as read, after its stored CRC32 is checked. Ledger
/// D17 (proposed): C never checks the CRC of a block it copies without decoding it
/// (`cram_read_block` leaves that to `cram_uncompress_block`) and writes a new one, so a
/// damaged block leaves C as a block whose CRC is good; here it is an error.
pub fn copy_block(w: &mut CramWriter<'_>, b: &Block, log: &mut Log<'_>) -> Result<(), ()> {
    if !io::block_crc_ok(b) {
        log.error(
            "cram_read_block",
            format!(
                "Block CRC32 failure (content type {}, content id {}): the input is damaged; htslib 1.25 would copy the block with a new CRC (ledger D17)",
                b.content_type, b.content_id
            ),
        );
        return Err(());
    }
    w.write_read_block(b, log).map_err(|_| ())
}

/// `cram_copy_slice(in, out, num_slice)`: each slice header block (decoded for its block
/// count, then written) and its blocks, copied.
pub fn copy_slices(
    r: &mut CramReader<'_>,
    w: &mut CramWriter<'_>,
    num_slices: i32,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let major = r.major;
    for _ in 0..num_slices {
        let mut blk = r.read_raw_block(log).ok_or(())?;
        let h = decode::decode_slice_header(&mut blk, major, log).ok_or(())?;
        copy_block(w, &blk, log)?;
        for _ in 0..h.num_blocks {
            let b = r.read_raw_block(log).ok_or(())?;
            copy_block(w, &b, log)?;
        }
    }
    Ok(())
}

/// The copy branch of `cram_cat` for a container whose read group keeps its number: the
/// compression header block, the container header, that block, then the slices.
pub fn copy_container(
    r: &mut CramReader<'_>,
    w: &mut CramWriter<'_>,
    c: &ContainerHdr,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let blk = r.read_raw_block(log).ok_or(())?;
    w.write_read_container(c).map_err(|_| ())?;
    copy_block(w, &blk, log)?;
    copy_slices(r, w, c.num_landmarks, log)
}

/// The copy loop of `cram_reheader` (bam_reheader.c:146-161): every container left in the
/// input, the empty EOF container included, with its `num_blocks` blocks as stored. The
/// loop ends where `cram_read_container` gives NULL. Ledger D17 (proposed): C stops there
/// also when a container does not read (`fd->eof` 0) and exits 0 with a shorter file that
/// the writer's close ends with an EOF marker; here that is an error.
pub fn copy_all_containers(
    r: &mut CramReader<'_>,
    w: &mut CramWriter<'_>,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    loop {
        let Some(c) = r.read_any_container(log) else {
            if r.eof_state() == 0 || r.hf.err.is_some() {
                log.error(
                    "cram_read_container",
                    "A container does not read: the input is damaged; htslib 1.25 would stop here and write a shorter file with an EOF marker (ledger D17)",
                );
                return Err(());
            }
            return Ok(());
        };
        w.write_read_container(&c).map_err(|_| ())?;
        for _ in 0..c.num_blocks {
            let b = r.read_raw_block(log).ok_or(())?;
            copy_block(w, &b, log)?;
        }
    }
}

/// `sub_idx(key, val)` of cram_encode.c: where `val` stands in a row, 4 when absent.
fn sub_idx(row: [u8; 4], val: u8) -> i32 {
    row.iter().position(|&b| b == val).unwrap_or(4) as i32
}

/// The five `SM` bytes `cram_encode_compression_header` writes from a decoded matrix
/// (each a `char`, so the bits above the eighth are lost as in C).
fn sm_bytes(m: &[[u8; 4]; 5]) -> [u8; 5] {
    let row = |r: usize, a: u8, b: u8, c: u8, d: u8| -> u8 {
        let v = (sub_idx(m[r], a) << 6)
            | (sub_idx(m[r], b) << 4)
            | (sub_idx(m[r], c) << 2)
            | sub_idx(m[r], d);
        v as u8
    };
    [
        row(0, b'C', b'G', b'T', b'N'),
        row(1, b'A', b'G', b'T', b'N'),
        row(2, b'A', b'C', b'T', b'N'),
        row(3, b'A', b'C', b'G', b'N'),
        row(4, b'A', b'C', b'G', b'T'),
    ]
}

/// `cram_transcode_rg(in, out, c, 1, {0}, {new_rg})`: the compression header is decoded,
/// its `RG` codec (HUFFMAN of one code or BETA of no bits) set to `new_rg`, every data
/// series codec converted to its encoder and the header encoded again by
/// `cram_encode_compression_header`; the tag map is copied from the old block. The
/// preservation map keeps the input's `RN`, `RR` and `QO` (ledger D17, where C writes `RN`
/// 1 and drops the other two). The container's length and landmarks move by the
/// change in size; then the container, the new block and the slices are written.
///
/// Where C dereferences NULL (no compression header block, no `TD` dictionary, a codec
/// whose encoder cannot store it), the copy is refused with a message (ledger D4).
pub fn transcode_rg(
    r: &mut CramReader<'_>,
    w: &mut CramWriter<'_>,
    c: &ContainerHdr,
    new_rg: i32,
    log: &mut Log<'_>,
) -> Result<(), CopyErr> {
    let ctx = "cram_transcode_rg";
    let major = r.major;
    let Some(mut o_blk) = r.read_raw_block(log) else {
        log.error(
            ctx,
            "The compression header block does not read: htslib 1.25 dereferences NULL \
             here (ledger D4)",
        );
        return Err(CopyErr::Fail);
    };
    if !io::block_crc_ok(&o_blk) {
        // ledger D17, as in copy_block
        log.error(
            "cram_read_block",
            "Block CRC32 failure (compression header): the input is damaged (ledger D17)",
        );
        return Err(CopyErr::Fail);
    }
    let old_size = block_size(&o_blk);
    let Some(mut ch) = decode::decode_compression_header(&mut o_blk, major, log) else {
        return Err(CopyErr::Transcode);
    };
    // cram_block_compression_hdr_set_rg
    match ch.codecs.get_mut(decode::RG) {
        Some(Some(super::codecs::Codec::Huffman { codes, .. })) if codes.len() == 1 => {
            codes[0].symbol = i64::from(new_rg);
        }
        Some(Some(super::codecs::Codec::Beta { offset, nbits, .. })) if *nbits == 0 => {
            *offset = new_rg.wrapping_neg();
        }
        _ => return Err(CopyErr::Transcode),
    }
    // cram_block_compression_hdr_decoder2encoder
    if ch.codecs.iter().flatten().any(|cd| !cd.has_encoder()) {
        return Err(CopyErr::Transcode);
    }
    // cram_encode_compression_header(in, c, ch, in->embed_ref): no_ref 0, embed_ref -1
    let (pmap, pmc) = if c.num_records > 0 {
        if ch.tl.is_empty() {
            log.error(
                ctx,
                "The compression header has no tag dictionary: htslib 1.25 dereferences \
                 NULL here (ledger D4)",
            );
            return Err(CopyErr::Fail);
        }
        let mut td = Vec::new();
        for t in &ch.tl {
            td.extend_from_slice(t);
            td.push(0);
        }
        // ledger D17 (proposed): C writes RN 1 and leaves RR and QO out, whatever the input
        // said (cram_encode.c:133 `!fd->lossy_read_names` of the input descriptor, :159
        // `no_ref || embed_ref > 0` of a container that was read). An input of lossy names
        // then no longer decodes, and one written without a reference decodes with MD and
        // NM tags computed against the reference. The input's values are kept.
        preservation_map(
            u8::from(ch.read_names_included),
            u8::from(ch.ap_delta),
            ch.no_ref,
            !ch.qs_seq_orient,
            sm_bytes(&ch.sub_matrix),
            &td,
        )
        .map_err(|()| CopyErr::Fail)?
    } else {
        (Vec::new(), 0)
    };
    let mut dmap = Vec::new();
    let mut dmc = 0;
    for (_, name) in DS_ORDER {
        let Some(&(ds, _)) = DS_KEYS.iter().find(|(_, k)| k == name) else {
            continue;
        };
        if let Some(Some(cd)) = ch.codecs.get(ds) {
            if let Err(e) = cd.store_decoded(&mut dmap, Some(name)) {
                debug_assert_eq!(e, StoreErr::Store);
                log.error(
                    ctx,
                    format!(
                        "The {} codec cannot be written back: htslib 1.25 dereferences NULL \
                         here (ledger D4)",
                        String::from_utf8_lossy(name)
                    ),
                );
                return Err(CopyErr::Fail);
            }
            dmc += 1;
        }
    }
    let mut data = Vec::new();
    for (map, mc) in [(&pmap, pmc), (&dmap, dmc)] {
        super::enc::itf8_put(&mut data, map.len() as i32 + itf8_size(i64::from(mc)));
        super::enc::itf8_put(&mut data, mc);
        data.extend_from_slice(map);
    }
    // the empty tag map C's encoder writes (two bytes), then cuts again
    log.info(
        "cram_encode_compression_header",
        format!("Wrote compression block header in {} bytes", data.len() + 2),
    );
    // the old tag map, with its size, from the decoded old block
    let old = &o_blk.data[..(o_blk.uncomp_size.max(0) as usize).min(o_blk.data.len())];
    let end = old.len();
    let mut cp = 0usize;
    let mut err = false;
    for _ in 0..2 {
        let n = io::itf8_get(old, &mut cp, end, &mut err);
        if err || n < 0 || end - cp < n as usize {
            return Err(CopyErr::Transcode);
        }
        cp += n as usize;
    }
    let op = cp;
    let n = io::itf8_get(old, &mut cp, end, &mut err);
    if err || n < 0 || end - cp < n as usize {
        return Err(CopyErr::Transcode);
    }
    data.extend_from_slice(&old[op..cp + n as usize]);
    let len = data.len() as i32;
    let n_blk = Block {
        method: io::RAW,
        orig_method: io::RAW,
        content_type: io::COMPRESSION_HEADER,
        content_id: 0,
        comp_size: len,
        uncomp_size: len,
        data,
        ..Block::default()
    };
    let new_size = block_size(&n_blk);
    let mut c = c.clone();
    if old_size != new_size {
        let diff = (new_size - old_size) as i32;
        for l in &mut c.landmarks {
            *l = l.wrapping_add(diff);
        }
        c.length = c.length.wrapping_add(diff);
    }
    w.write_read_container(&c).map_err(|_| CopyErr::Transcode)?;
    // C does not look at the result of this write
    let _ = w.write_read_block(&n_blk, log);
    copy_slices(r, w, c.num_landmarks, log).map_err(|()| CopyErr::Transcode)
}

/// `cram_skip_container(in, c)`: the compression header block, then for each landmark the
/// slice header block (decoded for its block count) and its blocks, read and dropped.
fn skip_container(r: &mut CramReader<'_>, c: &ContainerHdr, log: &mut Log<'_>) -> Result<(), ()> {
    let major = r.major;
    r.read_raw_block(log).ok_or(())?;
    for _ in 0..c.num_landmarks {
        let mut blk = r.read_raw_block(log).ok_or(())?;
        let h = decode::decode_slice_header(&mut blk, major, log).ok_or(())?;
        for _ in 0..h.num_blocks {
            r.read_raw_block(log).ok_or(())?;
        }
    }
    Ok(())
}

/// What [`filter_container`] did with a container.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Filtered {
    /// outside the range: read and dropped (`cram_skip_container`)
    Skipped,
    /// a multi-reference container holding only the wanted reference, copied whole for a
    /// whole-reference range. C leaves the input's current container (`in->ctr`) naming it
    /// here, and `samtools cat` frees it: see [`FilterDone::ctr_left_freed`].
    Copied,
    /// its records decoded and the ones in the range written through the output's encoder
    Filtered,
}

/// The outcome of [`filter_container`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FilterDone {
    /// `*ref_id`: the container's reference id when skipped, the range's when copied, else
    /// the one reference of the records looked at (-2 for several, -3 for none)
    pub ref_id: i32,
    pub how: Filtered,
    /// C's -1 (an error with no message of its own besides the log)
    pub failed: bool,
}

impl FilterDone {
    /// After [`Filtered::Copied`], `in->ctr` points at the container `samtools cat` frees
    /// next; `cram_close` frees it again unless a later [`Filtered::Filtered`] call on the
    /// same input resets it (cram_external.c:830-841, cram_io.c:5329-5330).
    pub fn ctr_left_freed(&self) -> bool {
        self.how == Filtered::Copied
    }
}

/// D4 refusal of [`filter_container`]: logged, C's behaviour is undefined there.
fn filter_refused(log: &mut Log<'_>, why: &str) {
    log.error(
        "cram_filter_container",
        format!("{why} (refused, ledger D4)"),
    );
}

/// `cram_filter_container(in, out, c, &ref_id)` (cram_external.c:777-899): a container
/// that overlaps the range set on `r` (by the region query) without lying inside it.
/// Outside the range it is skipped; a multi-reference container whose `RI` is a one-code
/// HUFFMAN of the range's reference, for a whole-reference range, is copied; else its
/// records are decoded (the range opened to every position) and each one on the range's
/// reference that overlaps it is written with `cram_put_bam_seq`, up to the first one past
/// the range (the rest of the container is left unread, as C leaves it); then the output's
/// container is flushed (`cram_flush`).
///
/// `Err(())` is a refusal (logged, ledger D4) where C dereferences NULL: a compression
/// header that does not decode, a container with records but no slice, a slice that
/// `cram_next_slice` does not give (out of range or not decoded), or a container of no
/// records (which `cram_next_slice` frees and steps past).
pub fn filter_container(
    r: &mut CramReader<'_>,
    w: &mut CramWriter<'_>,
    c: &ContainerHdr,
    log: &mut Log<'_>,
) -> Result<FilterDone, ()> {
    let done = |ref_id, how, failed| FilterDone {
        ref_id,
        how,
        failed,
    };
    let rid = if r.range.refid == -2 {
        -1
    } else {
        r.range.refid
    };
    if (rid != c.ref_seq_id
        || r.range.start > c.ref_seq_start.wrapping_add(c.ref_seq_span).wrapping_sub(1))
        && c.ref_seq_id != -2
    {
        let failed = skip_container(r, c, log).is_err();
        return Ok(done(c.ref_seq_id, Filtered::Skipped, failed));
    }
    let Some(mut blk) = r.read_raw_block(log) else {
        return Ok(done(c.ref_seq_id, Filtered::Skipped, true));
    };
    let Some(comp) = decode::decode_compression_header(&mut blk, r.major, log) else {
        filter_refused(
            log,
            "The compression header does not decode: htslib 1.25 goes on with a NULL one",
        );
        return Err(());
    };
    if c.ref_seq_id == -2
        && let Some(super::codecs::Codec::Huffman { codes, .. }) = &comp.codecs[decode::RI]
        && codes.len() == 1
        && i64::from(rid) == codes[0].symbol
        && r.range.start <= 1
        && r.range.end >= (i64::MAX & (0xffff_ffff_i64 << 32))
    {
        let mut failed = w.write_read_container(c).is_err();
        failed |= copy_block(w, &blk, log).is_err();
        failed |= copy_slices(r, w, c.num_landmarks, log).is_err();
        return Ok(done(rid, Filtered::Copied, failed));
    }
    if c.num_records == 0 {
        filter_refused(
            log,
            "A container with no records: htslib 1.25 frees it while filtering and then \
             frees it again",
        );
        return Err(());
    }
    let id = r.new_container(c.clone());
    if let Some(k) = r.containers.get_mut(&id) {
        k.comp = Some(comp.into());
    }
    r.ctr = Some(id);
    let rng = r.range;
    r.range.start = i64::MIN;
    r.range.end = i64::MAX;
    let mut fixed_ref = -3;
    let mut err = false;
    let mut b = Bam1::default();
    let mut refused = None;
    loop {
        let (curr_slice, max_slice, left) = {
            let k = &r.containers[&id];
            let left = k.slice.as_ref().map(|s| s.curr_rec < s.max_rec);
            (k.curr_slice, k.max_slice, left)
        };
        if curr_slice >= max_slice {
            match left {
                Some(true) => {}
                Some(false) => break,
                None => {
                    refused = Some(
                        "A container with records and no slice: htslib 1.25 reads the slice it does not have",
                    );
                    break;
                }
            }
        }
        if left != Some(true) {
            // curr_slice < max_slice here
            if !r.next_slice(log) || r.ctr != Some(id) {
                refused = Some(
                    "A slice of the container is not given (out of the range's reference, or not decoded): htslib 1.25 reads the slice it does not have",
                );
                break;
            }
        }
        let (rec, cr_ref, apos, aend) = {
            let s = r.containers[&id].slice.as_ref().expect("the current slice");
            let cr = &s.crecs[s.curr_rec];
            (s.curr_rec, cr.ref_id, cr.apos, cr.aend)
        };
        if fixed_ref == -3 {
            fixed_ref = cr_ref;
        } else if fixed_ref != cr_ref {
            fixed_ref = -2;
        }
        let next = |r: &mut CramReader<'_>| {
            if let Some(s) = r.containers.get_mut(&id).and_then(|k| k.slice.as_mut()) {
                s.curr_rec += 1;
            }
        };
        if rng.refid != cr_ref {
            if rng.refid == -2 {
                if cr_ref > -1 {
                    next(r);
                    continue;
                }
            } else if rng.refid > cr_ref || rng.refid == -1 {
                next(r);
                continue;
            } else {
                break;
            }
        }
        if aend < rng.start {
            next(r);
            continue;
        }
        if apos > rng.end {
            break;
        }
        next(r);
        err |= r.cram_to_bam(id, rec, &mut b, log) < 0;
        if w.put(&b, log).is_err() {
            err = true;
            break;
        }
    }
    r.range = rng;
    r.ctr = None;
    r.ctr_mt = None;
    r.containers.remove(&id);
    if let Some(why) = refused {
        filter_refused(log, why);
        return Err(());
    }
    err |= w.flush(log).is_err();
    Ok(done(fixed_ref, Filtered::Filtered, err))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decoder_default_matrix_codes_in_order() {
        let m = [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];
        assert_eq!(sm_bytes(&m), [0x1b, 0x1b, 0x1b, 0x1b, 0x1b]);
        // a row that lacks a base: index 4 runs into the next field, as in C
        let mut m2 = m;
        m2[0] = *b"GGTN";
        assert_eq!(sm_bytes(&m2)[0], ((4 << 6) | (2 << 2) | 3) as u8);
    }

    #[test]
    fn block_size_counts_the_crc_and_the_stored_bytes() {
        let b = Block {
            method: io::GZIP,
            content_type: 1,
            content_id: 0,
            comp_size: 200,
            uncomp_size: 300,
            ..Block::default()
        };
        // 2 + 1 + 2 + 2 + 4 + 200
        assert_eq!(block_size(&b), 211);
    }
}
