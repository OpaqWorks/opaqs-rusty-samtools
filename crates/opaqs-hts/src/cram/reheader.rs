//! `samtools reheader -i` on CRAM (bam_reheader.c `cram_reheader_inplace2` and
//! `cram_reheader_inplace3`): the header container at byte 26 is read through the reader,
//! then written again in the same file with the new header text. C writes through the
//! reader's `hFILE` (opened `r+`); here the bytes go through a second handle on the same
//! file, at the same offsets, after everything that can fail before writing has been
//! checked.

use super::CramReader;
use super::enc::{Ctx, EBlock, block_bytes, block_size, compress_block, itf8_size};
use super::encode::{Container, container_bytes};
use super::io::{self, ContainerHdr};
use crate::log::Log;
use std::io::{Seek, SeekFrom, Write};

/// `FILE_HEADER`, the content type of the SAM header block.
const FILE_HEADER: u8 = 0;

/// The container header as `cram_write_container` writes it.
fn write_bytes(h: &ContainerHdr, major: u8) -> Vec<u8> {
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
    container_bytes(&c, major)
}

/// The size `cram_store_container` gives a container header (cram_io.c): as
/// `cram_write_container`, except that the record counter is ITF-8 of its low 32 bits in
/// CRAM 3 (LTF-8 in CRAM 2).
fn store_size(h: &ContainerHdr, major: u8) -> i64 {
    let i = |v: i32| i64::from(itf8_size(i64::from(v)));
    let l = |v: i64| i64::from(super::enc::ltf8_put(&mut Vec::new(), v) as i32);
    let mut n = 4;
    if h.ref_seq_id == -2 {
        n += i(-2) + 2;
    } else {
        n += i(h.ref_seq_id) + i(h.ref_seq_start as i32) + i(h.ref_seq_span as i32);
    }
    n += i(h.num_records);
    n += if major == 2 {
        l(h.record_counter)
    } else {
        i(h.record_counter as i32)
    };
    n += l(h.num_bases) + i(h.num_blocks) + i(h.landmarks.len() as i32);
    n += h.landmarks.iter().map(|&x| i(x)).sum::<i64>();
    if major >= 3 {
        n += 4;
    }
    n
}

/// Writes `parts` at byte 26 of `path`, then `zeros` zero bytes: 0, or -1 when the file
/// does not open or a write fails (C's `hclose` error at `sam_close`).
fn write_at_26(path: Option<&str>, parts: &[&[u8]], zeros: usize) -> i32 {
    // standard input: C's writes go to a descriptor opened for reading and fail at hclose
    let Some(path) = path else {
        return -1;
    };
    let r = (|| -> std::io::Result<()> {
        let mut f = std::fs::OpenOptions::new().write(true).open(path)?;
        f.seek(SeekFrom::Start(26))?;
        for p in parts {
            f.write_all(p)?;
        }
        f.write_all(&vec![0u8; zeros])?;
        f.flush()
    })();
    if r.is_ok() { 0 } else { -1 }
}

/// What the in-place rewrite gives `main_reheader`: its return value (0, -1, or -2 when the
/// header does not fit), and the message C prints with `fprintf(stderr)`, if any.
#[derive(Debug)]
pub struct Inplace {
    pub ret: i32,
    pub msg: Option<String>,
}

fn fail(ret: i32, msg: Option<String>) -> Inplace {
    Inplace { ret, msg }
}

/// `cram_reheader_inplace(fd, h, ...)` with the new header text (the PG line already
/// added): version 2 or 3 of the file. `path` is the file to write (`None` for standard
/// input).
pub fn inplace(
    r: &mut CramReader<'_>,
    path: Option<&str>,
    text: &[u8],
    log: &mut Log<'_>,
) -> Inplace {
    match r.major {
        2 => inplace2(r, path, text, log),
        3 => inplace3(r, path, text, log),
        v => fail(
            -1,
            Some(format!(
                "[cram_reheader_inplace] unsupported CRAM version {v}\n"
            )),
        ),
    }
}

/// `cram_reheader_inplace2`: the header block of a CRAM 2 file (one uncompressed block,
/// padded with NULs) is overwritten with the new text and NULs to its old size.
fn inplace2(r: &mut CramReader<'_>, path: Option<&str>, text: &[u8], log: &mut Log<'_>) -> Inplace {
    let major = r.major;
    let header_len = text.len() as i32;
    if r.hseek_abs(26) != 0 {
        return fail(-1, None);
    }
    let Some(c) = r.read_any_container(log) else {
        return fail(-1, None);
    };
    let Some(b) = r.read_raw_block(log) else {
        return fail(-1, None);
    };
    if b.uncomp_size < header_len.wrapping_add(4) {
        return fail(
            -2,
            Some(format!(
                "New header will not fit. Use non-inplace version ({} > {})\n",
                header_len.wrapping_add(4),
                b.uncomp_size
            )),
        );
    }
    if b.method != io::RAW {
        // ledger D4: C writes the text into a buffer of the compressed size, zeroes it to
        // the uncompressed size, and writes it as a block that still says it is compressed
        log.error(
            "cram_reheader_inplace2",
            "The header block is compressed: htslib 1.25 writes past its buffer here \
             (ledger D4); use the non-inplace version",
        );
        return fail(-1, None);
    }
    let mut data = Vec::with_capacity(b.uncomp_size as usize);
    data.extend_from_slice(&header_len.to_le_bytes());
    data.extend_from_slice(text);
    data.resize(b.uncomp_size as usize, 0);
    let mut nb = EBlock::new(b.content_type, b.content_id);
    nb.data = data;
    nb.uncomp_size = b.uncomp_size;
    nb.comp_size = b.uncomp_size;
    let cbytes = write_bytes(&c, major);
    if cbytes.len() as i64 != c.offset {
        // ledger D17 (proposed): C writes the container header again without looking at
        // its size; a different size moves the block over the data after it
        log.error(
            "cram_reheader_inplace2",
            "The header container would be written in a different size than it was read: \
             the block after it would be overwritten (ledger D17); use the non-inplace \
             version",
        );
        return fail(-1, None);
    }
    if r.hseek_abs(26) != 0 {
        return fail(-1, None);
    }
    let mut bbytes = Vec::new();
    block_bytes(&nb, major, &mut bbytes);
    fail(write_at_26(path, &[&cbytes, &bbytes], 0), None)
}

/// Whether the next container starts at `end` (its header reads), or the file ends there.
/// The reader's end-of-file state is left as it was.
fn container_ends_at(r: &mut CramReader<'_>, end: i64, log: &mut Log<'_>) -> bool {
    let Ok(size) = r.hf.seek(SeekFrom::End(0)) else {
        return false;
    };
    if end as u64 == size {
        return true;
    }
    if end < 26 || end as u64 > size || r.hseek_abs(end) != 0 {
        return false;
    }
    let kept = (r.eof, r.empty_container);
    let ok = r.read_any_container(log).is_some();
    (r.eof, r.empty_container) = kept;
    ok
}

/// `cram_reheader_inplace3`: the header container of a CRAM 3 file becomes one block (the
/// new text, compressed by `cram_compress_block(fd, b, NULL, -1, 9)` of the reader), the
/// container keeps its total size and the rest of it is zeroed.
fn inplace3(r: &mut CramReader<'_>, path: Option<&str>, text: &[u8], log: &mut Log<'_>) -> Inplace {
    let major = r.major;
    let header_len = text.len() as i32;
    if r.hseek_abs(26) != 0 {
        return fail(-1, None);
    }
    let Some(mut c) = r.read_any_container(log) else {
        return fail(-1, None);
    };
    let pos = r.htell() as i64;
    let sz = pos + i64::from(c.length) - 26;
    let end = pos + i64::from(c.length);
    c.num_blocks = 1;
    if c.num_landmarks > 0 && !c.landmarks.is_empty() {
        c.landmarks = vec![0];
    } else {
        c.landmarks.clear();
    }
    c.num_landmarks = c.landmarks.len() as i32;
    let size1 = store_size(&c, major);
    c.length = (sz - size1) as i32;
    if store_size(&c, major) != size1 {
        return fail(
            -1,
            Some(
                "Quirk of fate makes this troublesome! Please use non-inplace version.\n"
                    .to_string(),
            ),
        );
    }
    let mut b = EBlock::new(FILE_HEADER, 0);
    b.data.extend_from_slice(&header_len.to_le_bytes());
    b.data.extend_from_slice(text);
    b.uplen();
    // the reader's settings: level 5, no bzip2, no lzma; C does not look at the result
    let ctx = Ctx {
        level: 5,
        major,
        use_bz2: false,
        use_lzma: false,
    };
    let _ = compress_block(&ctx, None, &mut b, None, -1, 9, log);
    if r.hseek_abs(26) != 0 {
        return fail(-1, None);
    }
    // cram_block_size counts the CRC
    let bsz = block_size(&b, 3);
    if bsz > c.length {
        return fail(
            -2,
            Some(format!(
                "New header will not fit. Use non-inplace version ({bsz} > {})\n",
                c.length
            )),
        );
    }
    let cbytes = write_bytes(&c, major);
    let mut bbytes = Vec::new();
    block_bytes(&b, major, &mut bbytes);
    let rsz = end - 26 - cbytes.len() as i64 - bbytes.len() as i64;
    if rsz < 0 {
        // ledger D4: C asserts here, after writing into the reader's buffer
        log.error(
            "cram_reheader_inplace3",
            "The new header container would run into the data after it: htslib 1.25 \
             aborts on an assertion here (ledger D4)",
        );
        return fail(-1, None);
    }
    if !container_ends_at(r, end, log) {
        // ledger D17: C blanks out everything up to the length the damaged header gives
        log.error(
            "cram_reheader_inplace3",
            format!(
                "The header container's length leads to offset {end}, where no container \
                 starts and the file does not end: the file is damaged and is left as it is"
            ),
        );
        return fail(-1, None);
    }
    let w = write_at_26(path, &[&cbytes, &bbytes], rsz as usize);
    // C sets its result only when there is a remainder to blank out
    // (bam_reheader.c:401-406): an exact fit returns -1 after the file is rewritten
    if w != 0 || rsz == 0 {
        return fail(-1, None);
    }
    fail(0, None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn store_size_counts_the_record_counter_as_itf8_in_cram3() {
        let h = ContainerHdr {
            length: 100,
            ref_seq_id: 0,
            num_blocks: 1,
            num_landmarks: 1,
            landmarks: vec![0],
            record_counter: -1,
            ..ContainerHdr::default()
        };
        // 4 + 1+1+1 + 1 + itf8(-1)=5 + 1 + 1 + 1 + 1 + 4
        assert_eq!(store_size(&h, 3), 21);
        // the writer puts LTF-8 (9 bytes) there
        assert_eq!(write_bytes(&h, 3).len(), 25);
        let h0 = ContainerHdr {
            record_counter: 0,
            ..h
        };
        assert_eq!(store_size(&h0, 3), write_bytes(&h0, 3).len() as i64);
    }
}
