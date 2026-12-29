//! BGZF (blocked gzip, the BAM / bgzip container): block framing, CRC-checked inflate, and a
//! pipelined stream (reader thread -> parallel inflate -> consumer) for whole-chromosome reads.
use anyhow::{Context, Result, bail};
use flate2::{Decompress, FlushDecompress, Status};
use rayon::prelude::*;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::mpsc::{Receiver, sync_channel};
use std::thread::JoinHandle;

/// Compressed bytes the reader thread hands to the inflater in one batch.
const BATCH: usize = 4 << 20;

/// Length of the BGZF block that starts at `b[0]`; `None` when `b` is too short to tell.
pub fn block_len(b: &[u8]) -> Result<Option<usize>> {
    if b.len() < 12 {
        return Ok(None);
    }
    if b[0] != 31 || b[1] != 139 || b[2] != 8 || b[3] & 4 == 0 {
        bail!("not a BGZF block (bad gzip header)");
    }
    let xlen = usize::from(u16::from_le_bytes([b[10], b[11]]));
    if b.len() < 12 + xlen {
        return Ok(None);
    }
    let mut i = 12;
    while i + 4 <= 12 + xlen {
        let slen = usize::from(u16::from_le_bytes([b[i + 2], b[i + 3]]));
        if b[i] == b'B' && b[i + 1] == b'C' && slen == 2 && i + 6 <= 12 + xlen {
            let len = usize::from(u16::from_le_bytes([b[i + 4], b[i + 5]])) + 1;
            // header + extra field + footer: anything shorter is damage, not a block
            if len < 20 + xlen {
                bail!("corrupt BGZF block (its size field says {len} bytes)");
            }
            return Ok(Some(len));
        }
        i += 4 + slen;
    }
    bail!("gzip block without the BGZF 'BC' field (plain gzip, not bgzip?)")
}

/// Largest uncompressed block BGZF allows (htslib `BGZF_MAX_BLOCK_SIZE`).
pub const MAX_BLOCK: usize = 0x10000;

/// Uncompressed size recorded in a complete block's footer (checked before anything is sized
/// from it: a damaged footer must not make us allocate gigabytes).
pub fn block_isize(block: &[u8]) -> Result<usize> {
    let n = block.len();
    if n < 26 {
        bail!("truncated BGZF block");
    }
    let v = u32::from_le_bytes([block[n - 4], block[n - 3], block[n - 2], block[n - 1]]) as usize;
    if v > MAX_BLOCK {
        bail!("corrupt BGZF block (footer claims {v} uncompressed bytes)");
    }
    Ok(v)
}

/// Inflate one complete block into `out` (exactly its ISIZE long) and verify the CRC32.
pub fn inflate_block(block: &[u8], out: &mut [u8], d: &mut Decompress) -> Result<()> {
    let n = block.len();
    if n < 26 {
        bail!("truncated BGZF block");
    }
    let xlen = usize::from(u16::from_le_bytes([block[10], block[11]]));
    let crc = u32::from_le_bytes([block[n - 8], block[n - 7], block[n - 6], block[n - 5]]);
    if out.is_empty() {
        if crc != 0 {
            bail!("BGZF block CRC mismatch (empty block)");
        }
        return Ok(());
    }
    let cdata = block
        .get(12 + xlen..n - 8)
        .context("truncated BGZF block")?;
    d.reset(false);
    let st = d
        .decompress(cdata, out, FlushDecompress::Finish)
        .context("corrupt BGZF block (inflate failed)")?;
    if st != Status::StreamEnd || d.total_out() as usize != out.len() {
        bail!("corrupt BGZF block (size does not match its footer)");
    }
    if crc32fast::hash(out) != crc {
        bail!("BGZF block CRC mismatch (file is damaged)");
    }
    Ok(())
}

/// Split `raw` into complete blocks; returns their ranges and the length of the complete part.
pub fn split_blocks(raw: &[u8]) -> Result<(Vec<(usize, usize)>, usize)> {
    let mut v = Vec::new();
    let mut i = 0;
    while let Some(len) = block_len(&raw[i..])? {
        if i + len > raw.len() {
            break;
        }
        v.push((i, i + len));
        i += len;
    }
    Ok((v, i))
}

/// Inflate several complete blocks in parallel into one contiguous buffer.
pub fn inflate_blocks(raw: &[u8], ranges: &[(usize, usize)]) -> Result<Vec<u8>> {
    let sizes: Vec<usize> = ranges
        .iter()
        .map(|&(s, e)| block_isize(&raw[s..e]))
        .collect::<Result<_>>()?;
    let mut out = vec![0u8; sizes.iter().sum()];
    let mut slices = Vec::with_capacity(sizes.len());
    let mut rest = out.as_mut_slice();
    for &s in &sizes {
        let (a, b) = rest.split_at_mut(s);
        slices.push(a);
        rest = b;
    }
    slices
        .into_par_iter()
        .zip(ranges.par_iter())
        .try_for_each_init(
            || Decompress::new(false),
            |d, (o, &(s, e))| inflate_block(&raw[s..e], o, d),
        )?;
    Ok(out)
}

/// Inflate several complete blocks one after another into `out` (a recycled buffer: it is
/// sized once per batch, so its pages are already committed).
pub fn inflate_blocks_into(
    raw: &[u8],
    ranges: &[(usize, usize)],
    d: &mut Decompress,
    out: &mut Vec<u8>,
) -> Result<()> {
    let mut total = 0;
    for &(s, e) in ranges {
        total += block_isize(&raw[s..e])?;
    }
    out.clear();
    out.resize(total, 0);
    let mut at = 0;
    for &(s, e) in ranges {
        let n = block_isize(&raw[s..e])?;
        inflate_block(&raw[s..e], &mut out[at..at + n], d)?;
        at += n;
    }
    Ok(())
}

/// Buffers handed back by the consumer, so batches never go back to the OS (freeing big
/// blocks unmaps pages and interrupts every busy core).
#[derive(Debug, Default)]
pub struct Pool(std::sync::Mutex<Vec<Vec<u8>>>);
impl Pool {
    pub fn get(&self) -> Vec<u8> {
        self.0
            .lock()
            .map(|mut v| v.pop())
            .ok()
            .flatten()
            .unwrap_or_default()
    }
    pub fn put(&self, mut b: Vec<u8>) {
        b.clear();
        if let Ok(mut v) = self.0.lock()
            && v.len() < 64
        {
            v.push(b);
        }
    }
}

type BatchResult = Result<Vec<u8>>;

/// Decompressed bytes from `coffset` onward, delivered in order, batch by batch. A reader
/// thread cuts the file into batches of whole blocks; each batch is inflated as its own task
/// on the rayon pool, so many batches are in flight and no thread waits for a slow sibling.
#[derive(Debug)]
pub struct Stream {
    rx: Option<Receiver<Receiver<BatchResult>>>,
    threads: Vec<JoinHandle<()>>,
    pool: std::sync::Arc<Pool>,
}

impl Stream {
    pub fn open(path: &Path, coffset: u64) -> Result<Self> {
        let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
        f.seek(SeekFrom::Start(coffset))?;
        let in_flight = (rayon::current_num_threads() * 2).max(4);
        let (tx_order, rx_order) = sync_channel::<Receiver<BatchResult>>(in_flight);
        let pool = std::sync::Arc::new(Pool::default());
        let rpool = std::sync::Arc::clone(&pool);
        let reader = std::thread::spawn(move || {
            let mut carry: Vec<u8> = Vec::new();
            loop {
                let mut raw = rpool.get();
                raw.extend_from_slice(&carry);
                let have = raw.len();
                raw.resize(have + BATCH, 0);
                let (tx, rx) = sync_channel::<BatchResult>(1);
                let got = match read_full(&mut f, &mut raw[have..]) {
                    Ok(n) => n,
                    Err(e) => {
                        let _ = tx.send(Err(e.into()));
                        let _ = tx_order.send(rx);
                        return;
                    }
                };
                raw.truncate(have + got);
                if raw.is_empty() {
                    return;
                }
                let (ranges, used) = match split_blocks(&raw) {
                    Ok(x) => x,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        let _ = tx_order.send(rx);
                        return;
                    }
                };
                if got == 0 && used < raw.len() {
                    let _ = tx.send(Err(anyhow::anyhow!("BGZF file ends inside a block")));
                    let _ = tx_order.send(rx);
                    return;
                }
                carry.clear();
                carry.extend_from_slice(&raw[used..]);
                if tx_order.send(rx).is_err() {
                    return;
                }
                let tpool = std::sync::Arc::clone(&rpool);
                rayon::spawn(move || {
                    thread_local! {
                        static D: std::cell::RefCell<Decompress> = std::cell::RefCell::new(Decompress::new(false));
                    }
                    let mut out = tpool.get();
                    let r = D.with(|d| {
                        inflate_blocks_into(&raw, &ranges, &mut d.borrow_mut(), &mut out)
                    });
                    tpool.put(raw);
                    let _ = tx.send(r.map(|()| out));
                });
                if got == 0 {
                    return;
                }
            }
        });
        Ok(Self {
            rx: Some(rx_order),
            threads: vec![reader],
            pool,
        })
    }

    /// Hand a finished batch back for reuse.
    pub fn recycle(&self, b: Vec<u8>) {
        self.pool.put(b);
    }

    /// Next decompressed batch; `None` at end of file.
    pub fn next_batch(&mut self) -> Result<Option<Vec<u8>>> {
        let Some(order) = self.rx.as_ref() else {
            return Ok(None);
        };
        match order.recv() {
            Ok(one) => match one.recv() {
                Ok(r) => r.map(Some),
                Err(_) => bail!("inflate task ended without a result"),
            },
            Err(_) => Ok(None),
        }
    }
}

impl Drop for Stream {
    fn drop(&mut self) {
        drop(self.rx.take());
        for t in self.threads.drain(..) {
            let _ = t.join();
        }
    }
}

fn read_full(f: &mut File, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// Small sequential BGZF reader (headers, small slices): one block at a time, no threads.
#[derive(Debug)]
pub struct SeqReader {
    f: File,
    buf: Vec<u8>,
    pos: usize,
    d: Decompress,
}

impl SeqReader {
    pub fn open(path: &Path, voffset: u64) -> Result<Self> {
        let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
        f.seek(SeekFrom::Start(voffset >> 16))?;
        let mut r = Self {
            f,
            buf: Vec::new(),
            pos: 0,
            d: Decompress::new(false),
        };
        r.fill()?;
        r.pos = (voffset & 0xffff) as usize;
        Ok(r)
    }

    /// Load the next non-empty block; false at end of file.
    fn fill(&mut self) -> Result<bool> {
        loop {
            let mut head = [0u8; 18];
            let n = read_full(&mut self.f, &mut head)?;
            if n == 0 {
                self.buf.clear();
                self.pos = 0;
                return Ok(false);
            }
            let len = block_len(&head[..n])?.context("truncated BGZF block header")?;
            let mut block = head[..n].to_vec();
            block.resize(len, 0);
            let k = read_full(&mut self.f, &mut block[n..])?;
            if n + k < len {
                bail!("BGZF file ends inside a block");
            }
            let mut out = vec![0u8; block_isize(&block)?];
            inflate_block(&block, &mut out, &mut self.d)?;
            self.buf = out;
            self.pos = 0;
            if !self.buf.is_empty() {
                return Ok(true);
            }
        }
    }

    pub fn read_exact_vec(&mut self, n: usize) -> Result<Vec<u8>> {
        // `n` comes from the file: grow as data arrives instead of trusting it up front
        let mut v = Vec::with_capacity(n.min(MAX_BLOCK));
        while v.len() < n {
            if self.pos >= self.buf.len() && !self.fill()? {
                bail!("unexpected end of BGZF data");
            }
            let take = (n - v.len()).min(self.buf.len() - self.pos);
            v.extend_from_slice(&self.buf[self.pos..self.pos + take]);
            self.pos += take;
        }
        Ok(v)
    }
}

/// `hts_crc32(crc, buf, len)` (bgzf.c:574 with libdeflate, bgzf.c:637 with zlib): the CRC-32
/// of `buf` continued from `crc`. `libdeflate_crc32` and zlib's `crc32` give the same values;
/// both return 0 for a NULL buffer, which is what `hts_crc32(0, NULL, 0)` asks for.
pub fn hts_crc32(crc: u32, buf: &[u8]) -> u32 {
    let mut h = crc32fast::Hasher::new_with_initial(crc);
    h.update(buf);
    h.finalize()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hts_crc32_is_zlib_crc32_continued() {
        assert_eq!(hts_crc32(0, b"123456789"), 0xCBF4_3926);
        assert_eq!(hts_crc32(hts_crc32(0, b"1234"), b"56789"), 0xCBF4_3926);
        assert_eq!(hts_crc32(0x1234_5678, b""), 0x1234_5678);
        assert_eq!(hts_crc32(0, b""), 0);
    }

    /// A one-block BGZF file written by hand (as bgzip writes it).
    pub fn bgzf_block(data: &[u8]) -> Vec<u8> {
        // bgzip's default level (libdeflate 7)
        let out = crate::deflate::deflate_compress(7, data, data.len() + 1024).expect("deflate");
        let bsize = (out.len() + 25) as u16;
        let mut b = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        b.extend_from_slice(&bsize.to_le_bytes());
        b.extend_from_slice(&out);
        b.extend_from_slice(&crc32fast::hash(data).to_le_bytes());
        b.extend_from_slice(&(data.len() as u32).to_le_bytes());
        b
    }

    #[test]
    fn blocks_round_trip_and_crc_is_checked() {
        let mut raw = bgzf_block(b"hello ");
        raw.extend(bgzf_block(b"world"));
        let (ranges, used) = split_blocks(&raw).expect("split");
        assert_eq!((ranges.len(), used), (2, raw.len()));
        assert_eq!(
            inflate_blocks(&raw, &ranges).expect("inflate"),
            b"hello world"
        );
        let mut bad = bgzf_block(b"hello");
        let n = bad.len();
        bad[n - 8] ^= 1;
        let (r, _) = split_blocks(&bad).expect("split");
        assert!(inflate_blocks(&bad, &r).is_err());
    }

    #[test]
    fn damaged_size_fields_are_errors_not_panics() {
        // BSIZE = 1 (block length 2): too small to hold a header and a footer
        let mut tiny = bgzf_block(b"abc");
        tiny[16] = 1;
        tiny[17] = 0;
        assert!(split_blocks(&tiny).is_err());
        // footer ISIZE = 0xFFFFFFFF: must be refused before anything is sized from it
        let mut huge = bgzf_block(b"abc");
        let n = huge.len();
        huge[n - 4..].copy_from_slice(&u32::MAX.to_le_bytes());
        let (r, _) = split_blocks(&huge).expect("split");
        assert!(inflate_blocks(&huge, &r).is_err());
        let mut out = Vec::new();
        assert!(inflate_blocks_into(&huge, &r, &mut Decompress::new(false), &mut out).is_err());
        assert!(
            out.capacity() < MAX_BLOCK,
            "a buffer was sized from the damaged footer"
        );
    }

    #[test]
    fn partial_block_is_left_for_the_next_read() {
        let raw = bgzf_block(b"abcdef");
        let (ranges, used) = split_blocks(&raw[..raw.len() - 3]).expect("split");
        assert_eq!((ranges.len(), used), (0, 0));
    }
}
