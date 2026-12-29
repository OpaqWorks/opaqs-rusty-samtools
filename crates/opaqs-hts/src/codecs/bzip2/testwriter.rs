//! A test-only bzip2 stream writer, so the decoder meets forms bzip2 1.0.8 never writes:
//! randomised blocks, blocks of any size, hand-set block contents and CRCs. It is not
//! bzip2's compressor: no Huffman fitting, a plain cyclic sort.
//! Shared by the unit tests and `opaqs-samtools`' differential tests (included by path);
//! its parent module must name `BZ2_RNUMS` and `bz2_crc_update`.

use super::{BZ2_RNUMS, bz2_crc_update};

/// One block: the bytes after the first run-length stage, the CRC to store, and whether
/// to randomise it.
pub struct Block {
    pub rle1: Vec<u8>,
    pub crc: u32,
    pub randomised: bool,
}

/// The block CRC of `data` (BZ_INITIALISE_CRC, BZ_UPDATE_CRC, BZ_FINALISE_CRC).
pub fn block_crc(data: &[u8]) -> u32 {
    !data.iter().fold(0xffff_ffff, |c, &b| bz2_crc_update(c, b))
}

/// The first run-length stage: runs of 4-255 become 4 bytes and a count of the rest.
pub fn rle1(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < data.len() {
        let b = data[i];
        let mut j = i;
        while j < data.len() && data[j] == b && j - i < 255 {
            j += 1;
        }
        let run = j - i;
        if run >= 4 {
            out.extend_from_slice(&[b; 4]);
            out.push((run - 4) as u8);
        } else {
            out.extend(std::iter::repeat_n(b, run));
        }
        i = j;
    }
    out
}

/// `data` in blocks of `chunk` input bytes (each block's first-stage size must stay under
/// `100000 * level`).
pub fn compress(data: &[u8], chunk: usize, level: u8, randomised: bool) -> Vec<u8> {
    let blocks: Vec<Block> = data
        .chunks(chunk.max(1))
        .map(|c| Block {
            rle1: rle1(c),
            crc: block_crc(c),
            randomised,
        })
        .collect();
    stream(&blocks, level)
}

struct W {
    v: Vec<u8>,
    n: usize,
}

impl W {
    fn put(&mut self, nbits: u32, val: u32) {
        for i in (0..nbits).rev() {
            if self.n.is_multiple_of(8) {
                self.v.push(0);
            }
            if (val >> i) & 1 == 1 {
                let last = self.v.len() - 1;
                self.v[last] |= 0x80 >> (self.n % 8);
            }
            self.n += 1;
        }
    }
}

/// The whole stream: header, blocks, end marker and combined CRC.
pub fn stream(blocks: &[Block], level: u8) -> Vec<u8> {
    let mut w = W {
        v: b"BZh".to_vec(),
        n: 24,
    };
    w.put(8, u32::from(b'0' + level));
    let mut combined = 0u32;
    for b in blocks {
        combined = combined.rotate_left(1) ^ b.crc;
        put_block(&mut w, b);
    }
    w.put(24, 0x17_7245);
    w.put(24, 0x38_5090);
    w.put(32, combined);
    w.v
}

/// Sorted cyclic rotations by prefix doubling, ties by position: (last column, origPtr).
fn bwt(s: &[u8]) -> (Vec<u8>, u32) {
    let n = s.len();
    if n == 0 {
        return (Vec::new(), 0);
    }
    let mut sa: Vec<usize> = (0..n).collect();
    let mut rank: Vec<usize> = s.iter().map(|&b| usize::from(b)).collect();
    let mut k = 1;
    loop {
        let key = |i: usize| (rank[i], rank[(i + k) % n]);
        sa.sort_by_key(|&i| (key(i), i));
        let mut nr = vec![0usize; n];
        for w in 1..n {
            nr[sa[w]] = nr[sa[w - 1]] + usize::from(key(sa[w]) != key(sa[w - 1]));
        }
        let done = nr[sa[n - 1]] == n - 1 || k >= n;
        rank = nr;
        if done {
            break;
        }
        k *= 2;
    }
    let orig = sa.iter().position(|&i| i == 0).unwrap_or(0);
    let last = sa.iter().map(|&i| s[(i + n - 1) % n]).collect();
    (last, orig as u32)
}

fn put_block(w: &mut W, b: &Block) {
    let mut blk = b.rle1.clone();
    if b.randomised {
        // BZ_RAND_UPD_MASK per byte, as the decoder applies it after the inverse sort
        let (mut to_go, mut t_pos) = (0i32, 0usize);
        for x in &mut blk {
            if to_go == 0 {
                to_go = BZ2_RNUMS[t_pos];
                t_pos = (t_pos + 1) % 512;
            }
            to_go -= 1;
            *x ^= u8::from(to_go == 1);
        }
    }
    let (last, orig) = bwt(&blk);
    w.put(24, 0x31_4159);
    w.put(24, 0x26_5359);
    w.put(32, b.crc);
    w.put(1, u32::from(b.randomised));
    w.put(24, orig);
    // the mapping table
    let mut in_use = [false; 256];
    for &x in &last {
        in_use[usize::from(x)] = true;
    }
    for i in 0..16 {
        w.put(1, u32::from(in_use[i * 16..i * 16 + 16].iter().any(|&u| u)));
    }
    for i in 0..16 {
        if in_use[i * 16..i * 16 + 16].iter().any(|&u| u) {
            for j in 0..16 {
                w.put(1, u32::from(in_use[i * 16 + j]));
            }
        }
    }
    let mut to_seq = [0u8; 256];
    let mut n_in_use = 0usize;
    for (i, &u) in in_use.iter().enumerate() {
        if u {
            to_seq[i] = n_in_use as u8;
            n_in_use += 1;
        }
    }
    // MTF values with RUNA/RUNB zero runs, then EOB
    let mut mtf_list: Vec<u8> = (0..n_in_use).map(|i| i as u8).collect();
    let mut syms: Vec<u32> = Vec::new();
    let mut zpend = 0u32;
    let flush = |syms: &mut Vec<u32>, mut r: u32| {
        while r > 0 {
            if r & 1 == 1 {
                syms.push(0);
                r = (r - 1) / 2;
            } else {
                syms.push(1);
                r = (r - 2) / 2;
            }
        }
    };
    for &x in &last {
        let s = to_seq[usize::from(x)];
        let j = mtf_list.iter().position(|&y| y == s).unwrap_or(0);
        if j == 0 {
            zpend += 1;
            continue;
        }
        flush(&mut syms, zpend);
        zpend = 0;
        mtf_list.remove(j);
        mtf_list.insert(0, s);
        syms.push(j as u32 + 1);
    }
    flush(&mut syms, zpend);
    syms.push(n_in_use as u32 + 1);
    // two tables of flat codes (lengths l0 and l0 + 1), selectors alternating
    let alpha = n_in_use + 2;
    let mut l0 = 1u32;
    while (1usize << l0) < alpha {
        l0 += 1;
    }
    let n_sel = syms.len().div_ceil(50);
    w.put(3, 2);
    w.put(15, n_sel as u32);
    let mut sel_list = [0u32, 1];
    for g in 0..n_sel {
        let s = (g % 2) as u32;
        let j = sel_list.iter().position(|&y| y == s).unwrap_or(0);
        for _ in 0..j {
            w.put(1, 1);
        }
        w.put(1, 0);
        sel_list.swap(0, j);
    }
    for t in 0..2 {
        w.put(5, l0 + t);
        for _ in 0..alpha {
            w.put(1, 0);
        }
    }
    for (k, &s) in syms.iter().enumerate() {
        w.put(l0 + ((k / 50) % 2) as u32, s);
    }
}
