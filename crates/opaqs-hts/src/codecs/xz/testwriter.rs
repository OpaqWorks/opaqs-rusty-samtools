//! A test-only .xz writer, so the decoder meets forms CRAM writers never make: stored and
//! LZMA LZMA2 chunks of every control kind, any dictionary size, any check, Delta and BCJ
//! filters in front, sizes in the Block Header or not, Header Padding. It is not liblzma's
//! encoder: the LZMA part is a plain greedy coder (literals, matches, the four reps, short
//! reps), written from the format, not from the decoder. The BCJ encoders are the
//! `is_encoder` halves of liblzma's filter functions (and `riscv_encode`), kept apart from
//! the decoder's code so a mutant there is caught by a round trip. Shared by the unit tests
//! and `opaqs-samtools`' differential tests (included by path); its parent module must
//! name `crc32`, `crc64` and `sha256`.

use super::{crc32, crc64, sha256};

/// One LZMA2 chunk of a plan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChunkKind {
    /// Uncompressed: control 1 (dictionary reset) or 2.
    Stored { reset_dict: bool },
    /// LZMA: control 0x80 (nothing reset), 0xA0 (state reset), 0xC0 (new properties),
    /// 0xE0 (dictionary reset and new properties).
    Lzma { control: u8 },
}

/// How to cut the data into LZMA2 chunks: (kind, uncompressed size) in turn, the last
/// entry repeated until the data runs out.
#[derive(Debug, Clone)]
pub struct Plan {
    pub chunks: Vec<(ChunkKind, usize)>,
    /// lc, lp, pb (lc + lp <= 4, pb <= 4); a 0xC0/0xE0 chunk may switch to `props2`.
    pub props: (u32, u32, u32),
    pub props2: Option<(u32, u32, u32)>,
    /// The match window (the dictionary size the stream declares).
    pub window: usize,
    /// Allow matches at all (literals only when false).
    pub matches: bool,
}

impl Plan {
    /// One LZMA chunk kind with properties lc=3, lp=0, pb=2, matches on.
    #[must_use]
    pub fn lzma(window: usize) -> Self {
        Self {
            chunks: vec![
                (ChunkKind::Lzma { control: 0xE0 }, 1 << 15),
                (ChunkKind::Lzma { control: 0x80 }, 1 << 15),
            ],
            props: (3, 0, 2),
            props2: None,
            window,
            matches: true,
        }
    }

    /// Stored chunks only.
    #[must_use]
    pub fn stored() -> Self {
        Self {
            chunks: vec![
                (ChunkKind::Stored { reset_dict: true }, 1 << 16),
                (ChunkKind::Stored { reset_dict: false }, 1 << 16),
            ],
            props: (3, 0, 2),
            props2: None,
            window: 1 << 20,
            matches: false,
        }
    }
}

struct Rc {
    low: u64,
    range: u32,
    cache: u8,
    cache_size: u64,
    out: Vec<u8>,
}

impl Rc {
    fn new() -> Self {
        Self {
            low: 0,
            range: u32::MAX,
            cache: 0,
            cache_size: 1,
            out: Vec::new(),
        }
    }

    fn shift_low(&mut self) {
        if (self.low as u32) < 0xFF00_0000 || (self.low >> 32) != 0 {
            let carry = (self.low >> 32) as u8;
            let mut temp = self.cache;
            loop {
                self.out.push(temp.wrapping_add(carry));
                temp = 0xFF;
                self.cache_size -= 1;
                if self.cache_size == 0 {
                    break;
                }
            }
            self.cache = ((self.low >> 24) & 0xFF) as u8;
        }
        self.cache_size += 1;
        self.low = (self.low & 0x00FF_FFFF) << 8;
    }

    fn norm(&mut self) {
        while self.range < (1 << 24) {
            self.range <<= 8;
            self.shift_low();
        }
    }

    fn bit(&mut self, p: &mut u16, bit: u32) {
        let bound = (self.range >> 11) * u32::from(*p);
        if bit == 0 {
            self.range = bound;
            *p += (2048 - *p) >> 5;
        } else {
            self.low += u64::from(bound);
            self.range -= bound;
            *p -= *p >> 5;
        }
        self.norm();
    }

    fn direct(&mut self, v: u32, n: u32) {
        for i in (0..n).rev() {
            self.range >>= 1;
            if (v >> i) & 1 != 0 {
                self.low += u64::from(self.range);
            }
            self.norm();
        }
    }

    fn finish(mut self) -> Vec<u8> {
        for _ in 0..5 {
            self.shift_low();
        }
        self.out
    }
}

#[derive(Clone)]
struct LenCoder {
    choice: u16,
    choice2: u16,
    low: [[u16; 8]; 16],
    mid: [[u16; 8]; 16],
    high: [u16; 256],
}

impl LenCoder {
    fn new() -> Self {
        Self {
            choice: 1024,
            choice2: 1024,
            low: [[1024; 8]; 16],
            mid: [[1024; 8]; 16],
            high: [1024; 256],
        }
    }

    fn encode(&mut self, rc: &mut Rc, len: usize, ps: usize) {
        let l = (len - 2) as u32;
        if l < 8 {
            rc.bit(&mut self.choice, 0);
            bittree(rc, &mut self.low[ps], 3, l);
        } else if l < 16 {
            rc.bit(&mut self.choice, 1);
            rc.bit(&mut self.choice2, 0);
            bittree(rc, &mut self.mid[ps], 3, l - 8);
        } else {
            rc.bit(&mut self.choice, 1);
            rc.bit(&mut self.choice2, 1);
            bittree(rc, &mut self.high, 8, l - 16);
        }
    }
}

fn bittree(rc: &mut Rc, probs: &mut [u16], bits: u32, v: u32) {
    let mut m = 1usize;
    for i in (0..bits).rev() {
        let b = (v >> i) & 1;
        rc.bit(&mut probs[m], b);
        m = (m << 1) | b as usize;
    }
}

/// A reverse bit tree whose node `m` (from 1) is `probs[base1 + m - 1]`.
fn bittree_rev(rc: &mut Rc, probs: &mut [u16], base1: usize, bits: u32, v: u32) {
    let mut m = 1usize;
    for i in 0..bits {
        let b = (v >> i) & 1;
        rc.bit(&mut probs[base1 + m - 1], b);
        m = (m << 1) | b as usize;
    }
}

/// The LZMA model and the state that lives across chunks.
struct Lzma {
    lc: u32,
    lp: u32,
    pb: u32,
    state: usize,
    reps: [u32; 4],
    is_match: [[u16; 16]; 12],
    is_rep: [u16; 12],
    is_rep0: [u16; 12],
    is_rep1: [u16; 12],
    is_rep2: [u16; 12],
    is_rep0_long: [[u16; 16]; 12],
    dist_slot: [[u16; 64]; 4],
    special: [u16; 115],
    align: [u16; 17],
    match_len: LenCoder,
    rep_len: LenCoder,
    literal: Vec<u16>,
}

impl Lzma {
    fn new(p: (u32, u32, u32)) -> Self {
        Self {
            lc: p.0,
            lp: p.1,
            pb: p.2,
            state: 0,
            reps: [0; 4],
            is_match: [[1024; 16]; 12],
            is_rep: [1024; 12],
            is_rep0: [1024; 12],
            is_rep1: [1024; 12],
            is_rep2: [1024; 12],
            is_rep0_long: [[1024; 16]; 12],
            dist_slot: [[1024; 64]; 4],
            special: [1024; 115],
            align: [1024; 17],
            match_len: LenCoder::new(),
            rep_len: LenCoder::new(),
            literal: vec![1024; 0x300 << (p.0 + p.1)],
        }
    }

    fn literal(&mut self, rc: &mut Rc, data: &[u8], i: usize, pos: u64) {
        let prev = if pos == 0 { 0 } else { u32::from(data[i - 1]) };
        let lpm = (1u64 << self.lp) - 1;
        let ls = ((((pos & lpm) as u32) << self.lc) + (prev >> (8 - self.lc))) as usize;
        let probs = &mut self.literal[0x300 * ls..0x300 * ls + 0x300];
        let ps = (pos & ((1 << self.pb) - 1)) as usize;
        rc.bit(&mut self.is_match[self.state][ps], 0);
        let byte = u32::from(data[i]);
        if self.state < 7 {
            bittree(rc, probs, 8, byte);
            self.state = self.state.saturating_sub(3);
        } else {
            let mut match_byte = u32::from(data[i - self.reps[0] as usize - 1]);
            let mut offset = 0x100u32;
            let mut symbol = byte | 0x100;
            loop {
                match_byte <<= 1;
                let match_bit = match_byte & offset;
                let idx = (offset + match_bit + (symbol >> 8)) as usize;
                let bit = (symbol >> 7) & 1;
                rc.bit(&mut probs[idx], bit);
                symbol <<= 1;
                offset &= !(match_byte ^ symbol);
                if symbol >= 1 << 16 {
                    break;
                }
            }
            self.state = if self.state <= 9 {
                self.state - 3
            } else {
                self.state - 6
            };
        }
    }

    fn matched(&mut self, rc: &mut Rc, dist: u32, len: usize, pos: u64) {
        let ps = (pos & ((1 << self.pb) - 1)) as usize;
        rc.bit(&mut self.is_match[self.state][ps], 1);
        rc.bit(&mut self.is_rep[self.state], 0);
        self.match_len.encode(rc, len, ps);
        let ds = (len - 2).min(3);
        let slot = if dist < 4 {
            dist
        } else {
            let n = dist.ilog2();
            2 * n + ((dist >> (n - 1)) & 1)
        };
        bittree(rc, &mut self.dist_slot[ds], 6, slot);
        if slot >= 4 {
            let footer = (slot >> 1) - 1;
            let base = (2 | (slot & 1)) << footer;
            let reduced = dist - base;
            if slot < 14 {
                bittree_rev(
                    rc,
                    &mut self.special,
                    (base - slot) as usize,
                    footer,
                    reduced,
                );
            } else {
                rc.direct(reduced >> 4, footer - 4);
                bittree_rev(rc, &mut self.align, 1, 4, reduced & 15);
            }
        }
        self.reps = [dist, self.reps[0], self.reps[1], self.reps[2]];
        self.state = if self.state < 7 { 7 } else { 10 };
    }

    fn rep(&mut self, rc: &mut Rc, r: usize, len: usize, pos: u64) {
        let ps = (pos & ((1 << self.pb) - 1)) as usize;
        let s = self.state;
        rc.bit(&mut self.is_match[s][ps], 1);
        rc.bit(&mut self.is_rep[s], 1);
        if r == 0 {
            rc.bit(&mut self.is_rep0[s], 0);
            if len == 1 {
                rc.bit(&mut self.is_rep0_long[s][ps], 0);
                self.state = if s < 7 { 9 } else { 11 };
                return;
            }
            rc.bit(&mut self.is_rep0_long[s][ps], 1);
        } else {
            rc.bit(&mut self.is_rep0[s], 1);
            if r == 1 {
                rc.bit(&mut self.is_rep1[s], 0);
            } else {
                rc.bit(&mut self.is_rep1[s], 1);
                rc.bit(&mut self.is_rep2[s], u32::from(r == 3));
            }
            let d = self.reps[r];
            for k in (1..=r).rev() {
                self.reps[k] = self.reps[k - 1];
            }
            self.reps[0] = d;
        }
        self.rep_len.encode(rc, len, ps);
        self.state = if s < 7 { 8 } else { 11 };
    }
}

fn common(data: &[u8], a: usize, b: usize, end: usize) -> usize {
    let mut n = 0;
    while b + n < end && n < 273 && data[a + n] == data[b + n] {
        n += 1;
    }
    n
}

/// One LZMA chunk of `data[start..end]`; `dict_start` is where the dictionary was last
/// reset. Returns the range coder's bytes.
fn lzma_chunk(
    m: &mut Lzma,
    data: &[u8],
    dict_start: usize,
    start: usize,
    end: usize,
    plan: &Plan,
) -> Vec<u8> {
    let mut rc = Rc::new();
    let mut i = start;
    while i < end {
        let pos = (i - dict_start) as u64;
        let avail = i - dict_start;
        if plan.matches && avail > 0 {
            // reps first
            let mut best_rep = (0usize, 0usize);
            for r in 0..4 {
                let d = m.reps[r] as usize;
                if d < avail.min(plan.window) {
                    let n = common(data, i - d - 1, i, end);
                    if n > best_rep.1 {
                        best_rep = (r, n);
                    }
                }
            }
            let mut best = (0u32, 0usize);
            let lo = i.saturating_sub(plan.window.min(avail)).max(dict_start);
            let mut tries = 0;
            let mut j = i;
            while j > lo && tries < 48 {
                j -= 1;
                tries += 1;
                if data[j] == data[i] {
                    let n = common(data, j, i, end);
                    if n > best.1 {
                        best = ((i - j - 1) as u32, n);
                    }
                }
            }
            // a far candidate now and then, so long distances show up
            if avail > 64 {
                let j = dict_start + (i * 7919) % avail.min(plan.window).max(1);
                let j = j.max(lo);
                if j < i {
                    let n = common(data, j, i, end);
                    if n > best.1 {
                        best = ((i - j - 1) as u32, n);
                    }
                }
            }
            if best_rep.1 >= 2 && best_rep.1 + 1 >= best.1 {
                m.rep(&mut rc, best_rep.0, best_rep.1, pos);
                i += best_rep.1;
                continue;
            }
            if best.1 >= 3 || (best.1 == 2 && best.0 < 128) {
                m.matched(&mut rc, best.0, best.1, pos);
                i += best.1;
                continue;
            }
            let d0 = m.reps[0] as usize;
            if d0 < avail && data[i - d0 - 1] == data[i] && i.is_multiple_of(3) {
                m.rep(&mut rc, 0, 1, pos);
                i += 1;
                continue;
            }
        }
        m.literal(&mut rc, data, i, pos);
        i += 1;
    }
    rc.finish()
}

/// The LZMA2 data of `data` cut as `plan` says, ending with the 0x00 marker.
#[must_use]
pub fn lzma2(data: &[u8], plan: &Plan) -> Vec<u8> {
    let mut out = Vec::new();
    let mut m = Lzma::new(plan.props);
    let mut dict_start = 0usize;
    let mut i = 0usize;
    let mut k = 0usize;
    while i < data.len() {
        let (kind, size) = plan.chunks[k.min(plan.chunks.len() - 1)];
        k += 1;
        match kind {
            ChunkKind::Stored { reset_dict } => {
                let n = size.clamp(1, 1 << 16).min(data.len() - i);
                if reset_dict {
                    dict_start = i;
                }
                out.push(if reset_dict { 1 } else { 2 });
                out.extend_from_slice(&((n - 1) as u16).to_be_bytes());
                out.extend_from_slice(&data[i..i + n]);
                i += n;
            }
            ChunkKind::Lzma { control } => {
                let n = size.clamp(1, 1 << 15).min(data.len() - i);
                if control >= 0xC0 {
                    let p = if k == 1 {
                        plan.props
                    } else {
                        plan.props2.unwrap_or(plan.props)
                    };
                    m = Lzma::new(p);
                } else if control >= 0xA0 {
                    let p = (m.lc, m.lp, m.pb);
                    m = Lzma::new(p);
                }
                if control >= 0xE0 {
                    dict_start = i;
                }
                let c = lzma_chunk(&mut m, data, dict_start, i, i + n, plan);
                let u = n - 1;
                out.push(control | ((u >> 16) as u8 & 0x1F));
                out.extend_from_slice(&(u as u16).to_be_bytes());
                out.extend_from_slice(&((c.len() - 1) as u16).to_be_bytes());
                if control >= 0xC0 {
                    out.push(((m.pb * 5 + m.lp) * 9 + m.lc) as u8);
                }
                out.extend_from_slice(&c);
                i += n;
            }
        }
    }
    out.push(0);
    out
}

/// The LZMA2 property byte of a dictionary size (the smallest that holds it).
#[must_use]
pub fn dict_prop(size: u32) -> u8 {
    for b in 0..40u8 {
        let d = (2 | (u32::from(b) & 1)) << (b / 2 + 11);
        if d >= size {
            return b;
        }
    }
    40
}

/// A filter of a Block: (ID, properties).
pub type FilterSpec = (u64, Vec<u8>);

/// How a Block Header is written.
#[derive(Debug, Clone, Default)]
pub struct HeaderSpec {
    pub comp_size: bool,
    pub uncomp_size: bool,
    pub padding: usize,
}

/// `vli` encoding.
#[must_use]
pub fn vli(mut v: u64) -> Vec<u8> {
    let mut o = Vec::new();
    while v >= 0x80 {
        o.push((v as u8) | 0x80);
        v >>= 7;
    }
    o.push(v as u8);
    o
}

/// The check bytes of `data` for check ID `check` (zeros for unsupported IDs).
#[must_use]
pub fn check_bytes(check: u8, data: &[u8]) -> Vec<u8> {
    match check {
        0 => Vec::new(),
        1 => crc32(data).to_le_bytes().to_vec(),
        4 => crc64(data).to_le_bytes().to_vec(),
        10 => sha256(data).to_vec(),
        _ => vec![
            0x5A;
            [0, 4, 4, 4, 8, 8, 8, 16, 16, 16, 32, 32, 32, 64, 64, 64][usize::from(check & 15)]
        ],
    }
}

/// A whole Block: header, `payload` (the filtered, compressed data), padding and the check
/// of `raw` (the data it decodes to). Returns (bytes, Unpadded Size, Uncompressed Size).
#[must_use]
pub fn block(
    filters: &[FilterSpec],
    hs: &HeaderSpec,
    check: u8,
    raw: &[u8],
    payload: &[u8],
) -> (Vec<u8>, u64, u64) {
    let mut h = vec![0u8, (filters.len() as u8).wrapping_sub(1) & 3];
    if hs.comp_size {
        h[1] |= 0x40;
        h.extend(vli(payload.len() as u64));
    }
    if hs.uncomp_size {
        h[1] |= 0x80;
        h.extend(vli(raw.len() as u64));
    }
    for (id, p) in filters {
        h.extend(vli(*id));
        h.extend(vli(p.len() as u64));
        h.extend_from_slice(p);
    }
    h.extend(std::iter::repeat_n(0u8, hs.padding));
    while (h.len() + 4) % 4 != 0 {
        h.push(0);
    }
    h[0] = ((h.len() + 4) / 4 - 1) as u8;
    let c = crc32(&h);
    h.extend_from_slice(&c.to_le_bytes());
    let hlen = h.len();
    h.extend_from_slice(payload);
    while (h.len() - hlen) % 4 != 0 {
        h.push(0);
    }
    let cb = check_bytes(check, raw);
    h.extend_from_slice(&cb);
    let unpadded = (hlen + payload.len() + cb.len()) as u64;
    (h, unpadded, raw.len() as u64)
}

/// The Index of blocks with these (Unpadded Size, Uncompressed Size).
#[must_use]
pub fn index(records: &[(u64, u64)]) -> Vec<u8> {
    let mut x = vec![0u8];
    x.extend(vli(records.len() as u64));
    for &(u, c) in records {
        x.extend(vli(u));
        x.extend(vli(c));
    }
    while x.len() % 4 != 0 {
        x.push(0);
    }
    let c = crc32(&x);
    x.extend_from_slice(&c.to_le_bytes());
    x
}

/// The Stream Header for check `check`.
#[must_use]
pub fn stream_header(check: u8) -> Vec<u8> {
    let mut s = vec![0xFD, 0x37, 0x7A, 0x58, 0x5A, 0x00, 0, check];
    let c = crc32(&[0, check]);
    s.extend_from_slice(&c.to_le_bytes());
    s
}

/// The Stream Footer after an Index of `index_len` bytes.
#[must_use]
pub fn stream_footer(check: u8, index_len: usize) -> Vec<u8> {
    let mut f = ((index_len / 4 - 1) as u32).to_le_bytes().to_vec();
    f.extend_from_slice(&[0, check]);
    let c = crc32(&f);
    let mut s = c.to_le_bytes().to_vec();
    s.extend(f);
    s.extend_from_slice(b"YZ");
    s
}

/// A whole Stream of these Blocks.
#[must_use]
pub fn stream(check: u8, blocks: &[(Vec<u8>, u64, u64)]) -> Vec<u8> {
    let mut s = stream_header(check);
    let mut rec = Vec::new();
    for (b, u, c) in blocks {
        s.extend_from_slice(b);
        rec.push((*u, *c));
    }
    let x = index(&rec);
    s.extend_from_slice(&x);
    s.extend(stream_footer(check, x.len()));
    s
}

/// `data` through the Delta encoder (delta_encoder.c `copy_and_encode`).
#[must_use]
pub fn delta_encode(dist: usize, data: &[u8]) -> Vec<u8> {
    let mut hist = [0u8; 256];
    let mut pos = 0u8;
    data.iter()
        .map(|&b| {
            let tmp = hist[(dist + usize::from(pos)) & 0xFF];
            hist[usize::from(pos)] = b;
            pos = pos.wrapping_sub(1);
            b.wrapping_sub(tmp)
        })
        .collect()
}

/// `data` through a BCJ encoder (filter ID `id`) starting at `start`, in one call over the
/// whole buffer (the tail it cannot filter stays as is, as at the end of liblzma's stream).
#[must_use]
pub fn bcj_encode(id: u64, start: u32, data: &[u8]) -> Vec<u8> {
    let mut b = data.to_vec();
    let n = b.len();
    let at = |i: usize| start.wrapping_add(i as u32);
    match id {
        4 => {
            const M2B: [u32; 5] = [0, 1, 2, 2, 3];
            let ms = |x: u8| x == 0 || x == 0xFF;
            if n >= 5 {
                let (mut pm, mut pp) = (0u32, 0u32.wrapping_sub(5));
                if start.wrapping_sub(pp) > 5 {
                    pp = start.wrapping_sub(5);
                }
                let mut i = 0;
                while i <= n - 5 {
                    if b[i] != 0xE8 && b[i] != 0xE9 {
                        i += 1;
                        continue;
                    }
                    let off = at(i).wrapping_sub(pp);
                    pp = at(i);
                    if off > 5 {
                        pm = 0;
                    } else {
                        for _ in 0..off {
                            pm &= 0x77;
                            pm <<= 1;
                        }
                    }
                    let x = b[i + 4];
                    if ms(x) && (pm >> 1) <= 4 && (pm >> 1) != 3 {
                        let mut src = u32::from_le_bytes([b[i + 1], b[i + 2], b[i + 3], x]);
                        let mut dest;
                        loop {
                            dest = src.wrapping_add(at(i).wrapping_add(5));
                            if pm == 0 {
                                break;
                            }
                            let k = M2B[(pm >> 1) as usize];
                            if !ms((dest >> (24 - k * 8)) as u8) {
                                break;
                            }
                            src = dest ^ ((1u32 << (32 - k * 8)) - 1);
                        }
                        b[i + 4] = !(((dest >> 24) & 1).wrapping_sub(1)) as u8;
                        b[i + 1..i + 4].copy_from_slice(&dest.to_le_bytes()[..3]);
                        i += 5;
                        pm = 0;
                    } else {
                        i += 1;
                        pm |= 1;
                        if ms(x) {
                            pm |= 0x10;
                        }
                    }
                }
            }
        }
        5 => {
            for i in (0..n & !3).step_by(4) {
                if (b[i] >> 2) == 0x12 && (b[i + 3] & 3) == 1 {
                    let src = ((u32::from(b[i]) & 3) << 24)
                        | (u32::from(b[i + 1]) << 16)
                        | (u32::from(b[i + 2]) << 8)
                        | (u32::from(b[i + 3]) & !3);
                    let dest = at(i).wrapping_add(src);
                    b[i] = 0x48 | ((dest >> 24) & 3) as u8;
                    b[i + 1] = (dest >> 16) as u8;
                    b[i + 2] = (dest >> 8) as u8;
                    b[i + 3] = (b[i + 3] & 3) | dest as u8;
                }
            }
        }
        6 => {
            const T: [u32; 32] = [
                0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 6, 6, 0, 0, 7, 7, 4, 4, 0, 0,
                4, 4, 0, 0,
            ];
            for i in (0..n & !15).step_by(16) {
                let mask = T[usize::from(b[i] & 0x1F)];
                for slot in 0..3u32 {
                    if (mask >> slot) & 1 == 0 {
                        continue;
                    }
                    let bit_pos = 5 + 41 * slot;
                    let bp = (bit_pos >> 3) as usize;
                    let br = bit_pos & 7;
                    let mut ins = 0u64;
                    for j in 0..6 {
                        ins |= u64::from(b[i + j + bp]) << (8 * j);
                    }
                    let mut nrm = ins >> br;
                    if ((nrm >> 37) & 0xF) == 5 && (nrm >> 9).trailing_zeros() >= 3 {
                        let mut src = ((nrm >> 13) & 0xF_FFFF) as u32;
                        src |= (((nrm >> 36) & 1) as u32) << 20;
                        src <<= 4;
                        let dest = at(i).wrapping_add(src) >> 4;
                        nrm &= !(0x8F_FFFFu64 << 13);
                        nrm |= u64::from(dest & 0xF_FFFF) << 13;
                        nrm |= u64::from(dest & 0x10_0000) << 16;
                        ins &= (1u64 << br) - 1;
                        ins |= nrm << br;
                        for j in 0..6 {
                            b[i + j + bp] = (ins >> (8 * j)) as u8;
                        }
                    }
                }
            }
        }
        7 => {
            for i in (0..n & !3).step_by(4) {
                if b[i + 3] == 0xEB {
                    let src = u32::from_le_bytes([b[i], b[i + 1], b[i + 2], 0]) << 2;
                    let dest = at(i).wrapping_add(8).wrapping_add(src) >> 2;
                    b[i..i + 3].copy_from_slice(&dest.to_le_bytes()[..3]);
                }
            }
        }
        8 => {
            let mut i = 0;
            while n >= 4 && i <= n - 4 {
                if (b[i + 1] & 0xF8) == 0xF0 && (b[i + 3] & 0xF8) == 0xF8 {
                    let src = (((u32::from(b[i + 1]) & 7) << 19)
                        | (u32::from(b[i]) << 11)
                        | ((u32::from(b[i + 3]) & 7) << 8)
                        | u32::from(b[i + 2]))
                        << 1;
                    let dest = at(i).wrapping_add(4).wrapping_add(src) >> 1;
                    b[i + 1] = 0xF0 | ((dest >> 19) & 7) as u8;
                    b[i] = (dest >> 11) as u8;
                    b[i + 3] = 0xF8 | ((dest >> 8) & 7) as u8;
                    b[i + 2] = dest as u8;
                    i += 2;
                }
                i += 2;
            }
        }
        9 => {
            for i in (0..n & !3).step_by(4) {
                if (b[i] == 0x40 && (b[i + 1] & 0xC0) == 0)
                    || (b[i] == 0x7F && (b[i + 1] & 0xC0) == 0xC0)
                {
                    let src = u32::from_be_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]) << 2;
                    let mut dest = at(i).wrapping_add(src) >> 2;
                    dest = ((0u32.wrapping_sub((dest >> 22) & 1) << 22) & 0x3FFF_FFFF)
                        | (dest & 0x3F_FFFF)
                        | 0x4000_0000;
                    b[i..i + 4].copy_from_slice(&dest.to_be_bytes());
                }
            }
        }
        0x0A => {
            for i in (0..n & !3).step_by(4) {
                let mut pc = at(i);
                let mut ins = u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]]);
                if (ins >> 26) == 0x25 {
                    let src = ins;
                    pc >>= 2;
                    ins = 0x9400_0000 | (src.wrapping_add(pc) & 0x03FF_FFFF);
                    b[i..i + 4].copy_from_slice(&ins.to_le_bytes());
                } else if (ins & 0x9F00_0000) == 0x9000_0000 {
                    let src = ((ins >> 29) & 3) | ((ins >> 3) & 0x001F_FFFC);
                    if (src.wrapping_add(0x0002_0000) & 0x001C_0000) == 0 {
                        ins &= 0x9000_001F;
                        pc >>= 12;
                        let dest = src.wrapping_add(pc);
                        ins |= (dest & 3) << 29;
                        ins |= (dest & 0x0003_FFFC) << 3;
                        ins |= 0u32.wrapping_sub(dest & 0x0002_0000) & 0x00E0_0000;
                        b[i..i + 4].copy_from_slice(&ins.to_le_bytes());
                    }
                }
            }
        }
        0x0B => {
            let mut i = 0;
            while n >= 8 && i <= n - 8 {
                let mut inst = u32::from(b[i]);
                if inst == 0xEF {
                    let b1 = u32::from(b[i + 1]);
                    if b1 & 0x0D != 0 {
                        i += 2;
                        continue;
                    }
                    let (b2, b3) = (u32::from(b[i + 2]), u32::from(b[i + 3]));
                    let mut addr = ((b1 & 0xF0) << 8)
                        | ((b2 & 0x0F) << 16)
                        | ((b2 & 0x10) << 7)
                        | ((b2 & 0xE0) >> 4)
                        | ((b3 & 0x7F) << 4)
                        | ((b3 & 0x80) << 13);
                    addr = addr.wrapping_add(at(i));
                    b[i + 1] = ((b1 & 0x0F) | ((addr >> 13) & 0xF0)) as u8;
                    b[i + 2] = (addr >> 9) as u8;
                    b[i + 3] = (addr >> 1) as u8;
                    i += 4;
                } else if inst & 0x7F == 0x17 {
                    inst |= u32::from(b[i + 1]) << 8
                        | u32::from(b[i + 2]) << 16
                        | u32::from(b[i + 3]) << 24;
                    if inst & 0xE80 != 0 {
                        let inst2 = u32::from_le_bytes([b[i + 4], b[i + 5], b[i + 6], b[i + 7]]);
                        if ((inst << 8) ^ inst2.wrapping_sub(3)) & 0xF8003 != 0 {
                            i += 6;
                            continue;
                        }
                        let mut addr = inst & 0xFFFF_F000;
                        addr =
                            addr.wrapping_add((inst2 >> 20).wrapping_sub((inst2 >> 19) & 0x1000));
                        addr = addr.wrapping_add(at(i));
                        let ni = 0x17 | (2 << 7) | (inst2 << 12);
                        b[i..i + 4].copy_from_slice(&ni.to_le_bytes());
                        b[i + 4..i + 8].copy_from_slice(&addr.to_be_bytes());
                    } else {
                        let rs1 = inst >> 27;
                        if (inst.wrapping_sub(0x3117) << 18) >= (rs1 & 0x1D) {
                            i += 4;
                            continue;
                        }
                        let fa = u32::from_le_bytes([b[i + 4], b[i + 5], b[i + 6], b[i + 7]]);
                        let fi2 = (inst >> 12) | (fa << 20);
                        let ni = 0x17 | (rs1 << 7) | (fa & 0xFFFF_F000);
                        b[i..i + 4].copy_from_slice(&ni.to_le_bytes());
                        b[i + 4..i + 8].copy_from_slice(&fi2.to_le_bytes());
                    }
                    i += 8;
                } else {
                    i += 2;
                }
            }
        }
        _ => {}
    }
    b
}

/// A one-Block stream of `raw` through `filters` (all but the last, in order, then LZMA2
/// as `plan` cuts it), with this check and header form.
#[must_use]
pub fn xz(raw: &[u8], pre: &[FilterSpec], plan: &Plan, check: u8, hs: &HeaderSpec) -> Vec<u8> {
    let mut d = raw.to_vec();
    for (id, p) in pre {
        d = if *id == 3 {
            delta_encode(usize::from(p[0]) + 1, &d)
        } else {
            let start = if p.len() == 4 {
                u32::from_le_bytes([p[0], p[1], p[2], p[3]])
            } else {
                0
            };
            bcj_encode(*id, start, &d)
        };
    }
    let payload = lzma2(&d, plan);
    let mut filters = pre.to_vec();
    filters.push((0x21, vec![dict_prop(plan.window as u32)]));
    let b = block(&filters, hs, check, raw, &payload);
    stream(check, &[b])
}
