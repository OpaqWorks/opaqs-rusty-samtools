//! The fast decoder against the plain one: what the fast one gives is what the plain one
//! gives, and what it does not decode is refused by the plain one.
use super::fast::{AHEAD, Inflater, WINDOW};
use super::{Code, decompress_plain, fixed_codes, window};
use std::io::Write as _;

#[test]
fn fixed_codes_are_complete() {
    let (lit, off) = fixed_codes();
    assert!(matches!(lit, Code::Canonical { .. }));
    assert!(matches!(off, Code::Canonical { .. }));
}

/// How many cases of `n` to run: fewer without optimisation, where the plain decoder is slow.
fn cases(n: usize) -> usize {
    if cfg!(debug_assertions) { n / 8 } else { n }
}

/// xorshift64*.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    /// A number below `n`.
    fn to(&mut self, n: usize) -> usize {
        ((self.next() >> 20) % n.max(1) as u64) as usize
    }
    fn one_in(&mut self, n: usize) -> bool {
        self.to(n) == 0
    }
}

struct Check {
    fast: Inflater,
    block: Box<[u8; WINDOW]>,
    /// Streams that were decoded, and refused.
    n: [usize; 2],
}

impl Check {
    fn new() -> Self {
        Self {
            fast: Inflater::new(),
            block: window(),
            n: [0; 2],
        }
    }

    /// `src` with the room of a BGZF block and with a room of `cap`.
    fn stream(&mut self, src: &[u8], cap: usize) {
        for room in [0x10000, cap] {
            // what is in the buffers before must not matter
            let fill = src.len() as u8 ^ 0x5a;
            let mut want = vec![fill; room];
            let want = decompress_plain(src, &mut want).map(|r| (r, want));
            let mut out = vec![!fill; room];
            let got = self.fast.slice(src, &mut out).map(|r| (r, out));
            Self::same(&want, got);
            self.n[usize::from(want.is_err())] += 1;
            if room == 0x10000 {
                self.block.fill(!fill);
                let got = self.fast.block(src, &mut self.block);
                Self::same(&want, got.map(|r| (r, self.block.to_vec())));
                // and with anything behind the input
                let mut ahead = vec![fill; AHEAD];
                if src.len() <= 0x10000 {
                    ahead[..src.len()].copy_from_slice(src);
                    self.block.fill(!fill);
                    let ahead = ahead.first_chunk().expect("the length");
                    let got = self.fast.block_ahead(ahead, src.len(), &mut self.block);
                    Self::same(&want, got.map(|r| (r, self.block.to_vec())));
                }
            }
        }
    }

    fn same(want: &Result<((usize, usize), Vec<u8>), i32>, got: Option<((usize, usize), Vec<u8>)>) {
        match (want, got) {
            (Ok((r, w)), Some((s, g))) => {
                assert_eq!(*r, s);
                assert!(w[..r.0] == g[..r.0], "other bytes");
            }
            (Err(_), None) => {}
            (w, g) => panic!(
                "plain {:?}, fast {:?}",
                w.as_ref().map(|x| x.0),
                g.map(|x| x.0)
            ),
        }
    }

    /// `src` as it is, and damaged and cut in many ways.
    fn damaged(&mut self, rng: &mut Rng, src: &[u8], len: usize, times: usize) {
        self.stream(src, len);
        self.stream(src, len + rng.to(400));
        if len > 0 {
            self.stream(src, rng.to(len));
            self.stream(src, len - 1);
        }
        for _ in 0..times {
            let mut s = src.to_vec();
            for _ in 0..=rng.to(3) {
                match rng.to(4) {
                    0 => s.truncate(rng.to(s.len() + 1)),
                    1 => s.extend((0..rng.to(20)).map(|_| rng.next() as u8)),
                    _ if s.is_empty() => {}
                    // near the start, where the headers are, or anywhere
                    2 => {
                        let i = rng.to(s.len().min(100));
                        s[i] ^= 1 << rng.to(8);
                    }
                    _ => {
                        let i = rng.to(s.len());
                        s[i] = rng.next() as u8;
                    }
                }
            }
            let cap = if rng.one_in(3) { rng.to(70_000) } else { len };
            self.stream(&s, cap);
        }
    }
}

/// Bytes with runs, repeats near and far, and stretches of few or many different values.
fn payload(rng: &mut Rng, n: usize) -> Vec<u8> {
    let mut v: Vec<u8> = Vec::with_capacity(n + 300);
    let mut values = 1 + rng.to(256);
    while v.len() < n {
        match rng.to(6) {
            0 => {
                let c = rng.next() as u8;
                let l = v.len() + 1 + rng.to(280);
                v.resize(l, c);
            }
            1 | 2 if !v.is_empty() => {
                let far = if rng.one_in(2) { 40 } else { v.len() };
                let dist = 1 + rng.to(far.min(v.len()));
                let most = if rng.one_in(4) { 600 } else { 30 };
                for _ in 0..3 + rng.to(most) {
                    v.push(v[v.len() - dist]);
                }
            }
            3 if rng.one_in(4) => values = 1 + rng.to(256),
            _ => {
                for _ in 0..rng.to(60) {
                    v.push((rng.to(values) * 7) as u8);
                }
            }
        }
    }
    v.truncate(n);
    v
}

#[test]
fn compressed_data_and_its_damaged_forms() {
    let mut rng = Rng(0x2027_4100);
    let mut c = Check::new();
    let mut sizes = vec![0, 1, 2, 3, 65_279, 65_280, 65_535, 65_536, 65_537, 70_000];
    sizes.extend((0..cases(60)).map(|k| rng.to(if k % 3 == 0 { 66_000 } else { 3000 })));
    for n in sizes {
        let data = payload(&mut rng, n);
        for level in [0, 1, 5 + rng.to(4) as i32, 12] {
            let z = crate::deflate::deflate_compress(level, &data, n + 2000).expect("room");
            let times = if n > 10_000 { 4 } else { 25 };
            c.damaged(&mut rng, &z, n, times);
        }
        // zlib's blocks: other lengths, fixed codes, sync points
        let level = flate2::Compression::new(1 + rng.to(9) as u32);
        let mut e = flate2::write::DeflateEncoder::new(Vec::new(), level);
        for part in data.chunks(1 + rng.to(n + 1)).take(50) {
            e.write_all(part).expect("deflate");
            if rng.one_in(2) {
                e.flush().expect("deflate");
            }
        }
        let z = e.finish().expect("deflate");
        c.damaged(&mut rng, &z, n, 6);
    }
    assert!(c.n.iter().all(|&n| n > cases(1000)), "{:?}", c.n);
}

/// A deflate stream written bit by bit.
#[derive(Default)]
struct Writer {
    out: Vec<u8>,
    buf: u64,
    n: u32,
}
impl Writer {
    fn bits(&mut self, v: usize, n: u32) {
        self.buf |= (v as u64) << self.n;
        self.n += n;
        while self.n >= 8 {
            self.out.push(self.buf as u8);
            self.buf >>= 8;
            self.n -= 8;
        }
    }
    fn finish(mut self) -> Vec<u8> {
        if self.n > 0 {
            self.out.push(self.buf as u8);
        }
        self.out
    }
}

/// A complete code for `used` of `total` symbols with codewords of up to `max` bits, and
/// some very long ones: a leaf of the tree is split until there are enough.
fn random_code(rng: &mut Rng, total: usize, used: usize, max: u8) -> Vec<u8> {
    let mut lens = vec![0u8; total];
    if used == 0 {
        return lens;
    }
    let mut leaves = vec![u8::from(used == 1)];
    let deep = rng.one_in(2);
    while leaves.len() < used {
        let i = if deep && !rng.one_in(3) {
            leaves.len() - 1
        } else {
            rng.to(leaves.len())
        };
        if leaves[i] < max {
            leaves[i] += 1;
            leaves.push(leaves[i]);
        } else {
            let (k, _) = leaves.iter().enumerate().min_by_key(|x| x.1).expect("leaf");
            leaves[k] += 1;
            leaves.push(leaves[k]);
        }
    }
    for l in leaves {
        loop {
            let s = rng.to(total);
            if lens[s] == 0 {
                lens[s] = l;
                break;
            }
        }
    }
    lens
}

/// The bit-reversed canonical codewords of `lens`.
fn codewords(lens: &[u8]) -> Vec<usize> {
    let mut next = [0usize; 17];
    for l in 1..16usize {
        let n = lens.iter().filter(|&&x| usize::from(x) == l).count();
        next[l + 1] = (next[l] + n) << 1;
    }
    let mut v = vec![0; lens.len()];
    for (s, &l) in lens.iter().enumerate().filter(|x| *x.1 != 0) {
        let c = next[usize::from(l)];
        next[usize::from(l)] += 1;
        v[s] = (0..l).fold(0, |a, k| (a << 1) | ((c >> k) & 1));
    }
    v
}

/// A block of random symbols of random codes, all that a header can say: symbols 286, 287,
/// offset symbols 30 and 31, codes of one symbol or none, codewords of 15 bits.
fn random_block(rng: &mut Rng, w: &mut Writer, last: bool, symbols: usize, n: &mut usize) {
    let nlit = 257 + rng.to(32);
    let noff = 1 + rng.to(32);
    let few = rng.one_in(3);
    let used = 1 + rng.to(if few { 12 } else { nlit });
    let mut lit = random_code(rng, nlit, used, 15);
    if lit[256] == 0 {
        // the end of the block takes the place of a used symbol
        let s = lit.iter().position(|&l| l != 0).expect("used");
        lit.swap(s, 256);
    }
    let used = rng.to(noff + 1);
    let off = random_code(rng, noff, used, 15);
    let (lc, oc) = (codewords(&lit), codewords(&off));
    w.bits(usize::from(last), 1);
    w.bits(2, 2);
    w.bits(nlit - 257, 5);
    w.bits(noff - 1, 5);
    w.bits(15, 4);
    // a precode with every symbol: 13 of 4 bits, 6 of 5
    let mut pre = vec![4u8; 19];
    for i in 0..6 {
        pre[(i * 3 + rng.to(3)) % 19] = 5;
    }
    let pc = codewords(&pre);
    for i in super::PRECODE_ORDER {
        w.bits(usize::from(pre[i]), 3);
    }
    let all: Vec<u8> = lit.iter().chain(&off).copied().collect();
    let mut i = 0;
    while i < all.len() {
        let run = all[i..].iter().take_while(|&&l| l == all[i]).count();
        let mut put = |s: usize, extra: usize, n: u32| {
            w.bits(pc[s], u32::from(pre[s]));
            w.bits(extra, n);
        };
        if all[i] == 0 && run >= 11 && !rng.one_in(4) {
            let r = run.min(138);
            put(18, r - 11, 7);
            i += r;
        } else if all[i] == 0 && run >= 3 && !rng.one_in(4) {
            let r = run.min(10);
            put(17, r - 3, 3);
            i += r;
        } else if i > 0 && all[i] == all[i - 1] && run >= 3 && !rng.one_in(4) {
            let r = run.min(6);
            put(16, r - 3, 2);
            i += r;
        } else {
            put(usize::from(all[i]), 0, 0);
            i += 1;
        }
    }
    let usable: Vec<usize> = (0..nlit).filter(|&s| lit[s] != 0 && s != 256).collect();
    let dists: Vec<usize> = (0..noff).filter(|&s| off[s] != 0).collect();
    let end = lit[256];
    for _ in 0..symbols {
        if usable.is_empty() {
            break;
        }
        let s = usable[rng.to(usable.len())];
        if s < 256 {
            w.bits(lc[s], u32::from(lit[s]));
            *n += 1;
            continue;
        }
        // an offset that reaches back into the output, by a symbol there is
        let (k, extra) = if dists.is_empty() {
            (0, 0)
        } else {
            let k = dists[rng.to(dists.len())];
            let x = rng.to(1 << super::OFF_EXTRA[k]);
            (k, if rng.one_in(3) { 0 } else { x })
        };
        if usize::from(super::OFF_BASE[k]) + extra > *n && !rng.one_in(2000) {
            continue;
        }
        let len = rng.to(1 << super::LEN_EXTRA[s - 257]);
        w.bits(lc[s], u32::from(lit[s]));
        w.bits(len, u32::from(super::LEN_EXTRA[s - 257]));
        *n += usize::from(super::LEN_BASE[s - 257]) + len;
        // an empty code reads one bit
        w.bits(oc[k], u32::from(off[k].max(1)));
        w.bits(extra, u32::from(super::OFF_EXTRA[k]));
    }
    w.bits(lc[256], u32::from(end));
}

#[test]
fn random_codes_of_every_shape() {
    let mut rng = Rng(0x2027_4101);
    let mut c = Check::new();
    for k in 0..cases(700) {
        let mut w = Writer::default();
        let mut n = 0;
        let blocks = 1 + rng.to(4);
        let symbols = [40, 600, 4000][k % 3];
        for b in 0..blocks {
            // a stored block now and then, to have something to go back to
            if n == 0 || rng.one_in(5) {
                let len = 1 + rng.to(1500);
                let data = payload(&mut rng, len);
                w.bits(0, 3);
                w.bits(0, (8 - w.n) % 8);
                w.bits(data.len(), 16);
                w.bits(!data.len() & 0xffff, 16);
                for &x in &data {
                    w.bits(usize::from(x), 8);
                }
                n += data.len();
            }
            let count = rng.to(symbols);
            random_block(&mut rng, &mut w, b + 1 == blocks, count, &mut n);
        }
        let mut z = w.finish();
        if rng.one_in(2) {
            z.extend_from_slice(&[0xff; 8]);
        }
        c.damaged(&mut rng, &z, n, 6);
    }
    assert!(c.n.iter().all(|&n| n > cases(1000)), "{:?}", c.n);
}

/// Headers with codes that are no codes, and lone and empty ones: random codeword lengths.
#[test]
fn random_headers() {
    let mut rng = Rng(0x2027_4102);
    let mut c = Check::new();
    for _ in 0..4000 {
        let mut w = Writer::default();
        w.bits(1, 1);
        w.bits(2, 2);
        w.bits(rng.to(3), 5);
        w.bits(rng.to(3), 5);
        w.bits(15, 4);
        // a precode of two symbols, one a run of zeros
        let one = rng.to(4);
        for i in super::PRECODE_ORDER {
            w.bits(usize::from(i == 18 || i == one), 3);
        }
        for _ in 0..200 {
            let b = rng.next() as usize & 0xff;
            w.bits(b, 8);
        }
        c.stream(&w.finish(), 1000);
    }
    for _ in 0..4000 {
        let z: Vec<u8> = (0..rng.to(300)).map(|_| rng.next() as u8).collect();
        c.stream(&z, 5000);
    }
}

/// A block of the fixed codes, written symbol by symbol.
struct Fixed {
    w: Writer,
    lens: [u8; 288],
    lit: Vec<usize>,
    off: Vec<usize>,
}

impl Fixed {
    fn new() -> Self {
        let mut lens = [8u8; 288];
        lens[144..256].fill(9);
        lens[256..280].fill(7);
        let mut w = Writer::default();
        w.bits(0b011, 3);
        Self {
            w,
            lens,
            lit: codewords(&lens),
            off: codewords(&[5; 32]),
        }
    }
    fn symbol(&mut self, s: usize) {
        self.w.bits(self.lit[s], u32::from(self.lens[s]));
    }
    fn literals(&mut self, n: usize) {
        for k in 0..n {
            self.symbol((k * 37 + 11) % 256);
        }
    }
    fn copy(&mut self, dist: usize, len: usize) {
        let l = super::LEN_BASE.iter().rposition(|&b| usize::from(b) <= len);
        let l = l.expect("3 or more").min(28);
        self.symbol(257 + l);
        let extra = len - usize::from(super::LEN_BASE[l]);
        self.w.bits(extra, u32::from(super::LEN_EXTRA[l]));
        let mut bases = super::OFF_BASE[..30].iter();
        let o = bases.rposition(|&b| usize::from(b) <= dist);
        let o = o.expect("1 or more");
        self.w.bits(self.off[o], 5);
        let extra = dist - usize::from(super::OFF_BASE[o]);
        self.w.bits(extra, u32::from(super::OFF_EXTRA[o]));
    }
    fn end(mut self) -> Vec<u8> {
        self.symbol(256);
        self.w.finish()
    }
}

/// A match of `len` bytes from `dist` back in a block of the fixed codes, `dist` literals
/// before it and `after` behind it.
fn one_match(dist: usize, len: usize, after: usize) -> Vec<u8> {
    let mut f = Fixed::new();
    f.literals(dist);
    f.copy(dist, len);
    f.literals(after);
    f.end()
}

/// A match in the last bytes of a full block, with other output behind it: nothing that is put
/// down hastily may come out at the start of the block (found by an independent reviewer,
/// 2026-12-23: a match of 257 bytes at 65256 did).
#[test]
fn a_late_match_leaves_the_start_of_a_block_alone() {
    let mut c = Check::new();
    let mut n = 0;
    for at in 65_190..65_536usize {
        for len in [3, 32, 33, 224, 225, 256, 257, 258] {
            for dist in [1, 7, 8, 200] {
                // every place where a turn of the fast loop can end, and a few others
                let near = (65_190..=65_280).contains(&at) && len > 224;
                if at + len > 65_536 || !(near && dist > 7 || at % 41 == 0) {
                    continue;
                }
                let mut f = Fixed::new();
                f.literals(300);
                let mut done = 300;
                while at - done >= 258 {
                    f.copy(300, 258);
                    done += 258;
                }
                f.literals(at - done);
                f.copy(dist, len);
                f.literals(65_536 - at - len);
                c.stream(&f.end(), 65_536);
                n += 1;
            }
        }
    }
    assert!(c.n == [2 * n, 0] && n > 700, "{n}: {:?}", c.n);
}

/// Matches of every length from every near offset: with much behind them, at the end of a
/// block's room and at the end of a slice.
#[test]
fn matches_of_every_length_and_near_offset() {
    let mut c = Check::new();
    for dist in 1..=40usize {
        for len in 3..=258 {
            c.stream(&one_match(dist, len, 400), dist + len + 400);
        }
        for len in (3..=70).chain([100, 128, 255, 256, 257, 258]) {
            let mut data: Vec<u8> = (0..dist).map(|k| (k * 37 + 11) as u8).collect();
            for _ in 0..len {
                data.push(data[data.len() - dist]);
            }
            let z = crate::deflate::deflate_compress(12, &data, 2000).expect("room");
            c.stream(&z, data.len());
            // and with 64 KiB less a few bytes before it
            if cfg!(debug_assertions) && (dist + len) % 16 != 0 {
                continue;
            }
            let mut long = vec![0u8; 0x10000 - data.len() - (len + dist) % 5];
            long.extend_from_slice(&data);
            let z = crate::deflate::deflate_compress(1, &long, 70_000).expect("room");
            c.stream(&z, long.len());
        }
    }
    assert_eq!(c.n[1], 0);
}
