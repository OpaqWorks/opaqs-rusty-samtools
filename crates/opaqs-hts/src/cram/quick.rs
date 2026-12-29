//! The usual cases of the record decoder, worked out once per slice.
//!
//! In files as samtools and most other writers make them, a data series is an EXTERNAL block
//! of its own or a HUFFMAN code of one symbol, a tag is a fixed number of bytes or a text up
//! to a stop byte. [`Quick`] and [`Tag`] hold the block of each such codec, so that a value is
//! one look into it. Everything else, and every value that cannot be read in full, is left to
//! [`Codec::decode`]: nothing has been consumed then, and it says what C says.

use super::codecs::{Codec, SliceBlocks, Ty};
use super::io::{Block, TOK3};
use crate::codecs::utils::find_byte;
use std::hash::{BuildHasherDefault, Hasher};

/// How the values of a data series are read.
#[derive(Clone, Copy, Debug)]
pub(super) enum Quick {
    /// By [`Codec::decode`].
    General,
    /// ITF-8 numbers of this block.
    Int(usize),
    /// Bytes of this block.
    Bytes(usize),
    /// Texts of this block up to a stop byte (0 when the block is a name tokeniser's).
    Text(usize, u8),
    /// Always this number.
    Const(i32),
}

impl Quick {
    pub(super) fn of(c: Option<&Codec>, sb: &SliceBlocks) -> Self {
        match c {
            Some(Codec::External { id, ty }) => match (sb.by_id(*id), ty) {
                (Some(bi), Ty::Int) => Quick::Int(bi),
                (Some(bi), Ty::Byte | Ty::ByteArray) => Quick::Bytes(bi),
                _ => Quick::General,
            },
            Some(Codec::ByteArrayStop {
                stop,
                id,
                block: true,
            }) => match sb.by_id(*id) {
                Some(bi) => Quick::Text(bi, *stop),
                None => Quick::General,
            },
            Some(Codec::Huffman { codes, ty: Ty::Int }) if codes.len() == 1 => match codes[0] {
                h if h.len == 0 => Quick::Const(h.symbol as i32),
                _ => Quick::General,
            },
            _ => Quick::General,
        }
    }

    /// The next number.
    #[inline]
    pub(super) fn int(self, sb: &mut SliceBlocks) -> Option<i32> {
        match self {
            Quick::Int(bi) => take_int(&mut sb.blocks[bi]),
            Quick::Const(v) => Some(v),
            _ => None,
        }
    }

    /// The next byte.
    #[inline]
    pub(super) fn byte(self, sb: &mut SliceBlocks) -> Option<u8> {
        let Quick::Bytes(bi) = self else {
            return None;
        };
        let b = &mut sb.blocks[bi];
        if b.idx >= end_of(b) {
            return None;
        }
        let v = *b.data.get(b.idx)?;
        b.idx += 1;
        Some(v)
    }

    /// The place of the next text: its block, its start and its length.
    #[inline]
    pub(super) fn text(self, sb: &mut SliceBlocks) -> Option<(usize, usize, usize)> {
        let Quick::Text(bi, stop) = self else {
            return None;
        };
        let (from, n) = take_text(&mut sb.blocks[bi], stop)?;
        Some((bi, from, n))
    }

    /// The place of the next `n` bytes: their block and their start.
    #[inline]
    pub(super) fn bytes(self, n: usize, sb: &mut SliceBlocks) -> Option<(usize, usize)> {
        let Quick::Bytes(bi) = self else {
            return None;
        };
        let b = &mut sb.blocks[bi];
        let from = b.idx;
        if from + n > end_of(b).min(b.data.len()) {
            return None;
        }
        b.idx = from + n;
        Some((bi, from))
    }
}

/// `b->data + b->uncomp_size`, the end C goes by.
#[inline]
fn end_of(b: &Block) -> usize {
    b.uncomp_size.max(0) as usize
}

/// The ITF-8 number at the block's cursor, `None` near the end of the block for one of more
/// than one byte.
#[inline]
fn take_int(b: &mut Block) -> Option<i32> {
    let (p, end) = (b.idx, end_of(b));
    if p >= end {
        return None;
    }
    let b0 = *b.data.get(p)?;
    if b0 < 0x80 {
        b.idx = p + 1;
        return Some(i32::from(b0));
    }
    if end - p < 5 {
        return None;
    }
    let w: &[u8; 5] = b.data.get(p..)?.first_chunk()?;
    let (v, n) = long_int(*w);
    b.idx = p + n;
    Some(v)
}

/// An ITF-8 number of two to five bytes (`itf8_get`) and its size.
#[inline]
fn long_int(w: [u8; 5]) -> (i32, usize) {
    let be = u32::from_be_bytes([w[0], w[1], w[2], w[3]]);
    match w[0] {
        0..0xc0 => (((be >> 16) & 0x3fff) as i32, 2),
        0xc0..0xe0 => (((be >> 8) & 0x1f_ffff) as i32, 3),
        0xe0..0xf0 => ((be & 0x0fff_ffff) as i32, 4),
        _ => (((be << 4) | u32::from(w[4] & 0x0f)) as i32, 5),
    }
}

/// `cram_byte_array_stop_decode_block`: where the text lies and its length.
#[inline]
fn take_text(b: &mut Block, stop: u8) -> Option<(usize, usize)> {
    let stop = if b.orig_method == TOK3 { 0 } else { stop };
    let from = b.idx;
    let end = end_of(b);
    if from >= end || end > b.data.len() {
        return None;
    }
    let text = &b.data[from..end];
    let n = find_byte(text, stop).unwrap_or(text.len());
    b.idx = from + n + 1;
    Some((from, n))
}

/// How the value of a tag is read.
#[derive(Clone, Copy, Debug)]
pub(super) enum How {
    General,
    /// This many bytes of this block (BYTE_ARRAY_LEN of a constant and an EXTERNAL).
    Fixed(usize, usize),
    /// A text of this block up to a stop byte.
    Text(usize, u8),
}

/// What a tag means to the decoder.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Plain,
    Md,
    Nm,
    Cg,
    /// `cFC`: not a tag of the read but two bits about MD and NM.
    Flags,
}

/// One tag of a line of the tag dictionary.
#[derive(Clone, Copy, Debug)]
pub(super) struct Tag<'c> {
    pub key: [u8; 3],
    pub kind: Kind,
    pub codec: Option<&'c Codec>,
    pub how: How,
}

impl<'c> Tag<'c> {
    pub(super) fn of(key: [u8; 3], codec: Option<&'c Codec>, sb: &SliceBlocks) -> Self {
        let kind = match &key {
            b"cFC" => Kind::Flags,
            [b'M', b'D', _] => Kind::Md,
            [b'N', b'M', _] => Kind::Nm,
            [b'C', b'G', _] => Kind::Cg,
            _ => Kind::Plain,
        };
        let how = match codec {
            Some(Codec::ByteArrayLen { len, val }) => match (&**len, &**val) {
                (
                    Codec::Huffman { codes, ty: Ty::Int },
                    Codec::External {
                        id,
                        ty: Ty::ByteArrayBlock,
                    },
                ) if codes.len() == 1 && codes[0].len == 0 => {
                    match (usize::try_from(codes[0].symbol as i32), sb.by_id(*id)) {
                        (Ok(n), Some(bi)) => How::Fixed(n, bi),
                        _ => How::General,
                    }
                }
                _ => How::General,
            },
            Some(Codec::ByteArrayStop {
                stop,
                id,
                block: true,
            }) => match sb.by_id(*id) {
                Some(bi) => How::Text(bi, *stop),
                None => How::General,
            },
            _ => How::General,
        };
        Tag {
            key,
            kind,
            codec,
            how,
        }
    }

    /// The tag and its value to the end of `aux`: the value's length, `None` when
    /// [`Codec::decode`] has to look at it.
    #[inline]
    pub(super) fn append(&self, sb: &mut SliceBlocks, aux: &mut Vec<u8>) -> Option<i32> {
        let [k0, k1, k2] = self.key;
        let (bi, from, n) = match self.how {
            How::General => return None,
            How::Fixed(n, bi) => {
                let b = &mut sb.blocks[bi];
                let from = b.idx;
                if from + n > end_of(b).min(b.data.len()) {
                    return None;
                }
                // the usual sizes as one store
                if n == 1 {
                    aux.extend_from_slice(&[k0, k1, k2, b.data[from]]);
                    b.idx = from + 1;
                    return Some(1);
                }
                b.idx = from + n;
                (bi, from, n)
            }
            How::Text(bi, stop) => {
                let (from, n) = take_text(&mut sb.blocks[bi], stop)?;
                (bi, from, n)
            }
        };
        if !crate::room::grow(aux, n + 3) {
            // no memory: the general way fails too, and says so
            sb.blocks[bi].idx = from;
            return None;
        }
        aux.extend_from_slice(&[k0, k1, k2]);
        aux.extend_from_slice(&sb.blocks[bi].data[from..from + n]);
        i32::try_from(n).ok()
    }
}

/// A map that is only looked into (its order is of no use to anybody), hashed by [`Fold`].
pub(super) type FastMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<Fold>>;

/// A hash by one multiplication for every eight bytes, its halves folded together.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Fold(u64);

impl Hasher for Fold {
    #[inline]
    fn write(&mut self, b: &[u8]) {
        let (eights, rest) = b.as_chunks::<8>();
        for e in eights {
            self.write_u64(u64::from_le_bytes(*e));
        }
        if !rest.is_empty() {
            let mut last = [0u8; 8];
            last[..rest.len()].copy_from_slice(rest);
            self.write_u64(u64::from_le_bytes(last));
        }
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        let m = u128::from(self.0 ^ v ^ 0x9e37_79b9_7f4a_7c15) * 0xd6e8_feb8_6659_fd93;
        self.0 = (m as u64) ^ ((m >> 64) as u64);
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.write_u64(v as u64);
    }
    #[inline]
    fn write_i64(&mut self, v: i64) {
        self.write_u64(v as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

/// A map from names to numbers with the names in one buffer (`s->pair`): no allocation for
/// each of them.
#[derive(Clone, Debug, Default)]
pub(super) struct Names {
    text: Vec<u8>,
    /// Hash, place and length in `text`, and the number.
    entries: Vec<(u64, u32, u32, u32)>,
    /// Entry + 1 by hash, 0 for none; the size a power of 2, at least twice the entries.
    slots: Vec<u32>,
}

impl Names {
    /// The slot of `name` and its entry, or the free slot where it belongs.
    #[inline]
    fn find(&self, h: u64, name: &[u8]) -> (usize, Option<usize>) {
        let mask = self.slots.len() - 1;
        let mut at = h as usize & mask;
        loop {
            let Some(i) = (self.slots[at] as usize).checked_sub(1) else {
                return (at, None);
            };
            let e = &self.entries[i];
            if e.0 == h && &self.text[e.1 as usize..e.1 as usize + e.2 as usize] == name {
                return (at, Some(i));
            }
            at = (at + 1) & mask;
        }
    }

    fn hash(name: &[u8]) -> u64 {
        let mut h = Fold::default();
        h.write(name);
        h.write_usize(name.len());
        h.finish()
    }

    pub(super) fn get(&self, name: &[u8]) -> Option<&u32> {
        if self.slots.is_empty() {
            return None;
        }
        let (_, i) = self.find(Self::hash(name), name);
        i.map(|i| &self.entries[i].3)
    }

    /// Sets the number of `name`, new or not.
    pub(super) fn insert(&mut self, name: &[u8], v: u32) {
        if self.slots.len() < 2 * (self.entries.len() + 1) {
            let size = (4 * self.entries.len()).next_power_of_two().max(64);
            self.slots.clear();
            self.slots.resize(size, 0);
            for (i, e) in self.entries.iter().enumerate() {
                let mut at = e.0 as usize & (size - 1);
                while self.slots[at] != 0 {
                    at = (at + 1) & (size - 1);
                }
                self.slots[at] = i as u32 + 1;
            }
        }
        let h = Self::hash(name);
        match self.find(h, name) {
            (_, Some(i)) => self.entries[i].3 = v,
            (at, None) => {
                let from = self.text.len() as u32;
                self.text.extend_from_slice(name);
                self.entries.push((h, from, name.len() as u32, v));
                self.slots[at] = self.entries.len() as u32;
            }
        }
    }
}

/// A handful of values by number (`cram_container` pointers in C): found by looking at each.
#[derive(Debug)]
pub(super) struct Few<T>(Vec<(u64, T)>);

// asked as a `HashMap` is
#[allow(clippy::trivially_copy_pass_by_ref)]
impl<T> Few<T> {
    pub(super) fn new() -> Self {
        Few(Vec::new())
    }
    #[inline]
    pub(super) fn get(&self, id: &u64) -> Option<&T> {
        self.0.iter().find(|e| e.0 == *id).map(|e| &e.1)
    }
    #[inline]
    pub(super) fn get_mut(&mut self, id: &u64) -> Option<&mut T> {
        self.0.iter_mut().find(|e| e.0 == *id).map(|e| &mut e.1)
    }
    pub(super) fn contains_key(&self, id: &u64) -> bool {
        self.get(id).is_some()
    }
    pub(super) fn insert(&mut self, id: u64, v: T) {
        self.remove(&id);
        self.0.push((id, v));
    }
    pub(super) fn remove(&mut self, id: &u64) -> Option<T> {
        let at = self.0.iter().position(|e| e.0 == *id)?;
        Some(self.0.swap_remove(at).1)
    }
}

impl<T> std::ops::Index<&u64> for Few<T> {
    type Output = T;
    fn index(&self, id: &u64) -> &T {
        self.get(id).expect("a container the reader holds")
    }
}

#[cfg(test)]
mod tests {
    use super::super::io::{self, EXTERNAL};
    use super::*;
    use crate::log::Log;

    fn sb(data: &[u8], uncomp: i32) -> SliceBlocks {
        let core = Block {
            content_type: io::CORE,
            ..Block::default()
        };
        let b = Block {
            content_type: EXTERNAL,
            content_id: 7,
            uncomp_size: uncomp,
            data: data.to_vec(),
            ..Block::default()
        };
        SliceBlocks::new(vec![core, b])
    }

    #[test]
    fn names_is_a_map() {
        let mut x = 0x2027_4209u64;
        let mut rnd = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 9) % n
        };
        let mut a = Names::default();
        let mut b = std::collections::HashMap::<Vec<u8>, u32>::new();
        for i in 0..20_000u32 {
            let name = format!("{}{}", ["r", "read:", ""][rnd(3) as usize], rnd(3000));
            let name = name.as_bytes();
            assert_eq!(a.get(name), b.get(name));
            if rnd(3) != 0 {
                a.insert(name, i);
                b.insert(name.to_vec(), i);
            }
        }
        assert_eq!(a.get(b""), b.get(&b""[..]));
        assert_eq!(a.entries.len(), b.len());
    }

    /// Every number, byte and text is what the general decoder reads, and what is left alone
    /// has not moved the cursor.
    #[test]
    fn same_as_the_general_decoder() {
        use super::super::codecs::Out;
        let mut x = 0x2027_4200u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for round in 0..4000 {
            let n = (rnd() % 40) as usize;
            let data: Vec<u8> = (0..n)
                .map(|_| {
                    let v = rnd();
                    if v.is_multiple_of(4) {
                        0
                    } else {
                        (v >> 8) as u8
                    }
                })
                .collect();
            // the block may say it is longer or shorter than it is
            let un = match round % 4 {
                0 => n as i32 + (rnd() % 4) as i32,
                1 => n as i32 - (rnd() % 4) as i32,
                _ => n as i32,
            };
            for ty in [Ty::Int, Ty::Byte, Ty::ByteArrayBlock] {
                let c = if ty == Ty::ByteArrayBlock {
                    Codec::ByteArrayStop {
                        stop: 0,
                        id: 7,
                        block: true,
                    }
                } else {
                    Codec::External { id: 7, ty }
                };
                let (mut a, mut b) = (sb(&data, un), sb(&data, un));
                let q = Quick::of(Some(&c), &a);
                let mut said = Vec::new();
                let mut log = Log::new(&mut said);
                for _ in 0..50 {
                    let before = a.blocks[1].idx;
                    let (mut v, mut one) = (0i32, 1);
                    let mut byte = [0u8; 1];
                    let mut text = Vec::new();
                    let out = match ty {
                        Ty::Int => Out::Int(&mut v),
                        Ty::Byte => Out::Bytes(Some(&mut byte)),
                        _ => Out::Block(&mut text),
                    };
                    let r = c.decode(&mut b, out, &mut one, &mut log);
                    let got = match ty {
                        Ty::Int => q.int(&mut a).map(|x| x == v),
                        Ty::Byte => q.byte(&mut a).map(|x| x == byte[0]),
                        _ => q
                            .text(&mut a)
                            .map(|(bi, from, n)| a.blocks[bi].data[from..from + n] == text),
                    };
                    if let Some(same) = got {
                        assert!(same && r == 0, "{data:?} {ty:?}");
                    } else {
                        assert_eq!(a.blocks[1].idx, before);
                        a.blocks[1].idx = b.blocks[1].idx;
                    }
                    assert_eq!(a.blocks[1].idx, b.blocks[1].idx);
                    if r != 0 {
                        break;
                    }
                }
            }
        }
    }
}
