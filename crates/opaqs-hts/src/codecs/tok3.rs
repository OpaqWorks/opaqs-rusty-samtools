//! `tokenise_name3.c` (htscodecs 1.6.7 as bundled in htslib 1.25): the read-name
//! tokeniser of CRAM 3.1 (block method 8), decode and encode, byte for byte. Each token
//! stream goes through [`super::rans_nx16`] or, with `use_arith`, [`super::arith`].
//!
//! The encoder takes a block of names each ended by `\0` or `\n` (C's `blk`); bytes after
//! the last ending are left out, as in C. CRAM calls it with `level` at most 3 for rANS and
//! the profile level for arith (cram_io.c).
//!
//! Where the C reads memory it never wrote or calls `memcpy` on overlapping ranges, the port
//! refuses with [`CodecError::Undefined`]: a digit width of 10 or more (C advances over
//! output bytes it never wrote, `append_uint32_fixed` 233-247), a delta against a token
//! field the previous name never set (`decode_name` 1103-1132), a match copy whose source
//! reaches the name being written (1153-1162).

use super::arith::arith_compress_bound;
use super::varint::{var_get_u32, var_put_u32};
use super::{
    CodecError, OOB_READ, OOB_WRITE, R, arith_compress_to, arith_uncompress_to,
    rans_compress_to_4x16, rans_uncompress_to_4x16, zeroed,
};

/// `MAX_TOKENS` and `MAX_TBLOCKS`.
const MAX_TOKENS: usize = 128;
const MAX_TBLOCKS: usize = MAX_TOKENS << 4;
/// `create_context`'s limit on names (`max_names > 1e7`).
const MAX_NAMES: i64 = 10_000_000;

// `enum name_type`
const N_ALPHA: u8 = 1;
const N_CHAR: u8 = 2;
const N_DIGITS0: u8 = 3;
const N_DZLEN: u8 = 4;
const N_DUP: u8 = 5;
const N_DIFF: u8 = 6;
const N_DIGITS: u8 = 7;
const N_DDELTA: u8 = 8;
const N_DDELTA0: u8 = 9;
const N_MATCH: u8 = 10;
const N_NOP: u8 = 11;
const N_END: u8 = 12;

const BAD: CodecError = CodecError::Failed("malformed name tokeniser stream");
const UNSET: CodecError =
    CodecError::Undefined("delta against a token field the previous name never set");

// C-locale character classes (names hold bytes 32 to 127 only).
fn is_space(c: u8) -> bool {
    c == b' ' || (9..=13).contains(&c)
}

// ---------------------------------------------------------------------------------------
// the encoder

/// `trie_t`: siblings in a list, `next` the first child; `n` is 24 bits. `table`: the place
/// in [`Encoder::tables`] of the children by their low four bits (those of `0` to `?`).
struct Node {
    next: u32,
    sibling: u32,
    table: u32,
    c: u8,
    n: u32,
}

const NIL: u32 = u32::MAX;

/// `last_context_tok`; the encoder never reads a field the token type leaves unset.
#[derive(Clone, Copy, Default)]
struct Tok {
    ty: u8,
    int: i32,
    str: i32,
}

/// `last_context` of a name: where it is in the block and its tokens `1..ntok`, from `toks` on
/// in the token list (a duplicate has those of the name it repeats).
#[derive(Clone, Copy)]
struct Last {
    start: usize,
    len: usize,
    ntok: usize,
    toks: usize,
}

struct Encoder<'a> {
    blk: &'a [u8],
    trie: Vec<Node>,
    tables: Vec<[u32; 16]>,
    /// The nodes of the last name, one for each of its bytes; the first `unwritten` of them
    /// do not have its number yet.
    path: Vec<u32>,
    unwritten: usize,
    lc: Vec<Last>,
    toks: Vec<Tok>,
    desc: Vec<Vec<u8>>,
    dcount: [i32; MAX_TOKENS],
    icount: [i32; MAX_TOKENS],
    max_tok: usize,
}

/// The method lists of `compress` (1290-1372), by level 0-4 and stream type.
const METHODS: [[[i32; 7]; 13]; 5] = [
    [
        [1, 128, 0, 0, 0, 0, 0],
        [1, 129, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 8, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 8, 0, 0, 0, 0, 0],
        [1, 8, 0, 0, 0, 0, 0],
        [1, 8, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 128, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
    ],
    [
        [2, 192, 0, 0, 0, 0, 0],
        [2, 129, 1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [2, 136, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 200, 0, 0, 0, 0, 0],
        [1, 136, 0, 0, 0, 0, 0],
        [1, 200, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 128, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
    ],
    [
        [2, 192, 0, 0, 0, 0, 0],
        [4, 1, 128, 0, 129, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [2, 200, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 200, 0, 0, 0, 0, 0],
        [2, 192, 200, 0, 0, 0, 0],
        [2, 132, 201, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 128, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
    ],
    [
        [3, 193, 0, 1, 0, 0, 0],
        [5, 128, 1, 128, 0, 129, 0],
        [2, 1, 0, 0, 0, 0, 0],
        [2, 200, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 201, 0, 0, 0, 0, 0],
        [2, 192, 200, 0, 0, 0, 0],
        [2, 132, 201, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 128, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
    ],
    [
        [6, 192, 0, 1, 65, 193, 132],
        [4, 132, 1, 0, 129, 0, 0],
        [3, 1, 0, 192, 0, 0, 0],
        [4, 201, 0, 192, 64, 0, 0],
        [3, 0, 128, 1, 0, 0, 0],
        [1, 201, 0, 0, 0, 0, 0],
        [3, 192, 201, 65, 0, 0, 0],
        [6, 132, 201, 1, 192, 129, 193],
        [3, 1, 0, 192, 0, 0, 0],
        [3, 192, 1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 0],
    ],
];

/// `compress` (1266-1415): every method of the level's list, the first smallest kept. Each
/// try is `varint(clen)` and the codec's bytes (`arith_encode` / `rans_encode`).
fn compress(input: &[u8], ty: usize, level: i32, use_arith: bool, out_len: u64) -> R<Vec<u8>> {
    let lv = ((i64::from(level) - 1) / 2).clamp(0, 4) as usize;
    let mut meth = METHODS[lv][ty];
    if use_arith && lv == 1 && ty == usize::from(N_DIGITS) {
        meth[1] = 201;
    }
    let cap = out_len.wrapping_sub(6) as u32;
    let mut best: Option<Vec<u8>> = None;
    for &m in &meth[1..=meth[0] as usize] {
        let mut method = m;
        if !use_arith && method & 4 != 0 {
            method &= !4;
        }
        if !input.len().is_multiple_of(4) && method & 8 != 0 {
            continue;
        }
        let payload = if use_arith {
            arith_compress_to(input, cap, method)?
        } else {
            rans_compress_to_4x16(input, cap, method)?
        };
        let mut out = vec![0u8; 5 + payload.len()];
        let nb = var_put_u32(&mut out, 0, None, payload.len() as u32)?;
        out.truncate(nb);
        out.extend_from_slice(&payload);
        if best.as_ref().is_none_or(|b| b.len() > out.len()) {
            best = Some(out);
        }
    }
    // C copies from a best it never set when every method is skipped
    best.ok_or(CodecError::Undefined(
        "no method of the list applies to the stream",
    ))
}

/// The known name formats of `search_trie`: the length of the prefix a name is compared by,
/// whether the name starts with a token of its own for it, and that token's length.
fn layout(name: &[u8]) -> (i64, bool, i32) {
    let len = name.len();
    // data[len] is the name's ending, made `\0` by the caller
    let at = |k: usize| name.get(k).copied().unwrap_or(0);
    let at_sign = at(0) == b'@';
    let off = usize::from(at_sign);
    let l = len as i64 - i64::from(at_sign);
    let d = |k: usize| at(k + off);
    let f = usize::from(at(0) == b'>');
    let hex = |k: usize| d(k).is_ascii_hexdigit();
    if l > 70 && d(f) == b'm' && d(7) == b'_' && d(f + 14) == b'_' && d(f + 61) == b'/' {
        (60, false, 0) // PacBio
    } else if l == 17 && d(f + 5) == b':' && d(f + 11) == b':' {
        (6, true, 6) // IonTorrent
    } else if l >= 36
        && d(f + 8) == b'-'
        && d(f + 13) == b'-'
        && d(f + 18) == b'-'
        && d(f + 23) == b'-'
        && hex(f)
        && hex(f + 7)
        && hex(f + 9)
        && hex(f + 12)
        && hex(f + 14)
        && hex(f + 17)
        && hex(f + 19)
        && hex(f + 22)
        && hex(f + 24)
        && hex(f + 35)
    {
        (36, true, 36) // ONT
    } else {
        // Illumina: the prefix up to lane:tile:x:y
        let mut i = 0usize;
        while i < len && at(i) > b' ' {
            i += 1;
        }
        let mut colons = 0;
        while i > 0 && colons < 4 {
            i -= 1;
            if at(i) == b':' {
                colons += 1;
            }
        }
        if colons == 4 {
            (i as i64 + 1, true, i as i32 + 1)
        } else {
            (i64::from(i32::MAX), false, 0)
        }
    }
}

fn is_punct(c: u8) -> bool {
    c.is_ascii_punctuation() || is_space(c)
}

/// What the trie is asked for: the last name that starts with the whole of this one, and the
/// last one that starts with its prefix or, without a known prefix, with as much of it as goes
/// to a punctuation mark. The beginnings of the names are kept in a hash table, but only of
/// the lengths that are asked for in this block: those of whole names, of prefixes and of the
/// places of punctuation marks.
struct Starts {
    /// The lengths, at most [`MOST_LENGTHS`].
    lengths: Vec<usize>,
    /// [`layout`] of each name.
    layouts: Vec<(i64, bool, i32)>,
    /// `hash << 32 | place in lengths << 27 | name`, [`FREE`] for none; the size a power of 2.
    slots: Vec<u64>,
    /// The hash of the first `i` bytes of the last name, for each `i`.
    hash: Vec<u64>,
}

const MOST_LENGTHS: usize = 31;
const FREE: u64 = u64::MAX;

thread_local!(
    /// The slots of [`Starts`], kept for their room.
    static SLOTS: std::cell::Cell<Vec<u64>> = const { std::cell::Cell::new(Vec::new()) }
);

impl Starts {
    /// For a block of these names; `None`: the trie has to do it.
    fn new(blk: &[u8], names: &[(usize, usize)]) -> Option<Self> {
        let mut lengths: Vec<usize> = Vec::new();
        let mut layouts = Vec::with_capacity(names.len());
        let mut asked = |x: usize| {
            if !lengths.contains(&x) {
                lengths.push(x);
            }
            lengths.len() <= MOST_LENGTHS
        };
        for &(s, l) in names {
            let name = &blk[s..s + l];
            let form = layout(name);
            layouts.push(form);
            let mut few = asked(l);
            if form.0 <= l as i64 {
                few &= asked(form.0 as usize);
            } else {
                for (i, &c) in name.iter().enumerate() {
                    if few && is_punct(c) {
                        few = asked(i + 1);
                    }
                }
            }
            if !few {
                return None;
            }
        }
        let most = names.len() * lengths.len();
        if most > 1 << 22 {
            return None;
        }
        let mut slots = SLOTS.take();
        slots.clear();
        slots.resize((most + most / 2).next_power_of_two(), FREE);
        Some(Starts {
            lengths,
            layouts,
            slots,
            hash: vec![0x9e37_79b9_7f4a_7c15],
        })
    }
}

impl Encoder<'_> {
    /// [`Encoder::search_trie`] by the hash table of `s`.
    #[inline(never)]
    fn search_starts(
        &mut self,
        s: &mut Starts,
        start: usize,
        len: usize,
    ) -> (i64, bool, bool, i32) {
        let blk = self.blk;
        let name = &blk[start..start + len];
        let n = self.lc.len();
        let (prefix_len, is_fixed, fixed_len) = s.layouts[n];
        let no_prefix = prefix_len > len as i64;
        // the longest beginning up to a punctuation mark that was seen, and where
        let mut punct = (0, -1);
        let same = self.lc.last().map_or(0, |p| {
            let before = &blk[p.start..p.start + p.len];
            before.iter().zip(name).take_while(|(a, b)| a == b).count()
        });
        s.hash.truncate(same + 1);
        let mut h = s.hash[same];
        for &c in &name[same..] {
            h = (h ^ u64::from(c)).wrapping_mul(0xd6e8_feb8_6659_fd93);
            h ^= h >> 32;
            s.hash.push(h);
        }
        let mask = s.slots.len() - 1;
        let (mut from, mut p3) = (n, n);
        for (li, &l) in s.lengths.iter().enumerate() {
            if l > len {
                continue;
            }
            let h = s.hash[l];
            let key = (h << 5) & 0x1f_ffff_ffe0 | li as u64;
            let mut at = (h.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 40) as usize & mask;
            let found = loop {
                let e = s.slots[at];
                if e == FREE {
                    break n;
                }
                if e >> 27 == key {
                    let m = (e & 0x7ff_ffff) as usize;
                    if m + 1 == n && l <= same {
                        break m;
                    }
                    let o = self.lc[m].start;
                    if blk[o..o + l] == name[..l] {
                        break m;
                    }
                }
                at = (at + 1) & mask;
            };
            if l == len {
                from = found;
            }
            if l as i64 == prefix_len {
                p3 = found;
            }
            if no_prefix && found != n && l > punct.0 && is_punct(name[l - 1]) {
                punct = (l, found as i64);
            }
            s.slots[at] = key << 27 | n as u64;
        }
        let exact = from != n && len != 0;
        let pnum = if exact {
            from as i64
        } else if no_prefix {
            punct.1
        } else {
            p3 as i64
        };
        (pnum, exact, is_fixed, fixed_len)
    }

    /// The child `c` of node `t`; a new one gets the number `n`. Digits and `:;<=>?`, which
    /// is what most places with more than one child have, are looked up in a table.
    #[inline]
    fn child(&mut self, t: usize, c: u8, n: u32) -> u32 {
        let first = self.trie[t].next;
        if first != NIL && self.trie[first as usize].c == c {
            return first;
        }
        let in_table = c & 0xf0 == 0x30;
        let mut x = NIL;
        if first != NIL {
            if in_table {
                if self.trie[t].table == NIL {
                    let mut kids = [NIL; 16];
                    let mut k = first;
                    while k != NIL {
                        let node = &self.trie[k as usize];
                        if node.c & 0xf0 == 0x30 {
                            kids[usize::from(node.c & 15)] = k;
                        }
                        k = node.sibling;
                    }
                    self.trie[t].table = self.tables.len() as u32;
                    self.tables.push(kids);
                }
                x = self.tables[self.trie[t].table as usize][usize::from(c & 15)];
            } else {
                x = self.trie[first as usize].sibling;
                while x != NIL && self.trie[x as usize].c != c {
                    x = self.trie[x as usize].sibling;
                }
            }
        }
        if x == NIL {
            x = self.trie.len() as u32;
            let mut node = Node {
                next: NIL,
                sibling: NIL,
                table: NIL,
                c,
                n,
            };
            if first == NIL {
                self.trie[t].next = x;
            } else {
                // behind the first one: the order among them is of no matter
                node.sibling = std::mem::replace(&mut self.trie[first as usize].sibling, x);
                if in_table {
                    self.tables[self.trie[t].table as usize][usize::from(c & 15)] = x;
                }
            }
            self.trie.push(node);
        }
        x
    }

    /// `build_trie` (476-523) and `search_trie` (589-678) for one name: the name to compare
    /// against, whether the whole name was seen before, and the fixed prefix of a known name
    /// format.
    ///
    /// C puts all names into the trie first and then looks each one up. A node a name is the
    /// first to reach has that name's number either way, so both are done in one walk. What
    /// the name has in common with the one before it is not walked at all: those nodes were
    /// last seen by that name. Their number is written when the path leaves them.
    #[inline(never)]
    fn search_trie(&mut self, start: usize, len: usize, n: i64) -> (i64, bool, bool, i32) {
        let blk = self.blk;
        let name = &blk[start..start + len];
        let (prefix_len, is_fixed, fixed_len) = layout(name);
        let (mut from, mut p3, mut from_punct) = (-1i64, -1i64, -1i64);
        let same = self.lc.last().map_or(0, |p| {
            let before = &blk[p.start..p.start + p.len];
            before.iter().zip(name).take_while(|(a, b)| a == b).count()
        });
        for &x in self.path.get(same..self.unwritten).unwrap_or_default() {
            self.trie[x as usize].n = (n - 1) as u32;
        }
        self.unwritten = same;
        self.path.truncate(same);
        if same > 0 {
            from = n - 1;
            if prefix_len <= same as i64 && prefix_len > 0 {
                p3 = n - 1;
            }
            if name[..same].iter().any(|&c| is_punct(c)) {
                from_punct = n - 1;
            }
        }
        let mut t = self.path.last().map_or(0, |&x| x as usize);
        for (i, &c) in name.iter().enumerate().skip(same) {
            let x = self.child(t, c, n as u32);
            self.path.push(x);
            t = x as usize;
            let tn = i64::from(self.trie[t].n);
            from = tn;
            if tn != n && is_punct(c) {
                from_punct = tn;
            }
            if i as i64 + 1 == prefix_len {
                p3 = tn;
            }
            self.trie[t].n = n as u32;
        }
        let exact = n != from && len != 0;
        let pnum = if exact {
            from
        } else if p3 != -1 {
            p3
        } else {
            from_punct
        };
        (pnum, exact, is_fixed, fixed_len)
    }

    fn ty(&mut self, ntok: usize, t: u8) {
        self.desc[ntok << 4].push(t);
    }

    /// `encode_token_int`.
    fn int(&mut self, ntok: usize, t: u8, v: u32) {
        self.ty(ntok, t);
        self.desc[(ntok << 4) | usize::from(t)].extend_from_slice(&v.to_le_bytes());
    }

    /// `encode_token_int1`.
    fn int1(&mut self, ntok: usize, t: u8, v: u32) {
        self.ty(ntok, t);
        self.desc[(ntok << 4) | usize::from(t)].push(v as u8);
    }

    /// `encode_token_int1_`: no type byte.
    fn int1_(&mut self, ntok: usize, t: u8, v: u32) {
        self.desc[(ntok << 4) | usize::from(t)].push(v as u8);
    }

    fn alpha(&mut self, ntok: usize, s: &[u8]) {
        self.ty(ntok, N_ALPHA);
        let d = &mut self.desc[(ntok << 4) | usize::from(N_ALPHA)];
        d.extend_from_slice(s);
        d.push(0);
    }

    fn chr(&mut self, ntok: usize, c: u8) {
        self.ty(ntok, N_CHAR);
        self.desc[(ntok << 4) | usize::from(N_CHAR)].push(c);
    }

    /// The `ntok >= ctx->max_tok` step before each token and the end.
    fn grow(&mut self, ntok: usize) -> R<()> {
        if ntok >= self.max_tok {
            if self.max_tok >= MAX_TOKENS {
                return Err(CodecError::Failed("name with more than 128 tokens"));
            }
            self.max_tok = ntok + 1;
        }
        Ok(())
    }

    /// `encode_name` (695-1016) with `mode` 1.
    #[allow(clippy::too_many_lines)]
    #[inline(never)]
    fn encode_name(&mut self, start: usize, len: usize, starts: Option<&mut Starts>) -> R<()> {
        let blk = self.blk;
        let name = &blk[start..start + len];
        let cnum = self.lc.len();
        let (pnum, exact, is_fixed, fixed_len) = match starts {
            Some(s) => self.search_starts(s, start, len),
            None => self.search_trie(start, len, cnum as i64),
        };
        let pnum = if pnum < 0 {
            cnum.saturating_sub(1)
        } else {
            pnum as usize
        };
        let dist = (cnum as u32).wrapping_sub(pnum as u32);
        if exact && pnum < cnum && len == self.lc[pnum].len {
            self.int(0, N_DUP, dist);
            let p = self.lc[pnum];
            self.lc.push(Last { start, len, ..p });
            return Ok(());
        }
        self.int(0, N_DIFF, dist);
        // token 0 is no token of the name; its place keeps the numbering
        let first = self.toks.len();
        self.toks.push(Tok::default());
        let mut ntok = 1usize;
        // the previous name's token ntok, when C would look at it
        let pl = (pnum < cnum).then(|| self.lc[pnum]);
        let prev = |e: &Self, ntok: usize| -> Option<(Tok, usize)> {
            let p = pl.filter(|p| ntok < p.ntok)?;
            Some((e.toks[p.toks + ntok], p.start))
        };
        let mut i;
        if fixed_len == 36 {
            // ONT uuid: 36 single characters
            if 37 >= self.max_tok {
                self.max_tok = 38;
            }
            for &c in &name[..36] {
                self.chr(ntok, c);
                self.toks.push(Tok {
                    ty: N_CHAR,
                    int: i32::from(c),
                    str: 0,
                });
                ntok += 1;
            }
            i = 36;
        } else if is_fixed {
            if ntok >= self.max_tok {
                self.max_tok = ntok + 1;
            }
            let fl = fixed_len as usize;
            let head = &name[..fl];
            match prev(self, ntok) {
                Some((p, ps))
                    if p.ty == N_ALPHA
                        && p.int == fixed_len
                        && blk.get(ps..ps + fl) == Some(head) =>
                {
                    self.ty(ntok, N_MATCH);
                }
                _ => self.alpha(ntok, head),
            }
            self.toks.push(Tok {
                ty: N_ALPHA,
                int: fixed_len,
                str: 0,
            });
            ntok += 1;
            i = fl;
        } else {
            i = 0;
        }

        while i < len {
            self.grow(ntok)?;
            let c = name[i];
            let p = prev(self, ntok);
            let mut s = i + 1;
            let mut alpha = false;
            if c.is_ascii_alphabetic() {
                while s < len && (name[s].is_ascii_alphabetic() || name[s].is_ascii_punctuation()) {
                    s += 1;
                }
                alpha = s - i > 1; // a single letter is a character token
            }
            if alpha {
                let w = s - i;
                let hit = p.is_some_and(|(pt, ps)| {
                    pt.ty == N_ALPHA && {
                        let from = ps + pt.str as usize;
                        w as i32 == pt.int && blk.get(from..from + w) == Some(&name[i..s])
                    }
                });
                if hit {
                    self.ty(ntok, N_MATCH);
                } else {
                    self.alpha(ntok, &name[i..s]);
                }
                self.toks.push(Tok {
                    ty: N_ALPHA,
                    int: w as i32,
                    str: i as i32,
                });
                i = s;
            } else if c.is_ascii_digit() {
                let mut v = 0u32;
                s = i;
                while s < len && name[s].is_ascii_digit() && s - i < 9 {
                    v = v * 10 + u32::from(name[s] - b'0');
                    s += 1;
                }
                let w = (s - i) as i32;
                let digits0 =
                    c == b'0' || p.is_some_and(|(pt, _)| pt.ty == N_DIGITS0 && pt.str == w);
                if digits0 {
                    match p {
                        Some((pt, _)) if pt.ty == N_DIGITS0 => {
                            let d = v.wrapping_sub(pt.int as u32) as i32;
                            if d == 0 && pt.str == w {
                                self.ty(ntok, N_MATCH);
                            } else if (0..256).contains(&d) && pt.str == w {
                                self.int1(ntok, N_DDELTA0, d as u32);
                            } else {
                                self.int1_(ntok, N_DZLEN, w as u32);
                                self.int(ntok, N_DIGITS0, v);
                            }
                        }
                        _ => {
                            self.int1_(ntok, N_DZLEN, w as u32);
                            self.int(ntok, N_DIGITS0, v);
                        }
                    }
                    self.toks.push(Tok {
                        ty: N_DIGITS0,
                        int: v as i32,
                        str: w,
                    });
                } else {
                    match p {
                        Some((pt, _)) if pt.ty == N_DIGITS => {
                            let d = v.wrapping_sub(pt.int as u32) as i32;
                            if d == 0 {
                                self.ty(ntok, N_MATCH);
                            } else if (0..256).contains(&d)
                                && 5 + self.dcount[ntok] > self.icount[ntok]
                            {
                                self.int1(ntok, N_DDELTA, d as u32);
                                self.dcount[ntok] += 1;
                            } else {
                                self.int(ntok, N_DIGITS, v);
                                self.icount[ntok] += 1;
                            }
                        }
                        _ => self.int(ntok, N_DIGITS, v),
                    }
                    self.toks.push(Tok {
                        ty: N_DIGITS,
                        int: v as i32,
                        str: 0,
                    });
                }
                i = s;
            } else {
                match p {
                    Some((pt, _)) if pt.ty == N_CHAR && i32::from(c) == pt.int => {
                        self.ty(ntok, N_MATCH);
                    }
                    _ => self.chr(ntok, c),
                }
                self.toks.push(Tok {
                    ty: N_CHAR,
                    int: i32::from(c),
                    str: 0,
                });
                i += 1;
            }
            ntok += 1;
        }
        self.grow(ntok)?;
        self.ty(ntok, N_END);
        self.lc.push(Last {
            start,
            len,
            ntok,
            toks: first,
        });
        Ok(())
    }
}

/// Whether every block is to be done by the trie, as C has it: only the tests ask for that.
#[cfg(not(test))]
const fn trie_only() -> bool {
    false
}

#[cfg(test)]
fn trie_only() -> bool {
    TRIE_ONLY.get()
}

#[cfg(test)]
thread_local!(static TRIE_ONLY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });

/// `tok3_encode_names` (1449-1662): the names of `input`, each ended by `\0` or `\n`.
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL: no name, over 10 million names, a byte
/// outside 32-127 in a name, a name of more than 128 tokens, a token stream too big for
/// its codec.
pub fn tok3_encode_names(input: &[u8], level: i32, use_arith: bool) -> R<Vec<u8>> {
    if input.len() > i32::MAX as usize {
        return Err(CodecError::Failed("input over INT_MAX"));
    }
    // nreads counts signed chars <= '\n' (1458-1460)
    let nreads = input.iter().filter(|&&b| (b as i8) <= b'\n' as i8).count();
    if nreads == 0 || nreads as i64 > MAX_NAMES {
        return Err(CodecError::Failed("no name, or over 10 million names"));
    }
    // the encode loop stops on any signed char below ' ' that is not an ending (1487-1497)
    if input
        .iter()
        .any(|&b| (b as i8) < b' ' as i8 && b != 0 && b != b'\n')
    {
        return Err(CodecError::Failed("names must be 7-bit printable ASCII"));
    }
    let mut names = Vec::with_capacity(nreads);
    let mut j = 0usize;
    for (i, &b) in input.iter().enumerate() {
        if b == 0 || b == b'\n' {
            names.push((j, i - j));
            j = i + 1;
        }
    }
    let last_start = j;

    let mut e = Encoder {
        blk: input,
        trie: vec![Node {
            next: NIL,
            sibling: NIL,
            table: NIL,
            c: 0,
            n: 0,
        }],
        tables: Vec::new(),
        path: Vec::new(),
        unwritten: 0,
        lc: Vec::with_capacity(names.len()),
        toks: Vec::with_capacity(names.len()),
        desc: vec![Vec::new(); MAX_TBLOCKS],
        dcount: [0; MAX_TOKENS],
        icount: [0; MAX_TOKENS],
        max_tok: 1,
    };
    let mut starts = if trie_only() {
        None
    } else {
        Starts::new(input, &names)
    };
    for &(s, l) in &names {
        e.encode_name(s, l, starts.as_mut())?;
    }
    if let Some(s) = starts {
        SLOTS.set(s.slots);
    }

    // drop a type stream that is all MATCH after its first byte (1530-1550)
    for g in 0..e.max_tok {
        let i = g << 4;
        let d = &e.desc[i];
        if d.is_empty() || d[1..].iter().any(|&b| b != N_MATCH) {
            continue;
        }
        if (1..16).any(|k| !e.desc[i + k].is_empty()) {
            e.desc[i].clear();
        }
    }

    let nd = e.max_tok * 16;
    let mut comp: Vec<Option<Vec<u8>>> = vec![None; nd];
    let mut dup_from: Vec<Option<usize>> = vec![None; nd];
    for i in 0..nd {
        if e.desc[i].is_empty() {
            continue;
        }
        let bound = arith_compress_bound(e.desc[i].len() as u32, 1);
        let out_len = (1.5 * f64::from(bound)) as u64;
        let c = compress(&e.desc[i], i & 15, level, use_arith, out_len)?;
        dup_from[i] = (0..i).find(|&j| {
            comp[j]
                .as_ref()
                .is_some_and(|x| x.len() == c.len() && c.len() > 4 && *x == c)
        });
        comp[i] = Some(c);
    }

    let mut out = Vec::with_capacity(9 + comp.iter().flatten().map(Vec::len).sum::<usize>());
    out.extend_from_slice(&(last_start as u32).to_le_bytes());
    out.extend_from_slice(&(nreads as u32).to_le_bytes());
    out.push(u8::from(use_arith));
    let mut last_tnum = usize::MAX;
    for i in 0..nd {
        let Some(c) = &comp[i] else { continue };
        let mut ttype8 = (i & 15) as u8;
        if i >> 4 != last_tnum {
            ttype8 |= 128;
            last_tnum = i >> 4;
        }
        if let Some(j) = dup_from[i] {
            out.extend_from_slice(&[ttype8 | 64, (j >> 4) as u8, (j & 15) as u8]);
        } else {
            out.push(ttype8);
            out.extend_from_slice(c);
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------
// the decoder

/// Where a descriptor's bytes are: none, a type stream rebuilt as `[first, MATCH...]`
/// (1717-1726, 1745-1754), or a decoded stream.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Src {
    Absent,
    Implicit(u8),
    /// From this place of [`Decoder::bytes`].
    Pool(usize),
}

/// `descriptor` on the decode side: `buf_a` is `len`, `buf_l` is `pos`.
#[derive(Clone, Copy)]
struct DDesc {
    src: Src,
    len: usize,
    pos: usize,
}

const ABSENT: DDesc = DDesc {
    src: Src::Absent,
    len: 0,
    pos: 0,
};

/// [`DTok`] has the field `int` / `str`.
const HAS_INT: u8 = 1;
const HAS_STR: u8 = 2;

/// A token of a decoded name; `has` says which fields C sets. `at` and `len` are its text in
/// the output: a token that matches this one is the same text again.
#[derive(Clone, Copy, Default)]
struct DTok {
    int: i32,
    str: i32,
    at: u32,
    len: u32,
    ty: u8,
    has: u8,
}

impl DTok {
    fn int(&self) -> R<i32> {
        if self.has & HAS_INT != 0 {
            Ok(self.int)
        } else {
            Err(UNSET)
        }
    }
    fn str(&self) -> R<i32> {
        if self.has & HAS_STR != 0 {
            Ok(self.str)
        } else {
            Err(UNSET)
        }
    }
}

/// `last_context` of a decoded name: `start` is `last_name` in the output, `toks` the place
/// of its token 0 in the token list (a duplicate has the tokens of the name it repeats).
#[derive(Clone, Copy)]
struct DLast {
    start: usize,
    ntok: usize,
    toks: usize,
}

/// What a decoder fills, kept from call to call for its room.
#[derive(Default)]
struct Space {
    /// The decoded streams, one behind the other.
    bytes: Vec<u8>,
    names: Vec<DLast>,
    toks: Vec<DTok>,
}

thread_local!(static SPACE: std::cell::Cell<Option<Space>> = const { std::cell::Cell::new(None) });

struct Decoder {
    desc: Vec<DDesc>,
    bytes: Vec<u8>,
    max_tok: usize,
}

impl Decoder {
    #[inline]
    fn byte(&self, d: DDesc, k: usize) -> u8 {
        match d.src {
            Src::Implicit(f) => {
                if k == 0 {
                    f
                } else {
                    N_MATCH
                }
            }
            Src::Pool(p) => self.bytes[p + k],
            Src::Absent => 0,
        }
    }

    /// `decode_token_type`: `None` for -1.
    #[inline]
    fn get_type(&mut self, ntok: usize) -> Option<u8> {
        self.get_byte(ntok << 4)
    }

    /// `decode_token_int1` and `decode_token_char`.
    #[inline]
    fn get_byte(&mut self, id: usize) -> Option<u8> {
        let e = &mut self.desc[id];
        let d = *e;
        if d.pos >= d.len {
            return None;
        }
        e.pos += 1;
        Some(self.byte(d, d.pos))
    }

    /// `decode_token_int`.
    #[inline]
    fn get_int(&mut self, id: usize) -> Option<u32> {
        let e = &mut self.desc[id];
        let d = *e;
        if d.pos + 4 > d.len {
            return None;
        }
        e.pos += 4;
        if let Src::Pool(p) = d.src
            && let Some(b) = self.bytes[p + d.pos..].first_chunk()
        {
            return Some(u32::from_le_bytes(*b));
        }
        let b = |k| u32::from(self.byte(d, d.pos + k));
        Some(b(0) | (b(1) << 8) | (b(2) << 16) | (b(3) << 24))
    }

    /// `decode_token_alpha` (426-438): up to the `\0`, `max_len` bytes or the stream's
    /// end; the last byte stored is not counted.
    fn get_alpha(&mut self, ntok: usize, out: &mut [u8], at: usize, max_len: usize) -> R<usize> {
        let id = (ntok << 4) | usize::from(N_ALPHA);
        let d = self.desc[id];
        if d.pos >= d.len {
            return Err(BAD);
        }
        let (mut n, mut pos) = (0usize, d.pos);
        loop {
            let c = self.byte(d, pos);
            pos += 1;
            *out.get_mut(at + n).ok_or(OOB_WRITE)? = c;
            n += 1;
            if !(c != 0 && n < max_len && pos < d.len) {
                break;
            }
        }
        self.desc[id].pos = pos;
        Ok(n - 1)
    }
}

/// `append_uint32_fixed` (233-247): `l` digits; C writes nothing for `l` of 10 or more
/// yet counts `l` bytes.
fn append_fixed(out: &mut [u8], at: usize, mut i: u32, l: u8) -> R<usize> {
    if l >= 10 {
        return Err(CodecError::Undefined(
            "digit width of 10 or more leaves output bytes unwritten",
        ));
    }
    let dst = out.get_mut(at..at + usize::from(l)).ok_or(OOB_WRITE)?;
    let Some((first, rest)) = dst.split_first_mut() else {
        return Ok(0);
    };
    for b in rest.iter_mut().rev() {
        *b = (i % 10) as u8 + b'0';
        i /= 10;
    }
    // a value wider than the field stays whole in its first digit, and C's char wraps
    *first = i.wrapping_add(u32::from(b'0')) as u8;
    Ok(usize::from(l))
}

/// The two digits of 0 to 99.
const PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

/// `append_uint32_var` (249-285): the decimal digits, none for 0.
fn append_var(out: &mut [u8], at: usize, i: u32) -> R<usize> {
    let mut b = [0u8; 10];
    let mut k = b.len();
    let mut i = i;
    while i >= 100 {
        k -= 2;
        b[k..k + 2].copy_from_slice(&PAIRS[(i % 100) as usize]);
        i /= 100;
    }
    if i >= 10 {
        k -= 2;
        b[k..k + 2].copy_from_slice(&PAIRS[i as usize]);
    } else if i != 0 || k != b.len() {
        k -= 1;
        b[k] = i as u8 + b'0';
    }
    let n = b.len() - k;
    out.get_mut(at..at + n)
        .ok_or(OOB_WRITE)?
        .copy_from_slice(&b[k..]);
    Ok(n)
}

/// `out[from..from + n]` again at `to`; what lies behind it there may change too (the
/// output is written front to back).
#[inline]
fn again(out: &mut [u8], from: usize, to: usize, n: usize) -> R<()> {
    if n <= 16
        && let Some(&b) = out.get(from..).and_then(|o| o.first_chunk::<16>())
        && let Some(d) = out.get_mut(to..).and_then(|o| o.first_chunk_mut::<16>())
    {
        *d = b;
        return Ok(());
    }
    if from + n > out.len() || to + n > out.len() {
        return Err(OOB_WRITE);
    }
    out.copy_within(from..from + n, to);
    Ok(())
}

/// `len + extra` as C's `int`, refused where it overflows.
#[inline]
fn int_sum(len: usize, extra: i64) -> R<i64> {
    let v = len as i64 + extra;
    if v > i64::from(i32::MAX) {
        return Err(CodecError::Undefined("signed overflow in a length check"));
    }
    Ok(v)
}

/// `decode_name` (1021-1208): the bytes of the name written at `out[at..]`, 0 at the end
/// of the names.
#[allow(clippy::too_many_lines)]
fn decode_name(
    d: &mut Decoder,
    out: &mut [u8],
    at: usize,
    name_len: usize,
    lc: &mut Vec<DLast>,
    toks: &mut Vec<DTok>,
    max_names: usize,
) -> R<usize> {
    let t0 = d.get_type(0);
    let cnum = lc.len();
    if cnum >= max_names {
        return Err(BAD);
    }
    let Some(t0) = t0 else { return Ok(0) };
    if usize::from(t0) >= d.max_tok * 16 {
        return Ok(0);
    }
    let dist = d.get_int(usize::from(t0)).ok_or(BAD)? as usize;
    if dist > cnum {
        return Err(BAD);
    }
    let pnum = cnum - dist;
    let nl = name_len as i64;

    if t0 == N_DUP {
        if pnum == cnum {
            return Err(BAD);
        }
        let p = lc[pnum];
        let plen = out[p.start..at]
            .iter()
            .position(|&b| b == 0)
            .ok_or(OOB_READ)?;
        if plen as i64 + 1 >= nl {
            return Err(BAD);
        }
        out.copy_within(p.start..=p.start + plen, at);
        lc.push(DLast { start: at, ..p });
        return Ok(plen + 1);
    }

    *out.get_mut(at).ok_or(OOB_WRITE)? = 0;
    let mut len = 0usize;
    // lc[cnum].last_ntok is 0 while the name is decoded: a name against itself sees none
    let (p_ntok, p_toks, p_start) = match lc.get(pnum) {
        Some(p) => (p.ntok, p.toks, p.start),
        None => (0, 0, 0),
    };
    // token 0 is no token of the name; its place keeps the numbering
    let first = toks.len();
    toks.push(DTok::default());
    for ntok in 1..MAX_TOKENS.min(d.max_tok) {
        let tok = d.get_type(ntok);
        let id = ntok << 4;
        let new = match tok {
            Some(N_CHAR) => {
                if len as i64 + 1 >= nl {
                    return Err(BAD);
                }
                let c = d.get_byte(id | usize::from(N_CHAR)).ok_or(BAD)?;
                out[at + len] = c;
                DTok {
                    ty: N_CHAR,
                    int: i32::from(c as i8),
                    len: 1,
                    has: HAS_INT,
                    ..DTok::default()
                }
            }
            Some(N_ALPHA) => {
                let len2 = d.get_alpha(ntok, out, at + len, name_len.saturating_sub(len))?;
                DTok {
                    ty: N_ALPHA,
                    int: len2 as i32,
                    str: len as i32,
                    len: len2 as u32,
                    has: HAS_INT | HAS_STR,
                    ..DTok::default()
                }
            }
            Some(N_DIGITS0) => {
                let vl = d.get_byte(id | usize::from(N_DZLEN)).ok_or(BAD)?;
                let v = d.get_int(id | usize::from(N_DIGITS0)).ok_or(BAD)?;
                if len as i64 + 20 + i64::from(vl) >= nl {
                    return Err(BAD);
                }
                DTok {
                    ty: N_DIGITS0,
                    int: v as i32,
                    str: i32::from(vl),
                    len: append_fixed(out, at + len, v, vl)? as u32,
                    has: HAS_INT | HAS_STR,
                    ..DTok::default()
                }
            }
            Some(N_DDELTA0) => {
                if ntok >= p_ntok {
                    return Err(BAD);
                }
                let dv = d.get_byte(id | usize::from(N_DDELTA0)).ok_or(BAD)?;
                let pt = toks[p_toks + ntok];
                let v = u32::from(dv).wrapping_add(pt.int()? as u32);
                let ps = pt.str()?;
                if int_sum(len, i64::from(ps) + 1)? >= nl {
                    return Err(BAD);
                }
                DTok {
                    ty: N_DIGITS0,
                    int: v as i32,
                    str: ps,
                    len: append_fixed(out, at + len, v, ps as u8)? as u32,
                    has: HAS_INT | HAS_STR,
                    ..DTok::default()
                }
            }
            Some(t @ (N_DIGITS | N_DDELTA)) => {
                let v = if t == N_DIGITS {
                    d.get_int(id | usize::from(N_DIGITS)).ok_or(BAD)?
                } else {
                    if ntok >= p_ntok {
                        return Err(BAD);
                    }
                    let dv = d.get_byte(id | usize::from(N_DDELTA)).ok_or(BAD)?;
                    u32::from(dv).wrapping_add(toks[p_toks + ntok].int()? as u32)
                };
                if len as i64 + 20 >= nl {
                    return Err(BAD);
                }
                DTok {
                    ty: N_DIGITS,
                    int: v as i32,
                    len: append_var(out, at + len, v)? as u32,
                    has: HAS_INT,
                    ..DTok::default()
                }
            }
            Some(N_NOP) => DTok {
                ty: N_NOP,
                ..DTok::default()
            },
            Some(N_MATCH) => {
                if ntok >= p_ntok {
                    return Err(BAD);
                }
                let pt = toks[p_toks + ntok];
                match pt.ty {
                    N_CHAR => {
                        if len as i64 + 1 >= nl {
                            return Err(BAD);
                        }
                        out[at + len] = pt.int()? as u8;
                    }
                    N_ALPHA => {
                        let pi = pt.int()?;
                        if pi < 0 || int_sum(len, i64::from(pi))? >= nl {
                            return Err(BAD);
                        }
                        let src = p_start + pt.str()? as usize;
                        let n = pi as usize;
                        if src + n > at + len {
                            return Err(CodecError::Undefined(
                                "match copy from bytes not yet written or overlapping",
                            ));
                        }
                        again(out, src, at + len, n)?;
                    }
                    N_DIGITS => {
                        if len as i64 + 20 >= nl {
                            return Err(BAD);
                        }
                        again(out, pt.at as usize, at + len, pt.len as usize)?;
                    }
                    N_DIGITS0 => {
                        if int_sum(len, i64::from(pt.str()?))? >= nl {
                            return Err(BAD);
                        }
                        again(out, pt.at as usize, at + len, pt.len as usize)?;
                    }
                    _ => return Err(BAD),
                }
                if pt.ty == N_ALPHA {
                    DTok {
                        str: len as i32,
                        ..pt
                    }
                } else {
                    pt
                }
            }
            // N_END, an elided end (the type stream ran out), or any other type
            _ => {
                if len as i64 + 1 >= nl {
                    return Err(BAD);
                }
                out[at + len] = 0;
                len += 1;
                lc.push(DLast {
                    start: at,
                    ntok,
                    toks: first,
                });
                return Ok(len);
            }
        };
        toks.push(DTok {
            at: (at + len) as u32,
            ..new
        });
        len += new.len as usize;
    }
    Err(BAD)
}

/// `tok3_decode_names` (1677-1832): the names, each ended by `\0`. The stream declares the
/// size; above `max_out` it is refused (ledger D15), and so is a token stream declared
/// over `8 * max_out + 64` bytes or all of them over `16 * max_out + 4096` (an encoder
/// writes at most 6 stream bytes per output byte).
///
/// # Errors
/// [`CodecError::Failed`] where C returns NULL, [`CodecError::TooLarge`] as above,
/// [`CodecError::Undefined`] where C's behaviour is undefined. An arith stream of the
/// X_EXT form (bzip2) decodes natively.
#[allow(clippy::too_many_lines)]
pub fn tok3_decode_names(input: &[u8], max_out: usize) -> R<Vec<u8>> {
    let sz = input.len();
    if sz > i32::MAX as usize {
        // C's int offset `o` would overflow on the way through
        return Err(CodecError::Undefined("input over INT_MAX"));
    }
    if sz < 9 {
        return Err(BAD);
    }
    let le = |k: usize| u32::from_le_bytes([input[k], input[k + 1], input[k + 2], input[k + 3]]);
    let ulen = le(0) as i32;
    if !(0..i32::MAX - 1024).contains(&ulen) {
        return Err(BAD);
    }
    if ulen as usize > max_out {
        return Err(CodecError::TooLarge);
    }
    let nreads = le(4) as i32;
    if nreads <= 0 || i64::from(nreads) > MAX_NAMES {
        return Err(BAD);
    }
    let use_arith = input[8] != 0;
    let max_names = nreads as usize + 1;
    let cap_one = max_out.saturating_mul(8).saturating_add(64);
    let cap_all = max_out.saturating_mul(16).saturating_add(4096);

    let mut space = SPACE.take().unwrap_or_default();
    space.bytes.clear();
    space.names.clear();
    space.toks.clear();
    let mut d = Decoder {
        desc: vec![ABSENT; MAX_TBLOCKS],
        bytes: std::mem::take(&mut space.bytes),
        max_tok: 1,
    };
    let mut total = 0usize;
    let mut tnum: i32 = -1;
    let mut o = 9u32;
    while (o as usize) < sz {
        let ttype = input[o as usize];
        o += 1;
        if ttype & 128 != 0 {
            tnum += 1;
            if tnum as usize >= MAX_TOKENS {
                return Err(BAD);
            }
            d.max_tok = tnum as usize + 1;
            let g = (tnum as usize) << 4;
            d.desc[g..g + 16].fill(ABSENT);
        }
        let dup_j = if ttype & 64 != 0 {
            if o as usize + 2 > sz {
                return Err(BAD);
            }
            let j = (usize::from(input[o as usize]) << 4) + usize::from(input[o as usize + 1]);
            o += 2;
            Some(j)
        } else {
            None
        };
        if ttype & 15 != 0 && ttype & 128 != 0 {
            d.desc[(tnum as usize) << 4] = DDesc {
                src: Src::Implicit(ttype & 15),
                len: nreads as usize,
                pos: 0,
            };
        }
        if tnum < 0 {
            return Err(BAD);
        }
        let i = ((tnum as usize) << 4) | usize::from(ttype & 15);
        if let Some(j) = dup_j {
            if j >= i || d.desc[j].src == Src::Absent {
                return Err(BAD);
            }
            d.desc[i] = DDesc {
                pos: 0,
                ..d.desc[j]
            };
            continue;
        }

        // uncompressed_size (1417-1427): the size after the length and the codec's byte
        let rest = &input[o as usize..];
        let (clen, nb) = var_get_u32(rest, 0, Some(rest.len()))?;
        let (sub_len, _) = var_get_u32(rest, nb + 1, Some(rest.len()))?;
        if sub_len >= i32::MAX as u32 {
            return Err(BAD);
        }
        let sub = sub_len as usize;
        total = total.saturating_add(sub);
        if sub > cap_one || total > cap_all {
            return Err(CodecError::TooLarge);
        }
        let payload = &rest[nb..];
        let v = if use_arith {
            arith_uncompress_to(payload, sub_len)?
        } else {
            rans_uncompress_to_4x16(payload, sub_len)?
        };
        if v.len() != sub {
            return Err(BAD);
        }
        let place = d.bytes.len();
        d.bytes.extend_from_slice(&v);
        d.desc[i] = DDesc {
            src: Src::Pool(place),
            len: sub,
            pos: 0,
        };
        // `o += clen + nb`, all in 32 bits (1792)
        let step = clen.wrapping_add(nb as u32);
        let (next, wrapped) = o.overflowing_add(step);
        if (wrapped || step == 0) && (next as usize) < sz {
            return Err(CodecError::Undefined(
                "stream length wraps the offset back: C re-reads its descriptors",
            ));
        }
        o = next;
    }

    // ulen + 1024 bytes "for easy coding in decode_name" (1815)
    let total_len = ulen as usize + 1024;
    let mut out = zeroed(total_len)?;
    let mut out_sz = 0usize;
    loop {
        let ret = decode_name(
            &mut d,
            &mut out,
            out_sz,
            total_len - out_sz,
            &mut space.names,
            &mut space.toks,
            max_names,
        )?;
        if ret == 0 {
            break;
        }
        out_sz += ret;
    }
    out.truncate(out_sz);
    space.bytes = d.bytes;
    // a hostile stream's room is not kept
    if space.toks.capacity() < 1 << 22 && space.bytes.capacity() < 1 << 24 {
        SPACE.set(Some(space));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Names of the Illumina kind, near each other, repeated, and some the beginning of
    /// others: the hash table finds what the trie finds.
    #[test]
    fn starts_or_trie() {
        let mut r = super::super::tests::Rng(20_274_207);
        let mut by_table = 0;
        for round in 0..300 {
            let n = 1 + r.below(400) as usize;
            let tiles = 1 + r.below(30);
            let long = 1 + r.below(5);
            let runs = 1 + r.below(3);
            let mut names: Vec<Vec<u8>> = Vec::new();
            for _ in 0..n {
                let name = match r.below(12) {
                    0 if !names.is_empty() => names[r.below(names.len() as u64) as usize].clone(),
                    1 if !names.is_empty() => {
                        // one digit less, or one more
                        let mut v = names[r.below(names.len() as u64) as usize].clone();
                        if r.below(2) == 0 && v.last().is_some_and(u8::is_ascii_digit) {
                            v.pop();
                        } else {
                            v.push(b'0' + r.below(10) as u8);
                        }
                        v
                    }
                    2 if round % 4 == 3 => b"odd.name_7".to_vec(),
                    3..8 if round % 4 == 1 => format!(
                        "V3000{}L{}C00{}R0_{}{}",
                        r.below(runs),
                        1 + r.below(4),
                        r.below(10),
                        r.below(tiles),
                        ["", ".x", "_y", "/1"][r.below(4) as usize],
                    )
                    .into_bytes(),
                    3 if round % 16 == 5 => Vec::new(),
                    _ => format!(
                        "M{}:7:FC{}:{}:{}:{}:{}",
                        r.below(runs) * 101,
                        r.below(runs),
                        1 + r.below(4),
                        1100 + r.below(tiles),
                        r.below(10u64.pow(long as u32)),
                        r.below(10u64.pow(long as u32)),
                    )
                    .into_bytes(),
                };
                names.push(name);
            }
            let mut blk = names.join(&0);
            blk.push(0);
            let quick = tok3_encode_names(&blk, 3, false);
            let mut at = 0;
            let places: Vec<(usize, usize)> = names
                .iter()
                .map(|n| {
                    at += n.len() + 1;
                    (at - n.len() - 1, n.len())
                })
                .collect();
            by_table += usize::from(Starts::new(&blk, &places).is_some());
            TRIE_ONLY.set(true);
            let trie = tok3_encode_names(&blk, 3, false);
            TRIE_ONLY.set(false);
            assert_eq!(quick, trie, "round {round}");
            assert_eq!(tok3_decode_names(&trie.unwrap(), blk.len()), Ok(blk));
        }
        assert!(by_table > 150);
    }

    #[test]
    fn digits_print_as_c() {
        let mut b = [b'x'; 12];
        assert_eq!(append_var(&mut b, 0, 0).unwrap(), 0);
        assert_eq!(append_var(&mut b, 0, 4_294_967_295).unwrap(), 10);
        assert_eq!(&b[..10], b"4294967295");
        assert_eq!(append_fixed(&mut b, 0, 7, 3).unwrap(), 3);
        assert_eq!(&b[..3], b"007");
        // a value wider than the field: C's char arithmetic wraps
        assert_eq!(append_fixed(&mut b, 0, 1234, 2).unwrap(), 2);
        assert_eq!(b[0], (123u32 + 48) as u8);
        assert_eq!(b[1], b'4');
        assert!(matches!(
            append_fixed(&mut b, 0, 1, 10),
            Err(CodecError::Undefined(_))
        ));
    }
}
