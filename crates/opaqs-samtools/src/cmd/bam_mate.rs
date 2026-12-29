//! `samtools fixmate` (bam_mate.c, the whole file but `bam_sanitize`, which lives in
//! `crate::sanitize` since `view -z` came first): mate coordinates, `TLEN`, mate flags,
//! `MQ`/`MC`, `ct` and `ms` tags of a name-grouped input; the base-modification tags
//! `MM`/`ML`/`MN` with `-M` (`fix_MM`, `trim_MM`, `delete_mod_tags`).
//!
//! * Threads (`-@`, ledger D13): accepted and ignored. `--write-index` is accepted and
//!   ignored, as in C (fixmate never indexes its output).
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d).
//! * An output that is the input is refused before it is opened (ledger D17 (f)).
//! * `trim_MM` works on the record's bytes as C's pointers do, including the steps where C
//!   leaves the tag layout (the `MN` branch of its tag walk does not step back over the key
//!   of the next tag). Where C would read or write outside the record's data, the record is
//!   refused (ledger D4): a truncated `MN` value at the end of the aux data, an `MM` string
//!   without its NUL at the end, an `ML` read past the data, a tag walk that grows past it.
//! * `errno`: the messages that print it after the record loop (`Couldn't write to output
//!   file`) show what C's last call left; the calls of this file that set it are modelled
//!   (`bam_aux_get` / `bam_aux_first` / `bam_aux_next` misses, `bam_aux_del` of a last tag,
//!   the sanitizer's tag loop, the reader's events, the header read's `ESPIPE`).
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::sanitize::{FIX_ALL, bam_sanitize, bam_sanitize_options};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::kstring::kputuw;
use opaqs_hts::log::Errno;
use opaqs_hts::mods::{BaseMod, ModState, bam_next_basemod, bam_parse_basemod};
use opaqs_hts::record::{
    BAM_CHARD_CLIP, BAM_CIGAR_STR, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR,
    BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1,
    skip_aux,
};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

/// `MD_MIN_QUALITY`.
const MD_MIN_QUALITY: u8 = 15;

/// Why a record is not processed: C fails (`-1`), or C would leave the record's data (ledger
/// D4; the message names the reason).
#[derive(Debug)]
pub(crate) enum Stop {
    Fail,
    Refuse(Vec<u8>),
}

/// The refusal text of a record C would read or write outside of.
fn refuse(b: &Bam1, what: &str) -> Stop {
    let mut m = b"Read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(b"': ");
    m.extend_from_slice(what.as_bytes());
    m.extend_from_slice(b" (samtools 1.25 reads or writes outside the record here); refused");
    Stop::Refuse(m)
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools fixmate <in.nameSrt.bam> <out.nameSrt.bam>\n\
Options:\n\
\x20 -r           Remove unmapped reads and secondary alignments\n\
\x20 -p           Disable FR proper pair check\n\
\x20 -c           Add template cigar ct tag\n\
\x20 -m           Add mate score tag\n\
\x20 -u           Uncompressed output\n\
\x20 -z, --sanitize FLAG[,FLAG]\n\
\x20              Sanitize alignment fields [defaults to all types]\n\
\x20 -M           Fix base modification tags (MM/ML/MN)\n\
\x20 --no-PG      do not add a PG line\n",
    );
    sam_global_opt_help(fp, "-.O..@-.");
    let _ = fp.write_all(
        b"\n\
As elsewhere in samtools, use '-' as the filename for stdin/stdout. The input\n\
file must be grouped by read name (e.g. sorted by name). Coordinated sorted\n\
input is not accepted.\n",
    );
}

// ------------------------------------------------------------------ aux helpers with errno

/// `bam_aux_del(b, s)`: 0, -1 for corrupt aux data (logged, `EINVAL`); removing the last
/// tag leaves `ENOENT` (sam.c `bam_aux_remove`).
pub(crate) fn aux_del(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, s: usize) -> i32 {
    match b.aux_remove(s, &mut cx.log) {
        Ok(Some(_)) => 0,
        Ok(None) => {
            cx.errno = Some(Errno::NoEnt);
            0
        }
        Err(()) => {
            cx.errno = Some(Errno::Inval);
            -1
        }
    }
}

/// `bam_aux_append(b, tag, type, len, data)`: -1 with `ENOMEM` when the record would grow
/// past `INT32_MAX`.
pub(crate) fn aux_append(
    cx: &mut Cx<'_, '_, '_>,
    b: &mut Bam1,
    tag: [u8; 2],
    typ: u8,
    data: &[u8],
) -> i32 {
    match b.aux_append(&tag, typ, data) {
        Ok(()) => 0,
        Err(e) => {
            cx.errno = Some(e);
            -1
        }
    }
}

/// `bam_aux_first(b)` (the `errno` of a miss is `ENOENT`).
fn aux_first(cx: &mut Cx<'_, '_, '_>, b: &Bam1) -> Option<usize> {
    let r = b.aux_first();
    if r.is_none() {
        cx.errno = Some(Errno::NoEnt);
    }
    r
}

/// `bam_aux_next(b, s)` on the record's data as it stands, `s` any offset (C's `skip_aux`
/// returns `end` for `s >= end`): `ENOENT` at the end, `EINVAL` (logged) for corrupt data.
fn aux_next(cx: &mut Cx<'_, '_, '_>, b: &Bam1, s: usize) -> Option<usize> {
    let end = b.data.len();
    match skip_aux(&b.data, s, end) {
        None => {
            let mut m = b"Corrupted aux data for read ".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(format!(" flag {}", b.core.flag).as_bytes());
            cx.log.error("bam_aux_next", m);
            cx.errno = Some(Errno::Inval);
            None
        }
        Some(next) => {
            if (end as i64) - (next as i64) <= 2 {
                cx.errno = Some(Errno::NoEnt);
                None
            } else {
                Some(next + 2)
            }
        }
    }
}

/// `bam_aux_update_int(b, tag, val)` (sam.c:4960): 0, or -1 (`EOVERFLOW`, `EINVAL`).
pub(crate) fn aux_update_int(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], val: i64) -> i32 {
    if val < i64::from(i32::MIN) || val > i64::from(u32::MAX) {
        cx.errno = Some(Errno::Overflow);
        return -1;
    }
    let (mut typ, mut sz): (u8, usize) = if val < i64::from(i16::MIN) {
        (b'i', 4)
    } else if val < i64::from(i8::MIN) {
        (b's', 2)
    } else if val < 0 {
        (b'c', 1)
    } else if val < i64::from(u8::MAX) {
        (b'C', 1)
    } else if val < i64::from(u16::MAX) {
        (b'S', 2)
    } else {
        (b'I', 4)
    };
    let found = match b.aux_get(&tag, &mut cx.log) {
        Ok(Some(s)) => Some(s),
        Ok(None) => {
            cx.errno = Some(Errno::NoEnt);
            None
        }
        Err(()) => {
            cx.errno = Some(Errno::Inval);
            return -1;
        }
    };
    let mut old_sz = 0usize;
    let s = if let Some(s) = found {
        old_sz = match b.data[s] {
            b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' => 4,
            _ => {
                cx.errno = Some(Errno::Inval);
                return -1;
            }
        };
        s
    } else {
        // a new tag at the end of the data
        if b.data.len() as u64 + 3 + sz as u64 > i32::MAX as u64 {
            cx.errno = Some(Errno::NoMem);
            return -1;
        }
        b.data.extend_from_slice(&tag);
        b.data.len()
    };
    if found.is_none() {
        b.data.push(0);
        b.data.resize(s + 1 + sz, 0);
    } else if old_sz < sz {
        // make room: shift the data behind the old value
        let from = s + 1 + old_sz;
        let grow = sz - old_sz;
        if b.data.len() as u64 + grow as u64 > i32::MAX as u64 {
            cx.errno = Some(Errno::NoMem);
            return -1;
        }
        let tail: Vec<u8> = b.data[from..].to_vec();
        b.data.truncate(from);
        b.data.resize(from + grow, 0);
        b.data.extend_from_slice(&tail);
    } else {
        // reuse the old space
        sz = old_sz;
        typ = if val < 0 { b"\0cs\0i" } else { b"\0CS\0I" }[old_sz];
    }
    b.data[s] = typ;
    let v = val.to_le_bytes();
    b.data[s + 1..s + 1 + sz].copy_from_slice(&v[..sz]);
    0
}

// ------------------------------------------------------------------ mate syncing

/// `bam_template_cigar(b1, b2, str)`: the `ct` tag on the read with the smaller position.
fn bam_template_cigar(cx: &mut Cx<'_, '_, '_>, b1: &mut Bam1, b2: &mut Bam1) {
    let (c1, c2) = (b1.core, b2.core);
    if c1.tid != c2.tid
        || c1.tid < 0
        || c1.pos < 0
        || c2.pos < 0
        || c1.flag & BAM_FUNMAP != 0
        || c2.flag & BAM_FUNMAP != 0
    {
        return; // coordinateless or not on the same chr; skip
    }
    let (b1, b2) = if c1.pos > c2.pos { (b2, b1) } else { (b1, b2) };
    let mut s: Vec<u8> = Vec::new();
    s.push(if b1.core.flag & BAM_FREAD1 != 0 {
        b'1'
    } else {
        b'2'
    });
    s.push(if b1.core.flag & BAM_FREVERSE != 0 {
        b'R'
    } else {
        b'F'
    });
    for c in b1.cigar() {
        s.extend_from_slice((c >> 4).to_string().as_bytes());
        s.push(BAM_CIGAR_STR[(c & 0xf) as usize]);
    }
    let end = b1.endpos();
    // kputw(int): the difference cut to int
    s.extend_from_slice(((b2.core.pos - end) as i32).to_string().as_bytes());
    s.push(b'T');
    s.push(if b2.core.flag & BAM_FREAD1 != 0 {
        b'1'
    } else {
        b'2'
    });
    s.push(if b2.core.flag & BAM_FREVERSE != 0 {
        b'R'
    } else {
        b'F'
    });
    for c in b2.cigar() {
        s.extend_from_slice((c >> 4).to_string().as_bytes());
        s.push(BAM_CIGAR_STR[(c & 0xf) as usize]);
    }
    if let Some(d) = cx.aux_get(b1, *b"ct") {
        aux_del(cx, b1, d);
    }
    if let Some(d) = cx.aux_get(b2, *b"ct") {
        aux_del(cx, b2, d);
    }
    s.push(0);
    aux_append(cx, b1, *b"ct", b'Z', &s);
}

/// `sync_unmapped_pos_inner(src, dest)`.
fn sync_unmapped_pos_inner(src: &Bam1, dest: &mut Bam1) {
    if dest.core.flag & BAM_FUNMAP != 0 && src.core.flag & BAM_FUNMAP == 0 {
        // the unmapped read gets the RNAME and POS of its mapped mate
        dest.core.tid = src.core.tid;
        dest.core.pos = src.core.pos;
    }
}

/// `sync_mate_inner(src, dest)`.
fn sync_mate_inner(src: &Bam1, dest: &mut Bam1) {
    dest.core.mtid = src.core.tid;
    dest.core.mpos = src.core.pos;
    if src.core.flag & BAM_FREVERSE != 0 {
        dest.core.flag |= BAM_FMREVERSE;
    } else {
        dest.core.flag &= !BAM_FMREVERSE;
    }
    if src.core.flag & BAM_FUNMAP != 0 {
        dest.core.flag |= BAM_FMUNMAP;
    }
}

/// `plausibly_properly_paired(a, b)`; `Err` where C's `assert(a->core.tid >= 0)` fails.
fn plausibly_properly_paired(a: &Bam1, b: &Bam1) -> Result<bool, Stop> {
    if a.core.flag & BAM_FUNMAP != 0 || b.core.flag & BAM_FUNMAP != 0 {
        return Ok(false);
    }
    if a.core.tid < 0 {
        let mut m = b"Read '".to_vec();
        m.extend_from_slice(a.qname());
        m.extend_from_slice(
            b"': it is flagged as mapped but has no reference (samtools 1.25 stops here with \
              the failed assertion `a->core.tid >= 0`); refused",
        );
        return Err(Stop::Refuse(m));
    }
    if a.core.tid != b.core.tid {
        return Ok(false);
    }
    let a_pos = if a.core.flag & BAM_FREVERSE != 0 {
        a.endpos()
    } else {
        a.core.pos
    };
    let b_pos = if b.core.flag & BAM_FREVERSE != 0 {
        b.endpos()
    } else {
        b.core.pos
    };
    let (first, second) = if a_pos > b_pos { (b, a) } else { (a, b) };
    Ok(first.core.flag & BAM_FREVERSE == 0 && second.core.flag & BAM_FREVERSE != 0)
}

/// `bam_format_cigar(b, str)`, appended to `s`: `*` for no CIGAR.
fn format_cigar(b: &Bam1, s: &mut Vec<u8>) {
    if b.core.n_cigar == 0 {
        s.push(b'*');
    }
    for c in b.cigar_ops() {
        kputuw(c >> 4, s);
        s.push(BAM_CIGAR_STR[(c & 0xf) as usize]);
    }
}

/// `sync_mq_mc(src, dest)`: `MQ` from a mapped `src`, `MC` when either is mapped. (C
/// ignores the results of the two appends.)
fn sync_mq_mc(cx: &mut Cx<'_, '_, '_>, src: &Bam1, dest: &mut Bam1) {
    if src.core.flag & BAM_FUNMAP == 0 {
        // copy the mate's mapping quality
        let mq = u32::from(src.core.qual);
        if let Some(d) = cx.aux_get(dest, *b"MQ") {
            aux_del(cx, dest, d);
        }
        aux_append(cx, dest, *b"MQ", b'i', &mq.to_le_bytes());
    }
    // copy the mate's cigar if either read is mapped
    if src.core.flag & BAM_FUNMAP == 0 || dest.core.flag & BAM_FUNMAP == 0 {
        if let Some(d) = cx.aux_get(dest, *b"MC") {
            aux_del(cx, dest, d);
        }
        // bam_aux_append of the text, written in its place
        let len = dest.data.len();
        dest.data.extend_from_slice(b"MCZ");
        format_cigar(src, &mut dest.data);
        dest.data.push(0);
        if dest.data.len() > i32::MAX as usize {
            dest.data.truncate(len);
            cx.errno = Some(Errno::NoMem);
        }
    }
}

/// `sync_mate(a, b)`.
fn sync_mate(cx: &mut Cx<'_, '_, '_>, a: &mut Bam1, b: &mut Bam1) {
    sync_unmapped_pos_inner(a, b);
    sync_unmapped_pos_inner(b, a);
    sync_mate_inner(a, b);
    sync_mate_inner(b, a);
    sync_mq_mc(cx, a, b);
    sync_mq_mc(cx, b, a);
}

/// `calc_mate_score(b)`: the qualities of at least `MD_MIN_QUALITY`, summed in `uint32_t`.
fn calc_mate_score(b: &Bam1) -> u32 {
    let qo = b.qual_offset();
    let n = usize::try_from(b.core.l_qseq).unwrap_or(0);
    b.data[qo..qo + n]
        .iter()
        .filter(|&&q| q >= MD_MIN_QUALITY)
        .fold(0u32, |s, &q| s.wrapping_add(u32::from(q)))
}

/// `add_mate_score(src, dest)` with `score` = `calc_mate_score(src)`: -1 when the tag
/// cannot be added.
fn add_mate_score(cx: &mut Cx<'_, '_, '_>, score: u32, dest: &mut Bam1) -> i32 {
    if let Some(d) = cx.aux_get(dest, *b"ms") {
        aux_del(cx, dest, d);
    }
    aux_append(cx, dest, *b"ms", b'i', &score.to_le_bytes())
}

/// Two records of one slice, mutably.
fn two_mut(v: &mut [Bam1], i: usize, j: usize) -> (&mut Bam1, &mut Bam1) {
    assert_ne!(i, j);
    if i < j {
        let (a, b) = v.split_at_mut(j);
        (&mut a[i], &mut b[0])
    } else {
        let (a, b) = v.split_at_mut(i);
        (&mut b[0], &mut a[j])
    }
}

// ------------------------------------------------------------------ base modifications

/// A C `long` of this build: 64 bits (LP64, Linux); 32 bits in the test-only model of the
/// Windows reference (ledger D5 (e)).
fn long_wrap(v: i128) -> i64 {
    if cfg!(feature = "model-win32-long") {
        i64::from(v as i32)
    } else {
        v as i64
    }
}

fn long_max() -> i128 {
    if cfg!(feature = "model-win32-long") {
        i128::from(i32::MAX)
    } else {
        i128::from(i64::MAX)
    }
}

/// A byte of the record's data at `i`, or the refusal C's read outside it gets.
fn at(b: &Bam1, i: usize, what: &str) -> Result<u8, Stop> {
    b.data.get(i).copied().ok_or_else(|| refuse(b, what))
}

/// `b->data[i] = v` inside the record's data, or the refusal C's write outside it gets.
fn put(b: &mut Bam1, i: usize, v: u8, what: &str) -> Result<(), Stop> {
    if i >= b.data.len() {
        return Err(refuse(b, what));
    }
    b.data[i] = v;
    Ok(())
}

/// `memmove(data + to, data + from, len)` inside the record's data, or the refusal.
fn move_bytes(b: &mut Bam1, from: usize, len: usize, to: usize, what: &str) -> Result<(), Stop> {
    if from + len > b.data.len() || to + len > b.data.len() {
        return Err(refuse(b, what));
    }
    b.data.copy_within(from..from + len, to);
    Ok(())
}

/// `strtol(p, &end, 10)` over the record's data: (value, end); a value out of range of
/// `long` sets `ERANGE`, as glibc's (and the UCRT's) `strtol` does. The scan reads up to the
/// first byte that ends it; a scan that would run past the data is refused.
fn strtol_at(cx: &mut Cx<'_, '_, '_>, b: &Bam1, p: usize) -> Result<(i64, usize), Stop> {
    const W: &str = "its MM tag has no NUL inside the record";
    let mut i = p;
    while matches!(at(b, i, W)?, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if matches!(at(b, i, W)?, b'+' | b'-') {
        neg = at(b, i, W)? == b'-';
        i += 1;
    }
    let start = i;
    let mut v: i128 = 0;
    while at(b, i, W)?.is_ascii_digit() {
        v = (v * 10 + i128::from(b.data[i] - b'0')).min(long_max() + 2);
        i += 1;
    }
    if i == start {
        return Ok((0, p));
    }
    if (!neg && v > long_max()) || (neg && v > long_max() + 1) {
        cx.errno = Some(Errno::Range);
    }
    let v = if neg { -v } else { v };
    Ok((v.clamp(-long_max() - 1, long_max()) as i64, i))
}

/// `toupper` / `islower` of the C locale.
fn c_toupper(c: u8) -> u8 {
    c.to_ascii_uppercase()
}

/// What `get_mod_info` finds: the type bytes of `MM`, `ML`, `MN`, `MN` as an int (-1 if
/// absent or not an integer) and the 5'/3' hard clips.
struct ModInfo {
    mm: Option<usize>,
    ml: Option<usize>,
    mn: Option<usize>,
    mni: i32,
    end5: i32,
    end3: i32,
}

/// `find_tags(b, "MM", .., "ML", .., "MN", ..)`: the last of each in one pass, the draft
/// lower-case names (`Mm`, `Ml`, `Mn`) turned into upper case.
fn find_tags(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1) -> [Option<usize>; 3] {
    let mut t = [None; 3];
    let keys = *b"MLN";
    let mut aux = aux_first(cx, b);
    while let Some(a) = aux {
        if b.data[a - 2] == b'M' {
            let k = b.data[a - 1];
            if let Some(i) = keys.iter().position(|&x| x == c_toupper(k)) {
                t[i] = Some(a);
                if k.is_ascii_lowercase() {
                    b.data[a - 1] = keys[i];
                }
            }
        }
        aux = aux_next(cx, b, a);
    }
    t
}

/// `hard_clips(b, &end5, &end3)`.
fn hard_clips(b: &Bam1) -> (i32, i32) {
    let cig = b.cigar();
    let n = cig.len();
    let (mut l, mut r, mut nh) = (0i32, 0i32, 0usize);
    if n > 0 && cig[0] & 0xf == BAM_CHARD_CLIP {
        l = (cig[0] >> 4) as i32;
        nh = 1;
    }
    if n > nh && cig[n - 1] & 0xf == BAM_CHARD_CLIP {
        r = (cig[n - 1] >> 4) as i32;
    }
    if b.core.flag & BAM_FREVERSE != 0 {
        (r, l)
    } else {
        (l, r)
    }
}

/// `get_mod_info(b, ...)`.
fn get_mod_info(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1) -> Result<ModInfo, Stop> {
    let [mm, ml, mn] = find_tags(cx, b);
    let mni = match mn {
        Some(s) => {
            // bam_aux2i with errno saved and restored: EINVAL (not an integer) is -1
            let size = match b.data[s] {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' => 4,
                _ => 0,
            };
            if size == 0 {
                -1
            } else {
                if s + 1 + size > b.data.len() {
                    return Err(refuse(b, "its MN tag ends past the end of the record"));
                }
                opaqs_hts::record::bam_aux2i(&b.data, s) as i32
            }
        }
        None => -1,
    };
    let (end5, end3) = if mm.is_some() { hard_clips(b) } else { (0, 0) };
    Ok(ModInfo {
        mm,
        ml,
        mn,
        mni,
        end5,
        end3,
    })
}

/// `delete_mod_tags(b)`: drop `MM`, `Mm`, `ML`, `Ml`, `MN` in one pass.
fn delete_mod_tags(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1) {
    let l = b.data.len();
    let mut tag = aux_first(cx, b);
    let mut to = tag;
    while let Some(t) = tag {
        let next = aux_next(cx, b, t);
        let (k0, k1) = (b.data[t - 2], b.data[t - 1]);
        if k0 == b'M' && matches!(k1, b'M' | b'm' | b'L' | b'l' | b'N') {
            // skip
        } else {
            let end = next.unwrap_or(l + 2);
            let dst = to.expect("set with tag");
            if t != dst {
                b.data.copy_within(t - 2..end - 2, dst - 2);
            }
            to = Some(dst + (end - t));
        }
        tag = next;
    }
    if let Some(t) = to {
        b.data.truncate(t - 2);
    }
}

/// `seq_nt16_table[c]`.
fn nt16(c: u8) -> usize {
    usize::from(opaqs_hts::realn::seq_nt16_table(c))
}

/// The complement of a 4-bit base code (htslib's `seqi_rc`, sam_mods.c 216).
const NT16_COMP: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// The reasons of the refusals of `trim_MM` (ledger D4).
const W: &str = "its MM tag has no NUL inside the record";
const W_WALK: &str = "its tags are rewritten past the end of the record";

/// The result of [`spec_trim`]: the new MM text (without its NUL), the new ML values, and
/// where the old MM's NUL and the old ML array's end lay.
struct SpecTrim {
    mm: Vec<u8>,
    ml: Vec<u8>,
    old_nul: usize,
    old_ml_end: usize,
}

/// One MM entry as the SAM tags specification writes it: base, strand, one or more codes
/// (letters, or one ChEBI number), an optional `.`/`?`, then zero or more `,skip`.
struct MmEntry {
    /// the text from the base to the end of the mode (`C+mh?`)
    head: Vec<u8>,
    base: u8,
    /// the number of codes: ML holds this many values per position
    ncodes: usize,
    /// the skip counts as written (their text) and as numbers
    deltas: Vec<(Vec<u8>, u64)>,
}

/// Decimal digits as htslib's `hts_str2uint(.., 31, ..)` takes them: at least one digit (any
/// leading zeros), a value of at most 2^31-1; `None` otherwise.
fn uint31(d: &[u8]) -> Option<u64> {
    if d.is_empty() {
        return None;
    }
    let mut v: u64 = 0;
    for &c in d {
        v = v * 10 + u64::from(c - b'0');
        if v > 0x7fff_ffff {
            return None;
        }
    }
    Some(v)
}

/// MM as the specification writes it and htslib accepts it (`bam_parse_basemod2`,
/// sam_mods.c 236-447), or `None` (then C's own trimming runs, as before). How the
/// positions are counted (an `N` entry counts every base) is [`spec_trim`]'s.
fn parse_mm(s: &[u8]) -> Option<Vec<MmEntry>> {
    let mut out = Vec::new();
    let mut i = 0;
    let mut ncodes_all = 0usize;
    while i < s.len() {
        let start = i;
        let base = s[i];
        if !b"ACGTUN".contains(&base) {
            return None;
        }
        i += 1;
        if !matches!(s.get(i), Some(b'+' | b'-')) {
            return None;
        }
        i += 1;
        let c0 = i;
        let ncodes = if s.get(i).is_some_and(u8::is_ascii_digit) {
            while s.get(i).is_some_and(u8::is_ascii_digit) {
                i += 1;
            }
            // a ChEBI code is read in 31 bits (hts_str2uint, sam_mods.c 299)
            uint31(&s[c0..i])?;
            1
        } else {
            while s.get(i).is_some_and(u8::is_ascii_lowercase) {
                i += 1;
            }
            i - c0
        };
        if ncodes == 0 || i == c0 {
            return None;
        }
        if matches!(s.get(i), Some(b'.' | b'?')) {
            i += 1;
        }
        let head = s[start..i].to_vec();
        let mut deltas = Vec::new();
        while s.get(i) == Some(&b',') {
            i += 1;
            let d0 = i;
            while s.get(i).is_some_and(u8::is_ascii_digit) {
                i += 1;
            }
            // each skip in 31 bits too (sam_mods.c 341, 377, 540-542)
            let txt = s[d0..i].to_vec();
            let v = uint31(&txt)?;
            deltas.push((txt, v));
        }
        if s.get(i) != Some(&b';') {
            return None;
        }
        i += 1;
        // fewer than 256 codes over the whole tag (`++mod_num >= MAX_BASE_MOD`, sam_mods.c
        // 400, MAX_BASE_MOD 256)
        ncodes_all += ncodes;
        if ncodes_all >= 256 {
            return None;
        }
        out.push(MmEntry {
            head,
            base,
            ncodes,
            deltas,
        });
    }
    Some(out)
}

/// Whether the record carries each of MM/Mm, ML/Ml and MN/Mn at most once (the draft
/// names count with the final ones: C's find_tags renames them); `None` when its tags
/// cannot be walked.
fn mod_tags_once(b: &Bam1) -> Option<bool> {
    let d = &b.data;
    let mut t = b.aux_offset();
    let mut seen = [0u32; 3];
    while t < d.len() {
        let name = d.get(t..t + 2)?;
        let typ = *d.get(t + 2)?;
        let v = t + 3;
        let size = match typ {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => d.get(v..)?.iter().position(|&c| c == 0)? + 1,
            b'B' => {
                let sub = *d.get(v)?;
                let n = u32::from_le_bytes(d.get(v + 1..v + 5)?.try_into().ok()?) as usize;
                let w = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                5 + n.checked_mul(w)?
            }
            _ => return None,
        };
        if name[0] == b'M' {
            match name[1] {
                b'M' | b'm' => seen[0] += 1,
                b'L' | b'l' => seen[1] += 1,
                b'N' | b'n' => seen[2] += 1,
                _ => {}
            }
        }
        t = v + size;
    }
    Some(seen.iter().all(|&n| n <= 1))
}

/// `trim_MM` done as the specification means it, for a valid MM/ML (ML absent, or `B:C`
/// with exactly one value per position per code; every position inside the primary's
/// bases of its kind, counted in the read's original orientation, every base for `N`). The
/// positions in the clipped-off bases go with their ML values; an entry that keeps none
/// keeps its head (`C+m;`). The bytes are C's where samtools 1.25 is right: the first kept
/// skip is printed again when a 5' clip counted bases of its kind (`%ld`), every other
/// kept skip keeps its text.
///
/// What it fixes in samtools 1.25 (bam_mate.c 624-708): the head is copied up to the next
/// `,` (through the `;` of an entry without positions, into the next entry or to the NUL);
/// every position moves one ML value whatever the number of codes; when the first
/// position after the 5' clip lies in the 3' clip, that position is kept (shrunk), so that
/// the validation then deletes all base-modification tags; a reverse primary's bases are
/// counted in its stored orientation; and an `N` entry counts the N bases only.
fn spec_trim(
    pre: &Bam1,
    cur: &Bam1,
    mm: usize,
    ml: Option<usize>,
    ml_present: bool,
    end5: i32,
    end3: i32,
) -> Option<SpecTrim> {
    // valid: MM of type Z, an ML that is absent or B:C (one of another type is not
    // "absent": htslib rejects it, sam_mods.c 261-265), each of MM/Mm, ML/Ml and MN/Mn at
    // most once (SAM allows a tag once; C's find_tags keeps the last of each)
    if *cur.data.get(mm)? != b'Z' || (ml_present && ml.is_none()) || !mod_tags_once(cur)? {
        return None;
    }
    let rest = cur.data.get(mm + 1..)?;
    let nul = rest.iter().position(|&c| c == 0)?;
    let entries = parse_mm(&rest[..nul])?;
    // the counts in the read's original orientation, as htslib reads MM (sam_mods.c 361,
    // 472): a reverse primary's stored SEQ is read back to front and complemented (C counts
    // the stored SEQ from its start, bam_mate.c 624-630, which is right on the forward
    // strand only); bases [0, end5) and [0, l_qseq - end3) of that orientation
    let seq = pre.seq_offset();
    let l = usize::try_from(pre.core.l_qseq).ok()?;
    let rev = pre.core.flag & BAM_FREVERSE != 0;
    let base_at = |i: usize| -> Option<usize> {
        let i = if rev { l - 1 - i } else { i };
        let c = *pre.data.get(seq + (i >> 1))?;
        let b = usize::from((c >> ((!i & 1) << 2)) & 0xf);
        Some(if rev { usize::from(NT16_COMP[b]) } else { b })
    };
    let e5 = usize::try_from(end5).ok()?;
    let e3 = usize::try_from(end3).ok()?;
    if e5 + e3 > l {
        return None;
    }
    let (mut c5, mut c3, mut all) = ([0u64; 16], [0u64; 16], [0u64; 16]);
    for i in 0..l {
        let b = base_at(i)?;
        if i < e5 {
            c5[b] += 1;
        }
        if i < l - e3 {
            c3[b] += 1;
        }
        all[b] += 1;
    }
    // an N entry counts every base (htslib: "all bases count as N for base mods",
    // sam_mods.c 209); C counts the N bases only
    c5[15] = e5 as u64;
    c3[15] = (l - e3) as u64;
    all[15] = l as u64;
    // ML: absent, or B:C with exactly the values the positions need
    let need: u64 = entries
        .iter()
        .map(|e| e.deltas.len() as u64 * e.ncodes as u64)
        .sum();
    let (ml_vals, old_ml_end) = match ml {
        Some(m) => {
            let n = u32::from_le_bytes(cur.data.get(m + 2..m + 6)?.try_into().ok()?);
            if u64::from(n) != need {
                return None;
            }
            let end = m + 6 + n as usize;
            (cur.data.get(m + 6..end)?.to_vec(), end)
        }
        None => (Vec::new(), 0),
    };
    let mut new_mm = Vec::new();
    let mut new_ml = Vec::new();
    let mut ml_off = 0usize;
    for e in &entries {
        let f = nt16(e.base);
        let (lo, hi) = (c5[f], c3[f]);
        new_mm.extend_from_slice(&e.head);
        let mut p: u64 = 0;
        let mut first = true;
        for (k, (txt, d)) in e.deltas.iter().enumerate() {
            // the index of this position among the bases of its kind (and the previous one)
            let prev = p;
            p = if k == 0 { *d } else { p.checked_add(d + 1)? };
            if p >= all[f] {
                return None; // the input is inconsistent: C's trimming as before
            }
            if (lo..hi).contains(&p) {
                new_mm.push(b',');
                // C prints the first skip after a 5' clip again (`%ld`) from its shrink
                // branch, which runs only while its skip loop still goes: the first
                // position, or a previous position before `lo - 1`. After a position at
                // exactly `lo - 1` the skip loop has ended and the copy loop copies the
                // skip as written (`00` stays `00`; the number is the same)
                if first && lo > 0 && (k == 0 || prev + 1 < lo) {
                    new_mm.extend_from_slice((p - lo).to_string().as_bytes());
                } else {
                    // the skip from the previous kept position (or from the start), as
                    // written
                    new_mm.extend_from_slice(txt);
                }
                first = false;
                if ml.is_some() {
                    let a = ml_off + k * e.ncodes;
                    new_ml.extend_from_slice(ml_vals.get(a..a + e.ncodes)?);
                }
            }
        }
        new_mm.push(b';');
        ml_off += e.deltas.len() * e.ncodes;
    }
    if new_mm.len() > nul {
        return None;
    }
    Some(SpecTrim {
        mm: new_mm,
        ml: new_ml,
        old_nul: mm + 1 + nul,
        old_ml_end,
    })
}

/// `trim_MM(pre, cur, end5, end3, MM, ML, MN)`: the base modifications of the clipped-off
/// bases removed from `MM`/`ML`, using the primary record `pre` as the guide; the tags are
/// then rewritten in place and `MN` dropped (it is set again by the caller).
///
/// C copies one ML value per MM delta it keeps; when MM has more deltas than ML values (a
/// modification without positions makes C step over its NUL; bam_mate.c:643-648) it copies
/// bytes from behind the ML array, up to `data[l_data]`, a byte outside the record. Such a
/// byte is unknown: it is taken as `oob` here, and the returned flag says whether one was
/// read. The caller runs the step with two different values and refuses only when the
/// results differ (see `fix_mm`). Every other read outside the record decides C's control
/// flow and stays refused.
#[allow(clippy::too_many_arguments)]
fn trim_mm(
    cx: &mut Cx<'_, '_, '_>,
    pre: &Bam1,
    cur: &mut Bam1,
    end5: i32,
    end3: i32,
    mm: usize,
    ml_in: Option<usize>,
    oob: u8,
) -> Result<bool, Stop> {
    const W_ML: &str = "its ML tag is read past the end of the record";
    let mut used_oob = false;
    let mut ml_value = |cur: &Bam1, i: usize| -> u8 {
        cur.data.get(i).copied().unwrap_or_else(|| {
            used_oob = true;
            oob
        })
    };
    // count the bases
    let mut counts5 = [0i32; 16];
    let seq = pre.seq_offset();
    let seqi = |i: i32| -> Result<usize, Stop> {
        let i = i as usize;
        let c = at(
            pre,
            seq + (i >> 1),
            "its primary's SEQ is read past the record",
        )?;
        Ok(usize::from((c >> ((!i & 1) << 2)) & 0xf))
    };
    let mut i = 0i32;
    while i < end5 {
        counts5[seqi(i)?] += 1;
        i += 1;
    }
    let mut counts3 = counts5;
    while i < pre.core.l_qseq.wrapping_sub(end3) {
        counts3[seqi(i)?] += 1;
        i += 1;
    }
    // "p" is the position in pre, "q" in cur
    let mut ml: Option<usize> = None;
    let mut mlp: usize = 0;
    if let Some(m) = ml_in
        && cur.data[m] == b'B'
        && at(cur, m + 1, W_ML)? == b'C'
    {
        ml = Some(m);
        mlp = m + 6;
    }
    let mut mmq = mm + 1;
    let mut mlq = mlp;
    let mut mmp = mm + 1;
    // ledger D17 (MM trimming fixed): a valid MM/ML is trimmed as the SAM tags
    // specification means, and in C's bytes wherever samtools 1.25 is right
    let fixed = match spec_trim(pre, cur, mm, ml, ml_in.is_some(), end5, end3) {
        Some(t) => {
            cur.data[mm + 1..mm + 1 + t.mm.len()].copy_from_slice(&t.mm);
            mmq = mm + 1 + t.mm.len();
            mmp = t.old_nul;
            if let Some(m) = ml {
                cur.data[m + 6..m + 6 + t.ml.len()].copy_from_slice(&t.ml);
                mlq = m + 6 + t.ml.len();
                mlp = t.old_ml_end;
            }
            true
        }
        None => false,
    };
    while !fixed && at(cur, mmp, W)? != 0 {
        let fundamental = nt16(cur.data[mmp]);
        while at(cur, mmp, W)? != 0 && cur.data[mmp] != b',' {
            put(cur, mmq, cur.data[mmp], W)?;
            mmq += 1;
            mmp += 1;
        }
        if cur.data[mmp] != 0 {
            put(cur, mmq, cur.data[mmp], W)?;
            mmq += 1;
            mmp += 1;
        }
        // now on the comma separated list of MM and the BC array of ML: skip
        let mut n: i32 = 0;
        while at(cur, mmp, W)? != b';' && n < counts5[fundamental] {
            let (delta, endptr) = strtol_at(cx, cur, mmp)?;
            let left5 = i64::from(counts5[fundamental]) - i64::from(n);
            if left5 > delta {
                // skip the entire delta in MM and ML
                n = long_wrap(i128::from(n) + i128::from(long_wrap(i128::from(delta) + 1))) as i32;
                if ml.is_some() {
                    mlp += 1;
                }
            } else if counts3[fundamental] > counts5[fundamental] {
                // shrink delta, writing MM; ML is unchanged
                let num = long_wrap(i128::from(delta) - i128::from(left5)).to_string();
                for &c in num.as_bytes() {
                    put(cur, mmq, c, W)?;
                    mmq += 1;
                }
                put(cur, mmq, cur.data[endptr], W)?;
                mmq += 1;
                n = long_wrap(i128::from(n) + i128::from(long_wrap(i128::from(delta) + 1))) as i32;
                if ml.is_some() {
                    let v = ml_value(cur, mlp);
                    put(cur, mlq, v, W_ML)?;
                    mlq += 1;
                    mlp += 1;
                }
            } else {
                // the next base mod is on the boundary of the 3' clip point
                break;
            }
            mmp = endptr;
            if cur.data[mmp] != b',' {
                break;
            }
            mmp += 1;
        }
        // copy
        while at(cur, mmp, W)? != b';' && n < counts3[fundamental] {
            let (delta, endptr) = strtol_at(cx, cur, mmp)?;
            if i64::from(counts3[fundamental]) - i64::from(n) > delta {
                // copy the entire delta in MM and ML, including [,;]
                let len = endptr - mmp + 1;
                move_bytes(cur, mmp, len, mmq, W)?;
                mmq += len;
                n = long_wrap(i128::from(n) + i128::from(long_wrap(i128::from(delta) + 1))) as i32;
                if ml.is_some() {
                    let v = ml_value(cur, mlp);
                    put(cur, mlq, v, W_ML)?;
                    mlq += 1;
                    mlp += 1;
                }
            } else {
                // the next mod is in the 3' cut-off, so MM/ML can end now
                n = counts3[fundamental];
                if ml.is_some() {
                    mlp += 1;
                }
            }
            mmp = endptr;
            if cur.data[mmp] != b',' {
                break;
            }
            mmp += 1;
        }
        // skip
        while at(cur, mmp, W)? != 0 && cur.data[mmp] != b';' {
            while at(cur, mmp, W)? != 0 && cur.data[mmp] != b',' && cur.data[mmp] != b';' {
                mmp += 1;
            }
            if cur.data[mmp] == b',' {
                mmp += 1;
            }
            if ml.is_some() {
                mlp += 1;
            }
        }
        put(cur, mmq - 1, b';', W)?; // replaces , with ; if clipping right
        if cur.data[mmp] != 0 {
            mmp += 1;
        }
    }
    mmp += 1; // skip the NUL
    put(cur, mmq, 0, W)?;
    mmq += 1;
    // adjust the length of the ML B array
    if let Some(m) = ml {
        if m + 6 > cur.data.len() {
            return Err(refuse(cur, W_ML));
        }
        let n = (mlq - (m + 6)) as u32;
        cur.data[m + 2..m + 6].copy_from_slice(&n.to_le_bytes());
    }
    // the starts of the tags (with their names)
    let mm_t = mm - 2;
    let ml_t = ml.map(|m| m - 2);
    // walk through the tags, taking up any gaps
    let tag_end = cur.data.len();
    let mut tag: Option<usize> = Some(cur.aux_offset());
    let mut to = cur.aux_offset();
    while let Some(t) = tag {
        if t >= tag_end {
            break;
        }
        let t0 = cur.data[t];
        let t1 = if t0 == b'M' {
            at(cur, t + 1, W_WALK)?
        } else {
            0
        };
        if t0 == b'M' && (t1 == b'M' || t1 == b'm') {
            // slow but easy
            let len = mmq - mm_t;
            move_bytes(cur, mm_t, len, to, W_WALK)?;
            to += len;
            tag = Some(mmp);
        } else if t0 == b'M' && (t1 == b'L' || t1 == b'l') {
            match ml_t {
                Some(m) => {
                    let len = mlq - m;
                    move_bytes(cur, m, len, to, W_WALK)?;
                    to += len;
                    tag = Some(mlp);
                }
                // ML was not B,C: C's ML and MLp are NULL and the walk ends here
                None => tag = None,
            }
        } else if t0 == b'M' && t1 == b'N' {
            // dropped (the caller adds it again, last). Ledger D17 (MM trimming fixed): C
            // does not step back over the next key (`tag = bam_aux_next(cur, tag+2)`,
            // bam_mate.c 753), so an MN with a tag after it lands the walk on that tag's
            // type byte and the record is written damaged; for a valid MM/ML (trimmed as the
            // specification means) the walk goes on at the next tag, as C's own comment
            // means (the other tags keep their order). An MM the specification does not
            // allow keeps C's trimming whole, this step included (C's ML reads past the
            // array can take the MN's bytes, so the two cannot be told apart). An MN that is
            // the last tag ends the walk in both
            tag = aux_next(cx, cur, t + 2);
            if fixed {
                tag = Some(tag.map_or(tag_end, |x| x - 2));
            }
        } else {
            let from = t;
            let next = aux_next(cx, cur, t + 2).map_or(tag_end, |x| x - 2);
            move_bytes(cur, from, next - from, to, W_WALK)?;
            to += next - from;
            tag = Some(next);
        }
    }
    cur.data.truncate(to);
    Ok(used_oob)
}

/// The `errno` that `bam_parse_basemod2` leaves through its `bam_aux_get` calls (it sets no
/// other).
fn parse_basemod_errno(cx: &mut Cx<'_, '_, '_>, b: &Bam1) {
    let mut mm = cx.aux_get(b, *b"MM");
    if mm.is_none() {
        mm = cx.aux_get(b, *b"Mm");
    }
    let Some(mm) = mm else { return };
    if b.data[mm] != b'Z' {
        return;
    }
    let mi = cx.aux_get(b, *b"MN");
    if let Some(mi) = mi
        && opaqs_hts::record::bam_aux2i(&b.data, mi) != i64::from(b.core.l_qseq)
        && b.core.l_qseq != 0
    {
        return;
    }
    if cx.aux_get(b, *b"ML").is_none() {
        cx.aux_get(b, *b"Ml");
    }
}

/// `fix_MM(pre, cur, state)`: `state` is whether C passes one (`pre` is then the primary,
/// or `None` on the first call for a primary). 0, or `Stop::Fail` where C returns -1.
fn fix_mm(
    cx: &mut Cx<'_, '_, '_>,
    pre: Option<&Bam1>,
    cur: &mut Bam1,
    state: bool,
) -> Result<(), Stop> {
    let mut validate_only = false;
    if pre.is_none() && state {
        // the first time this name is seen: look for the tags and check them
        let info = get_mod_info(cx, cur)?;
        if info.mm.is_none() {
            delete_mod_tags(cx, cur);
            return Ok(());
        }
        if info.end5 == 0 && info.end3 == 0 && info.mni <= 0 {
            // no MN tag, but also no clipping: assume MM is valid
            if cur.core.l_qseq != 0
                && aux_update_int(cx, cur, *b"MN", i64::from(cur.core.l_qseq)) < 0
            {
                return Err(Stop::Fail);
            }
        } else if (info.end3 != 0 || info.end5 != 0) && cur.core.l_qseq != info.mni {
            // hard clips and an MN that does not match the sequence: the clipping happened
            // after the base mods were called; this is a primary read
            delete_mod_tags(cx, cur);
        }
    } else if let (Some(pre), true) = (pre, state) {
        // a supplementary or secondary alignment with a known primary
        let info = get_mod_info(cx, cur)?;
        let Some(mm) = info.mm else {
            delete_mod_tags(cx, cur);
            return Ok(());
        };
        if info.mni == cur.core.l_qseq {
            // MN matches the sequence: it is believed valid already
            validate_only = true;
        } else if pre.core.l_qseq
            != cur
                .core
                .l_qseq
                .wrapping_add(info.end3)
                .wrapping_add(info.end5)
        {
            delete_mod_tags(cx, cur);
            return Ok(());
        } else if (info.end5 != 0 || info.end3 != 0)
            && (info.mni < 0 || info.mni == pre.core.l_qseq)
        {
            let _ = info.mn;
            // the unknown byte behind ML (see `trim_mm`): the step is carried out with 0x00
            // and again with 0xFF; the byte is only ever copied into ML's array (no branch of
            // trim_MM or of the validation looks at an ML value), so a result that holds it
            // differs between the two runs, and one that does not (the tags deleted, or the
            // byte not kept) is the same: only then is it C's result
            let before = cur.clone();
            let errno0 = cx.errno;
            let used = trim_mm(cx, pre, cur, info.end5, info.end3, mm, info.ml, 0x00)?;
            let errno_a = mn_and_validate(cx, cur, validate_only)?;
            if used {
                let mut other = before;
                cx.errno = errno0;
                trim_mm(cx, pre, &mut other, info.end5, info.end3, mm, info.ml, 0xff)?;
                let errno_b = mn_and_validate(cx, &mut other, validate_only)?;
                if other.data != cur.data || errno_a != errno_b {
                    return Err(refuse(
                        cur,
                        "its ML tag is read past the end of the record and the byte read \
                         would reach the output",
                    ));
                }
                cx.errno = errno_a;
            }
            return Ok(());
        }
        return mn_and_validate(cx, cur, validate_only).map(|_| ());
    }
    validate(cx, cur);
    Ok(())
}

/// The rest of `fix_MM` after the trim: MN set (unless only validated, or SEQ is `*`), then
/// the validation. Returns the `errno` it leaves.
fn mn_and_validate(
    cx: &mut Cx<'_, '_, '_>,
    cur: &mut Bam1,
    validate_only: bool,
) -> Result<Option<Errno>, Stop> {
    // set MN so it is validated, provided SEQ is not "*"
    if !validate_only
        && cur.core.l_qseq != 0
        && aux_update_int(cx, cur, *b"MN", i64::from(cur.core.l_qseq)) < 0
    {
        return Err(Stop::Fail);
    }
    validate(cx, cur);
    Ok(cx.errno)
}

/// The end of `fix_MM`: MM must also fit the sequence (bam_parse_basemod +
/// bam_next_basemod), with htslib's messages switched off; the tags deleted when not.
fn validate(cx: &mut Cx<'_, '_, '_>, cur: &mut Bam1) {
    let level = cx.log.verbose;
    cx.log.verbose = 0;
    let mut st = ModState::default();
    parse_basemod_errno(cx, cur);
    if bam_parse_basemod(cur, &mut st, &mut cx.log) < 0 {
        delete_mod_tags(cx, cur);
    }
    let mut mods = [BaseMod::default(); 10];
    let mut pos = 0i32;
    let n = loop {
        let n = bam_next_basemod(cur, &mut st, &mut mods, &mut pos, &mut cx.log);
        if n <= 0 {
            break n;
        }
    };
    if n < 0 {
        delete_mod_tags(cx, cur);
    }
    cx.log.verbose = level;
}

// ------------------------------------------------------------------ the core

/// `next_template`: the records of the next read name in `bs` (in place of the ones of the
/// name before, whose memory they take over); `Err` with `sam_read1`'s value (or -2 for a
/// failed sanitizer) on an error, `Ok(false)` at the end.
struct Templates {
    pending: Option<Bam1>,
    started: bool,
    eof: bool,
    /// Records that are written, for the next ones.
    spare: Vec<Bam1>,
}

impl Templates {
    fn next(
        &mut self,
        cx: &mut Cx<'_, '_, '_>,
        inp: &mut HtsFile<'_>,
        h: &mut SamHdr,
        flags: i32,
        bs: &mut Vec<Bam1>,
    ) -> Result<bool, i32> {
        self.spare.append(bs);
        if self.eof {
            return Ok(false);
        }
        let first = if self.started {
            self.pending.take().expect("a pending record")
        } else {
            self.started = true;
            let mut b = Bam1::default();
            let r = inp.read1(h, &mut b, &mut cx.log);
            cx.note_read(inp);
            if r < -1 {
                return Err(r);
            }
            if r < 0 {
                self.eof = true;
                return Ok(false);
            }
            sanitize(cx, h, &mut b, flags)?;
            b
        };
        bs.push(first);
        loop {
            let mut b = self.spare.pop().unwrap_or_default();
            let r = inp.read1(h, &mut b, &mut cx.log);
            cx.note_read(inp);
            if r < -1 {
                return Err(r);
            }
            if r < 0 {
                self.eof = true;
                break;
            }
            sanitize(cx, h, &mut b, flags)?;
            if b.qname() != bs[0].qname() {
                self.pending = Some(b);
                break;
            }
            bs.push(b);
        }
        Ok(true)
    }
}

/// `bam_sanitize` with the `errno` it leaves; -2 on failure.
fn sanitize(cx: &mut Cx<'_, '_, '_>, h: &SamHdr, b: &mut Bam1, flags: i32) -> Result<(), i32> {
    match bam_sanitize(h, b, flags, &mut cx.log) {
        Ok(e) => {
            if e.is_some() {
                cx.errno = e;
            }
            Ok(())
        }
        Err(e) => {
            cx.errno = Some(e);
            Err(-2)
        }
    }
}

/// The options of `bam_mating_core`.
#[allow(clippy::struct_excessive_bools)]
struct Opts {
    remove_reads: bool,
    proper_pair_check: bool,
    add_ct: bool,
    mate_score: bool,
    no_pg: bool,
    sanitize: i32,
    base_mods: bool,
}

/// One template, curated as `bam_mating_core` does (everything but the writing).
fn process_template(cx: &mut Cx<'_, '_, '_>, bs: &mut [Bam1], o: &Opts) -> Result<(), Stop> {
    let mut pre: Option<usize> = None;
    let mut cur: Option<usize> = None;
    let mut rnum: [Option<usize>; 2] = [None, None];
    let mut pre_end: i64 = 0;
    // find and fix up the primary alignments
    for n in 0..bs.len() {
        let is_r2 = usize::from(bs[n].core.flag & BAM_FREAD2 != 0);
        if bs[n].core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
            continue;
        }
        if o.base_mods {
            fix_mm(cx, None, &mut bs[n], true)?;
        }
        let Some(p) = pre else {
            pre = Some(n);
            rnum[is_r2] = Some(n);
            pre_end = if bs[n].core.flag & BAM_FUNMAP == 0 {
                bs[n].endpos()
            } else {
                0
            };
            continue;
        };
        // more than 2 primary alignments use 'cur' as the last
        cur = Some(n);
        rnum[is_r2] = Some(n);
        let cur_end = if bs[n].core.flag & BAM_FUNMAP == 0 {
            bs[n].endpos()
        } else {
            0
        };
        let (pb, cb) = two_mut(bs, p, n);
        pb.core.flag |= BAM_FPAIRED;
        cb.core.flag |= BAM_FPAIRED;
        sync_mate(cx, pb, cb);
        // if safe, set TLEN/ISIZE
        if pb.core.tid == cb.core.tid
            && cb.core.flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0
            && pb.core.flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0
        {
            let cur5 = if cb.core.flag & BAM_FREVERSE != 0 {
                cur_end
            } else {
                cb.core.pos
            };
            let pre5 = if pb.core.flag & BAM_FREVERSE != 0 {
                pre_end
            } else {
                pb.core.pos
            };
            cb.core.isize = pre5.wrapping_sub(cur5);
            pb.core.isize = cur5.wrapping_sub(pre5);
        } else {
            cb.core.isize = 0;
            pb.core.isize = 0;
        }
        if o.add_ct {
            bam_template_cigar(cx, pb, cb);
        }
        if o.proper_pair_check && !plausibly_properly_paired(pb, cb)? {
            pb.core.flag &= !BAM_FPROPER_PAIR;
            cb.core.flag &= !BAM_FPROPER_PAIR;
        }
        if o.mate_score {
            // the tags change no quality: both scores can be taken first
            let (ps, cs) = (calc_mate_score(pb), calc_mate_score(cb));
            if add_mate_score(cx, ps, cb) == -1 || add_mate_score(cx, cs, pb) == -1 {
                cx.eprint(b"[bam_mating_core] ERROR: unable to add mate score.\n");
                return Err(Stop::Fail);
            }
        }
        // removing reads must not leave orphans with bad flags
        if o.remove_reads {
            if pb.core.flag & BAM_FUNMAP != 0 {
                cb.core.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
            if cb.core.flag & BAM_FUNMAP != 0 {
                pb.core.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
        }
    }
    // unpaired primary data
    if let (None, Some(p)) = (cur, pre) {
        let c = &mut bs[p].core;
        c.mtid = -1;
        c.mpos = -1;
        c.isize = 0;
        c.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
    }
    // now the secondary and supplementary alignments
    for n in 0..bs.len() {
        if bs[n].core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0 {
            continue; // primary
        }
        let is_r2 = usize::from(bs[n].core.flag & BAM_FREAD2 != 0);
        let primary = rnum[is_r2];
        // supplementary alignments also get the mate information of their mate's primary
        if bs[n].core.flag & BAM_FSUPPLEMENTARY != 0
            && bs[n].core.flag & BAM_FPAIRED != 0
            && let Some(m) = rnum[1 - is_r2]
        {
            let (mb, sb) = two_mut(bs, m, n);
            sync_mate_inner(mb, sb);
            sync_mq_mc(cx, mb, sb);
        }
        if o.base_mods {
            // C ignores the result of these two calls
            let r = match primary {
                Some(p) => {
                    let pb = bs[p].clone();
                    fix_mm(cx, Some(&pb), &mut bs[n], true)
                }
                None => fix_mm(cx, None, &mut bs[n], false),
            };
            if let Err(Stop::Refuse(m)) = r {
                return Err(Stop::Refuse(m));
            }
        }
    }
    Ok(())
}

/// `bam_mating_core`: 0, or 1 on failure.
fn bam_mating_core(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    out: &mut SamOut<'_>,
    o: &Opts,
    arg_list: Option<&str>,
) -> i32 {
    let Ok(mut h) = inp.hdr_read(&mut cx.log) else {
        cx.eprint(b"[bam_mating_core] ERROR: Couldn't read header\n");
        return 1;
    };
    // ESPIPE of the EOF check of a BAM read from a pipe
    if let Some(e) = inp.errno() {
        cx.errno = Some(e);
    }
    // accept unknown, unsorted, or queryname sort order, but not coordinate sorted
    if h.find_tag_id(b"HD", b"", b"", b"SO", &mut cx.log)
        .as_deref()
        == Some(b"coordinate")
    {
        cx.eprint(
            b"[bam_mating_core] ERROR: Coordinate sorted, require grouped/sorted by queryname.\n",
        );
        return 1;
    }
    if add_pg_line(&mut h, arg_list, o.no_pg, &mut cx.log).is_err() {
        return 1;
    }
    if let Err(e) = out.hdr_write_log(&h, &mut cx.log) {
        let e = e.or(cx.errno);
        cx.perr_errno("fixmate", b"Couldn't write to output file", e);
        return 1;
    }
    let mut ts = Templates {
        pending: None,
        started: false,
        eof: false,
        spare: Vec::new(),
    };
    let mut bs = Vec::new();
    loop {
        match ts.next(cx, inp, &mut h, o.sanitize, &mut bs) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                cx.perr("fixmate", b"Couldn't read from input file");
                return 1;
            }
        }
        match process_template(cx, &mut bs, o) {
            Ok(()) => {}
            Err(Stop::Fail) => return 1,
            Err(Stop::Refuse(m)) => {
                cx.perr("fixmate", &m);
                return 1;
            }
        }
        // having curated everything, write all records in their original order
        for b in &bs {
            if o.remove_reads && b.core.flag & (BAM_FSECONDARY | BAM_FUNMAP) != 0 {
                continue;
            }
            if let Err(e) = out.write1(&h, b, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno("fixmate", b"Couldn't write to output file", e);
                return 1;
            }
        }
    }
    0
}

/// `bam_mating`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    if argv.len() == 1 {
        let mut sh = Sh(&stdout_cell);
        usage(&mut sh);
        return 0;
    }
    let mut lopts = global_lopts([b'-', 0, b'O', 0, 0, b'@']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let mut o = Opts {
        remove_reads: false,
        proper_pair_check: true,
        add_ct: false,
        mate_score: false,
        no_pg: false,
        sanitize: FIX_ALL,
        base_mods: false,
    };
    let mut uncompressed = false;
    let mut g = Getopt::new(argv, "rpcmMO:@:uz:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        match c {
            0x72 => o.remove_reads = true,       // 'r'
            0x70 => o.proper_pair_check = false, // 'p'
            0x63 => o.add_ct = true,             // 'c'
            0x6d => o.mate_score = true,         // 'm'
            0x4d => o.base_mods = true,          // 'M'
            0x75 => uncompressed = true,         // 'u'
            1 => o.no_pg = true,
            0x7a => {
                // 'z'
                let oa = g.optarg.clone().unwrap_or_default();
                let mut sh = Sh(&stdout_cell);
                o.sanitize = bam_sanitize_options(&mut sh, cx.log.err(), oa.as_bytes());
                if o.sanitize < 0 {
                    return 1; // exit(1)
                }
            }
            0x3f => {
                usage(cx.log.err());
                return 1;
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    usage(cx.log.err());
                    return 1;
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() < 2 {
        usage(cx.log.err());
        return 1;
    }
    let arg_list = (!o.no_pg).then(|| stringify_argv(&args[0], g.argv()));
    let (inname, outname) = (operands[0].as_str(), operands[1].as_str());
    let mut inp = match sam_open_in(inname, &ga, io.stdin.reborrow(), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno("fixmate", b"cannot open input file", Some(e));
            return 1;
        }
    };
    // the output mode: "wb" (+ "0" for -u), its letters replaced by those of a known
    // extension (strcpy: a "sam" output drops the "0")
    let mut wmode = if uncompressed {
        "wb0".to_string()
    } else {
        "wb".to_string()
    };
    if let Some(m) = sam_open_mode(outname) {
        wmode = format!("w{m}");
    }
    // ledger D17 (f): an output that is the input would be truncated before it is read
    if let Some(i) = crate::util::output_is_an_input(outname, [inname]) {
        cx.perr(
            "fixmate",
            &crate::util::output_is_an_input_message(outname, i),
        );
        let _ = inp.close();
        return 1;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let mut out = match SamOut::open(
        outname,
        &wmode,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(f) => f,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno("fixmate", b"cannot open output file", e);
            let _ = inp.close();
            return 1;
        }
    };
    let mut res = bam_mating_core(&mut cx, &mut inp, &mut out, &o, arg_list.as_deref());
    let _ = inp.close();
    if out.close_log(&mut cx.log) < 0 {
        cx.eprint(b"[bam_mating] error while closing output file\n");
        res = 1;
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(aux: &[u8]) -> Bam1 {
        let mut b = Bam1::default();
        b.core.l_qname = 2;
        b.data = b"r\0".to_vec();
        b.data.extend_from_slice(aux);
        b
    }

    fn with_cx<R>(f: impl FnOnce(&mut Cx<'_, '_, '_>) -> R) -> (R, String) {
        let mut out: Vec<u8> = Vec::new();
        let cell: RefCell<&mut dyn Write> = RefCell::new(&mut out);
        let mut err = Vec::new();
        let r = {
            let mut cx = Cx::plain(&cell, &mut err);
            f(&mut cx)
        };
        (r, String::from_utf8_lossy(&err).into_owned())
    }

    /// `bam_aux_update_int`: the type follows the value with strict `<` limits (255 is
    /// `S`), an existing larger slot is reused with its own size.
    #[test]
    fn update_int_picks_cs_types_like_htslib() {
        let ((), _) = with_cx(|cx| {
            let mut b = rec(b"");
            assert_eq!(aux_update_int(cx, &mut b, *b"MN", 254), 0);
            assert_eq!(b.aux(), b"MNC\xfe");
            let mut b = rec(b"");
            aux_update_int(cx, &mut b, *b"MN", 255);
            assert_eq!(b.aux(), b"MNS\xff\0");
            let mut b = rec(b"MNI\x10\0\0\0XXA!");
            aux_update_int(cx, &mut b, *b"MN", 7);
            assert_eq!(b.aux(), b"MNI\x07\0\0\0XXA!");
            let mut b = rec(b"MNC\x10XXA!");
            aux_update_int(cx, &mut b, *b"MN", 300);
            assert_eq!(b.aux(), b"MNS\x2c\x01XXA!");
            let mut b = rec(b"MNZx\0");
            assert_eq!(aux_update_int(cx, &mut b, *b"MN", 3), -1);
            assert_eq!(cx.errno, Some(Errno::Inval));
        });
    }

    /// A primary and its supplementary, parsed from SAM text.
    fn pair_of(prim: &str, supp: &str) -> (Bam1, Bam1) {
        let mut sink = Vec::new();
        let mut log = opaqs_hts::log::Log::new(&mut sink);
        let mut h = SamHdr::new();
        h.add_lines(b"@SQ\tSN:chr1\tLN:10000\n", &mut log)
            .expect("hdr");
        let mut a = Bam1::default();
        let mut b = Bam1::default();
        assert!(opaqs_hts::sam::sam_parse1(prim.as_bytes(), &mut h, &mut a, &mut log) >= 0);
        assert!(opaqs_hts::sam::sam_parse1(supp.as_bytes(), &mut h, &mut b, &mut log) >= 0);
        (a, b)
    }

    /// Review, item 1, and the MM trimming fix: a modification without positions
    /// made C copy ML values from behind the array; a valid MM/ML is now trimmed as the
    /// specification means, and only an inconsistent one goes through C's trimming (and
    /// the unknown-byte rule).
    #[test]
    fn ml_read_past_the_end_and_the_mm_trimming_fix() {
        let p = "t1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tAATTGCTTAT\tIIIIIIIIII\tMM:Z:A-m.,1,0;G+mh?;\tML:B:C,251,3";
        let s = "t1\t2048\tchr1\t200\t60\t2H7M1H\t*\t0\t0\tTTGCTTA\tIIIIIII\tMM:Z:A-m.,1,0;G+mh?;\tML:B:C,251,3";
        let (mut a, mut b) = pair_of(p, s);
        let (r, _) = with_cx(|cx| {
            fix_mm(cx, None, &mut a, true).expect("primary");
            fix_mm(cx, Some(&a), &mut b, true)
        });
        assert!(r.is_ok());
        // since the MM trimming fix: trimmed as the specification means (samtools 1.25
        // writes `A-m.,0;G+mh?;;` and `ML:B:C,3,88` here and loses the next tag)
        assert!(b.aux().starts_with(b"MMZA-m.,0;G+mh?;\0MLBC\x01\0\0\0\x03"));
        let p = "n1f\t0\tchr1\t100\t60\t16M\t*\t0\t0\tAATTGCTTATCGCAAG\tIIIIIIIIIIIIIIII\tMM:Z:A-m.;C+m,0,1;G+mh?;\tML:B:C,10,20";
        // hard clipped at both ends: the value read from behind ML is not kept (equal runs)
        let s = "n1f\t2048\tchr1\t300\t60\t2H13M1H\t*\t0\t0\tTTGCTTATCGCAA\tIIIIIIIIIIIII\tMM:Z:A-m.;C+m,0,1;G+mh?;\tML:B:C,10,20";
        let (mut a, mut b) = pair_of(p, s);
        let (r, _) = with_cx(|cx| {
            fix_mm(cx, None, &mut a, true).expect("primary");
            fix_mm(cx, Some(&a), &mut b, true)
        });
        assert!(r.is_ok());
        assert!(
            b.aux()
                .starts_with(b"MMZA-m.;C+m,0,1;G+mh?;\0MLBC\x02\0\0\0\x0a\x14")
        );
        // soft 5', hard 3': samtools 1.25 writes the copied value behind the record; the
        // MM trimming fix (D17) trims it as the specification means: nothing to cut here
        let s = "n1f\t2048\tchr1\t500\t60\t1S13M2H\t*\t0\t0\tAATTGCTTATCGCA\tIIIIIIIIIIIIII\tMM:Z:A-m.;C+m,0,1;G+mh?;\tML:B:C,10,20";
        let (mut a, mut b) = pair_of(p, s);
        let (r, _) = with_cx(|cx| {
            fix_mm(cx, None, &mut a, true).expect("primary");
            fix_mm(cx, Some(&a), &mut b, true)
        });
        assert!(r.is_ok());
        assert!(b.aux().windows(22).any(|w| w == b"MMZA-m.;C+m,0,1;G+mh?;"));
        assert!(b.aux().windows(7).any(|w| w == b"MLBC\x02\0\0"));
        // an ML shorter than the positions is no valid input: C's trimming and the
        // unknown-byte rule as before (ML read past its end: refused or C's result)
        let s = "n2\t2048\tchr1\t500\t60\t1S13M2H\t*\t0\t0\tAATTGCTTATCGCA\tIIIIIIIIIIIIII\tMM:Z:A-m.;C+m,0,1;G+mh?;\tML:B:C,10";
        let p2 = "n2\t0\tchr1\t100\t60\t16M\t*\t0\t0\tAATTGCTTATCGCAAG\tIIIIIIIIIIIIIIII\tMM:Z:A-m.;C+m,0,1;G+mh?;\tML:B:C,10";
        let (mut a, mut b) = pair_of(p2, s);
        let (r, _) = with_cx(|cx| {
            fix_mm(cx, None, &mut a, true).expect("primary");
            fix_mm(cx, Some(&a), &mut b, true)
        });
        assert!(matches!(r, Err(Stop::Refuse(_))) || r.is_ok());
    }

    /// Review, MM trimming fix: the shapes samtools 1.25 trims wrong, trimmed
    /// as the specification means (primary `10M CACCGCTCAC`, supplementary `2H7M1H`).
    #[test]
    fn mm_trimming_follows_the_specification() {
        let cases: [(&str, &str, &[u8], &[u8]); 6] = [
            ("C+m,0,1,1;", "10,20,30", b"C+m,1,1;", b"\x14\x1e"),
            ("G+a?;C+m,0,1,1;", "10,20,30", b"G+a?;C+m,1,1;", b"\x14\x1e"),
            ("C+m,0,1,1;G+a?;", "10,20,30", b"C+m,1,1;G+a?;", b"\x14\x1e"),
            (
                "C+mh,0,1,1;",
                "10,11,20,21,30,31",
                b"C+mh,1,1;",
                b"\x14\x15\x1e\x1f",
            ),
            ("C+21839?,0,1,1;", "10,20,30", b"C+21839?,1,1;", b"\x14\x1e"),
            // one position in the 5' clip, the other in the 3' clip: none kept
            ("C+m,0,4;", "10,20", b"C+m;", b""),
        ];
        for (mm, ml, want_mm, want_ml) in cases {
            let p = format!(
                "t1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tCACCGCTCAC\tIIIIIIIIII\tMM:Z:{mm}\tML:B:C,{ml}\tXX:A:x"
            );
            let s = format!(
                "t1\t2048\tchr1\t200\t60\t2H7M1H\t*\t0\t0\tCCGCTCA\tIIIIIII\tMM:Z:{mm}\tML:B:C,{ml}\tXX:A:x"
            );
            let (mut a, mut b) = pair_of(&p, &s);
            let (r, _) = with_cx(|cx| {
                fix_mm(cx, None, &mut a, true).expect("primary");
                fix_mm(cx, Some(&a), &mut b, true)
            });
            assert!(r.is_ok(), "{mm}");
            let mut tag = b"MMZ".to_vec();
            tag.extend_from_slice(want_mm);
            tag.push(0);
            tag.extend_from_slice(b"MLBC");
            tag.extend_from_slice(&(want_ml.len() as u32).to_le_bytes());
            tag.extend_from_slice(want_ml);
            tag.extend_from_slice(b"XXAx");
            assert!(
                b.aux().starts_with(&tag),
                "{mm}: {:?}",
                String::from_utf8_lossy(b.aux())
            );
        }
    }

    /// The last `fixmate -M` round: a reverse primary's bases are counted in the read's
    /// original orientation, an `N` entry counts every base, and an MN with tags after it
    /// is dropped from its place (the other tags keep their order, the new MN comes last).
    /// samtools 1.25 gives `C+m,0;`/`10` for a reverse primary, `N+n;` for the N entry, and
    /// writes the MN records damaged (exit 1).
    #[test]
    fn mm_trimming_orientation_n_and_mn_order() {
        let trim = |p: &str, s: &str| -> Vec<u8> {
            let (mut a, mut b) = pair_of(p, s);
            let (r, _) = with_cx(|cx| {
                fix_mm(cx, None, &mut a, true).expect("primary");
                fix_mm(cx, Some(&a), &mut b, true)
            });
            assert!(r.is_ok(), "{s}");
            b.aux().to_vec()
        };
        let want = b"MMZC+m,1;\0MLBC\x01\0\0\0\x14MNC\x07".to_vec();
        // the original read ACCGTACGCC, the supplementary keeps its bases 2..8
        for (pf, pseq) in [(0, "ACCGTACGCC"), (16, "GGCGTACGGT")] {
            for (sf, cig, sseq) in [(2048, "2H7M1H", "CGTACGC"), (2064, "1H7M2H", "GCGTACG")] {
                let p = format!(
                    "t\t{pf}\tchr1\t100\t60\t10M\t*\t0\t0\t{pseq}\tIIIIIIIIII\tMM:Z:C+m,0,1;\tML:B:C,10,20"
                );
                let s = format!(
                    "t\t{sf}\tchr1\t120\t60\t{cig}\t*\t0\t0\t{sseq}\tIIIIIII\tMM:Z:C+m,0,1;\tML:B:C,10,20"
                );
                assert_eq!(trim(&p, &s), want, "{pf} {sf}");
            }
        }
        // N: positions 1 and 5 of all bases; 5 is kept, as the third kept base
        let p = "t\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACCGTACGCC\tIIIIIIIIII\tMM:Z:N+n,1,3;C+m,0,1;\tML:B:C,10,20,30,40";
        let s = "t\t2048\tchr1\t120\t60\t2H7M1H\t*\t0\t0\tCGTACGC\tIIIIIII\tMM:Z:N+n,1,3;C+m,0,1;\tML:B:C,10,20,30,40";
        assert_eq!(
            trim(p, s),
            b"MMZN+n,3;C+m,1;\0MLBC\x02\0\0\0\x14\x28MNC\x07".to_vec()
        );
        // MN first, in the middle, last
        let p = "t\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACCGTACGCC\tIIIIIIIIII\tMM:Z:C+m,0,1;\tML:B:C,10,20";
        let mm = "MM:Z:C+m,0,1;\tML:B:C,10,20";
        for (tags, rest) in [
            (format!("MN:i:10\t{mm}\tXX:A:x"), &b"XXAx"[..]),
            (
                format!("{mm}\tMN:i:10\tXX:A:x\tYY:Z:keep"),
                &b"XXAxYYZkeep\0"[..],
            ),
            (format!("{mm}\tXX:A:x\tMN:i:10"), &b"XXAx"[..]),
        ] {
            let s = format!("t\t2048\tchr1\t120\t60\t2H7M1H\t*\t0\t0\tCGTACGC\tIIIIIII\t{tags}");
            let mut w = b"MMZC+m,1;\0MLBC\x01\0\0\0\x14".to_vec();
            w.extend_from_slice(rest);
            w.extend_from_slice(b"MNC\x07");
            assert_eq!(trim(p, &s), w, "{tags}");
        }
    }

    /// Review round 3 of the MM trimming fix: what "valid" means (htslib's limits, the ML
    /// type, tags once) and C's reprint rule for the first kept skip.
    #[test]
    fn mm_validity_and_the_reprint_rule() {
        // htslib reads a ChEBI code and each skip in 31 bits, and takes fewer than 256 codes
        assert!(parse_mm(b"C+2147483647,0;").is_some());
        assert!(parse_mm(b"C+2147483648,0;").is_none());
        assert!(parse_mm(b"C+99999999999,0,0;").is_none());
        assert!(parse_mm(b"C+m,2147483647;").is_some());
        assert!(parse_mm(b"C+m,2147483648;").is_none());
        assert!(parse_mm(b"C+m,00000000000000000000000000007;").is_some());
        assert!(parse_mm(b"C+m,;").is_none());
        let codes = |n: usize| {
            let mut s = b"C+".to_vec();
            s.extend(std::iter::repeat_n(b'm', n));
            s.extend_from_slice(b";");
            s
        };
        assert!(parse_mm(&codes(255)).is_some());
        assert!(parse_mm(&codes(256)).is_none());
        let mut two = codes(200);
        two.extend_from_slice(b"A+");
        two.extend(std::iter::repeat_n(b'a', 56));
        two.push(b';');
        assert!(parse_mm(&two).is_none());
        // the uppercase codes htslib also takes stay with C's trimming
        assert!(parse_mm(b"C+M,0;").is_none());
        let trim = |p: &str, s: &str| -> Vec<u8> {
            let (mut a, mut b) = pair_of(p, s);
            let (r, _) = with_cx(|cx| {
                fix_mm(cx, None, &mut a, true).expect("primary");
                fix_mm(cx, Some(&a), &mut b, true)
            });
            assert!(r.is_ok(), "{s}");
            b.aux().to_vec()
        };
        // the reprint rule (measured on the reference): after a position at exactly
        // lo - 1 the skip keeps its text, else the number is printed again
        for (mm, ml, want, want_ml) in [
            (
                "C+m,0,0,00,0;",
                "1,2,3,4",
                &b"C+m,00,0;"[..],
                &b"\x03\x04"[..],
            ),
            ("C+m,0,0,007;", "1,2,3", b"C+m,007;", b"\x03"),
            ("C+m,0,05;", "1,2", b"C+m,4;", b"\x02"),
            ("C+m,03,0;", "1,2", b"C+m,1,0;", b"\x01\x02"),
        ] {
            let p = format!(
                "r\t0\tchr1\t10\t60\t12M\t*\t0\t0\tCCCCCCCCCCCC\t*\tMM:Z:{mm}\tML:B:C,{ml}"
            );
            let s = format!(
                "r\t2048\tchr1\t10\t60\t2H10M\t*\t0\t0\tCCCCCCCCCC\t*\tMM:Z:{mm}\tML:B:C,{ml}"
            );
            let mut w = b"MMZ".to_vec();
            w.extend_from_slice(want);
            w.extend_from_slice(b"\0MLBC");
            w.extend_from_slice(&(want_ml.len() as u32).to_le_bytes());
            w.extend_from_slice(want_ml);
            w.extend_from_slice(b"MNC\x0a");
            assert_eq!(trim(&p, &s), w, "{mm}");
        }
        // an ML of another type is not valid: C's trimming, and 1.25's validation deletes
        // every base-modification tag (review w\b2.sam)
        let p =
            "r\t0\tchr1\t10\t60\t10M\t*\t0\t0\tAAACCCCCCC\t*\tMM:Z:C+m;A+a,0,0,0;\tML:B:S,1,2,3";
        let s =
            "r\t2048\tchr1\t10\t60\t2H8M\t*\t0\t0\tACCCCCCC\t*\tMM:Z:C+m;A+a,0,0,0;\tML:B:S,1,2,3";
        assert_eq!(trim(p, s), b"".to_vec());
        // a tag twice is not valid
        let (_, b) = pair_of(
            "r\t0\tchr1\t10\t60\t10M\t*\t0\t0\tAAACCCCCCC\t*",
            "r\t2048\tchr1\t10\t60\t2H8M\t*\t0\t0\tACCCCCCC\t*\tMN:i:10\tMM:Z:C+m;\tMN:i:10",
        );
        assert_eq!(mod_tags_once(&b), Some(false));
        let (_, b) = pair_of(
            "r\t0\tchr1\t10\t60\t10M\t*\t0\t0\tAAACCCCCCC\t*",
            "r\t2048\tchr1\t10\t60\t2H8M\t*\t0\t0\tACCCCCCC\t*\tMm:Z:C+m;\tMM:Z:C+m;",
        );
        assert_eq!(mod_tags_once(&b), Some(false));
        let (_, b) = pair_of(
            "r\t0\tchr1\t10\t60\t10M\t*\t0\t0\tAAACCCCCCC\t*",
            "r\t2048\tchr1\t10\t60\t2H8M\t*\t0\t0\tACCCCCCC\t*\tMM:Z:C+m;\tML:B:C\tMN:i:10\tXX:A:x",
        );
        assert_eq!(mod_tags_once(&b), Some(true));
    }

    /// `delete_mod_tags` drops MM/Mm/ML/Ml/MN but not Mn; `find_tags` upper-cases the
    /// draft names first.
    #[test]
    fn delete_and_find_mod_tags() {
        let ((), _) = with_cx(|cx| {
            let mut b = rec(b"AAA!MmZx\0MNC\x05MnC\x05BBA?");
            delete_mod_tags(cx, &mut b);
            assert_eq!(b.aux(), b"AAA!MnC\x05BBA?");
            let mut b = rec(b"MmZx\0MlBC\0\0\0\0MnC\x05");
            let t = find_tags(cx, &mut b);
            assert_eq!(t, [Some(4), Some(9), Some(17)]);
            assert_eq!(b.aux(), b"MMZx\0MLBC\0\0\0\0MNC\x05");
            assert_eq!(cx.errno, Some(Errno::NoEnt));
        });
    }
}
