//! `samtools ampliconclip` (bam_ampliconclip.c and bam_ampliconclip.h, the whole files):
//! primers of a BED file clipped from the reads that start (or end) in them, soft or hard,
//! with the statistics text, the primer counts, the rejects file; and the BED loading that
//! `ampliconstats` shares (`load_bed_file_multi_ref`).
//!
//! * The BED hash is C's khash (`KHASH_MAP_INIT_STR`): its walks only sort each list and
//!   count the references, so its bucket order reaches no output; it is kept as C's table
//!   all the same, because `ampliconstats` asks `kh_exist` of a missed lookup, which reads
//!   the flags word past the table once it has 16 buckets or more (refused there, D4).
//! * `qsort` of the BED entries by their end (`bed_entry_sort`): entries with the same end
//!   compare equal and their order reaches the primer counts (which entry is counted, the
//!   order of the lines): glibc's merge sort, in the test-only model build the Windows
//!   reference's UCRT `qsort` (as in markdup).
//! * `sscanf` of a BED line ("%1023s %ld %ld %1023s %1023s %c") is glibc's, conversion by
//!   conversion (EOF before the first one, a number that overflows saturates).
//! * Refused (ledger D17 (f)): `-o`, `--rejects-file`, `-f` or `--primer-counts` naming the
//!   input, the BED file or one another. Refused (D4/D17): hard clipping more query bases
//!   than the read holds (a read without SEQ: C copies a negative length); a right clip
//!   that drops CIGAR operations (C loses the first operations of a read whose clip ends in
//!   a `D` or `N` with no query base removed).
//! * `-@` is accepted and ignored (ledger D13).
// C's loops by index, its `(a + b) / 2` and its bit tests are kept as they are written
#![allow(
    clippy::needless_range_loop,
    clippy::manual_midpoint,
    clippy::int_plus_one,
    clippy::items_after_statements,
    clippy::verbose_bit_mask,
    clippy::struct_excessive_bools
)]
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::khash::KhStr;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{
    BAM_CHARD_CLIP, BAM_CIGAR_STR, BAM_CSOFT_CLIP, BAM_FQCFAIL, BAM_FREVERSE, BAM_FUNMAP, Bam1,
    SetAln, bam_aux2i, bam_aux2z, bam_set1, cigar_type,
};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

// ------------------------------------------------------------------ the BED file

/// `bed_entry_t`.
#[derive(Clone, Debug, Default)]
pub(crate) struct BedEntry {
    pub(crate) left: i64,
    pub(crate) right: i64,
    pub(crate) name: Option<Vec<u8>>,
    pub(crate) score: Option<Vec<u8>>,
    pub(crate) rev: i32,
    pub(crate) num_reads: i64,
}

/// `bed_entry_list_t`.
#[derive(Clone, Debug, Default)]
pub(crate) struct BedList {
    pub(crate) bp: Vec<BedEntry>,
    pub(crate) longest: i64,
}

/// `khash_t(bed_list_hash)`: names to lists (the value is the list's index).
#[derive(Default)]
pub(crate) struct BedHash {
    pub(crate) kh: KhStr<usize>,
    pub(crate) lists: Vec<BedList>,
}

impl BedHash {
    /// `kh_get` + the list, `None` for a miss.
    pub(crate) fn get(&self, name: &[u8]) -> Option<usize> {
        let k = self.kh.get_key(&name.to_vec());
        (k != self.kh.end()).then(|| *self.kh.val(k))
    }
    /// `kh_size`.
    pub(crate) fn size(&self) -> u32 {
        self.kh.size()
    }
}

fn is_c_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// What glibc's `sscanf(line, "%1023s %ld %ld %1023s %1023s %c", ...)` stores: the number
/// of conversions (-1 when the input ends before the first) and the values.
#[derive(Default)]
struct BedLine {
    cols: i32,
    reference: Vec<u8>,
    left: i64,
    right: i64,
    name: Vec<u8>,
    score: Vec<u8>,
    strand: u8,
    /// a number overflowed (glibc's strtol sets ERANGE)
    erange: bool,
}

fn scan_bed_line(s: &[u8]) -> BedLine {
    let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
    let mut o = BedLine::default();
    let mut i = 0usize;
    let skip = |i: &mut usize| {
        while *i < s.len() && is_c_space(s[*i]) {
            *i += 1;
        }
    };
    let word = |i: &mut usize| -> Option<Vec<u8>> {
        skip(i);
        if *i >= s.len() {
            return None;
        }
        let st = *i;
        while *i < s.len() && !is_c_space(s[*i]) && *i - st < 1023 {
            *i += 1;
        }
        Some(s[st..*i].to_vec())
    };
    // %ld: None at the end of the input, Some(None) for a matching failure
    let num = |i: &mut usize, erange: &mut bool| -> Option<Option<i64>> {
        skip(i);
        if *i >= s.len() {
            return None;
        }
        let st = *i;
        let mut j = st;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        let d0 = j;
        while j < s.len() && s[j].is_ascii_digit() {
            j += 1;
        }
        if j == d0 {
            return Some(None);
        }
        let (v, _, e) = opaqs_hts::record::strtol_errno(&s[st..j], 10);
        *erange |= e;
        *i = j;
        Some(Some(v))
    };
    let Some(r) = word(&mut i) else {
        o.cols = -1;
        return o;
    };
    o.reference = r;
    o.cols = 1;
    let mut e = false;
    match num(&mut i, &mut e) {
        Some(Some(v)) => o.left = v,
        _ => {
            o.erange = e;
            return o;
        }
    }
    o.cols = 2;
    match num(&mut i, &mut e) {
        Some(Some(v)) => o.right = v,
        _ => {
            o.erange = e;
            return o;
        }
    }
    o.erange = e;
    o.cols = 3;
    let Some(n) = word(&mut i) else { return o };
    o.name = n;
    o.cols = 4;
    let Some(n) = word(&mut i) else { return o };
    o.score = n;
    o.cols = 5;
    skip(&mut i);
    if i < s.len() {
        o.strand = s[i];
        o.cols = 6;
    }
    o
}

/// `load_bed_file_multi_ref`: `Err(())` after its messages (C returns 1); the references in
/// the order of their first line.
pub(crate) fn load_bed_file_multi_ref(
    cx: &mut Cx<'_, '_, '_>,
    infile: &str,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
    get_strand: bool,
    sort_by_pos: bool,
) -> Result<(BedHash, Vec<Vec<u8>>), ()> {
    let mut fp = match opaqs_hts::hfile::hopen(infile, Some(stdin), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.errno = Some(e);
            cx.perr_errno(
                "amplicon",
                format!("unable to open file {infile}.").as_bytes(),
                Some(e),
            );
            return Err(());
        }
    };
    let mut h = BedHash::default();
    let mut refs: Vec<Vec<u8>> = Vec::new();
    let mut line = opaqs_hts::hfile::KLine::default();
    let mut line_count = 0;
    let mut ok = true;
    loop {
        line.s.clear();
        if !opaqs_hts::hfile::khgetline(&mut line, &mut fp) {
            break;
        }
        line_count += 1;
        let l = &line.s;
        if l.is_empty() || l[0] == b'#' || l[0] == 0 {
            continue;
        }
        if l.starts_with(b"track ") || l.starts_with(b"browser ") {
            continue;
        }
        let b = scan_bed_line(l);
        if b.erange {
            cx.errno = Some(Errno::Range);
        }
        let need = if get_strand { 6 } else { 3 };
        if b.cols < need {
            cx.eprint(
                format!(
                    "[amplicon] error: invalid bed file format in line {line_count} of {infile}.\n\
Parsed {} columns, but need at least {need}\n\
(N.B. ref/chrom name limited to 1023 characters.)\n",
                    b.cols
                )
                .as_bytes(),
            );
            ok = false;
            break;
        }
        let li = match h.get(&b.reference) {
            Some(li) => li,
            None => {
                refs.push(b.reference.clone());
                let Ok((k, ret)) = h.kh.put_key(b.reference.clone()) else {
                    cx.eprint(b"[amplicon] error: ref hashing failure.\n");
                    ok = false;
                    break;
                };
                if ret <= 0 {
                    cx.eprint(b"[amplicon] error: ref hashing failure.\n");
                    ok = false;
                    break;
                }
                h.lists.push(BedList::default());
                *h.kh.val_mut(k) = h.lists.len() - 1;
                h.lists.len() - 1
            }
        };
        let mut e = BedEntry {
            left: b.left,
            right: b.right,
            name: (b.cols >= 4).then(|| b.name.clone()),
            score: (b.cols >= 5).then(|| b.score.clone()),
            rev: 0,
            num_reads: 0,
        };
        if get_strand {
            match b.strand {
                b'+' => e.rev = 0,
                b'-' => e.rev = 1,
                c => {
                    let mut m = format!(
                        "[amplicon] error: bad strand value in line {line_count}, expecting '+' or '-', found '"
                    )
                    .into_bytes();
                    m.push(c);
                    m.extend_from_slice(b"'.\n");
                    cx.eprint(&m);
                    ok = false;
                    break;
                }
            }
        }
        let list = &mut h.lists[li];
        let span = b.right.wrapping_sub(b.left);
        if span > list.longest {
            list.longest = span;
        }
        list.bp.push(e);
    }
    if ok && sort_by_pos {
        // kh_begin .. kh_end: each list sorted by its end
        for list in &mut h.lists {
            let mut cmp = |a: &BedEntry, b: &BedEntry| -> i32 {
                if a.right < b.right {
                    -1
                } else {
                    i32::from(a.right != b.right)
                }
            };
            if cfg!(feature = "model-win32-long") {
                crate::cmd::bam_markdup::ucrt_qsort(&mut list.bp, &mut cmp);
            } else {
                crate::cmd::bam_markdup::glibc_msort(&mut list.bp, &mut cmp);
            }
        }
    }
    // hclose of a reader: nothing it can fail on here
    drop(fp);
    if !ok || h.size() == 0 {
        return Err(());
    }
    Ok((h, refs))
}

// ------------------------------------------------------------------ clipping

struct Param {
    no_pg: bool,
    use_strand: bool,
    write_clipped: bool,
    mark_fail: bool,
    both: bool,
    fail_len: i32,
    filter_len: i32,
    unmapped: bool,
    oa_tag: bool,
    del_tag: bool,
    tol: i32,
    unmap_len: i32,
    arg_list: String,
    stats_file: Option<String>,
    primer_counts_file: Option<String>,
    rejects_file: Option<String>,
}

/// `matching_clip_site`: the number of bases to clip (the entry's count raised).
fn matching_clip_site(
    sites: &mut BedList,
    pos: i64,
    is_rev: bool,
    use_strand: bool,
    p: &Param,
) -> i32 {
    let longest = sites.longest;
    let tol = p.tol;
    let len = sites.bp.len() as i32;
    let (mut l, mut mid, mut r) = (0i32, len / 2, len);
    let pos_tol: i32 = if is_rev {
        if pos > i64::from(tol) {
            (pos - i64::from(tol)) as i32
        } else {
            0
        }
    } else {
        pos as i32
    };
    while r - l > 1 {
        if sites.bp[mid as usize].right <= i64::from(pos_tol) {
            l = mid;
        } else {
            r = mid;
        }
        mid = (l + r) / 2;
    }
    let mut size: i32 = 0;
    let mut used: i32 = -1;
    for i in l..len {
        let e = &sites.bp[i as usize];
        if use_strand && i32::from(is_rev) != e.rev {
            continue;
        }
        let (mod_left, mod_right) = if is_rev {
            (e.left, e.right.wrapping_add(i64::from(tol)))
        } else {
            (
                if e.left > i64::from(tol) {
                    e.left - i64::from(tol)
                } else {
                    0
                },
                e.right,
            )
        };
        if pos.wrapping_add(longest).wrapping_add(i64::from(tol)) < mod_right {
            break;
        }
        if pos >= mod_left && pos <= mod_right {
            // int size against an int64 difference
            if is_rev {
                if i64::from(size) < pos - e.left {
                    size = (pos - e.left) as i32;
                    used = i;
                }
            } else if i64::from(size) < e.right - pos {
                size = (e.right - pos) as i32;
                used = i;
            }
        }
    }
    if used >= 0 {
        sites.bp[used as usize].num_reads += 1;
    }
    size
}

/// The parts of a record by offset.
struct Parts {
    qname: Vec<u8>,
    cigar: Vec<u32>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    aux: Vec<u8>,
}

fn parts(b: &Bam1) -> Parts {
    let lq = usize::from(b.core.l_qname);
    let so = b.seq_offset();
    let qo = b.qual_offset();
    let ao = b.aux_offset();
    Parts {
        qname: b.data[..lq].to_vec(),
        cigar: b.cigar(),
        seq: b.data[so..qo].to_vec(),
        qual: b.data[qo..ao].to_vec(),
        aux: b.data[ao..].to_vec(),
    }
}

fn assemble(b: &mut Bam1, qname: &[u8], cigar: &[u32], seq: &[u8], qual: &[u8], aux: &[u8]) {
    let mut d =
        Vec::with_capacity(qname.len() + cigar.len() * 4 + seq.len() + qual.len() + aux.len());
    d.extend_from_slice(qname);
    for c in cigar {
        d.extend_from_slice(&c.to_le_bytes());
    }
    d.extend_from_slice(seq);
    d.extend_from_slice(qual);
    d.extend_from_slice(aux);
    b.data = d;
    b.core.n_cigar = cigar.len() as u32;
}

/// Why a clip is refused.
#[derive(Debug)]
enum Refuse {
    /// hard clipping more query bases than the read holds (C: a negative length)
    NoSeq,
    /// the right clip would drop CIGAR operations (C loses them)
    LostOps,
    /// the right clip would read the operation before the CIGAR (C reads outside it)
    OutsideCigar,
}

fn oplen(c: u32) -> u32 {
    c >> 4
}

/// `bam_trim_left(rec, rec_out, bases, clipping)`.
fn bam_trim_left(rec: &Bam1, bases: u32, hard: bool) -> Result<Bam1, Refuse> {
    let p = parts(rec);
    let n = p.cigar.len();
    let l_qseq = rec.core.l_qseq as u32;
    let (mut ref_remove, mut qry_removed, mut hardclip) = (bases, 0u32, 0u32);
    let mut new_pos = rec.core.pos;
    let mut i = 0usize;
    while i < n {
        let op = p.cigar[i] & 0xf;
        let t = cigar_type(op);
        if op == BAM_CHARD_CLIP {
            hardclip = hardclip.wrapping_add(oplen(p.cigar[i]));
        } else {
            if t & 2 != 0 {
                if oplen(p.cigar[i]) <= ref_remove {
                    ref_remove -= oplen(p.cigar[i]);
                } else {
                    break;
                }
                new_pos += i64::from(oplen(p.cigar[i]));
            }
            if t & 1 != 0 {
                qry_removed = qry_removed.wrapping_add(oplen(p.cigar[i]));
            }
        }
        i += 1;
    }
    let mut out = rec.clone();
    if i < n {
        let t = cigar_type(p.cigar[i] & 0xf);
        if t & 2 != 0 {
            new_pos += i64::from(ref_remove);
        }
        if t & 1 != 0 {
            qry_removed = qry_removed.wrapping_add(ref_remove);
        }
    } else {
        if hard {
            out.core.l_qseq = 0;
            assemble(&mut out, &p.qname, &[], &[], &[], &p.aux);
            return Ok(out);
        }
        qry_removed = l_qseq;
    }
    let mut nc: Vec<u32> = Vec::new();
    if hard && hardclip.wrapping_add(qry_removed) > 0 {
        nc.push((hardclip.wrapping_add(qry_removed) << 4) | BAM_CHARD_CLIP);
    }
    if !hard {
        if hardclip > 0 {
            nc.push((hardclip << 4) | BAM_CHARD_CLIP);
        }
        if qry_removed > 0 {
            nc.push((qry_removed << 4) | BAM_CSOFT_CLIP);
        }
    }
    if i < n && oplen(p.cigar[i]) > ref_remove {
        nc.push(((oplen(p.cigar[i]) - ref_remove) << 4) | (p.cigar[i] & 0xf));
        nc.extend_from_slice(&p.cigar[i + 1..]);
    }
    if !hard {
        qry_removed = 0;
    }
    if qry_removed > l_qseq {
        return Err(Refuse::NoSeq);
    }
    let rem = (l_qseq - qry_removed) as usize;
    let nbytes = rem.div_ceil(2);
    let qr = qry_removed as usize;
    let seq: Vec<u8> = if qr.is_multiple_of(2) {
        p.seq[qr / 2..qr / 2 + nbytes].to_vec()
    } else {
        let inp = &p.seq[qr / 2..];
        let mut s = Vec::with_capacity(nbytes);
        let mut k = 0usize;
        let mut ii = qr;
        while ii + 1 < l_qseq as usize {
            s.push(((inp[k] & 0x0f) << 4) | ((inp[k + 1] & 0xf0) >> 4));
            k += 1;
            ii += 2;
        }
        if ii < l_qseq as usize {
            s.push((inp[k] & 0x0f) << 4);
        }
        s
    };
    let qual = p.qual[qr..qr + rem].to_vec();
    out.core.l_qseq = rem as i32;
    assemble(&mut out, &p.qname, &nc, &seq, &qual, &p.aux);
    out.core.pos = new_pos;
    Ok(out)
}

/// `bam_trim_right(rec, rec_out, bases, clipping)`.
fn bam_trim_right(rec: &Bam1, bases: u32, hard: bool) -> Result<Bam1, Refuse> {
    let p = parts(rec);
    let n = p.cigar.len() as i32;
    let l_qseq = rec.core.l_qseq as u32;
    let (mut ref_remove, mut qry_removed, mut hardclip) = (bases, 0u32, 0u32);
    let mut i: i32 = n - 1;
    while i >= 0 {
        let c = p.cigar[i as usize];
        let op = c & 0xf;
        let t = cigar_type(op);
        if op == BAM_CHARD_CLIP {
            hardclip = hardclip.wrapping_add(oplen(c));
        } else {
            if t & 2 != 0 {
                if oplen(c) <= ref_remove {
                    ref_remove -= oplen(c);
                } else {
                    break;
                }
            }
            if t & 1 != 0 {
                qry_removed = qry_removed.wrapping_add(oplen(c));
            }
        }
        i -= 1;
    }
    let mut out = rec.clone();
    let mut j: i32;
    if i >= 0 {
        let t = cigar_type(p.cigar[i as usize] & 0xf);
        if t & 1 != 0 {
            qry_removed = qry_removed.wrapping_add(ref_remove);
        }
        j = i;
        if qry_removed > 0 {
            j += 1;
        }
        if hardclip > 0 && (!hard || qry_removed == 0) {
            j += 1;
        }
    } else {
        if hard {
            out.core.l_qseq = 0;
            assemble(&mut out, &p.qname, &[], &[], &[], &p.aux);
            return Ok(out);
        }
        qry_removed = l_qseq;
        j = 0;
        if hardclip > 0 {
            j += 1;
        }
    }
    // the slots C writes, by index (n_cigar + 2 of them fit)
    let mut slots: Vec<Option<u32>> = vec![None; p.cigar.len() + 3];
    let mut new_n = 0usize;
    if hard && hardclip.wrapping_add(qry_removed) > 0 {
        slots[j as usize] = Some((hardclip.wrapping_add(qry_removed) << 4) | BAM_CHARD_CLIP);
        new_n += 1;
    }
    if !hard {
        if hardclip > 0 {
            slots[j as usize] = Some((hardclip << 4) | BAM_CHARD_CLIP);
            new_n += 1;
            if qry_removed > 0 {
                j -= 1;
            }
        }
        if qry_removed > 0 {
            slots[j as usize] = Some((qry_removed << 4) | BAM_CSOFT_CLIP);
            new_n += 1;
        }
    }
    if j > 0 {
        if i < 0 {
            // C reads orig_cigar[-1]
            return Err(Refuse::OutsideCigar);
        }
        j -= 1;
        let c = p.cigar[i as usize];
        slots[j as usize] = Some(((oplen(c) - ref_remove) << 4) | (c & 0xf));
        new_n += 1;
    }
    while j > 0 {
        j -= 1;
        i -= 1;
        slots[j as usize] = Some(p.cigar[i as usize]);
        new_n += 1;
    }
    // operations before index i are never copied; C's new CIGAR is the first new_n slots
    if i > 0 {
        return Err(Refuse::LostOps);
    }
    let Some(nc) = slots[..new_n].iter().copied().collect::<Option<Vec<u32>>>() else {
        return Err(Refuse::LostOps);
    };
    if !hard {
        qry_removed = 0;
    }
    if qry_removed > l_qseq {
        return Err(Refuse::NoSeq);
    }
    let rem = (l_qseq - qry_removed) as usize;
    let seq = p.seq[..rem.div_ceil(2)].to_vec();
    let qual = p.qual[..rem].to_vec();
    out.core.l_qseq = rem as i32;
    assemble(&mut out, &p.qname, &nc, &seq, &qual, &p.aux);
    Ok(out)
}

/// `active_query_len`.
fn active_query_len(b: &Bam1) -> i64 {
    let mut len = 0i64;
    for c in b.cigar() {
        let op = c & 0xf;
        if cigar_type(op) & 1 != 0 && op != BAM_CSOFT_CLIP {
            len += i64::from(c >> 4);
        }
    }
    len
}

/// `tag_original_data`: the OA text (with C's read name where the SAM spec has RNAME).
fn tag_original_data(cx: &mut Cx<'_, '_, '_>, orig: &Bam1) -> Vec<u8> {
    let mut oa: Vec<u8> = Vec::new();
    if let Some(s) = cx.aux_get(orig, *b"OA")
        && let Some(old) = bam_aux2z(&orig.data, s)
    {
        oa.extend_from_slice(old);
    }
    let strand = if orig.core.flag & BAM_FREVERSE != 0 {
        '-'
    } else {
        '+'
    };
    let nm_tag = cx.aux_get(orig, *b"NM");
    let nm = nm_tag.map_or(0, |s| bam_aux2i(&orig.data, s));
    oa.extend_from_slice(orig.qname());
    oa.extend_from_slice(format!(",{},{strand},", orig.core.pos + 1).as_bytes());
    for c in orig.cigar() {
        // kputw(oplen) of an int
        oa.extend_from_slice(((c >> 4) as i32).to_string().as_bytes());
        oa.push(BAM_CIGAR_STR[(c & 0xf) as usize]);
    }
    if nm_tag.is_some() {
        oa.extend_from_slice(format!(",{},{nm};", orig.core.qual).as_bytes());
    } else {
        oa.extend_from_slice(format!("{},;", orig.core.qual).as_bytes());
    }
    oa
}

/// `bam_aux_update_str(b, tag, strlen(s) + 1, s)`.
fn aux_update_str(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], s: &[u8]) -> i32 {
    let mut v = s.to_vec();
    v.push(0);
    match b.aux_get(&tag, &mut cx.log) {
        Err(()) => {
            cx.errno = Some(Errno::Inval);
            -1
        }
        Ok(None) => {
            b.data.extend_from_slice(&tag);
            b.data.push(b'Z');
            b.data.extend_from_slice(&v);
            0
        }
        Ok(Some(at)) => {
            if b.data[at] != b'Z' {
                cx.log.error(
                    "bam_aux_update_str",
                    format!(
                        "Called bam_aux_update_str for type '{}' instead of 'Z'",
                        char::from(b.data[at])
                    ),
                );
                cx.errno = Some(Errno::Inval);
                return -1;
            }
            let vs = at + 1;
            let end = b.data[vs..]
                .iter()
                .position(|&c| c == 0)
                .map_or(b.data.len(), |e| vs + e + 1);
            b.data.splice(vs..end, v);
            0
        }
    }
}

fn del_tag(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2]) {
    if let Some(s) = cx.aux_get(b, tag) {
        match b.aux_remove(s, &mut cx.log) {
            Ok(Some(_)) => {}
            Ok(None) => cx.errno = Some(Errno::NoEnt),
            Err(()) => cx.errno = Some(Errno::Inval),
        }
    }
}

fn refusal(cx: &mut Cx<'_, '_, '_>, b: &Bam1, why: &Refuse) {
    let mut m = b"[ampliconclip] error: read ".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(match why {
        Refuse::NoSeq => {
            b": hard clipping removes more bases than it holds (samtools 1.25 copies a negative \
length here); refused\n"
                .as_slice()
        }
        Refuse::LostOps => {
            b": the clip at its end would drop CIGAR operations (samtools 1.25 writes the record \
without them); refused\n"
                .as_slice()
        }
        Refuse::OutsideCigar => {
            b": the clip at its end would take an operation before the CIGAR (samtools 1.25 \
reads the bytes in front of the CIGAR as one); refused\n"
                .as_slice()
        }
    });
    cx.eprint(&m);
}

/// A file named twice among the outputs: (the role, the other role) of the first pair.
fn same_names<'a>(names: &[(&'a str, Option<&'a str>)]) -> Option<(&'a str, &'a str, &'a str)> {
    let key = |f: &str| -> String {
        let p = std::path::absolute(f).unwrap_or_else(|_| std::path::PathBuf::from(f));
        let s = p.to_string_lossy().replace('\\', "/");
        if cfg!(windows) { s.to_lowercase() } else { s }
    };
    for (i, (ra, fa)) in names.iter().enumerate() {
        let Some(fa) = fa else { continue };
        for (rb, fb) in &names[i + 1..] {
            let Some(fb) = fb else { continue };
            let same = match (
                opaqs_hts::hfile::name_identity(fa),
                opaqs_hts::hfile::name_identity(fb),
            ) {
                (Some(x), Some(y)) => x == y,
                _ => key(fa) == key(fb),
            };
            if same {
                return Some((fa, ra, rb));
            }
        }
    }
    None
}

#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn bam_clip(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut opaqs_hts::htsfile::HtsFile<'_>,
    out: &mut SamOut<'_>,
    mut reject: Option<&mut SamOut<'_>>,
    bedfile: &str,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
    hard: bool,
    p: &Param,
) -> i32 {
    let Ok((mut bed, bed_refs)) = load_bed_file_multi_ref(cx, bedfile, stdin, p.use_strand, true)
    else {
        cx.eprint(b"[ampliconclip] error: unable to load bed file.\n");
        return 1;
    };
    let Ok(mut header) = inp.hdr_read(&mut cx.log) else {
        if let Some(e) = inp.errno() {
            cx.errno = Some(e);
        }
        cx.eprint(b"[ampliconclip] error: could not read header\n");
        return 1;
    };
    if let Some(e) = inp.errno() {
        cx.errno = Some(e);
    }
    // changing pos can ruin coordinate sort order
    if header
        .find_tag_id(b"HD", b"", b"", b"SO", &mut cx.log)
        .is_some_and(|v| v == b"coordinate")
        && header
            .update_hd(&[(b"SO", b"unknown")], &mut cx.log)
            .is_err()
    {
        cx.eprint(b"[ampliconclip] error: unable to change sort order to 'SO:unknown'\n");
        return 1;
    }
    if add_pg_line(&mut header, Some(&p.arg_list), p.no_pg, &mut cx.log).is_err() {
        cx.eprint(b"[ampliconclip] warning: unable to add @PG line to header.\n");
    }
    if out.hdr_write_log(&header, &mut cx.log).is_err() {
        cx.eprint(b"[ampliconclip] error: could not write header.\n");
        return 1;
    }
    if let Some(rj) = reject.as_deref_mut()
        && rj.hdr_write_log(&header, &mut cx.log).is_err()
    {
        cx.eprint(b"[ampliconclip] error: could not write header to rejects file.\n");
        return 1;
    }
    let (mut f_count, mut r_count, mut n_count, mut l_count, mut l_exclude, mut b_count) =
        (0i64, 0i64, 0i64, 0i64, 0i64, 0i64);
    let (mut filtered, mut written, mut failed) = (0i64, 0i64, 0i64);
    let mut last_tid: i32 = -1;
    let mut sites: Option<usize> = None;
    let r = loop {
        let mut b = Bam1::default();
        let r = inp.read1(&mut header, &mut b, &mut cx.log);
        cx.note_read(inp);
        if r < 0 {
            break r;
        }
        let mut been_clipped = false;
        let mut filter = false;
        let exclude = BAM_FUNMAP | BAM_FQCFAIL;
        l_count += 1;
        if b.core.tid != last_tid {
            sites = None;
            last_tid = b.core.tid;
            if let Some(name) = header.tid2name(b.core.tid) {
                sites = bed.get(name);
            }
        }
        if b.core.flag & exclude == 0
            && let Some(si) = sites
        {
            let oat = if p.oa_tag {
                tag_original_data(cx, &b)
            } else {
                Vec::new()
            };
            let list = &mut bed.lists[si];
            let tag_clipped = |cx: &mut Cx<'_, '_, '_>, b: &mut Bam1| -> bool {
                if p.oa_tag && aux_update_str(cx, b, *b"OA", &oat) != 0 {
                    return false;
                }
                if p.del_tag {
                    del_tag(cx, b, *b"NM");
                    del_tag(cx, b, *b"MD");
                }
                true
            };
            if p.both {
                let (mut left, mut right) = (false, false);
                // left first
                let pos = b.core.pos;
                let ps = matching_clip_site(list, pos, false, p.use_strand, p);
                if ps != 0 {
                    match bam_trim_left(&b, ps as u32, hard) {
                        Ok(nb) => b = nb,
                        Err(e) => {
                            refusal(cx, &b, &e);
                            return 1;
                        }
                    }
                    f_count += 1;
                    left = true;
                    been_clipped = true;
                }
                // then the right
                let pos = b.endpos();
                let ps = matching_clip_site(list, pos, true, p.use_strand, p);
                if ps != 0 {
                    match bam_trim_right(&b, ps as u32, hard) {
                        Ok(nb) => b = nb,
                        Err(e) => {
                            refusal(cx, &b, &e);
                            return 1;
                        }
                    }
                    r_count += 1;
                    right = true;
                    been_clipped = true;
                }
                if (left || right) && !tag_clipped(cx, &mut b) {
                    return 1;
                }
                if left && right {
                    b_count += 1;
                } else if !left && !right {
                    if p.mark_fail {
                        b.core.flag |= BAM_FQCFAIL;
                    }
                    n_count += 1;
                }
            } else {
                let is_rev = b.core.flag & BAM_FREVERSE != 0;
                let pos = if is_rev { b.endpos() } else { b.core.pos };
                let ps = matching_clip_site(list, pos, is_rev, p.use_strand, p);
                if ps != 0 {
                    let t = if is_rev {
                        bam_trim_right(&b, ps as u32, hard)
                    } else {
                        bam_trim_left(&b, ps as u32, hard)
                    };
                    match t {
                        Ok(nb) => b = nb,
                        Err(e) => {
                            refusal(cx, &b, &e);
                            return 1;
                        }
                    }
                    if is_rev {
                        r_count += 1;
                    } else {
                        f_count += 1;
                    }
                    if !tag_clipped(cx, &mut b) {
                        return 1;
                    }
                    been_clipped = true;
                } else {
                    if p.mark_fail {
                        b.core.flag |= BAM_FQCFAIL;
                    }
                    n_count += 1;
                }
            }
            if p.fail_len >= 0 || p.filter_len >= 0 || p.unmap_len >= 0 {
                let aql = active_query_len(&b);
                if p.fail_len >= 0 && aql <= i64::from(p.fail_len) {
                    b.core.flag |= BAM_FQCFAIL;
                }
                if p.filter_len >= 0 && aql <= i64::from(p.filter_len) {
                    filter = true;
                }
                if p.unmap_len >= 0 && aql <= i64::from(p.unmap_len) {
                    let lq = usize::try_from(b.core.l_qseq).unwrap_or(0);
                    let so = b.seq_offset();
                    let seq: Vec<u8> = (0..lq)
                        .map(|i| {
                            let byte = b.data[so + i / 2];
                            let nt = if i % 2 == 0 { byte >> 4 } else { byte & 0xf };
                            opaqs_hts::record::SEQ_NT16_STR[usize::from(nt)]
                        })
                        .collect();
                    let qo = b.qual_offset();
                    let qual = b.data[qo..qo + lq].to_vec();
                    let aux = b.aux().to_vec();
                    let mut nb = Bam1::default();
                    let name = b.qname().to_vec();
                    let a = SetAln {
                        flag: b.core.flag | BAM_FUNMAP,
                        tid: b.core.tid,
                        pos: b.core.pos,
                        mapq: 0,
                        cigar: &[],
                        mtid: b.core.mtid,
                        mpos: b.core.mpos,
                        isize: b.core.isize,
                    };
                    if bam_set1(
                        &mut nb,
                        &name,
                        &a,
                        &seq,
                        Some(&qual),
                        aux.len(),
                        &mut cx.log,
                    )
                    .is_err()
                    {
                        cx.errno = Some(Errno::Inval);
                        let mut m = b"[ampliconclip] error: could not unmap read ".to_vec();
                        m.extend_from_slice(&seq);
                        m.push(b'\n');
                        cx.eprint(&m);
                        return 1;
                    }
                    nb.data.extend_from_slice(&aux);
                    b = nb;
                }
            }
            if b.core.flag & BAM_FQCFAIL != 0 {
                failed += 1;
            }
            if p.write_clipped && !been_clipped {
                filter = true;
            }
        } else {
            l_exclude += 1;
            if p.unmapped {
                filter = true;
            }
        }
        if filter {
            if let Some(rj) = reject.as_deref_mut()
                && let Err(e) = rj.write1(&header, &b, &mut cx.log)
            {
                if let Some(e) = e {
                    cx.errno = Some(e);
                }
                cx.eprint(
                    format!(
                        "[ampliconclip] error: could not write to reject file {}\n",
                        p.rejects_file.as_deref().unwrap_or("(null)")
                    )
                    .as_bytes(),
                );
                return 1;
            }
            filtered += 1;
        } else {
            if let Err(e) = out.write1(&header, &b, &mut cx.log) {
                if let Some(e) = e {
                    cx.errno = Some(e);
                }
                cx.eprint(
                    format!("[ampliconclip] error: could not write line {l_count}.\n").as_bytes(),
                );
                return 1;
            }
            written += 1;
        }
    };
    if r < -1 {
        cx.eprint(b"[ampliconclip] error: failed to read input.\n");
        return 1;
    }
    let text = format!(
        "COMMAND: {}\nTOTAL READS: {l_count}\nTOTAL CLIPPED: {}\nFORWARD CLIPPED: {f_count}\n\
REVERSE CLIPPED: {r_count}\nBOTH CLIPPED: {b_count}\nNOT CLIPPED: {n_count}\nEXCLUDED: {l_exclude}\n\
FILTERED: {filtered}\nFAILED: {failed}\nWRITTEN: {written}\n",
        p.arg_list,
        f_count + r_count
    );
    if !write_text(cx, p.stats_file.as_deref(), "stats", text.as_bytes()) {
        return 1;
    }
    if let Some(pc) = &p.primer_counts_file {
        let mut t = b"#CHR\tLEFT\tRIGHT\tNAME\tSCORE\tSTRAND\tNUM_CLIPPED\n".to_vec();
        for name in &bed_refs {
            let Some(li) = bed.get(name) else {
                let mut m = b"[ampliconclip] error: ".to_vec();
                m.extend_from_slice(name);
                m.extend_from_slice(b" has gone missing from the hash table\n");
                cx.eprint(&m);
                return 1;
            };
            for e in &bed.lists[li].bp {
                let strand = if p.use_strand {
                    if e.rev != 0 { "-" } else { "+" }
                } else {
                    "."
                };
                t.extend_from_slice(name);
                t.extend_from_slice(format!("\t{}\t{}\t", e.left, e.right).as_bytes());
                t.extend_from_slice(e.name.as_deref().unwrap_or(b"(null)"));
                t.push(b'\t');
                t.extend_from_slice(e.score.as_deref().unwrap_or(b"(null)"));
                t.extend_from_slice(format!("\t{strand}\t{}\n", e.num_reads).as_bytes());
            }
        }
        if !write_text(cx, Some(pc), "count summary", &t) {
            return 1;
        }
    }
    0
}

/// The statistics or the counts: to stderr, or to the named file. A file that cannot be
/// made: C's warning, then the refusal (C keeps the NULL that `fopen` returned and
/// `fprintf`s to it: a crash, ledger D4). False when refused.
fn write_text(cx: &mut Cx<'_, '_, '_>, file: Option<&str>, what: &str, text: &[u8]) -> bool {
    match file {
        None => cx.eprint(text),
        Some(f) => match std::fs::File::create(f) {
            Ok(mut fp) => {
                // C looks at no result of fprintf or fclose here (ledger D17)
                if let Err(e) = fp.write_all(text) {
                    cx.eprint(
                        format!(
                            "[ampliconclip] error: writing {what} to {f} failed: {}\n",
                            Errno::from_io(&e).strerror()
                        )
                        .as_bytes(),
                    );
                    return false;
                }
            }
            Err(e) => {
                cx.errno = Some(Errno::from_io(&e));
                cx.eprint(
                    format!("[ampliconclip] warning: cannot write {what} to {f}.\n").as_bytes(),
                );
                cx.eprint(
                    format!(
                        "[ampliconclip] error: the {what} cannot be written to {f} (samtools 1.25 \
writes to a NULL FILE here); refused\n"
                    )
                    .as_bytes(),
                );
                return false;
            }
        },
    }
    true
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools ampliconclip -b BED file <input.bam> -o <output.bam>\n\n\
Option: \n\
\x20-b  FILE             BED file of regions (eg amplicon primers) to be removed.\n\
\x20-o  FILE             output file name (default: stdout).\n\
\x20-f  FILE             write stats to file name (default: stderr)\n\
\x20-u                   Output uncompressed data\n\
\x20--soft-clip          soft clip amplicon primers from reads (default)\n\
\x20--hard-clip          hard clip amplicon primers from reads.\n\
\x20--both-ends          clip on both 5' and 3' ends.\n\
\x20--strand             use strand data from BED file to match read direction.\n\
\x20--clipped            only output clipped reads.\n\
\x20--fail               mark unclipped, mapped reads as QCFAIL.\n\
\x20--filter-len INT     do not output reads INT size or shorter.\n\
\x20--fail-len   INT     mark as QCFAIL reads INT size or shorter.\n\
\x20--unmap-len  INT     unmap reads INT size or shorter, default 0.\n\
\x20--no-excluded        do not write excluded reads (unmapped or QCFAIL).\n\
\x20--rejects-file FILE  file to write filtered reads.\n\
\x20--primer-counts FILE file to write read counts per bed entry (bedgraph format).\n\
\x20--original           for clipped entries add an OA tag with original data.\n\
\x20--keep-tag           for clipped entries keep the old NM and MD tags.\n\
\x20--tolerance          match region within this number of bases, default 5.\n\
\x20--no-PG              do not add an @PG line.\n",
    );
    sam_global_opt_help(fp, "-.O..@-.");
    let _ = fp.write_all(
        b"\nAbout: Soft clips read alignments where they match BED file defined regions.\n\
Default clipping is only on the 5' end.\n\n",
    );
}

/// `atoi` with glibc's `long`: the value and whether it overflowed (ERANGE).
fn c_atoi(s: &str) -> (i32, bool) {
    let (v, _, e) = opaqs_hts::record::strtol_errno(s.as_bytes(), 10);
    if cfg!(feature = "model-win32-long") {
        let c = v.clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        (c as i32, e || c != v)
    } else {
        (v as i32, e)
    }
}

/// `sam_open_mode(wmode + 1, fn, NULL)` on C's 4-byte mode buffer.
fn apply_mode(wmode: &mut [u8; 4], f: &str) {
    if let Some(m) = sam_open_mode(f) {
        let m = m.as_bytes();
        // strcpy(wmode + 1, m): at most "Fz" + NUL here
        for (k, &c) in m.iter().enumerate() {
            wmode[1 + k] = c;
        }
        wmode[1 + m.len()] = 0;
    }
}

fn mode_str(wmode: [u8; 4]) -> String {
    let n = wmode.iter().position(|&c| c == 0).unwrap_or(4);
    String::from_utf8_lossy(&wmode[..n]).into_owned()
}

/// `amplicon_clip_main`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, b'O', 0, 0, b'@']);
    for (n, h, v) in [
        ("no-PG", No, 1002),
        ("soft-clip", No, 1003),
        ("hard-clip", No, 1004),
        ("strand", No, 1005),
        ("clipped", No, 1006),
        ("fail", No, 1007),
        ("both-ends", No, 1008),
        ("filter-len", Required, 1009),
        ("fail-len", Required, 1010),
        ("no-excluded", No, 1011),
        ("rejects-file", Required, 1012),
        ("primer-counts", Required, 1013),
        ("original", No, 1014),
        ("keep-tag", No, 1015),
        ("tolerance", Required, 1016),
        ("unmap-len", Required, 1017),
    ] {
        lopts.push(LongOpt::new(n, h, v));
    }
    let mut ga = GlobalArgs::default();
    let mut wmode: [u8; 4] = [b'w', b'b', 0, 0];
    let mut bedfile: Option<String> = None;
    let mut fnout = "-".to_string();
    let mut hard = false;
    let mut p = Param {
        no_pg: false,
        use_strand: false,
        write_clipped: false,
        mark_fail: false,
        both: false,
        fail_len: -1,
        filter_len: -1,
        unmapped: false,
        oa_tag: false,
        del_tag: true,
        tol: 5,
        unmap_len: 0,
        arg_list: String::new(),
        stats_file: None,
        primer_counts_file: None,
        rejects_file: None,
    };
    let mut g = Getopt::new(argv, "b:@:o:O:f:u", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        let num = |cx: &mut Cx<'_, '_, '_>| {
            let (v, e) = c_atoi(&oa);
            if e {
                cx.errno = Some(Errno::Range);
            }
            v
        };
        match c {
            0x62 => bedfile = Some(oa.clone()), // 'b'
            0x6f => fnout.clone_from(&oa),      // 'o'
            0x66 => p.stats_file = Some(oa.clone()),
            0x75 => wmode[2] = b'0', // 'u'
            1002 => p.no_pg = true,
            1003 => hard = false,
            1004 => hard = true,
            1005 => p.use_strand = true,
            1006 => p.write_clipped = true,
            1007 => p.mark_fail = true,
            1008 => p.both = true,
            1009 => p.filter_len = num(&mut cx),
            1010 => p.fail_len = num(&mut cx),
            1011 => p.unmapped = true,
            1012 => p.rejects_file = Some(oa.clone()),
            1013 => p.primer_counts_file = Some(oa.clone()),
            1014 => p.oa_tag = true,
            1015 => p.del_tag = false,
            1016 => p.tol = num(&mut cx),
            1017 => p.unmap_len = num(&mut cx),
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
    let Some(bedfile) = bedfile else {
        usage(cx.log.err());
        return 1;
    };
    let operands: Vec<String> = g.operands().to_vec();
    if operands.is_empty() {
        usage(cx.log.err());
        return 1;
    }
    if p.tol < 0 {
        cx.eprint(
            format!(
                "[ampliconclip] warning: invalid tolerance of {}, resetting tolerance to default of 5.\n",
                p.tol
            )
            .as_bytes(),
        );
        p.tol = 5;
    }
    let inname = operands[0].clone();
    // ledger D17 (f): no output names the input or the BED file, or another output
    let mut ins: Vec<&str> = vec![inname.as_str(), bedfile.as_str()];
    ins.retain(|x| *x != "-");
    let outs: [(&str, Option<&str>); 4] = [
        ("output", (fnout != "-").then_some(fnout.as_str())),
        (
            "rejects file",
            p.rejects_file.as_deref().filter(|x| *x != "-"),
        ),
        ("statistics file", p.stats_file.as_deref()),
        ("primer counts file", p.primer_counts_file.as_deref()),
    ];
    for (role, f) in &outs {
        if let Some(f) = f
            && let Some(i) = crate::util::output_is_an_input(f, ins.iter().copied())
        {
            cx.eprint(
                format!(
                    "[ampliconclip] error: the {role} \"{f}\" is the same file as the input \"{i}\" \
(samtools 1.25 overwrites it); refused\n"
                )
                .as_bytes(),
            );
            return 1;
        }
    }
    if fnout == "-" && p.rejects_file.as_deref() == Some("-") {
        cx.eprint(
            b"[ampliconclip] error: the output and the rejects file are both standard output \
(samtools 1.25 writes the two streams into each other); refused\n",
        );
        return 1;
    }
    // fd 0 for a BED file named "-", taken before the input holds it
    let mut bed_stdin = if bedfile == "-" {
        io.stdin.try_dup()
    } else {
        None
    };
    let mut inp = match sam_open_in(&inname, &ga, io.stdin.reborrow(), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno("ampliconclip", b"cannot open input file", Some(e));
            return 1;
        }
    };
    apply_mode(&mut wmode, &fnout);
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let mut out = match SamOut::open(
        &fnout,
        &mode_str(wmode),
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno("ampliconclip", b"cannot open output file", e);
            return 1;
        }
    };
    let mut sh2 = Sh(&stdout_cell);
    let mut reject = match &p.rejects_file {
        None => None,
        Some(rf) => {
            apply_mode(&mut wmode, rf);
            match SamOut::open(
                rf,
                &mode_str(wmode),
                &out_fmt_of(&ga),
                Some(&mut sh2),
                cap,
                &mut cx.log,
            ) {
                Ok(o) => Some(o),
                Err(e) => {
                    let OpenOutError::Errno(e) = e;
                    cx.perr_errno("ampliconclip", b"cannot open rejects file", e);
                    return 1;
                }
            }
        }
    };
    // the outputs open, nothing written yet: two of them with one name (C writes one over
    // the other; ledger D17 (f))
    if let Some((f, a, b)) = same_names(&outs) {
        cx.eprint(
            format!(
                "[ampliconclip] error: \"{f}\" is named as the {a} and as the {b} (samtools 1.25 \
writes one over the other); refused\n"
            )
            .as_bytes(),
        );
        let _ = inp.close();
        let _ = out.close_log(&mut cx.log);
        if let Some(rj) = reject {
            let _ = rj.close_log(&mut cx.log);
        }
        return 1;
    }
    p.arg_list = stringify_argv(&args[0], g.argv());
    let mut none: &[u8] = b"";
    let bed_src = match bed_stdin.as_mut() {
        Some(f) => opaqs_hts::hfile::StdinSource::File(f),
        None => opaqs_hts::hfile::StdinSource::Stream(&mut none),
    };
    let mut ret = bam_clip(
        &mut cx,
        &mut inp,
        &mut out,
        reject.as_mut(),
        &bedfile,
        bed_src,
        hard,
        &p,
    );
    let _ = inp.close();
    if out.close_log(&mut cx.log) < 0 {
        cx.eprint(
            format!(
                "[ampliconclip] error: error while closing output file {}.\n",
                operands.get(1).map_or("(null)", String::as_str)
            )
            .as_bytes(),
        );
        ret = 1;
    }
    if let Some(rj) = reject
        && rj.close_log(&mut cx.log) < 0
    {
        cx.eprint(
            format!(
                "[ampliconclip] error: error while closing reject file {}.\n",
                p.rejects_file.as_deref().unwrap_or("(null)")
            )
            .as_bytes(),
        );
        ret = 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bed_lines_scan_as_glibc_sscanf_does() {
        let b = scan_bed_line(b"chr1\t10\t20\tn1\t60\t+");
        assert_eq!((b.cols, b.left, b.right, b.strand), (6, 10, 20, b'+'));
        assert_eq!(scan_bed_line(b"   ").cols, -1);
        assert_eq!(scan_bed_line(b"chr1 10").cols, 2);
        assert_eq!(scan_bed_line(b"chr1 0x10 20").cols, 2);
        assert_eq!(scan_bed_line(b"chr1 10.5 20").cols, 2);
        assert_eq!(scan_bed_line(b"chr1 -5 +20 a").cols, 4);
        let b = scan_bed_line(b"chr1 99999999999999999999 1");
        assert!(b.erange && b.left == i64::MAX && b.cols == 3);
        let long = vec![b'a'; 1500];
        assert_eq!(scan_bed_line(&long).cols, 1);
    }
}
