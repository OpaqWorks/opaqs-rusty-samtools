//! `samtools calmd` / `fillmd` (bam_md.c, the whole file; `bam_aux_drop_other` of
//! bam_aux.c with it): `MD`/`NM` recomputed against the reference, `=` bases, `-n`
//! masking, quality binning, tag dropping, BAQ (`-r`, `-A`, `-E`) and the mapping quality
//! cap (`-C`).
//!
//! * The output is always standard output, as in C.
//! * Threads (`-@`, ledger D13): accepted and ignored. `--write-index` is accepted and
//!   ignored, as in C.
//! * The reference cache of C (`get_ref`: streaming until a smaller reference id is met,
//!   then every sequence kept) is followed, including its quirk that a reference that cannot
//!   be fetched leaves `last_tid` alone, so the next read of the previous reference gets no
//!   `MD`.
//! * Ledger D4: a read whose CIGAR reaches a negative reference position (only a BAM can
//!   hold a mapped read at position -1) is refused where C would read `ref[-1]`; `bam_aux_drop_other`
//!   skipping outside the record (an `RG` whose type `__skip_tag` sizes differently from
//!   htslib) is refused; the BAQ and `-C` refusals are those of `mpileup`.
//! * `atoi` of `-n` and `-C`: glibc's (64-bit `long`); the test-only model build computes the
//!   32-bit `long` of the Windows reference (ledger D5 (e)).
use crate::Io;
use crate::cmd::bam_mate::{aux_append, aux_del};
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::faidx::Faidx;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::kstring::kputw;
use opaqs_hts::log::Errno;
use opaqs_hts::realn::{SEQ_NT16_TABLE, sam_cap_mapq, sam_prob_realn_errno, seq_nt16_table};
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP, BAM_CSOFT_CLIP,
    BAM_FUNMAP, Bam1, bam_aux2i,
};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;
use std::rc::Rc;

const USE_EQUAL: i32 = 1;
const DROP_TAG: i32 = 2;
const BIN_QUAL: i32 = 4;
const UPDATE_NM: i32 = 8;
const UPDATE_MD: i32 = 16;
const HASH_QNM: i32 = 32;

/// `atoi(s)` of this build: glibc's `(int) strtol(s, NULL, 10)` with a 64-bit `long`; the
/// test-only model of the Windows reference saturates at its 32-bit `long` (ledger D5 (e)).
/// The second value: `strtol` set `ERANGE` (a value out of range of `long`).
pub(crate) fn c_atoi(s: &str) -> (i32, bool) {
    let (v, _, erange) = opaqs_hts::record::strtol_errno(s.as_bytes(), 10);
    if cfg!(feature = "model-win32-long") {
        let c = v.clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        (c as i32, erange || c != v)
    } else {
        (v as i32, erange)
    }
}

fn calmd_usage(fp: &mut dyn Write) -> i32 {
    let _ = fp.write_all(
        b"Usage: samtools calmd [-eubrAESQ] <aln.bam> <ref.fasta>\n\
Options:\n\
\x20 -e       change identical bases to '='\n\
\x20 -u       uncompressed BAM output (for piping)\n\
\x20 -b       compressed BAM output\n\
\x20 -S       ignored (input format is auto-detected)\n\
\x20 -A       modify the quality string\n\
\x20 -Q       use quiet mode to output less debug info to stdout\n\
\x20 -r       compute the BQ tag (without -A) or cap baseQ by BAQ (with -A)\n\
\x20 -E       extended BAQ for better sensitivity but lower specificity\n\
\x20 --no-PG  do not add a PG line\n",
    );
    sam_global_opt_help(fp, "-....@-.");
    1
}

/// The refusal of a read C would index the reference with a negative position.
fn negative_ref(b: &Bam1) -> Vec<u8> {
    let mut m = b"Read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(
        b"': it is mapped before the first base of its reference (samtools 1.25 reads the \
          byte in front of the reference sequence here); refused",
    );
    m
}

/// `bam_aux_type2size` of bam_aux.c (no `d`; an `F` of 4).
fn aux_type2size_bamaux(x: u8) -> i32 {
    match x {
        b'C' | b'c' | b'A' => 1,
        b'S' | b's' => 2,
        b'I' | b'i' | b'f' | b'F' => 4,
        _ => 0,
    }
}

/// `bam_aux_drop_other(b, s)`: only the tag at `s` (the type byte of `RG`) is kept; with no
/// tag every tag goes. `Err` when C's `__skip_tag` steps outside the record (ledger D4).
fn bam_aux_drop_other(b: &mut Bam1, s: Option<usize>) -> Result<(), Vec<u8>> {
    let aux = b.aux_offset();
    let Some(s) = s else {
        b.data.truncate(aux);
        return Ok(());
    };
    let p = s - 2;
    // __skip_tag(s)
    let typ = b.data[s].to_ascii_uppercase();
    let mut e: i64 = s as i64 + 1;
    let at =
        |i: i64| -> Option<u8> { usize::try_from(i).ok().and_then(|i| b.data.get(i).copied()) };
    let fail = |b: &Bam1| {
        let mut m = b"Read '".to_vec();
        m.extend_from_slice(b.qname());
        m.extend_from_slice(
            b"': its RG tag is sized outside the record by samtools 1.25's tag dropping (it \
              reads or writes outside the record here); refused",
        );
        m
    };
    if typ == b'Z' || typ == b'H' {
        loop {
            match at(e) {
                Some(0) => break,
                Some(_) => e += 1,
                None => return Err(fail(b)),
            }
        }
        e += 1;
    } else if typ == b'B' {
        let (Some(st), Some(n0), Some(n1), Some(n2), Some(n3)) =
            (at(e), at(e + 1), at(e + 2), at(e + 3), at(e + 4))
        else {
            return Err(fail(b));
        };
        let n = i32::from_le_bytes([n0, n1, n2, n3]);
        e += i64::from(5i32.wrapping_add(aux_type2size_bamaux(st).wrapping_mul(n)));
    } else {
        e += i64::from(aux_type2size_bamaux(typ));
    }
    if e < p as i64 || e as usize > b.data.len() {
        return Err(fail(b));
    }
    let e = e as usize;
    b.data.copy_within(p..e, aux);
    b.data.truncate(aux + (e - p));
    Ok(())
}

/// `seq_nt16_table` for a comparison with a base of SEQ: what matches nothing (`N` and the
/// other letters of code 15, and the end of the reference) is no 4-bit code here.
const REF_CODE: [u16; 256] = {
    let mut t = [0x100; 256];
    let mut i = 0;
    while i < 256 {
        if SEQ_NT16_TABLE[i] != 15 {
            t[i] = SEQ_NT16_TABLE[i] as u16;
        }
        i += 1;
    }
    t
};

/// How many bases from `z` on (of the packed `seq`) are those of `reff`, two at a time; the
/// base after them may still be a match for another reason (`=`).
fn equal_bases(seq: &[u8], z: usize, reff: &[u8]) -> usize {
    let code = |c: u8| REF_CODE[usize::from(c)];
    let mut n = 0;
    if z & 1 == 1 {
        match (seq.get(z >> 1), reff.first()) {
            (Some(&s), Some(&c)) if u16::from(s & 15) == code(c) => n = 1,
            _ => return 0,
        }
    }
    let first = z + n; // even
    let seq = seq.get(first >> 1..).unwrap_or(&[]);
    let (pairs, last) = reff[n..].as_chunks::<2>();
    for (&s, &[a, b]) in seq.iter().zip(pairs) {
        if code(a) << 4 | code(b) != u16::from(s) {
            return n + usize::from(code(a) == u16::from(s >> 4));
        }
        n += 2;
    }
    match (seq.get(pairs.len()), last) {
        (Some(&s), &[c]) if u16::from(s >> 4) == code(c) => n + 1,
        _ => n,
    }
}

/// `bam_fillmd1_core`: 0, or -1 on failure (reported); `Err` for a refusal (ledger D4). `s`:
/// memory for the text of MD.
#[allow(clippy::too_many_arguments)]
fn bam_fillmd1_core(
    cx: &mut Cx<'_, '_, '_>,
    ref_name: &[u8],
    b: &mut Bam1,
    r: &[u8],
    ref_len: i64,
    flag: i32,
    max_nm: i32,
    quiet: bool,
    skipped: &mut u32,
    s: &mut Vec<u8>,
) -> Result<i32, Vec<u8>> {
    let c = b.core;
    if c.l_qseq == 0 {
        if !quiet {
            let mut m = b"[bam_fillmd1] no sequence in alignment record for '".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(b"' at ");
            m.extend_from_slice(ref_name);
            m.extend_from_slice(format!(":{}, skipped\n", c.pos + 1).as_bytes());
            cx.eprint(&m);
        }
        *skipped = skipped.wrapping_add(1);
        return Ok(0);
    }
    let n_cigar = c.n_cigar as usize;
    let so = b.seq_offset();
    let l_qseq = c.l_qseq;
    // ref[x], with x < ref_len checked by the caller's condition first
    let rbyte = |x: i64| -> u8 {
        usize::try_from(x)
            .ok()
            .and_then(|i| r.get(i).copied())
            .unwrap_or(0)
    };
    let seqi = |d: &[u8], z: i32| -> i32 {
        let z = z as usize;
        i32::from((d[so + (z >> 1)] >> ((!z & 1) << 2)) & 0xf)
    };
    s.clear();
    let (mut qpos, mut matched, mut nm): (i32, i32, i32) = (0, 0, 0);
    let mut rpos = c.pos;
    let in_ref = &r[..usize::try_from(ref_len).unwrap_or(0).min(r.len())];
    for k in 0..n_cigar {
        let cg = b.cigar_op(k);
        let oplen = (cg >> 4) as i32;
        let op = cg & 0xf;
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            let mut j = 0;
            while j < oplen {
                let mut z = qpos.wrapping_add(j);
                let mut x = rpos + i64::from(j);
                if flag & USE_EQUAL == 0
                    && z >= 0
                    && z < l_qseq
                    && let Some(rest) = usize::try_from(x).ok().and_then(|x| in_ref.get(x..))
                {
                    // the bases up to the next difference
                    let most = rest.len().min((oplen - j).min(l_qseq - z) as usize);
                    let seq = &b.data[so..b.qual_offset()];
                    let n = equal_bases(seq, z as usize, &rest[..most]) as i32;
                    matched += n;
                    j += n;
                    if j == oplen {
                        break;
                    }
                    z += n;
                    x += i64::from(n);
                }
                if x >= ref_len || z >= l_qseq {
                    break; // out of bounds
                }
                if x < 0 {
                    return Err(negative_ref(b));
                }
                if rbyte(x) == 0 {
                    break;
                }
                let c1 = seqi(&b.data, z);
                let c2 = i32::from(seq_nt16_table(rbyte(x)));
                if (c1 == c2 && c1 != 15 && c2 != 15) || c1 == 0 {
                    // a match
                    if flag & USE_EQUAL != 0 {
                        let zi = z as usize;
                        b.data[so + zi / 2] &= if zi & 1 != 0 { 0xf0 } else { 0x0f };
                    }
                    matched += 1;
                } else {
                    kputw(matched, s);
                    s.push(rbyte(x).to_ascii_uppercase());
                    matched = 0;
                    nm += 1;
                }
                j += 1;
            }
            if j < oplen {
                break;
            }
            rpos += i64::from(oplen);
            qpos = qpos.wrapping_add(oplen);
        } else if op == BAM_CDEL {
            kputw(matched, s);
            s.push(b'^');
            let mut j = 0;
            while j < oplen {
                let x = rpos + i64::from(j);
                if x >= ref_len {
                    break;
                }
                if x < 0 {
                    return Err(negative_ref(b));
                }
                if rbyte(x) == 0 {
                    break;
                }
                s.push(rbyte(x).to_ascii_uppercase());
                j += 1;
            }
            matched = 0;
            rpos += i64::from(j);
            nm = nm.wrapping_add(j);
            if j < oplen {
                break;
            }
        } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
            qpos = qpos.wrapping_add(oplen);
            if op == BAM_CINS {
                nm = nm.wrapping_add(oplen);
            }
        } else if op == BAM_CREF_SKIP {
            rpos += i64::from(oplen);
        }
    }
    kputw(matched, s);
    // apply max_nm
    if max_nm > 0 && nm >= max_nm {
        let qo = b.qual_offset();
        let (mut qpos, mut rpos) = (0i32, c.pos);
        for k in 0..n_cigar {
            let cg = b.cigar_op(k);
            let oplen = (cg >> 4) as i32;
            let op = cg & 0xf;
            if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                let mut j = 0;
                while j < oplen {
                    let z = qpos.wrapping_add(j);
                    let x = rpos + i64::from(j);
                    if x >= ref_len || z >= l_qseq {
                        break;
                    }
                    if x < 0 {
                        return Err(negative_ref(b));
                    }
                    if rbyte(x) == 0 {
                        break;
                    }
                    let c1 = seqi(&b.data, z);
                    let c2 = i32::from(seq_nt16_table(rbyte(x)));
                    if (c1 == c2 && c1 != 15 && c2 != 15) || c1 == 0 {
                        let zi = z as usize;
                        b.data[so + zi / 2] |= if zi & 1 != 0 { 0x0f } else { 0xf0 };
                        b.data[qo + zi] = 0;
                    }
                    j += 1;
                }
                if j < oplen {
                    break;
                }
                rpos += i64::from(oplen);
                qpos = qpos.wrapping_add(oplen);
            } else if op == BAM_CDEL || op == BAM_CREF_SKIP {
                rpos += i64::from(oplen);
            } else if op == BAM_CINS || op == BAM_CSOFT_CLIP {
                qpos = qpos.wrapping_add(oplen);
            }
        }
    }
    let unmapped = b.core.flag & BAM_FUNMAP != 0;
    // update NM
    if flag & UPDATE_NM != 0 && !unmapped {
        let old_nm = cx.aux_get(b, *b"NM");
        let mut old_nm_i: i32 = -1;
        if let Some(o) = old_nm {
            if !matches!(b.data[o], b'c' | b'C' | b's' | b'S' | b'i' | b'I') {
                cx.errno = Some(Errno::Inval); // bam_aux2i of a type that is no integer
            }
            old_nm_i = bam_aux2i(&b.data, o) as i32;
        }
        match old_nm {
            None => {
                if aux_append(cx, b, *b"NM", b'i', &nm.to_le_bytes()) < 0 {
                    return Ok(aux_fail(cx));
                }
            }
            Some(o) if nm != old_nm_i => {
                if !quiet {
                    let mut m = b"[bam_fillmd1] different NM for read '".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(format!("': {old_nm_i} -> {nm}\n").as_bytes());
                    cx.eprint(&m);
                }
                if aux_del(cx, b, o) < 0 {
                    return Ok(aux_fail(cx));
                }
                if aux_append(cx, b, *b"NM", b'i', &nm.to_le_bytes()) < 0 {
                    return Ok(aux_fail(cx));
                }
            }
            Some(_) => {}
        }
    }
    // update MD
    if flag & UPDATE_MD != 0 && !unmapped {
        let old_md = cx.aux_get(b, *b"MD");
        match old_md {
            None => {
                s.push(0);
                if aux_append(cx, b, *b"MD", b'Z', s) < 0 {
                    return Ok(aux_fail(cx));
                }
            }
            Some(o) => {
                let old: Option<&[u8]> = if b.data[o] == b'Z' {
                    let v = &b.data[o + 1..];
                    Some(&v[..v.iter().position(|&x| x == 0).unwrap_or(v.len())])
                } else {
                    None
                };
                let is_diff = match old {
                    Some(v) if v.len() == s.len() => {
                        v.iter().zip(&*s).any(|(a, c)| !a.eq_ignore_ascii_case(c))
                    }
                    _ => true,
                };
                if is_diff {
                    if !quiet {
                        let mut m = b"[bam_fillmd1] different MD for read '".to_vec();
                        m.extend_from_slice(b.qname());
                        m.extend_from_slice(b"': '");
                        m.extend_from_slice(old.unwrap_or(b"?"));
                        m.extend_from_slice(b"' -> '");
                        m.extend_from_slice(s);
                        m.extend_from_slice(b"'\n");
                        cx.eprint(&m);
                    }
                    if aux_del(cx, b, o) < 0 {
                        return Ok(aux_fail(cx));
                    }
                    s.push(0);
                    if aux_append(cx, b, *b"MD", b'Z', s) < 0 {
                        return Ok(aux_fail(cx));
                    }
                }
            }
        }
    }
    // drop all tags but RG
    if flag & DROP_TAG != 0 {
        let q = cx.aux_get(b, *b"RG");
        bam_aux_drop_other(b, q)?;
    }
    // reduce the resolution of base quality
    if flag & BIN_QUAL != 0 {
        let qo = b.qual_offset();
        for q in &mut b.data[qo..qo + l_qseq as usize] {
            if *q >= 3 {
                *q = (u32::from(*q) / 10 * 10 + 7) as u8;
            }
        }
    }
    Ok(0)
}

/// The `aux_fail` label of `bam_fillmd1_core`: -1 after the message `errno` selects.
fn aux_fail(cx: &mut Cx<'_, '_, '_>) -> i32 {
    match cx.errno {
        Some(Errno::NoMem) => cx.perr("calmd", b"Couldn't add aux tag (too long)"),
        Some(Errno::Inval) => cx.perr("calmd", b"Corrupt aux data"),
        e => cx.perr_errno("calmd", b"Couldn't add aux tag", e),
    }
    -1
}

/// One fetched reference.
type Ref = Rc<(Vec<u8>, i64)>;

/// `ref_cache`.
struct RefCache {
    refs: Option<Vec<Option<Ref>>>,
    last_ref: Option<Ref>,
    nref: usize,
    last_tid: i32,
}

/// `get_ref`: (the sequence or `None`, its name). (C's -1 is a failed `calloc` or a
/// negative `sam_hdr_nref`, neither of which can happen here.) `Err`: the index of the reference
/// has the name and the file does not have the bases (ledger D17: C writes the reads without
/// `MD` and `NM`, exit status 0).
#[allow(clippy::type_complexity)]
fn get_ref(
    cx: &mut Cx<'_, '_, '_>,
    fai: &mut Faidx<'_>,
    h: &SamHdr,
    cache: &mut RefCache,
    tid: i32,
) -> Result<(Option<Ref>, Option<Vec<u8>>), ()> {
    let name = h.tid2name(tid).map(<[u8]>::to_vec);
    // a cached entry, if any
    if let Some(refs) = &cache.refs
        && let Ok(t) = usize::try_from(tid)
        && t < cache.nref
        && let Some(r) = &refs[t]
    {
        let r = Rc::clone(r);
        cache.last_tid = tid;
        return Ok((Some(r), name));
    }
    // try to get the reference
    let mut fetched = None;
    if let Some(n) = &name {
        let (seq, len) = fai.fetch64(n, &mut cx.log);
        if seq.is_none() && len == -1 {
            let mut m = b"cannot read the reference sequence \"".to_vec();
            m.extend_from_slice(n);
            m.extend_from_slice(b"\" that the index of the reference file names; refused");
            cx.perr("calmd", &m);
            return Err(());
        }
        fetched = seq.map(|s| Rc::new((s, len)));
    }
    let Some(r) = fetched else {
        // historically, calmd does not worry too much about missing references
        return Ok((None, name));
    };
    if cache.refs.is_none() && cache.last_tid > tid {
        // going backwards through the ids: a file not in position order, cache everything
        cache.nref = h.nref();
        if cache.nref > 0 {
            let mut refs: Vec<Option<Ref>> = vec![None; cache.nref];
            if let Ok(lt) = usize::try_from(cache.last_tid)
                && lt < cache.nref
            {
                refs[lt] = cache.last_ref.take();
            }
            cache.last_ref = None;
            cache.refs = Some(refs);
        }
    }
    if let Some(refs) = &mut cache.refs {
        if let Ok(t) = usize::try_from(tid)
            && t < cache.nref
        {
            refs[t] = Some(Rc::clone(&r));
        }
    } else {
        cache.last_ref = Some(Rc::clone(&r));
    }
    cache.last_tid = tid;
    Ok((Some(r), name))
}

/// `bam_fillmd`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, 0, 0, 0, b'@']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let mut flt_flag = UPDATE_NM | UPDATE_MD;
    let (mut is_bam_out, mut is_uncompressed, mut is_realn) = (false, false, false);
    let (mut max_nm, mut cap_q, mut baq_flag) = (0i32, 0i32, 0i32);
    let (mut quiet, mut no_pg) = (false, false);
    let mut g = Getopt::new(argv, "EqQreuNhbSC:n:Ad@:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x72 => is_realn = true,                      // 'r'
            0x65 => flt_flag |= USE_EQUAL,                // 'e'
            0x64 => flt_flag |= DROP_TAG,                 // 'd'
            0x71 => flt_flag |= BIN_QUAL,                 // 'q'
            0x68 => flt_flag |= HASH_QNM,                 // 'h'
            0x4e => flt_flag &= !(UPDATE_MD | UPDATE_NM), // 'N'
            0x62 => is_bam_out = true,                    // 'b'
            0x75 => {
                // 'u'
                is_uncompressed = true;
                is_bam_out = true;
            }
            0x53 => {} // 'S'
            0x6e | 0x43 => {
                // 'n', 'C': atoi; an overflow leaves ERANGE behind
                let (v, erange) = c_atoi(&oa);
                if erange {
                    cx.errno = Some(Errno::Range);
                }
                if c == 0x6e {
                    max_nm = v;
                } else {
                    cap_q = v;
                }
            }
            0x41 => baq_flag |= 1, // 'A'
            0x45 => baq_flag |= 2, // 'E'
            0x51 => quiet = true,  // 'Q'
            1 => no_pg = true,
            0x3f => return calmd_usage(cx.log.err()),
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    let mut m = b"[bam_fillmd] unrecognized option '-".to_vec();
                    m.push(c as u8);
                    m.extend_from_slice(b"'\n\n");
                    cx.eprint(&m);
                    return calmd_usage(cx.log.err());
                }
            }
        }
    }
    let _ = HASH_QNM;
    let mut mode_w = "w".to_string();
    mode_w.push(if is_bam_out { 'b' } else { 'h' });
    if is_uncompressed {
        mode_w.push('0');
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() < 1 + usize::from(ga.reference.is_none()) {
        return calmd_usage(cx.log.err());
    }
    let ref_file = operands
        .get(1)
        .cloned()
        .or_else(|| ga.reference.clone())
        .unwrap_or_default();
    // fd 0 for a FASTA named "-", taken before the input holds it
    let mut ref_stdin = if ref_file == "-" {
        io.stdin.try_dup()
    } else {
        None
    };
    let inname = operands[0].clone();
    let mut fp = match sam_open_in(&inname, &ga, io.stdin.reborrow(), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "calmd",
                format!("Failed to open input file '{inname}'").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], g.argv()));
    let mut header = fp.hdr_read(&mut cx.log).ok();
    if let Some(e) = fp.errno() {
        cx.errno = Some(e);
    }
    if header.as_ref().is_none_or(|h| h.nref() == 0) {
        cx.eprint(b"[bam_fillmd] warning: input SAM does not have header, performing a no-op.\n");
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let mut fpout = match SamOut::open(
        "-",
        &mode_w,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(f) => f,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno("calmd", b"Failed to open output", e);
            let _ = fp.close();
            return 1;
        }
    };
    let ret = (|| -> i32 {
        let pg_ok = match &mut header {
            Some(h) => add_pg_line(h, arg_list.as_deref(), no_pg, &mut cx.log).is_ok(),
            None => no_pg,
        };
        if !pg_ok {
            cx.perr("calmd", b"failed to add PG line to header");
            return 1;
        }
        let Some(h) = header.as_mut() else {
            // sam_hdr_write(fp, NULL)
            cx.perr_errno("calmd", b"Failed to write sam header", Some(Errno::Inval));
            return 1;
        };
        if let Err(e) = fpout.hdr_write_log(h, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno("calmd", b"Failed to write sam header", e);
            return 1;
        }
        let (fai, fe) = match ref_stdin.as_mut() {
            Some(f) => {
                let mut s = opaqs_hts::hfile::StdinSource::File(f);
                crate::cmd::bam_plcmd::fai_load_errno(&ref_file, &mut s, &mut cx.log)
            }
            None => {
                let mut none: &[u8] = b"";
                let mut s = opaqs_hts::hfile::StdinSource::Stream(&mut none);
                crate::cmd::bam_plcmd::fai_load_errno(&ref_file, &mut s, &mut cx.log)
            }
        };
        // fai_load leaves its errno also when it succeeds (ENOENT of a missing .fai it built)
        if fe.is_some() {
            cx.errno = fe;
        }
        let Some(mut fai) = fai else {
            let e = cx.errno;
            cx.perr_errno(
                "calmd",
                format!("Failed to open reference file '{ref_file}'").as_bytes(),
                e,
            );
            return 1;
        };
        let mut cache = RefCache {
            refs: None,
            last_ref: None,
            nref: 0,
            last_tid: -2,
        };
        let mut cur_ref: Option<Ref> = None;
        let mut ref_name: Option<Vec<u8>> = None;
        let mut skipped: u32 = 0;
        let mut md_text = Vec::new();
        let mut b = Bam1::default();
        let r = loop {
            let r = fp.read1(h, &mut b, &mut cx.log);
            cx.note_read(&mut fp);
            if r < 0 {
                break r;
            }
            if b.core.tid >= 0 {
                if cache.last_tid != b.core.tid {
                    let Ok((rf, nm)) = get_ref(&mut cx, &mut fai, h, &mut cache, b.core.tid) else {
                        return 1;
                    };
                    cur_ref = rf;
                    ref_name = nm;
                    if cur_ref.is_none() {
                        let mut m = b"[bam_fillmd] fail to find sequence '".to_vec();
                        m.extend_from_slice(ref_name.as_deref().unwrap_or(b"(unknown)"));
                        m.extend_from_slice(b"' in the reference.\n");
                        cx.eprint(&m);
                        if is_realn || cap_q > 10 {
                            return 1; // would otherwise crash
                        }
                    }
                }
                let (rs, rl): (&[u8], i64) = match &cur_ref {
                    Some(r) => (&r.0, r.1),
                    None => (&[], 0),
                };
                if is_realn {
                    match sam_prob_realn_errno(&mut b, rs, rl, baq_flag, &mut cx.log, &mut cx.errno)
                    {
                        Err(e) => {
                            let mut m = b"Read ".to_vec();
                            m.extend_from_slice(b.qname());
                            m.extend_from_slice(b": ");
                            m.extend_from_slice(e.text().as_bytes());
                            cx.log.error("sam_prob_realn", m);
                            return 1;
                        }
                        Ok(v) if v < -3 => {
                            let e = cx.errno;
                            cx.perr_errno("calmd", b"BAQ alignment failed", e);
                            return 1;
                        }
                        Ok(_) => {}
                    }
                }
                if cap_q > 10 {
                    match sam_cap_mapq(&b, rs, rl, cap_q) {
                        Ok(q) => {
                            if i32::from(b.core.qual) > q {
                                b.core.qual = q as u8;
                            }
                        }
                        Err(e) => {
                            let mut m = b"Read ".to_vec();
                            m.extend_from_slice(b.qname());
                            m.extend_from_slice(b": ");
                            m.extend_from_slice(e.text().as_bytes());
                            cx.log.error("sam_cap_mapq", m);
                            return 1;
                        }
                    }
                }
                if let Some(rf) = cur_ref.clone() {
                    match bam_fillmd1_core(
                        &mut cx,
                        ref_name.as_deref().unwrap_or_default(),
                        &mut b,
                        &rf.0,
                        rf.1,
                        flt_flag,
                        max_nm,
                        quiet,
                        &mut skipped,
                        &mut md_text,
                    ) {
                        Ok(0) => {}
                        Ok(_) => return 1,
                        Err(m) => {
                            cx.perr("calmd", &m);
                            return 1;
                        }
                    }
                }
            }
            if let Err(e) = fpout.write1(h, &b, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno("calmd", b"failed to write to output file", e);
                return 1;
            }
        };
        if r < -1 {
            cx.eprint(b"[bam_fillmd] Error reading input.\n");
            return 1;
        }
        if skipped != 0 {
            cx.eprint(
                format!("[calmd] Warning: {skipped} records skipped due to no query sequence\n")
                    .as_bytes(),
            );
        }
        0
    })();
    let _ = fp.close();
    if fpout.close_log(&mut cx.log) < 0 && ret == 0 {
        cx.eprint(b"[bam_fillmd] error when closing output file\n");
        return 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::{equal_bases, seq_nt16_table};

    /// The bases counted two at a time are the ones that match one by one, from odd and even
    /// places, up to the ends of both and past `N`, `=` and a NUL.
    #[test]
    fn equal_bases_are_counted_as_one_by_one() {
        let mut x = 20_274_307u64;
        let mut next = |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as usize % n
        };
        let mut long = 0;
        for _ in 0..50_000 {
            let n = next(40);
            let odd = 1 + next(30);
            let reff: Vec<u8> = (0..n)
                .map(|_| match next(40) {
                    0 => b"N=\0nR0u"[next(7)],
                    _ => b"ACGTacgt"[next(8)],
                })
                .collect();
            let z = next(6);
            let codes: Vec<u8> = (0..z + n + next(4))
                .map(|i| match reff.get(i.wrapping_sub(z)) {
                    Some(&c) if next(odd) > 0 => seq_nt16_table(c),
                    _ => next(16) as u8,
                })
                .collect();
            let seq: Vec<u8> = codes
                .chunks(2)
                .map(|c| c[0] << 4 | c.get(1).copied().unwrap_or(0))
                .collect();
            let want = reff
                .iter()
                .zip(&codes[z..])
                .take_while(|(c, s)| seq_nt16_table(**c) == **s && **s != 15)
                .count();
            assert_eq!(equal_bases(&seq, z, &reff), want);
            long += usize::from(want > 20);
        }
        assert!(long > 1000);
    }
}
