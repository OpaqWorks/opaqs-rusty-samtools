//! `samtools depad` / `pad2unpad` (padding.c, the whole file; `fai_path` is `view`'s):
//! padded alignments to unpadded ones, against
//! the embedded reference records or a padded FASTA (`-T`).
//!
//! * `-@`/`--threads` is no option here (`SAM_OPT_GLOBAL_OPTIONS(..., '-')`): getopt then
//!   returns `?`, which depad takes, as an unknown option, for "long help" and goes on.
//! * CRAM output named by format (`-C`, `--output-fmt cram`) is written without a reference
//!   (`CRAM_OPT_NO_REF`), as C does; a `.cram` output name alone keeps the reference.
//! * An output that is the input is refused before it is opened (ledger D17 (f)).
//! * Ledger D4, refused with a message where samtools 1.25 has no defined result: `-s`
//!   after `-u` or `-1` (a failed `assert`); a mapped read whose CIGAR has no reference
//!   length (C reads the first byte of a buffer that holds nothing for it: a stale value or
//!   a NULL pointer); a read or mate position outside the reference loaded (C indexes its
//!   position map and reference buffer past what they hold, or a map never made); a mate
//!   on another reference of a read without reference (C fetches a NULL name). The SEQ of a
//!   read without SEQ is read from the bytes behind it, as C reads them, while they lie
//!   inside the record.
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, auto_index, out_fmt_of, stringify_argv};

use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::faidx::{FaiFormat, Faidx, fai_load3_format};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CIGAR_STR, BAM_CINS, BAM_CMATCH, BAM_CPAD,
    BAM_CREF_SKIP, BAM_CSOFT_CLIP, BAM_FUNMAP, Bam1, SEQ_NT16_STR, cigar2rlen, reg2bin,
};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

fn usage(fp: &mut dyn Write, is_long_help: bool) -> i32 {
    let _ = fp.write_all(
        b"\n\
Usage:   samtools depad <in.bam>\n\n\
Options:\n\
\x20 -s           Output is SAM (default is BAM)\n\
\x20 -S           Input is SAM (default is BAM)\n\
\x20 -u           Uncompressed BAM output (can't use with -s)\n\
\x20 -1           Fast compression BAM output (can't use with -s)\n\
\x20 -T, --reference FILE\n\
\x20              Padded reference sequence file [null]\n\
\x20 -o FILE      Output file name [stdout]\n\
\x20 --no-PG      do not add a PG line\n\
\x20 -?           Longer help\n",
    );
    sam_global_opt_help(fp, "-...--..");
    if is_long_help {
        let _ = fp.write_all(
            b"Notes:\n\
\n\
1. Requires embedded reference sequences (before the reads for that reference),\n\
\x20  or ideally a FASTA file of the padded reference sequences (via a -T option).\n\
\n\
2. Input padded alignment reads' CIGAR strings must not use P or I operators.\n\
\n",
        );
    }
    1
}

/// The refusal of a read outside the reference loaded for it.
const OUTSIDE: &str = "it lies outside the reference sequence loaded for it (samtools 1.25 reads \
                       past the reference buffer here)";

/// A refusal (ledger D4): the read's name and the reason.
fn refuse(b: &Bam1, what: &str) -> Vec<u8> {
    let mut m = b"[depad] ERROR: Read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(b"': ");
    m.extend_from_slice(what.as_bytes());
    m.extend_from_slice(b"; refused\n");
    m
}

/// A kstring of bytes as C keeps it: its length `l` (the vector's length).
type KStr = Vec<u8>;

/// A gap among the bases (`seq_nt16_table` codes, 0 to 15) of a [`KStr`]. C has 0 for it,
/// which is the code of `=`: a base stored as `=` becomes a deletion or a pad, SEQ is longer
/// than the new CIGAR says, and the output cannot be read back (ledger D17).
const GAP: u8 = 16;

/// `bam_cigar_gen(l, op)`.
fn cigar_gen(l: i64, op: u32) -> u32 {
    ((l as u32) << 4) | op
}

/// `unpad_seq(b, s)`: 0, 1 when the length does not add up, -1 on a CIGAR operation that
/// is not expected (reported); `Err` where C would read outside the record.
fn unpad_seq(cx: &mut Cx<'_, '_, '_>, b: &Bam1, s: &mut KStr) -> Result<i32, Vec<u8>> {
    let cigar = b.cigar();
    let so = b.seq_offset();
    let length = cigar2rlen(&cigar) as i32;
    s.clear();
    let mut j: usize = 0;
    let mut warned = false;
    for &c in &cigar {
        let op = c & 0xf;
        let ol = (c >> 4) as i32;
        if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
            for _ in 0..ol {
                let Some(&byte) = b.data.get(so + (j >> 1)) else {
                    return Err(refuse(
                        b,
                        "its CIGAR covers more bases than the record holds (samtools 1.25 \
                         reads outside the record here)",
                    ));
                };
                s.push((byte >> ((!j & 1) << 2)) & 0xf);
                j += 1;
            }
        } else if op == BAM_CSOFT_CLIP {
            j += ol as usize;
        } else if op == BAM_CHARD_CLIP {
            // nothing
        } else if op == BAM_CDEL {
            s.extend(std::iter::repeat_n(GAP, ol as usize));
        } else if op == BAM_CREF_SKIP {
            // treat CIGAR N as D (not ideal, but better than ignoring it)
            s.extend(std::iter::repeat_n(GAP, ol as usize));
            if !warned {
                warned = true;
                let mut m = b"[depad] WARNING: CIGAR op N treated as op D in read ".to_vec();
                m.extend_from_slice(b.qname());
                m.push(b'\n');
                cx.eprint(&m);
            }
        } else {
            let mut m = b"[depad] ERROR: Didn't expect CIGAR op ".to_vec();
            m.push(BAM_CIGAR_STR[op as usize]);
            m.extend_from_slice(b" in read ");
            m.extend_from_slice(b.qname());
            m.push(b'\n');
            cx.eprint(&m);
            return Ok(-1);
        }
    }
    Ok(i32::from(length as usize != s.len()))
}

/// `seq_nt16_table[c]`.
fn nt16(c: u8) -> u8 {
    opaqs_hts::realn::seq_nt16_table(c)
}

/// `load_unpadded_ref(fai, ref_name, ref_len, seq)`: 0 or -1 (reported).
fn load_unpadded_ref(
    cx: &mut Cx<'_, '_, '_>,
    fai: &mut Faidx<'_>,
    name: &[u8],
    ref_len: i64,
    seq: &mut KStr,
) -> i32 {
    let (r, len) = fai.fetch64(name, &mut cx.log);
    if len != ref_len {
        let mut m = b"[depad] ERROR: FASTA sequence ".to_vec();
        m.extend_from_slice(name);
        m.extend_from_slice(format!(" length {len}, expected {ref_len}\n").as_bytes());
        cx.eprint(&m);
        return -1;
    }
    let r = r.unwrap_or_default();
    seq.clear();
    for k in 0..usize::try_from(ref_len).unwrap_or(0) {
        let base = r.get(k).copied().unwrap_or(0);
        if base == b'-' || base == b'*' {
            // as in unpad_seq
            seq.push(GAP);
        } else {
            let i = nt16(base);
            if i == 0 {
                let mut m = b"[depad] ERROR: Invalid character ".to_vec();
                m.push(base);
                m.extend_from_slice(
                    format!(" (ASCII {}) in FASTA sequence ", base as i8).as_bytes(),
                );
                m.extend_from_slice(name);
                m.push(b'\n');
                cx.eprint(&m);
                return -1;
            }
            seq.push(i);
        }
    }
    0
}

/// `get_unpadded_len(fai, ref_name, padded_len)`: the number of bases, or -1 (reported).
fn get_unpadded_len(cx: &mut Cx<'_, '_, '_>, fai: &mut Faidx<'_>, name: &[u8], padded: i64) -> i64 {
    let (r, len) = fai.fetch64(name, &mut cx.log);
    if len != padded {
        let mut m = b"[depad] ERROR: FASTA sequence '".to_vec();
        m.extend_from_slice(name);
        m.extend_from_slice(format!("' length {len}, expected {padded}\n").as_bytes());
        cx.eprint(&m);
        return -1;
    }
    let r = r.unwrap_or_default();
    let mut bases = 0i64;
    for k in 0..usize::try_from(padded).unwrap_or(0) {
        let base = r.get(k).copied().unwrap_or(0);
        if base == b'-' || base == b'*' {
            continue;
        }
        if nt16(base) == 0 {
            let mut m = b"[depad] ERROR: Invalid character ".to_vec();
            m.push(base);
            m.extend_from_slice(format!(" (ASCII {}) in FASTA sequence '", base as i8).as_bytes());
            m.extend_from_slice(name);
            m.extend_from_slice(b"'\n");
            cx.eprint(&m);
            return -1;
        }
        bases += 1;
    }
    bases
}

/// `update_posmap(posmap, ref)`: the unpadded position of every padded one.
fn update_posmap(posmap: &mut Option<Vec<i32>>, r: &KStr) {
    let mut m = Vec::with_capacity(r.len());
    let mut k = 0i32;
    for &c in r {
        m.push(k);
        if c != GAP {
            k += 1;
        }
    }
    *posmap = Some(m);
}

/// `posmap[i]`, or the refusal where C reads past what the map holds (or has no map).
fn posmap_at(posmap: Option<&Vec<i32>>, i: i64, b: &Bam1, what: &str) -> Result<i64, Vec<u8>> {
    posmap
        .and_then(|m| usize::try_from(i).ok().and_then(|i| m.get(i)))
        .map(|&v| i64::from(v))
        .ok_or_else(|| refuse(b, what))
}

/// `replace_cigar(b, n, cigar)`: -1 when the record would grow too large (reported).
fn replace_cigar(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, cigar: &[u32]) -> i32 {
    let n = cigar.len();
    let nc = b.core.n_cigar as usize;
    if n > nc && ((i64::from(i32::MAX) - b.data.len() as i64) / 4) < (n - nc) as i64 {
        cx.eprint(b"[depad] ERROR: BAM record too big\n");
        return -1;
    }
    let co = b.cigar_offset();
    let so = b.seq_offset();
    let mut d = Vec::with_capacity(b.data.len() + 4 * n);
    d.extend_from_slice(&b.data[..co]);
    for c in cigar {
        d.extend_from_slice(&c.to_le_bytes());
    }
    d.extend_from_slice(&b.data[so..]);
    b.data = d;
    b.core.n_cigar = n as u32;
    0
}

/// The state `bam_pad2unpad` carries from read to read.
struct Pad {
    r: KStr,
    q: KStr,
    r_tid: i32,
    posmap: Option<Vec<i32>>,
}

/// One mapped read of `bam_pad2unpad` (the part between `n2 = 0` and the bin): 0, -1 for
/// an error (reported).
#[allow(clippy::too_many_lines)]
fn depad_read(
    cx: &mut Cx<'_, '_, '_>,
    h: &SamHdr,
    fai: &mut Option<Faidx<'_>>,
    st: &mut Pad,
    b: &mut Bam1,
) -> Result<i32, Vec<u8>> {
    let cigar = b.cigar();
    let mut cigar2: Vec<u32> = Vec::new();
    let tid = b.core.tid;
    let name = h.tid2name(tid).map(<[u8]>::to_vec);
    if b.core.pos == 0 && tid >= 0 && name.as_deref() == Some(b.qname()) {
        // an embedded reference
        st.r_tid = tid;
        let mut r = std::mem::take(&mut st.r);
        let u = unpad_seq(cx, b, &mut r)?;
        st.r = r;
        if u != 0 {
            let mut m = b"[depad] ERROR: Problem parsing SEQ and/or CIGAR in reference ".to_vec();
            m.extend_from_slice(b.qname());
            m.push(b'\n');
            cx.eprint(&m);
            return Ok(-1);
        }
        if h.tid2len(st.r_tid) != st.r.len() as i64 {
            let mut m = b"[depad] ERROR: (Padded) length of '".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(
                format!(
                    "' is {} in BAM header, but {} in embedded reference\n",
                    h.tid2len(st.r_tid),
                    st.r.len()
                )
                .as_bytes(),
            );
            cx.eprint(&m);
            return Ok(-1);
        }
        if let Some(f) = fai.as_mut() {
            // check the embedded reference matches the FASTA file
            let nm = name.clone().unwrap_or_default();
            if load_unpadded_ref(cx, f, &nm, h.tid2len(tid), &mut st.q) != 0 {
                let mut m = b"[depad] ERROR: Failed to load embedded reference '".to_vec();
                m.extend_from_slice(&nm);
                m.extend_from_slice(b"' from FASTA\n");
                cx.eprint(&m);
                return Ok(-1);
            }
            for i in 0..st.r.len() {
                if st.r[i] != st.q[i] {
                    // gaps shown as ASCII 45
                    let ch = |v: u8| {
                        if v == GAP {
                            45
                        } else {
                            SEQ_NT16_STR[usize::from(v)]
                        }
                    };
                    let mut m =
                        b"[depad] ERROR: Embedded sequence and reference FASTA don't match for "
                            .to_vec();
                    m.extend_from_slice(&nm);
                    m.extend_from_slice(format!(" base {}, '", i + 1).as_bytes());
                    m.push(ch(st.r[i]));
                    m.extend_from_slice(b"' vs '");
                    m.push(ch(st.q[i]));
                    m.extend_from_slice(b"'\n");
                    cx.eprint(&m);
                    return Ok(-1);
                }
            }
        }
        cigar2.push(cigar_gen(i64::from(b.core.l_qseq), BAM_CMATCH));
        if replace_cigar(cx, b, &cigar2) < 0 {
            return Ok(-1);
        }
        update_posmap(&mut st.posmap, &st.r);
    } else if !cigar.is_empty() {
        if tid < 0 {
            let mut m = b"[depad] ERROR: Read '".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(b"' has CIGAR but no RNAME\n");
            cx.eprint(&m);
            return Ok(-1);
        } else if tid == st.r_tid {
            // good case, reference available
        } else if let Some(f) = fai.as_mut() {
            let nm = name.clone().unwrap_or_default();
            if load_unpadded_ref(cx, f, &nm, h.tid2len(tid), &mut st.r) != 0 {
                let mut m = b"[depad] ERROR: Failed to load '".to_vec();
                m.extend_from_slice(&nm);
                m.extend_from_slice(b"' from reference FASTA\n");
                cx.eprint(&m);
                return Ok(-1);
            }
            update_posmap(&mut st.posmap, &st.r);
            st.r_tid = tid;
        } else {
            let mut m = b"[depad] ERROR: Missing ".to_vec();
            m.extend_from_slice(&name.clone().unwrap_or_default());
            m.extend_from_slice(b" embedded reference sequence (and no FASTA file)\n");
            cx.eprint(&m);
            return Ok(-1);
        }
        let mut q = std::mem::take(&mut st.q);
        let u = unpad_seq(cx, b, &mut q)?;
        st.q = q;
        if u != 0 {
            let mut m = b"[depad] ERROR: Problem parsing SEQ and/or CIGAR in read ".to_vec();
            m.extend_from_slice(b.qname());
            m.push(b'\n');
            cx.eprint(&m);
            return Ok(-1);
        }
        if st.q.is_empty() {
            return Err(refuse(
                b,
                "its CIGAR has no reference length (samtools 1.25 reads the first byte of a \
                 buffer that holds nothing for this read: a value left by an earlier read, or \
                 a NULL pointer)",
            ));
        }
        let first = cigar[0];
        let last = cigar[cigar.len() - 1];
        if first & 0xf == BAM_CSOFT_CLIP {
            cigar2.push(first);
        } else if first & 0xf == BAM_CHARD_CLIP {
            cigar2.push(first);
            if cigar.len() > 2 && cigar[1] & 0xf == BAM_CSOFT_CLIP {
                cigar2.push(cigar[1]);
            }
        }
        // the CIGAR operation of every base of the aligned read
        let pos = b.core.pos;
        let rat = |st: &Pad, k: i64, b: &Bam1| -> Result<u8, Vec<u8>> {
            usize::try_from(k)
                .ok()
                .and_then(|k| st.r.get(k).copied())
                .ok_or_else(|| refuse(b, OUTSIDE))
        };
        for i in 0..st.q.len() {
            let k = pos + i as i64;
            let rk = rat(st, k, b)?;
            let op = match (st.q[i] == GAP, rk == GAP) {
                (false, false) => BAM_CMATCH,
                (false, true) => BAM_CINS,
                (true, false) => BAM_CDEL,
                (true, true) => BAM_CPAD,
            };
            st.q[i] = op as u8;
        }
        // include any pads if it starts with an insertion
        let mut k: i64 = if u32::from(st.q[0]) == BAM_CINS {
            let mut k = 0i64;
            while k + 1 < pos && rat(st, pos - k - 1, b)? == GAP {
                k += 1;
            }
            if k != 0 {
                cigar2.push(cigar_gen(k, BAM_CPAD));
            }
            0
        } else if u32::from(st.q[0]) == BAM_CPAD {
            // join 'k' CPAD to the first CPAD too
            let mut k = 0i64;
            while k + 1 < pos && rat(st, pos - k - 1, b)? == GAP {
                k += 1;
            }
            k
        } else {
            0
        };
        // count consecutive CIGAR operations into a CIGAR string
        k += 1;
        let mut op = u32::from(st.q[0]);
        for i in 1..st.q.len() {
            if op == u32::from(st.q[i]) {
                k += 1;
            } else {
                cigar2.push(cigar_gen(k, op));
                op = u32::from(st.q[i]);
                k = 1;
            }
        }
        cigar2.push(cigar_gen(k, op));
        if last & 0xf == BAM_CSOFT_CLIP {
            cigar2.push(last);
        } else if last & 0xf == BAM_CHARD_CLIP {
            if cigar.len() > 2 && cigar[cigar.len() - 2] & 0xf == BAM_CSOFT_CLIP {
                cigar2.push(cigar[cigar.len() - 2]);
            }
            cigar2.push(last);
        }
        // remove redundant P operators between M/X/=/D operators, e.g. 5M2P10M -> 15M
        for i in 2..cigar2.len() {
            if cigar2[i - 1] & 0xf == BAM_CPAD {
                let pre_op = cigar2[i - 2] & 0xf;
                let post_op = cigar2[i] & 0xf;
                // no X/= to check: the code above uses M only
                if (pre_op == BAM_CMATCH || pre_op == BAM_CDEL)
                    && (post_op == BAM_CMATCH || post_op == BAM_CDEL)
                {
                    // a redundant P operator
                    cigar2[i - 1] = 0; // i.e. 0M
                    // the same operator either side: combine them in post_op
                    if pre_op == post_op {
                        cigar2[i] = cigar_gen(
                            i64::from(cigar2[i - 2] >> 4) + i64::from(cigar2[i] >> 4),
                            post_op,
                        );
                        cigar2[i - 2] = 0;
                    }
                }
            }
        }
        // remove the zeroed operators (0M)
        cigar2.retain(|&c| c != 0);
        if replace_cigar(cx, b, &cigar2) < 0 {
            return Ok(-1);
        }
    }
    // even unmapped reads can have a POS value, e.g. if their mate was mapped
    if b.core.pos != -1 {
        b.core.pos = posmap_at(
            st.posmap.as_ref(),
            b.core.pos,
            b,
            "its position lies outside the reference sequence loaded (samtools 1.25 reads \
             past its position map here, or uses one it never made)",
        )?;
    }
    if b.core.mtid < 0 || b.core.mpos < 0 {
        // no mate to worry about; clean up a mate position without a mate reference
        b.core.mtid = -1;
        b.core.mpos = -1;
    } else if b.core.mtid == b.core.tid {
        b.core.mpos = posmap_at(
            st.posmap.as_ref(),
            b.core.mpos,
            b,
            "its mate position lies outside the reference sequence loaded (samtools 1.25 \
             reads past its position map here)",
        )?;
    } else {
        // the nasty case: the mate's map must be loaded
        let Some(f) = fai.as_mut() else {
            let mut m = b"[depad] ERROR: Needed reference ".to_vec();
            m.extend_from_slice(h.tid2name(b.core.mtid).unwrap_or(b"(null)"));
            m.extend_from_slice(b" sequence for mate (and no FASTA file)\n");
            cx.eprint(&m);
            return Ok(-1);
        };
        let mname = h
            .tid2name(b.core.mtid)
            .map(<[u8]>::to_vec)
            .unwrap_or_default();
        if load_unpadded_ref(cx, f, &mname, h.tid2len(b.core.mtid), &mut st.r) != 0 {
            let mut m = b"[depad] ERROR: Failed to load '".to_vec();
            m.extend_from_slice(&mname);
            m.extend_from_slice(b"' from reference FASTA\n");
            cx.eprint(&m);
            return Ok(-1);
        }
        update_posmap(&mut st.posmap, &st.r);
        b.core.mpos = posmap_at(
            st.posmap.as_ref(),
            b.core.mpos,
            b,
            "its mate position lies outside the mate's reference sequence (samtools 1.25 \
             reads past its position map here)",
        )?;
        // restore the reference and the map
        let Some(own) = h.tid2name(b.core.tid).map(<[u8]>::to_vec) else {
            return Err(refuse(
                b,
                "its mate is on another reference but it has none itself (samtools 1.25 \
                 fetches a sequence without a name here)",
            ));
        };
        if load_unpadded_ref(cx, f, &own, h.tid2len(b.core.tid), &mut st.r) != 0 {
            let mut m = b"[depad] ERROR: Failed to load '".to_vec();
            m.extend_from_slice(&own);
            m.extend_from_slice(b"' from reference FASTA\n");
            cx.eprint(&m);
            return Ok(-1);
        }
        update_posmap(&mut st.posmap, &st.r);
    }
    // most reads have moved: always recalculate the bin
    b.core.bin = reg2bin(b.core.pos, b.endpos(), 14, 5) as u16;
    Ok(0)
}

/// `bam_pad2unpad(in, out, h, fai)`: 0, or 1 / -1 on failure (reported).
fn bam_pad2unpad(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    out: &mut SamOut<'_>,
    h: &mut SamHdr,
    fai: &mut Option<Faidx<'_>>,
) -> i32 {
    let mut st = Pad {
        r: Vec::new(),
        q: Vec::new(),
        r_tid: -1,
        posmap: None,
    };
    let mut b = Bam1::default();
    let read_ret = loop {
        let r = inp.read1(h, &mut b, &mut cx.log);
        cx.note_read(inp);
        if r < 0 {
            break r;
        }
        // cannot depad unmapped CRAM data
        if b.core.flag & BAM_FUNMAP == 0 {
            match depad_read(cx, h, fai, &mut st, &mut b) {
                Ok(0) => {}
                Ok(_) => return -1,
                Err(m) => {
                    cx.eprint(&m);
                    return -1;
                }
            }
        }
        if let Err(e) = out.write1(h, &b, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno("depad", b"error writing to output", e);
            return -1;
        }
    };
    if read_ret < -1 {
        cx.eprint(b"[depad] truncated file.\n");
        return 1;
    }
    0
}

/// `fix_header(old, fai)`: the header with the unpadded `@SQ` lengths, `None` on failure.
fn fix_header(cx: &mut Cx<'_, '_, '_>, old: &SamHdr, fai: &mut Faidx<'_>) -> Option<SamHdr> {
    let mut header = old.dup();
    let mut ret = 0;
    for i in 0..old.nref() {
        let ti = i as i32;
        let name = old.tid2name(ti).map(<[u8]>::to_vec).unwrap_or_default();
        let plen = old.tid2len(ti);
        let ulen = get_unpadded_len(cx, fai, &name, plen);
        if ulen < 0 {
            let mut m = b"[depad] ERROR getting unpadded length of '".to_vec();
            m.extend_from_slice(&name);
            m.extend_from_slice(format!("', padded length {plen}\n").as_bytes());
            cx.eprint(&m);
        } else if ulen > plen {
            let mut m = b"[depad] New unpadded length of '".to_vec();
            m.extend_from_slice(&name);
            m.extend_from_slice(
                format!("' is larger than the padded length ({ulen} > {plen})\n").as_bytes(),
            );
            cx.eprint(&m);
            ret = 1;
        } else {
            let hname = header.tid2name(ti).map(<[u8]>::to_vec).unwrap_or_default();
            let len_buf = ulen.to_string();
            if header
                .update_line(
                    b"SQ",
                    b"SN",
                    &hname,
                    &[(b"LN", len_buf.as_bytes())],
                    &mut cx.log,
                )
                .is_err()
            {
                ret = 1;
                let mut m = b"[depad] Error updating length of '".to_vec();
                m.extend_from_slice(&hname);
                m.extend_from_slice(
                    format!("' from {} to {ulen}\n", header.tid2len(ti)).as_bytes(),
                );
                cx.eprint(&m);
            }
        }
    }
    (ret == 0).then_some(header)
}

/// `main_pad2unpad`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, 0, 0, b'T', b'-']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let mut compress_level: i32 = -1;
    let (mut is_long_help, mut no_pg) = (false, false);
    let mut fn_out: Option<String> = None;
    let mut g = Getopt::new(argv, "SCso:u1T:?", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        match c {
            0x53 => {} // 'S'
            0x43 => {
                // 'C'
                ga.out.format = "cram".to_string();
                ga.out.bgzf = false;
            }
            0x73 => {
                // 's': assert(compress_level == -1)
                if compress_level != -1 {
                    cx.eprint(
                        b"[depad] ERROR: -s cannot follow -u or -1 (samtools 1.25 stops here \
                          with the failed assertion `compress_level == -1'); refused\n",
                    );
                    return 1;
                }
                ga.out.format = "sam".to_string();
                ga.out.bgzf = false;
            }
            0x6f => fn_out = g.optarg.clone(), // 'o'
            0x75 | 0x31 => {
                // 'u', '1'
                compress_level = i32::from(c == 0x31);
                if ga.out.format.is_empty() {
                    ga.out.format = "bam".to_string();
                    ga.out.bgzf = false;
                }
            }
            1 => no_pg = true,
            0x3f => is_long_help = true,
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    let mut m = b"[bam_fillmd] unrecognized option '-".to_vec();
                    m.push(c as u8);
                    m.extend_from_slice(b"'\n\n");
                    cx.eprint(&m);
                    return usage(cx.log.err(), is_long_help);
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.is_empty() {
        return usage(cx.log.err(), is_long_help);
    }
    let mut out_mode = "wh".to_string();
    if compress_level >= 0 {
        out_mode.push(char::from(b'0' + compress_level as u8));
    }
    // load the FASTA reference (also needed for SAM -> BAM if the header lacks @SQ)
    let mut fn_fai: Option<String> = None;
    let mut fai: Option<Faidx<'static>> = None;
    if let Some(r) = ga.reference.clone() {
        let (f, e) = crate::cmd::view::fai_path_errno(&r, &mut cx.log, io.stdin.reborrow());
        fn_fai = f;
        if e.is_some() {
            cx.errno = e;
        }
        let mut en = None;
        fai = fai_load3_format(
            &r,
            fn_fai.as_deref(),
            None,
            true,
            FaiFormat::Fasta,
            None,
            None,
            &mut cx.log,
            &mut en,
        );
        if en.is_some() {
            cx.errno = en;
        }
    }
    let inname = operands[0].clone();
    let prior = cx.errno;
    let opened = super::sam_open_in_after(&inname, &ga, io.stdin.reborrow(), prior, &mut cx.log);
    let mut inp = match opened {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "depad",
                format!("failed to open \"{inname}\" for reading").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    if let Some(f) = &fn_fai {
        // hts_set_fai_filename
        inp.fn_aux = Some(f.clone());
    }
    let Ok(mut h) = inp.hdr_read(&mut cx.log) else {
        cx.eprint(format!("[depad] failed to read the header from \"{inname}\".\n").as_bytes());
        let _ = inp.close();
        return 1;
    };
    if let Some(e) = inp.errno() {
        cx.errno = Some(e);
    }
    let mut h_fix: Option<SamHdr> = None;
    if let Some(f) = fai.as_mut() {
        match fix_header(&mut cx, &h, f) {
            Some(x) => h_fix = Some(x),
            None => {
                cx.eprint(b"[depad] failed to fix the header from\n");
                let _ = inp.close();
                return 1;
            }
        }
    } else {
        cx.eprint(
            b"[depad] Warning - reference lengths will not be corrected without FASTA reference\n",
        );
    }
    match fn_out.as_deref().and_then(sam_open_mode) {
        Some(m) => out_mode.push_str(m),
        None => out_mode.push('b'),
    }
    let out_name = fn_out.clone().unwrap_or_else(|| "-".to_string());
    // ledger D17 (f): an output that is the input would be truncated while it is read
    if let Some(o) = &fn_out
        && let Some(m) = crate::util::refuse_output(o, ga.write_index, &[&inname])
    {
        cx.perr("depad", &m);
        let _ = inp.close();
        return 1;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(&stdout_cell);
    let mut out = match SamOut::open(
        &out_name,
        &out_mode,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno(
                "depad",
                format!(
                    "failed to open \"{}\" for writing",
                    fn_out.as_deref().unwrap_or("standard output")
                )
                .as_bytes(),
                e,
            );
            let _ = inp.close();
            return 1;
        }
    };
    // padding.c:534-537: reference-based CRAM would need an unpadded reference
    if ga.out.format == "cram" {
        out.set_no_ref();
    }
    let mut ret = (|| -> i32 {
        {
            let hw: &mut SamHdr = match h_fix.as_mut() {
                Some(x) => x,
                None => &mut h,
            };
            if !no_pg {
                let arg_list = stringify_argv(&args[0], g.argv());
                if add_pg_line(hw, Some(&arg_list), false, &mut cx.log).is_err() {
                    cx.eprint(b"[depad] failed to add PG line to header\n");
                    return 1;
                }
            }
            if out.hdr_write_log(hw, &mut cx.log).is_err() {
                cx.eprint(b"[depad] failed to write header.\n");
                return 1;
            }
            if ga.write_index && !auto_index(&mut cx, &mut out, fn_out.as_deref().unwrap_or(""), hw)
            {
                return 1;
            }
        }
        let mut ret = 0;
        // the depad itself reads and writes with the original header
        if bam_pad2unpad(&mut cx, &mut inp, &mut out, &mut h, &mut fai) != 0 {
            ret = 1;
        }
        if ga.write_index
            && let Err(e) = out.idx_save(&mut cx.log)
        {
            let e = e.or(cx.errno);
            cx.perr_errno("depad", b"writing index failed", e);
            ret = 1;
        }
        ret
    })();
    let _ = inp.close();
    if out.close_log(&mut cx.log) < 0 {
        cx.eprint(b"[depad] error on closing output file.\n");
        ret = 1;
    }
    ret
}
