//! `samtools mpileup` (bam_plcmd.c), with the sample counting of sample.c and
//! `read_file_list` (also used by `depth` and `coverage`).
//!
//! Ledger notes: CRAM inputs are read through `opaqs_hts::cram`; `-@` does not
//! exist here (the threads option is disabled in C too). Where C reads outside a record or
//! through a name it cannot find (D4) the port stops with a message instead.
use crate::bedidx::{BedReadError, RegHash, bed_overlap, bed_read};
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use crate::{Io, StdinSource};
use opaqs_hts::faidx::{FaiFormat, Faidx, fai_load3_format};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_querys_fp};
use opaqs_hts::kstring::kputd;
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::mods::{BaseMod, ModState, bam_mods_at_qpos_log, bam_parse_basemod};
use opaqs_hts::pileup::{HTS_POS_MAX, Mplp, Pileup1, Plp, PlpSource, plp_insertion_mod, put_mod};
use opaqs_hts::realn::{sam_cap_mapq, sam_prob_realn, seq_nt16_table};
use opaqs_hts::record::{
    BAM_FDUP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREVERSE, BAM_FSECONDARY, BAM_FUNMAP,
    Bam1, bam_aux2a, bam_aux2f, bam_aux2i, bam_aux2z, flag2str, str2flag,
};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::rc::Rc;

const MPLP_NO_ORPHAN: i32 = 1 << 3;
const MPLP_REALN: i32 = 1 << 4;
const MPLP_REDO_BAQ: i32 = 1 << 6;
const MPLP_ILLUMINA13: i32 = 1 << 7;
const MPLP_IGNORE_RG: i32 = 1 << 8;
const MPLP_SMART_OVERLAPS: i32 = 1 << 10;
const MPLP_PRINT_MAPQ_CHAR: i32 = 1 << 11;
const MPLP_PRINT_QPOS: i32 = 1 << 12;
const MPLP_PRINT_QNAME: i32 = 1 << 13;
const MPLP_PRINT_FLAG: i32 = 1 << 14;
const MPLP_PRINT_RNAME: i32 = 1 << 15;
const MPLP_PRINT_POS: i32 = 1 << 16;
const MPLP_PRINT_MAPQ: i32 = 1 << 17;
const MPLP_PRINT_RNEXT: i32 = 1 << 19;
const MPLP_PRINT_PNEXT: i32 = 1 << 20;
const MPLP_PRINT_RLEN: i32 = 1 << 24;
const MPLP_PRINT_ENDPOS: i32 = 1 << 25;
const MPLP_PRINT_MODS: i32 = 1 << 26;
const MPLP_PRINT_QPOS5: i32 = 1 << 27;
const MPLP_PRINT_LAST: i32 = 1 << 28;
const MPLP_MAX_DEPTH: i32 = 8000;

/// `mplp_conf_t` (the parts the pileup reads).
#[derive(Debug, Default)]
struct Conf {
    /// `conf->fai_fname` (`-f`, or `--reference`)
    fai_fname: Option<String>,
    min_mq: i32,
    flag: i32,
    min_base_q: i32,
    cap_q_thres: i32,
    max_depth: i32,
    all: i32,
    rev_del: bool,
    rflag_require: i32,
    rflag_filter: i32,
    reg: Option<String>,
    output_fname: Option<String>,
    bed: Option<RegHash>,
    rghash: Option<HashSet<Vec<u8>>>,
    /// `conf->auxlist`: `Some` once `--output-extra` was given (it may hold no tag).
    auxlist: Option<Vec<Vec<u8>>>,
    sep: u8,
    empty: u8,
    no_ins: i32,
    no_ins_mods: bool,
    no_del: i32,
    no_ends: bool,
}

/// `mplp_ref_t`: three cached reference sequences.
#[derive(Debug)]
struct MpRef {
    seq: [Option<Rc<Vec<u8>>>; 3],
    id: [i32; 3],
    len: [i64; 3],
}

/// What every file's reader and the output loop share (C: `conf`, `conf->fai`, `mp_ref`
/// and the first file's header, which `data[i]->h` names for every file).
struct Shared {
    conf: Conf,
    fai: Option<Faidx<'static>>,
    mp: MpRef,
    h0: SamHdr,
}

/// `mplp_aux_t`.
struct Aux<'a> {
    fp: HtsFile<'a>,
    iter: Option<HtsItr>,
    /// The file's own header (`fp->bam_header`, read through by the region iterator); for
    /// the first file it is `Shared::h0` itself.
    own_h: Option<SamHdr>,
    curr_tid: i32,
    failed_tid: i32,
}

/// `pileup_cd`.
#[derive(Debug, Default)]
struct Cd {
    m: Option<Box<ModState>>,
    endpos: i64,
}

/// The message of ledger D4 when a reference id has no name in the first file's header
/// (C passes NULL on to `bed_overlap` / `faidx_fetch_seq64` and crashes).
fn d4_no_name(log: &mut Log<'_>, tid: i32) {
    log.error(
        "mpileup",
        format!(
            "reference id {tid} of a read has no name in the header of the first input \
             (samtools 1.25 crashes here); refused"
        ),
    );
}

/// `mplp_get_ref(ma, tid, &ref, &ref_len)`: the cached sequence and its length, `None`
/// when there is none (`*ref = NULL`; `*ref_len` is then left as it was). `Err` = D4 or D17.
fn mplp_get_ref(
    curr_tid: i32,
    failed_tid: &mut i32,
    sh: &mut Shared,
    tid: i32,
    log: &mut Log<'_>,
) -> Result<Option<(Rc<Vec<u8>>, i64)>, ()> {
    let Some(fai) = sh.fai.as_mut() else {
        return Ok(None);
    };
    let r = &mut sh.mp;
    // the fast case: asking for element 0 (typically curr_tid)
    if tid == r.id[0] {
        return Ok(r.seq[0].clone().map(|s| (s, r.len[0])));
    }
    // find the reference tid; if it's curr_tid then shuffle it to element 0
    for x in 1..3 {
        if tid != r.id[x] {
            continue;
        }
        let mut x = x;
        if tid == curr_tid {
            // x is 1 (aBc -> Bac) or 2 (abC -> Cab)
            let (tid_x, len_x, seq_x) = (r.id[x], r.len[x], r.seq[x].take());
            for k in (1..=x).rev() {
                r.id[k] = r.id[k - 1];
                r.len[k] = r.len[k - 1];
                let prev = r.seq[k - 1].clone();
                r.seq[k] = prev;
            }
            r.id[0] = tid_x;
            r.len[0] = len_x;
            r.seq[0] = seq_x;
            x = 0;
        }
        return Ok(r.seq[x].clone().map(|s| (s, r.len[x])));
    }
    // new, so fill slot 0 if curr_tid, 1 if not
    r.seq[2] = None;
    let x = if tid == curr_tid {
        r.id[2] = r.id[1];
        r.len[2] = r.len[1];
        r.seq[2] = r.seq[1].take();
        r.id[1] = r.id[0];
        r.len[1] = r.len[0];
        let first = r.seq[0].clone();
        r.seq[1] = first;
        0
    } else {
        r.id[2] = r.id[1];
        r.len[2] = r.len[1];
        r.seq[2] = r.seq[1].take();
        1
    };
    r.id[x] = tid;
    if tid + 1 == *failed_tid {
        // don't try repeatedly trying to load an absent ref
        r.seq[x] = None;
    } else {
        let Some(name) = sh.h0.tid2name(tid).map(<[u8]>::to_vec) else {
            d4_no_name(log, tid);
            return Err(());
        };
        let (s, len) = fai.fetch_seq64(&name, 0, HTS_POS_MAX, log);
        if s.is_none() && len == -1 {
            // the index has the name and the file does not have the bases: C goes on without a
            // reference (REF is N, no BAQ), exit status 0. Refused (ledger D17). A name the
            // index does not have (-2) stays an absent reference.
            let mut m = b"cannot read the reference sequence \"".to_vec();
            m.extend_from_slice(&name);
            m.extend_from_slice(b"\" that the index of the reference file names; refused");
            log.error("mpileup", m);
            return Err(());
        }
        r.len[x] = len;
        r.seq[x] = s.map(Rc::new);
    }
    if r.seq[x].is_none() {
        // +1 so calloc initialisation is sufficient
        *failed_tid = tid + 1;
        r.seq[x] = None;
        r.id[x] = -1;
        r.len[x] = 0;
        return Ok(None);
    }
    Ok(r.seq[x].clone().map(|s| (s, r.len[x])))
}

impl PlpSource for Aux<'_> {
    type Ctx = Shared;
    type Cd = Cd;

    /// `mplp_func`.
    fn read(&mut self, sh: &mut Shared, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let mut has_ref = false;
        let mut last_tid = -1;
        let mut reff: Option<(Rc<Vec<u8>>, i64)> = None;
        let mut ret;
        loop {
            ret = match self.iter.as_mut() {
                Some(it) => {
                    let h = self.own_h.as_mut().unwrap_or(&mut sh.h0);
                    sam_itr_next(&mut self.fp, it, h, b, log)
                }
                None => self.fp.read1(&mut sh.h0, b, log),
            };
            if ret < 0 {
                break;
            }
            let conf = &sh.conf;
            let c = b.core;
            if c.tid < 0 || i32::from(c.flag) & i32::from(BAM_FUNMAP) != 0 {
                // exclude unmapped reads
                continue;
            }
            let flag = i32::from(c.flag);
            if conf.rflag_require != 0 && conf.rflag_require & flag == 0 {
                continue;
            }
            if conf.rflag_filter != 0 && conf.rflag_filter & flag != 0 {
                continue;
            }
            if let Some(bed) = &conf.bed
                && conf.all == 0
            {
                // test overlap
                let Some(name) = sh.h0.tid2name(c.tid) else {
                    d4_no_name(log, c.tid);
                    return -2;
                };
                if !bed_overlap(bed, name, c.pos, b.endpos()) {
                    continue;
                }
            }
            if let Some(rgh) = &conf.rghash {
                // exclude read groups
                if let Ok(Some(rg)) = b.aux_get(b"RG", log)
                    && b.data[rg] == b'Z'
                    && rgh.contains(bam_aux2z(&b.data, rg).unwrap_or(b""))
                {
                    continue;
                }
            }
            if conf.flag & MPLP_ILLUMINA13 != 0 {
                let qo = b.qual_offset();
                for i in 0..usize::try_from(c.l_qseq).unwrap_or(0) {
                    let q = &mut b.data[qo + i];
                    *q = (*q).saturating_sub(31);
                }
            }
            if sh.fai.is_some() && c.tid >= 0 {
                if !has_ref || last_tid != c.tid {
                    match mplp_get_ref(self.curr_tid, &mut self.failed_tid, sh, c.tid, log) {
                        Ok(r) => {
                            has_ref = r.is_some();
                            if let Some(r) = r {
                                reff = Some(r);
                            }
                        }
                        Err(()) => return -2,
                    }
                    last_tid = c.tid;
                }
                if has_ref && let Some((_, ref_len)) = &reff {
                    let ref_len = *ref_len;
                    if ref_len <= c.pos {
                        // exclude reads outside of the reference sequence
                        let _ = writeln!(
                            log.err(),
                            "[mplp_func] Skipping because {} is outside of {} [ref:{}]",
                            c.pos,
                            ref_len,
                            c.tid
                        );
                        continue;
                    }
                }
            } else {
                has_ref = false;
            }
            let conf = &sh.conf;
            let mut skip = false;
            if has_ref
                && conf.flag & MPLP_REALN != 0
                && let Some((r, rl)) = &reff
            {
                let f = if conf.flag & MPLP_REDO_BAQ != 0 { 7 } else { 3 };
                if let Err(e) = sam_prob_realn(b, r, *rl, f, log) {
                    let mut m = b"Read ".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(b": ");
                    m.extend_from_slice(e.text().as_bytes());
                    log.error("sam_prob_realn", m);
                    return -2;
                }
            }
            if has_ref
                && conf.cap_q_thres > 10
                && let Some((r, rl)) = &reff
            {
                match sam_cap_mapq(b, r, *rl, conf.cap_q_thres) {
                    Ok(q) if q < 0 => skip = true,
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
                        log.error("sam_cap_mapq", m);
                        return -2;
                    }
                }
            }
            let f = i32::from(b.core.flag);
            if i32::from(b.core.qual) < conf.min_mq
                || (conf.flag & MPLP_NO_ORPHAN != 0
                    && f & i32::from(BAM_FPAIRED) != 0
                    && f & i32::from(BAM_FPROPER_PAIR) == 0)
            {
                skip = true;
            }
            if !skip {
                break;
            }
        }
        ret
    }
}

/// `bam_sample_t` as far as `mpileup` uses it: the number of distinct samples.
#[derive(Debug, Default)]
struct Samples {
    rg2smid: HashMap<Vec<u8>, i32>,
    sm2id: HashMap<Vec<u8>, i32>,
    n: i32,
}

fn find(hay: &[u8], from: usize, needle: &[u8]) -> Option<usize> {
    if from > hay.len() {
        return None;
    }
    hay[from..]
        .windows(needle.len())
        .position(|w| w == needle)
        .map(|p| p + from)
}

impl Samples {
    /// `add_pair`.
    fn add_pair(&mut self, key: &[u8], val: &[u8]) {
        if self.rg2smid.contains_key(key) {
            return; // duplicated @RG-ID
        }
        let id = match self.sm2id.get(val) {
            Some(&v) => v,
            None => {
                self.sm2id.insert(val.to_vec(), self.n);
                self.n += 1;
                self.n - 1
            }
        };
        self.rg2smid.insert(key.to_vec(), id);
    }

    /// `bam_smpl_add(sm, fn, txt)`.
    fn add(&mut self, fname: &[u8], txt: Option<&[u8]>) {
        let Some(txt) = txt else {
            self.add_pair(fname, fname);
            return;
        };
        // a C string: up to its first NUL
        let txt = &txt[..txt.iter().position(|&c| c == 0).unwrap_or(txt.len())];
        let mut p = 0usize;
        let mut n = 0;
        let mut first_sm: Option<Vec<u8>> = None;
        while let Some(q0) = find(txt, p, b"@RG") {
            p = q0 + 3;
            let q = find(txt, p, b"\tID:").map(|x| x + 4);
            let r = find(txt, p, b"\tSM:").map(|x| x + 4);
            let (Some(q), Some(r)) = (q, r) else {
                break;
            };
            let stop = |s: usize| {
                txt[s..]
                    .iter()
                    .position(|&c| c == b'\t' || c == b'\n')
                    .map_or(txt.len(), |e| s + e)
            };
            let (u, v) = (stop(q), stop(r));
            let mut key = fname.to_vec();
            key.push(b'/');
            key.extend_from_slice(&txt[q..u]);
            let sm = txt[r..v].to_vec();
            self.add_pair(&key, &sm);
            if first_sm.is_none() {
                first_sm = Some(sm);
            }
            p = if q > r { q } else { r };
            n += 1;
        }
        if n == 0 {
            self.add_pair(fname, fname);
        } else if n == 1
            && let Some(f) = first_sm
        {
            // only one RG in the header and reads not annotated: use it
            self.add_pair(fname, &f);
        }
    }
}

/// `is_url`: the name starts with a URL scheme and a colon (also an empty scheme).
fn is_url(s: &[u8]) -> bool {
    let n = s
        .iter()
        .take_while(|&&c| c.is_ascii_alphanumeric() || c == b'+' || c == b'.' || c == b'-')
        .count();
    s.get(n) == Some(&b':')
}

/// `read_file_list(file_list, &n, &argv)`: the names, or `Err` after the message.
/// `fgets` reads at most 1023 bytes at a time, so a longer line is several names, as in C.
/// A name that is not valid UTF-8 is refused (ledger D18).
/// `Err` carries the `errno` C leaves behind (the failed `fopen` or `stat`; `None` = 0).
pub(crate) fn read_file_list(
    file_list: &str,
    err: &mut dyn Write,
) -> Result<Vec<String>, Option<Errno>> {
    let data = match std::fs::read(file_list) {
        Ok(d) => d,
        Err(e) => {
            let en = Errno::from_io(&e);
            let _ = writeln!(err, "{file_list}: {}", en.strerror());
            return Err(Some(en));
        }
    };
    let mut files = Vec::new();
    let mut i = 0usize;
    while i < data.len() {
        // fgets(buf, 1024, fh): up to and including a newline, at most 1023 bytes
        let mut end = i;
        while end < data.len() && end - i < 1023 {
            end += 1;
            if data[end - 1] == b'\n' {
                break;
            }
        }
        let chunk = &data[i..end];
        i = end;
        // strlen: up to the first NUL
        let mut len = chunk.iter().position(|&c| c == 0).unwrap_or(chunk.len());
        // allow empty lines and trailing spaces
        while len > 0 && matches!(chunk[len - 1], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
            len -= 1;
        }
        if len == 0 {
            continue;
        }
        let name = &chunk[..len];
        let Ok(s) = std::str::from_utf8(name) else {
            let _ = writeln!(
                err,
                "The file list \"{file_list}\" names a file that is not valid UTF-8, which is not supported in OpaqsRustySamtools"
            );
            return Err(None);
        };
        // check sanity of the file list
        let st = if is_url(name) {
            Ok(())
        } else {
            std::fs::metadata(s).map(|_| ())
        };
        if let Err(e) = st {
            // no such file, check if it is safe to print its name
            if name.iter().all(|&c| (0x20..0x7f).contains(&c)) {
                let _ = writeln!(
                    err,
                    "The file list \"{file_list}\" appears broken, could not locate: {s}"
                );
            } else {
                let _ = writeln!(
                    err,
                    "Does the file \"{file_list}\" really contain a list of files and do all exist?"
                );
            }
            return Err(Some(Errno::from_io(&e)));
        }
        files.push(s.to_string());
    }
    if files.is_empty() {
        let _ = writeln!(err, "No files read from {file_list}");
        return Err(None);
    }
    Ok(files)
}

fn kputw(x: i32, s: &mut Vec<u8>) {
    kputll(i64::from(x), s);
}

fn kputll(x: i64, s: &mut Vec<u8>) {
    opaqs_hts::kstring::kputll(x, s);
}

/// `seq_nt16_str` lower case for the reverse strand, `.`/`,` for a match.
const SEQ_NT_STR_LC: &[u8; 16] = b",acmgrsvtwyhkdbn";
const SEQ_NT_STR_UC: &[u8; 16] = b".ACMGRSVTWYHKDBN";

/// A base quality as the quality column shows it.
fn qual_char(c: i32) -> u8 {
    if c + 33 < 126 { (c + 33) as u8 } else { 126 }
}

/// The entries at the start of `ents` that lie inside a match, away from both ends of their
/// read: how many there are, and how many of them reach `min_bq` and got their letter (what
/// `pileup_seq` writes for them) and their quality. `ref_code`: the code of the reference
/// base, which prints as `.` or `,`.
fn plain_bases(
    plp: &Plp<Aux>,
    ents: &[Pileup1],
    ref_code: Option<u8>,
    min_bq: i32,
    seq: &mut Vec<u8>,
    quals: &mut Vec<u8>,
) -> (usize, i32) {
    let mut shown = 0;
    // a code prints as itself, but the one of the reference as code 0
    let same = ref_code.map_or(16, usize::from);
    for (i, e) in ents.iter().enumerate() {
        if e.indel != 0 || e.is_del || e.is_head || e.is_tail {
            return (i, shown);
        }
        let (q, code, rev) = plp.base(e);
        let c = i32::from(q);
        if c < min_bq {
            continue;
        }
        let code = usize::from(code & 15);
        let code = if code == same { 0 } else { code };
        let letters = if rev { SEQ_NT_STR_LC } else { SEQ_NT_STR_UC };
        seq.push(letters[code]);
        quals.push(qual_char(c));
        shown += 1;
    }
    (ents.len(), shown)
}

/// What `pileup_seq` asks its caller to report.
enum SeqErr {
    /// a formatting error or a failed base-modification parse (C returns -1 silently)
    Fail,
    /// `print_error("mpileup", "bam_plp_insertion() failed")`
    Insertion,
}

/// `pileup_seq(ks_seq, p, pos, ref_len, ref, ks_mod, rev_del, no_ins, no_ins_mods, no_del,
/// no_ends, flag)`.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn pileup_seq(
    ks: &mut Vec<u8>,
    p: &Pileup1,
    b: &Bam1,
    cd: &mut Cd,
    pos: i64,
    ref_len: i64,
    reff: Option<&[u8]>,
    ks_mod: &mut Vec<u8>,
    mods: &mut [BaseMod],
    conf: &Conf,
    log: &mut Log<'_>,
) -> Result<(), SeqErr> {
    let no_ins = conf.no_ins;
    let no_ins_mods = conf.no_ins_mods || no_ins != 0;
    let flag = conf.flag;
    let rev = b.core.flag & BAM_FREVERSE != 0;
    // cache modification data on first occurrence of this sequence
    if flag & MPLP_PRINT_MODS != 0 && cd.m.is_none() {
        let mut m = Box::<ModState>::default();
        let r = bam_parse_basemod(b, &mut m, log);
        cd.m = Some(m);
        if r < 0 {
            return Err(SeqErr::Fail);
        }
    }
    let mut m = if flag & MPLP_PRINT_MODS != 0 {
        cd.m.as_deref_mut()
    } else {
        None
    };
    if !conf.no_ends && p.is_head {
        ks.push(b'^');
        ks.push(if b.core.qual > 93 {
            126
        } else {
            b.core.qual + 33
        });
    }
    if p.is_del {
        ks.push(if p.is_refskip {
            if rev { b'<' } else { b'>' }
        } else if rev && conf.rev_del {
            b'#'
        } else {
            b'*'
        });
    } else {
        let seq_off = b.seq_offset();
        let mut c = if p.qpos < b.core.l_qseq {
            let i = p.qpos as usize;
            (b.data[seq_off + (i >> 1)] >> ((!i & 1) << 2)) & 0xf
        } else {
            15 // N
        };
        if let Some(r) = reff {
            let rb = if pos < ref_len {
                seq_nt16_table(r.get(pos as usize).copied().unwrap_or(0))
            } else {
                15
            };
            if c == rb {
                c = 0; // "=", which becomes . or ,
            }
        }
        ks.push(if rev {
            SEQ_NT_STR_LC[usize::from(c)]
        } else {
            SEQ_NT_STR_UC[usize::from(c)]
        });
        if let Some(ms) = m.as_deref_mut() {
            let nm = bam_mods_at_qpos_log(b, p.qpos, ms, mods, log);
            if nm > 0 {
                ks.push(b'[');
                for md in mods.iter().take(nm as usize) {
                    put_mod(md, ks);
                }
                ks.push(b']');
            }
        }
    }
    let mut del_len = -p.indel;
    if p.indel > 0 {
        let mm = if no_ins_mods { None } else { m };
        let len = plp_insertion_mod(p, b, mm, ks_mod, Some(&mut del_len));
        if len < 0 {
            return Err(SeqErr::Insertion);
        }
        if no_ins < 2 {
            ks.push(b'+');
            opaqs_hts::kstring::kputuw(len as u32, ks);
        }
        if no_ins == 0 {
            let mut in_mod = false;
            if rev {
                let pad = if conf.rev_del { b'#' } else { b'*' };
                for &ch in ks_mod.iter() {
                    if ch == b'[' {
                        in_mod = true;
                    } else if ch == b']' {
                        in_mod = false;
                    }
                    ks.push(if ch == b'*' {
                        pad
                    } else if in_mod {
                        ch
                    } else {
                        ch.to_ascii_lowercase()
                    });
                }
            } else {
                for &ch in ks_mod.iter() {
                    if ch == b'[' {
                        in_mod = true;
                    }
                    if ch == b']' {
                        in_mod = false;
                    }
                    ks.push(if in_mod { ch } else { ch.to_ascii_uppercase() });
                }
            }
        }
    }
    if del_len > 0 {
        if conf.no_del < 2 {
            kputw(-del_len, ks);
        }
        if conf.no_del == 0 {
            for j in 1..=del_len {
                // (int)pos+j < ref_len
                let c = match reff {
                    Some(r) if i64::from((pos as i32).wrapping_add(j)) < ref_len => {
                        r.get((pos + i64::from(j)) as usize).copied().unwrap_or(0)
                    }
                    _ => b'N',
                };
                ks.push(if rev {
                    c.to_ascii_lowercase()
                } else {
                    c.to_ascii_uppercase()
                });
            }
        }
    }
    if !conf.no_ends && p.is_tail {
        ks.push(b'$');
    }
    Ok(())
}

/// The columns `flag_value` walks from `MPLP_PRINT_MAPQ_CHAR` to `MPLP_PRINT_LAST`.
fn extra_columns(flag: i32) -> impl Iterator<Item = i32> {
    let mut v = Vec::new();
    let mut f = MPLP_PRINT_MAPQ_CHAR;
    while f < MPLP_PRINT_LAST {
        if f != MPLP_PRINT_MODS && flag & f != 0 {
            v.push(f);
        }
        f <<= 1;
    }
    v.into_iter()
}

/// `print_empty_pileup`.
fn print_empty_pileup(
    out: &mut Vec<u8>,
    conf: &Conf,
    tname: &[u8],
    pos: i64,
    n: usize,
    reff: Option<&(Rc<Vec<u8>>, i64)>,
) {
    out.extend_from_slice(tname);
    out.push(b'\t');
    kputll(pos + 1, out);
    out.push(b'\t');
    out.push(ref_base(reff, pos));
    for _ in 0..n {
        out.extend_from_slice(b"\t0\t*\t*");
        for _ in extra_columns(conf.flag) {
            out.extend_from_slice(b"\t*");
        }
        if let Some(a) = &conf.auxlist {
            for _ in 0..a.len() {
                out.extend_from_slice(b"\t*");
            }
        }
    }
    out.push(b'\n');
}

/// `(ref && pos < ref_len) ? ref[pos] : 'N'`.
fn ref_base(reff: Option<&(Rc<Vec<u8>>, i64)>, pos: i64) -> u8 {
    match reff {
        Some((r, l)) if pos < *l => r.get(pos as usize).copied().unwrap_or(0),
        _ => b'N',
    }
}

/// The output stream (`pileup_fp`).
enum Out<'o> {
    Std(&'o mut dyn Write),
    File(crate::util::TextFile, String),
}

impl Out<'_> {
    /// `fwrite(buf.s, 1, buf.l, pileup_fp) == buf.l`.
    fn put(&mut self, b: &[u8]) -> bool {
        match self {
            Out::Std(w) => w.write_all(b).is_ok(),
            Out::File(w, _) => w.write_all(b).is_ok(),
        }
    }
}

/// `mpileup(conf, nfn, fn, fn_idx)`: the exit status.
#[allow(clippy::too_many_arguments)]
fn mpileup(
    conf: Conf,
    fai: Option<Faidx<'static>>,
    ga: &GlobalArgs,
    fnames: &[String],
    fn_idx: Option<&[String]>,
    mut stdin: StdinSource<'_>,
    stdout: &mut dyn Write,
    log: &mut Log<'_>,
) -> i32 {
    let nfn = fnames.len();
    if nfn == 0 {
        let _ = log.err().write_all(b"[mpileup] no input file/data given\n");
        return 1;
    }
    let mut sm = Samples::default();
    // ledger D17: "." is the whole file, as in `view`. C reads every record, takes the
    // iterator's empty 0 to 0 for the region asked for and writes nothing, exit status 0
    let whole_file = conf.reg.as_deref() == Some(".");
    let (mut beg0, mut end0, mut tid0) = (0i64, HTS_POS_MAX, 0i32);
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let mut dups: Vec<std::fs::File> = Vec::new();
    let n_dash = fnames.iter().filter(|f| *f == "-").count();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(stdin.reborrow());
    let mut auxs: Vec<Aux<'_>> = Vec::with_capacity(nfn);
    let mut h0: Option<SamHdr> = None;
    let mut shared: Option<opaqs_hts::cram::refs::SharedRefs> = None;
    for (i, fname) in fnames.iter().enumerate() {
        let src = if fname == "-" {
            match stdin_first.take() {
                Some(s) => s,
                None => dup_iter
                    .next()
                    .map_or(StdinSource::Closed, StdinSource::File),
            }
        } else {
            StdinSource::Closed
        };
        let mut fp = match sam_open_in(fname, ga, src, log) {
            Ok(f) => f,
            Err(e) => {
                let _ = writeln!(
                    log.err(),
                    "[mpileup] failed to open {fname}: {}",
                    e.strerror()
                );
                return 1;
            }
        };
        // bam_plcmd.c:573-592: the first CRAM input loads the reference given; every input
        // after it uses that table (CRAM_OPT_SHARED_REF, whole sequences) without a
        // reference file of its own
        // Ledger D17: C turns the computing of NM and MD off even when an input filter may ask
        // for them or `--output-extra` prints them: the filter drops the reads of a CRAM, the
        // column holds `*`, exit status 0
        let wants_md = fp.filter.is_some()
            || conf
                .auxlist
                .iter()
                .flatten()
                .any(|t| t == b"NM" || t == b"MD");
        if !wants_md {
            let _ = fp.set_cram_opt("decode_md", 0, b"0", log);
        }
        if let Some(f) = &conf.fai_fname {
            if let Some(r) = &shared {
                fp.cram_share_refs(r);
            } else {
                if super::set_fai_filename(&mut fp, f, log).is_err() {
                    let e = opaqs_hts::faidx::strerror(fp.errno());
                    let _ = writeln!(log.err(), "[mpileup] failed to process {f}: {e}");
                    return 1;
                }
                shared = fp.cram_refs();
            }
        }
        let Ok(mut h_tmp) = fp.hdr_read(log) else {
            let _ = writeln!(log.err(), "[mpileup] fail to read the header of {fname}");
            return 1;
        };
        let txt = if conf.flag & MPLP_IGNORE_RG != 0 {
            None
        } else {
            h_tmp.str().map(<[u8]>::to_vec)
        };
        sm.add(fname.as_bytes(), txt.as_deref());
        let mut iter = None;
        if let Some(reg) = &conf.reg {
            let fnidx = fn_idx.map(|x| x[i].as_str());
            let (idx, _) = opaqs_hts::index::sam_index_load_fp(&mut fp, fname, fnidx, false, log);
            let Some(idx) = idx else {
                let _ = writeln!(log.err(), "[mpileup] fail to load index for {fname}");
                return 1;
            };
            if whole_file {
                opaqs_hts::index::hts_idx_destroy(&mut fp, idx);
            } else {
                let Some(it) = sam_itr_querys_fp(&idx, &mut fp, &mut h_tmp, reg.as_bytes(), log)
                else {
                    let _ = writeln!(
                        log.err(),
                        "[E::mpileup] fail to parse region '{reg}' with {fname}"
                    );
                    return 1;
                };
                opaqs_hts::index::hts_idx_destroy(&mut fp, idx);
                if i == 0 {
                    beg0 = it.beg;
                    end0 = it.end;
                    tid0 = it.tid;
                }
                iter = Some(it);
            }
        }
        let own_h = if i == 0 {
            h0 = Some(h_tmp);
            None
        } else {
            Some(h_tmp)
        };
        auxs.push(Aux {
            fp,
            iter,
            own_h,
            curr_tid: 0,
            failed_tid: 0,
        });
    }
    let _ = writeln!(log.err(), "[mpileup] {} samples in {nfn} input files", sm.n);
    // ledger D17 (f): an -o that names an input would be emptied while it is read
    if let Some(name) = &conf.output_fname {
        let ins = fnames.iter().chain(fn_idx.into_iter().flatten());
        let ins = ins.chain(&conf.fai_fname).map(String::as_str);
        if let Some(i) = crate::util::output_is_an_input(name, ins) {
            let mut m = b"samtools mpileup: ".to_vec();
            m.extend_from_slice(&crate::util::output_is_an_input_message(name, i));
            m.push(b'\n');
            let _ = log.err().write_all(&m);
            return 1;
        }
    }
    let mut out = match &conf.output_fname {
        Some(name) => match opaqs_hts::hfile::create_file(std::path::Path::new(name)) {
            Ok(f) => Out::File(crate::util::TextFile::new(f), name.clone()),
            Err(e) => {
                let _ = writeln!(
                    log.err(),
                    "[mpileup] failed to write to {name}: {}",
                    e.strerror()
                );
                return 1;
            }
        },
        None => Out::Std(stdout),
    };
    let max_depth = if conf.max_depth == 0 {
        let _ = writeln!(
            log.err(),
            "[mpileup] Max depth set to maximum value ({})",
            i32::MAX
        );
        i32::MAX
    } else {
        if conf.max_depth.wrapping_mul(nfn as i32) > 1 << 20 {
            let _ = log
                .err()
                .write_all(b"[mpileup] Combined max depth is above 1M. Potential memory hog!\n");
        }
        conf.max_depth
    };
    let flag = conf.flag;
    let all = conf.all;
    let has_reg = conf.reg.is_some() && !whole_file;
    let mut sh = Shared {
        conf,
        fai,
        mp: MpRef {
            seq: [None, None, None],
            id: [-1; 3],
            len: [0; 3],
        },
        h0: h0.unwrap_or_default(),
    };
    let mut iter = Mplp::new(auxs);
    if flag & MPLP_SMART_OVERLAPS != 0 {
        iter.init_overlaps();
    }
    iter.set_maxcnt(max_depth);

    let mut ret;
    let mut last_tid: i32 = -1;
    let mut last_pos: i64 = -1;
    let mut one_seq = false;
    let mut buf: Vec<u8> = Vec::new();
    let mut ks_seq: Vec<u8> = Vec::new();
    let mut ks_mod: Vec<u8> = Vec::new();
    let mut mods = [BaseMod::default(); 256];
    let mut ks_qual: Vec<u8> = Vec::new();
    let mut reff: Option<(Rc<Vec<u8>>, i64)>;
    // mplp_get_ref(data[0], tid, &ref, &ref_len): ref_len keeps its value when it fails
    macro_rules! get_ref0 {
        ($tid:expr) => {{
            let a0 = &mut iter.file_mut(0).src;
            match mplp_get_ref(a0.curr_tid, &mut a0.failed_tid, &mut sh, $tid, log) {
                Ok(r) => r,
                Err(()) => return 1,
            }
        }};
    }
    let tname = |h: &SamHdr, t: i32| h.tid2name(t).map(<[u8]>::to_vec);
    let fail_code;
    'main: {
        loop {
            let (r, tid, pos) = iter.auto(&mut sh, log);
            ret = r;
            if ret <= 0 {
                break;
            }
            iter.file_mut(0).src.curr_tid = tid;
            one_seq = true; // at least 1 output
            if has_reg && (pos < beg0 || pos >= end0) {
                continue; // out of the region requested
            }
            if pos >= sh.h0.tid2len(tid) {
                continue; // position out of bounds
            }
            if all != 0 {
                // deal with missing portions of previous tids
                while tid > last_tid {
                    if last_tid >= 0 && !has_reg {
                        loop {
                            last_pos += 1;
                            if last_pos >= sh.h0.tid2len(last_tid) {
                                break;
                            }
                            let Some(nm) = tname(&sh.h0, last_tid) else {
                                d4_no_name(log, last_tid);
                                return 1;
                            };
                            if let Some(bd) = &sh.conf.bed
                                && !bed_overlap(bd, &nm, last_pos, last_pos + 1)
                            {
                                continue;
                            }
                            // do not assume last_tid is still cached
                            reff = get_ref0!(last_tid);
                            print_empty_pileup(
                                &mut buf,
                                &sh.conf,
                                &nm,
                                last_pos,
                                nfn,
                                reff.as_ref(),
                            );
                            if !out.put(&buf) {
                                let _ = log.err().write_all(b"Failed to write pileup data.\n");
                                fail_code = ret;
                                break 'main;
                            }
                            buf.clear();
                        }
                    }
                    last_tid += 1;
                    last_pos = -1;
                    if all < 2 {
                        break;
                    }
                }
            }
            if last_tid != tid {
                let _ = get_ref0!(tid);
                last_tid = tid;
            }
            if all != 0 {
                // deal with missing portion of current tid
                reff = get_ref0!(tid);
                let rname = tname(&sh.h0, tid);
                loop {
                    last_pos += 1;
                    if last_pos >= pos {
                        break;
                    }
                    if has_reg && last_pos < beg0 {
                        continue; // out of range; skip
                    }
                    let Some(nm) = rname.as_deref() else {
                        d4_no_name(log, tid);
                        return 1;
                    };
                    if let Some(bd) = &sh.conf.bed
                        && !bed_overlap(bd, nm, last_pos, last_pos + 1)
                    {
                        continue;
                    }
                    print_empty_pileup(&mut buf, &sh.conf, nm, last_pos, nfn, reff.as_ref());
                    if !out.put(&buf) {
                        let _ = log.err().write_all(b"Failed to write pileup data.\n");
                        fail_code = ret;
                        break 'main;
                    }
                    buf.clear();
                }
                last_pos = pos;
            }
            if let Some(bd) = &sh.conf.bed
                && tid >= 0
            {
                let Some(nm) = tname(&sh.h0, tid) else {
                    d4_no_name(log, tid);
                    return 1;
                };
                if !bed_overlap(bd, &nm, pos, pos + 1) {
                    continue;
                }
            }
            reff = get_ref0!(tid);
            if pos < 0 && reff.is_some() {
                // bam_plcmd.c:743 and pileup_seq read ref[pos] with pos -1, the byte in front of
                // the reference (a read mapped at position -1, only a BAM holds one): ledger D4
                log.error(
                    "mpileup",
                    format!(
                        "a read is mapped before the first base of reference id {tid} \
                         (samtools 1.25 reads the byte in front of the reference sequence \
                         here); refused"
                    ),
                );
                fail_code = 1;
                break 'main;
            }
            let mut err = false;
            // kputs(NULL) fails: "Failed to format pileup data" below
            match sh.h0.tid2name(tid) {
                Some(n) => buf.extend_from_slice(n),
                None => err = true,
            }
            buf.push(b'\t');
            kputll(pos + 1, &mut buf);
            buf.push(b'\t');
            buf.push(ref_base(reff.as_ref(), pos));
            let (rseq, ref_len) = match &reff {
                Some((r, l)) => (Some(Rc::clone(r)), *l),
                None => (None, 0),
            };
            let plain = sh.conf.flag & MPLP_PRINT_MODS == 0;
            // the base that prints as "." or "," (as pileup_seq looks it up); none without a
            // reference
            let ref_code = rseq.as_deref().map(|r| {
                if pos < ref_len {
                    seq_nt16_table(r.get(pos as usize).copied().unwrap_or(0))
                } else {
                    15
                }
            });
            for i in 0..nfn {
                ks_seq.clear();
                ks_qual.clear();
                ks_mod.clear();
                let n_plp = iter.plp(i).len();
                let mut cnt: i32 = 0;
                let min_bq = sh.conf.min_base_q;
                let mut at = 0;
                while at < n_plp {
                    if plain {
                        // the bases inside a match, which are one letter and one quality
                        let (n, shown) = plain_bases(
                            iter.file(i),
                            &iter.plp(i)[at..],
                            ref_code,
                            min_bq,
                            &mut ks_seq,
                            &mut ks_qual,
                        );
                        at += n;
                        cnt += shown;
                        if at == n_plp {
                            break;
                        }
                    }
                    let e = &iter.plp(i)[at].clone();
                    at += 1;
                    let plp = iter.file_mut(i);
                    let (b, cd) = plp.rec_cd_mut(e.node);
                    let c = if e.qpos < b.core.l_qseq {
                        i32::from(b.data[b.qual_offset() + e.qpos as usize])
                    } else {
                        0
                    };
                    if c >= min_bq {
                        // build up seq
                        match pileup_seq(
                            &mut ks_seq,
                            e,
                            b,
                            cd,
                            pos,
                            ref_len,
                            rseq.as_deref().map(Vec::as_slice),
                            &mut ks_mod,
                            &mut mods,
                            &sh.conf,
                            log,
                        ) {
                            Ok(()) => {}
                            Err(SeqErr::Fail) => err = true,
                            Err(SeqErr::Insertion) => {
                                if let Out::Std(w) = &mut out {
                                    print_error(
                                        &mut **w,
                                        log.err(),
                                        "mpileup",
                                        b"bam_plp_insertion() failed",
                                    );
                                } else {
                                    print_error(
                                        &mut std::io::sink(),
                                        log.err(),
                                        "mpileup",
                                        b"bam_plp_insertion() failed",
                                    );
                                }
                                err = true;
                            }
                        }
                        // build up qual
                        ks_qual.push(qual_char(c));
                        cnt += 1;
                    }
                }
                if err {
                    fail_code = 1;
                    break 'main;
                }
                buf.push(b'\t');
                kputw(cnt, &mut buf);
                buf.push(b'\t');
                if n_plp == 0 {
                    buf.extend_from_slice(b"*\t*");
                    for _ in extra_columns(sh.conf.flag) {
                        buf.extend_from_slice(b"\t*");
                    }
                    if let Some(a) = &sh.conf.auxlist {
                        for _ in 0..a.len() {
                            buf.extend_from_slice(b"\t*");
                        }
                    }
                } else {
                    if ks_seq.is_empty() {
                        buf.push(b'*');
                    } else {
                        buf.extend_from_slice(&ks_seq);
                    }
                    buf.push(b'\t');
                    if ks_qual.is_empty() {
                        buf.push(b'*');
                    } else {
                        buf.extend_from_slice(&ks_qual);
                    }
                    // print selected columns
                    let more = extra_columns(sh.conf.flag).next().is_some()
                        || sh.conf.auxlist.as_ref().is_some_and(|a| !a.is_empty());
                    let ents: Vec<Pileup1> = if more {
                        iter.plp(i).to_vec()
                    } else {
                        Vec::new()
                    };
                    for fv in extra_columns(sh.conf.flag) {
                        let mut n = 0;
                        buf.push(b'\t');
                        for e in &ents {
                            let plp = iter.file_mut(i);
                            let (b, cd) = plp.rec_cd_mut(e.node);
                            let c = if e.qpos < b.core.l_qseq {
                                i32::from(b.data[b.qual_offset() + e.qpos as usize])
                            } else {
                                0
                            };
                            if c < min_bq {
                                continue;
                            }
                            if n > 0 && fv != MPLP_PRINT_MAPQ_CHAR {
                                buf.push(b',');
                            }
                            n += 1;
                            match fv {
                                MPLP_PRINT_MAPQ_CHAR => {
                                    let c = i32::from(b.core.qual) + 33;
                                    buf.push(if c > 126 { 126 } else { c as u8 });
                                }
                                MPLP_PRINT_QPOS => kputw(e.qpos.wrapping_add(1), &mut buf),
                                MPLP_PRINT_QPOS5 => {
                                    let pos5 = if b.core.flag & BAM_FREVERSE != 0 {
                                        b.core.l_qseq - e.qpos + i32::from(e.is_del)
                                    } else {
                                        e.qpos + 1
                                    };
                                    kputw(pos5, &mut buf);
                                }
                                MPLP_PRINT_QNAME => buf.extend_from_slice(b.qname()),
                                MPLP_PRINT_FLAG => kputw(i32::from(b.core.flag), &mut buf),
                                MPLP_PRINT_RNAME => {
                                    if b.core.tid >= 0 {
                                        match sh.h0.tid2name(b.core.tid) {
                                            Some(nm) => buf.extend_from_slice(nm),
                                            None => err = true,
                                        }
                                    } else {
                                        buf.push(b'*');
                                    }
                                }
                                MPLP_PRINT_POS => kputll(b.core.pos + 1, &mut buf),
                                MPLP_PRINT_MAPQ => kputw(i32::from(b.core.qual), &mut buf),
                                MPLP_PRINT_RNEXT => {
                                    if b.core.mtid >= 0 {
                                        match sh.h0.tid2name(b.core.mtid) {
                                            Some(nm) => buf.extend_from_slice(nm),
                                            None => err = true,
                                        }
                                    } else {
                                        buf.push(b'*');
                                    }
                                }
                                MPLP_PRINT_PNEXT => kputll(b.core.mpos + 1, &mut buf),
                                MPLP_PRINT_RLEN => kputw(b.core.l_qseq, &mut buf),
                                MPLP_PRINT_ENDPOS => {
                                    if cd.endpos == 0 {
                                        cd.endpos = b.endpos();
                                    }
                                    kputw(cd.endpos as i32, &mut buf);
                                }
                                _ => {}
                            }
                        }
                        if n == 0 {
                            buf.push(b'*');
                        }
                    }
                    // print selected tags
                    if let Some(tags) = sh.conf.auxlist.as_ref().filter(|a| !a.is_empty()) {
                        for tag in tags {
                            let t: [u8; 2] = [tag[0], tag[1]];
                            let mut n = 0;
                            buf.push(b'\t');
                            for e in &ents {
                                let b = iter.file(i).rec(e.node);
                                let c = if e.qpos < b.core.l_qseq {
                                    i32::from(b.data[b.qual_offset() + e.qpos as usize])
                                } else {
                                    0
                                };
                                if c < min_bq {
                                    continue;
                                }
                                if n > 0 {
                                    buf.push(sh.conf.sep);
                                }
                                n += 1;
                                let Ok(Some(tu)) = b.aux_get(&t, log) else {
                                    buf.push(sh.conf.empty);
                                    continue;
                                };
                                let d = &b.data;
                                let mut supported = false;
                                match d[tu] {
                                    b'Z' | b'H' => {
                                        buf.extend_from_slice(bam_aux2z(d, tu).unwrap_or(b""));
                                        supported = true;
                                    }
                                    b'I' | b'i' | b'C' | b'c' | b'S' | b's' => {
                                        kputll(bam_aux2i(d, tu), &mut buf);
                                        supported = true;
                                    }
                                    b'd' | b'f' => {
                                        kputd(bam_aux2f(d, tu), &mut buf);
                                        supported = true;
                                    }
                                    b'A' => {
                                        buf.push(bam_aux2a(d, tu));
                                        supported = true;
                                    }
                                    _ => {}
                                }
                                if !supported {
                                    buf.push(b'*');
                                }
                            }
                            if n == 0 {
                                buf.push(b'*');
                            }
                        }
                    }
                }
            }
            buf.push(b'\n');
            if err {
                let _ = writeln!(
                    log.err(),
                    "Failed to format pileup data, tid {tid}, pos {pos}."
                );
                fail_code = ret;
                break 'main;
            }
            if !out.put(&buf) {
                let _ = log.err().write_all(b"Failed to write pileup data.\n");
                fail_code = ret;
                break 'main;
            }
            buf.clear();
        }
        if ret < 0 {
            if let Out::Std(w) = &mut out {
                print_error(
                    &mut **w,
                    log.err(),
                    "mpileup",
                    b"error reading from input file",
                );
            } else {
                print_error(
                    &mut std::io::sink(),
                    log.err(),
                    "mpileup",
                    b"error reading from input file",
                );
            }
            fail_code = 1;
            break 'main;
        }
        if all != 0 {
            // handle terminating region
            if last_tid < 0 && has_reg && all > 1 {
                last_tid = tid0;
                last_pos = beg0 - 1;
                let _ = get_ref0!(tid0);
            } else if last_tid < 0 && !one_seq && all > 1 {
                last_tid = 0; // --aa on a blank file
            }
            while last_tid >= 0 && (last_tid as usize) < sh.h0.nref() {
                reff = get_ref0!(last_tid);
                let rname = tname(&sh.h0, last_tid);
                loop {
                    last_pos += 1;
                    if last_pos >= sh.h0.tid2len(last_tid) {
                        break;
                    }
                    if last_pos >= end0 {
                        break;
                    }
                    let Some(nm) = rname.as_deref() else {
                        d4_no_name(log, last_tid);
                        return 1;
                    };
                    if let Some(bd) = &sh.conf.bed
                        && !bed_overlap(bd, nm, last_pos, last_pos + 1)
                    {
                        continue;
                    }
                    print_empty_pileup(&mut buf, &sh.conf, nm, last_pos, nfn, reff.as_ref());
                    if !out.put(&buf) {
                        let _ = log.err().write_all(b"Failed to write pileup data.\n");
                        fail_code = ret;
                        break 'main;
                    }
                    buf.clear();
                }
                last_tid += 1;
                last_pos = -1;
                if all < 2 || has_reg {
                    break;
                }
            }
        }
        fail_code = ret;
    }
    // fclose(pileup_fp): C ignores its result; a lost write must not end in exit 0
    if let Out::File(mut w, name) = out
        && let Err(e) = w.flush()
    {
        let _ = writeln!(
            log.err(),
            "[mpileup] failed to write to {name}: {}",
            Errno::from_io(&e).strerror()
        );
        return 1;
    }
    fail_code
}

/// `build_auxlist(conf, optstring)`.
fn build_auxlist(conf: &mut Conf, optstring: &str, err: &mut dyn Write) {
    const COLS: [(&str, bool); 13] = [
        ("QNAME", true),
        ("FLAG", true),
        ("RNAME", true),
        ("POS", true),
        ("MAPQ", true),
        ("CIGAR", false),
        ("RNEXT", true),
        ("PNEXT", true),
        ("TLEN", false),
        ("SEQ", false),
        ("QUAL", false),
        ("RLEN", true),
        ("ENDPOS", true),
    ];
    let mut list = Vec::new();
    for tag in optstring.split(',').filter(|t| !t.is_empty()) {
        let mut f = MPLP_PRINT_QNAME;
        let mut found = None;
        for (name, supported) in COLS {
            if supported && name == tag {
                found = Some(f);
            }
            f <<= 1;
        }
        if let Some(f) = found {
            conf.flag |= f;
        } else if tag.len() != 2 {
            let _ = writeln!(
                err,
                "[build_auxlist] tag '{tag}' has more than two characters or not supported"
            );
        } else {
            list.push(tag.as_bytes().to_vec());
        }
    }
    conf.auxlist = Some(list);
}

fn print_usage(fp: &mut dyn Write, c: &Conf) {
    let mut s = String::new();
    s.push_str(&format!(
        "\n\
Usage: samtools mpileup [options] in1.bam [in2.bam [...]]\n\
\n\
Input options:\n\
\x20 -6, --illumina1.3+      quality is in the Illumina-1.3+ encoding\n\
\x20 -A, --count-orphans     do not discard anomalous read pairs\n\
\x20 -b, --bam-list FILE     list of input BAM filenames, one per line\n\
\x20 -B, --no-BAQ            disable BAQ (per-Base Alignment Quality)\n\
\x20 -C, --adjust-MQ INT     adjust mapping quality; recommended:50, disable:0 [0]\n\
\x20 -d, --max-depth INT     max per-file depth; avoids excessive memory usage [{}]\n",
        c.max_depth
    ));
    s.push_str(&format!(
        "\x20 -E, --redo-BAQ          recalculate BAQ on the fly, ignore existing BQs\n\
\x20 -f, --fasta-ref FILE    faidx indexed reference sequence file\n\
\x20 -G, --exclude-RG FILE   exclude read groups listed in FILE\n\
\x20 -l, --positions FILE    skip unlisted positions (chr pos) or regions (BED)\n\
\x20 -q, --min-MQ INT        skip alignments with mapQ smaller than INT [{}]\n",
        c.min_mq
    ));
    s.push_str(&format!(
        "\x20 -Q, --min-BQ INT        skip bases with baseQ/BAQ smaller than INT [{}]\n",
        c.min_base_q
    ));
    s.push_str(&format!(
        "\x20 -r, --region REG        region in which pileup is generated\n\
\x20 -R, --ignore-RG         ignore RG tags (one BAM = one sample)\n\
\x20 --rf, --incl-flags STR|INT\n\
\x20                         required flags: only include reads with any of\n\
\x20                         the mask bits set [{}]\n",
        flag2str(c.rflag_require)
    ));
    s.push_str(&format!(
        "\x20 --ff, --excl-flags STR|INT\n\
\x20                         filter flags: skip reads with any of the mask bits set\n\
\x20                                           [{}]\n",
        flag2str(c.rflag_filter)
    ));
    s.push_str(
        "\x20 -x, --ignore-overlaps-removal, --disable-overlap-removal\n\
\x20                         disable read-pair overlap detection and removal\n\
\x20 -X, --customized-index  use customized index files\n\
\n\
Output options:\n\
\x20 -o, --output FILE        write output to FILE [standard output]\n\
\x20 -O, --output-BP          output base positions on reads, current orientation\n\
\x20     --output-BP-5        output base positions on reads, 5' to 3' orientation\n\
\x20 -M, --output-mods        output base modifications\n\
\x20 -s, --output-MQ          output mapping quality\n\
\x20     --output-QNAME       output read names\n\
\x20     --output-extra STR   output extra read fields and read tag values\n\
\x20     --output-sep CHAR    set the separator character for tag lists [,]\n\
\x20     --output-empty CHAR  set the no value character for tag lists [*]\n\
\x20     --no-output-ins      skip insertion sequence after +NUM\n\
\x20                          Use twice for complete insertion removal\n\
\x20     --no-output-ins-mods don't display base modifications within insertions\n\
\x20     --no-output-del      skip deletion sequence after -NUM\n\
\x20                          Use twice for complete deletion removal\n\
\x20     --no-output-ends     remove ^MQUAL and $ markup in sequence column\n\
\x20     --reverse-del        use '#' character for deletions on the reverse strand\n\
\x20 -a                       output all positions (including zero depth)\n\
\x20 -a -a (or -aa)           output absolutely all positions, including unused ref. sequences\n\
\n\
Generic options:\n",
    );
    let _ = fp.write_all(s.as_bytes());
    sam_global_opt_help(fp, "-.--.--.");
    let _ = fp.write_all(
        b"\nNote that using \"samtools mpileup\" to generate BCF or VCF files has been\n\
removed.  To output these formats, please use \"bcftools mpileup\" instead.\n",
    );
}

/// `fai_load(fn)` (`FAI_CREATE`).
/// A FASTA named `-` is fd 0, as in C: the loader gets a duplicated handle of it (one OS file
/// object, so the position is shared with fd 0, as C's `hdopen(0)` is), kept for the rest
/// of the process.
pub(crate) fn fai_load(
    fname: &str,
    stdin: &mut StdinSource<'_>,
    log: &mut Log<'_>,
) -> Option<Faidx<'static>> {
    fai_load_errno(fname, stdin, log).0
}

/// [`fai_load`] and the `errno` a failure leaves (`calmd` prints it).
pub(crate) fn fai_load_errno(
    fname: &str,
    stdin: &mut StdinSource<'_>,
    log: &mut Log<'_>,
) -> (Option<Faidx<'static>>, Option<opaqs_hts::log::Errno>) {
    let mut en = None;
    let src: Option<StdinSource<'static>> = if fname == "-" {
        stdin
            .try_dup()
            .map(|f| StdinSource::File(Box::leak(Box::new(f))))
    } else {
        None
    };
    let f = fai_load3_format(
        fname,
        None,
        None,
        true,
        FaiFormat::Fasta,
        src,
        None,
        log,
        &mut en,
    );
    (f, en)
}

/// `fscanf(fp, "%1023s", buf)` over the whole file: white-space separated words, each cut
/// into pieces of at most 1023 bytes.
fn read_words(data: &[u8]) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let ws = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let mut i = 0;
    while i < data.len() {
        while i < data.len() && ws(data[i]) {
            i += 1;
        }
        if i >= data.len() {
            break;
        }
        let s = i;
        while i < data.len() && !ws(data[i]) && i - s < 1023 {
            i += 1;
        }
        // strdup(buf): up to a NUL inside the word
        let w = &data[s..i];
        out.push(w[..w.iter().position(|&c| c == 0).unwrap_or(w.len())].to_vec());
    }
    out
}

/// `bam_mpileup`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut c = Conf {
        min_base_q: 13,
        max_depth: MPLP_MAX_DEPTH,
        flag: MPLP_NO_ORPHAN | MPLP_REALN | MPLP_SMART_OVERLAPS,
        rflag_filter: i32::from(BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP),
        sep: b',',
        empty: b'*',
        ..Conf::default()
    };
    let mut fai: Option<Faidx<'static>> = None;
    let mut fai_fname: Option<String> = None;
    let mut file_list: Option<String> = None;
    let (mut use_orphan, mut has_index_file) = (false, false);
    let mut lopts = global_lopts([b'-', 0, b'-', b'-', 0, b'-']);
    let ra = HasArg::Required;
    let na = HasArg::No;
    for (n, h, v) in [
        ("rf", ra, 1),
        ("ff", ra, 2),
        ("incl-flags", ra, 1),
        ("excl-flags", ra, 2),
        ("output", ra, 3),
        ("output-QNAME", na, 5),
        ("output-qname", na, 5),
        ("illumina1.3+", na, i32::from(b'6')),
        ("count-orphans", na, i32::from(b'A')),
        ("bam-list", ra, i32::from(b'b')),
        ("no-BAQ", na, i32::from(b'B')),
        ("no-baq", na, i32::from(b'B')),
        ("adjust-MQ", ra, i32::from(b'C')),
        ("adjust-mq", ra, i32::from(b'C')),
        ("max-depth", ra, i32::from(b'd')),
        ("redo-BAQ", na, i32::from(b'E')),
        ("redo-baq", na, i32::from(b'E')),
        ("fasta-ref", ra, i32::from(b'f')),
        ("exclude-RG", ra, i32::from(b'G')),
        ("exclude-rg", ra, i32::from(b'G')),
        ("positions", ra, i32::from(b'l')),
        ("region", ra, i32::from(b'r')),
        ("ignore-RG", na, i32::from(b'R')),
        ("ignore-rg", na, i32::from(b'R')),
        ("min-MQ", ra, i32::from(b'q')),
        ("min-mq", ra, i32::from(b'q')),
        ("min-BQ", ra, i32::from(b'Q')),
        ("min-bq", ra, i32::from(b'Q')),
        ("ignore-overlaps-removal", na, i32::from(b'x')),
        ("disable-overlap-removal", na, i32::from(b'x')),
        ("output-mods", na, i32::from(b'M')),
        ("output-BP", na, i32::from(b'O')),
        ("output-bp", na, i32::from(b'O')),
        ("output-BP-5", na, 14),
        ("output-bp-5", na, 14),
        ("output-MQ", na, i32::from(b's')),
        ("output-mq", na, i32::from(b's')),
        ("customized-index", na, i32::from(b'X')),
        ("reverse-del", na, 6),
        ("output-extra", ra, 7),
        ("output-sep", ra, 8),
        ("output-empty", ra, 9),
        ("no-output-ins", na, 10),
        ("no-output-ins-mods", na, 11),
        ("no-output-del", na, 12),
        ("no-output-ends", na, 13),
    ] {
        lopts.push(LongOpt::new(n, h, v));
    }
    let mut g = Getopt::new(
        args,
        "Af:r:l:q:Q:RC:Bd:b:o:EG:6OsxXaM",
        &lopts,
        io.posixly_correct,
    );
    let atoi = |s: &Option<String>| opaqs_hts::cnum::atoi(s.as_deref().unwrap_or("").as_bytes());
    loop {
        let ch = g.next(log.err());
        if ch == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match ch {
            0x78 => c.flag &= !MPLP_SMART_OVERLAPS, // 'x'
            1 => {
                c.rflag_require = str2flag(&oas);
                if c.rflag_require < 0 {
                    let _ = writeln!(log.err(), "Could not parse --rf {oas}");
                    return 1;
                }
            }
            2 => {
                c.rflag_filter = str2flag(&oas);
                if c.rflag_filter < 0 {
                    let _ = writeln!(log.err(), "Could not parse --ff {oas}");
                    return 1;
                }
            }
            5 => c.flag |= MPLP_PRINT_QNAME,
            6 => c.rev_del = true,
            7 => build_auxlist(&mut c, &oas, log.err()),
            8 => c.sep = oas.as_bytes().first().copied().unwrap_or(0),
            9 => c.empty = oas.as_bytes().first().copied().unwrap_or(0),
            10 => c.no_ins += 1,
            11 => c.no_ins_mods = true,
            12 => c.no_del += 1,
            13 => c.no_ends = true,
            0x66 => {
                // 'f'
                fai = fai_load(&oas, &mut io.stdin, &mut log);
                if fai.is_none() {
                    return 1;
                }
                fai_fname = Some(oas);
            }
            0x64 => c.max_depth = atoi(&oa), // 'd'
            0x72 => c.reg = Some(oas),       // 'r'
            0x6c => {
                // 'l'
                let r = bed_read(&oas, Some(io.stdin.reborrow()), &mut log);
                if oas == "-" {
                    // bed_read's gzclose closed fd 0
                    io.stdin = opaqs_hts::hfile::StdinSource::Closed;
                    io.stdin_is_tty = false;
                }
                match r {
                    Ok(bd) => c.bed = Some(bd),
                    Err(BedReadError::Errno(e)) => {
                        print_error_errno(
                            io.stdout,
                            log.err(),
                            "mpileup",
                            format!("Could not read file \"{oas}\"").as_bytes(),
                            e,
                        );
                        return 1;
                    }
                }
            }
            0x42 => c.flag &= !MPLP_REALN,          // 'B'
            0x58 => has_index_file = true,          // 'X'
            0x45 => c.flag |= MPLP_REDO_BAQ,        // 'E'
            0x36 => c.flag |= MPLP_ILLUMINA13,      // '6'
            0x52 => c.flag |= MPLP_IGNORE_RG,       // 'R'
            0x73 => c.flag |= MPLP_PRINT_MAPQ_CHAR, // 's'
            0x4f => c.flag |= MPLP_PRINT_QPOS,      // 'O'
            14 => c.flag |= MPLP_PRINT_QPOS5,
            0x4d => c.flag |= MPLP_PRINT_MODS,  // 'M'
            0x43 => c.cap_q_thres = atoi(&oa),  // 'C'
            0x71 => c.min_mq = atoi(&oa),       // 'q'
            0x51 => c.min_base_q = atoi(&oa),   // 'Q'
            0x62 => file_list = Some(oas),      // 'b'
            0x6f => c.output_fname = Some(oas), // 'o'
            0x41 => use_orphan = true,          // 'A'
            0x47 => {
                // 'G'
                match std::fs::read(&oas) {
                    Ok(d) => c.rghash = Some(read_words(&d).into_iter().collect()),
                    Err(_) => {
                        c.rghash = Some(HashSet::new());
                        let _ = writeln!(log.err(), "[bam_mpileup] Fail to open file {oas}.");
                        return 1;
                    }
                }
            }
            0x61 => c.all += 1, // 'a'
            _ => {
                if ch != i32::from(b'?')
                    && parse_sam_global_opt(ch, oa.as_deref(), &lopts, &mut ga, &mut log) == 0
                {
                    continue;
                }
                print_usage(log.err(), &c);
                return 1;
            }
        }
    }
    if fai.is_none()
        && let Some(r) = ga.reference.clone()
    {
        fai = fai_load(&r, &mut io.stdin, &mut log);
        if fai.is_none() {
            return 1;
        }
        fai_fname = Some(r);
    }
    c.fai_fname = fai_fname;
    if c.flag & MPLP_REALN == 0 && c.flag & MPLP_REDO_BAQ != 0 {
        let _ = log
            .err()
            .write_all(b"Error: The -B option cannot be combined with -E\n");
        return 1;
    }
    if use_orphan {
        c.flag &= !MPLP_NO_ORPHAN;
    }
    if args.len() == 1 {
        print_usage(log.err(), &c);
        return 1;
    }
    let operands = g.operands().to_vec();
    if let Some(fl) = file_list {
        if has_index_file {
            let _ = log
                .err()
                .write_all(b"Error: The -b option cannot be combined with -X\n");
            return 1;
        }
        let Ok(fns) = read_file_list(&fl, log.err()) else {
            return 1;
        };
        return mpileup(
            c,
            fai,
            &ga,
            &fns,
            None,
            io.stdin.reborrow(),
            io.stdout,
            &mut log,
        );
    }
    if has_index_file {
        if !operands.len().is_multiple_of(2) {
            let _ = log.err().write_all(
                b"Odd number of filenames detected! Each BAM file should have an index file\n",
            );
            return 1;
        }
        let n = operands.len() / 2;
        let (f, x) = operands.split_at(n);
        return mpileup(
            c,
            fai,
            &ga,
            f,
            Some(x),
            io.stdin.reborrow(),
            io.stdout,
            &mut log,
        );
    }
    mpileup(
        c,
        fai,
        &ga,
        &operands,
        None,
        io.stdin.reborrow(),
        io.stdout,
        &mut log,
    )
}
