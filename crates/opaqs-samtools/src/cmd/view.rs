//! `samtools view` (`main_samview` and its helpers in sam_view.c).
//!
//! CRAM output is written for versions 2.0, 2.1, 3.0 and 3.1 with every option (phases 7d-1
//! and 7d-2), `--write-index` included (the `.crai` written slice by slice). CRAM input with
//! regions goes through its `.crai`. `-z/--sanitize` is [`crate::sanitize`].
use crate::Io;
use crate::bedidx::{
    ALL, BedReadError, FILTERED, RegHash, bed_hash_regions, bed_overlap, bed_read, bed_reglist,
    bed_unify,
};

use crate::sam_opts::{
    GlobalArgs, global_lopts, parse_int_value, parse_sam_global_opt, sam_global_opt_help,
};
use opaqs_hts::cram::decode::{
    SAM_AUX, SAM_CIGAR, SAM_FLAG, SAM_MAPQ, SAM_POS, SAM_QNAME, SAM_RGAUX, SAM_RNAME, SAM_RNEXT,
    SAM_SEQ,
};
use opaqs_hts::expr::{HtsFilter, bam_get_library_miss, sam_passes_filter_errno};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{HTS_IDX_DELIM, HtsFile, InBlock, file_extension};
use opaqs_hts::itr::{
    HTS_IDX_NOCOOR, HtsItr, RegList, sam_itr_next, sam_itr_querys_fp, sam_itr_regions_fp,
};
use opaqs_hts::khash::{wang_hash, x31_hash_string};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CBACK, BAM_CHARD_CLIP, BAM_FPAIRED, BAM_FUNMAP, Bam1, HTS_POS_MAX, cigar_type, skip_aux,
    str2flag, strtol,
};
use opaqs_hts::samout::{OpenOutError, OutFmt, OutKind, SamOut};
use std::cell::RefCell;
use std::collections::HashSet;
use std::io::Write;

/// The message of a refused case where samtools 1.25 dereferences a NULL output (ledger D4).
const D4_COUNT_FILE: &str = "[main_samview] -c with -o: the count file is not open yet at this error (samtools 1.25 crashes here); refused\n";
/// As [`D4_COUNT_FILE`], for `--write-index` in count mode.
const D4_COUNT_INDEX: &str = "[main_samview] -c with --write-index: there is no output to index (samtools 1.25 crashes here); refused\n";

/// `LONGOPT(c)`.
const fn longopt(c: u8) -> i32 {
    c as i32 + 128
}

/// A handle on the process's stdout that several writers share (the C program has one
/// fd 1 under its stdio `FILE` and every `hFILE` opened on `"-"`).
struct Sh<'c, 'w>(&'c RefCell<&'w mut dyn Write>);

impl Write for Sh<'_, '_> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.borrow_mut().flush()
    }
}

/// `samview_settings_t`.
#[derive(Default)]
#[allow(clippy::struct_excessive_bools)] // the C struct's flags, one for one
struct Settings {
    rghash: Option<HashSet<Vec<u8>>>,
    rnhash: Option<HashSet<Vec<u8>>>,
    tvhash: Option<HashSet<Vec<u8>>>,
    min_mapq: i32,
    rghash_discard: bool,
    rnhash_discard: bool,
    flag_on: i32,
    flag_off: i32,
    flag_anyon: i32,
    flag_alloff: i32,
    min_qlen: i32,
    remove_b: bool,
    subsam_seed: u32,
    subsam_seed_auto: bool,
    subsam_frac: f64,
    library: Option<Vec<u8>>,
    bed: Option<RegHash>,
    multi_region: bool,
    tag: Option<[u8; 2]>,
    filter: Option<HtsFilter>,
    remove_flag: i32,
    add_flag: i32,
    unmap: bool,
    remove_tag: Option<HashSet<i32>>,
    keep_tag: Option<HashSet<i32>>,
    count: i64,
    processed: i64,
    is_count: bool,
    /// `settings.count_rf`: what `-c` needs decoded from a CRAM (sam_view.c:892).
    count_rf: i32,
    fn_in: String,
    fn_idx_in: Option<String>,
    fn_out: Option<String>,
    fn_fai: Option<String>,
    fn_un_out: Option<String>,
    fn_counts: Option<String>,
    fetch_pairs: bool,
    reglist: Vec<RegList>,
    sanitize: i32,
    exclude_no_rg: bool,
    remove_ur: bool,
}

/// Which writer `vprint_error_core` flushes (`samtools_stdout`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Autoflush {
    None,
    Out,
    UnOut,
}

/// The run's state that the record loop needs.
struct Run<'o, 'l, 'w> {
    s: Settings,
    hdr: SamHdr,
    inp: HtsFile<'o>,
    out: Option<SamOut<'o>>,
    un_out: Option<SamOut<'o>>,
    autoflush: Autoflush,
    stdout: &'o RefCell<&'w mut dyn Write>,
    log: &'l mut Log<'w>,
    /// C's `errno` as far as the messages read it (`print_error_errno` after the read
    /// loop): `ENOENT` after an aux lookup found nothing, a read's own `errno`.
    errno: Option<Errno>,
    /// Bytes `fprintf(stdout, ...)` put in C stdio's buffer, flushed by `print_error` and
    /// at exit (after everything `hFILE`s wrote to fd 1 directly).
    stdio_pending: Vec<u8>,
    /// A record was refused under ledger D4 (reported): stop with exit status 1.
    refused: bool,
}

/// The pieces of the diagnostics stream `print_error` writes: flush stdout and the
/// stdout `htsFile` first.
impl Run<'_, '_, '_> {
    fn flush_for_error(&mut self) {
        let pending = std::mem::take(&mut self.stdio_pending);
        let _ = self.stdout.borrow_mut().write_all(&pending);
        let _ = self.stdout.borrow_mut().flush();
        match self.autoflush {
            Autoflush::Out => {
                if let Some(o) = &mut self.out {
                    let _ = o.flush_log(self.log);
                }
            }
            Autoflush::UnOut => {
                if let Some(o) = &mut self.un_out {
                    let _ = o.flush_log(self.log);
                }
            }
            Autoflush::None => {}
        }
    }

    fn perr(&mut self, sub: &str, msg: &[u8], errno: Option<Errno>) {
        self.flush_for_error();
        let mut m = format!("samtools {sub}: ").into_bytes();
        m.extend_from_slice(msg);
        if let Some(e) = errno {
            m.extend_from_slice(b": ");
            m.extend_from_slice(e.strerror().as_bytes());
        }
        m.push(b'\n');
        let _ = self.log.err().write_all(&m);
    }
}

/// The C string at `d[s..]`.
fn cstr_at(d: &[u8], s: usize) -> &[u8] {
    let v = &d[s.min(d.len())..];
    &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())]
}

/// `bam_remove_B` refused: C would read or write outside the record's data (ledger D4).
#[derive(Debug, PartialEq, Eq)]
struct OutsideRecord;

/// `bam_remove_B` (samtools bam.c:66): `Ok(0)`, or `Ok(-1)` when the 'B' cannot be removed
/// (the read is marked unmapped).
///
/// Worked on the record's bytes as C works on `b->data`: `seq` and `qual` are offsets into
/// the one buffer, so a CIGAR that consumes more query than `l_qseq` holds reads and writes
/// the bytes after them (the quality, the aux block), and the final `memmove`s copy from
/// the buffer as it then is. All of that is reproduced while it stays inside the record's
/// `l_data` bytes. Beyond them C touches the unused tail of the allocation (contents not
/// defined by the record) or, for a `B` with no query operation before it, the word before
/// `new_cigar`: those records are refused, `Err(OutsideRecord)` (ledger D4).
#[allow(clippy::needless_range_loop)] // index loops kept as in bam_remove_B
fn bam_remove_b(b: &mut Bam1) -> Result<i32, OutsideRecord> {
    if u32::from(b.core.flag) & u32::from(BAM_FUNMAP) != 0 {
        return Ok(0);
    }
    let n = b.core.n_cigar as usize;
    let cigar = b.cigar();
    if !cigar.iter().any(|&c| c & 0xf == BAM_CBACK) {
        return Ok(0);
    }
    if cigar[0] & 0xf == BAM_CBACK {
        b.core.flag |= BAM_FUNMAP;
        return Ok(-1);
    }
    let so = b.seq_offset();
    let qo = b.qual_offset();
    let aux_o = b.aux_offset();
    let mut d = b.data.clone();
    let l_data = d.len();
    let at = |x: usize| {
        if x < l_data {
            Ok(x)
        } else {
            Err(OutsideRecord)
        }
    };
    let seqi = |d: &[u8], i: usize| -> Result<u8, OutsideRecord> {
        Ok((d[at(so + (i >> 1))?] >> ((!i & 1) << 2)) & 0xf)
    };
    let seti = |d: &mut [u8], i: usize, c: u8| -> Result<(), OutsideRecord> {
        let p = at(so + (i >> 1))?;
        d[p] = (d[p] & (0xf << ((i & 1) << 2))) | (c << ((!i & 1) << 2));
        Ok(())
    };
    // no_qual = (qual[0] == 0xff). Past l_data (no quality, no aux) the byte is not the
    // record's; it can only matter through `qual[0] = 0xff` below, which then writes past
    // l_data too and changes nothing that is copied out (j quality bytes with j = 0).
    let no_qual = d.get(qo) == Some(&0xff);
    let mut new_cigar: Vec<u32> = vec![0; n];
    let (mut i, mut j, mut end_j) = (0usize, 0usize, -1i64);
    let mut l = 0usize;
    for k in 0..n {
        let op = cigar[k] & 0xf;
        let len = (cigar[k] >> 4) as usize;
        if op == BAM_CBACK {
            if k == n - 1 {
                // ignore 'B' at the end of CIGAR
                break;
            }
            if len > j {
                b.core.flag |= BAM_FUNMAP;
                return Ok(-1);
            }
            let mut t = l as i64 - 1;
            let mut u = 0usize;
            while t >= 0 {
                let op1 = new_cigar[t as usize] & 0xf;
                let len1 = (new_cigar[t as usize] >> 4) as usize;
                if cigar_type(op1) & 1 != 0 {
                    if u + len1 >= len {
                        new_cigar[t as usize] -= ((len - u) as u32) << 4;
                        break;
                    }
                    u += len1;
                }
                t -= 1;
            }
            if t < 0 {
                // C reads new_cigar[-1] (a "0B" with no query operation before it)
                return Err(OutsideRecord);
            }
            if new_cigar[t as usize] >> 4 == 0 {
                t -= 1;
            }
            l = (t + 1) as usize;
            end_j = j as i64;
            j -= len;
        } else {
            new_cigar[l] = cigar[k];
            l += 1;
            if cigar_type(op) & 1 != 0 {
                if i != j {
                    for u in 0..len {
                        let c = seqi(&d, i + u)?;
                        let (qj, qi) = (at(qo + j + u)?, at(qo + i + u)?);
                        if ((j + u) as i64) < end_j {
                            // in an overlap
                            let c0 = seqi(&d, j + u)?;
                            if c == c0 {
                                d[qj] = d[qj].max(d[qi]);
                            } else if d[qj] < d[qi] {
                                seti(&mut d, j + u, c)?;
                                d[qj] = d[qi] - d[qj];
                            } else {
                                d[qj] -= d[qi];
                            }
                        } else {
                            seti(&mut d, j + u, c)?;
                            d[qj] = d[qi];
                        }
                    }
                }
                i += len;
                j += len;
            }
        }
    }
    if no_qual {
        d[qo] = 0xff;
    }
    // merge adjacent operations
    for k in 1..l {
        if new_cigar[k] & 0xf == new_cigar[k - 1] & 0xf {
            new_cigar[k] += new_cigar[k - 1] >> 4 << 4;
            new_cigar[k - 1] &= 0xf;
        }
    }
    // kill zero length operations
    let kept: Vec<u32> = new_cigar[..l]
        .iter()
        .copied()
        .filter(|c| c >> 4 != 0)
        .collect();
    // update b: memcpy(cigar, new_cigar, l * 4), then the three memmoves in order, each
    // from the buffer as the one before left it
    let mut p = usize::from(b.core.l_qname);
    for c in &kept {
        d[p..p + 4].copy_from_slice(&c.to_le_bytes());
        p += 4;
    }
    let sl = j.div_ceil(2);
    if so + sl > l_data || qo + j > l_data {
        return Err(OutsideRecord);
    }
    d.copy_within(so..so + sl, p);
    p += sl;
    d.copy_within(qo..qo + j, p);
    p += j;
    // bam_get_aux / bam_get_l_aux of the core not yet updated
    if aux_o > l_data {
        return Err(OutsideRecord);
    }
    d.copy_within(aux_o..l_data, p);
    p += l_data - aux_o;
    d.truncate(p);
    b.data = d;
    b.core.n_cigar = kept.len() as u32;
    b.core.l_qseq = j as i32;
    Ok(0)
}

impl Run<'_, '_, '_> {
    /// `process_aln`: 0 = output, 1 = filtered out, -1 = error.
    fn process_aln(&mut self, b: &mut Bam1) -> i32 {
        if let Some(f) = &mut self.s.filter {
            let (r, e) = sam_passes_filter_errno(&mut self.hdr, b, f, self.log);
            if e.is_some() {
                self.errno = e;
            }
            if r < 0 {
                return -1;
            }
            if r == 0 {
                return 1;
            }
        }
        if self.s.remove_b && bam_remove_b(b).is_err() {
            // ledger D4: C reads or writes outside the record here
            self.flush_for_error();
            let m = format!(
                "[main_samview] -B: removing the 'B' of \"{}\" would read outside the record \
                 (its CIGAR consumes more query than SEQ holds; samtools 1.25 reads or writes \
                 outside the record here); refused\n",
                String::from_utf8_lossy(b.qname())
            );
            let _ = self.log.err().write_all(m.as_bytes());
            self.refused = true;
            return -1;
        }
        let s = &self.s;
        if s.min_qlen > 0 {
            let mut qlen: i32 = 0;
            for c in b.cigar() {
                if cigar_type(c & 0xf) & 1 != 0 || c & 0xf == BAM_CHARD_CLIP {
                    qlen = qlen.wrapping_add((c >> 4) as i32);
                }
            }
            if qlen < s.min_qlen {
                return 1;
            }
        }
        let flag = i32::from(b.core.flag);
        if i32::from(b.core.qual) < s.min_mapq
            || (flag & s.flag_on) != s.flag_on
            || (flag & s.flag_off) != 0
        {
            return 1;
        }
        if s.flag_alloff != 0 && (flag & s.flag_alloff) == s.flag_alloff {
            return 1;
        }
        if s.flag_anyon != 0 && (flag & s.flag_anyon) == 0 {
            return 1;
        }
        if !s.multi_region
            && let Some(bed) = &s.bed
        {
            let ok = b.core.tid >= 0
                && bed_overlap(
                    bed,
                    self.hdr.tid2name(b.core.tid).unwrap_or(b""),
                    b.core.pos,
                    b.endpos(),
                );
            if !ok {
                return 1;
            }
        }
        if s.subsam_frac > 0.0 {
            let k = wang_hash(x31_hash_string(b.qname()) ^ s.subsam_seed);
            if f64::from(k & 0xff_ffff) / f64::from(0x0100_0000u32) >= s.subsam_frac {
                return 1;
            }
        }
        if s.rghash.is_some() || s.exclude_no_rg {
            // bam_aux_get leaves ENOENT (absent) or EINVAL (corrupt aux data, logged)
            let rg = match b.aux_get_errno(b"RG", self.log) {
                Ok(o) => Some(o),
                Err(e) => {
                    self.errno = Some(e);
                    None
                }
            };
            match rg {
                Some(o) if b.data[o] == b'Z' => {
                    if let Some(h) = &s.rghash {
                        let v = cstr_at(&b.data, o + 1);
                        if h.contains(v) == s.rghash_discard {
                            return 1;
                        }
                    }
                }
                _ => {
                    if s.exclude_no_rg {
                        return 1;
                    }
                }
            }
        }
        if let Some(tag) = s.tag {
            let o = match b.aux_get_errno(&tag, self.log) {
                Ok(o) => o,
                Err(e) => {
                    self.errno = Some(e);
                    return 1;
                }
            };
            if let Some(tv) = &s.tvhash {
                let t = b.data[o];
                let val: Vec<u8> = match t {
                    b'i' | b'I' | b's' | b'S' | b'c' | b'C' => {
                        let d = &b.data;
                        let le = |n: usize| -> u64 {
                            let mut v = 0u64;
                            for i in 0..n {
                                v |= u64::from(d.get(o + 1 + i).copied().unwrap_or(0)) << (8 * i);
                            }
                            v
                        };
                        let v: i64 = match t {
                            b'c' => i64::from(le(1) as u8 as i8),
                            b'C' => le(1) as i64,
                            b's' => i64::from(le(2) as u16 as i16),
                            b'S' => le(2) as i64,
                            b'i' => i64::from(le(4) as u32 as i32),
                            _ => le(4) as i64,
                        };
                        v.to_string().into_bytes()
                    }
                    b'A' => vec![b.data.get(o + 1).copied().unwrap_or(0)],
                    _ => cstr_at(&b.data, o + 1).to_vec(),
                };
                let val = &val[..val.iter().position(|&c| c == 0).unwrap_or(val.len())];
                if !tv.contains(val) {
                    return 1;
                }
            }
        }
        if let Some(h) = &s.rnhash
            && h.contains(b.qname()) == s.rnhash_discard
        {
            return 1;
        }
        if let Some(lib) = self.s.library.clone() {
            let miss = std::cell::Cell::new(None);
            let lib_of = bam_get_library_miss(&mut self.hdr, b, true, &miss, self.log);
            if miss.get().is_some() {
                self.errno = miss.get();
            }
            match lib_of {
                Some(p) if p == lib => {}
                _ => return 1,
            }
        }
        0
    }

    /// `adjust_tags`: 0, or -1 (malformed aux data, reported).
    fn adjust_tags(&mut self, b: &mut Bam1) -> i32 {
        let (set, keep) = match (&self.s.keep_tag, &self.s.remove_tag) {
            (Some(k), _) => (k.clone(), true),
            (None, Some(r)) => (r.clone(), false),
            (None, None) => return 0,
        };
        let end = b.data.len();
        let mut from = b.aux_offset();
        let mut to = from;
        while from < end {
            let x = (i32::from(b.data[from]) << 8)
                | i32::from(b.data.get(from + 1).copied().unwrap_or(0));
            let Some(s) = skip_aux(&b.data, from + 2, end) else {
                let m = format!(
                    "malformed aux data for record \"{}\"",
                    String::from_utf8_lossy(b.qname())
                );
                self.perr("view", m.as_bytes(), None);
                return -1;
            };
            if set.contains(&x) == keep {
                b.data.copy_within(from..s, to);
                to += s - from;
            }
            from = s;
        }
        b.data.truncate(to);
        0
    }

    /// `check_sam_write1` on the main (`un = false`) or the unselected output.
    fn write(&mut self, b: &Bam1, un: bool, write_error: &mut i32) -> i32 {
        let w = if un { &mut self.un_out } else { &mut self.out };
        let Some(o) = w.as_mut() else { return -1 };
        let r = o.write1(&self.hdr, b, self.log);
        // the aux lookups of a FASTQ / FASTA writer leave ENOENT behind
        if let Some(e) = o.errno_event.take() {
            self.errno = Some(e);
        }
        match r {
            Ok(()) => 0,
            Err(e) => self.write_failed(e, un, write_error),
        }
    }

    /// With worker threads a write error can still be on its way when the last record is
    /// handed over: this waits for it, and reports it where the run without threads does.
    fn settle(&mut self, write_error: &mut i32) -> i32 {
        for un in [false, true] {
            let w = if un { &mut self.un_out } else { &mut self.out };
            if let Some(Err(e)) = w.as_mut().map(SamOut::settle) {
                return self.write_failed(Some(e), un, write_error);
            }
        }
        0
    }

    fn write_failed(&mut self, e: Option<Errno>, un: bool, write_error: &mut i32) -> i32 {
        // a failure that sets no errno (an index push) prints the errno left behind
        let e = e.or(self.errno);
        self.errno = e;
        let name = if un {
            self.s.fn_un_out.clone()
        } else {
            self.s.fn_out.clone()
        };
        let m = match name {
            Some(f) => format!("writing to \"{f}\" failed"),
            None => "writing to standard output failed".to_string(),
        };
        self.perr("view", m.as_bytes(), e);
        *write_error = 1;
        -1
    }

    /// `process_one_record`: 0, or -1 (stop).
    fn process_one_record(&mut self, b: &mut Bam1, write_error: &mut i32) -> i32 {
        self.s.processed += 1;
        if self.s.sanitize != 0 {
            match crate::sanitize::bam_sanitize(&self.hdr, b, self.s.sanitize, self.log) {
                Err(e) => {
                    self.errno = Some(e);
                    return -1;
                }
                // what the tag loop of an unmapped read leaves in errno (ENOENT) is still
                // there when a later record fails (seed 20270314: a filter expression that
                // cannot be processed, "error reading file ...: No such file or directory")
                Ok(Some(e)) => self.errno = Some(e),
                Ok(None) => {}
            }
        }
        let p = self.process_aln(b);
        if p < 0 {
            return -1;
        }
        if p == 0 {
            if !self.s.is_count {
                if self.s.add_flag != 0 {
                    b.core.flag = (i32::from(b.core.flag) | self.s.add_flag) as u16;
                }
                if self.s.remove_flag != 0 {
                    b.core.flag = (i32::from(b.core.flag) & !self.s.remove_flag) as u16;
                }
                if self.adjust_tags(b) != 0 {
                    return -1;
                }
                if self.write(b, false, write_error) < 0 {
                    return -1;
                }
            }
            self.s.count += 1;
        } else if self.s.unmap {
            b.core.flag |= BAM_FUNMAP;
            b.core.qual = 0;
            b.core.isize = 0;
            if b.core.n_cigar > 0 {
                let co = b.cigar_offset();
                let so = b.seq_offset();
                b.data.drain(co..so);
                b.core.n_cigar = 0;
            }
            let un = self.un_out.is_some();
            if self.write(b, un, write_error) < 0 {
                return -1;
            }
        } else if self.un_out.is_some() && self.write(b, true, write_error) < 0 {
            return -1;
        }
        0
    }

    /// [`Run::process_one_record`] for a record that is known by its core alone and lies `at`
    /// in the block the input has at hand ([`Run::by_core`]).
    fn process_in_block(&mut self, b: &mut Bam1, at: InBlock, write_error: &mut i32) -> i32 {
        self.s.processed += 1;
        let p = self.process_aln(b);
        if p != 0 {
            return p.min(0);
        }
        b.core.flag |= self.s.add_flag as u16;
        b.core.flag &= !(self.s.remove_flag as u16);
        let Some(o) = self.out.as_mut() else {
            return -1;
        };
        if let Err(e) = o.write1_in_block(&self.hdr, &b.core, (&self.inp, at))
            && self.write_failed(e, false, write_error) < 0
        {
            return -1;
        }
        self.s.count += 1;
        0
    }

    /// Nothing looks beyond the flags and the mapping quality: the records are then counted,
    /// or handed to those who make text of them, without being copied. One line for everything
    /// in [`Run::process_one_record`] and [`Run::process_aln`] that looks at the rest of a
    /// record or changes it: a new selecting option belongs here (`count_rf` is no help, C
    /// sets no bit for `-n`).
    fn by_core(&self) -> bool {
        let s = &self.s;
        s.keep_tag.is_none()
            && s.remove_tag.is_none()
            && s.filter.is_none()
            && s.sanitize == 0
            && !s.remove_b
            && s.min_qlen <= 0
            && s.bed.is_none()
            && s.subsam_frac <= 0.0
            && s.rghash.is_none()
            && !s.exclude_no_rg
            && s.tag.is_none()
            && s.rnhash.is_none()
            && s.library.is_none()
            && !s.unmap
            && self.un_out.is_none()
    }

    /// `stream_view`: the exit status.
    fn stream_view(&mut self) -> i32 {
        let mut b = Bam1::default();
        let mut write_error = 0;
        let mut p = 0;
        let mut r;
        // errno = 0: prevent false error messages
        self.errno = None;
        let core = self.by_core() && self.s.is_count;
        let blocks = self.by_core() && !self.s.is_count;
        if blocks && self.out.as_ref().is_some_and(SamOut::takes_blocks) {
            self.inp.mark_records();
        }
        loop {
            self.inp.set_errno(self.errno);
            if blocks
                && self.out.as_ref().is_some_and(SamOut::takes_blocks)
                && let Some((n, at)) = self.inp.read1_in_block(&self.hdr, &mut b)
            {
                r = n;
                p = self.process_in_block(&mut b, at, &mut write_error);
                if p < 0 {
                    break;
                }
                continue;
            }
            r = if core {
                self.inp.read1_core(&mut self.hdr, &mut b, self.log)
            } else {
                self.inp.read1(&mut self.hdr, &mut b, self.log)
            };
            if let Some(e) = self.inp.errno_event.take() {
                self.errno = Some(e);
            }
            if r < 0 {
                break;
            }
            p = self.process_one_record(&mut b, &mut write_error);
            if p < 0 {
                break;
            }
        }
        if self.refused {
            return 1;
        }
        if r == -1 && p >= 0 {
            p = self.settle(&mut write_error);
        }
        if r < -1 || p < 0 {
            let e = self.errno;
            let m = format!("error reading file \"{}\"", self.s.fn_in);
            self.perr("view", m.as_bytes(), e);
            return 1;
        }
        write_error
    }

    /// `multi_region_view` for any iterator.
    fn multi_region_view(&mut self, iter: &mut HtsItr) -> i32 {
        let mut b = Bam1::default();
        let mut write_error = 0;
        let mut result;
        loop {
            result = sam_itr_next(&mut self.inp, iter, &mut self.hdr, &mut b, self.log);
            if result < 0 {
                break;
            }
            if self.process_one_record(&mut b, &mut write_error) < 0 {
                // C (sam_view.c:805-814) leaves the region here with exit status 0, unless a
                // write failed: a filter that cannot be evaluated or a damaged tag drops the
                // rest of the region without a word (ledger D17)
                if !self.refused && write_error == 0 {
                    let m = format!("error reading file \"{}\"", self.s.fn_in);
                    self.perr("view", m.as_bytes(), None);
                    write_error = 1;
                }
                break;
            }
        }
        if self.refused {
            return 1;
        }
        if result < -1 {
            let m = format!("retrieval of region #{} failed", iter.curr_tid);
            self.perr("view", m.as_bytes(), None);
            write_error = 1;
        }
        if result == -1 {
            self.settle(&mut write_error);
        }
        write_error
    }
}

/// `cmp_reglist_tids` as a sort order (the regions come with tids >= -1, never NOCOOR).
fn cmp_reglist_tids(a: &RegList, b: &RegList) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    if b.tid == HTS_IDX_NOCOOR || a.tid < b.tid {
        Ordering::Less
    } else if a.tid == HTS_IDX_NOCOOR || a.tid > b.tid {
        Ordering::Greater
    } else {
        Ordering::Equal
    }
}

/// `_reglist_find_tid` (binary search).
fn reglist_find_tid(reg: &[RegList], tid: i32) -> usize {
    let (mut i, mut imin, mut imax) = (-1i64, 0i64, reg.len() as i64 - 1);
    while imin <= imax {
        i = i64::midpoint(imin, imax);
        let r = &reg[i as usize];
        if tid == HTS_IDX_NOCOOR || r.tid < tid {
            imin = i + 1;
        } else if r.tid == HTS_IDX_NOCOOR || r.tid > tid {
            imax = i - 1;
        } else {
            break;
        }
    }
    if i < 0 || reg[i as usize].tid < tid {
        i += 1;
    }
    i as usize
}

/// `_reglist_push`.
fn reglist_push(reg: &mut Vec<RegList>, tid: i32, beg: i64, end: i64) {
    let i = reglist_find_tid(reg, tid);
    if i >= reg.len() || reg[i].tid != tid {
        reg.insert(
            i,
            RegList {
                reg: None,
                intervals: Vec::new(),
                tid,
                min_beg: beg,
                max_end: end,
            },
        );
    }
    let r = &mut reg[i];
    if r.intervals.last() == Some(&(beg, end)) {
        return;
    }
    r.intervals.push((beg, end));
}

/// `_reglist_merge`.
fn reglist_merge(reg: &mut [RegList]) {
    for r in reg.iter_mut() {
        r.intervals.sort_unstable();
        let mut k = 1usize;
        for j in 1..r.intervals.len() {
            if r.intervals[k - 1].1 < r.intervals[j].0 {
                if k < j {
                    r.intervals[k] = r.intervals[j];
                }
                k += 1;
                continue;
            }
            if r.intervals[k - 1].1 < r.intervals[j].1 {
                r.intervals[k - 1].1 = r.intervals[j].1;
            }
        }
        r.intervals.truncate(k);
        if let Some(&(_, e)) = r.intervals.last() {
            r.max_end = e;
        }
    }
}

/// `fetch_pairs_collect_mates`: the exit status.
fn fetch_pairs(run: &mut Run<'_, '_, '_>, mut iter: HtsItr, idx: &opaqs_hts::index::Index) -> i32 {
    let mut names: HashSet<Vec<u8>> = HashSet::new();
    let mut nunmap = false;
    let mut rec = Bam1::default();
    let mut write_error = 0;
    let mut r;
    loop {
        r = sam_itr_next(&mut run.inp, &mut iter, &mut run.hdr, &mut rec, run.log);
        if let Some(e) = run.inp.errno_event.take() {
            run.errno = Some(e);
        }
        if r < 0 {
            break;
        }
        if rec.core.flag & BAM_FPAIRED == 0 {
            continue;
        }
        if rec.core.mtid >= 0
            && let Some(bed) = &run.s.bed
            && bed_overlap(
                bed,
                run.hdr.tid2name(rec.core.mtid).unwrap_or(b""),
                rec.core.mpos,
                rec.core.mpos,
            )
        {
            continue;
        }
        let p = run.process_aln(&mut rec);
        if p < 0 {
            return 1;
        }
        if p == 1 {
            continue;
        }
        names.insert(rec.qname().to_vec());
        if rec.core.mtid < 0 {
            nunmap = true;
        } else {
            reglist_push(
                &mut run.s.reglist,
                rec.core.mtid,
                rec.core.mpos,
                rec.core.mpos + 1,
            );
        }
    }
    if r < -1 {
        let e = run.errno;
        let m = format!("error reading file \"{}\"", run.s.fn_in);
        run.perr("view", m.as_bytes(), e);
        return 1;
    }
    reglist_merge(&mut run.s.reglist);
    if nunmap {
        reglist_push(&mut run.s.reglist, HTS_IDX_NOCOOR, 0, HTS_POS_MAX);
    }
    let rl = std::mem::take(&mut run.s.reglist);
    let Some(mut iter) = sam_itr_regions_fp(idx, &mut run.inp, &mut run.hdr, rl, run.log) else {
        let m = format!("[{}:{}] iterator could not be created", "sam_view.c", 673);
        run.perr("view", m.as_bytes(), None);
        return 1;
    };
    loop {
        r = sam_itr_next(&mut run.inp, &mut iter, &mut run.hdr, &mut rec, run.log);
        if let Some(e) = run.inp.errno_event.take() {
            run.errno = Some(e);
        }
        if r < 0 {
            break;
        }
        let mut drop = true;
        if rec.core.tid >= 0
            && let Some(bed) = &run.s.bed
            && bed_overlap(
                bed,
                run.hdr.tid2name(rec.core.tid).unwrap_or(b""),
                rec.core.pos,
                rec.endpos(),
            )
        {
            drop = false;
        }
        if drop && names.contains(rec.qname()) {
            drop = false;
        }
        if drop {
            continue;
        }
        run.s.processed += 1;
        let p = run.process_aln(&mut rec);
        if p == 0 {
            if run.adjust_tags(&mut rec) != 0 {
                return 1;
            }
            if run.write(&rec, false, &mut write_error) < 0 {
                return 1;
            }
            run.s.count += 1;
        }
        if p < 0 {
            return 1;
        }
    }
    if r < -1 {
        let e = run.errno;
        let m = format!("error reading file \"{}\"", run.s.fn_in);
        run.perr("view", m.as_bytes(), e);
        return 1;
    }
    0
}

/// `multi_region_init`: the iterator, or `None` (reported).
fn multi_region_init(
    run: &mut Run<'_, '_, '_>,
    regs: &[String],
    idx: &opaqs_hts::index::Index,
) -> Option<HtsItr> {
    let mut filter_state = ALL;
    if regs.is_empty() {
        if let Some(b) = &mut run.s.bed {
            bed_unify(b);
        }
    } else {
        let mut filter_op = 0;
        let bed = run.s.bed.take();
        match bed_hash_regions(bed, regs, &mut filter_op, run.log) {
            Ok(b) => run.s.bed = Some(b),
            Err(e) => {
                let m = format!(
                    "Couldn't {} region list",
                    if filter_op != 0 { "build" } else { "filter" }
                );
                run.perr("view", m.as_bytes(), e);
                return None;
            }
        }
        if filter_op == 0 {
            filter_state = FILTERED;
        }
    }
    let Some(bed) = &run.s.bed else {
        run.perr(
            "view",
            b"No regions or BED file have been provided. Aborting.",
            None,
        );
        return None;
    };
    let Some(reglist) = bed_reglist(bed, filter_state) else {
        run.perr(
            "view",
            b"Region list is empty or could not be created. Aborting.",
            None,
        );
        return None;
    };
    if run.s.fetch_pairs {
        // _reglist_dup: tids from the names, sorted (glibc qsort is a merge sort)
        let mut dup: Vec<RegList> = reglist
            .iter()
            .map(|r| RegList {
                reg: None,
                intervals: r.intervals.clone(),
                tid: run.hdr.name2tid(r.reg.as_deref().unwrap_or(b""), run.log),
                min_beg: r.min_beg,
                max_end: r.max_end,
            })
            .collect();
        dup.sort_by(cmp_reglist_tids);
        run.s.reglist = dup;
    }
    let Some(iter) = sam_itr_regions_fp(idx, &mut run.inp, &mut run.hdr, reglist, run.log) else {
        run.perr("view", b"Iterator could not be created. Aborting.", None);
        return None;
    };
    Some(iter)
}

/// `is_sam(fn)`.
fn is_sam(f: Option<&str>) -> bool {
    f.is_some_and(|f| f.len() >= 4 && f[f.len() - 4..].eq_ignore_ascii_case(".sam"))
}

/// `sam_open_mode(mode, fn, NULL)`: the format letters for a file name (`None` when the
/// extension is not known; the mode is then left as it was).
pub(crate) fn sam_open_mode(f: &str) -> Option<&'static str> {
    let ext = file_extension(f);
    if ext.is_empty() {
        return None;
    }
    Some(match ext.as_str() {
        "bam" => "b",
        "cram" => "c",
        "sam" => "",
        "sam.gz" => "z",
        "fastq" | "fq" => "f",
        "fastq.gz" | "fq.gz" => "fz",
        "fasta" | "fa" => "F",
        "fasta.gz" | "fa.gz" => "Fz",
        _ => return None,
    })
}

/// `parse_aux_list(h, optarg, msgheader)`: 0, or -1 (message written).
fn parse_aux_list(h: &mut Option<HashSet<i32>>, optarg: &[u8], log: &mut Log<'_>) -> i32 {
    parse_aux_list_from(h, optarg, "main_samview", log)
}

/// `parse_aux_list(h, optarg, msgheader)` (sam_utils.c:162-193) with the caller's message
/// header. The set is only asked for membership, never iterated, so a `HashSet` stands for
/// the khash set.
pub(crate) fn parse_aux_list_from(
    h: &mut Option<HashSet<i32>>,
    optarg: &[u8],
    msgheader: &str,
    log: &mut Log<'_>,
) -> i32 {
    let set = h.get_or_insert_with(HashSet::new);
    let mut a = &optarg[..optarg.iter().position(|&c| c == 0).unwrap_or(optarg.len())];
    while a.len() >= 2 {
        // `int x = optarg[0]<<8 | optarg[1]` on signed chars
        let x = (i32::from(a[0] as i8) << 8) | i32::from(a[1] as i8);
        set.insert(x);
        a = &a[2..];
        if a.first() == Some(&b',') {
            a = &a[1..];
        } else if !a.is_empty() {
            break;
        }
    }
    if !a.is_empty() {
        let _ = log.err().write_all(
            format!(
                "{msgheader}: Error parsing option, auxiliary tags should be exactly two characters long.\n"
            )
            .as_bytes(),
        );
        *h = None;
        return -1;
    }
    0
}

/// `populate_lookup_from_file`: tokens as `fscanf(fp, "%1023s")` reads them.
fn populate_lookup(
    out: &mut dyn Write,
    log: &mut Log<'_>,
    lookup: &mut HashSet<Vec<u8>>,
    f: &str,
) -> i32 {
    let data = match std::fs::metadata(f) {
        Ok(m) if m.is_dir() => {
            // Linux: fopen of a directory succeeds; fscanf fails with EISDIR (ferror)
            crate::util::print_error_errno(
                out,
                log.err(),
                "view",
                format!("failed to read \"{f}\"").as_bytes(),
                Some(Errno::IsDir),
            );
            return -1;
        }
        _ => match opaqs_hts::hfile::open_file(std::path::Path::new(f)).and_then(|mut h| {
            let mut d = Vec::new();
            std::io::Read::read_to_end(&mut h, &mut d)
                .map(|_| d)
                .map_err(|e| Errno::from_io(&e))
        }) {
            Ok(d) => d,
            Err(e) => {
                crate::util::print_error_errno(
                    out,
                    log.err(),
                    "view",
                    format!("failed to open \"{f}\" for reading").as_bytes(),
                    Some(e),
                );
                return -1;
            }
        },
    };
    let sp = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let mut i = 0;
    loop {
        while i < data.len() && sp(data[i]) {
            i += 1;
        }
        if i >= data.len() {
            break;
        }
        let st = i;
        while i < data.len() && !sp(data[i]) && i - st < 1023 {
            i += 1;
        }
        let tok = &data[st..i];
        // strdup: the token up to its first NUL
        let tok = &tok[..tok.iter().position(|&c| c == 0).unwrap_or(tok.len())];
        lookup.insert(tok.to_vec());
    }
    0
}

/// `write_counts_to_file`.
fn write_counts(run: &mut Run<'_, '_, '_>, f: &str) -> i32 {
    let text = format!(
        "{{\n    \"records_processed\" : {},\n    \"records_filter_accepted\" : {},\n    \"records_filter_rejected\" : {}\n}}\n",
        run.s.processed,
        run.s.count,
        run.s.processed - run.s.count
    );
    // outfile = hopen(settings->fn_counts, "w") (sam_view.c:852): URL schemes, "-"
    let mut sh = Sh(run.stdout);
    let cap = crate::util::stdout_hfile_capacity();
    let stdout: &mut dyn Write = &mut sh;
    let r = match opaqs_hts::hfile::hopen_w(f, Some((stdout, cap)), run.log) {
        Err(e) => Err((e, "failed to open")),
        // a failed hwrite: hclose_abruptly (nothing more is written)
        Ok(mut h) => match h.hwrite(text.as_bytes()) {
            Err(e) => Err((e, "failed to write to")),
            Ok(_) => h.close().map_err(|e| (e, "error on closing")),
        },
    };
    match r {
        Ok(()) => 0,
        Err((e, what)) => {
            let m = format!("{what} \"{f}\"");
            run.perr("view", m.as_bytes(), Some(e));
            -1
        }
    }
}

/// `usage(fp, exit_status, is_long_help)`.
fn usage(fp: &mut dyn Write, is_long_help: bool) {
    let _ = fp.write_all(USAGE.as_bytes());
    sam_global_opt_help(fp, "-.O.T@..");
    let _ = fp.write_all(b"\n");
    if is_long_help {
        let _ = fp.write_all(LONG_HELP.as_bytes());
    }
}

const USAGE: &str = "\n\
Usage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]\n\
\n\
Output options:\n\
\x20 -b, --bam                  Output BAM\n\
\x20 -C, --cram                 Output CRAM (requires -T)\n\
\x20 -1, --fast                 Use fast BAM compression (and default to --bam)\n\
\x20 -u, --uncompressed         Uncompressed BAM output (and default to --bam)\n\
\x20 -h, --with-header          Include header in SAM output\n\
\x20 -H, --header-only          Print SAM header only (no alignments)\n\
\x20     --no-header            Print SAM alignment records only [default]\n\
\x20 -c, --count                Print only the count of matching records\n\
\x20     --save-counts FILE     Write counts of passed/failed records to FILE\n\
\x20 -o, --output FILE          Write output to FILE [standard output]\n\
\x20 -U, --unoutput FILE, --output-unselected FILE\n\
\x20                            Output reads not selected by filters to FILE\n\
\x20 -p, --unmap                Set flag to UNMAP on reads not selected\n\
\x20                            then write to output file.\n\
\x20 -P, --fetch-pairs          Retrieve complete pairs even when outside of region\n\
\x20     --remove-ur            Remove the UR tags from SQ header lines.\n\
\n\
Input options:\n\
\x20 -t, --fai-reference FILE   FILE listing reference names and lengths\n\
\x20 -M, --use-index            Use index and multi-region iterator for regions\n\
\x20     --region[s]-file FILE  Use index to include only reads overlapping FILE\n\
\x20 -X, --customized-index     Expect extra index file argument after <in.bam>\n\
\n\
Filtering options (Only include in output reads that...):\n\
\x20 -L, --target[s]-file FILE  ...overlap (BED) regions in FILE\n\
\x20 -N, --qname-file [^]FILE   ...whose read name is listed in FILE (\"^\" negates)\n\
\x20 -r, --read-group STR       ...are in read group STR or in no read group\n\
\x20 -R, --read-group-file [^]FILE\n\
\x20                            ...are in a read group listed in FILE or in none\n\
\x20 -n, --exclude-no-read_group\n\
\x20                            ...have a read group, exclude those that have not\n\
\x20 -d, --tag STR1[:STR2]      ...have a tag STR1 (with associated value STR2)\n\
\x20 -D, --tag-file STR:FILE    ...have a tag STR whose value is listed in FILE\n\
\x20 -q, --min-MQ INT           ...have mapping quality >= INT\n\
\x20 -l, --library STR          ...are in library STR\n\
\x20 -m, --min-qlen INT         ...cover >= INT query bases (as measured via CIGAR)\n\
\x20 -e, --expr STR             ...match the filter expression STR\n\
\x20 -f, --require-flags FLAG   ...have all of the FLAGs present\n\
\x20 -F, --excl[ude]-flags FLAG ...have none of the FLAGs present\n\
\x20     --rf, --incl-flags, --include-flags FLAG\n\
\x20                            ...have some of the FLAGs present\n\
\x20 -G FLAG                    EXCLUDE reads with all of the FLAGs present\n\
\x20     --subsample FLOAT      Keep only FLOAT fraction of templates/read pairs\n\
\x20     --subsample-seed INT|auto\n\
\x20                            Seed used to influence WHICH reads are kept in\n\
\x20                            subsampling.  \"auto\" derives the seed from a\n\
\x20                            hash of the input header [auto]\n\
\x20 -s INT.FRAC                Same as --subsample 0.FRAC --subsample-seed INT\n\
\x20                            (INT may be \"auto\")\n\
\n\
Processing options:\n\
\x20     --add-flags FLAG       Add FLAGs to reads\n\
\x20     --remove-flags FLAG    Remove FLAGs from reads\n\
\x20 -x, --remove-tag STR\n\
\x20              Comma-separated read tags to strip (repeatable) [null]\n\
\x20     --keep-tag STR\n\
\x20              Comma-separated read tags to preserve (repeatable) [null].\n\
\x20              Equivalent to \"-x ^STR\"\n\
\x20 -B, --remove-B             Collapse the backward CIGAR operation\n\
\x20 -z, --sanitize FLAGS       Perform sanitity checking and fixing on records.\n\
\x20                            FLAGS is comma separated (see manual). [off]\n\
\n\
General options:\n\
\x20 -?, --help   Print long help, including note about region specification\n\
\x20 -S           Ignored (input format is auto-detected)\n\
\x20     --no-PG  Do not add a PG line\n";

const LONG_HELP: &str = "Notes:\n\
\n\
1. This command now auto-detects the input format (BAM/CRAM/SAM).\n\
\x20  Further control over the CRAM format can be specified by using the\n\
\x20  --output-fmt-option, e.g. to specify the number of sequences per slice\n\
\x20  and to use avoid reference based compression:\n\
\n\
\tsamtools view -C --output-fmt-option seqs_per_slice=5000 \\\n\
\t   --output-fmt-option no_ref -o out.cram in.bam\n\
\n\
\x20  Options can also be specified as a comma separated list within the\n\
\x20  --output-fmt value too.  For example this is equivalent to the above\n\
\n\
\tsamtools view --output-fmt cram,seqs_per_slice=5000,no_ref \\\n\
\t   -o out.cram in.bam\n\
\n\
2. The file supplied with `-t' is SPACE/TAB delimited with the first\n\
\x20  two fields of each line consisting of the reference name and the\n\
\x20  corresponding sequence length. The `.fai' file generated by \n\
\x20  `samtools faidx' is suitable for use as this file. This may be an\n\
\x20  empty file if reads are unaligned.\n\
\n\
3. SAM->BAM conversion:  samtools view -bT ref.fa in.sam.gz\n\
\n\
4. BAM->SAM conversion:  samtools view -h in.bam\n\
\n\
5. A region should be presented in one of the following formats:\n\
\x20  `chr1', `chr2:1,000' and `chr3:1000-2,000'. When a region is\n\
\x20  specified, the input alignment file must be a sorted and indexed\n\
\x20  alignment (BAM/CRAM) file.\n\
\n\
6. Option `-u' is preferred over `-b' when the output is piped to\n\
\x20  another samtools command.\n\
\n\
7. Option `-M`/`--use-index` causes overlaps with `-L` BED file regions and\n\
\x20  command-line region arguments to be computed using the multi-region iterator\n\
\x20  and an index. This increases speed, omits duplicates, and outputs the reads\n\
\x20  as they are ordered in the input SAM/BAM/CRAM file.\n\
\n\
8. Options `-L`/`--target[s]-file` and `--region[s]-file` may not be used\n\
\x20  together. `--region[s]-file FILE` is simply equivalent to `-M -L FILE`,\n\
\x20  so using both causes one of the specified BED files to be ignored.\n\
\n";

/// C's `frac < 0.0 || frac > 1.0` (`--subsample`): NaN is false for both comparisons, so
/// NaN is accepted, unlike a range test.
#[allow(clippy::manual_range_contains)]
fn outside_unit_interval(v: f64) -> bool {
    v < 0.0 || v > 1.0
}

/// The first number that `rand()` gives after `srand(seed)` on Linux.
///
/// That generator keeps the last 31 numbers; each new one is the sum of the 31st and the 3rd
/// last (mod 2^32), and what comes out is its upper 31 bits. The first 31 are a sequence of
/// their own, x -> 16807 x mod 2^31 - 1 from the seed on (0 counts as 1, and the seed is read
/// as a signed number); the first 310 sums are thrown away.
fn first_rand(seed: u32) -> u32 {
    const M: i64 = 0x7FFF_FFFF;
    let mut x = i64::from(seed.max(1).cast_signed());
    let mut last = [seed.max(1); 31];
    for v in &mut last[1..] {
        x = (x * 16807).rem_euclid(M);
        *v = u32::try_from(x).unwrap_or(0);
    }
    // the sums begin with the fourth of them
    last.rotate_left(3);
    let mut sum = 0;
    for k in 0..311 {
        let i = k % 31;
        sum = last[i].wrapping_add(last[(i + 28) % 31]);
        last[i] = sum;
    }
    sum >> 1
}

/// `stat(p) == 0`.
fn stat_ok(p: &str) -> bool {
    std::fs::metadata(p).is_ok()
}

/// `hts_idx_check_local(fn, HTS_FMT_FAI, &fnidx)` (hts.c:4869) for a local name: (the
/// return value, `*fnidx`). The `file://` prefixes are stripped as `hopen_fd_fileuri`
/// strips them (its `_WIN32` drive-letter rule is not taken, ledger D5). A `.csi` next to
/// the file is looked for first, for every format, and returned as "the index" when found.
#[allow(clippy::case_sensitive_file_extension_comparisons)] // C strcmp
fn check_local_fai(fname: &str, log: &mut Log<'_>) -> (bool, Option<String>) {
    let f = if let Some(r) = fname.strip_prefix("file://localhost/") {
        &fname[fname.len() - r.len() - 1..]
    } else if let Some(r) = fname.strip_prefix("file:///") {
        &fname[fname.len() - r.len() - 1..]
    } else {
        fname
    };
    log.info("hts_idx_check_local", format!("Using alignment file '{f}'"));
    // alignment.ext.csi, then alignment.csi (the last '.' after the first byte)
    let csi = format!("{f}.csi");
    if stat_ok(&csi) {
        return (true, Some(csi));
    }
    let b = f.as_bytes();
    if let Some(i) = (1..b.len()).rev().find(|&i| b[i] == b'.') {
        let c = format!("{}.csi", &f[..i]);
        if stat_ok(&c) {
            return (true, Some(c));
        }
    }
    let l = f.len();
    let mut gzi_ok = true;
    if (l > 3 && f.ends_with(".gz")) || (l > 5 && f.ends_with(".bgzf")) {
        gzi_ok = stat_ok(&format!("{f}.gzi"));
    }
    // *fnidx is the .fai whether or not it exists
    let fai = format!("{f}.fai");
    let found = stat_ok(&fai) && gzi_ok;
    (found, Some(fai))
}

/// `haddextension(buffer, filename, replace, ext)` (hfile.c:1367): the extension goes
/// before a URL's `?` / `#` part; `replace` drops the old extension of the last path part.
fn haddextension(fname: &str, replace: bool, ext: &str) -> String {
    let trailing = if opaqs_hts::hfile::find_scheme(fname).is_some() {
        let s3 = ["s3://", "s3+http://", "s3+https://"]
            .iter()
            .any(|p| fname.starts_with(p));
        fname
            .find(|c| c == '?' || (!s3 && c == '#'))
            .unwrap_or(fname.len())
    } else {
        fname.len()
    };
    let mut end = trailing;
    if replace {
        // strip_extension: back to a '.' of the last path part
        let b = fname.as_bytes();
        let mut s = trailing;
        while s > 0 {
            s -= 1;
            if b[s] == b'.' {
                end = s;
                break;
            } else if b[s] == b'/' {
                break;
            }
        }
    }
    format!("{}{ext}{}", &fname[..end], &fname[trailing..])
}

/// `hts_idx_locatefn(fn, ext)` = `idx_filename(fn, ext, 0)` for a remote name. In this
/// build only `mem:` is remote and its `hopen` always fails, so `idx_test_and_fetch` finds
/// the index only as a local file named after the URL's last path part (`access(R_OK)`);
/// otherwise "Failed to open index file" (info) and the next candidate.
fn locate_remote_index(fname: &str, ext: &str, log: &mut Log<'_>) -> Option<String> {
    for replace in [false, true] {
        let fnidx = haddextension(fname, replace, ext);
        let s3 = ["s3://", "s3+http://", "s3+https://"]
            .iter()
            .any(|p| fnidx.starts_with(p));
        let e = fnidx
            .find(|c| c == '?' || (!s3 && c == '#'))
            .unwrap_or(fnidx.len());
        let p = fnidx[..e].rfind('/').map_or(0, |i| i + 1);
        let local = &fnidx[p..e];
        if stat_ok(local) {
            return Some(local.to_string());
        }
        // hopen(fnidx, "r") of a remote (mem:) name fails
        log.info(
            "idx_test_and_fetch",
            format!("Failed to open index file '{fnidx}'"),
        );
    }
    None
}

/// `fai_path(fa)` (htslib faidx.c:1077): the index named after `##idx##`; for a remote
/// reference the located `.fai`; otherwise `hts_idx_check_local`'s answer, building the
/// `.fai` (from `fa` itself, URL scheme and all) when that found none. `None` (logged) on
/// failure.
#[cfg(test)]
fn fai_path(
    fa: &str,
    log: &mut Log<'_>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> Option<String> {
    fai_path_errno(fa, log, stdin).0
}

/// [`fai_path`] and the `errno` it leaves: `hts_idx_check_local` asks `stat` for
/// `FA.csi` first, for every index type, so `ENOENT` stays behind unless that file exists
/// (found by the phase 5 differential: `view -T ... --write-index` to an uncompressed SAM
/// prints it in its `auto_index` message).
pub(crate) fn fai_path_errno(
    fa: &str,
    log: &mut Log<'_>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> (Option<String>, Option<Errno>) {
    if let Some(p) = fa.find(HTS_IDX_DELIM) {
        return (Some(fa[p + HTS_IDX_DELIM.len()..].to_string()), None);
    }
    if opaqs_hts::hfile::hisremote(fa) {
        return (fai_path_rest(fa, log, stdin), None);
    }
    let f = if let Some(r) = fa.strip_prefix("file://localhost/") {
        &fa[fa.len() - r.len() - 1..]
    } else if let Some(r) = fa.strip_prefix("file:///") {
        &fa[fa.len() - r.len() - 1..]
    } else {
        fa
    };
    let e = (!stat_ok(&format!("{f}.csi"))).then_some(Errno::NoEnt);
    (fai_path_rest(fa, log, stdin), e)
}

fn fai_path_rest(
    fa: &str,
    log: &mut Log<'_>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
) -> Option<String> {
    if opaqs_hts::hfile::hisremote(fa) {
        let r = locate_remote_index(fa, ".fai", log);
        if r.is_none() {
            log.error(
                "fai_path",
                format!("Failed to locate index file for remote reference file '{fa}'"),
            );
        }
        return r;
    }
    let (found, fai) = check_local_fai(fa, log);
    let fai = fai?;
    if found {
        return Some(fai);
    }
    let mut en = None;
    if opaqs_hts::faidx::fai_build3(fa, Some(&fai), None, Some(stdin), None, log, &mut en).is_err()
    {
        log.error(
            "fai_path",
            format!("Failed to build index file for reference file '{fa}'"),
        );
        return None;
    }
    Some(fai)
}

/// `main_samview`. `args[0]` is the program name (`argv[-1]` of the C function, which
/// `stringify_argv` puts first in the `@PG CL:`), `args[1]` the command name.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut log = Log::new(&mut *io.stderr);
    let mut s = Settings {
        subsam_frac: -1.0,
        subsam_seed_auto: true,
        count_rf: SAM_FLAG,
        ..Settings::default()
    };
    let mut ga = GlobalArgs::default();
    let mut is_header = false;
    let mut is_header_only = false;
    let mut ret = 0;
    let mut compress_level = -1;
    let mut has_index_file = false;
    let mut no_pg = false;
    let mut out_format: u8 = 0;
    let mut lopts = global_lopts([b'-', 0, b'O', 0, b'T', b'@']);
    let lo = |n: &'static str, h: HasArg, v: i32| LongOpt::new(n, h, v);
    lopts.extend([
        lo("add-flags", Required, longopt(b'a')),
        lo("bam", No, i32::from(b'b')),
        lo("count", No, i32::from(b'c')),
        lo("cram", No, i32::from(b'C')),
        lo("customised-index", No, i32::from(b'X')),
        lo("customized-index", No, i32::from(b'X')),
        lo("excl-flags", Required, i32::from(b'F')),
        lo("exclude-flags", Required, i32::from(b'F')),
        lo("excl-no-read-group", No, i32::from(b'n')),
        lo("excl-no-readgroup", No, i32::from(b'n')),
        lo("exclude-no-read-group", No, i32::from(b'n')),
        lo("exclude-no-readgroup", No, i32::from(b'n')),
        lo("expr", Required, i32::from(b'e')),
        lo("expression", Required, i32::from(b'e')),
        lo("fai-reference", Required, i32::from(b't')),
        lo("fast", No, i32::from(b'1')),
        lo("fetch-pairs", No, i32::from(b'P')),
        lo("header-only", No, i32::from(b'H')),
        lo("help", No, longopt(b'?')),
        lo("incl-flags", Required, longopt(b'g')),
        lo("include-flags", Required, longopt(b'g')),
        lo("rf", Required, longopt(b'g')),
        lo("keep-tag", Required, longopt(b'x')),
        lo("library", Required, i32::from(b'l')),
        lo("min-mapq", Required, i32::from(b'q')),
        lo("min-MQ", Required, i32::from(b'q')),
        lo("min-mq", Required, i32::from(b'q')),
        lo("min-qlen", Required, i32::from(b'm')),
        lo("no-header", No, longopt(b'H')),
        lo("no-PG", No, longopt(b'P')),
        lo("output", Required, i32::from(b'o')),
        lo("output-unselected", Required, i32::from(b'U')),
        lo("QNAME-file", Required, i32::from(b'N')),
        lo("qname-file", Required, i32::from(b'N')),
        lo("read-group", Required, i32::from(b'r')),
        lo("read-group-file", Required, i32::from(b'R')),
        lo("readgroup", Required, i32::from(b'r')),
        lo("readgroup-file", Required, i32::from(b'R')),
        lo("region-file", Required, longopt(b'L')),
        lo("regions-file", Required, longopt(b'L')),
        lo("remove-B", No, i32::from(b'B')),
        lo("remove-flags", Required, longopt(b'r')),
        lo("remove-tag", Required, i32::from(b'x')),
        lo("require-flags", Required, i32::from(b'f')),
        lo("save-counts", Required, longopt(b'c')),
        lo("subsample", Required, longopt(b's')),
        lo("subsample-seed", Required, longopt(b'S')),
        lo("tag", Required, i32::from(b'd')),
        lo("tag-file", Required, i32::from(b'D')),
        lo("target-file", Required, i32::from(b'L')),
        lo("targets-file", Required, i32::from(b'L')),
        lo("uncompressed", No, i32::from(b'u')),
        lo("unmap", No, i32::from(b'p')),
        lo("unoutput", Required, i32::from(b'U')),
        lo("use-index", No, i32::from(b'M')),
        lo("with-header", No, i32::from(b'h')),
        lo("sanitize", Required, i32::from(b'z')),
        lo("remove-ur", No, longopt(b'U')),
    ]);
    // print_error / print_error_errno before any htsFile is open: fflush(stdout) only
    macro_rules! perr0 {
        ($msg:expr) => {{
            let mut sh = Sh(&stdout_cell);
            crate::util::print_error(&mut sh, log.err(), "view", ($msg).as_bytes());
        }};
    }
    if argv.len() == 1 && io.stdin_is_tty {
        let mut sh = Sh(&stdout_cell);
        usage(&mut sh, false);
        return 0;
    }
    let mut g = Getopt::new(
        argv,
        "SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n",
        &lopts,
        io.posixly_correct,
    );
    // opterr = 0: getopt prints nothing itself
    let mut quiet = std::io::sink();
    let mut early_end = false;
    loop {
        let c = g.next(&mut quiet);
        if c == END {
            break;
        }
        let optarg = g.optarg.clone().unwrap_or_default();
        let oa = optarg.as_str();
        let flag_opt = |name: &str| -> Result<i32, ()> {
            let f = str2flag(name);
            if f < 0 { Err(()) } else { Ok(f) }
        };
        s.count_rf |= count_rf_bits(c, oa);
        if c == 0x65 {
            s.count_rf = i32::MAX; // no way to know what we need
        }
        match c {
            0x73 => {
                // 's'
                let b = oa.as_bytes();
                if b.len() >= 4 && b[..4].eq_ignore_ascii_case(b"auto") && b.get(4) == Some(&b'.') {
                    s.subsam_seed = 0;
                    s.subsam_seed_auto = true;
                    let (v, e) = opaqs_hts::sam::strtod(b, 4);
                    s.subsam_frac = v;
                    if e < b.len() {
                        ret = 1;
                    }
                } else {
                    let (v, e) = strtol(b, 10);
                    s.subsam_seed = v as u32;
                    if b.get(e) == Some(&b'.') {
                        let (f, e2) = opaqs_hts::sam::strtod(b, e);
                        s.subsam_frac = f;
                        if e2 < b.len() {
                            ret = 1;
                        }
                    } else {
                        ret = 1;
                    }
                    if ret == 0 {
                        s.subsam_seed_auto = false;
                    }
                }
                if ret == 1 {
                    perr0!(format!("Incorrect sampling argument \"{oa}\""));
                    early_end = true;
                    break;
                }
            }
            c if c == longopt(b's') => {
                let b = oa.as_bytes();
                let (v, e) = opaqs_hts::sam::strtod(b, 0);
                s.subsam_frac = v;
                if e < b.len() || outside_unit_interval(v) {
                    perr0!(format!("Incorrect sampling argument \"{oa}\""));
                    early_end = true;
                    break;
                }
            }
            c if c == longopt(b'S') => {
                if oa.eq_ignore_ascii_case("auto") {
                    s.subsam_seed = 0;
                    s.subsam_seed_auto = true;
                } else {
                    // parse_long_value(optarg, &temp_value, 0): strtol with errno
                    let Some(v) = crate::sam_opts::parse_long_value(oa, 0) else {
                        perr0!(format!("Incorrect seed argument \"{oa}\""));
                        early_end = true;
                        break;
                    };
                    // settings.subsam_seed (uint32_t) = temp_value (long): truncation
                    s.subsam_seed = v as u32;
                    s.subsam_seed_auto = false;
                }
            }
            0x6d => match parse_int_value(oa) {
                // 'm'
                Some(v) => s.min_qlen = v,
                None => {
                    perr0!(format!("Incorrect min_qlen \"{oa}\""));
                    // ledger D17 (au): C says so, writes nothing and ends with 0
                    ret = 1;
                    early_end = true;
                    break;
                }
            },
            0x63 => s.is_count = true,
            c if c == longopt(b'c') => s.fn_counts = Some(oa.to_string()),
            0x53 => {}
            0x62 => out_format = b'b',
            0x43 => out_format = b'c',
            0x74 => s.fn_fai = Some(oa.to_string()),
            0x68 => is_header = true,
            0x48 => is_header_only = true,
            c if c == longopt(b'H') => {
                is_header = false;
                is_header_only = false;
            }
            0x6f => s.fn_out = Some(oa.to_string()),
            0x55 => s.fn_un_out = Some(oa.to_string()),
            0x58 => has_index_file = true,
            0x66 | 0x46 | 0x47 => match flag_opt(oa) {
                Ok(f) => match c {
                    0x66 => s.flag_on |= f,
                    0x46 => s.flag_off |= f,
                    _ => s.flag_alloff |= f,
                },
                Err(()) => {
                    perr0!(format!("Unknown flag '{oa}'"));
                    ret = 1;
                    early_end = true;
                    break;
                }
            },
            c if c == longopt(b'g') || c == longopt(b'r') || c == longopt(b'a') => {
                match flag_opt(oa) {
                    Ok(f) => {
                        if c == longopt(b'g') {
                            s.flag_anyon |= f;
                        } else if c == longopt(b'r') {
                            s.remove_flag |= f;
                        } else {
                            s.add_flag |= f;
                        }
                    }
                    Err(()) => {
                        perr0!(format!("Unknown flag '{oa}'"));
                        ret = 1;
                        early_end = true;
                        break;
                    }
                }
            }
            0x71 => match parse_int_value(oa) {
                // 'q'
                Some(v) => s.min_mapq = v,
                None => {
                    perr0!(format!("Incorrect min_mapQ \"{oa}\""));
                    // ledger D17 (au): C says so, writes nothing and ends with 0
                    ret = 1;
                    early_end = true;
                    break;
                }
            },
            0x75 => compress_level = 0,
            0x31 => compress_level = 1,
            0x6c => s.library = Some(oa.as_bytes().to_vec()),
            0x70 => s.unmap = true,
            0x50 => {
                s.fetch_pairs = true;
                s.multi_region = true;
            }
            0x7a => {
                let mut sh = Sh(&stdout_cell);
                s.sanitize =
                    crate::sanitize::bam_sanitize_options(&mut sh, log.err(), oa.as_bytes());
                if s.sanitize < 0 {
                    ret = 1;
                    early_end = true;
                    break;
                }
            }
            c if c == longopt(b'L') || c == i32::from(b'L') => {
                if c == longopt(b'L') {
                    s.multi_region = true;
                }
                let r = bed_read(oa, Some(io.stdin.reborrow()), &mut log);
                if oa == "-" {
                    // bed_read's gzclose closed fd 0: a later "-" input reads EBADF
                    io.stdin = opaqs_hts::hfile::StdinSource::Closed;
                    io.stdin_is_tty = false;
                }
                match r {
                    Ok(b) => s.bed = Some(b),
                    Err(BedReadError::Errno(e)) => {
                        let mut sh = Sh(&stdout_cell);
                        crate::util::print_error_errno(
                            &mut sh,
                            log.err(),
                            "view",
                            format!("Could not read file \"{oa}\"").as_bytes(),
                            e,
                        );
                        ret = 1;
                        early_end = true;
                        break;
                    }
                }
            }
            0x72 => {
                // 'r': add_read_group_single
                if s.rghash.is_some() && s.rghash_discard {
                    perr0!(
                        "cannot mix include and exclude read-group files in the same command line"
                            .to_string()
                    );
                    ret = 1;
                    early_end = true;
                    break;
                }
                s.rghash_discard = false;
                let v = oa.as_bytes();
                s.rghash
                    .get_or_insert_with(HashSet::new)
                    .insert(v[..v.iter().position(|&x| x == 0).unwrap_or(v.len())].to_vec());
            }
            0x52 | 0x4e => {
                // 'R' read groups file, 'N' read names file
                let neg = oa.starts_with('^');
                let (hash, discard) = if c == 0x52 {
                    (&mut s.rghash, &mut s.rghash_discard)
                } else {
                    (&mut s.rnhash, &mut s.rnhash_discard)
                };
                if hash.is_some() && ((!*discard && neg) || (*discard && !neg)) {
                    let what = if c == 0x52 { "read-group" } else { "read-name" };
                    perr0!(format!(
                        "cannot mix include and exclude {what} files in the same command line"
                    ));
                    ret = 1;
                    early_end = true;
                    break;
                }
                *discard = neg;
                let set = hash.get_or_insert_with(HashSet::new);
                let mut sh = Sh(&stdout_cell);
                if populate_lookup(&mut sh, &mut log, set, &oa[usize::from(neg)..]) != 0 {
                    ret = 1;
                    early_end = true;
                    break;
                }
            }
            0x6e => s.exclude_no_rg = true,
            0x64 | 0x44 => {
                // 'd' tag[:value], 'D' tag:file
                let b = oa.as_bytes();
                let bad = if c == 0x64 {
                    b.len() < 2 || (b.len() > 2 && b[2] != b':')
                } else {
                    b.len() < 4 || (b[2] != b':' && b[2] != b';')
                };
                if bad {
                    let what = if c == 0x64 { "tag:value" } else { "tag:file" };
                    perr0!(format!("Invalid \"{what}\" option: \"{oa}\""));
                    ret = 1;
                    early_end = true;
                    break;
                }
                if let Some(t) = s.tag {
                    if t[0] != b[0] || t[1] != b[1] {
                        perr0!(format!(
                            "Different tag \"{}\" was specified before: \"{oa}\"",
                            String::from_utf8_lossy(&t)
                        ));
                        ret = 1;
                        early_end = true;
                        break;
                    }
                } else {
                    s.tag = Some([b[0], b[1]]);
                }
                if c == 0x64 {
                    if b.len() > 3 {
                        let v = &b[3..];
                        s.tvhash.get_or_insert_with(HashSet::new).insert(
                            v[..v.iter().position(|&x| x == 0).unwrap_or(v.len())].to_vec(),
                        );
                    }
                } else {
                    let set = s.tvhash.get_or_insert_with(HashSet::new);
                    let mut sh = Sh(&stdout_cell);
                    if populate_lookup(&mut sh, &mut log, set, &oa[3..]) != 0 {
                        ret = 1;
                        early_end = true;
                        break;
                    }
                }
            }
            c if c == longopt(b'?') => {
                let mut sh = Sh(&stdout_cell);
                usage(&mut sh, true);
                return 0;
            }
            0x3f => {
                if g.optopt == i32::from(b'?') {
                    let mut sh = Sh(&stdout_cell);
                    usage(&mut sh, true);
                    return 0;
                }
                if g.optopt != 0 {
                    let ch = (g.optopt & 0xff) as u8;
                    let mut m = b"invalid option -- '".to_vec();
                    m.push(ch);
                    m.push(b'\'');
                    let mut sh = Sh(&stdout_cell);
                    crate::util::print_error(&mut sh, log.err(), "view", &m);
                } else {
                    let a = g.argv();
                    if g.optind > 0 && a.get(g.optind - 1).is_some_and(|x| x.starts_with("--")) {
                        let m = format!("unrecognised option '{}'", a[g.optind - 1]);
                        perr0!(m);
                    }
                }
                usage(log.err(), false);
                return 1;
            }
            0x42 => s.remove_b = true,
            0x4d => s.multi_region = true,
            c if c == longopt(b'P') => no_pg = true,
            0x65 => s.filter = Some(HtsFilter::new(oa.as_bytes())),
            0x78 => {
                let r = if let Some(rest) = oa.strip_prefix('^') {
                    parse_aux_list(&mut s.keep_tag, rest.as_bytes(), &mut log)
                } else {
                    parse_aux_list(&mut s.remove_tag, oa.as_bytes(), &mut log)
                };
                if r != 0 {
                    usage(log.err(), false);
                    return 1;
                }
            }
            c if c == longopt(b'x') => {
                if parse_aux_list(&mut s.keep_tag, oa.as_bytes(), &mut log) != 0 {
                    usage(log.err(), false);
                    return 1;
                }
            }
            c if c == longopt(b'U') => s.remove_ur = true,
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) != 0 {
                    usage(log.err(), false);
                    return 1;
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    // getopt permutes argv in place; the @PG CL: shows it that way
    let permuted: Vec<String> = g.argv().to_vec();
    let run_end = |s: Settings, ret: i32, log: &mut Log<'_>| -> i32 {
        // view_end with nothing open
        let mut ret = ret;
        // the count goes to C stdio (buffered until exit), so it is written last
        let mut stdio_line = None;
        if s.is_count && ret == 0 {
            let line = format!("{}\n", s.count);
            match &s.fn_out {
                // C: fprintf(fp_out, ...) with fp_out still NULL (the file is opened only
                // after the header): a crash; refused here (ledger D4)
                Some(_) => {
                    let _ = log.err().write_all(D4_COUNT_FILE.as_bytes());
                    return 1;
                }
                None => stdio_line = Some(line),
            }
        }
        if let Some(f) = &s.fn_counts
            && ret == 0
        {
            let text = "{\n    \"records_processed\" : 0,\n    \"records_filter_accepted\" : 0,\n    \"records_filter_rejected\" : 0\n}\n".to_string();
            // write_counts_to_file: hopen(fn_counts, "w"), hwrite, hclose
            let mut sh = Sh(&stdout_cell);
            let stdout: &mut dyn Write = &mut sh;
            let cap = crate::util::stdout_hfile_capacity();
            let r = match opaqs_hts::hfile::hopen_w(f, Some((stdout, cap)), log) {
                Err(e) => Err((e, "failed to open")),
                Ok(mut h) => match h.hwrite(text.as_bytes()) {
                    Err(e) => Err((e, "failed to write to")),
                    Ok(_) => h.close().map_err(|e| (e, "error on closing")),
                },
            };
            if let Err((e, what)) = r {
                // print_error: fflush(stdout) first
                if let Some(l) = stdio_line.take() {
                    let _ = stdout_cell.borrow_mut().write_all(l.as_bytes());
                }
                let mut sh = Sh(&stdout_cell);
                crate::util::print_error_errno(
                    &mut sh,
                    log.err(),
                    "view",
                    format!("{what} \"{f}\"").as_bytes(),
                    Some(e),
                );
                ret = 1;
            }
        }
        if let Some(l) = stdio_line {
            let _ = stdout_cell.borrow_mut().write_all(l.as_bytes());
        }
        ret
    };
    if early_end {
        return run_end(s, ret, &mut log);
    }
    if s.is_count && s.fetch_pairs {
        perr0!("The options -P and -c cannot be combined\n".to_string());
        return run_end(s, 1, &mut log);
    }
    let mut fai_errno: Option<Errno> = None;
    if s.fn_fai.is_none()
        && let Some(r) = ga.reference.clone()
    {
        let (f, e) = fai_path_errno(&r, &mut log, io.stdin.reborrow());
        s.fn_fai = f;
        fai_errno = e;
    }
    if is_header_only {
        is_header = true;
    }
    // output modes: "w" + the format letters from the file name
    let mut out_mode: Vec<u8> = b"w".to_vec();
    let mut out_un_mode: Vec<u8> = b"w".to_vec();
    if let Some(f) = &s.fn_out
        && let Some(m) = sam_open_mode(f)
    {
        out_mode.extend_from_slice(m.as_bytes());
    }
    if let Some(f) = &s.fn_un_out
        && let Some(m) = sam_open_mode(f)
    {
        out_un_mode.extend_from_slice(m.as_bytes());
    }
    if out_format == 0 && compress_level >= 0 {
        if compress_level == 0
            && (out_mode.last() == Some(&b'z') || out_un_mode.last() == Some(&b'z'))
        {
            let _ = log
                .err()
                .write_all(b"[view] Warning option -u ignored due to filename suffix\n");
        }
        if out_mode.len() < 2 && !is_sam(s.fn_out.as_deref()) {
            out_mode.push(b'b');
        }
        if out_un_mode.len() < 2 && !is_sam(s.fn_un_out.as_deref()) {
            out_un_mode.push(b'b');
        }
    } else if out_format != 0 {
        for m in [&mut out_mode, &mut out_un_mode] {
            if m.len() < 2 {
                m.push(out_format);
            } else {
                m[1] = out_format;
            }
        }
    }
    if compress_level >= 0 {
        let d = b'0' + compress_level as u8;
        out_mode.push(d);
        out_un_mode.push(d);
    }
    if operands.is_empty() && io.stdin_is_tty {
        perr0!("No input provided or missing option argument.".to_string());
        usage(log.err(), false);
        return 1;
    }
    s.fn_in = operands.first().cloned().unwrap_or_else(|| "-".to_string());
    let opened = super::sam_open_in_after(&s.fn_in, &ga, io.stdin.reborrow(), fai_errno, &mut log);
    let mut inp = match opened {
        Ok(f) => f,
        Err(e) => {
            let m = format!("failed to open \"{}\" for reading", s.fn_in);
            let mut sh = Sh(&stdout_cell);
            crate::util::print_error_errno(&mut sh, log.err(), "view", m.as_bytes(), Some(e));
            return run_end(s, 1, &mut log);
        }
    };
    if let Some(f) = s.fn_fai.clone()
        && super::set_fai_filename(&mut inp, &f, &mut log).is_err()
    {
        let _ = log
            .err()
            .write_all(format!("[main_samview] failed to use reference \"{f}\".\n").as_bytes());
        let fn_in = s.fn_in.clone();
        let mut r = run_end(s, 1, &mut log);
        if inp.close_status() < 0 {
            perr0!(format!("error closing \"{fn_in}\": -1"));
            r = 1;
        }
        return r;
    }
    // CRAM: "EOF marker is absent" comes from hts_close, by the reader's last state (a
    // region query can leave the end of the file behind)
    inp.defer_eof_warning();
    let Ok(mut hdr) = inp.hdr_read(&mut log) else {
        let _ = log.err().write_all(
            format!(
                "[main_samview] fail to read the header from \"{}\".\n",
                s.fn_in
            )
            .as_bytes(),
        );
        let fn_in = s.fn_in.clone();
        let mut r = run_end(s, 1, &mut log);
        if inp.close_status() < 0 {
            perr0!(format!("error closing \"{fn_in}\": -1"));
            r = 1;
        }
        return r;
    };
    let hdr_errno = inp.errno();
    let mut ret = 0;
    if let Some(rg) = &s.rghash {
        let _ = hdr.remove_rg_except(rg, &mut log);
    }
    if s.remove_ur && hdr.remove_tag_all(b"SQ", b"UR", &mut log).is_err() {
        let _ = log
            .err()
            .write_all(b"[main_samview] unable to remove UR tags from input.\n");
        ret = 1;
    }
    let stdout_cap = crate::util::stdout_hfile_capacity();
    let mut sh_out = Sh(&stdout_cell);
    let mut sh_un = Sh(&stdout_cell);
    let mut run = Run {
        s,
        hdr,
        inp,
        out: None,
        un_out: None,
        autoflush: Autoflush::None,
        stdout: &stdout_cell,
        log: &mut log,
        // what fai_path's stat calls and the header read (ESPIPE of the EOF check of a BAM
        // read from a pipe) left behind
        errno: hdr_errno.or(fai_errno),
        stdio_pending: Vec::new(),
        refused: false,
    };
    let mut count_file: Option<std::fs::File> = None;
    let mut d4_refused = false;
    'main: {
        if ret != 0 {
            break 'main;
        }
        if run.s.subsam_frac > 0.0 {
            if run.s.subsam_seed_auto
                && let Some(t) = run.hdr.str()
            {
                run.s.subsam_seed = opaqs_hts::khash::fnv1a_hash_string(t);
            }
            let mut co = b"Sub-sampled fraction=".to_vec();
            opaqs_hts::kstring::put_g(run.s.subsam_frac, &mut co);
            co.extend_from_slice(format!(" seed={}", run.s.subsam_seed).as_bytes());
            if run.hdr.add_co(&co, run.log).is_err() {
                run.perr("view", b"failed to add subsample @CO header line", None);
                ret = 1;
                break 'main;
            }
        }
        if run.s.subsam_seed != 0 {
            run.s.subsam_seed = first_rand(run.s.subsam_seed);
        }
        let ofmt = OutFmt {
            format: ga.out.format.clone(),
            bgzf: ga.out.bgzf
                || ga.out.format == "sam.gz"
                || ga.out.format == "bam"
                || ga.out.format == "bcf"
                || ga.out.format == "fastq.gz"
                || ga.out.format == "fq.gz"
                || ga.out.format == "fasta.gz"
                || ga.out.format == "fa.gz",
            specific: ga
                .out
                .specific
                .iter()
                .map(|o| (o.key.clone(), o.val.clone()))
                .collect(),
            pool: ga.pool().cloned(),
        };
        let fmt_forces_header = !matches!(ga.out.format.as_str(), "" | "sam" | "sam.gz");
        // ledger D17 (f): an output, its index or the counts file that is a file still to be
        // read would be cut first (the BED and name lists are in memory by now)
        let mut ins: Vec<&str> = vec![&run.s.fn_in];
        if has_index_file {
            ins.extend(operands.get(1).map(String::as_str));
        }
        ins.extend(ga.reference.as_deref());
        ins.extend(run.s.fn_fai.as_deref());
        let refused = [&run.s.fn_out, &run.s.fn_un_out]
            .into_iter()
            .flatten()
            .find_map(|o| crate::util::refuse_output(o, ga.write_index, &ins))
            .or_else(|| crate::util::refuse_output(run.s.fn_counts.as_deref()?, false, &ins));
        if let Some(m) = refused {
            run.perr("view", &m, None);
            ret = 1;
            break 'main;
        }
        // ledger D17 (q): of two outputs in one file one is lost, and a stream with another one
        // in the middle cannot be read
        {
            let s = &run.s;
            let main = s.fn_out.as_deref().unwrap_or("-");
            let un = s.fn_un_out.as_deref().filter(|_| !s.is_count);
            let records: Vec<&str> = std::iter::once(main).chain(un).collect();
            let counts = s.fn_counts.as_deref();
            let others: Vec<&str> = counts.into_iter().collect();
            let m = if let Some((a, b)) =
                crate::util::outputs_that_are_one_file(&records, ga.write_index, &others)
            {
                Some(crate::util::same_outputs_message(&a, &b))
            } else if counts == Some("-") && !s.is_count && records.contains(&"-") {
                Some(
                    b"the records and the counts are both written to standard output (samtools 1.25 \
writes the counts into the records); refused"
                        .to_vec(),
                )
            } else if main == "-" && un == Some("-") {
                Some(
                    b"the selected and the unselected records are both written to standard output \
(samtools 1.25 writes the two streams into each other, in the middle of a line or a block); refused"
                        .to_vec(),
                )
            } else {
                None
            };
            if let Some(m) = m {
                run.perr("view", &m, None);
                ret = 1;
                break 'main;
            }
        }
        if run.s.is_count {
            if let Some(f) = run.s.fn_out.clone() {
                match opaqs_hts::hfile::create_file(std::path::Path::new(&f)) {
                    Ok(fp) => count_file = Some(fp),
                    Err(e) => {
                        run.perr("view", format!("can't create \"{f}\"").as_bytes(), Some(e));
                        ret = 1;
                        break 'main;
                    }
                }
            }
            run.s.unmap = false;
        } else {
            let fname = run.s.fn_out.clone().unwrap_or_else(|| "-".to_string());
            let mode = String::from_utf8_lossy(&out_mode).into_owned();
            match SamOut::open(&fname, &mode, &ofmt, Some(&mut sh_out), stdout_cap, run.log) {
                Ok(o) => run.out = Some(o),
                Err(e) => {
                    let what = run
                        .s
                        .fn_out
                        .clone()
                        .unwrap_or_else(|| "standard output".into());
                    let OpenOutError::Errno(en) = e;
                    run.perr(
                        "view",
                        format!("failed to open \"{what}\" for writing").as_bytes(),
                        en,
                    );
                    ret = 1;
                    break 'main;
                }
            }
            if let Some(f) = run.s.fn_fai.clone()
                && let Some(o) = &mut run.out
                && o.set_fai_filename(&f, run.log).is_err()
            {
                let _ = run.log.err().write_all(
                    format!(
                        "[main_samview] failed to use reference \"{f}\".
"
                    )
                    .as_bytes(),
                );
                ret = 1;
                break 'main;
            }
            if run.s.fn_out.as_deref().is_none_or(|f| f == "-") {
                run.autoflush = Autoflush::Out;
            }
            if !no_pg {
                // stringify_argv(argc+1, argv-1): tabs become spaces
                let mut parts = vec![args[0].clone()];
                parts.extend(permuted.iter().cloned());
                let cl = parts.join(" ").replace('\t', " ");
                let vn = crate::VERSION;
                if run
                    .hdr
                    .add_pg(
                        b"OpaqsRustySamtools",
                        &[(b"VN", vn.as_bytes()), (b"CL", cl.as_bytes())],
                        run.log,
                    )
                    .is_err()
                {
                    run.perr("view", b"failed to add PG line to the header", None);
                    ret = 1;
                    break 'main;
                }
            }
            if run.s.remove_ur
                && let Some(o) = &mut run.out
            {
                // stop cram from writing out any UR tags
                o.set_remove_ur();
            }
            let mode_letter = out_mode.get(1).copied().unwrap_or(0);
            if (ga.write_index
                || is_header
                || mode_letter == b'b'
                || mode_letter == b'c'
                || fmt_forces_header)
                && let Some(o) = &mut run.out
                && o.hdr_write_log(&run.hdr, run.log).is_err()
            {
                let _ = run
                    .log
                    .err()
                    .write_all(b"[main_samview] failed to write the SAM header\n");
                ret = 1;
                break 'main;
            }
            if ga.write_index && !auto_index(&mut run, false) {
                ret = 1;
                break 'main;
            }
            if let Some(f) = run.s.fn_un_out.clone() {
                let mode = String::from_utf8_lossy(&out_un_mode).into_owned();
                match SamOut::open(&f, &mode, &ofmt, Some(&mut sh_un), stdout_cap, run.log) {
                    Ok(o) => run.un_out = Some(o),
                    Err(e) => {
                        let OpenOutError::Errno(en) = e;
                        run.perr(
                            "view",
                            format!("failed to open \"{f}\" for writing").as_bytes(),
                            en,
                        );
                        ret = 1;
                        break 'main;
                    }
                }
                // ledger D17 (q): two handles on one regular file overwrite each other's records
                let main = run.s.fn_out.clone().unwrap_or_default();
                let id = crate::util::regular_identity(&main);
                if id.is_some() && id == crate::util::regular_identity(&f) {
                    let m = crate::util::same_outputs_message(&main, &f);
                    run.perr("view", &m, None);
                    ret = 1;
                    break 'main;
                }
                if let Some(fai) = run.s.fn_fai.clone()
                    && let Some(o) = &mut run.un_out
                    && o.set_fai_filename(&fai, run.log).is_err()
                {
                    let _ = run.log.err().write_all(
                        format!(
                            "[main_samview] failed to use reference \"{fai}\".
"
                        )
                        .as_bytes(),
                    );
                    ret = 1;
                    break 'main;
                }
                if f == "-" {
                    run.autoflush = Autoflush::UnOut;
                }
                let letter = out_un_mode.get(1).copied().unwrap_or(0);
                if (ga.write_index
                    || is_header
                    || letter == b'b'
                    || letter == b'c'
                    || fmt_forces_header)
                    && let Some(o) = &mut run.un_out
                    && o.hdr_write_log(&run.hdr, run.log).is_err()
                {
                    let _ = run
                        .log
                        .err()
                        .write_all(b"[main_samview] failed to write the SAM header\n");
                    ret = 1;
                    break 'main;
                }
                if ga.write_index && !auto_index(&mut run, true) {
                    ret = 1;
                    break 'main;
                }
            }
        }
        if is_header_only {
            break 'main;
        }
        // regions and the index
        let nops = operands.len();
        let mut regs: Vec<String> = Vec::new();
        if has_index_file && nops >= 2 {
            regs = operands[2..].to_vec();
            run.s.fn_idx_in = Some(operands[1].clone());
        } else if !has_index_file && nops > 1 {
            regs = operands[1..].to_vec();
        } else if has_index_file && nops < 2 {
            run.perr(
                "view",
                b"Incorrect number of arguments for -X option. Aborting.",
                None,
            );
            ret = 1;
            break 'main;
        }
        let mut idx = None;
        if run.s.fn_idx_in.is_some() || !regs.is_empty() || run.s.multi_region {
            let fi = run.s.fn_in.clone();
            let (loaded, e) = opaqs_hts::index::sam_index_load_fp(
                &mut run.inp,
                &fi,
                run.s.fn_idx_in.as_deref(),
                false,
                run.log,
            );
            // the index search's failed stat() calls leave errno behind
            if e.is_some() {
                run.errno = e;
            }
            match loaded {
                Some(i) => idx = Some(i),
                None => {
                    run.perr(
                        "view",
                        b"Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.",
                        None,
                    );
                    ret = 1;
                    break 'main;
                }
            }
        }
        if !regs.is_empty() {
            run.s.count_rf |= SAM_POS | SAM_RNAME | SAM_CIGAR;
        }
        if run.s.is_count && run.inp.filter.is_none() {
            // won't fail, but also wouldn't matter if it did (sam_view.c:1546). Not with an input
            // filter: C forgets that it may look at any field (ledger D17, `cram_fields_no_md`)
            let rf = run.s.count_rf;
            let _ = run
                .inp
                .set_cram_opt("required_fields", i64::from(rf), b"", run.log);
        }
        if run.s.fetch_pairs {
            let ix = idx.take().unwrap_or_else(opaqs_hts::index::Index::empty);
            ret = match multi_region_init(&mut run, &regs, &ix) {
                Some(it) => fetch_pairs(&mut run, it, &ix),
                None => 1,
            };
            if ret != 0 {
                break 'main;
            }
        } else if run.s.multi_region {
            let ix = idx.take().unwrap_or_else(opaqs_hts::index::Index::empty);
            ret = match multi_region_init(&mut run, &regs, &ix) {
                Some(mut it) => run.multi_region_view(&mut it),
                None => 1,
            };
            if ret != 0 {
                break 'main;
            }
        } else if idx.is_none() || regs.is_empty() {
            ret = run.stream_view();
            if ret != 0 {
                break 'main;
            }
        } else {
            let ix = idx.take().unwrap_or_else(opaqs_hts::index::Index::empty);
            for r in &regs {
                let Some(mut it) =
                    sam_itr_querys_fp(&ix, &mut run.inp, &mut run.hdr, r.as_bytes(), run.log)
                else {
                    let _ = run.log.err().write_all(
                        format!("[main_samview] region \"{r}\" specifies an invalid region or unknown reference. Continue anyway.\n").as_bytes(),
                    );
                    continue;
                };
                ret = run.multi_region_view(&mut it);
                if ret != 0 {
                    break 'main;
                }
            }
        }
        if ga.write_index && run.out.is_none() {
            // C: sam_idx_save(settings.out) with no output in count mode: a crash; refused
            // here (ledger D4)
            let _ = run.log.err().write_all(D4_COUNT_INDEX.as_bytes());
            ret = 1;
            d4_refused = true;
        } else if ga.write_index {
            for un in [false, true] {
                let w = if un { &mut run.un_out } else { &mut run.out };
                let Some(o) = w.as_mut() else { continue };
                if let Err(e) = o.idx_save(run.log) {
                    run.perr("view", b"writing index failed", e);
                    ret = 1;
                }
            }
        }
    }
    // view_end
    if d4_refused {
        return 1;
    }
    // fprintf(fp_out, ...) only fills fp_out's stdio buffer: the bytes reach the file at
    // fclose(fp_out), after --save-counts has written and closed its own file and after the
    // other files are closed; fp_out's offset is still 0 then (a same-named counts file
    // keeps the JSON bytes after the count line)
    let mut count_pending: Option<String> = None;
    if run.s.is_count && ret == 0 {
        let line = format!("{}\n", run.s.count);
        if count_file.is_some() {
            count_pending = Some(line);
        } else {
            run.stdio_pending.extend_from_slice(line.as_bytes());
        }
    }
    if let Some(f) = run.s.fn_counts.clone()
        && ret == 0
        && write_counts(&mut run, &f) < 0
    {
        ret = 1;
    }
    // close files: the input, the output, the unselected output
    let fn_in = run.s.fn_in.clone();
    run.inp.close_eof_warning(run.log);
    if run.inp.close_status() < 0 {
        run.perr(
            "view",
            format!("error closing \"{fn_in}\": -1").as_bytes(),
            None,
        );
        ret = 1;
    }
    if let Some(o) = run.out.take() {
        if run.autoflush == Autoflush::Out {
            run.autoflush = Autoflush::None;
        }
        if o.close_log(run.log) < 0 {
            let m = match &run.s.fn_out {
                Some(f) => format!("error closing \"{f}\": -1"),
                None => "error closing standard output: -1".to_string(),
            };
            run.perr("view", m.as_bytes(), None);
            ret = 1;
        }
    }
    if let Some(o) = run.un_out.take() {
        if run.autoflush == Autoflush::UnOut {
            run.autoflush = Autoflush::None;
        }
        if o.close_log(run.log) < 0 {
            let f = run.s.fn_un_out.clone().unwrap_or_default();
            run.perr(
                "view",
                format!("error closing \"{f}\": -1").as_bytes(),
                None,
            );
            ret = 1;
        }
    }
    // fclose(fp_out): C ignores its result; a lost count is still reported here (ledger D11)
    if let Some(mut f) = count_file.take()
        && let Some(line) = count_pending
        && let Err(e) = f.write_all(line.as_bytes())
    {
        let fo = run.s.fn_out.clone().unwrap_or_default();
        run.perr(
            "view",
            format!("writing to \"{fo}\" failed").as_bytes(),
            Some(Errno::from_io(&e)),
        );
        ret = 1;
    }
    // exit(): the stdio buffer of stdout is flushed last
    let pending = std::mem::take(&mut run.stdio_pending);
    let _ = stdout_cell.borrow_mut().write_all(&pending);
    ret
}

/// `auto_index(fp, fn, header)` for the main (`un = false`) or the unselected output:
/// false when it fails (reported where C reports it).
#[allow(clippy::case_sensitive_file_extension_comparisons)] // C strcmp
fn auto_index(run: &mut Run<'_, '_, '_>, un: bool) -> bool {
    let f = if un {
        run.s.fn_un_out.clone()
    } else {
        run.s.fn_out.clone()
    };
    let Some(f) = f.filter(|f| !f.is_empty() && f != "-") else {
        return false;
    };
    let mut min_shift = 14;
    let fn_idx = match f.find(HTS_IDX_DELIM) {
        Some(p) => {
            let i = f[p + HTS_IDX_DELIM.len()..].to_string();
            if i.len() >= 4 && i.ends_with(".bai") {
                min_shift = 0;
            }
            i
        }
        // idx_suffix(fp): "csi" for SAM and BAM, "crai" for CRAM, NULL (no message) for
        // anything else
        None => {
            let w = if un { &run.un_out } else { &run.out };
            let kind = w.as_ref().map(|o| o.kind);
            if matches!(kind, Some(OutKind::Fastx | OutKind::Other)) {
                return false;
            }
            if kind == Some(OutKind::Cram) {
                format!("{f}.crai")
            } else {
                format!("{f}.csi")
            }
        }
    };
    let w = if un { &mut run.un_out } else { &mut run.out };
    let Some(o) = w.as_mut() else { return false };
    if o.idx_init(&run.hdr, min_shift, &fn_idx, run.log) < 0 {
        // sam_idx_init sets no errno for BAM and SAM (the one left behind is printed); a
        // CRAM index leaves the errno of its open
        if let Some(e) = o.errno_event.take() {
            run.errno = Some(e);
        }
        let e = run.errno;
        run.perr(
            "auto_index",
            format!("failed to open index \"{fn_idx}\" for writing").as_bytes(),
            e,
        );
        return false;
    }
    true
}

/// The `settings.count_rf` bits an option adds (sam_view.c:999-1221). C has none for `-n`, so
/// that `view -c -n` of a CRAM counts 0 (ledger D17 (ag)).
fn count_rf_bits(c: i32, oa: &str) -> i32 {
    let b = oa.as_bytes();
    match c {
        0x73 | 0x4e => SAM_QNAME,
        0x6d => SAM_SEQ,
        0x66 | 0x46 | 0x47 => SAM_FLAG | SAM_RNEXT,
        0x71 => SAM_MAPQ,
        0x6c | 0x72 | 0x52 | 0x6e => SAM_RGAUX,
        0x4c => SAM_POS | SAM_RNAME | SAM_CIGAR,
        0x64 | 0x44 if b.len() >= 2 => match &b[..2] {
            b"NM" | b"MD" => SAM_AUX | SAM_SEQ,
            b"RG" => SAM_RGAUX,
            _ => SAM_AUX,
        },
        c if c == longopt(b's') => SAM_QNAME,
        c if c == longopt(b'g') => SAM_FLAG | SAM_RNEXT,
        c if c == longopt(b'L') => SAM_POS | SAM_RNAME | SAM_CIGAR,
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// glibc rand() after srand(1) is 1804289383, after srand(2) 1505335290 (the values
    /// every glibc program prints).
    #[test]
    fn srand_rand_follows_glibc() {
        assert_eq!(first_rand(1), 1_804_289_383);
        assert_eq!(first_rand(0), 1_804_289_383);
        assert_eq!(first_rand(2), 1_505_335_290);
    }

    /// B8: `fai_path` as htslib's: `hts_idx_check_local` looks for a `.csi` first (and
    /// returns it as the index), a remote (`mem:`) reference is located, not built.
    #[test]
    fn fai_path_follows_htslib() {
        let dir = tempfile::tempdir().expect("tmp");
        let fa = dir.path().join("r.fa");
        std::fs::write(&fa, b">c\nACGT\n").expect("write");
        let fa = fa.to_string_lossy().into_owned();
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut nothing: &[u8] = b"";
        // no index: the .fai is built and named
        assert_eq!(
            fai_path(
                &fa,
                &mut log,
                opaqs_hts::hfile::StdinSource::Stream(&mut nothing)
            ),
            Some(format!("{fa}.fai"))
        );
        assert!(std::fs::metadata(format!("{fa}.fai")).is_ok());
        // r.csi (the extension replaced) is found before the .fai
        let csi = dir.path().join("r.csi");
        std::fs::write(&csi, b"").expect("write");
        let mut nothing: &[u8] = b"";
        assert_eq!(
            fai_path(
                &fa,
                &mut log,
                opaqs_hts::hfile::StdinSource::Stream(&mut nothing)
            ),
            Some(csi.to_string_lossy().into_owned())
        );
        let mut nothing: &[u8] = b"";
        assert_eq!(
            fai_path(
                "mem:no-such.fa",
                &mut log,
                opaqs_hts::hfile::StdinSource::Stream(&mut nothing)
            ),
            None
        );
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::fai_path] Failed to locate index file for remote reference file 'mem:no-such.fa'\n"
        );
        assert_eq!(
            haddextension("data:x.fa?q#f", true, ".fai"),
            "data:x.fai?q#f"
        );
        assert_eq!(haddextension("d.ir/x", true, ".fai"), "d.ir/x.fai");
    }

    /// B3: `--subsample` checks `frac < 0.0 || frac > 1.0`, which NaN passes.
    #[test]
    fn subsample_nan_passes_cs_comparisons() {
        assert!(!outside_unit_interval(f64::NAN));
        assert!(!outside_unit_interval(0.0) && !outside_unit_interval(1.0));
        assert!(outside_unit_interval(-0.1) && outside_unit_interval(1.5));
    }

    /// B1: seeds on both sides of 2^31 (`int32_t word = seed` is negative from 2^31 on).
    /// The expected values come from an independent model of `__srandom_r` /
    /// `__random_r` (a ring of 31 `int32_t` with C's truncating `/` and `%`, written in
    /// Python by the fix-pass coder), not from a run of glibc; the model reproduces the
    /// known glibc values for seeds 1 and 2 above.
    #[test]
    fn srand_rand_seeds_of_2_pow_31_and_more() {
        assert_eq!(first_rand(0x7fff_ffff), 1_065_668_062);
        assert_eq!(first_rand(0x8000_0000), 1_336_741_213);
        assert_eq!(first_rand(0x8000_0001), 1_081_815_585);
        assert_eq!(first_rand(0xffff_ffff), 254_925_627);
        assert_eq!(first_rand(0x9e37_79b9), 44_287_856);
    }

    #[test]
    fn aux_lists_follow_parse_aux_list() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut h = None;
        assert_eq!(parse_aux_list(&mut h, b"NM,MD", &mut log), 0);
        let set = h.clone().expect("set");
        assert!(set.contains(&((i32::from(b'N') << 8) | i32::from(b'M'))));
        assert_eq!(parse_aux_list(&mut h, b"NMX", &mut log), -1);
        assert!(h.is_none());
        assert_eq!(
            String::from_utf8_lossy(&e),
            "main_samview: Error parsing option, auxiliary tags should be exactly two characters long.\n"
        );
    }
}
