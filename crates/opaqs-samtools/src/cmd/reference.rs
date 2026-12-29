//! `samtools reference` (reference.c): the reference rebuilt from aligned records, SEQ walked
//! along CIGAR and patched by MD:Z (`build_ref`, reference.c:350; `MD2ref`, :431), written
//! as FASTA with 60 bases a line (`dump_ref`, :66), whole or for one region (`-r`, through
//! the index).
//!
//! `-e` (`cram2ref`, :139): the reference embedded in a CRAM file, read container by
//! container from where the file stands (a region query has sought to its first container;
//! the walk ends at the first slice of another reference or past the region's end). On
//! SAM/BAM input C reads CRAM structures from the wrong stream and crashes; the port
//! refuses (ledger D4). A block copy C makes outside its buffer (a slice starting at 0, a
//! block whose declared size its data do not have after a failed decompression) is refused
//! too (D4).
//!
//! Copied from C (not deviations): an MD:Z longer than the CIGAR ends the run with -1 and
//! no message (`next_cigar_op` returns -1); a record without MD:Z is skipped; MD characters
//! other than digits and `^` are written as they are (lower case, `?`, ...); `=` bases of
//! SEQ are written as `=`; an unsorted input writes a reference each time the reference id
//! changes; the reference is written before a read error ends the run with -1; with `-r` and
//! no record the region is written as Ns (`(null)` for `*`); with `-r` the header
//! names the region only when it is not the whole reference, and a region without records
//! is cut to the reference's length first (`>c1` there, `>c1:1-50` with records); a deletion
//! at the very end of a read is not written (the loop ends with SEQ); usage on standard
//! output, with exit status 0 when there are no arguments; `-o` is opened while the options are
//! read (cut once the input is known: D17 (f)).
//!
//! Ledger: D4 a region that starts after the end of its reference (C reads before and past
//! its buffer, :75), a SEQ base read outside the record (a CIGAR that does not fit SEQ,
//! BAM only), `-e` on SAM/BAM: refused. D5: an MD:Z length beyond `int` follows glibc's
//! 64-bit `strtol` (the model build: the Windows 32-bit `long`); the coverage of an empty
//! dump is `-nan` (glibc on x86-64; the Windows build prints `nan`). D13: `-@` accepted and
//! ignored. D17 (f): `-o` naming the input. D17 (s): an N of the CIGAR moves the reference
//! position (C's `next_cigar_op` skips it without, :331-334, so every base after an intron
//! is written that many positions too early, exit status 0). D17 (2026-12-23): `-r .` is the
//! whole file; a bad option ends with exit status 1.
use crate::Io;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cram::WalkEvent;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{Format, HtsFile, OpenError};
use opaqs_hts::index::Index;
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_querys_fp};
use opaqs_hts::kstring::put_f;
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CMATCH, BAM_CREF_SKIP, Bam1, HTS_POS_MAX, SEQ_NT16_STR,
    cigar_type, strtol,
};
use std::io::Write;

/// `cig_skip`: the operations `next_cigar_op` steps over (I, N, S, H, P and 9-15).
const CIG_SKIP: [bool; 16] = [
    false, true, false, true, true, true, true, false, false, true, true, true, true, true, true,
    true,
];

/// How a step failed: C's -1, or a refusal of this port (ledger D4, exit status 1).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fail {
    Err,
    Refused,
}

/// The `-o` file (C's `FILE *`): its first write error is kept (ledger D11).
struct FileOut {
    w: std::io::BufWriter<std::fs::File>,
    err: Option<Errno>,
}

impl Write for FileOut {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.err.is_none()
            && let Err(e) = self.w.write_all(b)
        {
            self.err = Some(Errno::from_io(&e));
        }
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        if self.err.is_none()
            && let Err(e) = self.w.flush()
        {
            self.err = Some(Errno::from_io(&e));
        }
        Ok(())
    }
}

/// Standard output (flushed before a samtools message) and the `-o` file, if any.
struct Outs<'a, 'b> {
    stdout: &'a mut dyn Write,
    file: Option<&'b mut FileOut>,
}

impl Outs<'_, '_> {
    /// `outfp`.
    fn fp(&mut self) -> &mut dyn Write {
        match &mut self.file {
            Some(f) => &mut **f,
            None => &mut *self.stdout,
        }
    }
}

/// A refusal of this port: `samtools reference: MSG; refused`.
fn refuse(outs: &mut Outs<'_, '_>, err: &mut dyn Write, msg: &str) -> Fail {
    print_error(
        outs.stdout,
        err,
        "reference",
        format!("{msg}; refused").as_bytes(),
    );
    Fail::Refused
}

/// `dump_ref`: the FASTA of `refb[..ref_len]`, of the iterator's region when it has one
/// (`iter->end` is set to `ref_len` when it is open-ended, as C does).
#[allow(clippy::too_many_arguments)]
fn dump_ref(
    h: &SamHdr,
    iter: Option<&mut HtsItr>,
    ref_id: i32,
    refb: &[u8],
    ref_len: u64,
    outs: &mut Outs<'_, '_>,
    verbose: bool,
    err: &mut dyn Write,
) -> Result<(), Fail> {
    let name = h.tid2name(ref_id).unwrap_or(b"(null)").to_vec();
    let mut start = 0usize;
    let mut len = ref_len;
    let mut head = b">".to_vec();
    head.extend_from_slice(&name);
    if let Some(it) = iter {
        if it.end >= HTS_POS_MAX {
            it.end = ref_len as i64;
        }
        // `iter->end < ref_len` and MIN() compare as uint64_t
        if it.beg > 0 || (it.end as u64) < ref_len {
            let lim = ref_len.min(it.end as u64);
            if (it.beg as u64) > lim {
                return Err(refuse(
                    outs,
                    err,
                    &format!(
                        "the region starts at {} after the end of {} at {lim} (samtools 1.25 \
reads outside its buffer here)",
                        it.beg + 1,
                        String::from_utf8_lossy(&name)
                    ),
                ));
            }
            head.extend_from_slice(format!(":{}-{}", it.beg + 1, it.end).as_bytes());
            start = it.beg as usize;
            len = lim - it.beg as u64;
        }
    }
    head.push(b'\n');
    let mut n_count = 0i32;
    let body = &refb[start..start + len as usize];
    if verbose {
        #[allow(clippy::naive_bytecount)]
        let n = body.iter().filter(|&&c| c == b'N').count();
        n_count = n as i32;
    }
    let fp = outs.fp();
    if fp.write_all(&head).is_err() {
        return Err(Fail::Err);
    }
    for chunk in body.chunks(60) {
        if fp.write_all(chunk).is_err() || fp.write_all(b"\n").is_err() {
            return Err(Fail::Err);
        }
    }
    if verbose {
        let mut m = format!("Dump ref {ref_id} len {}, coverage ", len as i64).into_bytes();
        if len == 0 {
            // 0.0 / 0.0 on x86-64 is the negative default NaN, which glibc prints as "-nan";
            // the Windows build prints "nan" (ledger D5)
            m.extend_from_slice(if cfg!(feature = "model-win32-long") {
                b"nan"
            } else {
                b"-nan"
            });
        } else {
            put_f(100.0 - f64::from(n_count) * 100.0 / len as f64, 2, &mut m);
        }
        m.extend_from_slice(b"%\n");
        let _ = err.write_all(&m);
    }
    Ok(())
}

/// The CIGAR walk of `build_ref` (`next_cigar_op`): the next operation that is not skipped,
/// one base of it taken; -1 when the CIGAR is used up. Skipped operations that consume the
/// query move `iseq` (unsigned arithmetic, as C's `int += uint32_t`); an N moves `iref`
/// (ledger D17 (s), not in C).
struct Cig {
    ind: usize,
    op: u32,
    len: u32,
}

impl Cig {
    fn next(&mut self, b: &Bam1, iseq: &mut i32, iref: &mut i32) -> i32 {
        loop {
            while self.len == 0 {
                if self.ind < b.core.n_cigar as usize {
                    let c = b.cigar_op(self.ind);
                    self.op = c & 0xf;
                    self.len = c >> 4;
                    self.ind += 1;
                } else {
                    return -1;
                }
            }
            if CIG_SKIP[self.op as usize] {
                *iseq = (*iseq as u32).wrapping_add((cigar_type(self.op) & 1) * self.len) as i32;
                // ledger D17 (s): C does not move the reference position over an N, so
                // the bases after a skipped region land right after the ones before it
                if self.op == BAM_CREF_SKIP {
                    *iref = (*iref as u32).wrapping_add(self.len) as i32;
                }
                self.len = 0;
                continue;
            }
            self.len -= 1;
            return self.op as i32;
        }
    }
}

/// `int len = strtol(MD, &MD, 10)`: glibc's 64-bit `long` cut to `int`; the model build's
/// 32-bit `long` saturates first (ledger D5).
fn md_len(s: &[u8]) -> (i32, usize) {
    let (v, used) = strtol(s, 10);
    if cfg!(feature = "model-win32-long") {
        (
            v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32,
            used,
        )
    } else {
        (v as i32, used)
    }
}

/// `build_ref`: SEQ, CIGAR and MD:Z of `b` written into `refb` (positions below `ref_len`
/// only). 1, 0 when there is no MD:Z, -1 on an MD:Z that does not fit the CIGAR.
fn build_ref(
    b: &Bam1,
    refb: &mut [u8],
    ref_len: usize,
    outs: &mut Outs<'_, '_>,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let d = &b.data;
    let md = match b.aux_get(b"MD", log) {
        Ok(Some(s)) if d[s] == b'Z' => s + 1,
        _ => return Ok(0),
    };
    // aux_get made sure the value ends in a NUL inside the record
    let mds = &d[md..md + d[md..].iter().position(|&c| c == 0).unwrap_or(0)];
    let l_qseq = b.core.l_qseq;
    let so = b.seq_offset() as i64;
    let mut cig = Cig {
        ind: 0,
        op: 0,
        len: 0,
    };
    let mut iseq: i32 = 0;
    // `int iref = b->core.pos`
    let mut iref: i32 = b.core.pos as i32;
    let mut put = |iref: i32, c: u8| {
        if let Ok(i) = usize::try_from(iref)
            && i < ref_len
        {
            refb[i] = c;
        }
    };
    let incompatible = |outs: &mut Outs<'_, '_>, log: &mut Log<'_>| {
        print_error(
            outs.stdout,
            log.err(),
            "MD2ref",
            b"MD:Z and CIGAR are incompatible",
        );
        Ok(-1)
    };
    let mut p = 0;
    while iseq < l_qseq && p < mds.len() {
        let c = mds[p];
        if c.is_ascii_digit() {
            let (mut len, used) = md_len(&mds[p..]);
            p += used;
            while iseq < l_qseq && len != 0 {
                let op = cig.next(b, &mut iseq, &mut iref);
                if op < 0 {
                    return Ok(-1);
                }
                if op != BAM_CMATCH as i32 && op != BAM_CEQUAL as i32 {
                    return incompatible(outs, log);
                }
                // bam_seqi(seq, iseq): a base past SEQ comes from the bytes after it
                let off = so + i64::from(iseq >> 1);
                let Some(&byte) = usize::try_from(off).ok().and_then(|o| d.get(o)) else {
                    return Err(refuse(
                        outs,
                        log.err(),
                        &format!(
                            "the CIGAR of read {} reaches past its SEQ and its record (samtools \
1.25 reads outside the record here)",
                            String::from_utf8_lossy(b.qname())
                        ),
                    ));
                };
                let nib = (byte >> ((!iseq & 1) << 2)) & 0xf;
                put(iref, SEQ_NT16_STR[usize::from(nib)]);
                iseq = iseq.wrapping_add(1);
                iref = iref.wrapping_add(1);
                len = len.wrapping_sub(1);
            }
        } else if c == b'^' {
            p += 1;
            while p < mds.len() && mds[p].is_ascii_alphabetic() {
                let op = cig.next(b, &mut iseq, &mut iref);
                if op < 0 {
                    return Ok(-1);
                }
                if op != BAM_CDEL as i32 {
                    return incompatible(outs, log);
                }
                put(iref, mds[p]);
                p += 1;
                iref = iref.wrapping_add(1);
            }
        } else {
            let op = cig.next(b, &mut iseq, &mut iref);
            if op < 0 {
                return Ok(-1);
            }
            if op != BAM_CMATCH as i32 && op != BAM_CDIFF as i32 {
                return incompatible(outs, log);
            }
            put(iref, c);
            p += 1;
            iref = iref.wrapping_add(1);
            iseq = iseq.wrapping_add(1);
        }
    }
    Ok(1)
}

/// `MD2ref`: 0, or -1 (C's failure).
fn md2ref(
    fp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    idx: Option<&Index>,
    reg: Option<&str>,
    outs: &mut Outs<'_, '_>,
    verbose: bool,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let mut iter = None;
    if let (Some(idx), Some(reg)) = (idx, reg) {
        iter = sam_itr_querys_fp(idx, fp, h, reg.as_bytes(), log);
        if iter.is_none() {
            print_error(
                outs.stdout,
                log.err(),
                "reference",
                format!("failed to parse region '{reg}'").as_bytes(),
            );
            return Ok(-1);
        }
    }
    let mut b = Bam1::default();
    let mut last_tid = -99;
    let mut ref_len: usize = 0;
    let mut refb: Vec<u8> = Vec::new();
    let r = loop {
        let r = match iter.as_mut() {
            Some(it) => sam_itr_next(fp, it, h, &mut b, log),
            None => fp.read1(h, &mut b, log),
        };
        if r < 0 {
            break r;
        }
        if b.core.tid != last_tid {
            if last_tid >= 0 {
                match dump_ref(
                    h,
                    iter.as_mut(),
                    last_tid,
                    &refb,
                    ref_len as u64,
                    outs,
                    verbose,
                    log.err(),
                ) {
                    Ok(()) => {}
                    Err(Fail::Err) => return Ok(-1),
                    Err(f) => return Err(f),
                }
            }
            last_tid = b.core.tid;
            ref_len = usize::try_from(h.tid2len(last_tid)).unwrap_or(0);
            if ref_len != 0 {
                // realloc + memset(ref, 'N', ref_len); a failed realloc is C's -1
                refb.clear();
                if refb.try_reserve_exact(ref_len).is_err() {
                    return Ok(-1);
                }
                refb.resize(ref_len, b'N');
            }
        }
        if build_ref(&b, &mut refb, ref_len, outs, log)? < 0 {
            return Ok(-1);
        }
    };
    if last_tid >= 0 {
        match dump_ref(
            h,
            iter.as_mut(),
            last_tid,
            &refb,
            ref_len as u64,
            outs,
            verbose,
            log.err(),
        ) {
            Ok(()) => {}
            Err(Fail::Err) => return Ok(-1),
            Err(f) => return Err(f),
        }
    } else if reg.is_some()
        && let Some(it) = iter.as_mut()
    {
        match dump_ns(h, it, outs, verbose, log)? {
            0 => {}
            r => return Ok(r),
        }
    }
    if r < -1 {
        return Ok(-1);
    }
    Ok(0)
}

/// No data, but the region was asked for: its Ns (`MIN(iter->end, length)` of them).
fn dump_ns(
    h: &SamHdr,
    it: &mut HtsItr,
    outs: &mut Outs<'_, '_>,
    verbose: bool,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let n = it.end.min(h.tid2len(it.tid));
    let n = usize::try_from(n).unwrap_or(0);
    let mut nb: Vec<u8> = Vec::new();
    if nb.try_reserve_exact(n).is_err() {
        return Ok(-1);
    }
    nb.resize(n, b'N');
    let tid = it.tid;
    match dump_ref(h, Some(it), tid, &nb, n as u64, outs, verbose, log.err()) {
        Ok(()) => Ok(0),
        Err(Fail::Err) => Ok(-1),
        Err(f) => Err(f),
    }
}

/// `cram2ref`: the reference embedded in a CRAM file; 0, or -1 (C's failure).
#[allow(clippy::too_many_lines)]
fn cram2ref(
    fp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    idx: Option<&Index>,
    reg: Option<&str>,
    outs: &mut Outs<'_, '_>,
    verbose: bool,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let mut iter = None;
    if let (Some(idx), Some(reg)) = (idx, reg) {
        // sam_itr_querys seeks to the region's first container (cram_seek_to_refpos)
        iter = sam_itr_querys_fp(idx, fp, h, reg.as_bytes(), log);
        if iter.is_none() {
            print_error(
                outs.stdout,
                log.err(),
                "reference",
                format!("failed to parse region '{reg}'").as_bytes(),
            );
            return Ok(-1);
        }
    }
    let h: &SamHdr = h;
    let mut curr_ref_id: i32 = -99;
    // C's `ref`: reallocated to `ref_len` bytes for every reference with a length, kept
    // as it is for one without
    let mut refb: Vec<u8> = Vec::new();
    let mut ref_len: u64 = 0;
    let Some(cram) = fp.cram_mut() else {
        return Err(Fail::Refused);
    };
    let walked = cram.walk_slices(log, |ev, log| match ev {
        WalkEvent::Slice(sh) => {
            let (ref_id, ref_start) = (sh.ref_seq_id, sh.ref_seq_start);
            if let Some(it) = iter.as_ref()
                && (it.tid != ref_id || ref_start > it.end)
            {
                // beyond the end of the region
                return Ok(false);
            }
            if sh.ref_base_id < 0 && ref_id != -1 {
                let _ = log
                    .err()
                    .write_all(b"CRAM file has slice without embedded reference\n");
                return Err(Fail::Err);
            }
            if ref_id != curr_ref_id {
                if curr_ref_id >= 0 {
                    dump_ref(
                        h,
                        iter.as_mut(),
                        curr_ref_id,
                        &refb,
                        ref_len,
                        outs,
                        verbose,
                        log.err(),
                    )?;
                }
                // sam_hdr_tid2len: hts_pos_t into uint64_t
                ref_len = h.tid2len(ref_id) as u64;
                if ref_len != 0 {
                    refb.clear();
                    let n = usize::try_from(ref_len).map_err(|_| Fail::Err)?;
                    if refb.try_reserve_exact(n).is_err() {
                        return Err(Fail::Err);
                    }
                    refb.resize(n, b'N');
                }
                curr_ref_id = ref_id;
            }
            Ok(true)
        }
        WalkEvent::Block {
            slice: sh,
            block: b,
            uncompressed: _,
        } => {
            let ref_start = sh.ref_seq_start;
            // `int ref_end = ref_start + usize`, compared with `ref_len+1` as uint64_t
            let mut ref_end = ref_start.wrapping_add(i64::from(b.uncomp_size)) as i32;
            if (i64::from(ref_end) as u64) > ref_len.wrapping_add(1) {
                ref_end = ref_len.wrapping_add(1) as i32;
            }
            if i64::from(ref_end) > ref_start {
                let n = (i64::from(ref_end) - ref_start) as u64;
                let dst = ref_start - 1;
                let fits_ref = dst >= 0 && (dst as u64).saturating_add(n) <= refb.len() as u64;
                if !fits_ref || n > b.data.len() as u64 {
                    print_error(
                        outs.stdout,
                        log.err(),
                        "reference",
                        format!(
                            "the embedded reference of a slice at {}:{ref_start} does not fit \
                             (samtools 1.25 copies {n} bytes outside its buffers here); refused",
                            String::from_utf8_lossy(h.tid2name(sh.ref_seq_id).unwrap_or(b"(null)"))
                        )
                        .as_bytes(),
                    );
                    return Err(Fail::Refused);
                }
                let (dst, n) = (dst as usize, n as usize);
                refb[dst..dst + n].copy_from_slice(&b.data[..n]);
            }
            Ok(true)
        }
    });
    match walked {
        Ok(()) => {}
        Err(None | Some(Fail::Err)) => return Ok(-1),
        Err(Some(f)) => return Err(f),
    }
    if curr_ref_id >= 0 {
        match dump_ref(
            h,
            iter.as_mut(),
            curr_ref_id,
            &refb,
            ref_len,
            outs,
            verbose,
            log.err(),
        ) {
            Ok(()) => Ok(0),
            Err(Fail::Err) => Ok(-1),
            Err(f) => Err(f),
        }
    } else if reg.is_some()
        && let Some(it) = iter.as_mut()
    {
        dump_ns(h, it, outs, verbose, log)
    } else {
        Ok(0)
    }
}

/// `main_reference`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut lopts = vec![
        LongOpt::new("output", HasArg::Required, i32::from(b'o')),
        LongOpt::new("quiet", HasArg::No, i32::from(b'q')),
        LongOpt::new("embedded", HasArg::No, i32::from(b'e')),
        LongOpt::new("region", HasArg::Required, i32::from(b'r')),
    ];
    lopts.extend(global_lopts(*b"-----@"));
    let mut ga = GlobalArgs::default();
    let (mut usage, mut verbose, mut use_embedded) = (false, true, false);
    let mut reg: Option<String> = None;
    // every -o, created as C opens it; cut once the input is known (D17 (f))
    let mut outputs: Vec<String> = Vec::new();
    let mut g = Getopt::new(args, "@:qo:er:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let arg = g.optarg.clone().unwrap_or_default();
        match u8::try_from(c).unwrap_or(0) {
            b'o' => {
                let p = std::path::Path::new(&arg);
                let r = if std::fs::metadata(p).is_ok_and(|m| m.is_dir()) {
                    Err(Errno::IsDir)
                } else {
                    std::fs::OpenOptions::new()
                        .write(true)
                        .create(true)
                        .truncate(false)
                        .open(p)
                        .map(drop)
                        .map_err(|e| Errno::from_io(&e))
                };
                if let Err(e) = r {
                    // perror(optarg)
                    let _ = log
                        .err()
                        .write_all(format!("{arg}: {}\n", e.strerror()).as_bytes());
                    return 1;
                }
                outputs.push(arg);
            }
            b'q' => verbose = false,
            b'e' => use_embedded = true,
            b'r' => reg = Some(arg),
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    usage = true;
                }
            }
        }
    }
    let ops: Vec<String> = g.operands().to_vec();
    let fname = ops.first().cloned().unwrap_or_else(|| "-".to_string());
    // ledger D17 (f): an output naming the input is refused before it is cut
    for of in &outputs {
        if let Some(i) = crate::util::output_is_an_input(of, [fname.as_str()]) {
            print_error(
                io.stdout,
                log.err(),
                "reference",
                &crate::util::output_is_an_input_message(of, i),
            );
            return 1;
        }
    }
    let mut file_out: Option<FileOut> = None;
    for of in &outputs {
        match opaqs_hts::hfile::create_file(std::path::Path::new(of)) {
            Ok(f) => {
                file_out = Some(FileOut {
                    w: std::io::BufWriter::new(f),
                    err: None,
                });
            }
            Err(e) => {
                let _ = log
                    .err()
                    .write_all(format!("{of}: {}\n", e.strerror()).as_bytes());
                return 1;
            }
        }
    }
    if (ops.is_empty() && io.stdin_is_tty) || usage {
        let _ = io.stdout.write_all(
            b"Usage: samtools reference [-@ N] [-r region] [-e] [-q] [-o out.fa] [in.cram]\n",
        );
        // ledger D17: 0 only for the call without arguments and a request for help; C also gives
        // it after a bad option, with the -o file cut and nothing written
        return i32::from(usage && !crate::util::asks_for_help(args));
    }
    // sam_open(fn, "r"): no global input options
    let mut fp = match HtsFile::open(&fname, Some(io.stdin.reborrow()), None, &mut log) {
        Ok(f) => f,
        Err(OpenError(e)) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "reference",
                format!("failed to open file '{fname}'").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    fp.set_threads(ga.pool());
    // CRAM: "EOF marker is absent" comes from sam_close, after the output is written
    fp.defer_eof_warning();
    let Ok(mut h) = fp.hdr_read(&mut log) else {
        fp.close_eof_warning(&mut log);
        return 1;
    };
    let mut idx = None;
    if reg.is_some() {
        let mut errno = fp.errno();
        let (i, e) = opaqs_hts::index::sam_index_load_fp(&mut fp, &fname, None, false, &mut log);
        if e.is_some() {
            errno = e;
        }
        idx = i;
        if idx.is_none() {
            print_error_errno(
                io.stdout,
                log.err(),
                "reference",
                b"Failed to load the index",
                errno,
            );
            fp.close_eof_warning(&mut log);
            return 1;
        }
        // ledger D17: "." is the whole file, as in `view`; C reads every record and then writes
        // a header without bases, exit status 0
        if reg.as_deref() == Some(".") {
            reg = None;
        }
    }
    let mut outs = Outs {
        stdout: &mut *io.stdout,
        file: file_out.as_mut(),
    };
    let ret = if use_embedded && fp.format.format != Format::Cram {
        // cram2ref: the region is parsed first; then C reads CRAM containers from a SAM/BAM
        // stream (`in->fp.cram`) and crashes
        let mut r = Err(Fail::Refused);
        if let (Some(ix), Some(rg)) = (idx.as_ref(), reg.as_deref())
            && sam_itr_querys_fp(ix, &mut fp, &mut h, rg.as_bytes(), &mut log).is_none()
        {
            print_error(
                outs.stdout,
                log.err(),
                "reference",
                format!("failed to parse region '{rg}'").as_bytes(),
            );
            r = Ok(-1);
        }
        if r.is_err() {
            refuse(
                &mut outs,
                log.err(),
                &format!(
                    "-e reads the reference embedded in a CRAM file and {fname} is no CRAM file (samtools 1.25 crashes here)"
                ),
            );
        }
        r
    } else if use_embedded {
        cram2ref(
            &mut fp,
            &mut h,
            idx.as_ref(),
            reg.as_deref(),
            &mut outs,
            verbose,
            &mut log,
        )
    } else {
        md2ref(
            &mut fp,
            &mut h,
            idx.as_ref(),
            reg.as_deref(),
            &mut outs,
            verbose,
            &mut log,
        )
    };
    let Ok(mut ret) = ret else {
        return 1;
    };
    // fclose(outfp): C ignores its result; lost output is still reported (ledger D11)
    if let Some(mut f) = file_out {
        let _ = f.flush();
        if let Some(e) = f.err {
            let of = outputs.last().cloned().unwrap_or_default();
            print_error_errno(
                io.stdout,
                log.err(),
                "reference",
                format!("writing to \"{of}\" failed").as_bytes(),
                Some(e),
            );
            if ret == 0 {
                ret = 1;
            }
        }
    }
    fp.close_eof_warning(&mut log);
    ret
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::StdinSource;

    /// `samtools ARGS` with `stdin` on standard input (not a terminal).
    fn run(args: &[&str], stdin: &[u8]) -> (i32, Vec<u8>, String) {
        let mut argv = vec!["samtools".to_string()];
        argv.extend(args.iter().map(|s| (*s).to_string()));
        let mut inp: &[u8] = stdin;
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = crate::bamtk::run(
            &argv,
            &mut Io {
                stdin: StdinSource::Stream(&mut inp),
                stdin_is_tty: false,
                stdout: &mut out,
                stderr: &mut err,
                posixly_correct: false,
            },
        );
        (code, out, String::from_utf8_lossy(&err).into_owned())
    }

    /// FASTA of `name` with 60 bases a line.
    fn fasta(name: &str, s: &[u8]) -> Vec<u8> {
        let mut v = format!(">{name}\n").into_bytes();
        for c in s.chunks(60) {
            v.extend_from_slice(c);
            v.push(b'\n');
        }
        v
    }

    #[test]
    fn the_reference_is_seq_patched_by_md() {
        // as the reference prints it (samtools 1.25)
        let sam = b"@SQ\tSN:c1\tLN:800\n\
r1\t99\tc1\t5\t30\t3M1D2M\t=\t20\t30\tACGTA\tIIIII\tMD:Z:3^G2\n\
r2\t83\tc1\t20\t30\t5M\t=\t5\t-30\tACGTA\tIIIII\tMD:Z:2T2\n\
r3\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t###\n";
        let (c, o, e) = run(&["reference"], sam);
        let mut want = vec![b'N'; 800];
        want[4..10].copy_from_slice(b"ACGGTA");
        want[19..24].copy_from_slice(b"ACTTA");
        assert_eq!((c, e.as_str()), (0, "Dump ref 0 len 800, coverage 1.38%\n"));
        assert_eq!(o, fasta("c1", &want));
        let (c, _, e) = run(&["reference", "-q"], sam);
        assert_eq!((c, e.as_str()), (0, ""));
    }

    #[test]
    fn clips_insertions_skips_pads_and_odd_md_characters() {
        let sam = b"@SQ\tSN:c1\tLN:30\n\
r1\t0\tc1\t3\t30\t2S3M2I2M1D3M\t*\t0\t0\tGGACGTTTACAA\tIIIIIIIIIIII\tMD:Z:3A1^C1a1\n\
r2\t0\tc1\t20\t30\t1H2M1P1N2M\t*\t0\t0\tA=GT\tIIII\tMD:Z:1?2\n";
        let (c, o, _) = run(&["reference", "-q"], sam);
        assert_eq!(c, 0);
        let mut want = vec![b'N'; 30];
        // r1: ACG, then (2I skipped) A from MD for the base T, A, deletion C, C, a, A
        want[2..11].copy_from_slice(b"ACGAACCaA");
        // r2: A, ?, then the N skips one position, G T
        want[19..21].copy_from_slice(b"A?");
        want[22..24].copy_from_slice(b"GT");
        assert_eq!(o, fasta("c1", &want));
    }

    #[test]
    fn md_that_does_not_fit_fails_with_or_without_a_message() {
        let bad = b"@SQ\tSN:c1\tLN:30\nr\t0\tc1\t3\t30\t3=\t*\t0\t0\tACG\tIII\tMD:Z:1G1\n";
        let (c, o, e) = run(&["reference"], bad);
        assert_eq!((c, o.len()), (-1, 0));
        assert_eq!(e, "samtools MD2ref: MD:Z and CIGAR are incompatible\n");
        // longer than the CIGAR: -1 and no message
        let long = b"@SQ\tSN:c1\tLN:30\nr\t0\tc1\t3\t30\t3M\t*\t0\t0\tACG\tIII\tMD:Z:9\n\
u\t4\t*\t0\t0\t*\t*\t0\t0\tACG\tIII\tMD:Z:3\n";
        let (c, o, e) = run(&["reference", "-q"], long);
        assert_eq!((c, e.as_str()), (-1, ""));
        // the reference of c1 was written before the unmapped read failed
        assert!(o.starts_with(b">c1\nNNACG"));
    }

    #[test]
    fn the_md_length_is_this_build_s_long_cut_to_int() {
        let (v, n) = md_len(b"4294967296A");
        assert_eq!(n, 10);
        assert_eq!(
            v,
            if cfg!(feature = "model-win32-long") {
                i32::MAX
            } else {
                0
            }
        );
        assert_eq!(md_len(b"12^A"), (12, 2));
    }

    #[test]
    fn the_cigar_walk_skips_what_does_not_meet_md() {
        let mut b = Bam1::default();
        // 2S 1M 2I 3N 1M: S and I move SEQ; N moves the reference (D17 (s)), H and P nothing
        let ops = [(4u32, 2u32), (0, 1), (1, 2), (5, 4), (3, 3), (6, 2), (0, 1)];
        b.core.l_qname = 1;
        b.core.n_cigar = ops.len() as u32;
        b.data.push(0);
        for (op, l) in ops {
            b.data.extend_from_slice(&((l << 4) | op).to_le_bytes());
        }
        let mut c = Cig {
            ind: 0,
            op: 0,
            len: 0,
        };
        let (mut iseq, mut iref) = (0, 10);
        assert_eq!(c.next(&b, &mut iseq, &mut iref), 0);
        assert_eq!((iseq, iref), (2, 10));
        assert_eq!(c.next(&b, &mut iseq, &mut iref), 0);
        assert_eq!((iseq, iref), (4, 13));
        assert_eq!(c.next(&b, &mut iseq, &mut iref), -1);
    }

    #[test]
    fn a_region_after_the_end_and_e_on_sam_are_refused() {
        let dir = tempfile::tempdir().expect("tmp");
        let sam = dir.path().join("a.sam");
        std::fs::write(&sam, b"@SQ\tSN:c1\tLN:30\n").expect("sam");
        let s = sam.to_string_lossy().into_owned();
        let (c, _, e) = run(&["reference", "-e", &s], b"");
        assert_eq!(c, 1);
        assert!(
            e.ends_with("(samtools 1.25 crashes here); refused\n"),
            "{e}"
        );
        let (c, _, e) = run(&["reference", "-o", &s, &s], b"");
        assert_eq!(c, 1);
        assert!(e.ends_with("; refused\n"), "{e}");
        assert_eq!(std::fs::read(&sam).expect("kept"), b"@SQ\tSN:c1\tLN:30\n");
    }

    #[test]
    fn a_bad_option_gives_the_usage_on_stdout_with_status_1() {
        let (c, o, e) = run(&["reference", "-Z"], b"");
        assert_eq!(c, 1);
        assert_eq!(
            o,
            b"Usage: samtools reference [-@ N] [-r region] [-e] [-q] [-o out.fa] [in.cram]\n"
        );
        assert_eq!(e, "reference: invalid option -- 'Z'\n");
    }
}
