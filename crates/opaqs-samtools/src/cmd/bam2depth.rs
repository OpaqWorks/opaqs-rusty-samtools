//! `samtools depth` (bam2depth.c): the ring-buffer depth counter `fastdepth_core`.
use crate::Io;
use crate::bedidx::{BedReadError, RegHash, bed_overlap, bed_read};
use crate::cmd::bam_plcmd::read_file_list;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::{Format, HtsFile};
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_querys_fp};
use opaqs_hts::khash::NameMap;
use opaqs_hts::kstring::{kputll, kputuw};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FUNMAP,
    Bam1, str2flag,
};
use std::io::Write;

/// `depth_opt`.
struct Opt {
    header: bool,
    flag: i32,
    incl_flag: i32,
    require_flag: i32,
    min_qual: i32,
    min_mqual: i32,
    min_len: i32,
    skip_del: bool,
    all_pos: i32,
    remove_overlaps: bool,
    reg: Option<String>,
    bed: Option<RegHash>,
}

/// `depth_hist`.
struct DepthHist {
    size: usize,
    /// `hist[nfiles][size]` (empty = NULL)
    hist: Vec<Vec<i32>>,
    /// `end_pos[nfiles]` (empty = NULL)
    end_pos: Vec<i64>,
    last_output: i64,
    last_ref: i32,
    nfiles: usize,
    /// `dh->ref`: the current reference name (`None` = NULL)
    rname: Option<Vec<u8>>,
    ks: Vec<u8>,
    /// Lines of positions, written together before anything else happens.
    lines: Vec<u8>,
    beg: i64,
    end: i64,
    tid: i32,
    /// The start of the last record added on this reference (not in C: ledger D17, see
    /// `add_depth`).
    prev_pos: i64,
    /// C's `errno` as the CRAM inputs leave it (`ERANGE` after a CRAM open, `ENOENT` after
    /// an M5 lookup; see `CramReader::errno`); BAM and SAM reads leave it alone.
    errno: Option<Errno>,
}

/// Where the lines go (`opt->out`).
enum Out<'o> {
    Std(&'o mut dyn Write),
    /// the file and a sink that stands for stdout's (empty) buffer
    File(crate::util::TextFile, std::io::Sink),
}

impl Out<'_> {
    /// `fputs(s, out)`.
    fn puts(&mut self, s: &[u8]) {
        let _ = match self {
            Out::Std(w) => w.write_all(s),
            Out::File(w, _) => w.write_all(s),
        };
    }
    fn stdout(&mut self) -> &mut dyn Write {
        match self {
            Out::Std(w) => &mut **w,
            Out::File(_, s) => s,
        }
    }
}

/// The error of `add_depth`: its message already printed.
struct Fail;

fn kputs_c(name: Option<&[u8]>, ks: &mut Vec<u8>) {
    // kputs(NULL) fails and appends nothing
    if let Some(n) = name {
        ks.extend_from_slice(&n[..n.iter().position(|&c| c == 0).unwrap_or(n.len())]);
    }
}

/// `zero_region(opt, dh, name, start, end)`.
fn zero_region(
    opt: &Opt,
    dh: &mut DepthHist,
    out: &mut Out<'_>,
    name: Option<&[u8]>,
    start: i64,
    end: i64,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    dh.ks.clear();
    kputs_c(name, &mut dh.ks);
    dh.ks.push(b'\t');
    let cur_l = dh.ks.len();
    let mut start = start;
    let mut end = end;
    if dh.beg >= 0 && start < dh.beg {
        start = dh.beg;
    }
    if dh.end >= 0 && end > dh.end {
        end = dh.end;
    }
    let mut i = start;
    while i < end {
        if let Some(bed) = &opt.bed {
            let Some(n) = name else {
                return Err(d4_no_name(log));
            };
            if !bed_overlap(bed, n, i, i + 1) {
                i += 1;
                continue;
            }
        }
        dh.ks.truncate(cur_l);
        kputll(i + 1, &mut dh.ks);
        for _ in 0..dh.nfiles {
            dh.ks.extend_from_slice(b"\t0");
        }
        dh.ks.push(b'\n');
        out.puts(&dh.ks);
        i += 1;
    }
    dh.ks.truncate(cur_l);
    Ok(())
}

/// Ledger D4: C hands the NULL name of a record without header to `bed_overlap`, a crash.
fn d4_no_name(log: &mut Log<'_>) -> Fail {
    log.error(
        "depth",
        "a reference without a name in the header (samtools 1.25 crashes here); refused",
    );
    Fail
}

/// `qlen_used(b)`.
fn qlen_used(b: &Bam1) -> i64 {
    let n_cigar = b.core.n_cigar as usize;
    let op = |k: usize| b.cigar_op(k) & 0xf;
    let oplen = |k: usize| i64::from(b.cigar_op(k) >> 4);
    if b.core.l_qseq != 0 {
        // known SEQ: l_qseq minus the soft clips
        let mut l = i64::from(b.core.l_qseq);
        let mut kl = 0;
        while kl < n_cigar {
            if op(kl) == BAM_CSOFT_CLIP {
                l -= oplen(kl);
            } else {
                break;
            }
            kl += 1;
        }
        let mut kr = n_cigar as i64 - 1;
        while kr > kl as i64 {
            if op(kr as usize) == BAM_CSOFT_CLIP {
                l -= oplen(kr as usize);
            } else {
                break;
            }
            kr -= 1;
        }
        l
    } else {
        // unknown SEQ ("*"): M, I, =, X
        const QUERY: [bool; 16] = [
            true, true, false, false, false, false, false, true, true, false, false, false, false,
            false, false, false,
        ];
        let mut l = 0;
        for k in 0..n_cigar {
            if QUERY[op(k) as usize] {
                l += oplen(k);
            }
        }
        l
    }
}

/// `qual[k]` of a record as `incr_hist_qual` reads it: inside the record's data, else the
/// refusal of ledger D4 (C reads past SEQ/QUAL into whatever follows).
fn qual_at(b: &Bam1, k: i64, log: &mut Log<'_>) -> Result<u8, Fail> {
    let o = usize::try_from(k)
        .ok()
        .and_then(|k| b.qual_offset().checked_add(k));
    match o.and_then(|o| b.data.get(o)) {
        Some(&q) => Ok(q),
        None => {
            let mut m = b"Read ".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(
                b": its CIGAR covers more bases than QUAL holds (samtools 1.25 reads outside \
                  the record for -q here); refused",
            );
            log.error("depth", m);
            Err(Fail)
        }
    }
}

/// `incr_hist_qual(&hist[at], &qual[spos], min_qual, len)` on the ring of `file`.
fn incr_hist_qual(
    hist: &mut [i32],
    at: usize,
    b: &Bam1,
    spos: i64,
    min_qual: i32,
    len: i64,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    let len = len.max(0) as usize;
    let hist = &mut hist[at..at + len];
    if min_qual == 0 {
        for h in hist {
            *h += 1;
        }
        return Ok(());
    }
    let qo = b.qual_offset().wrapping_add(spos as usize);
    if let Some(quals) = b.data.get(qo..qo.wrapping_add(len)) {
        for (h, &q) in hist.iter_mut().zip(quals) {
            *h += i32::from(i32::from(q) >= min_qual);
        }
        return Ok(());
    }
    // one of them is outside: `qual_at` refuses it
    for (h, k) in hist.iter_mut().zip(0..) {
        *h += i32::from(i32::from(qual_at(b, spos + k, log)?) >= min_qual);
    }
    Ok(())
}

/// Zeroes the ring of `file` for the positions `from..to`, fewer than the ring holds.
fn zero_ring(hist: &mut [i32], from: i64, to: i64) {
    if from >= to {
        return;
    }
    let at = (from as usize) & (hist.len() - 1);
    let len = (to - from) as usize;
    let first = len.min(hist.len() - at);
    hist[at..at + first].fill(0);
    hist[..len - first].fill(0);
}

/// One line of the "flush" loops: `i+1` and the depth of every file.
fn depth_line(dh: &mut DepthHist, cur_l: usize, i: i64, hmask: usize) {
    let l = &mut dh.lines;
    l.extend_from_slice(&dh.ks[..cur_l]);
    kputll(i + 1, l);
    for (hist, &end) in dh.hist.iter().zip(&dh.end_pos).take(dh.nfiles) {
        l.push(b'\t');
        let d = if i < end {
            hist[(i as usize) & hmask]
        } else {
            0
        };
        kputuw(d as u32, l);
    }
    l.push(b'\n');
}

/// Writes what [`depth_line`] has gathered.
fn put_lines(dh: &mut DepthHist, out: &mut Out<'_>) {
    out.puts(&dh.lines);
    dh.lines.clear();
}

/// `add_depth(opt, dh, h, b, overlap_clip, file)`.
#[allow(clippy::too_many_arguments)]
fn add_depth(
    opt: &Opt,
    dh: &mut DepthHist,
    h: &SamHdr,
    b: Option<&Bam1>,
    overlap_clip: i32,
    file: usize,
    out: &mut Out<'_>,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    let mut hmask = dh.size.wrapping_sub(1);
    let mut i: i64;
    if b.is_none_or(|b| b.core.tid != dh.last_ref) {
        // new ref
        if dh.last_ref >= 0 {
            // do end
            let cur_l = dh.ks.len();
            i = dh.last_output;
            loop {
                let nf = (0..dh.nfiles).filter(|&n| i < dh.end_pos[n]).count();
                if nf == 0 {
                    break;
                }
                if let Some(bed) = &opt.bed {
                    let Some(r) = dh.rname.as_deref() else {
                        put_lines(dh, out);
                        return Err(d4_no_name(log));
                    };
                    if !bed_overlap(bed, r, i, i + 1) {
                        i += 1;
                        continue;
                    }
                }
                depth_line(dh, cur_l, i, hmask);
                if dh.lines.len() > 1 << 16 {
                    put_lines(dh, out);
                }
                i += 1;
            }
            put_lines(dh, out);
            if opt.all_pos != 0 {
                // end of last ref
                let lr = h.tid2name(dh.last_ref).map(<[u8]>::to_vec);
                zero_region(opt, dh, out, lr.as_deref(), i, h.tid2len(dh.last_ref), log)?;
            }
            dh.ks.truncate(cur_l);
        }
        if opt.all_pos > 1 && opt.reg.is_none() {
            // any previous unused refs
            let lr = if dh.last_ref < 0 { 0 } else { dh.last_ref + 1 };
            let rr = b.map_or(h.nref() as i32, |b| b.core.tid);
            for r in lr..rr {
                let nm = h.tid2name(r).map(<[u8]>::to_vec);
                zero_region(opt, dh, out, nm.as_deref(), 0, h.tid2len(r), log)?;
            }
        }
        let Some(b) = b else {
            // we're just flushing to end of file
            if opt.all_pos != 0 && opt.reg.is_some() && dh.last_ref < 0 {
                // -a or -aa without a single read being output yet
                let nm = h.tid2name(dh.tid).map(<[u8]>::to_vec);
                let e = dh.end.min(h.tid2len(dh.tid));
                let beg = dh.beg;
                zero_region(opt, dh, out, nm.as_deref(), beg, e, log)?;
            }
            return Ok(());
        };
        for n in 0..dh.end_pos.len().min(dh.nfiles) {
            dh.end_pos[n] = 0;
        }
        dh.last_output = if dh.beg >= 0 {
            b.core.pos.max(dh.beg)
        } else {
            b.core.pos
        };
        dh.last_ref = b.core.tid;
        dh.prev_pos = i64::MIN;
        dh.rname = h.tid2name(b.core.tid).map(<[u8]>::to_vec);
        dh.ks.clear();
        kputs_c(dh.rname.as_deref(), &mut dh.ks);
        dh.ks.push(b'\t');
        if opt.all_pos != 0 {
            // start of ref
            let r = dh.rname.clone();
            zero_region(opt, dh, out, r.as_deref(), 0, b.core.pos, log)?;
        }
    } else if let Some(b) = b
        && dh.last_output < b.core.pos
    {
        // flush any depth outputs up to start of new read
        let cur_l = dh.ks.len();
        i = dh.last_output;
        while i < b.core.pos {
            let nf = (0..dh.nfiles).filter(|&n| i < dh.end_pos[n]).count();
            if nf == 0 {
                break;
            }
            if let Some(bed) = &opt.bed {
                let Some(r) = dh.rname.as_deref() else {
                    put_lines(dh, out);
                    return Err(d4_no_name(log));
                };
                if !bed_overlap(bed, r, i, i + 1) {
                    i += 1;
                    continue;
                }
            }
            depth_line(dh, cur_l, i, hmask);
            if dh.lines.len() > 1 << 16 {
                put_lines(dh, out);
            }
            i += 1;
        }
        put_lines(dh, out);
        if opt.all_pos != 0 && i < b.core.pos {
            // hole in middle of ref
            let r = dh.rname.clone();
            zero_region(opt, dh, out, r.as_deref(), i, b.core.pos, log)?;
        }
        dh.ks.truncate(cur_l);
        dh.last_output = b.core.pos;
    }
    let Some(b) = b else {
        return Ok(());
    };
    let mut end_pos = b.endpos(); // 0 based, 1 past end
    // C refuses a read that ends before the last position written; one that starts before
    // the previous read and ends after that position it takes, and its bases before that
    // position are lost with exit status 0 (ledger D17): refused the same way here
    let unsorted = dh.last_ref == b.core.tid && b.core.pos < dh.prev_pos;
    if b.core.tid < dh.last_ref
        || (dh.last_ref == b.core.tid && end_pos < dh.last_output)
        || unsorted
    {
        print_error_errno(
            out.stdout(),
            log.err(),
            "depth",
            b"Data is not position sorted",
            dh.errno,
        );
        return Err(Fail);
    }
    // if needed, grow the circular buffer
    let span = end_pos + 1 - b.core.pos;
    if span >= 0 && span as u64 >= dh.size as u64 {
        let old_size = dh.size;
        let old_hmask = hmask;
        while (end_pos + 1 - b.core.pos) as u64 >= dh.size as u64 {
            dh.size = if dh.size != 0 { 2 * dh.size } else { 2048 };
            if dh.size > 1 << 30 {
                // ledger D15: no ring of more than 2^30 positions (4 GiB per file) from the
                // span of one record; C callocs it and, when that fails, exits 1 silently
                log.error(
                    "depth",
                    "a read spans more than 2^30 reference positions; refused",
                );
                return Err(Fail);
            }
        }
        hmask = dh.size - 1;
        if dh.hist.is_empty() {
            dh.hist = vec![Vec::new(); dh.nfiles];
            dh.end_pos = vec![0; dh.nfiles];
        }
        for n in 0..dh.nfiles {
            // C callocs, and exits 1 without a word when there is no room (ledger D15)
            let Some(mut hist) = crate::util::zeros::<i32>(dh.size) else {
                log.error("depth", "not enough memory for the span of this read");
                return Err(Fail);
            };
            // simple approach for now; copy over old histogram verbatim
            if old_size > 0 {
                let mut k = dh.last_output;
                while k < dh.last_output + old_size as i64 {
                    hist[(k as usize) & hmask] = dh.hist[n][(k as usize) & old_hmask];
                    k += 1;
                }
            }
            dh.hist[n] = hist;
        }
    }

    // accumulate depth, based on CIGAR
    let ncig = b.core.n_cigar as usize;
    let mut spos: i64 = 0;
    // zero new (previously unseen) coordinates so increment works later
    let end = dh.end_pos[file].max(b.core.pos);
    zero_ring(&mut dh.hist[file], end, end_pos);
    i = b.core.pos;
    let min_qual = opt.min_qual;
    let oc = i64::from(overlap_clip);
    for j in 0..ncig {
        let cg = b.cigar_op(j);
        let op = cg & 0xf;
        let mut oplen = (cg >> 4) as i32;
        match op {
            BAM_CDEL | BAM_CREF_SKIP => {
                if op != BAM_CDEL || opt.skip_del {
                    // don't increment reference location
                    if i + i64::from(oplen) >= dh.end_pos[file] {
                        for _ in 0..oplen {
                            if i >= dh.end_pos[file] {
                                dh.hist[file][(i as usize) & hmask] = 0;
                            }
                            i += 1;
                        }
                    } else {
                        i += i64::from(oplen);
                    }
                } else {
                    // op == BAM_CDEL and we count them (-J)
                    let mut k: i64 = 0;
                    if overlap_clip != 0 {
                        if i + i64::from(oplen) <= oc {
                            i += i64::from(oplen);
                            continue;
                        } else if i < oc {
                            k = oc - i;
                            i = oc;
                        }
                    }
                    if spos < i64::from(b.core.l_qseq) {
                        let q = i32::from(qual_at(b, spos, log)?);
                        while k < i64::from(oplen) {
                            dh.hist[file][(i as usize) & hmask] += i32::from(q >= min_qual);
                            k += 1;
                            i += 1;
                        }
                    } else {
                        while k < i64::from(oplen) {
                            dh.hist[file][(i as usize) & hmask] += 1;
                            k += 1;
                            i += 1;
                        }
                    }
                }
            }
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                if overlap_clip != 0 {
                    if i + i64::from(oplen) <= oc {
                        i += i64::from(oplen);
                        spos += i64::from(oplen);
                        continue;
                    } else if i < oc {
                        oplen = (i64::from(oplen) - (oc - i)) as i32;
                        spos += oc - i;
                        i = oc;
                    }
                }
                let im = (i as usize) & hmask;
                let len: i64 = if oplen == 0 {
                    // C takes a 0-length operation for one that wraps around and adds 1 to
                    // every position from i to the end of the ring buffer: depths that are
                    // too high, exit status 0 (ledger D17); nothing is added here
                    0
                } else if im < ((i + i64::from(oplen)) as usize & hmask) {
                    i64::from(oplen) // doesn't wrap around
                } else {
                    // does wrap around
                    i64::from((dh.size - im) as i32)
                };
                incr_hist_qual(&mut dh.hist[file], im, b, spos, min_qual, len, log)?;
                if i64::from(oplen) > len {
                    incr_hist_qual(
                        &mut dh.hist[file],
                        0,
                        b,
                        spos + len,
                        min_qual,
                        i64::from(oplen) - len,
                        log,
                    )?;
                }
                spos += i64::from(oplen);
                i += i64::from(oplen);
            }
            BAM_CINS | BAM_CSOFT_CLIP => spos += i64::from(oplen),
            BAM_CPAD | BAM_CHARD_CLIP => {}
            _ => {
                print_error(
                    out.stdout(),
                    log.err(),
                    "depth",
                    format!("Unsupported cigar op '{op}'").as_bytes(),
                );
                return Err(Fail);
            }
        }
    }
    dh.prev_pos = b.core.pos;
    if dh.end >= 0 && end_pos > dh.end {
        end_pos = dh.end;
    }
    if dh.end_pos[file] < end_pos {
        dh.end_pos[file] = end_pos;
    }
    Ok(())
}

/// One input (`fp[i]`, `header[i]`, `itr[i]`).
struct Input<'a> {
    fp: HtsFile<'a>,
    h: SamHdr,
    itr: Option<HtsItr>,
}

/// The read filters of `fastdepth_core`'s two read loops: true = skip.
fn skip(opt: &Opt, b: &Bam1) -> bool {
    let flag = i32::from(b.core.flag);
    b.core.tid < 0
        || flag & opt.flag != 0
        || (opt.incl_flag != 0 && flag & opt.incl_flag == 0)
        || flag & opt.require_flag != opt.require_flag
        || i32::from(b.core.qual) < opt.min_mqual
        || (opt.min_len != 0 && qlen_used(b) < i64::from(opt.min_len))
}

fn next_rec(
    inp: &mut Input<'_>,
    b: &mut Bam1,
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> i32 {
    let r = match inp.itr.as_mut() {
        Some(it) => sam_itr_next(&mut inp.fp, it, &mut inp.h, b, log),
        None => inp.fp.read1(&mut inp.h, b, log),
    };
    if inp.fp.format.format == Format::Cram
        && let Some(e) = inp.fp.errno()
    {
        *errno = Some(e);
    }
    r
}

/// `fastdepth_core`: 0 on success.
fn fastdepth_core(
    opt: &Opt,
    fnames: &[String],
    inps: &mut [Input<'_>],
    out: &mut Out<'_>,
    log: &mut Log<'_>,
) -> i32 {
    let nfiles = inps.len();
    // no input at all (`-X` with one name: nfiles is 1/2 = 0): C reads itr[0] of an empty
    // array with -r, and header[0] of an empty array with -aa (ledger D4); without either it
    // prints the -H line only and ends with 0
    let d4_none = |log: &mut Log<'_>| {
        log.error(
            "depth",
            "no input file is left (-X wants an index name after each input); samtools 1.25 \
             reads unset memory here; refused",
        );
        -1
    };
    if nfiles == 0 && opt.reg.is_some() {
        return d4_none(log);
    }
    if nfiles == 0 {
        if opt.header {
            out.puts(b"#CHROM\tPOS");
            out.puts(b"\n");
        }
        if opt.all_pos > 1 {
            return d4_none(log);
        }
        return 0;
    }
    let mut b: Vec<Bam1> = vec![Bam1::default(); nfiles];
    let mut finished = vec![false; nfiles];
    let mut to_go = nfiles;
    let mut overlaps: Option<Vec<NameMap<i64>>> = if opt.remove_overlaps {
        Some(vec![NameMap::default(); nfiles])
    } else {
        None
    };
    let first_itr = inps.first().and_then(|x| x.itr.as_ref());
    let mut dh = DepthHist {
        size: 0,
        hist: Vec::new(),
        end_pos: Vec::new(),
        last_output: first_itr.map_or(0, |it| it.beg),
        last_ref: -99,
        nfiles,
        rname: None,
        ks: Vec::new(),
        lines: Vec::new(),
        beg: -1,
        end: -1,
        tid: 0,
        prev_pos: i64::MIN,
        errno: inps
            .iter()
            .rev()
            .find(|x| x.fp.format.format == Format::Cram)
            .and_then(|x| x.fp.errno()),
    };
    if let Some(it) = first_itr {
        dh.tid = it.tid;
        dh.beg = it.beg;
        dh.end = it.end;
    }
    if opt.header {
        out.puts(b"#CHROM\tPOS");
        for f in fnames {
            out.puts(format!("\t{f}").as_bytes());
        }
        out.puts(b"\n");
    }
    // populate first record per file
    for i in 0..nfiles {
        loop {
            let ret = next_rec(&mut inps[i], &mut b[i], log, &mut dh.errno);
            if ret < -1 {
                return ret;
            }
            if ret == -1 {
                to_go -= 1;
                finished[i] = true;
                break;
            }
            if skip(opt, &b[i]) {
                continue;
            }
            break;
        }
    }
    // loop through input files, merging in order
    while to_go > 0 {
        let mut best_tid = i32::MAX;
        let mut best_file = 0;
        let mut best_pos = opaqs_hts::pileup::HTS_POS_MAX;
        for i in 0..nfiles {
            if finished[i] {
                continue;
            }
            if best_tid > b[i].core.tid {
                best_tid = b[i].core.tid;
                best_pos = b[i].core.pos;
                best_file = i;
            } else if best_tid == b[i].core.tid && best_pos > b[i].core.pos {
                best_pos = b[i].core.pos;
                best_file = i;
            }
        }
        let i = best_file;
        let mut clip: i64 = 0;
        if let Some(ov) = overlaps.as_mut()
            && b[i].core.flag & BAM_FPAIRED != 0
            && b[i].core.flag & BAM_FMUNMAP == 0
        {
            let name = b[i].qname().to_vec();
            match ov[i].remove(&name) {
                None => {
                    // not seen before
                    let endpos = b[i].endpos();
                    // don't add if mate location is known and can't overlap
                    let c = &b[i].core;
                    if c.mpos == -1 || (c.tid == c.mtid && c.mpos <= endpos) {
                        ov[i].insert(name, endpos);
                    }
                }
                // seen before
                Some(v) => clip = v,
            }
        }
        // add the next merged BAM record to the depth plot
        if add_depth(
            opt,
            &mut dh,
            &inps[i].h,
            Some(&b[i]),
            clip as i32,
            i,
            out,
            log,
        )
        .is_err()
        {
            return -1;
        }
        // populate next record from this file
        while !finished[i] {
            let ret = next_rec(&mut inps[i], &mut b[i], log, &mut dh.errno);
            if ret < -1 {
                return -1;
            }
            if ret == -1 {
                to_go -= 1;
                finished[i] = true;
                break;
            }
            if skip(opt, &b[i]) {
                continue;
            }
            break;
        }
    }
    // tidy up end
    if add_depth(opt, &mut dh, &inps[0].h, None, 0, 0, out, log).is_err() {
        return -1;
    }
    0
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools depth [options] in.bam [in.bam ...]\n\
\n\
Options:\n\
\x20 -a           Output all positions (including zero depth)\n\
\x20 -a -a, -aa   Output absolutely all positions, including unused ref seqs\n\
\x20 -r REG       Specify a region in chr or chr:from-to syntax\n\
\x20 -b FILE      Use bed FILE for list of regions\n\
\x20 -f FILE      Specify list of input BAM/SAM/CRAM filenames\n\
\x20 -X           Use custom index files (in -X *.bam *.bam.bai order)\n\
\x20 -g INT       Remove specified flags from default filter-out flag list\n\
\x20 -G, --excl-flags FLAGS\n\
\x20              Add specified flags to the  default filter-out flag list\n\
\x20              [UNMAP,SECONDARY,QCFAIL,DUP]\n\
\x20     --incl-flags FLAGS\n\
\x20              Only include records with at least one the FLAGs present [0]\n\
\x20     --require-flags FLAGS\n\
\x20              Only include records with all of the FLAGs present [0]\n\
\x20 -H           Print a file header line\n\
\x20 -l INT       Minimum read length [0]\n\
\x20 -o FILE      Write output to FILE [stdout]\n\
\x20 -q, --min-BQ INT\n\
\x20              Filter bases with base quality smaller than INT [0]\n\
\x20 -Q, --min-MQ INT\n\
\x20              Filter alignments with mapping quality smaller than INT [0]\n\
\x20 -J           Include reads with deletions in depth computation\n\
\x20 -s           Do not count overlapping reads within a template\n",
    );
    sam_global_opt_help(fp, "-.--.@-.");
}

/// `main_depth`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut opt = Opt {
        header: false,
        flag: i32::from(BAM_FUNMAP | BAM_FSECONDARY | BAM_FDUP | BAM_FQCFAIL),
        incl_flag: 0,
        require_flag: 0,
        min_qual: 0,
        min_mqual: 0,
        min_len: 0,
        skip_del: true,
        all_pos: 0,
        remove_overlaps: false,
        reg: None,
        bed: None,
    };
    let mut out_file: Option<(std::fs::File, String)> = None;
    let mut file_list: Option<String> = None;
    let mut has_index_file = false;
    let ra = HasArg::Required;
    let mut lopts = vec![
        LongOpt::new("min-MQ", ra, i32::from(b'Q')),
        LongOpt::new("min-mq", ra, i32::from(b'Q')),
        LongOpt::new("min-BQ", ra, i32::from(b'q')),
        LongOpt::new("min-bq", ra, i32::from(b'q')),
        LongOpt::new("excl-flags", ra, i32::from(b'G')),
        LongOpt::new("incl-flags", ra, 1),
        LongOpt::new("require-flags", ra, 2),
    ];
    lopts.extend(global_lopts([b'-', 0, b'-', b'-', 0, b'@']));
    let mut g = Getopt::new(
        args,
        "@:q:Q:JHd:m:l:g:G:o:ar:Xf:b:s",
        &lopts,
        io.posixly_correct,
    );
    let atoi = |s: &str| opaqs_hts::cnum::atoi(s.as_bytes());
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        let flag_arg = |log: &mut Log<'_>, out: &mut dyn Write| -> Result<i32, ()> {
            let f = str2flag(&oas);
            if f < 0 {
                print_error(
                    out,
                    log.err(),
                    "depth",
                    format!("Unknown flag '{oas}'").as_bytes(),
                );
                return Err(());
            }
            Ok(f)
        };
        match c {
            0x61 => opt.all_pos += 1, // 'a'
            0x62 => {
                // 'b'
                let r = bed_read(&oas, Some(io.stdin.reborrow()), &mut log);
                if oas == "-" {
                    io.stdin = StdinSource::Closed;
                    io.stdin_is_tty = false;
                }
                match r {
                    Ok(b) => opt.bed = Some(b),
                    Err(BedReadError::Errno(e)) => {
                        print_error_errno(
                            io.stdout,
                            log.err(),
                            "depth",
                            format!("Could not read file \"{oas}\"").as_bytes(),
                            e,
                        );
                        return 1;
                    }
                }
            }
            0x66 => file_list = Some(oas), // 'f'
            0x64 | 0x6d => {}              // 'd', 'm': depth limit - now ignored
            0x67 => {
                // 'g'
                let Ok(f) = flag_arg(&mut log, io.stdout) else {
                    return 1;
                };
                opt.flag &= !f;
            }
            0x47 => {
                // 'G'
                let Ok(f) = flag_arg(&mut log, io.stdout) else {
                    return 1;
                };
                opt.flag |= f;
            }
            1 => {
                let Ok(f) = flag_arg(&mut log, io.stdout) else {
                    return 1;
                };
                opt.incl_flag |= f;
            }
            2 => {
                let Ok(f) = flag_arg(&mut log, io.stdout) else {
                    return 1;
                };
                opt.require_flag |= f;
            }
            0x6c => opt.min_len = atoi(&oas),   // 'l'
            0x48 => opt.header = true,          // 'H'
            0x71 => opt.min_qual = atoi(&oas),  // 'q'
            0x51 => opt.min_mqual = atoi(&oas), // 'Q'
            0x4a => opt.skip_del = false,       // 'J'
            0x6f => {
                // 'o': only the first one is used
                if out_file.is_some() {
                    continue;
                }
                // opened at once as C does, emptied when it is known to be no input
                match opaqs_hts::hfile::open_to_write(std::path::Path::new(&oas)) {
                    Ok(f) => out_file = Some((f, oas)),
                    Err(e) => {
                        print_error_errno(
                            io.stdout,
                            log.err(),
                            "depth",
                            format!("Cannot open \"{oas}\" for writing.").as_bytes(),
                            Some(e),
                        );
                        return 1;
                    }
                }
            }
            0x72 => opt.reg = Some(oas),        // 'r'
            0x73 => opt.remove_overlaps = true, // 's'
            0x58 => has_index_file = true,      // 'X'
            _ => {
                if c != i32::from(b'?')
                    && parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) == 0
                {
                    continue;
                }
                usage(log.err());
                return 1;
            }
        }
    }
    let mut operands = g.operands().to_vec();
    if operands.is_empty() && file_list.is_none() {
        usage(io.stdout);
        return 0;
    }
    if let Some(fl) = &file_list {
        if has_index_file {
            print_error(
                io.stdout,
                log.err(),
                "depth",
                b"The -f option cannot be combined with -X",
            );
            return 1;
        }
        let Ok(f) = read_file_list(fl, log.err()) else {
            return 1;
        };
        operands = f;
    }
    // ledger D17 (f): an -o that names an input (C has emptied it by now)
    if let Some((f, name)) = &out_file {
        let ins = operands.iter().chain(&file_list).map(String::as_str);
        if let Some(i) = crate::util::output_is_an_input(name, ins) {
            let m = crate::util::output_is_an_input_message(name, i);
            print_error(io.stdout, log.err(), "depth", &m);
            return 1;
        }
        if let Err(e) = crate::util::cut(f) {
            print_error_errno(
                io.stdout,
                log.err(),
                "depth",
                format!("Cannot open \"{name}\" for writing.").as_bytes(),
                Some(Errno::from_io(&e)),
            );
            return 1;
        }
    }
    let mut nfiles = operands.len();
    if has_index_file {
        nfiles /= 2;
    }
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let mut dups: Vec<std::fs::File> = Vec::new();
    let n_dash = operands[..nfiles].iter().filter(|f| *f == "-").count();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = io.stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(io.stdin.reborrow());
    let mut inps: Vec<Input<'_>> = Vec::with_capacity(nfiles);
    // ledger D17: "." is the whole file, as in `view`. C reads every record and writes nothing
    // for a region of its own making, exit status 0
    let whole_file = opt.reg.as_deref() == Some(".");
    for i in 0..nfiles {
        let name = &operands[i];
        let src = if name == "-" {
            match stdin_first.take() {
                Some(s) => s,
                None => dup_iter
                    .next()
                    .map_or(StdinSource::Closed, StdinSource::File),
            }
        } else {
            StdinSource::Closed
        };
        let mut fp = match sam_open_in(name, &ga, src, &mut log) {
            Ok(f) => f,
            Err(e) => {
                print_error_errno(
                    io.stdout,
                    log.err(),
                    "depth",
                    format!("Cannot open input file \"{name}\"").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        };
        {
            use opaqs_hts::cram::decode::{
                SAM_CIGAR, SAM_FLAG, SAM_MAPQ, SAM_PNEXT, SAM_POS, SAM_QNAME, SAM_QUAL, SAM_RNAME,
                SAM_RNEXT, SAM_SEQ,
            };
            // bam2depth.c:939
            let rf = SAM_FLAG
                | SAM_RNAME
                | SAM_POS
                | SAM_CIGAR
                | if opt.remove_overlaps {
                    SAM_QNAME | SAM_RNEXT | SAM_PNEXT
                } else {
                    0
                }
                | if opt.min_mqual != 0 { SAM_MAPQ } else { 0 }
                | if opt.min_len != 0 { SAM_SEQ } else { 0 }
                | if opt.min_qual != 0 { SAM_QUAL } else { 0 };
            super::cram_fields_no_md(&mut fp, Some(rf), &mut log);
        }
        // CRAM: "EOF marker is absent" comes from sam_close, by the reader's last state
        fp.defer_eof_warning();
        let Ok(mut h) = fp.hdr_read(&mut log) else {
            // C tests `header == NULL` (the array) and goes on with a NULL header, which
            // crashes or reads records without one (ledger D4); the message is the one the
            // code means
            let _ = writeln!(log.err(), "Failed to read header for \"{name}\"");
            return 1;
        };
        let mut itr = None;
        if let Some(reg) = &opt.reg {
            let fnidx = if has_index_file {
                Some(operands[i + nfiles].as_str())
            } else {
                None
            };
            let (idx, _) =
                opaqs_hts::index::sam_index_load_fp(&mut fp, name, fnidx, false, &mut log);
            let Some(idx) = idx else {
                print_error(
                    io.stdout,
                    log.err(),
                    "depth",
                    format!("cannot load index for \"{name}\"").as_bytes(),
                );
                return 1;
            };
            if whole_file {
                opaqs_hts::index::hts_idx_destroy(&mut fp, idx);
            } else {
                let Some(it) = sam_itr_querys_fp(&idx, &mut fp, &mut h, reg.as_bytes(), &mut log)
                else {
                    print_error(
                        io.stdout,
                        log.err(),
                        "depth",
                        format!("cannot parse region \"{reg}\"").as_bytes(),
                    );
                    return 1;
                };
                opaqs_hts::index::hts_idx_destroy(&mut fp, idx);
                itr = Some(it);
            }
        }
        inps.push(Input { fp, h, itr });
    }
    if whole_file {
        opt.reg = None;
    }
    // &argv[argc-nfiles]: with -X these are the index names
    let names = operands[operands.len() - nfiles..].to_vec();
    let file_name = out_file.as_ref().map(|(_, n)| n.clone());
    let mut out = match out_file {
        Some((f, _)) => Out::File(crate::util::TextFile::new(f), std::io::sink()),
        None => Out::Std(&mut *io.stdout),
    };
    let mut ret = i32::from(fastdepth_core(&opt, &names, &mut inps, &mut out, &mut log) != 0);
    for inp in &mut inps {
        inp.fp.close_eof_warning(&mut log);
    }
    if let (Out::File(mut w, _), Some(name)) = (out, file_name)
        && let Err(e) = w.flush()
        && ret == 0
    {
        print_error_errno(
            io.stdout,
            log.err(),
            "depth",
            format!("error on closing \"{name}\"").as_bytes(),
            Some(Errno::from_io(&e)),
        );
        ret = 1;
    }
    ret
}
