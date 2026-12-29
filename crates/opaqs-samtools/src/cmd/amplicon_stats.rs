//! `samtools ampliconstats` (amplicon_stats.c, the whole file): per-amplicon read counts,
//! depths, coverage, template coordinates and amplicon status for one or more files, each
//! file's block (F) and the combined block (C), in the single- and multi-reference forms.
//!
//! * The template-coordinate tables are C's khash (`KHASH_MAP_INIT_INT64`, the khash of
//!   this crate): with `-b 1` (the default) the TCOORD lines list them in bucket order; with
//!   `-b` > 1 the bucket order is the input order of `qsort(tcoord_freq_sort)`, where equal
//!   frequencies are the rule: glibc's merge sort, in the model build the UCRT `qsort` of
//!   the Windows reference. The per-file tables are merged into the global ones in their
//!   bucket order and emptied by `stats_reset` with C's deletions (tombstones), so the
//!   global tables' layout is C's too. The read-name table (`qend`) and the BED table are
//!   only asked for keys.
//! * Memory: the arrays sized by `-a`, `-l` and the reference length are kept sparse (the
//!   coverage per C index, the depths in pages, the primer lookup by position); the values
//!   read are C's. Where C's `int` products wrap or an allocation fails, C crashes or
//!   writes outside its arrays: refused (ledger D4).
//! * Refused (D4): a single-end read whose start lies outside its reference (C reads its
//!   position lookup outside the reference's part). A header reference that is not in the
//!   BED is skipped for every table size (C's `kh_exist` of `kh_end` reads past the flags
//!   from 16 buckets and crashes; the port does what the code means).
//! * `-o` naming the BED file or an input is refused before anything is written (D17 (f)).
//! * The report names this program's version on its `Samtools version` line (D2).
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
use crate::cmd::bam_ampliconclip::{BedHash, load_bed_file_multi_ref};
use crate::cmd::bam_sort::{Cx, Sh};
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::khash::KhMap;
use opaqs_hts::kstring::put_f;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{
    BAM_FMUNMAP, BAM_FPAIRED, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1,
};
use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Write;

const TCOORD_MIN_COUNT: i32 = 10;
const MAX_AMP: i32 = 1000;
const MAX_AMP_LEN: i32 = 1000;
const MAX_PRIMER_PER_AMPLICON: i32 = 4;
const MAX_DEPTH: usize = 5;

/// The largest single `calloc` taken to succeed (C crashes in `stats_free` when one
/// fails; past this the port refuses instead of guessing the machine).
const ALLOC_LIMIT: u128 = 1 << 33;

#[derive(Clone)]
struct Args {
    flag_require: u32,
    flag_filter: u32,
    max_delta: i32,
    min_depth: [i32; MAX_DEPTH],
    use_sample_name: bool,
    max_amp: i32,
    max_amp_len: i32,
    depth_bin: f64,
    tlen_adj: i32,
    argv: String,
    tcoord_min_count: i32,
    tcoord_bin: i32,
    multi_ref: bool,
}

#[derive(Clone, Copy, Default)]
struct Amp {
    left: [i64; 4],
    nleft: i32,
    right: [i64; 4],
    nright: i32,
    max_left: i64,
    min_right: i64,
    min_left: i64,
    max_right: i64,
}

/// An `int` array of C held in pages of 4096 (all zero until written).
#[derive(Default)]
struct Paged {
    pages: HashMap<usize, Box<[i32]>>,
}

const PAGE: usize = 4096;

impl Paged {
    fn get(&self, i: usize) -> i32 {
        self.pages.get(&(i / PAGE)).map_or(0, |p| p[i % PAGE])
    }
    fn add(&mut self, i: usize, d: i32) {
        let p = self
            .pages
            .entry(i / PAGE)
            .or_insert_with(|| vec![0; PAGE].into_boxed_slice());
        p[i % PAGE] = p[i % PAGE].wrapping_add(d);
    }
    fn clear(&mut self) {
        self.pages.clear();
    }
}

/// `astats_t`.
struct Stats {
    nseq: i32,
    nfiltered: i32,
    nfailprimer: i32,
    max_amp: i32,
    max_amp_len: i32,
    max_len: i64,
    nreads: Vec<i64>,
    nreads2: Vec<i64>,
    nfull_reads: Vec<f64>,
    nrperc: Vec<f64>,
    nrperc2: Vec<f64>,
    nbases: Vec<i64>,
    nbases2: Vec<i64>,
    /// by C's index `anum * max_amp_len + i - offset`
    coverage: HashMap<i64, i64>,
    /// the number of entries C allocated for the coverage (its `int` product)
    coverage_n: i64,
    covered_perc: Vec<[f64; MAX_DEPTH]>,
    covered_perc2: Vec<[f64; MAX_DEPTH]>,
    tcoord: Vec<KhMap<u64, i64>>,
    amp_dist: Vec<[i32; 3]>,
    depth_valid: Paged,
    depth_all: Paged,
    qend: HashMap<Vec<u8>, i64>,
}

/// Why `stats_alloc` fails: C crashes in `stats_free` (`kh_begin` of a NULL table).
struct AllocFail;

fn stats_alloc(max_len: i64, max_amp: i32, max_amp_len: i32) -> Result<Stats, AllocFail> {
    // calloc(n, size) with C's int arguments converted to size_t
    let fits = |n: i64, size: u128| -> bool {
        let n = n as u64; // a negative int is a huge size_t
        u128::from(n) * size <= ALLOC_LIMIT
    };
    let cov = i64::from(max_amp.wrapping_mul(max_amp_len));
    let ok = fits(i64::from(max_amp), 8)
        && fits(cov, 8)
        && fits(i64::from(max_amp), 80)
        && fits(i64::from(max_amp) + 1, 8)
        && fits(max_len, 4)
        && fits(i64::from(max_amp), 12);
    if !ok {
        return Err(AllocFail);
    }
    let n = usize::try_from(max_amp).unwrap_or(0);
    Ok(Stats {
        nseq: 0,
        nfiltered: 0,
        nfailprimer: 0,
        max_amp,
        max_amp_len,
        max_len,
        nreads: vec![0; n],
        nreads2: vec![0; n],
        nfull_reads: vec![0.0; n],
        nrperc: vec![0.0; n],
        nrperc2: vec![0.0; n],
        nbases: vec![0; n],
        nbases2: vec![0; n],
        coverage: HashMap::new(),
        coverage_n: cov,
        covered_perc: vec![[0.0; MAX_DEPTH]; n],
        covered_perc2: vec![[0.0; MAX_DEPTH]; n],
        tcoord: (0..=n).map(|_| KhMap::new()).collect(),
        amp_dist: vec![[0; 3]; n],
        depth_valid: Paged::default(),
        depth_all: Paged::default(),
        qend: HashMap::new(),
    })
}

/// `stats_reset`.
fn stats_reset(st: &mut Stats) {
    st.nseq = 0;
    st.nfiltered = 0;
    st.nfailprimer = 0;
    st.nreads.fill(0);
    st.nreads2.fill(0);
    st.nfull_reads.fill(0.0);
    st.nrperc.fill(0.0);
    st.nrperc2.fill(0.0);
    st.nbases.fill(0);
    st.nbases2.fill(0);
    st.coverage.clear();
    st.covered_perc.fill([0.0; MAX_DEPTH]);
    st.covered_perc2.fill([0.0; MAX_DEPTH]);
    // keep the keys that are likely in every file; zero their counters, delete rare ones
    for t in &mut st.tcoord {
        for k in 0..t.end() {
            if t.exist(k) {
                if *t.val(k) < 5 {
                    t.del(k);
                } else {
                    *t.val_mut(k) = 0;
                }
            }
        }
    }
    st.qend.clear();
    st.depth_valid.clear();
    st.depth_all.clear();
    st.amp_dist.fill([0; 3]);
}

/// `amplicons_t`.
struct Amps {
    namp: i32,
    len: i64,
    sites: Option<usize>,
    amp: Vec<Amp>,
    lstats: Option<Stats>,
    gstats: Option<Stats>,
    reference: Vec<u8>,
    first_amp: i32,
}

/// The output (`args->out_fp`): standard output or the `-o` file.
enum Ofp<'s, 'o> {
    Stdout(Sh<'s, 'o>),
    File(crate::util::TextFile),
}

impl Write for Ofp<'_, '_> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        match self {
            Ofp::Stdout(s) => s.write(b),
            Ofp::File(f) => f.write(b),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Ofp::Stdout(s) => s.flush(),
            Ofp::File(f) => f.flush(),
        }
    }
}

fn out(o: &mut Ofp<'_, '_>, b: &[u8]) {
    let _ = o.write_all(b);
}

/// The primer lookup of one reference (`pos2start` / `pos2end`), -1 where unset.
#[derive(Default)]
struct Lookup {
    start: HashMap<i64, i32>,
    end: HashMap<i64, i32>,
    len: i64,
}

/// `initialise_amp_pos_lookup`.
fn initialise_amp_pos_lookup(a: &Args, amps: &[Amps], r: usize, lk: &mut Lookup) {
    let max_len = amps[r].len;
    lk.start.clear();
    lk.end.clear();
    lk.len = max_len;
    let d = i64::from(a.max_delta);
    for (i, amp) in amps[r]
        .amp
        .iter()
        .take(usize::try_from(amps[r].namp).unwrap_or(0))
        .enumerate()
    {
        let i = i as i32;
        for j in 0..usize::try_from(amp.nleft).unwrap_or(0) {
            // p from left - delta to left + delta, within 1 .. max_len
            let lo = (amp.left[j] - d).max(1);
            let hi = (amp.left[j] + d).min(max_len);
            for p in lo..=hi {
                lk.start.insert(p - 1, i);
            }
        }
        for j in 0..usize::try_from(amp.nright).unwrap_or(0) {
            let lo = (amp.right[j] - d).max(1);
            let hi = (amp.right[j] + d).min(max_len);
            for p in lo..=hi {
                lk.end.insert(p - 1, i);
            }
        }
    }
}

/// `count_amplicon`.
fn count_amplicon(sites: &crate::cmd::bam_ampliconclip::BedList) -> i32 {
    let mut namp = 0;
    let mut last_rev = 0;
    for e in &sites.bp {
        if e.rev == 0 && last_rev != 0 {
            namp += 1;
        }
        last_rev = e.rev;
    }
    namp + 1
}

/// `bed2amplicon`: Err after its message.
#[allow(clippy::too_many_arguments)]
fn bed2amplicon(
    cx: &mut Cx<'_, '_, '_>,
    a: &Args,
    o: &mut Ofp<'_, '_>,
    bed: &BedHash,
    am: &mut Amps,
    do_title: bool,
) -> Result<(), ()> {
    let sites = &bed.lists[am.sites.unwrap_or(0)];
    am.namp = 0;
    let mut last_rev = 0;
    let amp = &mut am.amp;
    amp[0].max_left = 0;
    amp[0].min_right = i64::MAX;
    amp[0].min_left = i64::MAX;
    amp[0].max_right = 0;
    if do_title {
        out(o, b"# Amplicon locations from BED file.\n");
        out(
            o,
            b"# LEFT/RIGHT are <start>-<end> format and comma-separated for alt-primers.\n",
        );
        if a.multi_ref {
            out(o, b"#\n# AMPLICON\tREF\tNUMBER\tLEFT\tRIGHT\n");
        } else {
            out(o, b"#\n# AMPLICON\tNUMBER\tLEFT\tRIGHT\n");
        }
    }
    let mut j: usize = 0;
    for (i, e) in sites.bp.iter().enumerate() {
        if i == 0 && e.rev != 0 {
            cx.eprint(b"[ampliconstats] error: BED file should start with the + strand primer\n");
            return Err(());
        }
        if e.rev == 0 && last_rev != 0 {
            j += 1;
            if j as i64 >= i64::from(a.max_amp) {
                cx.eprint(
                    format!(
                        "[ampliconstats] error: too many amplicons ({j}). Use -a option to raise this.\n"
                    )
                    .as_bytes(),
                );
                return Err(());
            }
            amp[j].max_left = 0;
            amp[j].min_right = i64::MAX;
            amp[j].min_left = i64::MAX;
            amp[j].max_right = 0;
        }
        if e.rev == 0 {
            if i == 0 || last_rev != 0 {
                if j > 0 {
                    out(o, b"\n");
                }
                if a.multi_ref {
                    let mut l = b"AMPLICON\t".to_vec();
                    l.extend_from_slice(&am.reference);
                    l.extend_from_slice(format!("\t{}", j as i32 + 1 + am.first_amp).as_bytes());
                    out(o, &l);
                } else {
                    out(o, format!("AMPLICON\t{}", j + 1).as_bytes());
                }
            }
            if amp[j].nleft >= MAX_PRIMER_PER_AMPLICON {
                let e = cx.errno;
                cx.perr_errno(
                    "ampliconstats",
                    format!("too many primers per amplicon ({MAX_PRIMER_PER_AMPLICON}).\n")
                        .as_bytes(),
                    e,
                );
                return Err(());
            }
            let n = amp[j].nleft as usize;
            amp[j].left[n] = e.right;
            amp[j].nleft += 1;
            let r1 = e.right.wrapping_add(1);
            if amp[j].max_left < r1 {
                amp[j].max_left = r1;
            }
            if amp[j].min_left > r1 {
                amp[j].min_left = r1;
            }
            out(
                o,
                format!(
                    "{}{}-{}",
                    if amp[j].nleft > 1 { ',' } else { '\t' },
                    e.left.wrapping_add(1),
                    e.right
                )
                .as_bytes(),
            );
        } else {
            if amp[j].nright >= MAX_PRIMER_PER_AMPLICON {
                let e = cx.errno;
                cx.perr_errno(
                    "ampliconstats",
                    format!("too many primers per amplicon ({MAX_PRIMER_PER_AMPLICON})").as_bytes(),
                    e,
                );
                return Err(());
            }
            let n = amp[j].nright as usize;
            amp[j].right[n] = e.left;
            amp[j].nright += 1;
            let l1 = e.left.wrapping_sub(1);
            if amp[j].min_right > l1 {
                amp[j].min_right = l1;
            }
            if amp[j].max_right < l1 {
                amp[j].max_right = l1;
                let span = amp[j]
                    .max_right
                    .wrapping_sub(amp[j].min_left)
                    .wrapping_add(1);
                if span >= i64::from(a.max_amp_len) {
                    cx.eprint(
                        format!(
                            "[ampliconstats] error: amplicon longer ({}) than max_amp_len option ({})\n",
                            amp[j].max_right.wrapping_sub(amp[j].min_left).wrapping_add(2) as i32,
                            a.max_amp_len
                        )
                        .as_bytes(),
                    );
                    return Err(());
                }
            }
            out(
                o,
                format!(
                    "{}{}-{}",
                    if amp[j].nright > 1 { ',' } else { '\t' },
                    e.left.wrapping_add(1),
                    e.right
                )
                .as_bytes(),
            );
        }
        last_rev = e.rev;
    }
    if last_rev != 1 {
        out(o, b"\n");
        cx.eprint(b"[ampliconstats] error: bed file does not end on a reverse strand primer.\n");
        return Err(());
    }
    j += 1;
    am.namp = j as i32;
    out(o, b"\n");
    if j as i64 >= i64::from(a.max_amp) {
        cx.eprint(
            format!(
                "[ampliconstats] error: too many amplicons ({j}). Use -a option to raise this."
            )
            .as_bytes(),
        );
        return Err(());
    }
    Ok(())
}

/// Ledger D4 refusals of the run.
enum Stop {
    /// C fails (its messages printed, or none): -1
    Fail,
    /// refused (message printed): 1
    Refused,
}

fn refuse(cx: &mut Cx<'_, '_, '_>, msg: &str) -> Stop {
    cx.eprint(format!("[ampliconstats] error: {msg}; refused\n").as_bytes());
    Stop::Refused
}

/// `accumulate_stats`.
#[allow(clippy::too_many_lines)]
fn accumulate_stats(
    cx: &mut Cx<'_, '_, '_>,
    a: &Args,
    amps: &mut [Amps],
    lk: &Lookup,
    b: &Bam1,
) -> Result<(), Stop> {
    let r = b.core.tid as usize;
    let len = amps[r].len as i32; // C's int len
    let Some(stats) = amps[r].lstats.as_mut() else {
        return Ok(());
    };
    let amp = &amps[r].amp;
    stats.nseq += 1;
    let flag = u32::from(b.core.flag);
    if flag & a.flag_require != a.flag_require || flag & a.flag_filter != 0 {
        stats.nfiltered += 1;
        return Ok(());
    }
    let mut start = b.core.pos;
    let mut mstart = start;
    let mut end = b.endpos();
    let len64 = i64::from(len);
    let mut prev_start: i32 = 0;
    let mut prev_end: i32 = 0;
    let f = b.core.flag;
    if f & BAM_FPAIRED != 0 && f & (BAM_FSUPPLEMENTARY | BAM_FSECONDARY) == 0 {
        let name = b.qname().to_vec();
        if let Some(v) = stats.qend.remove(&name) {
            prev_start = (v & 0xffff_ffff) as i32;
            prev_end = (v >> 32) as i32;
            mstart = mstart.max(i64::from(prev_end));
        } else {
            stats.qend.insert(name, start | (end << 32));
        }
    }
    let mut i = mstart;
    while i < end && i < len64 {
        if i < 0 {
            return Err(refuse(
                cx,
                &format!(
                    "read {} starts before its reference (samtools 1.25 writes before its depth \
array here)",
                    String::from_utf8_lossy(b.qname())
                ),
            ));
        }
        stats.depth_all.add(i as usize, 1);
        i += 1;
    }
    if i < end {
        let mut m = b"record ".to_vec();
        m.extend_from_slice(b.qname());
        m.extend_from_slice(b" overhangs end of reference");
        cx.perr("ampliconstats", &m);
    }
    let lget = |t: &HashMap<i64, i32>, p: i64| -> i32 { t.get(&p).copied().unwrap_or(-1) };
    let anum: i32 = if f & BAM_FREVERSE != 0 || f & BAM_FPAIRED == 0 {
        if end - 1 >= 0 && end - 1 < len64 {
            lget(&lk.end, end - 1)
        } else {
            -1
        }
    } else if start >= 0 && start < len64 {
        lget(&lk.start, start)
    } else {
        -1
    };
    // ivar sometimes soft-clips 100% of the bases
    if end == start && a.flag_filter & u32::from(BAM_FUNMAP) != 0 {
        stats.nfiltered += 1;
        return Ok(());
    }
    if anum == -1 {
        stats.nfailprimer += 1;
    }
    if anum >= 0 {
        let au = anum as usize;
        let c = end.min(amp[au].min_right.wrapping_add(1)) - start.max(amp[au].max_left);
        if c > 0 {
            stats.nreads[au] += 1;
            stats.nbases[au] += c;
            if start < 0 {
                start = 0;
            }
            if end > len64 {
                end = len64;
            }
            let ostart = start.max(amp[au].min_left.wrapping_sub(1));
            let oend = end.min(amp[au].max_right);
            let offset = amp[au].min_left.wrapping_sub(1);
            let base = i64::from(anum.wrapping_mul(stats.max_amp_len));
            for i in ostart..oend {
                let idx = base + i - offset;
                if idx < 0 || idx >= stats.coverage_n {
                    return Err(refuse(
                        cx,
                        "an amplicon's coverage lies outside the array samtools 1.25 allocates \
(its -a and -l product wraps); samtools 1.25 writes outside it here",
                    ));
                }
                *stats.coverage.entry(idx).or_insert(0) += 1;
            }
        } else {
            stats.nfailprimer += 1;
        }
    }
    // template length in amplicon numbers
    let t_end: i64;
    let mut oth_anum: i32 = -1;
    if f & BAM_FPAIRED != 0 {
        let mut te = (if f & BAM_FREVERSE != 0 { end } else { start }) + b.core.isize;
        te += if b.core.isize > 0 {
            -i64::from(a.tlen_adj)
        } else {
            i64::from(a.tlen_adj)
        };
        if te > 0 && te < len64 && b.core.isize != 0 {
            oth_anum = if f & BAM_FREVERSE != 0 {
                lget(&lk.start, te)
            } else {
                lget(&lk.end, te)
            };
        }
        t_end = te;
    } else {
        if start < 0 || start >= lk.len {
            return Err(refuse(
                cx,
                &format!(
                    "read {} starts outside its reference (samtools 1.25 reads its primer lookup \
outside the reference there)",
                    String::from_utf8_lossy(b.qname())
                ),
            ));
        }
        oth_anum = lget(&lk.start, start);
        t_end = end;
    }
    let mut astatus = 2i32;
    if anum != -1 && oth_anum != -1 {
        astatus = i32::from(oth_anum != anum);
        if start <= t_end {
            stats.amp_dist[anum as usize][astatus as usize] += 1;
        }
    } else if anum >= 0 {
        astatus = 2;
        stats.amp_dist[anum as usize][2] += 1;
    }
    if astatus == 0 && f & (BAM_FUNMAP | BAM_FMUNMAP) == 0 {
        let half = if f & BAM_FPAIRED != 0 { 0.5 } else { 1.0 };
        let (lo, hi) = if prev_end != 0 && mstart > i64::from(prev_end) {
            (i64::from(prev_start), i64::from(prev_end))
        } else {
            (mstart, end)
        };
        if lo < hi && (lo < 0 || hi > stats.max_len) {
            return Err(refuse(
                cx,
                &format!(
                    "read {} reaches outside its reference (samtools 1.25 writes outside its \
valid-depth array here)",
                    String::from_utf8_lossy(b.qname())
                ),
            ));
        }
        if prev_end != 0 && mstart > i64::from(prev_end) {
            // 2nd read with gap to 1st; undo previous increment
            for i in prev_start..prev_end {
                stats.depth_valid.add(i as usize, -1);
            }
            stats.nfull_reads[anum as usize] -= half;
        } else {
            for i in mstart..end {
                stats.depth_valid.add(i as usize, 1);
            }
            stats.nfull_reads[anum as usize] += half;
        }
    }
    if f & BAM_FPAIRED != 0 && b.core.isize <= 0 {
        return Ok(());
    }
    let start = b.core.pos;
    let t_end = if f & BAM_FPAIRED != 0 {
        start + b.core.isize - 1
    } else {
        end
    };
    let lo = (start + 1).min(i64::from(u32::MAX));
    let hi = (t_end + 1).min(i64::from(u32::MAX));
    let tcoord = (lo as u64) | ((hi as u64) << 32);
    let t = &mut stats.tcoord[(anum + 1) as usize];
    let Ok((k, ret)) = t.put_key(tcoord) else {
        return Err(Stop::Fail);
    };
    if ret == 0 {
        *t.val_mut(k) += 1;
    } else {
        *t.val_mut(k) = 1;
    }
    *t.val_mut(k) |= i64::from(astatus) << 32;
    Ok(())
}

/// `append_lstats`.
fn append_lstats(l: &Stats, g: &mut Stats, namp: i32, all_nseq: i32) -> Result<(), ()> {
    g.nseq = g.nseq.wrapping_add(l.nseq);
    g.nfiltered = g.nfiltered.wrapping_add(l.nfiltered);
    g.nfailprimer = g.nfailprimer.wrapping_add(l.nfailprimer);
    for a in -1..namp {
        let lt = &l.tcoord[(a + 1) as usize];
        for kl in 0..lt.end() {
            if !lt.exist(kl) || *lt.val(kl) == 0 {
                continue;
            }
            let key = *lt.key_ref(kl);
            let lv = *lt.val(kl);
            let gt = &mut g.tcoord[(a + 1) as usize];
            let (kg, ret) = gt.put_key(key)?;
            let old = if ret == 0 {
                *gt.val(kg) & 0xFFFF_FFFF
            } else {
                0
            };
            *gt.val_mut(kg) = old + lv;
        }
        if a == -1 {
            continue;
        }
        let a = a as usize;
        g.nreads[a] += l.nreads[a];
        g.nreads2[a] = g.nreads2[a].wrapping_add(l.nreads[a].wrapping_mul(l.nreads[a]));
        g.nfull_reads[a] += l.nfull_reads[a];
        #[allow(clippy::cast_precision_loss)]
        let nrperc = if all_nseq != 0 {
            100.0 * l.nreads[a] as f64 / f64::from(all_nseq)
        } else {
            0.0
        };
        g.nrperc[a] += nrperc;
        g.nrperc2[a] += nrperc * nrperc;
        g.nbases[a] += l.nbases[a];
        g.nbases2[a] = g.nbases2[a].wrapping_add(l.nbases[a].wrapping_mul(l.nbases[a]));
        for d in 0..MAX_DEPTH {
            g.covered_perc[a][d] += l.covered_perc[a][d];
            g.covered_perc2[a][d] += l.covered_perc[a][d] * l.covered_perc[a][d];
        }
        for d in 0..3 {
            g.amp_dist[a][d] = g.amp_dist[a][d].wrapping_add(l.amp_dist[a][d]);
        }
    }
    for (&p, page) in &l.depth_valid.pages {
        for (k, &v) in page.iter().enumerate() {
            if v != 0 && ((p * PAGE + k) as i64) < l.max_len {
                g.depth_valid.add(p * PAGE + k, v);
            }
        }
    }
    for (&p, page) in &l.depth_all.pages {
        for (k, &v) in page.iter().enumerate() {
            if v != 0 && ((p * PAGE + k) as i64) < l.max_len {
                g.depth_all.add(p * PAGE + k, v);
            }
        }
    }
    Ok(())
}

/// `tcoord_t`.
#[derive(Clone, Copy)]
struct Tc {
    start: i32,
    end: i32,
    freq: u32,
    status: u32,
}

fn tcoord_freq_sort(t1: &Tc, t2: &Tc) -> i32 {
    if t1.freq != t2.freq {
        return t2.freq.wrapping_sub(t1.freq) as i32;
    }
    if t1.start != t2.start {
        return t1.start.wrapping_sub(t2.start);
    }
    t1.end.wrapping_sub(t2.end)
}

/// `aggregate_tcoord`.
fn aggregate_tcoord(a: &Args, tpos: &mut Vec<Tc>) {
    let n = tpos.len();
    {
        let mut cmp = |x: &Tc, y: &Tc| tcoord_freq_sort(x, y);
        if cfg!(feature = "model-win32-long") {
            crate::cmd::bam_markdup::ucrt_qsort(tpos, &mut cmp);
        } else {
            crate::cmd::bam_markdup::glibc_msort(tpos, &mut cmp);
        }
    }
    let bin = a.tcoord_bin;
    let mut j = 0usize;
    while j < n {
        let mut j2 = j + 1;
        while j2 < n {
            if tpos[j].freq != tpos[j2].freq {
                break;
            }
            if tpos[j2].start.wrapping_sub(tpos[j].start) >= bin {
                break;
            }
            j2 += 1;
        }
        // C: `if (j2-1 > j)` on size_t
        if j2 - 1 > j {
            let mut m = (j2 - 1 + j) / 2;
            while m > 1 && tpos[m].start == tpos[m - 1].start {
                m -= 1;
            }
            let mut j3 = m + 1;
            while j3 < j2 {
                if tpos[m].start != tpos[j3].start {
                    break;
                }
                if tpos[m].end.wrapping_sub(tpos[j3].end) >= bin {
                    break;
                }
                j3 += 1;
            }
            if j3 - 1 > m {
                m = (j3 - 1 + m) / 2;
            }
            tpos.swap(j, m);
            j = j2 - 1;
        }
        j += 1;
    }
    let half = bin / 2;
    let mut k = 0usize;
    for j in 0..n {
        if tpos[j].freq == 0 {
            continue;
        }
        if k < j {
            tpos[k] = tpos[j];
        }
        for j2 in j + 1..n {
            let ds = tpos[j].start.wrapping_sub(tpos[j2].start);
            let de = tpos[j].end.wrapping_sub(tpos[j2].end);
            let abs = |x: i32| if x >= 0 { x } else { x.wrapping_neg() };
            if abs(ds) < half && abs(de) < half && tpos[j].status == tpos[j2].status {
                tpos[k].freq = tpos[k].freq.wrapping_add(tpos[j2].freq);
                tpos[j2].freq = 0;
            }
        }
        k += 1;
    }
    tpos.truncate(k);
}

fn f1(x: f64, p: usize) -> String {
    let mut v = Vec::new();
    put_f(x, p, &mut v);
    String::from_utf8(v).unwrap_or_default()
}

/// `dump_stats`: Err for C's -1.
#[allow(
    clippy::too_many_lines,
    clippy::too_many_arguments,
    clippy::cast_precision_loss
)]
fn dump_stats(
    cx: &mut Cx<'_, '_, '_>,
    a: &Args,
    o: &mut Ofp<'_, '_>,
    ty: char,
    name: &[u8],
    nfile: i32,
    amps: &mut [Amps],
    local: bool,
) -> Result<(), ()> {
    let nref = amps.len();
    let nf = f64::from(nfile);
    fn pick(am: &Amps, local: bool) -> &Stats {
        if local {
            am.lstats.as_ref().expect("stats")
        } else {
            am.gstats.as_ref().expect("stats")
        }
    }
    out(o, b"# Summary stats.\n");
    out(
        o,
        format!("# Use 'grep ^{ty}SS | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    for am in amps.iter() {
        if am.sites.is_none() {
            continue;
        }
        let stats = pick(am, local);
        let nmatch = stats.nseq - stats.nfiltered - stats.nfailprimer;
        let mut nr = name.to_vec();
        if a.multi_ref {
            nr.push(b'\t');
            nr.extend_from_slice(&am.reference);
        }
        let line = |o: &mut Ofp<'_, '_>, what: &str, v: String| {
            let mut l = format!("{ty}SS\t").into_bytes();
            l.extend_from_slice(&nr);
            l.extend_from_slice(format!("\t{what}\t{v}\n").as_bytes());
            out(o, &l);
        };
        line(o, "raw total sequences:", stats.nseq.to_string());
        line(o, "filtered sequences:", stats.nfiltered.to_string());
        line(o, "failed primer match:", stats.nfailprimer.to_string());
        line(o, "matching sequences:", nmatch.to_string());
        let mut d = 0usize;
        loop {
            let (mut start, mut covered, mut total) = (0i64, 0i64, 0i64);
            for (i, amp) in am.amp.iter().take(am.namp as usize).enumerate() {
                let offset = amp.min_left.wrapping_sub(1);
                if amp.min_right.wrapping_sub(amp.min_left) > i64::from(stats.max_amp_len) {
                    let mut m = format!(
                        "[ampliconstats] error: Maximum amplicon length ({}) exceeded for '",
                        stats.max_amp
                    )
                    .into_bytes();
                    m.extend_from_slice(name);
                    m.extend_from_slice(b"'\n");
                    cx.eprint(&m);
                    return Err(());
                }
                let base = i64::from((i as i32).wrapping_mul(stats.max_amp_len));
                let lo = start.max(amp.max_left.wrapping_sub(1));
                let hi = start.max(amp.min_right);
                for j in lo..hi {
                    let idx = base + j - offset;
                    if idx < 0 || idx >= stats.coverage_n {
                        let _ = refuse(
                            cx,
                            "an amplicon's coverage lies outside the array samtools 1.25 \
allocates (its -a and -l product wraps); samtools 1.25 reads outside it here",
                        );
                        return Err(());
                    }
                    if stats.coverage.get(&idx).copied().unwrap_or(0) >= i64::from(a.min_depth[d]) {
                        covered += 1;
                    }
                    total += 1;
                }
                start = start.max(amp.min_right);
            }
            let mut l = format!("{ty}SS\t").into_bytes();
            l.extend_from_slice(&nr);
            l.extend_from_slice(
                format!(
                    "\tconsensus depth count < {} and >= {}:\t{}\t{}\n",
                    a.min_depth[d],
                    a.min_depth[d],
                    total - covered,
                    covered
                )
                .as_bytes(),
            );
            out(o, &l);
            d += 1;
            if !(d < MAX_DEPTH && a.min_depth[d] != 0) {
                break;
            }
        }
    }
    let head = |o: &mut Ofp<'_, '_>, text: &str| out(o, text.as_bytes());
    let named = |o: &mut Ofp<'_, '_>, tag: &str| {
        let mut l = format!("{ty}{tag}\t").into_bytes();
        l.extend_from_slice(name);
        out(o, &l);
    };
    // read counts
    head(o, "# Absolute matching read counts per amplicon.\n");
    head(
        o,
        &format!("# Use 'grep ^{ty}READS | cut -f 2-' to extract this part.\n"),
    );
    named(o, "READS");
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for i in 0..am.namp as usize {
            out(o, format!("\t{}", s.nreads[i]).as_bytes());
        }
    }
    out(o, b"\n");
    named(o, "VDEPTH");
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for i in 0..am.namp as usize {
            out(
                o,
                format!("\t{}", opaqs_hts::cnum::c_int(s.nfull_reads[i])).as_bytes(),
            );
        }
    }
    out(o, b"\n");
    if ty == 'C' {
        out(o, b"CREADS\tMEAN");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            for i in 0..am.namp as usize {
                out(
                    o,
                    format!("\t{}", f1(s.nreads[i] as f64 / nf, 1)).as_bytes(),
                );
            }
        }
        out(o, b"\n");
        out(o, b"CREADS\tSTDDEV");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            for i in 0..am.namp as usize {
                let n1 = s.nreads[i] as f64;
                let v = if nfile > 1 && s.nreads2[i] > 0 {
                    (s.nreads2[i] as f64 / nf - (n1 / nf) * (n1 / nf)).sqrt()
                } else {
                    0.0
                };
                out(o, format!("\t{}", f1(v, 1)).as_bytes());
            }
        }
        out(o, b"\n");
    }
    head(o, "# Read percentage of distribution between amplicons.\n");
    head(
        o,
        &format!("# Use 'grep ^{ty}RPERC | cut -f 2-' to extract this part.\n"),
    );
    named(o, "RPERC");
    let mut all_nseq: i32 = 0;
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        all_nseq = all_nseq.wrapping_add(s.nseq - s.nfiltered - s.nfailprimer);
    }
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for i in 0..am.namp as usize {
            let v = if ty == 'C' {
                s.nrperc[i] / nf
            } else if all_nseq != 0 {
                100.0 * s.nreads[i] as f64 / f64::from(all_nseq)
            } else {
                0.0
            };
            out(o, format!("\t{}", f1(v, 3)).as_bytes());
        }
    }
    out(o, b"\n");
    if ty == 'C' {
        out(o, b"CRPERC\tMEAN");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            for i in 0..am.namp as usize {
                out(o, format!("\t{}", f1(s.nrperc[i] / nf, 3)).as_bytes());
            }
        }
        out(o, b"\n");
        out(o, b"CRPERC\tSTDDEV");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            for i in 0..am.namp as usize {
                let n1 = s.nrperc[i];
                let v = s.nrperc2[i] / nf - (n1 / nf) * (n1 / nf);
                out(
                    o,
                    format!("\t{}", f1(if v > 0.0 { v.sqrt() } else { 0.0 }, 3)).as_bytes(),
                );
            }
        }
        out(o, b"\n");
    }
    head(o, "# Read depth per amplicon.\n");
    head(
        o,
        &format!("# Use 'grep ^{ty}DEPTH | cut -f 2-' to extract this part.\n"),
    );
    named(o, "DEPTH");
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for (i, amp) in am.amp.iter().take(am.namp as usize).enumerate() {
            let nseq = s.nseq - s.nfiltered - s.nfailprimer;
            let alen = amp.min_right.wrapping_sub(amp.max_left).wrapping_add(1);
            let v = if nseq != 0 {
                opaqs_hts::cnum::c_div(s.nbases[i] as f64, alen as f64)
            } else {
                0.0
            };
            out(o, format!("\t{}", f1(v, 1)).as_bytes());
        }
    }
    out(o, b"\n");
    if ty == 'C' {
        out(o, b"CDEPTH\tMEAN");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            let nseq = s.nseq - s.nfiltered - s.nfailprimer;
            for (i, amp) in am.amp.iter().take(am.namp as usize).enumerate() {
                let alen = amp.min_right.wrapping_sub(amp.max_left).wrapping_add(1);
                let v = if nseq != 0 {
                    opaqs_hts::cnum::c_div(
                        opaqs_hts::cnum::c_div(s.nbases[i] as f64, alen as f64),
                        nf,
                    )
                } else {
                    0.0
                };
                out(o, format!("\t{}", f1(v, 1)).as_bytes());
            }
        }
        out(o, b"\n");
        out(o, b"CDEPTH\tSTDDEV");
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            for (i, amp) in am.amp.iter().take(am.namp as usize).enumerate() {
                let alen = amp.min_right.wrapping_sub(amp.max_left).wrapping_add(1) as f64;
                let n1 = opaqs_hts::cnum::c_div(s.nbases[i] as f64, alen);
                let v = opaqs_hts::cnum::c_div(
                    opaqs_hts::cnum::c_div(s.nbases2[i] as f64, alen * alen),
                    nf,
                ) - (n1 / nf) * (n1 / nf);
                out(
                    o,
                    format!("\t{}", f1(if v > 0.0 { v.sqrt() } else { 0.0 }, 1)).as_bytes(),
                );
            }
        }
        out(o, b"\n");
    }
    // percent coverage
    if ty == 'F' {
        out(o, b"# Percentage coverage per amplicon\n");
        head(o, "# Use 'grep ^FPCOV | cut -f 2-' to extract this part.\n");
        let mut d = 0usize;
        loop {
            let mut l = format!("FPCOV-{}\t", a.min_depth[d]).into_bytes();
            l.extend_from_slice(name);
            out(o, &l);
            for r in 0..nref {
                if amps[r].sites.is_none() {
                    continue;
                }
                let namp = amps[r].namp as usize;
                for i in 0..namp {
                    let amp = amps[r].amp[i];
                    let stats = if local {
                        amps[r].lstats.as_mut().expect("stats")
                    } else {
                        amps[r].gstats.as_mut().expect("stats")
                    };
                    let mut covered = 0i32;
                    if amp.min_right.wrapping_sub(amp.min_left) > i64::from(stats.max_amp_len) {
                        let mut m = format!(
                            "[ampliconstats] error: Maximum amplicon length ({}) exceeded for '",
                            stats.max_amp
                        )
                        .into_bytes();
                        m.extend_from_slice(name);
                        m.extend_from_slice(b"'\n");
                        cx.eprint(&m);
                        return Err(());
                    }
                    let offset = amp.min_left.wrapping_sub(1);
                    let base = (i as i32).wrapping_mul(stats.max_amp_len);
                    for j in amp.max_left.wrapping_sub(1)..amp.min_right {
                        // int apos
                        let apos = i64::from(base.wrapping_add((j - offset) as i32));
                        if apos < 0 || apos >= stats.coverage_n {
                            let _ = refuse(
                                cx,
                                "an amplicon's coverage lies outside the array samtools 1.25 \
allocates (its -a and -l product wraps); samtools 1.25 reads outside it here",
                            );
                            return Err(());
                        }
                        if stats.coverage.get(&apos).copied().unwrap_or(0)
                            >= i64::from(a.min_depth[d])
                        {
                            covered += 1;
                        }
                    }
                    let alen = amp.min_right.wrapping_sub(amp.max_left).wrapping_add(1);
                    let v = opaqs_hts::cnum::c_div(100.0 * f64::from(covered), alen as f64);
                    stats.covered_perc[i][d] = v;
                    out(o, format!("\t{}", f1(v, 2)).as_bytes());
                }
            }
            out(o, b"\n");
            d += 1;
            if !(d < MAX_DEPTH && a.min_depth[d] != 0) {
                break;
            }
        }
    } else if ty == 'C' {
        let mut d = 0usize;
        loop {
            out(o, format!("CPCOV-{}\tMEAN", a.min_depth[d]).as_bytes());
            for am in amps.iter().filter(|m| m.sites.is_some()) {
                let s = pick(am, local);
                for i in 0..am.namp as usize {
                    out(
                        o,
                        format!("\t{}", f1(s.covered_perc[i][d] / nf, 1)).as_bytes(),
                    );
                }
            }
            out(o, b"\n");
            out(o, format!("CPCOV-{}\tSTDDEV", a.min_depth[d]).as_bytes());
            for am in amps.iter().filter(|m| m.sites.is_some()) {
                let s = pick(am, local);
                for i in 0..am.namp as usize {
                    let n1 = s.covered_perc[i][d] / nf;
                    let v = s.covered_perc2[i][d] / nf - n1 * n1;
                    out(
                        o,
                        format!("\t{}", f1(if v > 0.0 { v.sqrt() } else { 0.0 }, 1)).as_bytes(),
                    );
                }
            }
            out(o, b"\n");
            d += 1;
            if !(d < MAX_DEPTH && a.min_depth[d] != 0) {
                break;
            }
        }
    }
    // depth per reference base: all data, then valid amplicon data
    for (valid, title, tag) in [
        (
            false,
            "# Depth per reference base for ALL data.\n",
            "DP_ALL",
        ),
        (
            true,
            "# Depth per reference base for full-length valid amplicon data.\n",
            "DP_VALID",
        ),
    ] {
        head(o, title);
        head(
            o,
            &format!("# Use 'grep ^{ty}{tag} | cut -f 2-' to extract this part.\n"),
        );
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = pick(am, local);
            named(o, tag);
            if a.multi_ref {
                out(o, b"\t");
                out(o, &am.reference);
            }
            let dep = if valid { &s.depth_valid } else { &s.depth_all };
            let n = am.len;
            let mut line = Vec::new();
            let bin = a.depth_bin;
            let mut i = 0i64;
            while i < n {
                let v0 = dep.get(i as usize);
                let (mut dmin, mut dmax) = (v0, v0);
                let mut dmid = f64::from(dmin + dmax) / 2.0;
                let mut low = dmid * (1.0 - bin);
                let mut high = dmid * (1.0 + bin);
                let mut j = i + 1;
                while j < n {
                    let d = dep.get(j as usize);
                    if f64::from(d) < low || f64::from(d) > high {
                        break;
                    }
                    if dmin > d {
                        dmin = d;
                        dmid = f64::from(dmin.wrapping_add(dmax)) / 2.0;
                        low = dmid * (1.0 - bin);
                        high = dmid * (1.0 + bin);
                    } else if dmax < d {
                        dmax = d;
                        dmid = f64::from(dmin.wrapping_add(dmax)) / 2.0;
                        low = dmid * (1.0 - bin);
                        high = dmid * (1.0 + bin);
                    }
                    j += 1;
                }
                line.extend_from_slice(
                    format!("\t{},{}", opaqs_hts::cnum::c_int(dmid), (j - i) as i32).as_bytes(),
                );
                i = j;
            }
            line.push(b'\n');
            out(o, &line);
        }
    }
    // TCOORD
    head(o, "# Distribution of aligned template coordinates.\n");
    head(
        o,
        &format!("# Use 'grep ^{ty}TCOORD | cut -f 2-' to extract this part.\n"),
    );
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        let lo: i32 = if nref == 1 { -1 } else { 0 };
        for i in lo..am.namp {
            let t = &s.tcoord[(i + 1) as usize];
            let mut tpos: Vec<Tc> = Vec::new();
            for k in 0..t.end() {
                if !t.exist(k) || (*t.val(k) & 0xFFFF_FFFF) == 0 {
                    continue;
                }
                let key = *t.key_ref(k);
                let v = *t.val(k);
                tpos.push(Tc {
                    start: (key & 0xffff_ffff) as u32 as i32,
                    end: (key >> 32) as u32 as i32,
                    freq: (v & 0xffff_ffff) as u32,
                    status: (v >> 32) as u32,
                });
            }
            if a.tcoord_bin > 1 {
                aggregate_tcoord(a, &mut tpos);
            }
            let mut l = format!("{ty}TCOORD\t").into_bytes();
            l.extend_from_slice(name);
            l.extend_from_slice(format!("\t{}", i + 1 + am.first_amp).as_bytes());
            for tp in &tpos {
                // uint32_t against an int converted to unsigned
                if tp.freq < a.tcoord_min_count as u32 {
                    continue;
                }
                l.extend_from_slice(
                    format!("\t{},{},{},{}", tp.start, tp.end, tp.freq, tp.status).as_bytes(),
                );
            }
            l.push(b'\n');
            out(o, &l);
        }
    }
    // amplicon status
    head(o, "# Classification of amplicon status.  Columns are\n");
    head(
        o,
        "# number with both primers from this amplicon, number with\n",
    );
    head(
        o,
        "# primers from different amplicon, and number with a position\n",
    );
    head(o, "# not matching any valid amplicon primer site\n");
    head(
        o,
        &format!("# Use 'grep ^{ty}AMP | cut -f 2-' to extract this part.\n"),
    );
    named(o, "AMP");
    out(o, b"\t0");
    let mut ad = [0i32; 3];
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for i in 0..am.namp as usize {
            for k in 0..3 {
                ad[k] = ad[k].wrapping_add(s.amp_dist[i][k]);
            }
        }
    }
    out(o, format!("\t{}\t{}\t{}\n", ad[0], ad[1], ad[2]).as_bytes());
    for am in amps.iter().filter(|m| m.sites.is_some()) {
        let s = pick(am, local);
        for i in 0..am.namp as usize {
            named(o, "AMP");
            out(
                o,
                format!(
                    "\t{}\t{}\t{}\t{}\n",
                    i as i32 + 1 + am.first_amp,
                    s.amp_dist[i][0],
                    s.amp_dist[i][1],
                    s.amp_dist[i][2]
                )
                .as_bytes(),
            );
        }
    }
    Ok(())
}

/// The reference length of `get_ref_len(header, SQ)`.
fn get_ref_len(h: &mut SamHdr, sq: &[u8], cx: &mut Cx<'_, '_, '_>) -> i64 {
    let tid = h.name2tid(sq, &mut cx.log);
    if tid >= 0 { h.tid2len(tid) } else { -1 }
}

/// `amplicon_stats`: 0, -1 (C's failure), or 1 (refused).
#[allow(clippy::too_many_lines)]
fn amplicon_stats(
    cx: &mut Cx<'_, '_, '_>,
    a: &Args,
    o: &mut Ofp<'_, '_>,
    bed: &BedHash,
    files: &[String],
    ga: &GlobalArgs,
    io_stdin: &mut opaqs_hts::hfile::StdinSource<'_>,
) -> i32 {
    let mut amps: Vec<Amps> = Vec::new();
    let mut nref = 0usize;
    if !files.is_empty() {
        let mut fp = match sam_open_in(&files[0], ga, io_stdin.reborrow(), &mut cx.log) {
            Ok(f) => f,
            Err(e) => {
                cx.perr_errno(
                    "ampliconstats",
                    format!("Cannot open input file \"{}\"", files[0]).as_bytes(),
                    Some(e),
                );
                return -1;
            }
        };
        let Ok(mut header) = fp.hdr_read(&mut cx.log) else {
            return -1;
        };
        if let Some(e) = fp.errno() {
            cx.errno = Some(e);
        }
        nref = header.nref();
        amps = (0..nref)
            .map(|_| Amps {
                namp: 0,
                len: 0,
                sites: None,
                amp: Vec::new(),
                lstats: None,
                gstats: None,
                reference: Vec::new(),
                first_amp: 0,
            })
            .collect();
        out(o, b"# Summary statistics, used for scaling the plots.\n");
        out(
            o,
            format!("SS\tSamtools version: {}\n", crate::VERSION).as_bytes(),
        );
        out(o, format!("SS\tCommand line: {}\n", a.argv).as_bytes());
        out(
            o,
            format!("SS\tNumber of files:\t{}\n", files.len()).as_bytes(),
        );
        for i in 0..nref {
            let name = header
                .tid2name(i as i32)
                .map(<[u8]>::to_vec)
                .unwrap_or_default();
            let Some(li) = bed.get(&name) else {
                // a reference that is not in the BED is skipped. C asks `kh_exist(bed_hash,
                // kh_end)` here: below 16 buckets that reads unused (empty) flag bits, from
                // 16 buckets the flags word past the table, and the reference crashes. The
                // port does what the code means for every size (as for `bed_filter` in
                // phase 2: the result without the overflow).
                continue;
            };
            let sites = &bed.lists[li];
            let am = &mut amps[i];
            am.reference.clone_from(&name);
            am.sites = Some(li);
            am.namp = count_amplicon(sites);
            am.amp = vec![Amp::default(); sites.bp.len()];
            if a.multi_ref {
                let mut l = b"SS\tNumber of amplicons:\t".to_vec();
                l.extend_from_slice(&name);
                l.extend_from_slice(format!("\t{}\n", am.namp).as_bytes());
                out(o, &l);
            } else {
                out(
                    o,
                    format!("SS\tNumber of amplicons:\t{}\n", am.namp).as_bytes(),
                );
            }
            let len = get_ref_len(&mut header, &name, cx);
            am.len = len;
            if a.multi_ref {
                let mut l = b"SS\tReference length:\t".to_vec();
                l.extend_from_slice(&name);
                l.extend_from_slice(format!("\t{len}\n").as_bytes());
                out(o, &l);
            } else {
                out(o, format!("SS\tReference length:\t{len}\n").as_bytes());
            }
            match (
                stats_alloc(len, a.max_amp, a.max_amp_len),
                stats_alloc(len, a.max_amp, a.max_amp_len),
            ) {
                (Ok(l), Ok(g)) => {
                    am.lstats = Some(l);
                    am.gstats = Some(g);
                }
                _ => {
                    let _ = refuse(
                        cx,
                        "an allocation sized by -a, -l or the reference length cannot succeed \
(samtools 1.25 crashes when it fails)",
                    );
                    return 1;
                }
            }
        }
        let _ = fp.close();
    }
    out(o, b"SS\tEnd of summary\n");
    let mut offset = 0i32;
    for i in 0..nref {
        if amps[i].sites.is_none() {
            continue;
        }
        amps[i].first_amp = offset;
        let mut am = std::mem::replace(
            &mut amps[i],
            Amps {
                namp: 0,
                len: 0,
                sites: None,
                amp: Vec::new(),
                lstats: None,
                gstats: None,
                reference: Vec::new(),
                first_amp: 0,
            },
        );
        let r = bed2amplicon(cx, a, o, bed, &mut am, i == 0);
        amps[i] = am;
        if r.is_err() {
            return -1;
        }
        offset = offset.wrapping_add(amps[i].namp);
    }
    let mut lk = Lookup::default();
    for f in files {
        let mut fp = match sam_open_in(f, ga, io_stdin.reborrow(), &mut cx.log) {
            Ok(fp) => fp,
            Err(e) => {
                cx.perr_errno(
                    "ampliconstats",
                    format!("Cannot open input file \"{f}\"").as_bytes(),
                    Some(e),
                );
                return -1;
            }
        };
        let Ok(mut header) = fp.hdr_read(&mut cx.log) else {
            return -1;
        };
        if let Some(e) = fp.errno() {
            cx.errno = Some(e);
        }
        let consistent = nref == header.nref()
            && (0..nref).all(|r| {
                amps[r].sites.is_none()
                    || (header.tid2name(r as i32) == Some(&amps[r].reference[..])
                        && amps[r].len == header.tid2len(r as i32))
            });
        if !consistent {
            let e = cx.errno;
            cx.perr_errno(
                "ampliconstats",
                b"SAM headers are not consistent across input files",
                e,
            );
            return -1;
        }
        let mut sname: Option<Vec<u8>> = None;
        if a.use_sample_name {
            sname = header.find_tag_id(b"RG", b"", b"", b"SM", &mut cx.log);
        }
        let sname = sname.unwrap_or_else(|| {
            let fb = f.as_bytes();
            let nstart = fb.iter().rposition(|&c| c == b'/').map_or(0, |p| p + 1);
            let rest = &fb[nstart..];
            let mut nend = fb.len();
            if let Some(dot) = rest.iter().rposition(|&c| c == b'.') {
                let ext = &rest[dot..];
                if ext == b".bam" || ext == b".sam" || ext == b".cram" {
                    nend = nstart + dot;
                }
            }
            if nend - nstart >= 8192 {
                nend = nstart + 8191;
            }
            fb[nstart..nend].to_vec()
        });
        for am in &mut amps {
            if am.sites.is_some()
                && let Some(s) = am.lstats.as_mut()
            {
                stats_reset(s);
            }
        }
        let mut last_ref: i32 = -9;
        let r = loop {
            let mut b = Bam1::default();
            let r = fp.read1(&mut header, &mut b, &mut cx.log);
            cx.note_read(&mut fp);
            if r < 0 {
                break r;
            }
            if b.core.tid < 0 {
                continue;
            }
            if last_ref != b.core.tid {
                last_ref = b.core.tid;
                initialise_amp_pos_lookup(a, &amps, last_ref as usize, &mut lk);
            }
            match accumulate_stats(cx, a, &mut amps, &lk, &b) {
                Ok(()) => {}
                Err(Stop::Fail) => return -1,
                Err(Stop::Refused) => return 1,
            }
        };
        if r < -1 {
            let e = cx.errno;
            cx.perr_errno("ampliconstats", b"Fail reading record", e);
            return -1;
        }
        let _ = fp.close();
        if dump_stats(cx, a, o, 'F', &sname, files.len() as i32, &mut amps, true).is_err() {
            return -1;
        }
        // append_stats
        let mut all_nseq = 0i32;
        for am in amps.iter().filter(|m| m.sites.is_some()) {
            let s = am.lstats.as_ref().expect("stats");
            all_nseq = all_nseq.wrapping_add(s.nseq - s.nfiltered - s.nfailprimer);
        }
        for am in amps.iter_mut().filter(|m| m.sites.is_some()) {
            let namp = am.namp;
            let (Some(l), Some(g)) = (am.lstats.as_ref(), am.gstats.as_mut()) else {
                continue;
            };
            if append_lstats(l, g, namp, all_nseq).is_err() {
                return -1;
            }
        }
    }
    if dump_stats(
        cx,
        a,
        o,
        'C',
        b"COMBINED",
        files.len() as i32,
        &mut amps,
        false,
    )
    .is_err()
    {
        return -1;
    }
    0
}

fn usage(fp: &mut dyn Write, a: &Args, status: i32) -> i32 {
    let _ = fp.write_all(
        format!(
            "\nUsage: samtools ampliconstats [options] primers.bed *.bam > astats.txt\n\nOptions:\n\
\x20 -f, --required-flag STR|INT\n\
\x20              Only include reads with all of the FLAGs present [0x{:X}]\n\
\x20 -F, --filter-flag STR|INT\n\
\x20              Only include reads with none of the FLAGs present [0x{:X}]\n\
\x20 -a, --max-amplicons INT\n\
\x20              Change the maximum number of amplicons permitted [{MAX_AMP}]\n\
\x20 -l, --max-amplicon-length INT\n\
\x20              Change the maximum length of an individual amplicon [{MAX_AMP_LEN}]\n\
\x20 -d, --min-depth INT[,INT]...\n\
\x20              Minimum base depth(s) to consider position covered [{}]\n\
\x20 -m, --pos-margin INT\n\
\x20              Margin of error for matching primer positions [{}]\n\
\x20 -o, --output FILE\n\
\x20              Specify output file [stdout if unset]\n\
\x20 -s, --use-sample-name\n\
\x20              Use the sample name from the first @RG header line\n\
\x20 -t, --tlen-adjust INT\n\
\x20              Add/subtract from TLEN; use when clipping but no fixmate step\n\
\x20 -b, --tcoord-bin INT\n\
\x20              Bin template start,end positions into multiples of INT[1]\n\
\x20 -c, --tcoord-min-count INT\n\
\x20              Minimum template start,end frequency for recording [{TCOORD_MIN_COUNT}]\n\
\x20 -D, --depth-bin FRACTION\n\
\x20              Merge FDP values within +/- FRACTION together\n\
\x20 -S, --single-ref\n\
\x20              Force single-ref (<=1.12) output format\n",
            a.flag_require,
            a.flag_filter & 0xffff,
            a.min_depth[0],
            a.max_delta
        )
        .as_bytes(),
    );
    sam_global_opt_help(fp, "I.--.@");
    status
}

fn c_atoi(cx: &mut Cx<'_, '_, '_>, s: &str) -> i32 {
    let (v, _, e) = opaqs_hts::record::strtol_errno(s.as_bytes(), 10);
    let (v, e) = if cfg!(feature = "model-win32-long") {
        let c = v.clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        (c, e || c != v)
    } else {
        (v, e)
    };
    if e {
        cx.errno = Some(Errno::Range);
    }
    v as i32
}

/// `main_ampliconstats`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'I', 0, b'-', b'-', 0, b'@']);
    for (n, h, v) in [
        ("help", No, i32::from(b'h')),
        ("flag-require", Required, i32::from(b'f')),
        ("flag-filter", Required, i32::from(b'F')),
        ("min-depth", Required, i32::from(b'd')),
        ("output", Required, i32::from(b'o')),
        ("pos-margin", Required, i32::from(b'm')),
        ("use-sample-name", No, i32::from(b's')),
        ("max-amplicons", Required, i32::from(b'a')),
        ("max-amplicon-length", Required, i32::from(b'l')),
        ("tlen-adjust", Required, i32::from(b't')),
        ("tcoord-min-count", Required, i32::from(b'c')),
        ("tcoord-bin", Required, i32::from(b'b')),
        ("depth-bin", Required, i32::from(b'D')),
        ("single-ref", No, i32::from(b'S')),
    ] {
        lopts.push(LongOpt::new(n, h, v));
    }
    let mut ga = GlobalArgs::default();
    let mut a = Args {
        flag_require: 0,
        flag_filter: 0x10B04,
        max_delta: 30,
        min_depth: [1, 0, 0, 0, 0],
        use_sample_name: false,
        max_amp: MAX_AMP,
        max_amp_len: MAX_AMP_LEN,
        depth_bin: 0.01,
        tlen_adj: 0,
        argv: String::new(),
        tcoord_min_count: TCOORD_MIN_COUNT,
        tcoord_bin: 1,
        multi_ref: true,
    };
    let oargs = a.clone();
    let mut ofiles: Vec<String> = Vec::new();
    let mut g = Getopt::new(
        argv,
        "?hf:F:@:p:m:d:sa:l:t:o:c:b:D:S",
        &lopts,
        io.posixly_correct,
    );
    loop {
        let c = g.next(cx.log.err());
        // C's loop stops at 0 too (`> 0`)
        if c == END || c == 0 {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match u8::try_from(c).unwrap_or(0) {
            b'f' => {
                let t = opaqs_hts::record::str2flag(&oa);
                if t < 0 {
                    cx.perr("ampliconstats", format!("Unknown flag '{oa}'\n").as_bytes());
                    return 1;
                }
                a.flag_require = t as u32;
            }
            b'F' => {
                let t = opaqs_hts::record::str2flag(&oa);
                if a.flag_filter & 0x10000 != 0 {
                    a.flag_filter = 0;
                }
                if t < 0 {
                    cx.perr("ampliconstats", format!("Unknown flag '{oa}'\n").as_bytes());
                    return 1;
                }
                a.flag_filter |= t as u32;
            }
            b'm' => a.max_delta = c_atoi(&mut cx, &oa),
            b'D' => a.depth_bin = opaqs_hts::sam::strtod(oa.as_bytes(), 0).0,
            b'd' => {
                let bytes = oa.as_bytes();
                let mut d = 0usize;
                let mut cp = 0usize;
                loop {
                    let (n, used, e) = opaqs_hts::record::strtol_errno(&bytes[cp..], 10);
                    if e {
                        cx.errno = Some(Errno::Range);
                    }
                    a.min_depth[d] = if cfg!(feature = "model-win32-long") {
                        n.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
                    } else {
                        n as i32
                    };
                    d += 1;
                    let ep = cp + used;
                    if bytes.get(ep) != Some(&b',') {
                        break;
                    }
                    cp = ep + 1;
                    if d >= MAX_DEPTH {
                        break;
                    }
                }
            }
            b'a' => a.max_amp = c_atoi(&mut cx, &oa).wrapping_add(1),
            b'l' => a.max_amp_len = c_atoi(&mut cx, &oa).wrapping_add(1),
            b'c' => a.tcoord_min_count = c_atoi(&mut cx, &oa),
            b'b' => {
                a.tcoord_bin = c_atoi(&mut cx, &oa);
                if a.tcoord_bin < 1 {
                    a.tcoord_bin = 1;
                }
            }
            b't' => a.tlen_adj = c_atoi(&mut cx, &oa),
            b's' => a.use_sample_name = true,
            b'o' => {
                // opened at once as C does (fopen "w" truncates): created here, cut after
                // the operands are known to be no input (ledger D17 (f))
                match std::fs::OpenOptions::new()
                    .write(true)
                    .create(true)
                    .truncate(false)
                    .open(&oa)
                {
                    Ok(_) => ofiles.push(oa),
                    Err(e) => {
                        let en = Errno::from_io(&e);
                        cx.errno = Some(en);
                        cx.eprint(format!("{oa}: {}\n", en.strerror()).as_bytes());
                        return 1;
                    }
                }
            }
            b'S' => a.multi_ref = false,
            b'?' => return usage(cx.log.err(), &oargs, 1),
            b'h' => {
                let mut sh = Sh(&stdout_cell);
                return usage(&mut sh, &oargs, 0);
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    // C prints the usage and goes on
                    usage(cx.log.err(), &oargs, 1);
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.is_empty() {
        let mut sh = Sh(&stdout_cell);
        return usage(&mut sh, &oargs, 0);
    }
    if operands.len() <= 1 {
        // isatty(STDIN_FILENO): ENOTTY on Linux when it is not a terminal
        if io.stdin_is_tty {
            return usage(cx.log.err(), &oargs, 1);
        }
        cx.errno = Some(Errno::NoTty);
    }
    // ledger D17 (f): an -o that names the BED file or an input
    for of in &ofiles {
        if let Some(i) = crate::util::output_is_an_input(of, operands.iter().map(String::as_str)) {
            cx.eprint(
                format!(
                    "[ampliconstats] error: the output \"{of}\" is the same file as the input \"{i}\" \
(samtools 1.25 overwrites it before reading it); refused\n"
                )
                .as_bytes(),
            );
            return 1;
        }
    }
    let mut out_file: Option<std::fs::File> = None;
    for of in &ofiles {
        match std::fs::File::create(of) {
            Ok(f) => out_file = Some(f),
            Err(e) => {
                cx.eprint(format!("{of}: {}\n", Errno::from_io(&e).strerror()).as_bytes());
                return 1;
            }
        }
    }
    let mut bed_stdin = if operands[0] == "-" {
        io.stdin.try_dup()
    } else {
        None
    };
    let mut none: &[u8] = b"";
    let bed_src = match bed_stdin.as_mut() {
        Some(f) => opaqs_hts::hfile::StdinSource::File(f),
        None => opaqs_hts::hfile::StdinSource::Stream(&mut none),
    };
    let Ok((bed, _)) = load_bed_file_multi_ref(&mut cx, &operands[0], bed_src, true, false) else {
        let e = cx.errno;
        cx.perr_errno(
            "ampliconstats",
            format!("Could not read file \"{}\"", operands[0]).as_bytes(),
            e,
        );
        return 1;
    };
    let ref_count = bed.size();
    if ref_count == 0 {
        return 1;
    }
    if ref_count > 1 && !a.multi_ref {
        cx.perr(
            "ampliconstats",
            b"Single-ref mode is not permitted for BED files\ncontaining more than one reference.",
        );
        return 1;
    }
    a.argv = g.argv().join(" ").replace('\t', " ");
    let files: Vec<String> = if operands.len() == 1 {
        vec!["-".to_string()]
    } else {
        operands[1..].to_vec()
    };
    let sh = Sh(&stdout_cell);
    let mut o = match out_file {
        Some(f) => Ofp::File(crate::util::TextFile::new(f)),
        None => Ofp::Stdout(sh),
    };
    let mut stdin = io.stdin.reborrow();
    let mut ret = amplicon_stats(&mut cx, &a, &mut o, &bed, &files, &ga, &mut stdin);
    // C ignores the result of every write and of fclose (ledger D11); lost standard output is
    // reported at the end of the run
    if let Err(e) = o.flush()
        && let Some(of) = ofiles.last()
        && ret == 0
    {
        cx.perr_errno(
            "ampliconstats",
            format!("writing to \"{of}\" failed").as_bytes(),
            Some(Errno::from_io(&e)),
        );
        ret = 1;
    }
    ret
}
