//! `samtools coverage` (coverage.c): per-reference table or histogram, through the pileup.
//!
//! Ledger D5: the width of a terminal is not asked for (C asks `ioctl(2, TIOCGWINSZ)` on
//! Linux, the console of standard output on Windows); `COLUMNS` is read as in C, otherwise
//! the width is that of an output that is not a terminal (40 bins).
use crate::Io;
use crate::cmd::bam_plcmd::read_file_list;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cnum::{c_div, c_int};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_querys_fp};
use opaqs_hts::kstring::{put_f, put_g_prec};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::pileup::{HTS_POS_MAX, Mplp, PlpSource};
use opaqs_hts::record::{BAM_FDUP, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FUNMAP, Bam1, cigar2qlen};
use std::io::Write;

/// `stats_aux_t`.
#[derive(Debug, Clone, Copy, Default)]
struct Stats {
    n_covered_bases: u64,
    summed_coverage: u64,
    summed_base_q: u64,
    summed_map_q: u64,
    quality_bases: u64,
    n_reads: u32,
    n_selected_reads: u32,
    covered: bool,
    beg: i64,
    end: i64,
    bin_width: i64,
}

/// `bam_aux_t`.
struct Aux<'a> {
    fp: HtsFile<'a>,
    hdr: SamHdr,
    iter: Option<HtsItr>,
    min_map_q: i32,
    min_len: i32,
    fail_flags: i32,
    required_flags: i32,
}

/// The statistics array all readers share (`data[i]->stats`).
struct Ctx {
    stats: Vec<Stats>,
}

/// Ledger D4: a reference id beyond the first file's header indexes past `stats[]` in C.
fn d4_stats(log: &mut Log<'_>, tid: i32) {
    log.error(
        "coverage",
        format!(
            "reference id {tid} lies beyond the references of the first input's header \
             (samtools 1.25 writes outside its statistics there); refused"
        ),
    );
}

impl PlpSource for Aux<'_> {
    type Ctx = Ctx;
    type Cd = ();

    /// `read_bam`.
    fn read(&mut self, cx: &mut Ctx, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let nref = self.hdr.nref() as i32;
        loop {
            let ret = match self.iter.as_mut() {
                Some(it) => sam_itr_next(&mut self.fp, it, &mut self.hdr, b, log),
                None => self.fp.read1(&mut self.hdr, b, log),
            };
            if ret < 0 {
                return ret;
            }
            let tid = b.core.tid;
            if tid >= 0 && tid < nref {
                let Some(s) = cx.stats.get_mut(tid as usize) else {
                    d4_stats(log, tid);
                    return -2;
                };
                s.n_reads = s.n_reads.wrapping_add(1);
            }
            let flag = i32::from(b.core.flag);
            if self.fail_flags != 0 && flag & self.fail_flags != 0 {
                continue;
            }
            if self.required_flags != 0 && flag & self.required_flags == 0 {
                continue;
            }
            if i32::from(b.core.qual) < self.min_map_q {
                continue;
            }
            if self.min_len != 0 && cigar2qlen(&b.cigar()) < i64::from(self.min_len) {
                continue;
            }
            if tid >= 0 && tid < nref {
                let s = &mut cx.stats[tid as usize];
                s.n_selected_reads = s.n_selected_reads.wrapping_add(1);
                s.summed_map_q = s.summed_map_q.wrapping_add(u64::from(b.core.qual));
            }
            return ret;
        }
    }
}

fn usage(out: &mut dyn Write) -> i32 {
    let _ = out.write_all(
        b"Usage: samtools coverage [options] in1.bam [in2.bam [...]]\n\
\n\
Input options:\n\
\x20 -b, --bam-list FILE     list of input BAM filenames, one per line\n\
\x20 -l, --min-read-len INT  ignore reads shorter than INT bp [0]\n\
\x20 -q, --min-MQ INT        mapping quality threshold [0]\n\
\x20 -Q, --min-BQ INT        base quality threshold [0]\n\
\x20 --rf <int|str>          required flags: skip reads with mask bits unset []\n\
\x20 --ff <int|str>          filter flags: skip reads with mask bits set \n\
\x20                                     [UNMAP,SECONDARY,QCFAIL,DUP]\n\
\x20 -d, --depth INT         maximum allowed coverage depth [1000000].\n\
\x20                         If 0, depth is set to the maximum integer value,\n\
\x20                         effectively removing any depth limit.\n\
\x20     --min-depth INT     minimum coverage depth below which a position \n\
\x20                         to be ignored [1]\n\
Output options:\n\
\x20 -m, --histogram         show histogram instead of tabular output\n\
\x20 -D, --plot-depth        plot depth instead of tabular output\n\
\x20 -A, --ascii             show only ASCII characters in histogram\n\
\x20 -o, --output FILE       write output to FILE [stdout]\n\
\x20 -H, --no-header         don't print a header in tabular mode\n\
\x20 -w, --n-bins INT        number of bins in histogram [terminal width - 40]\n\
\x20 -r, --region REG        show specified region. Format: chr:start-end. \n\
\x20 -h, --help              help (this page)\n",
    );
    let _ = out.write_all(b"\nGeneric options:\n");
    sam_global_opt_help(out, "-.--.--.");
    let _ = out.write_all(
        b"\nSee manpage for additional details.\n\
\x20 rname       Reference name / chromosome\n\
\x20 startpos    Start position\n\
\x20 endpos      End position (or sequence length)\n\
\x20 numreads    Number reads aligned to the region (after filtering)\n\
\x20 covbases    Number of covered bases with depth >= 1\n\
\x20 coverage    Percentage of covered bases [0..100]\n\
\x20 meandepth   Mean depth of coverage\n\
\x20 meanbaseq   Mean baseQ in covered region\n\
\x20 meanmapq    Mean mapQ of selected reads\n",
    );
    0
}

fn g(x: f64, prec: usize) -> String {
    let mut v = Vec::new();
    put_g_prec(x, prec, &mut v);
    String::from_utf8_lossy(&v).into_owned()
}

fn f(x: f64, prec: usize) -> String {
    let mut v = Vec::new();
    put_f(x, prec, &mut v);
    String::from_utf8_lossy(&v).into_owned()
}

/// `readable_bps(base_pairs, buf)`.
fn readable_bps(bp: f64) -> String {
    const UNITS: [&str; 5] = ["", "K", "M", "G", "T"];
    let mut bp = bp;
    let mut i = 0;
    while bp >= 1000. && i < UNITS.len() - 1 {
        bp /= 1000.;
        i += 1;
    }
    format!("{}{}", f(bp, i), UNITS[i])
}

/// `center_text(text, buf, width)`; `Err` where C's `assert(len <= width)` aborts (D4).
fn center_text(text: &str, width: usize) -> Result<String, ()> {
    let len = text.len();
    if len > width {
        return Err(());
    }
    let padding = (width - len) / 2;
    let padding_ex = (width - len) % 2;
    Ok(if padding >= 1 {
        format!(
            " {:>w1$}{:>w2$}",
            text,
            " ",
            w1 = len + padding,
            w2 = padding - 1 + padding_ex
        )
    } else {
        text.to_string()
    })
}

/// The output (`file_out`).
enum Out<'o> {
    Std(&'o mut dyn Write),
    File(crate::util::TextFile, std::io::Sink),
}

impl Out<'_> {
    fn w(&mut self) -> &mut dyn Write {
        match self {
            Out::Std(w) => &mut **w,
            Out::File(w, _) => w,
        }
    }
    /// What `print_error` flushes (`stdout`).
    fn stdout(&mut self) -> &mut dyn Write {
        match self {
            Out::Std(w) => &mut **w,
            Out::File(_, s) => s,
        }
    }
}

/// `print_tabular_line`.
fn print_tabular_line(out: &mut Out<'_>, h: &SamHdr, st: &[Stats], tid: i32, header: &mut bool) {
    let w = out.w();
    if *header {
        let _ = w.write_all(
            b"#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n",
        );
        *header = false;
    }
    let s = &st[tid as usize];
    // fputs(sam_hdr_tid2name(h, tid)): NULL is never asked for here (tid < n_targets)
    let _ = w.write_all(h.tid2name(tid).unwrap_or(b""));
    let region_len = s.end as f64 - s.beg as f64;
    #[allow(clippy::cast_precision_loss)]
    let line = format!(
        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
        s.beg + 1,
        s.end,
        s.n_selected_reads,
        s.n_covered_bases,
        g(c_div(100.0 * s.n_covered_bases as f64, region_len), 6),
        g(c_div(s.summed_coverage as f64, region_len), 6),
        g(
            if s.quality_bases > 0 {
                s.summed_base_q as f64 / s.quality_bases as f64
            } else {
                0.
            },
            3
        ),
        g(
            if s.n_selected_reads > 0 {
                s.summed_map_q as f64 / f64::from(s.n_selected_reads)
            } else {
                0.
            },
            3
        )
    );
    let _ = w.write_all(line.as_bytes());
}

const VERTICAL_LINE: &str = "\u{2502}";
const BLOCK_CHARS8: [&str; 8] = [
    "\u{2581}", "\u{2582}", "\u{2583}", "\u{2584}", "\u{2585}", "\u{2586}", "\u{2587}", "\u{2588}",
];
const BLOCK_CHARS2: [&str; 2] = [".", ":"];

/// `print_hist`; `Err` where C aborts on its assertion or has no room on its stack (D4).
#[allow(clippy::cast_precision_loss, clippy::too_many_arguments)]
fn print_hist(
    out: &mut Out<'_>,
    h: &SamHdr,
    st: &[Stats],
    tid: i32,
    hist: &[u32],
    hist_size: i32,
    full_utf: bool,
    plot_coverage: bool,
) -> Result<(), &'static str> {
    const AXIS: &str = "a histogram axis label is longer than 10 characters";
    let axis = |t: &str| center_text(t, 10).map_err(|()| AXIS);
    let w = out.w();
    let s = &st[tid as usize];
    let n_rows = 10;
    let blockchar_len: i32 = if full_utf { 8 } else { 2 };
    let region_len = (s.end - s.beg) as f64;
    let hs = usize::try_from(hist_size).unwrap_or(0);
    let Some(mut hist_data) = crate::util::zeros::<f64>(hs) else {
        return Err("a histogram has more bins than there is memory for");
    };
    let mut max_val = 0.0;
    for i in 0..hs {
        // (plot_coverage?1:100) * hist[i]: an unsigned int product
        let m: u32 = if plot_coverage { 1 } else { 100 };
        hist_data[i] = c_div(f64::from(m.wrapping_mul(hist[i])), s.bin_width as f64);
        if hist_data[i] > max_val {
            max_val = hist_data[i];
        }
    }
    let _ = writeln!(
        w,
        "{} ({}bp)",
        String::from_utf8_lossy(h.tid2name(tid).unwrap_or(b"")),
        readable_bps(h.tid2len(tid) as f64)
    );
    let row_bin_size = max_val / f64::from(n_rows);
    for i in (0..n_rows).rev() {
        let current_bin = row_bin_size * f64::from(i);
        if plot_coverage {
            let _ = write!(w, ">{:>8} ", f(f64::from(i) * row_bin_size, 1));
        } else {
            let _ = write!(w, ">{:>7}% ", f(current_bin, 2));
        }
        let _ = w.write_all(if full_utf { VERTICAL_LINE } else { "|" }.as_bytes());
        for hd in &hist_data {
            // the difference in eighths, or halves when full UTF8 is not supported
            let x = c_div(f64::from(blockchar_len) * (hd - current_bin), row_bin_size);
            let mut d = c_int(x.round() - 1.);
            if d < 0 {
                let _ = w.write_all(b" ");
            } else {
                if d >= blockchar_len {
                    d = blockchar_len - 1;
                }
                let ch = if full_utf {
                    BLOCK_CHARS8[d as usize]
                } else {
                    BLOCK_CHARS2[d as usize]
                };
                let _ = w.write_all(ch.as_bytes());
            }
        }
        let _ = w.write_all(if full_utf { VERTICAL_LINE } else { "|" }.as_bytes());
        let _ = w.write_all(b" ");
        let info = match i {
            9 => format!("Number of reads: {}", s.n_selected_reads),
            8 => {
                if s.n_reads.wrapping_sub(s.n_selected_reads) > 0 {
                    format!(
                        "    ({} filtered)",
                        s.n_reads.wrapping_sub(s.n_selected_reads) as i32
                    )
                } else {
                    String::new()
                }
            }
            7 => format!(
                "Covered bases:   {}bp",
                readable_bps(s.n_covered_bases as f64)
            ),
            6 => format!(
                "Percent covered: {}%",
                g(c_div(100.0 * s.n_covered_bases as f64, region_len), 4)
            ),
            5 => format!(
                "Mean coverage:   {}x",
                g(c_div(s.summed_coverage as f64, region_len), 3)
            ),
            4 => format!(
                "Mean baseQ:      {}",
                g(
                    if s.quality_bases > 0 {
                        s.summed_base_q as f64 / s.quality_bases as f64
                    } else {
                        0.
                    },
                    3
                )
            ),
            3 => format!(
                "Mean mapQ:       {}",
                g(
                    c_div(s.summed_map_q as f64, f64::from(s.n_selected_reads)),
                    3
                )
            ),
            1 => format!("Histo bin width: {}bp", readable_bps(s.bin_width as f64)),
            0 => {
                if plot_coverage {
                    format!("Histo max cov:   {}", g(max_val, 5))
                } else {
                    format!("Histo max bin:   {}%", g(max_val, 5))
                }
            }
            _ => String::new(),
        };
        let _ = w.write_all(info.as_bytes());
        let _ = w.write_all(b"\n");
    }
    // the x axis
    let _ = write!(w, "     {}", axis(&readable_bps((s.beg + 1) as f64))?);
    let mut rest = 10;
    while rest < 10 * (hist_size / 10) {
        let v = s
            .beg
            .wrapping_add(s.bin_width.wrapping_mul(i64::from(rest)));
        let _ = write!(w, "{}", axis(&readable_bps(v as f64))?);
        rest += 10;
    }
    let last_padding = usize::try_from(hist_size % 10).unwrap_or(0);
    let _ = write!(
        w,
        "{:>lp$}{}",
        " ",
        axis(&readable_bps(s.end as f64))?,
        lp = last_padding
    );
    let _ = w.write_all(b"\n");
    Ok(())
}

/// Ledger D4: C divides by zero (SIGFPE) or aborts on an assertion here.
fn d4_hist(log: &mut Log<'_>, what: &str) {
    log.error(
        "coverage",
        format!("{what} (samtools 1.25 crashes here); refused"),
    );
}

/// `main_coverage`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut max_depth: i32 = 1_000_000;
    let (mut opt_min_base_q, mut opt_min_map_q, mut opt_min_len) = (0, 0, 0);
    let mut opt_n_bins: i32 = 50;
    let mut opt_full_width = true;
    let mut opt_output_file: Option<String> = None;
    let mut opt_reg: Option<String> = None;
    let mut opt_file_list: Option<String> = None;
    let mut fail_flags = i32::from(BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP);
    let mut required_flags = 0;
    let mut mindepth: i32 = 1;
    let mut opt_print_header = true;
    let mut opt_print_tabular = true;
    let mut opt_print_histogram = false;
    let mut opt_plot_coverage = false;
    let mut opt_full_utf = true;
    let ra = HasArg::Required;
    let na = HasArg::No;
    let mut lopts = global_lopts([b'-', 0, b'-', b'-', 0, b'-']);
    for (n, h, v) in [
        ("rf", ra, 1),
        ("ff", ra, 2),
        ("incl-flags", ra, 1),
        ("excl-flags", ra, 2),
        ("bam-list", ra, i32::from(b'b')),
        ("min-read-len", ra, i32::from(b'l')),
        ("min-MQ", ra, i32::from(b'q')),
        ("min-mq", ra, i32::from(b'q')),
        ("min-BQ", ra, i32::from(b'Q')),
        ("min-bq", ra, i32::from(b'Q')),
        ("histogram", na, i32::from(b'm')),
        ("ascii", na, i32::from(b'A')),
        ("plot-depth", na, i32::from(b'D')),
        ("output", ra, i32::from(b'o')),
        ("no-header", na, i32::from(b'H')),
        ("n-bins", ra, i32::from(b'w')),
        ("region", ra, i32::from(b'r')),
        ("help", na, i32::from(b'h')),
        ("depth", ra, i32::from(b'd')),
        ("min-depth", ra, 3),
    ] {
        lopts.push(LongOpt::new(n, h, v));
    }
    let mut g = Getopt::new(args, "Ao:l:q:Q:hHw:r:b:md:D", &lopts, io.posixly_correct);
    let atoi = |s: &str| opaqs_hts::cnum::atoi(s.as_bytes());
    // opterr = 0: getopt prints nothing
    let mut quiet = std::io::sink();
    loop {
        let c = g.next(&mut quiet);
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match c {
            1 => {
                required_flags = opaqs_hts::record::str2flag(&oas);
                if required_flags < 0 {
                    let _ = writeln!(log.err(), "Could not parse --rf {oas}");
                    return 1;
                }
            }
            2 => {
                fail_flags = opaqs_hts::record::str2flag(&oas);
                if fail_flags < 0 {
                    let _ = writeln!(log.err(), "Could not parse --ff {oas}");
                    return 1;
                }
            }
            3 => {
                let i = atoi(&oas);
                if i > 0 {
                    mindepth = i;
                }
            }
            0x6f => {
                // 'o'
                opt_output_file = Some(oas);
                opt_full_width = false;
            }
            0x6c => opt_min_len = atoi(&oas),    // 'l'
            0x71 => opt_min_map_q = atoi(&oas),  // 'q'
            0x51 => opt_min_base_q = atoi(&oas), // 'Q'
            0x64 => max_depth = atoi(&oas),      // 'd'
            0x77 => {
                // 'w'
                opt_n_bins = atoi(&oas);
                opt_full_width = false;
                opt_print_histogram = true;
                opt_print_tabular = false;
            }
            0x72 => opt_reg = Some(oas),       // 'r'
            0x62 => opt_file_list = Some(oas), // 'b'
            0x6d => {
                // 'm'
                opt_print_histogram = true;
                opt_print_tabular = false;
            }
            0x41 => {
                // 'A'
                opt_full_utf = false;
                opt_print_histogram = true;
                opt_print_tabular = false;
            }
            0x44 => {
                // 'D'
                opt_print_histogram = true;
                opt_print_tabular = false;
                opt_plot_coverage = true;
            }
            0x48 => opt_print_header = false, // 'H'
            0x68 => return usage(io.stdout),  // 'h'
            _ => {
                if c != i32::from(b'?')
                    && parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) == 0
                {
                    continue;
                }
                // optopt keeps its initial '?' unless getopt itself reported the error
                let optopt = if c == i32::from(b'?') {
                    g.optopt
                } else {
                    i32::from(b'?')
                };
                if optopt != i32::from(b'?') {
                    if optopt != 0 {
                        // "%c" of the int: its low byte
                        let mut m = b"invalid option -- '".to_vec();
                        m.push(optopt as u8);
                        m.push(b'\'');
                        print_error(io.stdout, log.err(), "coverage", &m);
                    } else {
                        let argv = g.argv();
                        let oi = g.optind;
                        if oi > 0 && argv.get(oi - 1).is_some_and(|a| a.starts_with("--")) {
                            print_error(
                                io.stdout,
                                log.err(),
                                "coverage",
                                format!("unrecognised option '{}'", argv[oi - 1]).as_bytes(),
                            );
                        }
                    }
                }
                return usage(io.stdout);
            }
        }
    }
    let mut operands = g.operands().to_vec();
    if operands.is_empty() && opt_file_list.is_none() {
        return usage(io.stdout);
    }
    // output file provided by user
    let mut file_name: Option<String> = None;
    let mut out_file: Option<std::fs::File> = None;
    if let Some(o) = &opt_output_file
        && o != "-"
    {
        // ledger D17 (f): an -o that names an input would be emptied before it is read
        let listed = crate::util::listed(opt_file_list.as_deref());
        let ins = operands.iter().chain(&opt_file_list).chain(&listed);
        if let Some(i) = crate::util::output_is_an_input(o, ins.map(String::as_str)) {
            let m = crate::util::output_is_an_input_message(o, i);
            print_error(io.stdout, log.err(), "coverage", &m);
            return 1;
        }
        match opaqs_hts::hfile::create_file(std::path::Path::new(o)) {
            Ok(fh) => {
                out_file = Some(fh);
                file_name = Some(o.clone());
            }
            Err(e) => {
                print_error_errno(
                    io.stdout,
                    log.err(),
                    "coverage",
                    format!("Cannot open \"{o}\" for writing.").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        }
    }
    if opt_n_bins <= 0 || opt_full_width {
        // the number of columns of the terminal (ledger D5: COLUMNS only)
        let columns = std::env::var_os("COLUMNS").map_or(0, |v| atoi(&v.to_string_lossy()));
        opt_n_bins = if columns > 60 { columns - 40 } else { 40 };
    }
    let mut out = match out_file {
        Some(fh) => Out::File(crate::util::TextFile::new(fh), std::io::sink()),
        None => Out::Std(&mut *io.stdout),
    };
    let status = run(
        &mut out,
        &mut log,
        &mut operands,
        opt_file_list.as_deref(),
        &ga,
        io.stdin.reborrow(),
        &Settings {
            out_name: file_name.clone(),
            max_depth,
            opt_min_base_q,
            opt_min_map_q,
            opt_min_len,
            opt_n_bins,
            opt_reg,
            fail_flags,
            required_flags,
            mindepth,
            opt_print_header,
            opt_print_tabular,
            opt_print_histogram,
            opt_plot_coverage,
            opt_full_utf,
        },
    );
    // fclose(file_out)
    if let Out::File(mut w, _) = out
        && let Err(e) = w.flush()
        && status == 0
    {
        print_error_errno(
            io.stdout,
            log.err(),
            "coverage",
            format!("error on closing \"{}\"", file_name.unwrap_or_default()).as_bytes(),
            Some(Errno::from_io(&e)),
        );
        return 1;
    }
    status
}

/// The options `run` reads.
#[allow(clippy::struct_excessive_bools)]
struct Settings {
    /// `opt_output_file` when it is not stdout (for "error on closing").
    out_name: Option<String>,
    max_depth: i32,
    opt_min_base_q: i32,
    opt_min_map_q: i32,
    opt_min_len: i32,
    opt_n_bins: i32,
    opt_reg: Option<String>,
    fail_flags: i32,
    required_flags: i32,
    mindepth: i32,
    opt_print_header: bool,
    opt_print_tabular: bool,
    opt_print_histogram: bool,
    opt_plot_coverage: bool,
    opt_full_utf: bool,
}

/// Everything of `main_coverage` after the options: the exit status.
#[allow(clippy::cast_precision_loss)]
fn run(
    out: &mut Out<'_>,
    log: &mut Log<'_>,
    operands: &mut Vec<String>,
    file_list: Option<&str>,
    ga: &GlobalArgs,
    mut stdin: StdinSource<'_>,
    o: &Settings,
) -> i32 {
    if let Some(fl) = file_list {
        match read_file_list(fl, log.err()) {
            Ok(f) => *operands = f,
            Err(e) => {
                print_error_errno(
                    out.stdout(),
                    log.err(),
                    "coverage",
                    format!("Cannot open file list \"{fl}\".").as_bytes(),
                    e,
                );
                return 1;
            }
        }
    }
    let n = operands.len();
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let mut dups: Vec<std::fs::File> = Vec::new();
    let n_dash = operands.iter().filter(|f| *f == "-").count();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(stdin.reborrow());
    let mut data: Vec<Aux<'_>> = Vec::with_capacity(n);
    // ledger D17: "." is the whole file, as in `view`. C reads every record, takes the iterator's
    // empty 0 to 0 for the region asked for and writes a line of zeros, exit status 0
    let whole_file = o.opt_reg.as_deref() == Some(".");
    let opt_reg = o.opt_reg.as_ref().filter(|_| !whole_file);
    for name in operands.iter() {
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
        let mut fp = match sam_open_in(name, ga, src, log) {
            Ok(f) => f,
            Err(e) => {
                print_error_errno(
                    out.stdout(),
                    log.err(),
                    "coverage",
                    format!("Could not open \"{name}\"").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        };
        // CRAM: "EOF marker is absent" comes from sam_close at coverage_end, after the
        // missing-quality warning
        fp.defer_eof_warning();
        {
            use opaqs_hts::cram::decode::{
                SAM_CIGAR, SAM_FLAG, SAM_MAPQ, SAM_POS, SAM_QUAL, SAM_RNAME, SAM_SEQ,
            };
            // coverage.c:500
            let mut rf = SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_CIGAR | SAM_SEQ;
            if o.opt_min_base_q != 0 {
                rf |= SAM_QUAL;
            }
            super::cram_fields_no_md(&mut fp, Some(rf), log);
        }
        let mut hdr = match fp.hdr_read(log) {
            Ok(h) => h,
            Err(e) => {
                print_error_errno(
                    out.stdout(),
                    log.err(),
                    "coverage",
                    format!("Could not read header for \"{name}\"").as_bytes(),
                    e,
                );
                return 1;
            }
        };
        let mut iter = None;
        if let Some(reg) = &o.opt_reg {
            let (idx, en) = opaqs_hts::index::sam_index_load_fp(&mut fp, name, None, false, log);
            let Some(idx) = idx else {
                print_error_errno(
                    out.stdout(),
                    log.err(),
                    "coverage",
                    format!("Failed to load index for \"{name}\"").as_bytes(),
                    en,
                );
                return 1;
            };
            if !whole_file {
                iter = sam_itr_querys_fp(&idx, &mut fp, &mut hdr, reg.as_bytes(), log);
                if iter.is_none() {
                    print_error(
                    out.stdout(),
                    log.err(),
                    "coverage",
                    format!(
                        "Failed to parse region \"{reg}\". Check the region format or region name presence in the file \"{name}\""
                    )
                    .as_bytes(),
                );
                    return 1;
                }
            }
            opaqs_hts::index::hts_idx_destroy(&mut fp, idx);
        }
        data.push(Aux {
            fp,
            hdr,
            iter,
            min_map_q: o.opt_min_map_q,
            min_len: o.opt_min_len,
            fail_flags: o.fail_flags,
            required_flags: o.required_flags,
        });
    }
    let h = data[0].hdr.clone();
    let n_targets = h.nref();
    let mut cx = Ctx {
        stats: vec![Stats::default(); n_targets],
    };
    let mut n_bins: i64 = i64::from(o.opt_n_bins);
    let reg_tid = data[0].iter.as_ref().map(|it| it.tid);
    if opt_reg.is_some()
        && let Some(it) = data[0].iter.as_ref()
    {
        // C writes stats[iter->tid] also for the iterator of "*" (tid < 0), outside the array;
        // nothing reads it there
        let beg = it.beg;
        let mut end = it.end;
        if end == HTS_POS_MAX {
            end = h.tid2len(it.tid);
        }
        if i64::from(o.opt_n_bins) > end - beg {
            n_bins = end - beg;
        }
        let bw = (end - beg) / (if n_bins > 0 { n_bins } else { 1 });
        if let Some(s) = usize::try_from(it.tid)
            .ok()
            .and_then(|t| cx.stats.get_mut(t))
        {
            s.beg = beg;
            s.end = end;
            s.bin_width = bw;
        }
    }
    let mut mplp = Mplp::new(data);
    if o.max_depth > 0 {
        mplp.set_maxcnt(o.max_depth);
    } else if o.max_depth == 0 {
        mplp.set_maxcnt(i32::MAX);
    }
    let status = 'body: {
        let bins = usize::try_from(o.opt_n_bins).unwrap_or(0);
        let Some(mut hist) = crate::util::zeros::<u32>(bins) else {
            print_error_errno(
                out.stdout(),
                log.err(),
                "coverage",
                b"Failed to allocate memory",
                Some(Errno::NoMem),
            );
            break 'body 1;
        };
        let mut tid: i32 = -1;
        let mut old_tid: i32 = -1;
        let mut current_bin: i64 = 0;
        let mut print_value_warning = false;
        let mut header = o.opt_print_header;
        let ret = loop {
            let (r, t, pos) = mplp.auto32(&mut cx, log);
            if r <= 0 {
                break r;
            }
            tid = t;
            if tid != old_tid {
                // next target sequence
                if old_tid >= 0 {
                    if o.opt_print_histogram {
                        if let Err(what) = print_hist(
                            out,
                            &h,
                            &cx.stats,
                            old_tid,
                            &hist,
                            n_bins as i32,
                            o.opt_full_utf,
                            o.opt_plot_coverage,
                        ) {
                            d4_hist(log, what);
                            break 'body 1;
                        }
                        let _ = out.w().write_all(b"\n");
                    } else if o.opt_print_tabular {
                        print_tabular_line(out, &h, &cx.stats, old_tid, &mut header);
                    }
                    if o.opt_print_histogram {
                        let nb = usize::try_from(n_bins).unwrap_or(0).min(hist.len());
                        hist[..nb].iter_mut().for_each(|x| *x = 0);
                    }
                }
                let Some(s) = cx.stats.get_mut(tid as usize) else {
                    d4_stats(log, tid);
                    break 'body 1;
                };
                s.covered = true;
                if opt_reg.is_none() {
                    s.end = h.tid2len(tid);
                }
                if o.opt_print_histogram {
                    let span = s.end - s.beg;
                    n_bins = if i64::from(o.opt_n_bins) > span {
                        span
                    } else {
                        i64::from(o.opt_n_bins)
                    };
                    if n_bins == 0 {
                        d4_hist(log, "a reference or region of length 0 in the histogram");
                        break 'body 1;
                    }
                    s.bin_width = span / n_bins;
                }
                old_tid = tid;
            }
            let pos = i64::from(pos);
            let s = cx.stats[tid as usize];
            if pos < s.beg || pos >= s.end {
                continue; // out of range; skip
            }
            if tid as usize >= n_targets {
                continue;
            }
            if o.opt_print_histogram {
                if s.bin_width == 0 {
                    d4_hist(log, "a histogram bin of width 0");
                    break 'body 1;
                }
                current_bin = (pos - s.beg) / s.bin_width;
            }
            let mut count_base = false;
            let (mut summed_base_q, mut quality_bases, mut depth) = (0u64, 0u64, 0u64);
            for i in 0..mplp.len() {
                let mut depth_at_pos = mplp.n_plp(i);
                let file = mplp.file(i);
                for e in mplp.plp(i) {
                    if e.is_del || e.is_refskip {
                        depth_at_pos -= 1;
                    } else if let Some(q) = file.qual(e) {
                        if i32::from(q) < o.opt_min_base_q {
                            depth_at_pos -= 1;
                        } else {
                            summed_base_q += u64::from(q);
                            quality_bases += 1;
                        }
                    } else {
                        print_value_warning = true; // no quality at position
                    }
                }
                if depth_at_pos > 0 {
                    count_base = true;
                    depth += depth_at_pos as u64;
                }
                if current_bin < n_bins && o.opt_plot_coverage {
                    let hb = &mut hist[current_bin as usize];
                    *hb = hb.wrapping_add(depth_at_pos as u32);
                }
            }
            if count_base && depth >= mindepth_u(o.mindepth) {
                let s = &mut cx.stats[tid as usize];
                s.summed_coverage = s.summed_coverage.wrapping_add(depth);
                s.summed_base_q = s.summed_base_q.wrapping_add(summed_base_q);
                s.quality_bases = s.quality_bases.wrapping_add(quality_bases);
                s.n_covered_bases += 1;
                if o.opt_print_histogram && current_bin < n_bins && !o.opt_plot_coverage {
                    hist[current_bin as usize] = hist[current_bin as usize].wrapping_add(1);
                }
            }
        };
        if ret < 0 {
            break 'body 1;
        }
        if tid == -1
            && let Some(r) = opt_reg
            && !r.starts_with('*')
        {
            // region specified but no data covering it
            tid = reg_tid.unwrap_or(-1);
        }
        if tid >= 0 && (tid as usize) < n_targets {
            if o.opt_print_histogram {
                if n_bins < 0 {
                    // `double hist_data[hist_size]` with a negative size (coverage.c:235)
                    d4_hist(
                        log,
                        "a region past the end of its reference in the histogram",
                    );
                    break 'body 1;
                }
                if let Err(what) = print_hist(
                    out,
                    &h,
                    &cx.stats,
                    tid,
                    &hist,
                    n_bins as i32,
                    o.opt_full_utf,
                    o.opt_plot_coverage,
                ) {
                    d4_hist(log, what);
                    break 'body 1;
                }
            } else if o.opt_print_tabular {
                print_tabular_line(out, &h, &cx.stats, tid, &mut header);
            }
        }
        if opt_reg.is_none() && o.opt_print_tabular {
            for i in 0..n_targets {
                if !cx.stats[i].covered {
                    cx.stats[i].end = h.tid2len(i as i32);
                    print_tabular_line(out, &h, &cx.stats, i as i32, &mut header);
                }
            }
        }
        if print_value_warning {
            print_error(
            out.stdout(),
            log.err(),
            "coverage",
            b"Warning:  Missing quality values in alignments.  Mean base quality calculated only on available values.",
        );
        }
        0
    };
    // coverage_end: fclose(file_out), then sam_close of every input, which gives a
    // CRAM's "EOF marker is absent" (main's own fclose is then a no-op)
    let status = close_out(out, o.out_name.as_deref(), status, log);
    for i in 0..mplp.len() {
        mplp.file_mut(i).src.fp.close_eof_warning(log);
    }
    status
}

/// `fclose(file_out)` at `coverage_end`: a failed close is reported when the status was 0.
fn close_out(out: &mut Out<'_>, name: Option<&str>, status: i32, log: &mut Log<'_>) -> i32 {
    if let Out::File(w, _) = out
        && let Err(e) = w.flush()
        && status == 0
    {
        print_error_errno(
            out.stdout(),
            log.err(),
            "coverage",
            format!("error on closing \"{}\"", name.unwrap_or_default()).as_bytes(),
            Some(Errno::from_io(&e)),
        );
        return 1;
    }
    status
}

/// `depth >= mindepth`: an `unsigned long long` compared with an `int` (converted).
fn mindepth_u(m: i32) -> u64 {
    i64::from(m) as u64
}
