//! `samtools flagstat` (bam_stat.c).
use crate::Io;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::kstring::put_f;
use opaqs_hts::log::Log;
use opaqs_hts::record::{
    BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, Core,
};
use std::io::Write;

/// `bam_flagstat_t`.
#[derive(Debug, Default, Clone, Copy)]
pub struct FlagStat {
    pub n_reads: [i64; 2],
    pub n_mapped: [i64; 2],
    pub n_pair_all: [i64; 2],
    pub n_pair_map: [i64; 2],
    pub n_pair_good: [i64; 2],
    pub n_sgltn: [i64; 2],
    pub n_read1: [i64; 2],
    pub n_read2: [i64; 2],
    pub n_dup: [i64; 2],
    pub n_diffchr: [i64; 2],
    pub n_diffhigh: [i64; 2],
    pub n_secondary: [i64; 2],
    pub n_supp: [i64; 2],
    pub n_primary: [i64; 2],
    pub n_pmapped: [i64; 2],
    pub n_pdup: [i64; 2],
}

/// The records of each kind that `flagstat_loop` can tell apart: the 12 flag bits, whether
/// the mate is on another reference, whether the mapping quality is 5 or more. Counting a
/// record is one addition; what the kinds add up to is worked out at the end.
struct Kinds(Vec<i64>);

const FLAGS: usize = 1 << 12;
const ELSEWHERE: usize = 1 << 12;
const HIGH: usize = 1 << 13;
const KINDS: usize = 1 << 14;

impl Kinds {
    fn new() -> Self {
        Self(vec![0; KINDS])
    }

    #[inline]
    fn add(&mut self, c: &Core) {
        let kind = (usize::from(c.flag) & (FLAGS - 1))
            | (usize::from(c.mtid != c.tid) * ELSEWHERE)
            | (usize::from(c.qual >= 5) * HIGH);
        self.0[kind] += 1;
    }

    fn sum(&self) -> FlagStat {
        let mut s = FlagStat::default();
        for (kind, &n) in self.0.iter().enumerate().filter(|x| *x.1 != 0) {
            let flag = (kind & (FLAGS - 1)) as u16;
            s.add(flag, kind & ELSEWHERE != 0, kind & HIGH != 0, n);
        }
        s
    }
}

impl FlagStat {
    /// `flagstat_loop` for `n` records with the flag `f`: `elsewhere` is `c->mtid !=
    /// c->tid`, `high` is `c->qual >= 5`.
    fn add(&mut self, f: u16, elsewhere: bool, high: bool, n: i64) {
        let w = usize::from(f & BAM_FQCFAIL != 0);
        self.n_reads[w] += n;
        if f & BAM_FSECONDARY != 0 {
            self.n_secondary[w] += n;
        } else if f & BAM_FSUPPLEMENTARY != 0 {
            self.n_supp[w] += n;
        } else {
            self.n_primary[w] += n;
            if f & BAM_FPAIRED != 0 {
                self.n_pair_all[w] += n;
                if f & BAM_FPROPER_PAIR != 0 && f & BAM_FUNMAP == 0 {
                    self.n_pair_good[w] += n;
                }
                if f & BAM_FREAD1 != 0 {
                    self.n_read1[w] += n;
                }
                if f & BAM_FREAD2 != 0 {
                    self.n_read2[w] += n;
                }
                if f & BAM_FMUNMAP != 0 && f & BAM_FUNMAP == 0 {
                    self.n_sgltn[w] += n;
                }
                if f & BAM_FUNMAP == 0 && f & BAM_FMUNMAP == 0 {
                    self.n_pair_map[w] += n;
                    if elsewhere {
                        self.n_diffchr[w] += n;
                        if high {
                            self.n_diffhigh[w] += n;
                        }
                    }
                }
            }
            if f & BAM_FUNMAP == 0 {
                self.n_pmapped[w] += n;
            }
            if f & BAM_FDUP != 0 {
                self.n_pdup[w] += n;
            }
        }
        if f & BAM_FUNMAP == 0 {
            self.n_mapped[w] += n;
        }
        if f & BAM_FDUP != 0 {
            self.n_dup[w] += n;
        }
    }
}

/// `percent`: "%.2f%%" of `(float)n / total * 100.0`, or "N/A".
fn percent(n: i64, total: i64) -> String {
    if total != 0 {
        let mut s = Vec::new();
        put_f(f64::from(n as f32 / total as f32) * 100.0, 2, &mut s);
        s.push(b'%');
        String::from_utf8_lossy(&s).into_owned()
    } else {
        "N/A".into()
    }
}

/// `percent_json`: "%.2f" or "null".
fn percent_json(n: i64, total: i64) -> String {
    if total != 0 {
        let mut s = Vec::new();
        put_f(f64::from(n as f32 / total as f32) * 100.0, 2, &mut s);
        String::from_utf8_lossy(&s).into_owned()
    } else {
        "null".into()
    }
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(b"Usage: samtools flagstat [options] <in.bam>\n");
    sam_global_opt_help(fp, "-.---@-.");
    let _ = fp.write_all(b"  -O, --");
    let _ = fp.write_all(
        b"output-fmt FORMAT[,OPT[=VAL]]...\n               Specify output format (json, tsv)\n",
    );
}

/// `out_fmt_default`.
pub fn out_default(s: &FlagStat) -> String {
    let p = |a: [i64; 2], b: [i64; 2]| (percent(a[0], b[0]), percent(a[1], b[1]));
    let mut o = String::new();
    o.push_str(&format!(
        "{} + {} in total (QC-passed reads + QC-failed reads)\n",
        s.n_reads[0], s.n_reads[1]
    ));
    o.push_str(&format!(
        "{} + {} primary\n",
        s.n_primary[0], s.n_primary[1]
    ));
    o.push_str(&format!(
        "{} + {} secondary\n",
        s.n_secondary[0], s.n_secondary[1]
    ));
    o.push_str(&format!(
        "{} + {} supplementary\n",
        s.n_supp[0], s.n_supp[1]
    ));
    o.push_str(&format!("{} + {} duplicates\n", s.n_dup[0], s.n_dup[1]));
    o.push_str(&format!(
        "{} + {} primary duplicates\n",
        s.n_pdup[0], s.n_pdup[1]
    ));
    let (a, b) = p(s.n_mapped, s.n_reads);
    o.push_str(&format!(
        "{} + {} mapped ({a} : {b})\n",
        s.n_mapped[0], s.n_mapped[1]
    ));
    let (a, b) = p(s.n_pmapped, s.n_primary);
    o.push_str(&format!(
        "{} + {} primary mapped ({a} : {b})\n",
        s.n_pmapped[0], s.n_pmapped[1]
    ));
    o.push_str(&format!(
        "{} + {} paired in sequencing\n",
        s.n_pair_all[0], s.n_pair_all[1]
    ));
    o.push_str(&format!("{} + {} read1\n", s.n_read1[0], s.n_read1[1]));
    o.push_str(&format!("{} + {} read2\n", s.n_read2[0], s.n_read2[1]));
    let (a, b) = p(s.n_pair_good, s.n_pair_all);
    o.push_str(&format!(
        "{} + {} properly paired ({a} : {b})\n",
        s.n_pair_good[0], s.n_pair_good[1]
    ));
    o.push_str(&format!(
        "{} + {} with itself and mate mapped\n",
        s.n_pair_map[0], s.n_pair_map[1]
    ));
    let (a, b) = p(s.n_sgltn, s.n_pair_all);
    o.push_str(&format!(
        "{} + {} singletons ({a} : {b})\n",
        s.n_sgltn[0], s.n_sgltn[1]
    ));
    o.push_str(&format!(
        "{} + {} with mate mapped to a different chr\n",
        s.n_diffchr[0], s.n_diffchr[1]
    ));
    o.push_str(&format!(
        "{} + {} with mate mapped to a different chr (mapQ>=5)\n",
        s.n_diffhigh[0], s.n_diffhigh[1]
    ));
    o
}

/// `out_fmt_json`.
pub fn out_json(s: &FlagStat) -> String {
    let mut o = String::from("{\n");
    for w in 0..2 {
        o.push_str(if w == 0 {
            " \"QC-passed reads\": { \n"
        } else {
            "\n \"QC-failed reads\": { \n"
        });
        o.push_str(&format!("  \"total\": {}, \n", s.n_reads[w]));
        o.push_str(&format!("  \"primary\": {}, \n", s.n_primary[w]));
        o.push_str(&format!("  \"secondary\": {}, \n", s.n_secondary[w]));
        o.push_str(&format!("  \"supplementary\": {}, \n", s.n_supp[w]));
        o.push_str(&format!("  \"duplicates\": {}, \n", s.n_dup[w]));
        o.push_str(&format!("  \"primary duplicates\": {}, \n", s.n_pdup[w]));
        o.push_str(&format!("  \"mapped\": {}, \n", s.n_mapped[w]));
        o.push_str(&format!(
            "  \"mapped %\": {}, \n",
            percent_json(s.n_mapped[w], s.n_reads[w])
        ));
        o.push_str(&format!("  \"primary mapped\": {}, \n", s.n_pmapped[w]));
        o.push_str(&format!(
            "  \"primary mapped %\": {}, \n",
            percent_json(s.n_pmapped[w], s.n_primary[w])
        ));
        o.push_str(&format!(
            "  \"paired in sequencing\": {}, \n",
            s.n_pair_all[w]
        ));
        o.push_str(&format!("  \"read1\": {}, \n", s.n_read1[w]));
        o.push_str(&format!("  \"read2\": {}, \n", s.n_read2[w]));
        o.push_str(&format!("  \"properly paired\": {}, \n", s.n_pair_good[w]));
        o.push_str(&format!(
            "  \"properly paired %\": {}, \n",
            percent_json(s.n_pair_good[w], s.n_pair_all[w])
        ));
        o.push_str(&format!(
            "  \"with itself and mate mapped\": {}, \n",
            s.n_pair_map[w]
        ));
        o.push_str(&format!("  \"singletons\": {}, \n", s.n_sgltn[w]));
        o.push_str(&format!(
            "  \"singletons %\": {}, \n",
            percent_json(s.n_sgltn[w], s.n_pair_all[w])
        ));
        o.push_str(&format!(
            "  \"with mate mapped to a different chr\": {}, \n",
            s.n_diffchr[w]
        ));
        o.push_str(&format!(
            "  \"with mate mapped to a different chr (mapQ >= 5)\": {} \n",
            s.n_diffhigh[w]
        ));
        o.push_str(if w == 0 { " }," } else { " }\n" });
    }
    o.push_str("}\n");
    o
}

/// `out_fmt_tsv`.
pub fn out_tsv(s: &FlagStat) -> String {
    let mut o = String::new();
    let n = |o: &mut String, a: [i64; 2], label: &str| {
        o.push_str(&format!("{}\t{}\t{label}\n", a[0], a[1]));
    };
    let p = |o: &mut String, a: [i64; 2], t: [i64; 2], label: &str| {
        o.push_str(&format!(
            "{}\t{}\t{label}\n",
            percent(a[0], t[0]),
            percent(a[1], t[1])
        ));
    };
    n(
        &mut o,
        s.n_reads,
        "total (QC-passed reads + QC-failed reads)",
    );
    n(&mut o, s.n_primary, "primary");
    n(&mut o, s.n_secondary, "secondary");
    n(&mut o, s.n_supp, "supplementary");
    n(&mut o, s.n_dup, "duplicates");
    n(&mut o, s.n_pdup, "primary duplicates");
    n(&mut o, s.n_mapped, "mapped");
    p(&mut o, s.n_mapped, s.n_reads, "mapped %");
    n(&mut o, s.n_pmapped, "primary mapped");
    p(&mut o, s.n_pmapped, s.n_primary, "primary mapped %");
    n(&mut o, s.n_pair_all, "paired in sequencing");
    n(&mut o, s.n_read1, "read1");
    n(&mut o, s.n_read2, "read2");
    n(&mut o, s.n_pair_good, "properly paired");
    p(&mut o, s.n_pair_good, s.n_pair_all, "properly paired %");
    n(&mut o, s.n_pair_map, "with itself and mate mapped");
    n(&mut o, s.n_sgltn, "singletons");
    p(&mut o, s.n_sgltn, s.n_pair_all, "singletons %");
    n(&mut o, s.n_diffchr, "with mate mapped to a different chr");
    n(
        &mut o,
        s.n_diffhigh,
        "with mate mapped to a different chr (mapQ>=5)",
    );
    o
}

/// `bam_flagstat`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let lopts = global_lopts([b'-', 0, b'O', b'-', b'-', b'@']);
    let mut out_fmt = String::from("default");
    let mut g = Getopt::new(args, "@:O:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        if c == i32::from(b'O') {
            out_fmt = g.optarg.clone().unwrap_or_default();
            continue;
        }
        if c != i32::from(b'?')
            && parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) == 0
        {
            continue;
        }
        usage(log.err());
        return 1;
    }
    let ops = g.operands().to_vec();
    if ops.len() != 1 {
        if ops.is_empty() {
            usage(io.stdout);
            return 0;
        }
        usage(log.err());
        return 1;
    }
    let fname = &ops[0];
    let mut fp = match sam_open_in(fname, &ga, io.stdin.reborrow(), &mut log) {
        Ok(f) => f,
        Err(e) => {
            print_error_errno(
                io.stdout,
                log.err(),
                "flagstat",
                format!("Cannot open input file \"{fname}\"").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    // bam_stat.c:315
    super::cram_fields_no_md(
        &mut fp,
        Some(
            opaqs_hts::cram::decode::SAM_FLAG
                | opaqs_hts::cram::decode::SAM_MAPQ
                | opaqs_hts::cram::decode::SAM_RNEXT,
        ),
        &mut log,
    );
    let Ok(mut h) = fp.hdr_read(&mut log) else {
        let _ = writeln!(log.err(), "Failed to read header for \"{fname}\"");
        return 1;
    };
    let mut kinds = Kinds::new();
    let mut b = Bam1::default();
    let ret = loop {
        let r = fp.read1_core(&mut h, &mut b, &mut log);
        if r < 0 {
            break r;
        }
        kinds.add(&b.core);
    };
    let s = kinds.sum();
    let mut status = 0;
    if ret == -1 {
        let text = match out_fmt.as_str() {
            "json" | "JSON" => out_json(&s),
            "tsv" | "TSV" => out_tsv(&s),
            _ => out_default(&s),
        };
        let _ = io.stdout.write_all(text.as_bytes());
    } else {
        print_error(
            io.stdout,
            log.err(),
            "flagstat",
            format!("error reading from \"{fname}\"").as_bytes(),
        );
        status = 1;
    }
    let _ = fp.close();
    status
}

#[cfg(test)]
mod tests {
    use super::{percent, percent_json};

    #[test]
    fn percentages_are_float_division_printed_with_round_half_even() {
        // (float)n / total * 100.0, then "%.2f" (glibc: exact ties go to even)
        assert_eq!(percent(1, 32), "3.12%");
        assert_eq!(percent(3, 32), "9.38%");
        assert_eq!(percent(5, 32), "15.62%");
        assert_eq!(percent(1, 8), "12.50%");
        // float, not double: 1/160 is 0.00625000029... as a float
        assert_eq!(percent(1, 160), "0.63%");
        assert_eq!(percent(7, 160), "4.37%");
        assert_eq!(percent(1, 3), "33.33%");
        assert_eq!(percent(2, 7), "28.57%");
        assert_eq!(percent(0, 0), "N/A");
        assert_eq!(percent_json(1, 32), "3.12");
        assert_eq!(percent_json(1, 160), "0.63");
        assert_eq!(percent_json(0, 0), "null");
    }
}
