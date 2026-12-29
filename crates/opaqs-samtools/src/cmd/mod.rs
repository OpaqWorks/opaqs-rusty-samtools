//! One module per samtools C file. Each exposes `main(args, io) -> i32`.
pub mod amplicon_stats;
pub mod bam2depth;
pub mod bam_addrprg;
pub mod bam_ampliconclip;
pub mod bam_cat;
pub mod bam_checksum;
pub mod bam_consensus;
pub mod bam_consensus_tab;
pub mod bam_fastq;
pub mod bam_import;
pub mod bam_lpileup;
pub mod bam_markdup;
pub mod bam_mate;
pub mod bam_md;
pub mod bam_plcmd;
pub mod bam_reheader;
pub mod bam_rmdup;
pub mod bam_samples;
pub mod bam_sort;
pub mod bam_split;
pub mod bam_tview;
pub mod bam_tview_curses;
pub mod bamshuf;
pub mod bedcov;
pub mod coverage;
pub mod cram_size;
pub mod cut_target;
pub mod dict;
pub mod faidx;
pub mod flags;
pub mod flagstat;
pub mod head;
pub mod idxstats;
pub mod index;
pub mod padding;
pub mod phase;
pub mod quickcheck;
pub mod reference;
pub mod reset;
pub mod stats;
pub mod view;

use crate::sam_opts::GlobalArgs;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::{Format, HTS_IDX_DELIM, HtsFile, OpenError};
use opaqs_hts::log::{Errno, Log};

/// `hts_set_fai_filename(fp, fn)` (hts.c): the `fn_aux`, and on CRAM `cram_load_reference`.
///
/// # Errors
/// The `errno` of a failed CRAM reference load (`None`: unchanged).
pub fn set_fai_filename(
    fp: &mut HtsFile<'_>,
    f: &str,
    log: &mut Log<'_>,
) -> Result<(), Option<Errno>> {
    fp.fn_aux = Some(f.to_string());
    fp.set_cram_opt("reference", 0, f.as_bytes(), log)
}

/// `hts_set_opt(fp, CRAM_OPT_REQUIRED_FIELDS, rf)` then `CRAM_OPT_DECODE_MD, 0` (no-ops off CRAM;
/// neither fails on a CRAM reader).
///
/// Ledger D17: with an input filter (`--input-fmt-option filter=...`) everything is decoded. Only
/// the user knows what the filter looks at; C leaves those fields out all the same, and the filter
/// then passes other records of a CRAM than of the BAM with the same reads, exit status 0.
pub fn cram_fields_no_md(fp: &mut HtsFile<'_>, rf: Option<i32>, log: &mut Log<'_>) {
    if fp.filter.is_some() {
        return;
    }
    if let Some(rf) = rf {
        let _ = fp.set_cram_opt("required_fields", i64::from(rf), b"", log);
    }
    let _ = fp.set_cram_opt("decode_md", 0, b"0", log);
}

/// `sam_open_format(fn, "r", &ga.in)`: open, then apply the input options in order as
/// `hts_opt_apply` does (`reference=` -> `fn_aux`; `filter=` -> `hts_set_filter_expression`,
/// the last one wins; `fastq_*` -> `fastq_state_set` on a FASTA / FASTQ file, hts.c:1932-1958).
/// A `fastq_umi_regex` that does not compile fails the open after its message
/// (hts.c:966-985): `Failed to open file`, errno 0 (`Errno::Other(0)`, "Success").
pub fn sam_open_in<'a>(
    fname: &str,
    ga: &GlobalArgs,
    stdin: StdinSource<'a>,
    log: &mut Log<'_>,
) -> Result<HtsFile<'a>, Errno> {
    sam_open_in_after(fname, ga, stdin, None, log)
}

/// [`sam_open_in`] with C's global `errno` before the call (`prior`), which a CRAM open
/// failure that sets none of its own reports (hts.c `hts_open_format`).
pub fn sam_open_in_after<'a>(
    fname: &str,
    ga: &GlobalArgs,
    stdin: StdinSource<'a>,
    prior: Option<Errno>,
    log: &mut Log<'_>,
) -> Result<HtsFile<'a>, Errno> {
    let mut fp = HtsFile::open_after(fname, Some(stdin), ga.in_reference(), prior, log)
        .map_err(|OpenError(e)| e)?;
    let path = fname.find(HTS_IDX_DELIM).map_or(fname, |p| &fname[..p]);
    let is_cram = fp.format.format == Format::Cram;
    let first_is_reference = ga
        .inp
        .specific
        .first()
        .is_some_and(|o| o.key.eq_ignore_ascii_case("reference"));
    for o in &ga.inp.specific {
        if o.key == "filter" || o.key == "FILTER" {
            fp.filter = Some(opaqs_hts::expr::HtsFilter::new(o.val.as_bytes()));
        } else if o.key.to_ascii_lowercase().starts_with("fastq_") {
            if fp
                .set_fastq_opt(&o.key, Some(o.val.as_bytes()), log)
                .is_err()
            {
                log.error("hts_open_format", format!("Failed to open file \"{path}\""));
                return Err(Errno::Other(0));
            }
        } else if is_cram {
            // hts_opt_apply (hts.c:1343): hts_set_opt -> cram_set_voption, in the order given
            let key = o.key.to_ascii_lowercase();
            let ival = opaqs_hts::record::strtol(o.val.as_bytes(), 10).0;
            if let Err(e) = fp.set_cram_opt(&key, ival, o.val.as_bytes(), log) {
                // hts_open_format: a failing reference load reports EINVAL (hts.c:968)
                let e =
                    match e {
                        Some(
                            Errno::NoEnt | Errno::Io | Errno::BadF | Errno::Acces | Errno::IsDir,
                        ) if first_is_reference => Some(Errno::Inval),
                        e => e,
                    };
                let suffix = e.map_or(String::new(), |e| format!(" : {}", e.strerror()));
                log.error(
                    "hts_open_format",
                    format!("Failed to open file \"{path}\"{suffix}"),
                );
                return Err(e.unwrap_or(Errno::Other(0)));
            }
        }
    }
    // C's commands say hts_set_threads / HTS_OPT_THREAD_POOL one by one
    fp.set_threads(ga.pool());
    Ok(fp)
}

/// The program's arguments as `String`s. An argument that is not valid Unicode (on Unix: not
/// UTF-8) cannot be carried by this program; `main` refuses it, it is never rewritten into
/// other text (ledger D18). `Err` holds the position of the first such argument.
pub fn to_strings<I: IntoIterator<Item = std::ffi::OsString>>(it: I) -> Result<Vec<String>, usize> {
    it.into_iter()
        .enumerate()
        .map(|(i, s)| s.into_string().map_err(|_| i))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::to_strings;
    use std::ffi::OsString;

    #[test]
    fn an_argument_that_is_not_unicode_is_refused_not_rewritten() {
        #[cfg(windows)]
        let bad: OsString = std::os::windows::ffi::OsStringExt::from_wide(&[0x61, 0xD800, 0x62]);
        #[cfg(unix)]
        let bad: OsString = std::os::unix::ffi::OsStringExt::from_vec(vec![b'a', 0xff, b'b']);
        assert_eq!(to_strings([OsString::from("x"), bad]), Err(1));
        assert_eq!(
            to_strings([OsString::from("view"), OsString::from("caf\u{e9}.bam")]),
            Ok(vec!["view".to_string(), "caf\u{e9}.bam".to_string()])
        );
    }
}
