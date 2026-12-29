//! The global options of `sam_opts.c` (`SAM_OPT_GLOBAL_OPTIONS`, `parse_sam_global_opt`,
//! `sam_global_opt_help`) with the `hts_parse_format` / `hts_opt_add` validation of hts.c.
use opaqs_hts::getopt::{HasArg, LongOpt};
use opaqs_hts::log::Log;
use opaqs_hts::tpool::Pool;
use std::io::Write;

/// `CHAR_MAX + 1` and following (`SAM_OPT_INPUT_FMT` ...).
pub const SAM_OPT_INPUT_FMT: i32 = 128;
pub const SAM_OPT_INPUT_FMT_OPTION: i32 = 129;
pub const SAM_OPT_OUTPUT_FMT: i32 = 130;
pub const SAM_OPT_OUTPUT_FMT_OPTION: i32 = 131;
pub const SAM_OPT_REFERENCE: i32 = 132;
pub const SAM_OPT_NTHREADS: i32 = 133;
pub const SAM_OPT_WRITE_INDEX: i32 = 134;
pub const SAM_OPT_VERBOSITY: i32 = 135;

const NAMES: [&str; 8] = [
    "input-fmt",
    "input-fmt-option",
    "output-fmt",
    "output-fmt-option",
    "reference",
    "threads",
    "write-index",
    "verbosity",
];

/// `SAM_OPT_VAL(val, defval)`.
fn opt_val(v: u8, def: i32) -> i32 {
    if v == b'-' {
        i32::from(b'?')
    } else if v != 0 {
        i32::from(v)
    } else {
        def
    }
}

/// `SAM_OPT_GLOBAL_OPTIONS(o1, o2, o3, o4, o5, o6)`: 0 = long only, `-` = disabled,
/// a letter = also that short option.
pub fn global_lopts(o: [u8; 6]) -> Vec<LongOpt> {
    vec![
        LongOpt::new(
            "input-fmt",
            HasArg::Required,
            opt_val(o[0], SAM_OPT_INPUT_FMT),
        ),
        LongOpt::new(
            "input-fmt-option",
            HasArg::Required,
            opt_val(o[1], SAM_OPT_INPUT_FMT_OPTION),
        ),
        LongOpt::new(
            "output-fmt",
            HasArg::Required,
            opt_val(o[2], SAM_OPT_OUTPUT_FMT),
        ),
        LongOpt::new(
            "output-fmt-option",
            HasArg::Required,
            opt_val(o[3], SAM_OPT_OUTPUT_FMT_OPTION),
        ),
        LongOpt::new(
            "reference",
            HasArg::Required,
            opt_val(o[4], SAM_OPT_REFERENCE),
        ),
        LongOpt::new("threads", HasArg::Required, opt_val(o[5], SAM_OPT_NTHREADS)),
        LongOpt::new("write-index", HasArg::No, SAM_OPT_WRITE_INDEX),
        LongOpt::new("verbosity", HasArg::Required, SAM_OPT_VERBOSITY),
    ]
}

/// One `hts_opt` (key as given, value as given or "1").
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HtsOpt {
    pub key: String,
    pub val: String,
}

/// The parts of `htsFormat` the global options fill in.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FmtSpec {
    /// Format keyword after `hts_parse_format` (`sam`, `sam.gz`, `bam`, ...); empty if unset.
    pub format: String,
    /// `compression == bgzf` was forced (SAM output with a compression level).
    pub bgzf: bool,
    pub specific: Vec<HtsOpt>,
}

/// `-@` when it is not given: 0. A debug build, which only the tests run, takes the number
/// from `OPAQS_TEST_THREADS`: every differential does each case a second time with worker
/// threads, and its command line (which ends up in `@PG CL`) must stay the same.
pub fn default_threads() -> i32 {
    if !cfg!(debug_assertions) {
        return 0;
    }
    std::env::var("OPAQS_TEST_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0)
}

impl Default for GlobalArgs {
    fn default() -> Self {
        Self {
            inp: FmtSpec::default(),
            out: FmtSpec::default(),
            reference: None,
            nthreads: default_threads(),
            write_index: false,
            pool: std::cell::OnceCell::new(),
        }
    }
}

/// `sam_global_args`.
#[derive(Debug, Clone)]
pub struct GlobalArgs {
    pub inp: FmtSpec,
    pub out: FmtSpec,
    pub reference: Option<String>,
    pub nthreads: i32,
    pub write_index: bool,
    /// The worker threads, made when the first file asks for them ([`GlobalArgs::pool`]).
    pool: std::cell::OnceCell<Option<Pool>>,
}

impl GlobalArgs {
    /// The worker threads of `-@ N` (or of a file's `nthreads=N` option), one pool for all
    /// the files of the command; `None` for 0 and below.
    pub fn pool(&self) -> Option<&Pool> {
        self.pool
            .get_or_init(|| {
                let of_files = self
                    .inp
                    .specific
                    .iter()
                    .chain(&self.out.specific)
                    .filter(|o| o.key.eq_ignore_ascii_case("nthreads"))
                    .filter_map(|o| parse_int_value(&o.val));
                Pool::new(of_files.fold(self.nthreads, i32::max))
            })
            .as_ref()
    }

    /// The reference to use for reading (`fn_aux` after `hts_opt_apply`): the last
    /// `reference=` input option.
    pub fn in_reference(&self) -> Option<&str> {
        self.inp
            .specific
            .iter()
            .rev()
            .find(|o| o.key == "reference" || o.key == "REFERENCE")
            .map(|o| o.val.as_str())
    }
}

/// `parse_int_value`: decimal `strtol` that must use the whole string and fit an `int`.
pub fn parse_int_value(s: &str) -> Option<i32> {
    let b = s.as_bytes();
    let (v, used, erange) = opaqs_hts::record::strtol_errno(b, 10);
    if used == 0 || used != b.len() || erange {
        return None;
    }
    i32::try_from(v).ok()
}

/// `parse_long_value(optarg, &value, base)`: `strtol` that must use the whole string and
/// leave `errno` 0 (sam_opts.c:56).
pub fn parse_long_value(s: &str, base: u32) -> Option<i64> {
    let b = s.as_bytes();
    let (v, used, erange) = opaqs_hts::record::strtol_errno(b, base);
    if used == 0 || used != b.len() || erange {
        return None;
    }
    Some(v)
}

/// `get_int_kmg(str, min, max, kmg, &val)`.
fn get_int_kmg(s: &str, min: i64, max: i64, kmg: bool, log: &mut Log<'_>) -> Result<i64, ()> {
    let b = s.as_bytes();
    let (mut l, mut end) = opaqs_hts::record::strtol(b, 10);
    if l < i64::from(i32::MIN) || l > i64::from(i32::MAX) {
        log.error(
            "get_int_kmg",
            format!("Value of out range: expected >= {min}_val and <= {max}"),
        );
        return Err(());
    }
    if kmg {
        match b.get(end) {
            Some(b'g' | b'G') => {
                l *= 1024 * 1024 * 1024;
                end += 1;
            }
            Some(b'm' | b'M') => {
                l *= 1024 * 1024;
                end += 1;
            }
            Some(b'k' | b'K') => {
                l *= 1024;
                end += 1;
            }
            _ => {}
        }
    }
    if end < b.len() {
        log.error(
            "get_int_kmg",
            [b"Unrecognised suffix '".as_slice(), &b[end..], b"'"].concat(),
        );
        return Err(());
    }
    if l < min || l > max {
        log.error(
            "get_int_kmg",
            format!("Value of out range: expected >= {min}_val and <= {max}"),
        );
        return Err(());
    }
    Ok(l)
}

/// `hts_opt_add`: validate one `KEY[=VALUE]` and append it.
pub fn hts_opt_add(list: &mut Vec<HtsOpt>, arg: &str, log: &mut Log<'_>) -> Result<(), ()> {
    let (key, val) = match arg.find('=') {
        Some(p) => (&arg[..p], &arg[p + 1..]),
        None => (arg, "1"),
    };
    let im = i64::from(i32::MAX);
    let is = |a: &str| key == a || key == a.to_ascii_uppercase();
    let range: Option<(i64, i64, bool)> = if is("decode_md") {
        Some((0, 1, false))
    } else if is("verbosity") {
        Some((0, im, false))
    } else if is("seqs_per_slice") {
        Some((1, im / 512, false))
    } else if is("bases_per_slice") {
        Some((1, im, false))
    } else if is("slices_per_container") {
        Some((1, 512, false))
    } else if is("embed_ref") {
        Some((-1, 2, false))
    } else if is("no_ref")
        || is("pos_delta")
        || is("ignore_md5")
        || is("use_bzip2")
        || is("use_rans")
        || is("use_lzma")
        || is("use_tok")
        || is("use_fqz")
        || is("use_arith")
        || is("store_md")
        || is("store_nm")
        || is("remove_ur")
    {
        Some((0, 1, false))
    } else if is("multi_seq_per_slice") {
        Some((-1, 1, false))
    } else if is("nthreads") {
        Some((0, im / 2, false))
    } else if is("cache_size") {
        Some((0, im / 2, true))
    } else if is("required_fields") {
        // SAM_RGAUX * 2 - 1
        Some((0, 0x8000 * 2 - 1, false))
    } else if is("lossy_names") {
        Some((0, im, false))
    } else if is("block_size") {
        Some((0, im, true))
    } else if is("level") {
        Some((-1, im, false))
    } else {
        None
    };
    let known_string = is("fast")
        || is("normal")
        || is("small")
        || is("archive")
        || is("reference")
        || is("version")
        || is("name_prefix")
        || is("filter")
        || is("fastq_aux")
        || is("fastq_barcode")
        || is("fastq_rnum")
        || is("fastq_casava")
        || is("fastq_name2")
        || is("fastq_umi")
        || is("fastq_umi_regex");
    if let Some((min, max, kmg)) = range {
        get_int_kmg(val, min, max, kmg, log)?;
    } else if !known_string {
        log.error("hts_opt_add", format!("Unknown option '{key}'"));
        return Err(());
    }
    list.push(HtsOpt {
        key: key.to_string(),
        val: val.to_string(),
    });
    Ok(())
}

/// `hts_parse_format`.
pub fn hts_parse_format(spec: &mut FmtSpec, s: &str, log: &mut Log<'_>) -> Result<(), ()> {
    let b = s.as_bytes();
    let mut i = 0;
    let mut kw = Vec::new();
    while i < b.len() && b[i] != b',' {
        if kw.len() < 8 {
            kw.push(b[i].to_ascii_lowercase());
        }
        i += 1;
    }
    let rest = if i < b.len() { &s[i + 1..] } else { "" };
    let kw = String::from_utf8_lossy(&kw).into_owned();
    let ok = matches!(
        kw.as_str(),
        "sam"
            | "sam.gz"
            | "bam"
            | "cram"
            | "vcf"
            | "bcf"
            | "fastq"
            | "fq"
            | "fastq.gz"
            | "fq.gz"
            | "fasta"
            | "fa"
            | "fasta.gz"
            | "fa.gz"
    );
    if !ok {
        return Err(());
    }
    spec.format = kw;
    // hts_parse_opt_list
    let mut r = rest;
    while !r.is_empty() {
        r = r.trim_start_matches(',');
        let end = r.find(',').unwrap_or(r.len());
        let arg: String = r[..end].chars().take(8000).collect();
        hts_opt_add(&mut spec.specific, &arg, log)?;
        r = if end < r.len() { &r[end + 1..] } else { "" };
    }
    Ok(())
}

/// `parse_sam_global_opt`: 0 on success, -1 on failure (messages written).
pub fn parse_sam_global_opt(
    c: i32,
    optarg: Option<&str>,
    lopts: &[LongOpt],
    ga: &mut GlobalArgs,
    log: &mut Log<'_>,
) -> i32 {
    let Some(lo) = lopts.iter().find(|l| l.val == c) else {
        let _ = log.err().write_all(b"Unexpected global option.\n");
        return -1;
    };
    let arg = optarg.unwrap_or("");
    let mut r = 0;
    match lo.name {
        "input-fmt" => {
            if hts_parse_format(&mut ga.inp, arg, log).is_err() {
                r = -1;
            }
        }
        "input-fmt-option" => {
            if hts_opt_add(&mut ga.inp.specific, arg, log).is_err() {
                r = -1;
            }
        }
        "output-fmt" => {
            if hts_parse_format(&mut ga.out, arg, log).is_err() {
                r = -1;
            }
        }
        "output-fmt-option" => {
            if hts_opt_add(&mut ga.out.specific, arg, log).is_err() {
                r = -1;
            }
        }
        "reference" => {
            ga.reference = Some(arg.to_string());
            let o = format!("reference={arg}");
            let a = hts_opt_add(&mut ga.inp.specific, &o, log).is_err();
            let b = hts_opt_add(&mut ga.out.specific, &o, log).is_err();
            if a || b {
                r = -1;
            }
        }
        "threads" => match parse_int_value(arg) {
            Some(v) => ga.nthreads = v,
            None => {
                let _ = log.err().write_all(b"Invalid threads value.\n");
                return -1;
            }
        },
        "write-index" => ga.write_index = true,
        "verbosity" => match parse_int_value(arg) {
            Some(v) => log.verbose = v,
            None => {
                let _ = log.err().write_all(b"Invalid verbosity value.\n");
                return -1;
            }
        },
        _ => {
            let _ = log.err().write_all(b"Unexpected global option.\n");
            return -1;
        }
    }
    if ga.out.format == "sam"
        && ga
            .out
            .specific
            .iter()
            .any(|o| o.key == "level" || o.key == "LEVEL")
    {
        ga.out.bgzf = true;
    }
    r
}

/// `sam_global_opt_help(fp, shortopts)`.
pub fn sam_global_opt_help(fp: &mut dyn Write, shortopts: &str) {
    let mut s = String::new();
    for (i, ch) in shortopts.chars().enumerate() {
        if i >= NAMES.len() {
            break;
        }
        if ch == '-' {
            continue;
        }
        if ch == '.' {
            s.push_str("      --");
        } else {
            s.push_str(&format!("  -{ch}, --"));
        }
        s.push_str(match NAMES[i] {
            "input-fmt" => {
                "input-fmt FORMAT[,OPT[=VAL]]...\n               Specify input format (SAM, BAM, CRAM)\n"
            }
            "input-fmt-option" => {
                "input-fmt-option OPT[=VAL]\n               Specify a single input file format option in the form\n               of OPTION or OPTION=VALUE\n"
            }
            "output-fmt" => {
                "output-fmt FORMAT[,OPT[=VAL]]...\n               Specify output format (SAM, BAM, CRAM)\n"
            }
            "output-fmt-option" => {
                "output-fmt-option OPT[=VAL]\n               Specify a single output file format option in the form\n               of OPTION or OPTION=VALUE\n"
            }
            "reference" => "reference FILE\n               Reference sequence FASTA FILE [null]\n",
            "threads" => "threads INT\n               Number of additional threads to use [0]\n",
            "write-index" => "write-index\n               Automatically index the output files [off]\n",
            _ => "verbosity INT\n               Set level of verbosity\n",
        });
    }
    s.push_str("\nSee https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\nfor more details.\n");
    let _ = fp.write_all(s.as_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn int_values_like_strtol() {
        assert_eq!(parse_int_value("12"), Some(12));
        assert_eq!(parse_int_value(" 12"), Some(12));
        assert_eq!(parse_int_value("12 "), None);
        assert_eq!(parse_int_value(""), None);
        assert_eq!(parse_int_value("2147483648"), None);
        assert_eq!(parse_int_value("-2147483648"), Some(i32::MIN));
        assert_eq!(parse_int_value("0x10"), None);
    }

    /// B6: `parse_long_value` is `strtol` with errno: the LP64 limits are valid in any
    /// base form, one beyond is ERANGE.
    #[test]
    fn long_values_use_strtols_errno() {
        assert_eq!(parse_long_value("0x7fffffffffffffff", 0), Some(i64::MAX));
        assert_eq!(parse_long_value("-0x8000000000000000", 0), Some(i64::MIN));
        assert_eq!(parse_long_value("9223372036854775807", 0), Some(i64::MAX));
        assert_eq!(parse_long_value("+9223372036854775807", 0), Some(i64::MAX));
        assert_eq!(parse_long_value("-9223372036854775808", 0), Some(i64::MIN));
        assert_eq!(
            parse_long_value("0777777777777777777777", 0),
            Some(i64::MAX)
        );
        assert_eq!(parse_long_value("0x8000000000000000", 0), None);
        assert_eq!(parse_long_value("-0x8000000000000001", 0), None);
        assert_eq!(parse_long_value("9223372036854775808", 0), None);
        assert_eq!(parse_long_value("01000000000000000000000", 0), None);
        assert_eq!(parse_long_value("99999999999999999999999", 0), None);
        assert_eq!(parse_long_value(" 7", 0), Some(7));
        assert_eq!(parse_long_value("7 ", 0), None);
        assert_eq!(parse_long_value("0x", 0), None);
        assert_eq!(parse_long_value("", 0), None);
    }

    #[test]
    fn opt_add_validates_like_htslib() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut l = Vec::new();
        assert!(hts_opt_add(&mut l, "level=3", &mut log).is_ok());
        assert!(hts_opt_add(&mut l, "nope", &mut log).is_err());
        assert!(hts_opt_add(&mut l, "cache_size=10k", &mut log).is_ok());
        assert!(hts_opt_add(&mut l, "decode_md=2", &mut log).is_err());
        assert!(hts_opt_add(&mut l, "level=3x", &mut log).is_err());
        assert_eq!(
            String::from_utf8(e).expect("utf8"),
            "[E::hts_opt_add] Unknown option 'nope'\n\
             [E::get_int_kmg] Value of out range: expected >= 0_val and <= 1\n\
             [E::get_int_kmg] Unrecognised suffix 'x'\n"
        );
    }
}
