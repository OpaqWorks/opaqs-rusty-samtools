//! `samtools fastq` / `fasta` / `bam2fq` (bam_fastq.c, the whole file).
//!
//! The FASTQ/FASTA writer itself is htslib's (`opaqs_hts::fastq`, opened through
//! [`SamOut::open_fastx`]). Threads (`-@`, ledger D13): accepted and ignored. CRAM input is
//! refused as everywhere; FASTQ/FASTA input is read by htslib's reader
//! (`HtsFile::read1`).
//!
//! Where samtools 1.25 has no defined result the port refuses (ledger D4, exit 1): a soft
//! clip removal on a read whose CIGAR covers more bases than SEQ holds, the quality byte of
//! a read without SEQ and aux data when it decides between two copies, a non-string barcode
//! copied by `-i` with no NUL inside the record, an `--index-format` read past its end. Where
//! it loses or garbles records with exit 0 the port does what the code means (ledger D17,
//! proposals): (o) the current read name is kept as its own copy, (p) an index
//! part never steps past the end of the barcode, (q) two outputs that would write one file
//! through two handles are refused, and (f) an output that is the input is refused.
use crate::Io;
use crate::cmd::bam_sort::Sh;
use crate::cmd::sam_open_in;
use crate::sam_opts::{
    GlobalArgs, global_lopts, parse_int_value, parse_long_value, parse_sam_global_opt,
    sam_global_opt_help,
};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CIGAR_STR, BAM_CSOFT_CLIP, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY,
    BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, SEQ_NT16_STR, SetAln, bam_aux2f, bam_aux2i, bam_set1,
    cigar_type,
};
use opaqs_hts::samout::{FastxWriteError, SamOut};
use std::cell::RefCell;
use std::collections::HashSet;
use std::io::Write;

const DEFAULT_BARCODE_TAG: &str = "BC";
const DEFAULT_QUALITY_TAG: &str = "QT";

/// `LONGOPT(c)`.
const fn longopt(c: u8) -> i32 {
    c as i32 + 128
}

/// The complement table of `removesoftclips` and `fastq_format1`.
const NT16_FLIP: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

fn is_fq(command: &str) -> bool {
    command.eq_ignore_ascii_case("fastq") || command.eq_ignore_ascii_case("bam2fq")
}

/// `bam2fq_usage(to, command)`.
fn usage(to: &mut dyn Write, command: &str) {
    let fq = is_fq(command);
    let kind = if fq { "FASTQ" } else { "FASTA" };
    let ext = if fq { "fq" } else { "fa" };
    let mut s = format!("Usage: samtools {command} [options...] <in.bam>\n");
    s.push_str(&format!(
        "\n\
Description:\n\
Converts a SAM, BAM or CRAM to {kind} format.\n\
\n\
Options:\n\
\x20 -0 FILE      write reads designated READ_OTHER to FILE\n\
\x20 -1 FILE      write reads designated READ1 to FILE\n\
\x20 -2 FILE      write reads designated READ2 to FILE\n\
\x20 -o FILE      write reads designated READ1 or READ2 to FILE\n\
\x20              note: if a singleton file is specified with -s, only\n\
\x20              paired reads will be written to the -1 and -2 files.\n\
\x20 -d, --tag TAG[:VAL]\n\
\x20              only include reads containing TAG, optionally with value VAL\n\
\x20 -D, --tag-file STR:FILE\n\
\x20              only include reads containing TAG, with a value listed in FILE\n\
\x20 -f, --require-flags INT\n\
\x20              only include reads with all  of the FLAGs in INT present [0]\n\
\x20 -F, --excl[ude]-flags INT\n\
\x20              only include reads with none of the FLAGs in INT present [0x900]\n\
\x20     --rf, --incl[ude]-flags INT\n\
\x20              only include reads with any  of the FLAGs in INT present [0]\n\
\x20 -G INT       only EXCLUDE reads with all  of the FLAGs in INT present [0]\n\
\x20 -n           don't append /1 and /2 to the read name\n\
\x20 -N           always append /1 and /2 to the read name\n\
\x20 --no-sc      Remove soft-clips from output\n\
\x20 --sc-aux TAG Tag with which to backup the removed soft-clip data [s0]\n\
\x20 --no-sc-bkp  Do not backup removed soft-clips as aux tags\n"
    ));
    if fq {
        s.push_str("  -O           output quality in the OQ tag if present\n");
    }
    s.push_str(&format!(
        "  -s FILE      write singleton reads designated READ1 or READ2 to FILE\n\
\x20 -t           copy RG, BC and QT tags to the {kind} header line\n"
    ));
    s.push_str(&format!(
        "  -T TAGLIST   copy arbitrary tags to the {kind} header line, '*' for all\n"
    ));
    if fq {
        s.push_str("  -v INT       default quality score if not given in file [1]\n");
    }
    s.push_str(
        "  -i           add Illumina Casava 1.8 format entry to header (eg 1:N:0:ATCACG)\n\
\x20 -U, --UMI     add UMI to read name\n\
\x20 --UMI-tag TAG-LIST\n\
\x20              the list of aux tags to search for UMI barcode [RX,OX]\n\
\x20 -c INT       compression level [0..9] to use when writing bgzf files [1]\n\
\x20 --i1 FILE    write first index reads to FILE\n\
\x20 --i2 FILE    write second index reads to FILE\n\
\x20 --barcode-tag TAG\n\
\x20              Barcode tag [BC]\n",
    );
    if fq {
        s.push_str("  --quality-tag TAG\n               Quality tag [QT]\n");
    }
    s.push_str("  --index-format STR\n               How to parse barcode and quality tags\n\n");
    let _ = to.write_all(s.as_bytes());
    sam_global_opt_help(to, "-.--.@-.");
    let _ = to.write_all(
        b"\n\
The files will be automatically compressed if the file names have a .gz\n\
or .bgzf extension.  The input to this program must be collated by name.\n\
Run 'samtools collate' or 'samtools sort -n' to achieve this.\n\
\n\
Reads are designated READ1 if FLAG READ1 is set and READ2 is not set.\n\
Reads are designated READ2 if FLAG READ1 is not set and READ2 is set.\n\
Otherwise reads are designated READ_OTHER (both flags set or both flags unset).\n\
Run 'samtools flags' for more information on flag codes and meanings.\n\
\n\
The index-format string describes how to parse the barcode and quality tags.\n\
It is made up of 'i' or 'n' followed by a length or '*'.  For example:\n\
\x20  i14i8       The first 14 characters are index 1, the next 8 are index 2\n\
\x20  n8i14       Ignore the first 8 characters, and use the next 14 for index 1\n\n\
If the tag contains a separator, then the numeric part can be replaced with\n\
'*' to mean 'read until the separator or end of tag', for example:\n\
\x20  i*i*        Break the tag at the separator into index 1 and index 2\n\
\x20  n*i*        Ignore the left part of the tag until the separator,\n\
\x20              then use the second part of the tag as index 1\n",
    );
    let _ = to.write_all(
        format!(
            "\n\
Examples:\n\
To get just the paired reads in separate files, use:\n\
\x20  samtools {command} -1 pair1.{ext} -2 pair2.{ext} -0 /dev/null -s /dev/null -n in.bam\n\
\nTo get all non-supplementary/secondary reads in a single file, redirect\n\
the output:\n\
\x20  samtools {command} in.bam > all_reads.{ext}\n"
        )
        .as_bytes(),
    );
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum FileType {
    Fasta,
    Fastq,
}

/// `bam2fq_opts_t`.
#[allow(clippy::struct_excessive_bools)]
struct Opts {
    fnse: Option<String>,
    fnr: [Option<String>; 3],
    fn_input: String,
    has12: bool,
    has12always: bool,
    use_oq: bool,
    copy_tags: bool,
    illumina_tag: bool,
    no_sc: bool,
    sc2aux: bool,
    flag_on: i32,
    flag_off: i32,
    flag_alloff: i32,
    flag_anyon: i32,
    ga: GlobalArgs,
    filetype: FileType,
    def_qual: i32,
    barcode_tag: String,
    quality_tag: String,
    index_file: [Option<String>; 2],
    index_format: Option<String>,
    extra_tags: Option<String>,
    compression_level: i8,
    /// `filter_tag`: the first two bytes of the last `-d` / `-D` argument.
    filter_tag: Option<[u8; 2]>,
    filter_tag_vals: Option<HashSet<Vec<u8>>>,
    scauxtag: Option<[u8; 2]>,
    umi: bool,
    umi_tag: String,
}

/// C `long` of this build (64 bits; the test model of the Windows reference: 32).
fn c_parse_long(s: &str) -> Option<i64> {
    let v = parse_long_value(s, 0)?;
    if cfg!(feature = "model-win32-long") && i32::try_from(v).is_err() {
        return None;
    }
    Some(v)
}

/// glibc `atoi`: `strtol` cut to `int` (the model build: a 32-bit `long` saturates first).
fn c_atoi(s: &str) -> i32 {
    let (v, _, _) = opaqs_hts::record::strtol_errno(s.as_bytes(), 10);
    if cfg!(feature = "model-win32-long") {
        v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
    } else {
        v as i32
    }
}

/// What the command shares while it runs: stdout, the diagnostics and C's `errno`.
struct Ctx<'s, 'w, 'e> {
    stdout: &'s RefCell<&'w mut dyn Write>,
    log: Log<'e>,
    errno: Option<Errno>,
}

/// The output handles in the order they were opened and which slot is which
/// (`bam2fq_state_t`'s `fpse`, `fpr[3]`, `fpi[2]`, `hstdout`).
struct Outs<'a> {
    /// `None` once closed.
    v: Vec<Option<SamOut<'a>>>,
    names: Vec<String>,
    fpse: Option<usize>,
    fpr: [usize; 3],
    fpi: [Option<usize>; 2],
    hstdout: Option<usize>,
    /// `samtools_stdout` (`autoflush_if_stdout`).
    autoflush: Option<usize>,
}

impl Ctx<'_, '_, '_> {
    /// `print_error` / `print_error_errno` (`with_errno`): `fflush(stdout)` and
    /// `hts_flush(samtools_stdout)` first.
    fn perr(&mut self, outs: Option<&mut Outs<'_>>, sub: &str, msg: &[u8], with_errno: bool) {
        let e = if with_errno {
            self.errno.filter(|e| *e != Errno::Other(0))
        } else {
            None
        };
        let _ = self.stdout.borrow_mut().flush();
        if let Some(o) = outs
            && let Some(i) = o.autoflush
            && let Some(Some(f)) = o.v.get_mut(i)
        {
            let _ = f.flush_log(&mut self.log);
        }
        let mut m = format!("samtools {sub}: ").into_bytes();
        m.extend_from_slice(msg);
        if let Some(e) = e {
            m.extend_from_slice(b": ");
            m.extend_from_slice(e.strerror().as_bytes());
        }
        m.push(b'\n');
        let _ = self.log.err().write_all(&m);
    }

    fn eprint(&mut self, msg: &[u8]) {
        let _ = self.log.err().write_all(msg);
    }

    /// `bam_aux_get(b, tag)` with the `errno` it leaves.
    fn aux_get(&mut self, b: &Bam1, tag: [u8; 2]) -> Option<usize> {
        match b.aux_get(&tag, &mut self.log) {
            Ok(Some(o)) => Some(o),
            Ok(None) => {
                self.errno = Some(Errno::NoEnt);
                None
            }
            Err(()) => {
                self.errno = Some(Errno::Inval);
                None
            }
        }
    }
}

fn tag2(s: &str) -> [u8; 2] {
    let b = s.as_bytes();
    [
        b.first().copied().unwrap_or(0),
        b.get(1).copied().unwrap_or(0),
    ]
}

/// `kfgetline` over a whole file (`fgets` into a `kstring` that grows by
/// `ks_resize(m + 200)`): the lines as `add_tag_file` takes them. A NUL byte ends what
/// `strlen` counts of an `fgets` chunk; the rest of that chunk is lost and the next chunk
/// continues the line, as in C.
fn kfgetlines(data: &[u8]) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let mut m: usize = 0;
    let mut pos = 0;
    loop {
        let mut s: Vec<u8> = Vec::new();
        loop {
            if !(s.is_empty() || s.last() != Some(&b'\n')) {
                break;
            }
            if m - s.len() < 200 {
                let want = m + 200;
                if m < want {
                    m = want + (want >> 1);
                }
            }
            let n = m - s.len();
            // fgets(buf, n, fp): at most n-1 bytes, up to and including a newline
            if pos >= data.len() {
                break;
            }
            let mut k = 0;
            while k < n - 1 && pos + k < data.len() {
                k += 1;
                if data[pos + k - 1] == b'\n' {
                    break;
                }
            }
            let chunk = &data[pos..pos + k];
            pos += k;
            let l = chunk.iter().position(|&c| c == 0).unwrap_or(chunk.len());
            s.extend_from_slice(&chunk[..l]);
        }
        if s.is_empty() {
            return out;
        }
        if s.last() == Some(&b'\n') {
            s.pop();
            if s.last() == Some(&b'\r') {
                s.pop();
            }
        }
        out.push(s);
    }
}

/// `add_tag_file(opts, fn)`: 0, or -1 (message printed).
fn add_tag_file(ctx: &mut Ctx<'_, '_, '_>, opts: &mut Opts, fname: &str) -> i32 {
    let path = std::path::Path::new(fname);
    let data = match opaqs_hts::hfile::open_file(path) {
        // Linux: fopen of a directory succeeds and fgets fails with EISDIR: no values
        Err(Errno::IsDir) => {
            ctx.errno = Some(Errno::IsDir);
            return 0;
        }
        Err(e) => {
            ctx.errno = Some(e);
            ctx.perr(
                None,
                "fastq",
                format!("failed to open \"{fname}\" for reading").as_bytes(),
                true,
            );
            return -1;
        }
        Ok(mut f) => {
            let mut d = Vec::new();
            if let Err(e) = std::io::Read::read_to_end(&mut f, &mut d) {
                ctx.errno = Some(Errno::from_io(&e));
            }
            d
        }
    };
    for l in kfgetlines(&data) {
        opts.filter_tag_vals
            .get_or_insert_with(HashSet::new)
            .insert(l);
    }
    0
}

/// `parse_opts`: `Ok(Some(opts))` to run, `Ok(None)` for the usage on stdout (exit 0),
/// `Err(())` for a failure (messages written).
fn parse_opts(
    args: &[String],
    stdin_is_tty: bool,
    posixly_correct: bool,
    ctx: &mut Ctx<'_, '_, '_>,
) -> Result<Option<Opts>, ()> {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let type_str = argv[0].clone();
    let mut o = Opts {
        fnse: None,
        fnr: [None, None, None],
        fn_input: String::new(),
        has12: true,
        has12always: false,
        use_oq: false,
        copy_tags: false,
        illumina_tag: false,
        no_sc: false,
        sc2aux: true,
        flag_on: 0,
        flag_off: i32::from(BAM_FSECONDARY | BAM_FSUPPLEMENTARY),
        flag_alloff: 0,
        flag_anyon: 0,
        ga: GlobalArgs::default(),
        filetype: FileType::Fastq,
        def_qual: 1,
        barcode_tag: String::new(),
        quality_tag: String::new(),
        index_file: [None, None],
        index_format: None,
        extra_tags: None,
        compression_level: 1,
        filter_tag: None,
        filter_tag_vals: None,
        scauxtag: None,
        umi: false,
        umi_tag: "OX,RX".to_string(),
    };
    let mut barcode_tag = None;
    let mut quality_tag = None;
    let mut lopts = global_lopts([b'-', 0, b'-', b'-', 0, b'@']);
    lopts.extend([
        LongOpt::new("require-flags", Required, i32::from(b'f')),
        LongOpt::new("excl-flags", Required, i32::from(b'F')),
        LongOpt::new("exclude-flags", Required, i32::from(b'F')),
        LongOpt::new("rf", Required, longopt(b'g')),
        LongOpt::new("incl-flags", Required, longopt(b'g')),
        LongOpt::new("include-flags", Required, longopt(b'g')),
        LongOpt::new("i1", Required, 1),
        LongOpt::new("I1", Required, 1),
        LongOpt::new("i2", Required, 2),
        LongOpt::new("I2", Required, 2),
        LongOpt::new("if", Required, 3),
        LongOpt::new("IF", Required, 3),
        LongOpt::new("index-format", Required, 3),
        LongOpt::new("barcode-tag", Required, i32::from(b'b')),
        LongOpt::new("quality-tag", Required, i32::from(b'q')),
        LongOpt::new("tag", Required, i32::from(b'd')),
        LongOpt::new("tag-file", Required, i32::from(b'D')),
        LongOpt::new("no-sc", No, 4),
        LongOpt::new("no-sc-bkp", No, 5),
        LongOpt::new("sc-aux", Required, 6),
        LongOpt::new("UMI", No, i32::from(b'U')),
        LongOpt::new("UMI-tag", Required, longopt(b'U')),
    ]);
    let mut g = Getopt::new(
        argv,
        "0:1:2:o:f:F:G:niNOs:c:tT:v:@:d:D:U",
        &lopts,
        posixly_correct,
    );
    let usage_err = |ctx: &mut Ctx<'_, '_, '_>| usage(ctx.log.err(), &type_str);
    loop {
        let c = g.next(ctx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        let flag_value = |ctx: &mut Ctx<'_, '_, '_>, letter: char| -> Result<i32, ()> {
            match c_parse_long(&oa) {
                Some(v) => Ok(v as i32),
                None => {
                    ctx.perr(
                        None,
                        "fastq",
                        format!("invalid -{letter} value \"{oa}\"").as_bytes(),
                        false,
                    );
                    Err(())
                }
            }
        };
        match c {
            0x62 => barcode_tag = Some(oa),
            0x71 => quality_tag = Some(oa),
            1 => o.index_file[0] = Some(oa),
            2 => o.index_file[1] = Some(oa),
            3 => o.index_format = Some(oa),
            0x30 => o.fnr[0] = Some(oa),
            0x31 => o.fnr[1] = Some(oa),
            0x32 => o.fnr[2] = Some(oa),
            0x6f => {
                o.fnr[1] = Some(oa.clone());
                o.fnr[2] = Some(oa);
            }
            0x66 => o.flag_on |= flag_value(ctx, 'f')?,
            // flag_off is replaced (it has a default of 0x900)
            0x46 => o.flag_off = flag_value(ctx, 'F')?,
            // C prints "-f" for -G and --rf too
            0x47 => o.flag_alloff |= flag_value(ctx, 'f')?,
            x if x == longopt(b'g') => o.flag_anyon |= flag_value(ctx, 'f')?,
            0x6e => o.has12 = false,
            0x4e => o.has12always = true,
            0x4f => o.use_oq = true,
            0x73 => o.fnse = Some(oa),
            0x74 => o.copy_tags = true,
            0x69 => o.illumina_tag = true,
            0x55 => o.umi = true,
            x if x == longopt(b'U') => o.umi_tag = oa,
            0x63 => {
                // `char compression_level = atoi(optarg)`
                let v = c_atoi(&oa) as i8;
                o.compression_level = v.clamp(0, 9);
            }
            0x54 => o.extra_tags = Some(oa),
            0x76 => match parse_int_value(&oa) {
                Some(v) => o.def_qual = v,
                None => {
                    ctx.perr(
                        None,
                        "fastq",
                        format!("Invalid -v value: \"{oa}\"").as_bytes(),
                        false,
                    );
                    return Err(());
                }
            },
            0x64 => {
                let b = oa.as_bytes();
                if b.len() < 2 || (b.len() > 2 && b[2] != b':') {
                    ctx.perr(
                        None,
                        "fastq",
                        format!("Invalid \"tag:value\" option: \"{oa}\"").as_bytes(),
                        false,
                    );
                    return Err(());
                }
                if o.filter_tag.is_some_and(|t| t != [b[0], b[1]]) {
                    ctx.perr(
                        None,
                        "fastq",
                        b"Different tag type specified to before",
                        false,
                    );
                    return Err(());
                }
                if b.len() >= 3 {
                    o.filter_tag_vals
                        .get_or_insert_with(HashSet::new)
                        .insert(b[3..].to_vec());
                }
                o.filter_tag = Some([b[0], b[1]]);
            }
            0x44 => {
                let b = oa.as_bytes();
                if b.len() < 4 || (b[2] != b':' && b[2] != b';') {
                    ctx.perr(
                        None,
                        "view",
                        format!("Invalid \"tag:file\" option: \"{oa}\"").as_bytes(),
                        false,
                    );
                    return Err(());
                }
                if o.filter_tag.is_some_and(|t| t != [b[0], b[1]]) {
                    ctx.perr(
                        None,
                        "fastq",
                        b"Different tag type specified to before",
                        false,
                    );
                    return Err(());
                }
                if add_tag_file(ctx, &mut o, &oa[3..]) < 0 {
                    return Err(());
                }
                o.filter_tag = Some([b[0], b[1]]);
            }
            4 => o.no_sc = true,
            5 => o.sc2aux = false,
            6 => {
                if oa.len() != 2 {
                    let sub = if type_str.eq_ignore_ascii_case("fasta") {
                        "fasta"
                    } else {
                        "fastq"
                    };
                    ctx.perr(None, sub, b"Invalid backup tag", false);
                    return Err(());
                }
                o.scauxtag = Some(tag2(&oa));
            }
            0x3f => {
                usage_err(ctx);
                return Err(());
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut o.ga, &mut ctx.log)
                    != 0
                {
                    usage_err(ctx);
                    return Err(());
                }
            }
        }
    }
    if o.fnr[1].is_some() || o.fnr[2].is_some() {
        o.has12 = false;
    }
    if o.has12always {
        o.has12 = true;
    }
    o.barcode_tag = barcode_tag.unwrap_or_else(|| DEFAULT_BARCODE_TAG.to_string());
    o.quality_tag = quality_tag.unwrap_or_else(|| DEFAULT_QUALITY_TAG.to_string());
    let n_index = o
        .index_format
        .as_deref()
        .map_or(0, |f| f.bytes().filter(|&c| c == b'i').count());
    if n_index > 2 {
        ctx.eprint(b"Invalid index format: more than 2 indexes\n");
        usage_err(ctx);
        return Err(());
    }
    if o.index_file[1].is_some() && o.index_file[0].is_none() {
        ctx.eprint(b"Index one specified, but index two not given\n");
        usage_err(ctx);
        return Err(());
    }
    if o.illumina_tag && n_index == 0 {
        ctx.eprint(
            b"You must specify an index format (--index-format) with the Illumina Casava (-i) option\n",
        );
        usage_err(ctx);
        return Err(());
    }
    if n_index == 0 && o.index_file[0].is_some() {
        ctx.eprint(b"index_format not specified, but index file given\n");
        usage_err(ctx);
        return Err(());
    }
    if !(0..=93).contains(&o.def_qual) {
        ctx.eprint(
            format!(
                "Invalid -v default quality {}, allowed range 0 to 93\n",
                o.def_qual
            )
            .as_bytes(),
        );
        usage_err(ctx);
        return Err(());
    }
    if is_fq(&type_str) {
        o.filetype = FileType::Fastq;
    } else if type_str.eq_ignore_ascii_case("fasta") {
        o.filetype = FileType::Fasta;
    } else {
        ctx.perr(
            None,
            "bam2fq",
            format!(
                "Unrecognised type call \"{type_str}\", this should be impossible... but you managed it!"
            )
            .as_bytes(),
            false,
        );
        usage_err(ctx);
        return Err(());
    }
    let operands = g.operands().to_vec();
    if operands.is_empty() && stdin_is_tty {
        let mut sh = Sh(ctx.stdout);
        usage(&mut sh, &type_str);
        return Ok(None);
    }
    if operands.len() > 1 {
        ctx.eprint(b"Too many arguments.\n");
        usage_err(ctx);
        return Err(());
    }
    if operands.is_empty() {
        // isatty(STDIN_FILENO) on a stdin that is no terminal: ENOTTY (Linux)
        ctx.errno = Some(Errno::NoTty);
    }
    o.fn_input = operands.first().cloned().unwrap_or_else(|| "-".to_string());
    Ok(Some(o))
}

/// `set_sam_opts(fp, state, opts)`.
fn set_sam_opts(fp: &mut SamOut<'_>, o: &Opts, log: &mut Log<'_>) {
    let Some(x) = fp.fastq_mut() else { return };
    if o.has12 {
        x.set_rnum();
    }
    if o.illumina_tag {
        x.set_casava();
    }
    x.set_barcode(o.barcode_tag.as_bytes());
    if o.umi {
        x.set_umi(Some(o.umi_tag.as_bytes()), log);
    }
    match o.extra_tags.as_deref() {
        Some(t) if t.is_empty() || t.starts_with('*') => x.set_aux(None, log),
        _ => {
            let mut tag_list = String::new();
            if o.copy_tags {
                tag_list.push_str("RG,BC,QT");
            }
            if let Some(t) = &o.extra_tags {
                if !tag_list.is_empty() {
                    tag_list.push(',');
                }
                tag_list.push_str(t);
            }
            if !tag_list.is_empty() {
                x.set_aux(Some(tag_list.as_bytes()), log);
            }
        }
    }
}

/// `sam_open_z(fn, mode, state)`: the file is BGZF-compressed when its name ends in `.gz`,
/// `.bgz` or `.bgzf` (C's `strcmp`: case matters).
#[allow(clippy::case_sensitive_file_extension_comparisons)]
fn sam_open_z<'a>(
    name: &str,
    o: &Opts,
    sh: &'a mut Sh<'_, '_>,
    log: &mut Log<'_>,
) -> Result<SamOut<'a>, Option<Errno>> {
    let mut mode = String::from(if o.filetype == FileType::Fasta {
        "wF"
    } else {
        "wf"
    });
    let l = name.len();
    if (l > 3 && name.ends_with(".gz"))
        || (l > 4 && name.ends_with(".bgz"))
        || (l > 5 && name.ends_with(".bgzf"))
    {
        mode.push('z');
        mode.push(char::from(b'0' + o.compression_level as u8));
    }
    let cap = crate::util::stdout_hfile_capacity();
    match SamOut::open_fastx(name, &mode, Some(sh), cap, log) {
        Ok(mut f) => {
            f.set_threads(o.ga.pool());
            Ok(f)
        }
        Err(opaqs_hts::samout::OpenOutError::Errno(e)) => Err(e),
    }
}

/// `init_state`: the input (with its header) and the outputs, or `None` (messages printed;
/// the outputs opened so far are left as C leaves them: not closed).
#[allow(clippy::type_complexity)]
fn init_state<'a, 'i>(
    ctx: &mut Ctx<'_, '_, '_>,
    o: &Opts,
    shs: &'a mut [Sh<'_, '_>],
    stdin: opaqs_hts::hfile::StdinSource<'i>,
) -> Option<(HtsFile<'i>, SamHdr, Outs<'a>)> {
    let mut fp = match sam_open_in(&o.fn_input, &o.ga, stdin, &mut ctx.log) {
        Ok(f) => f,
        Err(e) => {
            ctx.errno = Some(e);
            ctx.perr(
                None,
                "bam2fq",
                format!("Cannot read file \"{}\"", o.fn_input).as_bytes(),
                true,
            );
            return None;
        }
    };
    // hts_close gives the CRAM "EOF marker is absent" warning, after the mainloop's lines
    fp.defer_eof_warning();
    {
        use opaqs_hts::cram::decode::{SAM_AUX, SAM_FLAG, SAM_QNAME, SAM_QUAL, SAM_RGAUX, SAM_SEQ};
        // bam_fastq.c:646-669
        let mut rf = SAM_QNAME | SAM_FLAG | SAM_SEQ | SAM_QUAL;
        // ledger D17: `-U` needs the tags too; C leaves them out and writes the names of a CRAM
        // without their UMI, exit status 0
        if o.use_oq || o.extra_tags.is_some() || o.index_file[0].is_some() || o.umi {
            rf |= SAM_AUX;
        }
        if let Some(t) = o.filter_tag {
            rf |= match &t {
                b"NM" | b"MD" => SAM_AUX | SAM_SEQ,
                b"RG" => SAM_RGAUX,
                _ => SAM_AUX,
            };
        }
        if o.illumina_tag || o.copy_tags {
            rf |= SAM_AUX;
        }
        // ledger D17: a CRAM keeps no NM or MD that equals the computed one. C turns the
        // computing off even when `-d`, `-D` or `-T` name these tags: no read is selected, no tag
        // printed, exit status 0
        let names_md = |t: &[u8]| t == b"NM" || t == b"MD";
        let wants_md = o.filter_tag.is_some_and(|t| names_md(&t))
            || o.extra_tags
                .as_ref()
                .is_some_and(|t| t.as_bytes().split(|&c| c == b',').any(names_md));
        if wants_md && fp.filter.is_none() {
            let _ = fp.set_cram_opt(
                "required_fields",
                i64::from(rf | SAM_SEQ),
                b"",
                &mut ctx.log,
            );
        } else {
            crate::cmd::cram_fields_no_md(&mut fp, Some(rf), &mut ctx.log);
        }
    }
    // ledger D17 (f): an output that is the input would be truncated before it is read
    let named: Vec<&String> = [&o.fnse]
        .into_iter()
        .chain(o.fnr.iter())
        .chain(o.index_file.iter())
        .flatten()
        .collect();
    for n in &named {
        if let Some(i) = crate::util::output_is_an_input(n.as_str(), [o.fn_input.as_str()]) {
            ctx.perr(
                None,
                "bam2fq",
                &crate::util::output_is_an_input_message(n, i),
                false,
            );
            let _ = fp.close();
            return None;
        }
    }
    let mut it = shs.iter_mut();
    let mut outs = Outs {
        v: Vec::new(),
        names: Vec::new(),
        fpse: None,
        fpr: [0; 3],
        fpi: [None, None],
        hstdout: None,
        autoflush: None,
    };
    let mut open = |ctx: &mut Ctx<'_, '_, '_>, outs: &mut Outs<'a>, name: &str| -> Option<usize> {
        let sh = it.next()?;
        match sam_open_z(name, o, sh, &mut ctx.log) {
            Ok(mut f) => {
                set_sam_opts(&mut f, o, &mut ctx.log);
                outs.v.push(Some(f));
                outs.names.push(name.to_string());
                Some(outs.v.len() - 1)
            }
            Err(e) => {
                if e.is_some() {
                    ctx.errno = e;
                }
                None
            }
        }
    };
    if let Some(n) = &o.fnse {
        let Some(i) = open(ctx, &mut outs, n) else {
            ctx.perr(
                Some(&mut outs),
                "bam2fq",
                format!("Cannot open singleton file \"{n}\"").as_bytes(),
                true,
            );
            return None;
        };
        outs.fpse = Some(i);
    }
    // hts_set_fai_filename(fp, reference) (bam_fastq.c:679)
    if let Some(r) = &o.ga.reference
        && crate::cmd::set_fai_filename(&mut fp, r, &mut ctx.log).is_err()
    {
        ctx.errno = fp.errno();
        ctx.perr(
            Some(&mut outs),
            "bam2fq",
            format!("cannot load reference \"{r}\"").as_bytes(),
            true,
        );
        return None;
    }
    for i in 0..3 {
        if let Some(n) = &o.fnr[i] {
            let prev = (0..i).find(|&j| o.fnr[j].as_deref() == Some(n.as_str()));
            outs.fpr[i] = if let Some(j) = prev {
                outs.fpr[j]
            } else {
                let Some(k) = open(ctx, &mut outs, n) else {
                    ctx.perr(
                        Some(&mut outs),
                        "bam2fq",
                        format!("Cannot open r{i} file \"{n}\"").as_bytes(),
                        true,
                    );
                    return None;
                };
                k
            };
        } else {
            if outs.hstdout.is_none() {
                let Some(k) = open(ctx, &mut outs, "-") else {
                    ctx.perr(Some(&mut outs), "bam2fq", b"Cannot open STDOUT", true);
                    return None;
                };
                outs.hstdout = Some(k);
                outs.autoflush = Some(k);
            }
            outs.fpr[i] = outs.hstdout.unwrap_or(0);
        }
    }
    for i in 0..2 {
        let Some(n) = &o.index_file[i] else { continue };
        if let Some(j) = (0..3).find(|&j| o.fnr[j].as_deref() == Some(n.as_str())) {
            outs.fpi[i] = Some(outs.fpr[j]);
        } else if let Some(j) = (0..i).find(|&j| o.index_file[j].as_deref() == Some(n.as_str())) {
            outs.fpi[i] = outs.fpi[j];
        } else {
            let Some(k) = open(ctx, &mut outs, n) else {
                ctx.perr(
                    Some(&mut outs),
                    "bam2fq",
                    format!("Cannot open i{} file \"{n}\"", i + 1).as_bytes(),
                    true,
                );
                return None;
            };
            outs.fpi[i] = Some(k);
        }
    }
    // ledger D17 (q): two handles on one regular file overwrite each other's records
    let ids: Vec<Option<(u64, u64)>> = outs
        .names
        .iter()
        .map(|n| crate::util::regular_identity(n))
        .collect();
    for a in 0..ids.len() {
        for b in a + 1..ids.len() {
            if ids[a].is_some() && ids[a] == ids[b] {
                let m = crate::util::same_outputs_message(&outs.names[a], &outs.names[b]);
                ctx.perr(Some(&mut outs), "bam2fq", &m, false);
                return None;
            }
        }
    }
    let Ok(mut h) = fp.hdr_read(&mut ctx.log) else {
        if let Some(e) = fp.errno_event.take() {
            ctx.errno = Some(e);
        }
        ctx.eprint(format!("Failed to read header for \"{}\"\n", o.fn_input).as_bytes());
        return None;
    };
    // bam2fq never clears errno: what the header reader left (ESPIPE of the EOF check on a
    // pipe) is what a later message prints
    if let Some(e) = fp.errno() {
        ctx.errno = Some(e);
    }
    if h.find_tag_id(b"HD", b"", b"", b"SO", &mut ctx.log)
        .is_some_and(|v| v == b"coordinate")
    {
        let sub = if o.filetype == FileType::Fasta {
            "fasta"
        } else {
            "fastq"
        };
        ctx.perr(
            Some(&mut outs),
            sub,
            b"Coordinate sorted file.  Read pairs may be out of order",
            false,
        );
    }
    Some((fp, h, outs))
}

/// `filter_it_out(b, state, opts)`.
fn filter_it_out(ctx: &mut Ctx<'_, '_, '_>, b: &Bam1, o: &Opts) -> bool {
    if let Some(ft) = o.filter_tag {
        let Some(s) = ctx.aux_get(b, ft) else {
            return true;
        };
        if let Some(vals) = &o.filter_tag_vals {
            let d = &b.data;
            let val: Vec<u8> = match d[s] {
                b'i' | b'I' | b's' | b'S' | b'c' | b'C' => bam_aux2i(d, s).to_string().into_bytes(),
                b'f' => {
                    // snprintf(t, 32, "%f", (float)bam_aux2f(s)): cut to 31 bytes
                    let mut t = Vec::new();
                    opaqs_hts::kstring::put_f(f64::from(bam_aux2f(d, s) as f32), 6, &mut t);
                    t.truncate(31);
                    t
                }
                b'A' => {
                    let c = d.get(s + 1).copied().unwrap_or(0);
                    if c == 0 { Vec::new() } else { vec![c] }
                }
                b'Z' | b'H' => {
                    let v = &d[s + 1..];
                    v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())].to_vec()
                }
                _ => return true,
            };
            if !vals.contains(&val) {
                return true;
            }
        }
    }
    let f = i32::from(b.core.flag);
    (f & o.flag_on) != o.flag_on
        || (f & o.flag_off) != 0
        || ((f & o.flag_anyon) == 0 && o.flag_anyon != 0)
        || ((f & o.flag_alloff) != 0 && (f & o.flag_alloff) == o.flag_alloff)
}

/// What the main loop stops on.
enum Stop {
    /// A failure (messages printed): `goto err`.
    Err,
}

/// The query bases a CIGAR covers.
fn cigar_qlen(b: &Bam1) -> u64 {
    (0..b.core.n_cigar as usize)
        .map(|i| b.cigar_op(i))
        .filter(|&c| cigar_type(c & 0xf) & 1 != 0)
        .map(|c| u64::from(c >> 4))
        .sum()
}

fn refuse(ctx: &mut Ctx<'_, '_, '_>, outs: &mut Outs<'_>, prg: &str, b: &Bam1, why: &str) {
    let mut m = b"read \"".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(b"\": ");
    m.extend_from_slice(why.as_bytes());
    m.extend_from_slice(b"; refused");
    ctx.perr(Some(outs), prg, &m, false);
    ctx.errno = Some(Errno::Inval);
}

/// `removesoftclips(prg, b, clipbuf, scliptag)`: the soft-clipped bases and qualities are
/// taken out, equal neighbouring CIGAR operations merged, and with `clip_tag` the removed
/// data kept as `CIGAR:BASES:QUALS` in that tag (original orientation).
fn remove_soft_clips(ctx: &mut Ctx<'_, '_, '_>, b: &mut Bam1, clip_tag: Option<[u8; 2]>) {
    let n_cigar = b.core.n_cigar as usize;
    if n_cigar == 0 {
        return;
    }
    let cig = b.cigar();
    let tmp = cig.iter().filter(|&&c| c & 0xf == BAM_CSOFT_CLIP).count();
    if tmp == 0 {
        return;
    }
    let rev = b.core.flag & BAM_FREVERSE != 0;
    let mut clipbuf: Vec<u8> = Vec::new();
    if let Some(tag) = clip_tag {
        if let Some(p) = ctx.aux_get(b, tag) {
            // bam_aux_del: removing the last tag leaves ENOENT
            match b.aux_remove(p, &mut ctx.log) {
                Ok(Some(_)) => {}
                Ok(None) => ctx.errno = Some(Errno::NoEnt),
                Err(()) => ctx.errno = Some(Errno::Inval),
            }
        }
        let order: Vec<usize> = if rev {
            (0..n_cigar).rev().collect()
        } else {
            (0..n_cigar).collect()
        };
        for j in order {
            let c = cig[j];
            clipbuf.extend_from_slice(
                format!(
                    "{}{}",
                    (c >> 4) as i32,
                    char::from(BAM_CIGAR_STR[(c & 0xf) as usize])
                )
                .as_bytes(),
            );
        }
        clipbuf.push(b':');
    }
    let ncgr = n_cigar - tmp;
    let (so, qo, ao) = (b.seq_offset(), b.qual_offset(), b.aux_offset());
    let seqi = |d: &[u8], i: usize| usize::from((d[so + (i >> 1)] >> ((!i & 1) << 2)) & 0xf);
    let mut bases: Vec<u8> = Vec::new();
    let mut quals: Vec<u8> = Vec::new();
    let mut cbases: Vec<u8> = Vec::new();
    let mut cquals: Vec<u8> = Vec::new();
    let mut slen = 0usize;
    for &c in &cig {
        let op = c & 0xf;
        if cigar_type(op) & 1 == 0 {
            continue;
        }
        let oplen = (c >> 4) as usize;
        for j in 0..oplen {
            let base = seqi(&b.data, slen + j);
            let q = b.data[qo + slen + j];
            if op == BAM_CSOFT_CLIP {
                cbases.push(if rev {
                    NT16_FLIP[base]
                } else {
                    SEQ_NT16_STR[base]
                });
                cquals.push(q.wrapping_add(33));
            } else {
                bases.push(base as u8);
                quals.push(q);
            }
        }
        slen += oplen;
    }
    // the new CIGAR: soft clips out, equal neighbours merged (32-bit lengths, as in C)
    let mut ncig: Vec<u32> = Vec::new();
    let mut prevop = 0xffu32;
    let mut oplen = 0u32;
    for &c in &cig {
        let op = c & 0xf;
        if op == BAM_CSOFT_CLIP {
            continue;
        }
        if op != prevop && prevop != 0xff {
            oplen = c >> 4;
            ncig.push((oplen << 4) | op);
        } else {
            oplen = oplen.wrapping_add(c >> 4);
            let v = oplen.wrapping_shl(4) | op;
            match ncig.last_mut() {
                Some(l) => *l = v,
                None => ncig.push(v),
            }
        }
        prevop = op;
    }
    if ncgr == 0 {
        ncig.clear();
    }
    let dlen = bases.len();
    let lq = usize::from(b.core.l_qname);
    let mut nd: Vec<u8> = Vec::with_capacity(b.data.len());
    nd.extend_from_slice(&b.data[..lq]);
    for c in &ncig {
        nd.extend_from_slice(&c.to_le_bytes());
    }
    // the bases packed two to a byte; an odd last base keeps C's stale low nibble, which
    // nothing prints
    let mut k = 0;
    while k < dlen {
        let hi = bases[k];
        let lo = if k + 1 < dlen {
            bases[k + 1]
        } else {
            b.data[so + (k >> 1)] & 0xf
        };
        nd.push((hi << 4) | lo);
        k += 2;
    }
    nd.extend_from_slice(&quals);
    nd.extend_from_slice(&b.data[ao..]);
    b.data = nd;
    b.core.n_cigar = ncig.len() as u32;
    b.core.l_qseq = dlen as i32;
    if let Some(tag) = clip_tag {
        if rev {
            cbases.reverse();
            cquals.reverse();
        }
        clipbuf.extend_from_slice(&cbases);
        clipbuf.push(b':');
        clipbuf.extend_from_slice(&cquals);
        clipbuf.push(0);
        let _ = b.aux_append(&tag, b'Z', &clipbuf);
    }
}

/// `score` of a copy (`bam_get_qual(b)[0] != 0xff ? 2 : 1`); `Unknown` where that byte is
/// outside the record (no SEQ, no aux data).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Score {
    Zero,
    One,
    Two,
    Unknown,
}

/// `score[rp] < b_score`; `None` where the answer depends on a byte outside the record.
fn less(s: Score, b: Score) -> Option<bool> {
    use Score::{One, Two, Unknown, Zero};
    match (s, b) {
        (Zero, _) | (One, Two) => Some(true),
        (Two, _) | (One | Unknown, One | Zero) => Some(false),
        (One | Unknown, Unknown) | (Unknown, Two) => None,
    }
}

/// `which_readpart(b)`.
fn which_readpart(b: &Bam1) -> usize {
    let f = b.core.flag;
    if f & BAM_FREAD1 != 0 && f & BAM_FREAD2 == 0 {
        1
    } else if f & BAM_FREAD2 != 0 && f & BAM_FREAD1 == 0 {
        2
    } else {
        0
    }
}

/// The run's state: options, header, outputs and statistics.
struct Run<'a> {
    o: Opts,
    h: SamHdr,
    outs: Outs<'a>,
    prg: &'static str,
}

impl Run<'_> {
    /// `sam_write1(fpr, h, b)` on output slot `i`.
    fn write(&mut self, ctx: &mut Ctx<'_, '_, '_>, i: usize, b: &Bam1) -> Result<(), Stop> {
        let Some(f) = self.outs.v[i].as_mut() else {
            return Err(Stop::Err);
        };
        match f.write1_fastx(b, &mut ctx.errno, &mut ctx.log) {
            Ok(()) => Ok(()),
            Err(FastxWriteError::Refused) => {
                ctx.errno = Some(Errno::Inval);
                Err(Stop::Err)
            }
            Err(_) => Err(Stop::Err),
        }
    }

    /// `bam_aux_update_str(b, tag, strlen(v), v)` with `v` ending in its NUL.
    fn aux_update_str(ctx: &mut Ctx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], v: &[u8]) -> bool {
        match b.aux_get(&tag, &mut ctx.log) {
            Err(()) => {
                ctx.errno = Some(Errno::Inval);
                false
            }
            // the tag is new: errno as it was before the lookup
            Ok(None) => {
                b.data.extend_from_slice(&tag);
                b.data.push(b'Z');
                b.data.extend_from_slice(v);
                true
            }
            Ok(Some(at)) => {
                if b.data[at] != b'Z' {
                    ctx.log.error(
                        "bam_aux_update_str",
                        format!(
                            "Called bam_aux_update_str for type '{}' instead of 'Z'",
                            char::from(b.data[at])
                        ),
                    );
                    ctx.errno = Some(Errno::Inval);
                    return false;
                }
                let vs = at + 1;
                let end = b.data[vs..]
                    .iter()
                    .position(|&c| c == 0)
                    .map_or(b.data.len(), |e| vs + e + 1);
                b.data.splice(vs..end, v.iter().copied());
                true
            }
        }
    }

    /// `write_index_rec(fp, b, state, opts, seq, seq_len, qual, qual_len)`.
    fn write_index_rec(
        &mut self,
        ctx: &mut Ctx<'_, '_, '_>,
        fp: Option<usize>,
        b: &Bam1,
        seq: &[u8],
        qual: Option<&[u8]>,
    ) -> Result<(), Stop> {
        let Some(fp) = fp else { return Ok(()) };
        if seq.is_empty() {
            return Ok(());
        }
        let lq = usize::from(b.core.l_qname).min(b.data.len());
        let aln = SetAln {
            flag: (b.core.flag | BAM_FUNMAP) & !BAM_FREVERSE,
            tid: -1,
            pos: -1,
            mapq: 0,
            cigar: &[],
            mtid: -1,
            mpos: -1,
            isize: 0,
        };
        let mut b2 = Bam1::default();
        let aux = &b.data[b.aux_offset()..];
        if bam_set1(
            &mut b2,
            &b.data[..lq],
            &aln,
            seq,
            qual,
            aux.len(),
            &mut ctx.log,
        )
        .is_err()
        {
            ctx.errno = Some(Errno::Inval);
            return Err(Stop::Err);
        }
        let qo = b2.qual_offset();
        for q in &mut b2.data[qo..qo + seq.len()] {
            *q = if qual.is_some() {
                q.wrapping_sub(b'!')
            } else {
                self.o.def_qual as u8
            };
        }
        b2.data.extend_from_slice(aux);
        self.write(ctx, fp, &b2)
    }

    /// `output_index(b1, b2, state, opts)`.
    fn output_index(
        &mut self,
        ctx: &mut Ctx<'_, '_, '_>,
        b1: Option<&Bam1>,
        b2: Option<&Bam1>,
    ) -> Result<(), Stop> {
        let Some(b) = b1.or(b2) else { return Ok(()) };
        let ifmt: Vec<u8> = self
            .o
            .index_format
            .as_deref()
            .unwrap_or("i*i*")
            .as_bytes()
            .to_vec();
        let bct = tag2(&self.o.barcode_tag);
        let qtt = tag2(&self.o.quality_tag);
        let mut bc: Option<(&Bam1, usize)> = None;
        if let Some(x) = b1 {
            bc = ctx.aux_get(x, bct).map(|o| (x, o));
        }
        if let Some(x) = b2
            && bc.is_none()
        {
            bc = ctx.aux_get(x, bct).map(|o| (x, o));
        }
        let Some((bb, bo)) = bc else { return Ok(()) };
        if bb.data[bo] != b'Z' {
            return Ok(());
        }
        let cstr = |d: &[u8], s: usize| -> Vec<u8> {
            let v = &d[s..];
            v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())].to_vec()
        };
        let bcv = cstr(&bb.data, bo + 1);
        let mut qt: Option<(&Bam1, usize)> = None;
        if let Some(x) = b1 {
            qt = ctx.aux_get(x, qtt).map(|o| (x, o));
        }
        if let Some(x) = b2
            && qt.is_none()
        {
            qt = ctx.aux_get(x, qtt).map(|o| (x, o));
        }
        let qtv: Option<Vec<u8>> = match qt {
            Some((qb, qo)) if qb.data[qo] == b'Z' => {
                let v = cstr(&qb.data, qo + 1);
                (v.len() == bcv.len()).then_some(v)
            }
            _ => None,
        };
        // the barcode and the quality string, each as a C string (its NUL at the end)
        let at = |v: &[u8], i: usize| v.get(i).copied().unwrap_or(0);
        let mut p = 0usize; // into ifmt
        let mut c = 0usize; // into the barcode (and the qualities)
        let mut inum = 0;
        while inum < 2 {
            if p > ifmt.len() {
                refuse(
                    ctx,
                    &mut self.outs,
                    self.prg,
                    b,
                    "the --index-format ends in a code without a length, and samtools 1.25 \
                     reads the next code from behind the end of the option",
                );
                return Err(Stop::Err);
            }
            let fc = at(&ifmt, p);
            p += 1;
            if fc == 0 {
                break; // ran out of index-format
            }
            let mut len: i64 = 0;
            let mut rem: i64 = 0;
            if at(&ifmt, p).is_ascii_digit() {
                let (v, used) = opaqs_hts::record::strtol(&ifmt[p..], 10);
                let v = if cfg!(feature = "model-win32-long") {
                    v.clamp(i64::from(i32::MIN), i64::from(i32::MAX))
                } else {
                    v
                };
                len = v;
                rem = v;
                p += used;
            } else {
                p += 1;
            }
            let mut e = c;
            if len != 0 {
                while at(&bcv, e) != 0 && rem != 0 {
                    rem -= 1;
                    e += 1;
                }
            } else {
                while at(&bcv, e).is_ascii_alphabetic() {
                    e += 1;
                }
            }
            // ledger D17 (p): C steps one byte further (the separator) also over the end
            // of the barcode, and the next part reads what follows it in the record
            let step = usize::from(len == 0 && at(&bcv, e) != 0);
            match fc {
                b'n' => {}
                b'i' => {
                    let seq = bcv[c..e].to_vec();
                    let qual = qtv.as_ref().map(|q| q[c..e].to_vec());
                    let fp = self.outs.fpi[inum];
                    self.write_index_rec(ctx, fp, b, &seq, qual.as_deref())?;
                    inum += 1;
                }
                _ => {
                    ctx.eprint(b"Unknown index-format code\n");
                    return Err(Stop::Err);
                }
            }
            c = e + step;
        }
        Ok(())
    }

    /// `flush_rec(state, opts, b, score, best, &n_singletons)`.
    fn flush_rec(
        &mut self,
        ctx: &mut Ctx<'_, '_, '_>,
        best: &mut [Bam1; 3],
        score: [Score; 3],
        n_singletons: &mut i64,
    ) -> Result<(), Stop> {
        let s1 = score[1] != Score::Zero;
        let s2 = score[2] != Score::Zero;
        if s1 && s2 {
            if self.o.illumina_tag {
                // the barcode and its qualities of READ1 copied to READ2
                for tag in [tag2(&self.o.barcode_tag), tag2(&self.o.quality_tag)] {
                    let Some(t) = ctx.aux_get(&best[1], tag) else {
                        continue;
                    };
                    let d = &best[1].data;
                    let Some(n) = d[t + 1..].iter().position(|&c| c == 0) else {
                        let b1 = best[1].clone();
                        refuse(
                            ctx,
                            &mut self.outs,
                            self.prg,
                            &b1,
                            "its barcode or quality tag is not a string and no NUL byte follows \
                             it inside the record (samtools 1.25 copies it to the mate with \
                             strlen past the record)",
                        );
                        return Err(Stop::Err);
                    };
                    let v = d[t + 1..=t + 1 + n].to_vec();
                    if !Self::aux_update_str(ctx, &mut best[2], tag, &v) {
                        return Err(Stop::Err);
                    }
                }
            }
            let (f1, f2) = (self.outs.fpr[1], self.outs.fpr[2]);
            self.write(ctx, f1, &best[1])?;
            self.write(ctx, f2, &best[2])?;
            let (b1, b2) = (best[1].clone(), best[2].clone());
            self.output_index(ctx, Some(&b1), Some(&b2))?;
        } else if s1 || s2 {
            let k = if s1 { 1 } else { 2 };
            if let Some(se) = self.outs.fpse {
                self.write(ctx, se, &best[k])?;
                *n_singletons += 1;
            } else {
                let f = self.outs.fpr[k];
                self.write(ctx, f, &best[k])?;
            }
            let bk = best[k].clone();
            if s1 {
                self.output_index(ctx, Some(&bk), None)?;
            } else {
                self.output_index(ctx, None, Some(&bk))?;
            }
        }
        if score[0] != Score::Zero {
            let f = self.outs.fpr[0];
            self.write(ctx, f, &best[0])?;
            let b0 = best[0].clone();
            self.output_index(ctx, Some(&b0), None)?;
        }
        Ok(())
    }

    /// `bam2fq_mainloop(state, opts)`.
    fn mainloop(&mut self, ctx: &mut Ctx<'_, '_, '_>, fp: &mut HtsFile<'_>) -> bool {
        let mut n_reads: i64 = 0;
        let mut n_singletons: i64 = 0;
        let mut score = [Score::Zero; 3];
        let mut best: [Bam1; 3] = Default::default();
        let mut b = Bam1::default();
        // ledger D17 (o): the name of the current group, as its own copy
        let mut current: Option<Vec<u8>> = None;
        let clip_tag = if self.o.sc2aux {
            Some(self.o.scauxtag.unwrap_or(*b"s0"))
        } else {
            None
        };
        let valid = 'run: loop {
            // C's errno as the loop left it (a tag lookup's ENOENT) is what a short
            // reference read in the CRAM decoder reports
            fp.set_errno(ctx.errno);
            let res = fp.read1(&mut self.h, &mut b, &mut ctx.log);
            if let Some(e) = fp.errno_event.take() {
                ctx.errno = Some(e);
            }
            if res < -1 {
                ctx.perr(
                    Some(&mut self.outs),
                    "bam2fq",
                    b"Failed to read bam record",
                    false,
                );
                break 'run false;
            }
            let at_eof = res < 0;
            if !at_eof {
                if filter_it_out(ctx, &b, &self.o) {
                    continue;
                }
                // -O: the qualities from OQ
                if self.o.use_oq
                    && let Some(oq) = ctx.aux_get(&b, *b"OQ")
                    && b.data[oq] == b'Z'
                {
                    let v: Vec<u8> = {
                        let s = &b.data[oq + 1..];
                        s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())].to_vec()
                    };
                    let qo = b.qual_offset();
                    let n = v.len().min(usize::try_from(b.core.l_qseq).unwrap_or(0));
                    for (q, &c) in b.data[qo..qo + n].iter_mut().zip(&v) {
                        *q = c.wrapping_sub(b'!');
                    }
                }
                if self.o.no_sc {
                    let has_s =
                        (0..b.core.n_cigar as usize).any(|i| b.cigar_op(i) & 0xf == BAM_CSOFT_CLIP);
                    if has_s && cigar_qlen(&b) > u64::try_from(b.core.l_qseq).unwrap_or(0) {
                        let bc = b.clone();
                        refuse(
                            ctx,
                            &mut self.outs,
                            self.prg,
                            &bc,
                            "its CIGAR covers more bases than SEQ holds (samtools 1.25 reads and \
                             writes outside the record when it removes the soft clips)",
                        );
                        break 'run false;
                    }
                    remove_soft_clips(ctx, &mut b, clip_tag);
                    if b.core.l_qseq == 0 {
                        continue; // discard empty seqs
                    }
                }
                n_reads += 1;
            }
            if at_eof || current.as_deref() != Some(b.qname()) {
                if current.is_some()
                    && self
                        .flush_rec(ctx, &mut best, score, &mut n_singletons)
                        .is_err()
                {
                    break 'run false;
                }
                if at_eof {
                    break 'run true;
                }
                current = Some(b.qname().to_vec());
                score = [Score::Zero; 3];
            }
            // Prefer a copy of the read that has base qualities
            let b_score = match b.data.get(b.qual_offset()) {
                Some(&0xff) => Score::One,
                Some(_) => Score::Two,
                None => Score::Unknown,
            };
            let rp = which_readpart(&b);
            match less(score[rp], b_score) {
                Some(true) => {
                    score[rp] = b_score;
                    std::mem::swap(&mut best[rp], &mut b);
                }
                Some(false) => {}
                None => {
                    let bc = b.clone();
                    refuse(
                        ctx,
                        &mut self.outs,
                        self.prg,
                        &bc,
                        "a copy without SEQ and without aux data competes with another copy of \
                         the read (samtools 1.25 takes its quality byte from outside the record)",
                    );
                    break 'run false;
                }
            }
        };
        if !valid {
            ctx.perr(
                Some(&mut self.outs),
                "bam2fq",
                b"Error writing to FASTx files.",
                true,
            );
        }
        ctx.eprint(
            format!(
                "[M::bam2fq_mainloop] discarded {n_singletons} singletons\n\
                 [M::bam2fq_mainloop] processed {n_reads} reads\n"
            )
            .as_bytes(),
        );
        valid
    }

    /// `destroy_state(opts, state, &status)`: false when an output failed to close.
    fn destroy(mut self, ctx: &mut Ctx<'_, '_, '_>, fp: HtsFile<'_>) -> bool {
        let mut valid = true;
        // check_sam_close: the message only; its status is overwritten by main_bam2fq
        let r = fp.close_log(&mut ctx.log);
        if r < 0 {
            let m = format!("error closing {}: {r}", self.o.fn_input);
            ctx.perr(Some(&mut self.outs), "bam2fq", m.as_bytes(), false);
        }
        let (fpse, fpr, fpi, hstdout) = (
            self.outs.fpse,
            self.outs.fpr,
            self.outs.fpi,
            self.outs.hstdout,
        );
        if let Some(i) = fpse {
            let m = format!(
                "Error closing singleton file \"{}\"",
                self.o.fnse.as_deref().unwrap_or("")
            );
            valid &= self.close_slot(ctx, i, &m);
        }
        for i in 0..3 {
            if Some(fpr[i]) != hstdout && !(0..i).any(|j| fpr[j] == fpr[i]) {
                let m = format!(
                    "Error closing r{i} file \"{}\"",
                    self.o.fnr[i].as_deref().unwrap_or("")
                );
                valid &= self.close_slot(ctx, fpr[i], &m);
            }
        }
        if let Some(i) = hstdout {
            self.outs.autoflush = None; // release_autoflush
            valid &= self.close_slot(ctx, i, "Error closing STDOUT");
        }
        for i in 0..2 {
            let Some(k) = fpi[i] else { continue };
            if fpr.contains(&k) || (0..i).any(|j| fpi[j] == Some(k)) {
                continue;
            }
            let m = format!(
                "Error closing i{} file \"{}\"",
                i + 1,
                self.o.index_file[i].as_deref().unwrap_or("")
            );
            valid &= self.close_slot(ctx, k, &m);
        }
        valid
    }

    /// `sam_close(fp)` of output slot `i`, with C's message when it fails.
    fn close_slot(&mut self, ctx: &mut Ctx<'_, '_, '_>, i: usize, msg: &str) -> bool {
        let Some(f) = self.outs.v[i].take() else {
            return true;
        };
        if let Err(e) = f.close_errno(&mut ctx.log) {
            ctx.errno = Some(e);
            ctx.perr(Some(&mut self.outs), "bam2fq", msg.as_bytes(), true);
            return false;
        }
        true
    }
}

/// `main_bam2fq`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let (tty, posixly) = (io.stdin_is_tty, io.posixly_correct);
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut ctx = Ctx {
        stdout: &stdout_cell,
        log: Log::new(&mut *io.stderr),
        errno: None,
    };
    let o = match parse_opts(args, tty, posixly, &mut ctx) {
        Ok(Some(o)) => o,
        Ok(None) => return 0,
        Err(()) => return 1,
    };
    let prg = if o.filetype == FileType::Fasta {
        "fasta"
    } else {
        "fastq"
    };
    let mut shs: Vec<Sh<'_, '_>> = (0..7).map(|_| Sh(&stdout_cell)).collect();
    let Some((mut fp, h, outs)) = init_state(&mut ctx, &o, &mut shs, io.stdin.reborrow()) else {
        return 1;
    };
    let mut run = Run { o, h, outs, prg };
    if !run.mainloop(&mut ctx, &mut fp) {
        // goto err: neither the input nor the outputs are closed (buffered output is lost,
        // as in C)
        return 1;
    }
    if !run.destroy(&mut ctx, fp) {
        return 1;
    }
    0
}

#[cfg(test)]
mod tests {
    use super::{Score, kfgetlines, less};

    #[test]
    fn tag_file_lines_as_kgetline_reads_them() {
        assert_eq!(
            kfgetlines(b"a\nb\r\n\nc"),
            vec![b"a".to_vec(), b"b".to_vec(), vec![], b"c".to_vec()]
        );
        // a NUL ends the chunk's text; the next chunk continues the line
        assert_eq!(kfgetlines(b"ab\0cd\nef\n"), vec![b"abef".to_vec()]);
        assert_eq!(kfgetlines(b""), Vec::<Vec<u8>>::new());
    }

    #[test]
    fn the_copy_choice_refuses_only_where_the_outside_byte_decides() {
        use Score::{One, Two, Unknown, Zero};
        assert_eq!(less(Zero, Unknown), Some(true));
        assert_eq!(less(Two, Unknown), Some(false));
        assert_eq!(less(Unknown, One), Some(false));
        assert_eq!(less(One, Unknown), None);
        assert_eq!(less(Unknown, Two), None);
        assert_eq!(less(One, Two), Some(true));
    }
}
