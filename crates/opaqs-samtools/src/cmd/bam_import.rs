//! `samtools import` (bam_import.c, the whole file): FASTQ / FASTA files read as unaligned
//! records (htslib's `fastq_parse1`, see `opaqs_hts::fastq`), interleaved from up to six
//! inputs (`--i1 --i2 -0 -1 -2 -s`, read in that order for every record), index reads
//! gathered into the barcode and quality tags, an `@HD` / `@CO` "Reverse with" / `@PG` /
//! `@RG` header, the `RG` and `--order` tags.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored.
//! * C reads its inputs without their header (`sam_read1(fp, NULL, b)`); a SAM or BAM input
//!   is read so too (`HtsFile::read1_no_header`).
//! * Copied from C: the message of a write error on the last input, taken for that input's end
//!   (`sam_write1` returns -1); the `@CO` line cut at 2099 bytes (`char CO[2100]`).
//! * Ledger D17: exit status 1, C has 0 there: an output that cannot be opened, a header line
//!   or a `-r` line that htslib refuses, one without an `ID` field (bam_import.c:252-256,
//!   277-315: `ret` is still 0); three or more inputs of different length, when a short one is
//!   counted twice and hides a long one; a record that cannot be written and is not the last
//!   of its round.
//! * Ledger D17 (f): an output that is one of the inputs is refused before it is opened (C
//!   truncates the input while it reads it).
//! * Ledger D4: an empty `--barcode-tag` / `--quality-tag` at the first index read it names,
//!   and an empty `--order` at the first record, are refused (C copies two bytes of a tag
//!   name from the one byte of `""`, reading past the option's string).
//! * Ledger D5: `--order TAG:N` takes `N` by glibc's `atoi` (64-bit `long` cut to `int`;
//!   the model build saturates a 32-bit `long` first), and `%0*` pads as glibc does.
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::{Format, HtsFile};
use opaqs_hts::log::Errno;
use opaqs_hts::record::{BAM_FMUNMAP, BAM_FPAIRED, BAM_FREAD1, BAM_FREAD2, Bam1, SEQ_NT16_STR};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

/// `enum fileno`: index reads first, so that a record is complete when it is written.
const FQ_I1: usize = 0;
const FQ_I2: usize = 1;
const FQ_R0: usize = 2;
const FQ_R1: usize = 3;
const FQ_R2: usize = 4;
const FQ_SINGLE: usize = 5;
const FQ_END: usize = 6;
/// `SAM_FORMAT_VERSION`.
const SAM_FORMAT_VERSION: &[u8] = b"1.6";
/// `char CO[2100]` of the `@CO` line (snprintf keeps 2099 bytes).
const CO_MAX: usize = 2099;

/// `opts_t`.
#[allow(clippy::struct_excessive_bools)] // the C struct's flags
struct Opts {
    ga: GlobalArgs,
    no_pg: bool,
    fns: [Option<String>; FQ_END],
    fn_out: String,
    idx_both: bool,
    casava: bool,
    barcode_seq: String,
    barcode_qual: String,
    umi: bool,
    umi_tag: String,
    aux: Option<String>,
    rg: Option<String>,
    rg_line: Option<Vec<u8>>,
    order: Option<String>,
    order_str: i32,
    compress_level: i32,
    name2: bool,
    allow_empty: bool,
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools import [options] [file.fastq ...]\n\
\n\
Options:\n\
\x20 -s FILE      Read paired-ended data from single FILE\n\
\x20 -0 FILE      Read single-ended data from FILE\n\
\x20 -1 FILE      Read-1 from FILE\n\
\x20 -2 FILE      Read-2 from FILE\n\
\x20 --i1 FILE    Index-1 from FILE\n\
\x20 --i2 FILE    Index-2 from FILE\n\
\x20 -i           Parse CASAVA identifier\n\
\x20 -U, --UMI    Parse UMI from read name\n\
\x20 --UMI-tag TAG\n\
\x20              Tag to use for UMI sequences [RX]\n\
\x20 --barcode-tag TAG\n\
\x20              Tag to use with barcode sequences [BC]\n\
\x20 --quality-tag TAG\n\
\x20              Tag to use with barcode qualities [QT]\n\
\x20 -N, --name2  Use 2nd field as read name (SRA format)\n\
\x20 -r STRING    Build up a complete @RG line\n\
\x20 -R STRING    Add a simple RG line of \"@RG\\tID:STRING\"\n\
\x20 -T TAGLIST   Parse tags in SAM format; list of '*' for all\n\
\x20 -o FILE      Output to FILE instead of stdout\n\
\x20 -u           Uncompressed output\n\
\x20 --order TAG  Store Nth record count in TAG\n\
\x20 -E, --allow-empty\n\
\x20              Permit the input file to be empty\n\
\n\
\x20     --no-PG  Do not add a PG line\n",
    );
    sam_global_opt_help(fp, "-.O.-@--");
    let _ = fp.write_all(
        b"\nA single fastq file will be interpreted as -s, -0 or -1 depending on\n\
file contents, and a pair of fastq files as \"-1 FILE1 -2 FILE2\".\n",
    );
}

/// glibc `atoi`: `strtol` cut to `int` (the model build: a 32-bit `long` saturates first).
fn c_atoi(s: &[u8]) -> i32 {
    let (v, _, _) = opaqs_hts::record::strtol_errno(s, 10);
    if cfg!(feature = "model-win32-long") {
        v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
    } else {
        v as i32
    }
}

/// `snprintf(buf, 25, "%0*" PRIu64, width, v)`: glibc's padding (a negative width pads on
/// the right with spaces; `INT_MIN`, whose negation overflows, pads nothing), cut to 24
/// bytes.
fn order_text(width: i32, v: u64) -> Vec<u8> {
    let digits = v.to_string().into_bytes();
    let mut out: Vec<u8> = Vec::with_capacity(24);
    if width == i32::MIN {
        out.extend_from_slice(&digits);
    } else if width < 0 {
        let w = width.unsigned_abs() as usize;
        out.extend_from_slice(&digits);
        while out.len() < w.min(24) {
            out.push(b' ');
        }
    } else {
        let pad = (width as usize).saturating_sub(digits.len());
        out.resize(pad.min(24), b'0');
        out.extend_from_slice(&digits);
    }
    out.truncate(24);
    out
}

/// The two bytes C copies as a tag name from `name` (`const char tag[2]`): a one-byte name
/// gives its NUL as the second byte; `None` for an empty name (the second byte lies past
/// the string, ledger D4).
fn tag_of(name: &str) -> Option<[u8; 2]> {
    let b = name.as_bytes();
    match b.len() {
        0 => None,
        1 => Some([b[0], 0]),
        _ => Some([b[0], b[1]]),
    }
}

/// `append_index(s, q, b)`: the index read's bases and qualities joined to the strings
/// gathered so far (`-` and ` ` between reads), each kept with its NUL.
fn append_index(s: &mut Vec<u8>, q: &mut Vec<u8>, b: &Bam1) {
    if s.pop().is_some() {
        s.push(b'-');
    }
    if q.pop().is_some() {
        q.push(b' ');
    }
    let n = usize::try_from(b.core.l_qseq).unwrap_or(0);
    let (so, qo) = (b.seq_offset(), b.qual_offset());
    for i in 0..n {
        let v = (b.data[so + (i >> 1)] >> ((!i & 1) << 2)) & 0xf;
        s.push(SEQ_NT16_STR[usize::from(v)]);
        q.push(b.data[qo + i].wrapping_add(b'!'));
    }
    s.push(0);
    q.push(0);
}

/// `bam_aux_update_str(b, tag, strlen(v), v)`: 0, or -1 (logged as C logs it).
fn aux_update_str(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], v: &[u8]) -> i32 {
    let save = cx.errno;
    match cx.aux_get(b, tag) {
        Some(o) => {
            if b.data[o] != b'Z' {
                cx.log.error(
                    "bam_aux_update_str",
                    format!(
                        "Called bam_aux_update_str for type '{}' instead of 'Z'",
                        char::from(b.data[o])
                    ),
                );
                cx.errno = Some(Errno::Inval);
                return -1;
            }
            let start = o + 1;
            let old = b.data[start..]
                .iter()
                .position(|&c| c == 0)
                .map_or(b.data.len(), |k| start + k + 1);
            let mut new = v.to_vec();
            new.push(0);
            b.data.splice(start..old, new);
            0
        }
        None => {
            if cx.errno != Some(Errno::NoEnt) {
                return -1;
            }
            cx.errno = save;
            if b.data.len() as u64 + 4 + v.len() as u64 > i32::MAX as u64 {
                cx.errno = Some(Errno::NoMem);
                return -1;
            }
            b.data.extend_from_slice(&tag);
            b.data.push(b'Z');
            b.data.extend_from_slice(v);
            b.data.push(0);
            0
        }
    }
}

/// `bam_aux_update_int(b, tag, val)`: 0, or -1 with C's `errno`.
fn aux_update_int(cx: &mut Cx<'_, '_, '_>, b: &mut Bam1, tag: [u8; 2], val: i64) -> i32 {
    if val < i64::from(i32::MIN) || val > i64::from(u32::MAX) {
        cx.errno = Some(Errno::Overflow);
        return -1;
    }
    let (mut ty, mut sz): (u8, usize) = if val < i64::from(i16::MIN) {
        (b'i', 4)
    } else if val < i64::from(i8::MIN) {
        (b's', 2)
    } else if val < 0 {
        (b'c', 1)
    } else if val < i64::from(u8::MAX) {
        (b'C', 1)
    } else if val < i64::from(u16::MAX) {
        (b'S', 2)
    } else {
        (b'I', 4)
    };
    match cx.aux_get(b, tag) {
        Some(o) => {
            let old_sz = match b.data[o] {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' => 4,
                _ => {
                    cx.errno = Some(Errno::Inval);
                    return -1;
                }
            };
            if old_sz < sz {
                // shift the following data to make room
                let extra = sz - old_sz;
                if b.data.len() as u64 + extra as u64 > i32::MAX as u64 {
                    cx.errno = Some(Errno::NoMem);
                    return -1;
                }
                let at = o + 1 + old_sz;
                b.data.splice(at..at, std::iter::repeat_n(0u8, extra));
            } else {
                // reuse the old space: the type follows the old size
                sz = old_sz;
                ty = if val < 0 {
                    [0, b'c', b's', 0, b'i'][old_sz]
                } else {
                    [0, b'C', b'S', 0, b'I'][old_sz]
                };
            }
            b.data[o] = ty;
            b.data[o + 1..o + 1 + sz].copy_from_slice(&val.to_le_bytes()[..sz]);
            0
        }
        None => {
            if cx.errno != Some(Errno::NoEnt) {
                return -1;
            }
            if b.data.len() as u64 + 3 + sz as u64 > i32::MAX as u64 {
                cx.errno = Some(Errno::NoMem);
                return -1;
            }
            b.data.extend_from_slice(&tag);
            b.data.push(ty);
            b.data.extend_from_slice(&val.to_le_bytes()[..sz]);
            0
        }
    }
}

/// `perror(name)`: `name: strerror(errno)`.
fn perror(cx: &mut Cx<'_, '_, '_>, name: &str, e: Option<Errno>) {
    let t = e.map_or_else(|| "Success".to_string(), Errno::strerror);
    cx.eprint(format!("{name}: {t}\n").as_bytes());
}

/// `print_error("import", msg)` while the output is `samtools_stdout`
/// (`autoflush_if_stdout(fp_out, fn_out)`, bam_import.c:257; sam_utils.c:47-49): an output
/// on standard output is flushed before the message.
fn perr_flush(cx: &mut Cx<'_, '_, '_>, out: Option<&mut SamOut<'_>>, fn_out: &str, msg: &[u8]) {
    if fn_out == "-"
        && let Some(o) = out
    {
        let _ = o.flush_log(&mut cx.log);
    }
    cx.perr("import", msg);
}

/// The D4 refusal of an empty tag name.
fn empty_tag_refusal(
    cx: &mut Cx<'_, '_, '_>,
    out: Option<&mut SamOut<'_>>,
    fn_out: &str,
    opt: &str,
) {
    let m = format!(
        "the {opt} tag name is empty (samtools 1.25 copies two bytes of a tag name from it and \
         reads past the end of the option); refused"
    );
    perr_flush(cx, out, fn_out, m.as_bytes());
}

/// The cleanup at C's `err:` label: the output, then every input, closed; a failed close is
/// `perror(name)` with the `errno` the run left and makes `ret` non-zero.
fn close_all(
    cx: &mut Cx<'_, '_, '_>,
    fp_out: Option<SamOut<'_>>,
    fp_in: Vec<Option<HtsFile<'_>>>,
    o: &Opts,
    mut ret: i32,
) -> i32 {
    if let Some(f) = fp_out
        && let Err(e) = f.close_errno(&mut cx.log)
    {
        cx.errno = Some(e);
        perror(cx, &o.fn_out, cx.errno);
        ret |= -1;
    }
    for (i, f) in fp_in.into_iter().enumerate() {
        if let Some(f) = f
            && f.close() < 0
        {
            let name = o.fns[i].clone().unwrap_or_default();
            perror(cx, &name, cx.errno);
            ret |= -1;
        }
    }
    ret
}

/// `import_fastq(argc, argv, opts)`: 0, or non-zero on failure.
#[allow(clippy::too_many_lines)]
fn import_fastq(
    cx: &mut Cx<'_, '_, '_>,
    o: &mut Opts,
    operands: &[String],
    arg_list: &str,
    stdin: &mut StdinSource<'_>,
) -> i32 {
    // Any additional arguments are assumed to be r1 r2; a single one is a file of either
    // or both ends (the /1 and /2 suffixes, or CASAVA, tell them apart)
    if operands.len() == 1 {
        o.fns[FQ_SINGLE] = Some(operands[0].clone());
    } else {
        for (i, f) in operands.iter().take(2).enumerate() {
            o.fns[FQ_R1 + i] = Some(f.clone());
        }
    }
    // several "-" share fd 0: the first one gets it, the others a duplicated handle
    let n_dash = o.fns.iter().flatten().filter(|f| *f == "-").count();
    let mut dups: Vec<std::fs::File> = Vec::new();
    for _ in 1..n_dash.max(1) {
        if let Some(f) = stdin.try_dup() {
            dups.push(f);
        }
    }
    let mut dup_iter = dups.iter_mut();
    let mut stdin_first = Some(stdin.reborrow());
    let mut fp_in: Vec<Option<HtsFile<'_>>> = (0..FQ_END).map(|_| None).collect();
    let mut ids: Vec<usize> = Vec::new();
    let mut read_str: Vec<u8> = Vec::new();
    let mut index_str: Vec<u8> = Vec::new();
    let stdout = cx.stdout;
    let mut sh = Sh(stdout);

    // Open all files
    for i in 0..FQ_END {
        let Some(name) = o.fns[i].clone() else {
            continue;
        };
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
        let mut fp = match sam_open_in(&name, &o.ga, src, &mut cx.log) {
            Ok(f) => f,
            Err(e) => {
                cx.errno = Some(e);
                perror(cx, &name, Some(e));
                return close_all(cx, None, fp_in, o, -1);
            }
        };
        ids.push(i);
        // hts_set_opt: on FASTA / FASTQ only; their results are not checked by C
        if o.name2 {
            let _ = fp.set_fastq_opt("fastq_name2", None, &mut cx.log);
        }
        if o.casava {
            let _ = fp.set_fastq_opt("fastq_casava", None, &mut cx.log);
        }
        if o.umi {
            let _ = fp.set_fastq_opt("fastq_umi", Some(o.umi_tag.as_bytes()), &mut cx.log);
        }
        // for auto-CASAVA parsing (always set: the default is "BC")
        let _ = fp.set_fastq_opt("fastq_barcode", Some(o.barcode_seq.as_bytes()), &mut cx.log);
        if let Some(a) = &o.aux {
            let list = if a.is_empty() || a.starts_with('*') {
                None
            } else {
                Some(a.as_bytes())
            };
            let _ = fp.set_fastq_opt("fastq_aux", list, &mut cx.log);
        }
        fp_in[i] = Some(fp);
        read_str.extend_from_slice(match i {
            FQ_I1 => b" --i1 I1.fastq".as_slice(),
            FQ_I2 => b" --i2 I2.fastq",
            FQ_R0 => b" -0 unpaired.fastq",
            FQ_R1 => b" -1 R1.fastq",
            FQ_R2 => b" -2 R2.fastq",
            _ => b" -n -o paired.fastq",
        });
        if i == FQ_I1 || i == FQ_I2 {
            index_str.extend_from_slice(b"i*");
        }
    }
    let n = ids.len();
    if n == 0 {
        let mut sh = Sh(cx.stdout);
        usage(&mut sh);
        return 0;
    }
    if o.casava {
        read_str.extend_from_slice(b" -i");
        if index_str.is_empty() {
            read_str.extend_from_slice(b" --index-format 'i*i*'");
        }
    }
    if o.umi {
        read_str.extend_from_slice(b" -U --UMI-tag ");
        read_str.extend_from_slice(o.umi_tag.as_bytes());
    }

    // ledger D17 (f): an output that is one of the inputs would be truncated while it is read
    let names: Vec<&str> = o.fns.iter().flatten().map(String::as_str).collect();
    if let Some(i) = crate::util::output_is_an_input(&o.fn_out, names.iter().copied()) {
        let m = crate::util::output_is_an_input_message(&o.fn_out, i);
        cx.perr("import", &m);
        return close_all(cx, None, fp_in, o, -1);
    }
    let mut out_mode = "w".to_string();
    if o.compress_level != -1 {
        out_mode.push(char::from(b'0' + o.compress_level as u8));
    }
    if let Some(m) = sam_open_mode(&o.fn_out) {
        out_mode.push_str(m);
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut fp_out: Option<SamOut<'_>> = match SamOut::open(
        &o.fn_out,
        &out_mode,
        &out_fmt_of(&o.ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(f) => Some(f),
        Err(OpenOutError::Errno(e)) => {
            if e.is_some() {
                cx.errno = e;
            }
            let fname = o.fn_out.clone();
            perror(cx, &fname, cx.errno);
            // ledger D17: C jumps to its cleanup with `ret` still 0 (bam_import.c:252-256)
            return close_all(cx, None, fp_in, o, -1);
        }
    };

    // Create header: the @CO line in C's 2100-byte buffer
    let mut co: Vec<u8> = b"@CO\tReverse with: samtools fastq".to_vec();
    co.extend_from_slice(&read_str);
    if !index_str.is_empty() {
        co.extend_from_slice(b" --index-format=\"");
        co.extend_from_slice(&index_str);
        co.push(b'"');
    }
    co.push(b'\n');
    co.truncate(CO_MAX);
    // sam_hdr_parse: NULL when the text does not parse
    let mut hdr_out = Some(SamHdr::new());
    if let Some(h) = &mut hdr_out
        && h.add_lines(&co, &mut cx.log).is_err()
    {
        hdr_out = None;
    }
    let Some(mut hdr_out) = hdr_out else {
        // sam_hdr_add_line(NULL, ...) is -1
        cx.eprint(b"Could not set SO and GO in the header.\n");
        return close_all(cx, fp_out, fp_in, o, -1);
    };
    if hdr_out
        .add_line(
            *b"HD",
            &[
                (b"VN", SAM_FORMAT_VERSION),
                (b"SO", b"unsorted"),
                (b"GO", b"query"),
            ],
            &mut cx.log,
        )
        .is_err()
    {
        cx.eprint(b"Could not set SO and GO in the header.\n");
        return close_all(cx, fp_out, fp_in, o, -1);
    }
    if !o.no_pg && add_pg_line(&mut hdr_out, Some(arg_list), false, &mut cx.log).is_err() {
        cx.eprint(b"Failed to add PG line to the header");
        return close_all(cx, fp_out, fp_in, o, -1);
    }

    // Read group
    let rg_line: Vec<u8> = match (&o.rg_line, &o.rg) {
        (Some(l), _) => {
            if l.first() == Some(&b'@') {
                l.clone()
            } else {
                [b"@RG\t".as_slice(), l].concat()
            }
        }
        (None, Some(r)) => [b"@RG\tID:".as_slice(), r.as_bytes()].concat(),
        (None, None) => Vec::new(),
    };
    let mut rg: Option<Vec<u8>> = None;
    if !rg_line.is_empty() {
        // sam_hdr_add_lines(hdr, line, 0): the line as a C string
        let cl = rg_line
            .iter()
            .position(|&c| c == 0)
            .unwrap_or(rg_line.len());
        if hdr_out.add_lines(&rg_line[..cl], &mut cx.log).is_err() {
            return close_all(cx, fp_out, fp_in, o, -1);
        }
        let Some(p) = rg_line.windows(4).position(|w| w == b"\tID:") else {
            cx.eprint(b"\"-r RG-LINE\" option contained no ID field\n");
            return close_all(cx, fp_out, fp_in, o, -1);
        };
        let v = &rg_line[p + 4..];
        let e = v
            .iter()
            .position(|&c| c == b'\t' || c == 0)
            .unwrap_or(v.len());
        rg = Some(v[..e].to_vec());
    }

    let Some(out) = fp_out.as_mut() else {
        return close_all(cx, fp_out, fp_in, o, -1);
    };
    let mut ret: i32 = 0;
    if let Err(e) = out.hdr_write_log(&hdr_out, &mut cx.log) {
        if e.is_some() {
            cx.errno = e;
        }
        return close_all(cx, fp_out, fp_in, o, -1);
    }

    // Interleave / combine from n files (ids[0..n-1])
    let mut b = Bam1::default();
    let mut res: i32;
    // C adds the ends up over all rounds and compares the sum with the number of files: a file
    // that ended a round early counts twice. Here every round has to end for all or for none
    let mut eof: usize;
    let mut uneven = false;
    let mut lost = false;
    let mut read_num: u64 = 0;
    let mut idx_seq: Vec<u8> = Vec::new();
    let mut idx_qual: Vec<u8> = Vec::new();
    let mut line: Vec<u8> = Vec::new();
    'outer: loop {
        idx_seq.clear();
        idx_qual.clear();
        res = 0;
        eof = 0;
        for i in 0..n {
            let id = ids[i];
            let Some(fp) = fp_in[id].as_mut() else {
                continue;
            };
            res = fp.read1_no_header(&mut b, &mut cx.log);
            cx.note_read(fp);
            if res < 0 {
                // sam_read1 fails on empty input, so check for a clean EOF
                if o.allow_empty
                    && fp.get_format().format == Format::Empty
                    && fp.hts_getline(&mut line, &mut cx.log) == -1
                {
                    res = -1;
                }
                if res == -1 {
                    eof += 1;
                    continue;
                }
                break;
            }
            // index
            if id == FQ_I1 || id == FQ_I2 {
                append_index(&mut idx_seq, &mut idx_qual, &b);
                continue;
            }
            // full read
            if !idx_seq.is_empty() && (o.idx_both || id == FQ_SINGLE || id == FQ_R0 || id == FQ_R1)
            {
                let Some(bt) = tag_of(&o.barcode_seq) else {
                    empty_tag_refusal(cx, fp_out.as_mut(), &o.fn_out, "--barcode-tag");
                    ret = -1;
                    break 'outer;
                };
                let Some(qt) = tag_of(&o.barcode_qual) else {
                    empty_tag_refusal(cx, fp_out.as_mut(), &o.fn_out, "--quality-tag");
                    ret = -1;
                    break 'outer;
                };
                if b.aux_append(&bt, b'Z', &idx_seq).is_err()
                    || b.aux_append(&qt, b'Z', &idx_qual).is_err()
                {
                    res = -1;
                    break;
                }
            }
            match id {
                FQ_R1 => {
                    if b.core.flag & (BAM_FREAD1 | BAM_FREAD2) == 0 {
                        b.core.flag |= BAM_FREAD1;
                    }
                    b.core.flag |= BAM_FPAIRED;
                    if i + 1 < n && ids[i + 1] == FQ_R2 {
                        b.core.flag |= BAM_FMUNMAP;
                    }
                }
                FQ_R2 => {
                    b.core.flag |= BAM_FPAIRED | BAM_FREAD2;
                    if i > 0 && ids[i - 1] == FQ_R1 {
                        b.core.flag |= BAM_FMUNMAP;
                    }
                }
                // FQ_R0: unpaired, no flags; FQ_SINGLE: the /1 /2 suffixes or CASAVA
                _ => {}
            }
            if let Some(r) = &rg {
                let mut v = r.clone();
                v.push(0);
                if b.aux_append(b"RG", b'Z', &v).is_err() {
                    ret = -1;
                    break 'outer;
                }
            }
            if let Some(ord) = &o.order {
                let Some(t) = tag_of(ord) else {
                    empty_tag_refusal(cx, fp_out.as_mut(), &o.fn_out, "--order");
                    ret = -1;
                    break 'outer;
                };
                if o.order_str != 0 {
                    let buf = order_text(o.order_str, read_num);
                    read_num += 1;
                    if aux_update_str(cx, &mut b, t, &buf) < 0 {
                        ret = -1;
                        break 'outer;
                    }
                } else {
                    let v = read_num as i64;
                    read_num += 1;
                    if aux_update_int(cx, &mut b, t, v) < 0 {
                        ret = -1;
                        break 'outer;
                    }
                    if read_num == u64::from(u32::MAX) {
                        cx.eprint(
                            b"Warning: --order tag has overflowed.  Consider using TAG:LENGTH \
                              instead\n",
                        );
                    }
                }
            }
            let Some(out) = fp_out.as_mut() else {
                break 'outer;
            };
            res = match out.write1(&hdr_out, &b, &mut cx.log) {
                Ok(()) => 0,
                Err(e) => {
                    if e.is_some() {
                        cx.errno = e;
                    }
                    lost |= i + 1 < n;
                    -1
                }
            };
        }
        uneven |= eof != 0 && eof != n;
        if res < 0 {
            break;
        }
    }
    if ret == 0 {
        if res != -1 {
            perr_flush(cx, fp_out.as_mut(), &o.fn_out, b"truncated file. Aborting");
            ret = res;
        } else if lost {
            perr_flush(cx, fp_out.as_mut(), &o.fn_out, b"failed to write a record");
            ret = -1;
        } else if uneven || eof != n {
            perr_flush(
                cx,
                fp_out.as_mut(),
                &o.fn_out,
                b"input files with differing number of records",
            );
            ret = -1;
        }
    }
    close_all(cx, fp_out, fp_in, o, ret)
}

/// `main_import`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, b'O', 0, b'-', b'@']);
    lopts.extend([
        LongOpt::new("no-PG", No, 9),
        LongOpt::new("i1", Required, 1),
        LongOpt::new("i2", Required, 2),
        LongOpt::new("r1", Required, i32::from(b'1')),
        LongOpt::new("r2", Required, i32::from(b'2')),
        LongOpt::new("rg", Required, i32::from(b'R')),
        LongOpt::new("rg-line", Required, i32::from(b'r')),
        LongOpt::new("order", Required, 3),
        LongOpt::new("barcode-tag", Required, 4),
        LongOpt::new("quality-tag", Required, 5),
        LongOpt::new("UMI-tag", Required, 6),
        LongOpt::new("name2", No, i32::from(b'N')),
        LongOpt::new("umi", No, i32::from(b'U')),
        LongOpt::new("allow-empty", No, i32::from(b'E')),
    ]);
    let mut o = Opts {
        ga: GlobalArgs::default(),
        no_pg: false,
        fns: Default::default(),
        fn_out: "-".to_string(),
        idx_both: false,
        casava: false,
        barcode_seq: "BC".to_string(),
        barcode_qual: "QT".to_string(),
        umi: false,
        umi_tag: "RX".to_string(),
        aux: None,
        rg: None,
        rg_line: None,
        order: None,
        order_str: 0,
        compress_level: -1,
        name2: false,
        allow_empty: false,
    };
    let mut rg_acc: Vec<u8> = Vec::new();
    let mut g = Getopt::new(
        argv,
        "1:2:s:0:bhiT:r:R:o:O:u@:NUE",
        &lopts,
        io.posixly_correct,
    );
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x62 => o.idx_both = true,           // 'b'
            0x30 => o.fns[FQ_R0] = Some(oa),     // '0'
            0x31 => o.fns[FQ_R1] = Some(oa),     // '1'
            0x32 => o.fns[FQ_R2] = Some(oa),     // '2'
            1 => o.fns[FQ_I1] = Some(oa),        // --i1
            2 => o.fns[FQ_I2] = Some(oa),        // --i2
            0x73 => o.fns[FQ_SINGLE] = Some(oa), // 's'
            0x6f => o.fn_out = oa,               // 'o'
            0x69 => o.casava = true,             // 'i'
            0x55 => o.umi = true,                // 'U'
            4 => o.barcode_seq = oa,             // --barcode-tag
            5 => o.barcode_qual = oa,            // --quality-tag
            6 => o.umi_tag = oa,                 // --UMI-tag
            0x54 => o.aux = Some(oa),            // 'T'
            0x75 => o.compress_level = 0,        // 'u'
            0x52 => o.rg = Some(oa),             // 'R'
            0x72 => {
                // 'r': the pieces of one @RG line, joined by tabs
                if !oa.starts_with('@') && rg_acc.is_empty() {
                    rg_acc.extend_from_slice(b"@RG");
                }
                if !rg_acc.is_empty() {
                    rg_acc.push(b'\t');
                }
                rg_acc.extend_from_slice(oa.as_bytes());
                o.rg_line = Some(rg_acc.clone());
            }
            0x4e => o.name2 = true,       // 'N'
            0x45 => o.allow_empty = true, // 'E'
            9 => o.no_pg = true,
            3 => {
                if oa.len() > 3 && oa.as_bytes()[2] == b':' {
                    o.order_str = c_atoi(&oa.as_bytes()[3..]);
                }
                o.order = Some(oa);
            }
            0x68 => {
                // 'h'
                let mut sh = Sh(&stdout_cell);
                usage(&mut sh);
                return 0;
            }
            0x3f => {
                usage(cx.log.err());
                return 1;
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut o.ga, &mut cx.log) != 0
                {
                    usage(cx.log.err());
                    return 1;
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    let arg_list = stringify_argv(&args[0], g.argv());
    let r = import_fastq(&mut cx, &mut o, &operands, &arg_list, &mut io.stdin);
    i32::from(r != 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn order_text_pads_as_glibc_and_keeps_24_bytes() {
        assert_eq!(order_text(5, 7), b"00007");
        assert_eq!(order_text(-5, 7), b"7    ");
        assert_eq!(order_text(1, 123), b"123");
        assert_eq!(order_text(0, 0), b"0");
        assert_eq!(order_text(30, 42), vec![b'0'; 24]);
        assert_eq!(
            order_text(23, 42),
            [vec![b'0'; 21], b"42".to_vec()].concat()
        );
        assert_eq!(
            order_text(-30, 42),
            [b"42".to_vec(), vec![b' '; 22]].concat()
        );
        assert_eq!(order_text(i32::MIN, 42), b"42");
        assert_eq!(order_text(i32::MAX, 1), vec![b'0'; 24]);
    }

    #[test]
    fn tag_names_are_two_bytes_of_the_c_string() {
        assert_eq!(tag_of("BC"), Some(*b"BC"));
        assert_eq!(tag_of("BCD"), Some(*b"BC"));
        assert_eq!(tag_of("X"), Some([b'X', 0]));
        assert_eq!(tag_of(""), None);
    }

    #[test]
    fn index_reads_are_joined_with_a_dash_and_a_space() {
        let mut h = SamHdr::new();
        let mut e = Vec::new();
        let mut log = opaqs_hts::log::Log::new(&mut e);
        let mut b = Bam1::default();
        let r = opaqs_hts::sam::sam_parse1(
            b"r\t4\t*\t0\t0\t*\t*\t0\t0\tACN\t!#I".as_slice(),
            &mut h,
            &mut b,
            &mut log,
        );
        assert_eq!(r, 0);
        let (mut s, mut q) = (Vec::new(), Vec::new());
        append_index(&mut s, &mut q, &b);
        assert_eq!(s, b"ACN\0");
        assert_eq!(q, b"!#I\0");
        append_index(&mut s, &mut q, &b);
        assert_eq!(s, b"ACN-ACN\0");
        assert_eq!(q, b"!#I !#I\0");
    }

    #[test]
    fn atoi_cuts_a_64_bit_long_to_int() {
        assert_eq!(c_atoi(b"8"), 8);
        assert_eq!(c_atoi(b" -5x"), -5);
        assert_eq!(c_atoi(b"abc"), 0);
        if cfg!(feature = "model-win32-long") {
            assert_eq!(c_atoi(b"4294967297"), i32::MAX);
        } else {
            assert_eq!(c_atoi(b"4294967297"), 1);
        }
    }
}
