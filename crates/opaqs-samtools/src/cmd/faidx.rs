//! `samtools faidx` / `samtools fqidx` (samtools faidx.c: `faidx_core`, `write_output`,
//! `write_line`, `read_regions_from_file`, `writeindex`, `usage`) over htslib's faidx
//! ([`opaqs_hts::faidx`]).
//!
//! The sequences go out through BGZF on an `hFILE` (`bgzf_open("-", "wu")` for standard
//! output): written straight to fd 1 in `hFILE`-sized pieces, not through C stdio, while
//! the messages go to the unbuffered stderr. The `hFILE` buffer is `blksize(1)` (128 KiB
//! where there is no `st_blksize`, as on Windows).
use crate::Io;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::print_error_errno;
use opaqs_hts::bgzfio::BgzfWriter;
use opaqs_hts::faidx::{
    FaiFormat, Faidx, HTS_POS_MAX, bgzf_index_dump, fai_build3, fai_load3_format, strerror,
    writer_index_init,
};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::hfile::{HFile, HFileW, KLine, khgetline};
use opaqs_hts::log::{Errno, Log};
use std::io::Write;

/// `DEFAULT_FASTA_LINE_LEN` (negative: as in the input).
const DEFAULT_FASTA_LINE_LEN: i64 = -60;

/// `comp_base`: the complement of every byte.
fn comp_base(c: u8) -> u8 {
    const FROM: &[u8] = b"ABCDGHKMNRSTUVWYabcdghkmnrstuvwy";
    const TO: &[u8] = b"TVGHCDMKNYSAABWRtvghcdmknysaabwr";
    match FROM.iter().position(|&x| x == c) {
        Some(i) => TO[i],
        None => c,
    }
}

/// `reverse_complement`.
fn reverse_complement(s: &mut [u8]) {
    let len = s.len() as i64;
    let (mut i, mut j) = (0i64, len - 1);
    while i <= j {
        let c = s[i as usize];
        s[i as usize] = comp_base(s[j as usize]);
        s[j as usize] = comp_base(c);
        i += 1;
        j -= 1;
    }
}

/// `idx_entry`.
struct IdxEntry {
    name: Vec<u8>,
    seq_offset: u64,
    seq_length: u64,
    qual_offset: u64,
    line_length: u64,
}

/// `struct output`.
struct Output<'a> {
    isbgzip: bool,
    fp: Option<BgzfWriter<'a>>,
    write_index: bool,
    format: FaiFormat,
    entries: Vec<IdxEntry>,
    offset: u64,
}

fn usage(fp: &mut dyn Write, format: FaiFormat) {
    let (tool, file_type, index_name) = if format == FaiFormat::Fasta {
        ("faidx <file.fa|file.fa.gz>", "FASTA", "file.fa")
    } else {
        ("fqidx <file.fq|file.fq.gz>", "FASTQ", "file.fq")
    };
    let _ = fp.write_all(format!("Usage: samtools {tool} [<reg> [...]]\n").as_bytes());
    let _ = fp.write_all(
        format!(
            "Option: \n\
             \x20 -o, --output FILE        Write {file_type} to file.\n\
             \x20 -n, --length INT         Length of {file_type} sequence line. [60]\n\
             \x20 -c, --continue           Continue after trying to retrieve missing region.\n\
             \x20 -r, --region-file FILE   File of regions.  Format is chr:from-to. One per line.\n\
             \x20 -i, --reverse-complement Reverse complement sequences.\n\
             \x20     --mark-strand TYPE   Add strand indicator to sequence name\n\
             \x20                          TYPE = rc   for /rc on negative strand (default)\n\
             \x20                                 no   for no strand indicator\n\
             \x20                                 sign for (+) / (-)\n\
             \x20                                 custom,<pos>,<neg> for custom indicator\n\
             \x20     --fai-idx      FILE  name of the index file (default {index_name}.fai).\n\
             \x20     --gzi-idx      FILE  name of compressed file index (default {index_name}.gz.gzi).\n"
        )
        .as_bytes(),
    );
    if format == FaiFormat::Fasta {
        let _ = fp.write_all(b"  -f, --fastq              File and index in FASTQ format.\n");
    }
    let _ = fp.write_all(b"  -h, --help               This message.\n");
    sam_global_opt_help(fp, "---.-@.-");
}

/// Messages of samtools itself go straight to stderr (`fprintf(stderr, ...)`).
fn emsg(log: &mut Log<'_>, m: &[u8]) {
    let _ = log.err().write_all(m);
}

/// `write_line`: 0, or -1 to stop (a failed fetch is 0 with `-c` when it was "not found").
#[allow(clippy::too_many_arguments)]
fn write_line(
    faid: &Faidx<'_>,
    out: &mut Output<'_>,
    line: Option<&[u8]>,
    name: &[u8],
    ignore: bool,
    length: i64,
    seq_len: i64,
    log: &mut Log<'_>,
) -> i32 {
    if seq_len < 0 {
        emsg(
            log,
            &[b"[faidx] Failed to fetch sequence in ", name, b"\n"].concat(),
        );
        return if ignore && seq_len == -2 { 0 } else { -1 };
    } else if seq_len == 0 {
        emsg(
            log,
            &[b"[faidx] Zero length sequence: ", name, b"\n"].concat(),
        );
    } else if let Some((_, beg, end)) = faid.parse_region(name, 0, log)
        && end < HTS_POS_MAX
        && seq_len != end - beg
    {
        emsg(
            log,
            &[b"[faidx] Truncated sequence: ", name, b"\n"].concat(),
        );
    }
    let line = line.unwrap_or(&[]);
    let fp = out.fp.as_mut().expect("output open");
    let mut i: i64 = 0;
    while i < seq_len {
        let len = if i + length < seq_len {
            length
        } else {
            seq_len - i
        };
        let piece = &line[i as usize..(i + len) as usize];
        let r = match fp.write(piece) {
            Ok(()) => fp.write(b"\n"),
            Err(e) => Err(e),
        };
        if let Err(e) = r {
            print_error_errno(
                &mut std::io::sink(),
                log.err(),
                "faidx",
                b"failed to write output",
                Some(e),
            );
            return -1;
        }
        i = i.wrapping_add(length);
        if i < 0 {
            break;
        }
    }
    0
}

/// `write_output`: `Ok` = `EXIT_SUCCESS`.
#[allow(clippy::too_many_arguments)]
fn write_output(
    faid: &mut Faidx<'_>,
    out: &mut Output<'_>,
    name: &[u8],
    ignore: bool,
    length: i64,
    rev: bool,
    pos_strand: &[u8],
    neg_strand: &[u8],
    format: FaiFormat,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let name = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
    let mut wrap_len = length;
    if wrap_len < 0 {
        wrap_len = faid.line_length(name, log);
    }
    if wrap_len <= 0 {
        wrap_len = HTS_POS_MAX;
    }
    let (mut seq, mut seq_len) = faid.fetch64(name, log);
    if rev
        && seq_len > 0
        && let Some(s) = seq.as_mut()
    {
        reverse_complement(s);
    }
    // the name line
    let mut buffer = vec![if format == FaiFormat::Fasta {
        b'>'
    } else {
        b'@'
    }];
    buffer.extend_from_slice(name);
    buffer.extend_from_slice(if rev { neg_strand } else { pos_strand });
    buffer.push(b'\n');
    let len = buffer.len() as u64;
    let idx_name = out
        .write_index
        .then(|| buffer[1..buffer.len() - 1].to_vec());
    if out
        .fp
        .as_mut()
        .expect("output open")
        .write(&buffer)
        .is_err()
    {
        emsg(log, b"[faidx] Failed to write buffer.\n");
        return Err(());
    }
    // the bases
    if write_line(
        faid,
        out,
        seq.as_deref(),
        name,
        ignore,
        wrap_len,
        seq_len,
        log,
    ) < 0
    {
        return Err(());
    }
    let seq_sz = seq_len
        .wrapping_add(seq_len / wrap_len)
        .wrapping_add(i64::from(seq_len % wrap_len != 0)) as u64;
    if format == FaiFormat::Fastq {
        // the qualities
        let (mut qual, ql) = faid.fetchqual64(name, log);
        seq_len = ql;
        if rev
            && seq_len > 0
            && let Some(q) = qual.as_mut()
        {
            q.reverse();
        }
        if out.fp.as_mut().expect("output open").write(b"+\n").is_err() {
            emsg(log, b"[faidx] Failed to write buffer\n");
            return Err(());
        }
        if write_line(
            faid,
            out,
            qual.as_deref(),
            name,
            ignore,
            wrap_len,
            seq_len,
            log,
        ) < 0
        {
            return Err(());
        }
    }
    if let Some(idx_name) = idx_name {
        // on-the-fly index construction
        let seq_offset = out.offset.wrapping_add(len);
        let line_length = if seq_len < wrap_len {
            seq_len
        } else {
            wrap_len
        } as u64;
        let mut e = IdxEntry {
            name: idx_name,
            seq_offset,
            seq_length: seq_len as u64,
            qual_offset: 0,
            line_length,
        };
        if out.format == FaiFormat::Fasta {
            out.offset = e.seq_offset.wrapping_add(seq_sz);
        } else {
            e.qual_offset = e.seq_offset.wrapping_add(seq_sz).wrapping_add(2);
            out.offset = e.qual_offset.wrapping_add(seq_sz);
        }
        out.entries.push(e);
    }
    Ok(())
}

/// `writeindex`: 0, or 1 on failure (messages written).
fn writeindex(
    out: &mut Output<'_>,
    output_file: &str,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> i32 {
    // with threads the .gzi is complete once the blocks are written (a write error stays in
    // the writer for the close)
    if let Some(w) = out.fp.as_mut() {
        let _ = w.settle();
    }
    let fainame = format!("{output_file}.fai");
    // fopen(fainame, "w"): C stdio; on Linux "\n" stays "\n"
    let mut fp = match opaqs_hts::hfile::create_file(std::path::Path::new(&fainame)) {
        Ok(f) => f,
        Err(e) => {
            *en = Some(e);
            emsg(log, b"[faidx] Failed to create index file for output.\n");
            return 1;
        }
    };
    let mut text = Vec::new();
    for e in &out.entries {
        text.extend_from_slice(&e.name);
        if out.format == FaiFormat::Fasta {
            text.extend_from_slice(
                format!(
                    "\t{}\t{}\t{}\t{}\n",
                    e.seq_length,
                    e.seq_offset,
                    e.line_length,
                    e.line_length.wrapping_add(1)
                )
                .as_bytes(),
            );
        } else {
            text.extend_from_slice(
                format!(
                    "\t{}\t{}\t{}\t{}\t{}\n",
                    e.seq_length,
                    e.seq_offset,
                    e.line_length,
                    e.line_length.wrapping_add(1),
                    e.qual_offset
                )
                .as_bytes(),
            );
        }
    }
    if let Err(e) = fp.write_all(&text) {
        *en = Some(Errno::from_io(&e));
        emsg(
            log,
            b"[faidx] Failed to create fai index file for output.\n",
        );
        return 1;
    }
    drop(fp);
    if out.isbgzip {
        let w = out.fp.as_mut().expect("output open");
        // bgzf_index_dump begins with bgzf_flush
        let flushed = w.flush();
        if flushed.is_err()
            || bgzf_index_dump(w.idx.as_ref(), &format!("{output_file}.gzi"), None, log, en)
                .is_err()
        {
            emsg(
                log,
                b"[faidx] Failed to create index gzi file for output.\n",
            );
            return 1;
        }
    }
    0
}

/// `mode2level` of `bgzf_open`'s mode string: the first digit, `u` = uncompressed (-2).
fn mode2level(mode: &str) -> i32 {
    let mut level = mode
        .bytes()
        .find(u8::is_ascii_digit)
        .map_or(-1, |d| i32::from(d - b'0'));
    if mode.contains('u') {
        level = -2;
    }
    level
}

/// `faidx_core(argc, argv, format)`.
pub fn faidx_core(args: &[String], io: &mut Io<'_>, mut format: FaiFormat) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ignore_error = false;
    let mut rev = false;
    let mut line_len = DEFAULT_FASTA_LINE_LEN;
    let mut output_file: Option<String> = None;
    let mut region_file: Option<String> = None;
    let mut pos_strand: Vec<u8> = Vec::new();
    let mut neg_strand: Vec<u8> = b"/rc".to_vec();
    let mut fai_name: Option<String> = None;
    let mut gzi_name: Option<String> = None;
    let mut ga = GlobalArgs::default();
    let mut isbgzip = false;
    let mut lopts = global_lopts([b'-', b'-', b'-', 0, b'-', b'@']);
    lopts.extend([
        LongOpt::new("output", HasArg::Required, i32::from(b'o')),
        LongOpt::new("help", HasArg::No, i32::from(b'h')),
        LongOpt::new("length", HasArg::Required, i32::from(b'n')),
        LongOpt::new("continue", HasArg::No, i32::from(b'c')),
        LongOpt::new("region-file", HasArg::Required, i32::from(b'r')),
        LongOpt::new("fastq", HasArg::No, i32::from(b'f')),
        LongOpt::new("reverse-complement", HasArg::No, i32::from(b'i')),
        LongOpt::new("mark-strand", HasArg::Required, 1000),
        LongOpt::new("fai-idx", HasArg::Required, 1001),
        LongOpt::new("gzi-idx", HasArg::Required, 1002),
    ]);
    let mut g = Getopt::new(args, "ho:n:cr:fi@:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let optarg = g.optarg.clone();
        let arg = optarg.as_deref().unwrap_or("");
        match c {
            0x6f => {
                // 'o'
                output_file = Some(arg.to_string());
                if let Some(p) = arg.rfind('.') {
                    let ext = &arg[p..];
                    if ext == ".gz" || ext == ".bgz" || ext == ".bgzf" {
                        isbgzip = true;
                    }
                }
            }
            0x6e => {
                // 'n': strtol(optarg, NULL, 10)
                line_len = opaqs_hts::record::strtol(arg.as_bytes(), 10).0;
                if line_len < 0 {
                    emsg(
                        &mut log,
                        format!(
                            "[faidx] bad line length '{arg}', using default:{}\n",
                            DEFAULT_FASTA_LINE_LEN.abs()
                        )
                        .as_bytes(),
                    );
                    line_len = DEFAULT_FASTA_LINE_LEN.abs();
                }
            }
            0x63 => ignore_error = true,
            0x72 => region_file = Some(arg.to_string()),
            0x66 => format = FaiFormat::Fastq,
            0x69 => rev = true,
            0x3f => {
                usage(log.err(), format);
                return 1;
            }
            0x68 => {
                usage(io.stdout, format);
                return 0;
            }
            1000 => {
                if arg == "no" {
                    pos_strand.clear();
                    neg_strand.clear();
                } else if arg == "sign" {
                    pos_strand = b"(+)".to_vec();
                    neg_strand = b"(-)".to_vec();
                } else if arg == "rc" {
                    pos_strand.clear();
                    neg_strand = b"/rc".to_vec();
                } else if let Some(rest) = arg.strip_prefix("custom,") {
                    let r = rest.as_bytes();
                    let comma = r.iter().position(|&c| c == b',').unwrap_or(r.len());
                    pos_strand = r[..comma].to_vec();
                    neg_strand = if comma < r.len() {
                        r[comma + 1..].to_vec()
                    } else {
                        Vec::new()
                    };
                } else {
                    emsg(
                        &mut log,
                        format!("[faidx] Unknown --mark-strand option \"{arg}\"\n").as_bytes(),
                    );
                    usage(log.err(), format);
                    return 1;
                }
            }
            1001 => fai_name = Some(arg.to_string()),
            1002 => gzi_name = Some(arg.to_string()),
            _ => {
                if parse_sam_global_opt(c, optarg.as_deref(), &lopts, &mut ga, &mut log) != 0 {
                    // printf("%s", NULL) prints "(null)"
                    emsg(
                        &mut log,
                        format!(
                            "[faidx] Invalid option \"{}\"\n",
                            optarg.as_deref().unwrap_or("(null)")
                        )
                        .as_bytes(),
                    );
                    return 1;
                }
            }
        }
    }
    let ops = g.operands().to_vec();
    if ops.is_empty() {
        usage(io.stdout, format);
        return 0;
    }
    let fname = ops[0].clone();
    let mut en: Option<Errno> = None;
    if ops.len() == 1 && region_file.is_none() {
        if output_file.is_some() && fai_name.is_none() {
            fai_name.clone_from(&output_file);
        }
        // `-o -` names the index "-": hopen("-", "wb") writes it to standard output
        let cap = crate::util::stdout_hfile_capacity();
        if fai_build3(
            &fname,
            fai_name.as_deref(),
            gzi_name.as_deref(),
            Some(io.stdin.reborrow()),
            Some((&mut *io.stdout, cap)),
            &mut log,
            &mut en,
        )
        .is_err()
        {
            build_or_load_failed(
                &mut log,
                "build",
                &fname,
                fai_name.as_deref(),
                gzi_name.as_deref(),
            );
            return 1;
        }
        return 0;
    }
    // `-` as the sequence file reads standard input; `-r -` then opens fd 0 a second time
    // (both hFILEs open together, sharing the file position)
    // (a `.fai` / `.gzi` named "-" reads fd 0 inside fai_load3 too: a second handle when
    // the sequences come from "-", otherwise fd 0 itself, lent for the call only)
    let mut rf_stdin = None;
    let mut rf_dup = None;
    let mut idx_dup = None;
    let loaded = if fname == "-" {
        if region_file.as_deref() == Some("-") {
            rf_dup = io.stdin.try_dup();
        }
        if fai_name.as_deref() == Some("-") || gzi_name.as_deref() == Some("-") {
            idx_dup = io.stdin.try_dup();
        }
        fai_load3_format(
            &fname,
            fai_name.as_deref(),
            gzi_name.as_deref(),
            true,
            format,
            Some(io.stdin.reborrow()),
            idx_dup.as_mut().map(opaqs_hts::hfile::StdinSource::File),
            &mut log,
            &mut en,
        )
    } else {
        let l = fai_load3_format(
            &fname,
            fai_name.as_deref(),
            gzi_name.as_deref(),
            true,
            format,
            None,
            Some(io.stdin.reborrow()),
            &mut log,
            &mut en,
        );
        rf_stdin = Some(io.stdin.reborrow());
        l
    };
    let Some(mut fai) = loaded else {
        build_or_load_failed(
            &mut log,
            "load",
            &fname,
            fai_name.as_deref(),
            gzi_name.as_deref(),
        );
        return 1;
    };
    if let Some(p) = ga.pool() {
        fai.bgzf.set_threads(p);
    }
    let mut out = Output {
        isbgzip,
        fp: None,
        write_index: ga.write_index,
        format: FaiFormat::Fasta,
        entries: Vec::new(),
        offset: 0,
    };
    if let Some(of) = &output_file {
        // C compares the two names; the port the files (ledger D17 (f))
        if *of == fname || crate::util::output_is_an_input(of, [fname.as_str()]).is_some() {
            emsg(
                &mut log,
                format!("[faidx] Same input/output : {of}\n").as_bytes(),
            );
            return 1;
        }
        // the region file is read after the output is opened
        if let Some(i) = crate::util::output_is_an_input(of, region_file.as_deref()) {
            let mut m = b"[faidx] ".to_vec();
            m.extend_from_slice(&crate::util::output_is_an_input_message(of, i));
            m.push(b'\n');
            emsg(&mut log, &m);
            return 1;
        }
        let mode = if isbgzip {
            // the first level= option, default 4
            let level = ga
                .out
                .specific
                .iter()
                .find(|o| o.key == "level" || o.key == "LEVEL")
                .map_or(4, |o| {
                    i32::try_from(opaqs_hts::record::strtol(o.val.as_bytes(), 10).0).unwrap_or(-1)
                });
            if level >= 0 {
                format!("w{level}")
            } else {
                String::new()
            }
        } else {
            "wu".to_string()
        };
        // bgzf_open(output_file, mode): a mode without 'w' / 'a' / 'r' is EINVAL; then
        // hopen(output_file, mode): URL schemes, "-" is standard output (hfile.c:1338)
        let cap = crate::util::stdout_hfile_capacity();
        let opened = if mode.contains('w') {
            opaqs_hts::hfile::hopen_w(of, Some((&mut *io.stdout, cap)), &mut log)
        } else {
            Err(Errno::Inval)
        };
        match opened {
            Ok(hf) => {
                let mut w = BgzfWriter::new(Box::new(hf), mode2level(&mode));
                if let Some(p) = ga.pool() {
                    w.set_threads(p);
                }
                out.fp = Some(w);
            }
            Err(e) => {
                emsg(
                    &mut log,
                    format!(
                        "[faidx] Cannot open \"{of}\" for writing :{}.\n",
                        strerror(Some(e))
                    )
                    .as_bytes(),
                );
                return 1;
            }
        }
        if ga.write_index {
            out.format = format;
            if isbgzip && let Some(w) = out.fp.as_mut() {
                writer_index_init(w);
            }
        }
    } else {
        let cap = crate::util::stdout_hfile_capacity();
        let hf = HFileW::shared(&mut *io.stdout, cap);
        out.fp = Some(BgzfWriter::new(Box::new(hf), -2));
    }
    let mut exit_status = 1;
    let mut goto_exit1 = false;
    if let Some(rf) = &region_file {
        // hopen(region_file, "r"): URL schemes, "-" (fd 0, a second hFILE on it when the
        // sequences come from "-" too), or a local file (a directory opens; reading fails)
        let opened = if rf == "-" {
            match rf_dup.take() {
                Some(f) => Some(HFile::from_file(f)),
                None => rf_stdin.take().map(HFile::stdin),
            }
        } else {
            opaqs_hts::hfile::hopen(rf, rf_stdin.take(), &mut log).ok()
        };
        match opened {
            Some(mut h) => {
                let mut line = KLine::default();
                while {
                    line.s.clear();
                    khgetline(&mut line, &mut h)
                } {
                    exit_status = i32::from(
                        write_output(
                            &mut fai,
                            &mut out,
                            &line.s,
                            ignore_error,
                            line_len,
                            rev,
                            &pos_strand,
                            &neg_strand,
                            format,
                            &mut log,
                        )
                        .is_err(),
                    );
                    if exit_status == 1 {
                        break;
                    }
                }
                // hclose: the read error recorded (a directory's EISDIR included)
                if h.err.is_some() || h.seek_err.is_some() {
                    emsg(
                        &mut log,
                        format!("[faidx] Warning: failed to close {rf}").as_bytes(),
                    );
                }
                if exit_status == 1 {
                    goto_exit1 = true;
                }
            }
            None => {
                emsg(
                    &mut log,
                    format!("[faidx] Failed to open \"{rf}\" for reading.\n").as_bytes(),
                );
                goto_exit1 = true;
            }
        }
    }
    if goto_exit1 {
        exit_status = 1;
    } else {
        exit_status = 0;
        for reg in &ops[1..] {
            if exit_status != 0 {
                break;
            }
            exit_status = i32::from(
                write_output(
                    &mut fai,
                    &mut out,
                    reg.as_bytes(),
                    ignore_error,
                    line_len,
                    rev,
                    &pos_strand,
                    &neg_strand,
                    format,
                    &mut log,
                )
                .is_err(),
            );
        }
        if let Err(e) = out.fp.as_mut().expect("output open").flush() {
            en = Some(e);
            print_error_errno(
                &mut std::io::sink(),
                log.err(),
                "faidx",
                b"Failed to flush output\n",
                en,
            );
            exit_status = 1;
        }
    }
    // exit1:
    if ga.write_index
        && let Some(of) = &output_file
        && writeindex(&mut out, of, &mut log, &mut en) != 0
    {
        print_error_errno(
            &mut std::io::sink(),
            log.err(),
            "faidx",
            b"Failed to create index\n",
            en,
        );
        exit_status = 1;
    }
    if let Err(e) = out.fp.take().expect("output open").close() {
        en = Some(e);
        print_error_errno(
            &mut std::io::sink(),
            log.err(),
            "faidx",
            b"Failed to close output\n",
            en,
        );
        exit_status = 1;
    }
    exit_status
}

/// "[faidx] Could not build|load fai index ..." (three `fprintf` calls).
fn build_or_load_failed(
    log: &mut Log<'_>,
    what: &str,
    fname: &str,
    fai_name: Option<&str>,
    gzi_name: Option<&str>,
) {
    match fai_name {
        Some(f) => emsg(
            log,
            format!("[faidx] Could not {what} fai index {f}").as_bytes(),
        ),
        None => emsg(
            log,
            format!("[faidx] Could not {what} fai index {fname}.fai").as_bytes(),
        ),
    }
    match gzi_name {
        Some(g) => emsg(log, format!(" or compressed index {g}\n").as_bytes()),
        None => emsg(log, b"\n"),
    }
}

/// `faidx_main`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    faidx_core(args, io, FaiFormat::Fasta)
}

/// `fqidx_main`.
pub fn fqidx_main(args: &[String], io: &mut Io<'_>) -> i32 {
    faidx_core(args, io, FaiFormat::Fastq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complement_table_is_samtools() {
        let mut s = b"ACGTMRWSYKVHDBNacgtn.-X".to_vec();
        reverse_complement(&mut s);
        assert_eq!(s, b"X-.nacgtNVHDBMRSWYKACGT".to_vec());
        let mut odd = b"A".to_vec();
        reverse_complement(&mut odd);
        assert_eq!(odd, b"T");
        assert_eq!(mode2level("w4"), 4);
        assert_eq!(mode2level("w15"), 1);
        assert_eq!(mode2level("wu"), -2);
    }
}
