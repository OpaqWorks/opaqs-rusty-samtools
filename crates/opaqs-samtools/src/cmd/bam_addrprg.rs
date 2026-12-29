//! `samtools addreplacerg` (bam_addrprg.c, the whole file): give every record (or every
//! record without one) an `RG:Z` tag, with the `@RG` line from `-r` or one named by `-R`.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored.
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d).
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, auto_index, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::log::Errno;
use opaqs_hts::record::Bam1;
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::io::Write;

/// Ledger D4 (proposed): an `-r` text that `basic_unescape` rejects reaches `get_rg_id` as
/// NULL in samtools 1.25 (`strstr(NULL, ...)`, a crash).
const D4_UNESCAPE: &[u8] =
    b"[parse_args] the -r text could not be unescaped (samtools 1.25 crashes here); refused\n";

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    OverwriteAll,
    OrphanOnly,
}

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools addreplacerg [options] [-r <@RG line> | -R <existing id>] [-m orphan_only|overwrite_all] [-o <output.bam>] <input.bam>\n\
\n\
Options:\n\
\x20 -m MODE   Set the mode of operation from one of overwrite_all, orphan_only [overwrite_all]\n\
\x20 -o FILE   Where to write output to [stdout]\n\
\x20 -r STRING @RG line text\n\
\x20 -R STRING ID of @RG line in existing header to use\n\
\x20 -u        Output uncompressed data\n\
\x20 -w        Overwrite an existing @RG line\n\
\x20 --no-PG   Do not add a PG line\n",
    );
    sam_global_opt_help(fp, "..O..@..");
}

/// `basic_unescape`: `\\` and `\t`; `None` after the message.
fn basic_unescape(cx: &mut Cx<'_, '_, '_>, s: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'\\' {
            i += 1;
            match s.get(i) {
                None => {
                    cx.eprint(b"[basic_unescape] Unterminated escape sequence.\n");
                    return None;
                }
                Some(b'\\') => out.push(b'\\'),
                Some(b't') => out.push(b'\t'),
                Some(b'n') => {
                    cx.eprint(b"[basic_unescape] \\n in escape sequence is not supported.\n");
                    return None;
                }
                Some(_) => {
                    cx.eprint(b"[basic_unescape] Unsupported escape sequence.\n");
                    return None;
                }
            }
        } else {
            out.push(s[i]);
        }
        i += 1;
    }
    Some(out)
}

/// `get_rg_id(line)`: the text after the first `"\tID:"` up to the next tab.
fn get_rg_id(line: &[u8]) -> Option<Vec<u8>> {
    let p = line.windows(4).position(|w| w == b"\tID:")? + 4;
    let rest = &line[p..];
    Some(rest[..rest.iter().position(|&c| c == b'\t').unwrap_or(rest.len())].to_vec())
}

/// `main_addreplacerg`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    // stringify_argv before getopt: the arguments as given
    let arg_list = stringify_argv(&args[0], argv);
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    if argv.len() == 1 {
        // usage on stdout, then cleanup_state(NULL) is false: exit status 1
        let mut sh = Sh(&stdout_cell);
        usage(&mut sh);
        return 1;
    }
    let mut lopts = global_lopts([0, 0, b'O', 0, 0, b'@']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let mut mode = Mode::OverwriteAll;
    let mut output_name: Option<String> = None;
    let mut rg_id: Option<Vec<u8>> = None;
    let mut rg_line: Vec<u8> = Vec::new();
    let mut no_pg = false;
    let mut uncompressed = false;
    let mut overwrite_hdr_rg = false;
    let mut g = Getopt::new(argv, "r:R:m:o:O:h@:uw", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x72 => {
                // 'r': are we adding to an existing rg line?
                let b = oa.as_bytes();
                if rg_line.is_empty() {
                    if b.len() < 3 || (b[0] != b'@' && b[1] != b'R' && b[2] != b'G') {
                        rg_line.extend_from_slice(b"@RG\t");
                    }
                } else {
                    rg_line.push(b'\t');
                }
                rg_line.extend_from_slice(b);
            }
            0x52 => rg_id = Some(oa.into_bytes()), // 'R'
            0x6d => match oa.as_str() {
                "overwrite_all" => mode = Mode::OverwriteAll,
                "orphan_only" => mode = Mode::OrphanOnly,
                _ => {
                    usage(cx.log.err());
                    return 1;
                }
            },
            0x6f => output_name = Some(oa), // 'o'
            0x68 => {
                // 'h': usage on stdout; opts stays NULL, cleanup_state(NULL) is false
                let mut sh = Sh(&stdout_cell);
                usage(&mut sh);
                return 1;
            }
            1 => no_pg = true,
            0x75 => uncompressed = true,
            0x77 => overwrite_hdr_rg = true,
            0x3f => {
                usage(cx.log.err());
                return 1;
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    usage(cx.log.err());
                    return 1;
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.is_empty() {
        cx.eprint(b"You must specify an input file.\n");
        usage(cx.log.err());
        return 1;
    }
    // ks_release of an empty kstring is NULL
    let have_line = !rg_line.is_empty();
    if rg_id.is_some() && have_line {
        cx.eprint(b"The options -r and -R are mutually exclusive.\n");
        return 1;
    }
    let mut line: Option<Vec<u8>> = None;
    if have_line {
        // basic_unescape returning NULL is passed on to get_rg_id: C's strstr(NULL, ...)
        let Some(tmp) = basic_unescape(&mut cx, &rg_line) else {
            // C hands the NULL of basic_unescape to get_rg_id, whose strstr crashes
            // (ledger D4, proposed): refused here
            cx.eprint(D4_UNESCAPE);
            return 1;
        };
        let Some(id) = get_rg_id(&tmp) else {
            cx.eprint(b"[parse_args] The supplied RG line lacks an ID tag.\n");
            return 1;
        };
        rg_id = Some(id);
        line = Some(tmp);
    }
    let input_name = operands[0].clone();
    let r = run(
        &mut cx,
        &stdout_cell,
        io.stdin.reborrow(),
        &ga,
        &input_name,
        output_name.as_deref(),
        uncompressed,
        line.as_deref(),
        rg_id.as_deref(),
        mode,
        overwrite_hdr_rg,
        no_pg,
        &arg_list,
    );
    i32::from(!r)
}

/// `init` + `readgroupise` + `cleanup_state`: true for a clean exit.
#[allow(clippy::too_many_arguments, clippy::fn_params_excessive_bools)]
fn run(
    cx: &mut Cx<'_, '_, '_>,
    stdout_cell: &RefCell<&mut dyn Write>,
    stdin: opaqs_hts::hfile::StdinSource<'_>,
    ga: &GlobalArgs,
    input_name: &str,
    output_name: Option<&str>,
    uncompressed: bool,
    rg_line: Option<&[u8]>,
    rg_id_opt: Option<&[u8]>,
    mode: Mode,
    overwrite_hdr_rg: bool,
    no_pg: bool,
    arg_list: &str,
) -> bool {
    let mut input = match sam_open_in(input_name, ga, stdin, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "addreplacerg",
                format!("could not open \"{input_name}\"").as_bytes(),
                Some(e),
            );
            return false;
        }
    };
    let input_header = input.hdr_read(&mut cx.log).ok();
    // what the header read left in errno (ESPIPE: bgzf_check_EOF of a BAM read from a pipe)
    // reaches the later print_error_errno lines, as in `sort` and `split`
    if let Some(e) = input.errno() {
        cx.errno = Some(e);
    }
    let mut output_header: Option<SamHdr> = input_header.as_ref().map(SamHdr::dup);
    let mut output_mode = "w".to_string();
    if uncompressed {
        output_mode.push('0');
    }
    if let Some(o) = output_name
        && let Some(m) = sam_open_mode(o)
    {
        output_mode.push_str(m);
    }
    // ledger D17: an output that is the input would be truncated before its records are read
    if let Some(o) = output_name
        && let Some(m) = crate::util::refuse_output(o, ga.write_index, &[input_name])
    {
        cx.perr("addreplacerg", &m);
        let _ = input.close();
        return false;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = Sh(stdout_cell);
    let mut output = match SamOut::open(
        output_name.unwrap_or("-"),
        &output_mode,
        &out_fmt_of(ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno(
                "addreplacerg",
                format!("could not create \"{}\"", output_name.unwrap_or("(null)")).as_bytes(),
                e,
            );
            let _ = input.close();
            return false;
        }
    };
    let ok = (|| -> bool {
        // init: the read group
        let rg_id: Vec<u8> = if let Some(line) = rg_line {
            let id = rg_id_opt.unwrap_or_default();
            let found = match &mut output_header {
                Some(h) => h.find_line_id(b"RG", b"ID", id, &mut cx.log),
                None => Err(()),
            };
            if matches!(found, Ok(Some(_))) {
                if overwrite_hdr_rg {
                    let h = output_header.as_mut().expect("found in it");
                    if h.remove_line_id(b"RG", b"ID", id, &mut cx.log) == -1 {
                        cx.eprint(
                            format!(
                                "[init] Error removing the RG line with ID:{} from the output header.\n",
                                String::from_utf8_lossy(id)
                            )
                            .as_bytes(),
                        );
                        return false;
                    }
                } else {
                    cx.eprint(
                        format!(
                            "[init] RG line with ID:{} already present in the header. Use -w to overwrite.\n",
                            String::from_utf8_lossy(id)
                        )
                        .as_bytes(),
                    );
                    return false;
                }
            }
            let added = match &mut output_header {
                Some(h) => h.add_lines(cut_nul(line), &mut cx.log).is_ok(),
                None => false,
            };
            if !added {
                cx.eprint(
                    format!(
                        "[init] Error adding RG line with ID:{} to the output header.\n",
                        String::from_utf8_lossy(id)
                    )
                    .as_bytes(),
                );
                return false;
            }
            if mode == Mode::OverwriteAll
                && output_header
                    .as_mut()
                    .is_none_or(|h| h.remove_except(b"RG", Some(b"ID"), id, &mut cx.log) == -1)
            {
                cx.eprint(b"[init] Error removing the old RG lines from the output header.\n");
                return false;
            }
            id.to_vec()
        } else if let Some(id) = rg_id_opt {
            // confirm what has been supplied exists
            let found = match &mut output_header {
                Some(h) => h.find_line_id(b"RG", b"ID", id, &mut cx.log),
                None => Err(()),
            };
            if !matches!(found, Ok(Some(_))) {
                cx.eprint(b"RG ID supplied does not exist in header. Supply full @RG line with -r instead?\n");
                return false;
            }
            id.to_vec()
        } else {
            let first = output_header
                .as_mut()
                .and_then(|h| h.find_tag_id(b"RG", b"", b"", b"ID", &mut cx.log));
            let Some(v) = first else {
                cx.eprint(b"No RG specified on command line or in existing header.\n");
                return false;
            };
            v
        };
        let rg_id = cut_nul(&rg_id).to_vec();
        // readgroupise
        let Some(oh) = output_header.as_mut() else {
            return false;
        };
        if add_pg_line(oh, Some(arg_list), no_pg, &mut cx.log).is_err() {
            return false;
        }
        if let Err(e) = output.hdr_write_log(oh, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno(
                "addreplacerg",
                b"[readgroupise] Could not write header to output file",
                e,
            );
            return false;
        }
        if ga.write_index && !auto_index(cx, &mut output, output_name.unwrap_or(""), oh) {
            return false;
        }
        let Some(mut ih) = input_header.clone() else {
            return false;
        };
        let mut b = Bam1::default();
        let mut value = rg_id.clone();
        value.push(0);
        let ret = loop {
            let r = input.read1(&mut ih, &mut b, &mut cx.log);
            cx.note_read(&mut input);
            if r < 0 {
                break r;
            }
            // mode_func: bam_aux_get(b, "RG") (corrupt aux data: NULL)
            let old = cx.aux_get(&b, *b"RG");
            // C ignores the results, but the errno they leave reaches a later
            // print_error_errno: bam_aux_del of the record's last tag goes through
            // bam_aux_remove, which sets ENOENT (sam.c:4896); corrupt aux data EINVAL
            let append = match mode {
                Mode::OverwriteAll => {
                    if let Some(s) = old {
                        match b.aux_remove(s, &mut cx.log) {
                            Ok(Some(_)) => {}
                            Ok(None) => cx.errno = Some(Errno::NoEnt),
                            Err(()) => cx.errno = Some(Errno::Inval),
                        }
                    }
                    true
                }
                Mode::OrphanOnly => old.is_none(),
            };
            if append && let Err(e) = b.aux_append(b"RG", b'Z', &value) {
                cx.errno = Some(e);
            }
            if let Err(e) = output.write1(oh, &b, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno(
                    "addreplacerg",
                    b"[readgroupise] Could not write read to output file",
                    e,
                );
                return false;
            }
        };
        if ret != -1 {
            let e = cx.errno;
            cx.perr_errno(
                "addreplacerg",
                b"[readgroupise] Error reading from input file",
                e,
            );
            return false;
        }
        if ga.write_index
            && let Err(e) = output.idx_save(&mut cx.log)
        {
            let e = e.or(cx.errno);
            cx.perr_errno("addreplacerg", b"[readgroupise] Writing index failed", e);
            return false;
        }
        true
    })();
    // cleanup_state: the output first, then the input
    let mut clean = ok;
    if output.close_log(&mut cx.log) != 0 {
        let e = cx.errno;
        cx.perr_errno(
            "addreplacerg",
            b"[cleanup_state] Error closing SAM output file",
            e,
        );
        clean = false;
    }
    if input.close() != 0 {
        let e = cx.errno;
        cx.perr_errno(
            "addreplacerg",
            b"[cleanup_state] Error closing SAM input file",
            e,
        );
        clean = false;
    }
    clean
}

fn cut_nul(s: &[u8]) -> &[u8] {
    &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]
}
