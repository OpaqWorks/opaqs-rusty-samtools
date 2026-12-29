//! `samtools cat` (bam_cat.c: `cat_check_merge_hdr`, `bam_cat`, `main_cat`): BAM files
//! concatenated block by block. Only the header and what is left of the block the header
//! ends in are compressed again (ledger D1); every later BGZF block is copied as it is.
//!
//! * CRAM input (`cram_cat`) is copied container by container (opaqs-hts `cram::cat`). The
//!   CRAM region options `-r` (`#:A-B` container numbers or `CHR:BEG-END`, whose edge
//!   containers are filtered record by record: `cram_filter_container`), `-p` and `-f` are
//!   ported; `-q` (`cram_query_ncont`) is refused (ledger D4, a use after free in C). For
//!   BAM they are accepted and do nothing, as in C.
//! * A second input named `-` cannot share standard input with the first one here: it fails
//!   to open (`EBADF`).
use crate::Io;
use crate::cmd::bam_sort::out_fmt_of;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, hts_readlines, stringify_argv};
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::DAMAGED_CHAIN;
use opaqs_hts::bgzfio::{BgzfWriter, BlockChain};
use opaqs_hts::cram::CramReader;
use opaqs_hts::cram::cat::CopyErr;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::{StdinSource, names_stdin};
use opaqs_hts::htsfile::{Format, HtsFile};
use opaqs_hts::samout::{OpenOutError, SamOut, bam_hdr_write};
use std::cell::RefCell;
use std::io::Write;

/// `BUF_SIZE`, `BGZF_EMPTY_BLOCK_SIZE`.
const BUF_SIZE: usize = 0x10000;
const ES: usize = 28;

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools cat [options] <in1.bam>  [... <inN.bam>]\n\
\x20      samtools cat [options] <in1.cram> [... <inN.cram>]\n\n\
Concatenate BAM or CRAM files, first those in <bamlist.fofn>, then those\non the command line.\n\n\
Options: -b FILE  list of input BAM/CRAM file names, one per line\n\
\x20        -h FILE  copy the header from FILE [default is 1st input file]\n\
\x20        -o FILE  output BAM/CRAM\n\
\x20        --no-PG  do not add a PG line\n\
\nCRAM only options for filtering:\n\
\x20        -r REG   filter to region REG.\n\
\x20                 REG can also be #:cstart-cend for specific container numbers\n\
\x20        -p N/M   Specify part N of M (where N is 1 to M inclusive)\n\
\x20        -f       Fast mode: don't filter containers to exactly match region\n\
\x20        -q       Query the total number of indexed containers\n\
\nStandard options:\n",
    );
    sam_global_opt_help(fp, "---.---.");
}

/// The inputs of `cat_check_merge_hdr`: every file open with its header read, the merged
/// header and, for CRAM, the version all inputs share.
type Merged<'a> = (Vec<HtsFile<'a>>, SamHdr, (i32, i32));

/// `cat_check_merge_hdr`: every input open with its header read; `None` after the message
/// (the files opened here are dropped, as C closes them). CRAM inputs must share one
/// version, and an input with more than one `@RG` line must list them in the merged
/// header's order when the merged header has as many.
fn check_merge_hdr<'a>(
    cx: &mut Cx<'_, '_, '_>,
    first: HtsFile<'a>,
    names: &[String],
    h: Option<&SamHdr>,
    stdin: &mut Option<StdinSource<'a>>,
) -> Option<Merged<'a>> {
    let mut new_h: Option<SamHdr> = h.map(SamHdr::dup);
    let mut files: Vec<HtsFile<'a>> = Vec::with_capacity(names.len());
    let first_format = first.format.format;
    let (mut vers_maj, mut vers_min) = (-1, -1);
    files.push(first);
    for (i, f) in names.iter().enumerate() {
        if i > 0 {
            let s = if names_stdin(f) { stdin.take() } else { None };
            match HtsFile::open(f, s, None, &mut cx.log) {
                Ok(x) => files.push(x),
                Err(e) => {
                    cx.perr_errno(
                        "cat",
                        format!("fail to open file '{f}'").as_bytes(),
                        Some(e.0),
                    );
                    return None;
                }
            }
        }
        let inp = files.last_mut().expect("just pushed");
        if inp.format.format != first_format {
            cx.perr(
                "cat",
                format!("File {f} is of different format!").as_bytes(),
            );
            return None;
        }
        if first_format == Format::Cram {
            // version check for cram
            let (vmaj, vmin) = inp
                .cram_mut()
                .map_or((-1, -1), |c| (i32::from(c.major), i32::from(c.minor)));
            if (vers_maj != -1 && vers_maj != vmaj) || (vers_min != -1 && vers_min != vmin) {
                cx.eprint(
                    b"[cat_check_merge_hdr] ERROR: input files have differing version numbers.\n",
                );
                return None;
            }
            vers_maj = vmaj;
            vers_min = vmin;
        }
        let Ok(mut old_h) = inp.hdr_read(&mut cx.log) else {
            cx.eprint(
                format!("[cat_check_merge_hdr] ERROR: header reading for file '{f}' filed.\n")
                    .as_bytes(),
            );
            return None;
        };
        let Some(nh) = new_h.as_mut() else {
            new_h = Some(old_h.dup());
            continue;
        };
        // merge RG lines
        let old_count = old_h.count_lines(b"RG", &mut cx.log).unwrap_or(0);
        for ki in 0..old_count {
            match old_h.line_name(b"RG", ki, &mut cx.log) {
                Ok(Some(name)) => {
                    if nh.rg_line_index(&name, &mut cx.log) == -1 {
                        let ok = match old_h.find_line_pos(b"RG", ki as i32, &mut cx.log) {
                            Ok(Some(line)) => nh.add_lines(&line, &mut cx.log).is_ok(),
                            _ => false,
                        };
                        if !ok {
                            cx.eprint(
                                format!(
                                    "[cat_check_merge_hdr] ERROR: failed to add @RG line 'ID:{}' from file '{f}'\n",
                                    String::from_utf8_lossy(&name)
                                )
                                .as_bytes(),
                            );
                            return None;
                        }
                    }
                }
                _ => {
                    cx.eprint(
                        format!(
                            "[cat_check_merge_hdr] ERROR: failed to read {ki} @RG line from file '{f}'\n"
                        )
                        .as_bytes(),
                    );
                    return None;
                }
            }
        }
        if first_format == Format::Cram
            && old_count > 1
            && nh.count_lines(b"RG", &mut cx.log).unwrap_or(0) == old_count
        {
            // RG order check for cram
            for ki in 0..old_count {
                let o = old_h.line_name(b"RG", ki, &mut cx.log).ok().flatten();
                let n = nh.line_name(b"RG", ki, &mut cx.log).ok().flatten();
                if o.is_none() || n.is_none() || o != n {
                    cx.eprint(
                        b"[cat_check_merge_hdr] ERROR: Same size @RG lists but differing order / contents\n",
                    );
                    return None;
                }
            }
        }
    }
    new_h.map(|h| (files, h, (vers_maj, vers_min)))
}

/// `bam_cat(firstfile, nfn, fn, h, outbam, arg_list, no_pg)`: 0 or -1.
fn bam_cat<'a>(
    cx: &mut Cx<'_, '_, '_>,
    first: HtsFile<'a>,
    names: &[String],
    h: Option<&SamHdr>,
    outbam: &str,
    arg_list: Option<&str>,
    no_pg: bool,
    stdin: &mut Option<StdinSource<'a>>,
) -> i32 {
    let Some((mut files, mut new_h, _)) = check_merge_hdr(cx, first, names, h, stdin) else {
        return -1;
    };
    // ledger D17: C opens the output after reading the headers and truncates an input
    // that is the same file; the copy then reads nothing of it and exits 0
    if let Some(i) = crate::util::output_is_an_input(outbam, names.iter().map(String::as_str)) {
        cx.perr("cat", &crate::util::output_is_an_input_message(outbam, i));
        return -1;
    }
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let cap = crate::util::stdout_hfile_capacity();
    let hf = match opaqs_hts::hfile::hopen_w(outbam, Some((&mut sh, cap)), &mut cx.log) {
        Ok(h) => h,
        Err(e) => {
            cx.perr_errno(
                "cat",
                format!("fail to open output file '{outbam}'").as_bytes(),
                Some(e),
            );
            return -1;
        }
    };
    let mut fp = BgzfWriter::new(Box::new(hf), -1);
    // Err(true): write_fail, Err(false): fail
    let r = (|| -> Result<(), bool> {
        if add_pg_line(&mut new_h, arg_list, no_pg, &mut cx.log).is_err() {
            return Err(false);
        }
        if let Err(e) = bam_hdr_write(&mut fp, &new_h) {
            let e = e.or(cx.errno);
            cx.perr_errno("cat", b"Couldn't write header", e);
            return Err(false);
        }
        let mut buf = vec![0u8; BUF_SIZE];
        // C's ebuf lives across the files; `None` until the first bytes are copied
        let mut ebuf: Option<[u8; ES]> = None;
        for (i, f) in files.iter_mut().enumerate() {
            let Some(inp) = f.bgzf_mut() else {
                return Err(false);
            };
            let rest = inp.block_rest().to_vec();
            if !rest.is_empty() {
                fp.write(&rest).map_err(|_| true)?;
                fp.flush().map_err(|_| true)?;
            }
            let mut j = false;
            let mut chain = BlockChain::default();
            loop {
                let len = inp.raw_read(&mut buf);
                if len < 0 {
                    // ledger D17: C's `while ((len = bgzf_raw_read(...)) > 0)` takes a read
                    // error for the end of the input: exit 0 with the rest missing
                    let e = inp.last_errno();
                    cx.perr_errno(
                        "cat",
                        format!("error reading file '{}'", names[i]).as_bytes(),
                        e,
                    );
                    return Err(false);
                }
                // ledger D17: C copies the damage, warns at most, and ends with 0; nothing reads
                // the output beyond it, the good files after this one included
                if !chain.feed(&buf[..len as usize]) || (len == 0 && !chain.at_border()) {
                    cx.perr(
                        "cat",
                        format!("file '{}' is damaged: {DAMAGED_CHAIN}", names[i]).as_bytes(),
                    );
                    return Err(false);
                }
                if len == 0 {
                    break;
                }
                let len = len as usize;
                if len < ES {
                    if !j {
                        cx.eprint(
                            format!("[bam_cat] ERROR: truncated file?: '{}'.\n", names[i])
                                .as_bytes(),
                        );
                        return Err(false);
                    }
                    let e = ebuf.get_or_insert([0; ES]);
                    fp.raw_write(&e[..len]).map_err(|_| true)?;
                    let diff = ES - len;
                    e.copy_within(len.., 0);
                    e[diff..].copy_from_slice(&buf[..len]);
                } else {
                    if j && let Some(e) = &ebuf {
                        fp.raw_write(e).map_err(|_| true)?;
                    }
                    let keep = len - ES;
                    let mut e = [0u8; ES];
                    e.copy_from_slice(&buf[keep..len]);
                    ebuf = Some(e);
                    fp.raw_write(&buf[..keep]).map_err(|_| true)?;
                }
                j = true;
            }
            // check final gzip block. Ledger D4 (proposed): when nothing was copied yet
            // (`None`: no input so far, this one included, had a byte after its header) C
            // checks its uninitialised `ebuf`; the port checks nothing.
            if let Some(e) = &ebuf {
                let isize = u32::from_le_bytes([e[ES - 4], e[ES - 3], e[ES - 2], e[ES - 1]]);
                if e[0] != 31 || e[1] != 139 || isize != 0 {
                    cx.eprint(
                        format!(
                            "[bam_cat] WARNING: Unexpected block structure in file '{}'.",
                            names[i]
                        )
                        .as_bytes(),
                    );
                    cx.eprint(b" Possible output corruption.\n");
                    fp.raw_write(e).map_err(|_| true)?;
                }
            }
        }
        Ok(())
    })();
    match r {
        Ok(()) => {
            if fp.close().is_err() {
                cx.eprint(format!("[bam_cat] Error on closing '{outbam}'.\n").as_bytes());
                return -1;
            }
            0
        }
        Err(write_fail) => {
            if write_fail {
                cx.eprint(format!("[bam_cat] Error writing to '{outbam}'.\n").as_bytes());
            }
            let _ = fp.close();
            -1
        }
    }
}

/// `cram_cat(firstfile, nfn, fn, h, outcram, ga, arg_list, no_pg, reg, part, fast)`: 0 or
/// -1. The output is opened `wc1` with the global output options, given the inputs'
/// version, and gets the merged header; then every container of every input is copied
/// (empty ones dropped), its read group renumbered when the input has one `@RG` line that
/// is not the first of the merged header. The output is always closed (EOF container).
/// `reg` is a `#:A-B` container range or a `CHR:BEG-END` region, whose edge containers
/// are filtered record by record unless `fast_reg` (`-f`); `part` is `-p N/M`.
#[allow(clippy::too_many_arguments)]
fn cram_cat<'a>(
    cx: &mut Cx<'_, '_, '_>,
    first: HtsFile<'a>,
    names: &[String],
    h: Option<&SamHdr>,
    outcram: &str,
    ga: &GlobalArgs,
    arg_list: Option<&str>,
    no_pg: bool,
    stdin: &mut Option<StdinSource<'a>>,
    reg: Option<&str>,
    part: Option<&str>,
    fast_reg: bool,
) -> i32 {
    let Some((mut files, mut new_h, (vmaj, vmin))) = check_merge_hdr(cx, first, names, h, stdin)
    else {
        return -1;
    };
    // ledger D17: C opens the output after reading the headers and truncates an input
    // that is the same file
    if let Some(i) = crate::util::output_is_an_input(outcram, names.iter().map(String::as_str)) {
        cx.perr("cat", &crate::util::output_is_an_input_message(outcram, i));
        return -1;
    }
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let cap = crate::util::stdout_hfile_capacity();
    let mut out = match SamOut::open(
        outcram,
        "wc1",
        &out_fmt_of(ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno(
                "cat",
                format!("fail to open output file '{outcram}'").as_bytes(),
                e,
            );
            return -1;
        }
    };
    let mut ret = (|| -> i32 {
        let Some(w) = out.cram_mut() else {
            // ledger D4: C takes the BAM / SAM handle for a cram_fd
            cx.perr(
                "cat",
                b"CRAM input is written as CRAM only: htslib 1.25 would use the BAM or SAM \
                  output of --output-fmt as a CRAM file (ledger D4)",
            );
            return -1;
        };
        // cram_set_option(out_c, CRAM_OPT_VERSION, vers): its result is not looked at
        let _ = w.apply_opt("version", &format!("{vmaj}.{vmin}"), &mut cx.log);
        if add_pg_line(&mut new_h, arg_list, no_pg, &mut cx.log).is_err() {
            return -1;
        }
        if let Err(e) = out.hdr_write_log(&new_h, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno("cat", b"Couldn't write header", e);
            return -1;
        }
        for (i, f) in files.iter_mut().enumerate() {
            let Ok(mut old_h) = f.hdr_read(&mut cx.log) else {
                cx.perr(
                    "cat",
                    format!("fail to read the header of file '{}'", names[i]).as_bytes(),
                );
                return -1;
            };
            // the RG mapping, if suitable for changing
            let mut new_rg = 0;
            if old_h.count_lines(b"RG", &mut cx.log).ok() == Some(1) {
                match old_h.line_name(b"RG", 0, &mut cx.log) {
                    Ok(Some(name)) => {
                        new_rg = new_h.rg_line_index(&name, &mut cx.log);
                        if new_rg < 0 {
                            cx.perr(
                                "cat",
                                format!(
                                    "fail to find @RG line '{}' in the new header",
                                    String::from_utf8_lossy(&name)
                                )
                                .as_bytes(),
                            );
                            return -1;
                        }
                    }
                    _ => {
                        cx.perr(
                            "cat",
                            format!("fail to find @RG line in file '{}'", names[i]).as_bytes(),
                        );
                        return -1;
                    }
                }
            }
            // the start offsets of the first and the last container wanted (0: none)
            let (mut cstart, mut cend) = (0i64, 0i64);
            if reg.is_some() || part.is_some() {
                let mut errno = None;
                let Some(r) = f.cram_mut() else {
                    return -1;
                };
                if !r.index_load(&names[i], None, &mut cx.log, &mut errno) {
                    cx.perr("cat", b"failed to load index");
                    return -1;
                }
            }
            // `#:A-B` sets filter_by_cnum; `CHR:BEG-END` gives an iterator (its tid, beg, end)
            let mut filter_by_cnum = false;
            let mut iter: Option<(i32, i64, i64)> = None;
            if let Some(reg) = reg {
                if reg.starts_with("#:") {
                    let Some(r) = f.cram_mut() else {
                        return -1;
                    };
                    if cnum_region(cx, r, reg, &mut cstart, &mut cend) < 0 {
                        return -1;
                    }
                    filter_by_cnum = true;
                } else {
                    match handle_region(cx, f, &mut old_h, reg, &mut cstart, &mut cend) {
                        Some(it) => iter = Some(it),
                        None => return -1,
                    }
                }
            }
            let (Some(r), Some(w)) = (f.cram_mut(), out.cram_mut()) else {
                return -1;
            };
            if let Some(part) = part {
                match subdivide_part(cx, r, part, &mut cstart, &mut cend) {
                    0 => {}
                    // nothing to do: C's `ret = 0; goto closefiles` ends the whole cat
                    1 => return 0,
                    _ => return -1,
                }
            }
            if cstart != 0 && r.hseek_abs(cstart) != 0 {
                return -1;
            }
            // refid -2 ("*") after every other reference
            let itid = iter.map_or(0, |(t, _, _)| {
                if t == opaqs_hts::itr::HTS_IDX_NOCOOR {
                    i32::MAX
                } else {
                    t
                }
            });
            let mut last_ref_id = -99;
            // C leaves `in->ctr` naming a freed container (see `ctr_left_freed`)
            let mut ctr_freed = false;
            let mut before_hdr = r.htell() as i64;
            loop {
                let c = match r.cat_next_container(&mut cx.log) {
                    Ok(Some(c)) => c,
                    Ok(None) => break,
                    Err(()) => return -1,
                };
                if new_rg != 0 {
                    if reg.is_some() {
                        cx.perr("cat", b"Cannot specify a region while transcoding RG lines");
                        return -1;
                    }
                    match opaqs_hts::cram::cat::transcode_rg(r, w, &c, new_rg, &mut cx.log) {
                        Ok(()) => {}
                        Err(CopyErr::Transcode) => {
                            cx.perr("cat", b"Cannot change RG number\n");
                            return -1;
                        }
                        Err(CopyErr::Fail) => return -1,
                    }
                } else {
                    if reg.is_some() && before_hdr > cend {
                        break;
                    }
                    // for CHR:BEG-END: filter or skip (bam_cat.c:575-611)
                    let mut filter = 0;
                    if let Some((_, ibeg, iend)) = iter {
                        let mut refid = c.ref_seq_id;
                        let (start, span) = (c.ref_seq_start, c.ref_seq_span);
                        let end = start.wrapping_add(span);
                        if refid == -1 {
                            refid = i32::MAX;
                        }
                        if refid > itid || start > iend {
                            break;
                        } else if refid == -2 {
                            filter = 3;
                        } else if refid < itid || end < ibeg {
                            filter = 2;
                        } else if start < ibeg || end > iend {
                            filter = i32::from(!fast_reg);
                        }
                    }
                    if filter != 0 && last_ref_id == -1 && itid == i32::MAX {
                        filter = 0;
                    }
                    if filter != 0 {
                        let Ok(d) = opaqs_hts::cram::cat::filter_container(r, w, &c, &mut cx.log)
                        else {
                            return -1;
                        };
                        last_ref_id = d.ref_id;
                        if d.how != opaqs_hts::cram::cat::Filtered::Skipped {
                            ctr_freed = d.ctr_left_freed();
                        }
                        if d.failed {
                            cx.perr("cat", b"Couldn't filter container\n");
                            return -1;
                        }
                    } else if opaqs_hts::cram::cat::copy_container(r, w, &c, &mut cx.log).is_err() {
                        return -1;
                    }
                }
                // the start of the next container; `#:` regions end after `cend`'s
                before_hdr = r.htell() as i64;
                if filter_by_cnum && before_hdr > cend {
                    break;
                }
            }
            if ctr_freed {
                // ledger D4: cram_filter_container's whole-container copy of a multi-reference
                // container leaves in->ctr naming the container cram_cat then frees, and
                // cram_close frees it again (cram_external.c:830-841, cram_io.c:5329-5330)
                cx.log.error(
                    "cram_filter_container",
                    "A multi-reference container was copied whole for the region: htslib \
                     1.25 then frees it twice when the input is closed (refused, ledger D4)",
                );
                return -1;
            }
        }
        0
    })();
    // sam_close(out): C does not look at its result, but it writes the buffered tail and the
    // EOF container (ledger D17: a full disk ended in a cut file and exit 0); then the inputs
    // after the first, and the first one last (main_cat), each with hts_close's "EOF marker
    // is absent" warning
    if out.close_log(&mut cx.log) < 0 && ret == 0 {
        cx.perr(
            "cat",
            format!("error closing output file '{outcram}'").as_bytes(),
        );
        ret = -1;
    }
    let n = files.len();
    for i in (1..n).chain(std::iter::once(0)) {
        files[i].defer_eof_warning();
        files[i].close_eof_warning(&mut cx.log);
    }
    ret
}

/// One `%d` of `sscanf` at `s[*p..]`: white space skipped, a sign, digits.
#[derive(Debug, PartialEq, Eq)]
enum ScanD {
    Int(i32),
    /// the input ends before the directive matched anything (C's `EOF` when it is the
    /// first conversion)
    Eof,
    /// a matching failure
    NoMatch,
    /// the number does not fit an `int` (undefined behaviour in C)
    Overflow,
}

fn scan_d(s: &[u8], p: &mut usize) -> ScanD {
    let mut i = *p;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    if i >= s.len() {
        return ScanD::Eof;
    }
    let neg = s[i] == b'-';
    if s[i] == b'-' || s[i] == b'+' {
        i += 1;
    }
    let d0 = i;
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v * 10 + i64::from(s[i] - b'0');
        if v > i64::from(i32::MAX) + 1 {
            return ScanD::Overflow;
        }
        i += 1;
    }
    if i == d0 {
        return ScanD::NoMatch;
    }
    let v = if neg { -v } else { v };
    let Ok(v) = i32::try_from(v) else {
        return ScanD::Overflow;
    };
    *p = i;
    ScanD::Int(v)
}

/// `sscanf(s, "%d" SEP "%d", &a, &b)`: the count it returns (-1 for `EOF`) and the values
/// read; `Err` when a number does not fit an `int`.
fn scan_two(s: &[u8], sep: u8) -> Result<(i32, i32, i32), ()> {
    let mut p = 0;
    let a = match scan_d(s, &mut p) {
        ScanD::Int(a) => a,
        ScanD::Eof => return Ok((-1, 0, 0)),
        ScanD::NoMatch => return Ok((0, 0, 0)),
        ScanD::Overflow => return Err(()),
    };
    if s.get(p) != Some(&sep) {
        return Ok((1, a, 0));
    }
    p += 1;
    match scan_d(s, &mut p) {
        ScanD::Int(b) => Ok((2, a, b)),
        ScanD::Eof | ScanD::NoMatch => Ok((1, a, 0)),
        ScanD::Overflow => Err(()),
    }
}

/// `cram_handle_region(fd, idx, h, reg, &cstart, &cend)` (bam_cat.c:316): the region query
/// (`sam_itr_querys` with the input's header, which gives the reader its range and seeks
/// to the range's first container), then the offsets of the range's first and last
/// containers (`cram_index_extents` with the iterator's tid, beg and end). Those three, or
/// `None` after the message.
fn handle_region(
    cx: &mut Cx<'_, '_, '_>,
    f: &mut HtsFile<'_>,
    h: &mut SamHdr,
    reg: &str,
    cstart: &mut i64,
    cend: &mut i64,
) -> Option<(i32, i64, i64)> {
    use opaqs_hts::itr::{HTS_IDX_NOCOOR, HTS_IDX_START, cram_itr_query};
    let region = reg.as_bytes();
    let it = if region == b"." {
        cram_itr_query(f, HTS_IDX_START, 0, 0, &mut cx.log)
    } else if region == b"*" {
        cram_itr_query(f, HTS_IDX_NOCOOR, 0, 0, &mut cx.log)
    } else {
        let filled = h.hrecs.is_some() || h.fill_hrecs(&mut cx.log).is_ok();
        let hh: &SamHdr = h;
        let getid = |n: &[u8]| if filled { hh.name2tid_parsed(n) } else { -2 };
        match opaqs_hts::faidx::hts_parse_region(
            region,
            &getid,
            opaqs_hts::faidx::HTS_PARSE_THOUSANDS_SEP,
            &mut cx.log,
        ) {
            Ok((tid, beg, end, _)) => cram_itr_query(f, tid, beg, end, &mut cx.log),
            Err(_) => None,
        }
    };
    let Some(it) = it else {
        cx.perr("cat", format!("Unable to parse region {reg}").as_bytes());
        return None;
    };
    let ends = f.cram_mut().and_then(|r| {
        let ix = r.index.as_ref()?;
        let first = ix.query(it.tid, it.beg, None, &mut cx.log).ok()??;
        let last = ix.query_last(it.tid, it.end, &mut cx.log).ok()??;
        Some((ix.entry(first).offset, ix.entry(last).offset))
    });
    let Some((first, last)) = ends else {
        cx.perr("cat", b"Failed to query index");
        return None;
    };
    *cstart = first;
    *cend = last;
    Some((it.tid, it.beg, it.end))
}

/// `cram_handle_cnum_region(fd, idx, reg, &cstart, &cend)` (bam_cat.c:285): a `#:A-B` or
/// `#:A` container range to the offsets of its first and last container, then a seek to
/// the first. 0 or -1.
fn cnum_region(
    cx: &mut Cx<'_, '_, '_>,
    r: &mut CramReader<'_>,
    reg: &str,
    cstart: &mut i64,
    cend: &mut i64,
) -> i32 {
    let Ok((n, cnum_start, mut cnum_end)) = scan_two(&reg.as_bytes()[2..], b'-') else {
        cx.perr(
            "cat",
            format!(
                "ERROR: a container number of '{reg}' does not fit an int: htslib 1.25 \
                 reads it with sscanf, whose result is then undefined (ledger D4)"
            )
            .as_bytes(),
        );
        return -1;
    };
    match n {
        0 => {
            cx.perr("cat", format!("ERROR: Malformed region: {reg}").as_bytes());
            return -1;
        }
        -1 => {
            // sscanf gives EOF: C goes on with both numbers uninitialised
            cx.perr(
                "cat",
                format!(
                    "ERROR: Malformed region: {reg} (htslib 1.25 uses uninitialised container \
                     numbers here; ledger D4)"
                )
                .as_bytes(),
            );
            return -1;
        }
        1 => cnum_end = cnum_start,
        _ => {}
    }
    let Some(ix) = r.index.as_ref() else {
        return -1;
    };
    let nc = ix.num_containers();
    if i64::from(cnum_end) >= nc {
        cx.perr(
            "cat",
            format!("Too many containers.  The end range should be < {nc}").as_bytes(),
        );
        return -1;
    }
    *cstart = ix.container_num2offset(i64::from(cnum_start));
    *cend = ix.container_num2offset(i64::from(cnum_end));
    if *cstart < 0 || *cend < 0 {
        return -1;
    }
    r.hseek_abs(*cstart)
}

/// `cram_subdivide_part(fd, idx, part, &cstart, &cend)` (bam_cat.c:344): part N of M of the
/// containers from `cstart` to `cend`. 0 (go on), 1 (nothing to do) or -1.
///
/// C passes `&cstart`, never NULL, so its `if (cstart)` always takes the offsets, those of
/// a `#:` range or 0 and 0 without one: then the range is the first container alone, part
/// 1 copies the whole file (no end is looked at without `-r`) and every other part
/// nothing. Ported as C does it (deterministic, and the parts together are still the file
/// once).
fn subdivide_part(
    cx: &mut Cx<'_, '_, '_>,
    r: &CramReader<'_>,
    part: &str,
    cstart: &mut i64,
    cend: &mut i64,
) -> i32 {
    let Ok((n, a, mut b)) = scan_two(part.as_bytes(), b'/') else {
        cx.perr(
            "cat",
            format!(
                "malformed region {part}: a number does not fit an int (htslib 1.25 \
                 reads it with sscanf, whose result is then undefined; ledger D4)"
            )
            .as_bytes(),
        );
        return -1;
    };
    if n != 2 {
        cx.perr(
            "cat",
            format!("malformed region {part}. Should be e.g. '1/10'").as_bytes(),
        );
        return -1;
    }
    let Some(ix) = r.index.as_ref() else {
        return -1;
    };
    let cnum1 = ix.container_offset2num(*cstart);
    let cnum2 = ix.container_offset2num(*cend);
    let nc = cnum2 - cnum1 + 1;
    if i64::from(b) > nc {
        b = nc as i32;
    }
    // int cnum_start = (a-1)*(double)nc/b; int cnum_end = a*(double)nc/b - 1;
    let to_int = |x: f64| -> Option<i32> {
        (x.is_finite() && x > f64::from(i32::MIN) - 1.0 && x < f64::from(i32::MAX) + 1.0)
            .then_some(x as i32)
    };
    let (ncf, bf) = (nc as f64, f64::from(b));
    let (Some(cnum_start), Some(cnum_end)) = (
        to_int((f64::from(a) - 1.0) * ncf / bf),
        to_int(f64::from(a) * ncf / bf - 1.0),
    ) else {
        cx.perr(
            "cat",
            format!(
                "malformed region {part}: the part is out of range (htslib 1.25 converts an \
                 out-of-range double to int here, which is undefined; ledger D4)"
            )
            .as_bytes(),
        );
        return -1;
    };
    if cnum_start < 0 || i64::from(cnum_end) >= nc {
        return 1;
    }
    *cstart = ix.container_num2offset(i64::from(cnum_start) + cnum1);
    *cend = ix.container_num2offset(i64::from(cnum_end) + cnum1);
    0
}

/// `main_cat`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', b'-', b'-', 0, b'-', b'-']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let mut h: Option<SamHdr> = None;
    let mut outfn: Option<String> = None;
    let mut infns: Vec<String> = Vec::new();
    let (mut ret, mut no_pg, mut show_usage, mut query_ncont) = (0, false, false, false);
    let mut fast_mode = false;
    let (mut reg, mut part): (Option<String>, Option<String>) = (None, None);
    let mut g = Getopt::new(argv, "h:o:b:r:p:qf", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x68 => {
                // 'h'
                let Ok(mut fph) = HtsFile::open(&oa, Some(io.stdin.reborrow()), None, &mut cx.log)
                else {
                    cx.eprint(
                        format!("[main_cat] ERROR: fail to read the header from '{oa}'.\n")
                            .as_bytes(),
                    );
                    return 1;
                };
                match fph.hdr_read(&mut cx.log) {
                    Ok(x) => h = Some(x),
                    Err(_) => {
                        cx.eprint(
                            format!("[main_cat] ERROR: failed to read the header from '{oa}'.\n")
                                .as_bytes(),
                        );
                        return 1;
                    }
                }
                let _ = fph.close();
            }
            0x6f => outfn = Some(oa),
            0x62 => {
                // 'b': the names in the file go to the list
                match hts_readlines(&mut cx, &oa, io.stdin.reborrow()) {
                    Some(v) => infns.extend(v),
                    None => {
                        cx.perr("cat", format!("Invalid file list \"{oa}\"").as_bytes());
                        ret = 1;
                    }
                }
            }
            1 => no_pg = true,
            // -r -p -q: CRAM only; -f only changes how a CHR:BEG-END -r filters
            0x72 => reg = Some(oa),
            0x70 => part = Some(oa),
            0x71 => query_ncont = true,
            0x66 => fast_mode = true,
            0x3f => show_usage = true,
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    show_usage = true;
                }
            }
        }
    }
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], g.argv()));
    infns.extend(g.operands().iter().cloned());
    if infns.is_empty() || show_usage {
        usage(cx.log.err());
        return 1;
    }
    let mut stdin_slot = Some(io.stdin.reborrow());
    let s0 = if names_stdin(&infns[0]) {
        stdin_slot.take()
    } else {
        None
    };
    let inp = match HtsFile::open(&infns[0], s0, None, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "cat",
                format!("failed to open file '{}'", infns[0]).as_bytes(),
                Some(e.0),
            );
            return 1;
        }
    };
    match inp.format.format {
        Format::Bam => {
            if bam_cat(
                &mut cx,
                inp,
                &infns,
                h.as_ref(),
                outfn.as_deref().unwrap_or("-"),
                arg_list.as_deref(),
                no_pg,
                &mut stdin_slot,
            ) < 0
            {
                ret = 1;
            }
        }
        Format::Cram => {
            if query_ncont {
                // ledger D4: cram_query_ncont closes each file (sam_close) and then destroys
                // its index (hts_idx_destroy), which frees the index of the closed cram_fd:
                // a use after free on every run (bam_cat.c:264-265; samtools 1.25 crashes)
                cx.eprint(
                    b"[main_cat] ERROR: -q is refused: htslib 1.25 frees the index of each file \
                      after closing it, a use after free on every run (ledger D4)\n",
                );
                ret = 1;
            } else if cram_cat(
                &mut cx,
                inp,
                &infns,
                h.as_ref(),
                outfn.as_deref().unwrap_or("-"),
                &ga,
                arg_list.as_deref(),
                no_pg,
                &mut stdin_slot,
                reg.as_deref(),
                part.as_deref(),
                fast_mode,
            ) < 0
            {
                ret = 1;
            }
        }
        _ => {
            cx.eprint(b"[main_cat] ERROR: input is not BAM or CRAM\n");
            ret = 1;
        }
    }
    ret
}
