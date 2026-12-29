//! `samtools reheader` (bam_reheader.c: `bam_reheader`, `external_reheader`,
//! `main_reheader`): a BAM file with another header, its BGZF blocks after the header copied
//! as they are.
//!
//! * CRAM (`cram_reheader`): a CRAM file on standard output with the new header and the
//!   input's containers copied as stored (opaqs-hts `cram::cat::copy_all_containers`; the
//!   input's EOF container is copied and the writer adds its own, as in C). With `-i`
//!   (`cram_reheader_inplace2` / `3`) the header container of the file is rewritten in
//!   place (opaqs-hts `cram::reheader`).
//! * `-c CMD`: the header goes to a temporary file, `( CMD ) < FILE` to the platform's
//!   command interpreter, as C `popen(command, "r")` does it: `/bin/sh -c COMMAND` on Linux,
//!   `%COMSPEC% /c COMMAND` (or `cmd.exe /c COMMAND`) with the string passed as it is on
//!   Windows. The interpreter rule is from knowledge of the C runtimes (glibc `popen`,
//!   the Microsoft UCRT `_popen`), not from a source in the tree. The temporary file is
//!   made in `$TMPDIR`, else `/tmp`, else (Windows) the system's temporary folder, as C
//!   does on each platform: see `crate::util::tmp_dir` (ledger D5).
use crate::Io;
use crate::cmd::bam_sort::{Cx, Sh, add_pg_line, stringify_argv};
use crate::util::DAMAGED_CHAIN;
use opaqs_hts::bgzfio::{BgzfWriter, BlockChain};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::HFileW;
use opaqs_hts::htsfile::{Format, HtsFile, bam_hdr_read};
use opaqs_hts::log::Errno;
use opaqs_hts::samout::{OutFmt, SamOut, bam_hdr_write};
use std::cell::RefCell;
use std::io::Write;

/// `BUF_SIZE`.
const BUF_SIZE: usize = 0x10000;

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"Usage: samtools reheader [-P] in.header.sam in.bam > out.bam\n\
\x20  or  samtools reheader [-P] -i in.header.sam file.cram\n\
\x20  or  samtools reheader -c CMD in.bam\n\
\x20  or  samtools reheader -c CMD in.cram\n\
\n\
Options:\n\
\x20   -P, --no-PG         Do not generate a @PG header line.\n\
\x20   -i, --in-place      Modify the CRAM file directly, if possible.\n\
\x20                       (Defaults to outputting to stdout.)\n\
\x20   -c, --command CMD   Pass the header in SAM format to external program CMD.\n",
    );
}

/// `bam_reheader(in, h, fd, arg_list, no_pg, skip_header)`: 0 or -1.
fn bam_reheader(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    arg_list: Option<&str>,
    no_pg: bool,
    skip_header: bool,
) -> i32 {
    let stdout_ref = cx.stdout;
    let Some(bg) = inp.bgzf_mut() else {
        return -1;
    };
    if !skip_header && bam_hdr_read(bg, &mut cx.log).is_none() {
        cx.eprint(b"Couldn't read header\n");
        return -1;
    }
    // bgzf_fdopen(fileno(stdout), "w"): an hFILE on fd 1, default compression level
    let mut sh = crate::cmd::bam_sort::Sh(stdout_ref);
    let cap = crate::util::stdout_hfile_capacity();
    let hf = HFileW::shared(&mut sh, cap);
    let mut fp = BgzfWriter::new(Box::new(hf), -1);
    let r = (|| -> Result<(), bool> {
        if add_pg_line(h, arg_list, no_pg, &mut cx.log).is_err() {
            return Err(false);
        }
        if let Err(e) = bam_hdr_write(&mut fp, h) {
            let e = e.or(cx.errno);
            cx.perr_errno("reheader", b"Couldn't write header", e);
            return Err(false);
        }
        let rest = bg.block_rest().to_vec();
        if !rest.is_empty() {
            fp.write(&rest).map_err(|e| {
                cx.errno = Some(e);
                true
            })?;
            fp.flush().map_err(|e| {
                cx.errno = Some(e);
                true
            })?;
        }
        let mut buf = vec![0u8; BUF_SIZE];
        let mut chain = BlockChain::default();
        let len = loop {
            let len = bg.raw_read(&mut buf);
            if len == 0 && !chain.at_border() || len > 0 && !chain.feed(&buf[..len as usize]) {
                // ledger D17: C copies the damage and ends with 0
                cx.perr(
                    "reheader",
                    format!("the input is damaged: {DAMAGED_CHAIN}").as_bytes(),
                );
                return Err(false);
            }
            if len <= 0 {
                break len;
            }
            fp.raw_write(&buf[..len as usize]).map_err(|e| {
                cx.errno = Some(e);
                true
            })?;
        };
        if len < 0 {
            cx.eprint(b"[bam_reheader] Error reading input file\n");
            return Err(false);
        }
        Ok(())
    })();
    match r {
        Ok(()) => {
            // fp->block_offset = in->block_offset = 0; bgzf_close(fp): one more EOF block
            bg.block_offset = 0;
            if fp.close().is_err() {
                cx.eprint(b"[bam_reheader] Error closing output file\n");
                return -1;
            }
            0
        }
        Err(write_fail) => {
            if write_fail {
                let e = cx.errno;
                cx.perr_errno("reheader", b"Error writing to output file", e);
            }
            let _ = fp.close();
            -1
        }
    }
}

/// The bytes `char tmp_fn[1024 + 15]` holds before its NUL.
const TMP_FN_MAX: usize = 1024 + 15 - 1;

/// The first `max` bytes of `s` as `snprintf` keeps them, cut at the character boundary at
/// or below `max` (a name is UTF-8 text here, ledger D18; C may cut inside a character).
fn cut_at_char_boundary(s: &str, max: usize) -> &str {
    if s.len() <= max {
        return s;
    }
    let mut i = max;
    while !s.is_char_boundary(i) {
        i -= 1;
    }
    &s[..i]
}

/// `mkstemp(TEMPLATE)` for `DIR/reheaderXXXXXX`: a new file, created exclusively, under a
/// name of six letters and digits (written from knowledge of glibc's `__gen_tempname`; the
/// name is never compared).
fn mkstemp(dir: &str) -> Result<(String, std::fs::File), (String, Errno)> {
    const LETTERS: &[u8; 62] = b"abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789";
    // snprintf cuts the template at TMP_FN_MAX bytes; a template that no longer ends in
    // XXXXXX is EINVAL for mkstemp, which leaves the buffer as it is
    let template = format!("{dir}/reheaderXXXXXX");
    if template.len() > TMP_FN_MAX {
        return Err((template, Errno::Inval));
    }
    let mut v: u64 = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos() as u64)
        ^ (u64::from(std::process::id()) << 32);
    let mut last = (format!("{dir}/reheaderXXXXXX"), Errno::Exist);
    for _ in 0..62 * 62 * 62 {
        let mut name = format!("{dir}/reheader");
        let mut x = v;
        for _ in 0..6 {
            name.push(LETTERS[(x % 62) as usize] as char);
            x /= 62;
        }
        v = v
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        match std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&name)
        {
            Ok(f) => return Ok((name, f)),
            Err(e) => {
                let errno =
                    opaqs_hts::hfile::linux_open_errno(std::path::Path::new(&name), &e, true);
                if errno != Errno::Exist {
                    // mkstemp leaves the template's XXXXXX in the buffer only on EEXIST
                    // exhaustion; on other errors the last tried name is in it
                    return Err((name, errno));
                }
                last = (name, errno);
            }
        }
    }
    Err(last)
}

/// `popen(command, "r")` + reading all of it: the child's standard output and its exit
/// status as `pclose` reports it (0 = success). See the module comment for the interpreter.
fn popen_read(command: &str) -> std::io::Result<(Vec<u8>, i32)> {
    use std::process::{Command, Stdio};
    #[cfg(windows)]
    let mut cmd = {
        use std::os::windows::process::CommandExt;
        let comspec = std::env::var_os("COMSPEC").unwrap_or_else(|| "cmd.exe".into());
        let mut c = Command::new(comspec);
        c.raw_arg("/c").raw_arg(command);
        c
    };
    #[cfg(not(windows))]
    let mut cmd = {
        let mut c = Command::new("/bin/sh");
        c.arg("-c").arg(command);
        c
    };
    let out = cmd
        .stdin(Stdio::inherit())
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit())
        .output()?;
    // pclose returns the wait status; any non-zero exit (or a signal) is non-zero
    let status = out.status.code().unwrap_or(1);
    Ok((out.stdout, status))
}

/// `external_reheader(in, external)`.
fn external_reheader(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    external: &str,
) -> Option<SamHdr> {
    let Ok(ih) = inp.hdr_read(&mut cx.log) else {
        cx.eprint(
            format!(
                "[external_reheader] failed to read the header for '{}'.\n",
                inp.fn_
            )
            .as_bytes(),
        );
        return None;
    };
    let Ok(env) = crate::util::tmp_dir() else {
        cx.perr("reheader", crate::util::TMPDIR_NOT_UNICODE);
        return None;
    };
    // snprintf into 1024 + 15 bytes
    let (tmp_fn, f) = match mkstemp(&env) {
        Ok(x) => x,
        Err((name, e)) => {
            let n = cut_at_char_boundary(&name, TMP_FN_MAX);
            cx.perr_errno(
                "reheader",
                format!("fail to open temp file '{n}'").as_bytes(),
                Some(e),
            );
            return None;
        }
    };
    let h = (|| -> Option<SamHdr> {
        // hdopen(tmp_fd, "w") + hts_hopen(tmp_hf, tmp_fn, "w"): the header as SAM text
        {
            let mut f = f;
            let text = ih.sam_text_for_write().unwrap_or_default();
            if f.write_all(&text).and_then(|()| f.flush()).is_err() {
                cx.eprint(b"[external_reheader] failed to write the header to the temp file.\n");
                return None;
            }
        }
        // C writes the file name into the command as it is. On Windows the system's
        // temporary folder can hold a space (a user name), which would cut the redirection
        // in two: the name is quoted there, and only when it has one (ledger D5)
        let redirect = if cfg!(windows) && tmp_fn.contains(' ') {
            format!("\"{tmp_fn}\"")
        } else {
            tmp_fn.clone()
        };
        let command = format!("( {external} ) < {redirect}");
        let (data, status) = match popen_read(&command) {
            Ok(x) => x,
            Err(e) => {
                cx.perr_errno(
                    "reheader",
                    format!("[external_reheader] failed to run external command '{command}'.\n")
                        .as_bytes(),
                    Some(Errno::from_io(&e)),
                );
                return None;
            }
        };
        // hts_hopen(nh_hf, tmp_fn, "r"): the command's output, read as a stream
        let mut rd: &[u8] = &data;
        let src = opaqs_hts::hfile::StdinSource::Stream(&mut rd);
        let mut h = match HtsFile::open("-", Some(src), None, &mut cx.log) {
            Ok(mut nh) => {
                let h = nh.hdr_read(&mut cx.log).ok();
                let _ = nh.close();
                h
            }
            Err(_) => {
                cx.eprint(b"[external_reheader] failed to convert to samFile.\n");
                return None;
            }
        };
        if h.is_none() {
            cx.eprint(b"[external_reheader] failed to read the header from the temp file.\n");
        }
        if status != 0 {
            cx.perr(
                "reheader",
                format!("Non-zero exit code returned by command '{command}'\n").as_bytes(),
            );
            h = None;
        }
        h
    })();
    if let Err(e) = std::fs::remove_file(&tmp_fn) {
        cx.perr_errno(
            "reheader",
            format!("failed to remove the temp file '{tmp_fn}'").as_bytes(),
            Some(Errno::from_io(&e)),
        );
    }
    h
}

/// `main_reheader`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::{No, Required};
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let lopts = [
        LongOpt::new("help", No, i32::from(b'h')),
        LongOpt::new("in-place", No, i32::from(b'i')),
        LongOpt::new("no-PG", No, i32::from(b'P')),
        LongOpt::new("command", Required, i32::from(b'c')),
    ];
    let (mut inplace, mut no_pg) = (false, false);
    let mut external: Option<String> = None;
    let mut g = Getopt::new(argv, "hiPc:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        match c {
            0x50 => no_pg = true,
            0x69 => inplace = true,
            0x63 => external.clone_from(&g.optarg),
            0x68 => {
                // usage(stdout, 0): exit
                let mut sh = crate::cmd::bam_sort::Sh(&stdout_cell);
                usage(&mut sh);
                return 0;
            }
            _ => {
                // "Invalid option '%c'" with the char getopt returned
                let mut m = b"Invalid option '".to_vec();
                m.push(c as u8);
                m.extend_from_slice(b"'\n");
                cx.eprint(&m);
                usage(cx.log.err());
                return 1;
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    let n = operands.len();
    if (n != 2 || external.is_some()) && (n != 1 || external.is_none()) {
        usage(cx.log.err());
        return 1;
    }
    let permuted: Vec<String> = g.argv().to_vec();
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], &permuted));
    // argv[optind + 1] with one operand is argv[argc]: NULL, printed as "(null)"
    let second = operands.get(1).map_or("(null)", String::as_str);
    let (mut h, mut inp) = if let Some(ext) = &external {
        let mut inp = match open_rplus(&operands[0], inplace, io.stdin.reborrow(), &mut cx) {
            Ok(f) => f,
            Err(e) => {
                cx.perr_errno(
                    "reheader",
                    format!("fail to open file '{}'", operands[0]).as_bytes(),
                    Some(e),
                );
                return 1;
            }
        };
        let Some(h) = external_reheader(&mut cx, &mut inp, ext) else {
            cx.eprint(
                format!("[main_reheader] failed to read the header from '{ext}'.\n").as_bytes(),
            );
            let _ = inp.close();
            return 1;
        };
        (h, inp)
    } else {
        let h = match HtsFile::open(&operands[0], Some(io.stdin.reborrow()), None, &mut cx.log) {
            Ok(mut fph) => {
                let h = fph.hdr_read(&mut cx.log).ok();
                let _ = fph.close();
                h
            }
            Err(e) => {
                cx.perr_errno(
                    "reheader",
                    format!("fail to read the header from '{}'", operands[0]).as_bytes(),
                    Some(e.0),
                );
                return 1;
            }
        };
        let Some(h) = h else {
            // argv[1] of the permuted argument list
            let a1 = permuted.get(1).map_or("(null)", String::as_str);
            cx.eprint(
                format!("[main_reheader] failed to read the header for '{a1}'.\n").as_bytes(),
            );
            return 1;
        };
        let inp = match open_rplus(&operands[1], inplace, io.stdin.reborrow(), &mut cx) {
            Ok(f) => f,
            Err(e) => {
                cx.perr_errno(
                    "reheader",
                    format!("fail to open file '{}'", operands[1]).as_bytes(),
                    Some(e),
                );
                return 1;
            }
        };
        (h, inp)
    };
    let mut r = if inp.format.format == Format::Bam {
        if inplace {
            cx.perr(
                "reheader",
                format!("cannot reheader BAM '{second}' in-place").as_bytes(),
            );
            -1
        } else {
            bam_reheader(
                &mut cx,
                &mut inp,
                &mut h,
                arg_list.as_deref(),
                no_pg,
                external.is_some(),
            )
        }
    } else if inp.format.format == Format::Cram {
        // the file the in-place version writes: argv[optind] with -c, else argv[optind + 1]
        let target = if external.is_some() {
            &operands[0]
        } else {
            &operands[1]
        };
        if inplace {
            cram_reheader_inplace(&mut cx, &mut inp, &h, target, arg_list.as_deref(), no_pg)
        } else {
            cram_reheader(&mut cx, &mut inp, &h, arg_list.as_deref(), no_pg)
        }
    } else {
        cx.perr(
            "reheader",
            format!("input file '{second}' must be BAM or CRAM").as_bytes(),
        );
        -1
    };
    // sam_close(in): for CRAM with hts_close's "EOF marker is absent" warning
    inp.defer_eof_warning();
    if inp.close_log(&mut cx.log) != 0 {
        r = -1;
    }
    -r
}

/// `cram_reheader(in, h, arg_list, no_pg)`: a CRAM file on standard output (`hts_open("-",
/// "wc")`) of the input's version, with `h` and its PG line as header, then every container
/// left in the input copied as stored. 0 or -1.
fn cram_reheader(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    h: &SamHdr,
    arg_list: Option<&str>,
    no_pg: bool,
) -> i32 {
    let stdout_ref = cx.stdout;
    let mut sh = Sh(stdout_ref);
    let cap = crate::util::stdout_hfile_capacity();
    let Ok(mut out) = SamOut::open(
        "-",
        "wc",
        &OutFmt::default(),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) else {
        return -1;
    };
    let Some(r) = inp.cram_mut() else {
        let _ = out.close_log(&mut cx.log);
        return -1;
    };
    // Match output version number with input file.
    let vers = format!("{}.{}", r.major, r.minor);
    if let Some(w) = out.cram_mut() {
        let _ = w.apply_opt("version", &vers, &mut cx.log);
    }
    let mut cram_h = h.dup();
    let mut ret = -1;
    if add_pg_line(&mut cram_h, arg_list, no_pg, &mut cx.log).is_ok()
        && out.hdr_write_log(&cram_h, &mut cx.log).is_ok()
    {
        // cram_set_option(out, CRAM_OPT_REFERENCE, NULL) changes nothing written after it
        if let Some(w) = out.cram_mut()
            && opaqs_hts::cram::cat::copy_all_containers(r, w, &mut cx.log).is_ok()
        {
            ret = 0;
        }
    }
    if out.close_log(&mut cx.log) != 0 {
        ret = -1;
    }
    ret
}

/// `cram_reheader_inplace(fd, h, arg_list, no_pg)`: the header with its PG line written over
/// the header container of `fname` (opaqs-hts `cram::reheader::inplace`). 0, -1, or -2 when
/// the new header does not fit.
fn cram_reheader_inplace(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    h: &SamHdr,
    fname: &str,
    arg_list: Option<&str>,
    no_pg: bool,
) -> i32 {
    let Some(r) = inp.cram_mut() else {
        return -1;
    };
    if !(2..=3).contains(&r.major) {
        cx.eprint(
            format!(
                "[cram_reheader_inplace] unsupported CRAM version {}\n",
                r.major
            )
            .as_bytes(),
        );
        return -1;
    }
    let mut cram_h = h.dup();
    if add_pg_line(&mut cram_h, arg_list, no_pg, &mut cx.log).is_err() {
        return -1;
    }
    let Some(text) = cram_h.str().map(<[u8]>::to_vec) else {
        return -1;
    };
    let path = (!opaqs_hts::hfile::names_stdin(fname)).then_some(fname);
    let res = opaqs_hts::cram::reheader::inplace(r, path, &text, &mut cx.log);
    if let Some(m) = res.msg {
        cx.eprint(m.as_bytes());
    }
    res.ret
}

/// `sam_open(fn, inplace ? "r+" : "r")`. For `"r+"` the file must also open for writing
/// (`O_RDWR`); a CRAM file is then written through a second handle
/// (`cram::reheader::inplace`).
fn open_rplus<'a>(
    fname: &str,
    inplace: bool,
    stdin: opaqs_hts::hfile::StdinSource<'a>,
    cx: &mut Cx<'_, '_, '_>,
) -> Result<HtsFile<'a>, Errno> {
    if inplace && !opaqs_hts::hfile::names_stdin(fname) {
        let p = std::path::Path::new(fname);
        if let Err(e) = std::fs::OpenOptions::new().read(true).write(true).open(p) {
            let errno = opaqs_hts::hfile::linux_open_errno(p, &e, true);
            cx.log.error(
                "hts_open_format",
                format!("Failed to open file \"{fname}\" : {}", errno.strerror()),
            );
            return Err(errno);
        }
    }
    HtsFile::open(fname, Some(stdin), None, &mut cx.log).map_err(|e| e.0)
}

#[cfg(test)]
mod tests {
    use super::{TMP_FN_MAX, cut_at_char_boundary, mkstemp};
    use opaqs_hts::log::Errno;

    /// Review: a byte cut inside a character panicked.
    #[test]
    fn a_long_name_is_cut_at_the_character_boundary_below() {
        assert_eq!(cut_at_char_boundary("abc", 5), "abc");
        assert_eq!(cut_at_char_boundary("abc", 2), "ab");
        // "é" is two bytes: a cut after byte 3 of "aéé" falls inside the second one
        assert_eq!(cut_at_char_boundary("a\u{e9}\u{e9}", 4), "a\u{e9}");
        assert_eq!(cut_at_char_boundary("a\u{e9}\u{e9}", 5), "a\u{e9}\u{e9}");
        let long = format!("x/{}", "\u{e9}".repeat(600));
        let cut = cut_at_char_boundary(&long, TMP_FN_MAX);
        assert!(cut.len() <= TMP_FN_MAX && cut.len() >= TMP_FN_MAX - 1);
        assert!(long.starts_with(cut));
    }

    /// A template longer than `char tmp_fn[1039]` holds is cut by snprintf and no longer
    /// ends in XXXXXX: mkstemp fails with EINVAL and creates nothing.
    #[test]
    fn a_template_too_long_for_the_buffer_is_einval() {
        let dir = "a".repeat(TMP_FN_MAX - "/reheaderXXXXXX".len() + 1);
        let Err((name, e)) = mkstemp(&dir) else {
            panic!("a template past the buffer must fail");
        };
        assert_eq!(e, Errno::Inval);
        assert!(name.ends_with("XXXXXX"));
    }
}
