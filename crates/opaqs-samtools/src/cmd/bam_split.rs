//! `samtools split` (bam_split.c, the whole file): one output per read group (`@RG` of the
//! header) or per value of the `-d` tag, the rest to `-u`.
//!
//! * Threads (`-@`, ledger D13): accepted and ignored.
//! * CRAM input and output go through `opaqs_hts::cram` as in `view` (phases 7c and 7d).
//! * Ledger D17 (proposed): C opens an output name a second time with `O_TRUNC` when two
//!   outputs expand to the same name, when an output is the input file, when `-u` names one
//!   of them, or when a header that says `SS:unsorted:TAG:` is not sorted by the tag (a
//!   value seen again reopens its file). The second handle overwrites what the first wrote:
//!   records are lost and the exit status is 0. The port refuses such an output before it
//!   opens it: [`D17_SAME_FILE`], exit status 1.
//! * The tag-value table (`kh_c2i`) is asked only by key and by size, never iterated, so a
//!   `HashMap` stands for it.
use crate::Io;
use crate::cmd::bam_sort::{Cx, add_pg_line, auto_index, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{Bam1, bam_aux2i, bam_aux2z};
use opaqs_hts::samout::{OpenOutError, OutFmt, SamOut};
use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Write;

/// `DEFAULT_MAX_SPLIT`.
const DEFAULT_MAX_SPLIT: i64 = 100;

/// The refusal of ledger D17 (proposed) for an output that would overwrite the input or an
/// output of this run.
const D17_SAME_FILE: &str = "is the input or an output already opened in this run (samtools 1.25 overwrites it and loses records); refused";

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        format!(
            "Usage: samtools split [-u <unaccounted.bam>] [-h <unaccounted_header.sam>]\n\
\x20                     [-f <format_string>] [-v] <merged.bam>\n\
Options:\n\
\x20 -f STRING           output filename format string [\"%*_%#.%.\"]\n\
\x20 -u FILE1            put left-over reads in FILE1\n\
\x20 -h FILE2            ... and override the header with FILE2 (-u file only)\n\
\x20 -d TAG              split by TAG value. TAG value must be a string.\n\
\x20 -p NUMBER           zero-pad numbers in filenames to NUMBER digits\n\
\x20 -M,--max-split NUM  limit number of output files from -d to NUM [{DEFAULT_MAX_SPLIT}]\n\
\x20 -v                  verbose output\n\
\x20 --no-PG             do not add a PG line\n"
        )
        .as_bytes(),
    );
    sam_global_opt_help(fp, "-....@..");
    let _ = fp.write_all(
        b"\n\
Format string expansions:\n\
\x20 %%     %\n\
\x20 %*     basename\n\
\x20 %#     index (of @RG in the header, or count of TAG values seen so far)\n\
\x20 %!     @RG ID or TAG value\n\
\x20 %.     filename extension for output format\n",
    );
}

/// `parsed_opts`.
#[allow(clippy::struct_excessive_bools)]
struct Opts {
    merged_input_name: String,
    unaccounted_header_name: Option<String>,
    unaccounted_name: Option<String>,
    output_format_string: Vec<u8>,
    tag: Option<String>,
    max_split: i64,
    verbose: bool,
    no_pg: bool,
    zero_pad: usize,
    ga: GlobalArgs,
}

/// `hts_format_file_extension(&ga->out)` (`None` for `unknown_format`).
pub(crate) fn format_extension(kw: &str) -> Option<&'static str> {
    Some(match kw {
        "" => return None,
        "sam" | "sam.gz" => "sam",
        "bam" => "bam",
        "cram" => "cram",
        "vcf" => "vcf",
        "bcf" => "bcf",
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => "fq",
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => "fa",
        _ => "?",
    })
}

/// `expand_format_string`: `None` after the message.
fn expand_format_string(
    cx: &mut Cx<'_, '_, '_>,
    fmt: &[u8],
    basename: &[u8],
    tag_val: &[u8],
    file_idx: i64,
    zero_pad: usize,
    out_format: &str,
) -> Option<Vec<u8>> {
    let mut s = Vec::new();
    let fmt = &fmt[..fmt.iter().position(|&c| c == 0).unwrap_or(fmt.len())];
    let mut p = 0;
    while let Some(k) = fmt[p..].iter().position(|&c| c == b'%') {
        s.extend_from_slice(&fmt[p..p + k]);
        let next = p + k + 1;
        match fmt.get(next) {
            Some(b'%') => s.push(b'%'),
            Some(b'*') => s.extend_from_slice(basename),
            Some(b'#') => {
                // the C int file_idx, printed with kputl or "%0*d"
                let v = file_idx as i32;
                if zero_pad == 0 {
                    s.extend_from_slice(v.to_string().as_bytes());
                } else {
                    s.extend_from_slice(format!("{v:0zero_pad$}").as_bytes());
                }
            }
            Some(b'!') => s.extend_from_slice(tag_val),
            Some(b'.') => {
                s.extend_from_slice(format_extension(out_format).unwrap_or("bam").as_bytes());
            }
            None => {
                cx.perr("split", b"Trailing % in filename format string");
                return None;
            }
            Some(&c) => {
                let mut m = b"Unknown specifier %".to_vec();
                m.push(c);
                m.extend_from_slice(b" in filename format string");
                cx.perr("split", &m);
                return None;
            }
        }
        p = next + 1;
    }
    s.extend_from_slice(&fmt[p..]);
    Some(s)
}

/// The base name of the input as C cuts it: after the last `/`, before the last `.`.
fn input_base_name(name: &str) -> Vec<u8> {
    let b = name.as_bytes();
    let base = match b.iter().rposition(|&c| c == b'/') {
        Some(p) => &b[p + 1..],
        None => b,
    };
    match base.iter().rposition(|&c| c == b'.') {
        Some(p) => base[..p].to_vec(),
        None => base.to_vec(),
    }
}

fn lossy(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

/// C `strtoul(s, &end, 10)`: the value and the bytes used. Leading white space, an optional
/// sign (a minus negates in unsigned arithmetic), decimal digits; `ULONG_MAX` on overflow;
/// nothing used when there is no digit.
fn strtoul10(s: &[u8]) -> (u64, usize) {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = s.get(i) == Some(&b'-');
    if matches!(s.get(i), Some(b'+' | b'-')) {
        i += 1;
    }
    let start = i;
    let mut v: Option<u64> = Some(0);
    while i < s.len() && s[i].is_ascii_digit() {
        v = v
            .and_then(|x| x.checked_mul(10))
            .and_then(|x| x.checked_add(u64::from(s[i] - b'0')));
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    match v {
        None => (u64::MAX, i),
        Some(x) if neg => (x.wrapping_neg(), i),
        Some(x) => (x, i),
    }
}

/// An output file name made from the input's name, a read-group ID or a tag value. C takes
/// the bytes as they are; this program carries names as UTF-8 text, and a name that is not
/// UTF-8 is refused, never rewritten into another name (ledger D18: rewritten, two values
/// could fall on one name).
fn output_name(cx: &mut Cx<'_, '_, '_>, name: Vec<u8>) -> Option<String> {
    match String::from_utf8(name) {
        Ok(s) => Some(s),
        Err(e) => {
            cx.perr(
                "split",
                format!(
                    "output file name \"{}\" is not valid UTF-8, which is not supported in OpaqsRustySamtools",
                    String::from_utf8_lossy(e.as_bytes())
                )
                .as_bytes(),
            );
            None
        }
    }
}

/// `state`.
struct State<'a> {
    input: HtsFile<'a>,
    in_hdr: SamHdr,
    unacc: Option<SamOut<'a>>,
    unacc_hdr: Option<SamHdr>,
    unacc_idx_fn: Option<String>,
    output_count: usize,
    tag_vals: Vec<Option<Vec<u8>>>,
    index_file_name: Vec<Option<String>>,
    output_file_name: Vec<Option<String>>,
    output_file: Vec<Option<SamOut<'a>>>,
    output_header: Vec<Option<SamHdr>>,
    hash: HashMap<Vec<u8>, usize>,
    write_index: bool,
    sorted: bool,
    /// `static int cnt` of `prep_sam_file`.
    cnt: i64,
    /// Ledger D17: the files of this run (input first), by identity, and whether standard
    /// output is taken.
    seen: Vec<(u64, u64)>,
    stdout_used: bool,
    stdout: Option<&'a mut dyn Write>,
}

/// Why an output did not open: refused by the D17 check (message written), or the open
/// failed with this `errno`.
enum OpenFail {
    Refused,
    Errno(Option<Errno>),
}

/// Open an output as `sam_open_format(name, mode, &ga.out)`, after the D17 check.
fn open_output<'a>(
    cx: &mut Cx<'_, '_, '_>,
    st_seen: &mut Vec<(u64, u64)>,
    stdout_used: &mut bool,
    stdout: &mut Option<&'a mut dyn Write>,
    name: &str,
    fmt: &OutFmt,
) -> Result<SamOut<'a>, OpenFail> {
    let is_stdout = opaqs_hts::hfile::names_stdin(name);
    if is_stdout {
        if *stdout_used {
            cx.perr(
                "split",
                format!("output file \"{name}\" {D17_SAME_FILE}").as_bytes(),
            );
            return Err(OpenFail::Refused);
        }
    } else if crate::util::identities(name)
        .iter()
        .any(|id| st_seen.contains(id))
    {
        cx.perr(
            "split",
            format!("output file \"{name}\" {D17_SAME_FILE}").as_bytes(),
        );
        return Err(OpenFail::Refused);
    }
    let mut mode = "w".to_string();
    if let Some(m) = sam_open_mode(name) {
        mode.push_str(m);
    }
    let cap = crate::util::stdout_hfile_capacity();
    let w = if is_stdout { stdout.take() } else { None };
    match SamOut::open(name, &mode, fmt, w, cap, &mut cx.log) {
        Ok(o) => {
            if is_stdout {
                *stdout_used = true;
            } else {
                st_seen.extend(crate::util::identities(name));
            }
            Ok(o)
        }
        Err(OpenOutError::Errno(e)) => Err(OpenFail::Errno(e)),
    }
}

impl State<'_> {
    /// `cleanup_state(status, check_close)`: -1 when a close failed and it was checked.
    fn cleanup(self, cx: &mut Cx<'_, '_, '_>, check_close: bool) -> i32 {
        let mut ret = 0;
        if let Some(u) = self.unacc
            && u.close_log(&mut cx.log) < 0
            && check_close
        {
            cx.perr("split", b"Error on closing unaccounted file");
            ret = -1;
        }
        let _ = self.input.close();
        let num = if self.sorted { 1 } else { self.output_count };
        let mut files = self.output_file;
        for i in 0..num.min(files.len()) {
            if let Some(o) = files[i].take()
                && o.close_log(&mut cx.log) < 0
                && check_close
            {
                let n = self.output_file_name[i].clone().unwrap_or_default();
                cx.perr(
                    "split",
                    format!("Error on closing output file \"{n}\"").as_bytes(),
                );
                ret = -1;
            }
        }
        ret
    }

    /// `prep_sam_file`: the index of the output for `tag`, `None` where C returns `kh_end`.
    fn prep_sam_file(
        &mut self,
        cx: &mut Cx<'_, '_, '_>,
        o: &Opts,
        tag: &[u8],
        arg_list: Option<&str>,
        is_rg: bool,
    ) -> Option<usize> {
        if let Some(&i) = self.hash.get(tag) {
            return Some(i);
        }
        if !self.sorted {
            // grow_output_lists
            self.tag_vals.push(None);
            self.index_file_name.push(None);
            self.output_file_name.push(None);
            self.output_file.push(None);
            self.output_header.push(None);
        }
        let base = input_base_name(&o.merged_input_name);
        let idx = if self.sorted {
            self.cnt
        } else {
            self.hash.len() as i64
        };
        let Some(new_name) = expand_format_string(
            cx,
            &o.output_format_string,
            &base,
            tag,
            idx,
            o.zero_pad,
            &o.ga.out.format,
        ) else {
            let e = cx.errno;
            cx.perr_errno("split", b"Filename creation failed", e);
            return None;
        };
        let new_name = output_name(cx, new_name)?;
        let mut new_hdr = self.in_hdr.dup();
        if add_pg_line(&mut new_hdr, arg_list, o.no_pg, &mut cx.log).is_err() {
            let e = cx.errno;
            cx.perr_errno(
                "split",
                format!("Adding PG line to file \"{new_name}\" failed").as_bytes(),
                e,
            );
            return None;
        }
        if is_rg {
            // an RG:Z: tag without a corresponding @RG line in the header
            if new_hdr.remove_except(b"RG", None, b"", &mut cx.log) != 0 {
                let e = cx.errno;
                cx.perr_errno(
                    "split",
                    format!("Failed to remove @RG lines from file \"{new_name}\"").as_bytes(),
                    e,
                );
                return None;
            }
            if new_hdr
                .add_line(*b"RG", &[(b"ID", tag)], &mut cx.log)
                .is_err()
            {
                let e = cx.errno;
                cx.perr_errno(
                    "split",
                    format!("Failed to add @RG line to file \"{new_name}\"").as_bytes(),
                    e,
                );
                return None;
            }
        }
        let fmt = out_fmt_of(&o.ga);
        let mut f = match open_output(
            cx,
            &mut self.seen,
            &mut self.stdout_used,
            &mut self.stdout,
            &new_name,
            &fmt,
        ) {
            Ok(f) => f,
            Err(OpenFail::Refused) => return None,
            Err(OpenFail::Errno(e)) => {
                cx.perr_errno(
                    "split",
                    format!("Opening filename for writing \"{new_name}\" failed").as_bytes(),
                    e,
                );
                return None;
            }
        };
        if let Err(e) = f.hdr_write_log(&new_hdr, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno(
                "split",
                format!("Couldn't write header to \"{new_name}\"").as_bytes(),
                e,
            );
            let _ = f.close_log(&mut cx.log);
            return None;
        }
        let mut new_idx_fn = None;
        if self.write_index {
            if !auto_index(cx, &mut f, &new_name, &new_hdr) {
                let e = cx.errno;
                cx.perr_errno(
                    "split",
                    format!("Creating index file for file \"{new_name}\" failed").as_bytes(),
                    e,
                );
                let _ = f.close_log(&mut cx.log);
                return None;
            }
            new_idx_fn.clone_from(&f.fnidx);
        }
        if self.sorted && !self.hash.is_empty() {
            // sorted by tag: close the file in use, the new one takes its place
            if self.write_index
                && let Some(prev) = self.output_file[0].as_mut()
                && let Err(e) = prev.idx_save(&mut cx.log)
            {
                let e = e.or(cx.errno);
                let n = self.index_file_name[0].clone().unwrap_or_default();
                cx.perr_errno(
                    "split",
                    format!("writing index \"{n}\" failed").as_bytes(),
                    e,
                );
                // C returns `false` (0) as the hash iterator here; refused (ledger D4)
                let _ = f.close_log(&mut cx.log);
                return None;
            }
            let done = self.output_file_name[0].take().unwrap_or_default();
            self.index_file_name[0] = None;
            self.output_header[0] = None;
            if let Some(prev) = self.output_file[0].take()
                && prev.close_log(&mut cx.log) < 0
            {
                // C does not look at the result of this close (ledger D17)
                cx.perr(
                    "split",
                    format!("Error on closing output file \"{done}\"").as_bytes(),
                );
                let _ = f.close_log(&mut cx.log);
                return None;
            }
            if let Some(t) = self.tag_vals[0].take() {
                self.hash.remove(&t);
            }
        }
        let k = self.output_count;
        self.hash.insert(tag.to_vec(), k);
        self.tag_vals[k] = Some(tag.to_vec());
        self.index_file_name[k] = new_idx_fn;
        self.output_file_name[k] = Some(new_name);
        self.output_file[k] = Some(f);
        self.output_header[k] = Some(new_hdr);
        if self.sorted {
            self.cnt += 1;
        } else {
            self.output_count += 1;
        }
        Some(k)
    }
}

/// `count_RG`: the `@RG` IDs, `None` after the message.
fn count_rg(cx: &mut Cx<'_, '_, '_>, hdr: &mut SamHdr) -> Option<Vec<Vec<u8>>> {
    let Ok(n) = hdr.count_lines(b"RG", &mut cx.log) else {
        cx.perr("split", b"Failed to get @RG IDs");
        return None;
    };
    let mut names = Vec::with_capacity(n);
    for i in 0..n {
        match hdr.find_tag_pos(b"RG", i as i32, b"ID", &mut cx.log) {
            Ok(Some(v)) => names.push(v),
            _ => {
                let e = cx.errno;
                cx.perr_errno("split", b"Failed to get @RG IDs", e);
                return None;
            }
        }
    }
    Some(names)
}

/// `header_compatible`.
fn header_compatible(cx: &mut Cx<'_, '_, '_>, h1: &SamHdr, h2: &SamHdr) -> bool {
    if h1.nref() != h2.nref() {
        cx.perr(
            "split",
            b"Unaccounted header contains wrong number of references",
        );
        return false;
    }
    for n in 0..h1.nref() {
        if h1.tid2len(n as i32) != h2.tid2len(n as i32) {
            let name = h2
                .tid2name(n as i32)
                .map_or_else(|| "(null)".to_string(), lossy);
            cx.perr(
                "split",
                format!(
                    "Unaccounted header reference {} \"{name}\" is not the same length as in the input file",
                    n + 1
                )
                .as_bytes(),
            );
            return false;
        }
    }
    true
}

/// `init`: `None` after the message (what was opened is closed).
fn init<'a>(
    cx: &mut Cx<'_, '_, '_>,
    o: &mut Opts,
    arg_list: Option<&str>,
    stdin: opaqs_hts::hfile::StdinSource<'a>,
    stdout: &'a mut dyn Write,
) -> Option<State<'a>> {
    let mut input = match sam_open_in(&o.merged_input_name, &o.ga, stdin, &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "split",
                format!("Could not open \"{}\"", o.merged_input_name).as_bytes(),
                Some(e),
            );
            return None;
        }
    };
    let Ok(mut in_hdr) = input.hdr_read(&mut cx.log) else {
        cx.perr(
            "split",
            format!("Could not read header from \"{}\"", o.merged_input_name).as_bytes(),
        );
        let _ = input.close();
        return None;
    };
    // what the header read left in errno (ESPIPE: bgzf_check_EOF of a BAM read from a pipe)
    // reaches later print_error_errno lines, as in `sort`
    if let Some(e) = input.errno() {
        cx.errno = Some(e);
    }
    // sorted by the tag? then the files are made one after the other
    let ss_req = {
        let mut s = format!("unsorted:{}:", o.tag.as_deref().unwrap_or("RG")).into_bytes();
        s.truncate(31);
        s
    };
    let sorted = in_hdr
        .find_tag_id(b"HD", b"", b"", b"SS", &mut cx.log)
        .is_some_and(|ss| ss.starts_with(&ss_req));
    let seen: Vec<(u64, u64)> = opaqs_hts::hfile::name_identity(&o.merged_input_name)
        .into_iter()
        .collect();
    let mut st = State {
        input,
        in_hdr: SamHdr::new(),
        unacc: None,
        unacc_hdr: None,
        unacc_idx_fn: None,
        output_count: 0,
        tag_vals: Vec::new(),
        index_file_name: Vec::new(),
        output_file_name: Vec::new(),
        output_file: Vec::new(),
        output_header: Vec::new(),
        hash: HashMap::new(),
        write_index: o.ga.write_index,
        sorted,
        cnt: 0,
        seen,
        stdout_used: false,
        stdout: Some(stdout),
    };
    let fmt = out_fmt_of(&o.ga);
    if let Some(un) = o.unaccounted_name.clone() {
        let uh = if let Some(hn) = o.unaccounted_header_name.clone() {
            let mut hl = match sam_open_in(
                &hn,
                &o.ga,
                opaqs_hts::hfile::StdinSource::Closed,
                &mut cx.log,
            ) {
                Ok(f) => f,
                Err(e) => {
                    cx.perr_errno(
                        "split",
                        format!("Could not open unaccounted header file \"{hn}\"").as_bytes(),
                        Some(e),
                    );
                    st.in_hdr = in_hdr;
                    st.cleanup(cx, false);
                    return None;
                }
            };
            let Ok(h) = hl.hdr_read(&mut cx.log) else {
                cx.perr(
                    "split",
                    format!("Could not read header from \"{hn}\"").as_bytes(),
                );
                st.cleanup(cx, false);
                let _ = hl.close();
                return None;
            };
            let _ = hl.close();
            if !header_compatible(cx, &in_hdr, &h) {
                st.cleanup(cx, false);
                return None;
            }
            h
        } else {
            let mut h = in_hdr.dup();
            if add_pg_line(&mut h, arg_list, o.no_pg, &mut cx.log).is_err() {
                cx.perr(
                    "split",
                    format!("Could not rewrite header for \"{un}\"").as_bytes(),
                );
                st.cleanup(cx, false);
                return None;
            }
            h
        };
        st.unacc_hdr = Some(uh);
        match open_output(
            cx,
            &mut st.seen,
            &mut st.stdout_used,
            &mut st.stdout,
            &un,
            &fmt,
        ) {
            Ok(f) => st.unacc = Some(f),
            Err(e) => {
                if let OpenFail::Errno(e) = e {
                    cx.perr_errno(
                        "split",
                        format!("Could not open unaccounted output file \"{un}\"").as_bytes(),
                        e,
                    );
                }
                st.cleanup(cx, false);
                return None;
            }
        }
    }
    let is_rg = o.tag.as_deref().is_none_or(|t| t == "RG");
    if is_rg && !st.sorted {
        // not sorted: the RG IDs of the header
        let Some(names) = count_rg(cx, &mut in_hdr) else {
            st.cleanup(cx, false);
            return None;
        };
        st.output_count = names.len();
        if o.verbose {
            cx.eprint(format!("@RG's found {}\n", st.output_count).as_bytes());
        }
        st.tag_vals = names.into_iter().map(Some).collect();
    }
    let num = st.output_count.max(1);
    st.index_file_name = vec![None; num];
    st.output_file_name = vec![None; num];
    st.output_file = (0..num).map(|_| None).collect();
    st.output_header = vec![None; num];
    if st.sorted {
        st.tag_vals = vec![None];
    } else if st.tag_vals.len() < num {
        st.tag_vals.resize(num, None);
    }
    st.in_hdr = in_hdr;
    if !is_rg || st.sorted {
        return Some(st);
    }
    // adjust max_split if too small for the read-groups listed in the header
    if o.max_split < st.output_count as i64 {
        o.max_split = st.output_count as i64;
    }
    let base = input_base_name(&o.merged_input_name);
    for i in 0..st.output_count {
        let tv = st.tag_vals[i].clone().unwrap_or_default();
        let Some(name) = expand_format_string(
            cx,
            &o.output_format_string,
            &base,
            &tv,
            i as i64,
            o.zero_pad,
            &o.ga.out.format,
        ) else {
            st.cleanup(cx, false);
            return None;
        };
        let Some(name) = output_name(cx, name) else {
            st.cleanup(cx, false);
            return None;
        };
        st.output_file_name[i] = Some(name.clone());
        match open_output(
            cx,
            &mut st.seen,
            &mut st.stdout_used,
            &mut st.stdout,
            &name,
            &fmt,
        ) {
            Ok(f) => st.output_file[i] = Some(f),
            Err(e) => {
                if let OpenFail::Errno(e) = e {
                    cx.perr_errno("split", format!("Could not open \"{name}\"").as_bytes(), e);
                }
                st.cleanup(cx, false);
                return None;
            }
        }
        // record index in hash (a repeated ID keeps the first entry's value updated)
        st.hash.insert(tv.clone(), i);
        let mut h = st.in_hdr.dup();
        if h.remove_except(b"RG", Some(b"ID"), &tv, &mut cx.log) != 0
            || add_pg_line(&mut h, arg_list, o.no_pg, &mut cx.log).is_err()
        {
            cx.perr(
                "split",
                format!("Could not rewrite header for \"{name}\"").as_bytes(),
            );
            st.cleanup(cx, false);
            return None;
        }
        st.output_header[i] = Some(h);
    }
    Some(st)
}

/// `split`: true when every record went somewhere.
fn split(cx: &mut Cx<'_, '_, '_>, st: &mut State<'_>, o: &Opts, arg_list: Option<&str>) -> bool {
    let is_rg = o.tag.as_deref().is_none_or(|t| t == "RG");
    if let (Some(u), Some(uh)) = (st.unacc.as_mut(), st.unacc_hdr.as_ref()) {
        if let Err(e) = u.hdr_write_log(uh, &mut cx.log) {
            let e = e.or(cx.errno);
            cx.perr_errno("split", b"Could not write output file header", e);
            return false;
        }
        if o.ga.write_index {
            let un = o.unaccounted_name.clone().unwrap_or_default();
            if !auto_index(cx, u, &un, uh) {
                let e = cx.errno;
                cx.perr_errno(
                    "split",
                    format!("Creating index file for file \"{un}\" failed").as_bytes(),
                    e,
                );
                return false;
            }
            st.unacc_idx_fn = u.fnidx.clone();
        }
    }
    let mut b = Bam1::default();
    // read the first record
    let mut have = true;
    let r = st.input.read1(&mut st.in_hdr, &mut b, &mut cx.log);
    cx.note_read(&mut st.input);
    if r < 0 {
        have = false;
        if r < -1 {
            cx.perr("split", b"Could not read first input record");
            return false;
        }
    }
    if is_rg && !st.sorted {
        for i in 0..st.output_count {
            let name = st.output_file_name[i].clone().unwrap_or_default();
            let (Some(f), Some(h)) = (st.output_file[i].as_mut(), st.output_header[i].as_ref())
            else {
                continue;
            };
            if let Err(e) = f.hdr_write_log(h, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno(
                    "split",
                    format!("Could not write file header to \"{name}\"").as_bytes(),
                    e,
                );
                return false;
            }
            if st.write_index {
                if !auto_index(cx, f, &name, h) {
                    let e = cx.errno;
                    cx.perr_errno(
                        "split",
                        format!("Could not create index for file \"{name}\"").as_bytes(),
                        e,
                    );
                    return false;
                }
                st.index_file_name[i].clone_from(&f.fnidx);
            }
        }
    }
    let tagname: [u8; 2] = if is_rg {
        *b"RG"
    } else {
        let t = o.tag.as_deref().unwrap_or("").as_bytes();
        let t0 = t.first().copied().unwrap_or(0);
        [
            t0,
            if t0 != 0 {
                t.get(1).copied().unwrap_or(0)
            } else {
                0
            },
        ]
    };
    while have {
        // the tag of the read, and the output it goes to
        let tag = cx.aux_get(&b, tagname);
        let mut val: Option<Vec<u8>> = None;
        let mut new_rg_file = false;
        if let Some(s) = tag {
            match b.data[s] {
                b'Z' | b'H' => val = bam_aux2z(&b.data, s).map(<[u8]>::to_vec),
                b'c' | b'C' | b's' | b'S' | b'i' | b'I' => {
                    let v = bam_aux2i(&b.data, s);
                    let txt = if o.zero_pad == 0 {
                        v.to_string()
                    } else {
                        let w = if v < 0 { o.zero_pad + 1 } else { o.zero_pad };
                        format!("{v:0w$}")
                    };
                    val = Some(txt.into_bytes());
                }
                _ => {}
            }
        }
        let mut found = val.as_ref().and_then(|v| st.hash.get(v).copied());
        if let Some(v) = &val
            && st.sorted
            && o.tag.is_none()
            && found.is_none()
        {
            // new RG, implicit tag: a new file only when the header lists it
            new_rg_file = st
                .in_hdr
                .find_tag_id(b"RG", b"ID", v, b"ID", &mut cx.log)
                .is_some();
        }
        if let Some(v) = &val
            && (st.output_count as i64) < o.max_split
            && found.is_none()
            && (o.tag.is_some() || new_rg_file)
        {
            let v = v.clone();
            match st.prep_sam_file(cx, o, &v, arg_list, is_rg) {
                Some(k) => found = Some(k),
                None => {
                    let z = tag
                        .and_then(|s| bam_aux2z(&b.data, s))
                        .map_or_else(|| "(null)".to_string(), lossy);
                    cx.perr(
                        "split",
                        format!(
                            "Could not create output file for tag \"{}:{z}\"",
                            o.tag.as_deref().unwrap_or("(null)")
                        )
                        .as_bytes(),
                    );
                    return false;
                }
            }
        }
        if let Some(k) = found {
            let name = st.output_file_name[k].clone().unwrap_or_default();
            let (Some(f), Some(h)) = (st.output_file[k].as_mut(), st.output_header[k].as_ref())
            else {
                return false;
            };
            if let Err(e) = f.write1(h, &b, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno(
                    "split",
                    format!("Could not write to \"{name}\"").as_bytes(),
                    e,
                );
                return false;
            }
        } else if let (Some(u), Some(uh)) = (st.unacc.as_mut(), st.unacc_hdr.as_ref()) {
            if let Err(e) = u.write1(uh, &b, &mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno("split", b"Could not write to unaccounted output file", e);
                return false;
            }
        } else {
            let q = lossy(b.qname());
            if let Some(s) = tag {
                let z = bam_aux2z(&b.data, s).map_or_else(|| "(null)".to_string(), lossy);
                cx.eprint(format!("Read \"{q}\" with unaccounted for tag \"{z}\".\n").as_bytes());
            } else {
                let t = if is_rg {
                    "RG".to_string()
                } else {
                    o.tag.clone().unwrap_or_default()
                };
                cx.eprint(format!("Read \"{q}\" has no {t} tag.\n").as_bytes());
            }
            return false;
        }
        // the next one
        let r = st.input.read1(&mut st.in_hdr, &mut b, &mut cx.log);
        cx.note_read(&mut st.input);
        if r < 0 {
            have = false;
            if r < -1 {
                cx.perr("split", b"Could not read input record");
                return false;
            }
        }
    }
    if st.write_index {
        let num = if st.sorted { 1 } else { st.output_count };
        for i in 0..num {
            let n = st.index_file_name[i].clone().unwrap_or_default();
            let Some(f) = st.output_file[i].as_mut() else {
                // sorted by the tag and no record had one: C calls sam_idx_save(NULL) and
                // crashes (ledger D4, proposed)
                cx.perr(
                    "split",
                    b"--write-index: there is no output to index (samtools 1.25 crashes here); refused",
                );
                return false;
            };
            if let Err(e) = f.idx_save(&mut cx.log) {
                let e = e.or(cx.errno);
                cx.perr_errno(
                    "split",
                    format!("writing index \"{n}\" failed").as_bytes(),
                    e,
                );
                return false;
            }
        }
        if let Some(u) = st.unacc.as_mut()
            && let Err(e) = u.idx_save(&mut cx.log)
        {
            let e = e.or(cx.errno);
            let n = st
                .unacc_idx_fn
                .clone()
                .unwrap_or_else(|| "(null)".to_string());
            cx.perr_errno(
                "split",
                format!("writing index \"{n}\" failed").as_bytes(),
                e,
            );
            return false;
        }
    }
    true
}

/// `parse_args`: `Err(exit status)` when there is nothing to run.
fn parse_args(
    cx: &mut Cx<'_, '_, '_>,
    argv: &[String],
    stdout_cell: &RefCell<&mut dyn Write>,
    posixly: bool,
) -> Result<(Opts, Vec<String>), i32> {
    use HasArg::Required;
    if argv.len() == 1 {
        let mut sh = crate::cmd::bam_sort::Sh(stdout_cell);
        usage(&mut sh);
        return Err(1);
    }
    let mut lopts = global_lopts([b'-', 0, 0, 0, 0, b'@']);
    lopts.extend([
        LongOpt::new("no-PG", HasArg::No, 1),
        LongOpt::new("max-split", Required, i32::from(b'M')),
        LongOpt::new("zero-pad", Required, i32::from(b'p')),
    ]);
    let mut o = Opts {
        merged_input_name: String::new(),
        unaccounted_header_name: None,
        unaccounted_name: None,
        output_format_string: Vec::new(),
        tag: None,
        max_split: DEFAULT_MAX_SPLIT,
        verbose: false,
        no_pg: false,
        zero_pad: 0,
        ga: GlobalArgs::default(),
    };
    let mut default_format: &[u8] = b"%*_%#.%.";
    let mut fmt: Option<Vec<u8>> = None;
    let mut g = Getopt::new(argv, "vf:h:u:d:M:p:@:", &lopts, posixly);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone().unwrap_or_default();
        match c {
            0x66 => fmt = Some(oa.into_bytes()),
            0x68 => o.unaccounted_header_name = Some(oa),
            0x76 => o.verbose = true,
            0x75 => o.unaccounted_name = Some(oa),
            0x64 => {
                o.tag = Some(oa);
                default_format = b"%*_%!.%.";
            }
            0x4d => {
                // strtol(optarg, &end, 10): the whole string, not 0
                let (v, used) = opaqs_hts::record::strtol(oa.as_bytes(), 10);
                if oa.is_empty() || used != oa.len() || v == 0 {
                    cx.perr("split", format!("Invalid -M argument: \"{oa}\"").as_bytes());
                    return Err(1);
                }
                o.max_split = if v < 0 { i64::MAX } else { v };
            }
            0x70 => {
                // strtoul(optarg, &end, 10) <= 20: base 10, so "08" and "010" are 8 and 10
                // and "0x5" is invalid
                let (v, used) = strtoul10(oa.as_bytes());
                if oa.is_empty() || used != oa.len() || v > 20 {
                    cx.perr("split", format!("Invalid -p argument: \"{oa}\"").as_bytes());
                    return Err(1);
                }
                o.zero_pad = v as usize;
            }
            1 => o.no_pg = true,
            0x3f => {
                let mut sh = crate::cmd::bam_sort::Sh(stdout_cell);
                usage(&mut sh);
                return Err(1);
            }
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut o.ga, &mut cx.log) != 0
                {
                    let mut sh = crate::cmd::bam_sort::Sh(stdout_cell);
                    usage(&mut sh);
                    return Err(1);
                }
            }
        }
    }
    o.output_format_string = fmt.unwrap_or_else(|| default_format.to_vec());
    let operands = g.operands().to_vec();
    if operands.len() != 1 {
        cx.perr(
            "split",
            format!("Invalid number of arguments: {}", operands.len()).as_bytes(),
        );
        usage(cx.log.err());
        return Err(1);
    }
    o.merged_input_name.clone_from(&operands[0]);
    Ok((o, g.argv().to_vec()))
}

/// `main_split`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let (mut o, permuted) = match parse_args(&mut cx, argv, &stdout_cell, io.posixly_correct) {
        Ok(x) => x,
        Err(r) => return r,
    };
    let arg_list = (!o.no_pg).then(|| stringify_argv(&args[0], &permuted));
    let mut sh = crate::cmd::bam_sort::Sh(&stdout_cell);
    let Some(mut st) = init(
        &mut cx,
        &mut o,
        arg_list.as_deref(),
        io.stdin.reborrow(),
        &mut sh,
    ) else {
        return 1;
    };
    if !split(&mut cx, &mut st, &o, arg_list.as_deref()) {
        st.cleanup(&mut cx, false);
        return 1;
    }
    i32::from(st.cleanup(&mut cx, true) != 0)
}
