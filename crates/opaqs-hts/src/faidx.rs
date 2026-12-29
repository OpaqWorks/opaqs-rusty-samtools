//! htslib 1.25 `faidx.c` (with the `.gzi` functions of `bgzf.c` and `hts_parse_region` /
//! `hts_parse_decimal` of `hts.c`), ported function for function: building `.fai` /
//! `.gzi` (`fai_build3`), loading them (`fai_load3_format`, creating them when missing),
//! region parsing and fetching (`fai_fetch64`, `fai_fetchqual64`, `fai_line_length`).
//!
//! C's global `errno` is part of several messages (`strerror(errno)` after a call that may
//! not have set it), so it travels explicitly: every function takes `en`, the `errno` as
//! the C code would have it at that point (`None` = 0, printed by glibc as "Success").
use crate::bgzfio::{BgzfReader, BgzfWriter, Gzi};
use crate::hfile::{HFile, StdinSource};
use crate::log::{Errno, Log};
use std::collections::HashMap;

/// `HTS_POS_MAX`.
pub const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;
/// `HTS_PARSE_THOUSANDS_SEP`.
pub const HTS_PARSE_THOUSANDS_SEP: i32 = 1;
/// `HTS_PARSE_ONE_COORD`.
pub const HTS_PARSE_ONE_COORD: i32 = 2;
/// `HTS_PARSE_LIST`.
pub const HTS_PARSE_LIST: i32 = 4;

/// `strerror(errno)` with glibc's text for 0.
pub fn strerror(e: Option<Errno>) -> String {
    e.map_or_else(|| "Success".to_string(), Errno::strerror)
}

/// `enum fai_format_options`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaiFormat {
    None,
    Fasta,
    Fastq,
}

/// `faidx1_t`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Faidx1 {
    pub id: usize,
    pub line_extra: u32,
    pub line_blen: u64,
    pub len: u64,
    pub seq_offset: u64,
    pub qual_offset: u64,
}

/// The name table of a `faidx_t`: names in insertion order and the hash by name.
#[derive(Debug, Clone)]
pub struct FaiIndex {
    pub names: Vec<Vec<u8>>,
    pub hash: HashMap<Vec<u8>, Faidx1>,
    pub format: FaiFormat,
}

/// A C string: the bytes before the first NUL.
fn cstr(b: &[u8]) -> &[u8] {
    &b[..b.iter().position(|&c| c == 0).unwrap_or(b.len())]
}

/// C `isspace` in the C locale.
fn isspace(c: i32) -> bool {
    matches!(c, 0x20 | 0x09..=0x0d)
}

/// faidx.c's `isgraph_`.
fn isgraph(c: i32) -> bool {
    c > i32::from(b' ') && c <= i32::from(b'~')
}

impl FaiIndex {
    fn new() -> Self {
        Self {
            names: Vec::new(),
            hash: HashMap::new(),
            format: FaiFormat::None,
        }
    }

    /// `fai_insert_index`.
    #[allow(clippy::too_many_arguments)]
    fn insert(
        &mut self,
        name: &[u8],
        len: u64,
        line_len: u64,
        line_blen: u64,
        seq_offset: u64,
        qual_offset: u64,
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let name = cstr(name);
        let max = HTS_POS_MAX as u64;
        if line_len > max || line_blen > max {
            log.error("fai_insert_index", "Malformed line: length out of bounds");
            return Err(());
        }
        if line_len < line_blen {
            log.error(
                "fai_insert_index",
                format!("Malformed line: width ({line_len}) less than base count ({line_blen})"),
            );
            return Err(());
        }
        if line_len - line_blen > u64::from(u32::MAX) {
            log.error(
                "fai_insert_index",
                format!(
                    "Malformed line: difference between width ({line_len}) and base count ({line_blen}) too large"
                ),
            );
            return Err(());
        }
        if self.hash.contains_key(name) {
            let mut m = b"Ignoring duplicate sequence \"".to_vec();
            m.extend_from_slice(name);
            m.extend_from_slice(format!("\" at byte offset {seq_offset}").as_bytes());
            log.warning("fai_insert_index", m);
            return Ok(());
        }
        let v = Faidx1 {
            id: self.names.len(),
            line_extra: (line_len - line_blen) as u32,
            line_blen,
            len,
            seq_offset,
            qual_offset,
        };
        self.names.push(name.to_vec());
        self.hash.insert(name.to_vec(), v);
        Ok(())
    }

    /// `fai_name2id`.
    pub fn name2id(&self, name: &[u8]) -> i32 {
        self.hash.get(name).map_or(-1, |v| v.id as i32)
    }

    /// `fai_save`: the text of the `.fai`.
    pub fn save_text(&self) -> Vec<u8> {
        let mut o = Vec::new();
        for n in &self.names {
            let x = self.hash[n];
            o.extend_from_slice(n);
            if self.format == FaiFormat::Fasta {
                o.extend_from_slice(
                    format!(
                        "\t{}\t{}\t{}\t{}\n",
                        x.len,
                        x.seq_offset,
                        x.line_blen,
                        x.line_blen + u64::from(x.line_extra)
                    )
                    .as_bytes(),
                );
            } else {
                o.extend_from_slice(
                    format!(
                        "\t{}\t{}\t{}\t{}\t{}\n",
                        x.len,
                        x.seq_offset,
                        x.line_blen,
                        x.line_blen + u64::from(x.line_extra),
                        x.qual_offset
                    )
                    .as_bytes(),
                );
            }
        }
        o
    }
}

/// The rest of a sequence or quality line in `rest`, the bytes a block still has: how many
/// bytes to take (up to and with the newline when `rest` has it, the third value; never the
/// last byte of the block), and how many of them are printable (`isgraph`). `line_len`: the
/// length the lines have had so far, newline included.
fn line_part(rest: &[u8], line_len: u64) -> (usize, u64, bool) {
    let Some((_, rest)) = rest.split_last() else {
        return (0, 0, false);
    };
    let graphs = |s: &[u8]| -> u64 {
        s.chunks(255)
            .map(|s| {
                let n: u8 = s.iter().map(|&b| u8::from(b.wrapping_sub(0x21) < 94)).sum();
                u64::from(n)
            })
            .sum()
    };
    // (all of them, without a jump out: many at a time)
    let nl = |s: &[u8]| s.iter().fold(0, |any, &b| any | u8::from(b == b'\n')) != 0;
    // the first byte of the line is not in `rest`
    let expected = usize::try_from(line_len).unwrap_or(0).wrapping_sub(2);
    let end = if rest.get(expected) == Some(&b'\n') && !nl(&rest[..expected]) {
        Some(expected)
    } else {
        rest.iter().position(|&b| b == b'\n')
    };
    match end {
        Some(i) => (i + 1, graphs(&rest[..i]), true),
        None => (rest.len(), graphs(rest), false),
    }
}

/// `fai_build_core(bgzf)`.
pub fn fai_build_core(bgzf: &mut BgzfReader<'_>, log: &mut Log<'_>) -> Option<FaiIndex> {
    #[derive(PartialEq, Eq, Clone, Copy)]
    enum St {
        OutRead,
        InName,
        InSeq,
        SeqEnd,
        InQual,
    }
    let mut idx = FaiIndex::new();
    let mut name: Vec<u8> = Vec::new();
    let mut state = St::OutRead;
    let mut read_done = false;
    let mut line_num: i32 = 1;
    let (mut seq_offset, mut qual_offset, mut seq_len, mut qual_len) = (0u64, 0u64, 0u64, 0u64);
    let (mut char_len, mut line_len) = (0u64, 0u64);
    let nl = i32::from(b'\n');
    let mut c = bgzf.getc(log);
    while c >= 0 {
        // `continue` in the C switch re-reads at the loop head; every path below sets `c`
        // to the next byte to look at
        match state {
            St::OutRead => {
                match u8::try_from(c).unwrap_or(0) {
                    b'>' => {
                        if idx.format == FaiFormat::Fastq {
                            log.error(
                                "fai_build_core",
                                format!("Found '>' in a FASTQ file, error at line {line_num}"),
                            );
                            return None;
                        }
                        idx.format = FaiFormat::Fasta;
                        state = St::InName;
                    }
                    b'@' => {
                        if idx.format == FaiFormat::Fasta {
                            log.error(
                                "fai_build_core",
                                format!("Found '@' in a FASTA file, error at line {line_num}"),
                            );
                            return None;
                        }
                        idx.format = FaiFormat::Fastq;
                        state = St::InName;
                    }
                    b'\r' => {
                        // blank line with cr-lf ending?
                        if bgzf.getc(log) == nl {
                            line_num = line_num.wrapping_add(1);
                        } else {
                            log.error(
                                "fai_build_core",
                                format!(
                                    "Format error, carriage return not followed by new line at line {line_num}"
                                ),
                            );
                            return None;
                        }
                    }
                    b'\n' => line_num = line_num.wrapping_add(1),
                    _ => {
                        let mut m = b"Format error, unexpected ".to_vec();
                        // isprint(c) in the C locale
                        if (0x20..0x7f).contains(&c) {
                            m.push(b'"');
                            m.push(c as u8);
                            m.push(b'"');
                        } else {
                            m.extend_from_slice(b"character");
                        }
                        m.extend_from_slice(format!(" at line {line_num}").as_bytes());
                        log.error("fai_build_core", m);
                        return None;
                    }
                }
                c = bgzf.getc(log);
            }
            St::InName => {
                if read_done {
                    idx.insert(
                        &name,
                        seq_len,
                        line_len,
                        char_len,
                        seq_offset,
                        qual_offset,
                        log,
                    )
                    .ok()?;
                    read_done = false;
                }
                name.clear();
                loop {
                    if !isspace(c) {
                        name.push(c as u8);
                    } else if !name.is_empty() || c == nl {
                        break;
                    }
                    c = bgzf.getc(log);
                    if c < 0 {
                        break;
                    }
                }
                if c < 0 {
                    let mut m = b"The last entry '".to_vec();
                    m.extend_from_slice(cstr(&name));
                    m.extend_from_slice(format!("' has no sequence at line {line_num}").as_bytes());
                    log.error("fai_build_core", m);
                    return None;
                }
                // read the rest of the line if necessary
                if c != nl {
                    loop {
                        c = bgzf.getc(log);
                        if c < 0 || c == nl {
                            break;
                        }
                    }
                }
                state = St::InSeq;
                seq_len = 0;
                qual_len = 0;
                char_len = 0;
                line_len = 0;
                seq_offset = bgzf.utell();
                line_num = line_num.wrapping_add(1);
                c = bgzf.getc(log);
            }
            St::InSeq | St::InQual | St::SeqEnd => {
                if state == St::SeqEnd {
                    if c == i32::from(b'+') {
                        state = St::InQual;
                        loop {
                            c = bgzf.getc(log);
                            if c < 0 || c == nl {
                                break;
                            }
                        }
                        qual_offset = bgzf.utell();
                        line_num = line_num.wrapping_add(1);
                    } else {
                        let mut m = b"Format error, expecting '+', got '".to_vec();
                        m.push(c as u8);
                        m.extend_from_slice(format!("' at line {line_num}").as_bytes());
                        log.error("fai_build_core", m);
                        return None;
                    }
                    c = bgzf.getc(log);
                    continue;
                }
                if state == St::InSeq {
                    if idx.format == FaiFormat::Fasta {
                        if c == nl {
                            state = St::OutRead;
                            line_num = line_num.wrapping_add(1);
                            c = bgzf.getc(log);
                            continue;
                        } else if c == i32::from(b'>') {
                            state = St::InName;
                            c = bgzf.getc(log);
                            continue;
                        }
                    } else if idx.format == FaiFormat::Fastq {
                        if c == i32::from(b'+') {
                            state = St::InQual;
                            loop {
                                c = bgzf.getc(log);
                                if c < 0 || c == nl {
                                    break;
                                }
                            }
                            qual_offset = bgzf.utell();
                            line_num = line_num.wrapping_add(1);
                            c = bgzf.getc(log);
                            continue;
                        } else if c == nl {
                            let mut m = b"Inlined empty line is not allowed in sequence '".to_vec();
                            m.extend_from_slice(cstr(&name));
                            m.extend_from_slice(format!("' at line {line_num}").as_bytes());
                            log.error("fai_build_core", m);
                            return None;
                        }
                    }
                } else {
                    // IN_QUAL
                    if c == nl {
                        if !read_done {
                            let mut m =
                                b"Inlined empty line is not allowed in quality of sequence '"
                                    .to_vec();
                            m.extend_from_slice(cstr(&name));
                            m.extend_from_slice(format!("' at line {line_num}").as_bytes());
                            log.error("fai_build_core", m);
                            return None;
                        }
                        state = St::OutRead;
                        line_num = line_num.wrapping_add(1);
                        c = bgzf.getc(log);
                        continue;
                    } else if c == i32::from(b'@') && read_done {
                        state = St::InName;
                        c = bgzf.getc(log);
                        continue;
                    }
                }
                let mut ll: u64 = 0;
                let mut cl: u64 = 0;
                if state == St::InSeq && idx.format == FaiFormat::Fasta {
                    read_done = true;
                }
                loop {
                    ll += 1;
                    if isgraph(c) {
                        cl += 1;
                    }
                    // what the block at hand has of the line, all but the last byte of the
                    // block, which getc takes
                    let (n, graph, end) = line_part(bgzf.block_rest(), line_len);
                    if n > 0 {
                        ll += (n - usize::from(end)) as u64;
                        cl += graph;
                        let _ = bgzf.read_in_block(n);
                        if end {
                            break;
                        }
                    }
                    c = bgzf.getc(log);
                    if c < 0 || c == nl {
                        break;
                    }
                }
                ll += 1;
                if state == St::InSeq {
                    seq_len += cl;
                    if line_len == 0 {
                        line_len = ll;
                        char_len = cl;
                    } else if line_len > ll {
                        state = if idx.format == FaiFormat::Fasta {
                            St::OutRead
                        } else {
                            St::SeqEnd
                        };
                    } else if line_len < ll {
                        let mut m = b"Different line length in sequence '".to_vec();
                        m.extend_from_slice(cstr(&name));
                        m.extend_from_slice(format!("' at line {line_num}").as_bytes());
                        log.error("fai_build_core", m);
                        return None;
                    }
                } else {
                    qual_len += cl;
                    let err = |m: &str, name: &[u8], log: &mut Log<'_>| {
                        let mut v = m.as_bytes().to_vec();
                        v.extend_from_slice(cstr(name));
                        v.extend_from_slice(format!("' at line {line_num}").as_bytes());
                        log.error("fai_build_core", v);
                    };
                    if line_len < ll {
                        err("Quality line length too long in '", &name, log);
                        return None;
                    } else if qual_len == seq_len {
                        read_done = true;
                    } else if qual_len > seq_len {
                        err("Quality length longer than sequence in '", &name, log);
                        return None;
                    } else if line_len > ll {
                        err("Quality line length too short in '", &name, log);
                        return None;
                    }
                }
                line_num = line_num.wrapping_add(1);
                // the byte after the line (its '\n' was consumed, or c < 0)
                c = bgzf.getc(log);
            }
        }
    }
    if read_done {
        idx.insert(
            &name,
            seq_len,
            line_len,
            char_len,
            seq_offset,
            qual_offset,
            log,
        )
        .ok()?;
    } else {
        log.error(
            "fai_build_core",
            format!("File truncated at line {line_num}"),
        );
        return None;
    }
    Some(idx)
}

/// `hgetln(buf, size, fp)` (= `hgetdelim(..., '\n', ...)`): up to `size - 1` bytes through
/// the next '\n'; 0 at end of file, `Err` on a read error.
fn hgetln(fp: &mut HFile<'_>, size: usize, out: &mut Vec<u8>) -> Result<usize, Errno> {
    out.clear();
    let max = size - 1;
    while out.len() < max {
        let p = fp.peek(1)?;
        if p.is_empty() {
            break;
        }
        let mut b = [0u8; 1];
        fp.read(&mut b)?;
        out.push(b[0]);
        if b[0] == b'\n' {
            break;
        }
    }
    Ok(out.len())
}

/// `sscanf(p, "%lu%lu...")` for `n` conversions on a C string: (number converted or -1
/// for input exhausted before the first, values). Each `%lu` skips white space, takes an
/// optional sign and decimal digits as `strtoul` does (glibc: out of range gives
/// `ULONG_MAX`, a minus sign negates); written from the C standard, not from glibc source.
pub fn sscanf_u64(s: &[u8], n: usize) -> (i32, Vec<u64>) {
    let s = cstr(s);
    let mut i = 0;
    let mut v = Vec::new();
    for k in 0..n {
        while i < s.len() && isspace(i32::from(s[i])) {
            i += 1;
        }
        if i >= s.len() {
            return (if k == 0 { -1 } else { k as i32 }, v);
        }
        let mut j = i;
        let neg = s[j] == b'-';
        if s[j] == b'+' || s[j] == b'-' {
            j += 1;
        }
        let start = j;
        let mut acc: u64 = 0;
        let mut over = false;
        while j < s.len() && s[j].is_ascii_digit() {
            match acc
                .checked_mul(10)
                .and_then(|a| a.checked_add(u64::from(s[j] - b'0')))
            {
                Some(a) => acc = a,
                None => over = true,
            }
            j += 1;
        }
        if j == start {
            return (k as i32, v);
        }
        let x = if over {
            u64::MAX
        } else if neg {
            acc.wrapping_neg()
        } else {
            acc
        };
        v.push(x);
        i = j;
    }
    (n as i32, v)
}

/// `fai_read(fp, fname, format)`; `fp` `None` stands for a directory, which Linux opens
/// and then fails to read (`EISDIR`).
fn fai_read(
    fp: Option<&mut HFile<'_>>,
    fname: &str,
    format: FaiFormat,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> Option<FaiIndex> {
    let mut fai = FaiIndex::new();
    let Some(fp) = fp else {
        *en = Some(Errno::IsDir);
        log.error(
            "fai_read",
            format!("Error while reading {fname}: {}", strerror(*en)),
        );
        return None;
    };
    let mut buf = Vec::new();
    let mut lnum: i64 = 1;
    loop {
        let l = match hgetln(fp, 0x10000, &mut buf) {
            Ok(l) => l,
            Err(e) => {
                *en = Some(e);
                log.error(
                    "fai_read",
                    format!("Error while reading {fname}: {}", strerror(*en)),
                );
                return None;
            }
        };
        if l == 0 {
            break;
        }
        // for (p = buf; *p && !isspace_c(*p); ++p);
        let p = buf
            .iter()
            .position(|&c| c == 0 || isspace(i32::from(c)))
            .unwrap_or(buf.len());
        let rest: &[u8] = if p < l { &buf[p + 1..] } else { b"" };
        let (n, v) = sscanf_u64(rest, if format == FaiFormat::Fasta { 4 } else { 5 });
        if format == FaiFormat::Fasta {
            if n != 4 {
                log.error(
                    "fai_read",
                    format!("Could not understand FASTA index {fname} line {lnum}"),
                );
                return None;
            }
        } else if n != 5 {
            if n == 4 {
                log.error(
                    "fai_read",
                    format!(
                        "Possibly this is a FASTA index, try using faidx.  Problem in {fname} line {lnum}"
                    ),
                );
            } else {
                log.error(
                    "fai_read",
                    format!("Could not understand FASTQ index {fname} line {lnum}"),
                );
            }
            return None;
        }
        let qual_offset = if format == FaiFormat::Fasta { 0 } else { v[4] };
        fai.insert(&buf[..p], v[0], v[3], v[2], v[1], qual_offset, log)
            .ok()?;
        if buf[l - 1] == b'\n' {
            lnum += 1;
        }
    }
    Some(fai)
}

/// `bgzf_open(fn, "r")`: `hopen` (URL schemes; `"-"` is standard input), then
/// `bgzf_read_init`.
fn bgzf_open_r<'a>(
    fname: &str,
    stdin: Option<StdinSource<'a>>,
    log: &mut Log<'_>,
) -> Result<BgzfReader<'a>, Errno> {
    let hf = crate::hfile::hopen(fname, stdin, log)?;
    BgzfReader::new(hf, Some(fname), log)
}

/// `bgzf_index_dump(fp, bname, suffix)` for an index made while reading or writing:
/// `noffs - 1`, then (caddr, uaddr) of every block but the first.
pub fn bgzf_index_dump(
    ix: Option<&Gzi>,
    name: &str,
    stdout: Option<(&mut dyn std::io::Write, usize)>,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> Result<(), ()> {
    let Some(ix) = ix else {
        log.error("bgzf_index_dump", "Called for BGZF handle with no index");
        *en = Some(Errno::Inval);
        return Err(());
    };
    // hopen(name, "wb"): "-" is standard output
    let mut f = match crate::hfile::hopen_w(name, stdout, log) {
        Ok(f) => f,
        Err(e) => {
            *en = Some(e);
            log.error(
                "bgzf_index_dump",
                format!("Error opening {name} : {}", strerror(*en)),
            );
            return Err(());
        }
    };
    let n = ix.offs.len();
    let mut ok = f
        .hwrite(&(n.saturating_sub(1) as u64).to_le_bytes())
        .is_ok();
    for &(c, u) in ix.offs.iter().skip(1) {
        if !ok {
            break;
        }
        ok = f.hwrite(&c.to_le_bytes()).is_ok() && f.hwrite(&u.to_le_bytes()).is_ok();
    }
    if !ok {
        *en = f.has_errno.or(*en);
        log.error(
            "bgzf_index_dump_hfile",
            format!("Error writing to {name} : {}", strerror(*en)),
        );
        return Err(());
    }
    if let Err(e) = f.close() {
        *en = Some(e);
        log.error(
            "bgzf_index_dump",
            format!("Error on closing {name} : {}", strerror(*en)),
        );
        return Err(());
    }
    Ok(())
}

/// `bgzf_index_load(fp, bname, NULL)`. `stdin` serves an index named `"-"`.
pub(crate) fn bgzf_index_load(
    name: &str,
    stdin: Option<StdinSource<'_>>,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> Option<Gzi> {
    // hopen(name, "rb"): a directory opens and fails on the first read, as on Linux;
    // "-" is fd 0
    let mut f = match crate::hfile::hopen(name, stdin, log) {
        Ok(f) => f,
        Err(e) => {
            *en = Some(e);
            log.error(
                "bgzf_index_load",
                format!("Error opening {name} : {}", strerror(*en)),
            );
            return None;
        }
    };
    let rd = |f: &mut HFile<'_>, en: &mut Option<Errno>| -> Option<u64> {
        let mut b = [0u8; 8];
        match f.read(&mut b) {
            Ok(8) => Some(u64::from_le_bytes(b)),
            Ok(_) => None,
            Err(e) => {
                *en = Some(e);
                None
            }
        }
    };
    let fail = |log: &mut Log<'_>, en: &Option<Errno>| {
        log.error(
            "bgzf_index_load_hfile",
            format!("Error reading {name} : {}", strerror(*en)),
        );
    };
    let Some(x) = rd(&mut f, en) else {
        fail(log, en);
        return None;
    };
    if x >= u64::MAX / 16 / 2 {
        fail(log, en);
        return None;
    }
    let mut offs = vec![(0u64, 0u64)];
    for _ in 0..x {
        let (Some(c), Some(u)) = (rd(&mut f, en), rd(&mut f, en)) else {
            fail(log, en);
            return None;
        };
        offs.push((c, u));
    }
    Some(Gzi {
        offs,
        ublock_addr: 0,
    })
}

/// `fai_build3(fn, fnfai, fngzi)`: Err(()) on failure (logged; `en` as C leaves errno).
/// `stdin` serves a `"-"` sequence file, `stdout` (writer, `blksize`) a `"-"` index name
/// (`hopen("-", "wb")` is standard output; `None`: EBADF).
pub fn fai_build3(
    fname: &str,
    fnfai: Option<&str>,
    fngzi: Option<&str>,
    stdin: Option<StdinSource<'_>>,
    mut stdout: Option<(&mut dyn std::io::Write, usize)>,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> Result<(), ()> {
    let mut bgzf = match bgzf_open_r(fname, stdin, log) {
        Ok(b) => b,
        Err(e) => {
            *en = Some(e);
            log.error(
                "fai_build3_core",
                format!("Failed to open the file {fname} : {}", strerror(*en)),
            );
            return Err(());
        }
    };
    if bgzf.is_compressed {
        bgzf.idx_build_otf = true;
        bgzf.idx = Some(Gzi::default());
    }
    let built = fai_build_core(&mut bgzf, log);
    *en = bgzf.last_errno().or(*en);
    let Some(fai) = built else {
        if bgzf.is_compressed && bgzf.is_gzip {
            log.error(
                "fai_build3_core",
                "Cannot index files compressed with gzip, please use bgzip",
            );
        }
        return Err(());
    };
    let file_type = if fai.format == FaiFormat::Fasta {
        "FASTA"
    } else {
        "FASTQ"
    };
    let fnfai = fnfai.map_or_else(|| format!("{fname}.fai"), str::to_string);
    let fngzi = fngzi.map_or_else(|| format!("{fname}.gzi"), str::to_string);
    // ledger D17 (f): C replaces the sequences by their own index, exit status 0
    let same = |a: &str, b: &str| {
        crate::hfile::name_identity(a).is_some_and(|x| crate::hfile::name_identity(b) == Some(x))
    };
    for index in std::iter::once(&fnfai).chain(bgzf.is_compressed.then_some(&fngzi)) {
        if same(fname, index) {
            log.error(
                "fai_build3_core",
                format!(
                    "The index file \"{index}\" is the same file as the input \"{fname}\" \
                     (samtools 1.25 overwrites it); refused"
                ),
            );
            return Err(());
        }
    }
    // hopen(fngzi, "wb"): "-" is standard output (shared; its hclose leaves fd 1 open)
    let gzi_out = stdout
        .as_mut()
        .map(|(w, c)| (&mut **w as &mut dyn std::io::Write, *c));
    if bgzf.is_compressed && bgzf_index_dump(bgzf.idx.as_ref(), &fngzi, gzi_out, log, en).is_err() {
        log.error(
            "fai_build3_core",
            format!("Failed to make bgzf index {fngzi}"),
        );
        return Err(());
    }
    // bgzf_close: hclose, then -1 if a read error was recorded
    let close_failed = bgzf.errcode != 0 || bgzf.hf.err.is_some() || bgzf.hf.seek_err.is_some();
    let was_bgzf = bgzf.is_compressed;
    drop(bgzf);
    if close_failed {
        log.error(
            "fai_build3_core",
            format!("Error on closing {fname} : {}", strerror(*en)),
        );
        return Err(());
    }
    // ledger D17 (q): the .gzi has just been written, C puts the .fai over it
    let regular = crate::hfile::local_path(&fngzi)
        .is_some_and(|p| std::fs::metadata(p).is_ok_and(|m| m.is_file()));
    if was_bgzf && regular && same(&fngzi, &fnfai) {
        log.error(
            "fai_build3_core",
            format!(
                "The index files \"{fngzi}\" and \"{fnfai}\" are the same file (samtools 1.25 \
                 overwrites the first with the second); refused"
            ),
        );
        return Err(());
    }
    // hopen(fnfai, "wb")
    let mut fp = match crate::hfile::hopen_w(&fnfai, stdout, log) {
        Ok(f) => f,
        Err(e) => {
            *en = Some(e);
            log.error(
                "fai_build3_core",
                format!(
                    "Failed to open {file_type} index {fnfai} : {}",
                    strerror(*en)
                ),
            );
            return Err(());
        }
    };
    // fai_save: hputs(name) then hputs(numbers) per entry
    let mut ok = true;
    for n in &fai.names {
        let x = fai.hash[n];
        let nums = if fai.format == FaiFormat::Fasta {
            format!(
                "\t{}\t{}\t{}\t{}\n",
                x.len,
                x.seq_offset,
                x.line_blen,
                x.line_blen + u64::from(x.line_extra)
            )
        } else {
            format!(
                "\t{}\t{}\t{}\t{}\t{}\n",
                x.len,
                x.seq_offset,
                x.line_blen,
                x.line_blen + u64::from(x.line_extra),
                x.qual_offset
            )
        };
        if fp.hwrite(n).is_err() || fp.hwrite(nums.as_bytes()).is_err() {
            ok = false;
            break;
        }
    }
    if !ok {
        *en = fp.has_errno.or(*en);
        log.error(
            "fai_build3_core",
            format!(
                "Failed to write {file_type} index {fnfai} : {}",
                strerror(*en)
            ),
        );
        return Err(());
    }
    if let Err(e) = fp.close() {
        *en = Some(e);
        log.error(
            "fai_build3_core",
            format!(
                "Failed on closing {file_type} index {fnfai} : {}",
                strerror(*en)
            ),
        );
        return Err(());
    }
    Ok(())
}

/// A `faidx_t`: the index and the open sequence file.
pub struct Faidx<'a> {
    pub idx: FaiIndex,
    pub bgzf: BgzfReader<'a>,
}

impl std::fmt::Debug for Faidx<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Faidx")
            .field("n", &self.idx.names.len())
            .finish_non_exhaustive()
    }
}

/// How an index file opened for reading turned out.
enum Opened<'a> {
    File(HFile<'a>),
    /// A directory: Linux opens it, the first read fails.
    Dir,
    /// `"-"`: `hdopen(STDIN_FILENO, "Srb")`, which reads nothing until `fai_read`; the
    /// `hFILE` is made then, from fd 0 as it is at that moment (an open that reads nothing
    /// is not observable, and it may meanwhile be needed by the sequence file "-").
    Stdin,
}

fn hopen_rb(
    path: &str,
    stdin: Option<StdinSource<'_>>,
    log: &mut Log<'_>,
) -> Result<Opened<'static>, Errno> {
    if path == "-" {
        return Ok(Opened::Stdin);
    }
    if crate::hfile::names_stdin(path) {
        // `preload:-`: hpreload reads fd 0 to its end at open time into an immobile
        // in-memory hFILE
        let mut h = crate::hfile::hopen(path, stdin, log)?;
        let mut data = Vec::new();
        let mut chunk = vec![0u8; 1 << 16];
        loop {
            let n = h.read(&mut chunk)?;
            if n == 0 {
                break;
            }
            data.extend_from_slice(&chunk[..n]);
        }
        return Ok(Opened::File(HFile::from_bytes(data)));
    }
    match crate::hfile::hopen(path, None, log) {
        Ok(f) if f.is_dir() => Ok(Opened::Dir),
        Ok(f) => Ok(Opened::File(f)),
        Err(e) => Err(e),
    }
}

/// `fai_load3_format(fn, fnfai, fngzi, flags, format)`; `create` = `FAI_CREATE`.
/// `stdin` is fd 0 for a sequence file `"-"` (each open takes it once more); `idx_stdin` is
/// fd 0 for a `.fai` or `.gzi` named `"-"` (when the sequence file is `"-"` too, a second
/// handle on it: C's `hFILE`s on fd 0 share the file position). `hopen("-")` is shared, so
/// no `hclose` here closes fd 0.
// C's five parameters, plus fd 0 twice (two lifetimes), the log and errno
#[allow(clippy::too_many_arguments)]
pub fn fai_load3_format<'a>(
    fname: &str,
    fnfai: Option<&str>,
    fngzi: Option<&str>,
    create: bool,
    format: FaiFormat,
    mut stdin: Option<StdinSource<'a>>,
    mut idx_stdin: Option<StdinSource<'_>>,
    log: &mut Log<'_>,
    en: &mut Option<Errno>,
) -> Option<Faidx<'a>> {
    let file_type = if format == FaiFormat::Fasta {
        "FASTA"
    } else {
        "FASTQ"
    };
    let fnfai = fnfai.map_or_else(|| format!("{fname}.fai"), str::to_string);
    let fngzi = fngzi.map_or_else(|| format!("{fname}.gzi"), str::to_string);
    let mut fp = match hopen_rb(&fnfai, idx_stdin.as_mut().map(StdinSource::reborrow), log) {
        Ok(f) => Some(f),
        Err(e) => {
            *en = Some(e);
            None
        }
    };
    let mut gzi_index_needed = false;
    if fp.is_some() {
        // index file present, check if a compressed index is needed
        let bgzf = match bgzf_open_r(fname, stdin.as_mut().map(StdinSource::reborrow), log) {
            Ok(b) => b,
            Err(e) => {
                *en = Some(e);
                log.error(
                    "fai_load3_core",
                    format!("Failed to open {file_type} file {fname}"),
                );
                return None;
            }
        };
        if bgzf.compression() == 2
            && let Err(e) = hopen_rb(&fngzi, idx_stdin.as_mut().map(StdinSource::reborrow), log)
        {
            *en = Some(e);
            if !create || e != Errno::NoEnt {
                log.error(
                    "fai_load3_core",
                    format!(
                        "Failed to open {file_type} index {fngzi}: {}",
                        strerror(*en)
                    ),
                );
                return None;
            }
            gzi_index_needed = true;
            // closed as going to be re-indexed
            fp = None;
        }
    }
    if fp.is_none() || gzi_index_needed {
        if !create || *en != Some(Errno::NoEnt) {
            log.error(
                "fai_load3_core",
                format!(
                    "Failed to open {file_type} index {fnfai}: {}",
                    strerror(*en)
                ),
            );
            return None;
        }
        log.info("fai_load3_core", format!("Build {file_type} index"));
        fai_build3(
            fname,
            Some(&fnfai),
            Some(&fngzi),
            stdin.as_mut().map(StdinSource::reborrow),
            None,
            log,
            en,
        )
        .ok()?;
        match hopen_rb(&fnfai, idx_stdin.as_mut().map(StdinSource::reborrow), log) {
            Ok(f) => fp = Some(f),
            Err(e) => {
                *en = Some(e);
                log.error(
                    "fai_load3_core",
                    format!(
                        "Failed to open {file_type} index {fnfai}: {}",
                        strerror(*en)
                    ),
                );
                return None;
            }
        }
    }
    let fai = match fp {
        Some(Opened::File(mut f)) => fai_read(Some(&mut f), &fnfai, format, log, en),
        Some(Opened::Stdin) => {
            let mut f =
                crate::hfile::hopen("-", idx_stdin.as_mut().map(StdinSource::reborrow), log)
                    .map_err(|e| *en = Some(e))
                    .ok();
            fai_read(f.as_mut(), &fnfai, format, log, en)
        }
        _ => fai_read(None, &fnfai, format, log, en),
    };
    let Some(mut fai) = fai else {
        log.error(
            "fai_load3_core",
            format!("Failed to read {file_type} index {fnfai}"),
        );
        return None;
    };
    // fai_read leaves format FAI_NONE (calloc); the reader decides by the caller's format
    fai.format = format;
    let mut bgzf = match bgzf_open_r(fname, stdin, log) {
        Ok(b) => b,
        Err(e) => {
            *en = Some(e);
            log.error(
                "fai_load3_core",
                format!("Failed to open {file_type} file {fname}"),
            );
            return None;
        }
    };
    if bgzf.is_compressed {
        let Some(g) = bgzf_index_load(&fngzi, idx_stdin, log, en) else {
            log.error(
                "fai_load3_core",
                format!("Failed to load .gzi index: {fngzi}"),
            );
            return None;
        };
        bgzf.idx = Some(g);
    }
    Some(Faidx { idx: fai, bgzf })
}

/// `hts_parse_decimal(str, &strend, flags)`: (value, bytes of `s` used: 0 when there are
/// no digits, i.e. `*strend == str_orig`).
pub fn hts_parse_decimal(s: &[u8], flags: i32, log: &mut Log<'_>) -> (i64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while isspace(i32::from(at(i))) && at(i) != 0 {
        i += 1;
    }
    let str_start = i;
    let mut n: u64 = 0;
    let mut digits = 0;
    let mut decimals = 0;
    let mut e: i32 = 0;
    let mut lost: i32 = 0;
    let mut sign = b'+';
    if at(i) == b'+' || at(i) == b'-' {
        sign = at(i);
        i += 1;
    }
    loop {
        let c = at(i);
        if c.is_ascii_digit() {
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add(u64::from(c - b'0'));
            i += 1;
        } else if c == b',' && flags & HTS_PARSE_THOUSANDS_SEP != 0 {
            i += 1;
        } else {
            break;
        }
    }
    if at(i) == b'.' {
        i += 1;
        while at(i).is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add(u64::from(at(i) - b'0'));
            i += 1;
        }
    }
    match at(i) {
        b'e' | b'E' => {
            i += 1;
            let mut esign = b'+';
            if at(i) == b'+' || at(i) == b'-' {
                esign = at(i);
                i += 1;
            }
            while at(i).is_ascii_digit() {
                // push_digit returns unsigned long long; assigned to an int
                e = (10u64
                    .wrapping_mul(i64::from(e) as u64)
                    .wrapping_add(u64::from(at(i) - b'0'))) as i32;
                i += 1;
            }
            if esign == b'-' {
                e = e.wrapping_neg();
            }
        }
        b'k' | b'K' => {
            e += 3;
            i += 1;
        }
        b'm' | b'M' => {
            e += 6;
            i += 1;
        }
        b'g' | b'G' => {
            e += 9;
            i += 1;
        }
        _ => {}
    }
    e = e.wrapping_sub(decimals);
    while e > 0 && n != 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    while e < 0 && n != 0 {
        lost = lost.wrapping_add((n % 10) as i32);
        n /= 10;
        e += 1;
    }
    if lost > 0 {
        let mut m = b"Discarding fractional part of ".to_vec();
        m.extend_from_slice(&s[str_start..i.min(s.len())]);
        log.warning("hts_parse_decimal", m);
    }
    let v = if sign == b'+' {
        n as i64
    } else {
        (n as i64).wrapping_neg()
    };
    (v, if digits > 0 { i } else { 0 })
}

/// `hts_parse_region(s, &tid, &beg, &end, getid, hdr, flags)`: `Some((tid, beg, end,
/// bytes used))`, or `None` (with `tid` as C leaves it) on failure.
pub fn hts_parse_region(
    s: &[u8],
    getid: &dyn Fn(&[u8]) -> i32,
    mut flags: i32,
    log: &mut Log<'_>,
) -> Result<(i32, i64, i64, usize), i32> {
    let s = cstr(s);
    let mut s_len = s.len();
    let mut start = 0usize;
    let mut s_end = s.len();
    let mut colon: Option<usize> = None;
    let mut quoted = 0usize;
    if flags & HTS_PARSE_LIST != 0 {
        flags &= !HTS_PARSE_THOUSANDS_SEP;
    } else {
        flags |= HTS_PARSE_THOUSANDS_SEP;
    }
    if s.first() == Some(&b'{') {
        let Some(close) = s.iter().position(|&c| c == b'}') else {
            let mut m = b"Mismatching braces in \"".to_vec();
            m.extend_from_slice(s);
            m.push(b'"');
            log.error("hts_parse_region", m);
            return Err(-1);
        };
        start = 1;
        s_len -= 1;
        if s.get(close + 1) == Some(&b':') {
            colon = Some(close + 1);
        }
        quoted = 1;
        if flags & HTS_PARSE_LIST != 0
            && let Some(comma) = s[close..].iter().position(|&c| c == b',')
        {
            let comma = close + comma;
            s_len = comma - start;
            s_end = comma + 1;
        }
    } else {
        if flags & HTS_PARSE_LIST != 0
            && let Some(comma) = s.iter().position(|&c| c == b',')
        {
            s_len = comma;
            s_end = comma + 1;
        }
        colon = s[..s_len].iter().rposition(|&c| c == b':');
    }
    let Some(colon) = colon else {
        let tid = getid(cstr(&s[start..start + s_len - quoted]));
        return if tid >= 0 {
            Ok((tid, 0, HTS_POS_MAX, s_end))
        } else {
            Err(tid)
        };
    };
    if quoted == 0 {
        let tid = getid(cstr(&s[..s_len]));
        if tid >= 0 {
            // entire name matches, but check this isn't ambiguous
            if getid(cstr(&s[..colon])) >= 0 {
                let mut m = b"Range is ambiguous. Use {".to_vec();
                m.extend_from_slice(s);
                m.extend_from_slice(b"} or {");
                m.extend_from_slice(&s[..colon]);
                m.push(b'}');
                m.extend_from_slice(&s[colon..]);
                m.extend_from_slice(b" instead");
                log.error("hts_parse_region", m);
                return Err(-1);
            }
            return Ok((tid, 0, HTS_POS_MAX, s_end));
        }
        if tid < -1 {
            return Err(tid);
        }
    }
    let tid = getid(cstr(&s[start..colon - quoted]));
    if tid < 0 {
        return Err(tid);
    }
    let post = &s[colon + 1..];
    let at = |v: &[u8], i: usize| v.get(i).copied().unwrap_or(0);
    let (b, used) = hts_parse_decimal(post, flags, log);
    let mut beg = b.wrapping_sub(1);
    let hy = used;
    let mut end;
    if beg < 0 {
        if beg != -1 && at(post, hy) == b'-' && !post.is_empty() {
            log.error("hts_parse_region", "Coordinates must be > 0");
            return Err(tid);
        }
        let c = at(post, hy);
        if c.is_ascii_digit() || c == 0 || c == b',' {
            // interpret chr:-100 as chr:1-100
            end = if beg == -1 { HTS_POS_MAX } else { -(beg + 1) };
            beg = 0;
            return Ok((tid, beg, end, s_end));
        } else if beg < -1 {
            let mut m = b"Unexpected string \"".to_vec();
            m.extend_from_slice(&post[hy..]);
            m.extend_from_slice(b"\" after region");
            log.error("hts_parse_region", m);
            return Err(tid);
        }
    }
    let c = at(post, hy);
    if c == 0 || (flags & HTS_PARSE_LIST != 0 && c == b',') {
        end = if flags & HTS_PARSE_ONE_COORD != 0 {
            beg + 1
        } else {
            HTS_POS_MAX
        };
    } else if c == b'-' {
        let rest = &post[hy + 1..];
        let (v, used2) = hts_parse_decimal(rest, flags, log);
        end = v;
        let c2 = at(rest, used2);
        if c2 != 0 && c2 != b',' {
            let mut m = b"Unexpected string \"".to_vec();
            m.extend_from_slice(&rest[used2..]);
            m.extend_from_slice(b"\" after region");
            log.error("hts_parse_region", m);
            return Err(tid);
        }
    } else {
        let mut m = b"Unexpected string \"".to_vec();
        m.extend_from_slice(&post[hy..]);
        m.extend_from_slice(b"\" after region");
        log.error("hts_parse_region", m);
        return Err(tid);
    }
    if end == 0 {
        end = HTS_POS_MAX;
    }
    if beg >= end {
        return Err(tid);
    }
    Ok((tid, beg, end, s_end))
}

impl Faidx<'_> {
    /// `fai_parse_region(fai, s, &tid, &beg, &end, flags)`.
    pub fn parse_region(&self, s: &[u8], flags: i32, log: &mut Log<'_>) -> Option<(i32, i64, i64)> {
        let idx = &self.idx;
        hts_parse_region(s, &|n| idx.name2id(n), flags, log)
            .ok()
            .map(|(t, b, e, _)| (t, b, e))
    }

    /// `fai_get_val`: `Err(())` = not found (warned; `*len = -2`).
    fn get_val(&self, s: &[u8], log: &mut Log<'_>) -> Result<(Faidx1, i64, i64), ()> {
        let Some((id, mut beg, mut end)) = self.parse_region(s, 0, log) else {
            let mut m = b"Reference ".to_vec();
            m.extend_from_slice(cstr(s));
            m.extend_from_slice(b" not found in FASTA file, returning empty sequence");
            log.warning("fai_get_val", m);
            return Err(());
        };
        let val = self.idx.hash[&self.idx.names[id as usize]];
        // hts_pos_t compared with uint64_t: the signed side converts
        if beg as u64 >= val.len {
            beg = val.len as i64;
        }
        if end as u64 >= val.len {
            end = val.len as i64;
        }
        if beg > end {
            beg = end;
        }
        Ok((val, beg, end))
    }

    /// `fai_line_length`.
    pub fn line_length(&self, s: &[u8], log: &mut Log<'_>) -> i64 {
        match self.get_val(s, log) {
            Err(()) => -1,
            Ok((v, _, _)) => {
                if v.line_blen <= HTS_POS_MAX as u64 {
                    v.line_blen as i64
                } else {
                    -1
                }
            }
        }
    }

    /// `fai_fetch64`: (sequence or `None`, `*len`).
    pub fn fetch64(&mut self, s: &[u8], log: &mut Log<'_>) -> (Option<Vec<u8>>, i64) {
        match self.get_val(s, log) {
            Err(()) => (None, -2),
            Ok((v, b, e)) => self.retrieve(&v, v.seq_offset, b, e, log),
        }
    }

    /// `fai_fetchqual64`.
    pub fn fetchqual64(&mut self, s: &[u8], log: &mut Log<'_>) -> (Option<Vec<u8>>, i64) {
        match self.get_val(s, log) {
            Err(()) => (None, -2),
            Ok((v, b, e)) => self.retrieve(&v, v.qual_offset, b, e, log),
        }
    }

    /// `faidx_fetch_seq64(fai, name, beg, end)` with `faidx_adjust_position`.
    pub fn fetch_seq64(
        &mut self,
        name: &[u8],
        mut beg: i64,
        mut end: i64,
        log: &mut Log<'_>,
    ) -> (Option<Vec<u8>>, i64) {
        let Some(v) = self.idx.hash.get(cstr(name)).copied() else {
            let mut m = b"The sequence \"".to_vec();
            m.extend_from_slice(cstr(name));
            m.extend_from_slice(b"\" was not found");
            log.error("faidx_adjust_position", m);
            return (None, -2);
        };
        if end < beg {
            beg = end;
        }
        if beg < 0 {
            beg = 0;
        } else if v.len <= beg as u64 {
            beg = v.len as i64;
        }
        if end < 0 {
            end = 0;
        } else if v.len <= end as u64 {
            end = v.len as i64 - 1;
        }
        self.retrieve(&v, v.seq_offset, beg, end + 1, log)
    }

    /// `fai_retrieve(fai, val, offset, beg, end, &len)`.
    fn retrieve(
        &mut self,
        val: &Faidx1,
        offset: u64,
        beg: i64,
        end: i64,
        log: &mut Log<'_>,
    ) -> (Option<Vec<u8>>, i64) {
        if (end as u64).wrapping_sub(beg as u64) >= u64::MAX - 2 {
            log.error("fai_retrieve", format!("Range {beg}..{end} too big"));
            return (None, -1);
        }
        if val.line_blen == 0 {
            log.error(
                "fai_retrieve",
                format!("Invalid line length in index: {}", val.line_blen),
            );
            return (None, -1);
        }
        let lb = val.line_blen;
        let line_len = lb + u64::from(val.line_extra);
        let b = beg as u64;
        let pos = offset
            .wrapping_add((b / lb).wrapping_mul(line_len))
            .wrapping_add(b % lb);
        if self.bgzf.useek(pos, log) < 0 {
            log.error(
                "fai_retrieve",
                "Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)",
            );
            return (None, -1);
        }
        let len = end - beg;
        let mut remaining = len;
        let firstline_blen = (lb - b % lb) as i64;
        // (the length comes from an index: only so much is asked for before anything is read)
        let mut buf: Vec<u8> = Vec::new();
        let _ = buf.try_reserve(usize::try_from(len).unwrap_or(0).min(1 << 26));
        let fail = |nread: i64, log: &mut Log<'_>| {
            log.error(
                "fai_retrieve",
                format!(
                    "Failed to retrieve block: {}",
                    if nread == 0 {
                        "unexpected end of file"
                    } else {
                        "error reading file"
                    }
                ),
            );
        };
        // `n` more bytes, of which `keep` go into the sequence. The length comes from the index:
        // the room grows with the bytes that are there, never from the number alone (ledger
        // D15). A failed allocation counts as a failed read.
        let mut read = |me: &mut Self, n: i64, keep: i64, log: &mut Log<'_>| -> Result<(), i64> {
            let want = usize::try_from(n).unwrap_or(0);
            let keep = usize::try_from(keep).unwrap_or(0);
            if let Some(s) = me.bgzf.read_in_block(want) {
                buf.extend_from_slice(&s[..keep]);
                return Ok(());
            }
            let start = buf.len();
            let mut done = 0;
            while done < want {
                let step = (want - done).min(done.max(1 << 16));
                if !crate::room::grow(&mut buf, step) {
                    return Err(-1);
                }
                buf.resize(start + done + step, 0);
                let got = me.bgzf.read(&mut buf[start + done..], log);
                if got < step as i64 {
                    return Err(if got < 0 { got } else { done as i64 + got });
                }
                done += step;
            }
            buf.truncate(start + keep);
            Ok(())
        };
        // the entire interval within a single line
        if remaining <= firstline_blen {
            return match read(self, remaining, remaining, log) {
                Ok(()) => (Some(buf), len),
                Err(g) => {
                    fail(g, log);
                    (None, -1)
                }
            };
        }
        let firstline_len = (line_len - b % lb) as i64;
        if let Err(g) = read(self, firstline_len, firstline_blen, log) {
            fail(g, log);
            return (None, -1);
        }
        remaining -= firstline_blen;
        while remaining > lb as i64 {
            if let Err(g) = read(self, line_len as i64, lb as i64, log) {
                fail(g, log);
                return (None, -1);
            }
            remaining -= lb as i64;
        }
        if remaining > 0
            && let Err(g) = read(self, remaining, remaining, log)
        {
            fail(g, log);
            return (None, -1);
        }
        (Some(buf), len)
    }

    /// `faidx_nseq`.
    pub fn nseq(&self) -> usize {
        self.idx.names.len()
    }
}

/// A BGZF writer whose blocks are recorded for a `.gzi` (`bgzf_index_build_init`).
pub fn writer_index_init(w: &mut BgzfWriter<'_>) {
    w.idx = Some(Gzi::default());
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(s: &str, names: &[&str]) -> (Result<(i32, i64, i64, usize), i32>, String) {
        let mut e = Vec::new();
        let r = {
            let mut log = Log::new(&mut e);
            let getid = |n: &[u8]| {
                names
                    .iter()
                    .position(|x| x.as_bytes() == n)
                    .map_or(-1, |p| p as i32)
            };
            hts_parse_region(s.as_bytes(), &getid, 0, &mut log)
        };
        (r, String::from_utf8_lossy(&e).into_owned())
    }

    #[test]
    fn region_parsing_follows_hts_parse_region() {
        let n = &["chr1", "chr1:100-200", "x"];
        assert_eq!(parse("chr1", n).0, Ok((0, 0, HTS_POS_MAX, 4)));
        assert_eq!(parse("chr1:10-20", n).0, Ok((0, 9, 20, 10)));
        assert_eq!(parse("chr1:1,000-2,000", n).0, Ok((0, 999, 2000, 16)));
        assert_eq!(parse("chr1:-100", n).0, Ok((0, 0, 100, 9)));
        assert_eq!(parse("chr1:100", n).0, Ok((0, 99, HTS_POS_MAX, 8)));
        assert_eq!(parse("chr1:100-", n).0, Ok((0, 99, HTS_POS_MAX, 9)));
        assert_eq!(parse("x:2k-3k", n).0, Ok((2, 1999, 3000, 7)));
        assert_eq!(parse("{chr1}:5-6", n).0, Ok((0, 4, 6, 10)));
        assert_eq!(parse("chr1:20-10", n).0, Err(0));
        assert_eq!(parse("nope:1-2", n).0, Err(-1));
        let (r, e) = parse("chr1:100-200", n);
        assert_eq!(r, Err(-1));
        assert_eq!(
            e,
            "[E::hts_parse_region] Range is ambiguous. Use {chr1:100-200} or {chr1}:100-200 instead\n"
        );
        // 0 is passed through as beg = -1 (hts.c: only a beg below -1 before '-' is refused)
        assert_eq!(parse("chr1:0-5", n), (Ok((0, -1, 5, 8)), String::new()));
        let (r, e) = parse("chr1:-1-5", n);
        assert_eq!(r, Err(0));
        assert_eq!(e, "[E::hts_parse_region] Coordinates must be > 0\n");
        let (r, e) = parse("chr1:5x", n);
        assert_eq!(r, Err(0));
        assert_eq!(
            e,
            "[E::hts_parse_region] Unexpected string \"x\" after region\n"
        );
        let (r, e) = parse("chr1:1.5-10", n);
        assert_eq!(r, Ok((0, 0, 10, 11)));
        assert_eq!(
            e,
            "[W::hts_parse_decimal] Discarding fractional part of 1.5\n"
        );
        let (r, e) = parse("{chr1", n);
        assert_eq!(r, Err(-1));
        assert_eq!(e, "[E::hts_parse_region] Mismatching braces in \"{chr1\"\n");
    }

    /// A part of a line taken at once is what byte after byte takes: up to the newline, never
    /// the last byte of the block, whatever length the lines before had.
    #[test]
    fn a_part_of_a_line_is_its_bytes() {
        let mut x = 20_274_306u64;
        let mut next = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) % n
        };
        for _ in 0..20_000 {
            let n = next(700) as usize;
            let few = 1 + next(300);
            let rest: Vec<u8> = (0..n)
                .map(|_| match next(few) {
                    0 => b'\n',
                    1 => next(256) as u8,
                    _ => b'A',
                })
                .collect();
            let first = rest.iter().position(|&b| b == b'\n');
            let line_len = match next(3) {
                0 => 0,
                1 => next(800),
                _ => first.map_or(3, |i| i as u64 + 2),
            };
            let (mut taken, mut graph, mut end) = (0, 0, false);
            for &b in &rest[..n.saturating_sub(1)] {
                taken += 1;
                if b == b'\n' {
                    end = true;
                    break;
                }
                graph += u64::from(isgraph(i32::from(b)));
            }
            assert_eq!(line_part(&rest, line_len), (taken, graph, end));
        }
    }

    #[test]
    fn sscanf_counts_conversions() {
        assert_eq!(sscanf_u64(b"1 2\t3 4", 4), (4, vec![1, 2, 3, 4]));
        assert_eq!(sscanf_u64(b"", 4), (-1, vec![]));
        assert_eq!(sscanf_u64(b"  ", 4), (-1, vec![]));
        assert_eq!(sscanf_u64(b"1 x", 4), (1, vec![1]));
        assert_eq!(sscanf_u64(b"-1 +2 3 4", 4), (4, vec![u64::MAX, 2, 3, 4]));
        assert_eq!(
            sscanf_u64(b"99999999999999999999 1 1 1", 4),
            (4, vec![u64::MAX, 1, 1, 1])
        );
    }
}
