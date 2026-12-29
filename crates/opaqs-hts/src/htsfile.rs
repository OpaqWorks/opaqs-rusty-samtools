//! `htsFile`: format detection (`hts_detect_format2`), opening (`hts_open_format`),
//! header reading (`sam_hdr_read`: `bam_hdr_read` / `sam_hdr_build_from_sam_file`),
//! record reading (`sam_read1`: `bam_read1` / SAM lines / FASTA and FASTQ entries,
//! `fastq_parse1`), `hts_check_EOF`, and a writer for SAM and BAM (`sam_hdr_write`,
//! `sam_write1`, `bam_write1`).
//!
//! CRAM 2.x and 3.x input is read through [`crate::cram`], CRAM output written through
//! [`crate::samout`] and [`crate::cram::write`].
//! Text input may come gzip-, BGZF- or xz-compressed (xz is detected by a peek through the
//! decoder, `decompress_peek_xz`; reading it then fails as htslib's `hts_getline` does).
use crate::bgzf_mt::{Buffer, Buffers};
use crate::bgzfio::{BgzfReader, BgzfWriter, decompress_peek_gz};
use crate::fastq::FastqState;
use crate::header::{Hrecs, SamHdr, warn_if_known_stderr};
use crate::hfile::{HFile, StdinSource};
use crate::log::{Errno, Log};
use crate::record::{
    BAM_CREF_SKIP, BAM_CSOFT_CLIP, BAM_FUNMAP, Bam1, Core, cigar_lens, cigar2rlen, reg2bin,
};
use crate::sam::{sam_format1, sam_parse1_errno, sam_parse1_null_header};
use crate::sam_mt::TextAhead;
use crate::tpool::Pool;
use std::io::Write;

/// `HTS_IDX_DELIM`.
pub const HTS_IDX_DELIM: &str = "##idx##";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Category {
    Unknown,
    SequenceData,
    VariantData,
    IndexFile,
    RegionList,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Unknown,
    Binary,
    Text,
    Sam,
    Bam,
    Bai,
    Cram,
    Crai,
    Vcf,
    Bcf,
    Csi,
    Gzi,
    Tbi,
    Bed,
    Htsget,
    Empty,
    Fasta,
    Fastq,
    Fai,
    Fqi,
    Crypt4gh,
    D4,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    None,
    Gzip,
    Bgzf,
    Custom,
    Bzip2,
    Razf,
    Xz,
    Zstd,
}

/// `htsFormat`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HtsFormat {
    pub category: Category,
    pub format: Format,
    pub version: (i16, i16),
    pub compression: Compression,
}

impl Default for HtsFormat {
    fn default() -> Self {
        Self {
            category: Category::Unknown,
            format: Format::Unknown,
            version: (-1, -1),
            compression: Compression::None,
        }
    }
}

fn is_text_only(u: &[u8]) -> bool {
    u.iter()
        .all(|&c| c >= b' ' || c == b'\t' || c == b'\r' || c == b'\n')
}

fn is_fastaq(u: &[u8]) -> bool {
    let eol = u.iter().position(|&c| c == b'\n');
    if !is_text_only(&u[..eol.unwrap_or(u.len())]) {
        return false;
    }
    let Some(e) = eol else { return true };
    let mut i = e + 1;
    while i < u.len()
        && (crate::record::SEQ_NT16_TABLE[usize::from(u[i])] != 15
            || u[i].eq_ignore_ascii_case(&b'N'))
    {
        if u[i] == b'=' {
            return false;
        }
        i += 1;
    }
    i == u.len() || u[i] == b'\r' || u[i] == b'\n'
}

fn parse_tabbed_text(u: &[u8], column_len: usize) -> (i32, Vec<u8>, bool) {
    let mut columns = Vec::new();
    let mut complete = false;
    let mut str_start = 0;
    let (digit, leading_sign, cigar_operator, other) = (1u32, 2u32, 4u32, 8u32);
    let mut seen = 0u32;
    let mut s = 0;
    while s < u.len() {
        let c = u[s];
        if c >= b' ' {
            if c.is_ascii_digit() {
                seen |= digit;
            } else if (c == b'+' || c == b'-') && s == str_start {
                seen |= leading_sign;
            } else if b"MIDNSHP=XB".contains(&c) && s > str_start && u[s - 1].is_ascii_digit() {
                seen |= cigar_operator;
            } else {
                seen |= other;
            }
        } else if c == b'\t' || c == b'\r' || c == b'\n' {
            let len = s - str_start;
            let t = if seen == digit || seen == (leading_sign | digit) {
                b'i'
            } else if seen == (digit | cigar_operator) {
                b'C'
            } else if len == 1 {
                match u[str_start] {
                    b'*' => b'C',
                    b'+' | b'-' | b'.' => b's',
                    _ => b'Z',
                }
            } else if len >= 5 && u[str_start + 2] == b':' && u[str_start + 4] == b':' {
                b'O'
            } else {
                b'Z'
            };
            columns.push(t);
            if c != b'\t' || columns.len() >= column_len - 1 {
                complete = true;
                break;
            }
            str_start = s + 1;
            seen = 0;
        } else {
            return (-1, columns, complete);
        }
        s += 1;
    }
    (columns.len() as i32, columns, complete)
}

fn colmatch(columns: &[u8], pattern: &[u8]) -> usize {
    for (i, &c) in columns.iter().enumerate() {
        if pattern.get(i) == Some(&b'+') {
            return i;
        }
        if !(pattern.get(i) == Some(&c) || pattern.get(i) == Some(&b'Z')) {
            return 0;
        }
    }
    columns.len()
}

fn parse_version(u: &[u8]) -> (i16, i16) {
    let mut s = 0;
    let mut v: i16 = 0;
    let mut out = (-1, -1);
    while s < u.len() && u[s].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add(i16::from(u[s] - b'0'));
        s += 1;
    }
    if s < u.len() {
        out.0 = v;
        if u[s] == b'.' {
            s += 1;
            v = 0;
            while s < u.len() && u[s].is_ascii_digit() {
                v = v.wrapping_mul(10).wrapping_add(i16::from(u[s] - b'0'));
                s += 1;
            }
            if s < u.len() {
                out.1 = v;
            }
        } else {
            out.1 = 0;
        }
    }
    out
}

/// `find_file_extension`, lower-cased (empty when none).
pub fn file_extension(fname: &str) -> String {
    let b = fname.as_bytes();
    let delim = fname.find(HTS_IDX_DELIM).unwrap_or(b.len());
    let mut ext = delim;
    while ext > 0 && b.get(ext).is_none_or(|&c| c != b'.' && c != b'/') {
        ext -= 1;
    }
    let at = |k: usize| b.get(k).copied().unwrap_or(0);
    if at(ext) == b'.'
        && ext > 0
        && ((delim - ext == 3 && at(ext + 1) == b'g' && at(ext + 2) == b'z')
            || (delim - ext == 4
                && at(ext + 1) == b'b'
                && at(ext + 2) == b'g'
                && at(ext + 3) == b'z'))
    {
        ext -= 1;
        while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
            ext -= 1;
        }
    }
    if at(ext) != b'.' || delim - ext > 9 || delim - ext < 3 {
        return String::new();
    }
    String::from_utf8_lossy(&b[ext + 1..delim]).to_ascii_lowercase()
}

/// `decompress_peek_xz(fp, dest, destsize)` (hts.c:357) on the peeked bytes `buf`: one
/// `lzma_code(LZMA_RUN)` of a stream decoder with the memory limit of preset 9; `None`
/// where C returns -1 (any result but `LZMA_OK` / `LZMA_STREAM_END`).
fn decompress_peek_xz(buf: &[u8], destsize: usize) -> Option<Vec<u8>> {
    use crate::codecs::xz::{Action, EASY_DECODER_MEMUSAGE_9, Ret, XzDecoder};
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).ok()?;
    let mut out = vec![0u8; destsize];
    let st = d.code(buf, &mut out, Action::Run);
    if !matches!(st.ret, Ret::Ok | Ret::StreamEnd) {
        return None;
    }
    out.truncate(st.written);
    Some(out)
}

/// `hts_detect_format2`. `Err(Errno::Other(0))`: failed without an `errno` of its own.
pub fn detect_format(hf: &mut HFile<'_>, fname: Option<&str>) -> Result<HtsFormat, Errno> {
    let head = hf.peek(18)?.to_vec();
    let mut fmt = HtsFormat::default();
    let s: Vec<u8> = if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        fmt.compression = Compression::Gzip;
        if head.len() >= 18 && (head[3] & 4) != 0 {
            if &head[12..16] == b"BC\x02\x00" {
                fmt.compression = Compression::Bgzf;
            } else if &head[12..16] == b"RAZF" {
                fmt.compression = Compression::Razf;
            }
        }
        let pk = hf.peek(2048)?.to_vec();
        decompress_peek_gz(&pk, 1024)
    } else if head.len() >= 10
        && &head[..3] == b"BZh"
        && (head[4..10] == *b"\x31\x41\x59\x26\x53\x59"
            || head[4..10] == *b"\x17\x72\x45\x38\x50\x90")
    {
        fmt.compression = Compression::Bzip2;
        // libbz2 gives nothing until a whole block is decoded, so only the magic is known,
        // except that \x17\x72... marks an empty stream (len = 0: the empty format)
        if head[4] == 0x31 {
            return Ok(fmt);
        }
        Vec::new()
    } else if head.len() >= 6 && head[..6] == *b"\xfd7zXZ\x00" {
        fmt.compression = Compression::Xz;
        // decompress_peek_xz: what one lzma_code() call makes of the first 2048 bytes;
        // a decoder error fails the detection (no errno of its own)
        let pk = hf.peek(2048)?.to_vec();
        match decompress_peek_xz(&pk, 1024) {
            Some(v) => v,
            None => return Err(Errno::Other(0)),
        }
    } else if head.len() >= 4 && head[..4] == *b"\x28\xb5\x2f\xfd" {
        fmt.compression = Compression::Zstd;
        return Ok(fmt);
    } else {
        hf.peek(1024)?.to_vec()
    };
    let len = s.len();
    if len == 0 {
        fmt.format = Format::Empty;
        return Ok(fmt);
    }
    let extension = match fname {
        Some(f) if f != "-" => file_extension(f),
        _ => String::new(),
    };
    let set = |fmt: &mut HtsFormat, c, f| {
        fmt.category = c;
        fmt.format = f;
    };
    if len >= 6 && &s[..4] == b"CRAM" && (1..=7).contains(&s[4]) && s[5] <= 7 {
        set(&mut fmt, Category::SequenceData, Format::Cram);
        fmt.version = (i16::from(s[4]), i16::from(s[5]));
        fmt.compression = Compression::Custom;
        return Ok(fmt);
    } else if len >= 4 && s[3] <= 4 {
        if &s[..4] == b"BAM\x01" {
            set(&mut fmt, Category::SequenceData, Format::Bam);
            fmt.version = (1, -1);
            return Ok(fmt);
        } else if &s[..4] == b"BAI\x01" {
            set(&mut fmt, Category::IndexFile, Format::Bai);
            fmt.version = (-1, -1);
            return Ok(fmt);
        } else if &s[..4] == b"BCF\x04" {
            set(&mut fmt, Category::VariantData, Format::Bcf);
            fmt.version = (1, -1);
            return Ok(fmt);
        } else if &s[..4] == b"BCF\x02" {
            set(&mut fmt, Category::VariantData, Format::Bcf);
            fmt.version = (
                i16::from(s[3]),
                if len >= 5 && s[4] <= 2 {
                    i16::from(s[4])
                } else {
                    0
                },
            );
            return Ok(fmt);
        } else if &s[..4] == b"CSI\x01" {
            set(&mut fmt, Category::IndexFile, Format::Csi);
            fmt.version = (1, -1);
            return Ok(fmt);
        } else if &s[..4] == b"TBI\x01" {
            set(&mut fmt, Category::IndexFile, Format::Tbi);
            return Ok(fmt);
        } else if extension == "gzi" {
            set(&mut fmt, Category::IndexFile, Format::Gzi);
            return Ok(fmt);
        }
    } else if len >= 16 && &s[..16] == b"##fileformat=VCF" {
        set(&mut fmt, Category::VariantData, Format::Vcf);
        if len >= 21 && s[16] == b'v' {
            fmt.version = parse_version(&s[17..len]);
        }
        return Ok(fmt);
    } else if len >= 4
        && s[0] == b'@'
        && matches!(
            &s[..4],
            b"@HD\t" | b"@SQ\t" | b"@RG\t" | b"@PG\t" | b"@CO\t"
        )
    {
        set(&mut fmt, Category::SequenceData, Format::Sam);
        fmt.version = if len >= 9 && &s[..7] == b"@HD\tVN:" {
            parse_version(&s[7..len])
        } else {
            (1, -1)
        };
        return Ok(fmt);
    } else if len >= 8 && &s[..4] == b"d4\xdd\xdd" {
        set(&mut fmt, Category::RegionList, Format::D4);
        return Ok(fmt);
    } else if cmp_nonblank(b"{\"htsget\":", &s) {
        set(&mut fmt, Category::Unknown, Format::Htsget);
        return Ok(fmt);
    } else if len > 8 && &s[..8] == b"crypt4gh" {
        set(&mut fmt, Category::Unknown, Format::Crypt4gh);
        return Ok(fmt);
    } else if s[0] == b'>' && is_fastaq(&s) {
        set(&mut fmt, Category::SequenceData, Format::Fasta);
        return Ok(fmt);
    } else if s[0] == b'@' && is_fastaq(&s) {
        set(&mut fmt, Category::SequenceData, Format::Fastq);
        return Ok(fmt);
    }
    let (n, columns, complete) = parse_tabbed_text(&s, 24);
    if n > 0 {
        if colmatch(&columns, b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+") >= 9 + 2 * usize::from(complete)
        {
            set(&mut fmt, Category::SequenceData, Format::Sam);
            fmt.version = (1, -1);
            return Ok(fmt);
        } else if fmt.compression == Compression::Gzip && colmatch(&columns, b"iiiiii") == 6 {
            set(&mut fmt, Category::IndexFile, Format::Crai);
            return Ok(fmt);
        } else if extension.contains("fqi") && colmatch(&columns, b"Ziiiii") == 6 {
            set(&mut fmt, Category::IndexFile, Format::Fqi);
            return Ok(fmt);
        } else if extension.contains("fai") && colmatch(&columns, b"Ziiii") == 5 {
            set(&mut fmt, Category::IndexFile, Format::Fai);
            return Ok(fmt);
        } else if colmatch(&columns, b"Zii+") >= 3 {
            set(&mut fmt, Category::RegionList, Format::Bed);
            return Ok(fmt);
        }
    }
    if is_text_only(&s) {
        fmt.format = Format::Text;
    }
    Ok(fmt)
}

/// `cmp_nonblank(key, u, ulim) == 0`.
fn cmp_nonblank(key: &[u8], u: &[u8]) -> bool {
    let mut i = 0;
    let mut k = 0;
    while k < key.len() {
        if i >= u.len() {
            return false;
        }
        if matches!(u[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
            i += 1;
        } else if u[i] != key[k] {
            return false;
        } else {
            i += 1;
            k += 1;
        }
    }
    true
}

enum Stream<'a> {
    Plain(HFile<'a>),
    Bgzf(Box<BgzfReader<'a>>),
    Cram(Box<crate::cram::CramReader<'a>>),
}

/// An `htsFile` open for reading.
pub struct HtsFile<'a> {
    pub fn_: String,
    pub format: HtsFormat,
    stream: Stream<'a>,
    line: Vec<u8>,
    line_pending: bool,
    pub lineno: i64,
    /// `fn_aux`: the reference given by `--reference` / `reference=`.
    pub fn_aux: Option<String>,
    /// `fp->filter` (the `filter=` input option): records it rejects are skipped by
    /// `sam_read1`.
    pub filter: Option<crate::expr::HtsFilter>,
    /// What the last `read1` left in C's `errno` that callers print: `ENOENT` after an
    /// aux lookup of the filter found nothing, the stream's `errno` after a failed read.
    pub errno_event: Option<Errno>,
    /// fd 0 for an `fn_aux` named `"-"` (`hopen("-", "r")` in the header builder).
    aux_stdin: Option<AuxStdin<'a>>,
    /// `fp->state` of a FASTA / FASTQ file: made by the first `fastq_*` option or read.
    fastq: Option<FastqState>,
    /// FASTA: `fp->line.s != NULL`, the next entry's `>` line (or, at the end, nothing) is
    /// in `line` (sam.c:3953-3961).
    fx_line_set: bool,
    /// The worker threads' side of reading uncompressed SAM text.
    text: Option<Box<TextAhead>>,
}

/// Standard input as the header builder's `hopen("-", "r")` reaches it.
enum AuxStdin<'a> {
    /// The input file is not standard input: fd 0 is lent as it is.
    Lent(StdinSource<'a>),
    /// The input file reads standard input too: a second `hFILE` on fd 0 (a duplicated
    /// handle, sharing the file position as C's two `hdopen(STDIN_FILENO)` do). An
    /// injected test stream cannot be shared: then there is none (`EBADF`).
    Dup(std::fs::File),
}

impl std::fmt::Debug for HtsFile<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HtsFile")
            .field("fn", &self.fn_)
            .field("format", &self.format)
            .finish_non_exhaustive()
    }
}

/// What an open failure reports: `errno`, already logged as htslib logs it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OpenError(pub Errno);

impl<'a> HtsFile<'a> {
    /// `hts_open_format(fn, "r", fmt)`; `"-"` reads `stdin`.
    pub fn open(
        fname: &str,
        stdin: Option<StdinSource<'a>>,
        fn_aux: Option<&str>,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenError> {
        Self::open_after(fname, stdin, fn_aux, None, log)
    }

    /// [`HtsFile::open`] with `prior`, C's global `errno` before the call: a failure that
    /// sets none of its own reports that one.
    pub fn open_after(
        fname: &str,
        stdin: Option<StdinSource<'a>>,
        fn_aux: Option<&str>,
        prior: Option<Errno>,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenError> {
        Self::open_inner(fname, stdin, fn_aux, prior, false, log)
    }

    /// `hopen(fn, "r")` then `hts_hopen(hf, fn, "r")` (cram_size.c): the name is opened as
    /// it is (no `##idx##` cut); a failed `hopen` logs nothing, a failure after it only
    /// `hts_hopen`'s line.
    pub fn hopen_open(
        fname: &str,
        stdin: Option<StdinSource<'a>>,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenError> {
        Self::open_inner(fname, stdin, None, None, true, log)
    }

    fn open_inner(
        fname: &str,
        stdin: Option<StdinSource<'a>>,
        fn_aux: Option<&str>,
        prior: Option<Errno>,
        hopen_only: bool,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenError> {
        let path = match fname.find(HTS_IDX_DELIM) {
            Some(p) if !hopen_only => &fname[..p],
            _ => fname,
        };
        let fail = |log: &mut Log<'_>, e: Errno| {
            if !hopen_only {
                log.error(
                    "hts_open_format",
                    format!("Failed to open file \"{path}\" : {}", e.strerror()),
                );
            }
            OpenError(e)
        };
        // fd 0 goes to the input when it is "-", otherwise it stays available for an
        // `fn_aux` of "-" (header.c:1445); both at once share it through a duplicate
        let (stdin, aux_stdin) = if crate::hfile::names_stdin(path) {
            let dup = stdin.as_ref().and_then(StdinSource::try_dup);
            (stdin, dup.map(AuxStdin::Dup))
        } else {
            (None, stdin.map(AuxStdin::Lent))
        };
        // hopen(fn, smode): URL schemes, "-", or a local file (a directory opens, as on
        // Linux, and fails on the first read, in format detection)
        let mut hf = match crate::hfile::hopen(path, stdin, log) {
            Ok(h) => h,
            Err(e) => return Err(fail(log, e)),
        };
        let hopen_fail = |log: &mut Log<'_>, e: Errno| {
            log.error("hts_hopen", format!("Failed to open file {path}"));
            fail(log, e)
        };
        let format = match detect_format(&mut hf, Some(path)) {
            Ok(f) => f,
            Err(Errno::Other(0)) => {
                // no errno of its own (an xz peek the decoder rejects): C's errno is
                // whatever it was, printed only when not 0
                log.error("hts_hopen", format!("Failed to open file {path}"));
                let suffix = prior.map_or(String::new(), |e| format!(" : {}", e.strerror()));
                if !hopen_only {
                    log.error(
                        "hts_open_format",
                        format!("Failed to open file \"{path}\"{suffix}"),
                    );
                }
                return Err(OpenError(prior.unwrap_or(Errno::Other(0))));
            }
            Err(e) => return Err(hopen_fail(log, e)),
        };
        let stream = match format.format {
            // bgzf_hopen: bgzf_read_init with no file name (refuses RAZF itself)
            Format::Binary | Format::Bam | Format::Bcf => match BgzfReader::new(hf, None, log) {
                Ok(b) => Stream::Bgzf(Box::new(b)),
                Err(e) => return Err(hopen_fail(log, e)),
            },
            // cram_dopen; on failure hts_open_format prints errno only when it is not 0
            Format::Cram => match crate::cram::CramReader::open(hf, path, log) {
                Ok(r) => Stream::Cram(Box::new(r)),
                Err(crate::cram::CramOpenError(e)) => {
                    let e = e.or(prior);
                    log.error("hts_hopen", format!("Failed to open file {path}"));
                    let suffix = e.map_or(String::new(), |e| format!(" : {}", e.strerror()));
                    if !hopen_only {
                        log.error(
                            "hts_open_format",
                            format!("Failed to open file \"{path}\"{suffix}"),
                        );
                    }
                    return Err(OpenError(e.unwrap_or(Errno::Other(0))));
                }
            },
            // hts_crypt4gh_redirect -> hopen("crypt4gh:FN") -> the built-in
            // `crypt4gh_needed` handler (hfile.c:938)
            Format::Crypt4gh => {
                let e = crate::hfile::crypt4gh_needed(&format!("crypt4gh:{path}"), log);
                return Err(hopen_fail(log, e));
            }
            Format::Empty
            | Format::Text
            | Format::Bed
            | Format::Fasta
            | Format::Fastq
            | Format::Sam
            | Format::Vcf => {
                if format.compression == Compression::None {
                    Stream::Plain(hf)
                } else {
                    match BgzfReader::new(hf, None, log) {
                        Ok(b) => Stream::Bgzf(Box::new(b)),
                        Err(e) => return Err(hopen_fail(log, e)),
                    }
                }
            }
            // EFTYPE; this includes an htsget ticket on purpose: following it
            // (hopen_htsget_redirect) is remote I/O, out of scope for this port
            _ => return Err(hopen_fail(log, Errno::NoExec)),
        };
        Ok(Self {
            fn_: path.to_string(),
            format,
            stream,
            line: Vec::new(),
            line_pending: false,
            lineno: 0,
            fn_aux: fn_aux.map(str::to_string),
            filter: None,
            errno_event: None,
            aux_stdin,
            fastq: None,
            fx_line_set: false,
            text: None,
        })
    }

    /// `hts_set_opt` for the `fastq_*` options (hts.c:1932-1958): on a FASTA / FASTQ file
    /// `fastq_state_set` (the state is made at the first option); on any other format they
    /// do nothing. `key` is the option's name as `hts_opt_add` accepts it (lower or upper
    /// case), `val` its value (`None`: a NULL list, as `import -T '*'` passes it). `Err`
    /// when a `fastq_umi_regex` does not compile (logged).
    pub fn set_fastq_opt(
        &mut self,
        key: &str,
        val: Option<&[u8]>,
        log: &mut Log<'_>,
    ) -> Result<(), ()> {
        let fastq = match self.format.format {
            Format::Fastq => true,
            Format::Fasta => false,
            _ => return Ok(()),
        };
        let x = self
            .fastq
            .get_or_insert_with(|| FastqState::new(if fastq { b'@' } else { b'>' }));
        match key.to_ascii_lowercase().as_str() {
            "fastq_casava" => x.set_casava(),
            "fastq_name2" => x.set_name2(),
            "fastq_rnum" => x.set_rnum(),
            "fastq_aux" => x.set_aux(val, log),
            "fastq_barcode" => x.set_barcode(val.unwrap_or(b"")),
            "fastq_umi" => x.set_umi(val, log),
            "fastq_umi_regex" => return x.set_umi_regex(val.unwrap_or(b""), log),
            _ => {}
        }
        Ok(())
    }

    /// `hts_getline(fp, KS_SEP_LINE, &fp->line)`.
    fn getline(&mut self, log: &mut Log<'_>) -> i32 {
        // hts_getline reads only plain, gzip and BGZF text: an xz (or bzip2, zstd, CRAM)
        // stream fails before the line count moves
        if !matches!(
            self.format.compression,
            Compression::None | Compression::Gzip | Compression::Bgzf
        ) {
            log.error("hts_getline", "Unsupported compressed format");
            return -2;
        }
        let ret = match &mut self.stream {
            Stream::Plain(hf) => {
                self.line.clear();
                let mut failed = false;
                loop {
                    match hf.getln(&mut self.line) {
                        Ok(0) => break,
                        Ok(_) => {
                            if self.line.last() == Some(&b'\n') {
                                break;
                            }
                        }
                        Err(_) => {
                            failed = true;
                            break;
                        }
                    }
                }
                if self.line.is_empty() {
                    if failed || hf.err.is_some() { -2 } else { -1 }
                } else {
                    if self.line.last() == Some(&b'\n') {
                        self.line.pop();
                        if self.line.last() == Some(&b'\r') {
                            self.line.pop();
                        }
                    }
                    i32::try_from(self.line.len()).unwrap_or(i32::MAX)
                }
            }
            Stream::Bgzf(b) => b.getline(&mut self.line, log),
            Stream::Cram(_) => -2,
        };
        self.lineno += 1;
        ret
    }

    /// `hts_getline(fp, KS_SEP_LINE, str)`: the next line without "\n" / "\r\n" in `out`;
    /// its length, -1 at end of file, -2 on a read error.
    pub fn hts_getline(&mut self, out: &mut Vec<u8>, log: &mut Log<'_>) -> i32 {
        let r = self.getline(log);
        out.clear();
        out.extend_from_slice(&self.line);
        r
    }

    fn peek_byte(&mut self, log: &mut Log<'_>) -> i32 {
        match &mut self.stream {
            Stream::Bgzf(b) => b.peek(log),
            Stream::Plain(hf) => match hf.peek(1) {
                Ok(p) if !p.is_empty() => i32::from(p[0]),
                Ok(_) => -1,
                Err(_) => -2,
            },
            Stream::Cram(_) => -2,
        }
    }

    /// `sam_hdr_read`: `Err(errno)` when there is no header (anything logged already).
    pub fn hdr_read(&mut self, log: &mut Log<'_>) -> Result<SamHdr, Option<Errno>> {
        match self.format.format {
            Format::Bam => {
                let Stream::Bgzf(b) = &mut self.stream else {
                    return Err(None);
                };
                let h = bam_hdr_read(b, log).ok_or(None)?;
                h.sanitise(log).ok_or(None)
            }
            Format::Sam => {
                let h = self.build_from_sam_file(log).ok_or(None)?;
                h.sanitise(log).ok_or(None)
            }
            // sam_hdr_sanitise(sam_hdr_dup(fd->header))
            Format::Cram => {
                let Stream::Cram(c) = &self.stream else {
                    return Err(None);
                };
                c.header.dup().sanitise(log).ok_or(None)
            }
            Format::Fasta | Format::Fastq => Ok(SamHdr::new()),
            Format::Empty => Err(Some(Errno::Pipe)),
            _ => Err(Some(Errno::NoExec)),
        }
    }

    /// `sam_hdr_build_from_sam_file`.
    fn build_from_sam_file(&mut self, log: &mut Log<'_>) -> Option<SamHdr> {
        let mut hrecs = Hrecs::new();
        let mut text: Vec<u8> = Vec::new();
        let mut next_c: i32 = i32::from(b'@');
        let mut ret: i32 = 0;
        let mut lno = 0usize;
        let mut sq_count = 0usize;
        let mut an_count = 0usize;
        let mut ids: Vec<usize> = Vec::new();
        while next_c == i32::from(b'@') {
            ret = self.getline(log);
            if ret < 0 {
                break;
            }
            lno += 1;
            if self.line.first() != Some(&b'@') {
                break;
            }
            let l = &self.line;
            if l.len() < 3 || !l[1].is_ascii_alphabetic() || !l[2].is_ascii_alphabetic() {
                crate::header::hrecs_error(
                    log,
                    "Header line does not have a two character key",
                    l,
                    lno,
                );
                return None;
            }
            if self.line.len() == 3 && &self.line[..3] == b"@CO" {
                self.line.push(b'\t');
            }
            let l = &self.line;
            let valid = match l[1] {
                b'H' => l[2] == b'D' && l.get(3) == Some(&b'\t'),
                b'S' => l[2] == b'Q' && l.get(3) == Some(&b'\t'),
                b'R' | b'P' => l[2] == b'G' && l.get(3) == Some(&b'\t'),
                b'C' => l[2] == b'O',
                _ => false,
            };
            if !valid {
                log.error(
                    "sam_hdr_build_from_sam_file",
                    "Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO",
                );
                let l = self.line.clone();
                warn_if_known_stderr(&l, log);
                return None;
            }
            let line = self.line.clone();
            let (id, _) = hrecs.parse_single_line(&line, lno, &mut sq_count, &mut an_count, log)?;
            if hrecs.line(id).typ != *b"HD" {
                ids.push(id);
            }
            text.extend_from_slice(&line);
            text.push(b'\n');
            next_c = self.peek_byte(log);
            if next_c < -1 {
                return None;
            }
        }
        if next_c == i32::from(b'@') {
            self.line_pending = !self.line.is_empty() && ret >= 0;
        } else {
            self.line.clear();
            self.line_pending = false;
        }
        if ret < -1 {
            return None;
        }
        if sq_count == 0
            && let Some(aux) = self.fn_aux.clone()
        {
            let fai = match aux.find(HTS_IDX_DELIM) {
                Some(p) => aux[p + HTS_IDX_DELIM.len()..].to_string(),
                None => aux.clone(),
            };
            // hopen(fai_fn, "r") (header.c:1445); "-" is fd 0, shared ("S" mode: hclose
            // does not close it). A failed open is `goto error` with no message.
            let aux = match &mut self.aux_stdin {
                Some(AuxStdin::Lent(s)) => Some(s.reborrow()),
                Some(AuxStdin::Dup(f)) => Some(StdinSource::File(f)),
                None => None,
            };
            let Ok(mut f) = crate::hfile::hopen(&fai, aux, log) else {
                return None;
            };
            // header.c: `while (line.l = 0, khgetline(&line, f) >= 0)`
            let mut kl = crate::hfile::KLine::default();
            loop {
                kl.s.clear();
                if !crate::hfile::khgetline(&mut kl, &mut f) {
                    break;
                }
                let line = &kl.s[..];
                let Some(tab) = line.iter().position(|&c| c == b'\t') else {
                    continue;
                };
                let ln = crate::record::strtol(&line[tab..], 10).0;
                let start = text.len();
                text.extend_from_slice(b"@SQ\tSN:");
                text.extend_from_slice(&line[..tab]);
                text.extend_from_slice(b"\tLN:");
                crate::kstring::kputll(ln, &mut text);
                text.push(b'\n');
                let chunk = text[start..].to_vec();
                let (id, _) =
                    hrecs.parse_single_line(&chunk, lno, &mut sq_count, &mut an_count, log)?;
                ids.push(id);
            }
            // header.c:1482: `if (hclose(f) != 0)`, the error a read left (a directory
            // read fails EISDIR on Linux, a closed fd 0 EBADF)
            if f.err.is_some() || f.seek_err.is_some() {
                log.error(
                    "sam_hdr_build_from_sam_file",
                    format!("Error on closing {fai}"),
                );
                return None;
            }
        }
        for id in ids {
            hrecs.update_hashes(id, log).ok()?;
        }
        let mut h = SamHdr {
            text: Some(text),
            hrecs: Some(hrecs),
            ..SamHdr::default()
        };
        h.update_target_arrays(0);
        Some(h)
    }

    /// `sam_read1`: >= 0 = a record, -1 = end of file, < -1 = error. Records the
    /// `filter=` expression rejects are skipped; a failing filter is -2.
    pub fn read1(&mut self, h: &mut SamHdr, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        loop {
            // C callers clear errno before their read loop: only an errno this read sets
            // counts (one left by the header reader's EOF check is not new)
            let before = self.errno();
            let ret = self.read1_raw(h, b, log);
            if ret < -1
                && let Some(e) = self.errno()
                && Some(e) != before
            {
                self.errno_event = Some(e);
            }
            // sam_read1 returns fastq_parse1's result at once: no filter (sam.c:4303-4313)
            let fastx = matches!(self.format.format, Format::Fasta | Format::Fastq);
            let pass = match &mut self.filter {
                Some(f) if ret >= 0 && !fastx => {
                    let (p, e) = crate::expr::sam_passes_filter_errno(h, b, f, log);
                    if e.is_some() {
                        self.errno_event = e;
                    }
                    p
                }
                _ => 1,
            };
            if pass == 0 {
                continue;
            }
            return if pass < 0 { -2 } else { ret };
        }
    }

    /// [`HtsFile::read1`] for a caller that wants only `b.core`: the same record, result,
    /// messages and state, but `b.data` may be empty.
    pub fn read1_core(&mut self, h: &mut SamHdr, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        match self.read1_in_place::<false>(h, b) {
            Some((r, _)) => r,
            None => self.read1(h, b, log),
        }
    }

    /// [`HtsFile::read1`] for a caller that wants `b.core`, the name and `bam_endpos` (the
    /// second value, of a record that was read): `b.data` may end behind the name.
    pub fn read1_head(&mut self, h: &mut SamHdr, b: &mut Bam1, log: &mut Log<'_>) -> (i32, i64) {
        if let Some(r) = self.read1_in_place::<true>(h, b) {
            return r;
        }
        let r = self.read1(h, b, log);
        (r, if r >= 0 { b.endpos() } else { 0 })
    }

    /// The records will be asked for with [`HtsFile::read1_in_block`]: the workers prepare
    /// for it.
    pub fn mark_records(&mut self) {
        if self.format.format == Format::Bam
            && let Stream::Bgzf(b) = &mut self.stream
        {
            b.mark_records();
        }
    }

    /// [`HtsFile::read1`] when the next record is one that becomes a line of SAM text as it
    /// lies in its block: its `core` in `b`, whose data are empty, and where it lies, for
    /// [`crate::samout::SamOut::write1_in_block`]. `None`: nothing happened.
    #[inline]
    pub fn read1_in_block(&mut self, h: &SamHdr, b: &mut Bam1) -> Option<(i32, InBlock)> {
        let Stream::Bgzf(bg) = &mut self.stream else {
            return None;
        };
        if !bg.marked() {
            return None;
        }
        let from = bg.block_at_hand()?.1 + 4 + 32;
        let (r, _) = self.read1_in_place::<false>(h, b)?;
        // (the length counts its own 4 bytes)
        let to = from - 36 + r as usize;
        Some((r, InBlock { from, to }))
    }

    /// The block the last [`InBlock`] is in.
    pub(crate) fn block_at_hand(&self) -> Option<(&Buffer, &Buffers)> {
        let Stream::Bgzf(bg) = &self.stream else {
            return None;
        };
        bg.block_at_hand().map(|(b, _, home)| (b, home))
    }

    /// The next record of a BAM without its data, or (with `NAME`) with no more of it than
    /// the name, and its `bam_endpos`. `None`, and nothing happened, when there is more to
    /// it than that.
    #[inline]
    fn read1_in_place<const NAME: bool>(&mut self, h: &SamHdr, b: &mut Bam1) -> Option<(i32, i64)> {
        let Stream::Bgzf(bg) = &mut self.stream else {
            return None;
        };
        if self.format.format != Format::Bam || self.filter.is_some() {
            return None;
        }
        let rec = bg.peek_sized()?;
        let o = ordinary(rec)?;
        let n = h.n_targets() as i64;
        let (t, m) = (i64::from(o.core.tid), i64::from(o.core.mtid));
        if t >= n || t < -1 || m >= n || m < -1 {
            return None;
        }
        b.core = o.core;
        b.data.clear();
        if NAME {
            b.data.extend_from_slice(&rec[32..32 + o.l_qname]);
            b.data.resize(usize::from(o.core.l_qname), 0);
        }
        let len = 4 + rec.len();
        bg.pass(len);
        Some((len as i32, o.core.pos + o.rlen))
    }

    /// The record of the next line of SAM text, if a worker has parsed it: then the line is
    /// read. `false`: nothing happened.
    fn take_line(&mut self, h: &SamHdr, b: &mut Bam1) -> bool {
        match (&mut self.stream, &mut self.text) {
            (Stream::Bgzf(bg), _) => bg.take_line(h, b),
            (Stream::Plain(hf), Some(t)) => t.take(hf, h, b),
            _ => false,
        }
    }

    /// One record of `sam_read1` before the filter.
    fn read1_raw(&mut self, h: &mut SamHdr, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        if let Stream::Cram(c) = &mut self.stream {
            let r = c.read1(b, log);
            if let Some(e) = c.errno_event.take() {
                self.errno_event = Some(e);
            }
            return r;
        }
        match self.format.format {
            Format::Bam => {
                let Stream::Bgzf(bg) = &mut self.stream else {
                    return -2;
                };
                let mut left = None;
                let ret = bam_read1_left(bg, b, log, &mut left);
                if ret >= 0 {
                    let n = h.n_targets() as i64;
                    let (t, m) = (i64::from(b.core.tid), i64::from(b.core.mtid));
                    if t >= n || t < -1 || m >= n || m < -1 {
                        bg.errno = Some(Errno::Range);
                        return -3;
                    }
                }
                if left.is_some() {
                    self.errno_event = left;
                }
                ret
            }
            Format::Sam => {
                if self.line_pending {
                    self.line_pending = false;
                    let (ret, left) = sam_parse1_errno(&self.line, h, b, log);
                    if left.is_some() {
                        self.errno_event = left;
                    }
                    self.line.clear();
                    return ret;
                }
                loop {
                    if self.take_line(h, b) {
                        self.lineno += 1;
                        return 0;
                    }
                    let r = self.getline(log);
                    if r < 0 {
                        return r;
                    }
                    let (ret, left) = sam_parse1_errno(&self.line, h, b, log);
                    if left.is_some() {
                        self.errno_event = left;
                    }
                    self.line.clear();
                    if ret < 0 {
                        log.warning(
                            "sam_read1_sam",
                            format!("Parse error at line {}", self.lineno),
                        );
                        if h.ignore_sam_err {
                            continue;
                        }
                    }
                    return ret;
                }
            }
            Format::Fasta | Format::Fastq => self.fastq_parse1(b, log),
            _ => -3,
        }
    }

    /// `fastq_parse1` (sam.c:3948-4150): the next FASTA / FASTQ entry as an unaligned
    /// record. 0 or more on success (`l_data`), -1 at the end, -2 on a damaged entry or a
    /// read error.
    fn fastq_parse1(&mut self, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let fastq = self.format.format == Format::Fastq;
        let name = if !fastq && self.fx_line_set {
            // For FASTA we've already read the >name line; steal it
            if self.line.is_empty() {
                return -1; // EOF
            }
            self.fx_line_set = false;
            std::mem::take(&mut self.line)
        } else {
            let ret = self.getline(log);
            if ret == -1 {
                return -1; // EOF
            } else if ret < -1 {
                return ret; // ERR
            }
            std::mem::take(&mut self.line)
        };
        let prefix = if fastq { b'@' } else { b'>' };
        if name.first() != Some(&prefix) {
            return -2;
        }
        // Seq
        let mut seq = Vec::new();
        loop {
            let ret = self.getline(log);
            if !fastq {
                self.fx_line_set = true;
            }
            if ret < 0 && (fastq || ret < -1) {
                return -2;
            }
            if ret == -1 || self.line.first() == Some(&if fastq { b'+' } else { b'>' }) {
                break;
            }
            seq.extend_from_slice(&self.line);
        }
        // Qual
        let mut qual = Vec::new();
        if fastq {
            let mut remainder = seq.len();
            loop {
                if self.getline(log) < 0 {
                    return -2;
                }
                if self.line.len() > remainder {
                    return -2;
                }
                qual.extend_from_slice(&self.line);
                remainder -= self.line.len();
                if remainder == 0 {
                    break;
                }
            }
            for q in &mut qual {
                *q = q.wrapping_sub(b'!');
            }
        }
        let x = self.fastq.get_or_insert_with(|| FastqState::new(prefix));
        let mut errno = None;
        let ret = x.parse_record(
            &name,
            &seq,
            fastq.then_some(qual.as_slice()),
            b,
            &mut errno,
            log,
        );
        if errno.is_some() {
            self.errno_event = errno;
        }
        ret
    }

    /// `sam_read1(fp, NULL, b)`: `import` reads its inputs without their header
    /// (bam_import.c:334). A BAM record's reference ids are not checked; a SAM line is
    /// parsed as [`sam_parse1_null_header`] parses it; the `filter=` expression sees an
    /// empty header (C's NULL: its header lookups give no name and no library either).
    pub fn read1_no_header(&mut self, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let mut h = SamHdr::new();
        loop {
            let before = self.errno();
            let ret = match self.format.format {
                Format::Bam => {
                    let Stream::Bgzf(bg) = &mut self.stream else {
                        return -2;
                    };
                    let mut left = None;
                    let ret = bam_read1_left(bg, b, log, &mut left);
                    if left.is_some() {
                        self.errno_event = left;
                    }
                    ret
                }
                Format::Sam => {
                    let r = self.getline(log);
                    if r < 0 {
                        r
                    } else {
                        let (ret, left) = sam_parse1_null_header(&self.line, b, log);
                        if left.is_some() {
                            self.errno_event = left;
                        }
                        self.line.clear();
                        if ret < 0 {
                            log.warning(
                                "sam_read1_sam",
                                format!("Parse error at line {}", self.lineno),
                            );
                        }
                        ret
                    }
                }
                _ => self.read1_raw(&mut h, b, log),
            };
            if ret < -1
                && let Some(e) = self.errno()
                && Some(e) != before
            {
                self.errno_event = Some(e);
            }
            let fastx = matches!(self.format.format, Format::Fasta | Format::Fastq);
            let pass = match &mut self.filter {
                Some(f) if ret >= 0 && !fastx => {
                    let (p, e) = crate::expr::sam_passes_filter_errno(&mut h, b, f, log);
                    if e.is_some() {
                        self.errno_event = e;
                    }
                    p
                }
                _ => 1,
            };
            if pass == 0 {
                continue;
            }
            return if pass < 0 { -2 } else { ret };
        }
    }

    /// `hts_set_opt(fp, HTS_OPT_THREAD_POOL, &p)`: the pool's workers inflate the blocks of
    /// a BGZF or CRAM input and parse the lines of SAM text ahead of the reader. What is
    /// read, said and returned stays the same. `None`: no threads, nothing changes.
    pub fn set_threads(&mut self, pool: Option<&Pool>) {
        let Some(pool) = pool else {
            return;
        };
        let sam = self.format.format == Format::Sam;
        match &mut self.stream {
            Stream::Bgzf(b) => {
                b.set_threads(pool);
                if sam {
                    b.parse_lines();
                }
            }
            Stream::Cram(c) => c.set_threads(pool),
            Stream::Plain(_) if sam && self.format.compression == Compression::None => {
                self.text = Some(Box::new(TextAhead::new(pool)));
            }
            Stream::Plain(_) => {}
        }
    }

    /// `hts_check_EOF`: 1 present, 0 absent, 2 not seekable, 3 format has no EOF block, -1 error.
    pub fn check_eof(&mut self) -> i32 {
        if let Stream::Cram(c) = &mut self.stream {
            return c.check_eof();
        }
        if self.format.compression == Compression::Bgzf
            && let Stream::Bgzf(b) = &mut self.stream
        {
            return b.check_eof();
        }
        3
    }

    /// What `hts_close` would return now (0, or -1 when the stream had an error).
    pub fn close_status(&self) -> i32 {
        match &self.stream {
            Stream::Bgzf(b) if b.errcode != 0 || b.hf.err.is_some() || b.hf.seek_err.is_some() => {
                -1
            }
            Stream::Plain(h) if h.err.is_some() || h.seek_err.is_some() => -1,
            Stream::Cram(c) if c.hfile().err.is_some() || c.hfile().seek_err.is_some() => -1,
            _ => 0,
        }
    }

    /// CRAM: the "EOF marker is absent" warning waits for [`HtsFile::close_log`] (a no-op
    /// off CRAM).
    pub fn defer_eof_warning(&mut self) {
        if let Stream::Cram(c) = &mut self.stream {
            c.defer_eof_warning = true;
        }
    }

    /// `hts_close` for a reader with its log: the CRAM "EOF marker is absent" warning
    /// (hts.c `hts_close`, when [`HtsFile::defer_eof_warning`] asked for it), then
    /// [`HtsFile::close`].
    pub fn close_log(mut self, log: &mut Log<'_>) -> i32 {
        self.close_eof_warning(log);
        self.close()
    }

    /// The deferred CRAM "EOF marker is absent" warning of `hts_close` (by the reader's
    /// last state), logged once: for a caller that keeps the file until it is dropped and
    /// checks [`HtsFile::close_status`].
    pub fn close_eof_warning(&mut self, log: &mut Log<'_>) {
        if let Stream::Cram(c) = &mut self.stream
            && c.defer_eof_warning
            && c.eof == 2
            && !c.eof_warned
        {
            c.eof_warned = true;
            log.warning(
                "hts_close",
                "EOF marker is absent. The input is probably truncated",
            );
        }
    }

    /// `hts_close` for a reader: 0, or -1 when the stream had an error.
    pub fn close(self) -> i32 {
        match &self.stream {
            Stream::Bgzf(b) if b.errcode != 0 || b.hf.err.is_some() || b.hf.seek_err.is_some() => {
                -1
            }
            Stream::Plain(h) if h.err.is_some() || h.seek_err.is_some() => -1,
            Stream::Cram(c) if c.hfile().err.is_some() || c.hfile().seek_err.is_some() => -1,
            _ => 0,
        }
    }

    /// The `errno` `hts_close` would leave: `hclose` sets it to the `has_errno` a failed read
    /// or `hseek` left on the stream (hfile.c `hclose`). `None`: it leaves `errno` alone.
    pub fn close_errno(&self) -> Option<Errno> {
        let h = match &self.stream {
            Stream::Bgzf(b) => &b.hf,
            Stream::Plain(h) => h,
            Stream::Cram(c) => c.hfile(),
        };
        h.err.or(h.seek_err)
    }

    /// `fp->fp.bgzf` (`None` for an uncompressed text stream).
    pub fn bgzf_mut(&mut self) -> Option<&mut BgzfReader<'a>> {
        match &mut self.stream {
            Stream::Bgzf(b) => Some(b.as_mut()),
            Stream::Plain(_) | Stream::Cram(_) => None,
        }
    }

    /// `bgzf_tell(fp->fp.bgzf)` (`None` for an uncompressed text stream).
    pub fn bgzf_tell(&self) -> Option<u64> {
        match &self.stream {
            Stream::Bgzf(b) => Some(b.tell()),
            Stream::Plain(_) | Stream::Cram(_) => None,
        }
    }

    /// Tells a CRAM reader where the caller left C's global `errno` (what a short reference
    /// read reports, cram_io.c:3008); no effect on other formats.
    pub fn set_errno(&mut self, e: Option<Errno>) {
        if let Stream::Cram(c) = &mut self.stream {
            c.errno = e;
        }
    }

    /// The `errno` C's global would hold after what this file did so far (see
    /// [`BgzfReader::errno`]); `None` = unchanged.
    pub fn errno(&self) -> Option<Errno> {
        match &self.stream {
            Stream::Bgzf(b) => b.last_errno(),
            Stream::Plain(h) => h.err,
            Stream::Cram(c) => c.errno,
        }
    }

    /// `hts_get_format(fp)`.
    pub fn get_format(&self) -> HtsFormat {
        self.format
    }

    /// `fp->is_bgzf` (BAM, BGZF- or gzip-compressed text).
    pub fn is_bgzf(&self) -> bool {
        matches!(self.stream, Stream::Bgzf(_))
    }

    /// `fp->is_cram`.
    pub fn is_cram(&self) -> bool {
        matches!(self.stream, Stream::Cram(_))
    }

    /// `bgzf_seek(fp->fp.bgzf, off, SEEK_SET)`: `Err(errno)` as C leaves it (`None` when
    /// the seek failed without a system call, e.g. on a plain gzip stream).
    pub fn bgzf_seek(&mut self, off: u64) -> Result<(), Option<Errno>> {
        match &mut self.stream {
            Stream::Bgzf(b) => {
                let before = b.errno;
                b.errno = None;
                if b.seek(off) < 0 {
                    let e = b.errno;
                    if e.is_none() {
                        b.errno = before;
                    }
                    return Err(e);
                }
                b.errno = before;
                Ok(())
            }
            Stream::Plain(_) | Stream::Cram(_) => Err(None),
        }
    }

    /// `bgzf_tell(fp->fp.bgzf)` (0 for an uncompressed stream).
    pub fn tell(&self) -> u64 {
        self.bgzf_tell().unwrap_or(0)
    }

    /// `hts_set_opt` / `hts_opt_apply` for the CRAM options of an input (`key` lower case,
    /// as `hts_opt_add` names them; `ival` the integer value it parsed, `sval` the text).
    /// Other formats ignore them (`hts_set_opt` returns 0). `Err(errno)` on failure, after
    /// the messages C logs.
    pub fn set_cram_opt(
        &mut self,
        key: &str,
        ival: i64,
        sval: &[u8],
        log: &mut Log<'_>,
    ) -> Result<(), Option<Errno>> {
        match &mut self.stream {
            Stream::Cram(c) => c.set_option(key, ival, sval, log),
            _ => Ok(()),
        }
    }

    /// The CRAM reader of a CRAM input.
    pub fn cram_mut(&mut self) -> Option<&mut crate::cram::CramReader<'a>> {
        match &mut self.stream {
            Stream::Cram(c) => Some(c.as_mut()),
            _ => None,
        }
    }

    /// `cram_get_refs(fp)`: the reference table of a CRAM input, `None` for any other.
    pub fn cram_refs(&self) -> Option<crate::cram::refs::SharedRefs> {
        match &self.stream {
            Stream::Cram(c) => Some(std::rc::Rc::clone(&c.store.refs)),
            _ => None,
        }
    }

    /// `hts_set_opt(fp, CRAM_OPT_SHARED_REF, refs)`: the CRAM input uses `refs` (whole
    /// sequences from now on); nothing on any other input (`hts_set_opt` returns 0).
    pub fn cram_share_refs(&mut self, refs: &crate::cram::refs::SharedRefs) {
        if let Stream::Cram(c) = &mut self.stream {
            c.store.share(refs);
        }
    }

    /// `fp->line.l = 0` (what `sam_readrec` does before each record): a SAM line kept back
    /// by the header reader is dropped.
    pub fn clear_line(&mut self) {
        self.line.clear();
        self.line_pending = false;
    }
}

/// `bam_hdr_read`.
pub fn bam_hdr_read(fp: &mut BgzfReader<'_>, log: &mut Log<'_>) -> Option<SamHdr> {
    match fp.check_eof() {
        n if n < 0 => {
            let _ = writeln!(
                log.err(),
                "[W::bam_hdr_read] bgzf_check_EOF: Input/output error"
            );
        }
        0 => log.warning(
            "bam_hdr_read",
            "EOF marker is absent. The input is probably truncated",
        ),
        _ => {}
    }
    let mut buf = [0u8; 4];
    if fp.read(&mut buf, log) != 4 || &buf != b"BAM\x01" {
        log.error("bam_hdr_read", "Invalid BAM binary header");
        return None;
    }
    let read_err = |log: &mut Log<'_>, n: i64| {
        if n < 0 {
            log.error("bam_hdr_read", "Error reading BGZF stream");
        } else {
            log.error("bam_hdr_read", "Truncated BAM header");
        }
    };
    let n = fp.read(&mut buf, log);
    if n != 4 {
        read_err(log, n);
        return None;
    }
    let l_text = u32::from_le_bytes(buf) as usize;
    let text = read_n(fp, l_text, log).map_err(|n| read_err(log, n)).ok()?;
    let n = fp.read(&mut buf, log);
    if n != 4 {
        read_err(log, n);
        return None;
    }
    let n_targets = i32::from_le_bytes(buf);
    if n_targets < 0 {
        log.error("bam_hdr_read", "Invalid BAM binary header");
        return None;
    }
    let mut names = Vec::new();
    let mut lens = Vec::new();
    for _ in 0..n_targets {
        let n = fp.read(&mut buf, log);
        if n != 4 {
            read_err(log, n);
            return None;
        }
        let name_len = i32::from_le_bytes(buf);
        if name_len <= 0 {
            log.error("bam_hdr_read", "Invalid BAM binary header");
            return None;
        }
        let mut name = read_n(fp, name_len as usize, log)
            .map_err(|n| read_err(log, n))
            .ok()?;
        if name.last() == Some(&0) {
            name.pop();
        } else if name_len == i32::MAX {
            log.error("bam_hdr_read", "Invalid BAM binary header");
            return None;
        }
        // a name is used up to its first NUL, as a C string
        if let Some(z) = name.iter().position(|&c| c == 0) {
            name.truncate(z);
        }
        let n = fp.read(&mut buf, log);
        if n != 4 {
            read_err(log, n);
            return None;
        }
        names.push(name);
        lens.push(u32::from_le_bytes(buf));
    }
    Some(SamHdr {
        text: Some(text),
        target_name: names,
        target_len: lens,
        ..SamHdr::default()
    })
}

/// Read exactly `n` bytes (growing as data arrives); `Err(bgzf_read result)` when short.
fn read_n(fp: &mut BgzfReader<'_>, n: usize, log: &mut Log<'_>) -> Result<Vec<u8>, i64> {
    let mut v = Vec::with_capacity(n.min(1 << 20));
    let mut chunk = vec![0u8; 1 << 16];
    let mut total: i64 = 0;
    while v.len() < n {
        let want = (n - v.len()).min(chunk.len());
        let r = fp.read(&mut chunk[..want], log);
        if r < 0 {
            return Err(r);
        }
        v.extend_from_slice(&chunk[..r as usize]);
        total += r;
        if (r as usize) < want {
            return Err(total);
        }
    }
    Ok(v)
}

/// Append exactly `n` bytes from `fp` to `data`, reserving at most 64 KiB ahead of the
/// bytes actually read; false when the input ends first or fails.
fn read_grow(fp: &mut BgzfReader<'_>, data: &mut Vec<u8>, n: usize, log: &mut Log<'_>) -> bool {
    const STEP: usize = 1 << 16;
    if let Some(s) = fp.read_in_block(n) {
        data.extend_from_slice(s);
        return true;
    }
    let mut left = n;
    while left > 0 {
        let k = left.min(STEP);
        let at = data.len();
        data.resize(at + k, 0);
        let r = fp.read(&mut data[at..], log);
        if r != k as i64 {
            data.truncate(at + usize::try_from(r).unwrap_or(0));
            return false;
        }
        left -= k;
    }
    true
}

/// Where a record's data lie in the block the reader has at hand: from the name on.
#[derive(Debug, Clone, Copy)]
pub struct InBlock {
    pub(crate) from: usize,
    pub(crate) to: usize,
}

/// An ordinary record: what [`bam_read1`] makes of its first 32 bytes, without a look at
/// anything but the length and the end of its name and its CIGAR.
struct Ordinary {
    core: Core,
    /// Length of the name as it is in the file, NUL included.
    l_qname: usize,
    /// `bam_cigar2rlen`, 1 for an unmapped read or a CIGAR that spans nothing: `bam_endpos`
    /// is `pos` plus this.
    rlen: i64,
}

/// `bam_read1` on the bytes behind `block_len`, when it takes them as they are. `None` for
/// what it refuses, repairs (a name without its NUL) or has to look at more closely (a CIGAR
/// that may be a placeholder for a `CG` tag): then [`bam_read1_left`] goes its usual way.
#[inline]
fn ordinary(rec: &[u8]) -> Option<Ordinary> {
    let (x, body) = rec.split_first_chunk::<32>()?;
    let u = |o: usize| u32::from_le_bytes([x[o], x[o + 1], x[o + 2], x[o + 3]]);
    let i = |o: usize| u(o).cast_signed();
    let (x2, x3) = (u(8), u(12));
    let l_qname = (x2 & 0xff) as usize;
    let n_cigar = x3 & 0xffff;
    let flag = (x3 >> 16) as u16;
    let l_qseq = i(16);
    let seq = usize::try_from(l_qseq).ok()?;
    let ops = body.get(l_qname..l_qname + 4 * n_cigar as usize)?;
    if l_qname < 1
        || body[l_qname - 1] != 0
        || body.len() - l_qname - ops.len() < seq.div_ceil(2) + seq
    {
        return None;
    }
    let l_extranul = l_qname.wrapping_neg() & 3;
    let mut core = Core {
        pos: i64::from(i(4)),
        tid: i(0),
        bin: (x2 >> 16) as u16,
        qual: (x2 >> 8) as u8,
        l_extranul: l_extranul as u8,
        flag,
        l_qname: (l_qname + l_extranul) as u16,
        n_cigar,
        l_qseq,
        mtid: i(20),
        mpos: i64::from(i(24)),
        isize: i64::from(i(28)),
    };
    let mut rlen = 1;
    let ops = ops.as_chunks::<4>().0;
    if let Some(first) = ops.first() {
        if u32::from_le_bytes(*first) == BAM_CSOFT_CLIP | (l_qseq.cast_unsigned() << 4) {
            return None;
        }
        let ops = ops.iter().map(|o| u32::from_le_bytes(*o));
        let (q, r) = cigar_lens(ops);
        let mapped = flag & BAM_FUNMAP == 0;
        if mapped && r != 0 {
            rlen = r;
        }
        if mapped && l_qseq > 0 && q != i64::from(l_qseq) {
            return None;
        }
        core.bin = reg2bin(core.pos, core.pos + rlen, 14, 5) as u16;
    }
    Some(Ordinary {
        core,
        l_qname,
        rlen,
    })
}

/// Where the records start in the bytes of a BGZF block that [`bam_read1`] takes as they are
/// and that become a line of SAM text without a word, each of them all in the block and with
/// more behind it. The block is taken to begin with a record, as those of samtools do. If it
/// does not the walk ends soon; but what is said of a place holds for the bytes there, however
/// the walk came to it.
pub(crate) fn plain_records(block: &[u8]) -> Vec<u16> {
    let mut v = Vec::with_capacity(256);
    let mut at = 0;
    while let Some((len, rest)) = block.get(at..).and_then(<[u8]>::split_first_chunk::<4>) {
        let len = u32::from_le_bytes(*len) as usize;
        if len >= rest.len() {
            break;
        }
        let rec = &rest[..len];
        let Ok(here) = u16::try_from(at) else {
            break;
        };
        if let Some(o) = ordinary(rec) {
            let seq = o.core.l_qseq as usize;
            let aux = 32 + o.l_qname + 4 * o.core.n_cigar as usize + seq.div_ceil(2) + seq;
            if rec.get(aux..).is_some_and(crate::sam_mt::tags_format) {
                v.push(here);
            }
        }
        at += 4 + len;
    }
    v
}

/// `bam_read1`: `4 + block_len`, -1 at end of file, -2 truncated, -3/-4 invalid.
pub fn bam_read1(fp: &mut BgzfReader<'_>, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
    let mut left = None;
    bam_read1_left(fp, b, log, &mut left)
}

/// [`bam_read1`]; `left` gets the `errno` a record that was read well leaves behind
/// (`ENOENT` after a placeholder CIGAR without a `CG` tag, see `Bam1::tag2cigar_errno`).
pub fn bam_read1_left(
    fp: &mut BgzfReader<'_>,
    b: &mut Bam1,
    log: &mut Log<'_>,
    left: &mut Option<Errno>,
) -> i32 {
    b.data.clear();
    if let Some(rec) = fp.peek_sized()
        && let Some(o) = ordinary(rec)
    {
        let (name, rest) = rec[32..].split_at(o.l_qname);
        let nuls = usize::from(o.core.l_extranul) & 3;
        b.data.reserve(rec.len());
        b.data.extend_from_slice(name);
        b.data.extend_from_slice(&[0; 3][..nuls]);
        b.data.extend_from_slice(rest);
        b.core = o.core;
        let n = 4 + rec.len();
        fp.pass(n);
        return n as i32;
    }
    let mut buf4 = [0u8; 4];
    let r = fp.read(&mut buf4, log);
    if r != 4 {
        return if r == 0 { -1 } else { -2 };
    }
    let block_len = i32::from_le_bytes(buf4);
    if block_len < 32 {
        return -4;
    }
    let mut x = [0u8; 32];
    if fp.read(&mut x, log) != 32 {
        return -3;
    }
    let u = |o: usize| u32::from_le_bytes([x[o], x[o + 1], x[o + 2], x[o + 3]]);
    let mut c = Core {
        tid: u(0) as i32,
        pos: i64::from(u(4) as i32),
        ..Default::default()
    };
    let x2 = u(8);
    c.bin = (x2 >> 16) as u16;
    c.qual = ((x2 >> 8) & 0xff) as u8;
    let mut l_qname = (x2 & 0xff) as usize;
    let mut l_extranul = if l_qname.is_multiple_of(4) {
        0
    } else {
        4 - l_qname % 4
    };
    let x3 = u(12);
    c.flag = (x3 >> 16) as u16;
    c.n_cigar = x3 & 0xffff;
    c.l_qseq = u(16) as i32;
    c.mtid = u(20) as i32;
    c.mpos = i64::from(u(24) as i32);
    c.isize = i64::from(u(28) as i32);
    let new_l_data = (block_len as u32)
        .wrapping_sub(32)
        .wrapping_add(l_extranul as u32);
    if new_l_data > i32::MAX as u32 || c.l_qseq < 0 || l_qname < 1 {
        return -4;
    }
    let need = (u64::from(c.n_cigar) << 2)
        + l_qname as u64
        + l_extranul as u64
        + ((c.l_qseq as u64 + 1) >> 1)
        + c.l_qseq as u64;
    if need > u64::from(new_l_data) {
        return -4;
    }
    // C sizes b->data to new_l_data up front (realloc_bam_data). The length comes from 4
    // bytes of input, so this port keeps it as a number and lets the buffer grow only as
    // bytes arrive: a record claiming 2 GiB before end of file fails (-4) without
    // committing 2 GiB.
    let mut l_data = new_l_data as usize;
    let mut data = std::mem::take(&mut b.data);
    data.clear();
    // one allocation for a record of ordinary size
    data.reserve(l_data.min(1 << 16));
    if !read_grow(fp, &mut data, l_qname, log) {
        b.data = data;
        return -4;
    }
    if data[l_qname - 1] != 0 {
        // fixup_missing_qname_nul
        if l_extranul > 0 {
            data.push(0);
            l_qname += 1;
            l_extranul -= 1;
        } else {
            if l_data > i32::MAX as usize - 4 {
                b.data = data;
                return -4;
            }
            l_data += 4;
            data.push(0);
            l_qname += 1;
            l_extranul = 3;
        }
    }
    data.resize(l_qname + l_extranul, 0);
    l_qname += l_extranul;
    if l_data < l_qname || !read_grow(fp, &mut data, l_data - l_qname, log) {
        b.data = data;
        return -4;
    }
    c.l_qname = l_qname as u16;
    c.l_extranul = l_extranul as u8;
    b.core = c;
    b.data = data;
    let (t2c, e) = b.tag2cigar_errno(false, false, log);
    if t2c < 0 {
        if e.is_some() {
            fp.errno = e;
        }
        return -4;
    }
    if e.is_some() {
        *left = e;
    }
    if b.core.n_cigar > 0 {
        let (qlen, mut rlen) = cigar_lens(b.cigar_ops());
        if b.core.flag & BAM_FUNMAP != 0 || rlen == 0 {
            rlen = 1;
        }
        b.core.bin = reg2bin(b.core.pos, b.core.pos + rlen, 14, 5) as u16;
        if t2c == 0
            && b.core.l_qseq > 0
            && b.core.flag & BAM_FUNMAP == 0
            && qlen != i64::from(b.core.l_qseq)
        {
            let mut m = b"CIGAR and query sequence lengths differ for ".to_vec();
            m.extend_from_slice(b.qname());
            log.error("bam_read1", m);
            return -4;
        }
    }
    bam_read1_return(block_len)
}

/// `return 4 + block_len;` (`sam.c:886`): an `int32_t` sum that wraps (to a negative value)
/// for a block length within 4 of `INT32_MAX`, as the C build does in practice.
fn bam_read1_return(block_len: i32) -> i32 {
    block_len.wrapping_add(4)
}

/// Output formats of [`HtsWriter`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutFormat {
    Sam,
    /// BAM with a zlib level (-1 default, 0-9).
    Bam(i32),
}

enum Out<'a> {
    Plain(Box<dyn Write + 'a>),
    Bgzf(BgzfWriter<'a>),
}

/// A SAM or BAM writer (`sam_open(fn, "w"/"wb")`, `sam_hdr_write`, `sam_write1`).
pub struct HtsWriter<'a> {
    out: Out<'a>,
    line: Vec<u8>,
}

impl std::fmt::Debug for HtsWriter<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HtsWriter").finish_non_exhaustive()
    }
}

impl<'a> HtsWriter<'a> {
    pub fn new(out: Box<dyn Write + 'a>, fmt: OutFormat) -> Self {
        let out = match fmt {
            OutFormat::Sam => Out::Plain(out),
            // hts_open_format: "Uncompressed bam/bcf is not supported, change 'u' to '0' on
            // write", i.e. BGZF framing with stored blocks and the EOF block
            OutFormat::Bam(-2) => Out::Bgzf(BgzfWriter::new(out, 0)),
            OutFormat::Bam(level) => Out::Bgzf(BgzfWriter::new(out, level)),
        };
        Self {
            out,
            line: Vec::new(),
        }
    }

    /// `sam_hdr_write`.
    pub fn hdr_write(&mut self, h: &SamHdr) -> Result<(), Errno> {
        match &mut self.out {
            Out::Plain(w) => {
                if let Some(t) = h.sam_text_for_write() {
                    w.write_all(&t).map_err(|e| Errno::from_io(&e))?;
                    w.flush().map_err(|e| Errno::from_io(&e))?;
                }
                Ok(())
            }
            Out::Bgzf(bg) => {
                let text = h.bam_text_for_write();
                if text.len() as u64 > u64::from(u32::MAX) {
                    return Err(Errno::Range);
                }
                bg.write(b"BAM\x01")?;
                bg.write(&(text.len() as u32).to_le_bytes())?;
                if !text.is_empty() {
                    bg.write(&text)?;
                }
                bg.write(&(h.n_targets() as i32).to_le_bytes())?;
                for (i, name) in h.target_name.iter().enumerate() {
                    let n = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
                    bg.write(&((n.len() + 1) as i32).to_le_bytes())?;
                    bg.write(n)?;
                    bg.write(&[0])?;
                    bg.write(&h.target_len[i].to_le_bytes())?;
                }
                bg.flush()
            }
        }
    }

    /// `sam_write1`: `Err(errno)`, `None` where htslib fails without setting `errno`.
    pub fn write1(&mut self, h: &SamHdr, b: &Bam1, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        match &mut self.out {
            Out::Plain(w) => {
                if sam_format1(h, b, &mut self.line, log).is_err() {
                    return Err(Some(Errno::Inval));
                }
                self.line.push(b'\n');
                w.write_all(&self.line)
                    .map_err(|e| Some(Errno::from_io(&e)))
            }
            Out::Bgzf(bg) => bam_write1(bg, b, log),
        }
    }

    /// `sam_close` for a writer.
    pub fn close(self) -> Result<(), Errno> {
        match self.out {
            Out::Plain(mut w) => w.flush().map_err(|e| Errno::from_io(&e)),
            Out::Bgzf(bg) => bg.close(),
        }
    }
}

/// `bam_write1`: `Err(Some(errno))`, or `Err(None)` where C returns -1 without setting
/// `errno` (positions too large for BAM, a long CIGAR that cannot be stored).
pub fn bam_write1(
    fp: &mut BgzfWriter<'_>,
    b: &Bam1,
    log: &mut Log<'_>,
) -> Result<(), Option<Errno>> {
    let c = &b.core;
    let l_data = b.data.len();
    let qn = usize::from(c.l_qname) - usize::from(c.l_extranul);
    let mut block_len = (l_data - usize::from(c.l_extranul) + 32) as u32;
    if qn > 254 + 1 {
        let mut m = b"QNAME \"".to_vec();
        m.extend_from_slice(b.qname());
        m.extend_from_slice(b"\" is longer than 254 characters");
        log.error("bam_write1", m);
        return Err(Some(Errno::Overflow));
    }
    if c.n_cigar > 0xffff {
        block_len += 16;
    }
    if c.pos > i64::from(i32::MAX)
        || c.mpos > i64::from(i32::MAX)
        || c.isize < i64::from(i32::MIN)
        || c.isize > i64::from(i32::MAX)
    {
        log.error("bam_write1", "Positional data is too large for BAM format");
        return Err(None);
    }
    let x3 = if c.n_cigar > 0xffff {
        (u32::from(c.flag) << 16) | 2
    } else {
        (u32::from(c.flag) << 16) | (c.n_cigar & 0xffff)
    };
    let words = [
        block_len,
        c.tid as u32,
        c.pos as i32 as u32,
        (u32::from(c.bin) << 16) | (u32::from(c.qual) << 8) | qn as u32,
        x3,
        c.l_qseq as u32,
        c.mtid as u32,
        c.mpos as i32 as u32,
        c.isize as i32 as u32,
    ];
    let mut x = [0u8; 36];
    for (o, w) in x.as_chunks_mut::<4>().0.iter_mut().zip(words) {
        *o = w.to_le_bytes();
    }
    fp.flush_try(4 + block_len as usize)?;
    fp.write(&x)?;
    fp.write(&b.data[..qn])?;
    let lq = usize::from(c.l_qname);
    if c.n_cigar <= 0xffff {
        fp.write(&b.data[lq..])?;
    } else {
        let cig = b.cigar();
        let cigreflen = cigar2rlen(&cig);
        if cigreflen >= 1 << 28 {
            let mut m = b"Record ".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(
                format!(
                    " with {} CIGAR ops and ref length {cigreflen} cannot be written in BAM.  Try writing SAM or CRAM instead.\n",
                    c.n_cigar
                )
                .as_bytes(),
            );
            log.error("bam_write1", m);
            return Err(None);
        }
        let cigar_st = lq;
        let cigar_en = cigar_st + c.n_cigar as usize * 4;
        let c0 = ((c.l_qseq as u32) << 4) | BAM_CSOFT_CLIP;
        let c1 = ((cigreflen as u32) << 4) | BAM_CREF_SKIP;
        fp.write(&c0.to_le_bytes())?;
        fp.write(&c1.to_le_bytes())?;
        fp.write(&b.data[cigar_en..])?;
        fp.write(b"CGBI")?;
        fp.write(&c.n_cigar.to_le_bytes())?;
        fp.write(&b.data[cigar_st..cigar_en])?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bgzfio::EOF_BLOCK;
    use crate::record::BAM_CMATCH;

    #[test]
    fn bam_read1_return_value_wraps_like_c() {
        assert_eq!(bam_read1_return(32), 36);
        assert_eq!(bam_read1_return(i32::MAX - 4), i32::MAX);
        assert_eq!(bam_read1_return(i32::MAX - 3), i32::MIN);
        assert_eq!(bam_read1_return(i32::MAX), i32::MIN + 3);
    }

    fn bgzf(data: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut out), -1);
            w.write(data).expect("write");
            w.close().expect("close");
        }
        out
    }

    #[test]
    fn a_huge_block_size_before_eof_fails_without_committing_it() {
        // block_size 0x7FFFFF00, a valid core (l_qname 5), the name, then end of file
        let mut rec = 0x7FFF_FF00u32.to_le_bytes().to_vec();
        let mut core = [0u8; 32];
        core[8] = 5; // l_qname
        core[0..4].copy_from_slice(&(-1i32).to_le_bytes());
        core[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&core);
        rec.extend_from_slice(b"read\0");
        let z = bgzf(&rec);
        let mut src: &[u8] = &z;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp = BgzfReader::new(HFile::stream(&mut src), None, &mut log).expect("bgzf");
        let mut b = Bam1::default();
        assert_eq!(bam_read1(&mut fp, &mut b, &mut log), -4);
        assert!(
            b.data.capacity() < 1 << 20,
            "committed {} bytes",
            b.data.capacity()
        );
    }

    /// How [`read_records`] reads.
    #[derive(Clone, Copy, PartialEq)]
    enum How {
        Whole,
        Core,
        Head,
    }

    /// What there is to see of each record read from the BAM `data`, written in blocks of
    /// `block` bytes: result, core, data, `bam_endpos`, `errno`s, position; then the messages.
    #[allow(clippy::type_complexity)]
    fn read_records(
        data: &[u8],
        block: usize,
        how: How,
    ) -> (
        Vec<(i32, Core, Vec<u8>, i64, Option<Errno>, Option<Errno>, u64)>,
        String,
    ) {
        let mut z = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut z), 1);
            for part in data.chunks(block) {
                w.write(part).expect("write");
                w.flush().expect("write");
            }
            w.close().expect("close");
        }
        let mut src: &[u8] = &z;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp =
            HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
        let mut h = fp.hdr_read(&mut log).expect("header");
        let mut b = Bam1::default();
        let mut seen = Vec::new();
        loop {
            let (r, end) = match how {
                How::Whole => (fp.read1(&mut h, &mut b, &mut log), i64::MIN),
                How::Core => (fp.read1_core(&mut h, &mut b, &mut log), i64::MIN),
                How::Head => fp.read1_head(&mut h, &mut b, &mut log),
            };
            let Stream::Bgzf(bg) = &fp.stream else {
                unreachable!("a BAM");
            };
            let at = bg.uncompressed_address;
            if r < 0 {
                let c = Core::default();
                seen.push((r, c, Vec::new(), 0, fp.errno(), fp.errno_event, at));
                break;
            }
            let (data, end) = match how {
                How::Whole => (b.data.clone(), b.endpos()),
                How::Core => (Vec::new(), 0),
                How::Head => (b.data[..usize::from(b.core.l_qname)].to_vec(), end),
            };
            seen.push((r, b.core, data, end, fp.errno(), fp.errno_event, at));
        }
        drop(fp);
        (seen, String::from_utf8_lossy(&e).into_owned())
    }

    /// Records read where they lie in their block are those read piece by piece, which is
    /// how a record that goes over the end of its block is read: ordinary ones, and ones
    /// with every field damaged.
    #[test]
    fn records_in_place_are_the_records_read_in_pieces() {
        let mut state = 0x2027_4103u64;
        let mut to = |n: usize| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            ((state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 20) % n.max(1) as u64) as usize
        };
        let mut results = [0usize; 3];
        for round in 0..1500 {
            let mut data = b"BAM\x01\0\0\0\0\x02\0\0\0".to_vec();
            for name in [b"c1\0\0", b"c2\0\0"] {
                data.extend_from_slice(&4u32.to_le_bytes());
                data.extend_from_slice(name);
                data.extend_from_slice(&1_000_000u32.to_le_bytes());
            }
            for _ in 0..=to(12) {
                let odd = round % 3 == 0;
                let most = if to(20) == 0 { 254 } else { 12 };
                let l_name = 1 + to(most);
                let mut name = vec![b'n'; l_name];
                if !(odd && to(6) == 0) {
                    name[l_name - 1] = 0;
                }
                let n_cigar = if to(4) == 0 { 0 } else { to(5) };
                let mut ops: Vec<u32> = (0..n_cigar)
                    .map(|_| ((to(30) as u32) << 4) | to(if odd { 16 } else { 9 }) as u32)
                    .collect();
                let mut l_seq = cigar_lens(ops.iter().copied()).0 as usize;
                if n_cigar == 0 || (odd && to(5) == 0) {
                    l_seq = to(40);
                }
                let mut aux = vec![b'x'; to(8) * usize::from(odd)];
                if to(6) == 0 && !ops.is_empty() {
                    // a placeholder CIGAR, with or without its CG tag
                    let clip = (l_seq as u32) << 4 | BAM_CSOFT_CLIP;
                    ops = vec![clip, 100 << 4 | BAM_CREF_SKIP];
                    if to(3) != 0 {
                        aux = b"CGBI\x03\0\0\0".to_vec();
                        for x in [(l_seq as u32) << 4, 5 << 4 | 2, to(9) as u32] {
                            aux.extend_from_slice(&x.to_le_bytes());
                        }
                    }
                }
                let flag = [0u32, 4, 16, 99, 147, 4095][to(6)];
                let mut core = [
                    to(3) as u32,
                    to(1_000_000) as u32,
                    (to(65_536) as u32) << 16 | (to(61) as u32) << 8 | l_name as u32,
                    flag << 16 | ops.len() as u32,
                    l_seq as u32,
                    to(3) as u32,
                    to(1_000_000) as u32,
                    to(1000) as u32,
                ];
                core[0] = core[0].wrapping_sub(1);
                core[5] = core[5].wrapping_sub(1);
                let mut len = 32 + l_name + 4 * ops.len() + l_seq.div_ceil(2) + l_seq + aux.len();
                if odd && to(4) == 0 {
                    // any field, to any value
                    let any = to(300) as u32;
                    let v = [0, 1, 0xff, i32::MAX as u32, 1 << 31, u32::MAX, any][to(7)];
                    match to(12) {
                        k @ 0..8 => core[k] = v,
                        8 => core[2] &= 0xffff_ff00,
                        9 => core[3] = core[3] & 0xffff_0000 | v & 0xffff,
                        _ => len = [v as usize, len - 1, len + 1, 31, 32][to(5)],
                    }
                }
                data.extend_from_slice(&(len as u32).to_le_bytes());
                data.extend(core.iter().flat_map(|w| w.to_le_bytes()));
                data.extend_from_slice(&name);
                data.extend(ops.iter().flat_map(|w| w.to_le_bytes()));
                data.extend((0..l_seq.div_ceil(2) + l_seq).map(|k| k as u8));
                data.extend_from_slice(&aux);
            }
            let (want, said) = read_records(&data, 1 + to(30), How::Whole);
            let last = want.last().expect("an end").0;
            results[usize::from(last < -1) + usize::from(said.contains("[E::"))] += 1;
            let (whole, m) = read_records(&data, 0xff00, How::Whole);
            assert_eq!((&whole, &m), (&want, &said), "round {round}");
            for how in [How::Core, How::Head] {
                let (got, m) = read_records(&data, 0xff00, how);
                assert_eq!((got.len(), &m), (want.len(), &said), "round {round}");
                for (g, w) in got.iter().zip(&want) {
                    assert_eq!((g.0, g.1, g.4, g.5, g.6), (w.0, w.1, w.4, w.5, w.6));
                    if how == How::Head {
                        let name = &w.2[..w.2.len().min(usize::from(w.1.l_qname))];
                        assert_eq!((&g.2[..], g.3), (name, w.3), "round {round}");
                    }
                }
            }
        }
        // clean ends, refusals, refusals with a message
        assert!(results.iter().all(|&n| n > 20), "{results:?}");
    }

    #[test]
    fn records_still_read_with_fixups() {
        // a QNAME without its NUL: fixup_missing_qname_nul adds one (l_qname 4 -> 4 + 4)
        let mut rec = Vec::new();
        let mut core = [0u8; 32];
        core[0..4].copy_from_slice(&(-1i32).to_le_bytes());
        core[4..8].copy_from_slice(&(-1i32).to_le_bytes());
        core[8] = 4;
        core[14..16].copy_from_slice(&4u16.to_le_bytes()); // flag 4 (unmapped)
        core[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        core[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        let body = b"abcd";
        rec.extend_from_slice(&(32 + body.len() as u32).to_le_bytes());
        rec.extend_from_slice(&core);
        rec.extend_from_slice(body);
        let z = bgzf(&rec);
        let mut src: &[u8] = &z;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp = BgzfReader::new(HFile::stream(&mut src), None, &mut log).expect("bgzf");
        let mut b = Bam1::default();
        assert_eq!(bam_read1(&mut fp, &mut b, &mut log), 4 + 36);
        assert_eq!(b.qname(), b"abcd");
        assert_eq!((b.core.l_qname, b.core.l_extranul), (8, 3));
        assert_eq!(b.data, b"abcd\0\0\0\0");
    }

    fn detect(bytes: &[u8]) -> HtsFormat {
        let mut s: &[u8] = bytes;
        let mut hf = HFile::stream(&mut s);
        detect_format(&mut hf, Some("x")).expect("detect")
    }

    #[test]
    fn an_empty_bzip2_stream_is_the_empty_format() {
        let f = detect(b"BZh9\x17\x72\x45\x38\x50\x90\x00\x00\x00\x00");
        assert_eq!(
            (f.category, f.format, f.compression),
            (Category::Unknown, Format::Empty, Compression::Bzip2)
        );
        let f = detect(b"BZh91AY&SY\x00\x00\x00\x00");
        assert_eq!(
            (f.category, f.format, f.compression),
            (Category::Unknown, Format::Unknown, Compression::Bzip2)
        );
    }

    /// htslib with liblzma (`hts.c:599-606`) peeks at the decompressed text: one
    /// `lzma_code` call. A stream cut inside its first block gives no text (the empty
    /// format); a whole one gives the SAM header line; a damaged header fails.
    #[test]
    fn xz_input_is_peeked_through_one_decoder_call() {
        let f = detect(b"\xfd7zXZ\x00\x00\x04\xe6\xd6\xb4\x46\x02\x00\x21\x01\x16\x00");
        assert_eq!(
            (f.category, f.format, f.compression),
            (Category::Unknown, Format::Empty, Compression::Xz)
        );
        let sam: &[u8] = b"\xfd\x37\x7a\x58\x5a\x00\x00\x04\xe6\xd6\xb4\x46\x02\x00\x21\x01\
            \x16\x00\x00\x00\x74\x2f\xe5\xa3\x01\x00\x0a\x40\x48\x44\x09\x56\x4e\x3a\x31\x2e\
            \x36\x0a\x00\x00\x10\x8f\x32\x11\xca\xae\x0d\x85\x00\x01\x23\x0b\xc2\x1b\xfd\x09\
            \x1f\xb6\xf3\x7d\x01\x00\x00\x00\x00\x04\x59\x5a";
        let f = detect(sam);
        assert_eq!(
            (f.category, f.format, f.compression, f.version),
            (Category::SequenceData, Format::Sam, Compression::Xz, (1, 6))
        );
        let mut bad = sam.to_vec();
        bad[8] ^= 0xff; // the stream header's CRC32
        let mut s: &[u8] = &bad;
        let mut hf = HFile::stream(&mut s);
        assert!(matches!(
            detect_format(&mut hf, Some("x")),
            Err(Errno::Other(0))
        ));
    }

    fn open_err(bytes: &[u8]) -> (OpenError, String) {
        let mut src: &[u8] = bytes;
        let mut e = Vec::new();
        let r = HtsFile::open(
            "-",
            Some(StdinSource::Stream(&mut src)),
            None,
            &mut Log::new(&mut e),
        );
        (
            r.expect_err("refused"),
            String::from_utf8_lossy(&e).into_owned(),
        )
    }

    /// Kept on purpose: following an htsget ticket is remote I/O, out of scope; the ticket
    /// is refused at open like any other format that is not sequence data.
    #[test]
    fn htsget_ticket_stays_refused_at_open() {
        let (r, e) = open_err(b"{\"htsget\": {\"format\": \"BAM\", \"urls\": []}}\n");
        assert_eq!(r, OpenError(Errno::NoExec));
        assert_eq!(
            e,
            "[E::hts_hopen] Failed to open file -\n\
             [E::hts_open_format] Failed to open file \"-\" : Exec format error\n"
        );
    }

    /// A damaged plain-gzip SAM (from the T1 fuzz, seed 4242 case 10) whose inflate fails
    /// inside zlib's fast path: the message is zlib's, not zlib-rs's "repeated call with bad
    /// state" that overwrites it there.
    #[test]
    fn a_gzip_error_keeps_zlibs_message() {
        const GZ: &str = "1f8b08000000000000ff55926d4f134114853f9ffd15128d05eceadc79df89954e8730adb60bb49b424b4c5590371110411648fced66dbd896c9cca7c93df79ee7dce6601783dc1d9edeb0c9d78b5b7473c7491a6985962669ce7fe9ffaf624977e757b72841d628cc0b2d13202191f5707975fd1d9c33a4d208e4be9f1745f423ac27f7fdf39dd1c6e34599be1e96109c67986b33f00ca28706320267068547274f262f5737d39adf3f5c097f4ab052db6f8b1a65049485adaaa4b6902c43e16308c530a279fc256c9fd63cf6b6dcd8a1377667ce2891dcfd2c21a45d6aad1881ac02af746c264182c147d40e10a26bb94e5db2ba4468b9961bd4d339205b973c9399363c5318ed3aef5692b5c9cdd3a40417cc2ce032706941fb94f306554d8ce4482597b8edc5137cca1b6d8c07aee57e2f29d6177d12486669193687ae5037a0b58262288a585defb18efdcaa9564ae8e5f193c95609222d16be8d319012c466910901228618621163f421e27ee773f3ea7ae5a8df78a6a41e369e0cdd9e54119259e85949206d20671cab05601245dc0b286f751783916b3bdf0ad8de762d7754e74a2dd1cc92370fb5c95a15321df18559e27a9a0e891ed6614922958ac1071fbcaf5e114ff0a17ee0df0e8f57fbef1edf970863d7726199658543cd1ad2f9dde50f6cf59ee3d618b4dcd895c9717c2c418a4f39cd26904c4333d0d4972642c6b9108633a1ad92c6283b5dd71042e12f4311a21fe2c5b3937cec6cbc4aabbd630b59411ac419783beb4db78221cd32443ff4858f3ec6251174aa5053e219f2b1f3ee2fda9beecc2929927f90e86458c3030000";
        let bytes: Vec<u8> = (0..GZ.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&GZ[i..i + 2], 16).expect("hex"))
            .collect();
        let mut src: &[u8] = &bytes;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp =
            HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
        assert!(fp.hdr_read(&mut log).is_err());
        drop(fp);
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::inflate_gzip_block] Inflate operation failed: invalid distance too far back\n\
             [E::bgzf_read_block] Reading GZIP stream failed at offset 0\n"
        );
    }

    /// The records of a text through `read1` (`filter` set when given): (return, names).
    fn read_all(text: &[u8], filter: Option<&str>) -> (Vec<i32>, Vec<String>, String) {
        let mut src: &[u8] = text;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp =
            HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
        if let Some(f) = filter {
            fp.filter = Some(crate::expr::HtsFilter::new(f.as_bytes()));
        }
        let mut h = fp.hdr_read(&mut log).expect("header");
        let mut b = Bam1::default();
        let (mut rets, mut names) = (Vec::new(), Vec::new());
        loop {
            let r = fp.read1(&mut h, &mut b, &mut log);
            rets.push(r);
            if r < 0 {
                break;
            }
            names.push(String::from_utf8_lossy(b.qname()).into_owned());
        }
        drop(fp);
        (rets, names, String::from_utf8_lossy(&e).into_owned())
    }

    /// FASTA: the next entry's `>` line is kept from the sequence loop and stolen by the next
    /// read; lines are joined; the end is -1, and stays -1.
    #[test]
    fn fasta_entries_steal_the_next_name_line() {
        let (r, n, _) = read_all(b">a x\nAC\n\nGT\n>b\n>c\nT", None);
        assert_eq!(n, ["a", "b", "c"]);
        assert_eq!(r.last(), Some(&-1));
        assert!(r[..3].iter().all(|&x| x > 0));
    }

    /// FASTQ: no `filter=` (sam_read1 returns fastq_parse1's result at once); a damaged
    /// entry is -2 (qualities longer than the bases, a missing `+`, a name without `@`).
    #[test]
    fn fastq_records_skip_the_filter_and_damage_is_minus_two() {
        let (r, n, _) = read_all(b"@a/1\nAC\n+\nII\n@b\nA\nC\n+\nI\nI\n", Some("flag==0"));
        assert_eq!(n, ["a", "b"]);
        assert_eq!(r[2], -1);
        assert_eq!(read_all(b"@a\nAC\n+\nIII\n", None).0, [-2]);
        assert_eq!(read_all(b"@a\nAC\n", None).0, [-2]);
        assert_eq!(read_all(b"@a\nA\n+\nI\n\n@b\nA\n+\nI\n", None).0[1], -2);
        // the length of a record is what sam_read1 returns (bam_set1's l_data)
        assert_eq!(read_all(b"@ab\nACG\n+\nIII\n", None).0[0], 4 + 2 + 3);
    }

    /// A damaged gzip SAM whose peek inflates to "@W" (FASTQ) before the error: as in
    /// fastq_parse1, the first line is read first, so the read error is reported (T1 fuzz,
    /// seed 4242 case 7).
    #[test]
    fn fastq_reading_reports_the_read_error_first() {
        const GZ: &str = "1f8b08000000000000ff730827e7f474b14a37e40cf6b5aae02ac850f1d7a8e034363530e2b4e534b6b4e4ace034f2e5b4050021af1b18270000001f8b08000000000000ffe33432e3d43532b4e47472e73448e57489b24ab3ca4bccd330a8303280004d2e00295f0a5424000000";
        let bytes: Vec<u8> = (0..GZ.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&GZ[i..i + 2], 16).expect("hex"))
            .collect();
        let mut src: &[u8] = &bytes;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp =
            HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
        assert_eq!(fp.format.format, Format::Fastq);
        let mut h = fp.hdr_read(&mut log).expect("header");
        let mut b = Bam1::default();
        assert_eq!(fp.read1(&mut h, &mut b, &mut log), -2);
        drop(fp);
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::inflate_gzip_block] Inflate operation failed: invalid distance too far back\n\
             [E::bgzf_read_block] Reading GZIP stream failed at offset 0\n"
        );
    }

    #[test]
    fn crypt4gh_needs_the_plug_in() {
        let (r, e) = open_err(b"crypt4gh\x01\x00\x00\x00\x01\x00\x00\x00");
        assert_eq!(r, OpenError(Errno::ProtoNoSupport));
        assert_eq!(
            e,
            "[E::crypt4gh_needed] Accessing \"-\" needs the crypt4gh plug-in.\n\
             It can be found at https://github.com/samtools/htslib-crypt4gh\n\
             If you have the plug-in, please ensure it can be found on your HTS_PATH.\n\
             [E::hts_hopen] Failed to open file -\n\
             [E::hts_open_format] Failed to open file \"-\" : Protocol not supported\n"
        );
    }

    #[test]
    fn uncompressed_bam_is_bgzf_framed_with_stored_blocks() {
        let h = SamHdr {
            text: Some(b"@SQ\tSN:c\tLN:9\n".to_vec()),
            target_name: vec![b"c".to_vec()],
            target_len: vec![9],
            ..SamHdr::default()
        };
        let mut out = Vec::new();
        {
            let mut w = HtsWriter::new(Box::new(&mut out), OutFormat::Bam(-2));
            w.hdr_write(&h).expect("hdr");
            w.close().expect("close");
        }
        assert_eq!(&out[..4], b"\x1f\x8b\x08\x04");
        assert_eq!(&out[12..16], b"BC\x02\x00");
        assert_eq!(out[18], 1, "a stored deflate block");
        assert_eq!(&out[out.len() - 28..], &EOF_BLOCK);
        // and it reads back as BAM
        let mut src: &[u8] = &out;
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp =
            HtsFile::open("-", Some(StdinSource::Stream(&mut src)), None, &mut log).expect("open");
        assert_eq!(fp.format.format, Format::Bam);
        let h2 = fp.hdr_read(&mut log).expect("hdr");
        assert_eq!(h2.target_name, vec![b"c".to_vec()]);
    }

    fn rec(qname: &[u8], cigar: &[u32], pos: i64) -> Bam1 {
        let mut data = qname.to_vec();
        data.push(0);
        let extranul = (4 - data.len() % 4) % 4;
        data.extend(std::iter::repeat_n(0u8, extranul));
        let l_qname = data.len() as u16;
        for c in cigar {
            data.extend_from_slice(&c.to_le_bytes());
        }
        Bam1 {
            core: Core {
                tid: -1,
                pos,
                mtid: -1,
                mpos: -1,
                l_qname,
                l_extranul: extranul as u8,
                n_cigar: cigar.len() as u32,
                ..Core::default()
            },
            data,
        }
    }

    #[test]
    fn bam_write1_errno_is_htslibs() {
        let mut sink = Vec::new();
        let mut w = BgzfWriter::new(Box::new(&mut sink), -1);
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        // over-long QNAME: errno = EOVERFLOW
        let r = bam_write1(&mut w, &rec(&[b'q'; 300], &[], -1), &mut log);
        assert_eq!(r, Err(Some(Errno::Overflow)));
        assert_eq!(
            Errno::Overflow.strerror(),
            "Value too large for defined data type"
        );
        // positions beyond BAM: no errno
        let r = bam_write1(&mut w, &rec(b"p", &[], 1 << 40), &mut log);
        assert_eq!(r, Err(None));
        // more than 65535 CIGAR ops covering >= 2^28 bases: no errno
        let big = vec![(0x0400_0000u32 << 4) | BAM_CMATCH; 70_000];
        let r = bam_write1(&mut w, &rec(b"c", &big, 0), &mut log);
        assert_eq!(r, Err(None));
    }
}
