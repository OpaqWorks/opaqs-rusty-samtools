//! An `htsFile` open for writing SAM, BGZF-compressed SAM or BAM (htslib 1.25 `hts.c`
//! `hts_open_format` / `hts_hopen` write side, `hts_opt_apply`, `hts_flush`, `hts_close`;
//! `sam.c` `sam_hdr_write`, `sam_write1`, `bam_write_idx1`, `sam_idx_init`, `sam_idx_save`;
//! `bgzf.c` `bgzf_write_init` / `mode2level`).
//!
//! Bytes go through the ported `hFILE` write side ([`HFileW`]), so the points where output
//! reaches the file descriptor are C's (this decides where a message lands in merged
//! stdout+stderr output). CRAM output ([`crate::cram::write`], versions 2.0 to 3.1) is
//! opened for every caller (the mode letter `c`); FASTQ and FASTA output
//! ([`crate::fastq`]) is opened by the mode letters `f` / `F` (`-O fastq`, `--output-fmt
//! fasta,...`, a `.fq` / `.fa.gz` output name through `sam_open_mode`) or through
//! [`SamOut::open_fastx`] (the `fastq` / `fasta` command); its `fastq_*` format options are
//! applied as `hts_opt_apply` applies them (fix B).
use crate::bgzfio::BgzfWriter;
use crate::cram::write::CramWriter;
use crate::fastq::{FastqError, FastqState};
use crate::header::SamHdr;
use crate::hfile::HFileW;
use crate::htsfile::{HTS_IDX_DELIM, HtsFile, InBlock, bam_write1};
use crate::idxbuild::{IdxBuild, adjust_csi_settings};
use crate::index::IdxFmt;
use crate::log::{Errno, Log};
use crate::record::{BAM_FUNMAP, Bam1, Core};
use crate::sam::sam_format1;
use crate::sam_mt::{FormatBehind, Taken};
use crate::tpool::Pool;
use std::io::Write;

/// What a writer was opened as (`fp->format.format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutKind {
    Sam,
    Bam,
    /// A format `sam_hdr_write` / `sam_write1` refuse (`vcf`, `bcf`): `EBADF`.
    Other,
    /// `fastq_format` / `fasta_format` (the state says which).
    Fastx,
    /// `cram`.
    Cram,
}

/// Why [`SamOut::write1_fastx`] failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FastxWriteError {
    /// `fastq_format1` returned -1 (`errno` as it left it).
    Format,
    /// The record is refused under ledger D4 (logged).
    Refused,
    /// The write failed with this `errno`.
    Io(Errno),
}

/// The output format options (`htsFormat` from `--output-fmt`).
#[derive(Debug, Clone, Default)]
pub struct OutFmt {
    /// The `hts_parse_format` keyword (`sam`, `sam.gz`, `bam`, `cram`, `vcf`, ...); empty
    /// when no format was given.
    pub format: String,
    /// `compression == bgzf` (`sam.gz`, `bam`, `bcf`, or SAM with a `level=` option).
    pub bgzf: bool,
    /// The options in order (`key`, value as given).
    pub specific: Vec<(String, String)>,
    /// The worker threads the output is to use ([`SamOut::set_threads`]).
    pub pool: Option<Pool>,
}

/// Why opening failed: the `errno` of the open (`None` where C leaves none).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OpenOutError {
    Errno(Option<Errno>),
}

enum Sink<'a> {
    Plain(HFileW<'a>),
    Bgzf(BgzfWriter<'a>),
    Cram(Box<CramWriter<'a>>),
}

/// A writable `htsFile`.
pub struct SamOut<'a> {
    pub fn_: String,
    pub kind: OutKind,
    sink: Sink<'a>,
    line: Vec<u8>,
    /// `fp->idx` (on-the-fly index) and `fp->fnidx`.
    pub idx: Option<IdxBuild>,
    pub fnidx: Option<String>,
    /// The `fn_aux` of the output (unused for SAM/BAM).
    pub fn_aux: Option<String>,
    /// `fp->state` of a FASTQ / FASTA writer.
    fastq: Option<FastqState>,
    /// The `errno` the last successful FASTQ / FASTA write left behind (its aux lookups:
    /// `ENOENT` on a miss), for a later message that prints `errno` without setting it.
    pub errno_event: Option<Errno>,
    /// The worker threads' side of writing SAM text.
    lines: Option<Box<FormatBehind>>,
}

impl std::fmt::Debug for SamOut<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SamOut")
            .field("fn", &self.fn_)
            .field("kind", &self.kind)
            .finish_non_exhaustive()
    }
}

/// `mode2level(mode)` of bgzf.c.
fn mode2level(mode: &[u8]) -> i32 {
    let mut level = mode
        .iter()
        .find(|c| c.is_ascii_digit())
        .map_or(-1, |&d| i32::from(d - b'0'));
    if mode.contains(&b'u') {
        level = -2;
    }
    level
}

/// `format_to_mode[fmt->format]` of `hts_open_format` (by keyword).
fn format_to_mode(kw: &str) -> Option<u8> {
    match kw {
        "sam" | "sam.gz" | "vcf" => Some(0),
        "bam" | "bcf" => Some(b'b'),
        "cram" => Some(b'c'),
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => Some(b'f'),
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => Some(b'F'),
        _ => None,
    }
}

impl<'a> SamOut<'a> {
    /// `hts_open_format(fn, mode, fmt)` for writing; `"-"` writes to `stdout` (an
    /// `hFILE` of `stdout_cap` bytes, as `hdopen(STDOUT_FILENO)` gets). Errors are logged
    /// as htslib logs them.
    pub fn open(
        fname: &str,
        mode: &str,
        fmt: &OutFmt,
        stdout: Option<&'a mut dyn Write>,
        stdout_cap: usize,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenOutError> {
        Self::open_ext(fname, mode, fmt, stdout, stdout_cap, None, log)
    }

    /// [`SamOut::open`] followed by `hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, blksize)` when
    /// `blksize` is given (the `hFILE` buffer size; nothing is written between the two, so
    /// it is set before the BGZF layer wraps the `hFILE`). An `x` in `mode` creates the file
    /// exclusively (`EEXIST` when it exists).
    pub fn open_ext(
        fname: &str,
        mode: &str,
        fmt: &OutFmt,
        stdout: Option<&'a mut dyn Write>,
        stdout_cap: usize,
        blksize: Option<usize>,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenOutError> {
        let mut o = Self::open_inner(fname, mode, fmt, stdout, stdout_cap, blksize, log)?;
        o.set_threads(fmt.pool.as_ref());
        Ok(o)
    }

    /// `sam_open(fn, mode)` (`hts_open_format(fn, mode, NULL)`) of the `fastq` / `fasta`
    /// command: `mode` is `wf` / `wF`, with `z` and a level digit for a BGZF file. The writer
    /// gets its `fastq_state` at once (`fastq_state_set` creates it at the first option).
    pub fn open_fastx(
        fname: &str,
        mode: &str,
        stdout: Option<&'a mut dyn Write>,
        stdout_cap: usize,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenOutError> {
        let fmt = OutFmt::default();
        Self::open_inner(fname, mode, &fmt, stdout, stdout_cap, None, log)
    }

    #[allow(clippy::too_many_arguments)]
    fn open_inner(
        fname: &str,
        mode: &str,
        fmt: &OutFmt,
        stdout: Option<&'a mut dyn Write>,
        stdout_cap: usize,
        blksize: Option<usize>,
        log: &mut Log<'_>,
    ) -> Result<Self, OpenOutError> {
        // smode: up to 99 bytes, cut at ',', the b/c format code moved to the end
        let m = mode.as_bytes();
        let m = &m[..m.len().min(99)];
        let m = &m[..m.iter().position(|&c| c == b',').unwrap_or(m.len())];
        let mut smode: Vec<u8> = Vec::new();
        let mut fmt_code = 0u8;
        let mut uncomp: Option<usize> = None;
        for &c in m {
            if c == b'b' || c == b'c' {
                fmt_code = c;
            } else {
                smode.push(c);
                if uncomp.is_none() && c == b'u' {
                    uncomp = Some(smode.len() - 1);
                }
            }
        }
        let mode_c = smode.len();
        smode.push(fmt_code);
        if let Some(code) = format_to_mode(&fmt.format) {
            smode[mode_c] = code;
        }
        let is_w = smode.contains(&b'w') || smode.contains(&b'a');
        if let Some(u) = uncomp
            && smode[mode_c] == b'b'
            && is_w
        {
            smode[u] = b'0';
        }
        if mode.contains('w') && fmt.bgzf && matches!(fmt.format.as_str(), "sam" | "sam.gz" | "vcf")
        {
            smode[mode_c] = b'z';
        }
        while smode.last() == Some(&0) {
            smode.pop();
        }
        let path = match fname.find(HTS_IDX_DELIM) {
            Some(p) => &fname[..p],
            None => fname,
        };
        let fail = |log: &mut Log<'_>, e: Option<Errno>| {
            let tail = e.map_or_else(String::new, |e| format!(" : {}", e.strerror()));
            log.error(
                "hts_open_format",
                format!("Failed to open file \"{path}\"{tail}"),
            );
            OpenOutError::Errno(e)
        };
        if !is_w {
            // hts_hopen: neither "r" nor "w"/"a": EINVAL
            return Err(fail(log, Some(Errno::Inval)));
        }
        // hts_hopen, write branch: the format and compression from the mode letters
        let has = |c: u8| smode.contains(&c);
        let binary = has(b'b');
        let letters = if binary {
            None
        } else if has(b'f') {
            Some(b'@')
        } else if has(b'F') {
            Some(b'>')
        } else {
            None
        };
        // hts_open_format, after hts_hopen (hts.c:958-965): an explicit format replaces the
        // one the letters gave (`-o x.fq -O sam` writes SAM text, `-O fasta` FASTA, `-O vcf`
        // a file sam_write1 refuses); the compression stays the letters'
        let fastx = match fmt.format.as_str() {
            "fastq" | "fq" | "fastq.gz" | "fq.gz" => Some(b'@'),
            "fasta" | "fa" | "fasta.gz" | "fa.gz" => Some(b'>'),
            "sam" | "sam.gz" | "bam" | "vcf" | "bcf" => None,
            _ => letters,
        };
        let opt_is = |k: &str, a: &str| k == a || *k == a.to_ascii_uppercase();
        // 'z' BGZF, 'u' none (hts.c:1644-1646); 'g' (gzip) is in no mode a command makes
        let compressed = if has(b'z') {
            true
        } else if has(b'u') {
            false
        } else {
            binary
        };
        // hopen(fn, smode): URL schemes, "-" (standard output) or a local file
        let excl = smode.contains(&b'x');
        let mut hf =
            match crate::hfile::hopen_w_mode(path, stdout.map(|w| (w, stdout_cap)), excl, log) {
                Ok(h) => h,
                Err(e) => return Err(fail(log, Some(e))),
            };
        if has(b'c') {
            // hts_hopen: cram_dopen(hfile, fn, smode), then hts_opt_apply in order
            let mut w = CramWriter::new(hf, path, &smode);
            let mut fn_aux = None;
            for (i, (k, v)) in fmt.specific.iter().enumerate() {
                let is_ref = opt_is(k, "reference");
                if is_ref {
                    fn_aux = Some(v.clone());
                }
                if opt_is(k, "block_size") {
                    let n = block_size_of(v);
                    if w.set_blksize(n).is_err() {
                        log.warning("hts_set_opt", "Failed to change block size");
                    }
                } else if let Err(e) = w.apply_opt(k, v, log) {
                    // hts_open_format (hts.c:966-976): a failed reference given as the
                    // first option reports EINVAL
                    let e = if i == 0
                        && is_ref
                        && matches!(
                            e,
                            Some(
                                Errno::NoEnt
                                    | Errno::Io
                                    | Errno::BadF
                                    | Errno::Acces
                                    | Errno::IsDir
                            )
                        ) {
                        Some(Errno::Inval)
                    } else {
                        e
                    };
                    return Err(fail(log, e));
                }
            }
            if let Some(n) = blksize
                && w.set_blksize(n).is_err()
            {
                log.warning("hts_set_opt", "Failed to change block size");
            }
            return Ok(Self {
                fn_: path.to_string(),
                kind: OutKind::Cram,
                sink: Sink::Cram(Box::new(w)),
                line: Vec::new(),
                idx: None,
                fnidx: None,
                fn_aux,
                fastq: None,
                errno_event: None,
                lines: None,
            });
        }
        let kind = match fmt.format.as_str() {
            _ if fastx.is_some() => OutKind::Fastx,
            "vcf" | "bcf" => OutKind::Other,
            _ if binary => OutKind::Bam,
            _ => OutKind::Sam,
        };
        // hts_opt_apply: the options that matter for SAM / BAM output, and the fastq_*
        // options of a FASTQ / FASTA writer (hts_set_opt -> fastq_state_set, in order; on
        // any other format they do nothing)
        let mut level_override: Option<i32> = None;
        let mut fn_aux = None;
        let mut state = fastx.map(FastqState::new);
        for (k, v) in &fmt.specific {
            let is = |a: &str| opt_is(k, a);
            if let Some(x) = state.as_mut() {
                let vb = v.as_bytes();
                if is("fastq_casava") {
                    x.set_casava();
                } else if is("fastq_name2") {
                    x.set_name2();
                } else if is("fastq_rnum") {
                    x.set_rnum();
                } else if is("fastq_aux") {
                    x.set_aux(Some(vb), log);
                } else if is("fastq_barcode") {
                    x.set_barcode(vb);
                } else if is("fastq_umi") {
                    x.set_umi(Some(vb), log);
                } else if is("fastq_umi_regex") && crate::regex::regcomp(vb).is_err() {
                    // fastq_state_set(FASTQ_OPT_UMI_REGEX), sam.c:3925-3935: the pattern is
                    // compiled and only used when reading; one regcomp refuses (glibc's ERE,
                    // ledger D5) fails the open after the file was created (hts.c:966-976,
                    // errno untouched: no strerror text, as the reference prints it)
                    log.error(
                        "fastq_state_set",
                        format!("Regular expression '{v}' is not supported"),
                    );
                    return Err(fail(log, None));
                }
            }
            let iv = || i32::try_from(crate::record::strtol(v.as_bytes(), 10).0).unwrap_or(0);
            if is("level") {
                level_override = Some(iv());
            } else if is("fast") {
                level_override = Some(2);
            } else if is("normal") {
                level_override = Some(-1);
            } else if is("small") {
                level_override = Some(10);
            } else if is("archive") {
                level_override = Some(12);
            } else if is("block_size") {
                let n = block_size_of(v);
                if hf.set_blksize(n).is_err() {
                    log.warning("hts_set_opt", "Failed to change block size");
                }
            } else if is("reference") {
                fn_aux = Some(v.clone());
            }
        }
        if let Some(n) = blksize
            && hf.set_blksize(n).is_err()
        {
            log.warning("hts_set_opt", "Failed to change block size");
        }
        let sink = if compressed {
            let mut level = mode2level(&smode);
            if let Some(l) = level_override {
                // hts_set_opt(HTS_OPT_COMPRESSION_LEVEL) stores the level as given (-1 up);
                // bgzf_compress treats every level from 9 up as 9 (libdeflate 12), so the
                // clamp writes the same bytes
                level = l.clamp(-1, 9);
            }
            Sink::Bgzf(BgzfWriter::new(Box::new(hf), level))
        } else {
            Sink::Plain(hf)
        };
        Ok(Self {
            fn_: path.to_string(),
            kind,
            sink,
            line: Vec::new(),
            idx: None,
            fnidx: None,
            fn_aux,
            fastq: state,
            errno_event: None,
            lines: None,
        })
    }

    /// `fp->state` of a FASTQ / FASTA writer (for `hts_set_opt(fp, FASTQ_OPT_*, ...)`).
    pub fn fastq_mut(&mut self) -> Option<&mut FastqState> {
        self.fastq.as_mut()
    }

    /// `sam_write1(fp, h, b)` on a FASTQ / FASTA writer (sam.c:4702-4723), with C's `errno`
    /// as the record's aux lookups and the write leave it.
    pub fn write1_fastx(
        &mut self,
        b: &Bam1,
        errno: &mut Option<Errno>,
        log: &mut Log<'_>,
    ) -> Result<(), FastxWriteError> {
        let Some(x) = &self.fastq else {
            *errno = Some(Errno::BadF);
            return Err(FastxWriteError::Io(Errno::BadF));
        };
        let mut line = std::mem::take(&mut self.line);
        let r = match x.format1(b, &mut line, errno, log) {
            Err(FastqError::Format) => Err(FastxWriteError::Format),
            Err(FastqError::Refused) => Err(FastxWriteError::Refused),
            Ok(()) => match &mut self.sink {
                Sink::Bgzf(bg) => bg.flush_try(line.len()).and_then(|()| bg.write(&line)),
                Sink::Plain(hf) => hf.hwrite(&line).map(|_| ()),
                Sink::Cram(_) => Err(Errno::BadF),
            }
            .map_err(|e| {
                *errno = Some(e);
                FastxWriteError::Io(e)
            }),
        };
        self.line = line;
        r
    }

    /// `hts_close(fp)` for a writer: `Err(errno)` when it fails; the messages of a CRAM
    /// writer (`cram_close`) go to `log`.
    pub fn close_errno(mut self, log: &mut Log<'_>) -> Result<(), Errno> {
        let last = self.collect(true);
        let closed = match self.sink {
            Sink::Plain(h) => h.close(),
            Sink::Bgzf(b) => b.close(),
            Sink::Cram(w) => w.close(log).map_err(|()| Errno::Io),
        };
        last.and(closed)
    }

    /// `hts_set_opt(fp, HTS_OPT_THREAD_POOL, &p)`: the pool's workers compress the blocks
    /// of a BGZF or CRAM output and format the lines of SAM text. The output stays the same
    /// byte for byte. To be called before [`SamOut::idx_init`]; an index that is under way
    /// already keeps the output single-threaded.
    pub fn set_threads(&mut self, pool: Option<&Pool>) {
        let Some(pool) = pool.filter(|_| self.idx.is_none()) else {
            return;
        };
        if self.kind == OutKind::Sam {
            self.lines = Some(Box::new(FormatBehind::new(pool)));
        }
        match &mut self.sink {
            Sink::Bgzf(b) => b.set_threads(pool),
            Sink::Cram(w) => w.fd.pool = Some(pool.clone()),
            Sink::Plain(_) => {}
        }
    }

    /// Writes the lines the workers are done with, in order; with `all` waits for every
    /// one. Nothing to do without threads and for anything but SAM text.
    fn collect(&mut self, all: bool) -> Result<(), Errno> {
        let Some(l) = &mut self.lines else {
            return Ok(());
        };
        while let Some(t) = l.next(all) {
            let r = match (t, &mut self.sink) {
                (Ok(t), Sink::Plain(hf)) => l.write(t, hf).and_then(|t| {
                    let Some(t) = t else {
                        return Ok(());
                    };
                    hf.hwrite(&t.text)?;
                    l.done(t);
                    Ok(())
                }),
                // the blocks end where they end when the lines come one by one
                (Ok(t), Sink::Bgzf(bg)) => {
                    let r = t
                        .lines()
                        .try_for_each(|x| bg.flush_try(x.len()).and_then(|()| bg.write(x)));
                    l.done(t);
                    r
                }
                _ => Err(Errno::Inval),
            };
            if let Err(e) = r {
                l.fail();
                return Err(e);
            }
        }
        if all
            && let Sink::Plain(hf) = &mut self.sink
            && let Err(e) = l.settle(hf)
        {
            l.fail();
            return Err(e);
        }
        Ok(())
    }

    /// Can the next record come as an [`InBlock`]? Only when workers make SAM text of it.
    #[inline]
    pub fn takes_blocks(&self) -> bool {
        self.idx.is_none() && self.lines.as_ref().is_some_and(|l| !l.has_failed())
    }

    /// [`SamOut::write1`] of a record that `inp` has given with [`HtsFile::read1_in_block`],
    /// before `inp` reads on. [`SamOut::takes_blocks`] was asked before that. The `core` may
    /// have been changed in what the line shows of it: flags and mapping quality.
    pub fn write1_in_block(
        &mut self,
        h: &SamHdr,
        core: &Core,
        (inp, at): (&HtsFile<'_>, InBlock),
    ) -> Result<(), Option<Errno>> {
        let (Some(l), Some(block)) = (&mut self.lines, inp.block_at_hand()) else {
            return Err(Some(Errno::Inval));
        };
        match l.push_in_block(h, core, block, at) {
            Taken::Sent => self.collect(false).map_err(Some),
            _ => Ok(()),
        }
    }

    /// Waits until the blocks and lines filled so far are written. For the end of a
    /// command's record loop: a write error the worker threads held back until now is
    /// reported as the failure to write a record that it is, not as a failure to close the
    /// file.
    pub fn settle(&mut self) -> Result<(), Errno> {
        self.collect(true)?;
        match &mut self.sink {
            Sink::Bgzf(b) => b.settle(),
            Sink::Cram(w) => w.settle(),
            Sink::Plain(_) => Ok(()),
        }
    }

    /// `fp->is_bgzf`.
    pub fn is_bgzf(&self) -> bool {
        matches!(self.sink, Sink::Bgzf(_))
    }

    /// `bgzf_tell(fp->fp.bgzf)` (0 for plain text and CRAM).
    pub fn tell(&self) -> u64 {
        match &self.sink {
            Sink::Bgzf(b) => b.tell(),
            Sink::Plain(_) | Sink::Cram(_) => 0,
        }
    }

    fn put(&mut self, data: &[u8]) -> Result<(), Errno> {
        match &mut self.sink {
            Sink::Plain(h) => h.hwrite(data).map(|_| ()),
            Sink::Bgzf(b) => b.write(data),
            Sink::Cram(_) => Err(Errno::BadF),
        }
    }

    /// `hts_set_fai_filename(fp, fn_aux)` (hts.c:2040-2060): the name is kept; a CRAM
    /// writer loads the reference at once (`cram_load_reference`). `Err` for C's -1.
    pub fn set_fai_filename(&mut self, fn_aux: &str, log: &mut Log<'_>) -> Result<(), ()> {
        self.fn_aux = Some(fn_aux.to_string());
        if let Sink::Cram(w) = &mut self.sink {
            w.load_reference(fn_aux.as_bytes(), log).map_err(|_| ())?;
        }
        Ok(())
    }

    /// `hts_set_opt(fp, CRAM_OPT_NO_REF, 1)`: nothing for a format other than CRAM.
    pub fn set_no_ref(&mut self) {
        if let Sink::Cram(w) = &mut self.sink {
            w.fd.no_ref = true;
        }
    }

    /// `out->fp.cram`: the CRAM writer, `None` for another format.
    pub fn cram_mut(&mut self) -> Option<&mut crate::cram::write::CramWriter<'a>> {
        match &mut self.sink {
            Sink::Cram(w) => Some(w),
            _ => None,
        }
    }

    /// `hts_set_opt(fp, CRAM_OPT_RM_UR, 1)`: nothing for a format other than CRAM.
    pub fn set_remove_ur(&mut self) {
        if let Sink::Cram(w) = &mut self.sink {
            w.fd.remove_ur = true;
        }
    }

    /// `sam_hdr_write(fp, h)`: `Err(errno)` (`None` where C fails without one); the
    /// messages of a CRAM writer go to `log`.
    pub fn hdr_write_log(&mut self, h: &SamHdr, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        match self.kind {
            OutKind::Cram => {
                let fn_aux = self.fn_aux.clone();
                let Sink::Cram(w) = &mut self.sink else {
                    return Err(None);
                };
                w.write_header(h, fn_aux.as_deref().map(str::as_bytes), log)
            }
            OutKind::Other => Err(Some(Errno::BadF)),
            // "Nothing to output; FASTQ has no file headers."
            OutKind::Fastx => Ok(()),
            OutKind::Bam => {
                let Sink::Bgzf(bg) = &mut self.sink else {
                    return Err(None);
                };
                bam_hdr_write(bg, h)
            }
            OutKind::Sam => {
                let Some(t) = h.sam_text_for_write() else {
                    return Ok(());
                };
                self.put(&t).map_err(Some)?;
                match &mut self.sink {
                    Sink::Plain(hf) => hf.hflush().map_err(Some),
                    Sink::Bgzf(b) => b.flush().map_err(Some),
                    Sink::Cram(_) => Err(None),
                }
            }
        }
    }

    /// `sam_write1(fp, h, b)`: `Err(errno)` (`None` where C fails without setting one).
    pub fn write1(&mut self, h: &SamHdr, b: &Bam1, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        match self.kind {
            OutKind::Other => Err(Some(Errno::BadF)),
            OutKind::Cram => {
                // sam_write1 -> cram_put_bam_seq (sam.c:4693-4700)
                let Sink::Cram(w) = &mut self.sink else {
                    return Err(None);
                };
                let r = w.put(b, log);
                let left = w.take_errno_event();
                if left.is_some() {
                    self.errno_event = left;
                }
                // a failure that sets no errno of its own is reported with the one the
                // encoder left on its way (C's callers print the global)
                r.map_err(|e| e.or(left))
            }
            OutKind::Fastx => {
                // sam.c:4702-4723
                let mut e = None;
                match self.write1_fastx(b, &mut e, log) {
                    Ok(()) => {
                        if e.is_some() {
                            self.errno_event = e;
                        }
                        Ok(())
                    }
                    Err(FastxWriteError::Io(e)) => Err(Some(e)),
                    Err(_) => Err(e),
                }
            }
            OutKind::Bam => {
                let Sink::Bgzf(bg) = &mut self.sink else {
                    return Err(None);
                };
                let Some(idx) = &mut self.idx else {
                    return bam_write1(bg, b, log);
                };
                // bam_write_idx1
                let block_len = b.data.len() - usize::from(b.core.l_extranul) + 32;
                bg.flush_try(4 + block_len).map_err(Some)?;
                idx.amend_last(bg.tell());
                bam_write1(bg, b, log)?;
                if idx
                    .push(
                        b.core.tid,
                        b.core.pos,
                        b.endpos(),
                        bg.tell(),
                        b.core.flag & BAM_FUNMAP == 0,
                        log,
                    )
                    .is_err()
                {
                    cannot_be_indexed("bam_write_idx1", h, b, log);
                    return Err(None);
                }
                Ok(())
            }
            OutKind::Sam => {
                // an index wants to know where each line ends: they are formatted here
                if let Some(l) = self.lines.as_mut().filter(|_| self.idx.is_none()) {
                    if l.has_failed() {
                        // the caller knows since the call that said so
                        return Err(Some(Errno::Io));
                    }
                    match l.push(h, b) {
                        Taken::Kept => return Ok(()),
                        Taken::Sent => return self.collect(false).map_err(Some),
                        Taken::No => self.collect(true).map_err(Some)?,
                    }
                }
                if sam_format1(h, b, &mut self.line, log).is_err() {
                    // sam_format1_append, bad_aux (sam.c:4412-4416): errno = EINVAL
                    return Err(Some(Errno::Inval));
                }
                self.line.push(b'\n');
                let line = std::mem::take(&mut self.line);
                let r = match &mut self.sink {
                    Sink::Bgzf(bg) => bg.flush_try(line.len()).and_then(|()| bg.write(&line)),
                    Sink::Plain(hf) => hf.hwrite(&line).map(|_| ()),
                    Sink::Cram(_) => Err(Errno::BadF),
                };
                self.line = line;
                r.map_err(Some)?;
                if let Some(idx) = &mut self.idx {
                    let off = match &self.sink {
                        Sink::Bgzf(bg) => bg.tell(),
                        Sink::Plain(_) | Sink::Cram(_) => 0,
                    };
                    if idx
                        .push(
                            b.core.tid,
                            b.core.pos,
                            b.endpos(),
                            off,
                            b.core.flag & BAM_FUNMAP == 0,
                            log,
                        )
                        .is_err()
                    {
                        cannot_be_indexed("sam_write1", h, b, log);
                        return Err(None);
                    }
                }
                Ok(())
            }
        }
    }

    /// `hts_flush(fp)`; the messages of a CRAM writer go to `log` (`cram_flush`: the open
    /// container is encoded and written).
    pub fn flush_log(&mut self, log: &mut Log<'_>) -> Result<(), Errno> {
        self.collect(true)?;
        match &mut self.sink {
            Sink::Plain(h) => h.hflush(),
            Sink::Bgzf(b) => b.flush(),
            Sink::Cram(w) => w.flush(log).map_err(|()| Errno::Io),
        }
    }

    /// `sam_idx_init(fp, h, min_shift, fnidx)`: 0, or -1 (the format cannot be indexed).
    pub fn idx_init(
        &mut self,
        h: &SamHdr,
        mut min_shift: i32,
        fnidx: &str,
        log: &mut Log<'_>,
    ) -> i32 {
        self.fnidx = Some(fnidx.to_string());
        // sam.c:1141-1144: a CRAM writer indexes each slice as it writes it; the errno of a
        // failed open is left in `errno_event`
        if let Sink::Cram(w) = &mut self.sink {
            return match w.idx_open(fnidx, log) {
                Ok(()) => 0,
                Err(e) => {
                    self.errno_event = Some(e);
                    -1
                }
            };
        }
        // sam.c:1124-1126: SAM text only when its compression is BGZF
        if !(self.kind == OutKind::Bam || (self.kind == OutKind::Sam && self.is_bgzf())) {
            return -1;
        }
        let (fmt, n_lvls) = if min_shift > 0 {
            let max_len = h
                .target_len
                .iter()
                .map(|&l| i64::from(l))
                .max()
                .unwrap_or(0);
            let mut n_lvls = 0;
            if adjust_csi_settings(max_len, &mut min_shift, &mut n_lvls, log).is_err() {
                return -1;
            }
            (IdxFmt::Csi, n_lvls)
        } else {
            min_shift = 14;
            (IdxFmt::Bai, 5)
        };
        if let Sink::Bgzf(bg) = &mut self.sink {
            // the header is written already (its flush waits for the workers): nothing to fail
            let _ = bg.number_blocks();
        }
        self.idx = Some(IdxBuild::new(
            h.n_targets() as i32,
            fmt,
            self.tell(),
            min_shift,
            n_lvls,
        ));
        0
    }

    /// `sam_idx_save(fp)`: finish the index and write it (`hts_idx_save_but_not_close`;
    /// the file is complete here, `hts_close` only closes it). `Err(errno)`.
    pub fn idx_save(&mut self, log: &mut Log<'_>) -> Result<(), Option<Errno>> {
        // sam.c:1168-1170: the CRAM index is flushed and closed by cram_close
        if let Sink::Cram(_) = &self.sink {
            return Ok(());
        }
        let Sink::Bgzf(bg) = &mut self.sink else {
            return Err(None);
        };
        bg.flush().map_err(Some)?;
        let Some(idx) = &mut self.idx else {
            return Err(None);
        };
        if let Some(a) = bg.block_addresses() {
            idx.resolve_offsets(|o| a.resolve(o));
        }
        let off = bg.tell();
        idx.amend_last(off);
        if idx.finish(off) < 0 {
            return Err(None);
        }
        let fnidx = self.fnidx.clone().unwrap_or_default();
        let fmt = idx.fmt;
        // bgzf_open(fnidx, "w" / "wu") = hopen(fnidx, ...)
        let hf = crate::hfile::hopen_w(&fnidx, None, log).map_err(Some)?;
        let level = if fmt == IdxFmt::Bai { -2 } else { -1 };
        let mut w = BgzfWriter::new(Box::new(hf), level);
        w.write(&idx.serialize(fmt)).map_err(Some)?;
        w.close().map_err(Some)
    }

    /// `hts_close(fp)` for a writer: 0, or -1; the messages of a CRAM writer (`cram_close`)
    /// go to `log`.
    pub fn close_log(self, log: &mut Log<'_>) -> i32 {
        if self.close_errno(log).is_ok() { 0 } else { -1 }
    }
}

/// `get_int_kmg` of a `block_size=` value: the number with a k/m/g suffix, as an `int`.
fn block_size_of(v: &str) -> usize {
    let b = v.as_bytes();
    let (mut n, end) = crate::record::strtol(b, 10);
    match b.get(end) {
        Some(b'k' | b'K') => n *= 1024,
        Some(b'm' | b'M') => n *= 1024 * 1024,
        Some(b'g' | b'G') => n *= 1024 * 1024 * 1024,
        _ => {}
    }
    usize::try_from(n as i32).unwrap_or(0)
}

/// `bam_hdr_write(fp, h)` (sam.c:346-416): the header in BGZF blocks, flushed at the end.
/// `Err(errno)` (`None` where C fails without one: a text longer than `UINT32_MAX`).
pub fn bam_hdr_write(bg: &mut BgzfWriter<'_>, h: &SamHdr) -> Result<(), Option<Errno>> {
    let text = h.bam_text_for_write();
    if text.len() as u64 > u64::from(u32::MAX) {
        return Err(None);
    }
    bg.write(b"BAM\x01").map_err(Some)?;
    bg.write(&(text.len() as u32).to_le_bytes()).map_err(Some)?;
    if !text.is_empty() {
        bg.write(&text).map_err(Some)?;
    }
    bg.write(&(h.n_targets() as i32).to_le_bytes())
        .map_err(Some)?;
    for (i, name) in h.target_name.iter().enumerate() {
        let n = &name[..name.iter().position(|&c| c == 0).unwrap_or(name.len())];
        bg.write(&((n.len() + 1) as i32).to_le_bytes())
            .map_err(Some)?;
        bg.write(n).map_err(Some)?;
        bg.write(&[0]).map_err(Some)?;
        bg.write(&h.target_len[i].to_le_bytes()).map_err(Some)?;
    }
    bg.flush().map_err(Some)
}

/// The `hts_log_error` of `bam_write_idx1` / `sam_write1` for a record the index refuses.
fn cannot_be_indexed(func: &str, h: &SamHdr, b: &Bam1, log: &mut Log<'_>) {
    let mut m = b"Read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(b"' with ref_name='");
    // "%s" of a NULL name prints "(null)" in glibc
    m.extend_from_slice(h.tid2name(b.core.tid).unwrap_or(b"(null)"));
    m.extend_from_slice(
        format!(
            "', ref_length={}, flags={}, pos={} cannot be indexed",
            h.tid2len(b.core.tid),
            b.core.flag,
            b.core.pos + 1
        )
        .as_bytes(),
    );
    log.error(func, m);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    /// One output on standard output: opened with `mode` and `--output-fmt FORMAT,OPTS`,
    /// the header and the records written, closed. (open result, stdout, stderr, errno left
    /// by the last write).
    fn run(
        mode: &str,
        format: &str,
        opts: &[(&str, &str)],
        sams: &[&str],
    ) -> (
        Result<OutKind, OpenOutError>,
        Vec<u8>,
        String,
        Option<Errno>,
    ) {
        let mut h = SamHdr::new();
        let mut out: Vec<u8> = Vec::new();
        let mut err = Vec::new();
        let fmt = OutFmt {
            format: format.to_string(),
            bgzf: false,
            specific: opts
                .iter()
                .map(|(k, v)| ((*k).to_string(), (*v).to_string()))
                .collect(),
            pool: None,
        };
        let mut left = None;
        let kind = {
            let mut log = Log::new(&mut err);
            let w: &mut dyn Write = &mut out;
            match SamOut::open("-", mode, &fmt, Some(w), 4096, &mut log) {
                Err(e) => Err(e),
                Ok(mut o) => {
                    let k = o.kind;
                    // a format sam_hdr_write refuses (vcf): EBADF, nothing written
                    let other = k == OutKind::Other;
                    assert_eq!(o.hdr_write_log(&h, &mut log).is_err(), other);
                    for s in sams {
                        let mut b = Bam1::default();
                        assert!(
                            crate::sam::sam_parse1(s.as_bytes(), &mut h, &mut b, &mut log) >= 0
                        );
                        assert_eq!(o.write1(&h, &b, &mut log).is_err(), other, "{s}");
                        left = o.errno_event.take();
                    }
                    // sam_idx_init: BAM and BGZF SAM only (sam.c:1125-1127)
                    let indexable = k == OutKind::Sam && o.is_bgzf();
                    assert_eq!(o.idx_init(&h, 14, "x.csi", &mut log) == 0, indexable);
                    assert_eq!(o.close_log(&mut log), 0);
                    Ok(k)
                }
            }
        };
        (kind, out, String::from_utf8_lossy(&err).into_owned(), left)
    }

    const FWD: &str = "r1\t65\t*\t0\t0\t*\t*\t0\t0\tACGT\t!#%'\tRG:Z:g1\tXB:Z:tt\tOX:Z:ca";
    const REV: &str = "r2\t145\t*\t0\t0\t*\t*\t0\t0\tAACG\t*\tBC:Z:GG";

    fn text(
        r: &(
            Result<OutKind, OpenOutError>,
            Vec<u8>,
            String,
            Option<Errno>,
        ),
    ) -> String {
        String::from_utf8_lossy(&r.1).into_owned()
    }

    /// The mode letters and `--output-fmt` choose FASTQ or FASTA (hts.c:924-930, 1640-1641);
    /// no header is written (sam.c:2066-2069); missing qualities are `B`, reverse reads are
    /// reverse-complemented; `fastq.gz` as a format keyword leaves the text uncompressed
    /// (the `z` of hts.c:936-939 is for SAM, VCF and text only).
    #[test]
    fn fastq_and_fasta_output_by_mode_and_format() {
        let fq = "@r1\nACGT\n+\n!#%'\n@r2\nCGTT\n+\nBBBB\n";
        let fa = ">r1\nACGT\n>r2\nCGTT\n";
        for (mode, format, want) in [
            ("wf", "", fq),
            ("wF", "", fa),
            ("w", "fastq", fq),
            ("wb", "fasta", fa),
            ("w", "fastq.gz", fq),
            ("wf0", "", fq),
            ("wfu", "", fq),
            ("wF", "fastq", fq),
            ("wf", "fasta", fa),
            ("wf", "fa.gz", fa),
        ] {
            let r = run(mode, format, &[], &[FWD, REV]);
            assert_eq!(r.0, Ok(OutKind::Fastx), "{mode} {format}");
            assert_eq!(text(&r), want, "{mode} {format}");
            assert_eq!(r.3, None);
        }
        // an explicit SAM / VCF format replaces the letters of a `.fq` name (hts.c:958-965):
        // SAM text (BGZF with the name's `z`), or a file sam_hdr_write refuses
        let r = run("wf", "sam", &[("fastq_rnum", "1")], &[FWD]);
        assert_eq!(r.0, Ok(OutKind::Sam));
        assert!(text(&r).starts_with("r1\t69\t*"), "{:?}", text(&r));
        let r = run("wfz", "sam.gz", &[], &[FWD]);
        assert_eq!(r.0, Ok(OutKind::Sam));
        assert!(r.1.starts_with(&[0x1f, 0x8b, 8, 4]));
        let r = run("wf", "vcf", &[], &[FWD]);
        assert_eq!((r.0, r.1.len()), (Ok(OutKind::Other), 0));
        // a `z` in the mode: BGZF (sam_open_mode of a `.fq.gz` name gives `fz`)
        let r = run("wfz", "", &[("level", "1")], &[FWD, REV]);
        assert!(r.1.starts_with(&[0x1f, 0x8b, 8, 4]));
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(&r.1[..])
            .read_to_end(&mut d)
            .expect("gzip");
        assert_eq!(String::from_utf8_lossy(&d), fq);
    }

    /// The `fastq_*` options of `--output-fmt` (hts.c:1276-1302, applied in order by
    /// hts_opt_apply and fastq_state_set), lower and upper case keys; on SAM output they
    /// do nothing.
    #[test]
    fn fastq_options_are_applied_in_order() {
        let opts = [
            ("fastq_rnum", "1"),
            ("FASTQ_CASAVA", "1"),
            ("fastq_barcode", "XB"),
            ("fastq_aux", "RG"),
            ("fastq_name2", "1"),
            ("FASTQ_UMI", "OX"),
        ];
        let r = run("wf", "", &opts, &[FWD, REV]);
        assert_eq!(
            text(&r),
            "@r1:CA/1 1:N:0:TT\tRG:Z:g1\nACGT\n+\n!#%'\n@r2/2 2:N:0:0\nCGTT\n+\nBBBB\n"
        );
        assert_eq!(r.2, "");
        // the last lookup of r2 (its XB tag) found nothing: ENOENT stays behind
        assert_eq!(r.3, Some(Errno::NoEnt));
        // every tag for a bare fastq_aux; a later fastq_umi replaces the earlier list
        let r = run(
            "wF",
            "",
            &[("fastq_aux", "1"), ("fastq_umi", "XB"), ("fastq_umi", "RG")],
            &[FWD],
        );
        assert_eq!(text(&r), ">r1:G+\tRG:Z:g1\tXB:Z:tt\tOX:Z:ca\nACGT\n");
        assert_eq!(r.3, None);
        // a bad UMI list warns, as fastq_state_set does
        let r = run("wf", "", &[("fastq_umi", "R")], &[FWD]);
        assert!(
            r.2.contains("[W::fastq_state_set] Bad UMI tag list 'R'"),
            "{}",
            r.2
        );
        // SAM output ignores them
        let r = run("w", "sam", &opts, &[FWD]);
        assert_eq!(r.0, Ok(OutKind::Sam));
        // (sam_parse1 sets UNMAP on a record without RNAME: 65 becomes 69)
        assert!(text(&r).starts_with("r1\t69\t*"), "{:?}", text(&r));
    }

    /// `fastq_umi_regex` on FASTQ / FASTA output: compiled (sam.c:3925-3935) and otherwise
    /// ignored by the writer; a pattern regcomp refuses fails the open with the reference's
    /// two lines and no strerror text; SAM output ignores it as C does.
    #[test]
    fn fastq_umi_regex_is_compiled_on_fastx_output_only() {
        for mode in ["wf", "wF"] {
            let r = run(mode, "", &[("fastq_umi_regex", "^(x)$")], &[FWD]);
            assert_eq!(r.0, Ok(OutKind::Fastx), "{mode}");
            assert_eq!(r.2, "", "{mode}");
            let plain = run(mode, "", &[], &[FWD]);
            assert_eq!(r.1, plain.1, "{mode}");
        }
        for bad in ["(", "["] {
            let r = run("w", "fastq", &[("FASTQ_UMI_REGEX", bad)], &[FWD]);
            assert_eq!(r.0, Err(OpenOutError::Errno(None)), "{bad}");
            assert_eq!(r.1, b"", "{bad}");
            assert!(
                r.2.contains(&format!(
                    "[E::fastq_state_set] Regular expression '{bad}' is not supported"
                )) && r.2.contains("[E::hts_open_format] Failed to open file \"")
                    && !r.2.contains(" : "),
                "{}",
                r.2
            );
        }
        let r = run("w", "sam", &[("fastq_umi_regex", "(")], &[FWD]);
        assert_eq!(r.0, Ok(OutKind::Sam));
    }
}
