//! `print_error` / `print_error_errno` (sam_utils.c).
use opaqs_hts::log::Errno;
use std::io::Write;

/// `print_error(subcommand, ...)`: `samtools <cmd>: <msg>\n` on stderr, after
/// `fflush(stdout)` as `vprint_error_core` does, so that output already produced comes first.
pub fn print_error(out: &mut dyn Write, err: &mut dyn Write, sub: &str, msg: &[u8]) {
    let _ = out.flush();
    let mut m = if sub.is_empty() {
        b"samtools: ".to_vec()
    } else {
        format!("samtools {sub}: ").into_bytes()
    };
    m.extend_from_slice(msg);
    m.push(b'\n');
    let _ = err.write_all(&m);
}

/// `print_error_errno(subcommand, ...)`: as [`print_error`] plus `: strerror(errno)` when set.
pub fn print_error_errno(
    out: &mut dyn Write,
    err: &mut dyn Write,
    sub: &str,
    msg: &[u8],
    errno: Option<Errno>,
) {
    let _ = out.flush();
    let mut m = if sub.is_empty() {
        b"samtools: ".to_vec()
    } else {
        format!("samtools {sub}: ").into_bytes()
    };
    m.extend_from_slice(msg);
    // `if (errno)`: an errno of 0 (`Errno::Other(0)`) adds nothing
    if let Some(e) = errno.filter(|e| *e != Errno::Other(0)) {
        m.extend_from_slice(b": ");
        m.extend_from_slice(e.strerror().as_bytes());
    }
    m.push(b'\n');
    let _ = err.write_all(&m);
}

/// The folder for temporary files a command cannot put next to its output (`collate` to
/// standard output, `reheader -c`): `$TMPDIR` when it is set; otherwise `/tmp`, as the C code
/// has it on Linux, and on Windows the folder the system names. The `_WIN32` branches of
/// bamshuf.c and bam_reheader.c ask `GetTempPath` there, and `std::env::temp_dir` is that
/// call: a fixed `/tmp` would be `\tmp` on the current drive, which as a rule does not
/// exist, so both commands would fail on a plain Windows PC. The one place where the port
/// follows a `_WIN32` branch.
///
/// `Err` (ledger D18) when `$TMPDIR` is set to a name that is not valid Unicode: it is
/// refused, never replaced by another folder. The caller prints [`TMPDIR_NOT_UNICODE`].
/// The system's folder on Windows goes through a lossy conversion only when it is not valid
/// Unicode itself (it is the system's own, not a name the user gave).
pub fn tmp_dir() -> Result<String, ()> {
    let t = match std::env::var("TMPDIR") {
        Ok(t) => Some(t),
        Err(std::env::VarError::NotPresent) => None,
        Err(std::env::VarError::NotUnicode(_)) => return Err(()),
    };
    Ok(tmp_dir_from(t, cfg!(windows)))
}

/// The message (after `samtools CMD: `) for a `$TMPDIR` that [`tmp_dir`] refuses.
pub const TMPDIR_NOT_UNICODE: &[u8] =
    b"the folder named by TMPDIR is not valid UTF-8 text and cannot be used as it is; refused";

/// [`tmp_dir`] with its two inputs given: the value of `$TMPDIR` and the platform.
pub fn tmp_dir_from(tmpdir: Option<String>, windows: bool) -> String {
    match tmpdir {
        Some(t) => t,
        None if windows => std::env::temp_dir().to_string_lossy().into_owned(),
        None => "/tmp".to_string(),
    }
}

/// The message (after `samtools CMD: `) that refuses an output which is the same file as
/// one of the inputs (ledger D17).
pub fn output_is_an_input_message(output: &str, input: &str) -> Vec<u8> {
    format!(
        "output file \"{output}\" is the same file as the input \"{input}\" (samtools 1.25 \
         overwrites the input while it reads it and loses records); refused"
    )
    .into_bytes()
}

/// Ledger D17: the first of `inputs` that is the same file as `output`
/// (by [`opaqs_hts::hfile::name_identity`]: also under another spelling, through a link, as a
/// `file:` URL, or on Windows in another letter case; of `x.bam##idx##x.bai` the file is
/// `x.bam`). Standard input and output (`-`) are never the same file as anything here; a
/// name that does not exist yet is no input.
pub fn output_is_an_input<'a, I>(output: &str, inputs: I) -> Option<&'a str>
where
    I: IntoIterator<Item = &'a str>,
{
    let out_id = data_identity(output)?;
    inputs
        .into_iter()
        .find(|i| data_identity(i) == Some(out_id))
}

/// The identity of the file a name opens, what stands before `##idx##` when the whole name
/// is no file.
fn data_identity(name: &str) -> Option<(u64, u64)> {
    use opaqs_hts::hfile::name_identity;
    name_identity(name).or_else(|| {
        let p = name.find(opaqs_hts::htsfile::HTS_IDX_DELIM)?;
        name_identity(&name[..p])
    })
}

/// The identities of the files `DATA##idx##INDEX` names, those that exist (the data file
/// alone for a name without an index).
pub fn identities(name: &str) -> Vec<(u64, u64)> {
    let delim = opaqs_hts::htsfile::HTS_IDX_DELIM;
    let index = name
        .find(delim)
        .and_then(|p| opaqs_hts::hfile::name_identity(&name[p + delim.len()..]));
    data_identity(name).into_iter().chain(index).collect()
}

/// [`output_is_an_input`] for an alignment output, with its message: the file itself, or with
/// `--write-index` the index written with it (the name after `##idx##`, or the output's with
/// `.csi` or `.crai`).
pub fn refuse_output(output: &str, write_index: bool, inputs: &[&str]) -> Option<Vec<u8>> {
    let refusal = |f: &str| {
        output_is_an_input(f, inputs.iter().copied()).map(|i| output_is_an_input_message(f, i))
    };
    if let Some(m) = refusal(output) {
        return Some(m);
    }
    if !write_index || output == "-" {
        return None;
    }
    let delim = opaqs_hts::htsfile::HTS_IDX_DELIM;
    match output.find(delim) {
        Some(p) => refusal(&output[p + delim.len()..]),
        None => refusal(&format!("{output}.csi")).or_else(|| refusal(&format!("{output}.crai"))),
    }
}

/// The identity of an opened output that is a regular file (ledger D17 (q)).
pub fn regular_identity(name: &str) -> Option<(u64, u64)> {
    let end = name
        .find(opaqs_hts::htsfile::HTS_IDX_DELIM)
        .unwrap_or(name.len());
    let p = opaqs_hts::hfile::local_path(&name[..end])?;
    if !std::fs::metadata(p).is_ok_and(|m| m.is_file()) {
        return None;
    }
    opaqs_hts::hfile::file_identity(std::path::Path::new(p))
}

/// Where a file stands that an output name opens: its identity, or the folder and the name for
/// one that does not exist yet (an index is written after the records).
#[derive(PartialEq, Eq)]
enum Place {
    There(u64, u64),
    New(std::path::PathBuf, String),
}

/// The [`Place`] of an output that is, or will be, a regular file. `name` is one file name: no
/// `##idx##` is taken apart here.
fn place(name: &str) -> Option<Place> {
    let p = std::path::Path::new(opaqs_hts::hfile::local_path(name)?);
    if let Ok(m) = std::fs::metadata(p) {
        let id = m
            .is_file()
            .then(|| opaqs_hts::hfile::file_identity(p))
            .flatten()?;
        return Some(Place::There(id.0, id.1));
    }
    let f = p.file_name()?.to_str()?;
    let folder = p.parent().filter(|d| !d.as_os_str().is_empty());
    let folder = std::fs::canonicalize(folder.unwrap_or(std::path::Path::new("."))).ok()?;
    if !cfg!(windows) {
        return Some(Place::New(folder, f.to_string()));
    }
    // the null device keeps nothing, under any extension
    let stem = f.split('.').next().unwrap_or(f);
    (!stem.eq_ignore_ascii_case("nul")).then(|| Place::New(folder, f.to_lowercase()))
}

/// Two of a command's outputs that are one file (ledger D17 (q)): `outputs` as named by the
/// user, each with the index that `write_index` puts beside it (or that stands after `##idx##`),
/// and `others`, files of another kind. Standard output and devices are never one file.
pub fn outputs_that_are_one_file(
    outputs: &[&str],
    write_index: bool,
    others: &[&str],
) -> Option<(String, String)> {
    let delim = opaqs_hts::htsfile::HTS_IDX_DELIM;
    let mut names: Vec<String> = Vec::new();
    for o in outputs.iter().filter(|o| **o != "-") {
        let (data, index) = match o.find(delim) {
            Some(p) => (&o[..p], Some(&o[p + delim.len()..])),
            None => (*o, None),
        };
        names.push(data.to_string());
        if write_index {
            match index {
                Some(i) => names.push(i.to_string()),
                None => names.extend([format!("{data}.csi"), format!("{data}.crai")]),
            }
        }
    }
    names.extend(others.iter().map(ToString::to_string));
    let mut seen: Vec<(Place, String)> = Vec::new();
    for n in names {
        let Some(p) = place(&n) else { continue };
        if let Some((_, first)) = seen.iter().find(|(q, _)| *q == p) {
            return Some((first.clone(), n));
        }
        seen.push((p, n));
    }
    None
}

/// The message that refuses two outputs which are one file by [`regular_identity`].
pub fn same_outputs_message(a: &str, b: &str) -> Vec<u8> {
    format!(
        "output files \"{a}\" and \"{b}\" are the same file (samtools 1.25 writes them through \
         two handles that overwrite each other's records); refused"
    )
    .into_bytes()
}

/// What `cat` and `reheader` say of a BAM whose raw bytes are no chain of whole blocks
/// ([`opaqs_hts::bgzfio::BlockChain`], ledger D17).
pub const DAMAGED_CHAIN: &str = "a BGZF block after its header is cut short or is not one \
     (samtools 1.25 copies it, and nothing can read the output from there on); refused";

/// The file names in a list of inputs (`-b`, `-f`), for [`output_is_an_input`] alone: what is
/// wrong with the list is for the command's own reading of it to say.
pub fn listed(list: Option<&str>) -> Vec<String> {
    list.and_then(|l| crate::cmd::bam_plcmd::read_file_list(l, &mut std::io::sink()).ok())
        .unwrap_or_default()
}

/// Empties a file that [`opaqs_hts::hfile::open_to_write`] opened, once it is known to be no
/// input. A device has nothing to cut.
pub fn cut(f: &std::fs::File) -> std::io::Result<()> {
    if f.metadata().is_ok_and(|m| m.is_file()) {
        f.set_len(0)
    } else {
        Ok(())
    }
}

/// A text output in a named file, buffered. The first write error is kept and every later
/// [`Write::flush`] gives it back (ledger D11), so a command that looks only at the last
/// flush, as C looks at `fclose` or at nothing, cannot lose a part of its output unnoticed.
pub struct TextFile<W: Write = std::fs::File> {
    w: std::io::BufWriter<W>,
    err: Option<(std::io::ErrorKind, Option<i32>)>,
}

impl<W: Write> TextFile<W> {
    pub fn new(w: W) -> Self {
        Self {
            w: std::io::BufWriter::new(w),
            err: None,
        }
    }

    fn keep(&mut self, r: std::io::Result<()>) -> std::io::Result<()> {
        if let Err(e) = r
            && self.err.is_none()
        {
            self.err = Some((e.kind(), e.raw_os_error()));
        }
        match self.err {
            None => Ok(()),
            Some((_, Some(code))) => Err(std::io::Error::from_raw_os_error(code)),
            Some((kind, None)) => Err(kind.into()),
        }
    }
}

impl<W: Write> Write for TextFile<W> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        let r = self.w.write_all(b);
        self.keep(r).map(|()| b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        let r = self.w.flush();
        self.keep(r)
    }
}

impl<W: Write> std::fmt::Debug for TextFile<W> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TextFile").finish_non_exhaustive()
    }
}

/// `calloc(n, sizeof(T))` for a size that an option or a file names: `None` when there is no room
/// (ledger D15). `vec![0; n]` would end the program there.
pub fn zeros<T: Copy + Default>(n: usize) -> Option<Vec<T>> {
    let mut v: Vec<T> = Vec::new();
    if !limit::allows(n.saturating_mul(std::mem::size_of::<T>())) || v.try_reserve_exact(n).is_err()
    {
        return None;
    }
    v.resize(n, T::default());
    Some(v)
}

/// `realloc(v, n * sizeof(T))` with the new part zeroed: `v` has `n` elements and no room for
/// more. False when there is no room (`v` is as it was).
pub fn resize_exact<T: Copy + Default>(v: &mut Vec<T>, n: usize) -> bool {
    if let Some(more) = n.checked_sub(v.len())
        && (!limit::allows(n.saturating_mul(std::mem::size_of::<T>()))
            || v.try_reserve_exact(more).is_err())
    {
        return false;
    }
    v.resize(n, T::default());
    true
}

/// Room for `n` further bytes (`ks_expand`); false when there is none.
pub fn expand(v: &mut Vec<u8>, n: i64) -> bool {
    let n = usize::try_from(n).unwrap_or(0);
    limit::allows(v.len().saturating_add(n)) && v.try_reserve(n).is_ok()
}

#[cfg(not(test))]
mod limit {
    #[inline]
    pub(super) fn allows(_: usize) -> bool {
        true
    }
}

/// In unit tests a thread can say how many bytes one allocation may have: the way to see a failed
/// allocation without filling the machine's memory.
#[cfg(test)]
pub(crate) mod limit {
    use std::cell::Cell;

    thread_local!(static MOST: Cell<usize> = const { Cell::new(usize::MAX) });

    pub(super) fn allows(n: usize) -> bool {
        n <= MOST.get()
    }

    /// `f` with no allocation of [`super::zeros`], [`super::resize_exact`] or [`super::expand`]
    /// over `n` bytes.
    pub(crate) fn with<R>(n: usize, f: impl FnOnce() -> R) -> R {
        MOST.set(n);
        let r = f();
        MOST.set(usize::MAX);
        r
    }
}

/// `-h` or `--help` given to a command that has no such option (it prints its usage then).
pub fn asks_for_help(args: &[String]) -> bool {
    args.iter().skip(1).any(|a| a == "-h" || a == "--help")
}

/// C `strtoull(s, NULL, 0)`.
pub fn strtoull0(s: &str) -> u64 {
    opaqs_hts::record::strtoul(s.as_bytes()).0
}

/// The `hFILE` buffer size htslib gives standard output (`hdopen(STDOUT_FILENO)`:
/// `blksize(1)`): 128 KiB for a FIFO or where `struct stat` has no `st_blksize` (Windows),
/// else `st_blksize`.
pub fn stdout_hfile_capacity() -> usize {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        let f = std::io::stdout()
            .as_fd()
            .try_clone_to_owned()
            .ok()
            .map(std::fs::File::from);
        opaqs_hts::hfile::write_capacity(f.as_ref())
    }
    #[cfg(not(unix))]
    {
        opaqs_hts::hfile::write_capacity(None)
    }
}

#[cfg(test)]
mod tests {
    use super::{TextFile, tmp_dir_from};
    use std::io::Write;

    /// A sink whose first write fails (the disk is full) and that takes everything after it
    /// (room was made).
    struct FullOnce(bool);

    impl Write for FullOnce {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            if std::mem::take(&mut self.0) {
                return Err(std::io::ErrorKind::StorageFull.into());
            }
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn a_text_file_keeps_its_first_write_error() {
        let mut f = TextFile::new(FullOnce(true));
        let mut failed = 0;
        for _ in 0..3 {
            failed += i32::from(f.write_all(&[b'x'; 6000]).is_err());
        }
        assert!(failed > 0);
        for _ in 0..2 {
            let e = f.flush().expect_err("the lost write");
            assert_eq!(e.kind(), std::io::ErrorKind::StorageFull);
        }
        let mut f = TextFile::new(FullOnce(false));
        assert!(f.write_all(&[b'x'; 10_000]).is_ok() && f.flush().is_ok());
    }

    #[test]
    fn the_temporary_folder_is_tmpdir_then_the_platforms() {
        assert_eq!(tmp_dir_from(Some("x/y".into()), true), "x/y");
        assert_eq!(tmp_dir_from(Some("x/y".into()), false), "x/y");
        // an empty TMPDIR is taken as it is, as C's getenv gives it
        assert_eq!(tmp_dir_from(Some(String::new()), false), "");
        assert_eq!(tmp_dir_from(None, false), "/tmp");
        let system = std::env::temp_dir().to_string_lossy().into_owned();
        assert_eq!(tmp_dir_from(None, true), system);
        // (the two rules cannot be told apart where the system itself says /tmp)
        if cfg!(windows) {
            assert_ne!(system, "/tmp");
        }
    }

    /// `samtools ARGS` on standard input, with no single buffer over `most` bytes.
    fn run(most: usize, args: &[&str], sam: &str) -> (i32, String, String) {
        let mut argv = vec!["samtools".to_string()];
        argv.extend(args.iter().map(|s| (*s).to_string()));
        let mut inp: &[u8] = sam.as_bytes();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let mut io = crate::Io {
            stdin: crate::StdinSource::Stream(&mut inp),
            stdin_is_tty: false,
            stdout: &mut out,
            stderr: &mut err,
            posixly_correct: false,
        };
        let code = super::limit::with(most, || crate::bamtk::run(&argv, &mut io));
        let text = |v: Vec<u8>| String::from_utf8_lossy(&v).into_owned();
        (code, text(out), text(err))
    }

    /// Sizes that an option or a file names: no room is a message and exit status 1, as the
    /// checked `calloc`s of C have it, not the end of the program (ledger D15).
    #[test]
    fn no_room_for_a_buffer_is_an_error_of_the_command() {
        let q = "I".repeat(20);
        let mut sam = "@SQ\tSN:c\tLN:20000\n".to_string();
        for i in 0..20 {
            let s = ["ACGTTGCAACGGTCATTGCA", "ACGATGCTACGGTCATTGCA"][i % 2];
            sam += &format!("r{i}\t0\tc\t11\t60\t20M\t*\t0\t0\t{s}\t{q}\n");
        }
        let long = "@SQ\tSN:c\tLN:20000\n".to_string()
            + &format!("r\t0\tc\t11\t60\t10M9000N10M\t*\t0\t0\tACGTTGCAACGGTCATTGCA\t{q}\n");
        let apart = "@SQ\tSN:c\tLN:20000\n".to_string()
            + &format!("r\t0\tc\t11\t60\t20M\t*\t0\t0\tACGTTGCAACGGTCATTGCA\t{q}\n")
            + &format!("s\t0\tc\t15001\t60\t20M\t*\t0\t0\tACGTTGCAACGGTCATTGCA\t{q}\n");
        for (args, sam, message) in [
            (
                &["coverage", "-m", "-w", "5000", "-"][..],
                &sam,
                "samtools coverage: Failed to allocate memory: Cannot allocate memory\n",
            ),
            (
                &["coverage", "-m", "-w", "2000", "-"],
                &sam,
                "a histogram has more bins than there is memory for",
            ),
            (
                &["depth", "-"],
                &long,
                "not enough memory for the span of this read",
            ),
            (
                &["consensus", "-a", "-"],
                &sam,
                "samtools consensus: failed\n",
            ),
            (&["consensus", "-"], &apart, "samtools consensus: failed\n"),
            (
                &["phase", "-"],
                &sam,
                "samtools phase: Dynamic programming failed: Cannot allocate memory\n",
            ),
        ] {
            let (code, _, err) = run(8500, args, sam);
            assert_eq!(code, 1, "{args:?}: {err}");
            assert!(err.contains(message), "{args:?}: {err}");
            let (code, _, err) = run(usize::MAX, args, sam);
            assert_eq!(code, 0, "{args:?}: {err}");
        }
    }
}
