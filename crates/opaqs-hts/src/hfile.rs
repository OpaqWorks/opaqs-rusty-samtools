//! `hFILE`: a buffered input with `hpeek`, `hread`, `hgetln` and the `hseek` that
//! `bgzf_check_EOF` and `razf_info` need. Sources are a file on disk, a file handle lent by
//! the caller (standard input backed by its own OS handle, as `hdopen(STDIN_FILENO)` is in
//! C), or a borrowed stream that cannot seek (an injected test input).
use crate::log::{Errno, Log};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

enum Src<'a> {
    File(File),
    FileRef(&'a mut File),
    Stream(&'a mut dyn Read),
    /// An in-memory, immobile `hFILE` (`hfile_init_fixed`: `data:` URLs and `preload:`):
    /// the bytes and the read position.
    Mem(Vec<u8>, usize),
    /// A directory opened as a file, as Linux `open(2)` allows: every read fails `EISDIR`.
    Dir,
    /// fd 0 after something closed it: reads and seeks fail `EBADF`.
    Closed,
}

/// What `"-"` reads: a handle that may be seekable (a redirected file), or a plain stream.
pub enum StdinSource<'a> {
    /// A byte stream with no seek (`lseek` fails with `ESPIPE`).
    Stream(&'a mut dyn Read),
    /// An OS file handle: seekable when it is a regular file, as fd 0 is in C.
    File(&'a mut File),
    /// fd 0 has been closed (`gzclose` of the `gzdopen(fileno(stdin))` of `bed_read("-")`):
    /// `hdopen(0)` still succeeds, every read and seek on it fails with `EBADF`, `isatty`
    /// is false.
    Closed,
}

impl std::fmt::Debug for StdinSource<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            StdinSource::Stream(_) => "StdinSource::Stream",
            StdinSource::File(_) => "StdinSource::File",
            StdinSource::Closed => "StdinSource::Closed",
        })
    }
}

/// A reader on a closed fd: every `read(2)` fails with `EBADF`.
struct ClosedFd;

impl Read for ClosedFd {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        Err(errno_to_io(Errno::BadF))
    }
}

impl StdinSource<'_> {
    /// The same source for a shorter borrow (each `open("-")` takes one).
    pub fn reborrow(&mut self) -> StdinSource<'_> {
        match self {
            StdinSource::Stream(s) => StdinSource::Stream(&mut **s),
            StdinSource::File(f) => StdinSource::File(f),
            StdinSource::Closed => StdinSource::Closed,
        }
    }

    /// A second, simultaneous open of fd 0 (`hdopen(STDIN_FILENO)` once more): a duplicated
    /// OS handle on the same open file, so it shares the file position as the C program's
    /// two `hFILE`s on fd 0 do. `None` for an injected stream (it has no handle to share)
    /// and for a closed fd 0.
    pub fn try_dup(&self) -> Option<File> {
        match self {
            StdinSource::Stream(_) | StdinSource::Closed => None,
            StdinSource::File(f) => f.try_clone().ok(),
        }
    }

    /// The bytes of fd 0 as `read(2)` gives them (for `gzdopen(fileno(stdin))` readers).
    pub fn into_reader<'r>(self) -> Box<dyn Read + 'r>
    where
        Self: 'r,
    {
        match self {
            StdinSource::Stream(s) => Box::new(s),
            StdinSource::File(f) => Box::new(f),
            StdinSource::Closed => Box::new(ClosedFd),
        }
    }
}

/// The URL scheme handlers of `find_scheme_handler` (hfile.c:1179) in this port's build:
/// the built-in `data`, `file` and `preload` (hfile.c:1116-1127), `mem` and the dummy
/// `crypt4gh` plug-in (registered by `load_hfile_plugins` in every build), and the
/// unknown-scheme handler for everything else. No libcurl / gcs / s3 plug-in: remote
/// schemes (`http`, `https`, `ftp`, `s3`, `gs`, ...) get the unknown-scheme handler
/// (ledger D9, remote I/O is out of scope).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scheme {
    Data,
    File,
    Preload,
    Mem,
    Crypt4gh,
    Unknown,
}

/// `find_scheme_handler(s)`: `None` when the name is not a URL. A scheme is 2 to 11 bytes
/// of `[A-Za-z0-9+.-]` before a `:` (one byte is a Windows drive letter: not a URL),
/// matched case-insensitively.
pub fn find_scheme(fname: &str) -> Option<Scheme> {
    let s = fname.as_bytes();
    let mut i = 0;
    while i < 12 {
        match s.get(i) {
            Some(&c) if c.is_ascii_alphanumeric() || matches!(c, b'+' | b'-' | b'.') => i += 1,
            Some(b':') => break,
            _ => return None,
        }
    }
    if i <= 1 || i >= 12 {
        return None;
    }
    Some(match s[..i].to_ascii_lowercase().as_slice() {
        b"data" => Scheme::Data,
        b"file" => Scheme::File,
        b"preload" => Scheme::Preload,
        b"mem" => Scheme::Mem,
        b"crypt4gh" => Scheme::Crypt4gh,
        _ => Scheme::Unknown,
    })
}

/// `hisremote(fname)`: only `mem:` (`hfile_always_remote`), also behind `preload:`
/// (`is_preload_url_remote`); every other handler of this build is `hfile_always_local`.
pub fn hisremote(fname: &str) -> bool {
    match find_scheme(fname) {
        Some(Scheme::Mem) => true,
        Some(Scheme::Preload) => hisremote(&fname[8..]),
        _ => false,
    }
}

/// `crypt4gh_needed` (hfile.c:938) in the form of a Linux release build with plug-ins
/// enabled (`--enable-plugins`; no hFILE plug-in found on HTS_PATH, so the remote schemes
/// fall to the unknown-scheme handler). The Windows reference, built without plug-ins,
/// prints one more line ("You also need to rebuild HTSlib with plug-ins enabled."); the
/// differential test maps it by name.
pub(crate) fn crypt4gh_needed(url: &str, log: &mut Log<'_>) -> Errno {
    let u = url.strip_prefix("crypt4gh:").unwrap_or(url);
    log.error(
        "crypt4gh_needed",
        format!(
            "Accessing \"{u}\" needs the crypt4gh plug-in.\n\
             It can be found at https://github.com/samtools/htslib-crypt4gh\n\
             If you have the plug-in, please ensure it can be found on your HTS_PATH."
        ),
    );
    Errno::ProtoNoSupport
}

/// `hopen_fd_fileuri`'s path: `file://localhost/P` and `file:///P` become `/P`; any other
/// form is `EPROTONOSUPPORT` (the `_WIN32` drive-letter rule is not taken, ledger D5).
fn file_uri_path(url: &str) -> Result<&str, Errno> {
    let slash = |r: &&str| r.starts_with('/');
    url.strip_prefix("file://localhost")
        .filter(slash)
        .or_else(|| url.strip_prefix("file://").filter(slash))
        .ok_or(Errno::ProtoNoSupport)
}

fn dehex(c: u8) -> Option<u8> {
    match c {
        b'a'..=b'f' => Some(c - b'a' + 10),
        b'A'..=b'F' => Some(c - b'A' + 10),
        b'0'..=b'9' => Some(c - b'0'),
        _ => None,
    }
}

/// `hts_decode_percent` (textutils.c:45).
fn decode_percent(s: &[u8]) -> Vec<u8> {
    let mut d = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'%'
            && let (Some(hi), Some(lo)) = (
                s.get(i + 1).copied().and_then(dehex),
                s.get(i + 2).copied().and_then(dehex),
            )
        {
            d.push((hi << 4) | lo);
            i += 3;
        } else {
            d.push(s[i]);
            i += 1;
        }
    }
    d
}

/// `hts_decode_base64` (textutils.c:79): quartets until one is incomplete, then the one or
/// two bytes its first characters give.
fn decode_base64(s: &[u8]) -> Vec<u8> {
    fn debase64(c: Option<&u8>) -> Option<u32> {
        match *c? {
            c @ b'a'..=b'z' => Some(u32::from(c - b'a') + 26),
            c @ b'A'..=b'Z' => Some(u32::from(c - b'A')),
            c @ b'0'..=b'9' => Some(u32::from(c - b'0') + 52),
            b'/' => Some(63),
            b'+' => Some(62),
            _ => None,
        }
    }
    // `*d++ = ...` stores the low byte
    let lo8 = |v: u32| v.to_le_bytes()[0];
    let mut d = Vec::new();
    let mut it = s.iter();
    loop {
        let x0 = debase64(it.next());
        let x1 = x0.and_then(|_| debase64(it.next()));
        let x2 = x1.and_then(|_| debase64(it.next()));
        let x3 = x2.and_then(|_| debase64(it.next()));
        if let (Some(a), Some(b), Some(c), Some(e)) = (x0, x1, x2, x3) {
            d.extend_from_slice(&[
                lo8((a << 2) | (b >> 4)),
                lo8((b << 4) | (c >> 2)),
                lo8((c << 6) | e),
            ]);
            continue;
        }
        if let (Some(a), Some(b)) = (x0, x1) {
            d.push(lo8((a << 2) | (b >> 4)));
            if let Some(c) = x2 {
                d.push(lo8((b << 4) | (c >> 2)));
            }
        }
        return d;
    }
}

/// `hopen_mem` (hfile.c:848): the bytes of a `data:` URL. No comma is `EINVAL`, a mode
/// without `r` `EROFS`; `;base64` (any case) right before the comma selects base64,
/// otherwise percent decoding.
fn data_url(url: &str, read: bool) -> Result<Vec<u8>, Errno> {
    let u = url.as_bytes();
    let Some(comma) = u.iter().position(|&c| c == b',') else {
        return Err(Errno::Inval);
    };
    if !read {
        return Err(Errno::RoFs);
    }
    let data = &u[comma + 1..];
    if comma >= 7 && u[comma - 7..comma].eq_ignore_ascii_case(b";base64") {
        Ok(decode_base64(data))
    } else {
        Ok(decode_percent(data))
    }
}

/// `hopen(fname, "r")` (hfile.c:1320): the scheme handler, `"-"` (fd 0), or a local file.
/// A directory opens (its reads fail `EISDIR`), as on Linux. `stdin` serves `"-"` (`None`:
/// there is none to lend here, `EBADF`).
pub fn hopen<'a>(
    fname: &str,
    stdin: Option<StdinSource<'a>>,
    log: &mut Log<'_>,
) -> Result<HFile<'a>, Errno> {
    match find_scheme(fname) {
        None if fname == "-" => stdin.map(HFile::stdin).ok_or(Errno::BadF),
        None => HFile::open_fd(Path::new(fname)),
        Some(Scheme::Data) => Ok(HFile::new(Src::Mem(data_url(fname, true)?, 0))),
        Some(Scheme::File) => HFile::open_fd(Path::new(file_uri_path(fname)?)),
        Some(Scheme::Preload) => hopen(&fname[8..], stdin, log)?.preload(),
        // hopen_not_supported: `mem:` only works through hopen's vopen interface
        Some(Scheme::Mem) => Err(Errno::Inval),
        Some(Scheme::Crypt4gh) => Err(crypt4gh_needed(fname, log)),
        Some(Scheme::Unknown) => HFile::open_fd(Path::new(fname)).map_err(unknown_scheme_errno),
    }
}

/// The errno Linux `open(2)` gives for `path`, where this platform's open failed with `e`
/// (from knowledge of Linux path resolution): a component of the directory part that is
/// not a directory is `ENOTDIR` and the first missing one `ENOENT` (Windows says "path not
/// found" for both); a name ending in `/` is `ENOTDIR` when it names a file, and `EISDIR`
/// when created for writing; a directory opened for writing is `EISDIR` (Windows says
/// "access denied"). For reading, a directory is reported as `EISDIR` too: Linux opens it
/// and its first read fails so; callers that must open it check for a directory first.
pub fn linux_open_errno(path: &Path, e: &std::io::Error, write: bool) -> Errno {
    let s = path.as_os_str().to_string_lossy();
    let trailing = s.ends_with('/') || s.ends_with('\\');
    let comps: Vec<&std::ffi::OsStr> = path.iter().collect();
    let mut prefix = std::path::PathBuf::new();
    for (k, c) in comps.iter().enumerate() {
        prefix.push(c);
        let last = k + 1 == comps.len();
        if last && !trailing {
            break;
        }
        match std::fs::metadata(&prefix) {
            Ok(m) if !m.is_dir() => return Errno::NotDir,
            Ok(_) => {}
            Err(m) if m.kind() == std::io::ErrorKind::NotFound => {
                return if last && write {
                    Errno::IsDir
                } else {
                    Errno::NoEnt
                };
            }
            Err(m) => return Errno::from_io(&m),
        }
    }
    if std::fs::metadata(path).is_ok_and(|m| m.is_dir()) {
        return Errno::IsDir;
    }
    Errno::from_io(e)
}

/// The identity of the file a path names (device and inode; on Windows the volume serial
/// number and the file index), `None` when it cannot be opened. Two names of one file give
/// the same identity (also through links, `.` / `..` and, on Windows, letter case).
pub fn file_identity(path: &Path) -> Option<(u64, u64)> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let m = std::fs::metadata(path).ok()?;
        Some((m.dev(), m.ino()))
    }
    #[cfg(windows)]
    {
        let f = File::open(path).ok()?;
        let i = winapi_util::file::information(&f).ok()?;
        Some((i.volume_serial_number(), i.file_index()))
    }
    #[cfg(not(any(unix, windows)))]
    {
        let _ = path;
        None
    }
}

/// [`file_identity`] of an open file.
fn identity(f: &File) -> Option<(u64, u64)> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let m = f.metadata().ok()?;
        Some((m.dev(), m.ino()))
    }
    #[cfg(windows)]
    {
        let i = winapi_util::file::information(f).ok()?;
        Some((i.volume_serial_number(), i.file_index()))
    }
    #[cfg(not(any(unix, windows)))]
    {
        let _ = f;
        None
    }
}

/// Reads at `at` until `room` is full, the file ends or a read fails: the bytes read. The
/// position of the handle does not count, and may change.
pub(crate) fn read_at(f: &File, room: &mut [u8], at: u64) -> usize {
    #[cfg(unix)]
    use std::os::unix::fs::FileExt;
    #[cfg(windows)]
    use std::os::windows::fs::FileExt;
    let mut n = 0;
    while n < room.len() {
        #[cfg(unix)]
        let r = f.read_at(&mut room[n..], at + n as u64);
        #[cfg(windows)]
        let r = f.seek_read(&mut room[n..], at + n as u64);
        #[cfg(not(any(unix, windows)))]
        let r: std::io::Result<usize> = Ok(0);
        match r {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => break,
        }
    }
    n
}

/// The local file a name opens, as `hopen` resolves it: a plain path (a name with an unknown
/// scheme is opened as a path too), the path of a `file:` URL, the target of `preload:`.
/// `None` for standard input / output and for a name that is no local file (`data:`, `mem:`,
/// `crypt4gh:`, a `file:` URL of a form `hopen` does not take).
pub fn local_path(name: &str) -> Option<&str> {
    match find_scheme(name) {
        None | Some(Scheme::Unknown) => (name != "-").then_some(name),
        Some(Scheme::File) => file_uri_path(name).ok(),
        Some(Scheme::Preload) => local_path(&name[8..]),
        Some(Scheme::Data | Scheme::Mem | Scheme::Crypt4gh) => None,
    }
}

/// [`file_identity`] of the local file `name` opens ([`local_path`]).
pub fn name_identity(name: &str) -> Option<(u64, u64)> {
    file_identity(Path::new(local_path(name)?))
}

/// `fopen(path, "w")` / `open(path, O_WRONLY | O_CREAT | O_TRUNC)` with Linux's errno.
pub fn create_file(path: &Path) -> Result<File, Errno> {
    if std::fs::metadata(path).is_ok_and(|m| m.is_dir()) {
        return Err(Errno::IsDir);
    }
    File::create(path).map_err(|e| linux_open_errno(path, &e, true))
}

/// [`create_file`] that leaves the bytes of an existing file: for a command that opens its
/// output (as C does, with C's errors) before it knows its inputs, and empties it once the
/// output is known to be none of them (ledger D17 (f)).
pub fn open_to_write(path: &Path) -> Result<File, Errno> {
    if std::fs::metadata(path).is_ok_and(|m| m.is_dir()) {
        return Err(Errno::IsDir);
    }
    std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(false)
        .open(path)
        .map_err(|e| linux_open_errno(path, &e, true))
}

/// `open(path, O_RDONLY)` with Linux's errno; a directory is `Err(EISDIR)` (see
/// [`linux_open_errno`]).
pub fn open_file(path: &Path) -> Result<File, Errno> {
    if std::fs::metadata(path).is_ok_and(|m| m.is_dir()) {
        return Err(Errno::IsDir);
    }
    File::open(path).map_err(|e| linux_open_errno(path, &e, false))
}

/// Does `hopen(name, mode)` open fd 0 / fd 1 (`"-"`, also behind `preload:`)? Such an
/// `hFILE` is shared (`hopen_fd_stdinout` adds `S` to the mode): `hclose` leaves the fd open.
pub fn names_stdin(name: &str) -> bool {
    name == "-" || (find_scheme(name) == Some(Scheme::Preload) && names_stdin(&name[8..]))
}

/// `hopen_unknown_scheme`: a missing file is `EPROTONOSUPPORT` (a missing plug-in). On
/// Linux the name is an ordinary relative path; Windows rejects some such names outright
/// (`ERROR_INVALID_NAME`), which is taken as the missing file Linux would report.
fn unknown_scheme_errno(e: Errno) -> Errno {
    if e == Errno::NoEnt {
        Errno::ProtoNoSupport
    } else {
        e
    }
}

/// `hopen(fname, "w")`: the same dispatch for writing. `stdout` serves `"-"` (the writer
/// and its `blksize`); `data:` is `EROFS` (`EINVAL` without a comma), `preload:` opens
/// (and truncates) its target and then fails reading it (`EBADF`), as `hpreload` does.
pub fn hopen_w<'a>(
    fname: &str,
    stdout: Option<(&'a mut dyn std::io::Write, usize)>,
    log: &mut Log<'_>,
) -> Result<HFileW<'a>, Errno> {
    hopen_w_mode(fname, stdout, false, log)
}

/// [`hopen_w`] with `excl`: an `x` in the mode (`hfile_oflags`: `O_EXCL`), so that a name
/// that exists already fails with `EEXIST` (sort's temporary files).
pub fn hopen_w_mode<'a>(
    fname: &str,
    stdout: Option<(&'a mut dyn std::io::Write, usize)>,
    excl: bool,
    log: &mut Log<'_>,
) -> Result<HFileW<'a>, Errno> {
    let create = |p: &str| {
        if excl {
            HFileW::create_excl(Path::new(p))
        } else {
            HFileW::create(Path::new(p))
        }
    };
    match find_scheme(fname) {
        None if fname == "-" => stdout
            .map(|(w, cap)| HFileW::shared(w, cap))
            .ok_or(Errno::BadF),
        None => create(fname),
        Some(Scheme::Data) => Err(data_url(fname, false).err().unwrap_or(Errno::RoFs)),
        Some(Scheme::File) => create(file_uri_path(fname)?),
        Some(Scheme::Preload) => {
            let _ = hopen_w_mode(&fname[8..], stdout, excl, log)?;
            Err(Errno::BadF)
        }
        Some(Scheme::Mem) => Err(Errno::Inval),
        Some(Scheme::Crypt4gh) => Err(crypt4gh_needed(fname, log)),
        Some(Scheme::Unknown) => create(fname).map_err(unknown_scheme_errno),
    }
}

/// A readable `hFILE`.
pub struct HFile<'a> {
    src: Src<'a>,
    /// The bytes read lie in `buf[pos..end]`; what is behind them is left from before (the
    /// memory is cleared once, not for every read).
    buf: Vec<u8>,
    pos: usize,
    end: usize,
    /// Bytes to ask the file for at a time, while it is read on and on ([`CHUNK`] else).
    step: usize,
    eof: bool,
    /// `has_errno` of a failed read, sticky.
    pub err: Option<Errno>,
    /// `has_errno` left by a failed `hseek` that the caller did not clear (`hclearerr`):
    /// `hclose` reports it.
    pub seek_err: Option<Errno>,
    /// Bytes consumed by the reader so far (`htell`).
    offset: u64,
    /// The last `ahead` bytes before `end` came through [`HFile::look_ahead`]: the reads
    /// proper have not got to them, and nothing that reads this `hFILE` can tell they are
    /// there.
    ahead: usize,
    /// What the look-ahead ran into behind those bytes; it counts when the reads proper get
    /// there.
    ahead_end: Option<End>,
    look: Look,
    /// The name of a file this `hFILE` opened itself.
    path: Option<PathBuf>,
    /// How far the position of the file lies behind `offset`: bytes passed by without being
    /// read ([`HFile::pass_unread`]). The buffer is empty then.
    owed: u64,
    /// How often the buffer was given up for a seek.
    reading: u64,
}

/// Where the bytes of an input stop.
#[derive(Clone, Copy, PartialEq, Eq)]
enum End {
    Eof,
    Error(Errno),
}

/// How [`HFile::look_ahead`] may read.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Look {
    /// Not found out yet; `opened` when this `hFILE` opened the file itself.
    Ask { opened: bool },
    /// The file position is this `hFILE`'s alone.
    Free,
    /// A file on disk whose position others see too (a redirected fd 0, which a second
    /// `hdopen(0)` shares): it is put back after every look-ahead.
    PutBack,
    /// A pipe, a console: only what the reads proper have fetched anyway. Reading more
    /// could wait for a producer that waits for us.
    Fetched,
}

impl std::fmt::Debug for HFile<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HFile")
            .field("offset", &self.offset)
            .finish_non_exhaustive()
    }
}

const CHUNK: usize = 1 << 16;
/// The most [`HFile::look_ahead`] asks the file for beyond what is wanted.
const MOST_AT_ONCE: usize = 1 << 20;

/// The buffer htslib gives a pipe (`blksize`, hfile.c:656): so far back a stream can be read
/// again, and so far ahead its reader can jump.
const BEHIND: usize = 128 << 10;
/// The most a file is asked for at a time: more hardly pays, and hundreds of files may be
/// open (the parts of a sort).
const MOST: usize = 1 << 17;

/// Is this handle a file on disk? Windows lets `SetFilePointerEx` "succeed" on a pipe, so
/// the kind of handle has to be told apart first: `GetFileType` (through `winapi-util`,
/// which keeps the `unsafe` call out of this crate) says `FILE_TYPE_DISK` only for a file
/// on disk; a pipe is `FILE_TYPE_PIPE`, a console or the `NUL` device `FILE_TYPE_CHAR`.
#[cfg(windows)]
fn is_disk_file(f: &File) -> bool {
    winapi_util::file::typ(f).is_ok_and(|t| t.is_disk())
}

#[cfg(not(windows))]
fn is_disk_file(f: &File) -> bool {
    f.metadata().is_ok_and(|m| m.is_file())
}

/// `lseek(fd, off, SEEK_END)` with the errno Linux gives: `ESPIPE` for a pipe/FIFO/socket,
/// `EINVAL` when the result would be negative. On Windows a handle that is not a file on
/// disk (pipe, console, character device) is taken as `ESPIPE`.
fn os_seek(f: &mut File, pos: SeekFrom) -> Result<u64, Errno> {
    #[cfg(windows)]
    {
        if !is_disk_file(f) {
            return Err(Errno::SPipe);
        }
        if let SeekFrom::End(d) = pos {
            let len = f.metadata().map_err(|e| Errno::from_io(&e))?.len();
            let Some(t) = len.checked_add_signed(d) else {
                return Err(Errno::Inval);
            };
            return f.seek(SeekFrom::Start(t)).map_err(|e| Errno::from_io(&e));
        }
    }
    f.seek(pos).map_err(|e| Errno::from_io(&e))
}

/// Reads until `room` is full, the file ends or a read fails: the bytes read, and the error.
fn read_all_of(f: &mut File, room: &mut [u8]) -> (usize, std::io::Result<()>) {
    let mut n = 0;
    while n < room.len() {
        match f.read(&mut room[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return (n, Err(e)),
        }
    }
    (n, Ok(()))
}

impl<'a> HFile<'a> {
    /// `hopen(fn, "r")` for a local file. Directories fail with `EISDIR` as they do on Linux.
    pub fn open(path: &Path) -> Result<Self, Errno> {
        let mut h = Self::new(Src::File(open_file(path)?));
        h.look = Look::Ask { opened: true };
        h.path = Some(path.to_path_buf());
        Ok(h)
    }

    /// `hopen_fd(fn, "r")` as Linux does it: a directory opens, and its reads fail with
    /// `EISDIR`.
    pub fn open_fd(path: &Path) -> Result<Self, Errno> {
        match Self::open(path) {
            Err(Errno::IsDir) => Ok(Self::new(Src::Dir)),
            r => r,
        }
    }

    /// An already open file handle owned by this `hFILE` (a second `hdopen` of fd 0).
    pub fn from_file(f: File) -> Self {
        Self::new(Src::File(f))
    }

    /// `hpreload`: everything this `hFILE` still has, read into an immobile in-memory
    /// `hFILE`; a read error fails it with that error.
    fn preload(mut self) -> Result<HFile<'a>, Errno> {
        let mut data = Vec::new();
        let mut chunk = vec![0u8; CHUNK];
        loop {
            let n = self.read(&mut chunk)?;
            if n == 0 {
                break;
            }
            data.extend_from_slice(&chunk[..n]);
        }
        Ok(HFile::new(Src::Mem(data, 0)))
    }

    /// Is this a directory opened as a file (every read fails `EISDIR`)?
    pub fn is_dir(&self) -> bool {
        matches!(self.src, Src::Dir)
    }

    /// An in-memory `hFILE` over `data` (tests).
    pub fn from_bytes(data: Vec<u8>) -> HFile<'static> {
        HFile::new(Src::Mem(data, 0))
    }

    /// The same without a copy: `data` is the buffer, all of it fetched.
    pub(crate) fn over(data: Vec<u8>) -> HFile<'static> {
        let mut h = HFile::new(Src::Mem(Vec::new(), 0));
        h.end = data.len();
        h.buf = data;
        h
    }

    /// What [`HFile::over`] was given, as long as nothing was read behind its end.
    pub(crate) fn into_buffer(self) -> Vec<u8> {
        self.buf
    }

    /// Stays the same as long as the bytes seen through [`HFile::look_ahead`] are those the
    /// reads will get: a seek may have the file read again.
    pub(crate) fn reading(&self) -> u64 {
        self.reading
    }

    /// A stream that cannot seek (`hdopen` of a pipe).
    pub fn stream(r: &'a mut dyn Read) -> Self {
        Self::new(Src::Stream(r))
    }

    /// `hdopen(STDIN_FILENO, "r")`.
    pub fn stdin(s: StdinSource<'a>) -> Self {
        match s {
            StdinSource::Stream(r) => Self::new(Src::Stream(r)),
            StdinSource::File(f) => Self::new(Src::FileRef(f)),
            StdinSource::Closed => Self::new(Src::Closed),
        }
    }

    fn new(src: Src<'a>) -> Self {
        Self {
            src,
            buf: Vec::new(),
            pos: 0,
            end: 0,
            step: CHUNK,
            eof: false,
            err: None,
            seek_err: None,
            offset: 0,
            ahead: 0,
            ahead_end: None,
            look: Look::Ask { opened: false },
            path: None,
            owed: 0,
            reading: 0,
        }
    }

    /// A second handle on the file this `hFILE` reads, for reads at given places by other
    /// threads. `None` unless it is a file on disk that this `hFILE` opened itself and whose
    /// name still leads to it.
    pub(crate) fn second_handle(&self) -> Option<File> {
        let (Src::File(f), Some(path)) = (&self.src, &self.path) else {
            return None;
        };
        if !is_disk_file(f) {
            return None;
        }
        let g = File::open(path).ok()?;
        let len = |f: &File| f.metadata().ok().map(|m| m.len());
        // a file system without file numbers cannot tell
        let id = identity(f).filter(|i| i.1 != 0)?;
        (is_disk_file(&g) && Some(id) == identity(&g) && len(f) == len(&g)).then_some(g)
    }

    /// [`HFile::skip`] over `n` bytes that were read through the second handle: they are not
    /// read here again.
    pub(crate) fn pass_unread(&mut self, n: usize) {
        let here = n.min(self.fetched() - self.pos);
        self.pos += here;
        self.offset += n as u64;
        // more than was fetched: then the buffer holds nothing, not even bytes looked at
        if here < n {
            let seen = (n - here).min(self.ahead);
            self.ahead -= seen;
            self.pos += seen;
            self.owed += (n - here - seen) as u64;
        }
    }

    /// The end of the bytes the reads proper have fetched, in `buf`.
    fn fetched(&self) -> usize {
        self.end - self.ahead
    }

    /// Makes room for `n` bytes behind `end`. What is still to be read moves to the front of
    /// the buffer, if that is no longer than what lies before it: so no byte moves often. Of a
    /// stream the last [`BEHIND`] bytes before it stay too, for [`HFile::seek`].
    fn make_room(&mut self, n: usize) {
        let keep = if matches!(self.src, Src::Stream(_)) {
            BEHIND
        } else {
            0
        };
        let from = self.pos.saturating_sub(keep);
        if from > 0 && from >= self.end - from {
            self.buf.copy_within(from..self.end, 0);
            self.end -= from;
            self.pos -= from;
        }
        if self.buf.len() < self.end + n {
            self.buf.resize(self.end + n, 0);
        }
    }

    /// Moves the file position by `by` (a file on disk: it cannot fail in practice; an error
    /// would show at the next read).
    fn shift_position(&mut self, by: i64) {
        let _ = match &mut self.src {
            Src::File(f) => f.seek(SeekFrom::Current(by)),
            Src::FileRef(f) => f.seek(SeekFrom::Current(by)),
            _ => Ok(0),
        };
    }

    /// Before the file is read: moves its position over the bytes passed by.
    fn catch_up(&mut self) {
        if self.owed > 0 {
            self.shift_position(self.owed as i64);
            self.owed = 0;
        }
    }

    /// The bytes from the read position on, at least `want` of them when they can be had
    /// without waiting; fewer otherwise. For the worker threads of a BGZF or CRAM reader:
    /// nothing changes for the reads proper. They get the same bytes, the same end and the
    /// same errors at the same places, and a file position that others share stays theirs.
    pub(crate) fn look_ahead(&mut self, want: usize) -> &[u8] {
        let have = self.end - self.pos;
        if have < want && !self.eof && self.err.is_none() && self.ahead_end.is_none() {
            self.read_ahead(want - have);
        }
        &self.buf[self.pos..self.end]
    }

    fn read_ahead(&mut self, n: usize) {
        let mut n = n.max(CHUNK);
        if let Look::Ask { opened } = self.look {
            let on_disk = match &self.src {
                Src::File(f) => is_disk_file(f),
                Src::FileRef(f) => is_disk_file(f),
                Src::Mem(..) => true,
                _ => false,
            };
            let own = opened || matches!(self.src, Src::Mem(..));
            self.look = match (on_disk, own) {
                (false, _) => Look::Fetched,
                (true, true) => Look::Free,
                (true, false) => Look::PutBack,
            };
        }
        if self.look == Look::Fetched {
            return;
        }
        if self.look == Look::Free {
            // the further ahead, the longer the file will be read on
            n = n.max(self.ahead.min(MOST_AT_ONCE));
        }
        self.catch_up();
        self.make_room(n);
        let put_back = self.look == Look::PutBack;
        if put_back && self.ahead > 0 {
            self.shift_position(self.ahead as i64);
        }
        let room = &mut self.buf[self.end..self.end + n];
        let (got, r) = match &mut self.src {
            Src::File(f) => read_all_of(f, room),
            Src::FileRef(f) => read_all_of(f, room),
            Src::Mem(d, at) => {
                let k = (d.len() - *at).min(n);
                room[..k].copy_from_slice(&d[*at..*at + k]);
                *at += k;
                (k, Ok(()))
            }
            _ => (0, Ok(())),
        };
        self.end += got;
        self.ahead += got;
        if put_back {
            self.shift_position(-(self.ahead as i64));
        }
        self.ahead_end = match r {
            Err(e) => Some(End::Error(Errno::from_io(&e))),
            Ok(()) => (got < n).then_some(End::Eof),
        };
    }

    /// `read` of `n` bytes that nobody wants (they were seen through
    /// [`HFile::look_ahead`]).
    pub(crate) fn skip(&mut self, n: usize) {
        self.fill(n);
        let n = n.min(self.fetched() - self.pos);
        self.pos += n;
        self.offset += n as u64;
    }

    fn fill(&mut self, want: usize) {
        if self.pos == self.end && !matches!(self.src, Src::Stream(_)) {
            (self.pos, self.end) = (0, 0);
        }
        while self.fetched() - self.pos < want && !self.eof && self.err.is_none() {
            if self.ahead > 0 {
                // the bytes this read would fetch are here already (all of them, so that a
                // position others share moves in the same steps)
                if self.ahead < CHUNK && self.ahead_end.is_none() {
                    self.read_ahead(CHUNK - self.ahead);
                }
                let n = self.ahead.min(CHUNK);
                self.ahead -= n;
                if self.look == Look::PutBack {
                    self.shift_position(n as i64);
                }
                continue;
            }
            match self.ahead_end.take() {
                Some(End::Eof) => self.eof = true,
                Some(End::Error(e)) => self.err = Some(e),
                None => {}
            }
            if self.eof || self.err.is_some() {
                continue;
            }
            self.catch_up();
            let step = self.step;
            self.make_room(step);
            let room = &mut self.buf[self.end..self.end + step];
            let r = match &mut self.src {
                Src::File(f) => f.read(room),
                Src::FileRef(f) => f.read(room),
                Src::Stream(s) => s.read(room),
                Src::Mem(d, at) => {
                    let n = (d.len() - *at).min(step);
                    room[..n].copy_from_slice(&d[*at..*at + n]);
                    *at += n;
                    Ok(n)
                }
                Src::Dir => {
                    self.err = Some(Errno::IsDir);
                    continue;
                }
                Src::Closed => {
                    self.err = Some(Errno::BadF);
                    continue;
                }
            };
            match r {
                Ok(0) => self.eof = true,
                Ok(n) => {
                    self.end += n;
                    // a file nobody else reads from, and read on and on
                    let own = matches!(self.look, Look::Ask { opened: true } | Look::Free);
                    if n == step && own && matches!(self.src, Src::File(_)) {
                        self.step = (step * 2).min(MOST);
                    }
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                // the bytes before the bad place come with a shorter read
                Err(_) if step > CHUNK => self.step = CHUNK,
                Err(e) => self.err = Some(Errno::from_io(&e)),
            }
        }
    }

    /// `hpeek`: up to `n` bytes without consuming them. As in C, a read error while
    /// filling up to `n` fails the peek even when some bytes are already buffered.
    pub fn peek(&mut self, n: usize) -> Result<&[u8], Errno> {
        self.fill(n);
        let have = self.fetched() - self.pos;
        if have < n
            && let Some(e) = self.err
        {
            return Err(e);
        }
        let avail = have.min(n);
        Ok(&self.buf[self.pos..self.pos + avail])
    }

    /// The unit at the read position, left where it is ([`HFile::skip`] moves over it): it
    /// starts with `head` bytes that tell its length, at least `head`. `None` when `len` does
    /// not know them or not all of the unit can be had. The input is read as two
    /// [`HFile::read`]s of head and rest would read it.
    ///
    /// Returns the length of the unit and a slice that starts with it and has `room` bytes
    /// at least; those behind the unit mean nothing.
    #[inline]
    pub(crate) fn peek_unit(
        &mut self,
        head: usize,
        len: impl Fn(&[u8]) -> Option<usize>,
        room: usize,
    ) -> Option<(usize, &[u8])> {
        self.fill(head);
        if self.fetched() - self.pos < head {
            return None;
        }
        let n = len(&self.buf[self.pos..self.pos + head])?;
        self.fill(n);
        if self.fetched() - self.pos < n {
            return None;
        }
        if self.buf.len() < self.pos + room {
            self.buf.resize(self.end + room, 0);
        }
        Some((n, &self.buf[self.pos..]))
    }

    /// `hread`: fill `out` completely unless the input ends; `Err` on a read error.
    pub fn read(&mut self, out: &mut [u8]) -> Result<usize, Errno> {
        self.fill(out.len());
        let n = (self.fetched() - self.pos).min(out.len());
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        self.offset += n as u64;
        if n < out.len()
            && let Some(e) = self.err
        {
            return Err(e);
        }
        Ok(n)
    }

    /// `fp->offset`: the place in the file of the first byte of `buf` (of a stream, whose
    /// bytes are all read through the buffer).
    fn offset_of_buffer(&self) -> u64 {
        self.offset - self.pos as u64
    }

    /// Where in `buf` the place `pos` of a stream lies, its end included.
    fn in_buffer(&self, pos: SeekFrom) -> Option<usize> {
        let at = match pos {
            SeekFrom::Start(p) => p,
            SeekFrom::Current(d) => self.offset.checked_add_signed(d)?,
            SeekFrom::End(_) => return None,
        };
        let at = usize::try_from(at.checked_sub(self.offset_of_buffer())?).ok()?;
        (at <= self.fetched()).then_some(at)
    }

    /// `htell`.
    pub fn tell(&self) -> u64 {
        self.offset
    }

    /// `hseek(fp, off, SEEK_SET / SEEK_END)`: `Err(errno)` from the backend's `lseek`
    /// (`ESPIPE` for a stream, unless the place lies in the buffer). On success the read buffer
    /// is discarded. The caller decides whether a failure stays recorded for `hclose`
    /// ([`HFile::seek_err`]).
    pub fn seek(&mut self, pos: SeekFrom) -> Result<u64, Errno> {
        let r = match &mut self.src {
            Src::Stream(_) => Err(Errno::SPipe),
            Src::File(f) => os_seek(f, pos),
            Src::FileRef(f) => os_seek(f, pos),
            // hseek on a fixed buffer: SEEK_END needs -length <= offset <= 0, SEEK_SET a
            // position inside the buffer (or its end); beyond, mem_seek fails with EINVAL
            Src::Mem(d, at) => {
                let len = d.len() as u64;
                let t = match pos {
                    SeekFrom::Start(p) => Some(p),
                    SeekFrom::End(o) => (o <= 0).then(|| len.checked_add_signed(o)).flatten(),
                    SeekFrom::Current(o) => self.offset.checked_add_signed(o),
                };
                match t {
                    Some(t) if t <= len => {
                        *at = usize::try_from(t).unwrap_or(d.len());
                        Ok(t)
                    }
                    _ => Err(Errno::Inval),
                }
            }
            // not reached: the first read of a directory fails before any seek
            Src::Dir => Err(Errno::Inval),
            Src::Closed => Err(Errno::BadF),
        };
        // hseek does not ask the system for a place inside the bytes it holds: that is how a
        // region of a small file is read from a pipe
        if r == Err(Errno::SPipe) {
            // (a place ahead that could lie in htslib's buffer: read on to it)
            let to = match pos {
                SeekFrom::Start(p) => Some(p),
                SeekFrom::Current(d) => self.offset.checked_add_signed(d),
                SeekFrom::End(_) => None,
            };
            if let Some(n) = to.and_then(|t| t.checked_sub(self.offset))
                && n <= BEHIND as u64
            {
                self.fill(n as usize);
            }
            if let Some(p) = self.in_buffer(pos) {
                self.offset = self.offset_of_buffer() + p as u64;
                self.pos = p;
                return Ok(self.offset);
            }
        }
        let p = r?;
        (self.pos, self.end) = (0, 0);
        self.reading += 1;
        self.owed = 0;
        self.step = CHUNK;
        self.ahead = 0;
        self.ahead_end = None;
        self.eof = false;
        self.offset = p;
        Ok(p)
    }

    /// `hgetln(buffer, size, fp)` (hfile.c `hgetdelim` with `'\n'`): append at most
    /// `size - 1` bytes, up to and including the next `\n`. Returns the number appended
    /// (0 at end of input); a failed refill is `Err` even when bytes were already copied
    /// (C returns -1 and the caller drops them).
    pub fn hgetln_sized(&mut self, out: &mut Vec<u8>, size: usize) -> Result<usize, Errno> {
        if size < 1 {
            return Err(Errno::Inval);
        }
        let size = size - 1;
        let mut copied = 0usize;
        loop {
            let avail = &self.buf[self.pos..self.fetched()];
            let n = avail.len().min(size - copied);
            if let Some(i) = avail[..n].iter().position(|&c| c == b'\n') {
                out.extend_from_slice(&avail[..=i]);
                self.pos += i + 1;
                self.offset += (i + 1) as u64;
                return Ok(copied + i + 1);
            }
            out.extend_from_slice(&avail[..n]);
            self.pos += n;
            self.offset += n as u64;
            copied += n;
            if copied == size {
                return Ok(copied);
            }
            // refill_buffer: > 0 bytes read, 0 at end of file, < 0 on error
            let before = self.fetched() - self.pos;
            self.fill(1);
            let got = self.fetched() - self.pos;
            if got > before {
                continue;
            }
            if self.err.is_some() {
                return Err(self.err.unwrap_or(Errno::Io));
            }
            return Ok(copied);
        }
    }

    /// `hgetln`-style read for `kgetline2`: append bytes up to and including the next `\n`.
    /// Returns the number of bytes appended (0 at end of input).
    pub fn getln(&mut self, out: &mut Vec<u8>) -> Result<usize, Errno> {
        let mut total = 0;
        loop {
            self.fill(1);
            let avail = &self.buf[self.pos..self.fetched()];
            if avail.is_empty() {
                if total == 0
                    && let Some(e) = self.err
                {
                    return Err(e);
                }
                return Ok(total);
            }
            if let Some(i) = avail.iter().position(|&c| c == b'\n') {
                out.extend_from_slice(&avail[..=i]);
                self.pos += i + 1;
                self.offset += (i + 1) as u64;
                return Ok(total + i + 1);
            }
            let n = avail.len();
            out.extend_from_slice(avail);
            self.pos += n;
            self.offset += n as u64;
            total += n;
        }
    }
}

/// A `kstring_t` used as the line buffer of `khgetline`: the content (`s[..l]`) and the
/// capacity `m`, which persists across lines (`line.l = 0` resets only the length) and
/// decides the chunk size of every `hgets` call.
#[derive(Debug, Default, Clone)]
pub struct KLine {
    pub s: Vec<u8>,
    pub m: usize,
}

impl KLine {
    /// `ks_resize(s, size)`: grow to `size * 1.5` when `m < size`.
    fn ks_resize(&mut self, size: usize) {
        if self.m < size {
            self.m = if size > (usize::MAX >> 2) {
                size
            } else {
                size + (size >> 1)
            };
        }
    }
}

/// `khgetline(kstr, fp)` = `kgetline(kstr, hgets, fp)` (kstring.c): append the next line,
/// read in `hgets` chunks of `m - l` bytes; each chunk counts up to its first NUL only
/// (`s->l += strlen(...)`), so a NUL drops the rest of its chunk, the next chunk is written
/// over it, and a newline after a NUL in the same chunk does not end the line. The final
/// `"\n"` and a `"\r"` before it are removed. `false` = EOF (nothing appended).
pub fn khgetline(s: &mut KLine, fp: &mut HFile<'_>) -> bool {
    let l0 = s.s.len();
    while s.s.len() == l0 || s.s.last() != Some(&b'\n') {
        if s.m - s.s.len() < 200 {
            s.ks_resize(s.m + 200);
        }
        let size = s.m - s.s.len();
        // hgets takes an int size
        let size = size.min(i32::MAX as usize);
        let mut chunk = Vec::new();
        match fp.hgetln_sized(&mut chunk, size) {
            Ok(n) if n > 0 => {}
            _ => break,
        }
        let z = chunk.iter().position(|&c| c == 0).unwrap_or(chunk.len());
        s.s.extend_from_slice(&chunk[..z]);
    }
    if s.s.len() == l0 {
        return false;
    }
    if s.s.len() > l0 && s.s.last() == Some(&b'\n') {
        s.s.pop();
        if s.s.len() > l0 && s.s.last() == Some(&b'\r') {
            s.s.pop();
        }
    }
    true
}

/// The backend of a writable `hFILE`: a file this `hFILE` opened (`hopen_fd`), or a stream
/// lent by the caller that is not closed with it (`hdopen(STDOUT_FILENO, "Sw")`).
enum WSink<'a> {
    File(File),
    Shared(&'a mut dyn std::io::Write),
}

/// A writable `hFILE` (hfile.c: `hfile_init`, `hwrite` from hfile.h, `hwrite2`,
/// `flush_buffer`, `hflush`, `hclose`).
pub struct HFileW<'a> {
    sink: WSink<'a>,
    /// `[buffer, begin)`: bytes waiting to be written.
    buf: Vec<u8>,
    /// `limit - buffer`.
    capacity: usize,
    /// `has_errno`, sticky.
    pub has_errno: Option<Errno>,
    /// `offset`: the bytes the backend has taken.
    offset: u64,
}

impl std::fmt::Debug for HFileW<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HFileW")
            .field("capacity", &self.capacity)
            .field("pending", &self.buf.len())
            .finish_non_exhaustive()
    }
}

/// `hfile_init`'s buffer size for a writer from `blksize(fd)`: 0 (no `st_blksize`, as on
/// Windows) means 128 KiB (`maxcap`); a FIFO 128 KiB; otherwise `st_blksize`. Writers are
/// not clamped (the clamp is for `"r"` modes only).
pub fn write_capacity(f: Option<&File>) -> usize {
    const MAXCAP: usize = 128 * 1024;
    #[cfg(unix)]
    {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};
        match f.and_then(|f| f.metadata().ok()) {
            Some(m) if m.file_type().is_fifo() => MAXCAP,
            Some(m) if m.blksize() > 0 => usize::try_from(m.blksize()).unwrap_or(MAXCAP),
            _ => MAXCAP,
        }
    }
    #[cfg(not(unix))]
    {
        let _ = f;
        MAXCAP
    }
}

impl<'a> HFileW<'a> {
    /// `hopen(fn, "w")` for a local file: `open(fn, O_WRONLY|O_CREAT|O_TRUNC, 0666)`.
    pub fn create(path: &Path) -> Result<Self, Errno> {
        // Linux: open(2) of a directory for writing fails with EISDIR
        let f = create_file(path)?;
        let capacity = write_capacity(Some(&f));
        Ok(Self {
            sink: WSink::File(f),
            buf: Vec::with_capacity(capacity),
            capacity,
            has_errno: None,
            offset: 0,
        })
    }

    /// `open(fn, O_WRONLY|O_CREAT|O_TRUNC|O_EXCL, 0666)`: `EEXIST` when the name exists (as
    /// Linux reports it for a file, a directory or a dangling symbolic link alike).
    pub fn create_excl(path: &Path) -> Result<Self, Errno> {
        if std::fs::symlink_metadata(path).is_ok() {
            return Err(Errno::Exist);
        }
        let f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .map_err(|e| {
                if e.kind() == std::io::ErrorKind::AlreadyExists {
                    Errno::Exist
                } else {
                    linux_open_errno(path, &e, true)
                }
            })?;
        let capacity = write_capacity(Some(&f));
        Ok(Self {
            sink: WSink::File(f),
            buf: Vec::with_capacity(capacity),
            capacity,
            has_errno: None,
            offset: 0,
        })
    }

    /// `hdopen(fd, "Sw")`: a stream lent by the caller (standard output), with the buffer
    /// size `blksize(fd)` gives for it.
    pub fn shared(w: &'a mut dyn std::io::Write, capacity: usize) -> Self {
        let capacity = capacity.max(1);
        Self {
            sink: WSink::Shared(w),
            buf: Vec::with_capacity(capacity.min(1 << 20)),
            capacity,
            has_errno: None,
            offset: 0,
        }
    }

    /// `htell` of a writer: the bytes written plus those waiting in the buffer.
    pub fn tell(&self) -> u64 {
        self.offset + self.buf.len() as u64
    }

    #[cfg(test)]
    pub(crate) fn over_file(f: File) -> Self {
        Self {
            sink: WSink::File(f),
            buf: Vec::new(),
            capacity: 1,
            has_errno: None,
            offset: 0,
        }
    }

    /// A second handle on the file, with the same position, for a worker thread that writes
    /// to it while this `hFILE` does not. `None` for anything but a file on disk: a pipe
    /// can keep its writer waiting.
    pub(crate) fn second_handle(&self) -> Option<File> {
        match &self.sink {
            WSink::File(f) if is_disk_file(f) => f.try_clone().ok(),
            _ => None,
        }
    }

    /// Are there bytes in the buffer?
    pub(crate) fn is_waiting(&self) -> bool {
        !self.buf.is_empty()
    }

    /// `n` bytes were written through the second handle, and then that went wrong.
    pub(crate) fn written_by_other(&mut self, n: usize, e: Option<Errno>) -> Result<(), Errno> {
        self.offset += n as u64;
        self.has_errno = e.or(self.has_errno);
        e.map_or(Ok(()), Err)
    }

    fn backend_write(&mut self, data: &[u8]) -> Result<(), Errno> {
        let r = match &mut self.sink {
            WSink::File(f) => std::io::Write::write_all(f, data),
            // what write(2) on fd 1 would do: the bytes leave now (the lender's own buffer,
            // C stdio's model of stdout, is flushed after them)
            WSink::Shared(w) => w.write_all(data).and_then(|()| w.flush()),
        };
        match r {
            Ok(()) => {
                self.offset += data.len() as u64;
                Ok(())
            }
            Err(e) => {
                let e = Errno::from_io(&e);
                self.has_errno = Some(e);
                Err(e)
            }
        }
    }

    /// `hfile_set_blksize(fp, bufsiz)`: 0 means 32768; `Err` when the bytes waiting do
    /// not fit the new size.
    pub fn set_blksize(&mut self, bufsiz: usize) -> Result<(), ()> {
        let bufsiz = if bufsiz == 0 { 32768 } else { bufsiz };
        if bufsiz < self.buf.len() {
            return Err(());
        }
        self.capacity = bufsiz;
        Ok(())
    }

    /// `flush_buffer`.
    pub(crate) fn flush_buffer(&mut self) -> Result<(), Errno> {
        if !self.buf.is_empty() {
            let b = std::mem::take(&mut self.buf);
            let r = self.backend_write(&b);
            self.buf = b;
            r?;
            self.buf.clear();
        }
        Ok(())
    }

    /// `hwrite2(fp, src, totalbytes, ncopied)`.
    fn hwrite2(&mut self, src: &[u8], ncopied: usize) -> Result<usize, Errno> {
        let rest = &src[ncopied..];
        self.flush_buffer()?;
        // write large blocks out directly from the source buffer
        if rest.len() * 2 >= self.capacity {
            self.backend_write(rest)?;
            return Ok(src.len());
        }
        self.buf.extend_from_slice(rest);
        Ok(src.len())
    }

    /// `hwrite` (the inline function of hfile.h, mobile buffer).
    pub fn hwrite(&mut self, data: &[u8]) -> Result<usize, Errno> {
        let n = self.capacity - self.buf.len();
        if data.len() >= n && self.buf.is_empty() {
            return self.hwrite2(data, 0);
        }
        let n = n.min(data.len());
        self.buf.extend_from_slice(&data[..n]);
        if n == data.len() {
            Ok(n)
        } else {
            self.hwrite2(data, n)
        }
    }

    /// `hflush`: the buffer, then the backend's flush (`fdatasync`, whose errors on pipes
    /// are ignored).
    pub fn hflush(&mut self) -> Result<(), Errno> {
        self.flush_buffer()?;
        let r = match &mut self.sink {
            WSink::File(f) => std::io::Write::flush(f),
            WSink::Shared(w) => w.flush(),
        };
        r.map_err(|e| {
            let e = Errno::from_io(&e);
            self.has_errno = Some(e);
            e
        })
    }

    /// `hclose`: the error recorded first, else that of the final flush.
    pub fn close(mut self) -> Result<(), Errno> {
        let mut err = self.has_errno;
        if !self.buf.is_empty()
            && let Err(e) = self.hflush()
        {
            err = Some(e);
        }
        match err {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }
}

impl std::io::Write for HFileW<'_> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.hwrite(data).map_err(errno_to_io)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.hflush().map_err(errno_to_io)
    }
}

/// An `io::Error` that [`Errno::from_io`] maps back to the same errno.
fn errno_to_io(e: Errno) -> std::io::Error {
    use std::io::ErrorKind as K;
    let k = match e {
        Errno::NoEnt => K::NotFound,
        Errno::Acces => K::PermissionDenied,
        Errno::IsDir => K::IsADirectory,
        Errno::NotDir => K::NotADirectory,
        Errno::Inval => K::InvalidInput,
        Errno::NoMem => K::OutOfMemory,
        Errno::NoSpc => K::StorageFull,
        Errno::Pipe => K::BrokenPipe,
        Errno::SPipe => K::NotSeekable,
        _ => K::Other,
    };
    std::io::Error::new(k, e.strerror())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `hwrite` buffering, worked from hfile.h / hfile.c: what fits is buffered; a request
    /// that does not fit an empty buffer goes to `hwrite2`, which writes it directly when
    /// it is at least half the capacity.
    #[test]
    fn hwrite_buffers_like_hfile() {
        #[derive(Default)]
        struct Rec(Vec<usize>);
        impl std::io::Write for Rec {
            fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
                self.0.push(b.len());
                Ok(b.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let mut r = Rec::default();
        {
            let mut h = HFileW::shared(&mut r, 16);
            h.hwrite(&[1; 10]).expect("w");
            // 6 fit, then hwrite2 flushes 16 and buffers the remaining 4 (4 * 2 < 16)
            h.hwrite(&[2; 10]).expect("w");
            // the buffer holds 4: 12 fit exactly
            h.hwrite(&[3; 12]).expect("w");
            // full buffer, 8 bytes: hwrite2 flushes 16 and writes 8 directly (8 * 2 >= 16)
            h.hwrite(&[4; 8]).expect("w");
            h.close().expect("close");
        }
        assert_eq!(r.0, vec![16, 16, 8]);
    }

    /// A reader that hands out `good` bytes, then fails.
    struct Failing {
        good: Vec<u8>,
    }

    impl Read for Failing {
        fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
            if self.good.is_empty() {
                return Err(std::io::Error::other("boom"));
            }
            let n = self.good.len().min(out.len());
            out[..n].copy_from_slice(&self.good[..n]);
            self.good.drain(..n);
            Ok(n)
        }
    }

    #[test]
    fn peek_fails_on_a_read_error_even_with_bytes_buffered() {
        // hpeek: `if (ret < 0) return ret;` inside the refill loop
        let mut r = Failing {
            good: b"abc".to_vec(),
        };
        let mut h = HFile::stream(&mut r);
        assert_eq!(h.peek(18), Err(Errno::Io));
        // what is buffered already satisfies a smaller peek without a refill
        assert_eq!(h.peek(2), Ok(&b"ab"[..]));
    }

    /// The handle type decides, not the metadata: a disk file is seekable whatever its
    /// times say, a pipe and the NUL device are not.
    #[cfg(windows)]
    #[test]
    fn handle_type_tells_disk_files_from_pipes_and_devices() {
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("f");
        std::fs::write(&p, b"0123456789").expect("write");
        let f = File::open(&p).expect("open");
        assert!(is_disk_file(&f));
        let (r, w) = std::io::pipe().expect("pipe");
        drop(w);
        let pf = File::from(std::os::windows::io::OwnedHandle::from(r));
        assert!(!is_disk_file(&pf));
        let nul = File::open("NUL").expect("NUL");
        assert!(!is_disk_file(&nul));
        let mut nul = nul;
        assert_eq!(os_seek(&mut nul, SeekFrom::End(-28)), Err(Errno::SPipe));
    }

    fn lines(data: &[u8]) -> Vec<Vec<u8>> {
        let mut s: &[u8] = data;
        let mut h = HFile::stream(&mut s);
        let mut kl = KLine::default();
        let mut out = Vec::new();
        loop {
            kl.s.clear();
            if !khgetline(&mut kl, &mut h) {
                return out;
            }
            out.push(kl.s.clone());
        }
    }

    /// test_kstring.c `test_kgetline` cases, then the NUL rule worked from kgetline: the
    /// first line grows the kstring to 300 (`ks_resize(200)`), so the second line is read in
    /// a 299-byte `hgets` chunk; its NUL drops the rest of that chunk (294 'x' here), later
    /// chunks are appended, and a newline inside a dropped tail does not end the line.
    #[test]
    fn khgetline_follows_kgetline() {
        assert_eq!(
            lines(b"ABCD\n\nABCD\r\n\r\nABCD"),
            vec![
                b"ABCD".to_vec(),
                vec![],
                b"ABCD".to_vec(),
                vec![],
                b"ABCD".to_vec()
            ]
        );
        assert_eq!(
            lines(b"chrA:1-5\nchrB\x00junk:2-9\nchrB:1-3\n"),
            vec![b"chrA:1-5".to_vec(), b"chrBchrB:1-3".to_vec()]
        );
        let mut d = b"chrA:1-5\nchrB\x00".to_vec();
        d.extend(std::iter::repeat_n(b'x', 70000));
        d.extend_from_slice(b"\nchrB:1-3\n");
        let got = lines(&d);
        let mut want = b"chrB".to_vec();
        want.extend(std::iter::repeat_n(b'x', 70000 - 294));
        assert_eq!(got.len(), 3);
        assert_eq!(got[1], want);
        assert_eq!(got[2], b"chrB:1-3".to_vec());
        // a NUL at the start of the only chunk: nothing counted, then EOF
        assert_eq!(lines(b"\x00abc"), Vec::<Vec<u8>>::new());
    }

    fn read_all(mut h: HFile<'_>) -> Vec<u8> {
        let mut v = Vec::new();
        let mut b = [0u8; 7];
        loop {
            let n = h.read(&mut b).expect("read");
            if n == 0 {
                return v;
            }
            v.extend_from_slice(&b[..n]);
        }
    }

    /// A4: `hopen`'s scheme dispatch (hfile.c:1179, 1320): `data:` (percent and
    /// `;base64`), `file:`, `preload:`, `mem:`, `crypt4gh:`, unknown schemes, drive letters.
    #[test]
    fn hopen_dispatches_url_schemes_like_hfile() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut op = |n: &str| hopen(n, None, &mut log).map(read_all);
        assert_eq!(op("data:,a%09b%zz%4"), Ok(b"a\tb%zz%4".to_vec()));
        assert_eq!(
            op("DATA:text/plain;BASE64,QEhECVZOOjEuNgo="),
            Ok(b"@HD\tVN:1.6\n".to_vec())
        );
        // an incomplete last quartet gives the bytes its first characters make
        assert_eq!(op("data:;base64,QUJDRA"), Ok(b"ABCD".to_vec()));
        assert_eq!(op("data:x"), Err(Errno::Inval));
        assert_eq!(op("preload:data:,xyz"), Ok(b"xyz".to_vec()));
        assert_eq!(op("file:p.sam"), Err(Errno::ProtoNoSupport));
        assert_eq!(op("file://host/p.sam"), Err(Errno::ProtoNoSupport));
        assert_eq!(op("mem:x"), Err(Errno::Inval));
        assert_eq!(op("no-such+s.1:x.sam"), Err(Errno::ProtoNoSupport));
        assert_eq!(
            op("http://example.invalid/x.bam"),
            Err(Errno::ProtoNoSupport)
        );
        // one letter is a drive, twelve or more letters are not a scheme: local files
        assert_eq!(op("Q:/no/such/file"), Err(Errno::NoEnt));
        assert_eq!(op("abcdefghijkl:x"), Err(Errno::NoEnt));
        assert_eq!(op("crypt4gh:x.c4gh"), Err(Errno::ProtoNoSupport));
        // writing: data: is read-only, "-" without a stream to lend is EBADF
        assert_eq!(hopen_w("data:,x", None, &mut log).err(), Some(Errno::RoFs));
        assert_eq!(hopen_w("data:x", None, &mut log).err(), Some(Errno::Inval));
        assert_eq!(hopen_w("-", None, &mut log).err(), Some(Errno::BadF));
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::crypt4gh_needed] Accessing \"x.c4gh\" needs the crypt4gh plug-in.\n\
             It can be found at https://github.com/samtools/htslib-crypt4gh\n\
             If you have the plug-in, please ensure it can be found on your HTS_PATH.\n"
        );
        assert!(hisremote("mem:x") && hisremote("preload:mem:x"));
        assert!(!hisremote("data:,x") && !hisremote("http://h/x") && !hisremote("x"));
        // a file: URL with three slashes is the absolute path after them
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("f.txt");
        std::fs::write(&p, b"inside").expect("write");
        let mut e2 = Vec::new();
        let mut log = Log::new(&mut e2);
        let url = format!("file:///{}", p.to_string_lossy().replace('\\', "/"));
        // on Windows "/C:/..." is not a path (the _WIN32 rule is not taken, ledger D5)
        let r = hopen(&url, None, &mut log).map(read_all);
        if cfg!(windows) {
            assert!(r.is_err());
        } else {
            assert_eq!(r, Ok(b"inside".to_vec()));
        }
        // memory hFILEs seek inside their bytes, as hseek does on a fixed buffer
        let mut m = HFile::from_bytes(b"0123456789".to_vec());
        assert_eq!(m.seek(SeekFrom::End(-3)), Ok(7));
        assert_eq!(m.seek(SeekFrom::End(1)), Err(Errno::Inval));
        assert_eq!(m.seek(SeekFrom::Start(11)), Err(Errno::Inval));
        assert_eq!(m.seek(SeekFrom::Start(4)), Ok(4));
        assert_eq!(read_all(m), b"456789".to_vec());
    }

    /// B4: fd 0 closed by an earlier `gzclose`: `hdopen(0)` succeeds, reads fail EBADF.
    #[test]
    fn a_closed_stdin_reads_ebadf() {
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut h = hopen("-", Some(StdinSource::Closed), &mut log).expect("hdopen");
        assert_eq!(h.peek(1), Err(Errno::BadF));
        assert!(StdinSource::Closed.try_dup().is_none());
    }

    #[test]
    fn seek_errors_are_linux_lseeks() {
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("f");
        std::fs::write(&p, b"0123456789").expect("write");
        let mut h = HFile::open(&p).expect("open");
        assert_eq!(h.seek(SeekFrom::End(-28)), Err(Errno::Inval));
        assert_eq!(h.seek(SeekFrom::End(-4)), Ok(6));
        let mut b = [0u8; 4];
        assert_eq!(h.read(&mut b), Ok(4));
        assert_eq!(&b, b"6789");
        let mut s: &[u8] = b"xyz";
        let mut h = HFile::stream(&mut s);
        assert_eq!(h.seek(SeekFrom::End(-1)), Err(Errno::SPipe));
        // near its place a stream needs no lseek
        assert_eq!(h.seek(SeekFrom::Start(2)), Ok(2));
        assert_eq!(h.seek(SeekFrom::Start(0)), Ok(0));
        assert_eq!(h.read(&mut b), Ok(3));
        assert_eq!(&b[..3], b"xyz");
        assert_eq!(h.seek(SeekFrom::Current(-1)), Ok(2));
        assert_eq!(h.read(&mut b), Ok(1));
        assert_eq!(b[0], b'z');
        assert_eq!((h.seek(SeekFrom::Start(3)), h.tell()), (Ok(3), 3));
        assert_eq!(h.seek(SeekFrom::Start(4)), Err(Errno::SPipe));
        // a longer one: what has left the buffer is out of reach, the rest is not
        let v: Vec<u8> = (0..400_000u32).map(|i| (i % 251) as u8).collect();
        let mut s: &[u8] = &v;
        let mut h = HFile::stream(&mut s);
        let mut all = vec![0u8; 380_000];
        for part in all.chunks_mut(5_000) {
            assert_eq!(h.read(part), Ok(5_000));
        }
        // (the buffer read to its very end, too)
        let mut s: &[u8] = &v;
        let mut g = HFile::stream(&mut s);
        for k in 1..=4 {
            assert_eq!(g.read(&mut all[..CHUNK]), Ok(CHUNK));
            let back = (k * CHUNK - (k * CHUNK).min(BEHIND)) as u64;
            assert_eq!(g.seek(SeekFrom::Start(back)), Ok(back));
            assert_eq!(
                g.seek(SeekFrom::Start((k * CHUNK) as u64)),
                Ok((k * CHUNK) as u64)
            );
        }
        let at = 4 * CHUNK as u64;
        assert_eq!(
            g.seek(SeekFrom::Start(at + BEHIND as u64 + 1)),
            Err(Errno::SPipe)
        );
        assert_eq!(
            g.seek(SeekFrom::Current(BEHIND as i64)),
            Ok(at + BEHIND as u64)
        );
        assert_eq!(g.read(&mut all[..100]), Ok(100));
        assert_eq!(all[..100], v[4 * CHUNK + BEHIND..][..100]);
        assert_eq!(h.seek(SeekFrom::Start(10)), Err(Errno::SPipe));
        // as far back as htslib's buffer for a pipe reaches
        let back = 380_000 - BEHIND;
        assert_eq!(h.seek(SeekFrom::Start(back as u64)), Ok(back as u64));
        let mut again = vec![0u8; BEHIND];
        assert_eq!(h.read(&mut again), Ok(BEHIND));
        assert_eq!(again, v[back..380_000]);
        for _ in 0..2 {
            assert_eq!(h.seek(SeekFrom::Current(-1000)), Ok(379_000));
            assert_eq!(h.read(&mut all[..1000]), Ok(1000));
            assert_eq!(all[..1000], v[379_000..380_000]);
        }
        let mut rest = vec![0u8; 200_000];
        assert_eq!(h.read(&mut rest), Ok(20_000));
        assert_eq!(rest[..20_000], v[380_000..]);
    }

    /// Reads, peeks, units, look-aheads and seeks in any order give the bytes of the file,
    /// whatever is asked of the file at a time; a handle lent by the caller moves in steps of
    /// [`CHUNK`] and is never further than what the reads proper have asked for.
    #[test]
    fn any_order_of_calls_gives_the_bytes_of_the_file() {
        let mut state = 0x2027_4104u64;
        let mut to = |n: usize| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            ((state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 20) % n.max(1) as u64) as usize
        };
        let data: Vec<u8> = (0..3_000_000u64).map(|k| ((k * k) >> 9) as u8).collect();
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("data");
        std::fs::write(&p, &data).expect("write");
        for round in 0..60 {
            let mut lent = File::open(&p).expect("open");
            let mut stream: &[u8] = &data;
            let mut h = match round % 3 {
                0 => HFile::open(&p).expect("open"),
                1 => HFile::stdin(StdinSource::File(&mut lent)),
                _ => HFile::stream(&mut stream),
            };
            let mut at = 0usize;
            let most = [100, 20_000, 700_000][to(3)];
            for _ in 0..2000 {
                let n = to(most);
                let rest = &data[at..];
                match to(12) {
                    0 => {
                        assert!(h.peek(n).expect("peek").eq(&rest[..n.min(rest.len())]));
                    }
                    1 if to(20) == 0 && round % 3 != 2 => {
                        at = to(data.len() + 1);
                        assert_eq!(h.seek(SeekFrom::Start(at as u64)), Ok(at as u64));
                    }
                    2 => {
                        let seen = h.look_ahead(n);
                        assert!(rest.starts_with(seen));
                        // a stream is not read ahead of the reads
                        assert!(round % 3 == 2 || seen.len() >= n.min(rest.len()));
                    }
                    3..6 => {
                        let len = |x: &[u8]| {
                            assert_eq!(x, &rest[..10]);
                            (n >= 10).then_some(n)
                        };
                        let unit = h.peek_unit(10, len, 70_000);
                        assert_eq!(unit.is_some(), n >= 10 && n <= rest.len());
                        if let Some((l, u)) = unit {
                            assert!(l == n && u[..n] == rest[..n] && u.len() >= 70_000);
                            h.skip(n);
                            at += n;
                        }
                    }
                    _ => {
                        let mut out = vec![0u8; n];
                        let got = h.read(&mut out).expect("read");
                        assert_eq!(got, n.min(rest.len()));
                        assert!(out[..got].eq(&rest[..got]));
                        at += got;
                    }
                }
                assert_eq!(h.tell(), at as u64);
                if at == data.len() {
                    break;
                }
            }
            assert!(round % 3 == 0 || h.step == CHUNK);
            let fetched = at + h.fetched() - h.pos;
            drop(h);
            if round % 3 == 1 {
                assert_eq!(lent.stream_position().expect("position"), fetched as u64);
            }
        }
    }
}
