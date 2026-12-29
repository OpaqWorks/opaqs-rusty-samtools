//! `hts_log` and `errno` as htslib uses them.
//!
//! htslib writes its diagnostics to `stderr` as `[E::function] message`, filtered by the global
//! `hts_verbose`. Here the sink and the level travel together in a [`Log`] so that commands can
//! run in-process with an injected stderr.
use std::io::Write;

/// `HTS_LOG_ERROR`.
pub const LOG_ERROR: i32 = 1;
/// `HTS_LOG_WARNING` (the default `hts_verbose`).
pub const LOG_WARNING: i32 = 3;
/// `HTS_LOG_INFO`.
pub const LOG_INFO: i32 = 4;
/// `HTS_LOG_DEBUG`.
pub const LOG_DEBUG: i32 = 5;

/// Where htslib-level messages go, and `hts_verbose`.
pub struct Log<'w> {
    pub verbose: i32,
    w: &'w mut dyn Write,
}

impl std::fmt::Debug for Log<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Log")
            .field("verbose", &self.verbose)
            .finish()
    }
}

impl<'w> Log<'w> {
    pub fn new(w: &'w mut dyn Write) -> Self {
        Self {
            verbose: LOG_WARNING,
            w,
        }
    }

    /// The raw stderr stream (for samtools' own messages).
    pub fn err(&mut self) -> &mut dyn Write {
        &mut *self.w
    }

    /// `hts_log(severity, context, ...)`.
    pub fn log(&mut self, severity: i32, context: &str, msg: &[u8]) {
        if severity <= self.verbose {
            let tag = match severity {
                LOG_ERROR => 'E',
                LOG_WARNING => 'W',
                LOG_INFO => 'I',
                LOG_DEBUG => 'D',
                6 => 'T',
                _ => '*',
            };
            let _ = write!(self.w, "[{tag}::{context}] ");
            let _ = self.w.write_all(msg);
            let _ = self.w.write_all(b"\n");
        }
    }
    pub fn error(&mut self, context: &str, msg: impl AsRef<[u8]>) {
        self.log(LOG_ERROR, context, msg.as_ref());
    }
    pub fn warning(&mut self, context: &str, msg: impl AsRef<[u8]>) {
        self.log(LOG_WARNING, context, msg.as_ref());
    }
    pub fn info(&mut self, context: &str, msg: impl AsRef<[u8]>) {
        self.log(LOG_INFO, context, msg.as_ref());
    }
}

/// The `errno` values htslib and samtools report, with glibc's `strerror` text.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Errno {
    Perm,
    NoEnt,
    Io,
    NoExec,
    BadF,
    NoMem,
    Acces,
    NotDir,
    IsDir,
    Inval,
    NoSpc,
    SPipe,
    Pipe,
    /// `EDOM` (a libm domain error).
    Dom,
    Range,
    Loop,
    Overflow,
    /// `EPROTONOSUPPORT` (the crypt4gh plug-in is missing, an unknown URL scheme).
    ProtoNoSupport,
    /// `EROFS` (a `data:` URL opened for writing).
    RoFs,
    /// `EEXIST` (an exclusive create, `"x"` in the mode, of a name that exists).
    Exist,
    /// `ENOTTY` (what `isatty` leaves on a file or pipe on Linux).
    NoTty,
    /// `EMFILE` (the process holds as many files open as it may).
    MFile,
    /// Not an errno: input this port recognises but does not read yet (CRAM).
    NotPorted,
    Other(i32),
}

impl Errno {
    /// glibc `strerror`.
    pub fn strerror(self) -> String {
        match self {
            Errno::Perm => "Operation not permitted".into(),
            Errno::NoEnt => "No such file or directory".into(),
            Errno::Io => "Input/output error".into(),
            Errno::NoExec => "Exec format error".into(),
            Errno::BadF => "Bad file descriptor".into(),
            Errno::NoMem => "Cannot allocate memory".into(),
            Errno::Acces => "Permission denied".into(),
            Errno::NotDir => "Not a directory".into(),
            Errno::IsDir => "Is a directory".into(),
            Errno::Inval => "Invalid argument".into(),
            Errno::NoSpc => "No space left on device".into(),
            Errno::SPipe => "Illegal seek".into(),
            Errno::Pipe => "Broken pipe".into(),
            Errno::Dom => "Numerical argument out of domain".into(),
            Errno::Range => "Numerical result out of range".into(),
            Errno::Loop => "Too many levels of symbolic links".into(),
            Errno::Overflow => "Value too large for defined data type".into(),
            Errno::ProtoNoSupport => "Protocol not supported".into(),
            Errno::RoFs => "Read-only file system".into(),
            Errno::Exist => "File exists".into(),
            Errno::NoTty => "Inappropriate ioctl for device".into(),
            Errno::MFile => "Too many open files".into(),
            Errno::NotPorted => "CRAM is not yet ported in OpaqsRustySamtools".into(),
            // errno 0: glibc's strerror(0)
            Errno::Other(0) => "Success".into(),
            Errno::Other(n) => format!("Unknown error {n}"),
        }
    }

    /// The Linux (x86-64, glibc) number of this `errno`, as a `%d` of `errno` prints it
    /// (the values are from knowledge of `asm-generic/errno-base.h` / `errno.h`, not from a
    /// source in the tree). [`Errno::NotPorted`] is no errno: 0.
    pub fn num(self) -> i32 {
        match self {
            Errno::Perm => 1,
            Errno::NoEnt => 2,
            Errno::Io => 5,
            Errno::NoExec => 8,
            Errno::BadF => 9,
            Errno::NoMem => 12,
            Errno::Acces => 13,
            Errno::Exist => 17,
            Errno::NoTty => 25,
            Errno::MFile => 24,
            Errno::NotDir => 20,
            Errno::IsDir => 21,
            Errno::Inval => 22,
            Errno::NoSpc => 28,
            Errno::SPipe => 29,
            Errno::RoFs => 30,
            Errno::Pipe => 32,
            Errno::Dom => 33,
            Errno::Range => 34,
            Errno::Loop => 40,
            Errno::Overflow => 75,
            Errno::ProtoNoSupport => 93,
            Errno::NotPorted => 0,
            Errno::Other(n) => n,
        }
    }

    /// The errno an I/O error of this platform corresponds to on Linux.
    pub fn from_io(e: &std::io::Error) -> Self {
        use std::io::ErrorKind as K;
        // ERROR_INVALID_NAME: a name Windows cannot hold (e.g. "http://h/x", whose first
        // component has a ':') is an ordinary path on Linux, where a missing one is ENOENT
        #[cfg(windows)]
        if e.raw_os_error() == Some(123) {
            return Errno::NoEnt;
        }
        // EMFILE has no `ErrorKind` of its own (its number, 24, is the same on Linux and
        // the BSDs; from knowledge of their errno.h)
        #[cfg(unix)]
        if e.raw_os_error() == Some(24) {
            return Errno::MFile;
        }
        match e.kind() {
            K::NotFound => Errno::NoEnt,
            K::PermissionDenied => Errno::Acces,
            K::IsADirectory => Errno::IsDir,
            K::NotADirectory => Errno::NotDir,
            K::InvalidInput => Errno::Inval,
            K::OutOfMemory => Errno::NoMem,
            K::StorageFull => Errno::NoSpc,
            K::BrokenPipe => Errno::Pipe,
            K::NotSeekable => Errno::SPipe,
            K::ReadOnlyFilesystem => Errno::RoFs,
            K::AlreadyExists => Errno::Exist,
            _ => Errno::Io,
        }
    }
}
