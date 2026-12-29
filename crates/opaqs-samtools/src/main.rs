//! `OpaqsRustySamtools.exe`: samtools 1.25 in pure Rust.
use opaqs_samtools::StdinSource;
use opaqs_samtools::stdio::{Buffering, CStdout};
use std::io::{IsTerminal, Write};

/// fd 0 as its own `File` (a duplicated OS handle), so that `"-"` can seek when standard
/// input is redirected from a file, as `hdopen(STDIN_FILENO)` can in C. Nothing reads
/// `std::io::stdin()` itself, so no bytes sit in its buffer.
fn stdin_file() -> Option<std::fs::File> {
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        let h = std::io::stdin().as_handle().try_clone_to_owned().ok()?;
        Some(std::fs::File::from(h))
    }
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        let fd = std::io::stdin().as_fd().try_clone_to_owned().ok()?;
        Some(std::fs::File::from(fd))
    }
    #[cfg(not(any(windows, unix)))]
    {
        None
    }
}

/// fd 1 as its own `File`: written without std's line buffering in between, so that the
/// only buffer is the C stdio model of [`CStdout`].
fn stdout_file() -> Option<std::fs::File> {
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        let h = std::io::stdout().as_handle().try_clone_to_owned().ok()?;
        Some(std::fs::File::from(h))
    }
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        let fd = std::io::stdout().as_fd().try_clone_to_owned().ok()?;
        Some(std::fs::File::from(fd))
    }
    #[cfg(not(any(windows, unix)))]
    {
        None
    }
}

/// glibc's stdio block size for fd 1: `st_blksize` when it is below `BUFSIZ` (8192), else
/// 8192. On Windows 4096, what a pipe and ext4 give on Linux.
fn block_size(f: Option<&std::fs::File>) -> usize {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        match f.and_then(|f| f.metadata().ok()).map(|m| m.blksize()) {
            Some(b) if b > 0 && b < 8192 => usize::try_from(b).unwrap_or(8192),
            _ => 8192,
        }
    }
    #[cfg(not(unix))]
    {
        let _ = f;
        4096
    }
}

/// A broken pipe ends the process at once with status 141 and no message: on Linux the C
/// program is killed by SIGPIPE at that `write`, instead of decoding on into nowhere.
struct DieOnBrokenPipe<W: Write>(W);

fn is_broken_pipe(e: &std::io::Error) -> bool {
    // ERROR_BROKEN_PIPE (109) and ERROR_NO_DATA (232) on Windows
    e.kind() == std::io::ErrorKind::BrokenPipe
        || (cfg!(windows) && matches!(e.raw_os_error(), Some(109 | 232)))
}

impl<W: Write> Write for DieOnBrokenPipe<W> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        match self.0.write(b) {
            Err(e) if is_broken_pipe(&e) => std::process::exit(141),
            r => r,
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self.0.flush() {
            Err(e) if is_broken_pipe(&e) => std::process::exit(141),
            r => r,
        }
    }
}

/// The stack the program runs on: address space, taken from the system page by page as it is
/// used. A filter expression calls the parser once for every `<` or `==` in a row, a pattern
/// once for every group inside a group; the 1 MiB that Windows gives a program is less than the
/// C program has there.
const STACK: usize = 64 << 20;

/// Is there room for these arguments on the process's own thread? It has the usual 8 MiB on
/// Linux, plenty for an expression as short as this; and glibc gives it memory in large
/// pieces, but any other thread 4 KiB at a time (143,723 `mprotect` calls in a sort of 1.7
/// million reads). For `sort`, which holds its reads in memory: 9 % less time with `-@ 4`.
/// The others gain nothing from it, and SAM text took longer.
fn room_here(longest: usize, limits: &str) -> bool {
    let line = limits
        .lines()
        .find_map(|l| l.strip_prefix("Max stack size"));
    let soft = line.and_then(|l| l.split_whitespace().next());
    let enough = |s: &str| s == "unlimited" || s.parse().is_ok_and(|n: u64| n >= 8 << 20);
    longest <= 500 && soft.is_some_and(enough)
}

fn main() {
    if cfg!(target_os = "linux")
        && std::env::args_os().nth(1).is_some_and(|c| c == "sort")
        && let Ok(limits) = std::fs::read_to_string("/proc/self/limits")
        && room_here(
            std::env::args_os().map(|a| a.len()).max().unwrap_or(0),
            &limits,
        )
    {
        return samtools();
    }
    let t = std::thread::Builder::new()
        .name("main".into())
        .stack_size(STACK)
        .spawn(samtools);
    match t {
        Ok(t) => {
            // `samtools` ends the process; what comes back here is a panic
            let _ = t.join();
            std::process::exit(101);
        }
        Err(_) => samtools(),
    }
}

/// `main` of the C program.
fn samtools() {
    let argv = match opaqs_samtools::cmd::to_strings(std::env::args_os()) {
        Ok(v) => v,
        Err(i) => {
            // ledger D18: refused, never rewritten into another name
            eprintln!(
                "samtools: argument {i} is not valid UTF-8, which is not supported in OpaqsRustySamtools"
            );
            std::process::exit(1);
        }
    };
    let stdin_is_tty = std::io::stdin().is_terminal();
    let mut file = stdin_file();
    // the handle could not be duplicated: read std's stdin as a plain stream instead (only
    // one of the two is ever read)
    let mut lock = std::io::stdin().lock();
    let stdin = match file.as_mut() {
        Some(f) => StdinSource::File(f),
        None => StdinSource::Stream(&mut lock),
    };
    // stdout is binary (no CR/LF translation on any platform), as bamtk.c sets it, and
    // buffered as C stdio buffers it: by lines on a terminal, by blocks otherwise
    let stdout_is_tty = std::io::stdout().is_terminal();
    opaqs_samtools::cmd::bam_tview::set_stdout_is_terminal(stdout_is_tty);
    let (sink, mode): (Box<dyn Write>, Buffering) = if stdout_is_tty {
        (Box::new(std::io::stdout()), Buffering::Line)
    } else {
        let f = stdout_file();
        let b = block_size(f.as_ref());
        match f {
            Some(f) => (Box::new(f), Buffering::Full(b)),
            None => (Box::new(std::io::stdout()), Buffering::Full(b)),
        }
    };
    let mut stdout = CStdout::new(DieOnBrokenPipe(sink), mode);
    // stderr is unbuffered, as in C; a broken pipe there is SIGPIPE too
    let mut stderr = DieOnBrokenPipe(std::io::stderr().lock());
    let code = {
        let mut io = opaqs_samtools::Io {
            stdin,
            stdin_is_tty,
            stdout: &mut stdout,
            stderr: &mut stderr,
            posixly_correct: std::env::var_os("POSIXLY_CORRECT").is_some(),
        };
        opaqs_samtools::bamtk::run(&argv, &mut io)
    };
    // exit() flushes stdout (its result is not looked at)
    let _ = stdout.flush();
    let _ = stderr.flush();
    std::process::exit(code);
}

#[cfg(test)]
mod tests {
    use super::room_here;

    #[test]
    fn the_main_thread_is_used_when_it_has_the_room() {
        let limits = |soft: &str| {
            format!(
                "Limit                     Soft Limit           Hard Limit           Units     \n\
                 Max cpu time              unlimited            unlimited            seconds   \n\
                 Max stack size            {soft:<20} unlimited            bytes     \n"
            )
        };
        assert!(room_here(40, &limits("8388608")));
        assert!(room_here(500, &limits("unlimited")));
        assert!(!room_here(501, &limits("unlimited")));
        assert!(!room_here(40, &limits("8388607")));
        assert!(!room_here(40, "Max cpu time unlimited\n"));
        assert!(!room_here(40, ""));
    }
}
