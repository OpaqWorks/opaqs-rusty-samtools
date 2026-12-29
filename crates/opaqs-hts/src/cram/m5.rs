//! The M5 search of `cram_populate_ref` (cram_io.c:2629-2911) and the search-path helpers it
//! uses from `open_trace_file.c` (`tokenise_search_path`, `expand_path`, `find_path`,
//! `open_path_mfile`, `find_file_dir`, `find_file_url`), as the Windows build of htslib 1.25
//! runs them: `;` separates `REF_PATH` elements, `PATH_MAX` is 260, `long` is 32 bits, and
//! `HAVE_MMAP` is not defined (so `find_path` is tried before `open_path_mfile`).
//!
//! Only local files are read. A `REF_PATH` element that names a remote location (`http:`,
//! `https:`, `ftp:`, `ftps:`, `s3:`, `gs:` and their `+http` forms, `mem:`, also behind
//! `URL=`) is never fetched: it is logged and treated as not found (ledger item of phase
//! 7c-5; htslib opens it through libcurl).

use crate::log::{Errno, Log};

/// `PATH_MAX` of the mingw-w64 build.
pub const PATH_MAX: usize = 260;

/// `getenv(name)`: `None` when unset.
pub fn getenv(name: &str) -> Option<Vec<u8>> {
    std::env::var_os(name).map(|v| v.to_string_lossy().into_owned().into_bytes())
}

/// A file name as the file system takes it.
pub fn as_path(f: &[u8]) -> Option<&str> {
    std::str::from_utf8(f).ok()
}

/// Whether an `M5` tag is an MD5 (32 hex digits). Anything else is a name whoever wrote the
/// file chose, and is never made part of a path.
pub fn is_md5(m: &[u8]) -> bool {
    m.len() == 32 && m.iter().all(u8::is_ascii_hexdigit)
}

fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `strtol(s, &endp, 10)` with a 32-bit `long` (Windows): (value, bytes consumed; 0 when no
/// number was read, as `endp == s`).
fn strtol32(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && isspace(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let st = i;
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + i64::from(s[i] - b'0')).min(1 << 32);
        i += 1;
    }
    if i == st {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)), i)
}

/// `tokenise_search_path(searchpath)` and the walk `for (ele = newsearch; *ele; ...)` over
/// it: the elements up to the first empty one. `::` stands for `:`; blank elements are
/// skipped; `./` is added at the end, and a trailing `;` hides it (the walk stops at the
/// empty element the separator leaves).
pub fn tokenise_search_path(sp: &[u8]) -> Vec<Vec<u8>> {
    let mut out: Vec<u8> = Vec::with_capacity(sp.len() + 5);
    let len = sp.len();
    let mut i = 0;
    while i < len {
        if i + 1 < len && sp[i] == b':' && sp[i + 1] == b':' {
            out.push(b':');
            i += 2;
            continue;
        }
        if sp[i] == b';' {
            if out.last().is_some_and(|&c| c != 0) {
                out.push(0);
            }
        } else {
            out.push(sp[i]);
        }
        i += 1;
    }
    if !out.is_empty() {
        out.push(0);
    }
    out.extend_from_slice(b"./\0\0");
    let mut eles = Vec::new();
    for e in out.split(|&c| c == 0) {
        if e.is_empty() {
            break;
        }
        eles.push(e.to_vec());
    }
    eles
}

/// `expand_path(file, dirname, max_s_digits)`: `%s` and `%Ns` in `dirname` take (the next
/// `N` bytes of) `file`; what is left of `file` is appended after a `/`. `./` (or `.`) and
/// an absolute `file` give `file` itself.
pub fn expand_path(file: &[u8], dirname: &[u8], max_s_digits: i64) -> Vec<u8> {
    let mut len = dirname.len();
    while len > 1 && dirname[len - 1] == b'/' {
        len -= 1;
    }
    let end = len;
    if file.first() == Some(&b'/') || (len == 1 && dirname.first() == Some(&b'.')) {
        return file.to_vec();
    }
    let mut path = Vec::with_capacity(len + file.len() + 2);
    let (mut d, mut f) = (0usize, 0usize);
    while let Some(off) = dirname[d..].iter().position(|&c| c == b'%') {
        let cp = d + off;
        let (l, used) = strtol32(&dirname[cp + 1..]);
        let endp = cp + 1 + used;
        let at = dirname.get(endp).copied().unwrap_or(0);
        if at != b's' || l < 0 || used as i64 > max_s_digits {
            // not %[0-9]s: copied as it is
            let e = (endp + 1).min(end).max(d);
            path.extend_from_slice(&dirname[d..e]);
            d = e;
            if e == cp {
                // a '%' past the end of the trimmed name cannot occur (only '/' is trimmed)
                break;
            }
            continue;
        }
        path.extend_from_slice(&dirname[d..cp]);
        let lenf = file.len() - f;
        let to_copy = if l > 0 { lenf.min(l as usize) } else { lenf };
        path.extend_from_slice(&file[f..f + to_copy]);
        f += to_copy;
        d = endp + 1;
    }
    if d < end {
        path.extend_from_slice(&dirname[d..end]);
    }
    if f < file.len() {
        if path.last().is_some_and(|&c| c != b'/') {
            path.push(b'/');
        }
        path.extend_from_slice(&file[f..]);
    }
    path
}

/// Why `expand_cache_path` gave no path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CacheErr {
    /// C's -1: the path does not fit `PATH_MAX`.
    TooLong,
    /// A `%` at the end of `REF_CACHE`: C copies its terminating NUL and reads on past the
    /// end of the string (undefined behaviour); refused (ledger D4).
    Refused,
}

/// `expand_cache_path(path, dir, fn)` (cram_io.c:2629): `%s` is the whole of what is left
/// of `fn`, `%Ns` its next `N` bytes, any other `%` is copied with the byte after it; what
/// is left of `fn` is appended after a `/`.
pub fn expand_cache_path(dir: &[u8], fname: &[u8], log: &mut Log<'_>) -> Result<Vec<u8>, CacheErr> {
    let mut path: Vec<u8> = Vec::new();
    let mut sz = PATH_MAX;
    let (mut d, mut f) = (0usize, 0usize);
    while let Some(off) = dir[d..].iter().position(|&c| c == b'%') {
        let cp = d + off;
        if off >= sz {
            return Err(CacheErr::TooLong);
        }
        path.extend_from_slice(&dir[d..cp]);
        sz -= off;
        match dir.get(cp + 1).copied() {
            Some(b's') => {
                let len = fname.len() - f;
                if len >= sz {
                    return Err(CacheErr::TooLong);
                }
                path.extend_from_slice(&fname[f..]);
                sz -= len;
                f = fname.len();
                d = cp + 2;
            }
            Some(c) if c.is_ascii_digit() => {
                let (l, used) = strtol32(&dir[cp + 1..]);
                let l = (l.max(0) as usize).min(fname.len() - f);
                let endp = cp + 1 + used;
                if dir.get(endp) == Some(&b's') {
                    if l >= sz {
                        return Err(CacheErr::TooLong);
                    }
                    path.extend_from_slice(&fname[f..f + l]);
                    f += l;
                    sz -= l;
                    d = endp + 1;
                } else {
                    if sz < 3 {
                        return Err(CacheErr::TooLong);
                    }
                    path.push(b'%');
                    path.push(c);
                    sz -= 2;
                    d = cp + 2;
                }
            }
            Some(c) => {
                if sz < 3 {
                    return Err(CacheErr::TooLong);
                }
                path.push(b'%');
                path.push(c);
                sz -= 2;
                d = cp + 2;
            }
            None => {
                log.error(
                    "expand_cache_path",
                    "REF_CACHE ends with '%' (htslib 1.25 reads past the end of the string \
                     here); refused",
                );
                return Err(CacheErr::Refused);
            }
        }
    }
    let rest = &dir[d..];
    if rest.len() >= sz {
        return Err(CacheErr::TooLong);
    }
    path.extend_from_slice(rest);
    sz -= rest.len();
    let slash = f < fname.len() && path.last().is_some_and(|&c| c != b'/');
    if fname.len() - f + usize::from(slash) >= sz {
        return Err(CacheErr::TooLong);
    }
    if slash {
        path.push(b'/');
    }
    path.extend_from_slice(&fname[f..]);
    Ok(path)
}

/// `stat(path)`: the metadata, or the `errno` the failure leaves.
pub fn stat(path: &[u8]) -> Result<std::fs::Metadata, Errno> {
    let Some(p) = as_path(path) else {
        return Err(Errno::NoEnt);
    };
    if p.is_empty() {
        return Err(Errno::NoEnt);
    }
    std::fs::metadata(p).map_err(|e| Errno::from_io(&e))
}

/// `is_file(fn)`: a regular file (a failed `stat` sets `errno`).
fn is_file(path: &[u8], errno: &mut Option<Errno>) -> bool {
    match stat(path) {
        Ok(m) => m.is_file(),
        Err(e) => {
            *errno = Some(e);
            false
        }
    }
}

/// Whether the reference build's `hisremote` says remote: the schemes of its libcurl,
/// S3 and GCS handlers, and `mem:` (also behind `preload:`).
pub fn is_remote(s: &[u8]) -> bool {
    let Some(colon) = s.iter().take(12).position(|&c| c == b':') else {
        return false;
    };
    let sch = &s[..colon];
    if sch.len() <= 1
        || !sch
            .iter()
            .all(|&c| c.is_ascii_alphanumeric() || matches!(c, b'+' | b'-' | b'.'))
    {
        return false;
    }
    let sch = sch.to_ascii_lowercase();
    if sch == b"preload" {
        return is_remote(&s[colon + 1..]);
    }
    matches!(
        sch.as_slice(),
        b"http"
            | b"https"
            | b"ftp"
            | b"ftps"
            | b"s3"
            | b"s3+http"
            | b"s3+https"
            | b"gs"
            | b"gs+http"
            | b"gs+https"
            | b"mem"
    )
}

/// The line logged where htslib would fetch a reference from a remote location.
fn not_fetched(log: &mut Log<'_>, func: &str, what: &[u8]) {
    let mut m = b"Reference location \"".to_vec();
    m.extend_from_slice(what);
    m.extend_from_slice(
        b"\" is remote; OpaqsRustySamtools does not fetch remote references (treated as \
          not found)",
    );
    log.warning(func, m);
}

/// `find_path(file, path)`: the first expansion of `file` over the local elements of the
/// search path (`RAWDATA` when `path` is unset) that is a regular file. `URL=`, `http:`,
/// `https:` and `ftp:` elements are skipped, as C skips them.
pub fn find_path(file: &[u8], path: Option<&[u8]>, errno: &mut Option<Errno>) -> Option<Vec<u8>> {
    let raw;
    let path = match path {
        Some(p) => p,
        None => {
            raw = getenv("RAWDATA").unwrap_or_default();
            raw.as_slice()
        }
    };
    for ele in tokenise_search_path(path) {
        let ele2 = ele.strip_prefix(b"|").unwrap_or(&ele);
        if ele2.starts_with(b"URL=")
            || ele2.starts_with(b"http:")
            || ele2.starts_with(b"https:")
            || ele2.starts_with(b"ftp:")
        {
            continue;
        }
        let out = expand_path(file, ele2, i64::from(i32::MAX));
        if is_file(&out, errno) {
            return Some(out);
        }
    }
    None
}

/// `find_file_dir(file, dirname)`: on this build it never finds anything. A regular file
/// at the expansion is opened with `mfopen(path, "rbm")`, and the Windows C runtime's
/// `fopen` rejects the mode "rbm" (`EINVAL`, NULL), so the search goes on (seen with the
/// reference: a `REF_PATH` file that only `open_path_mfile` would reach is not used).
fn find_file_dir(file: &[u8], dirname: &[u8], errno: &mut Option<Errno>) {
    let path = expand_path(file, dirname, i64::from(i32::MAX));
    if is_file(&path, errno) {
        *errno = Some(Errno::Inval);
    }
}

/// `find_file_url(file, url)` for a local target (`hopen` of the expansion, `%` rules with
/// one digit at most): the whole file, or `None` (a warning unless it was not found).
fn find_file_url(
    file: &[u8],
    url: &[u8],
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> Option<Vec<u8>> {
    let path = expand_path(file, url, 1);
    if is_remote(&path) {
        not_fetched(log, "find_file_url", &path);
        return None;
    }
    let ps = String::from_utf8_lossy(&path).into_owned();
    let mut hf = match crate::hfile::hopen(&ps, None, log) {
        Ok(h) => h,
        Err(e) => {
            *errno = Some(e);
            if e != Errno::NoEnt {
                log.warning(
                    "find_file_url",
                    format!("Failed to open reference \"{ps}\": {}", e.strerror()),
                );
            }
            return None;
        }
    };
    let mut data = Vec::new();
    let mut buf = vec![0u8; 8192];
    let mut failed = None;
    loop {
        match hf.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => data.extend_from_slice(&buf[..n]),
            Err(e) => {
                failed = Some(e);
                break;
            }
        }
    }
    // hclose: a read stream fails to close only with an error it already recorded
    if let Some(e) = hf.err {
        failed = failed.or(Some(e));
    }
    if let Some(e) = failed {
        *errno = Some(e);
        log.warning(
            "find_file_url",
            format!("Failed to read reference \"{ps}\": {}", e.strerror()),
        );
        return None;
    }
    Some(data)
}

/// `open_path_mfile(file, path, NULL, &local)`: the whole first file found along the search
/// path (`RAWDATA` when `path` is unset), and `*local` (false after a `URL=` element that
/// is not `file:`).
pub fn open_path_mfile(
    file: &[u8],
    path: Option<&[u8]>,
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> Option<(Vec<u8>, bool)> {
    let raw;
    let path = match path {
        Some(p) => p,
        None => {
            raw = getenv("RAWDATA").unwrap_or_default();
            raw.as_slice()
        }
    };
    for ele in tokenise_search_path(path) {
        let ele2 = ele.strip_prefix(b"|").unwrap_or(&ele);
        if let Some(url) = ele2.strip_prefix(b"URL=") {
            if let Some(d) = find_file_url(file, url, log, errno) {
                return Some((d, url.starts_with(b"file:")));
            }
        } else if is_remote(ele2) {
            not_fetched(log, "open_path_mfile", ele2);
        } else {
            find_file_dir(file, ele2, errno);
        }
    }
    None
}

/// `mkdir_prefix(path, 01777)`: makes the folders above the last `/` of `path`. `errno`
/// gets what C's failed calls leave in the global (`is_directory`'s `stat` of a missing
/// folder, a failed `mkdir`), even when the folders end up made.
fn mkdir_prefix(path: &[u8], errno: &mut Option<Errno>) {
    let Some(cp) = path.iter().rposition(|&c| c == b'/') else {
        return;
    };
    let dir = &path[..cp];
    let Some(ds) = as_path(dir) else {
        return;
    };
    // an empty name ("/x" at the root) is a failed stat and mkdir in C
    let mkdir = |errno: &mut Option<Errno>| -> bool {
        if ds.is_empty() {
            *errno = Some(Errno::NoEnt);
            return false;
        }
        match std::fs::create_dir(ds) {
            Ok(()) => true,
            Err(e) => {
                *errno = Some(Errno::from_io(&e));
                false
            }
        }
    };
    if ds.is_empty() {
        *errno = Some(Errno::NoEnt);
    } else {
        match std::fs::metadata(ds) {
            Ok(m) if m.is_dir() => return,
            Ok(_) => {}
            Err(e) => *errno = Some(Errno::from_io(&e)),
        }
    }
    if mkdir(errno) {
        return;
    }
    mkdir_prefix(dir, errno);
    mkdir(errno);
}

/// `hts_open_tmpfile(fname, "wx", &tmp)`: a new file next to `fname` (up to 100 names
/// tried while they exist). `errno` gets what the failed attempts leave.
fn open_tmpfile(fname: &[u8], errno: &mut Option<Errno>) -> (String, Result<std::fs::File, Errno>) {
    let pid = std::process::id();
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as u32);
    let base = String::from_utf8_lossy(fname).into_owned();
    let mut n = 0;
    loop {
        n += 1;
        let name = format!("{base}.tmp_{pid}_{n}_{t}");
        let r = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&name)
            .map_err(|e| Errno::from_io(&e));
        if let Err(e) = &r {
            *errno = Some(*e);
        }
        match r {
            Err(Errno::Exist) if n < 100 => {}
            r => return (name, r),
        }
    }
}

/// The `REF_CACHE` write after a reference read from a non-local `REF_PATH` element
/// (cram_io.c:2858-2908): 0 (also when the cache cannot be written), or -1 when the data's
/// MD5 is not the one asked for.
///
/// `errno` gets what C leaves in its global errno here (the port removes a failed write's
/// temporary file as on Linux, where that `unlink` succeeds and changes nothing).
pub fn write_cache(
    cache: &[u8],
    md5: &[u8],
    data: &[u8],
    log: &mut Log<'_>,
    errno: &mut Option<Errno>,
) -> i32 {
    let path = match expand_cache_path(cache, md5, log) {
        Ok(p) => p,
        Err(CacheErr::TooLong) => return 0,
        Err(CacheErr::Refused) => return -1,
    };
    let ps = String::from_utf8_lossy(&path).into_owned();
    log.info("cram_populate_ref", format!("Writing cache file '{ps}'"));
    mkdir_prefix(&path, errno);
    let (tmp, opened) = open_tmpfile(&path, errno);
    let mut fp = match opened {
        Ok(f) => f,
        Err(e) => {
            let _ = log
                .err()
                .write_all(format!("{tmp}: {}\n", e.strerror()).as_bytes());
            return 0;
        }
    };
    let mut ctx = crate::md5::Md5::new();
    ctx.update(data);
    let hex = crate::md5::hex(&ctx.finish());
    // strncmp(tag, hex, 32)
    let tag32 = &md5[..md5.len().min(32)];
    if tag32 != &hex.as_bytes()[..tag32.len()] || tag32.len() < 32 {
        log.error(
            "cram_populate_ref",
            "Mismatching md5sum for downloaded reference",
        );
        drop(fp);
        let _ = std::fs::remove_file(&tmp);
        return -1;
    }
    let res = (|| -> Result<(), Errno> {
        use std::io::Write as _;
        let w = fp.write_all(data).map_err(|e| Errno::from_io(&e));
        let c = fp.sync_all().map_err(|e| Errno::from_io(&e));
        drop(fp);
        w?;
        c?;
        let mut perm = std::fs::metadata(&tmp)
            .map_err(|e| Errno::from_io(&e))?
            .permissions();
        perm.set_readonly(true);
        std::fs::set_permissions(&tmp, perm).map_err(|e| Errno::from_io(&e))?;
        // the C runtime's rename() does not replace a file that exists
        if std::fs::symlink_metadata(&ps).is_ok() {
            return Err(Errno::Exist);
        }
        std::fs::rename(&tmp, &ps).map_err(|e| Errno::from_io(&e))
    })();
    if let Err(e) = res {
        *errno = Some(e);
        log.error(
            "cram_populate_ref",
            format!("Creating reference at {ps} failed: {}", e.strerror()),
        );
        let _ = std::fs::remove_file(&tmp);
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toks(s: &str) -> Vec<String> {
        tokenise_search_path(s.as_bytes())
            .into_iter()
            .map(|v| String::from_utf8(v).unwrap())
            .collect()
    }

    #[test]
    fn search_paths_split_on_semicolons_and_end_with_dot_slash() {
        assert_eq!(toks(""), ["./"]);
        assert_eq!(toks("a"), ["a", "./"]);
        assert_eq!(toks(";a;;b"), ["a", "b", "./"]);
        // a trailing separator leaves an empty element that ends the walk before "./"
        assert_eq!(toks("a;"), ["a"]);
        assert_eq!(toks("x::y;z"), ["x:y", "z", "./"]);
        assert_eq!(toks("|C:/r/%s"), ["|C:/r/%s", "./"]);
    }

    fn ex(f: &str, d: &str, m: i64) -> String {
        String::from_utf8(expand_path(f.as_bytes(), d.as_bytes(), m)).unwrap()
    }

    #[test]
    fn expand_path_follows_the_percent_rules() {
        let f = "0123456789abcdef";
        assert_eq!(ex(f, "./", 9), f);
        assert_eq!(ex(f, ".", 9), f);
        assert_eq!(ex(f, "dir//", 9), format!("dir/{f}"));
        assert_eq!(ex(f, "d/%2s/%2s/%s", 9), "d/01/23/456789abcdef");
        assert_eq!(ex(f, "d/%2s/%2s", 9), "d/01/23/456789abcdef");
        assert_eq!(ex(f, "d/%s/x", 9), format!("d/{f}/x"));
        // more digits than allowed, a negative width, no 's': copied as they are
        assert_eq!(ex(f, "u/%12s", 1), format!("u/%12s/{f}"));
        assert_eq!(ex(f, "u/%-2s", 9), format!("u/%-2s/{f}"));
        assert_eq!(ex(f, "u/%x", 9), format!("u/%x/{f}"));
        assert_eq!(ex(f, "u%", 9), format!("u%/{f}"));
        // a width past the name takes what is left
        assert_eq!(ex("ab", "d/%5s/", 9), "d/ab");
    }

    fn cache(d: &str, f: &str) -> Result<String, CacheErr> {
        let mut e = Vec::new();
        expand_cache_path(d.as_bytes(), f.as_bytes(), &mut Log::new(&mut e))
            .map(|v| String::from_utf8(v).unwrap())
    }

    #[test]
    fn cache_paths_expand_and_check_their_length() {
        let f = "0123456789abcdef";
        assert_eq!(cache("c/%2s/%2s/%s", f).unwrap(), "c/01/23/456789abcdef");
        assert_eq!(cache("c/%2s", f).unwrap(), "c/01/23456789abcdef");
        assert_eq!(cache("c/", f).unwrap(), format!("c/{f}"));
        assert_eq!(cache("c/%x/%5", f).unwrap(), format!("c/%x/%5/{f}"));
        assert_eq!(cache("c/%s/", f).unwrap(), format!("c/{f}/"));
        assert_eq!(cache(&"x".repeat(259 - 17), f).unwrap().len(), 259);
        assert_eq!(cache(&"x".repeat(260 - 17), f), Err(CacheErr::TooLong));
        assert_eq!(cache("c/%", f), Err(CacheErr::Refused));
    }

    #[test]
    fn remote_schemes_are_recognised() {
        for r in [
            "http://h/%s",
            "HTTPS://h/x",
            "ftp://h",
            "s3://b/k",
            "gs+https://x",
            "mem:x",
        ] {
            assert!(is_remote(r.as_bytes()), "{r}");
        }
        for l in ["C:/refs/%s", "file:///C:/x", "./", "refs/%2s/%s", "x:"] {
            assert!(!is_remote(l.as_bytes()), "{l}");
        }
    }
}
