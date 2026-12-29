//! Differential test: CRAM reading (`opaqs_hts::cram`) through the built EXE,
//! against samtools 1.25.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe and bgzip.exe 1.25>`, optionally
//! `OPAQS_DIFF_SEED`, `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p
//! opaqs-samtools --test differential_cram_read -- --ignored --nocapture`.
//!
//! Each case: a random FASTA (several contigs of odd lengths, lower case, N runs, IUPAC
//! codes, any line width; bgzipped with its `.gzi` in a quarter of the cases) indexed by the
//! reference's `faidx`; a random SAM (sorted or not, several references, unmapped reads
//! placed and unplaced, secondary and supplementary, pairs near and far, every CIGAR
//! operation with clips at the ends, reads past the end of their contig, long reads, aux
//! fields of every type with B arrays, MD and NM right, wrong or absent, `*` SEQ and QUAL,
//! empty files and header-only files); the CRAM the reference writes of it with random
//! writer options (version 2.1, 3.0, 3.1, the four profiles, slice and container sizes,
//! `embed_ref`, `no_ref`, every codec switch, `level`, `store_md`/`store_nm`, `lossy_names`,
//! `multi_seq_per_slice`, `ignore_md5`, `use_lzma` (or `archive` above level 7)). Then
//! reads of that one file by both programs, each in its own folder: `view` with random options (`-T` or not, a wrong reference, `decode_md`, `required_fields`,
//! `name_prefix`, SAM or BAM, `-c`, `-f`/`-F`/`-q`, `-h`/`-H`, `--no-PG`), `flagstat`,
//! `fastq`, `stats`, `checksum`, `depth`, `idxstats`; damaged copies of the file (bit flips
//! in the file definition, container headers, compression headers, slice headers, block
//! headers, block data and CRCs, with the CRCs recomputed or not; truncations anywhere and
//! at container boundaries); and the reference deleted after writing.
//!
//! Network safety: every run of either program (and every run that makes an input) has
//! `REF_PATH` and `REF_CACHE` naming empty folders of its own run folder; the case fails if
//! anything appears there (htslib must never look a reference up elsewhere, EBI included).
//!
//! Compared for every run: exit status, stdout, the whole stderr (CR LF as LF, the Windows
//! strerror wordings as glibc's, D5) and every file the run made. Mapped by name:
//! * `pg-normalised` (D2): `@PG` lines of SAM output without `VN:`/`CL:` and with the
//!   port's name as samtools';
//! * `d5-nan`: a `stats` NaN is `nan` in the Windows build, `-nan` on Linux (default build);
//! * `d4-refused-damaged` (D4): on a damaged file the port may refuse where C reads outside
//!   a buffer: its exit status must be an error and its stdout a prefix of the reference's
//!   (or the reference crashed).
//! * `d4-refused-reference-did-not-end` (D4): a file as the reference wrote it, refused by
//!   the port where the reference runs to the time limit (seen: an embedded reference block
//!   of bytes that are not bases, written by the reference with `embed_ref`; the MD decoded
//!   from it holds NULs and `checksum` loops forever on the tag walk, ledger D4).
//!
//! Each case's `make` folder keeps `write.txt`, the writer's arguments.
//!
//! The second test, `lzma_blocks_match_the_reference`, is about the xz decoder:
//! the reference writes each SAM with `use_lzma=1` (or `archive` above level 7) and both
//! programs read the file; then blocks of that file (raw, gzip or LZMA ones, whose data the
//! test can recover) are replaced by xz streams of the test writer of `opaqs-hts` (method
//! LZMA), with the block and container sizes, landmarks and CRC32s made right again, so only
//! the xz stream can be wrong: streams with other filters (Delta, every BCJ), checks (none,
//! CRC32, CRC64, SHA-256, IDs liblzma does not know), LZMA2 chunk plans, dictionary sizes up
//! to and past the memory limit of preset 9, trailing bytes and a second stream; and damaged
//! ones (bit flips, truncations, a wrong size in the Block Header, a wrong check, a wrong
//! index, reserved LZMA2 control bytes, a declared CRAM size off by one).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::struct_excessive_bools
)]

mod diff_harness;

use diff_harness::{
    Check, LongOpt, Out, Rng, by_chance, clipped_sam, compare_stderr, crlf_to_lf, iters, kept,
    seed, threads,
};
use opaqs_hts::codecs::xz::{crc32, crc64, sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

type Files = BTreeMap<String, Vec<u8>>;

/// No getopt translation: every option given here is valid.
fn no_table(_: &str) -> Option<Vec<LongOpt>> {
    None
}

fn show(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

// ---------------------------------------------------------------- running

/// A run in `dir` with `REF_PATH` and `REF_CACHE` naming the empty folders `dir/refpath` and
/// `dir/refcache` (made here), under a time limit in seconds: `None` when it was reached.
fn run_env(exe: &Path, dir: &Path, args: &[String], limit: u64) -> Option<Out> {
    std::fs::create_dir_all(dir.join("refpath")).expect("refpath");
    std::fs::create_dir_all(dir.join("refcache")).expect("refcache");
    let once = |args: &[&str], t| run_env_once(exe, dir, args, limit, t);
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    threads::twice(exe, Some(dir), &a, &once)
}

fn run_env_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    limit: u64,
    threads: Option<u32>,
) -> Option<Out> {
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env("REF_PATH", dir.join("refpath"))
        .env(
            "REF_CACHE",
            dir.join("refcache").join("%2s").join("%2s").join("%s"),
        )
        .env_remove("POSIXLY_CORRECT")
        .env_remove("COLUMNS")
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut ch = c.spawn().expect("spawn");
    let mut so = ch.stdout.take().expect("stdout");
    let mut se = ch.stderr.take().expect("stderr");
    let to = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = so.read_to_end(&mut v);
        v
    });
    let te = std::thread::spawn(move || {
        let mut v = Vec::new();
        let _ = se.read_to_end(&mut v);
        v
    });
    let start = Instant::now();
    let status = loop {
        if let Some(s) = ch.try_wait().expect("wait") {
            break Some(s);
        }
        if start.elapsed() > Duration::from_secs(limit) {
            let _ = ch.kill();
            let _ = ch.wait();
            break None;
        }
        std::thread::sleep(Duration::from_millis(5));
    };
    let out = to.join().unwrap_or_default();
    let err = te.join().unwrap_or_default();
    status.map(|s| (s.code().unwrap_or(-1), out, err))
}

/// Network safety: `refpath` and `refcache` of `dir` still empty.
fn ref_dirs_empty(dir: &Path) -> Result<(), String> {
    for d in ["refpath", "refcache"] {
        let n = std::fs::read_dir(dir.join(d)).map_or(0, Iterator::count);
        if n != 0 {
            return Err(format!(
                "{} holds {n} entries: a reference was looked up or cached",
                dir.join(d).display()
            ));
        }
    }
    Ok(())
}

/// The reference making an input in `dir` (it must succeed).
fn make(exe: &Path, dir: &Path, args: &[&str]) -> Out {
    let a: Vec<String> = args.iter().map(|s| (*s).to_string()).collect();
    let o = run_env(exe, dir, &a, 300).expect("the reference did not end making an input");
    assert_eq!(o.0, 0, "{args:?}: {}", show(&o.2));
    o
}

/// One program's run in its own folder holding `x.cram`: the run and the files it made.
fn run_side(
    exe: &Path,
    dir: &Path,
    cram: &[u8],
    args: &[String],
    limit: u64,
) -> Result<Option<(Out, Files)>, String> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("side dir");
    std::fs::write(dir.join("x.cram"), cram).expect("x.cram");
    let o = run_env(exe, dir, args, limit);
    ref_dirs_empty(dir)?;
    let Some(o) = o else {
        return Ok(None);
    };
    let mut files = Files::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let n = e.file_name().to_string_lossy().into_owned();
        if n == "x.cram" || !e.path().is_file() {
            continue;
        }
        files.insert(n, std::fs::read(e.path()).unwrap_or_default());
    }
    Ok(Some((o, files)))
}

// ---------------------------------------------------------------- comparing

/// What a run prints on stdout.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    /// SAM text (`@PG` lines normalised, D2)
    Sam,
    /// BAM bytes
    Bin,
    /// other text
    Text,
    /// `stats` (NaN as Linux prints it in the default build, D5)
    Stats,
}

fn replace_all(v: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(from) {
            o.extend_from_slice(to);
            i += from.len();
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

/// `@PG` lines without `VN:` and `CL:`, the port's name as samtools' and `ID:samtools.N` as
/// `ID:samtools` (D2).
fn pg_normalise(v: &[u8], ours: bool) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    for l in v.split_inclusive(|&b| b == b'\n') {
        if !l.starts_with(b"@PG\t") {
            o.extend_from_slice(l);
            continue;
        }
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let mut first = true;
        for f in body.split(|&b| b == b'\t') {
            if f.starts_with(b"VN:") || f.starts_with(b"CL:") {
                continue;
            }
            if !first {
                o.push(b'\t');
            }
            first = false;
            let f = if ours {
                replace_all(f, b"OpaqsRustySamtools", b"samtools")
            } else {
                f.to_vec()
            };
            // the reader's own line: `samtools.1` when the file's header already holds
            // `samtools` (the writer's line); the port's name never collides (D2)
            match f.strip_prefix(b"ID:samtools.") {
                Some(n) if !n.is_empty() && n.iter().all(u8::is_ascii_digit) => {
                    o.extend_from_slice(b"ID:samtools");
                }
                _ => o.extend_from_slice(&f),
            }
        }
        o.extend_from_slice(&l[body.len()..]);
    }
    o
}

/// The reference's `stats` output in the default build: a NaN is `-nan` on Linux (D5).
fn fix_ref_nan(v: &[u8], nan: &mut bool) -> Vec<u8> {
    if cfg!(feature = "model-win32-long") {
        return v.to_vec();
    }
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(b"nan")
            && (i == 0 || matches!(v[i - 1], b'\t' | b' ' | b'\n'))
            && v.get(i + 3)
                .is_none_or(|c| matches!(c, b'\t' | b'\n' | b'%' | b' '))
        {
            *nan = true;
            o.extend_from_slice(b"-nan");
            i += 3;
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

/// The reference's stderr: CR LF as LF, glibc's text for an errno of 0 (D5).
fn fix_ref_err(v: &[u8]) -> Vec<u8> {
    let s = crlf_to_lf(v);
    let mut o = Vec::with_capacity(s.len());
    for l in s.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        if let Some(h) = body.strip_suffix(b": No error") {
            o.extend_from_slice(h);
            o.extend_from_slice(b": Success");
            o.extend_from_slice(&l[body.len()..]);
        } else {
            o.extend_from_slice(l);
        }
    }
    o
}

fn norm_out(v: &[u8], kind: Kind, ours: bool, nan: &mut bool) -> Vec<u8> {
    match kind {
        Kind::Sam => pg_normalise(v, ours),
        Kind::Stats if !ours => fix_ref_nan(v, nan),
        _ => v.to_vec(),
    }
}

fn line_diff(a: &[u8], b: &[u8]) -> String {
    let la: Vec<&[u8]> = a.split(|&c| c == b'\n').collect();
    let lb: Vec<&[u8]> = b.split(|&c| c == b'\n').collect();
    let k = la
        .iter()
        .zip(&lb)
        .position(|(x, y)| x != y)
        .unwrap_or(la.len().min(lb.len()));
    let cut = |l: Option<&&[u8]>| {
        let s = l.map_or_else(|| "(none)".to_string(), |l| show(l));
        s.chars().take(600).collect::<String>()
    };
    format!(
        "{} vs {} lines, first difference at line {}\n--- ref\n{}\n--- ours\n{}",
        la.len(),
        lb.len(),
        k + 1,
        cut(la.get(k)),
        cut(lb.get(k))
    )
}

fn byte_diff(a: &[u8], b: &[u8]) -> String {
    let k = a
        .iter()
        .zip(b)
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()));
    format!(
        "{} vs {} bytes, first difference at byte {k}",
        a.len(),
        b.len()
    )
}

fn same(
    r: &(Out, Files),
    o: &(Out, Files),
    args: &[String],
    kind: Kind,
    nan: &mut bool,
) -> Result<(), String> {
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    let ((rc, rout, rerr), rf) = r;
    let ((oc, oout, oerr), of) = o;
    if rc != oc {
        return Err(format!(
            "exit {rc} vs {oc}\n--- ref stderr\n{}--- ours\n{}",
            show(rerr),
            show(oerr)
        ));
    }
    let (ro, oo) = (
        norm_out(rout, kind, false, nan),
        norm_out(oout, kind, true, nan),
    );
    if ro != oo {
        return Err(format!(
            "stdout differs: {}\n--- ref stderr\n{}--- ours\n{}",
            if kind == Kind::Bin {
                byte_diff(&ro, &oo)
            } else {
                line_diff(&ro, &oo)
            },
            show(rerr),
            show(oerr)
        ));
    }
    compare_stderr(&fix_ref_err(rerr), oerr, &a, no_table)?;
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("output files {rk:?} vs {ok:?}"));
    }
    for (n, rd) in rf {
        if *rd != of[n] {
            return Err(format!("file {n} differs: {}", byte_diff(rd, &of[n])));
        }
    }
    Ok(())
}

/// [`same`] with the reason blanked in the `perror` lines about a reference file: C prints the
/// process-wide `errno`, which `bgzf_useek` and a short `bgzf_read` do not set and the calling
/// command's own tag look-ups change (the rule of the same name in `differential_cram_index.rs`).
fn stale_errno_same(r: &(Out, Files), o: &(Out, Files), args: &[String], kind: Kind) -> bool {
    let blank = |v: &(Out, Files)| -> (Out, Files) {
        let mut v = v.clone();
        let text = show(&crlf_to_lf(&v.0.2));
        let lines: Vec<String> = text
            .split_inclusive('\n')
            .map(|l| match l.split_once(" on reference file: ") {
                Some((a, _)) if a.starts_with("bgzf_") => format!("{a} on reference file: ?\n"),
                _ => l.to_string(),
            })
            .collect();
        v.0.2 = lines.concat().into_bytes();
        v
    };
    show(&r.0.2).contains(" on reference file: ")
        && same(&blank(r), &blank(o), args, kind, &mut false).is_ok()
}

/// Ledger D17 (ab): `checksum -a` clips a read at its contig's end by its bases, where samtools
/// 1.25 counts deleted and skipped positions too. The port must give what the reference gives
/// for the file's records with those reads clipped beforehand (as SAM).
fn clipped_checksum(reference: &Path, dir: &Path, o: &(Out, Files), args: &[String]) -> bool {
    if args.first().is_none_or(|a| a != "checksum") || !args.iter().any(|a| a == "-a") {
        return false;
    }
    // (the reference's own copy of the case)
    let dir = &dir.join("r");
    let Some(file) = args.iter().skip(1).find(|a| dir.join(a).is_file()) else {
        return false;
    };
    let view = ["view", "-h", "--no-PG", file.as_str()].map(String::from);
    let text = match run_env(reference, dir, &view, 60) {
        Some(t) if t.0 == 0 => show(&crlf_to_lf(&t.1)),
        _ => return false,
    };
    // a missing quality of a CRAM 2 without a reference comes back as bytes that SAM cannot
    // hold (kept as C): given as `*`, and the two columns that hash it are left out below
    let mut bad = false;
    let text: Vec<String> = text
        .split_inclusive('\n')
        .map(|l| {
            let mut f: Vec<&str> = l.split('\t').collect();
            let end = if f.len() == 11 { "*\n" } else { "*" };
            if !l.starts_with('@')
                && f.len() > 10
                && !f[10]
                    .trim_end_matches('\n')
                    .bytes()
                    .all(|b| b.is_ascii_graphic())
            {
                bad = true;
                f[10] = end;
            }
            f.join("\t")
        })
        .collect();
    let columns = |v: &[u8]| -> Vec<Vec<String>> {
        show(v)
            .lines()
            .map(|l| {
                let mut f: Vec<String> = l.split_whitespace().map(str::to_string).collect();
                if bad && f.len() == 11 && !l.starts_with('#') {
                    f.remove(10);
                    f.remove(5);
                }
                f
            })
            .collect()
    };
    let Some(clipped) = clipped_sam(&text.concat()) else {
        return false;
    };
    // (in a folder of its own, under the name the case has)
    let d = dir.join("clipped");
    std::fs::create_dir_all(&d).expect("dir");
    std::fs::write(d.join(file), clipped).expect("write");
    let r = run_env(reference, &d, args, 60);
    let _ = std::fs::remove_dir_all(&d);
    r.is_some_and(|r| r.0 == o.0.0 && columns(&crlf_to_lf(&r.1)) == columns(&o.0.1))
}

/// `required_fields` (the last one `view` was given) holds QUAL and not SEQ.
fn qual_without_seq(args: &[String]) -> bool {
    args.iter()
        .filter_map(|a| a.strip_prefix("required_fields="))
        .next_back()
        .is_some_and(|v| {
            let n = match v.strip_prefix("0x") {
                Some(h) => i64::from_str_radix(h, 16).ok(),
                None => v.parse::<i64>().ok(),
            };
            n.is_some_and(|n| n & 0x400 != 0 && n & 0x200 == 0)
        })
}

/// Rule `d6-seq-never-written` (ledger D6 class: C prints memory it never wrote, the port
/// prints what the code means). With QUAL required and SEQ not, htslib takes SEQ from a buffer
/// the decoder filled only in part (cram_decode.c:2917-2925 and 3197-3201: BS, BA and the base
/// features are not decoded); in a damaged file whose feature positions run backwards
/// (cram_decode.c:1170-1200 checks only the read end), `seq_pos` overtakes the bases written
/// and the end of the read is never written. C prints those uninitialised bytes (they change
/// from run to run); the port prints N. Equal: only SEQ bases differ, each one N in the port's.
fn seq_masked_eq(r: &[u8], o: &[u8], fastq: bool) -> bool {
    let rl: Vec<&[u8]> = r.split(|&c| c == b'\n').collect();
    let ol: Vec<&[u8]> = o.split(|&c| c == b'\n').collect();
    if rl.len() != ol.len() {
        return false;
    }
    let seq_eq = |a: &[u8], b: &[u8]| {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x == y || *y == b'N')
    };
    rl.iter().zip(&ol).enumerate().all(|(i, (a, b))| {
        if a == b {
            return true;
        }
        if fastq {
            return i % 4 == 1 && seq_eq(a, b);
        }
        if a.first() == Some(&b'@') {
            return false;
        }
        let fa: Vec<&[u8]> = a.split(|&c| c == b'\t').collect();
        let fb: Vec<&[u8]> = b.split(|&c| c == b'\t').collect();
        fa.len() == fb.len()
            && fa.len() > 10
            && fa
                .iter()
                .zip(&fb)
                .enumerate()
                .all(|(k, (x, y))| x == y || (k == 9 && seq_eq(x, y)))
    })
}

/// [`seq_masked_eq`] on the bytes of two BAM files: the same header but for `@PG`, and records
/// that differ in SEQ bases only, each one N in the port's. `None` when either is no whole BAM.
fn bam_masked_eq(r: &[u8], o: &[u8]) -> Option<bool> {
    let inflate = |v: &[u8]| -> Option<Vec<u8>> {
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(v)
            .read_to_end(&mut d)
            .ok()?;
        d.starts_with(b"BAM\x01").then_some(d)
    };
    let u32_at = |d: &[u8], p: usize| -> Option<usize> {
        let b = d.get(p..p + 4)?;
        usize::try_from(u32::from_le_bytes([b[0], b[1], b[2], b[3]])).ok()
    };
    // the end of the header, and of its text
    let header = |d: &[u8]| -> Option<(usize, usize)> {
        let text = 8 + u32_at(d, 4)?;
        let mut p = text + 4;
        for _ in 0..u32_at(d, text)? {
            p += 8 + u32_at(d, p)?;
        }
        Some((text, p))
    };
    let (r, o) = (inflate(r)?, inflate(o)?);
    let ((rt, mut rp), (ot, mut op)) = (header(&r)?, header(&o)?);
    if pg_normalise(&r[8..rt], false) != pg_normalise(&o[8..ot], true) || r[rt..rp] != o[ot..op] {
        return Some(false);
    }
    while rp < r.len() && op < o.len() {
        let n = u32_at(&r, rp)?;
        let (a, b) = (r.get(rp + 4..rp + 4 + n)?, o.get(op + 4..)?.get(..n));
        let Some(b) = b.filter(|_| u32_at(&o, op) == Some(n)) else {
            return Some(false);
        };
        let cigar = usize::from(u16::from_le_bytes([a[12], a[13]]));
        let from = 32 + usize::from(a[8]) + 4 * cigar;
        let seq = from..from + u32_at(a, 16)?.div_ceil(2);
        let masked =
            |x: u8, y: u8| (x >> 4 == y >> 4 || y >> 4 == 15) && (x & 15 == y & 15 || y & 15 == 15);
        if !(0..n).all(|i| a[i] == b[i] || (seq.contains(&i) && masked(a[i], b[i]))) {
            return Some(false);
        }
        (rp, op) = (rp + 4 + n, op + 4 + n);
    }
    Some(rp == r.len() && op == o.len())
}

/// A BAM as SAM text (`view -h --no-PG` by the reference), `None` when that fails.
fn bam_to_sam(reference: &Path, dir: &Path, name: &str, v: &[u8]) -> Option<Vec<u8>> {
    let d = dir.join("cmp");
    std::fs::create_dir_all(&d).ok()?;
    std::fs::write(d.join(name), v).ok()?;
    let args = ["view", "-h", "--no-PG", name].map(String::from);
    let out = run_env(reference, &d, &args, 60)?;
    (out.0 == 0).then_some(out.1)
}

/// [`same`] under rule `d6-seq-never-written` ([`seq_masked_eq`]): exit status, stderr and
/// file names as there; SAM, BAM (through the reference) and FASTQ compared SEQ-masked.
fn masked_same(
    reference: &Path,
    dir: &Path,
    r: &(Out, Files),
    o: &(Out, Files),
    args: &[String],
    kind: Kind,
) -> bool {
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    let ((rc, rout, rerr), rf) = r;
    let ((oc, oout, oerr), of) = o;
    if rc != oc || compare_stderr(&fix_ref_err(rerr), oerr, &a, no_table).is_err() {
        return false;
    }
    let fastq = a.first() == Some(&"fastq");
    let eq = |rv: &[u8], ov: &[u8], bin: bool, sam: bool| -> bool {
        if rv == ov {
            return true;
        }
        if bin && bam_masked_eq(rv, ov) == Some(true) {
            return true;
        }
        if bin {
            let (Some(rs), Some(os)) = (
                bam_to_sam(reference, dir, "r.bam", rv),
                bam_to_sam(reference, dir, "o.bam", ov),
            ) else {
                return false;
            };
            return seq_masked_eq(&pg_normalise(&rs, false), &pg_normalise(&os, true), false);
        }
        if sam {
            return seq_masked_eq(&pg_normalise(rv, false), &pg_normalise(ov, true), false);
        }
        fastq && seq_masked_eq(rv, ov, true)
    };
    if !eq(rout, oout, kind == Kind::Bin, kind == Kind::Sam) {
        return false;
    }
    let ext = |n: &str, e: &str| {
        Path::new(n)
            .extension()
            .is_some_and(|x| x.eq_ignore_ascii_case(e))
    };
    rf.keys().eq(of.keys())
        && rf
            .iter()
            .all(|(n, rd)| eq(rd, &of[n], ext(n, "bam"), ext(n, "sam")))
}

/// One read of a CRAM by both programs.
struct ReadCase<'a> {
    cram: &'a [u8],
    args: Vec<String>,
    kind: Kind,
    /// damaged (D4 refusal allowed)
    damaged: bool,
    /// the SAM it was made from is not position sorted (D17 depth refusal allowed)
    unsorted: bool,
}

/// The two runs compared; `false` (and a failure recorded) when they differ.
fn read_case(c: &mut Check, dir: &Path, rc: &ReadCase<'_>) -> bool {
    let limit = if rc.damaged { 30 } else { 300 };
    let (ours, reference) = (c.ours.clone(), c.reference.clone());
    let args = &rc.args;
    let o = match run_side(&ours, &dir.join("o"), rc.cram, args, limit) {
        Err(e) => {
            c.fail(format!("{args:?}: network safety (port): {e}"));
            return false;
        }
        Ok(None) => {
            c.fail(format!("{args:?}: the port did not end"));
            return false;
        }
        Ok(Some(o)) => o,
    };
    let oerr = show(&o.0.2);
    if oerr.contains("panicked") || o.0.0 == 101 {
        c.fail(format!("{args:?}: the port panicked\n{oerr}"));
        return false;
    }
    let r = match run_side(&reference, &dir.join("r"), rc.cram, args, limit) {
        Err(e) => {
            c.fail(format!("{args:?}: network safety (reference): {e}"));
            return false;
        }
        Ok(r) => r,
    };
    let mut nan = false;
    let refused = oerr.contains("; refused");
    // a damaged file definition naming CRAM 1.x, 2.0 or 4.x: the port refuses those layouts
    // at the open (not ported), htslib reads the file with them and fails on the way
    let version = oerr.contains("input is not yet ported in OpaqsRustySamtools");
    if refused || version {
        // a file as the reference wrote it may still hold what C loops forever on (its writer
        // can embed a reference block of bytes that are not bases, so a decoded MD holds NULs
        // and `checksum`'s tag walk never ends): a D4 refusal where the reference does not end
        let (stage, allowed) = if version {
            ("not-ported-cram-version-damaged", rc.damaged)
        } else if !rc.damaged && r.is_none() {
            ("d4-refused-reference-did-not-end", true)
        } else {
            ("d4-refused-damaged", rc.damaged)
        };
        if !allowed {
            c.fail(format!(
                "{args:?}: a refusal this case never calls for\n{oerr}"
            ));
            return false;
        }
        let oo = norm_out(&o.0.1, rc.kind, true, &mut nan);
        let crashed = r.as_ref().is_some_and(|r| !(0..=255).contains(&r.0.0));
        let prefix = r
            .as_ref()
            .is_none_or(|r| crashed || norm_out(&r.0.1, rc.kind, false, &mut nan).starts_with(&oo));
        if o.0.0 != 0 && prefix {
            c.hit(stage);
            if crashed {
                c.hit("refused, the reference crashed");
            }
            return true;
        }
        c.fail(format!(
            "{args:?}: {stage}: exit {}, stdout a prefix of the reference's: {prefix}\n{oerr}",
            o.0.0
        ));
        return false;
    }
    // ledger D17 (as differential_pileup.rs `d17-depth-unsorted-fallback`): depth refuses a
    // read that starts before the previous one on the same reference; C takes it when it
    // ends after the last position written and loses the bases before that position
    // (bam2depth.c:329-333 checks the end only). The port's output is then a start of the
    // reference's, and the reference ends in exit 0 or in its own refusal further on.
    if args.first().is_some_and(|a| a == "depth")
        && rc.unsorted
        && o.0.0 == 1
        && oerr.contains("Data is not position sorted")
        && r.as_ref().is_some_and(|r| {
            let ro = crlf_to_lf(&r.0.1);
            ro.starts_with(&o.0.1)
                && ro != o.0.1
                && (r.0.0 == 0
                    || (r.0.0 == 1 && show(&r.0.2).contains("Data is not position sorted")))
        })
    {
        c.hit("d17-depth-unsorted-fallback");
        return true;
    }
    let Some(r) = r else {
        c.fail(format!(
            "{args:?}: the reference did not end, the port did (exit {})\n{oerr}",
            o.0.0
        ));
        return false;
    };
    let res = match same(&r, &o, args, rc.kind, &mut nan) {
        Err(_)
            if (rc.damaged || qual_without_seq(args))
                && masked_same(&reference, dir, &r, &o, args, rc.kind) =>
        {
            c.hit("d6-seq-never-written");
            Ok(())
        }
        Err(_) if stale_errno_same(&r, &o, args, rc.kind) => {
            c.hit("stale-errno-short-ref-read");
            Ok(())
        }
        Err(_) if clipped_checksum(&reference, dir, &o, args) => {
            c.hit("d17-clip-counts-bases");
            Ok(())
        }
        x => x,
    };
    match res {
        Ok(()) => {
            if nan {
                c.hit("d5-nan");
            }
            if rc.damaged {
                c.hit(if o.0.0 == 0 {
                    "damaged: both read it"
                } else {
                    "damaged: both fail alike"
                });
            } else {
                c.hit("read same");
                if o.0.0 != 0 {
                    c.hit("read same, both fail");
                }
            }
            true
        }
        Err(m) => {
            c.fail(format!("{args:?}: {m}"));
            false
        }
    }
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    // inside the build tree, not the user's %TEMP%
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp")
}

// ---------------------------------------------------------------- the FASTA

struct Contig {
    name: String,
    /// as written in the FASTA (case kept)
    seq: Vec<u8>,
    /// upper case, for the reads
    up: Vec<u8>,
    /// where most reads of a long contig fall (portion loading)
    window: usize,
}

fn rand_contigs(r: &mut Rng) -> Vec<Contig> {
    let names = ["chr1", "c2", "contig_3", "M", "x.y", "chrUn_6", "7"];
    let n = 1 + r.below(5) as usize;
    (0..n)
        .map(|i| {
            let len = match r.below(20) {
                0 => 1 + r.below(30),
                1..=12 => 40 + r.below(3000),
                13..=17 => 3000 + r.below(30_000),
                _ => 65_000 + r.below(150_000),
            } as usize;
            let mut seq = Vec::with_capacity(len);
            while seq.len() < len {
                let kind = r.below(25);
                let run = if kind == 2 {
                    1 + r.below(4) as usize
                } else {
                    1 + r.below(400) as usize
                };
                for _ in 0..run {
                    seq.push(match kind {
                        0 => b'N',
                        1 => b"acgtn"[r.below(5) as usize],
                        2 => b"RYKMSWBDHVNryk"[r.below(14) as usize],
                        _ => b"ACGT"[r.below(4) as usize],
                    });
                }
            }
            seq.truncate(len);
            let up = seq.to_ascii_uppercase();
            let window = r.below(len.saturating_sub(6000).max(1) as u64) as usize;
            Contig {
                name: names[i].to_string(),
                seq,
                up,
                window,
            }
        })
        .collect()
}

fn fasta_text(r: &mut Rng, contigs: &[Contig]) -> Vec<u8> {
    let w = match r.below(4) {
        0 => 60,
        1 => 70,
        2 => 1 + r.below(20),
        _ => 20 + r.below(150),
    } as usize;
    let mut o = Vec::new();
    for c in contigs {
        o.push(b'>');
        o.extend_from_slice(c.name.as_bytes());
        if r.chance(30) {
            o.extend_from_slice(b" a description");
        }
        o.push(b'\n');
        for ch in c.seq.chunks(w) {
            o.extend_from_slice(ch);
            o.push(b'\n');
        }
    }
    o
}

/// The same contigs (names and lengths) with other bases: MD5 mismatches.
fn wrong_fasta(contigs: &[Contig]) -> Vec<u8> {
    let mut o = Vec::new();
    for c in contigs {
        o.extend_from_slice(format!(">{}\n", c.name).as_bytes());
        let s: Vec<u8> =
            c.up.iter()
                .map(|&b| match b {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    b'T' => b'A',
                    x => x,
                })
                .collect();
        for ch in s.chunks(60) {
            o.extend_from_slice(ch);
            o.push(b'\n');
        }
    }
    o
}

// ---------------------------------------------------------------- the SAM

#[derive(Default)]
struct SamFacts {
    pairs: bool,
    long: bool,
    sorted: bool,
    empty: bool,
    header_only: bool,
    past_end: bool,
}

fn rand_cigar(r: &mut Rng, long: bool) -> Vec<(u8, usize)> {
    let mut ops = Vec::new();
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(5) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(8) as usize));
    }
    if r.chance(4) {
        ops.push((b'I', 1 + r.below(3) as usize));
    }
    let k = 1 + r.below(if long { 12 } else { 5 });
    for i in 0..k {
        let op = if i == 0 {
            b"MM=X"[r.below(4) as usize]
        } else {
            b"MMMIDNP=X"[r.below(9) as usize]
        };
        let l = match op {
            b'M' | b'=' if long => 50 + r.below(800),
            b'N' => {
                let m = if r.chance(20) { 2000 } else { 40 };
                1 + r.below(m)
            }
            b'P' => 1 + r.below(3),
            _ => 1 + r.below(12),
        } as usize;
        ops.push((op, l));
    }
    if r.chance(85) && !matches!(ops.last(), Some((b'M' | b'=' | b'X', _))) {
        ops.push((b'M', 1 + r.below(20) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(8) as usize));
    }
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(5) as usize));
    }
    ops
}

fn ref_span(cig: &[(u8, usize)]) -> usize {
    cig.iter()
        .filter(|(o, _)| matches!(o, b'M' | b'D' | b'N' | b'=' | b'X'))
        .map(|(_, l)| *l)
        .sum()
}

fn cigar_text(cig: &[(u8, usize)]) -> String {
    let mut s = String::new();
    for (o, l) in cig {
        s.push_str(&l.to_string());
        s.push(*o as char);
    }
    s
}

/// A read's bases along its CIGAR from the reference (`pos0` 0-based), with substitutions.
fn read_seq(r: &mut Rng, cig: &[(u8, usize)], up: &[u8], pos0: usize) -> Vec<u8> {
    let mut s = Vec::new();
    let mut rp = pos0;
    let sprinkle = r.chance(10);
    for &(op, l) in cig {
        match op {
            b'M' | b'=' | b'X' => {
                for _ in 0..l {
                    let b = up.get(rp).copied().unwrap_or(b'N');
                    rp += 1;
                    s.push(if op == b'X' || r.chance(3) {
                        loop {
                            let x = b"ACGTN"[r.below(5) as usize];
                            if x != b {
                                break x;
                            }
                        }
                    } else {
                        b
                    });
                }
            }
            b'I' | b'S' => {
                for _ in 0..l {
                    s.push(b"ACGT"[r.below(4) as usize]);
                }
            }
            b'D' | b'N' => rp += l,
            _ => {}
        }
    }
    if sprinkle {
        for b in &mut s {
            if r.chance(2) {
                *b = b"=nRYacgtKM"[r.below(10) as usize];
            }
        }
    }
    s
}

/// MD:Z and NM of a read against its contig (`'N'` past the end).
fn md_nm(seq: &[u8], cig: &[(u8, usize)], up: &[u8], pos0: usize) -> (String, usize) {
    let mut md = String::new();
    let (mut qi, mut ri, mut run, mut nm) = (0usize, pos0, 0usize, 0usize);
    let rb = |i: usize| up.get(i).copied().unwrap_or(b'N');
    for &(op, l) in cig {
        match op {
            b'M' | b'=' | b'X' => {
                for _ in 0..l {
                    let q = seq.get(qi).copied().unwrap_or(b'N').to_ascii_uppercase();
                    if q == rb(ri) || q == b'=' {
                        run += 1;
                    } else {
                        md.push_str(&run.to_string());
                        md.push(rb(ri) as char);
                        run = 0;
                        nm += 1;
                    }
                    qi += 1;
                    ri += 1;
                }
            }
            b'I' => {
                qi += l;
                nm += l;
            }
            b'S' => qi += l,
            b'D' => {
                md.push_str(&run.to_string());
                md.push('^');
                for _ in 0..l {
                    md.push(rb(ri) as char);
                    ri += 1;
                }
                run = 0;
                nm += l;
            }
            b'N' => ri += l,
            _ => {}
        }
    }
    md.push_str(&run.to_string());
    (md, nm)
}

const FIXED_TAGS: &[&str] = &[
    "XA:A:x",
    "Xc:i:-5",
    "XC:i:200",
    "Xs:i:-300",
    "XS:i:60000",
    "Xi:i:-70000",
    "XI:i:3000000000",
    "XF:f:1.5",
    "Xf:f:-0.0001",
    "XZ:Z:hello world",
    "XE:Z:",
    "XH:H:1AE3",
    "Xh:H:",
    "Ba:B:c,1,-2",
    "Bb:B:C,1,255",
    "Bc:B:s,-300,2",
    "Bd:B:S,1,60000",
    "Be:B:i,-70000,5",
    "Bf:B:I,7,4000000000",
    "Bg:B:f,1.5,-2.25",
    "Bh:B:c",
    "BC:Z:ACGT",
    "OQ:Z:IIIII",
    "xy:i:1",
    "zz:i:0",
    "NM:Z:not a number",
];

fn rand_tags(r: &mut Rng, rgs: &[String]) -> Vec<String> {
    let mut v = Vec::new();
    let mut used = BTreeSet::new();
    for _ in 0..r.below(6) {
        let t = match r.below(12) {
            0 => {
                let n = 1 + r.below(300) as usize;
                format!(
                    "XL:Z:{}",
                    (0..n)
                        .map(|_| char::from(b'!' + r.below(90) as u8))
                        .filter(|c| *c != '\t')
                        .collect::<String>()
                )
            }
            1 => {
                let n = 1 + r.below(120);
                let ty = r.pick(&["c", "C", "s", "S", "i", "I", "f"]);
                let mut s = format!("BL:B:{ty}");
                for _ in 0..n {
                    let x = match ty {
                        "c" => (r.below(256) as i64 - 128).to_string(),
                        "C" => r.below(256).to_string(),
                        "s" => (r.below(65536) as i64 - 32768).to_string(),
                        "S" => r.below(65536).to_string(),
                        "i" => (r.below(1 << 32) as i64 - (1 << 31)).to_string(),
                        "I" => r.below(1 << 32).to_string(),
                        _ => format!("{}.5", r.below(1000)),
                    };
                    s.push(',');
                    s.push_str(&x);
                }
                s
            }
            2 => format!("XN:i:{}", r.below(3 << 31) as i64 - (1 << 31)),
            _ => r.pick(FIXED_TAGS).to_string(),
        };
        if used.insert(t[..2].to_string()) {
            v.push(t);
        }
    }
    if !rgs.is_empty() && r.chance(60) {
        v.push(format!("RG:Z:{}", rgs[r.below(rgs.len() as u64) as usize]));
    } else if r.chance(4) {
        v.push("RG:Z:nosuchgroup".to_string());
    }
    v
}

/// A mapped position (1-based) on `c`: in its window for long contigs, sometimes near or past
/// the end.
fn rand_pos(r: &mut Rng, c: &Contig, f: &mut SamFacts) -> usize {
    let len = c.up.len();
    match r.below(100) {
        0 => {
            f.past_end = true;
            len + 1 + r.below(10) as usize
        }
        1..=8 => len.saturating_sub(r.below(30) as usize).max(1),
        _ if len > 60_000 && r.chance(70) => c.window + 1 + r.below(6000) as usize,
        _ => 1 + r.below(len as u64) as usize,
    }
}

struct Mapped {
    cig: Vec<(u8, usize)>,
    seq: Vec<u8>,
    end: usize,
}

fn mapped_read(r: &mut Rng, c: &Contig, pos: usize, long: bool) -> Mapped {
    let cig = rand_cigar(r, long);
    let seq = read_seq(r, &cig, &c.up, pos - 1);
    let end = pos + ref_span(&cig).max(1) - 1;
    Mapped { cig, seq, end }
}

fn qual_of(r: &mut Rng, n: usize) -> String {
    if n == 0 || r.chance(10) {
        "*".to_string()
    } else if r.chance(10) {
        "I".repeat(n)
    } else {
        (0..n)
            .map(|_| char::from(b'!' + r.below(42) as u8))
            .collect()
    }
}

/// The SEQ, QUAL and tags of a mapped read (MD/NM right, wrong or absent).
fn mapped_fields(
    r: &mut Rng,
    m: &Mapped,
    c: &Contig,
    pos: usize,
    rgs: &[String],
) -> (String, String, Vec<String>) {
    let mut tags = rand_tags(r, rgs);
    if r.chance(6) {
        return ("*".into(), "*".into(), tags);
    }
    let seq = String::from_utf8_lossy(&m.seq).into_owned();
    let qual = qual_of(r, m.seq.len());
    let (md, nm) = md_nm(&m.seq, &m.cig, &c.up, pos - 1);
    tags.retain(|t| !t.starts_with("MD:") && !t.starts_with("NM:"));
    match r.below(10) {
        0..=4 => {
            tags.push(format!("MD:Z:{md}"));
            tags.push(format!("NM:i:{nm}"));
        }
        5 => tags.push(format!("NM:i:{nm}")),
        6 => tags.push(format!("MD:Z:{md}")),
        7 => {
            tags.push(format!("MD:Z:{}", r.below(50)));
            tags.push(format!("NM:i:{}", nm + 1 + r.below(3) as usize));
        }
        8 => tags.push(format!("MD:Z:{}", md.to_ascii_lowercase())),
        _ => {}
    }
    if r.chance(20) {
        // the tags in another order
        tags.reverse();
    }
    (seq, qual, tags)
}

fn line(f: &[String], tags: &[String]) -> String {
    let mut s = f.join("\t");
    for t in tags {
        s.push('\t');
        s.push_str(t);
    }
    s
}

fn rand_sam(r: &mut Rng, contigs: &[Contig]) -> (Vec<u8>, SamFacts) {
    let mut f = SamFacts::default();
    if r.chance(3) {
        // no reference, no record (a SAM of no bytes at all is no SAM for the writer)
        f.empty = true;
        return (
            b"@HD	VN:1.6
@CO	nothing
"
            .to_vec(),
            f,
        );
    }
    let rgs: Vec<String> = (0..r.below(4)).map(|i| format!("g{i}")).collect();
    let nrec = match r.below(20) {
        0 => 0,
        1..=10 => 1 + r.below(60),
        11..=17 => 60 + r.below(400),
        _ => 400 + r.below(2500),
    } as usize;
    f.header_only = nrec == 0;
    // (tid or MAX, pos, line)
    let mut recs: Vec<(usize, usize, String)> = Vec::new();
    let s = |x: usize| x.to_string();
    let mut k = 0;
    while recs.len() < nrec {
        k += 1;
        let t1 = r.below(contigs.len() as u64) as usize;
        let c1 = &contigs[t1];
        let mapq = if r.chance(5) { 255 } else { r.below(61) };
        let extra = |r: &mut Rng| -> u32 {
            let mut x = 0;
            if r.chance(5) {
                x |= 1024;
            }
            if r.chance(5) {
                x |= 512;
            }
            x
        };
        match r.below(100) {
            0..=34 | 95..=99 => {
                // a single mapped read (secondary or supplementary at times)
                let long = r.chance(4);
                f.long |= long;
                let pos = rand_pos(r, c1, &mut f);
                let m = mapped_read(r, c1, pos, long);
                let mut flag = (if r.chance(50) { 16 } else { 0 }) | extra(r);
                match r.below(10) {
                    0 => flag |= 256,
                    1 => flag |= 2048,
                    _ => {}
                }
                let (seq, qual, tags) = mapped_fields(r, &m, c1, pos, &rgs);
                let fl = [
                    format!("s{k}"),
                    s(flag as usize),
                    c1.name.clone(),
                    s(pos),
                    mapq.to_string(),
                    cigar_text(&m.cig),
                    "*".into(),
                    "0".into(),
                    "0".into(),
                    seq,
                    qual,
                ];
                recs.push((t1, pos, line(&fl, &tags)));
            }
            35..=77 => {
                // a pair: both mapped (same contig mostly), or one unmapped placed at its mate
                f.pairs = true;
                let t2 = if r.chance(80) {
                    t1
                } else {
                    r.below(contigs.len() as u64) as usize
                };
                let c2 = &contigs[t2];
                let p1 = rand_pos(r, c1, &mut f);
                let unm2 = r.chance(20);
                let p2 = if unm2 {
                    p1
                } else if t2 == t1 && r.chance(80) {
                    p1 + r.below(500) as usize
                } else {
                    rand_pos(r, c2, &mut f)
                };
                let t2 = if unm2 { t1 } else { t2 };
                let c2 = if unm2 { c1 } else { c2 };
                let long = r.chance(3);
                f.long |= long;
                let m1 = mapped_read(r, c1, p1, long);
                let m2 = mapped_read(r, c2, p2, false);
                let (rev1, rev2) = (r.chance(50), r.chance(50));
                let proper = !unm2 && t1 == t2 && r.chance(60);
                let mut f1 = 1 | 64 | extra(r);
                let mut f2 = 1 | 128 | extra(r);
                if proper {
                    f1 |= 2;
                    f2 |= 2;
                }
                if rev1 {
                    f1 |= 16;
                    if r.chance(90) {
                        f2 |= 32;
                    }
                }
                if rev2 && !unm2 {
                    f2 |= 16;
                    if r.chance(90) {
                        f1 |= 32;
                    }
                }
                if unm2 {
                    f2 |= 4;
                    f1 |= 8;
                }
                let (mut tl1, mut tl2) = (0i64, 0i64);
                if t1 == t2 && !unm2 {
                    let left = m1.end.max(m2.end) as i64 - p1.min(p2) as i64 + 1;
                    if p1 <= p2 {
                        (tl1, tl2) = (left, -left);
                    } else {
                        (tl1, tl2) = (-left, left);
                    }
                }
                if r.chance(15) {
                    tl1 = r.below(2000) as i64 - 1000;
                }
                let rn2 = if t1 == t2 {
                    "=".into()
                } else {
                    c1.name.clone()
                };
                let rn1 = if t1 == t2 {
                    "=".into()
                } else {
                    c2.name.clone()
                };
                let pn1 = if r.chance(8) { p2 + 1 } else { p2 };
                let name = if r.chance(5) {
                    format!("pair:{k}/1")
                } else {
                    format!("p{k}")
                };
                let (seq1, qual1, tags1) = mapped_fields(r, &m1, c1, p1, &rgs);
                let fl1 = [
                    name.clone(),
                    s(f1 as usize),
                    c1.name.clone(),
                    s(p1),
                    mapq.to_string(),
                    cigar_text(&m1.cig),
                    rn1,
                    s(pn1),
                    tl1.to_string(),
                    seq1,
                    qual1,
                ];
                let (cig2, seq2, qual2, tags2) = if unm2 {
                    let n = r.below(60) as usize;
                    let sq: String = (0..n)
                        .map(|_| char::from(b"ACGTN"[r.below(5) as usize]))
                        .collect();
                    let q = qual_of(r, n);
                    (
                        "*".to_string(),
                        if n == 0 { "*".into() } else { sq },
                        q,
                        rand_tags(r, &rgs),
                    )
                } else {
                    let (a, b, t) = mapped_fields(r, &m2, c2, p2, &rgs);
                    (cigar_text(&m2.cig), a, b, t)
                };
                let fl2 = [
                    name,
                    s(f2 as usize),
                    c2.name.clone(),
                    s(p2),
                    if unm2 { "0".into() } else { mapq.to_string() },
                    cig2,
                    rn2,
                    s(p1),
                    tl2.to_string(),
                    seq2,
                    qual2,
                ];
                recs.push((t1, p1, line(&fl1, &tags1)));
                recs.push((t2, p2, line(&fl2, &tags2)));
            }
            78..=88 => {
                // unmapped and unplaced (single or both of a pair)
                let pair = r.chance(40);
                for (i, fl) in (if pair { vec![77u32, 141] } else { vec![4] })
                    .into_iter()
                    .enumerate()
                {
                    let m = if r.chance(5) { 3000 } else { 80 };
                    let n = r.below(m) as usize;
                    let sq: String = (0..n)
                        .map(|_| char::from(b"ACGTNacgt"[r.below(9) as usize]))
                        .collect();
                    let q = qual_of(r, n);
                    let fields = [
                        format!("u{k}"),
                        s((fl | extra(r)) as usize),
                        "*".into(),
                        "0".into(),
                        "0".into(),
                        "*".into(),
                        "*".into(),
                        "0".into(),
                        "0".into(),
                        if n == 0 { "*".into() } else { sq },
                        q,
                    ];
                    let tags = rand_tags(r, &rgs);
                    recs.push((usize::MAX, i, line(&fields, &tags)));
                }
            }
            _ => {
                // unmapped but placed (with a CIGAR at times)
                let pos = rand_pos(r, c1, &mut f);
                let m = mapped_read(r, c1, pos, false);
                let with_cigar = r.chance(40);
                let seq = String::from_utf8_lossy(&m.seq).into_owned();
                let q = qual_of(r, m.seq.len());
                let fields = [
                    format!("w{k}"),
                    s((4 | extra(r)) as usize),
                    c1.name.clone(),
                    s(pos),
                    "0".into(),
                    if with_cigar {
                        cigar_text(&m.cig)
                    } else {
                        "*".into()
                    },
                    "*".into(),
                    "0".into(),
                    "0".into(),
                    seq,
                    q,
                ];
                let tags = rand_tags(r, &rgs);
                recs.push((t1, pos, line(&fields, &tags)));
            }
        }
    }
    f.sorted = r.chance(60);
    if f.sorted {
        recs.sort_by_key(|(t, p, _)| (*t, *p));
    } else {
        // shuffle
        for i in (1..recs.len()).rev() {
            let j = r.below(i as u64 + 1) as usize;
            recs.swap(i, j);
        }
    }
    let mut out = String::new();
    if r.chance(90) {
        out.push_str(match (f.sorted, r.chance(80)) {
            (true, true) => "@HD\tVN:1.6\tSO:coordinate\n",
            (false, true) => "@HD\tVN:1.6\tSO:unsorted\n",
            _ => "@HD\tVN:1.4\n",
        });
    }
    for c in contigs {
        out.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    for g in &rgs {
        out.push_str(&format!("@RG\tID:{g}\tSM:sample{g}\tLB:lib\n"));
    }
    if r.chance(20) {
        out.push_str("@CO\ta comment\n");
    }
    for (_, _, l) in recs {
        out.push_str(&l);
        out.push('\n');
    }
    (out.into_bytes(), f)
}

// ---------------------------------------------------------------- the writer

struct Writer {
    args: Vec<String>,
    stages: Vec<&'static str>,
}

fn writer_args(r: &mut Rng, fa: &str, lzma: bool) -> Writer {
    let mut a: Vec<String> = vec!["view".into(), "-C".into()];
    let mut st = Vec::new();
    if r.chance(50) {
        a.push("--no-PG".into());
    }
    let with_ref = r.chance(93);
    if with_ref {
        if r.chance(80) {
            a.extend(["-T".into(), fa.to_string()]);
        } else {
            a.extend(["--reference".into(), fa.to_string()]);
        }
    } else {
        st.push("write: no reference given");
    }
    let mut o: Vec<String> = Vec::new();
    match r.below(10) {
        0..=1 => o.push("version=2.1".into()),
        2..=4 => o.push("version=3.0".into()),
        5..=8 => o.push("version=3.1".into()),
        _ => {}
    }
    // archive turns use_lzma on when the level is above 7 at the time the profile is applied
    // (cram_io.c:5652-5658), so the level goes first
    let archive_lzma = lzma && r.chance(35);
    if archive_lzma {
        o.push(format!("level={}", 8 + r.below(2)));
        st.push("write: archive above level 7");
    }
    let profile = match r.below(10) {
        _ if archive_lzma => "archive",
        6 => "fast",
        7 => "normal",
        8 => "small",
        9 => "archive",
        _ => "",
    };
    if !profile.is_empty() {
        o.push(profile.into());
        st.push("write: a profile");
    }
    if r.chance(25) {
        let mut l = r.below(10);
        if profile == "archive" && !lzma {
            // archive with a level above 7 turns use_lzma on (cram_io.c:5657)
            l = l.min(7);
        }
        o.push(format!("level={l}"));
    }
    if r.chance(40) {
        let n = if r.chance(30) {
            1 + r.below(5)
        } else {
            1 + r.below(300)
        };
        o.push(format!("seqs_per_slice={n}"));
    }
    if r.chance(15) {
        o.push(format!("bases_per_slice={}", 50 + r.below(20_000)));
    }
    if r.chance(30) {
        o.push(format!("slices_per_container={}", 1 + r.below(4)));
    }
    match r.below(10) {
        0..=1 if with_ref => {
            o.push("embed_ref=1".into());
            st.push("write: embed_ref=1");
        }
        0..=2 => {
            o.push("embed_ref=2".into());
            st.push("write: embed_ref=2");
        }
        3 => o.push("embed_ref=0".into()),
        _ => {}
    }
    if r.chance(10) {
        o.push("no_ref=1".into());
        st.push("write: no_ref=1");
    }
    for (opt, p) in [
        ("use_bzip2", 20),
        ("use_rans", 15),
        ("use_arith", 15),
        ("use_fqz", 15),
        ("use_tok", 15),
        ("store_md", 15),
        ("store_nm", 15),
        ("lossy_names", 15),
        ("multi_seq_per_slice", 15),
        ("ignore_md5", 10),
    ] {
        if r.chance(p) {
            let v = u64::from(!r.chance(15));
            o.push(format!("{opt}={v}"));
            if opt == "lossy_names" && v == 1 {
                st.push("write: lossy_names");
            }
            if opt == "multi_seq_per_slice" && v == 1 {
                st.push("write: multi_seq_per_slice");
            }
        }
    }
    if lzma && !archive_lzma {
        o.push("use_lzma=1".into());
        if r.chance(60) {
            o.push(format!("level={}", 1 + r.below(9)));
        }
    }
    for x in o {
        a.push("--output-fmt-option".into());
        a.push(x);
    }
    a.extend(["-o".into(), "x.cram".into(), "in.sam".into()]);
    Writer {
        args: a,
        stages: st,
    }
}

// ---------------------------------------------------------------- the readers

/// The references a read may name.
struct Fastas<'a> {
    good: Option<&'a str>,
    wrong: Option<&'a str>,
}

/// A random read of `x.cram`; `simple`: SAM or text output only (damaged files, LZMA files,
/// the reference deleted).
fn read_args(
    r: &mut Rng,
    fa: &Fastas<'_>,
    simple: bool,
    st: &mut Vec<&'static str>,
) -> (Vec<String>, Kind) {
    let mut a: Vec<String> = Vec::new();
    let push = |a: &mut Vec<String>, v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
    let cmd = if simple {
        match r.below(20) {
            0..=11 => 0,
            12..=14 => 100,
            15..=17 => 60,
            _ => 68,
        }
    } else {
        r.below(100)
    };
    let kind = match cmd {
        0..=59 | 100 => {
            a.push("view".into());
            let out = if cmd == 100 {
                19
            } else if simple {
                0
            } else {
                r.below(20)
            };
            let kind = match out {
                0..=10 => {
                    match r.below(10) {
                        0..=3 => a.push("-h".into()),
                        4 => a.push("-H".into()),
                        _ => {}
                    }
                    if r.chance(50) {
                        a.push("--no-PG".into());
                    }
                    Kind::Sam
                }
                11..=13 => {
                    push(&mut a, &["-O", "bam", "--no-PG"]);
                    st.push("view: BAM to stdout");
                    Kind::Bin
                }
                14..=15 => {
                    push(&mut a, &["-b", "--no-PG", "-o", "out.bam"]);
                    st.push("view: BAM file");
                    Kind::Bin
                }
                _ => {
                    a.push("-c".into());
                    st.push("view -c");
                    Kind::Text
                }
            };
            let flags = [
                "1", "2", "4", "8", "16", "64", "128", "256", "1024", "2048", "0x900",
            ];
            if r.chance(15) {
                push(&mut a, &["-f", r.pick(&flags)]);
            }
            if r.chance(15) {
                push(&mut a, &["-F", r.pick(&flags)]);
            }
            if r.chance(5) {
                a.extend(["-q".into(), r.below(40).to_string()]);
            }
            if let Some(g) = fa.good
                && r.chance(45)
            {
                match r.below(10) {
                    0..=5 => push(&mut a, &["-T", g]),
                    6..=7 => push(&mut a, &["--reference", g]),
                    _ => a.extend(["--input-fmt-option".into(), format!("reference={g}")]),
                }
                st.push("read: reference given");
            } else if let Some(w) = fa.wrong
                && r.chance(15)
            {
                push(&mut a, &["-T", w]);
                st.push("read: wrong reference");
            }
            if r.chance(15) {
                push(&mut a, &["--input-fmt-option", "decode_md=0"]);
                st.push("read: decode_md=0");
            } else if r.chance(5) {
                push(&mut a, &["--input-fmt-option", "decode_md=1"]);
            }
            if r.chance(15) {
                let v = r.below(0x2000);
                a.push("--input-fmt-option".into());
                a.push(if r.chance(50) {
                    format!("required_fields={v}")
                } else {
                    format!("required_fields=0x{v:x}")
                });
                st.push("read: required_fields");
            }
            if r.chance(5) {
                push(&mut a, &["--input-fmt-option", "ignore_md5=1"]);
            }
            if r.chance(6) {
                push(&mut a, &["--input-fmt-option", "name_prefix=pfx"]);
                st.push("read: name_prefix");
            }
            kind
        }
        60..=67 => {
            a.push("flagstat".into());
            if r.chance(30) {
                push(&mut a, &["-O", "tsv"]);
            }
            st.push("flagstat");
            Kind::Text
        }
        68..=75 => {
            a.push("fastq".into());
            if r.chance(20) {
                a.push("-n".into());
            }
            if r.chance(20) {
                a.push("-t".into());
            }
            if r.chance(15) {
                push(&mut a, &["-T", "RG,BC,XZ"]);
            }
            if let Some(g) = fa.good
                && r.chance(20)
            {
                push(&mut a, &["--reference", g]);
            }
            st.push("fastq");
            Kind::Text
        }
        76..=83 => {
            a.push("stats".into());
            if let Some(g) = fa.good
                && r.chance(30)
            {
                push(&mut a, &["--reference", g]);
            }
            st.push("stats");
            Kind::Stats
        }
        84..=89 => {
            a.push("checksum".into());
            if r.chance(30) {
                a.push("-a".into());
            }
            st.push("checksum");
            Kind::Text
        }
        90..=94 => {
            a.push("depth".into());
            if r.chance(40) {
                a.push("-a".into());
            }
            if let Some(g) = fa.good
                && r.chance(20)
            {
                push(&mut a, &["--reference", g]);
            }
            st.push("depth");
            Kind::Text
        }
        _ => {
            a.push("idxstats".into());
            st.push("idxstats");
            Kind::Text
        }
    };
    a.push("x.cram".into());
    (a, kind)
}

// ---------------------------------------------------------------- the CRAM layout

/// A part of a CRAM file; `crc`: (first byte, end, CRC position) of the CRC32 covering it.
struct Region {
    kind: &'static str,
    start: usize,
    end: usize,
    crc: Option<(usize, usize, usize)>,
}

fn get_itf8(d: &[u8], p: &mut usize) -> Option<i64> {
    let b0 = *d.get(*p)?;
    let n = match b0 {
        0..=0x7f => 1,
        0x80..=0xbf => 2,
        0xc0..=0xdf => 3,
        0xe0..=0xef => 4,
        _ => 5,
    };
    let b = d.get(*p..*p + n)?;
    let v: u32 = match n {
        1 => u32::from(b0),
        2 => (u32::from(b0 & 0x3f) << 8) | u32::from(b[1]),
        3 => (u32::from(b0 & 0x1f) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]),
        4 => {
            (u32::from(b0 & 0x0f) << 24)
                | (u32::from(b[1]) << 16)
                | (u32::from(b[2]) << 8)
                | u32::from(b[3])
        }
        _ => {
            (u32::from(b0 & 0x0f) << 28)
                | (u32::from(b[1]) << 20)
                | (u32::from(b[2]) << 12)
                | (u32::from(b[3]) << 4)
                | u32::from(b[4] & 0x0f)
        }
    };
    *p += n;
    Some(i64::from(v as i32))
}

fn get_ltf8(d: &[u8], p: &mut usize) -> Option<i64> {
    let b0 = *d.get(*p)?;
    let n = b0.leading_ones() as usize;
    let b = d.get(*p..=*p + n)?;
    let mut v: u64 = if n >= 7 {
        0
    } else {
        u64::from(b0 & (0x7f >> n))
    };
    for &x in &b[1..] {
        v = (v << 8) | u64::from(x);
    }
    *p += n + 1;
    Some(v as i64)
}

/// The parts of a CRAM file as far as they parse: (major version, parts, container starts).
fn layout(d: &[u8]) -> Option<(u8, Vec<Region>, Vec<usize>)> {
    if d.len() < 26 || &d[..4] != b"CRAM" {
        return None;
    }
    let major = d[4];
    let mut rg = vec![Region {
        kind: "file-def",
        start: 0,
        end: 26,
        crc: None,
    }];
    let mut starts = Vec::new();
    let mut p = 26;
    let mut ci = 0;
    while p + 4 <= d.len() {
        let cs = p;
        starts.push(cs);
        let len = i32::from_le_bytes(d[p..p + 4].try_into().ok()?);
        p += 4;
        let ref_id = get_itf8(d, &mut p)?;
        let start = get_itf8(d, &mut p)?;
        let _span = get_itf8(d, &mut p)?;
        let nrec = get_itf8(d, &mut p)?;
        if major > 1 {
            get_ltf8(d, &mut p)?;
            get_ltf8(d, &mut p)?;
        }
        let _nblk = get_itf8(d, &mut p)?;
        let nland = get_itf8(d, &mut p)?;
        for _ in 0..nland.clamp(0, 10_000) {
            get_itf8(d, &mut p)?;
        }
        let kind = if ci == 0 {
            "hdr-cont"
        } else if nrec == 0 && ref_id == -1 && start == 0x0045_4f46 {
            "eof-cont"
        } else {
            "data-cont"
        };
        let crc_pos = p;
        if major >= 3 {
            p += 4;
            rg.push(Region {
                kind,
                start: cs,
                end: crc_pos,
                crc: Some((cs, crc_pos, crc_pos)),
            });
            rg.push(Region {
                kind: "cont-crc",
                start: crc_pos,
                end: crc_pos + 4,
                crc: None,
            });
        } else {
            rg.push(Region {
                kind,
                start: cs,
                end: crc_pos,
                crc: None,
            });
        }
        let end = p.checked_add(usize::try_from(len).ok()?)?;
        if end > d.len() {
            return Some((major, rg, starts));
        }
        let mut q = p;
        while q + 2 <= end {
            let bs = q;
            let ctype = d[q + 1];
            q += 2;
            get_itf8(d, &mut q)?;
            let csize = usize::try_from(get_itf8(d, &mut q)?).ok()?;
            get_itf8(d, &mut q)?;
            let ds = q;
            let de = ds.checked_add(csize)?;
            if de > end {
                break;
            }
            q = de;
            let crc = if major >= 3 {
                let cp = q;
                q += 4;
                Some((bs, de, cp))
            } else {
                None
            };
            rg.push(Region {
                kind: "blk-hdr",
                start: bs,
                end: ds,
                crc,
            });
            rg.push(Region {
                kind: match ctype {
                    0 => "file-header",
                    1 => "comp-header",
                    2 => "slice-header",
                    4 => "external",
                    5 => "core",
                    _ => "other-block",
                },
                start: ds,
                end: de,
                crc,
            });
            if let Some((_, _, cp)) = crc {
                rg.push(Region {
                    kind: "blk-crc",
                    start: cp,
                    end: cp + 4,
                    crc: None,
                });
            }
        }
        p = end;
        ci += 1;
    }
    Some((major, rg, starts))
}

/// The number of data containers and the most slices one of them holds.
fn shape(d: &[u8]) -> (usize, usize) {
    let Some((_, rg, _)) = layout(d) else {
        return (0, 0);
    };
    let (mut n, mut most, mut cur) = (0, 0, 0);
    for x in &rg {
        match x.kind {
            "data-cont" => {
                n += 1;
                cur = 0;
            }
            "slice-header" => {
                cur += 1;
                most = most.max(cur);
            }
            _ => {}
        }
    }
    (n, most)
}

/// A damaged copy of `d`: (bytes, group, part, CRC recomputed).
fn damage(r: &mut Rng, d: &[u8]) -> (Vec<u8>, &'static str, &'static str, bool) {
    let mut v = d.to_vec();
    let Some((major, rg, starts)) = layout(d) else {
        let at = r.below(v.len() as u64) as usize;
        v[at] ^= 1 << r.below(8);
        return (v, "dmg data", "unparsed", false);
    };
    if r.chance(20) {
        let cut = match r.below(3) {
            0 if starts.len() > 1 => (starts[starts.len() - 1], "no EOF container"),
            1 => {
                let b: Vec<usize> = rg.iter().map(|x| x.start).filter(|&s| s > 0).collect();
                (b[r.below(b.len() as u64) as usize], "at a boundary")
            }
            _ => (1 + r.below(v.len() as u64 - 1) as usize, "anywhere"),
        };
        v.truncate(cut.0);
        return (v, "dmg truncate", cut.1, false);
    }
    let want = r.pick(&[
        "file-def",
        "hdr-cont",
        "data-cont",
        "data-cont",
        "eof-cont",
        "cont-crc",
        "blk-hdr",
        "blk-hdr",
        "blk-crc",
        "file-header",
        "comp-header",
        "comp-header",
        "slice-header",
        "slice-header",
        "core",
        "core",
        "external",
        "external",
        "external",
    ]);
    let cands: Vec<&Region> = rg
        .iter()
        .filter(|x| x.kind == want && x.end > x.start && x.end <= v.len())
        .collect();
    let reg = if cands.is_empty() {
        let all: Vec<&Region> = rg
            .iter()
            .filter(|x| x.end > x.start && x.end <= v.len())
            .collect();
        all[r.below(all.len() as u64) as usize]
    } else {
        cands[r.below(cands.len() as u64) as usize]
    };
    let at = reg.start + r.below((reg.end - reg.start) as u64) as usize;
    v[at] ^= 1 << r.below(8);
    if r.chance(20) {
        let at2 = reg.start + r.below((reg.end - reg.start) as u64) as usize;
        v[at2] = r.next() as u8;
    }
    let mut fixed = false;
    if major >= 3
        && r.chance(65)
        && let Some((s, e, cp)) = reg.crc
    {
        let c = crc32(&v[s..e]);
        v[cp..cp + 4].copy_from_slice(&c.to_le_bytes());
        fixed = true;
    }
    let group = match reg.kind {
        "file-header" | "comp-header" | "slice-header" | "core" | "external" | "other-block" => {
            "dmg data"
        }
        _ => "dmg headers",
    };
    (v, group, reg.kind, fixed)
}

// ---------------------------------------------------------------- one case

fn one_case(c: &mut Check, r: &mut Rng, base: &Path, bgzip: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let contigs = rand_contigs(r);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &contigs)).expect("ref.fa");
    let fa_name = if r.chance(25) {
        make(bgzip, &make_dir, &["-i", "-k", "-f", "ref.fa"]);
        make(&reference, &make_dir, &["faidx", "ref.fa.gz"]);
        c.hit("fasta bgzipped");
        "ref.fa.gz"
    } else {
        make(&reference, &make_dir, &["faidx", "ref.fa"]);
        "ref.fa"
    };
    let fa = make_dir.join(fa_name).to_string_lossy().into_owned();
    let wrong = if r.chance(15) {
        std::fs::write(make_dir.join("wrong.fa"), wrong_fasta(&contigs)).expect("wrong.fa");
        make(&reference, &make_dir, &["faidx", "wrong.fa"]);
        Some(make_dir.join("wrong.fa").to_string_lossy().into_owned())
    } else {
        None
    };
    let (sam, sf) = rand_sam(r, &contigs);
    std::fs::write(make_dir.join("in.sam"), &sam).expect("in.sam");
    for (on, st) in [
        (sf.pairs, "sam: pairs"),
        (sf.long, "sam: long reads"),
        (!sf.sorted, "sam: unsorted"),
        (sf.empty || sf.header_only, "sam: empty or header only"),
        (sf.past_end, "sam: reads past the contig end"),
    ] {
        if on {
            c.hit(st);
        }
    }
    let lzma = r.chance(15);
    let w = writer_args(r, &fa, lzma);
    // the writer's arguments, for a kept case
    let _ = std::fs::write(make_dir.join("write.txt"), w.args.join(" "));
    let wo = run_env(&reference, &make_dir, &w.args, 300);
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("{:?}: network safety (writer): {e}", w.args));
        return;
    }
    let Some(wo) = wo else {
        c.fail(format!("{:?}: the writer did not end", w.args));
        return;
    };
    if wo.0 != 0 {
        c.hit("write refused by the reference");
        let e = show(&wo.2);
        println!(
            "writer refused: {}",
            e.lines()
                .last()
                .unwrap_or("")
                .chars()
                .take(200)
                .collect::<String>()
        );
        return;
    }
    c.hit("write ok");
    for &s in &w.stages {
        c.hit(s);
    }
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    match (cram.get(5), cram.get(4)) {
        (Some(0), Some(3)) => c.hit("write: v3.0"),
        (Some(1), Some(3)) => c.hit("write: v3.1"),
        (_, Some(2)) => c.hit("write: v2.1"),
        _ => {}
    }
    let (ncont, nslice) = shape(&cram);
    if ncont >= 2 {
        c.hit("cram: several containers");
    }
    if nslice >= 2 {
        c.hit("cram: several slices in a container");
    }
    if lzma {
        c.hit("write: use_lzma");
    }
    if blocks(&cram).iter().any(|b| b.method == 3) {
        c.hit("cram: LZMA blocks");
    }
    let fastas = Fastas {
        good: Some(&fa),
        wrong: wrong.as_deref(),
    };
    let nreads = 2 + r.below(3);
    for k in 0..nreads {
        let mut st = Vec::new();
        let (args, kind) = read_args(r, &fastas, false, &mut st);
        let rc = ReadCase {
            cram: &cram,
            args,
            kind,
            damaged: false,
            unsorted: !sf.sorted,
        };
        if read_case(c, &base.join(format!("rd{k}")), &rc) {
            for s in st {
                c.hit(s);
            }
        }
    }
    if r.chance(45) {
        for k in 0..=r.below(3) {
            let (bad, group, part, fixed) = damage(r, &cram);
            let mut st = Vec::new();
            let (args, kind) = read_args(r, &fastas, true, &mut st);
            let rc = ReadCase {
                cram: &bad,
                args,
                kind,
                damaged: true,
                unsorted: !sf.sorted,
            };
            let dir = base.join(format!("dmg{k}"));
            let _ = std::fs::create_dir_all(&dir);
            let _ = std::fs::write(dir.join("what.txt"), format!("{group} {part} {fixed}"));
            if read_case(c, &dir, &rc) {
                c.hit(group);
                if fixed {
                    c.hit("dmg crc recomputed");
                }
                if group == "dmg truncate" && part == "no EOF container" {
                    c.hit("dmg EOF container dropped");
                }
            }
        }
    }
    if r.chance(12) {
        for n in [
            "ref.fa",
            "ref.fa.fai",
            "ref.fa.gz",
            "ref.fa.gz.fai",
            "ref.fa.gz.gzi",
        ] {
            let _ = std::fs::remove_file(make_dir.join(n));
        }
        let gone = Fastas {
            good: None,
            wrong: wrong.as_deref(),
        };
        let mut st = Vec::new();
        let (args, kind) = read_args(r, &gone, true, &mut st);
        let rc = ReadCase {
            cram: &cram,
            args,
            kind,
            damaged: false,
            unsorted: !sf.sorted,
        };
        if read_case(c, &base.join("gone"), &rc) {
            c.hit("reference deleted");
        }
    }
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("network safety (make): {e}"));
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn cram_reading_matches_the_reference() {
    let mut c = Check::new();
    let bgzip = c
        .reference
        .with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(bgzip.is_file(), "{} not found", bgzip.display());
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c4b_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        one_case(&mut c, &mut r, &base, &bgzip);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&base);
        } else {
            kept(&base);
        }
    }
    // the expected counts follow the probabilities above; `ok` is the share of writes the
    // reference accepts
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    let pct = |p: u64| by_chance(ok * p / 100);
    c.finish(
        "differential_cram_read",
        seed,
        &[
            ("write ok", by_chance(n * 70 / 100)),
            ("read same", by_chance(ok * 250 / 100)),
            ("write: v2.1", pct(20)),
            ("write: v3.0", pct(40)),
            ("write: v3.1", pct(40)),
            ("write: a profile", pct(40)),
            ("write: embed_ref=2", pct(10)),
            ("write: no_ref=1", pct(10)),
            ("write: lossy_names", pct(12)),
            ("cram: several containers", pct(15)),
            ("cram: several slices in a container", pct(15)),
            ("read: reference given", pct(80)),
            ("read: decode_md=0", pct(27)),
            ("read: required_fields", pct(27)),
            ("view: BAM to stdout", pct(27)),
            ("flagstat", pct(24)),
            ("fastq", pct(24)),
            ("stats", pct(24)),
            ("checksum", pct(18)),
            ("dmg headers", pct(34)),
            ("dmg data", pct(38)),
            ("dmg truncate", pct(18)),
            ("dmg crc recomputed", pct(30)),
            ("reference deleted", pct(12)),
            ("write: use_lzma", pct(15)),
            ("fasta bgzipped", by_chance(n * 25 / 100)),
            ("sam: pairs", by_chance(n * 70 / 100)),
        ],
    );
}

// ---------------------------------------------------------------- LZMA blocks (7c-6)

/// The xz test writer of `opaqs-hts`; it reads `crc32`, `crc64` and `sha256` from this
/// crate's root.
#[allow(dead_code, clippy::pedantic)]
#[path = "../../opaqs-hts/src/codecs/xz/testwriter.rs"]
mod xzw;

/// A block of a CRAM file and the container around it, as far as a splice needs them.
struct Blk {
    major: u8,
    /// container start, where its landmark count starts, its landmarks
    cont: usize,
    nland_at: usize,
    land: Vec<i64>,
    /// container data start and length
    data: usize,
    len: usize,
    /// block start, the end of its content ID, its data and the data's end
    start: usize,
    id_end: usize,
    body: usize,
    end: usize,
    method: u8,
    uncomp: i64,
}

/// (end of the content ID, data start, data end, declared size) of the block at `q`.
fn block_at(d: &[u8], q: usize, end: usize) -> Option<(usize, usize, usize, i64)> {
    let mut q = q + 2;
    get_itf8(d, &mut q)?;
    let id_end = q;
    let comp = usize::try_from(get_itf8(d, &mut q)?).ok()?;
    let uncomp = get_itf8(d, &mut q)?;
    let bend = q.checked_add(comp)?;
    (bend <= end).then_some((id_end, q, bend, uncomp))
}

/// Every block of a CRAM 2.1/3.x file, as far as it parses.
fn blocks(d: &[u8]) -> Vec<Blk> {
    fn walk(d: &[u8], out: &mut Vec<Blk>) -> Option<()> {
        if d.len() < 26 || &d[..4] != b"CRAM" {
            return None;
        }
        let major = d[4];
        let mut p = 26;
        while p + 4 <= d.len() {
            let cont = p;
            let len = usize::try_from(i32::from_le_bytes(d[p..p + 4].try_into().ok()?)).ok()?;
            p += 4;
            for _ in 0..4 {
                get_itf8(d, &mut p)?;
            }
            if major > 1 {
                get_ltf8(d, &mut p)?;
                get_ltf8(d, &mut p)?;
            }
            get_itf8(d, &mut p)?;
            let nland_at = p;
            let n = get_itf8(d, &mut p)?;
            let mut land = Vec::new();
            for _ in 0..n.clamp(0, 10_000) {
                land.push(get_itf8(d, &mut p)?);
            }
            if major >= 3 {
                p += 4;
            }
            let data = p;
            let end = data.checked_add(len)?;
            if end > d.len() {
                return None;
            }
            let mut q = data;
            while q + 2 <= end {
                let Some((id_end, body, bend, uncomp)) = block_at(d, q, end) else {
                    break;
                };
                out.push(Blk {
                    major,
                    cont,
                    nland_at,
                    land: land.clone(),
                    data,
                    len,
                    start: q,
                    id_end,
                    body,
                    end: bend,
                    method: d[q],
                    uncomp,
                });
                q = bend + if major >= 3 { 4 } else { 0 };
            }
            p = end;
        }
        Some(())
    }
    let mut v = Vec::new();
    let _ = walk(d, &mut v);
    v
}

/// `itf8_put`.
fn put_itf8(v: i64) -> Vec<u8> {
    let u = v as i32 as u32;
    if u < 0x80 {
        vec![u as u8]
    } else if u < 0x4000 {
        vec![(u >> 8) as u8 | 0x80, u as u8]
    } else if u < 0x20_0000 {
        vec![(u >> 16) as u8 | 0xC0, (u >> 8) as u8, u as u8]
    } else if u < 0x1000_0000 {
        vec![
            (u >> 24) as u8 | 0xE0,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]
    } else {
        vec![
            0xF0 | (u >> 28) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            u as u8 & 0x0F,
        ]
    }
}

/// `d` with block `b` replaced by one of method `method` holding `data` (declared size
/// `uncomp`); the container's length, landmarks and CRC32 and the block's CRC32 made
/// right, so the file is sound everywhere but in that block's data.
fn splice(d: &[u8], b: &Blk, method: u8, data: &[u8], uncomp: i64) -> Vec<u8> {
    let v3 = b.major >= 3;
    let mut nb = vec![method, d[b.start + 1]];
    nb.extend_from_slice(&d[b.start + 2..b.id_end]);
    nb.extend(put_itf8(data.len() as i64));
    nb.extend(put_itf8(uncomp));
    nb.extend_from_slice(data);
    if v3 {
        let c = crc32(&nb);
        nb.extend(c.to_le_bytes());
    }
    let old_end = b.end + if v3 { 4 } else { 0 };
    let delta = nb.len() as i64 - (old_end - b.start) as i64;
    let at = (b.start - b.data) as i64;
    let mut h = ((b.len as i64 + delta) as i32).to_le_bytes().to_vec();
    h.extend_from_slice(&d[b.cont + 4..b.nland_at]);
    h.extend(put_itf8(b.land.len() as i64));
    for &l in &b.land {
        h.extend(put_itf8(if l > at { l + delta } else { l }));
    }
    if v3 {
        let c = crc32(&h);
        h.extend(c.to_le_bytes());
    }
    [
        &d[..b.cont],
        &h[..],
        &d[b.data..b.start],
        &nb[..],
        &d[old_end..],
    ]
    .concat()
}

/// The data of block `b` when the test can recover it (raw, gzip and LZMA blocks).
fn block_data(d: &[u8], b: &Blk) -> Option<Vec<u8>> {
    let body = &d[b.body..b.end];
    let want = usize::try_from(b.uncomp).ok()?;
    let v = match b.method {
        0 => body.to_vec(),
        1 => {
            let mut v = Vec::new();
            flate2::read::MultiGzDecoder::new(body)
                .read_to_end(&mut v)
                .ok()?;
            v
        }
        3 => opaqs_hts::codecs::xz_decompress(body, want).ok()?,
        _ => return None,
    };
    (want > 0 && v.len() == want).then_some(v)
}

/// The content id of the EXTERNAL block the compression header block `b` gives the data
/// series `key`.
fn external_id(d: &[u8], b: &Blk, key: [u8; 2]) -> i64 {
    let h = block_data(d, b).expect("a raw compression header");
    // KEY, encoding 1 (EXTERNAL), size, id
    let at = (0..h.len() - 4)
        .find(|&i| h[i..i + 2] == key && h[i + 2] == 1)
        .expect("the series is EXTERNAL");
    get_itf8(&h, &mut (at + 4)).expect("the id")
}

/// The mate-unmapped flag of an attached pair is set again from the mate's record when BF
/// does not hold it (cram_decode.c:2223-2226). htslib's writer stores the flags whole
/// (cram_encode.c:3319), so no file it wrote gets there; a writer that leaves the bit to the
/// reader, as the specification allows, does. Here: a mapped read with its unmapped mate
/// (TLEN as C wants it before it attaches a pair, cram_encode.c:3787-3841; its decoder makes
/// it 0), written by the reference at level 0, the bit cleared in the BF block (its CRC32
/// made right again). Both programs give the flag back.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn a_mate_unmapped_flag_left_out_is_set_again() {
    let c = Check::new();
    let tmp = tmpdir("p7mate_");
    let dir = tmp.path();
    let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n\
               p\t73\tc1\t10\t30\t8M\t=\t10\t8\tACGTACGT\tIIIIIIII\n\
               p\t133\tc1\t10\t0\t*\t=\t10\t-8\tTTGCATGC\tIIIIIIII\n";
    std::fs::write(dir.join("in.sam"), sam).expect("in.sam");
    for version in ["3.0", "3.1"] {
        let fmt = format!("cram,version={version},level=0,no_ref=1");
        let w = ["view", "--no-PG", "-O", &fmt, "-o", "w.cram", "in.sam"];
        make(&c.reference, dir, &w);
        let d = std::fs::read(dir.join("w.cram")).expect("w.cram");
        let bs = blocks(&d);
        let comp = bs.iter().find(|b| d[b.start + 1] == 1).expect("header");
        let id = external_id(&d, comp, *b"BF");
        let bf = bs
            .iter()
            .find(|b| d[b.start + 1] == 4 && get_itf8(&d, &mut (b.start + 2)) == Some(id))
            .expect("the BF block");
        let mut flags = block_data(&d, bf).expect("a raw BF block");
        // 73 in one byte, 133 in two
        assert_eq!(flags, [73, 0x80, 133], "version {version}");
        flags[0] &= !8;
        let uncomp = flags.len() as i64;
        let odd = splice(&d, bf, 0, &flags, uncomp);
        assert_ne!(odd, d);
        let args: Vec<String> = ["view", "--no-PG", "x.cram"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        let mut runs = Vec::new();
        for (exe, side) in [(&c.reference, "r"), (&c.ours, "o")] {
            let o = run_side(exe, &dir.join(side), &odd, &args, 60)
                .expect("network safety")
                .expect("the run ends");
            runs.push(o);
        }
        if let Err(e) = same(&runs[0], &runs[1], &args, Kind::Sam, &mut false) {
            panic!("version {version}: {e}");
        }
        let text = show(&runs[1].0.1);
        assert!(
            runs[1].0.0 == 0 && text.starts_with("p\t73\tc1\t10\t30\t8M\t=\t10\t0\t"),
            "version {version}: {text}"
        );
    }
}

/// A random LZMA2 plan for `n` bytes: chunk kinds and sizes, properties, the window.
fn rand_plan(r: &mut Rng, n: usize) -> xzw::Plan {
    use xzw::ChunkKind::{Lzma, Stored};
    if r.chance(15) {
        return xzw::Plan::stored();
    }
    let window = [4096usize, 6000, 1 << 16, 1 << 20][r.below(4) as usize];
    let mut p = xzw::Plan::lzma(window);
    let lc = r.below(5) as u32;
    p.props = (lc, r.below(u64::from(5 - lc)) as u32, r.below(5) as u32);
    if r.chance(30) {
        let lc2 = r.below(5) as u32;
        p.props2 = Some((lc2, r.below(u64::from(5 - lc2)) as u32, r.below(5) as u32));
    }
    p.matches = !r.chance(5);
    if r.chance(60) {
        let sizes = [1usize, 7, 100, 1000, n / 3 + 1, 1 << 15];
        p.chunks = (0..=r.below(6))
            .map(|k| {
                // a first chunk without a dictionary reset, or an LZMA chunk without new
                // properties after one, is a chunk order liblzma refuses
                let kind = match r.below(if k == 0 { 10 } else { 6 }) {
                    0..=4 if k == 0 => Lzma { control: 0xE0 },
                    5..=7 if k == 0 => Stored { reset_dict: true },
                    8 if k == 0 => Lzma { control: 0xC0 },
                    _ if k == 0 => Stored { reset_dict: false },
                    0 => Lzma { control: 0x80 },
                    1 => Lzma { control: 0xA0 },
                    2 => Lzma { control: 0xC0 },
                    3 => Lzma { control: 0xE0 },
                    4 => Stored { reset_dict: false },
                    _ => Stored { reset_dict: true },
                };
                (kind, sizes[r.below(sizes.len() as u64) as usize])
            })
            .collect();
    }
    p
}

/// Whether liblzma takes the chunk sequence `xzw::lzma2` makes of `n` bytes with `p`
/// (lzma2_decoder.c 74-140: the first chunk resets the dictionary; after a dictionary reset
/// an LZMA chunk must set new properties).
fn plan_valid(p: &xzw::Plan, n: usize) -> bool {
    let (mut i, mut k, mut need_props) = (0usize, 0usize, true);
    while i < n {
        let (kind, size) = p.chunks[k.min(p.chunks.len() - 1)];
        match kind {
            xzw::ChunkKind::Stored { reset_dict } => {
                if k == 0 && !reset_dict {
                    return false;
                }
                need_props |= reset_dict;
                i += size.clamp(1, 1 << 16);
            }
            xzw::ChunkKind::Lzma { control } => {
                if (k == 0 && control < 0xE0) || (control < 0xC0 && need_props) {
                    return false;
                }
                if control >= 0xC0 {
                    need_props = false;
                }
                i += size.clamp(1, 1 << 15);
            }
        }
        k += 1;
    }
    true
}

/// A BCJ or Delta filter chain to put in front of LZMA2 (up to three filters).
fn rand_pre(r: &mut Rng) -> Vec<xzw::FilterSpec> {
    let mut v = Vec::new();
    for _ in 0..=r.below(3) {
        if r.chance(40) {
            v.push((3, vec![r.next() as u8]));
            continue;
        }
        let id = 4 + r.below(8);
        let align: u32 = match id {
            4 => 1,
            6 => 16,
            8 | 0x0B => 2,
            _ => 4,
        };
        if r.chance(50) {
            v.push((
                id,
                ((r.next() as u32) / align * align).to_le_bytes().to_vec(),
            ));
        } else {
            v.push((id, Vec::new()));
        }
    }
    v
}

/// What a splice puts in the block.
struct Craft {
    xz: Vec<u8>,
    /// the size the CRAM block declares
    uncomp: i64,
    what: &'static str,
    /// the stream may decode to other bytes of the right size (D4 refusals allowed)
    damaged: bool,
    unsupported_check: bool,
}

/// An xz stream for `raw`, valid or damaged in one of the ways the module docs list.
fn craft(r: &mut Rng, raw: &[u8]) -> Craft {
    const ODD_CHECKS: [u8; 10] = [2, 3, 5, 6, 7, 8, 9, 11, 13, 15];
    let n = raw.len();
    let check = if r.chance(15) {
        ODD_CHECKS[r.below(10) as usize]
    } else {
        [0u8, 1, 4, 10][r.below(4) as usize]
    };
    let mut hs = xzw::HeaderSpec {
        comp_size: r.chance(30),
        uncomp_size: r.chance(30),
        padding: if r.chance(15) {
            1 + r.below(8) as usize
        } else {
            0
        },
    };
    let pre = if r.chance(40) {
        rand_pre(r)
    } else {
        Vec::new()
    };
    let plan = rand_plan(r, n);
    let mut d = raw.to_vec();
    for (id, p) in &pre {
        d = if *id == 3 {
            xzw::delta_encode(usize::from(p[0]) + 1, &d)
        } else {
            let start = p
                .get(..4)
                .map_or(0, |b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]));
            xzw::bcj_encode(*id, start, &d)
        };
    }
    let mut payload = xzw::lzma2(&d, &plan);
    let kind = r.below(16);
    let mut what = match (pre.is_empty(), plan_valid(&plan, d.len())) {
        (_, false) => "damage: LZMA2 chunk order",
        (true, true) => "splice: LZMA2 alone",
        (false, true) => "splice: filters in front",
    };
    let mut prop = xzw::dict_prop(plan.window as u32);
    if kind == 0 {
        // within the memory limit of preset 9 up to 64 MiB alone, past it above
        prop = 20 + r.below(21) as u8;
        what = "splice: big dictionary";
    }
    let mut filters = pre;
    filters.push((0x21, vec![prop]));
    let mut raw_h = raw.to_vec();
    let mut damaged = false;
    match kind {
        1 => {
            raw_h.push(0);
            hs.uncomp_size = true;
            what = "damage: Block Header size";
        }
        2 => {
            payload[0] = 3 + r.below(0x7D) as u8;
            what = "damage: reserved LZMA2 control";
        }
        _ => {}
    }
    let blk = xzw::block(&filters, &hs, check, &raw_h, &payload);
    let blen = blk.0.len();
    let mut s = if kind == 3 {
        let mut rec = (blk.1, blk.2);
        if r.chance(50) {
            rec.0 += 1 + r.below(4);
        } else {
            rec.1 = rec.1.wrapping_add(1 + r.below(4));
        }
        let x = xzw::index(&[rec]);
        what = "damage: index";
        [
            xzw::stream_header(check),
            blk.0,
            x.clone(),
            xzw::stream_footer(check, x.len()),
        ]
        .concat()
    } else {
        xzw::stream(check, &[blk])
    };
    let mut uncomp = n as i64;
    match kind {
        4 => {
            for _ in 0..=r.below(3) {
                let at = r.below(s.len() as u64) as usize;
                s[at] ^= 1 << r.below(8);
            }
            what = "damage: bit flip";
            damaged = true;
        }
        5 => {
            s.truncate(r.below(s.len() as u64) as usize);
            what = "damage: truncated";
        }
        6 if check != 0 => {
            let size = opaqs_hts::codecs::xz::check_size(check);
            let at = 12 + blen - 1 - r.below(size as u64) as usize;
            s[at] ^= 1 << r.below(8);
            what = "damage: wrong check";
        }
        7 => {
            let second = xzw::stream(
                1,
                &[xzw::block(
                    &[(0x21, vec![0])],
                    &hs,
                    1,
                    b"x",
                    &[1, 0, 0, b'x', 0],
                )],
            );
            match r.below(4) {
                0 => s.extend(std::iter::repeat_n(0u8, 4 * (1 + r.below(3) as usize))),
                1 => s.extend(std::iter::repeat_n(0u8, 1 + r.below(7) as usize)),
                2 => s.extend((0..=r.below(40)).map(|_| r.next() as u8)),
                _ => s.extend(second),
            }
            what = "splice: trailing bytes";
        }
        8 => {
            uncomp += if r.chance(50) { 1 } else { -1 };
            what = "damage: CRAM size off by one";
        }
        9 => {
            // a byte of the Block Header changed, its CRC32 made right
            let hlen = (usize::from(s[12]) + 1) * 4;
            let at = 13 + r.below(hlen as u64 - 5) as usize;
            s[at] ^= 1 << r.below(8);
            let c = crc32(&s[12..12 + hlen - 4]);
            s[12 + hlen - 4..12 + hlen].copy_from_slice(&c.to_le_bytes());
            what = "damage: Block Header with a right CRC";
            damaged = true;
        }
        10 => {
            // another check ID in the Stream Header, its CRC32 made right
            s[7] = r.below(16) as u8;
            let c = crc32(&s[6..8]);
            s[8..12].copy_from_slice(&c.to_le_bytes());
            what = "damage: Stream Header check ID";
        }
        _ => {}
    }
    Craft {
        xz: s,
        uncomp,
        what,
        damaged,
        unsupported_check: !opaqs_hts::codecs::xz::check_is_supported(check),
    }
}

/// What the port's decoder says of a spliced stream (htslib's outcome, as the reads agree).
fn verdict(xz: &[u8], uncomp: i64) -> &'static str {
    use opaqs_hts::codecs::XzError;
    let want = usize::try_from(uncomp).unwrap_or(0);
    match opaqs_hts::codecs::xz_decompress(xz, want) {
        Ok(v) if v.len() == want => "xz: decoded",
        Ok(_) | Err(XzError::Longer(_)) => "xz: another size (no message)",
        Err(XzError::Run(e)) => match e.code() {
            6 => "xz: error 6 (memory limit)",
            8 => "xz: error 8 (options)",
            9 => "xz: error 9 (data)",
            _ => "xz: another error",
        },
        Err(XzError::Finish(_)) => "xz: error at the finish",
    }
}

fn lzma_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let contigs = rand_contigs(r);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &contigs)).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let fa = make_dir.join("ref.fa").to_string_lossy().into_owned();
    let (sam, sf) = rand_sam(r, &contigs);
    std::fs::write(make_dir.join("in.sam"), &sam).expect("in.sam");
    let w = writer_args(r, &fa, true);
    let _ = std::fs::write(make_dir.join("write.txt"), w.args.join(" "));
    let wo = run_env(&reference, &make_dir, &w.args, 300);
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("{:?}: network safety (writer): {e}", w.args));
        return;
    }
    let Some(wo) = wo else {
        c.fail(format!("{:?}: the writer did not end", w.args));
        return;
    };
    if wo.0 != 0 {
        c.hit("write refused by the reference");
        return;
    }
    c.hit("write ok");
    for &s in &w.stages {
        c.hit(s);
    }
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    let bl = blocks(&cram);
    let nlz = bl.iter().filter(|b| b.method == 3).count();
    if nlz > 0 {
        c.hit("cram: LZMA blocks");
    }
    let fastas = Fastas {
        good: Some(&fa),
        wrong: None,
    };
    // (a) the file as the reference wrote it
    for k in 0..2 {
        let mut st = Vec::new();
        let (args, kind) = read_args(r, &fastas, false, &mut st);
        let rc = ReadCase {
            cram: &cram,
            args,
            kind,
            damaged: false,
            unsorted: !sf.sorted,
        };
        if read_case(c, &base.join(format!("rd{k}")), &rc) && nlz > 0 {
            c.hit("written LZMA blocks read same");
        }
    }
    // (b) blocks replaced by crafted xz streams
    let cands: Vec<(usize, Vec<u8>)> = bl
        .iter()
        .enumerate()
        .filter_map(|(i, b)| block_data(&cram, b).map(|v| (i, v)))
        .collect();
    if cands.is_empty() {
        c.hit("splice: no material");
        return;
    }
    for k in 0..3 {
        let (i, raw) = &cands[r.below(cands.len() as u64) as usize];
        let b = &bl[*i];
        let cr = craft(r, raw);
        let spliced = splice(&cram, b, 3, &cr.xz, cr.uncomp);
        let v = verdict(&cr.xz, cr.uncomp);
        let mut st = Vec::new();
        let (args, kind) = read_args(r, &fastas, true, &mut st);
        let rc = ReadCase {
            cram: &spliced,
            args,
            kind,
            damaged: cr.damaged,
            unsorted: !sf.sorted,
        };
        let dir = base.join(format!("sp{k}"));
        let _ = std::fs::create_dir_all(&dir);
        let _ = std::fs::write(dir.join("what.txt"), format!("{} {v} block {i}", cr.what));
        let _ = std::fs::write(dir.join("stream.xz"), &cr.xz);
        if read_case(c, &dir, &rc) {
            c.hit(cr.what);
            c.hit(v);
            c.hit(match cram[b.start + 1] {
                4 | 5 => "splice into: a data block",
                _ => "splice into: a header block",
            });
            if cr.unsupported_check {
                c.hit("splice: a check liblzma does not know");
            }
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn lzma_blocks_match_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c6_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        lzma_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    // three splices a case, each one of 16 kinds
    let kind = |k: u64| by_chance(ok * 3 * k / 16);
    c.finish(
        "lzma_blocks_match_the_reference",
        seed,
        &[
            ("write ok", by_chance(n * 70 / 100)),
            ("write: archive above level 7", by_chance(ok * 30 / 100)),
            ("cram: LZMA blocks", by_chance(ok * 10 / 100)),
            ("written LZMA blocks read same", by_chance(ok * 15 / 100)),
            ("splice: LZMA2 alone", kind(2)),
            ("splice: filters in front", kind(1)),
            ("damage: LZMA2 chunk order", kind(1) / 4),
            ("splice: big dictionary", kind(1)),
            ("damage: Block Header size", kind(1) / 2),
            ("damage: reserved LZMA2 control", kind(1) / 2),
            ("damage: index", kind(1) / 2),
            ("damage: bit flip", kind(1) / 2),
            ("damage: truncated", kind(1) / 2),
            ("damage: wrong check", kind(1) / 3),
            ("splice: trailing bytes", kind(1) / 2),
            ("damage: CRAM size off by one", kind(1) / 2),
            ("damage: Block Header with a right CRC", kind(1) / 2),
            ("damage: Stream Header check ID", kind(1) / 2),
            ("splice: a check liblzma does not know", kind(1) / 2),
            ("xz: decoded", kind(5)),
            ("xz: error 9 (data)", kind(3)),
            ("xz: error 6 (memory limit)", kind(1) / 4),
            ("xz: another size (no message)", kind(1) / 2),
            ("splice into: a data block", kind(4)),
        ],
    );
}
