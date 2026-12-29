//! Differential test through the built EXE, against samtools 1.25: CRAM indexes
//! and region queries, the reference lookup by `@SQ M5` (`REF_PATH`, `REF_CACHE`), and text
//! input wrapped in xz, bzip2 and other compressions.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe and bgzip.exe 1.25>`, optionally
//! `OPAQS_BZIP2=<a bzip2 executable>` (the bzip2 cases), `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_cram_index -- --ignored --nocapture`.
//!
//! `cram_regions_match_the_reference`: a random FASTA and a coordinate-sorted SAM (several
//! references, references without reads, unmapped reads placed and unplaced, pairs,
//! secondary and supplementary reads, every CIGAR operation, reads past the end of their
//! contig); the CRAM the reference writes of it (2.1, 3.0, 3.1, small slices and
//! containers, several references in a slice, `embed_ref` 1 and 2, `no_ref`, codecs) and
//! the `.crai` its own `samtools index` makes. Then runs of both programs, each in its own
//! folder: `view` with regions (`-M`, `--region-file`, `-L`, `-c`, `-h`), `depth`,
//! `mpileup`, `coverage`, `bedcov`, `stats`, `merge -R`/`-L`, `consensus -r` and
//! `--regions-file`, `reference -r` (and `-e`), `samples -i`, `idxstats`; `merge` and
//! `mpileup` sometimes of the file twice (two readers, one reference table:
//! `CRAM_OPT_SHARED_REF`); regions of every
//! form (whole contig, `*`, `.`, unknown names, open ends, reversed, 0, huge, commas); the
//! index found, missing, given by `-X` or `##idx##`, or damaged (numbers changed or not
//! numbers, lines deleted, doubled, swapped, reversed or cut, `refid` out of range, offsets
//! of 0 or into a container, garbage, CR LF, empty; plain text, gzip'd, or its gzip bytes
//! flipped); the CRAM cut short (EOF container dropped, cut at a container or inside one).
//!
//! `reference_lookup_matches_the_reference`: CRAMs whose `UR` file is gone (or kept) read
//! with `REF_PATH` and `REF_CACHE` naming local folders of the run, never anything remote:
//! `URL=` elements with `%s` patterns, plain folders, `URL=file:` relative ones, missing
//! folders, empty elements, `./`, `|` prefixes, patterns naming a folder; the files there
//! right, wrong or missing; the cache unset, empty, holding the right or a wrong file, or a
//! folder where the file goes; one or two runs in the same folder (the second meets what
//! the first cached); `view`, `fastq`, `depth`, `flagstat`, and `merge` of the file twice
//! (the second reader uses what the first looked up). Compared also: every file and folder
//! the runs leave, with contents and the read-only flag.
//!
//! `compressed_text_matches_the_reference`: SAM, BAM, CRAM, FASTA, FASTQ, VCF, empty files
//! and junk, wrapped in xz (the test writer of `opaqs-hts`: every check, stored or LZMA
//! chunks, sizes in the Block Header or not; damaged, cut, trailing bytes, two streams),
//! bzip2 (`OPAQS_BZIP2`; damaged, cut, empty), BGZF, a zstd or lz4 magic number, or nothing,
//! read by `view`, `flagstat`, `quickcheck`, `fastq`, `stats`, `head`, `depth`, `sort`,
//! `collate`, `idxstats`, `faidx`, `dict`, `fqidx`, `import`.
//!
//! `shared_references_match_the_reference` (seed `OPAQS_DIFF_SEED`, `OPAQS_DIFF_ITERS / 10`
//! cases, at least 5): a sorted SAM with one read past the end of its last contig, written
//! one read a slice, so a slice starts past the end of its reference (a reader loading a
//! portion of the reference fails there, a shared one loads whole sequences); `merge` of the
//! file twice, then with the UR target removed `mpileup -f` of it once and twice (only the
//! first input gets the FASTA, the second decodes through the shared table). Self-checks on
//! the reference: without `-f` it fails, with one input it fails on that slice.
//!
//! `reference_region_ends_match_the_reference` (fixed input): three reads a slice each at
//! 10, 100 and 200, `embed_ref=1`; `reference -r` (`-e` and MD mode) with regions ending
//! where a slice starts, which C still takes (reference.c:214).
//!
//! `crai_building_matches_the_reference`: CRAMs the reference writes (2.1, 3.0,
//! 3.1, the profiles, small slices and containers, several references in a slice, one read
//! a slice for a `.crai` over one 64 KiB block, unmapped reads only, no reads, the reads
//! out of order), as written, cut short, with a byte flipped (anywhere, or in a container
//! header) or junk after the end; `samtools index` of it by both programs (plain, `-o`,
//! `-o -`, `-@`, `-b`/`-c`/`-m`, the legacy output operand, `-M`, an index that cannot be
//! opened). The `.crai` (zlib 1.4's gzip stream, BGZF gzip mode) compared byte for byte,
//! stdout and stderr as everywhere here. `-o x.cram x.cram`: the port refuses (ledger D17,
//! proposed in the 7c-7 notes), its input untouched; the reference writes its index over
//! the CRAM.
//!
//! Network safety: in every test but the lookup one every run (and every run making an
//! input) has `REF_PATH` and `REF_CACHE` naming empty folders of its own run folder,
//! asserted empty after the run; in the lookup test every element names a folder of the run,
//! and `RAWDATA` is removed from the environment.
//!
//! Compared for every run: exit status, stdout, the whole stderr (CR LF as LF, the Windows
//! strerror wordings as glibc's, D5) and every file the run made. Mapped by name:
//! * `pg-normalised` (D2): `@PG` lines without `VN:`/`CL:`, the port's name as samtools';
//! * `d5-nan`: a NaN is `nan` in the Windows build, `-nan` on Linux (default build; the
//!   model build of `stats` and `reference` prints `nan`, its `coverage` stays `-nan`);
//! * `d17: no index of a damaged CRAM` (D17): `index` of a CRAM with a container header that is
//!   damaged or cut: a short `.crai` and exit 0 in C, an error and no index here; accepted when
//!   this file's own reading of the header agrees ([`index_of_damage_refused`]).
//! * `d4-refused` (D4): the port refuses (exit status not 0, "; refused" on stderr, its
//!   stdout a prefix of the reference's, or the reference crashed) where C reads outside a
//!   buffer; also `samples -i` on an index the port refuses: the same output with its
//!   index column "N" where C's is "Y";
//! * `d4-coverage-negative-tid`: `coverage -r .` / `-r *` write
//!   `stats[-3]` / `stats[-2]` in C and the reference died of the heap damage; the port
//!   writes nothing there, its stdout starts with the reference's;
//! * `d4-depth-no-header` (D4): `depth` of a file whose header fails: C tests the array, not
//!   the header (bam2depth.c, `header == NULL`) and goes on; the port prints the message the
//!   code means and stops;
//! * `w32-tmp-left`: the Windows reference leaves its read-only `.tmp_` cache file when the
//!   rename fails (cram_io.c:2900-2906: `unlink` of a 0444 file fails on Windows); the port
//!   removes it as on Linux;
//! * `file-uri-wording` (D5): `URL=file:relative` fails with EPROTONOSUPPORT, "Unknown error"
//!   in the Windows C runtime, "Protocol not supported" in glibc; `eprotonosupport-wording`
//!   is the same errno left over and printed by a later `perror` or `strerror` line (both
//!   programs leave it, only the wording differs, so the line must match the port's).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::too_many_arguments,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::many_single_char_names,
    clippy::similar_names
)]

mod diff_harness;

use diff_harness::{
    Check, LongOpt, Out, Rng, by_chance, compare_stderr, crlf_to_lf, iters, kept, seed, threads,
};
use opaqs_hts::codecs::xz::{crc32, crc64, sha256};
use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// The xz test writer of `opaqs-hts`; it reads `crc32`, `crc64` and `sha256` from this
/// crate's root.
#[allow(dead_code, clippy::pedantic)]
#[path = "../../opaqs-hts/src/codecs/xz/testwriter.rs"]
mod xzw;

/// What a run left in its folder: the path (with `/`) to the contents and read-only flag of
/// a file, `None` for a folder.
type Files = BTreeMap<String, Option<(Vec<u8>, bool)>>;

/// No getopt translation: every option given here is valid.
fn no_table(_: &str) -> Option<Vec<LongOpt>> {
    None
}

fn show(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

fn contains(h: &[u8], n: &[u8]) -> bool {
    h.windows(n.len()).any(|w| w == n)
}

fn replace_all(v: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if !from.is_empty() && v[i..].starts_with(from) {
            o.extend_from_slice(to);
            i += from.len();
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    // inside the build tree, not the user's %TEMP%
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp")
}

/// A path with `/` only, as the runs are given it.
fn slash(p: &Path) -> String {
    p.to_string_lossy().replace('\\', "/")
}

/// Removes a folder, read-only files (the cache files htslib writes) included.
fn wipe(dir: &Path) {
    #[allow(clippy::permissions_set_readonly_false)]
    fn writable(p: &Path) {
        for e in std::fs::read_dir(p).into_iter().flatten().flatten() {
            let path = e.path();
            if path.is_dir() {
                writable(&path);
            } else if let Ok(m) = std::fs::metadata(&path) {
                let mut perm = m.permissions();
                if perm.readonly() {
                    perm.set_readonly(false);
                    let _ = std::fs::set_permissions(&path, perm);
                }
            }
        }
    }
    if dir.exists() {
        writable(dir);
        let _ = std::fs::remove_dir_all(dir);
    }
}

// ---------------------------------------------------------------- running

/// `REF_PATH` and `REF_CACHE` of a run.
enum Refs {
    /// The empty folders `refpath` and `refcache` of the run folder (made here; the run
    /// fails when anything appears there).
    Empty,
    /// These values.
    Set(String, String),
}

/// A run in `dir` under a time limit in seconds: `None` when it was reached.
fn run_env(exe: &Path, dir: &Path, args: &[String], limit: u64, refs: &Refs) -> Option<Out> {
    let once = |args: &[&str], t| run_env_once(exe, dir, args, limit, refs, t);
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    threads::twice(exe, Some(dir), &a, &once)
}

fn run_env_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    limit: u64,
    refs: &Refs,
    threads: Option<u32>,
) -> Option<Out> {
    let (rp, rc) = match refs {
        Refs::Empty => {
            std::fs::create_dir_all(dir.join("refpath")).expect("refpath");
            std::fs::create_dir_all(dir.join("refcache")).expect("refcache");
            (
                slash(&dir.join("refpath")),
                format!("{}/%2s/%2s/%s", slash(&dir.join("refcache"))),
            )
        }
        Refs::Set(p, c) => (p.clone(), c.clone()),
    };
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env("REF_PATH", rp)
        .env("REF_CACHE", rc)
        .env("TMPDIR", dir)
        .env_remove("RAWDATA")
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

/// A program making an input in `dir` (it must succeed).
fn make(exe: &Path, dir: &Path, args: &[&str]) -> Out {
    let a: Vec<String> = args.iter().map(|s| (*s).to_string()).collect();
    let o = run_env(exe, dir, &a, 300, &Refs::Empty).expect("an input maker did not end");
    assert_eq!(o.0, 0, "{args:?}: {}", show(&o.2));
    if let Err(e) = ref_dirs_empty(dir) {
        panic!("{args:?}: network safety: {e}");
    }
    o
}

/// The files and folders under `dir`, but the top-level names in `skip`.
fn tree(dir: &Path, skip: &[&str]) -> Files {
    fn walk(p: &Path, rel: &str, skip: &[&str], out: &mut Files) {
        for e in std::fs::read_dir(p).into_iter().flatten().flatten() {
            let n = e.file_name().to_string_lossy().into_owned();
            if rel.is_empty() && skip.contains(&n.as_str()) {
                continue;
            }
            let r = if rel.is_empty() {
                n
            } else {
                format!("{rel}/{n}")
            };
            let path = e.path();
            if path.is_dir() {
                out.insert(r.clone(), None);
                walk(&path, &r, skip, out);
            } else {
                let ro = std::fs::metadata(&path).is_ok_and(|m| m.permissions().readonly());
                out.insert(r, Some((std::fs::read(&path).unwrap_or_default(), ro)));
            }
        }
    }
    let mut out = Files::new();
    walk(dir, "", skip, &mut out);
    out
}

/// One program's run in a fresh folder holding `inputs`, with empty reference folders: the
/// run and what it left there.
fn run_side(
    exe: &Path,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    limit: u64,
) -> Result<Option<(Out, Files)>, String> {
    wipe(dir);
    std::fs::create_dir_all(dir).expect("side dir");
    for (n, d) in inputs {
        std::fs::write(dir.join(n), d).expect("input");
    }
    let o = run_env(exe, dir, args, limit, &Refs::Empty);
    ref_dirs_empty(dir)?;
    let Some(o) = o else {
        return Ok(None);
    };
    let mut skip: Vec<&str> = inputs.iter().map(|(n, _)| n.as_str()).collect();
    skip.extend(["refpath", "refcache"]);
    Ok(Some((o, tree(dir, &skip))))
}

// ---------------------------------------------------------------- comparing

/// What a run prints on stdout.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    /// SAM text (`@PG` lines normalised, D2)
    Sam,
    /// binary
    Bin,
    /// other text
    Text,
    /// text with numbers that may be NaN (D5): `stats`, whose model build prints `nan`
    Stats,
    /// `coverage`'s text: its NaN is glibc's `-nan` in both builds (D5)
    Coverage,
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

/// The reference's NaN as the port prints it: `-nan` as on Linux (D5), unless `win_nan`
/// (the model build of `stats` and `reference` prints the Windows `nan`).
fn fix_ref_nan(v: &[u8], nan: &mut bool, win_nan: bool) -> Vec<u8> {
    if win_nan {
        return v.to_vec();
    }
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(b"nan")
            && (i == 0 || matches!(v[i - 1], b'\t' | b' ' | b'\n'))
            && v.get(i + 3)
                .is_none_or(|c| matches!(c, b'\t' | b'\n' | b'%' | b' ' | b'x'))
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

fn norm_out(v: &[u8], kind: Kind, ours: bool, nan: &mut bool) -> Vec<u8> {
    match kind {
        Kind::Sam => pg_normalise(v, ours),
        Kind::Stats if !ours => fix_ref_nan(v, nan, cfg!(feature = "model-win32-long")),
        Kind::Coverage if !ours => fix_ref_nan(v, nan, false),
        _ => v.to_vec(),
    }
}

/// The reference's stderr: CR LF as LF, glibc's wording of an errno of 0 and of
/// EPROTONOSUPPORT after a `file:` URL (D5).
fn fix_ref_err(v: &[u8], ours: &[u8], maps: &mut Vec<&'static str>) -> Vec<u8> {
    const UNKNOWN: &[u8] = b": Unknown error";
    let s = crlf_to_lf(v);
    let ours = crlf_to_lf(ours);
    let mut o = Vec::with_capacity(s.len());
    for l in s.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        let eproto = body.strip_suffix(UNKNOWN).map(|h| {
            let mut t = h.to_vec();
            t.extend_from_slice(b": Protocol not supported");
            t
        });
        if let Some(h) = body.strip_suffix(b": No error") {
            o.extend_from_slice(h);
            o.extend_from_slice(b": Success");
        } else if body.starts_with(b"[W::find_file_url] Failed to open reference \"file:")
            && eproto.is_some()
        {
            o.extend_from_slice(&eproto.unwrap_or_default());
            maps.push("file-uri-wording");
        } else if let Some(t) = eproto.filter(|t| {
            ours.split(|&c| c == b'\n')
                .any(|x| x.strip_suffix(b"\r").unwrap_or(x) == t.as_slice())
        }) {
            o.extend_from_slice(&t);
            maps.push("eprotonosupport-wording");
        } else {
            o.extend_from_slice(body);
        }
        o.extend_from_slice(&l[body.len()..]);
    }
    o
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

/// The reference ended by a crash (an NTSTATUS code or `abort`).
fn crashed(code: i32) -> bool {
    code < 0 || code == 3
}

/// The plain comparison of two runs (the mappings that need no judgement applied).
fn compare(
    r: &(Out, Files),
    o: &(Out, Files),
    args: &[String],
    kind: Kind,
    maps: &mut Vec<&'static str>,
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
    let mut nan = false;
    let (ro, oo) = (
        norm_out(rout, kind, false, &mut nan),
        norm_out(oout, kind, true, &mut nan),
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
    if nan {
        maps.push("d5-nan");
    }
    // `reference`'s "coverage nan%" on stderr (D5)
    let mut enan = false;
    let rerr = fix_ref_nan(
        &fix_ref_err(rerr, oerr, maps),
        &mut enan,
        cfg!(feature = "model-win32-long"),
    );
    if enan {
        maps.push("d5-nan");
    }
    // ledger D4: the port says why it goes no further at a container header with a negative
    // length (an index that points into the middle of the file finds one); both have failed
    let negative = |l: &&[u8]| {
        l.starts_with(b"[E::cram_next_slice] Container header with a negative length (")
            && l.ends_with(b"): the file is damaged\n")
    };
    let lines = || oerr.split_inclusive(|&b| b == b'\n');
    if *oc != 0 && lines().any(|l| negative(&l)) {
        maps.push("d4-negative-container-length");
        let rest: Vec<&[u8]> = lines().filter(|l| !negative(l)).collect();
        compare_stderr(&rerr, &rest.concat(), &a, no_table)?;
    } else {
        compare_stderr(&rerr, oerr, &a, no_table)?;
    }
    let mut rf = rf.clone();
    let left: Vec<String> = rf
        .iter()
        .filter(|(k, v)| {
            !of.contains_key(*k) && k.contains(".tmp_") && matches!(v, Some((_, true)))
        })
        .map(|(k, _)| k.clone())
        .collect();
    for k in left {
        rf.remove(&k);
        maps.push("w32-tmp-left");
    }
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("files left {rk:?} vs {ok:?}"));
    }
    for (n, rd) in &rf {
        match (rd, &of[n]) {
            (Some((a, ra)), Some((b, rb))) if a != b || ra != rb => {
                return Err(format!(
                    "file {n} differs: {} (read-only {ra} vs {rb})",
                    byte_diff(a, b)
                ));
            }
            _ => {}
        }
    }
    Ok(())
}

/// How a pair of runs compares: the mapping rules used, or the difference.
fn judge(
    r: &(Out, Files),
    o: &(Out, Files),
    args: &[String],
    kind: Kind,
) -> Result<Vec<&'static str>, String> {
    let mut maps = Vec::new();
    let plain = compare(r, o, args, kind, &mut maps);
    let Err(e) = plain else {
        return Ok(maps);
    };
    let ((rc, rout, _), _) = r;
    let ((oc, oout, oerr), _) = o;
    if *oc != 0 && contains(oerr, b"; refused") {
        let mut nan = false;
        let ro = norm_out(rout, kind, false, &mut nan);
        let oo = norm_out(oout, kind, true, &mut nan);
        if crashed(*rc) || ro.starts_with(&oo) {
            let why = show(oerr);
            let why = why.lines().find(|l| l.contains("; refused")).unwrap_or("");
            println!("d4-refused {args:?}: {why}");
            return Ok(vec!["d4-refused"]);
        }
        return Err(format!(
            "the port refused and its stdout is no prefix of the reference's: {e}"
        ));
    }
    // ledger D17 (ad): `reference -e` fails at a container header that does not read, where C
    // takes it for the end of the file, prints what it has and ends with exit 0
    if args.first().is_some_and(|a| a == "reference")
        && args.iter().any(|a| a == "-e")
        && (*rc, *oc != 0) == (0, true)
    {
        const CUT: &str = "A container header does not read: the file is damaged or cut short";
        let ours = show(oerr);
        let before: String = ours
            .split_inclusive('\n')
            .take_while(|l| !l.contains(CUT))
            .collect();
        let mut nan = false;
        let ro = norm_out(rout, kind, false, &mut nan);
        let oo = norm_out(oout, kind, true, &mut nan);
        if ours.contains(CUT)
            && show(&crlf_to_lf(&r.0.2)).starts_with(&before)
            && ro.starts_with(&oo)
        {
            return Ok(vec!["d17-damage-is-not-the-end"]);
        }
    }
    // `coverage -r .` / `-r *` write stats[-3] / stats[-2] (coverage.c:554, phase 4 notes,
    // D4 item 9): the reference may die of the heap damage (0xC0000374) after or before its
    // output; the port writes nothing for a negative tid
    if args.first().is_some_and(|a| a == "coverage")
        && args
            .windows(2)
            .any(|w| w[0] == "-r" && (w[1] == "*" || w[1] == "."))
        && crashed(*rc)
        && *oc == 0
    {
        let mut nan = false;
        let ro = norm_out(rout, kind, false, &mut nan);
        let oo = norm_out(oout, kind, true, &mut nan);
        if oo.starts_with(&ro) {
            return Ok(vec!["d4-coverage-negative-tid"]);
        }
    }
    // `samples -i` only asks whether the index loads: one the port refuses (D4) is "N"
    if args.first().is_some_and(|a| a == "samples")
        && *oc == *rc
        && contains(oerr, b"undefined behaviour here); refused")
    {
        let yn = |v: &[u8]| -> Vec<String> {
            show(&crlf_to_lf(v))
                .lines()
                .map(|l| {
                    let mut f: Vec<&str> = l.split('\t').collect();
                    if f.len() > 2 && (f[2] == "Y" || f[2] == "N") {
                        f[2] = "?";
                    }
                    f.join("\t")
                })
                .collect()
        };
        if yn(rout) == yn(oout) {
            let why = show(oerr);
            let why = why.lines().find(|l| l.contains("; refused")).unwrap_or("");
            println!("d4-refused {args:?}: {why}");
            return Ok(vec!["d4-refused"]);
        }
    }
    if args.first().is_some_and(|a| a == "depth")
        && *oc == 1
        && contains(oerr, b"Failed to read header for \"")
    {
        return Ok(vec!["d4-depth-no-header"]);
    }
    let (r2, o2, mut used) = blank_known(r, o, args);
    if !used.is_empty() && compare(&r2, &o2, args, kind, &mut used).is_ok() {
        return Ok(used);
    }
    Err(e)
}

/// Both runs with the values C prints from memory it never set, or from a global other code
/// changed, blanked on stderr (when both sides have the line):
/// * `d4-unset-tid-after-failed-read`: "retrieval of region #N failed" after a failed read
///   of a single-region CRAM iterator (always read-rest: sam.c `cram_itr_query`), or of the
///   read-rest part of a multi-region one after `*` or `.` (hts.c `hts_itr_multi_cram`,
///   `HTS_IDX_NOCOOR` / `HTS_IDX_START`): `hts_itr_next` / `hts_itr_multi_next`
///   copy the `int tid` the failed `readrec` never wrote (hts.c:4462-4466 and its single
///   twin); C prints what its stack held (often the tid of the read before), the port 0
/// * `stale-errno-short-ref-read`: `perror("bgzf_read() on reference file")` after a short
///   reference read (cram_io.c, `load_ref_portion`) prints the process-wide errno, which the
///   calling command's own aux lookups change between reads in C (`bam_aux_get` misses and
///   the end of `bam_aux_next` set ENOENT: stats' barcode tags, `sam_prob_realn`'s BQ/ZQ,
///   `checksum`'s aux walk); the port's reader models only its own calls (proposed ledger
///   item, 7c-5 notes).
fn blank_known(
    r: &(Out, Files),
    o: &(Out, Files),
    args: &[String],
) -> ((Out, Files), (Out, Files), Vec<&'static str>) {
    const EACCES: &[u8] = b": Permission denied\n";
    let single = !args
        .iter()
        .any(|a| matches!(a.as_str(), "-M" | "--region-file" | "-P"))
        || args.iter().any(|a| a == "*" || a == ".");
    let mut used = Vec::new();
    let rl: Vec<Vec<u8>> = crlf_to_lf(&r.0.2)
        .split_inclusive(|&c| c == b'\n')
        .map(<[u8]>::to_vec)
        .collect();
    let ol: Vec<Vec<u8>> =
        o.0.2
            .split_inclusive(|&c| c == b'\n')
            .map(<[u8]>::to_vec)
            .collect();
    let blank = |l: &[u8]| -> Option<(Vec<u8>, &'static str)> {
        const ERRNO: &[u8] = b"bgzf_read() on reference file: ";
        const TID: &[u8] = b": retrieval of region #";
        if l.starts_with(ERRNO) {
            let mut v = ERRNO.to_vec();
            v.extend_from_slice(b"?\n");
            return Some((v, "stale-errno-short-ref-read"));
        }
        if single
            && let Some(p) = l.windows(TID.len()).position(|w| w == TID)
            && l.ends_with(b" failed\n")
        {
            let mut v = l[..p + TID.len()].to_vec();
            v.extend_from_slice(b"? failed\n");
            return Some((v, "d4-unset-tid-after-failed-read"));
        }
        None
    };
    // `w32-tmp-left-errno`: after the Windows reference failed to unlink its read-only tmp
    // file, its global errno is EACCES where Linux (and the port) keep the failed rename's
    let tmp_left = r
        .1
        .iter()
        .any(|(k, v)| !o.1.contains_key(k) && k.contains(".tmp_") && matches!(v, Some((_, true))));
    let (mut rb, mut ob) = (Vec::new(), Vec::new());
    for k in 0..rl.len().max(ol.len()) {
        if let (Some(a), Some(b)) = (rl.get(k), ol.get(k))
            && tmp_left
            && a != b
            && a.ends_with(EACCES)
            && b.starts_with(&a[..a.len() - EACCES.len()])
            && b[a.len() - EACCES.len()..].starts_with(b": ")
        {
            let head = &a[..a.len() - EACCES.len()];
            rb.extend_from_slice(head);
            rb.extend_from_slice(b": ?\n");
            ob.extend_from_slice(head);
            ob.extend_from_slice(b": ?\n");
            used.push("w32-tmp-left-errno");
            continue;
        }
        match (rl.get(k), ol.get(k)) {
            (Some(a), Some(b)) => match (blank(a), blank(b)) {
                (Some((x, m)), Some((y, n))) if m == n => {
                    if a != b {
                        used.push(m);
                    }
                    rb.extend_from_slice(&x);
                    ob.extend_from_slice(&y);
                }
                _ => {
                    rb.extend_from_slice(a);
                    ob.extend_from_slice(b);
                }
            },
            (Some(a), None) => rb.extend_from_slice(a),
            (None, Some(b)) => ob.extend_from_slice(b),
            (None, None) => {}
        }
    }
    let r2 = ((r.0.0, r.0.1.clone(), rb), r.1.clone());
    let o2 = ((o.0.0, o.0.1.clone(), ob), o.1.clone());
    (r2, o2, used)
}

/// The three sums of the `CHK` line and the number of sequences of a `stats` report.
fn stats_sums(v: &[u8]) -> Option<[u32; 4]> {
    let t = show(v);
    let chk = t.lines().find(|l| l.starts_with("CHK\t"))?;
    let mut n = chk
        .split('\t')
        .skip(1)
        .map(|x| u32::from_str_radix(x.trim_end(), 16));
    let raw = t
        .lines()
        .find(|l| l.starts_with("SN\traw total sequences:\t"))?;
    let raw = raw.split('\t').nth(2)?.parse().ok()?;
    Some([n.next()?.ok()?, n.next()?.ok()?, n.next()?.ok()?, raw])
}

/// Ledger D17 (ah): the region `.` is the whole file, and `stats FILE '*'` counts the reads
/// without a place; samtools 1.25 reads them and then writes nothing, or zeros. Ours must be what
/// the reference gives without the region; for `*` its sums must be the reference's for the other
/// regions and for a file of the unplaced reads, added up.
fn whole_file_region(
    c: &Check,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    kind: Kind,
    r: &(Out, Files),
    o: &(Out, Files),
) -> Option<&'static str> {
    let cmd = args.first()?.as_str();
    let run = |a: &[String], d: &str| {
        run_side(&c.reference, &dir.join(d), inputs, a, 960)
            .ok()
            .flatten()
    };
    if ["depth", "mpileup", "coverage", "consensus", "reference"].contains(&cmd) {
        let i = args.windows(2).position(|w| w[0] == "-r" && w[1] == ".")?;
        let mut w = run(&[&args[..i], &args[i + 2..]].concat(), "w")?;
        // several inputs: with a region each file is read to its end by itself, so the messages
        // of one file about its end stand together
        let mut o = o.clone();
        if args.iter().filter(|a| a.starts_with("x.cram")).count() > 1 {
            for e in [&mut w.0.2, &mut o.0.2] {
                let mut l: Vec<Vec<u8>> = e
                    .split_inclusive(|&b| b == b'\n')
                    .map(<[u8]>::to_vec)
                    .collect();
                l.sort();
                *e = l.concat();
            }
        }
        return judge(&w, &o, args, kind)
            .is_ok()
            .then_some("d17-region-dot");
    }
    if cmd != "stats" {
        return None;
    }
    let file = args.iter().find(|a| a.starts_with("x.cram"))?;
    if args.iter().any(|a| a == ".") {
        let w = run(&["stats".to_string(), "x.cram".to_string()], "w")?;
        // (the command line stands in the report)
        let body = |v: &[u8]| {
            let t = show(&crlf_to_lf(v));
            let l: Vec<&str> = t
                .lines()
                .filter(|l| !l.starts_with("# The command"))
                .collect();
            l.join("\n")
        };
        let same = w.0.0 == o.0.0 && body(&w.0.1) == body(&o.0.1);
        return same.then_some("d17-region-dot");
    }
    let star = args.iter().any(|a| a == "*");
    let x = args.iter().any(|a| a == "-X");
    let mut v = vec!["view", "-b", "--no-PG", "-o", "u.bam"];
    v.extend(x.then_some("-X"));
    v.push(file);
    v.extend(x.then_some("alt.crai"));
    v.push("*");
    let v: Vec<String> = v.iter().map(ToString::to_string).collect();
    let u = run(&v, "u").filter(|_| star && r.0.0 == 0 && o.0.0 == 0)?;
    let bam = u.1.get("u.bam")?.as_ref()?.0.clone();
    let s = ["stats".to_string(), "u.bam".to_string()];
    let ins = [("u.bam".to_string(), bam)];
    let s = run_side(&c.reference, &dir.join("us"), &ins, &s, 960)
        .ok()
        .flatten()?;
    let (a, b, ours) = (
        stats_sums(&r.0.1)?,
        stats_sums(&s.0.1)?,
        stats_sums(&o.0.1)?,
    );
    (0..4)
        .all(|i| a[i].wrapping_add(b[i]) == ours[i])
        .then_some("d17-stats-unplaced")
}

/// Ledger D17 (aq): `dict` refuses what it cannot read to the end: here a file that is no text
/// (compressed in a way `gzread` does not know) or whose gzip data is damaged.
fn dict_of_no_text(inputs: &[(String, Vec<u8>)], args: &[String], r: &Out, o: &Out) -> bool {
    use std::io::Read as _;
    let said = show(&o.2).ends_with("truncated or damaged, the dictionary is incomplete\n");
    if args.first().is_none_or(|a| a != "dict") || (r.0, o.0) != (0, 1) || !said {
        return false;
    }
    let data = &inputs[0].1;
    let mut text = Vec::new();
    let mut z = flate2::read::MultiGzDecoder::new(&data[..]);
    if !data.starts_with(&[31, 139]) {
        text.clone_from(data);
    } else if z.read_to_end(&mut text).is_err() {
        return true;
    }
    text.iter()
        .any(|b| !b.is_ascii_graphic() && !b.is_ascii_whitespace())
}

/// Both programs' runs on the same inputs, judged; `false` when they differ (reported).
fn pair(
    c: &mut Check,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    kind: Kind,
    what: &str,
) -> bool {
    pair_runs(c, dir, inputs, args, kind, what).0
}

/// [`pair`], and the reference's run (exit status, stdout, stderr) when both runs ended.
fn pair_runs(
    c: &mut Check,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    kind: Kind,
    what: &str,
) -> (bool, Option<Out>) {
    let reference = c.reference.clone();
    let ours = c.ours.clone();
    let r = run_side(&reference, &dir.join("r"), inputs, args, 120);
    let o = run_side(&ours, &dir.join("o"), inputs, args, 120);
    let (r, o) = match (r, o) {
        (Err(e), _) | (_, Err(e)) => {
            c.fail(format!("{what} {args:?}: network safety: {e}"));
            return (false, None);
        }
        (Ok(r), Ok(o)) => (r, o),
    };
    let (Some(r), Some(o)) = (r, o) else {
        c.fail(format!("{what} {args:?}: a run did not end"));
        return (false, None);
    };
    // each side's own folder (`dict`'s UR, messages naming a full path) as `@`
    let own = |x: (Out, Files), d: &Path| -> (Out, Files) {
        let ((code, so, se), f) = x;
        let back = d.to_string_lossy().into_owned();
        let fwd = slash(d);
        let n =
            |v: &[u8]| replace_all(&replace_all(v, back.as_bytes(), b"@"), fwd.as_bytes(), b"@");
        ((code, n(&so), n(&se)), f)
    };
    let r = own(r, &dir.join("r"));
    let o = own(o, &dir.join("o"));
    let same = match judge(&r, &o, args, kind) {
        Ok(maps) => {
            for m in maps {
                c.hit(m);
            }
            true
        }
        Err(_) if what == "crai" && index_of_damage_refused(&inputs[0].1, &r, &o) => {
            c.hit("d17: no index of a damaged CRAM");
            true
        }
        Err(_) if dict_of_no_text(inputs, args, &r.0, &o.0) => {
            c.hit("d17-dict-of-a-damaged-file");
            true
        }
        Err(e) => {
            if let Some(stage) = whole_file_region(c, dir, inputs, args, kind, &r, &o) {
                c.hit(stage);
                return (true, Some(r.0));
            }
            let _ = std::fs::write(dir.join("args.txt"), format!("{what}\n{args:?}\n"));
            c.fail(format!("{what} {args:?}: {e}"));
            false
        }
    };
    (same, Some(r.0))
}

/// Ledger D17: the reference takes a container header that does not read for the end of the
/// file and writes a short `.crai`, exit 0; the port says at which offset, exits 1 and leaves
/// no index. True when that is the whole difference: the header at the offset the port names
/// does not parse, is cut or has a wrong CRC32 (this file's own reading of the CRAM), the
/// port's stderr is the reference's and then its own lines, its stdout the same, and every
/// file it leaves is one the reference wrote, fewer of them.
fn index_of_damage_refused(cram: &[u8], r: &(Out, Files), o: &(Out, Files)) -> bool {
    let ((rc, rout, rerr), rf) = r;
    let ((oc, oout, oerr), of) = o;
    let err = show(oerr);
    let off = err
        .split_once("[E::cram_index_build] The container header at offset ")
        .and_then(|(_, s)| s.split_once(" is damaged or cut short: no index is made"))
        .and_then(|(n, _)| n.parse::<usize>().ok());
    let Some(off) = off.filter(|&n| n < cram.len()) else {
        return false;
    };
    let damaged = match container_fields(cram, off, cram[4]) {
        None => true,
        Some((_, Some(at))) => cram[at..at + 4] != crc32(&cram[off..at]).to_le_bytes(),
        Some((_, None)) => false,
    };
    damaged
        && (*rc, *oc) == (0, 1)
        && rout == oout
        && err.starts_with(&show(&fix_ref_err(rerr, oerr, &mut Vec::new())))
        && of.iter().all(|(n, d)| rf.get(n) == Some(d))
        && (rf.is_empty() || of.len() < rf.len())
}

// ---------------------------------------------------------------- the FASTA and the SAM

struct Contig {
    name: String,
    /// as written in the FASTA (case kept)
    seq: Vec<u8>,
    /// upper case, for the reads
    up: Vec<u8>,
}

fn rand_contigs(r: &mut Rng, max: u64, big: bool) -> Vec<Contig> {
    let names = ["chr1", "c2", "contig_3", "M", "x.y", "chrUn_6", "7"];
    let n = 1 + r.below(max) as usize;
    (0..n)
        .map(|i| {
            let len = match r.below(20) {
                0 => 1 + r.below(30),
                1..=13 => 50 + r.below(4000),
                14..=17 => 4000 + r.below(16_000),
                _ if big => 20_000 + r.below(60_000),
                _ => 50 + r.below(4000),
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
            Contig {
                name: names[i].to_string(),
                seq,
                up,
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

fn rand_cigar(r: &mut Rng, n_ops: bool) -> Vec<(u8, usize)> {
    let mut ops = Vec::new();
    if r.chance(10) {
        ops.push((b'H', 1 + r.below(5) as usize));
    }
    if r.chance(20) {
        ops.push((b'S', 1 + r.below(8) as usize));
    }
    for i in 0..=r.below(5) {
        let op = if i == 0 {
            b"MM=X"[r.below(4) as usize]
        } else if n_ops {
            b"MMMIDNP=X"[r.below(9) as usize]
        } else {
            b"MMMIDDP=X"[r.below(9) as usize]
        };
        let l = match op {
            b'M' | b'=' => 5 + r.below(120),
            b'N' => {
                let m = if r.chance(20) { 2000 } else { 40 };
                1 + r.below(m)
            }
            b'P' => 1 + r.below(3),
            _ => 1 + r.below(12),
        } as usize;
        ops.push((op, l));
    }
    if !matches!(ops.last(), Some((b'M' | b'=' | b'X', _))) {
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
                    let q = seq.get(qi).copied().unwrap_or(b'N');
                    if q == rb(ri) {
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

fn qual_of(r: &mut Rng, n: usize) -> String {
    if n == 0 || r.chance(10) {
        "*".to_string()
    } else {
        (0..n)
            .map(|_| char::from(b'!' + r.below(42) as u8))
            .collect()
    }
}

fn rand_bases(r: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| char::from(b"ACGTN"[r.below(5) as usize]))
        .collect()
}

struct Sam {
    text: Vec<u8>,
    /// a read with an N operation (`reference` MD mode differs there, D17(s))
    has_n: bool,
    reads: usize,
}

/// A coordinate-sorted SAM of reads on `cs`; `dense`: some references with hundreds of
/// reads.
fn sorted_sam(r: &mut Rng, cs: &[Contig], dense: bool) -> Sam {
    let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for c in cs {
        t.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    let rg = r.chance(30);
    if rg {
        t.push_str("@RG\tID:g1\tSM:s1\n@RG\tID:g2\tSM:s2\n");
    }
    // half the files have no N operation (`reference` MD mode is compared there)
    let n_ops = r.chance(50);
    let (mut has_n, mut reads, mut k) = (false, 0usize, 0u64);
    for c in cs {
        if r.chance(15) {
            continue;
        }
        let n = match r.below(10) {
            0 => 0,
            1..=6 => 1 + r.below(40),
            7..=8 => 40 + r.below(160),
            _ if dense => 200 + r.below(600),
            _ => 1 + r.below(40),
        } as usize;
        let len = c.up.len();
        let mut pos: Vec<usize> = (0..n)
            .map(|_| {
                if r.chance(2) {
                    len + 1 + r.below(5) as usize
                } else {
                    1 + r.below(len as u64) as usize
                }
            })
            .collect();
        pos.sort_unstable();
        for p in pos {
            k += 1;
            let name = format!("r{k}");
            let mut tags = Vec::new();
            if rg && r.chance(70) {
                tags.push(format!("RG:Z:g{}", 1 + r.below(2)));
            }
            let mut f: Vec<String> = if r.chance(8) {
                // unmapped, placed at its mate's position
                let l = 1 + r.below(40) as usize;
                let flag = if r.chance(50) { 4 } else { 4 | 1 | 0x80 };
                vec![
                    name,
                    flag.to_string(),
                    c.name.clone(),
                    p.to_string(),
                    "0".into(),
                    "*".into(),
                    "=".into(),
                    p.to_string(),
                    "0".into(),
                    rand_bases(r, l),
                    qual_of(r, l),
                ]
            } else {
                let cig = rand_cigar(r, n_ops);
                has_n |= cig.iter().any(|(o, _)| *o == b'N');
                let seq = read_seq(r, &cig, &c.up, p - 1);
                let mut flag = if r.chance(50) { 16 } else { 0 };
                let (mut rnext, mut pnext, mut tlen) = ("*", 0, 0i64);
                if r.chance(40) {
                    flag |= 1 | 2 | if r.chance(50) { 0x40 } else { 0x80 };
                    if r.chance(50) {
                        flag |= 0x20;
                    }
                    rnext = "=";
                    pnext = 1 + r.below(len as u64) as usize;
                    tlen = pnext as i64 - p as i64;
                }
                for (bit, pct) in [(0x100, 4), (0x800, 3), (0x400, 3), (0x200, 2)] {
                    if r.chance(pct) {
                        flag |= bit;
                    }
                }
                if r.chance(50) {
                    let (md, nm) = md_nm(&seq, &cig, &c.up, p - 1);
                    tags.push(format!("MD:Z:{md}"));
                    tags.push(format!("NM:i:{nm}"));
                }
                let star = r.chance(4);
                vec![
                    name,
                    flag.to_string(),
                    c.name.clone(),
                    p.to_string(),
                    r.below(61).to_string(),
                    cigar_text(&cig),
                    rnext.into(),
                    pnext.to_string(),
                    tlen.to_string(),
                    if star { "*".into() } else { show(&seq) },
                    if star {
                        "*".into()
                    } else {
                        qual_of(r, seq.len())
                    },
                ]
            };
            if r.chance(20) {
                tags.push(format!("XA:i:{k}"));
            }
            f.extend(tags);
            t.push_str(&f.join("\t"));
            t.push('\n');
            reads += 1;
        }
    }
    if r.chance(40) {
        for _ in 0..=r.below(20) {
            k += 1;
            let l = 1 + r.below(40) as usize;
            t.push_str(&format!(
                "r{k}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n",
                rand_bases(r, l),
                qual_of(r, l)
            ));
            reads += 1;
        }
    }
    Sam {
        text: t.into_bytes(),
        has_n,
        reads,
    }
}

// ---------------------------------------------------------------- regions

fn commas(n: u64) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            o.push(',');
        }
        o.push(ch);
    }
    o
}

fn rand_region(r: &mut Rng, cs: &[Contig]) -> String {
    let c = &cs[r.below(cs.len() as u64) as usize];
    let len = c.up.len() as u64;
    let b = 1 + r.below(len + 20);
    let e = b + r.below(len / 2 + 50);
    let n = &c.name;
    match r.below(32) {
        0 => "*".into(),
        1 => ".".into(),
        2 => "nosuch".into(),
        3 => format!("nosuch:{b}-{e}"),
        4 => format!("{n}:{e}-{b}"),
        5 => format!("{n}:0-{e}"),
        6 => format!("{n}:{b}"),
        7 => format!("{n}:-{e}"),
        8 => format!("{n}:{b}-"),
        9 => format!("{n}:{b}-99999999999"),
        10 => format!(
            "{n}:{}-{}",
            commas(b * 997 % (len + 1) + 1),
            commas(e * 991)
        ),
        11 => format!("{n}:{b}-{b}"),
        12..=15 => n.clone(),
        _ => format!("{n}:{b}-{e}"),
    }
}

fn rand_bed(r: &mut Rng, cs: &[Contig]) -> Vec<u8> {
    let mut s = String::new();
    if r.chance(8) {
        s.push_str("track name=t\n");
    }
    if r.chance(8) {
        s.push_str("# a comment\n");
    }
    for _ in 0..=r.below(5) {
        let c = &cs[r.below(cs.len() as u64) as usize];
        let len = c.up.len() as u64;
        let b = r.below(len + 10);
        let e = b + 1 + r.below(len / 2 + 30);
        let n = &c.name;
        s.push_str(&match r.below(20) {
            0 => format!("nosuch\t{b}\t{e}\n"),
            1 => format!("{n}\t{e}\t{b}\n"),
            2 => format!("{n}\t{b}\t{e}\tname\t0\t+\n"),
            _ => format!("{n}\t{b}\t{e}\n"),
        });
    }
    s.into_bytes()
}

/// The writer's arguments: (args, the CRAM embeds its reference).
fn region_writer(r: &mut Rng, fa: &str, st: &mut Vec<&'static str>) -> (Vec<String>, bool) {
    let mut a: Vec<String> = vec!["view".into(), "-C".into()];
    if r.chance(50) {
        a.push("--no-PG".into());
    }
    let with_ref = r.chance(95);
    if with_ref {
        a.extend(["-T".into(), fa.to_string()]);
    } else {
        st.push("write: no reference");
    }
    let mut o: Vec<String> = Vec::new();
    o.push(
        match r.below(10) {
            0..=1 => "version=2.1",
            2..=5 => "version=3.0",
            _ => "version=3.1",
        }
        .into(),
    );
    if r.chance(65) {
        let m = if r.chance(50) { 8 } else { 60 };
        o.push(format!("seqs_per_slice={}", 1 + r.below(m)));
    }
    if r.chance(20) {
        o.push(format!("bases_per_slice={}", 100 + r.below(5000)));
    }
    if r.chance(45) {
        o.push(format!("slices_per_container={}", 1 + r.below(4)));
    }
    let mut embedded = false;
    match r.below(20) {
        0..=2 if with_ref => {
            o.push("embed_ref=1".into());
            embedded = true;
            st.push("write: embed_ref=1");
        }
        3..=4 => {
            o.push("embed_ref=2".into());
            embedded = true;
            st.push("write: embed_ref=2");
        }
        5 => {
            o.push("no_ref=1".into());
            st.push("write: no_ref=1");
        }
        _ => {}
    }
    if r.chance(25) {
        o.push("multi_seq_per_slice=1".into());
        st.push("write: multi_seq_per_slice");
    }
    for opt in ["use_bzip2", "use_rans", "use_arith", "use_tok"] {
        if r.chance(12) {
            o.push(format!("{opt}=1"));
        }
    }
    for x in o {
        a.push("--output-fmt-option".into());
        a.push(x);
    }
    a.extend(["-o".into(), "x.cram".into(), "in.sam".into()]);
    (a, embedded)
}

/// The six numbers of each `.crai` line that parses.
fn crai_lines(text: &[u8]) -> Vec<[i64; 6]> {
    show(text)
        .lines()
        .filter_map(|l| {
            let v: Vec<i64> = l
                .split('\t')
                .filter_map(|x| x.trim().parse().ok())
                .collect();
            <[i64; 6]>::try_from(v).ok()
        })
        .collect()
}

/// A damaged copy of the `.crai` text: (bytes, stage).
fn damage_crai(r: &mut Rng, text: &[u8], nref: usize) -> (Vec<u8>, &'static str) {
    let mut lines: Vec<String> = show(text).lines().map(str::to_string).collect();
    if lines.is_empty() {
        return (b"garbage\n".to_vec(), "dmg idx garbage");
    }
    let k = r.below(lines.len() as u64) as usize;
    let set = |l: &str, f: usize, v: &str| -> String {
        let mut p: Vec<String> = l.split('\t').map(str::to_string).collect();
        if f < p.len() {
            p[f] = v.to_string();
        }
        p.join("\t")
    };
    let field = |l: &str, f: usize| -> i64 {
        l.split('\t')
            .nth(f)
            .and_then(|x| x.parse().ok())
            .unwrap_or(0)
    };
    let mut crlf = false;
    let mut last_nl = true;
    let what = match r.below(16) {
        0 => {
            let f = 1 + r.below(5) as usize;
            let v = r.pick(&[
                "0",
                "-1",
                "1",
                "2147483647",
                "2147483648",
                "-2147483649",
                "x",
                "",
                "99999999999999999999",
                "12abc",
            ]);
            lines[k] = set(&lines[k], f, v);
            "dmg idx number"
        }
        1 => {
            let v = match r.below(3) {
                0 => -2,
                1 => nref as i64,
                _ => nref as i64 + 3,
            };
            lines[k] = set(&lines[k], 0, &v.to_string());
            "dmg idx refid"
        }
        2 => {
            lines.remove(k);
            "dmg idx line deleted"
        }
        3 => {
            let l = lines[k].clone();
            lines.insert(k, l);
            "dmg idx line doubled"
        }
        4 => {
            let j = r.below(lines.len() as u64) as usize;
            lines.swap(k, j);
            "dmg idx lines swapped"
        }
        5 => {
            let cut = r.below(text.len() as u64) as usize;
            return (text[..cut].to_vec(), "dmg idx cut");
        }
        6 => {
            lines[k] = set(&lines[k], 3, "0");
            "dmg idx offset 0"
        }
        7 => {
            let d = 1 + r.below(60) as i64;
            let v = field(&lines[k], 3) + if r.chance(50) { d } else { -d };
            lines[k] = set(&lines[k], 3, &v.to_string());
            "dmg idx offset moved"
        }
        8 => {
            lines.insert(
                k,
                r.pick(&["garbage", "1\t2", "0\t1\t2\t3\t4\t5\t6"]).into(),
            );
            "dmg idx garbage"
        }
        9 => {
            crlf = true;
            "dmg idx crlf"
        }
        10 => return (Vec::new(), "dmg idx empty"),
        11 => {
            last_nl = false;
            "dmg idx no newline"
        }
        12 => {
            let d = 1 + r.below(500) as i64;
            let v = field(&lines[k], 1) + if r.chance(50) { d } else { -d };
            lines[k] = set(&lines[k], 1, &v.to_string());
            "dmg idx start moved"
        }
        13 => {
            lines.reverse();
            "dmg idx reversed"
        }
        14 => {
            let v = r.pick(&["0", "-5", "2000000000"]);
            lines[k] = set(&lines[k], 2, v);
            "dmg idx span"
        }
        _ => {
            if r.chance(50) {
                let v = field(&lines[k], 4) + 1 + r.below(40) as i64;
                lines[k] = set(&lines[k], 4, &v.to_string());
            } else {
                lines[k] = set(&lines[k], 5, r.pick(&["0", "1", "100000000"]));
            }
            "dmg idx slice"
        }
    };
    let nl = if crlf { "\r\n" } else { "\n" };
    let mut s = lines.join(nl);
    if last_nl && !lines.is_empty() {
        s.push_str(nl);
    }
    (s.into_bytes(), what)
}

/// The CRAM cut short: (bytes, stage).
fn truncate_cram(r: &mut Rng, cram: &[u8], offsets: &[i64]) -> (Vec<u8>, &'static str) {
    let eof = if cram.get(4) == Some(&2) { 30 } else { 38 };
    match r.below(3) {
        0 if cram.len() > eof => (cram[..cram.len() - eof].to_vec(), "cram: EOF dropped"),
        1 if !offsets.is_empty() => {
            let o = offsets[r.below(offsets.len() as u64) as usize] as usize;
            (
                cram[..o.min(cram.len())].to_vec(),
                "cram: cut at a container",
            )
        }
        _ => {
            let h = cram.len() / 2;
            let cut = h + r.below((cram.len() - h) as u64) as usize;
            (cram[..cut].to_vec(), "cram: cut inside")
        }
    }
}

/// What the region runs know of the case.
struct RegCtx<'a> {
    cs: &'a [Contig],
    fa: &'a str,
    embedded: bool,
    has_n: bool,
    nref: usize,
    cram: &'a [u8],
    crai: &'a [u8],
    crai_text: &'a [u8],
    offsets: &'a [i64],
    make_dir: &'a Path,
    bgzip: &'a Path,
}

/// How a run finds the index.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Idx {
    /// `x.cram.crai`
    Normal,
    /// none at all
    Missing,
    /// `-X x.cram alt.crai`
    DashX,
    /// `x.cram##idx##alt.crai`
    Delim,
}

fn regions(r: &mut Rng, cs: &[Contig], min: u64, max: u64) -> Vec<String> {
    (0..min + r.below(max - min + 1))
        .map(|_| rand_region(r, cs))
        .collect()
}

/// One run of a random command on `x.cram` through its index.
fn region_run(c: &mut Check, r: &mut Rng, dir: &Path, cx: &RegCtx<'_>) {
    let mut st: Vec<&'static str> = Vec::new();
    let mut cmd = match r.below(100) {
        0..=24 => "view",
        25..=33 => "depth",
        34..=42 => "mpileup",
        43..=50 => "coverage",
        51..=58 => "bedcov",
        59..=66 => "stats",
        67..=74 => "merge",
        75..=81 => "consensus",
        82..=91 => "reference",
        92..=95 => "samples",
        _ => "idxstats",
    };
    let md_mode = cmd == "reference" && !cx.embedded && !r.chance(30);
    if md_mode && cx.has_n {
        // `reference` MD mode moves on N operations in the port (ledger D17(s))
        cmd = "view";
    }
    let has_x = matches!(
        cmd,
        "view" | "depth" | "mpileup" | "bedcov" | "stats" | "samples" | "idxstats"
    );
    // the index
    let m = r.below(100);
    let mut idx = match m {
        0..=54 => Idx::Normal,
        55..=61 => Idx::Missing,
        62..=71 => Idx::DashX,
        72..=78 => Idx::Delim,
        _ => match r.below(3) {
            0 => Idx::Normal,
            1 => Idx::DashX,
            _ => Idx::Delim,
        },
    };
    if idx == Idx::DashX && !has_x {
        idx = Idx::Delim;
    }
    let damaged = m >= 79;
    let mut inputs: Vec<(String, Vec<u8>)> = Vec::new();
    let idx_bytes = if damaged {
        st.push("idx damaged");
        match r.below(100) {
            0..=54 => {
                let (d, w) = damage_crai(r, cx.crai_text, cx.nref);
                st.push(w);
                d
            }
            55..=79 => {
                let (d, w) = damage_crai(r, cx.crai_text, cx.nref);
                st.push(w);
                st.push("idx damaged gzip'd");
                std::fs::write(cx.make_dir.join("d.txt"), &d).expect("d.txt");
                make(cx.bgzip, cx.make_dir, &["-c", "d.txt"]).1
            }
            _ => {
                let mut d = cx.crai.to_vec();
                let i = r.below(d.len() as u64) as usize;
                d[i] ^= 1 << r.below(8);
                st.push("idx gzip bytes flipped");
                d
            }
        }
    } else {
        cx.crai.to_vec()
    };
    match idx {
        Idx::Normal => {
            inputs.push(("x.cram.crai".into(), idx_bytes));
            st.push("idx normal");
        }
        Idx::Missing => st.push("idx missing"),
        Idx::DashX | Idx::Delim => {
            inputs.push(("alt.crai".into(), idx_bytes));
            if r.chance(50) {
                inputs.push(("x.cram.crai".into(), cx.crai.to_vec()));
            }
            st.push(if idx == Idx::DashX {
                "idx -X"
            } else {
                "idx ##idx##"
            });
        }
    }
    let cram = if r.chance(8) {
        let (d, w) = truncate_cram(r, cx.cram, cx.offsets);
        st.push(w);
        st.push("cram truncated");
        d
    } else {
        cx.cram.to_vec()
    };
    inputs.push(("x.cram".into(), cram));
    inputs.push(("r.bed".into(), rand_bed(r, cx.cs)));
    let files: Vec<String> = match idx {
        Idx::DashX => vec!["x.cram".into(), "alt.crai".into()],
        Idx::Delim => vec!["x.cram##idx##alt.crai".into()],
        _ => vec!["x.cram".into()],
    };
    let x = idx == Idx::DashX;
    let s = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_string()).collect() };
    let mut a: Vec<String> = vec![cmd.into()];
    if x {
        a.push("-X".into());
    }
    let kind = match cmd {
        "view" => {
            st.push("view");
            if r.chance(50) {
                a.extend(s(&["-T", cx.fa]));
            }
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            let mut k = Kind::Sam;
            match r.below(10) {
                0..=1 => {
                    a.push("-c".into());
                    k = Kind::Text;
                    st.push("view -c");
                }
                2 => a.push("-h".into()),
                _ => {}
            }
            let mode = r.below(10);
            let regs = match mode {
                0..=1 => {
                    a.extend(s(&["--region-file", "r.bed"]));
                    st.push("view --region-file");
                    Vec::new()
                }
                2 => {
                    a.extend(s(&["-L", "r.bed"]));
                    st.push("view -L");
                    regions(r, cx.cs, 0, 2)
                }
                _ => regions(r, cx.cs, 1, 4),
            };
            if (mode < 2 || !regs.is_empty()) && r.chance(35) {
                a.push("-M".into());
                st.push("view -M");
            }
            a.extend(files);
            a.extend(regs);
            k
        }
        "depth" => {
            st.push("depth");
            match r.below(10) {
                0 => a.push("-a".into()),
                1 => a.push("-aa".into()),
                _ => {}
            }
            if r.chance(85) {
                a.extend(["-r".into(), rand_region(r, cx.cs)]);
            }
            if r.chance(20) {
                a.extend(s(&["-b", "r.bed"]));
            }
            a.extend(files);
            Kind::Text
        }
        "mpileup" => {
            st.push("mpileup");
            if r.chance(70) {
                a.extend(s(&["-f", cx.fa]));
            }
            if r.chance(85) {
                a.extend(["-r".into(), rand_region(r, cx.cs)]);
            }
            if r.chance(15) {
                a.extend(s(&["-l", "r.bed"]));
            }
            if r.chance(50) {
                a.push("-B".into());
            }
            if r.chance(20) {
                a.push("-a".into());
            }
            a.extend(files.clone());
            if r.chance(30) {
                // the second input uses the first one's reference table (CRAM_OPT_SHARED_REF)
                a.extend(files);
                st.push("two inputs, shared references");
            }
            Kind::Text
        }
        "coverage" => {
            st.push("coverage");
            if r.chance(85) {
                a.extend(["-r".into(), rand_region(r, cx.cs)]);
            }
            if r.chance(15) {
                a.extend(s(&["-m", "-w", "40"]));
            }
            a.extend(files);
            Kind::Coverage
        }
        "bedcov" => {
            st.push("bedcov");
            if r.chance(30) {
                a.push("-c".into());
            }
            if r.chance(20) {
                a.push("-j".into());
            }
            a.push("r.bed".into());
            a.extend(files);
            Kind::Text
        }
        "stats" => {
            st.push("stats");
            a.extend(files);
            a.extend(regions(r, cx.cs, 1, 3));
            Kind::Stats
        }
        "merge" => {
            st.push("merge");
            // the seed of the @RG suffixes is time(NULL) by default (bam_sort.c:1657)
            a.extend(s(&["-O", "SAM", "-o", "-", "-s", "7"]));
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            if r.chance(70) {
                a.extend(["-R".into(), rand_region(r, cx.cs)]);
            } else {
                a.extend(s(&["-L", "r.bed"]));
                st.push("merge -L");
            }
            a.extend(files.clone());
            if r.chance(30) {
                a.extend(files);
                st.push("two inputs, shared references");
            }
            Kind::Sam
        }
        "consensus" => {
            st.push("consensus");
            if r.chance(75) {
                a.extend(["-r".into(), rand_region(r, cx.cs)]);
            } else {
                a.extend(s(&["--regions-file", "r.bed"]));
                st.push("consensus --regions-file");
            }
            if r.chance(25) {
                a.push("-a".into());
            }
            a.extend(files);
            Kind::Text
        }
        "reference" => {
            if md_mode {
                st.push("reference MD");
            } else {
                a.push("-e".into());
                st.push("reference -e");
                if cx.embedded {
                    st.push("reference -e embedded");
                }
            }
            if r.chance(85) {
                a.extend(["-r".into(), rand_region(r, cx.cs)]);
            }
            a.extend(files);
            Kind::Text
        }
        "samples" => {
            st.push("samples");
            a.push("-i".into());
            a.extend(files);
            Kind::Text
        }
        _ => {
            st.push("idxstats");
            a.extend(files);
            Kind::Text
        }
    };
    let _ = std::fs::create_dir_all(dir);
    if pair(c, dir, &inputs, &a, kind, "region") {
        c.hit("run same");
        for x in st {
            c.hit(x);
        }
    }
}

fn region_case(c: &mut Check, r: &mut Rng, base: &Path, bgzip: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let cs = rand_contigs(r, 4, true);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &cs)).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let fa = make_dir.join("ref.fa").to_string_lossy().into_owned();
    let sam = sorted_sam(r, &cs, true);
    std::fs::write(make_dir.join("in.sam"), &sam.text).expect("in.sam");
    let mut st = Vec::new();
    let (w, embedded) = region_writer(r, &fa, &mut st);
    let wo = run_env(&reference, &make_dir, &w, 300, &Refs::Empty);
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("{w:?}: network safety (writer): {e}"));
        return;
    }
    let Some(wo) = wo else {
        c.fail(format!("{w:?}: the writer did not end"));
        return;
    };
    if wo.0 != 0 {
        c.hit("write refused by the reference");
        return;
    }
    let io = run_env(
        &reference,
        &make_dir,
        &["index".into(), "x.cram".into()],
        300,
        &Refs::Empty,
    );
    if io.as_ref().is_none_or(|o| o.0 != 0) {
        c.hit("index refused by the reference");
        return;
    }
    c.hit("write ok");
    if sam.reads == 0 {
        c.hit("sam: no reads");
    }
    for s in st {
        c.hit(s);
    }
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    match (cram.get(4), cram.get(5)) {
        (Some(3), Some(0)) => c.hit("write: v3.0"),
        (Some(3), Some(1)) => c.hit("write: v3.1"),
        (Some(2), _) => c.hit("write: v2.1"),
        _ => {}
    }
    let crai = std::fs::read(make_dir.join("x.cram.crai")).expect("x.cram.crai");
    std::fs::write(make_dir.join("crai.gz"), &crai).expect("crai.gz");
    let crai_text = make(bgzip, &make_dir, &["-d", "-c", "crai.gz"]).1;
    let lines = crai_lines(&crai_text);
    let mut offsets: Vec<i64> = lines.iter().map(|l| l[3]).collect();
    offsets.dedup();
    if offsets.len() >= 2 {
        c.hit("cram: several containers");
    }
    let mut slices: Vec<(i64, i64)> = lines.iter().map(|l| (l[3], l[4])).collect();
    slices.dedup();
    if slices.len() > offsets.len() {
        c.hit("cram: several slices in a container");
    }
    if slices.len() < lines.len() {
        c.hit("cram: several references in a slice");
    }
    if lines.iter().any(|l| l[0] == -1) {
        c.hit("cram: unplaced reads in the index");
    }
    let cx = RegCtx {
        cs: &cs,
        fa: &fa,
        embedded,
        has_n: sam.has_n,
        nref: cs.len(),
        cram: &cram,
        crai: &crai,
        crai_text: &crai_text,
        offsets: &offsets,
        make_dir: &make_dir,
        bgzip,
    };
    for k in 0..4 + r.below(5) {
        region_run(c, r, &base.join(format!("run{k}")), &cx);
    }
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("network safety (make): {e}"));
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn cram_regions_match_the_reference() {
    let mut c = Check::new();
    let bgzip = c
        .reference
        .with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(bgzip.is_file(), "{} not found", bgzip.display());
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c5r_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        region_case(&mut c, &mut r, &base, &bgzip);
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    let runs = ok * 6;
    let pct = |p: u64| by_chance(runs * p / 100);
    c.finish(
        "differential_cram_index regions",
        seed,
        &[
            ("write ok", by_chance(n * 80 / 100)),
            ("run same", by_chance(runs * 90 / 100)),
            ("write: v2.1", by_chance(ok * 20 / 100)),
            ("write: v3.0", by_chance(ok * 40 / 100)),
            ("write: v3.1", by_chance(ok * 40 / 100)),
            ("write: embed_ref=1", by_chance(ok * 14 / 100)),
            ("write: multi_seq_per_slice", by_chance(ok * 25 / 100)),
            ("cram: several containers", by_chance(ok * 40 / 100)),
            (
                "cram: several slices in a container",
                by_chance(ok * 10 / 100),
            ),
            (
                "cram: several references in a slice",
                by_chance(ok * 5 / 100),
            ),
            ("view", pct(25)),
            ("view -M", pct(6)),
            ("view --region-file", pct(5)),
            ("view -L", pct(2)),
            ("depth", pct(9)),
            ("mpileup", pct(9)),
            ("coverage", pct(8)),
            ("bedcov", pct(8)),
            ("stats", pct(8)),
            ("merge", pct(8)),
            ("two inputs, shared references", pct(4)),
            ("consensus", pct(7)),
            ("reference -e", pct(4)),
            ("reference -e embedded", pct(1)),
            ("reference MD", pct(1)),
            ("samples", pct(4)),
            ("idxstats", pct(4)),
            ("idx normal", pct(55)),
            ("idx missing", pct(7)),
            ("idx -X", pct(7)),
            ("idx ##idx##", pct(10)),
            ("idx damaged", pct(20)),
            ("idx damaged gzip'd", pct(5)),
            ("idx gzip bytes flipped", pct(4)),
            ("cram truncated", pct(8)),
        ],
    );
}

// ---------------------------------------------------------------- .crai building (7c-7)

/// What the input SAM of a `.crai` case is.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum CraiSam {
    Sorted,
    /// many short reads, one a slice: a `.crai` over 65 280 bytes (two gzip flushes)
    Many,
    UnmappedOnly,
    Empty,
    /// the reads of a sorted SAM out of order (containers or a multi-reference slice going
    /// back)
    Unsorted,
}

/// A sorted SAM of `n` short reads spread over `cs` (`{len}M`, the reference's bases).
fn many_reads_sam(r: &mut Rng, cs: &[Contig], n: usize) -> Vec<u8> {
    let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for c in cs {
        t.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    let mut k = 0usize;
    for (ci, c) in cs.iter().enumerate() {
        let share = if ci + 1 == cs.len() {
            n.saturating_sub(k)
        } else {
            n / cs.len()
        };
        let len = c.up.len();
        let mut pos: Vec<usize> = (0..share)
            .map(|_| 1 + r.below(len as u64) as usize)
            .collect();
        pos.sort_unstable();
        for p in pos {
            k += 1;
            let l = (1 + r.below(30) as usize).min(len + 1 - p);
            let seq = show(&c.up[p - 1..p - 1 + l]);
            t.push_str(&format!(
                "m{k}\t0\t{}\t{p}\t30\t{l}M\t*\t0\t0\t{seq}\t*\n",
                c.name
            ));
        }
    }
    t.into_bytes()
}

/// A SAM of unmapped reads only (none placed), or of none at all.
fn unmapped_sam(r: &mut Rng, cs: &[Contig], n: usize) -> Vec<u8> {
    let mut t = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for c in cs {
        t.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    for k in 0..n {
        let l = 1 + r.below(40) as usize;
        t.push_str(&format!(
            "u{k}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t{}\n",
            rand_bases(r, l),
            qual_of(r, l)
        ));
    }
    t.into_bytes()
}

/// The reads of `text` out of order: reversed, a few pairs swapped, or shuffled.
fn unsort_sam(r: &mut Rng, text: &[u8], st: &mut Vec<&'static str>) -> Vec<u8> {
    let s = show(text);
    let (head, mut body): (Vec<&str>, Vec<&str>) = s.lines().partition(|l| l.starts_with('@'));
    match r.below(3) {
        0 => {
            body.reverse();
            st.push("sam: reversed");
        }
        1 if body.len() >= 2 => {
            for _ in 0..=r.below(4) {
                let a = r.below(body.len() as u64) as usize;
                let b = r.below(body.len() as u64) as usize;
                body.swap(a, b);
            }
            st.push("sam: pairs swapped");
        }
        _ => {
            for i in (1..body.len()).rev() {
                let j = r.below(i as u64 + 1) as usize;
                body.swap(i, j);
            }
            st.push("sam: shuffled");
        }
    }
    let mut o = String::new();
    for l in head.iter().chain(&body) {
        o.push_str(l);
        o.push('\n');
    }
    o.into_bytes()
}

/// The CRAM writer's arguments for a `.crai` case: those of the region cases, sometimes a
/// profile; one read a slice for [`CraiSam::Many`].
fn crai_writer(r: &mut Rng, fa: &str, kind: CraiSam, st: &mut Vec<&'static str>) -> Vec<String> {
    let (mut a, _) = region_writer(r, fa, st);
    let at = a.len() - 3;
    let mut extra: Vec<String> = Vec::new();
    if r.chance(25) {
        let p = r.pick(&["fast", "normal", "small", "archive"]);
        extra.push(p.to_string());
        st.push("write: profile");
    }
    if kind == CraiSam::Many {
        extra.push("seqs_per_slice=1".into());
        if r.chance(50) {
            extra.push(format!("slices_per_container={}", 1 + r.below(3)));
        }
    }
    for (i, x) in extra.into_iter().enumerate() {
        a.insert(at + 2 * i, "--output-fmt-option".into());
        a.insert(at + 2 * i + 1, x);
    }
    a
}

/// The byte ranges of a container header at `off` (CRAM `major`): the length, each landmark
/// and the CRC32 (3.x), or `None` when the bytes there do not parse.
fn container_fields(
    cram: &[u8],
    off: usize,
    major: u8,
) -> Option<(Vec<(usize, usize)>, Option<usize>)> {
    let itf8 = |p: usize| -> Option<usize> {
        let b = *cram.get(p)?;
        Some(match b {
            0..=0x7f => 1,
            0x80..=0xbf => 2,
            0xc0..=0xdf => 3,
            0xe0..=0xef => 4,
            _ => 5,
        })
    };
    let ltf8 = |p: usize| -> Option<usize> {
        let b = *cram.get(p)?;
        Some(b.leading_ones() as usize + 1)
    };
    let mut p = off + 4;
    for _ in 0..4 {
        p += itf8(p)?;
    }
    p += if major >= 3 { ltf8(p)? } else { itf8(p)? };
    p += ltf8(p)?;
    p += itf8(p)?;
    // the number of landmarks: small here, one byte
    let n = *cram.get(p)? as usize;
    if n >= 0x80 {
        return None;
    }
    p += 1;
    let mut fields = vec![(off, 4)];
    for _ in 0..n {
        let l = itf8(p)?;
        fields.push((p, l));
        p += l;
    }
    let crc = (major >= 3).then_some(p);
    (p + if major >= 3 { 4 } else { 0 } <= cram.len()).then_some((fields, crc))
}

/// A damaged copy of the CRAM: a byte flipped anywhere past the file definition, or in a
/// container header (`offsets`: the containers the reference's `.crai` names), a container
/// length or a landmark changed (the header CRC32 of CRAM 3 made right again), or junk
/// after the end. (bytes, stage)
fn damage_cram(r: &mut Rng, cram: &[u8], offsets: &[i64]) -> (Vec<u8>, &'static str) {
    let mut d = cram.to_vec();
    match r.below(6) {
        0 if !offsets.is_empty() => {
            let o = offsets[r.below(offsets.len() as u64) as usize] as usize;
            let i = (o + r.below(24) as usize).min(d.len() - 1);
            d[i] ^= 1 << r.below(8);
            (d, "cram: container header damaged")
        }
        1 => {
            d.extend((0..=r.below(40)).map(|_| r.below(256) as u8));
            (d, "cram: junk after the end")
        }
        2..=3 if !offsets.is_empty() => {
            let o = offsets[r.below(offsets.len() as u64) as usize] as usize;
            let major = cram[4];
            let Some((fields, crc)) = container_fields(cram, o, major) else {
                return (d, "cram: container header not parsed");
            };
            let what = if fields.len() > 1 && r.chance(60) {
                let (p, l) = fields[1 + r.below(fields.len() as u64 - 1) as usize];
                if l == 1 {
                    d[p] = if d[p] == 0 || (d[p] < 0x7f && r.chance(50)) {
                        d[p] + 1
                    } else {
                        d[p] - 1
                    };
                } else {
                    d[p + l - 1] ^= 1;
                }
                "cram: a landmark changed"
            } else {
                let len = i32::from_le_bytes(d[o..o + 4].try_into().expect("4 bytes"));
                let delta = 1 + r.below(8) as i32;
                let new = if r.chance(50) || len < delta {
                    len + delta
                } else {
                    len - delta
                };
                d[o..o + 4].copy_from_slice(&new.to_le_bytes());
                "cram: a container length changed"
            };
            if let Some(c) = crc {
                let v = crc32(&d[o..c]);
                d[c..c + 4].copy_from_slice(&v.to_le_bytes());
            }
            (d, what)
        }
        _ => {
            let i = 26 + r.below((d.len() - 26) as u64) as usize;
            d[i] ^= 1 << r.below(8);
            (d, "cram: a byte flipped")
        }
    }
}

/// `samtools index -o x.cram x.cram`: the port refuses (D17, the input untouched, nothing
/// written); the reference writes the index over the CRAM it reads.
fn crai_d17(c: &mut Check, dir: &Path, cram: &[u8]) {
    let args: Vec<String> = ["index", "-o", "x.cram", "x.cram"]
        .iter()
        .map(|s| (*s).to_string())
        .collect();
    let reference = c.reference.clone();
    let ours = c.ours.clone();
    // the input itself is compared here, so it is no input of run_side (which skips those)
    let side = |exe: &Path, d: &Path| -> Result<Option<(Out, Vec<u8>)>, String> {
        wipe(d);
        std::fs::create_dir_all(d).expect("side dir");
        std::fs::write(d.join("x.cram"), cram).expect("input");
        let o = run_env(exe, d, &args, 120, &Refs::Empty);
        ref_dirs_empty(d)?;
        Ok(o.map(|o| (o, std::fs::read(d.join("x.cram")).unwrap_or_default())))
    };
    let (r, o) = match (
        side(&reference, &dir.join("r")),
        side(&ours, &dir.join("o")),
    ) {
        (Err(e), _) | (_, Err(e)) => {
            c.fail(format!("{args:?}: network safety: {e}"));
            return;
        }
        (Ok(Some(r)), Ok(Some(o))) => (r, o),
        _ => {
            c.fail(format!("{args:?}: a run did not end"));
            return;
        }
    };
    let want = "samtools index: output file \"x.cram\" is the same file as the input \"x.cram\" \
                (samtools 1.25 overwrites the input while it reads it and loses records); \
                refused\n";
    let ((oc, oout, oerr), ocram) = &o;
    if *oc != 1 || !oout.is_empty() || show(oerr) != want || ocram != cram {
        c.fail(format!(
            "{args:?}: the port did not refuse (D17): exit {oc}, stderr {}",
            show(oerr)
        ));
        return;
    }
    let ((rc, _, _), rcram) = &r;
    if *rc == 0 && rcram != cram {
        c.hit("d17: the reference wrote its index over the CRAM");
    }
    c.hit("d17-index-output-is-input");
}

/// One `.crai` case: a CRAM the reference writes (or an empty, unsorted, damaged or cut
/// one), indexed by both programs in one of `samtools index`'s forms.
fn crai_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let kind = match r.below(20) {
        0..=10 => CraiSam::Sorted,
        11..=12 => CraiSam::Many,
        13 => CraiSam::UnmappedOnly,
        14 => CraiSam::Empty,
        _ => CraiSam::Unsorted,
    };
    let cs = rand_contigs(r, 4, kind != CraiSam::Many);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &cs)).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let fa = make_dir.join("ref.fa").to_string_lossy().into_owned();
    let mut st: Vec<&'static str> = Vec::new();
    let sam = match kind {
        CraiSam::Sorted => {
            let dense = r.chance(30);
            sorted_sam(r, &cs, dense).text
        }
        CraiSam::Many => {
            let n = 2600 + r.below(2400) as usize;
            many_reads_sam(r, &cs, n)
        }
        CraiSam::UnmappedOnly => {
            let n = 1 + r.below(300) as usize;
            unmapped_sam(r, &cs, n)
        }
        CraiSam::Empty => unmapped_sam(r, &cs, 0),
        CraiSam::Unsorted => {
            let dense = r.chance(30);
            let s = sorted_sam(r, &cs, dense).text;
            unsort_sam(r, &s, &mut st)
        }
    };
    std::fs::write(make_dir.join("in.sam"), &sam).expect("in.sam");
    let w = crai_writer(r, &fa, kind, &mut st);
    let wo = run_env(&reference, &make_dir, &w, 300, &Refs::Empty);
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("{w:?}: network safety (writer): {e}"));
        return;
    }
    let Some(wo) = wo else {
        c.fail(format!("{w:?}: the writer did not end"));
        return;
    };
    if wo.0 != 0 {
        c.hit("write refused by the reference");
        return;
    }
    c.hit("write ok");
    c.hit(match kind {
        CraiSam::Sorted => "sam: sorted",
        CraiSam::Many => "sam: many reads",
        CraiSam::UnmappedOnly => "sam: unmapped only",
        CraiSam::Empty => "sam: no reads",
        CraiSam::Unsorted => "sam: unsorted",
    });
    for s in st {
        c.hit(s);
    }
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    match (cram.get(4), cram.get(5)) {
        (Some(3), Some(0)) => c.hit("write: v3.0"),
        (Some(3), Some(1)) => c.hit("write: v3.1"),
        (Some(2), _) => c.hit("write: v2.1"),
        _ => {}
    }
    // the reference's own index of the file as written: the container offsets
    let io = run_env(
        &reference,
        &make_dir,
        &["index".into(), "-o".into(), "-".into(), "x.cram".into()],
        300,
        &Refs::Empty,
    );
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("network safety (make): {e}"));
        return;
    }
    let mut offsets: Vec<i64> = Vec::new();
    if let Some((0, gz, _)) = &io {
        let mut text = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(&gz[..]).read_to_end(&mut text);
        offsets = crai_lines(&text).iter().map(|l| l[3]).collect();
        offsets.dedup();
    }
    let input = match r.below(10) {
        0..=5 => cram.clone(),
        6 => {
            let (d, s) = truncate_cram(r, &cram, &offsets);
            c.hit(s);
            d
        }
        _ => {
            let (d, s) = damage_cram(r, &cram, &offsets);
            c.hit(s);
            d
        }
    };
    let run_dir = base.join("run");
    if r.chance(4) {
        crai_d17(c, &run_dir, &input);
        return;
    }
    let mut inputs: Vec<(String, Vec<u8>)> = vec![("x.cram".into(), input)];
    let form = r.below(20);
    let args: Vec<&str> = match form {
        0..=8 => vec!["index", "x.cram"],
        9..=10 => vec!["index", "-o", "alt.crai", "x.cram"],
        11..=12 => vec!["index", "-o", "-", "x.cram"],
        13 => vec!["index", r.pick(&["-@", "--threads"]), "2", "x.cram"],
        14 => vec!["index", r.pick(&["-c", "-b", "--csi"]), "x.cram"],
        15 => vec!["index", "-m", r.pick(&["0", "14", "16", "30"]), "x.cram"],
        16 => vec!["index", "x.cram", "out.crai"],
        17 => {
            inputs.push(("y.cram".into(), cram.clone()));
            vec!["index", "-M", "x.cram", "y.cram"]
        }
        18 => vec!["index", "-o", "nodir/x.crai", "x.cram"],
        _ => vec!["index", "--output=alt.crai", "x.cram"],
    };
    c.hit(match form {
        0..=8 => "form: plain",
        9..=10 | 19 => "form: -o",
        11..=12 => "form: -o -",
        13 => "form: threads",
        14..=15 => "form: bai/csi options",
        16 => "form: legacy output",
        17 => "form: -M",
        _ => "form: open fails",
    });
    let args: Vec<String> = args.into_iter().map(String::from).collect();
    let (same, rout) = pair_runs(c, &run_dir, &inputs, &args, Kind::Bin, "crai");
    if same {
        c.hit("run same");
    }
    // what the reference did, from its side of the run
    if let Some((code, _, err)) = &rout {
        c.hit(if *code == 0 {
            "ref: exit 0"
        } else {
            "ref: exit 1"
        });
        for (needle, stage) in CRAI_MESSAGES {
            if contains(err, needle.as_bytes()) {
                c.hit(stage);
            }
        }
    }
    let rdir = run_dir.join("r");
    let crai = ["x.cram.crai", "alt.crai", "out.crai"]
        .iter()
        .find_map(|n| std::fs::read(rdir.join(n)).ok());
    if let Some(gz) = crai {
        c.hit("crai written");
        let mut text = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(&gz[..]).read_to_end(&mut text);
        let lines = crai_lines(&text);
        if text.len() > 65_280 {
            c.hit("crai: over one block");
        }
        if lines.is_empty() {
            c.hit("crai: empty");
        }
        let mut slices: Vec<(i64, i64)> = lines.iter().map(|l| (l[3], l[4])).collect();
        slices.dedup();
        if slices.len() < lines.len() {
            c.hit("crai: several references in a slice");
        }
        if lines.iter().any(|l| l[0] == -1) {
            c.hit("crai: unplaced reads");
        }
    }
}

/// Messages of the reference's runs, counted as stages.
const CRAI_MESSAGES: [(&str, &str); 7] = [
    (
        "[E::cram_index_build] CRAM file is not sorted",
        "ref: containers out of order",
    ),
    (
        "[E::cram_index_build_multiref] CRAM file is not sorted",
        "ref: multi-reference slice out of order",
    ),
    ("EOF marker is absent", "ref: EOF marker absent"),
    ("does not match landmark", "ref: landmark mismatch"),
    ("does not match block lengths", "ref: length mismatch"),
    ("CRC32 failure", "ref: CRC32 failure"),
    ("failed to create index for", "ref: failed to create index"),
];

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn crai_building_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c7_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        crai_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    c.finish(
        "differential_cram_index crai",
        seed,
        &[
            ("write ok", by_chance(n * 90 / 100)),
            ("run same", by_chance(ok * 90 / 100)),
            ("write: v2.1", by_chance(ok * 20 / 100)),
            ("write: v3.0", by_chance(ok * 40 / 100)),
            ("write: v3.1", by_chance(ok * 40 / 100)),
            ("write: profile", by_chance(ok * 25 / 100)),
            ("write: multi_seq_per_slice", by_chance(ok * 25 / 100)),
            ("sam: sorted", by_chance(ok * 55 / 100)),
            ("sam: many reads", by_chance(ok * 10 / 100)),
            ("sam: unmapped only", by_chance(ok * 5 / 100)),
            ("sam: no reads", by_chance(ok * 5 / 100)),
            ("sam: unsorted", by_chance(ok * 25 / 100)),
            ("crai written", by_chance(ok * 50 / 100)),
            ("crai: over one block", by_chance(ok * 5 / 100)),
            (
                "crai: several references in a slice",
                by_chance(ok * 5 / 100),
            ),
            ("form: plain", by_chance(ok * 43 / 100)),
            ("form: -o", by_chance(ok * 14 / 100)),
            ("form: -o -", by_chance(ok * 9 / 100)),
            ("form: -M", by_chance(ok * 4 / 100)),
            ("form: open fails", by_chance(ok * 4 / 100)),
            ("d17-index-output-is-input", by_chance(ok * 4 / 100)),
            ("cram: a byte flipped", by_chance(ok * 12 / 100)),
            ("cram: a container length changed", by_chance(ok * 2 / 100)),
            ("cram: a landmark changed", by_chance(ok * 2 / 100)),
            ("ref: containers out of order", by_chance(ok * 2 / 100)),
            (
                "ref: multi-reference slice out of order",
                by_chance(ok * 5 / 100),
            ),
            ("ref: EOF marker absent", by_chance(ok * 3 / 100)),
            ("ref: CRC32 failure", by_chance(ok * 3 / 100)),
            ("ref: length mismatch", by_chance(ok * 2 / 100)),
            ("ref: landmark mismatch", by_chance(ok * 2 / 100)),
        ],
    );
}

/// `.crai` text whose 65,280-byte blocks deflate to more than 16,382 symbols, so zlib ends
/// a deflate block inside them (`sym_end`, `(lit_bufsize - 1) * 3` at memLevel 8): one read
/// on each of 2,300-3,500 references, at a random place of a 100-200 Mb contig, one slice
/// each (`seqs_per_slice=1`, 1-3 slices a container), so every line holds a random
/// nine-digit start, a random span and the moving offsets (the text compresses only about
/// 2.3 times). The `.crai` texts of the case-mix test compress too well to reach that
/// split; a whole-genome `.crai` does. The reference writes the CRAM (2.1, 3.0, 3.1;
/// `no_ref=1`, so no sequence is needed), both programs index it, compared byte for byte.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn crai_of_a_high_entropy_index_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c7h_");
    let n = (iters() / 40).clamp(2, 6);
    let reference = c.reference.clone();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        let make_dir = base.join("make");
        std::fs::create_dir_all(&make_dir).expect("make dir");
        let refs = 2300 + r.below(1200);
        let lens: Vec<u64> = (0..refs)
            .map(|_| 100_000_000 + r.below(100_000_000))
            .collect();
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
        for (k, len) in lens.iter().enumerate() {
            sam.push_str(&format!("@SQ\tSN:r{k}\tLN:{len}\n"));
        }
        for (k, len) in lens.iter().enumerate() {
            let l = 1 + r.below(150);
            let pos = 1 + r.below(len - l);
            let seq: String = (0..l)
                .map(|_| char::from(b"ACGT"[r.below(4) as usize]))
                .collect();
            sam.push_str(&format!(
                "q{k}\t0\tr{k}\t{pos}\t30\t{l}M\t*\t0\t0\t{seq}\t*\n"
            ));
        }
        std::fs::write(make_dir.join("in.sam"), &sam).expect("in.sam");
        let version = r.pick(&["2.1", "3.0", "3.1"]);
        let spc = 1 + r.below(3);
        let w: Vec<String> = vec![
            "view".to_string(),
            "-C".into(),
            "--no-PG".into(),
            "--output-fmt-option".into(),
            format!("version={version}"),
            "--output-fmt-option".into(),
            "no_ref=1".into(),
            "--output-fmt-option".into(),
            "seqs_per_slice=1".into(),
            "--output-fmt-option".into(),
            format!("slices_per_container={spc}"),
            "-o".into(),
            "x.cram".into(),
            "in.sam".into(),
        ];
        let wo = run_env(&reference, &make_dir, &w, 300, &Refs::Empty);
        if let Err(e) = ref_dirs_empty(&make_dir) {
            c.fail(format!("{w:?}: network safety (writer): {e}"));
        } else if wo.as_ref().is_some_and(|o| o.0 == 0) {
            c.hit("write ok");
            let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
            let run_dir = base.join("run");
            let args = vec!["index".to_string(), "x.cram".to_string()];
            let inputs = [("x.cram".to_string(), cram)];
            if pair_runs(&mut c, &run_dir, &inputs, &args, Kind::Bin, "crai").0 {
                c.hit("run same");
            }
            if let Ok(gz) = std::fs::read(run_dir.join("r").join("x.cram.crai")) {
                let mut text = Vec::new();
                let _ = flate2::read::MultiGzDecoder::new(&gz[..]).read_to_end(&mut text);
                println!(
                    "case {i}: version {version}, {refs} references, .crai {} bytes of \
                     text in {} bytes",
                    text.len(),
                    gz.len()
                );
                // a text compressed this little ends deflate blocks at `sym_end` (the
                // phase 7c-7 mutation check moves that end and this test fails)
                if text.len() > 65_280 && text.len() * 2 < gz.len() * 5 {
                    c.hit("crai: over one block, little compressed");
                }
            }
        } else {
            c.fail(format!("{w:?}: the reference did not write the CRAM"));
        }
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    c.finish(
        "differential_cram_index crai high entropy",
        seed,
        &[
            ("write ok", n),
            ("run same", n),
            ("crai: over one block, little compressed", n),
        ],
    );
}

// ---------------------------------------------------------------- the M5 lookup

/// `%Ns` expansion of an MD5 as htslib's cache and URL patterns do it (`%s`: the rest).
fn expand(pat: &str, m5: &str) -> String {
    let b = pat.as_bytes();
    let mut o = String::new();
    let mut rest = m5;
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' {
            let mut j = i + 1;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            if j < b.len() && b[j] == b's' {
                let n = pat[i + 1..j].parse::<usize>().unwrap_or(usize::MAX);
                let n = n.min(rest.len());
                o.push_str(&rest[..n]);
                rest = &rest[n..];
                i = j + 1;
                continue;
            }
        }
        o.push(char::from(b[i]));
        i += 1;
    }
    o
}

/// A wrong reference file for an MD5 whose right content is `seq`.
fn wrong_seq(r: &mut Rng, seq: &[u8]) -> (Vec<u8>, &'static str) {
    match r.below(4) {
        0 => {
            let mut s = seq.to_vec();
            if let Some(b) = s.first_mut() {
                *b = if *b == b'A' { b'C' } else { b'A' };
            }
            (s, "file: one base changed")
        }
        1 => (seq.to_ascii_lowercase(), "file: lower case"),
        2 => {
            let mut s = seq.to_vec();
            s.push(b'\n');
            (s, "file: a newline after")
        }
        _ => {
            let mut s = b">x\n".to_vec();
            s.extend_from_slice(seq);
            s.push(b'\n');
            (s, "file: FASTA")
        }
    }
}

/// The run folder's reference store: `REF_PATH` and `REF_CACHE` with `@` for the folder,
/// and the files (`None`: a folder) to make there.
struct Layout {
    rp: String,
    rc: String,
    files: Vec<(String, Option<Vec<u8>>)>,
}

fn rand_layout(r: &mut Rng, sqs: &[(String, Vec<u8>)], st: &mut Vec<&'static str>) -> Layout {
    const PATS: [&str; 5] = ["%s", "%2s/%s", "%2s/%2s/%s", "%3s/%s", "%1s/%s"];
    let prp = r.pick(&PATS);
    let prc = r.pick(&PATS);
    let mut files = Vec::new();
    for (m5, seq) in sqs {
        match r.below(10) {
            0..=5 => {
                files.push((format!("rp/{}", expand(prp, m5)), Some(seq.clone())));
                st.push("rp: right file");
            }
            6 => {
                let (w, what) = wrong_seq(r, seq);
                files.push((format!("rp/{}", expand(prp, m5)), Some(w)));
                st.push("rp: wrong file");
                st.push(what);
            }
            _ => {}
        }
        match r.below(20) {
            0..=1 => {
                files.push((format!("rc/{}", expand(prc, m5)), Some(seq.clone())));
                st.push("rc: right file");
            }
            2 => {
                let (w, what) = wrong_seq(r, seq);
                files.push((format!("rc/{}", expand(prc, m5)), Some(w)));
                st.push("rc: wrong file");
                st.push(what);
            }
            3 => {
                files.push((format!("rc/{}", expand(prc, m5)), None));
                st.push("rc: a folder in the way");
            }
            _ => {}
        }
    }
    let mut el = Vec::new();
    for _ in 0..=r.below(3) {
        el.push(match r.below(14) {
            0..=4 => {
                st.push("rp: URL= element");
                format!("URL=@/rp/{prp}")
            }
            5 => {
                st.push("rp: URL= other pattern");
                format!("URL=@/rp/{}", r.pick(&PATS))
            }
            6 => {
                st.push("rp: plain element with %s");
                format!("@/rp/{prp}")
            }
            7 => {
                st.push("rp: plain folder");
                "@/rp".into()
            }
            8 => {
                st.push("rp: URL=file: relative");
                format!("URL=file:rp/{prp}")
            }
            9 => {
                st.push("rp: missing folder");
                "URL=@/nope/%s".into()
            }
            10 => {
                st.push("rp: ./ or empty");
                r.pick(&["./", ""]).into()
            }
            11 => {
                st.push("rp: | prefix");
                format!("|URL=@/rp/{prp}")
            }
            12 => {
                st.push("rp: URL= naming a folder");
                "URL=@/rp/%2s".into()
            }
            _ => {
                st.push("rp: URL= without %s");
                "URL=@/rp".into()
            }
        });
    }
    let mut rp = el.join(";");
    if r.chance(20) {
        rp.push(';');
    }
    let rc = match r.below(12) {
        0 => {
            st.push("rc: empty value");
            String::new()
        }
        1 => {
            st.push("rc: no %s");
            "@/rc".into()
        }
        _ => format!("@/rc/{prc}"),
    };
    Layout { rp, rc, files }
}

/// `.tmp_<pid>_<n>_<time>` as `.tmp_X` (hts_open_tmpfile names).
fn tmp_names(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    let mut i = 0;
    while i < v.len() {
        if v[i..].starts_with(b".tmp_") {
            o.extend_from_slice(b".tmp_X");
            i += 5;
            while i < v.len() && (v[i].is_ascii_digit() || v[i] == b'_') {
                i += 1;
            }
        } else {
            o.push(v[i]);
            i += 1;
        }
    }
    o
}

/// A run's output with its folder `d` as `@` and the tmp names normalised.
fn at(o: Out, files: Files, d: &str) -> (Out, Files) {
    let f = |v: &[u8]| tmp_names(&replace_all(v, d.as_bytes(), b"@"));
    let (code, so, se) = o;
    let files = files
        .into_iter()
        .map(|(k, v)| (show(&tmp_names(k.as_bytes())), v))
        .collect();
    ((code, f(&so), f(&se)), files)
}

fn lookup_args(r: &mut Rng, st: &mut Vec<&'static str>) -> (Vec<String>, Kind) {
    let s = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_string()).collect() };
    match r.below(12) {
        10..=11 => {
            // two readers, one reference table (CRAM_OPT_SHARED_REF): the second finds what
            // the first looked up
            st.push("lookup: merge of two");
            // the duplicate @RG IDs get suffixes from lrand48 seeded with time(NULL) by
            // default (bam_sort.c:1657)
            let mut a = s(&["merge", "-O", "SAM", "-o", "-", "-s", "7"]);
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            a.extend(s(&["x.cram", "x.cram"]));
            (a, Kind::Sam)
        }
        0..=4 => {
            st.push("lookup: view");
            let mut a = s(&["view"]);
            if r.chance(50) {
                a.push("--no-PG".into());
            }
            a.push("x.cram".into());
            (a, Kind::Sam)
        }
        5 => {
            st.push("lookup: view -c");
            (s(&["view", "-c", "x.cram"]), Kind::Text)
        }
        6..=7 => {
            st.push("lookup: fastq");
            (s(&["fastq", "x.cram"]), Kind::Text)
        }
        8 => {
            st.push("lookup: depth");
            (s(&["depth", "-a", "x.cram"]), Kind::Text)
        }
        _ => {
            st.push("lookup: flagstat");
            (s(&["flagstat", "x.cram"]), Kind::Text)
        }
    }
}

fn lookup_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let ours = c.ours.clone();
    let cs = rand_contigs(r, 3, false);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &cs)).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let fa = make_dir.join("ref.fa").to_string_lossy().into_owned();
    let sam = sorted_sam(r, &cs, false);
    std::fs::write(make_dir.join("in.sam"), &sam.text).expect("in.sam");
    let ver = r.pick(&["version=2.1", "version=3.0", "version=3.1"]);
    let w: Vec<&str> = vec![
        "view",
        "-C",
        "--no-PG",
        "-T",
        fa.as_str(),
        "--output-fmt-option",
        ver,
        "-o",
        "x.cram",
        "in.sam",
    ];
    let wa: Vec<String> = w.iter().map(|x| (*x).to_string()).collect();
    match run_env(&reference, &make_dir, &wa, 300, &Refs::Empty) {
        Some(o) if o.0 == 0 => {}
        _ => {
            c.hit("write refused by the reference");
            return;
        }
    }
    if let Err(e) = ref_dirs_empty(&make_dir) {
        c.fail(format!("network safety (writer): {e}"));
        return;
    }
    c.hit("write ok");
    let hdr = make(&reference, &make_dir, &["view", "-H", "x.cram"]).1;
    let mut sqs: Vec<(String, Vec<u8>)> = Vec::new();
    for l in show(&hdr).lines().filter(|l| l.starts_with("@SQ\t")) {
        let tag = |t: &str| {
            l.split('\t')
                .find_map(|f| f.strip_prefix(t))
                .map(str::to_string)
        };
        if let (Some(sn), Some(m5)) = (tag("SN:"), tag("M5:"))
            && let Some(cg) = cs.iter().find(|x| x.name == sn)
        {
            sqs.push((m5, cg.up.clone()));
        }
    }
    if sqs.len() != cs.len() {
        c.fail(format!("the writer's header lacks M5 tags: {}", show(&hdr)));
        return;
    }
    if r.chance(75) {
        let _ = std::fs::remove_file(make_dir.join("ref.fa"));
        let _ = std::fs::remove_file(make_dir.join("ref.fa.fai"));
        c.hit("UR gone");
    }
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    let mut st = Vec::new();
    let lay = rand_layout(r, &sqs, &mut st);
    let mut runs = vec![lookup_args(r, &mut st)];
    if r.chance(40) {
        runs.push(if r.chance(50) {
            runs[0].clone()
        } else {
            lookup_args(r, &mut st)
        });
        st.push("lookup: second run");
    }
    let mut outs: [Vec<(Out, Files)>; 2] = [Vec::new(), Vec::new()];
    for (side, exe) in [(0, &reference), (1, &ours)] {
        let dir = base.join(if side == 0 { "r" } else { "o" });
        wipe(&dir);
        std::fs::create_dir_all(&dir).expect("side dir");
        std::fs::write(dir.join("x.cram"), &cram).expect("x.cram");
        for (p, d) in &lay.files {
            let path = dir.join(p);
            match d {
                Some(d) => {
                    std::fs::create_dir_all(path.parent().expect("parent")).expect("store dir");
                    std::fs::write(&path, d).expect("store file");
                }
                None => std::fs::create_dir_all(&path).expect("store folder"),
            }
        }
        let d = slash(&dir);
        let refs = Refs::Set(lay.rp.replace('@', &d), lay.rc.replace('@', &d));
        for (args, _) in &runs {
            let Some(o) = run_env(exe, &dir, args, 120, &refs) else {
                c.fail(format!("lookup {args:?}: a run did not end"));
                return;
            };
            outs[side].push(at(o, tree(&dir, &["x.cram"]), &d));
        }
    }
    let what = format!("REF_PATH={} REF_CACHE={}", lay.rp, lay.rc);
    let mut all = true;
    for (k, (args, kind)) in runs.iter().enumerate() {
        match judge(&outs[0][k], &outs[1][k], args, *kind) {
            Ok(maps) => {
                for m in maps {
                    c.hit(m);
                }
            }
            Err(e) => {
                let _ = std::fs::write(base.join("args.txt"), format!("{what}\n{args:?}\n"));
                c.fail(format!("lookup {what} run {k} {args:?}: {e}"));
                all = false;
                break;
            }
        }
    }
    if all {
        c.hit("lookup same");
        for s in st {
            c.hit(s);
        }
        let cached = outs[1].last().is_some_and(|(_, f)| {
            f.iter()
                .any(|(k, v)| k.starts_with("rc/") && matches!(v, Some((_, true))))
        });
        if cached {
            c.hit("lookup: cache written");
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn reference_lookup_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed ^ 0x005E_ED0F_4D35);
    let dir = tmpdir("p7c5m_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        lookup_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    let pct = |p: u64| by_chance(ok * p / 100);
    c.finish(
        "differential_cram_index lookup",
        seed,
        &[
            ("write ok", by_chance(n * 90 / 100)),
            ("lookup same", by_chance(ok * 90 / 100)),
            ("UR gone", pct(70)),
            ("rp: right file", pct(60)),
            ("rp: wrong file", pct(10)),
            ("rc: right file", pct(10)),
            ("rc: wrong file", pct(5)),
            ("rc: a folder in the way", pct(5)),
            ("rp: URL= element", pct(50)),
            ("rp: plain folder", pct(10)),
            ("rp: URL=file: relative", pct(10)),
            ("rp: URL= naming a folder", pct(10)),
            ("rp: | prefix", pct(10)),
            ("rc: empty value", pct(5)),
            ("lookup: second run", pct(35)),
            ("lookup: cache written", pct(20)),
            ("lookup: merge of two", pct(10)),
        ],
    );
}

// ---------------------------------------------------------------- shared tables, region ends

/// `text` with one more read past the end of its last contig (`len + 6`, after every read
/// `sorted_sam` places there), before the unplaced reads: with one read a slice it makes a
/// slice that starts past the end of its reference.
fn with_read_past_end(text: &[u8], cs: &[Contig]) -> Vec<u8> {
    let last = cs.last().expect("a contig");
    let line = format!(
        "rpast\t0\t{}\t{}\t30\t5M\t*\t0\t0\tACGTA\tIIIII",
        last.name,
        last.up.len() + 6
    );
    let t = show(text);
    let mut lines: Vec<&str> = t.lines().collect();
    let at = lines
        .iter()
        .position(|l| !l.starts_with('@') && l.split('\t').nth(2) == Some("*"))
        .unwrap_or(lines.len());
    lines.insert(at, &line);
    let mut o = lines.join("\n");
    o.push('\n');
    o.into_bytes()
}

/// One case of `shared_references_match_the_reference`.
fn shared_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let cs = rand_contigs(r, 3, false);
    std::fs::write(make_dir.join("ref.fa"), fasta_text(r, &cs)).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let fa = make_dir.join("ref.fa").to_string_lossy().into_owned();
    let sam = sorted_sam(r, &cs, true);
    std::fs::write(make_dir.join("in.sam"), with_read_past_end(&sam.text, &cs)).expect("in.sam");
    let ver = r.pick(&["version=2.1", "version=3.0", "version=3.1"]);
    let s = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_string()).collect() };
    let mut w = s(&["view", "-C", "--no-PG", "-T", fa.as_str()]);
    for o in [ver, "seqs_per_slice=1"] {
        w.extend(["--output-fmt-option".into(), o.to_string()]);
    }
    w.extend(["-o".into(), "x.cram".into(), "in.sam".into()]);
    match run_env(&reference, &make_dir, &w, 300, &Refs::Empty) {
        Some(o) if o.0 == 0 => {}
        _ => {
            c.hit("write refused by the reference");
            return;
        }
    }
    c.hit("write ok");
    let cram = std::fs::read(make_dir.join("x.cram")).expect("x.cram");
    // merge shares one table among its inputs, each a shared reader (whole sequences):
    // the slice past the end decodes (UR still there)
    let mut m = s(&["merge", "-O", "SAM", "-o", "-", "-s", "7"]);
    if r.chance(50) {
        m.push("--no-PG".into());
    }
    m.extend(s(&["x.cram", "x.cram"]));
    let only = vec![("x.cram".to_string(), cram.clone())];
    if pair(c, &base.join("merge"), &only, &m, Kind::Sam, "shared") {
        c.hit("merge of two same");
    }
    let fasta = std::fs::read(make_dir.join("ref.fa")).expect("ref.fa");
    let fai = std::fs::read(make_dir.join("ref.fa.fai")).expect("ref.fa.fai");
    // the UR target gone: with REF_PATH and REF_CACHE empty, only `-f` finds the bases
    let _ = std::fs::remove_file(make_dir.join("ref.fa"));
    let _ = std::fs::remove_file(make_dir.join("ref.fa.fai"));
    let inputs = vec![
        ("x.cram".to_string(), cram),
        ("f.fa".to_string(), fasta),
        ("f.fa.fai".to_string(), fai),
    ];
    let two = s(&["mpileup", "-f", "f.fa", "x.cram", "x.cram"]);
    let one = s(&["mpileup", "-f", "f.fa", "x.cram"]);
    // self-checks on the reference: without `-f` nothing decodes; with it, two inputs
    // decode (the second through the shared table, loading whole sequences, which the
    // first then finds) where one input fails on the slice past the end
    let run = |args: &[String], d: &str| {
        run_side(&reference, &base.join(d), &inputs, args, 120)
            .ok()
            .flatten()
            .map(|((code, _, _), _)| code)
    };
    let without = run(&s(&["mpileup", "x.cram", "x.cram"]), "pre1");
    let with = run(&two, "pre2");
    let alone = run(&one, "pre3");
    if without.is_some_and(|x| x != 0) && with == Some(0) {
        c.hit("the second input needs the shared table");
    }
    if alone.is_some_and(|x| x != 0) && with == Some(0) {
        c.hit("the slice past the end needs whole loads");
    }
    if pair(c, &base.join("two"), &inputs, &two, Kind::Text, "shared") {
        c.hit("mpileup -f of two same");
    }
    if pair(c, &base.join("one"), &inputs, &one, Kind::Text, "shared") {
        c.hit("mpileup -f of one same");
    }
}

/// `CRAM_OPT_SHARED_REF` where it decides the outcome. Each case's SAM gets a read past the
/// end of its last contig, written one read a slice, so one slice starts past the end of its
/// reference: a reader loading a portion of the reference fails there, a shared one loads the
/// whole sequence and decodes it (`fd->shared_ref`, cram_io.c `cram_get_ref`). `merge` of two
/// inputs shares one table (bam_sort.c:1270-1290); `mpileup -f` gives the FASTA to the first
/// CRAM input only and shares its table with the later ones (bam_plcmd.c:578-591), which the
/// case runs with the CRAM's UR target removed and `REF_PATH` / `REF_CACHE` empty, so the
/// second input decodes through the shared table or not at all. Self-checks on the reference:
/// it fails without `-f`, and with one input.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn shared_references_match_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed ^ 0x5A4E_D0EF);
    let dir = tmpdir("p7c5s_");
    let n = (iters() / 10).max(5);
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        shared_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write ok").copied().unwrap_or(0);
    let most = by_chance(ok * 90 / 100);
    c.finish(
        "differential_cram_index shared",
        seed,
        &[
            ("write ok", by_chance(n * 80 / 100)),
            ("merge of two same", most),
            ("the second input needs the shared table", most),
            ("the slice past the end needs whole loads", most),
            ("mpileup -f of two same", most),
            ("mpileup -f of one same", most),
        ],
    );
}

/// `reference -r` on a CRAM whose slices start where a region ends: the walk stops at the
/// first slice that starts after the region (reference.c:214, `ref_start > iter->end`), so
/// a slice starting at the region's last base still gives that base. Three reads of 10M at
/// 10, 100 and 200 on a 300-base contig, one read a slice, `embed_ref=1`; regions ending at
/// 100 and 200 and between; `-e` and MD mode. Fixed input, no seed.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn reference_region_ends_match_the_reference() {
    let mut c = Check::new();
    let dir = tmpdir("p7c5e_");
    let make_dir = dir.path().join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let reference = c.reference.clone();
    let mut r = Rng(20_272_399);
    let seq: Vec<u8> = rand_bases(&mut r, 300).into_bytes();
    let mut fa = b">c1\n".to_vec();
    for l in seq.chunks(60) {
        fa.extend_from_slice(l);
        fa.push(b'\n');
    }
    std::fs::write(make_dir.join("ref.fa"), &fa).expect("ref.fa");
    make(&reference, &make_dir, &["faidx", "ref.fa"]);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:300\n");
    for (k, p) in [10usize, 100, 200].into_iter().enumerate() {
        let s = show(&seq[p - 1..p + 9]);
        sam.push_str(&format!(
            "r{k}\t0\tc1\t{p}\t30\t10M\t*\t0\t0\t{s}\tIIIIIIIIII\n"
        ));
    }
    std::fs::write(make_dir.join("in.sam"), sam).expect("in.sam");
    let fa_path = make_dir.join("ref.fa").to_string_lossy().into_owned();
    make(
        &reference,
        &make_dir,
        &[
            "view",
            "-C",
            "--no-PG",
            "-T",
            &fa_path,
            "--output-fmt-option",
            "embed_ref=1",
            "--output-fmt-option",
            "seqs_per_slice=1",
            "-o",
            "x.cram",
            "in.sam",
        ],
    );
    make(&reference, &make_dir, &["index", "x.cram"]);
    let inputs: Vec<(String, Vec<u8>)> = ["x.cram", "x.cram.crai"]
        .iter()
        .map(|f| {
            (
                (*f).to_string(),
                std::fs::read(make_dir.join(f)).expect("input"),
            )
        })
        .collect();
    let mut k = 0;
    for reg in [
        "c1:50-100",
        "c1:100-100",
        "c1:95-200",
        "c1:150-200",
        "c1:101-199",
    ] {
        for e in [true, false] {
            let mut a = vec!["reference".to_string()];
            if e {
                a.push("-e".into());
            }
            a.extend(["-r".into(), reg.into(), "x.cram".into()]);
            k += 1;
            if pair(
                &mut c,
                &dir.path().join(format!("run{k}")),
                &inputs,
                &a,
                Kind::Text,
                "end",
            ) {
                c.hit("region end same");
            }
        }
    }
    c.finish(
        "differential_cram_index region ends",
        0,
        &[("region end same", 10)],
    );
}

// ---------------------------------------------------------------- compressed text

/// An xz stream of `raw` from the test writer: (bytes, stage).
fn xz_of(r: &mut Rng, raw: &[u8]) -> (Vec<u8>, &'static str) {
    let (check, what) = match r.below(4) {
        0 => (0, "xz: check none"),
        1 => (1, "xz: check CRC32"),
        2 => (4, "xz: check CRC64"),
        _ => (10, "xz: check SHA-256"),
    };
    let plan = if r.chance(20) {
        xzw::Plan::stored()
    } else {
        xzw::Plan::lzma(1 << (12 + r.below(10)))
    };
    let hs = xzw::HeaderSpec {
        comp_size: r.chance(30),
        uncomp_size: r.chance(30),
        padding: if r.chance(20) { 4 } else { 0 },
    };
    (xzw::xz(raw, &[], &plan, check, &hs), what)
}

/// The input of a compressed-text case: (bytes, content kind, file extension).
fn text_content(c: &Check, r: &mut Rng, make_dir: &Path) -> (Vec<u8>, &'static str, &'static str) {
    let cs = rand_contigs(r, 3, false);
    match r.below(100) {
        0..=34 => {
            let mut s = sorted_sam(r, &cs, false).text;
            if r.chance(10) {
                let keep = show(&s)
                    .lines()
                    .filter(|l| l.starts_with('@'))
                    .fold(String::new(), |mut a, l| {
                        a.push_str(l);
                        a.push('\n');
                        a
                    });
                s = keep.into_bytes();
            }
            (s, "sam", "sam")
        }
        35..=53 => {
            let bam = r.below(100) < 63;
            std::fs::write(make_dir.join("in.sam"), sorted_sam(r, &cs, false).text)
                .expect("in.sam");
            let (args, out): (Vec<&str>, &str) = if bam {
                (vec!["view", "-b", "--no-PG", "-o", "x.bam", "in.sam"], "x.bam")
            } else {
                (
                    vec![
                        "view",
                        "-C",
                        "--no-PG",
                        "--output-fmt-option",
                        "no_ref=1",
                        "-o",
                        "x.cram",
                        "in.sam",
                    ],
                    "x.cram",
                )
            };
            make(&c.reference, make_dir, &args);
            let d = std::fs::read(make_dir.join(out)).expect("made");
            if bam {
                (d, "bam", "bam")
            } else {
                (d, "cram", "cram")
            }
        }
        54..=67 => (fasta_text(r, &cs), "fasta", "fa"),
        68..=81 => {
            let mut s = String::new();
            for k in 0..r.below(30) {
                let l = 1 + r.below(80) as usize;
                s.push_str(&format!(
                    "@q{k}\n{}\n+\n{}\n",
                    rand_bases(r, l),
                    (0..l)
                        .map(|_| char::from(b'!' + r.below(42) as u8))
                        .collect::<String>()
                ));
            }
            (s.into_bytes(), "fastq", "fq")
        }
        82..=87 => (
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\n"
                .to_vec(),
            "vcf",
            "vcf",
        ),
        88..=93 => (Vec::new(), "empty", "sam"),
        _ => {
            let n = r.below(300) as usize;
            let v: Vec<u8> = (0..n).map(|_| r.below(256) as u8).collect();
            (v, "junk", "txt")
        }
    }
}

/// `raw` wrapped: (bytes, file suffix, stages).
fn wrap(
    r: &mut Rng,
    raw: &[u8],
    make_dir: &Path,
    bgzip: &Path,
    bzip2: Option<&PathBuf>,
    st: &mut Vec<&'static str>,
) -> (Vec<u8>, &'static str) {
    let mut w = r.below(100);
    if bzip2.is_none() && (54..=76).contains(&w) {
        w = 0;
    }
    match w {
        0..=39 => {
            let (d, what) = xz_of(r, raw);
            st.push("wrap: xz");
            st.push(what);
            (d, ".xz")
        }
        40..=53 => {
            let (mut d, what) = xz_of(r, raw);
            st.push(what);
            let dmg = match r.below(5) {
                0 => {
                    let i = 12 + r.below(d.len().saturating_sub(12) as u64) as usize;
                    if i < d.len() {
                        d[i] ^= 1 << r.below(8);
                    }
                    "xz: a bit flipped"
                }
                1 => {
                    d.truncate(r.below(d.len() as u64) as usize);
                    "xz: cut"
                }
                2 => {
                    d.extend_from_slice(b"trailing");
                    "xz: trailing bytes"
                }
                3 => {
                    d.extend_from_slice(&[0, 0, 0, 0]);
                    "xz: stream padding"
                }
                _ => {
                    let (e, _) = xz_of(r, raw);
                    d.extend_from_slice(&e);
                    "xz: two streams"
                }
            };
            st.push("wrap: xz damaged");
            st.push(dmg);
            (d, ".xz")
        }
        54..=76 => {
            let bz = bzip2.expect("bzip2");
            std::fs::write(make_dir.join("b.raw"), raw).expect("b.raw");
            let mut d = make(bz, make_dir, &["-c", "b.raw"]).1;
            st.push("wrap: bzip2");
            if raw.is_empty() {
                st.push("bzip2: empty stream");
            }
            if w >= 70 {
                if r.chance(50) {
                    let i = r.below(d.len() as u64) as usize;
                    d[i] ^= 1 << r.below(8);
                    st.push("bzip2: a bit flipped");
                } else {
                    d.truncate(r.below(d.len() as u64) as usize);
                    st.push("bzip2: cut");
                }
            }
            (d, ".bz2")
        }
        77..=84 => {
            std::fs::write(make_dir.join("b.raw"), raw).expect("b.raw");
            st.push("wrap: bgzf");
            (make(bgzip, make_dir, &["-c", "b.raw"]).1, ".gz")
        }
        85..=89 => {
            let mut d = vec![0x28, 0xB5, 0x2F, 0xFD];
            d.extend_from_slice(&raw[..raw.len().min(40)]);
            st.push("wrap: zstd magic");
            (d, ".zst")
        }
        90..=93 => {
            let mut d = vec![0x04, 0x22, 0x4D, 0x18];
            d.extend_from_slice(&raw[..raw.len().min(40)]);
            st.push("wrap: lz4 magic");
            (d, ".lz4")
        }
        _ => {
            st.push("wrap: none");
            (raw.to_vec(), "")
        }
    }
}

fn text_args(r: &mut Rng, kind: &str, f: &str, st: &mut Vec<&'static str>) -> (Vec<String>, Kind) {
    let s = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_string()).collect() };
    match kind {
        "fasta" => match r.below(5) {
            0 => {
                st.push("cmd: faidx");
                (s(&["faidx", f]), Kind::Text)
            }
            1 => {
                st.push("cmd: faidx region");
                (s(&["faidx", f, "chr1:1-20"]), Kind::Text)
            }
            2 => {
                st.push("cmd: dict");
                (s(&["dict", f]), Kind::Sam)
            }
            3 => {
                st.push("cmd: quickcheck");
                (s(&["quickcheck", "-v", f]), Kind::Text)
            }
            _ => {
                st.push("cmd: view");
                (s(&["view", "--no-PG", f]), Kind::Sam)
            }
        },
        "fastq" => match r.below(4) {
            0 => {
                st.push("cmd: fqidx");
                (s(&["fqidx", f]), Kind::Text)
            }
            1 => {
                st.push("cmd: import");
                (s(&["import", "--no-PG", f]), Kind::Sam)
            }
            2 => {
                st.push("cmd: fastq");
                (s(&["fastq", f]), Kind::Text)
            }
            _ => {
                st.push("cmd: view");
                (s(&["view", "--no-PG", f]), Kind::Sam)
            }
        },
        _ => match r.below(13) {
            0..=1 => {
                st.push("cmd: view");
                (s(&["view", "--no-PG", f]), Kind::Sam)
            }
            2 => {
                st.push("cmd: view -c");
                (s(&["view", "-c", f]), Kind::Text)
            }
            3 => {
                st.push("cmd: view -H");
                (s(&["view", "-H", f]), Kind::Sam)
            }
            4 => {
                st.push("cmd: view -b");
                (s(&["view", "-b", "--no-PG", f]), Kind::Bin)
            }
            5 => {
                st.push("cmd: flagstat");
                (s(&["flagstat", f]), Kind::Text)
            }
            6 => {
                st.push("cmd: quickcheck");
                (s(&["quickcheck", "-v", f]), Kind::Text)
            }
            7 => {
                st.push("cmd: fastq");
                (s(&["fastq", f]), Kind::Text)
            }
            8 => {
                st.push("cmd: stats");
                (s(&["stats", f]), Kind::Stats)
            }
            9 => {
                st.push("cmd: head");
                (s(&["head", f]), Kind::Sam)
            }
            10 => {
                st.push("cmd: depth");
                (s(&["depth", f]), Kind::Text)
            }
            11 => {
                if r.chance(50) {
                    st.push("cmd: sort");
                    (s(&["sort", "--no-PG", "-O", "sam", f]), Kind::Sam)
                } else {
                    st.push("cmd: collate");
                    (
                        s(&[
                            "collate",
                            "--no-PG",
                            "-O",
                            "--output-fmt",
                            "SAM",
                            "-T",
                            "ct",
                            f,
                        ]),
                        Kind::Sam,
                    )
                }
            }
            _ => {
                st.push("cmd: idxstats");
                (s(&["idxstats", f]), Kind::Text)
            }
        },
    }
}

fn text_case(c: &mut Check, r: &mut Rng, base: &Path, bgzip: &Path, bzip2: Option<&PathBuf>) {
    let make_dir = base.join("make");
    std::fs::create_dir_all(&make_dir).expect("make dir");
    let (raw, kind, ext) = text_content(c, r, &make_dir);
    let mut st: Vec<&'static str> = vec![match kind {
        "sam" => "content: sam",
        "bam" => "content: bam",
        "cram" => "content: cram",
        "fasta" => "content: fasta",
        "fastq" => "content: fastq",
        "vcf" => "content: vcf",
        "empty" => "content: empty",
        _ => "content: junk",
    }];
    let (data, suffix) = wrap(r, &raw, &make_dir, bgzip, bzip2, &mut st);
    let name = format!("x.{ext}{suffix}");
    let inputs = vec![(name.clone(), data)];
    for k in 0..=r.below(3) {
        let mut rs = st.clone();
        let (args, okind) = text_args(r, kind, &name, &mut rs);
        if pair(
            c,
            &base.join(format!("run{k}")),
            &inputs,
            &args,
            okind,
            "text",
        ) {
            c.hit("text same");
            for s in rs {
                c.hit(s);
            }
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn compressed_text_matches_the_reference() {
    let mut c = Check::new();
    let bgzip = c
        .reference
        .with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(bgzip.is_file(), "{} not found", bgzip.display());
    let bzip2 = std::env::var_os("OPAQS_BZIP2").map(PathBuf::from);
    if let Some(b) = &bzip2 {
        assert!(b.is_file(), "OPAQS_BZIP2: {} not found", b.display());
    } else {
        println!("OPAQS_BZIP2 not set: no bzip2 cases");
    }
    let seed = seed();
    let mut r = Rng(seed ^ 0x7E_A7_C0);
    let dir = tmpdir("p7c5t_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        text_case(&mut c, &mut r, &base, &bgzip, bzip2.as_ref());
        if c.fails.len() == before {
            wipe(&base);
        } else {
            kept(&base);
        }
    }
    let runs = n * 2;
    let pct = |p: u64| by_chance(runs * p / 100);
    let bz = |p: u64| if bzip2.is_some() { pct(p) } else { 0 };
    c.finish(
        "differential_cram_index text",
        seed,
        &[
            ("text same", by_chance(runs * 90 / 100)),
            ("wrap: xz", pct(40)),
            ("wrap: xz damaged", pct(14)),
            ("wrap: bzip2", bz(23)),
            ("wrap: bgzf", pct(8)),
            ("wrap: zstd magic", pct(5)),
            ("xz: check none", pct(13)),
            ("xz: check CRC32", pct(13)),
            ("xz: check CRC64", pct(13)),
            ("xz: check SHA-256", pct(13)),
            ("content: sam", pct(35)),
            ("content: bam", pct(12)),
            ("content: cram", pct(7)),
            ("content: fasta", pct(14)),
            ("content: fastq", pct(14)),
            ("cmd: view", pct(15)),
            ("cmd: depth", pct(4)),
            ("cmd: stats", pct(4)),
            ("cmd: faidx", pct(2)),
        ],
    );
}
