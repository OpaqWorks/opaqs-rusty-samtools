//! CRAM outputs in the differentials: running with the reference look-up pointed at empty
//! folders, the container walk, and the comparison of a CRAM of the reference with one of the
//! port. Moved here from `differential_cram_write.rs` in the second fix round, so
//! that the tests of the commands that write CRAM (`differential_edit.rs`,
//! `differential_sort.rs`) compare it the same way ([`settle`]).

use super::{Out, crlf_to_lf, threads};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

pub fn show(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

// ---------------------------------------------------------------- running

/// A run in `dir` with `REF_PATH` and `REF_CACHE` naming the empty folders `dir/refpath` and
/// `dir/refcache` (made here), under a time limit in seconds: `None` when it was reached.
pub fn run_env(exe: &Path, dir: &Path, args: &[String], limit: u64) -> Option<Out> {
    std::fs::create_dir_all(dir.join("refpath")).expect("refpath");
    std::fs::create_dir_all(dir.join("refcache")).expect("refcache");
    // (on a PC that is busy with other work a program that needs 0.3 s took 23: what does not end
    // in time gets a second, longer chance before anybody calls it a hang)
    let once = |args: &[&str], t| {
        run_env_once(exe, dir, args, limit, t)
            .or_else(|| run_env_once(exe, dir, args, limit * 8, t))
    };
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

// ---------------------------------------------------------------- comparing

pub fn replace_all(v: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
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
pub fn pg_normalise(v: &[u8], ours: bool) -> Vec<u8> {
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

pub fn line_diff(a: &[u8], b: &[u8]) -> String {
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

pub fn byte_diff(a: &[u8], b: &[u8]) -> String {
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

/// The header text the reference decodes from a CRAM file (`view -H --no-PG`), `@PG`
/// normalised.
pub fn header_of(reference: &Path, dir: &Path, name: &str, d: &[u8], ours: bool) -> Vec<u8> {
    let _ = std::fs::write(dir.join(name), d);
    let args = vec![
        "view".to_string(),
        "-H".into(),
        "--no-PG".into(),
        name.to_string(),
    ];
    let o = run_env(reference, dir, &args, 300).unwrap_or_default();
    let _ = std::fs::remove_file(dir.join(name));
    pg_normalise(&o.1, ours)
}

/// A CRAM output of the reference (`cr`) and of the port (`or`): byte for byte, or with
/// `@PG` written, the decoded header and every byte after the header container.
pub fn cram_same(
    reference: &Path,
    dir: &Path,
    cr: &[u8],
    or: &[u8],
    pg: bool,
) -> Result<(), String> {
    if cr == or {
        return Ok(());
    }
    if !pg {
        return Err(format!("CRAM bytes differ: {}", byte_diff(cr, or)));
    }
    let (cc, oc) = (containers(cr), containers(or));
    let (Some(ch), Some(oh)) = (cc.first(), oc.first()) else {
        return Err(format!("CRAM bytes differ: {}", byte_diff(cr, or)));
    };
    if cr.get(..26) != or.get(..26) {
        return Err("file definitions differ".into());
    }
    if cr[ch.end..] != or[oh.end..] {
        return Err(format!(
            "CRAM bytes after the header container differ: {}",
            byte_diff(&cr[ch.end..], &or[oh.end..])
        ));
    }
    let (hc, ho) = (
        header_of(reference, dir, "hc.cram", cr, false),
        header_of(reference, dir, "ho.cram", or, true),
    );
    if hc != ho {
        return Err(format!("decoded headers differ: {}", line_diff(&hc, &ho)));
    }
    Ok(())
}

// ---------------------------------------------------------------- CRAM structure

pub fn get_itf8(d: &[u8], p: &mut usize) -> Option<i64> {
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

pub fn get_ltf8(d: &[u8], p: &mut usize) -> Option<i64> {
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

/// One container of a CRAM file.
pub struct Cont {
    pub end: usize,
    pub ref_id: i64,
    pub slices: usize,
    pub methods: BTreeSet<u8>,
}

/// The containers after the file definition, as far as they parse.
pub fn containers(d: &[u8]) -> Vec<Cont> {
    let mut v = Vec::new();
    if d.len() < 26 || &d[..4] != b"CRAM" {
        return v;
    }
    let major = d[4];
    let mut p = 26;
    while p + 4 <= d.len() {
        let Ok(b4) = d[p..p + 4].try_into() else {
            break;
        };
        let len = i32::from_le_bytes(b4);
        p += 4;
        let mut hdr = || -> Option<i64> {
            let ref_id = get_itf8(d, &mut p)?;
            get_itf8(d, &mut p)?;
            get_itf8(d, &mut p)?;
            get_itf8(d, &mut p)?;
            if major >= 3 {
                get_ltf8(d, &mut p)?;
                get_ltf8(d, &mut p)?;
            } else {
                get_itf8(d, &mut p)?;
                get_ltf8(d, &mut p)?;
            }
            get_itf8(d, &mut p)?;
            let nl = get_itf8(d, &mut p)?;
            for _ in 0..nl.clamp(0, 100_000) {
                get_itf8(d, &mut p)?;
            }
            if major >= 3 {
                p += 4;
            }
            Some(ref_id)
        };
        let Some(ref_id) = hdr() else {
            break;
        };
        let Some(end) = usize::try_from(len).ok().and_then(|l| p.checked_add(l)) else {
            break;
        };
        if end > d.len() {
            break;
        }
        let (mut slices, mut methods) = (0, BTreeSet::new());
        let mut q = p;
        while q + 2 <= end {
            methods.insert(d[q]);
            if d[q + 1] == 2 {
                slices += 1;
            }
            q += 2;
            let blk = (|| {
                get_itf8(d, &mut q)?;
                let cs = usize::try_from(get_itf8(d, &mut q)?).ok()?;
                get_itf8(d, &mut q)?;
                Some(cs)
            })();
            let Some(cs) = blk else {
                break;
            };
            q += cs + if major >= 3 { 4 } else { 0 };
        }
        // the length of a CRAM 2 header container is short by the growth of its block's sizes
        // through the padding (cram_io.c:4796); the readers go by the block
        let end = if v.is_empty() && q <= d.len() {
            end.max(q)
        } else {
            end
        };
        v.push(Cont {
            end,
            ref_id,
            slices,
            methods,
        });
        p = end;
    }
    v
}

// ---------------------------------------------------------------- the older differentials

/// `args` with every request for CRAM output made one for SAM: the format of `-O` and
/// `--output-fmt`, `depad -C`, and names ending in `.cram`. `None` when there is none.
pub fn as_sam_args(args: &[&str]) -> Option<Vec<String>> {
    let cram = |v: &str| v.to_ascii_lowercase().starts_with("cram");
    let mut out: Vec<String> = Vec::new();
    let mut changed = false;
    for (i, a) in args.iter().enumerate() {
        let value = i > 0 && matches!(args[i - 1], "-O" | "--output-fmt");
        let depad = matches!(args.first(), Some(&"depad" | &"pad2unpad"));
        let new = if value && cram(a) {
            "sam".to_string()
        } else if a.strip_prefix("--output-fmt=").is_some_and(cram) {
            "--output-fmt=sam".into()
        } else if !a.starts_with("--") && a.strip_prefix("-O").is_some_and(cram) {
            "-Osam".into()
        } else if *a == "-C" && depad {
            "-s".into()
        } else if let Some(stem) = a.strip_suffix(".cram") {
            format!("{stem}.sam")
        } else {
            (*a).to_string()
        };
        changed |= new != *a;
        out.push(new);
    }
    changed.then_some(out)
}

fn unmapped(flag: &[u8]) -> bool {
    show(flag).parse::<u32>().is_ok_and(|f| f & 4 != 0)
}

/// A CIGAR as a CRAM reader gives it back: CRAM has no `=` and `X`, they come back as `M`,
/// neighbours of one kind come back as one, and an unmapped read has none.
pub fn cram_cigar(flag: &[u8], c: &[u8]) -> Vec<u8> {
    let mut ops: Vec<(u8, u64)> = Vec::new();
    let mut n = 0u64;
    for &b in c {
        if b.is_ascii_digit() {
            n = n * 10 + u64::from(b - b'0');
            continue;
        }
        let op = if matches!(b, b'=' | b'X') { b'M' } else { b };
        match ops.last_mut() {
            Some(l) if l.0 == op => l.1 += n,
            _ => ops.push((op, n)),
        }
        n = 0;
    }
    if c == b"*" || unmapped(flag) {
        return b"*".to_vec();
    }
    ops.iter()
        .flat_map(|(op, n)| format!("{n}{}", char::from(*op)).into_bytes())
        .collect()
}

/// A SAM output as text (an output named `.gz` is BGZF).
fn sam_text(v: &[u8]) -> Vec<u8> {
    if !v.starts_with(&[0x1f, 0x8b]) {
        return crlf_to_lf(v);
    }
    let mut t = Vec::new();
    let _ = flate2::read::MultiGzDecoder::new(v).read_to_end(&mut t);
    t
}

/// The records of a SAM output, sorted: the first eleven fields (the CIGAR of
/// [`cram_cigar`], MAPQ 0 for an unmapped read, for which CRAM holds none, and no RNEXT for
/// a read that is not paired, for which the reader drops it, cram_decode.c:2248), then the
/// tags but MD and NM (a CRAM reader makes its own) in alphabetical order.
fn records(sam: &[u8]) -> Vec<Vec<u8>> {
    let mut v: Vec<Vec<u8>> = sam_text(sam)
        .split(|&b| b == b'\n')
        .filter(|l| !l.is_empty() && !l.starts_with(b"@"))
        .map(|l| {
            let mut f: Vec<&[u8]> = l.split(|&b| b == b'\t').collect();
            let cigar = match f[..] {
                [_, flag, _, _, _, c, ..] => cram_cigar(flag, c),
                _ => Vec::new(),
            };
            if let Some(c) = f.get_mut(5) {
                *c = &cigar;
            }
            if f.len() > 4 && unmapped(f[1]) {
                f[4] = b"0";
            }
            if f.len() > 6 && show(f[1]).parse::<u32>().is_ok_and(|x| x & 1 == 0) {
                f[6] = b"*";
            }
            let mut tags = f.split_off(f.len().min(11));
            tags.retain(|t| !t.starts_with(b"MD:") && !t.starts_with(b"NM:"));
            tags.sort_unstable();
            f.extend(tags);
            f.join(&b'\t')
        })
        .collect();
    v.sort();
    v
}

/// The warnings of the port about containers written without a reference (ledger D17) taken
/// out of its stderr, and their number.
pub fn off_ref_warnings(err: &[u8]) -> (Vec<u8>, usize) {
    let mut n = 0;
    let mut o = Vec::with_capacity(err.len());
    for l in err.split_inclusive(|&b| b == b'\n') {
        if l.starts_with(b"[W::cram_encode_container] Read \"")
            && l.ends_with(b"is written without a reference, because it could not be read back\n")
        {
            n += 1;
        } else {
            o.extend_from_slice(l);
        }
    }
    (o, n)
}

/// Messages of level info (`--verbosity 4`) that cannot be equal: the line that prints the
/// address of C's `cram_fd` is taken out (ledger D5, the port does not print it), and the sizes
/// of the first block 0, the SAM header, are left out where the added `@PG` line is in it
/// (`with_pg`, D2).
pub fn info_lines(err: &[u8], with_pg: bool) -> Vec<u8> {
    const HEADER: &[u8] = b"[I::cram_compress_block3] Compressed block ID 0 from ";
    let mut o = Vec::with_capacity(err.len());
    let mut header = with_pg;
    for l in err.split_inclusive(|&b| b == b'\n') {
        if l.starts_with(b"[I::cram_populate_ref] Running cram_populate_ref on fd ") {
            continue;
        }
        if header && l.starts_with(HEADER) {
            header = false;
            o.extend_from_slice(HEADER);
            o.push(b'\n');
        } else {
            o.extend_from_slice(l);
        }
    }
    o
}

/// What samtools 1.25 says when `fixmate -M` has damaged the base-modification tags of a
/// record (ledger D17 (l)) and its CRAM writer meets them: taken out of its stderr. `None`
/// when it says nothing of the kind.
pub fn without_mm_damage(err: &[u8]) -> Option<Vec<u8>> {
    let mut o = Vec::with_capacity(err.len());
    let mut found = false;
    for l in err.split_inclusive(|&b| b == b'\n') {
        if l.starts_with(b"[E::bam_aux_next] Corrupted aux data for read ") {
            found = true;
        } else if !l.starts_with(b"[E::cram_encode_aux] Unsupported SAM aux type ")
            && !l.starts_with(b"[bam_mating] error while closing output file")
        {
            o.extend_from_slice(l);
        }
    }
    found.then_some(o)
}

/// Whether a program says that it met damaged tags on the way to a CRAM.
pub fn complains_of_tags(err: &[u8]) -> bool {
    err.split(|&b| b == b'\n').any(|l| {
        l.starts_with(b"[E::bam_aux_next] Corrupted aux data for read ")
            || l.starts_with(b"[E::cram_encode_aux] Unsupported SAM aux type ")
    })
}

/// [`settle`] for a run that ends alike with a failure in both programs: a CRAM of the port that
/// is cut short like the reference's, with other bytes in a container before the cut (ledger
/// D17). The reference must decode it to records of the port's SAM output (`sam`), as many as
/// its own holds; the port's bytes are then put in the reference's place.
pub fn settle_cut(
    reference: &Path,
    theirs: &mut Outputs,
    ours: &Outputs,
    sam: &Outputs,
) -> Result<(), String> {
    let is = |v: &[u8]| v.starts_with(b"CRAM");
    let tmp = super::tmpdir("cut_");
    let dir = tmp.path();
    let decoded = |v: &[u8]| -> Result<Vec<Vec<u8>>, String> {
        std::fs::write(dir.join("x.cram"), v).map_err(|e| e.to_string())?;
        let a = ["view", "--no-PG", "x.cram"].map(String::from);
        let d = run_env(reference, dir, &a, 300).ok_or("decoding did not end")?;
        Ok(records(&d.1))
    };
    let names: Vec<Option<String>> = std::iter::once(None)
        .chain(ours.1.keys().cloned().map(Some))
        .collect();
    for n in names {
        let (cr, or, text) = match &n {
            None => (theirs.0.clone(), &ours.0, Some(&sam.0)),
            Some(k) => {
                let stem = k.strip_suffix(".cram");
                let t = sam.1.get(&stem.map_or(k.clone(), |s| format!("{s}.sam")));
                (theirs.1.get(k).cloned().unwrap_or_default(), &ours.1[k], t)
            }
        };
        if !is(&cr) || !is(or) || cr == *or {
            continue;
        }
        let mut all = records(text.ok_or("no such output with SAM output")?);
        let (c, o) = (decoded(&cr)?, decoded(or)?);
        if c.len() != o.len() {
            return Err(format!(
                "{} records before the cut, {} in ours",
                c.len(),
                o.len()
            ));
        }
        for r in &o {
            let at = all.iter().position(|x| x == r).ok_or_else(|| {
                format!(
                    "a record before the cut that the SAM output lacks: {}",
                    show(r)
                )
            })?;
            all.swap_remove(at);
        }
        put(theirs, n.as_ref(), or);
    }
    Ok(())
}

/// Whether SAM output holds a record of read `q` with a NUL byte in it (tags that `fixmate -M`
/// of samtools 1.25 damaged without a word).
pub fn nul_in_record(sam: &Outputs, q: &str) -> bool {
    let name = [q.as_bytes(), b"\t"].concat();
    std::iter::once(&sam.0).chain(sam.1.values()).any(|t| {
        sam_text(t)
            .split(|&b| b == b'\n')
            .any(|l| l.starts_with(&name) && l.contains(&0))
    })
}

/// The read whose tags the port's CRAM writer refuses (ledger D17), by its stderr `err`.
pub fn refused_tags(err: &[u8]) -> Option<String> {
    show(err)
        .lines()
        .filter(|l| l.starts_with("[E::cram_encode_aux] "))
        .find_map(|l| l.split_once("(refused, ledger D17) in read \""))
        .map(|(_, q)| q.trim_end_matches('"').to_string())
}

/// Standard output and the output files of one run, by name.
pub type Outputs = (Vec<u8>, BTreeMap<String, Vec<u8>>);

/// The stage of [`settle`] for a CRAM with other bytes than the reference's: the caller has
/// to compare the same command with SAM output between the programs.
pub const BY_RECORDS: &str = "cram output: other bytes, the records of the SAM output";

/// The CRAM outputs of a command both programs ran, in a differential that compares its
/// outputs as they are: where the port's CRAM is the reference's ([`cram_same`], `@PG` lines
/// aside, ledger D2), the port's bytes are put in the reference's place, so that everything
/// the test does next compares equal. Where it is not (ledger D17, D6, or D13 with threads),
/// the reference must decode the port's CRAM to the records of the same command run with SAM
/// output (`sam`: the port's outputs of [`as_sam_args`], which the caller compares with the
/// reference's: [`BY_RECORDS`]). `Err` says why neither holds.
pub fn settle(
    reference: &Path,
    theirs: &mut Outputs,
    ours: &Outputs,
    sam: impl FnOnce() -> Option<Outputs>,
) -> Result<Vec<&'static str>, String> {
    let is = |v: &[u8]| v.starts_with(b"CRAM");
    let mut names: Vec<Option<&String>> = Vec::new();
    if is(&theirs.0) && is(&ours.0) {
        names.push(None);
    }
    names.extend(
        ours.1
            .iter()
            .filter(|(k, v)| is(v) && theirs.1.get(*k).is_some_and(|w| is(w)))
            .map(|(k, _)| Some(k)),
    );
    let mut stages = Vec::new();
    if names.is_empty() {
        return Ok(stages);
    }
    let tmp = super::tmpdir("cram_");
    let dir = tmp.path();
    let mut sam = Some(sam);
    let mut sam_out: Option<Outputs> = None;
    for n in names {
        let (cr, or) = match n {
            None => (theirs.0.clone(), &ours.0),
            Some(k) => (theirs.1[k].clone(), &ours.1[k]),
        };
        let Err(why) = cram_same(reference, dir, &cr, or, true) else {
            stages.push(if cr == *or {
                "cram output: byte for byte"
            } else {
                "cram output: the same but for @PG"
            });
            put(theirs, n, or);
            continue;
        };
        if let Some(f) = sam.take() {
            sam_out = f();
        }
        let Some(plain) = &sam_out else {
            return Err(format!("{why}; the command does not run with SAM output"));
        };
        let text = match n {
            None => Some(&plain.0),
            Some(k) => {
                let stem = k.strip_suffix(".cram");
                plain.1.get(&stem.map_or(k.clone(), |s| format!("{s}.sam")))
            }
        };
        let Some(text) = text else {
            return Err(format!("{why}; no such output with SAM output"));
        };
        std::fs::write(dir.join("o.cram"), or).map_err(|e| e.to_string())?;
        let a: Vec<String> = ["view", "--no-PG", "o.cram"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        let d = run_env(reference, dir, &a, 300).ok_or(format!("{why}; decoding did not end"))?;
        let (want, got) = (records(text), records(&d.1));
        if d.0 != 0 || want != got {
            return Err(format!(
                "{why}; the reference decodes the port's CRAM (exit {}) to other records than \
                 the command writes as SAM: {}",
                d.0,
                line_diff(&want.join(&b'\n'), &got.join(&b'\n'))
            ));
        }
        stages.push(BY_RECORDS);
        put(theirs, n, or);
    }
    Ok(stages)
}

/// The stage of a record the port's CRAM writer refuses where C stores it changed, with exit
/// status 0 or a message of its own (ledger D17, 7d-1), by the port's stderr: a CIGAR longer
/// than SEQ (`fixmate` of 1.25 makes one itself when it clips a read with an `N` or `D` that
/// hangs over the end of its contig), or a number beyond 32 bits. `Err` when the outputs of
/// the same command as SAM (`sam`) hold no such record; `None` when this is no such refusal.
pub fn refused_record(err: &[u8], sam: &Outputs) -> Option<Result<&'static str, String>> {
    let e = show(err);
    let by_cigar =
        e.contains("[E::process_one_read] CIGAR and query sequence are of different length");
    if !by_cigar && !e.contains("does not fit the 32 bits CRAM stores (htslib cuts it; refused") {
        return None;
    }
    let bad = |l: &str| {
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('@') || f.len() < 11 {
            return false;
        }
        if !by_cigar {
            let far = |x: &str| x.parse::<i64>().is_ok_and(|v| i32::try_from(v).is_err());
            return far(f[3]) || far(f[7]) || far(f[8]);
        }
        let (mut n, mut len) = (0usize, 0usize);
        for ch in f[5].bytes() {
            if ch.is_ascii_digit() {
                n = n * 10 + usize::from(ch - b'0');
            } else {
                len += if b"MIS=X".contains(&ch) { n } else { 0 };
                n = 0;
            }
        }
        f[9] != "*" && f[5] != "*" && len != f[9].len()
    };
    let found = std::iter::once(&sam.0)
        .chain(sam.1.values())
        .any(|t| show(&sam_text(t)).lines().any(bad));
    Some(if !found {
        Err(format!(
            "the CRAM writer refuses, and no record of the SAM output says why\n{e}"
        ))
    } else if by_cigar {
        Ok("d17-cram-cigar-longer-than-seq")
    } else {
        Ok("d17-cram-beyond-32-bits")
    })
}

fn put(o: &mut Outputs, name: Option<&String>, v: &[u8]) {
    match name {
        None => o.0 = v.to_vec(),
        Some(k) => {
            o.1.insert(k.clone(), v.to_vec());
        }
    }
}
