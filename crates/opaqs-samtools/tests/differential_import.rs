//! Differential tests against the reference samtools binary, through the built
//! EXE: htslib's FASTA / FASTQ reader (`fastq_parse1` with its `fastq_*` options) under
//! `import` and under the other commands that read records (`view`, `flagstat`, `sort`,
//! `collate`, `fastq`, `head`, `reset`, `addreplacerg`).
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_import -- --ignored --nocapture --test-threads 1`.
//!
//! Inputs are FASTQ / FASTA texts written here (CASAVA comments, `/1` `/2` suffixes,
//! Illumina names with a UMI, SRA names, SAM-style tags in the comment, multi-line entries,
//! CRLF, empty files, damaged entries), plain, gzip (flate2) or BGZF (the reference's
//! `bgzip`). Each program runs in its own copy of the case folder. Compared for every run:
//! exit status, stdout, the whole stderr (getopt lines translated to glibc's, D3; the
//! Windows strerror wordings, and "No error" for an errno of 0, to glibc's, D5) and every
//! file the run made, BGZF and gzip after inflating (D1). Mapped by name:
//! * `d2-pg-line`: a run that writes `@PG` is compared without its `@PG` lines (SAM text);
//! * `threads-change-reference` (D13): with `-@` the reference's run without it decides;
//! * `d17-casava-aux` (D17 (r), proposed): with CASAVA and aux parsing both on, C starts
//!   the tag scan inside the CASAVA field and drops the first tag after the barcode; the
//!   port is compared with the reference's run on the input with the separator after each
//!   such barcode written twice (where C's scan then starts at the tag, as the port's does).
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::fn_params_excessive_bools,
    clippy::struct_excessive_bools,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::many_single_char_names,
    clippy::cast_possible_wrap,
    clippy::range_plus_one,
    clippy::struct_field_names
)]

mod diff_harness;
use diff_harness::*;
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::Path;

type Files = BTreeMap<String, Vec<u8>>;

/// The long options of bam_import.c (for the getopt translation, D3).
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    if cmd != "import" {
        return None;
    }
    let mut v = global_lopts(*b"-\0O\0-@");
    v.extend([
        ("no-PG", 0, 9),
        ("i1", 1, 1),
        ("i2", 1, 2),
        ("r1", 1, i32::from(b'1')),
        ("r2", 1, i32::from(b'2')),
        ("rg", 1, i32::from(b'R')),
        ("rg-line", 1, i32::from(b'r')),
        ("order", 1, 3),
        ("barcode-tag", 1, 4),
        ("quality-tag", 1, 5),
        ("UMI-tag", 1, 6),
        ("name2", 0, i32::from(b'N')),
        ("umi", 0, i32::from(b'U')),
        ("allow-empty", 0, i32::from(b'E')),
    ]);
    Some(v)
}

// ---------------------------------------------------------------- C's comment rules

/// C `isspace` in the C locale.
fn isspace_c(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

/// Where `fastq_parse1` puts the comment of a name line (`line` without its newline):
/// after the name token (with NAME2: after the second token) and the white space behind it.
fn comment_start(line: &[u8], sra: bool) -> usize {
    let l = line.len();
    let nul = line.iter().position(|&c| c == 0).unwrap_or(l);
    let mut i = 0;
    if sra && let Some(mut cp) = line[..nul].iter().position(|&c| c == b' ' || c == b'\t') {
        while cp < l && (line[cp] == b' ' || line[cp] == b'\t') {
            cp += 1;
        }
        // C writes '@' at cp - 1 and starts its scan there; that byte is no white space
        i = cp;
    }
    while i < l && !isspace_c(line[i]) {
        i += 1;
    }
    if i < l {
        i += 1;
    }
    while i < l && isspace_c(line[i]) {
        i += 1;
    }
    i
}

/// The CASAVA barcode of a comment as `fastq_parse1` finds it: the offset (in the comment)
/// of the white space that ends it, when one does.
fn casava_barcode_end(c: &[u8]) -> Option<(usize, usize)> {
    if c.len() <= 6 || (c[1] | c[3]) != b':' || !c[0].is_ascii_digit() {
        return None;
    }
    let mut k = 4;
    while k < c.len() && isspace_c(c[k]) {
        k += 1;
    }
    if k < c.len() && (c[k] == b'+' || c[k] == b'-') {
        if c[k] == b'-' {
            return None; // a negative control number (a "-0" is too rare to bother)
        }
        k += 1;
    }
    let d0 = k;
    while k < c.len() && c[k].is_ascii_digit() {
        k += 1;
    }
    if k == d0 || k >= c.len() || c[k] != b':' {
        return None;
    }
    let bc = k + 1;
    if c.get(bc).is_some_and(u8::is_ascii_digit) {
        return None;
    }
    let mut e = bc;
    while e < c.len() && !isspace_c(c[e]) {
        e += 1;
    }
    (e < c.len()).then_some((bc, e))
}

/// The D17 (r) oracle line: the white space after a CASAVA barcode written twice, so that
/// C's scan, which starts `barcode_len` bytes into the comment, reaches the first tag.
/// `None` when the line needs no change; `Err` when C's first field could pass for a tag
/// there (the oracle does not hold; never made by the generator).
fn oracle_line(line: &[u8], sra: bool) -> Result<Option<Vec<u8>>, ()> {
    let cs = comment_start(line, sra);
    let c = &line[cs..];
    let Some((bc, e)) = casava_barcode_end(c) else {
        return Ok(None);
    };
    let blen = e + 1 - bc;
    // C's first word at c[blen..]: it must not look like a tag
    let q = blen;
    if c.len() - q >= 5
        && c[q] >= b'!'
        && c[q] < 0x80
        && c[q + 1] >= b'!'
        && c[q + 1] < 0x80
        && (c[q + 2] | c[q + 4]) == b':'
    {
        return Err(());
    }
    let mut o = line[..cs + e + 1].to_vec();
    o.push(line[cs + e]);
    o.extend_from_slice(&line[cs + e + 1..]);
    Ok(Some(o))
}

// ---------------------------------------------------------------- generators

const LETTERS: &[u8] = b"ACGTNacgtn";

fn rand_seq(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            if r.chance(3) {
                b"=*.-RYKM"[r.below(8) as usize]
            } else {
                LETTERS[r.below(LETTERS.len() as u64) as usize]
            }
        })
        .collect()
}

fn rand_qual(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            if r.chance(2) {
                b"\x7f \x80\x21@+"[r.below(6) as usize]
            } else {
                b'!' + r.below(60) as u8
            }
        })
        .collect()
}

fn rand_alpha(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGTN"[r.below(5) as usize]).collect()
}

/// A read name (without the `@`/`>` prefix).
fn rand_name(r: &mut Rng, k: usize) -> Vec<u8> {
    let mut n: Vec<u8> = match r.below(10) {
        0..=3 => format!("r{k}").into_bytes(),
        4..=6 => {
            // Illumina: 7 fields, then maybe a UMI field and a #index
            let mut s = format!(
                "M{}:{}:FC{}:1:{}:{}:{}",
                r.below(3),
                r.below(9),
                r.below(5),
                1100 + r.below(5),
                r.below(3000),
                k
            )
            .into_bytes();
            if r.chance(70) {
                s.push(b':');
                let u = {
                    let n = 1 + r.below(8) as usize;
                    rand_alpha(r, n)
                };
                s.extend_from_slice(&u);
                if r.chance(30) {
                    s.push(b"+-1"[r.below(3) as usize]);
                    s.extend_from_slice(&{
                        let n = 1 + r.below(4) as usize;
                        rand_alpha(r, n)
                    });
                }
            }
            if r.chance(20) {
                s.extend_from_slice(format!("#{}", r.below(3)).as_bytes());
            }
            s
        }
        7 => format!("SRR{}.{k}", 100 + r.below(9)).into_bytes(),
        8 => match r.below(4) {
            0 => Vec::new(),
            1 => b"a/b".to_vec(),
            2 => format!("x{k}:y").into_bytes(),
            _ => "L".repeat(240 + r.below(30) as usize).into_bytes(),
        },
        _ => format!("q{}_{k}", r.below(4)).into_bytes(),
    };
    if r.chance(35) {
        n.extend_from_slice(
            r.pick(&["/1", "/2", "/1", "/2", "/3", "/0", "/x"])
                .as_bytes(),
        );
    }
    n
}

/// One field of a comment.
fn rand_field(r: &mut Rng) -> Vec<u8> {
    match r.below(16) {
        0..=2 => {
            let d = r.pick(&["1", "2", "3", "0"]);
            let f = r.pick(&["N", "Y", "N", "X"]);
            let ctl = r.pick(&["0", "0", "7", "12"]);
            let bc: Vec<u8> = match r.below(6) {
                0 => r.pick(&["0", "2"]).as_bytes().to_vec(),
                1 => {
                    let mut b = {
                        let n = 2 + r.below(4) as usize;
                        rand_alpha(r, n)
                    };
                    b.push(b'+');
                    b.extend_from_slice(&{
                        let n = 1 + r.below(4) as usize;
                        rand_alpha(r, n)
                    });
                    b
                }
                _ => {
                    let n = 1 + r.below(8) as usize;
                    rand_alpha(r, n)
                }
            };
            [format!("{d}:{f}:{ctl}:").as_bytes(), &bc].concat()
        }
        3 => format!("XX:i:{}", r.below(300) as i64 - 150).into_bytes(),
        4 => format!("XY:Z:v{}", r.below(9)).into_bytes(),
        5 => b"RG:Z:grp1".to_vec(),
        6 => r
            .pick(&[
                "ZF:f:1.5",
                "ZD:d:-2e3",
                "AA:A:q",
                "HH:H:A1B2",
                "BB:B:c,1,-2",
                "BI:B:I,7",
            ])
            .as_bytes()
            .to_vec(),
        7 => r
            .pick(&[
                "XX:i:",
                "X:Z:a",
                "1:2:3",
                "HH:H:ABC",
                "BB:B:q,1",
                "QQ:i:99999999999",
                "ZZ:Q:x",
            ])
            .as_bytes()
            .to_vec(),
        8 => r
            .pick(&[
                "length=4",
                "foo",
                "BC:Z:ACGT",
                "QT:Z:IIII",
                "MD:Z:4",
                "ia:i:3",
            ])
            .as_bytes()
            .to_vec(),
        9 => b"OX:Z:TT".to_vec(),
        _ => format!("w{}", r.below(5)).into_bytes(),
    }
}

fn rand_comment(r: &mut Rng) -> Vec<u8> {
    let n = 1 + r.below(4) as usize;
    let mut c = Vec::new();
    for k in 0..n {
        if k > 0 {
            c.push(if r.chance(80) { b'\t' } else { b' ' });
        }
        c.extend_from_slice(&rand_field(r));
    }
    c
}

/// One generated input: the text and its D17 (r) oracle text.
struct Text {
    text: Vec<u8>,
    oracle: Vec<u8>,
    oracle_ok: bool,
    damaged: bool,
}

/// A FASTQ or FASTA text of `n` entries; `sra` says how the oracle splits the names.
fn rand_text(r: &mut Rng, fastq: bool, n: usize, sra: bool, names: Option<&[Vec<u8>]>) -> Text {
    let mut t = Text {
        text: Vec::new(),
        oracle: Vec::new(),
        oracle_ok: true,
        damaged: false,
    };
    for k in 0..n {
        let mut line = vec![if fastq { b'@' } else { b'>' }];
        match names {
            Some(v) => line.extend_from_slice(&v[k % v.len()]),
            None => line.extend_from_slice(&rand_name(r, k)),
        }
        if r.chance(15) && !line.contains(&b' ') {
            // SRA: run.number, then the read's own name
            let mut s = format!("{}SRR{}.{k}", line[0] as char, r.below(9)).into_bytes();
            s.extend_from_slice(if r.chance(70) { b" " } else { b" \t" });
            s.extend_from_slice(&line[1..]);
            line = s;
        }
        if r.chance(70) {
            line.push(if r.chance(80) { b' ' } else { b'\t' });
            line.extend_from_slice(&rand_comment(r));
        }
        let ol = match oracle_line(&line, sra) {
            Ok(Some(o)) => o,
            Ok(None) => line.clone(),
            Err(()) => {
                t.oracle_ok = false;
                line.clone()
            }
        };
        let len = if r.chance(5) {
            0
        } else {
            1 + r.below(12) as usize
        };
        let seq = rand_seq(r, len);
        let mut body = Vec::new();
        if fastq {
            let split = |r: &mut Rng, v: &[u8], out: &mut Vec<u8>| {
                if v.len() > 2 && r.chance(10) {
                    let m = 1 + r.below(v.len() as u64 - 1) as usize;
                    out.extend_from_slice(&v[..m]);
                    out.push(b'\n');
                    out.extend_from_slice(&v[m..]);
                } else {
                    out.extend_from_slice(v);
                }
                out.push(b'\n');
            };
            split(r, &seq, &mut body);
            body.extend_from_slice(if r.chance(10) { b"+again\n" } else { b"+\n" });
            let mut q = rand_qual(r, len);
            if r.chance(3) {
                // damage: one quality more than bases, or one less
                if r.chance(50) || q.is_empty() {
                    q.push(b'I');
                } else {
                    q.pop();
                }
                t.damaged = true;
            }
            split(r, &q, &mut body);
        } else {
            let mut i = 0;
            while i < seq.len() {
                let w = 1 + r.below(6) as usize;
                body.extend_from_slice(&seq[i..(i + w).min(seq.len())]);
                body.push(b'\n');
                i += w;
                if r.chance(5) {
                    body.push(b'\n');
                }
            }
        }
        for (dst, l) in [(&mut t.text, &line), (&mut t.oracle, &ol)] {
            dst.extend_from_slice(l);
            dst.push(b'\n');
            dst.extend_from_slice(&body);
        }
    }
    if r.chance(4) && !t.text.is_empty() {
        // damage: a line that is no entry, or a cut
        if r.chance(50) {
            t.text.extend_from_slice(b"garbage\nAC\n");
            t.oracle.extend_from_slice(b"garbage\nAC\n");
        } else {
            let cut = r.below(t.text.len() as u64) as usize;
            let extra = t.oracle.len() - t.text.len();
            t.text.truncate(cut);
            // the same entries are cut in the oracle text (it holds the doubled bytes)
            t.oracle.truncate((cut + extra).min(t.oracle.len()));
            t.oracle_ok = false;
        }
        t.damaged = true;
    }
    if r.chance(8) {
        let crlf = |v: &[u8]| {
            let mut o = Vec::with_capacity(v.len() + 16);
            for &c in v {
                if c == b'\n' {
                    o.push(b'\r');
                }
                o.push(c);
            }
            o
        };
        t.text = crlf(&t.text);
        t.oracle = crlf(&t.oracle);
    }
    t
}

fn gzip(d: &[u8]) -> Vec<u8> {
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
    e.write_all(d).expect("gz");
    e.finish().expect("gz")
}

fn bgzip(exe: &Path, d: &[u8]) -> Vec<u8> {
    use std::process::{Command, Stdio};
    let bg = exe.with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    let mut child = Command::new(&bg)
        .arg("-c")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("bgzip");
    let mut w = child.stdin.take().expect("stdin");
    let data = d.to_vec();
    let th = std::thread::spawn(move || {
        let _ = w.write_all(&data);
    });
    let out = child.wait_with_output().expect("bgzip");
    let _ = th.join();
    out.stdout
}

/// All gzip members of a stream inflated (BGZF too); the bytes as they are when not gzip.
fn inflate(v: &[u8]) -> Vec<u8> {
    if !v.starts_with(&[0x1f, 0x8b]) {
        return v.to_vec();
    }
    let mut o = Vec::new();
    let mut d = flate2::read::MultiGzDecoder::new(v);
    match d.read_to_end(&mut o) {
        Ok(_) => o,
        Err(_) => v.to_vec(),
    }
}

// ---------------------------------------------------------------- running and comparing

fn run_side(
    exe: &Path,
    dir: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    stdin: Option<(&str, bool)>,
) -> (Out, Files) {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("side dir");
    for (n, d) in inputs {
        std::fs::write(dir.join(n), d).expect("input");
    }
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    let st = stdin.map(|(n, p)| (dir.join(n), p));
    let o = run_in_stdin(exe, dir, &a, st.as_ref().map(|(p, b)| (p.as_path(), *b)));
    let mut files = Files::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let n = e.file_name().to_string_lossy().into_owned();
        if inputs.iter().any(|(i, _)| *i == n) || !e.path().is_file() {
            continue;
        }
        // a temporary file of a failed collate (prefix `ct`): the reference leaves them all, the
        // port removes them on every path (ledger D19, checked by differential_sort)
        if n.starts_with("ct.") && n.ends_with(".bam") {
            continue;
        }
        files.insert(n, std::fs::read(e.path()).unwrap_or_default());
    }
    (o, files)
}

/// Without its `@PG` lines (ledger D2), for SAM text.
fn no_pg(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    for l in v.split_inclusive(|&c| c == b'\n') {
        if !l.starts_with(b"@PG\t") {
            o.extend_from_slice(l);
        }
    }
    o
}

/// The stderr of the reference with glibc's text for an errno of 0.
fn errno0(v: &[u8]) -> Vec<u8> {
    let s = crlf_to_lf(v);
    let mut o = Vec::with_capacity(s.len());
    for l in s.split_inclusive(|&c| c == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        match body.strip_suffix(b": No error") {
            Some(h) => {
                o.extend_from_slice(h);
                o.extend_from_slice(b": Success");
                o.extend_from_slice(&l[body.len()..]);
            }
            None => o.extend_from_slice(l),
        }
    }
    o
}

fn same(r: &(Out, Files), o: &(Out, Files), args: &[String], pg: bool) -> Result<(), String> {
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    let ((rc, rout, rerr), rf) = r;
    let ((oc, oout, oerr), of) = o;
    if rc != oc {
        return Err(format!(
            "exit {rc} vs {oc}\n--- ref\n{}--- ours\n{}",
            String::from_utf8_lossy(rerr),
            String::from_utf8_lossy(oerr)
        ));
    }
    let fix = |v: &[u8]| {
        let v = inflate(v);
        if pg { no_pg(&v) } else { v }
    };
    // a BGZF output is the reference's byte for byte (ledger D1 ended for
    // libdeflate outputs) unless @PG lines were taken out of it (D2): then content only
    let bgzf_bytes_differ =
        |r: &[u8], o: &[u8]| !pg && r.starts_with(&[0x1f, 0x8b, 8, 4]) && r != o;
    if bgzf_bytes_differ(rout, oout) {
        return Err("stdout: same content, BGZF bytes differ".to_string());
    }
    if fix(rout) != fix(oout) {
        return Err(format!(
            "stdout differs\n--- ref\n{}\n--- ours\n{}",
            String::from_utf8_lossy(&fix(rout)),
            String::from_utf8_lossy(&fix(oout))
        ));
    }
    compare_stderr(&errno0(rerr), oerr, &a, long_options)?;
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("output files {rk:?} vs {ok:?}"));
    }
    for (n, rd) in rf {
        if fix(rd) == fix(&of[n]) && bgzf_bytes_differ(rd, &of[n]) {
            return Err(format!("file {n}: same content, BGZF bytes differ"));
        }
        if fix(rd) != fix(&of[n]) {
            return Err(format!(
                "file {n} differs\n--- ref\n{}\n--- ours\n{}",
                String::from_utf8_lossy(&fix(rd)),
                String::from_utf8_lossy(&fix(&of[n]))
            ));
        }
    }
    Ok(())
}

fn without_threads(args: &[String]) -> Vec<String> {
    let mut o = Vec::new();
    let mut i = 0;
    while i < args.len() {
        if args[i] == "-@" {
            i += 2;
            continue;
        }
        o.push(args[i].clone());
        i += 1;
    }
    o
}

/// What a case needs to know about itself.
#[derive(Default)]
struct Facts {
    /// `@PG` lines are written (no `--no-PG`): compared without them (D2)
    pg: bool,
    threads: bool,
    /// CASAVA and aux parsing both on: the D17 (r) oracle input is used
    casava_aux: bool,
}

/// Ledger D17 (2026-12-23): `import` ends with 1 where samtools 1.25 has 0 after a header line
/// it could not use or an output it could not open (everything else is the same), or when three or more inputs of different
/// length end so that C's sum of the ends is the number of files (the port adds the message;
/// the reference itself counts the records of each input). `None`: another difference.
fn import_says_1(
    reference: &Path,
    base: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    r: &(Out, Files),
    o: &(Out, Files),
    pg: bool,
) -> Option<&'static str> {
    const UNEVEN: &str = "samtools import: input files with differing number of records\n";
    if args.first().is_none_or(|a| a != "import") || r.0.0 != 0 || o.0.0 != 1 {
        return None;
    }
    let mut as_if = o.clone();
    as_if.0.0 = 0;
    let said = String::from_utf8_lossy(&o.0.2).into_owned();
    if !said.contains(UNEVEN) {
        let line = said.contains("\"-r RG-LINE\" option contained no ID field")
            || said.contains("[E::sam_hrecs_")
            || said.contains("[E::sam_hdr_add_lines]")
            || said.contains("[E::hts_open_format] Failed to open file");
        return (line && same(r, &as_if, args, pg).is_ok()).then_some("d17-import-header-line");
    }
    as_if.0.2 = said.replacen(UNEVEN, "", 1).into_bytes();
    let count = |(name, _): &(String, Vec<u8>)| {
        let a = ["view".to_string(), "-c".to_string(), name.clone()];
        run_side(reference, &base.join("n"), inputs, &a, None).0.1
    };
    let n: std::collections::BTreeSet<Vec<u8>> = inputs.iter().map(count).collect();
    let uneven = inputs.len() > 2 && n.len() > 1;
    (uneven && same(r, &as_if, args, pg).is_ok()).then_some("d17-import-uneven-inputs")
}

/// One case: the port's run against the reference's (on the oracle inputs for D17 (r)).
fn case(
    c: &mut Check,
    base: &Path,
    inputs: &[(String, Vec<u8>)],
    oracle_inputs: &[(String, Vec<u8>)],
    args: &[String],
    stdin: Option<(&str, bool)>,
    f: &Facts,
) {
    let (ours, reference) = (c.ours.clone(), c.reference.clone());
    let o = run_side(&ours, &base.join("o"), inputs, args, stdin);
    let oerr = String::from_utf8_lossy(&o.0.2).into_owned();
    if oerr.contains("refused") {
        kept(base);
        c.fail(format!(
            "{args:?}: a refusal the random runs never call for\n{oerr}"
        ));
        return;
    }
    let ins = if f.casava_aux { oracle_inputs } else { inputs };
    let r = run_side(&reference, &base.join("r"), ins, args, stdin);
    let res = same(&r, &o, args, f.pg);
    match res {
        Ok(()) => {
            c.hit(if f.casava_aux {
                "d17-casava-aux"
            } else {
                "same"
            });
            if f.pg {
                c.hit("d2-pg-line");
            }
            if o.0.0 == 0 {
                c.hit("ran-to-the-end");
            }
        }
        Err(m) => {
            if let Some(stage) = import_says_1(&reference, base, inputs, args, &r, &o, f.pg) {
                c.hit(stage);
                return;
            }
            if f.threads {
                let r1 = run_side(
                    &reference,
                    &base.join("r1"),
                    ins,
                    &without_threads(args),
                    stdin,
                );
                if same(&r1, &o, args, f.pg).is_ok() {
                    c.hit("threads-change-reference");
                    return;
                }
            }
            kept(base);
            c.fail(format!("{args:?}: {m}"));
        }
    }
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir()
        .expect("tmp")
}

/// A random `--input-fmt-option`.
fn rand_in_opt(r: &mut Rng) -> String {
    r.pick(&[
        "fastq_casava",
        "fastq_aux",
        "fastq_aux=XX,RG",
        "fastq_aux=",
        "fastq_name2",
        "fastq_umi",
        "fastq_umi=OX",
        "fastq_umi=R",
        "fastq_umi_regex=^([^:]+):",
        "fastq_umi_regex=([ACGT]+)$",
        "fastq_umi_regex=:([^:]*)$",
        "fastq_umi_regex=(",
        "fastq_barcode=OX",
        "FASTQ_CASAVA",
        "filter=flag==4",
        "fastq_rnum",
    ])
    .to_string()
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fastx_input_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let iters = iters();
    let dir = tmpdir("p6b_");
    for it in 0..iters {
        let base = dir.path().join(format!("c{it}"));
        std::fs::create_dir_all(&base).expect("case");
        let mut f = Facts::default();
        let fastq = r.chance(75);
        c.hit(if fastq { "fastq-input" } else { "fasta-input" });
        let import = r.chance(55);
        let mut args: Vec<String> = Vec::new();
        let mut in_opts: Vec<String> = Vec::new();
        for _ in 0..r.below(3) {
            in_opts.push(rand_in_opt(&mut r));
        }
        let mut casava = in_opts
            .iter()
            .any(|o| o.eq_ignore_ascii_case("fastq_casava"));
        let mut aux = in_opts.iter().any(|o| o.starts_with("fastq_aux"));
        let mut sra = in_opts.iter().any(|o| o == "fastq_name2");
        // the inputs: up to four files for import, one for the others
        let nfiles = if import { 1 + r.below(4) as usize } else { 1 };
        let n_rec = r.below(7) as usize;
        let mut files: Vec<String> = Vec::new();
        let compress = r.below(10);
        let ext = if fastq { "fq" } else { "fa" };
        for k in 0..nfiles {
            let mut name = format!("in{k}.{ext}");
            if compress < 2 {
                name.push_str(".gz");
            }
            files.push(name);
        }
        if import {
            args.push("import".into());
            if r.chance(85) {
                args.push("--no-PG".into());
            } else {
                f.pg = true;
            }
            if r.chance(30) {
                args.push("-i".into());
                casava = true;
            }
            if r.chance(35) {
                args.push("-T".into());
                args.push(
                    r.pick(&["*", "", "XX,RG", "XY", "*", "BC,RG,XX,XY,ZF"])
                        .into(),
                );
                aux = true;
            }
            if r.chance(20) {
                args.push("-U".into());
                if r.chance(40) {
                    args.push("--UMI-tag".into());
                    args.push(r.pick(&["OX", "RX,BX", "R", "XX"]).into());
                }
            }
            if r.chance(15) {
                args.push("-N".into());
                sra = true;
            }
            if r.chance(15) {
                args.push("--barcode-tag".into());
                args.push(r.pick(&["OX", "X", "BCD"]).into());
            }
            if r.chance(10) {
                args.push("--quality-tag".into());
                args.push(r.pick(&["BZ", "Q"]).into());
            }
            if r.chance(10) {
                args.push("-b".into());
            }
            if r.chance(15) {
                if r.chance(50) {
                    args.push("-R".into());
                    args.push(r.pick(&["grp", "g2"]).into());
                } else {
                    for _ in 0..1 + r.below(2) {
                        args.push("-r".into());
                        args.push(
                            r.pick(&["ID:x", "SM:y", "@RG\tID:z", "PL:ILLUMINA", "@CO\tc"])
                                .into(),
                        );
                    }
                }
            }
            if r.chance(15) {
                args.push("--order".into());
                args.push(
                    r.pick(&["XO", "XO:5", "XO:-4", "XO:30", "XX", "RG:3", "XO:abc"])
                        .into(),
                );
            }
            if r.chance(10) {
                args.push("-E".into());
            }
            if r.chance(8) {
                args.extend(["-@".into(), "2".into()]);
                f.threads = true;
            }
            // where the records go
            match r.below(6) {
                0 => args.extend(["-o".into(), "out.bam".into()]),
                1 => args.extend(["-u".into(), "-o".into(), "out.bam".into()]),
                2 => args.extend(["-o".into(), "out.fq".into()]),
                3 => args.extend(["-O".into(), "bam".into()]),
                _ => args.extend(["-O".into(), "sam".into()]),
            }
            if args.iter().any(|a| a == "bam" || a == "out.bam")
                || args.iter().any(|a| a == "out.fq")
            {
                // the @PG mask is for SAM text only
                if f.pg {
                    args.insert(1, "--no-PG".into());
                    f.pg = false;
                }
            }
            for o in &in_opts {
                args.push("--input-fmt-option".into());
                args.push(o.clone());
            }
        } else {
            let cmd = r.below(10);
            match cmd {
                0 | 1 => args.extend(["view".into()]),
                2 => args.extend(["view".into(), "-c".into()]),
                3 => args.extend(["flagstat".into()]),
                4 => args.extend([
                    "sort".into(),
                    "-n".into(),
                    "--no-PG".into(),
                    "-O".into(),
                    "sam".into(),
                ]),
                5 => args.extend(["collate".into(), "-O".into(), "--no-PG".into()]),
                6 => args.extend(["fastq".into(), "-T".into(), "*".into()]),
                7 => args.extend(["head".into(), "-n".into(), "2".into()]),
                8 => args.extend(["reset".into(), "--no-PG".into()]),
                _ => args.extend([
                    "addreplacerg".into(),
                    "-r".into(),
                    "ID:x".into(),
                    "--no-PG".into(),
                    "-O".into(),
                    "sam".into(),
                ]),
            }
            for o in &in_opts {
                args.push("--input-fmt-option".into());
                args.push(o.clone());
            }
        }
        // the texts: the files of import share their names now and then (a pair)
        let pair_names: Option<Vec<Vec<u8>>> = r
            .chance(40)
            .then(|| (0..n_rec.max(1)).map(|k| rand_name(&mut r, k)).collect());
        let mut inputs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut oracle_inputs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut oracle_ok = true;
        for (k, name) in files.iter().enumerate() {
            let n = if r.chance(15) {
                r.below(7) as usize
            } else {
                n_rec
            };
            let t = if r.chance(5) {
                c.hit("empty-input");
                Text {
                    text: Vec::new(),
                    oracle: Vec::new(),
                    oracle_ok: true,
                    damaged: false,
                }
            } else {
                rand_text(&mut r, fastq, n, sra, pair_names.as_deref())
            };
            if t.damaged {
                c.hit("damaged-input");
            }
            oracle_ok &= t.oracle_ok;
            let (a, b) = match compress {
                0 => {
                    c.hit("gzip-input");
                    (gzip(&t.text), gzip(&t.oracle))
                }
                1 => {
                    c.hit("bgzf-input");
                    (bgzip(&c.reference, &t.text), bgzip(&c.reference, &t.oracle))
                }
                _ => (t.text, t.oracle),
            };
            let _ = k;
            inputs.push((name.clone(), a));
            oracle_inputs.push((name.clone(), b));
        }
        f.casava_aux = casava && aux;
        if f.casava_aux && !oracle_ok {
            c.hit("d17-oracle-not-applicable");
            continue;
        }
        // how the inputs are named
        let mut stdin: Option<(&str, bool)> = None;
        if import {
            let slots = ["-s", "-0", "-1", "-2", "--i1", "--i2"];
            if nfiles <= 2 && r.chance(50) {
                // as operands (one: -s; two: -1 -2), now and then from standard input
                if nfiles == 1 && r.chance(25) {
                    stdin = Some((files[0].as_str(), r.chance(50)));
                    args.push("-".into());
                    c.hit("stdin-input");
                } else {
                    args.extend(files.iter().cloned());
                }
            } else {
                let mut used: Vec<&str> = Vec::new();
                for fname in &files {
                    let mut s = r.pick(&slots);
                    while used.contains(&s) {
                        s = r.pick(&slots);
                    }
                    used.push(s);
                    args.push(s.into());
                    args.push(fname.clone());
                    if s.starts_with("--i") {
                        c.hit("index-file");
                    }
                }
            }
        } else if r.chance(20) {
            stdin = Some((files[0].as_str(), r.chance(50)));
            args.push("-".into());
            c.hit("stdin-input");
        } else {
            args.push(files[0].clone());
        }
        // collate's default prefix is a D5 name in the user's temporary folder (TMPDIR/collate<pid>
        // on Linux, GetTempPath\<pid> on Windows, bamshuf.c:547-596), and the reference leaves its
        // files there when a read fails, so a later run of the same pid meets "File exists" (seeds
        // 20271680, 20271681): an explicit prefix in the case folder gives both the same names
        if args.first().is_some_and(|a| a == "collate") {
            args.push("ct".into());
        }
        if casava {
            c.hit("casava");
        }
        if aux {
            c.hit("aux");
        }
        c.hit(if import { "import" } else { "other-command" });
        let n0 = c.fails.len();
        case(&mut c, &base, &inputs, &oracle_inputs, &args, stdin, &f);
        if c.fails.len() == n0 {
            let _ = std::fs::remove_dir_all(&base);
        }
    }
    let mins: Vec<(&str, u64)> = vec![
        ("import", by_chance(iters * 55 / 100)),
        ("other-command", by_chance(iters * 45 / 100)),
        ("same", by_chance(iters / 2)),
        ("ran-to-the-end", by_chance(iters / 4)),
        ("d17-casava-aux", by_chance(iters / 25)),
        ("fasta-input", by_chance(iters / 4)),
        ("gzip-input", by_chance(iters / 10)),
        ("bgzf-input", by_chance(iters / 10)),
        ("damaged-input", by_chance(iters / 10)),
        ("stdin-input", by_chance(iters / 15)),
        ("index-file", by_chance(iters / 10)),
    ];
    c.finish("fastx input", seed, &mins);
}

// ---------------------------------------------------------------- the edge list

/// `\t`, `\r`, `\0`, `\n` and `\xHH` of a fixture line.
fn unescape(l: &str) -> Vec<u8> {
    let b = l.as_bytes();
    let mut o = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'\\' && i + 1 < b.len() {
            match b[i + 1] {
                b't' => o.push(b'\t'),
                b'r' => o.push(b'\r'),
                b'0' => o.push(0),
                b'n' => o.push(b'\n'),
                b'\\' => o.push(b'\\'),
                b'x' if i + 3 < b.len() => {
                    o.push(u8::from_str_radix(&l[i + 2..i + 4], 16).expect("hex"));
                    i += 2;
                }
                b'L' => {
                    // \LNNN: NNN letters L
                    let d: String = l[i + 2..]
                        .chars()
                        .take_while(char::is_ascii_digit)
                        .collect();
                    o.extend(std::iter::repeat_n(
                        b'L',
                        d.parse::<usize>().expect("count"),
                    ));
                    i += d.len();
                }
                c => {
                    o.push(b'\\');
                    o.push(c);
                }
            }
            i += 2;
        } else {
            o.push(b[i]);
            i += 1;
        }
    }
    o
}

/// The fixed cases: `tests/data/fastq6b_edge_cases.txt` ("FACTS ARGS... [== ORACLE
/// ARGS...]", then the fixtures).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fastq6b_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/fastq6b_edge_cases.txt");
    let text = std::fs::read_to_string(data).expect("edge cases");
    let dir = tmpdir("p6b_edge_");
    let d = dir.path();
    let mut inputs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur: Option<(String, Vec<u8>)> = None;
    let mut cases: Vec<String> = Vec::new();
    for l in text.lines() {
        if let Some(n) = l.strip_prefix("=== ") {
            if let Some(x) = cur.take() {
                inputs.push(x);
            }
            cur = Some((n.to_string(), Vec::new()));
        } else if let Some((_, t)) = &mut cur {
            if l != "\\EOF" {
                t.extend_from_slice(&unescape(l));
                t.push(b'\n');
            }
        } else if !l.starts_with('#') && !l.trim().is_empty() {
            cases.push(l.to_string());
        }
    }
    if let Some(x) = cur.take() {
        inputs.push(x);
    }
    // "NAME.noeol": the text without its last newline; ".gz" gzip, ".bgz" BGZF, ".cut" the
    // gzip cut short; ".sam" also as ".bam" (made by the reference)
    let mut made: Vec<(String, Vec<u8>)> = Vec::new();
    for (n, t) in &inputs {
        let mut t = t.clone();
        if n.contains(".noeol") {
            t.pop();
        }
        if n.ends_with(".gz") {
            made.push((n.clone(), gzip(&t)));
        } else if n.ends_with(".bgz") {
            made.push((n.clone(), bgzip(&c.reference, &t)));
        } else if n.ends_with(".cut") {
            let z = gzip(&t);
            made.push((n.clone(), z[..z.len() * 2 / 3].to_vec()));
        } else {
            made.push((n.clone(), t.clone()));
        }
        if let Some(stem) = n.strip_suffix(".sam") {
            let mk = d.join("mk");
            std::fs::create_dir_all(&mk).expect("mk");
            std::fs::write(mk.join(n), &t).expect("sam");
            let o = run_in(
                &c.reference,
                &mk,
                &["view", "-b", "--no-PG", "-o", &format!("{stem}.bam"), n],
                None,
            );
            if o.0 == 0 {
                made.push((
                    format!("{stem}.bam"),
                    std::fs::read(mk.join(format!("{stem}.bam"))).expect("bam"),
                ));
            }
        }
    }
    let inputs = made;
    let mut n = 0;
    for (k, l) in cases.iter().enumerate() {
        let (main, oracle) = match l.split_once(" == ") {
            Some((a, b)) => (a, Some(b)),
            None => (l.as_str(), None),
        };
        let mut w: Vec<&str> = main.split(' ').collect();
        let facts = w.remove(0);
        let (mut refuse, mut pg, mut thr, mut long, mut linux) =
            (false, false, false, false, false);
        for x in facts.split(',') {
            match x {
                "-" => {}
                "refuse" => refuse = true,
                "pg" => pg = true,
                "thr" => thr = true,
                "long" => long = true,
                "linux" => linux = true,
                other => panic!("unknown fact {other}"),
            }
        }
        let mut stdin: Option<(&str, bool)> = None;
        if let Some(x) = w.first().and_then(|a| a.strip_prefix('<')) {
            stdin = Some((x, false));
            w.remove(0);
        } else if let Some(x) = w.first().and_then(|a| a.strip_prefix('|')) {
            stdin = Some((x, true));
            w.remove(0);
        }
        let args: Vec<String> = w
            .iter()
            .map(|s| String::from_utf8(unescape(&s.replace("''", ""))).expect("utf8"))
            .collect();
        let base = d.join(format!("e{k}"));
        // D5: a case whose Windows run cannot be modelled (the reference crashes there) is
        // compared in the default build only, with the reference's run of the Linux value
        if linux && cfg!(feature = "model-win32-long") {
            c.hit("linux-only");
            n += 1;
            continue;
        }
        let o = run_side(&c.ours.clone(), &base.join("o"), &inputs, &args, stdin);
        if refuse {
            // ledger D4 / D17 (f): a refusal, exit status 1, nothing on stdout but what the
            // reference's own run up to that point printed is not asked for
            let e = String::from_utf8_lossy(&o.0.2);
            if o.0.0 == 1 && e.contains("refused") {
                c.hit("refusal");
            } else {
                kept(&base);
                c.fail(format!("{l}: expected a refusal, got exit {}\n{e}", o.0.0));
            }
            n += 1;
            continue;
        }
        // D5: the model build of the Windows reference's 32-bit `long` is compared with the
        // reference as it is; the default build with its run of the ORACLE (the Linux value)
        let oracle = oracle.filter(|_| !(long && cfg!(feature = "model-win32-long")));
        let ow: Vec<String> = match oracle {
            Some(or) => or
                .split(' ')
                .map(|s| String::from_utf8(unescape(&s.replace("''", ""))).expect("utf8"))
                .collect(),
            None => args.clone(),
        };
        let r = run_side(&c.reference.clone(), &base.join("r"), &inputs, &ow, stdin);
        let res = same(&r, &o, &args, pg).or_else(|e| {
            if thr {
                let r1 = run_side(
                    &c.reference.clone(),
                    &base.join("r1"),
                    &inputs,
                    &without_threads(&ow),
                    stdin,
                );
                same(&r1, &o, &args, pg)
            } else {
                Err(e)
            }
        });
        match res {
            Ok(()) => c.hit(if oracle.is_some() {
                "oracle-same"
            } else {
                "same"
            }),
            Err(m) => {
                let reference = c.reference.clone();
                if let Some(s) = import_says_1(&reference, &base, &inputs, &args, &r, &o, pg) {
                    c.hit(s);
                } else {
                    kept(&base);
                    c.fail(format!("{l}: {m}"));
                }
            }
        }
        n += 1;
    }
    println!("{n} edge cases");
    c.finish(
        "fastq6b edge cases",
        0,
        &[
            ("same", 100),
            ("oracle-same", 4),
            ("refusal", 5),
            ("d17-import-header-line", 5),
        ],
    );
}

// ---------------------------------------------------------------- merged streams

/// Run `exe ARGS` in `dir` with stdout and stderr sent to one pipe (`2>&1 |`) or one file
/// (`>f 2>&1`): (exit, bytes).
fn run_merged(exe: &Path, dir: &Path, args: &[&str], pipe: bool) -> (i32, Vec<u8>) {
    use std::process::{Command, Stdio};
    let mut c = Command::new(exe);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .stdin(Stdio::null());
    if pipe {
        let (mut r, w) = std::io::pipe().expect("pipe");
        let w2 = w.try_clone().expect("pipe");
        c.stdout(w).stderr(w2);
        let mut child = c.spawn().expect("run");
        // the Command holds the write ends: close them so that the read ends at exit
        drop(c);
        let mut buf = Vec::new();
        r.read_to_end(&mut buf).expect("read");
        let st = child.wait().expect("wait");
        (st.code().unwrap_or(-1), buf)
    } else {
        let file = dir.join(format!("merged_{}.out", args.len()));
        let f = std::fs::File::create(&file).expect("create");
        let f2 = f.try_clone().expect("clone");
        c.stdout(f).stderr(f2);
        let st = c.status().expect("run");
        drop(c);
        let b = std::fs::read(&file).expect("read");
        let _ = std::fs::remove_file(&file);
        (st.code().unwrap_or(-1), b)
    }
}

/// `import` writing SAM to standard output with `2>&1`: its `print_error` lines ("truncated
/// file", "differing number of records") come after the records it wrote, as `samtools_stdout`
/// (`autoflush_if_stdout`, bam_import.c:257; sam_utils.c:47-49) is flushed first; htslib's
/// own `[E::...]` lines land where the output buffer put them.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn import_merged_streams_match_the_reference() {
    let c = Check::new();
    let dir = tmpdir("p6b_merged_");
    let d = dir.path();
    let mut r = Rng(20_271_660);
    let mut fq = Vec::new();
    for k in 0..6000 {
        let n = 60 + r.below(90) as usize;
        let s = rand_alpha(&mut r, n);
        let q: Vec<u8> = (0..n).map(|_| b'!' + r.below(41) as u8).collect();
        fq.extend_from_slice(format!("@read{k}/{}\n", 1 + k % 2).as_bytes());
        fq.extend_from_slice(&s);
        fq.extend_from_slice(b"\n+\n");
        fq.extend_from_slice(&q);
        fq.push(b'\n');
    }
    let z = gzip(&fq);
    for pct in [23, 50, 77, 97] {
        std::fs::write(d.join(format!("cut{pct}.fq.gz")), &z[..z.len() * pct / 100]).expect("cut");
    }
    // a second file of fewer entries: the counts differ
    let half: usize = fq
        .split_inclusive(|&b| b == b'\n')
        .take(4 * 2500)
        .map(<[u8]>::len)
        .sum();
    std::fs::write(d.join("all.fq"), &fq).expect("all");
    std::fs::write(d.join("half.fq"), &fq[..half]).expect("half");
    let mut cases: Vec<Vec<String>> = Vec::new();
    for pct in [23, 50, 77, 97] {
        cases.push(
            ["import", "--no-PG", "-O", "sam", &format!("cut{pct}.fq.gz")]
                .map(String::from)
                .to_vec(),
        );
    }
    cases.push(
        [
            "import", "--no-PG", "-O", "sam", "-1", "all.fq", "-2", "half.fq",
        ]
        .map(String::from)
        .to_vec(),
    );
    cases.push(
        [
            "import", "--no-PG", "-O", "sam", "-o", "-", "-0", "half.fq", "--i1", "all.fq",
        ]
        .map(String::from)
        .to_vec(),
    );
    let mut fails = Vec::new();
    let mut runs = 0;
    for a in &cases {
        let a: Vec<&str> = a.iter().map(String::as_str).collect();
        for pipe in [true, false] {
            let (rc, ro) = run_merged(&c.reference, d, &a, pipe);
            let (oc, oo) = run_merged(&c.ours, d, &a, pipe);
            let ro = errno0(&ro);
            runs += 1;
            if rc != oc || ro != oo {
                let at = ro
                    .iter()
                    .zip(&oo)
                    .position(|(x, y)| x != y)
                    .unwrap_or(ro.len().min(oo.len()));
                fails.push(format!(
                    "{} (pipe {pipe}): exit ref={rc} ours={oc}, {} vs {} bytes, first \
                     difference at {at}:\n--- ref\n{}\n--- ours\n{}",
                    a.join(" "),
                    ro.len(),
                    oo.len(),
                    String::from_utf8_lossy(&ro[at.saturating_sub(80)..(at + 200).min(ro.len())]),
                    String::from_utf8_lossy(&oo[at.saturating_sub(80)..(at + 200).min(oo.len())]),
                ));
            }
        }
    }
    println!("import merged streams: {runs} runs");
    assert!(fails.is_empty(), "{}", fails.join("\n\n"));
}

#[test]
fn the_oracle_doubles_the_separator_after_a_casava_barcode() {
    assert_eq!(
        oracle_line(b"@r 1:N:0:ACGT\tRG:Z:x", false),
        Ok(Some(b"@r 1:N:0:ACGT\t\tRG:Z:x".to_vec()))
    );
    assert_eq!(oracle_line(b"@r 1:N:0:ACGT", false), Ok(None));
    assert_eq!(oracle_line(b"@r 1:N:0:2\tRG:Z:x", false), Ok(None));
    assert_eq!(oracle_line(b"@r x 1:N:0:AC RG:Z:x", false), Ok(None));
    assert_eq!(
        oracle_line(b"@SRR1.1 n 1:N:0:AC RG:Z:x", true),
        Ok(Some(b"@SRR1.1 n 1:N:0:AC  RG:Z:x".to_vec()))
    );
    // C's first word from `barcode_len` passes for a tag: no oracle
    assert_eq!(oracle_line(b"@r 1:N:802:A\tRG:Z:x", false), Err(()));
}
