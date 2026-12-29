//! Differential tests of `tview -d T` and `-d H` against the reference samtools binary,
//! through the built EXE.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_tview -- --ignored --nocapture`.
//!
//! The alignment files (BAM with `.bai` or `.csi`, CRAM, bgzipped SAM with positions beyond
//! 2^31) and their indexes are made by the reference binary, so both programs read the same
//! bytes. Compared for every run: exit status, stdout byte for byte and the whole stderr
//! (getopt lines and strerror texts as in the other differential tests). Two differences are
//! mapped, each a stage:
//! * `d4-past-reference-end`: columns between covered ones that lie beyond the end of the
//!   FASTA sequence. C prints the bytes that follow the sequence in memory, the port `N`;
//! * `d17-index-operand`: `-X`, with which samtools 1.25 always fails. The port must print
//!   what the reference prints when it finds the same index by itself.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::format_push_string,
    clippy::format_collect,
    clippy::range_plus_one,
    clippy::many_single_char_names
)]

use std::path::Path;
use std::process::{Command, Stdio};

mod diff_harness;
#[allow(unused_imports)]
use diff_harness::*;

fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    (cmd == "tview").then(|| global_lopts(*b"-\0--\0-"))
}

/// Both streams and the exit status, with `$COLUMNS` as given.
fn run_columns(exe: &Path, dir: &Path, args: &[&str], columns: Option<&str>) -> Out {
    let Some(w) = columns else {
        return run_in(exe, dir, args, None);
    };
    let mut c = Command::new(exe);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .env("COLUMNS", w)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    no_references(&mut c);
    finish(c.spawn().expect("run"), args)
}

/// The width a run draws, from its arguments and `$COLUMNS` (`atoi`: `75x` is 75).
fn width(args: &[&str], columns: Option<&str>) -> usize {
    let atoi = |s: &str| {
        let digits = s.bytes().take_while(u8::is_ascii_digit).count();
        s[..digits].parse().ok()
    };
    args.iter()
        .position(|a| *a == "-w")
        .and_then(|i| atoi(args[i + 1]))
        .or_else(|| columns.and_then(atoi).filter(|&c| c >= 10))
        .unwrap_or(80)
}

/// `ours` against `reference` where the reference line of the text display (its second row)
/// may hold anything at the columns that are `N` in the port's.
fn equal_but_past_the_end(ours: &[u8], reference: &[u8], w: usize) -> bool {
    let line = w + 1..2 * w + 1;
    ours.len() == reference.len()
        && ours
            .iter()
            .zip(reference)
            .enumerate()
            .all(|(i, (o, r))| o == r || (line.contains(&i) && *o == b'N'))
}

/// The tags, the escaped characters and the plain characters of an HTML display, one by one.
fn html_parts(v: &[u8]) -> Vec<&[u8]> {
    let mut parts = Vec::new();
    let mut at = 0;
    while at < v.len() {
        let end = match v[at] {
            b'<' => v[at..].iter().position(|&c| c == b'>'),
            b'&' => v[at..].iter().take(6).position(|&c| c == b';'),
            _ => None,
        };
        let next = at + 1 + end.unwrap_or(0);
        parts.push(&v[at..next]);
        at = next;
    }
    parts
}

/// [`equal_but_past_the_end`] for the HTML display: between its first two line breaks.
fn equal_html_but_past_the_end(ours: &[u8], reference: &[u8]) -> bool {
    let (o, r) = (html_parts(ours), html_parts(reference));
    let mut breaks = 0;
    o.len() == r.len()
        && o.iter().zip(&r).all(|(o, r)| {
            breaks += usize::from(*o == b"<br/>");
            o == r || (breaks == 1 && *o == b"N")
        })
}

/// One case. `past_end`: a FASTA sequence is shorter than what the reads cover.
fn case(c: &mut Check, dir: &Path, args: &[&str], columns: Option<&str>, past_end: bool) -> Out {
    let (reference, ours) = (c.reference.clone(), c.ours.clone());
    // ledger D17: the reference without -X and its operand, where it finds the index itself
    let mut ref_args = args.to_vec();
    if let Some(i) = args.iter().position(|a| *a == "-X") {
        let r = run_columns(&reference, dir, args, columns);
        if r.0 != 1 || !r.1.is_empty() {
            c.fail(format!("{args:?}: samtools 1.25 can use -X here"));
        }
        ref_args.retain(|a| *a != "other.index");
        ref_args.remove(i);
        c.hit("d17-index-operand");
    }
    let r = run_columns(&reference, dir, &ref_args, columns);
    let o = run_columns(&ours, dir, args, columns);
    let stderr = compare_stderr(&crlf_to_lf(&r.2), &o.2, args, long_options);
    if let Err(e) = &stderr {
        c.fail(format!("{args:?} COLUMNS={columns:?}: {e}"));
        kept(dir);
        return o;
    }
    if r.0 == o.0 && r.1 == o.1 {
        return o;
    }
    if past_end && r.0 == 0 && o.0 == 0 {
        let same = if o.1.starts_with(b"<html>") {
            equal_html_but_past_the_end(&o.1, &r.1)
        } else {
            equal_but_past_the_end(&o.1, &r.1, width(args, columns))
        };
        if same {
            c.hit("d4-past-reference-end");
            return o;
        }
    }
    let show = |v: &[u8]| String::from_utf8_lossy(&v[..v.len().min(3000)]).into_owned();
    c.fail(format!(
        "{args:?} COLUMNS={columns:?}: exit {} / {}\n--- ref\n{}\n--- ours\n{}",
        r.0,
        o.0,
        show(&r.1),
        show(&o.1)
    ));
    kept(dir);
    o
}

fn bases(r: &mut Rng, n: usize, other: &[u8], pct: u64) -> String {
    (0..n)
        .map(|_| {
            if r.chance(pct) {
                other[r.below(other.len() as u64) as usize] as char
            } else {
                b"ACGT"[r.below(4) as usize] as char
            }
        })
        .collect()
}

/// A random CIGAR and the number of its query bases: matches with every kind of operation
/// between them, clips at the ends; now and then operations in any order.
fn cigar(r: &mut Rng) -> (String, usize) {
    let mut ops: Vec<(u64, char)> = Vec::new();
    if r.chance(6) {
        for _ in 0..1 + r.below(6) {
            ops.push((r.below(7), b"MIDNP=XMMM"[r.below(10) as usize] as char));
        }
        ops.push((1 + r.below(9), 'M'));
        if r.chance(40) {
            ops.push((1 + r.below(4), b"IDNP"[r.below(4) as usize] as char));
        }
    } else {
        if r.chance(6) {
            ops.push((1 + r.below(4), 'H'));
        }
        if r.chance(15) {
            ops.push((1 + r.below(5), 'S'));
        }
        for k in 0..1 + r.below(4) {
            if k > 0 {
                match r.below(10) {
                    0..=2 => ops.push((1 + r.below(5), 'I')),
                    3..=5 => ops.push((1 + r.below(4), 'D')),
                    6 => ops.push((1 + r.below(40), 'N')),
                    7 => ops.extend([(1 + r.below(3), 'P'), (1 + r.below(3), 'I')]),
                    8 => ops.extend([(1 + r.below(3), 'I'), (1 + r.below(3), 'D')]),
                    _ => ops.extend([(1 + r.below(3), 'D'), (1 + r.below(3), 'I')]),
                }
            }
            ops.push((1 + r.below(14), b"MMM=X"[r.below(5) as usize] as char));
        }
        if r.chance(15) {
            ops.push((1 + r.below(5), 'S'));
        }
    }
    let q = ops
        .iter()
        .filter(|o| "MIS=X".contains(o.1))
        .map(|o| o.0 as usize)
        .sum();
    (ops.iter().map(|(n, o)| format!("{n}{o}")).collect(), q)
}

/// The inputs of a case.
struct Input {
    /// names, header lengths and the offset their reads start from
    refs: Vec<(String, u64, u64)>,
    aln: &'static str,
    past_end: bool,
    /// places worth a look: the end of a short FASTA sequence, the deep place
    near: Vec<(usize, u64)>,
}

fn make_input(c: &mut Check, r: &mut Rng, dir: &Path) -> Input {
    let kind = r.below(10);
    // positions beyond 2^31 need bgzipped SAM; the scale line changes at 10^9
    let offset = match kind {
        0 | 1 => 10_000_000_000 + r.below(500),
        2 => 999_999_880 + r.below(100),
        _ => 0,
    };
    let aln = match kind {
        0 | 1 => "a.sam.gz",
        3 | 4 => "a.cram",
        _ => "a.bam",
    };
    let mut refs = Vec::new();
    let mut fa = String::new();
    let mut past_end = false;
    let mut near = Vec::new();
    for i in 0..1 + r.below(3) {
        let len = 30 + r.below(270);
        let name = format!("chr{}", i + 1);
        // no FASTA of ten thousand million bases: the large positions run without one
        if offset == 0 {
            let cut = if r.chance(30) { r.below(len) } else { 0 };
            if !(i > 0 && r.chance(8)) {
                if cut > 0 {
                    past_end = true;
                    near.push((i as usize, len - cut));
                }
                let s = bases(r, (len - cut) as usize, b"NnacgtRYKM*", 12);
                fa.push_str(&format!(">{name}\n"));
                let w = 7 + r.below(70) as usize;
                for l in s.as_bytes().chunks(w) {
                    fa.push_str(&String::from_utf8_lossy(l));
                    fa.push('\n');
                }
            }
        }
        refs.push((name, offset + len, offset));
    }
    std::fs::write(dir.join("ref.fa"), fa).expect("fa");
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (n, l, _) in &refs {
        sam.push_str(&format!("@SQ\tSN:{n}\tLN:{l}\n"));
    }
    sam.push_str("@RG\tID:rg0\tSM:s0\n@RG\tID:rg1\tSM:s1\n@RG\tID:rg2\tSM:s0\n@RG\tID:s1\n");
    let n = if r.chance(8) { 0 } else { r.below(60) };
    let mut recs = Vec::new();
    for _ in 0..n {
        let tid = r.below(refs.len() as u64) as usize;
        let at = refs[tid].2 + 1 + r.below(refs[tid].1 - refs[tid].2);
        recs.push((tid, at));
    }
    if r.chance(12) {
        // more reads at one place than the consensus model takes (255)
        let tid = r.below(refs.len() as u64) as usize;
        let at = refs[tid].2 + 1 + r.below(refs[tid].1 - refs[tid].2);
        recs.extend((0..200 + r.below(250)).map(|i| (tid, at + i / 90)));
        near = vec![(tid, at)];
        c.hit("deep");
    }
    recs.sort_unstable();
    for (k, (tid, pos)) in recs.iter().enumerate() {
        let (cig, q) = cigar(r);
        let mut flag = [0, 0, 0, 1, 3, 67][r.below(6) as usize];
        for (pct, bit) in [(45, 16), (6, 256), (4, 2048), (4, 1024), (3, 512), (2, 4)] {
            if r.chance(pct) {
                flag |= bit;
            }
        }
        let star = q == 0 || r.chance(5);
        let seq = if star {
            "*".to_string()
        } else {
            bases(r, q, b"NRYKM=", 5)
        };
        let qual = if star || r.chance(5) {
            "*".to_string()
        } else {
            (0..q).map(|_| (33 + r.below(60) as u8) as char).collect()
        };
        let mapq =
            [r.below(70), 255, r.below(5)][usize::from(r.chance(20)) + usize::from(r.chance(10))];
        let rg = [
            "",
            "\tRG:Z:rg0",
            "\tRG:Z:rg1",
            "\tRG:Z:rg2",
            "\tRG:Z:s1",
            "\tRG:A:x",
        ][r.below(6) as usize];
        sam.push_str(&format!(
            "q{k}\t{flag}\t{}\t{pos}\t{mapq}\t{cig}\t*\t0\t0\t{seq}\t{qual}{rg}\n",
            refs[*tid].0
        ));
    }
    std::fs::write(dir.join("a.sam"), sam).expect("sam");
    match aln {
        "a.sam.gz" => c.make(dir, &["view", "-h", "-O", "sam.gz", "-o", aln, "a.sam"]),
        "a.cram" => c.make(
            dir,
            &[
                "view",
                "-C",
                "--output-fmt-option",
                "no_ref=1",
                "-o",
                aln,
                "a.sam",
            ],
        ),
        _ => c.make(dir, &["view", "-b", "-o", aln, "a.sam"]),
    }
    // a .bai ends at 2^29
    let csi = offset > 0 || r.chance(20);
    c.make(dir, &["index", if csi { "-c" } else { "-b" }, aln]);
    for e in ["bai", "csi", "crai"] {
        let p = dir.join(format!("{aln}.{e}"));
        if p.is_file() {
            std::fs::copy(p, dir.join("other.index")).expect("copy");
        }
    }
    Input {
        refs,
        aln,
        past_end,
        near,
    }
}

fn region(r: &mut Rng, i: &Input) -> String {
    if !i.near.is_empty() && r.chance(50) {
        let (tid, at) = i.near[r.below(i.near.len() as u64) as usize];
        return format!(
            "{}:{}",
            i.refs[tid].0,
            at.saturating_sub(r.below(12)).max(1)
        );
    }
    let (n, end, start) = &i.refs[r.below(i.refs.len() as u64) as usize];
    let at = start + 1 + r.below(end - start);
    match r.below(20) {
        0 => n.clone(),
        1 => format!("{n}:{}", end + r.below(50)),
        2 => format!("{n}:{end}"),
        3 => format!("{n}:{at}-{}", at + r.below(9)),
        4 => format!("{{{n}}}:{at}"),
        5 => format!("{n}:{}", start + 1),
        6 => {
            ["chrNone", "chr1:x", "chr1:9-2", "", "*", ":5", "chr1:-5"][r.below(7) as usize].into()
        }
        // near the end, where reads hang over it
        7..=9 => format!("{n}:{}", end - r.below((end - start).min(30))),
        _ => format!("{n}:{at}"),
    }
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn tview_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed);
    let mut c = Check::new();
    let tmp = tmpdir("tview");
    for it in 0..n {
        let dir = tmp.path().join(format!("tv{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let input = make_input(&mut c, &mut r, &dir);
        let before = c.fails.len();
        for _ in 0..4 {
            let html = r.chance(35);
            let mut a: Vec<String> = vec!["tview".into()];
            let mut opt = |v: &[&str]| a.extend(v.iter().map(|s| (*s).to_string()));
            opt(&[
                "-d",
                if html {
                    r.pick(&["H", "h", "html"])
                } else {
                    r.pick(&["T", "t", "text"])
                },
            ]);
            let mut columns = None;
            if r.chance(60) {
                let w = if r.chance(15) {
                    r.below(14) + 1
                } else {
                    10 + r.below(130)
                };
                opt(&["-w", &w.to_string()]);
            } else if r.chance(50) {
                columns = Some(r.pick(&["40", "100", "10", "9", "0", "abc", "75x"]));
                c.hit("columns");
            }
            if r.chance(85) {
                opt(&["-p", &region(&mut r, &input)]);
            }
            if r.chance(20) {
                opt(&["-s", r.pick(&["rg0", "s0", "s1", "rg2", "none"])]);
                c.hit("read-group");
            }
            if r.chance(20) {
                opt(&["-i"]);
                c.hit("no-inserts");
            }
            if r.chance(5) {
                opt(&["--input-fmt-option", "filter=mapq>20"]);
            }
            let with_x = r.chance(12);
            if with_x {
                opt(&["-X"]);
            }
            let fasta = input.refs[0].2 == 0 && r.chance(55);
            let long = fasta && r.chance(30);
            if long {
                opt(&["--reference", "ref.fa"]);
            }
            opt(&[input.aln]);
            if with_x {
                opt(&["other.index"]);
            }
            if fasta && !long {
                opt(&["ref.fa"]);
            }
            let args: Vec<&str> = a.iter().map(String::as_str).collect();
            let o = case(&mut c, &dir, &args, columns, fasta && input.past_end);
            if o.0 != 0 {
                c.hit("error");
                continue;
            }
            // what the views show
            let w = width(&args, columns);
            c.hit(if html { "html" } else { "text" });
            if fasta {
                c.hit("fasta");
            }
            match input.aln {
                "a.cram" => c.hit("cram"),
                "a.sam.gz" => c.hit("beyond-2^31"),
                _ if input.refs[0].2 > 0 => c.hit("ten-digits"),
                _ => {}
            }
            if html {
                if o.1
                    .windows(9)
                    .any(|w| w == b"tviewcu3'" || w == b"tviewcu1'")
                {
                    c.hit("html-underline");
                }
            } else {
                let rows: Vec<&[u8]> = o.1.chunks(w + 1).collect();
                if !fasta && rows[1].contains(&b'*') {
                    c.hit("insertion-columns");
                }
                if rows.len() == 2 {
                    c.hit("empty-place");
                }
                if rows.len() > 200 {
                    c.hit("deep-view");
                }
                let read = |s: &[u8]| rows.iter().skip(3).any(|x| s.iter().any(|b| x.contains(b)));
                if read(b"<>") {
                    c.hit("skipped-bases");
                }
                if read(b".,") {
                    c.hit("dots");
                }
            }
        }
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "tview",
        seed,
        &[
            ("text", m(180)),
            ("html", m(90)),
            ("fasta", m(90)),
            ("cram", m(50)),
            ("beyond-2^31", m(50)),
            ("ten-digits", m(20)),
            ("deep", m(12)),
            ("deep-view", m(5)),
            ("empty-place", m(20)),
            ("insertion-columns", m(35)),
            ("skipped-bases", m(20)),
            ("dots", m(25)),
            ("html-underline", m(25)),
            ("columns", m(60)),
            ("read-group", m(60)),
            ("no-inserts", m(60)),
            ("error", m(20)),
            ("d17-index-operand", m(35)),
            ("d4-past-reference-end", m(3)),
        ],
    );
}

/// The cases chance does not make: messages, files that are missing or of another kind.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn tview_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let tmp = tmpdir("tview_edge");
    let d = tmp.path();
    let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n@SQ\tSN:c1:2\tLN:90\n@SQ\tSN:c1:2:3\tLN:90\n\
                @SQ\tSN:a<b>&\tLN:80\n";
    let read = |name: &str, tid: &str, pos: u32, tail: &str| {
        format!("{name}\t0\t{tid}\t{pos}\t30\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII{tail}\n")
    };
    let reads = [
        read("r1", "c1", 5, ""),
        read("r2", "c1", 40, "\tRG:Z:x"),
        read("r3", "c1:2", 3, ""),
        read("r4", "a<b>&", 3, ""),
    ]
    .concat();
    for (name, text) in [
        ("a", format!("{head}{reads}")),
        ("empty", head.to_string()),
        ("rg", format!("{head}@RG\tID:x\tSM:s\n@RG\tID:y\n{reads}")),
        ("nosq", "@HD\tVN:1.6\n@CO\tnothing\n".to_string()),
    ] {
        std::fs::write(d.join(format!("{name}.sam")), text).expect("sam");
        let (bam, sam) = (format!("{name}.bam"), format!("{name}.sam"));
        c.make(d, &["view", "-b", "-o", &bam, &sam]);
        c.make(d, &["index", &bam]);
    }
    std::fs::copy(d.join("a.bam"), d.join("noindex.bam")).expect("copy");
    // cut inside its data: the header and the index are read, the reads are not
    let big: String = (0..4000)
        .map(|i| read(&format!("n{i}"), "c1", 5 + i / 50, ""))
        .collect();
    std::fs::write(d.join("cut.sam"), format!("{head}{big}")).expect("sam");
    c.make(d, &["view", "-b", "-o", "cut.bam", "cut.sam"]);
    c.make(d, &["index", "cut.bam"]);
    let all = std::fs::read(d.join("cut.bam")).expect("bam");
    std::fs::write(d.join("cut.bam"), &all[..all.len() * 2 / 3]).expect("cut");
    std::fs::write(d.join("text.txt"), "hello\n").expect("text");
    let seq = "ACGTACGTAC".repeat(10);
    std::fs::write(
        d.join("ref.fa"),
        format!(">zz\nACGT\n>c1:2\n{seq}\n>c1\n{seq}\n"),
    )
    .expect("fa");
    std::fs::write(d.join("other.fa"), ">zz\nACGT\n").expect("fa");
    std::fs::write(d.join("odd.fa"), b">c1\nAC*\x80<>&acgtACGTnnRYKM\n").expect("fa");
    for line in [
        "a.bam",
        "-p c1:1 a.bam",
        "-p c1 -w 9 a.bam",
        "-p c1 -w 10 a.bam",
        "-p c1 -w 11 a.bam",
        "-p c1 -w 1 a.bam",
        "-p c1 -w +20 a.bam",
        "-p c1:2 a.bam",
        "-p {c1}:2 a.bam",
        "-p {c1:2} a.bam",
        "-p c1:2:3 a.bam",
        "-p a<b>&:2 a.bam",
        "-p c1:1,00 a.bam",
        "-p c1:3k a.bam",
        "-p c1:0 a.bam",
        "-p c1:-3 a.bam",
        "-p c1:9-4 a.bam",
        "-p c1:5000000000 a.bam",
        "-p nope a.bam",
        "-p nope:4 a.bam ref.fa",
        "-p . a.bam",
        "-w 0 a.bam",
        "-w 5x a.bam",
        "-w -3 a.bam",
        "-p c1 a.bam ref.fa",
        "a.bam ref.fa",
        "a.bam ref.fa ignored",
        "--reference ref.fa a.bam",
        "--reference other.fa a.bam ref.fa",
        "a.bam other.fa",
        "-p c1:2:3 a.bam ref.fa",
        "a.bam no-such.fa",
        "-p c1 a.bam no-such.fa",
        "-p c1 a.bam odd.fa",
        "-p c1:95 a.bam ref.fa",
        "-p c1:300 a.bam ref.fa",
        "empty.bam",
        "-p c1:7 empty.bam ref.fa",
        "nosq.bam",
        "nosq.bam ref.fa",
        "-p c1 nosq.bam",
        "-s x rg.bam",
        "-s s rg.bam",
        "-s y rg.bam",
        "-s z rg.bam",
        "-s x a.bam",
        "-p c1:30 -s x rg.bam",
        "noindex.bam",
        "a.sam",
        "text.txt",
        "no-such.bam",
        "-p c1 cut.bam",
        "-p c1:60 cut.bam",
        "-Z a.bam",
        "--no-such a.bam",
        "--input-fmt-option filter=pos>10 -p c1 a.bam",
        "--input-fmt-option nonsense=1 a.bam",
        "--verbosity 0 noindex.bam",
        "-p",
        "",
    ] {
        for display in ["T", "H"] {
            let mut args = vec!["tview", "-d", display];
            args.extend(line.split_whitespace());
            case(&mut c, d, &args, None, line.contains("odd.fa"));
            c.hit("edge");
        }
    }
    for columns in ["9", "10", "11", "-4", "", " 30", "3e2"] {
        case(
            &mut c,
            d,
            &["tview", "-d", "T", "-p", "c1", "a.bam"],
            Some(columns),
            false,
        );
        case(
            &mut c,
            d,
            &["tview", "-d", "T", "-w", "33", "a.bam"],
            Some(columns),
            false,
        );
    }
    // these end before a display is needed, also in the interactive view
    for args in [
        &["tview"][..],
        &["tview", "-w", "50", "a.bam"],
        &["tview", "-d", "C", "-w", "50", "a.bam"],
        &["tview", "-d", "?", "-w", "50", "a.bam"],
        &["tview", "no-such.bam"],
        &["tview", "noindex.bam"],
        &["tview", "-s", "z", "rg.bam"],
        &["tview", "-X", "a.bam"],
    ] {
        if args.contains(&"-X") {
            let (r, o) = (
                run_in(&c.reference, d, args, None),
                run_in(&c.ours, d, args, None),
            );
            assert_eq!((r.0, r.1, crlf_to_lf(&r.2)), o);
        } else {
            case(&mut c, d, args, None, false);
        }
    }
    c.finish("tview edge cases", 0, &[("edge", 120)]);
}
