//! Differential test of phases 7d-1 and 7d-2: CRAM writing (`opaqs_hts::cram::write`) through
//! the built EXE, against samtools 1.25; and (7e, [`cram_commands_match_the_reference`]) the
//! commands that read and write CRAM files whole: `cat`, `reheader` (`-i` too), `cram-size`,
//! `index`, `--write-index` of `view` and `sort`, and CRAM output of `sort`, `merge`,
//! `collate`, `fixmate`, `markdup`, `addreplacerg` and `calmd`.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_cram_write -- --ignored --nocapture`.
//!
//! Each case: a random FASTA (several contigs of odd lengths, lower case, N runs, IUPAC
//! codes) indexed by the reference's `faidx`; a random SAM (sorted or not, several
//! references, unmapped reads placed and unplaced, secondary and supplementary, pairs near
//! and far, every CIGAR operation with clips at the ends (`P`, `N`, `=`, `X` included), reads
//! past the end of their contig, long reads, aux fields of every type with B arrays, MD and
//! NM right, wrong or absent, `*` SEQ and QUAL, empty files, header-only files and files of
//! many thousand reads; `@SQ` lines with a right or wrong `M5`, or a `UR`), given as SAM or
//! as the BAM the reference makes of it. Both programs write CRAM of it, one after the
//! other in the same folder (so the file definition's file id and the absolute `UR` the
//! writer puts in `@SQ` are the same) with the same random options: `-C`, `-O cram`, `-O
//! cram,OPTS`, `--output-fmt-option` (version 2.0, 2.1, 3.0, 3.1, `level`, `-1`, `-u`, the
//! profiles, the `use_*` codec switches, `no_ref`, `reference=`, `ignore_md5`, `pos_delta`,
//! `store_md`, `store_nm`, `embed_ref` 0/1/2, `lossy_names`, slice and container sizes,
//! `multi_seq_per_slice`), `-T` (a
//! relative or an absolute name) or no reference, `--remove-ur`, `-U` with a filter, the
//! output a file or standard output.
//!
//! Compared: exit status, the whole stderr (CR LF as LF, the Windows strerror wordings as
//! glibc's, D5), standard output and every output file byte for byte. With `@PG` written
//! (D2: the port writes its own name and version), the header container is compared as the
//! reference decodes it (`view -H`, `@PG` lines normalised) and every byte after it as is.
//! Then every output is read back by both programs (`view -h --no-PG -T`) and the runs
//! compared, and both must give back the input records, whatever C's own file does
//! ([`comes_back`]).
//!
//! Allowed differences, each counted as a stage:
//! * `d17: embed_ref=2, each slice its own reference` (ledger D17): with a reference built
//!   from the reads and several slices in a container, C embeds and hashes the reference
//!   of the container's last slice for every slice, reading past its buffer; the port
//!   embeds each slice's own. Shown by BOTH programs decoding the port's CRAM to the input
//!   records.
//! * `d6: embed_ref=2 to the end of a contig, both decode the port's` (ledger D6): C clamps
//!   the reference it built from the reads by the length a `.fai` entry never had (what
//!   `malloc` left there), the port by the `.fai` length; it counts for reads that end on the
//!   last base of a contig or past it. Shown by [`comes_back`].
//! * `d17: lossy names, pairs kept as without them` (ledger D17): with `lossy_names=1` C
//!   also attaches mate pairs whose PNEXT, mate reference or TLEN its decoder rewrites; the
//!   port attaches as without lossy names. Shown by BOTH programs decoding the port's CRAM
//!   to the input records, read names aside.
//! * `d17: a mate pair C changes, kept by the port` (ledger D17): C stores a mate pair
//!   attached that its decoder gives back changed (a mate flag added, TLEN signs swapped,
//!   RNEXT made `=`, a TLEN set). The odd pairs of `odd_sam` make it on purpose.
//! * `d17: a container C cannot read back, written without a reference` (ledger D17): see
//!   `EncFd::unreadable` of the port; a deletion across the end of a contig is the usual one.
//!   The port says so once per file ([`off_ref_warnings`]).
//! * `d17: POS of reads without a contig, kept by the port` (ledger D17): in CRAM 3.1 the
//!   first POS of a slice of such reads is lost when no step between them differs.
//!
//!   These three are shown container by container ([`by_container`]): every other container
//!   is C's byte for byte, C's container alone does not give back input records only, and
//!   the port's does with both programs.
//! * `d17: qualities C's fqz trial reverses, kept by the port` (ledger D17): see
//!   [`fqz_explained`] and the fixed case `qualities_c_fqz_trial_reverses_are_kept`.
//!
//! Network safety: every run of either program has `REF_PATH` and `REF_CACHE` naming empty
//! folders of its own case folder; the case fails if anything appears there.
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

use diff_harness::cram::{
    byte_diff, containers, cram_cigar, cram_same, get_itf8, get_ltf8, header_of, line_diff,
    off_ref_warnings, replace_all, run_env, show,
};
use diff_harness::{
    Check, LongOpt, Out, Rng, by_chance, compare_stderr, crlf_to_lf, iters, kept, seed, tmpdir,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

/// No getopt translation: every option given here is valid.
fn no_table(_: &str) -> Option<Vec<LongOpt>> {
    None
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

// ---------------------------------------------------------------- comparing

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

// ---------------------------------------------------------------- the SAM

#[derive(Default)]
struct SamFacts {
    pairs: bool,
    long: bool,
    sorted: bool,
    empty: bool,
    header_only: bool,
    past_end: bool,
    /// reads of [`end_read`]
    end_reads: bool,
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
                    // past the end any base (N would hide a reader that fills N in)
                    let b = match up.get(rp) {
                        Some(&b) => b,
                        None => b"ACGT"[r.below(4) as usize],
                    };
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

/// A read with a deletion where C's CRAM has none of its reference left: across the end of
/// the contig, with or without bases after it, or (one in five) at the end of a read inside
/// the contig, where a reference built from the reads can stop short.
fn end_read(r: &mut Rng, c: &Contig) -> (usize, Mapped) {
    let len = c.up.len();
    let (a, d) = (1 + r.below(40) as usize, 1 + r.below(12) as usize);
    let tail = if r.chance(50) {
        0
    } else {
        1 + r.below(20) as usize
    };
    let pos = if r.chance(20) {
        1 + r.below(len as u64) as usize
    } else {
        // the deletion ends 0 to 14 bases behind the last one
        let end = len + 1 + r.below(15) as usize;
        end.saturating_sub(a + d).max(1)
    };
    let mut cig = vec![(b'M', a), (b'D', d)];
    if tail > 0 {
        cig.push((b'M', tail));
    }
    let seq = read_seq(r, &cig, &c.up, pos - 1);
    let end = pos + ref_span(&cig) - 1;
    (pos, Mapped { cig, seq, end })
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

/// `odd`: at times with reads C's writer stores in a way its reader does not give back
/// ([`end_read`], a POS of reads without a contig).
fn rand_sam(r: &mut Rng, contigs: &[Contig], odd: bool) -> (Vec<u8>, SamFacts) {
    let mut f = SamFacts::default();
    let ends = if odd && r.chance(25) { 20 } else { 0 };
    let unplaced_pos = if odd && r.chance(10) {
        1 + r.below(500)
    } else {
        0
    };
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
                let (pos, m) = if r.chance(ends) {
                    f.end_reads = true;
                    end_read(r, c1)
                } else {
                    let pos = rand_pos(r, c1, &mut f);
                    (pos, mapped_read(r, c1, pos, long))
                };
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
                let mut p2 = if unm2 {
                    p1
                } else if t2 == t1 && r.chance(80) {
                    p1 + 1 + r.below(500) as usize
                } else {
                    rand_pos(r, c2, &mut f)
                };
                if !unm2 && t2 == t1 && p2 == p1 {
                    // never the same start for two mapped mates: which one gets the
                    // positive TLEN is then C's choice (odd_sam makes such pairs)
                    p2 += 1;
                }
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
                // the strand bits of both mates agree (the pairs C would change are made by
                // odd_sam)
                if rev1 {
                    f1 |= 16;
                    f2 |= 32;
                }
                if rev2 && !unm2 {
                    f2 |= 16;
                    f1 |= 32;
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
                        unplaced_pos.to_string(),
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

// ---------------------------------------------------------------- more inputs

/// A SAM of many short single reads, for files of several containers at the default slice
/// size.
fn large_sam(r: &mut Rng, contigs: &[Contig]) -> Vec<u8> {
    let n = 12_000 + r.below(14_000) as usize;
    let mut recs: Vec<(usize, usize, String)> = Vec::with_capacity(n);
    for k in 0..n {
        let t = r.below(contigs.len() as u64) as usize;
        let c = &contigs[t];
        let len = c.up.len();
        let rl = 20 + r.below(80) as usize;
        let pos = 1 + r.below(len.saturating_sub(rl).max(1) as u64) as usize;
        let seq: String = (0..rl)
            .map(|i| {
                let b = c.up.get(pos - 1 + i).copied().unwrap_or(b'N');
                char::from(if r.chance(2) {
                    b"ACGT"[r.below(4) as usize]
                } else {
                    b
                })
            })
            .collect();
        let q = qual_of(r, rl);
        let flag = if r.chance(50) { 16 } else { 0 };
        let fields = [
            format!("L{k}"),
            flag.to_string(),
            c.name.clone(),
            pos.to_string(),
            "30".into(),
            format!("{rl}M"),
            "*".into(),
            "0".into(),
            "0".into(),
            seq,
            q,
        ];
        let tags = if r.chance(30) {
            vec![format!("XN:i:{}", r.below(100))]
        } else {
            Vec::new()
        };
        recs.push((t, pos, line(&fields, &tags)));
    }
    let sorted = r.chance(80);
    if sorted {
        recs.sort_by_key(|(t, p, _)| (*t, *p));
    }
    let mut out = String::from(if sorted {
        "@HD\tVN:1.6\tSO:coordinate\n"
    } else {
        "@HD\tVN:1.6\n"
    });
    for c in contigs {
        out.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    for (_, _, l) in recs {
        out.push_str(&l);
        out.push('\n');
    }
    out.into_bytes()
}

fn md5_hex(v: &[u8]) -> String {
    let mut m = opaqs_hts::md5::Md5::new();
    m.update(v);
    opaqs_hts::md5::hex(&m.finish())
}

/// `M5` (right, or one of them wrong) or `UR` tags added to the `@SQ` lines.
fn sq_extras(r: &mut Rng, sam: &[u8], contigs: &[Contig], st: &mut Vec<&'static str>) -> Vec<u8> {
    let mode = r.below(100);
    if mode >= 22 {
        return sam.to_vec();
    }
    let wrong = if (10..13).contains(&mode) {
        r.below(contigs.len() as u64) as usize
    } else {
        usize::MAX
    };
    let mut out = Vec::with_capacity(sam.len() + 200);
    let mut i = 0usize;
    for l in sam.split_inclusive(|&b| b == b'\n') {
        if !l.starts_with(b"@SQ\t") {
            out.extend_from_slice(l);
            continue;
        }
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        out.extend_from_slice(body);
        let c = &contigs[i.min(contigs.len() - 1)];
        if mode < 13 {
            let mut m = md5_hex(&c.up);
            if i == wrong {
                m = md5_hex(b"not this one");
            }
            out.extend_from_slice(format!("\tM5:{m}").as_bytes());
        } else {
            // a local name only: no reader may go elsewhere for it
            out.extend_from_slice(b"\tUR:nowhere.fa");
        }
        out.push(b'\n');
        i += 1;
    }
    if i > 0 {
        st.push(if mode < 10 {
            "sam: M5 in @SQ"
        } else if mode < 13 {
            "sam: a wrong M5 in @SQ"
        } else {
            "sam: UR in @SQ"
        });
    }
    out
}

/// Mate pairs C stores so that its own decoder gives them back changed (ledger D17; the port
/// keeps them detached): a mate's strand bit that disagrees with the other read, both mates
/// at the same start with the longer one first, `RNEXT` naming another reference, an
/// unmapped mate with a TLEN. Every read inside the longest contig, so the reference decodes
/// both files.
fn odd_sam(r: &mut Rng, contigs: &[Contig]) -> Vec<u8> {
    let (t, c) = contigs
        .iter()
        .enumerate()
        .max_by_key(|(_, c)| c.up.len())
        .expect("a contig");
    let len = c.up.len();
    let other = contigs.iter().enumerate().find(|(i, _)| *i != t);
    let mut recs: Vec<(usize, String)> = Vec::new();
    let n = if len < 80 { 0 } else { 1 + r.below(25) };
    let rl_max = (len / 8).clamp(5, 40) as u64;
    for k in 0..n {
        let rl1 = 5 + r.below(rl_max) as usize;
        let mut rl2 = 5 + r.below(rl_max) as usize;
        let p1 = 1 + r.below((len - 2 * rl_max as usize - 10) as u64) as usize;
        let mut p2 = p1 + 1 + r.below(rl_max) as usize;
        let kind = r.below(4);
        let (mut f1, mut f2) = (1 | 64, 1 | 128);
        let (mut rn1, rn2) = ("=".to_string(), "=".to_string());
        let mut unm2 = false;
        match kind {
            0 => {
                // the second mate reverse, the first not told so
                f2 |= 16;
            }
            1 => {
                // same start, the first read the longer
                p2 = p1;
                rl2 = rl2.min(rl1.saturating_sub(1)).max(1);
            }
            2 => match other {
                Some((_, o)) => rn1.clone_from(&o.name),
                None => f2 |= 16,
            },
            _ => {
                unm2 = true;
                p2 = p1;
                f1 |= 8;
                f2 |= 4;
            }
        }
        let e1 = p1 + rl1 - 1;
        let e2 = if unm2 { p1 } else { p2 + rl2 - 1 };
        let span = (e1.max(e2) - p1.min(p2) + 1) as i64;
        // the first read gets the positive TLEN, as SAM writers usually do
        let (t1, t2) = (span, -span);
        let seq = |r: &mut Rng, p: usize, l: usize| -> String {
            (0..l)
                .map(|i| char::from(c.up.get(p - 1 + i).copied().unwrap_or(b'N')))
                .map(|b| if r.chance(3) { 'A' } else { b })
                .collect()
        };
        let s1 = seq(r, p1, rl1);
        let q1 = qual_of(r, rl1);
        recs.push((
            p1,
            [
                format!("o{k}"),
                f1.to_string(),
                c.name.clone(),
                p1.to_string(),
                "40".into(),
                format!("{rl1}M"),
                rn1,
                p2.to_string(),
                t1.to_string(),
                s1,
                q1,
            ]
            .join("\t"),
        ));
        let (cig2, mq2) = if unm2 {
            ("*".to_string(), "0")
        } else {
            (format!("{rl2}M"), "40")
        };
        let s2 = seq(r, p2, rl2);
        let q2 = qual_of(r, rl2);
        recs.push((
            p2,
            [
                format!("o{k}"),
                f2.to_string(),
                c.name.clone(),
                p2.to_string(),
                mq2.into(),
                cig2,
                rn2,
                p1.to_string(),
                t2.to_string(),
                s2,
                q2,
            ]
            .join("\t"),
        ));
    }
    recs.sort_by_key(|x| x.0);
    let mut out = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for c in contigs {
        out.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.up.len()));
    }
    for (_, l) in recs {
        out.push_str(&l);
        out.push('\n');
    }
    out.into_bytes()
}

/// The records `exe` decodes from `name` (`view --no-PG -T`), the first eleven fields (the
/// QNAME left out when `no_qname`), sorted; `None` when it fails.
fn records_by(
    exe: &Path,
    dir: &Path,
    name: &str,
    fa: &str,
    no_qname: bool,
) -> Option<Vec<Vec<u8>>> {
    match decoded(exe, dir, name, fa, no_qname) {
        (0, v) => Some(v),
        _ => None,
    }
}

/// What `exe` decodes from `name` (`view --no-PG -T`, without `-T` when `fa` is empty): its
/// exit status (-999 when it did not end) and the lines it wrote before it ended, as
/// [`records_by`] gives them.
///
/// A QUAL of `?` and spaces counts as `*`: a missing quality in a CRAM 2.x `no_ref` file is
/// stored as per-base features of 255, and the decoder sets the bases without one to 30
/// (both readers, cram_decode.c:1604 and 1626). The writers agree on it; it is not a pairing
/// difference. The CIGAR is as CRAM can hold it ([`cram_cigar`]).
fn decoded(exe: &Path, dir: &Path, name: &str, fa: &str, no_qname: bool) -> (i32, Vec<Vec<u8>>) {
    let args = if fa.is_empty() {
        strs(&["view", "--no-PG", name])
    } else {
        strs(&["view", "--no-PG", "-T", fa, name])
    };
    let Some(o) = run_env(exe, dir, &args, 300) else {
        return (-999, Vec::new());
    };
    let mut v: Vec<Vec<u8>> = crlf_to_lf(&o.1)
        .split(|&b| b == b'\n')
        .filter(|l| !l.is_empty())
        .map(|l| {
            let mut f: Vec<&[u8]> = l.split(|&b| b == b'\t').take(11).collect();
            let cigar = match f[..] {
                [_, flag, _, _, _, c, ..] => cram_cigar(flag, c),
                _ => Vec::new(),
            };
            if let Some(c) = f.get_mut(5) {
                *c = &cigar;
            }
            if let Some(q) = f.get_mut(10)
                && q.contains(&b'?')
                && q.iter().all(|b| b"? ".contains(b))
            {
                *q = b"*";
            }
            if no_qname {
                f.remove(0);
            }
            f.join(&b'\t')
        })
        .collect();
    v.sort();
    (o.0, v)
}

/// The arguments of the baseline write of [`baseline_proof`]: `lossy_names=0` for
/// `lossy_names=1`, `slices_per_container=1` for any other count (the default is 1), and with
/// `to_end` the given reference instead of one built from the reads (`embed_ref=0` for
/// `embed_ref=2`), which has no clamp.
fn baseline_args(args: &[String], to_end: bool) -> Vec<String> {
    args.iter()
        .map(|a| {
            a.split(',')
                .map(|o| {
                    if o == "lossy_names=1" {
                        "lossy_names=0".to_string()
                    } else if o.starts_with("slices_per_container=") {
                        "slices_per_container=1".to_string()
                    } else if to_end && o == "embed_ref=2" {
                        "embed_ref=0".to_string()
                    } else {
                        o.to_string()
                    }
                })
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect()
}

/// How [`baseline_proof`] ended: C's own output changes the records (`true`) or not.
struct Proof {
    c_changes_records: bool,
    /// the baseline (C's bytes) gives back the input records themselves, so the port's
    /// CRAM does too, by both programs
    input_kept: bool,
}

/// The proof of a write the port makes differently on purpose (ledger D17: `lossy_names`
/// keeping the pairs of a write without it; `embed_ref=2` with several slices in a
/// container, each slice its own reference; ledger D6: `embed_ref=2` with reads to the end of
/// a contig, `to_end`). Both programs write again with
/// [`baseline_args`], where C is right: the port's baseline output `n` must be C's byte for
/// byte (or differ only by what [`by_container`] shows); then the port's original
/// output `od` must decode, with BOTH programs, to what the reference decodes from the
/// port's baseline output (read names aside when `no_qname`), failures and all. C's own
/// output `cd` is decoded too: whether it changes the records is returned.
#[allow(clippy::too_many_arguments)]
fn baseline_proof(
    c: &Check,
    dir: &Path,
    w: &Writer,
    n: &str,
    input: &str,
    fa: &str,
    (cd, od): (&[u8], &[u8]),
    no_qname: bool,
    to_end: bool,
) -> Result<Proof, String> {
    let args = baseline_args(&w.args, to_end);
    let mut sides = Vec::new();
    for (exe, prefix) in [(&c.reference, "bc_"), (&c.ours, "bo_")] {
        let o =
            run_env(exe, dir, &args, 600).ok_or(format!("{prefix}: the baseline did not end"))?;
        ref_dirs_empty(dir).map_err(|e| format!("network safety (baseline {prefix}): {e}"))?;
        let outs = outputs(dir, &o, w.to_stdout, prefix);
        sides.push((o.0, outs));
    }
    if sides[0].0 != sides[1].0 {
        return Err(format!("baseline exit {} vs {}", sides[0].0, sides[1].0));
    }
    let find = |k: usize| {
        sides[k]
            .1
            .iter()
            .find(|(x, _)| x == n)
            .map(|(_, d)| d.clone())
            .ok_or(format!("baseline output {n} missing"))
    };
    let (bc, bo) = (find(0)?, find(1)?);
    let inp = decoded(&c.reference, dir, input, fa, no_qname);
    if let Err(e) = cram_same(&c.reference, dir, &bc, &bo, w.pg)
        && by_container(c, dir, (&bc, &bo), fa, &inp.1, no_qname, w.pg).is_err()
    {
        return Err(format!("baseline {args:?}: {e}"));
    }
    std::fs::write(dir.join("p_base.cram"), &bo).map_err(|e| e.to_string())?;
    std::fs::write(dir.join("p_orig.cram"), od).map_err(|e| e.to_string())?;
    std::fs::write(dir.join("c_orig.cram"), cd).map_err(|e| e.to_string())?;
    let want = decoded(&c.reference, dir, "p_base.cram", fa, no_qname);
    let stars = Stars::of(od, &inp.1, no_qname);
    let plain = |(e, v)| (e, stars.plain(v));
    let (want, inp) = (plain(want), plain(inp));
    for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
        let got = plain(decoded(exe, dir, "p_orig.cram", fa, no_qname));
        if got != want {
            return Err(format!(
                "{who} decodes the port's CRAM (exit {}) to other records than the baseline \
                 (exit {}): {}",
                got.0,
                want.0,
                line_diff(&want.1.join(&b'\n'), &got.1.join(&b'\n'))
            ));
        }
    }
    let theirs = plain(decoded(&c.reference, dir, "c_orig.cram", fa, no_qname));
    for f in ["p_base.cram", "p_orig.cram", "c_orig.cram"] {
        let _ = std::fs::remove_file(dir.join(f));
    }
    Ok(Proof {
        c_changes_records: theirs != want,
        input_kept: inp.0 == 0 && inp == want,
    })
}

/// The reads of an input whose SEQ is `*`, by their fields before the CIGAR. A CRAM 2 has no
/// mark for them: its reader gives such a read the bases of the reference its slice carries,
/// or `=` without one. They are in no input, so they are not compared.
struct Stars {
    keys: BTreeSet<Vec<u8>>,
    first: usize,
}

impl Stars {
    /// Those of `input` when `cram` is a CRAM 2, else none.
    fn of(cram: &[u8], input: &[Vec<u8>], no_qname: bool) -> Self {
        let mut s = Self {
            keys: BTreeSet::new(),
            first: 5 - usize::from(no_qname),
        };
        if cram.get(4) == Some(&2) {
            let seq = |l: &[u8]| l.split(|&b| b == b'\t').nth(s.first + 4) == Some(b"*");
            s.keys = input.iter().filter(|l| seq(l)).map(|l| s.key(l)).collect();
        }
        s
    }

    fn key(&self, l: &[u8]) -> Vec<u8> {
        let f: Vec<&[u8]> = l.split(|&b| b == b'\t').take(self.first).collect();
        f.join(&b'\t')
    }

    /// `v` with `*` as the SEQ of these reads, sorted.
    fn plain(&self, mut v: Vec<Vec<u8>>) -> Vec<Vec<u8>> {
        for l in v.iter_mut().filter(|l| self.keys.contains(&self.key(l))) {
            let mut f: Vec<&[u8]> = l.split(|&b| b == b'\t').collect();
            if let Some(seq) = f.get_mut(self.first + 4) {
                *seq = b"*";
            }
            *l = f.join(&b'\t');
        }
        v.sort();
        v
    }
}

/// Whether every record of `v` is one of `input`, no one taken twice.
fn within(v: &[Vec<u8>], input: &[Vec<u8>]) -> bool {
    let mut pool: BTreeMap<&[u8], usize> = BTreeMap::new();
    for l in input {
        *pool.entry(l.as_slice()).or_insert(0) += 1;
    }
    v.iter().all(|l| match pool.get_mut(l.as_slice()) {
        Some(n) if *n > 0 => {
            *n -= 1;
            true
        }
        _ => false,
    })
}

/// Container `k` of `d` as a file of its own: the file definition and the header container,
/// container `k`, the EOF container. `None` when the containers do not cover the file.
fn alone(d: &[u8], k: usize) -> Option<Vec<u8>> {
    let cs = containers(d);
    if k == 0 || k + 1 >= cs.len() || cs.last()?.end != d.len() {
        return None;
    }
    let mut v = d[..cs[0].end].to_vec();
    v.extend_from_slice(&d[cs[k - 1].end..cs[k].end]);
    v.extend_from_slice(&d[cs[cs.len() - 2].end..]);
    Some(v)
}

/// [`alone`], also for the last container of a file that ends behind it (a failed run's).
fn apart(d: &[u8], k: usize) -> Option<Vec<u8>> {
    let cs = containers(d);
    if k == 0 || k + 1 != cs.len() {
        return alone(d, k);
    }
    Some([&d[..cs[0].end], &d[cs[k - 1].end..cs[k].end]].concat())
}

/// What [`shape`] finds in a container.
struct Shape {
    /// `RR` is 0 in the preservation map and no slice embeds a reference
    without_ref: bool,
    /// (contig, start) of each slice
    slices: Vec<(i64, i64)>,
}

/// The container of a file of [`alone`], as its headers describe it.
fn shape(one: &[u8]) -> Option<Shape> {
    let blocks = raw_blocks(one)?;
    let mine = |t: u8| {
        blocks
            .iter()
            .filter(move |b| b.container == 1 && b.content_type == t)
    };
    let m = &mine(1).next()?.data;
    let mut p = 0;
    get_itf8(m, &mut p)?;
    let mut rr = true;
    for _ in 0..get_itf8(m, &mut p)? {
        let key = m.get(p..p + 2)?;
        p += 2;
        match key {
            b"RN" | b"AP" => p += 1,
            b"RR" => {
                rr = *m.get(p)? != 0;
                p += 1;
            }
            b"SM" => p += 5,
            b"TD" => {
                let n = get_itf8(m, &mut p)?;
                p += usize::try_from(n).ok()?;
            }
            _ => return None,
        }
    }
    let (mut slices, mut embeds) = (Vec::new(), false);
    for b in mine(2) {
        let (d, mut p) = (&b.data, 0);
        slices.push((get_itf8(d, &mut p)?, get_itf8(d, &mut p)?));
        for _ in 0..2 {
            get_itf8(d, &mut p)?;
        }
        if one[4] >= 3 {
            get_ltf8(d, &mut p)?;
        } else {
            get_itf8(d, &mut p)?;
        }
        get_itf8(d, &mut p)?;
        for _ in 0..get_itf8(d, &mut p)? {
            get_itf8(d, &mut p)?;
        }
        embeds |= get_itf8(d, &mut p)? != -1;
    }
    Some(Shape {
        without_ref: !rr && !embeds,
        slices,
    })
}

/// The bytes of the bases a container stores as they are: its blocks BA (30) and BB (37).
fn stored_bases(one: &[u8]) -> Option<usize> {
    let b = raw_blocks(one)?;
    let of_bases = |b: &&RawBlock| b.container == 1 && [30, 37].contains(&b.content_id);
    Some(b.iter().filter(of_bases).map(|b| b.data.len()).sum())
}

/// Whether the port wrote container `k` without a reference where C's has one, or where C's
/// names none but was compared with one: a slice of several contigs with `embed_ref=2`
/// (ledger D17 (v)), which stores fewer bases than the port's.
fn rescued(cd: &[u8], od: &[u8], k: usize) -> Option<bool> {
    let (one_c, one_o) = (apart(cd, k)?, apart(od, k)?);
    let (c, o) = (shape(&one_c)?, shape(&one_o)?);
    let several = |s: &Shape| s.slices.iter().all(|x| x.0 == -2);
    Some(
        o.without_ref
            && (!c.without_ref
                || (several(&c) && several(&o) && stored_bases(&one_o)? > stored_bases(&one_c)?)),
    )
}

/// The containers of the port's `od` written without a reference where C's `cd` has one
/// ([`rescued`]).
fn off_ref_containers(cd: &[u8], od: &[u8]) -> Option<Vec<usize>> {
    let (cc, oc) = (containers(cd), containers(od));
    if cc.len() != oc.len() {
        return None;
    }
    let mut v = Vec::new();
    for k in 1..oc.len().saturating_sub(1) {
        if cd[cc[k - 1].end..cc[k].end] == od[oc[k - 1].end..oc[k].end] {
            continue;
        }
        if rescued(cd, od, k)? {
            v.push(k);
        }
    }
    Some(v)
}

/// Whether all that differs between the outputs of two runs that failed alike, cut short where
/// the input stops, are containers the port wrote without a reference (ledger D17 (v)). `pg`:
/// the headers have a `@PG` line each, which names the program, and are not compared.
fn cut_short_but_for_off_ref(cd: &[u8], od: &[u8], pg: bool) -> bool {
    let (cc, oc) = (containers(cd), containers(od));
    let (Some(c0), Some(o0)) = (cc.first(), oc.first()) else {
        return false;
    };
    cc.len() == oc.len()
        && (pg || cd[..c0.end] == od[..o0.end])
        && (1..oc.len()).all(|k| {
            cd[cc[k - 1].end..cc[k].end] == od[oc[k - 1].end..oc[k].end]
                || rescued(cd, od, k) == Some(true)
        })
}

/// The contig lengths of `fa` by its `.fai` (the contigs of a case stand in the same order in
/// its `@SQ` lines).
fn fai_lengths(fa: &str) -> Vec<i64> {
    let t = std::fs::read_to_string(format!("{fa}.fai")).unwrap_or_default();
    t.lines()
        .map(|l| l.split('\t').nth(1).map_or(0, |x| x.parse().unwrap_or(0)))
        .collect()
}

/// The containers of the port that differ from C's, by reason.
#[derive(Default, Debug)]
struct Differ {
    /// written without a reference
    off_ref: usize,
    /// reads without a contig (POS, CRAM 3.1)
    no_contig: usize,
    /// a mate pair
    pairs: usize,
}

/// The proof of the differences ledger D17 allows in one file, container by container: the
/// header containers are the same, and where the data containers differ (the first eight of
/// each kind), C's alone ([`alone`]) does not decode, or gives back a record that is not in `input`, while the
/// port's gives back records of `input` only, the same ones with both programs.
fn by_container(
    c: &Check,
    dir: &Path,
    (cd, od): (&[u8], &[u8]),
    fa: &str,
    input: &[Vec<u8>],
    no_qname: bool,
    pg: bool,
) -> Result<Differ, String> {
    let (cc, oc) = (containers(cd), containers(od));
    if cc.len() != oc.len() || cc.len() < 3 {
        return Err(format!("{} vs {} containers", cc.len(), oc.len()));
    }
    let heads = (&cd[..cc[0].end], &od[..oc[0].end]);
    if heads.0 != heads.1
        && !(pg
            && header_of(&c.reference, dir, "hc.cram", cd, false)
                == header_of(&c.reference, dir, "ho.cram", od, true))
    {
        return Err("the headers differ".into());
    }
    let off = off_ref_containers(cd, od).ok_or("the containers do not parse")?;
    let stars = Stars::of(od, input, no_qname);
    let input = stars.plain(input.to_vec());
    let mut found = Differ::default();
    for k in 1..oc.len() - 1 {
        if cd[cc[k - 1].end..cc[k].end] == od[oc[k - 1].end..oc[k].end] {
            continue;
        }
        let kind = if off.contains(&k) {
            &mut found.off_ref
        } else if oc[k].ref_id == -1 {
            &mut found.no_contig
        } else {
            &mut found.pairs
        };
        *kind += 1;
        // eight of a kind are decoded alone (a file can have thousands of containers);
        // `comes_back` reads all of the port's
        if *kind > 8 {
            continue;
        }
        let (Some(one_c), Some(one_o)) = (alone(cd, k), alone(od, k)) else {
            return Err("the containers do not cover the file".into());
        };
        std::fs::write(dir.join("one_c.cram"), one_c).map_err(|e| e.to_string())?;
        std::fs::write(dir.join("one_o.cram"), one_o).map_err(|e| e.to_string())?;
        let read = |exe: &Path, name: &str| {
            let (e, v) = decoded(exe, dir, name, fa, no_qname);
            (e, stars.plain(v))
        };
        let ours = read(&c.reference, "one_o.cram");
        if ours.0 != 0 || !within(&ours.1, &input) || read(&c.ours, "one_o.cram") != ours {
            return Err(format!(
                "container {k} of the port gives back a record the input does not hold (exit {})",
                ours.0
            ));
        }
        let theirs = read(&c.reference, "one_c.cram");
        // a slice that starts behind its contig reads by luck: the reader takes the bytes
        // that follow in the FASTA file (nothing after the last contig, a line end, a name)
        let by_luck = || {
            let lens = fai_lengths(fa);
            let s = alone(cd, k).and_then(|d| shape(&d)).map(|s| s.slices);
            s.unwrap_or_default().iter().any(|(id, start)| {
                usize::try_from(*id).is_ok_and(|i| lens.get(i).is_some_and(|l| start > l))
            })
        };
        if theirs.0 == 0 && within(&theirs.1, &input) && !(off.contains(&k) && by_luck()) {
            return Err(format!(
                "container {k}: both programs' bytes give back input records"
            ));
        }
    }
    for f in ["one_c.cram", "one_o.cram"] {
        let _ = std::fs::remove_file(dir.join(f));
    }
    if found.off_ref + found.no_contig + found.pairs == 0 {
        return Err("no data container differs".into());
    }
    Ok(found)
}

/// The proof every write of the port has to pass: its outputs together (`view -U` splits the
/// input) give back the records of the input with both programs, by a default read. Read
/// names aside when `no_qname` (`lossy_names`), and the SEQ of [`Stars`].
fn comes_back(
    c: &Check,
    dir: &Path,
    outs: &[(String, Vec<u8>)],
    fa: &str,
    input: &[Vec<u8>],
    no_qname: bool,
) -> Result<(), String> {
    let Some((_, first)) = outs.first() else {
        return Err("no output".into());
    };
    let stars = Stars::of(first, input, no_qname);
    let want = stars.plain(input.to_vec());
    for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
        let mut got = Vec::new();
        for (n, d) in outs {
            std::fs::write(dir.join("back.cram"), d).map_err(|e| e.to_string())?;
            let (e, v) = decoded(exe, dir, "back.cram", fa, no_qname);
            if e != 0 {
                return Err(format!("{who} does not read the port's {n} (exit {e})"));
            }
            got.extend(v);
        }
        let got = stars.plain(got);
        if got != want {
            return Err(format!(
                "{who} reads the port's CRAM to other records than the input: {}",
                line_diff(&want.join(&b'\n'), &got.join(&b'\n'))
            ));
        }
    }
    let _ = std::fs::remove_file(dir.join("back.cram"));
    Ok(())
}

// ---------------------------------------------------------------- the writer options

struct Writer {
    args: Vec<String>,
    stages: Vec<&'static str>,
    /// `@PG` lines written (the header container is compared as decoded)
    pg: bool,
    /// standard output carries the CRAM
    to_stdout: bool,
    /// a reference may be built from the reads (`embed_ref=2`, asked for or automatic)
    embed2: bool,
    /// `lossy_names=1`
    lossy: bool,
}

fn writer_args(r: &mut Rng, input: &str, abs_fa: &str) -> Writer {
    let mut a: Vec<String> = vec!["view".into()];
    let mut st: Vec<&'static str> = Vec::new();
    let pg = r.chance(20);
    if pg {
        st.push("write: @PG kept");
    } else {
        a.push("--no-PG".into());
    }
    let mut o: Vec<String> = Vec::new();
    let mut with_ref = true;
    match r.below(100) {
        0..=59 => a.extend(["-T".into(), "ref.fa".into()]),
        60..=74 => {
            a.extend(["-T".into(), abs_fa.to_string()]);
            st.push("write: -T absolute");
        }
        75..=79 => a.extend(["--reference".into(), "ref.fa".into()]),
        80..=86 => {
            o.push("reference=ref.fa".into());
            st.push("write: reference= option");
        }
        _ => with_ref = false,
    }
    let mut no_ref = false;
    if (!with_ref && r.chance(75)) || (with_ref && r.chance(8)) {
        no_ref = true;
    }
    match r.below(20) {
        0 => o.push("version=2.0".into()),
        1..=4 => o.push("version=2.1".into()),
        5..=10 => o.push("version=3.0".into()),
        11..=16 => o.push("version=3.1".into()),
        _ => {}
    }
    if no_ref {
        o.push("no_ref=1".into());
    }
    // embed_ref=1 needs a reference (C crashes on embed_ref=1 with no_ref: refused, D4,
    // a fixed case), so no reference gives only 2
    let mut embed = if !with_ref && !no_ref { 2 } else { -1 };
    if !no_ref && r.chance(12) {
        embed = if with_ref { r.below(3) as i64 } else { 2 };
        o.push(format!("embed_ref={embed}"));
        st.push("write: embed_ref=");
    }
    if embed == 2 {
        st.push("write: a reference built from the reads");
    }
    let lossy = r.chance(8);
    if lossy {
        o.push("lossy_names=1".into());
        st.push("write: lossy_names=1");
    }
    if r.chance(15) {
        o.push(r.pick(&["fast", "normal", "small", "archive"]).into());
        st.push("write: a profile");
    }
    if r.chance(20) {
        o.push(format!("level={}", r.below(10)));
        st.push("write: level=");
    }
    let small_slices = r.chance(25);
    if small_slices {
        let n = if r.chance(30) {
            1 + r.below(5)
        } else {
            1 + r.below(400)
        };
        o.push(format!("seqs_per_slice={n}"));
    }
    if r.chance(8) {
        o.push(format!("bases_per_slice={}", 50 + r.below(20_000)));
    }
    if r.chance(15) {
        o.push(format!("slices_per_container={}", 1 + r.below(4)));
        // several slices need slices smaller than the input
        if !small_slices && r.chance(70) {
            o.push(format!("seqs_per_slice={}", 1 + r.below(60)));
        }
    }
    if r.chance(10) {
        o.push(format!("multi_seq_per_slice={}", r.below(3) as i64 - 1));
        st.push("write: multi_seq_per_slice");
    }
    for opt in [
        "use_bzip2",
        "use_rans",
        "use_tok",
        "use_fqz",
        "use_arith",
        "store_md",
        "store_nm",
        "ignore_md5",
        "pos_delta",
    ] {
        if r.chance(6) {
            o.push(format!("{opt}={}", u64::from(r.chance(70))));
            st.push("write: a codec or store switch");
        }
    }
    match r.below(100) {
        0..=59 => {
            a.push("-C".into());
            for x in o {
                a.push("--output-fmt-option".into());
                a.push(x);
            }
        }
        60..=79 => {
            a.extend(["-O".into(), "cram".into()]);
            for x in o {
                a.push("--output-fmt-option".into());
                a.push(x);
            }
        }
        _ => {
            let mut f = String::from("cram");
            for x in o {
                f.push(',');
                f.push_str(&x);
            }
            a.extend(["-O".into(), f]);
            st.push("write: -O cram,OPTS");
        }
    }
    match r.below(100) {
        0..=7 => {
            a.push("-1".into());
            st.push("write: -1");
        }
        8..=12 => {
            a.push("-u".into());
            st.push("write: -u");
        }
        _ => {}
    }
    if r.chance(10) {
        a.push("--remove-ur".into());
        st.push("write: --remove-ur");
    }
    if r.chance(10) {
        a.extend(["-q".into(), "20".into(), "-U".into(), "un.cram".into()]);
        st.push("write: -U");
    }
    let to_stdout = r.chance(15);
    if to_stdout {
        st.push("write: standard output");
    } else {
        a.extend(["-o".into(), "x.cram".into()]);
    }
    a.push(input.to_string());
    Writer {
        args: a,
        stages: st,
        pg,
        to_stdout,
        embed2: embed == 2,
        lossy,
    }
}

// ---------------------------------------------------------------- CRAM structure

/// One block of a CRAM file, uncompressed by the port's reader.
struct RawBlock {
    container: usize,
    /// The method byte as stored.
    method: u8,
    /// The first byte of the data as stored (the flags of rANS Nx16), 0 when empty.
    first: u8,
    content_type: u8,
    content_id: i32,
    data: Vec<u8>,
}

/// Every block of every container after the file definition, uncompressed; `None` when one
/// does not parse or uncompress.
fn raw_blocks(d: &[u8]) -> Option<Vec<RawBlock>> {
    use opaqs_hts::cram::io::{Block, uncompress_block};
    if d.len() < 26 || &d[..4] != b"CRAM" {
        return None;
    }
    let major = d[4];
    let mut v = Vec::new();
    let (mut p, mut container) = (26, 0);
    while p < d.len() {
        let len = i32::from_le_bytes(d.get(p..p + 4)?.try_into().ok()?);
        p += 4;
        for _ in 0..4 {
            get_itf8(d, &mut p)?;
        }
        if major >= 3 {
            get_ltf8(d, &mut p)?;
        } else {
            get_itf8(d, &mut p)?;
        }
        get_ltf8(d, &mut p)?;
        get_itf8(d, &mut p)?;
        let nl = get_itf8(d, &mut p)?;
        for _ in 0..nl.clamp(0, 100_000) {
            get_itf8(d, &mut p)?;
        }
        if major >= 3 {
            p += 4;
        }
        let end = p.checked_add(usize::try_from(len).ok()?)?;
        if end > d.len() {
            return None;
        }
        while p < end {
            let (method, content_type) = (*d.get(p)?, *d.get(p + 1)?);
            p += 2;
            let content_id = get_itf8(d, &mut p)? as i32;
            let comp_size = get_itf8(d, &mut p)? as i32;
            let uncomp_size = get_itf8(d, &mut p)? as i32;
            let data = d.get(p..p + usize::try_from(comp_size).ok()?)?.to_vec();
            p += data.len() + if major >= 3 { 4 } else { 0 };
            let first = data.first().copied().unwrap_or(0);
            let mut b = Block {
                method,
                orig_method: method,
                content_type,
                content_id,
                comp_size,
                uncomp_size,
                crc32: 0,
                crc_part: 0,
                crc32_checked: true,
                data,
                idx: 0,
                byte: 0,
                bit: 7,
                ..Block::default()
            };
            let mut e = Vec::new();
            uncompress_block(&mut b, &mut opaqs_hts::log::Log::new(&mut e)).ok()?;
            v.push(RawBlock {
                container,
                method,
                first,
                content_type,
                content_id,
                data: b.data,
            });
        }
        // (a CRAM 2 header container is longer than it says, see `containers`)
        p = p.max(end);
        container += 1;
    }
    Some(v)
}

/// The writer options turn the fqzcomp quality codec on (CRAM 3.1 only).
fn fqz_on(args: &[String]) -> bool {
    args.iter().any(|a| {
        a.split(',')
            .any(|o| matches!(o, "small" | "archive" | "use_fqz=1"))
    })
}

/// A difference the port makes on purpose (ledger D17): C tries fqzcomp on the quality
/// block, the trial reverses the qualities of reverse reads in place, fails on a record
/// without qualities and returns before it puts them back (fqzcomp_qual.c:1085-1105 and
/// 1117-1121 skip 1196-1215); a method tried after it (cram_io.c:1802) then stores the
/// reversed block. Here: every block the same uncompressed, except quality blocks (content
/// id 12) of the same length and the same bytes in another order, at least one of them.
fn fqz_explained(cd: &[u8], od: &[u8], pg: bool) -> Result<(), String> {
    if cd.get(4..6) != Some(&[3, 1]) {
        return Err("not CRAM 3.1".into());
    }
    let (Some(cb), Some(ob)) = (raw_blocks(cd), raw_blocks(od)) else {
        return Err("a CRAM does not parse".into());
    };
    if cb.len() != ob.len() {
        return Err(format!("{} vs {} blocks", cb.len(), ob.len()));
    }
    let mut reordered = 0;
    for (x, y) in cb.iter().zip(&ob) {
        if (x.container, x.content_type, x.content_id)
            != (y.container, y.content_type, y.content_id)
        {
            return Err("the block layouts differ".into());
        }
        if x.data == y.data || (pg && x.container == 0) {
            continue;
        }
        let sorted = |v: &[u8]| {
            let mut s = v.to_vec();
            s.sort_unstable();
            s
        };
        if x.content_type != 4 || x.content_id != 12 || sorted(&x.data) != sorted(&y.data) {
            return Err(format!(
                "container {} block {}/{} differs beyond quality order",
                x.container, x.content_type, x.content_id
            ));
        }
        reordered += 1;
    }
    if reordered == 0 {
        return Err("no quality block differs".into());
    }
    Ok(())
}

// ---------------------------------------------------------------- one case

/// The outputs of one writer run: standard output when it carries CRAM, then the files.
fn outputs(dir: &Path, o: &Out, to_stdout: bool, prefix: &str) -> Vec<(String, Vec<u8>)> {
    let mut v = Vec::new();
    if to_stdout {
        v.push(("stdout".to_string(), o.1.clone()));
    }
    for n in ["x.cram", "un.cram"] {
        let p = dir.join(n);
        if let Ok(d) = std::fs::read(&p) {
            let _ = std::fs::rename(&p, dir.join(format!("{prefix}{n}")));
            v.push((n.to_string(), d));
        }
    }
    v
}

/// Both programs read the port's CRAM output back.
fn read_back(c: &mut Check, dir: &Path, d: &[u8], fa: &str) -> Result<(), String> {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).expect("read dir");
    std::fs::write(dir.join("o.cram"), d).expect("o.cram");
    let args: Vec<String> = ["view", "-h", "--no-PG", "-T", fa, "o.cram"]
        .iter()
        .map(|s| (*s).to_string())
        .collect();
    let ro = run_env(&c.reference, dir, &args, 300);
    ref_dirs_empty(dir)?;
    let oo = run_env(&c.ours, dir, &args, 300);
    ref_dirs_empty(dir)?;
    let (Some(ro), Some(oo)) = (ro, oo) else {
        return Err("a reader did not end".into());
    };
    if ro.0 != oo.0 {
        return Err(format!(
            "read back: exit {} vs {}\n--- ref stderr\n{}--- ours\n{}",
            ro.0,
            oo.0,
            show(&ro.2),
            show(&oo.2)
        ));
    }
    if ro.1 != oo.1 {
        return Err(format!(
            "read back: stdout differs: {}",
            line_diff(&ro.1, &oo.1)
        ));
    }
    let av: Vec<&str> = args.iter().map(String::as_str).collect();
    compare_stderr(&fix_ref_err(&ro.2), &oo.2, &av, no_table)
        .map_err(|e| format!("read back: {e}"))?;
    if ro.0 == 0 {
        c.hit("read back same");
    }
    Ok(())
}

/// Whether a mapped read of `sam` ends on the last base of its contig or past it.
fn reaches_end(sam: &[u8]) -> bool {
    reaches(sam, 0)
}

/// Whether a mapped read of `sam` ends past the last base of its contig.
fn reaches_past_end(sam: &[u8]) -> bool {
    reaches(sam, 1)
}

/// Whether a mapped read of `sam` ends `past` bases or more after the last one its `@SQ` line
/// gives (`LN`; the read's end is its CIGAR's reference span counted from POS), or an
/// unmapped one is placed behind that base.
fn reaches(sam: &[u8], past: i64) -> bool {
    let text = String::from_utf8_lossy(sam);
    let mut ln: std::collections::BTreeMap<&str, i64> = std::collections::BTreeMap::new();
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] == "@SQ" {
            let tag = |k: &str| f.iter().find_map(|x| x.strip_prefix(k));
            if let (Some(n), Some(len)) = (tag("SN:"), tag("LN:")) {
                ln.insert(n, len.parse().unwrap_or(0));
            }
            continue;
        }
        if l.starts_with('@') || f.len() < 6 {
            continue;
        }
        let flag: u32 = f[1].parse().unwrap_or(4);
        let pos: i64 = f[3].parse().unwrap_or(0);
        if flag & 4 != 0 && ln.get(f[2]).is_some_and(|&len| pos > len) {
            return true;
        }
        if flag & 4 != 0 || pos < 1 || f[5] == "*" {
            continue;
        }
        let (mut span, mut n) = (0i64, 0i64);
        for ch in f[5].chars() {
            if let Some(d) = ch.to_digit(10) {
                n = n * 10 + i64::from(d);
            } else {
                if "MDN=X".contains(ch) {
                    span += n;
                }
                n = 0;
            }
        }
        if ln.get(f[2]).is_some_and(|&len| pos + span > len + past) {
            return true;
        }
    }
    false
}

fn one_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let dir = base.join("w");
    std::fs::create_dir_all(&dir).expect("case dir");
    let reference = c.reference.clone();
    let contigs = rand_contigs(r);
    std::fs::write(dir.join("ref.fa"), fasta_text(r, &contigs)).expect("ref.fa");
    make(&reference, &dir, &["faidx", "ref.fa"]);
    let fa = dir.join("ref.fa").to_string_lossy().into_owned();
    let mut st: Vec<&'static str> = Vec::new();
    let (sam, sf) = match r.below(100) {
        0..=2 => {
            st.push("sam: many thousand reads");
            (large_sam(r, &contigs), SamFacts::default())
        }
        3..=8 => {
            st.push("sam: odd mate pairs");
            (
                odd_sam(r, &contigs),
                SamFacts {
                    sorted: true,
                    ..SamFacts::default()
                },
            )
        }
        _ => rand_sam(r, &contigs, true),
    };
    let sam = sq_extras(r, &sam, &contigs, &mut st);
    std::fs::write(dir.join("in.sam"), &sam).expect("in.sam");
    for (on, s) in [
        (sf.pairs, "sam: pairs"),
        (!sf.sorted, "sam: unsorted"),
        (sf.empty || sf.header_only, "sam: empty or header only"),
        (sf.past_end, "sam: reads past the contig end"),
        (sf.end_reads, "sam: deletions across the contig end"),
    ] {
        if on {
            st.push(s);
        }
    }
    let mut input = "in.sam";
    if r.chance(30) {
        let a: Vec<String> = ["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        if run_env(&reference, &dir, &a, 300).is_some_and(|o| o.0 == 0) {
            input = "in.bam";
            st.push("write: BAM input");
        }
    }
    let w = writer_args(r, input, &fa);
    let _ = std::fs::write(dir.join("write.txt"), w.args.join(" "));
    let co = run_env(&reference, &dir, &w.args, 600);
    if let Err(e) = ref_dirs_empty(&dir) {
        c.fail(format!("{:?}: network safety (reference): {e}", w.args));
        return;
    }
    let Some(co) = co else {
        c.fail(format!("{:?}: the reference did not end", w.args));
        return;
    };
    let couts = outputs(&dir, &co, w.to_stdout, "c_");
    let oo = run_env(&c.ours, &dir, &w.args, 600);
    if let Err(e) = ref_dirs_empty(&dir) {
        c.fail(format!("{:?}: network safety (ours): {e}", w.args));
        return;
    }
    let Some(oo) = oo else {
        c.fail(format!("{:?}: the port did not end", w.args));
        return;
    };
    let oouts = outputs(&dir, &oo, w.to_stdout, "o_");
    let a: Vec<&str> = w.args.iter().map(String::as_str).collect();
    // ledger D6: the clamp of a built reference that reads end on, or past the end of
    let to_end = w.embed2 && reaches_end(&sam);
    if to_end {
        c.hit("embed_ref=2: reads to the end of a contig or past it");
    }
    if w.embed2
        && co.0 < 0
        && oo.0 == 0
        && !w.args.iter().any(|x| x == "-U")
        && oouts
            .iter()
            .any(|(_, d)| containers(d).iter().any(|x| x.slices >= 2))
    {
        // ledger D17: C's embed_ref=2 over-read (several slices a container) crashed it;
        // the port's CRAM must decode, with both programs, to the input records
        let want = decoded(&reference, &dir, input, &fa, w.lossy);
        let ours = c.ours.clone();
        for (n, od) in &oouts {
            std::fs::write(dir.join("p_crash.cram"), od).expect("p_crash");
            for exe in [&reference, &ours] {
                let got = decoded(exe, &dir, "p_crash.cram", &fa, w.lossy);
                if want.0 != 0 || got != want {
                    c.fail(format!(
                        "{:?}: the reference crashed ({}); output {n} decodes to other records: {}",
                        w.args,
                        co.0,
                        line_diff(&want.1.join(&b'\n'), &got.1.join(&b'\n'))
                    ));
                    return;
                }
            }
        }
        c.hit("d17: embed_ref=2, C crashed on its over-read, the port's CRAM decodes to the input");
        return;
    }
    if co.0 != oo.0 {
        c.fail(format!(
            "{:?}: exit {} vs {}\n--- ref stderr\n{}--- ours\n{}",
            w.args,
            co.0,
            oo.0,
            show(&co.2),
            show(&oo.2)
        ));
        return;
    }
    // ledger D17: the port says once per file that it wrote containers without a reference
    let (oerr, warned) = off_ref_warnings(&oo.2);
    if let Err(e) = compare_stderr(&fix_ref_err(&co.2), &oerr, &a, no_table) {
        c.fail(format!("{:?}: {e}", w.args));
        return;
    }
    if !w.to_stdout && co.1 != oo.1 {
        c.fail(format!(
            "{:?}: stdout differs: {}",
            w.args,
            byte_diff(&co.1, &oo.1)
        ));
        return;
    }
    let cn: Vec<&String> = couts.iter().map(|x| &x.0).collect();
    let on: Vec<&String> = oouts.iter().map(|x| &x.0).collect();
    if cn != on {
        c.fail(format!("{:?}: outputs {cn:?} vs {on:?}", w.args));
        return;
    }
    // both fail alike: with `embed_ref=2` to the end of a contig C's containers before that change
    // from run to run (ledger D6), and a file cut short proves nothing
    if co.0 != 0 && to_end {
        c.hit("d6: embed_ref=2 to the end of a contig, both fail alike");
        return;
    }
    // both fail alike behind such a container, which may be the last of the file then
    if co.0 != 0
        && warned > 0
        && (couts.iter().zip(&oouts))
            .all(|((_, cd), (_, od))| cd == od || cut_short_but_for_off_ref(cd, od, w.pg))
    {
        c.hit("d17: both failed alike, a container before that without a reference");
        return;
    }
    let off: Vec<usize> = couts
        .iter()
        .zip(&oouts)
        .map(|((_, cd), (_, od))| off_ref_containers(cd, od).map_or(0, |v| v.len()))
        .collect();
    // (with `embed_ref=2` to the end of a contig C's containers change from run to run, ledger
    // D6: whether they have a reference says nothing then)
    let files = off.iter().filter(|&&n| n > 0).count();
    if warned > files || (warned < files && !to_end) {
        c.fail(format!(
            "{:?}: {warned} warnings about containers without a reference, and {off:?} such containers in the outputs",
            w.args
        ));
        return;
    }
    let inp = decoded(&reference, &dir, input, &fa, w.lossy).1;
    let mut all_same = true;
    for ((n, cd), (_, od)) in couts.iter().zip(&oouts) {
        if let Err(e) = cram_same(&reference, &dir, cd, od, w.pg) {
            all_same = false;
            if fqz_on(&w.args)
                && fqz_explained(cd, od, w.pg).is_ok()
                && (!w.pg
                    || header_of(&reference, &dir, "hc.cram", cd, false)
                        == header_of(&reference, &dir, "ho.cram", od, true))
            {
                c.hit("d17: qualities C's fqz trial reverses, kept by the port");
                continue;
            }
            let shown = by_container(c, &dir, (cd, od), &fa, &inp, w.lossy, w.pg);
            if let Ok(d) = &shown {
                for (on, stage) in [
                    (
                        d.off_ref > 0,
                        "d17: a container C cannot read back, written without a reference",
                    ),
                    (
                        d.no_contig > 0,
                        "d17: POS of reads without a contig, kept by the port",
                    ),
                    (
                        d.pairs > 0 && !w.lossy,
                        "d17: a mate pair C changes, kept by the port",
                    ),
                    (
                        d.pairs > 0 && w.lossy,
                        "d17: lossy names, pairs kept as without them",
                    ),
                ] {
                    if on {
                        c.hit(stage);
                    }
                }
                continue;
            }
            let multi = w.embed2 && containers(od).iter().any(|x| x.slices >= 2);
            if w.lossy || multi {
                match baseline_proof(c, &dir, &w, n, input, &fa, (cd, od), w.lossy, to_end) {
                    Ok(p) => {
                        if p.input_kept {
                            c.hit("d17 proof: both programs give back the input records");
                        }
                        if multi {
                            c.hit("d17: embed_ref=2, each slice its own reference");
                            if p.c_changes_records {
                                c.hit("embed_ref=2: C's own CRAM decodes to other records");
                            }
                        }
                        if w.lossy && !multi {
                            if !p.c_changes_records && !to_end {
                                c.fail(format!(
                                    "{:?}: output {n}: {e} (C's lossy output keeps the records of the baseline, so the bytes should be the same)",
                                    w.args
                                ));
                                return;
                            }
                            c.hit("d17: lossy names, pairs kept as without them");
                        }
                        continue;
                    }
                    // (a wrong M5 in the header leaves no baseline with the given reference)
                    Err(_) if to_end && comes_back(c, &dir, &oouts, &fa, &inp, w.lossy).is_ok() => {
                        c.hit("d6: embed_ref=2 to the end of a contig, both decode the port's");
                        continue;
                    }
                    Err(why) => {
                        c.fail(format!("{:?}: output {n}: {e} ({why})", w.args));
                        return;
                    }
                }
            }
            let mut why = shown.err().unwrap_or_default();
            if to_end {
                // C's clamp is what `malloc` left: its file is good or bad by chance
                match comes_back(c, &dir, &oouts, &fa, &inp, w.lossy) {
                    Ok(()) => {
                        c.hit("d6: embed_ref=2 to the end of a contig, both decode the port's");
                        continue;
                    }
                    Err(b) => {
                        let _ = write!(why, "; {b}");
                    }
                }
            }
            c.fail(format!("{:?}: output {n}: {e} ({why})", w.args));
            return;
        }
    }
    if co.0 != 0 {
        c.hit("write failed alike");
        return;
    }
    if let Err(e) = comes_back(c, &dir, &oouts, &fa, &inp, w.lossy) {
        c.fail(format!("{:?}: {e}", w.args));
        return;
    }
    c.hit("the port's CRAM gives back the input, both programs");
    c.hit("write compared");
    if all_same {
        c.hit("write same");
    }
    for s in st {
        c.hit(s);
    }
    for s in &w.stages {
        c.hit(s);
    }
    for (k, (n, od)) in oouts.iter().enumerate() {
        match (od.get(4), od.get(5)) {
            (Some(2), Some(0)) => c.hit("cram: v2.0"),
            (Some(2), Some(1)) => c.hit("cram: v2.1"),
            (Some(3), Some(0)) => c.hit("cram: v3.0"),
            (Some(3), Some(1)) => c.hit("cram: v3.1"),
            _ => {}
        }
        let cs = containers(od);
        // the header container, the data containers, the EOF container
        let data = cs.len().saturating_sub(2);
        if data >= 2 {
            c.hit("cram: several containers");
        }
        if cs.iter().any(|x| x.slices >= 2) {
            c.hit("cram: several slices in a container");
        }
        if cs.iter().skip(1).any(|x| x.ref_id == -2) {
            c.hit("cram: multi-reference container");
        }
        let methods: BTreeSet<u8> = cs.iter().skip(1).flat_map(|x| x.methods.clone()).collect();
        for (m, s) in [
            (1u8, "cram: gzip blocks"),
            (2, "cram: bzip2 blocks"),
            (4, "cram: rANS 4x8 blocks"),
            (5, "cram: rANS Nx16 blocks"),
            (6, "cram: arith blocks"),
            (7, "cram: fqzcomp blocks"),
            (8, "cram: tok3 blocks"),
        ] {
            if methods.contains(&m) {
                c.hit(s);
            }
        }
        if let Err(e) = read_back(c, &base.join(format!("rd{k}")), od, &fa) {
            c.fail(format!("{:?}: output {n}: {e}", w.args));
            return;
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn cram_writing_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7d1_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        one_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&base);
        } else {
            kept(&base);
        }
    }
    let ok = c.stages.get("write compared").copied().unwrap_or(0);
    let pct = |p: u64| by_chance(ok * p / 100);
    c.finish(
        "differential_cram_write",
        seed,
        &[
            ("write compared", by_chance(n * 85 / 100)),
            ("write same", by_chance(n * 50 / 100)),
            ("write: a reference built from the reads", pct(5)),
            ("write: embed_ref=", pct(8)),
            ("write: lossy_names=1", pct(5)),
            (
                "d17: a mate pair C changes, kept by the port",
                by_chance(n * 4 / 100),
            ),
            (
                "d17: a container C cannot read back, written without a reference",
                by_chance(n * 6 / 100),
            ),
            (
                "the port's CRAM gives back the input, both programs",
                pct(100),
            ),
            ("sam: deletions across the contig end", pct(8)),
            ("sam: odd mate pairs", by_chance(n * 5 / 100)),
            ("sam: many thousand reads", by_chance(n * 3 / 100)),
            ("cram: v2.0", pct(5)),
            ("cram: multi-reference container", pct(20)),
            ("write failed alike", by_chance(n / 400)),
            ("read back same", pct(100)),
            ("cram: v2.1", pct(17)),
            ("cram: v3.0", pct(25)),
            ("cram: v3.1", pct(40)),
            ("write: @PG kept", pct(20)),
            ("write: -T absolute", pct(15)),
            ("write: reference= option", pct(7)),
            ("write: BAM input", pct(25)),
            ("write: a profile", pct(15)),
            ("write: level=", pct(20)),
            ("write: -1", pct(8)),
            ("write: standard output", pct(15)),
            ("write: -U", pct(10)),
            ("write: --remove-ur", pct(10)),
            ("cram: several containers", pct(15)),
            ("cram: several slices in a container", pct(10)),
            ("cram: gzip blocks", pct(50)),
            ("cram: rANS Nx16 blocks", pct(30)),
            ("sam: pairs", pct(50)),
            ("sam: unsorted", pct(25)),
            ("sam: M5 in @SQ", pct(7)),
        ],
    );
}

/// Ledger D17, the C bug [`fqz_explained`] allows, on a fixed input both programs decode:
/// 300 mapped reads (every third one reverse, qualities from a pool of 20 so a gzip method
/// tried after fqzcomp wins) and one unmapped read with neither SEQ nor QUAL (the record the
/// fqzcomp trial fails on), written as CRAM 3.1 with `use_fqz=1,level=1`. The port's CRAM
/// decodes to the input; the reference's to the qualities of the reverse reads reversed.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn qualities_c_fqz_trial_reverses_are_kept() {
    let c = Check::new();
    let tmp = tmpdir("p7d1fqz_");
    let dir = tmp.path().join("w");
    std::fs::create_dir_all(&dir).expect("dir");
    let mut r = Rng(20_272_506);
    let up: Vec<u8> = (0..2000).map(|_| b"ACGT"[r.below(4) as usize]).collect();
    let mut fa = b">c2\n".to_vec();
    for l in up.chunks(60) {
        fa.extend_from_slice(l);
        fa.push(b'\n');
    }
    std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
    make(&c.reference, &dir, &["faidx", "ref.fa"]);
    let pool: Vec<String> = (0..20)
        .map(|_| {
            (0..30)
                .map(|_| char::from(38 + r.below(36) as u8))
                .collect()
        })
        .collect();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c2\tLN:2000\n");
    let mut want = Vec::new();
    for i in 0..300usize {
        let pos = 10 + i * 5;
        let seq = String::from_utf8_lossy(&up[pos - 1..pos + 29]).into_owned();
        let flag = if i % 3 == 1 { 16 } else { 0 };
        let l = format!(
            "r{i}\t{flag}\tc2\t{pos}\t40\t30M\t*\t0\t0\t{seq}\t{}",
            pool[i % 20]
        );
        sam.push_str(&l);
        sam.push('\n');
        want.push(l);
        if i == 150 {
            let u = format!("u{i}\t4\tc2\t{pos}\t0\t*\t*\t0\t0\t*\t*");
            sam.push_str(&u);
            sam.push('\n');
            want.push(u);
        }
    }
    std::fs::write(dir.join("in.sam"), &sam).expect("in.sam");
    let args: Vec<String> = [
        "view",
        "--no-PG",
        "-T",
        "ref.fa",
        "-O",
        "cram,use_fqz=1,level=1",
        "-o",
        "x.cram",
        "in.sam",
    ]
    .iter()
    .map(|s| (*s).to_string())
    .collect();
    let mut outs = Vec::new();
    for exe in [&c.reference, &c.ours] {
        let o = run_env(exe, &dir, &args, 300).expect("a writer did not end");
        assert_eq!(o.0, 0, "{}", show(&o.2));
        ref_dirs_empty(&dir).expect("network safety");
        outs.push(std::fs::read(dir.join("x.cram")).expect("x.cram"));
    }
    let decoded = |d: &[u8]| -> Vec<String> {
        std::fs::write(dir.join("d.cram"), d).expect("d.cram");
        let a: Vec<String> = ["view", "--no-PG", "-T", "ref.fa", "d.cram"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        let o = run_env(&c.reference, &dir, &a, 300).expect("the reader did not end");
        assert_eq!(o.0, 0, "{}", show(&o.2));
        show(&crlf_to_lf(&o.1))
            .lines()
            .map(|l| l.split('\t').take(11).collect::<Vec<_>>().join("\t"))
            .collect()
    };
    assert_eq!(
        decoded(&outs[1]),
        want,
        "the port's CRAM gives back the input"
    );
    let from_c = decoded(&outs[0]);
    let changed: Vec<&String> = from_c.iter().filter(|l| !want.contains(l)).collect();
    assert_eq!(
        changed.len(),
        100,
        "the reference's CRAM changes the 100 reverse reads (if it no longer does, retire this \
         D17 note): {changed:?}"
    );
    assert!(fqz_explained(&outs[0], &outs[1], false).is_ok());
}

/// Every compression level, on one fixed input made so that the level-dependent choices of
/// `cram_compress_slice` (cram_encode.c:769-842) show in the bytes: 2000 unsorted reads
/// (positions cycling 100, 2000, 40000: AP goes to the CORE block as BETA,
/// cram_encode.c:2176-2179, and that block compresses), every fourth read reverse (a BF
/// series rANS Nx16 packs and run-length codes), and qualities that follow one profile of
/// 12 values along the read with 10 % noise (fqzcomp's second strategy, `FQZ_b`, wins).
/// Written as 2.1, 3.0 and 3.1 with `level=0` to `9`, and as 3.1 with `small,level=1` to
/// `9`; every output byte for byte. The reference's own files show the three choices are
/// reached: the CORE block gzip at level 6 and raw at 5 (cram_encode.c:775-776), a rANS
/// Nx16 block with PACK or RLE at level 2 and none at 1 (cram_encode.c:787-790), a fqzcomp
/// QS block at `small,level=5` and none at 4 (cram_encode.c:833-836).
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn every_level_matches_the_reference() {
    let c = Check::new();
    let tmp = tmpdir("p7d1lvl_");
    let dir = tmp.path().join("w");
    std::fs::create_dir_all(&dir).expect("dir");
    let mut r = Rng(20_272_508);
    let up: Vec<u8> = (0..70_000).map(|_| b"ACGT"[r.below(4) as usize]).collect();
    let mut fa = b">c3\n".to_vec();
    for l in up.chunks(60) {
        fa.extend_from_slice(l);
        fa.push(b'\n');
    }
    std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
    make(&c.reference, &dir, &["faidx", "ref.fa"]);
    let qv: Vec<u8> = (0..12u8).map(|i| 5 + 3 * i).collect();
    let profile: Vec<u8> = (0..100).map(|_| qv[r.below(12) as usize]).collect();
    let mut sam =
        String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c3\tLN:70000\n@RG\tID:g0\tSM:s\n");
    for i in 0..2000usize {
        let pos = [100, 2000, 40_000][i % 3];
        let mut seq = up[pos - 1..pos + 99].to_vec();
        let nm = u8::from(i % 7 == 0);
        if nm == 1 {
            seq[12] = match seq[12] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let flag = if i % 4 == 1 { 16 } else { 0 };
        let mut q: Vec<u8> = profile
            .iter()
            .map(|&p| {
                33 + if r.chance(10) {
                    qv[r.below(12) as usize]
                } else {
                    p
                }
            })
            .collect();
        if flag == 16 {
            q.reverse();
        }
        sam.push_str(&format!(
            "r{i}\t{flag}\tc3\t{pos}\t{}\t100M\t*\t0\t0\t{}\t{}\tRG:Z:g0\tNM:i:{nm}\tXN:i:{}\n",
            40 + i % 3,
            show(&seq),
            show(&q),
            i % 5
        ));
    }
    std::fs::write(dir.join("in.sam"), &sam).expect("in.sam");
    let mut opts: Vec<String> = Vec::new();
    for v in ["2.1", "3.0", "3.1"] {
        for l in 0..10 {
            opts.push(format!("cram,version={v},level={l}"));
        }
    }
    for l in 1..10 {
        opts.push(format!("cram,version=3.1,small,level={l}"));
    }
    let mut differ = Vec::new();
    let mut from_c = std::collections::HashMap::new();
    for o in &opts {
        let args: Vec<String> = [
            "view", "--no-PG", "-T", "ref.fa", "-O", o, "-o", "x.cram", "in.sam",
        ]
        .iter()
        .map(|s| (*s).to_string())
        .collect();
        let mut outs = Vec::new();
        for exe in [&c.reference, &c.ours] {
            let _ = std::fs::remove_file(dir.join("x.cram"));
            let run = run_env(exe, &dir, &args, 300).expect("a writer did not end");
            assert_eq!(run.0, 0, "{o}: {}", show(&run.2));
            ref_dirs_empty(&dir).expect("network safety");
            outs.push(std::fs::read(dir.join("x.cram")).expect("x.cram"));
        }
        if outs[0] != outs[1] {
            differ.push(o.clone());
        }
        from_c.insert(o.clone(), outs.swap_remove(0));
    }
    assert!(
        differ.is_empty(),
        "the port's CRAM is not the reference's with: {differ:?}"
    );
    let blocks = |o: &str| raw_blocks(&from_c[o]).expect("the reference's CRAM parses");
    let core = |o: &str| {
        blocks(o)
            .iter()
            .filter(|b| b.content_type == 5)
            .map(|b| b.method)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        core("cram,version=3.0,level=5"),
        [0],
        "level 5: a raw CORE block"
    );
    assert_eq!(
        core("cram,version=3.0,level=6"),
        [1],
        "level 6: a gzip CORE block"
    );
    let packed_or_rle = |o: &str| {
        blocks(o)
            .iter()
            .any(|b| b.method == 5 && b.first & 0xc0 != 0)
    };
    assert!(
        !packed_or_rle("cram,version=3.1,level=1"),
        "level 1: no rANS Nx16 PACK or RLE"
    );
    assert!(
        packed_or_rle("cram,version=3.1,level=2"),
        "level 2: a rANS Nx16 PACK or RLE"
    );
    let qs_fqz = |o: &str| {
        blocks(o)
            .iter()
            .any(|b| b.content_type == 4 && b.content_id == 12 && b.method == 7)
    };
    assert!(
        !qs_fqz("cram,version=3.1,small,level=4"),
        "small,level=4: QS not fqzcomp"
    );
    assert!(
        qs_fqz("cram,version=3.1,small,level=5"),
        "small,level=5: QS fqzcomp (FQZ_b)"
    );
}

// ---------------------------------------------------------------- 7d-2: fixed writer cases

/// The FASTA and SAM of the fixed cases: contigs c1 (5000 bases), c2 (3000) and c3 (120);
/// read pairs in coordinate order, 60 bases each, with substitutions, soft clips, an
/// insertion, a deletion or a skip, MD and NM right on most reads, two read groups, a few
/// pairs with one mate unmapped, then unmapped reads. No read reaches past a contig end.
fn fixed_input(r: &mut Rng) -> (Vec<u8>, Vec<u8>) {
    let lens = [("c1", 5000usize), ("c2", 3000), ("c3", 120)];
    let mut fa = Vec::new();
    let mut ups = Vec::new();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (n, l) in lens {
        let up: Vec<u8> = (0..l).map(|_| b"ACGT"[r.below(4) as usize]).collect();
        fa.extend_from_slice(format!(">{n}\n").as_bytes());
        for ch in up.chunks(60) {
            fa.extend_from_slice(ch);
            fa.push(b'\n');
        }
        sam.push_str(&format!("@SQ\tSN:{n}\tLN:{l}\n"));
        ups.push(up);
    }
    sam.push_str("@RG\tID:g1\tSM:s1\n@RG\tID:g2\tSM:s2\n");
    let cigars: [&[(u8, usize)]; 5] = [
        &[(b'M', 60)],
        &[(b'S', 5), (b'M', 55)],
        &[(b'M', 30), (b'I', 2), (b'M', 28)],
        &[(b'M', 25), (b'D', 3), (b'M', 35)],
        &[(b'M', 20), (b'N', 40), (b'M', 40)],
    ];
    let mut lines: Vec<(usize, usize, String)> = Vec::new();
    let mut k = 0usize;
    for (ci, (name, len)) in lens.iter().enumerate() {
        let up = &ups[ci];
        let mut p = 1usize;
        while p + 250 < *len {
            k += 1;
            let c1 = cigars[r.below(5) as usize];
            let c2 = cigars[r.below(5) as usize];
            let p2 = p + 40 + r.below(60) as usize;
            let (e1, e2) = (p + ref_span(c1) - 1, p2 + ref_span(c2) - 1);
            let tlen = e1.max(e2) as i64 - p as i64 + 1;
            let half_unmapped = r.chance(5);
            let rg = if r.chance(50) { "g1" } else { "g2" };
            for (mate, (pos, cig)) in [(p, c1), (p2, c2)].into_iter().enumerate() {
                let unmapped = half_unmapped && mate == 1;
                let seq = read_seq(r, cig, up, pos - 1);
                let qual: String = (0..seq.len())
                    .map(|_| char::from(b'!' + r.below(41) as u8))
                    .collect();
                let (flag, cg, mpos, t) = match (mate, unmapped, half_unmapped) {
                    (0, _, false) => (99, cigar_text(cig), p2, tlen),
                    (0, _, true) => (73, cigar_text(cig), p, 0),
                    (_, false, _) => (147, cigar_text(cig), p, -tlen),
                    _ => (133, "*".to_string(), p, 0),
                };
                let rpos = if unmapped { p } else { pos };
                let mut l = format!(
                    "p{k}\t{flag}\t{name}\t{rpos}\t{}\t{cg}\t=\t{mpos}\t{t}\t{}\t{qual}\tRG:Z:{rg}",
                    if unmapped { 0 } else { 30 + mate * 10 },
                    show(&seq)
                );
                if !unmapped && !r.chance(20) {
                    let (md, nm) = md_nm(&seq, cig, up, pos - 1);
                    l.push_str(&format!("\tMD:Z:{md}\tNM:i:{nm}"));
                }
                lines.push((ci, rpos, l));
            }
            p += 1 + r.below(40) as usize;
        }
    }
    lines.sort_by_key(|(c, p, _)| (*c, *p));
    for (_, _, l) in lines {
        sam.push_str(&l);
        sam.push('\n');
    }
    for i in 0..20 {
        let seq: String = (0..50)
            .map(|_| char::from(b"ACGT"[r.below(4) as usize]))
            .collect();
        sam.push_str(&format!(
            "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t*\tRG:Z:g1\n"
        ));
    }
    (fa, sam.into_bytes())
}

/// The fixed cases' folder: `ref.fa` (and its `.fai`), `in.sam`.
fn fixed_dir(c: &Check, prefix: &str) -> (tempfile::TempDir, std::path::PathBuf, Vec<u8>) {
    let tmp = tmpdir(prefix);
    let dir = tmp.path().join("w");
    std::fs::create_dir_all(&dir).expect("dir");
    let mut r = Rng(20_272_606);
    let (fa, sam) = fixed_input(&mut r);
    std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
    make(&c.reference, &dir, &["faidx", "ref.fa"]);
    std::fs::write(dir.join("in.sam"), &sam).expect("in.sam");
    (tmp, dir, sam)
}

/// 300 reads of 500 to 3000 bases on c1 of `dir/ref.fa`, a third reverse, every other one
/// with four binned quality values, the rest with 41.
fn long_reads(dir: &Path) -> Vec<u8> {
    let fa = std::fs::read(dir.join("ref.fa")).expect("ref.fa");
    let c1: Vec<u8> = fa
        .split(|&b| b == b'\n')
        .skip(1)
        .take_while(|l| !l.starts_with(b">"))
        .flatten()
        .copied()
        .collect();
    let mut r = Rng(20_272_607);
    let mut recs = Vec::new();
    for i in 0..300usize {
        let len = 500 + r.below(2500) as usize;
        let pos = 1 + r.below((c1.len() - len) as u64) as usize;
        let seq = read_seq(&mut r, &[(b'M', len)], &c1, pos - 1);
        let qual: String = (0..len)
            .map(|_| {
                char::from(if i % 2 == 0 {
                    b"#,:F"[r.below(4) as usize]
                } else {
                    b'!' + r.below(41) as u8
                })
            })
            .collect();
        let flag = if i % 3 == 0 { 16 } else { 0 };
        recs.push((
            pos,
            format!(
                "l{i}\t{flag}\tc1\t{pos}\t60\t{len}M\t*\t0\t0\t{}\t{qual}\n",
                show(&seq)
            ),
        ));
    }
    recs.sort_by_key(|x| x.0);
    let mut sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:{}\n", c1.len());
    for (_, l) in recs {
        sam.push_str(&l);
    }
    sam.into_bytes()
}

/// Stderr with the program name of a `COMMAND: ARGV0 ...` line (ampliconclip's) as
/// `samtools` (D2).
fn argv0_free(v: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(v.len());
    for l in v.split_inclusive(|&b| b == b'\n') {
        match l.strip_prefix(b"COMMAND: ") {
            Some(rest) => {
                o.extend_from_slice(b"COMMAND: samtools");
                let sp = rest.iter().position(|&b| b == b' ').unwrap_or(rest.len());
                o.extend_from_slice(&rest[sp..]);
            }
            None => o.extend_from_slice(l),
        }
    }
    o
}

/// One fixed run by each program in `dir`: (exit, stdout, stderr, the named files).
fn fixed_runs(
    c: &Check,
    dir: &Path,
    args: &[String],
    files: &[&str],
) -> Vec<(Out, Vec<Option<Vec<u8>>>)> {
    let mut v = Vec::new();
    for exe in [&c.reference, &c.ours] {
        for f in files {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let o = run_env(exe, dir, args, 600).unwrap_or_else(|| panic!("{args:?}: did not end"));
        ref_dirs_empty(dir).unwrap_or_else(|e| panic!("{args:?}: network safety: {e}"));
        let got = files
            .iter()
            .map(|f| std::fs::read(dir.join(f)).ok())
            .collect();
        v.push((o, got));
    }
    v
}

/// Fixed writer cases, each written by both programs from one input
/// ([`fixed_input`]) with `-T ref.fa --no-PG`: every profile on 3.0 and 3.1 (archive at
/// its level 7 and with a level after it), every `use_*` switch on and off, fqzcomp, tok3
/// and arith, slice and container sizes at their edges, `multi_seq_per_slice` -1, 0 and 1,
/// `store_md`, `store_nm`, `ignore_md5`, `pos_delta`, `embed_ref` 0, 1 and 2 with one and
/// several slices a container, `no_ref`, `lossy_names`. Byte for byte where C is right;
/// `embed_ref=2` with several slices a container is the port's on purpose (D17, C hashes
/// and embeds the last slice's reference for all). EVERY output of the port is decoded by
/// BOTH programs and must give back the input records (read names aside with lossy names).
/// Then the D4 refusal of embed_ref=1 with no_ref (C copies from NULL), and
/// [`fai_clamp_is_the_length`] (D6). Then two cases written for mutants that survived:
/// `embed_ref=2` without a reference, reads ending on the last base of the contig (C clamps
/// the built reference to the header's LN, cram_encode.c:1986-1989), byte for byte; and
/// `lossy_names=1` with a pair whose second read names another contig as RNEXT (C attaches
/// it, and its decoder then gives RNEXT back as the first read's contig, D17): BOTH programs
/// decode the port's CRAM to the input records, names aside, C's own CRAM to other ones.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn every_write_option_matches_the_reference() {
    let c = Check::new();
    let (_tmp, dir, sam) = fixed_dir(&c, "p7d2opt_");
    let mut opts: Vec<(String, bool)> = Vec::new();
    for v in ["3.0", "3.1"] {
        for p in [
            "fast",
            "normal",
            "small",
            "archive",
            "archive,level=7",
            "archive,level=3",
            "level=7,archive",
        ] {
            opts.push((format!("version={v},{p}"), false));
        }
    }
    for v in ["2.1", "3.0", "3.1"] {
        for sw in ["use_bzip2", "use_rans", "use_tok", "use_fqz", "use_arith"] {
            for on in [0, 1] {
                opts.push((format!("version={v},{sw}={on}"), false));
            }
        }
    }
    for o in [
        "version=3.1,use_fqz=1,use_tok=1,use_arith=1",
        "version=3.1,small,use_arith=1",
        "version=2.0",
        "version=2.1,use_bzip2=1",
        "seqs_per_slice=1",
        "seqs_per_slice=2",
        "seqs_per_slice=100000",
        "bases_per_slice=1",
        "bases_per_slice=59",
        "bases_per_slice=100000000",
        "slices_per_container=5,seqs_per_slice=50",
        "slices_per_container=8,seqs_per_slice=20",
        "multi_seq_per_slice=-1,seqs_per_slice=100",
        "multi_seq_per_slice=0,seqs_per_slice=100",
        "multi_seq_per_slice=1,seqs_per_slice=100",
        "multi_seq_per_slice=1,seqs_per_slice=300,slices_per_container=3",
        "store_md=1",
        "store_nm=1",
        "store_md=1,store_nm=1",
        "ignore_md5=1",
        "pos_delta=1",
        "no_ref=1",
        "embed_ref=0",
        "embed_ref=1",
        "embed_ref=1,version=2.1",
        "embed_ref=1,slices_per_container=4,seqs_per_slice=50",
        "embed_ref=2",
        "embed_ref=2,version=3.0",
        "lossy_names=1",
        "lossy_names=1,version=2.1",
    ] {
        opts.push((o.to_string(), false));
    }
    // several slices in a container with a reference built from the reads: D17
    for o in [
        "embed_ref=2,slices_per_container=4,seqs_per_slice=50",
        "embed_ref=2,slices_per_container=3,seqs_per_slice=7,version=3.0",
    ] {
        opts.push((o.to_string(), true));
    }
    // long reads, binned and full-range qualities: the fqzcomp parameter choices
    std::fs::write(dir.join("long.sam"), long_reads(&dir)).expect("long.sam");
    let mut cases: Vec<(&str, String, bool)> = opts
        .into_iter()
        .map(|(o, own)| ("in.sam", o, own))
        .collect();
    for o in [
        "version=3.1,small",
        "version=3.1,small,level=5",
        "version=3.1,archive",
        "version=3.1,use_fqz=1",
        "version=3.1,use_fqz=1,use_arith=1,use_tok=1",
        "version=3.0,archive",
    ] {
        cases.push(("long.sam", o.to_string(), false));
    }
    let mut differ = Vec::new();
    let mut d17 = 0;
    let mut c_crashes = 0;
    for (input, o, own) in &cases {
        let args = strs(&[
            "view",
            "--no-PG",
            "-T",
            "ref.fa",
            "-O",
            &format!("cram,{o}"),
            "-o",
            "x.cram",
            input,
        ]);
        let runs = fixed_runs(&c, &dir, &args, &["x.cram"]);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        // C's embed_ref=2 over-read (D17) crashes it now and then: the port's file is then
        // shown by the decoding below alone
        let c_crashed = *own && co.0 != 0 && oo.0 == 0 && co.2.is_empty();
        if c_crashed {
            c_crashes += 1;
        } else {
            assert_eq!(
                co.0,
                oo.0,
                "{o}: exit\n--- ref\n{}--- ours\n{}",
                show(&co.2),
                show(&oo.2)
            );
            let a: Vec<&str> = args.iter().map(String::as_str).collect();
            if let Err(e) = compare_stderr(&fix_ref_err(&co.2), &oo.2, &a, no_table) {
                panic!("{o}: {e}");
            }
            assert_eq!(co.0, 0, "{o}: the reference fails: {}", show(&co.2));
        }
        let od = of[0].clone().expect("our x.cram");
        let cd = if c_crashed {
            Vec::new()
        } else {
            cf[0].clone().expect("C's x.cram")
        };
        if cd == od {
            assert!(
                !own,
                "{o}: expected several slices with their own reference"
            );
        } else if *own {
            d17 += 1;
        } else {
            differ.push(format!("{o}: {}", byte_diff(&cd, &od)));
            continue;
        }
        let lossy = o.contains("lossy_names=1");
        let (e, want) = decoded(&c.reference, &dir, input, "ref.fa", lossy);
        assert_eq!(e, 0, "{input} does not read");
        std::fs::write(dir.join("o.cram"), &od).expect("o.cram");
        for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
            let (e, got) = decoded(exe, &dir, "o.cram", "ref.fa", lossy);
            assert_eq!(e, 0, "{o}: {who} does not decode the port's CRAM");
            assert!(
                got == want,
                "{o}: {who} decodes the port's CRAM to other records: {}",
                line_diff(&want.join(&b'\n'), &got.join(&b'\n'))
            );
        }
    }
    assert!(
        differ.is_empty(),
        "the port's CRAM is not the reference's: {differ:#?}"
    );
    assert_eq!(
        d17, 2,
        "embed_ref=2 with several slices: the port's own bytes"
    );
    eprintln!("embed_ref=2 with several slices: the reference crashed {c_crashes} of 2 times");
    // D4: embed_ref=1 with no_ref
    let args = strs(&[
        "view",
        "--no-PG",
        "-T",
        "ref.fa",
        "-O",
        "cram,no_ref=1,embed_ref=1",
        "-o",
        "x.cram",
        "in.sam",
    ]);
    let runs = fixed_runs(&c, &dir, &args, &["x.cram"]);
    let oo = &runs[1].0;
    assert!(
        oo.0 != 0 && show(&oo.2).contains("C copies from a NULL pointer; refused, ledger D4"),
        "embed_ref=1,no_ref=1: {} {}",
        oo.0,
        show(&oo.2)
    );
    fai_clamp_is_the_length(&c, &dir, &sam);
    ln_clamp_matches_the_reference(&c, &dir);
    lossy_odd_rnext_is_kept(&c, &dir);
}

/// `embed_ref=2` with no reference given and no M5: the header's LN is the length. A read of
/// c3 ends on its last base (120), so C clamps the built reference's end (121, one past the
/// consensus, cram_encode.c:1741) to it (1986-1989). In `ln2.sam` a fourth read hangs three
/// bases over the end: the built reference then goes to 123, and the clamp itself is what
/// the slice's span and MD5 show. Both programs' CRAMs byte for byte; both decode the port's
/// to the input records.
fn ln_clamp_matches_the_reference(c: &Check, dir: &Path) {
    let bases: Vec<u8> = (0..120usize)
        .map(|i| b"ACGT"[(i * 7 + i / 3) % 4])
        .collect();
    let mut fa = b">c3\n".to_vec();
    for ch in bases.chunks(60) {
        fa.extend_from_slice(ch);
        fa.push(b'\n');
    }
    std::fs::write(dir.join("edge.fa"), &fa).expect("edge.fa");
    make(&c.reference, dir, &["faidx", "edge.fa"]);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c3\tLN:120\n");
    for (k, p) in [1usize, 31, 61].into_iter().enumerate() {
        sam.push_str(&format!(
            "e{k}\t0\tc3\t{p}\t30\t60M\t*\t0\t0\t{}\t*\n",
            show(&bases[p - 1..p + 59])
        ));
    }
    std::fs::write(dir.join("ln.sam"), &sam).expect("ln.sam");
    sam.push_str(&format!(
        "e3\t0\tc3\t61\t30\t63M\t*\t0\t0\t{}ACG\t*\n",
        show(&bases[60..120])
    ));
    std::fs::write(dir.join("ln2.sam"), &sam).expect("ln2.sam");
    for input in ["ln.sam", "ln2.sam"] {
        let args = strs(&[
            "view",
            "--no-PG",
            "-O",
            "cram,embed_ref=2",
            "-o",
            "x.cram",
            input,
        ]);
        let runs = fixed_runs(c, dir, &args, &["x.cram"]);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        assert_eq!(
            (co.0, oo.0),
            (0, 0),
            "embed_ref=2 to the LN, {input}: {} {}",
            show(&co.2),
            show(&oo.2)
        );
        let (cd, od) = (
            cf[0].clone().expect("C's x.cram"),
            of[0].clone().expect("our x.cram"),
        );
        assert!(
            cd == od,
            "embed_ref=2 to the LN, {input}: {}",
            byte_diff(&cd, &od)
        );
        let (e, want) = decoded(&c.reference, dir, input, "edge.fa", false);
        assert_eq!(e, 0, "{input} does not read");
        std::fs::write(dir.join("o.cram"), &od).expect("o.cram");
        for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
            let (e, got) = decoded(exe, dir, "o.cram", "edge.fa", false);
            assert!(
                e == 0 && got == want,
                "embed_ref=2 to the LN, {input}: {who} decodes the port's CRAM to other records \
                 (exit {e})"
            );
        }
    }
}

/// `embed_ref=2` with `-T` and reads that end on the last base of c3, or past it: C clamps
/// the built reference by the `LN_length` a `.fai` entry never had (cram_io.c:2339,
/// cram_encode.c:1986), the port by the `.fai` length (ledger D6). Both write; the bytes are
/// equal, or else both programs decode the port's CRAM to the input records.
fn fai_clamp_is_the_length(c: &Check, dir: &Path, sam: &[u8]) {
    let seq = "A".repeat(60);
    for (name, pos) in [("edge.sam", 61), ("past.sam", 100)] {
        let mut s = sam.to_vec();
        s.extend_from_slice(format!("x1\t0\tc3\t{pos}\t30\t60M\t*\t0\t0\t{seq}\t*\n").as_bytes());
        std::fs::write(dir.join(name), &s).expect("sam");
        let args = strs(&[
            "view",
            "--no-PG",
            "-T",
            "ref.fa",
            "-O",
            "cram,embed_ref=2",
            "-o",
            "x.cram",
            name,
        ]);
        let runs = fixed_runs(c, dir, &args, &["x.cram"]);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        assert_eq!(
            (co.0, oo.0),
            (0, 0),
            "embed_ref=2, {name}: {} {}",
            show(&co.2),
            show(&oo.2)
        );
        let (cd, od) = (
            cf[0].as_ref().expect("C's x.cram"),
            of[0].as_ref().expect("our x.cram"),
        );
        let (e, want) = decoded(&c.reference, dir, name, "ref.fa", false);
        assert_eq!(e, 0, "{name} does not read");
        std::fs::write(dir.join("o.cram"), od).expect("o.cram");
        for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
            let (e, got) = decoded(exe, dir, "o.cram", "ref.fa", false);
            assert!(
                e == 0 && got == want,
                "embed_ref=2, {name}: {who} decodes the port's CRAM to other records (exit {e}): {}",
                line_diff(&want.join(&b'\n'), &got.join(&b'\n'))
            );
        }
        let same = if cd == od { "equal" } else { "differ (D6)" };
        eprintln!("embed_ref=2, {name}: bytes {same}, both decode the port's to the input");
    }
}

/// `lossy_names=1`, a pair of c1 whose second read gives c2 as RNEXT (its PNEXT the first
/// read's POS, every other field consistent): C attaches it (no RNEXT check,
/// cram_encode.c:3787-3841) and its decoder gives RNEXT back as `=` (cram_decode.c
/// 2215-2232); the port keeps the pair detached (D17). Both programs decode the port's CRAM
/// to the input records, names aside; C decodes its own to other ones.
fn lossy_odd_rnext_is_kept(c: &Check, dir: &Path) {
    let seq = "ACGTTGCA".repeat(6);
    let sam = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:5000\n@SQ\tSN:c2\tLN:3000\n\
         @SQ\tSN:c3\tLN:120\n\
         q1\t97\tc1\t100\t30\t48M\t=\t300\t248\t{seq}\t*\n\
         q1\t145\tc1\t300\t30\t48M\tc2\t100\t-248\t{seq}\t*\n"
    );
    std::fs::write(dir.join("odd.sam"), &sam).expect("odd.sam");
    let args = strs(&[
        "view",
        "--no-PG",
        "-T",
        "ref.fa",
        "-O",
        "cram,lossy_names=1",
        "-o",
        "x.cram",
        "odd.sam",
    ]);
    let runs = fixed_runs(c, dir, &args, &["x.cram"]);
    let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
    assert_eq!(
        (co.0, oo.0),
        (0, 0),
        "lossy names, odd RNEXT: {} {}",
        show(&co.2),
        show(&oo.2)
    );
    let (e, want) = decoded(&c.reference, dir, "odd.sam", "ref.fa", true);
    assert_eq!(e, 0, "odd.sam does not read");
    std::fs::write(dir.join("o.cram"), of[0].as_ref().expect("our x.cram")).expect("o.cram");
    for (who, exe) in [("the reference", &c.reference), ("the port", &c.ours)] {
        let (e, got) = decoded(exe, dir, "o.cram", "ref.fa", true);
        assert!(
            e == 0 && got == want,
            "lossy names, odd RNEXT: {who} decodes the port's CRAM to other records: {}",
            line_diff(&want.join(&b'\n'), &got.join(&b'\n'))
        );
    }
    std::fs::write(dir.join("c.cram"), cf[0].as_ref().expect("C's x.cram")).expect("c.cram");
    let (e, theirs) = decoded(&c.reference, dir, "c.cram", "ref.fa", true);
    assert!(
        e == 0 && theirs != want,
        "lossy names, odd RNEXT: C's own CRAM no longer changes the pair (exit {e})"
    );
}

/// `n` bases that repeat nowhere soon, other ones for another `salt`.
fn bases(n: usize, salt: u64) -> Vec<u8> {
    let mut r = Rng(salt);
    (0..n).map(|_| b"ACGT"[r.below(4) as usize]).collect()
}

/// The jobs of a fixed test, eight at once, each worker in a folder of its own that holds
/// what `setup` puts there; the failures.
fn side_by_side<T: Sync>(
    prefix: &str,
    jobs: &[T],
    setup: impl Fn(&Path) + Sync,
    run: impl Fn(&Path, &T) -> Result<(), String> + Sync,
) -> Vec<String> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let bad = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..8 {
            s.spawn(|| {
                let tmp = tmpdir(prefix);
                setup(tmp.path());
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(j) = jobs.get(i) else {
                        break;
                    };
                    if let Err(e) = run(tmp.path(), j) {
                        bad.lock().expect("failures").push(e);
                    }
                }
            });
        }
    });
    bad.into_inner().expect("failures")
}

/// Fails with what [`side_by_side`] collected over `n` jobs.
fn none_failed(bad: &[String], n: usize) {
    assert!(bad.is_empty(), "{} of {n}:\n{}", bad.len(), bad.join("\n"));
}

/// [`comes_back`] for one CRAM of the reads `inp`, read with `ref.fa`.
fn one_comes_back(c: &Check, dir: &Path, od: &[u8], inp: &[Vec<u8>]) -> Result<(), String> {
    let outs = [("x.cram".to_string(), od.to_vec())];
    comes_back(c, dir, &outs, "ref.fa", inp, false)
}

/// How C's own CRAM of a fixed case behaves.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Theirs {
    /// gives the input back: the port's is the same file
    Good,
    /// does not: the port leaves the reference in exactly one container
    Bad,
    /// a reference built from the reads next to a `.fai` (ledger D6), good or bad by chance
    Chance,
}

/// One write of `input` by both programs: `x.cram` decoded by both to the input records,
/// and C's file as `expect` says. The port's warnings are returned.
fn written_and_back(
    c: &Check,
    dir: &Path,
    args: &[String],
    input: &str,
    fa: &str,
    expect: Theirs,
) -> Result<(), String> {
    let runs = fixed_runs(c, dir, args, &["x.cram"]);
    let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
    let what = args.join(" ");
    let (Some(cd), Some(od)) = (&cf[0], &of[0]) else {
        return Err(format!("{what}: no x.cram"));
    };
    let (oerr, warned) = off_ref_warnings(&oo.2);
    if (co.0, oo.0) != (0, 0) || oerr != fix_ref_err(&co.2) {
        return Err(format!(
            "{what}: exit {} vs {}\n--- ref stderr\n{}--- ours\n{}",
            co.0,
            oo.0,
            show(&co.2),
            show(&oo.2)
        ));
    }
    let lossy = what.contains("lossy_names=1");
    let (e, inp) = decoded(&c.reference, dir, input, fa, lossy);
    if e != 0 {
        return Err(format!("{input} does not read"));
    }
    comes_back(c, dir, &[("x.cram".into(), od.clone())], fa, &inp, lossy)
        .map_err(|e| format!("{what}: {e}"))?;
    std::fs::write(dir.join("c.cram"), cd).map_err(|e| e.to_string())?;
    let theirs = decoded(&c.reference, dir, "c.cram", fa, lossy);
    let stars = Stars::of(cd, &inp, lossy);
    let good = theirs.0 == 0 && stars.plain(theirs.1) == stars.plain(inp.clone());
    match expect {
        Theirs::Chance => {}
        Theirs::Good => {
            if !good || cd != od || warned != 0 {
                return Err(format!(
                    "{what}: C's CRAM is good {good}, the port's the same {}, {warned} warnings",
                    cd == od
                ));
            }
        }
        Theirs::Bad => {
            if good {
                return Err(format!("{what}: C's CRAM gives the input back"));
            }
            let d = by_container(c, dir, (cd, od), fa, &inp, lossy, false)
                .map_err(|e| format!("{what}: {e}"))?;
            if (d.off_ref, warned) != (1, 1) {
                return Err(format!("{what}: {d:?}, {warned} warnings"));
            }
            // a missing QUAL is `*` again in a CRAM 2 as well, which C's own container
            // without a reference does not give back (`decoded` lets that pass)
            std::fs::write(dir.join("q.cram"), od).map_err(|e| e.to_string())?;
            let mut a = strs(&["view", "--no-PG", "q.cram"]);
            if !fa.is_empty() {
                a.splice(1..1, strs(&["-T", fa]));
            }
            let (_, raw, _) = run_env(&c.reference, dir, &a, 300).unwrap_or_default();
            if raw.is_empty() || show(&raw).contains("\t? ") {
                return Err(format!("{what}: a missing QUAL comes back as `?`"));
            }
        }
    }
    Ok(())
}

/// `in.sam` written by the port as CRAM `v` with its index: the index is the one the
/// reference makes of the file, and both programs find `read` in `region` through it.
fn index_and_region(
    c: &Check,
    dir: &Path,
    v: &str,
    region: &str,
    read: &str,
) -> Result<(), String> {
    let fmt = format!("cram,version={v}");
    let run = |exe: &Path, a: &[&str]| -> Result<Vec<u8>, String> {
        match run_env(exe, dir, &strs(a), 300) {
            Some(o) if o.0 == 0 => Ok(crlf_to_lf(&o.1)),
            o => Err(format!("{read} {v}: {a:?} fails: {o:?}")),
        }
    };
    let to_file = ["view", "--no-PG", "-T", "ref.fa", "-o", "wi.cram", "in.sam"];
    let mut write = to_file.to_vec();
    write.extend(["-O", &fmt, "--write-index"]);
    run(&c.ours, &write)?;
    run(&c.reference, &["index", "wi.cram", "chk.crai"])?;
    let text = |name: &str| {
        let mut t = String::new();
        let d = std::fs::read(dir.join(name)).unwrap_or_default();
        let mut gz = flate2::read::MultiGzDecoder::new(&d[..]);
        let _ = std::io::Read::read_to_string(&mut gz, &mut t);
        t
    };
    if text("wi.cram.crai").is_empty() || text("wi.cram.crai") != text("chk.crai") {
        return Err(format!(
            "{read} {v}: index\n{}not\n{}",
            text("wi.cram.crai"),
            text("chk.crai")
        ));
    }
    let get = ["view", "--no-PG", "-T", "ref.fa", "wi.cram", region];
    let (r, o) = (run(&c.reference, &get)?, run(&c.ours, &get)?);
    if r != o || !show(&r).contains(&format!("{read}\t")) {
        return Err(format!("{read} {v}: {region}: {}", line_diff(&r, &o)));
    }
    Ok(())
}

/// Ledger D17, containers written against a reference that C's decoder does not give back:
/// reads at and past the end of a contig, one kind at a time among ordinary reads, in every
/// CRAM version and with every kind of reference. EVERY CRAM of the port is decoded by both
/// programs to the input records. Where C's own is good (bases that hang over the end, a
/// read that ends on the last base) the port's is the same file, and no warning is given;
/// where it is not (a deletion that ends past the reference, a slice that starts there)
/// exactly one container differs, it has no reference, the warning is given once, and as
/// CRAM 3 it is the container C writes with `no_ref=1,multi_seq_per_slice=1`. The second
/// option is needed: [`a_container_without_a_reference_leaves_the_reader_alive`].
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
#[allow(clippy::type_complexity)]
fn containers_c_cannot_read_back_are_written_without_a_reference() {
    use Theirs::{Bad, Chance, Good};
    let c = Check::new();
    let contigs = [("c1", bases(150, 1)), ("c2", bases(120, 2))];
    let mut fa = String::new();
    for (n, b) in &contigs {
        let _ = writeln!(fa, ">{n}\n{}", show(b));
    }
    let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:150\n@SQ\tSN:c2\tLN:120\n";
    // (name, contig, POS, flag, CIGAR, tags, C with a given reference, C with one built from
    // the reads and the header's LN)
    let shapes: Vec<(&str, usize, usize, u32, &str, &str, Theirs, Theirs)> = vec![
        ("last_base", 0, 111, 0, "40M", "", Good, Good),
        ("hangs_over", 0, 130, 0, "40M", "", Good, Good),
        ("hangs_by_one", 0, 121, 16, "31M", "", Good, Good),
        ("no_qual", 0, 130, 0, "40M", "QUAL*", Good, Good),
        ("no_seq", 0, 130, 0, "40M", "SEQ*", Good, Good),
        ("insertion", 0, 131, 0, "20M4I10M", "", Good, Good),
        ("skip", 0, 131, 0, "10M50N10M", "", Good, Good),
        ("starts_past", 1, 141, 0, "20M", "", Good, Good),
        ("clipped", 0, 141, 0, "10M30S", "", Good, Good),
        ("deletion_to_the_end", 0, 131, 0, "15M5D", "", Good, Good),
        ("deletion_over", 0, 131, 0, "18M8D10M", "", Bad, Good),
        (
            "deletion_over_no_qual",
            0,
            131,
            0,
            "18M8D10M",
            "QUAL*",
            Bad,
            Good,
        ),
        ("deletion_after", 0, 131, 0, "21M5D10M", "", Bad, Good),
        ("deletion_last", 0, 131, 0, "18M8D", "NM:i:8", Bad, Bad),
        (
            "deletion_both_tags",
            0,
            131,
            0,
            "18M8D10M",
            "NM:i:9\tMD:Z:18",
            Good,
            Good,
        ),
        ("deletion_no_seq", 0, 131, 0, "18M8D10M", "SEQ*", Good, Good),
        // no other read follows on c2 in the FASTA file
        ("last_contig", 1, 101, 0, "18M8D10M", "", Bad, Good),
        // a reference built from the reads ends before this deletion (Chance: with LN too,
        // the built reference is C's)
        (
            "deletion_inside",
            1,
            90,
            0,
            "20M5D",
            "NM:i:5\tMD:Z:20",
            Good,
            Good,
        ),
        ("unmapped_past", 1, 160, 4, "*", "", Good, Good),
    ];
    let modes: Vec<(&str, bool, &str)> = vec![
        ("given", true, ""),
        ("embedded", true, ",embed_ref=1"),
        ("built", false, ",embed_ref=2"),
        ("built, .fai", true, ",embed_ref=2"),
        ("several contigs a slice", true, ",multi_seq_per_slice=1"),
        ("lossy names", true, ",lossy_names=1"),
        (
            "two slices",
            true,
            ",seqs_per_slice=9,slices_per_container=2",
        ),
        ("a slice a read", true, ",seqs_per_slice=1"),
    ];
    let sam_of = |shape: &(&str, usize, usize, u32, &str, &str, Theirs, Theirs)| -> String {
        let (name, tid, pos, flag, cigar, tags, ..) = *shape;
        let mut rows: Vec<(usize, usize, String)> = Vec::new();
        for (t, (cn, b)) in contigs.iter().enumerate() {
            for k in 0..12usize {
                let p = 1 + k * 5;
                let q = if k == 7 {
                    "*".into()
                } else {
                    show(&bases(40, 9 + k as u64)).replace('T', "#")
                };
                let mut s = b[p - 1..p + 39].to_vec();
                s[k] = if s[k] == b'A' { b'C' } else { b'A' };
                let s = show(&s);
                let row = format!("r{t}_{k}\t0\t{cn}\t{p}\t30\t40M\t*\t0\t0\t{s}\t{q}\n");
                rows.push((t, p, row));
            }
        }
        let (mut n, mut len, mut seq) = (0usize, 0usize, Vec::new());
        let mut at = pos - 1;
        for ch in cigar.bytes() {
            if ch.is_ascii_digit() {
                n = n * 10 + usize::from(ch - b'0');
                continue;
            }
            if b"MIS".contains(&ch) {
                for i in 0..n {
                    let up = (ch == b'M').then(|| contigs[tid].1.get(at + i)).flatten();
                    seq.push(up.copied().unwrap_or(b"GATC"[(at + i) % 4]));
                }
                len += n;
            }
            if b"MDN".contains(&ch) {
                at += n;
            }
            n = 0;
        }
        if cigar == "*" {
            (seq, len) = (bases(30, 77), 30);
        }
        if tags == "SEQ*" {
            seq = b"*".to_vec();
        }
        let seq = show(&seq);
        let qual = if tags.ends_with('*') {
            "*".to_string()
        } else {
            "FIEH".chars().cycle().take(len).collect()
        };
        let tags = if tags.is_empty() || tags.ends_with('*') {
            String::new()
        } else {
            format!("\t{tags}")
        };
        rows.push((
            tid,
            pos,
            format!(
                "{name}\t{flag}\t{}\t{pos}\t{}\t{cigar}\t*\t0\t0\t{seq}\t{qual}{tags}\n",
                contigs[tid].0,
                // (CRAM has no MAPQ for an unmapped read)
                if flag == 4 { 0 } else { 30 }
            ),
        ));
        rows.sort_by_key(|(t, p, _)| (*t, *p));
        let mut s = head.to_string();
        for (_, _, l) in rows {
            s.push_str(&l);
        }
        s.push_str("u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n");
        s
    };
    // 3.1 with every kind of reference, the others with the first of them
    let mut jobs = Vec::new();
    for s in &shapes {
        for (v, n) in [("2.0", 1), ("2.1", 4), ("3.0", 3), ("3.1", modes.len())] {
            jobs.extend(modes[..n].iter().map(|m| (s, v, m)));
        }
    }
    let bad = side_by_side(
        "p7off_",
        &jobs,
        |dir| {
            std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
            make(&c.reference, dir, &["faidx", "ref.fa"]);
        },
        |dir, (s, v, (mode, with_fa, opts))| {
            std::fs::write(dir.join("in.sam"), sam_of(s)).expect("in.sam");
            let mut args = strs(&["view", "--no-PG"]);
            if *with_fa {
                args.extend(strs(&["-T", "ref.fa"]));
            }
            args.extend([
                "-O".to_string(),
                format!("cram,version={v}{opts}"),
                "-o".into(),
                "x.cram".into(),
                "in.sam".into(),
            ]);
            // what C's decoder does with it: a CRAM 2 has no mark for a read without SEQ, so
            // its deletion is refused there; the built reference ends before a deletion that
            // ends the last read of c2, whatever length C clamps it with; no reference is
            // found for a slice of its own behind the last contig of the FASTA file
            let expect = match (*mode, s.0) {
                ("a slice a read", "starts_past" | "unmapped_past")
                | ("built" | "built, .fai", "deletion_inside") => Bad,
                ("built, .fai", _) => Chance,
                ("built", _) => s.7,
                (_, "deletion_no_seq") if v.starts_with('2') => Bad,
                _ => s.6,
            };
            written_and_back(&c, dir, &args, "in.sam", "ref.fa", expect)
                .map_err(|e| format!("{} ({mode}): {e}", s.0))?;
            // the container C writes for the reads of c1 alone with no reference and slices of
            // several contigs (CRAM 3; the first data container, before which no compression
            // was tried)
            if expect == Bad && *mode == "given" && s.1 == 0 && v.starts_with('3') {
                let one = |d: &[u8]| {
                    let cs = containers(d);
                    d[cs[0].end..cs[1].end].to_vec()
                };
                let given = fixed_runs(&c, dir, &args, &["x.cram"]);
                let c1_only: String = sam_of(s)
                    .split_inclusive('\n')
                    .filter(|l| l.starts_with('@') || l.split('\t').nth(2) == Some("c1"))
                    .collect();
                std::fs::write(dir.join("c1.sam"), c1_only).expect("c1.sam");
                for a in &mut args {
                    if a.starts_with("cram,") {
                        a.push_str(",no_ref=1,multi_seq_per_slice=1");
                    } else if a == "in.sam" {
                        *a = "c1.sam".into();
                    }
                }
                let plain = fixed_runs(&c, dir, &args, &["x.cram"]);
                let (Some(p), Some(g)) = (&plain[0].1[0], &given[1].1[0]) else {
                    return Err(format!("{}: no output with no_ref=1", s.0));
                };
                if one(p) != one(g) {
                    return Err(format!(
                        "{} {v}: the container is not the one C writes with no_ref=1: {}",
                        s.0,
                        byte_diff(&one(p), &one(g))
                    ));
                }
                index_and_region(&c, dir, v, &format!("{}:{}-", contigs[s.1].0, s.2), s.0)?;
            }
            Ok(())
        },
    );
    none_failed(&bad, jobs.len());
}

/// A container without a reference among others that have one (ledger D17): samtools 1.25
/// miscounts the users of a contig's sequence at the end of such a slice when it is marked as
/// one of a single contig (cram_decode.c:3005), and dies of an assertion (cram_io.c:2944).
/// It takes a slice that loads a part of a sequence (c1), one that loads the whole of the
/// next (c2), and then the container without a reference on c2. Both programs read the file
/// to its end, whole and by region.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn a_container_without_a_reference_leaves_the_reader_alive() {
    let c = Check::new();
    let tmp = tmpdir("p7dec_");
    let dir = tmp.path();
    let contigs = [
        ("c1", bases(900, 31)),
        ("c2", bases(200, 32)),
        ("c3", bases(300, 33)),
    ];
    let (mut fa, mut sam) = (String::new(), String::from("@HD\tVN:1.6\tSO:coordinate\n"));
    for (n, b) in &contigs {
        let _ = writeln!(fa, ">{n}\n{}", show(b));
        let _ = writeln!(sam, "@SQ\tSN:{n}\tLN:{}", b.len());
    }
    std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
    make(&c.reference, dir, &["faidx", "ref.fa"]);
    // four reads a container
    for (t, positions) in [
        (0, vec![1, 5, 9, 13, 400, 402, 404, 406]),
        (1, vec![1, 50, 100, 151, 170, 171, 172, 173]),
        (2, vec![1, 5, 9, 13, 100, 150, 200, 260]),
    ] {
        let (name, b) = &contigs[t];
        for (i, p) in positions.into_iter().enumerate() {
            let over = t == 1 && i == 7;
            let (cigar, n) = if over { ("20M12D", 20) } else { ("20M", 20) };
            let _ = writeln!(
                sam,
                "{name}_{i}\t0\t{name}\t{p}\t30\t{cigar}\t*\t0\t0\t{}\t*",
                show(&b[p - 1..p - 1 + n])
            );
        }
    }
    std::fs::write(dir.join("in.sam"), &sam).expect("in.sam");
    for v in ["2.1", "3.0", "3.1"] {
        let fmt = format!("cram,version={v},seqs_per_slice=4");
        let args = strs(&[
            "view", "--no-PG", "-T", "ref.fa", "-O", &fmt, "-o", "x.cram", "in.sam",
        ]);
        written_and_back(&c, dir, &args, "in.sam", "ref.fa", Theirs::Bad)
            .unwrap_or_else(|e| panic!("{e}"));
        index_and_region(&c, dir, v, "c2:190-", "c2_7").unwrap_or_else(|e| panic!("{e}"));
    }
}

/// A sorted SAM of `n` reads on c1 (2,000 bases) in steps of `step` containers' worth, as
/// [`other_containers_stay_the_references`] wants it: `kinds` names the containers of `per`
/// reads, `s` in order, `u` out of order, `p` in order with a deletion over the end last.
fn container_sam(c1: &[u8], kinds: &str, per: usize) -> String {
    let mut r = Rng(5);
    let mut s = format!("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:{}\n", c1.len());
    for (k, kind) in kinds.chars().enumerate() {
        for i in 0..per {
            let at = 100 + 1500 * i / per;
            let (pos, cigar, seq) = match kind {
                'p' if i + 1 == per => (
                    c1.len() - 29,
                    "28M9D",
                    c1[c1.len() - 30..c1.len() - 2].to_vec(),
                ),
                'u' => (1700 - at, "50M", c1[1699 - at..1749 - at].to_vec()),
                _ => (at, "50M", c1[at - 1..at + 49].to_vec()),
            };
            // the deletion's NM is the count the encoder makes and leaves out: the decoder
            // has to count again, with every kind of reference
            let tag = if cigar == "28M9D" { "\tNM:i:9" } else { "" };
            let mut seq = seq;
            if tag.is_empty() {
                let x = r.below(seq.len() as u64) as usize;
                seq[x] = b"ACGT"[r.below(4) as usize];
            }
            let qual: String = seq
                .iter()
                .map(|_| char::from(b'!' + (r.below(12) * 3) as u8))
                .collect();
            let _ = writeln!(
                s,
                "read:{k}:{i}:{}\t0\tc1\t{pos}\t{}\t{cigar}\t*\t0\t0\t{}\t{qual}\tXA:Z:{}\tAS:i:{}{tag}",
                r.below(100_000),
                r.below(61),
                show(&seq),
                r.below(1000),
                r.below(300)
            );
        }
    }
    s
}

/// The switch of ledger D17 touches its own container and nothing after it: what C's encoder
/// carries from one container to the next (the compression methods it tried, the count of
/// failed `embed_ref=2` containers, `embed_ref` and `no_ref` themselves) goes on as if the
/// container had been written as C writes it. Files of many containers, some of them with a
/// read C's decoder refuses: only those differ from C's, one warning a file, and all other
/// messages (`Retrying embed_ref=2 mode for #N/5`) are C's.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn other_containers_stay_the_references() {
    let c = Check::new();
    let c1 = bases(2000, 11);
    let fa = format!(">c1\n{}\n", show(&c1));
    // C tries the methods again after 50 and more blocks of a kind: with 90 containers the
    // trials before and after a switch both count
    let long: String = (0..90)
        .map(|i| if i % 13 == 4 { 'p' } else { 's' })
        .collect();
    // the fifth failure is the last try, and a container that works counts one back: the
    // three `p` here keep C trying until the last but two
    let fails = "suupuupuupsuuusps".to_string();
    let mut jobs: Vec<(String, usize, &str, &str)> = Vec::new();
    for v in ["2.1", "3.0", "3.1"] {
        for (kinds, per, with_fa, opts) in [
            (&long, 40, "-T", ""),
            (&long, 40, "-T", ",embed_ref=1"),
            (&long, 40, "-T", ",small"),
            (&fails, 20, "-T", ""),
        ] {
            jobs.push((
                // (a profile sets the slice size too, so it comes first)
                format!("cram,version={v}{opts},seqs_per_slice={per}"),
                per,
                kinds,
                with_fa,
            ));
        }
        for opts in ["", ",embed_ref=2"] {
            jobs.push((
                format!("cram,version={v},seqs_per_slice=20{opts}"),
                20,
                &fails,
                "",
            ));
        }
    }
    let bad = side_by_side(
        "p7oth_",
        &jobs,
        |dir| {
            std::fs::write(dir.join("ref.fa"), &fa).expect("ref.fa");
            make(&c.reference, dir, &["faidx", "ref.fa"]);
        },
        |dir, (fmt, per, kinds, with_fa)| {
            std::fs::write(dir.join("in.sam"), container_sam(&c1, kinds, *per)).expect("in.sam");
            let mut args = strs(&["view", "--no-PG"]);
            if !with_fa.is_empty() {
                args.extend(strs(&["-T", "ref.fa"]));
            }
            args.extend(strs(&["-O", fmt, "-o", "x.cram", "in.sam"]));
            let runs = fixed_runs(&c, dir, &args, &["x.cram"]);
            let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
            let (Some(cd), Some(od)) = (&cf[0], &of[0]) else {
                return Err(format!("{fmt} {kinds}: no x.cram"));
            };
            let (oerr, warned) = off_ref_warnings(&oo.2);
            if (co.0, oo.0) != (0, 0) || oerr != fix_ref_err(&co.2) {
                return Err(format!(
                    "{fmt} {kinds}: exit {} vs {}\n--- ref\n{}--- ours\n{}",
                    co.0,
                    oo.0,
                    show(&co.2),
                    show(&oo.2)
                ));
            }
            let inp = decoded(&c.reference, dir, "in.sam", "ref.fa", false).1;
            one_comes_back(&c, dir, od, &inp).map_err(|e| format!("{fmt} {kinds}: {e}"))?;
            by_container(&c, dir, (cd, od), "ref.fa", &inp, false, false)
                .map_err(|e| format!("{fmt} {kinds}: {e}"))?;
            // exactly the containers with such a read that C wrote against a reference
            let off = off_ref_containers(cd, od).unwrap_or_default();
            let want: Vec<usize> = kinds
                .char_indices()
                .filter(|(i, k)| {
                    *k == 'p'
                        && !alone(cd, i + 1)
                            .and_then(|d| shape(&d))
                            .is_none_or(|s| s.without_ref)
                })
                .map(|(i, _)| i + 1)
                .collect();
            if off != want || want.len() < 2 || warned != 1 {
                return Err(format!(
                    "{fmt} {kinds}: containers {off:?} have no reference, not {want:?}; {warned} warnings"
                ));
            }
            Ok(())
        },
    );
    none_failed(&bad, jobs.len());
}

/// Ledger D17, two more ways to write a CRAM that its reader gives back changed.
///
/// * An `LN` that is not the length of the reference: a reader with the FASTA file takes
///   that file's length, one of an embedded reference has only the header, and fills the
///   bases behind a short `LN` with N or refuses the slice of a long one. The container of
///   such a read has no reference then; with the reference outside the file, C's stays.
/// * Reads without a contig that all have the same POS other than 0, in CRAM 3.1: C writes
///   the first POS as a step of 0. It comes back as 0, and where such a read is not flagged
///   unmapped (only a BAM can say so), the slice does not read at all.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn wrong_lengths_and_positions_without_a_contig_come_back() {
    let c = Check::new();
    let tmp = tmpdir("p7ln_");
    let dir = tmp.path();
    let b = bases(120, 21);
    std::fs::write(dir.join("ref.fa"), format!(">c1\n{}\n", show(&b))).expect("ref.fa");
    make(&c.reference, dir, &["faidx", "ref.fa"]);
    for (ln, pos, cigar, inside) in [
        (100, 81, "30M", false),
        (100, 95, "20M", false),
        (140, 101, "30M", false),
        (100, 61, "40M", true),
        (140, 81, "40M", true),
    ] {
        let mut seq = b[pos - 1..].to_vec();
        seq.extend_from_slice(b"GGTTAACCGGTTAACC");
        let n: usize = cigar.trim_end_matches('M').parse().expect("length");
        let sam = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:{ln}\n\
             a\t0\tc1\t10\t30\t40M\t*\t0\t0\t{}\t*\n\
             b\t0\tc1\t{pos}\t30\t{cigar}\t*\t0\t0\t{}\t*\n",
            show(&b[9..49]),
            show(&seq[..n])
        );
        std::fs::write(dir.join("ln.sam"), &sam).expect("ln.sam");
        for (opts, fa, embedded) in [
            ("version=3.0", "ref.fa", false),
            ("version=3.1,embed_ref=1", "", true),
            ("version=2.1,embed_ref=1", "", true),
        ] {
            let fmt = format!("cram,{opts}");
            let args = strs(&[
                "view", "--no-PG", "-T", "ref.fa", "-O", &fmt, "-o", "x.cram", "ln.sam",
            ]);
            let expect = if embedded && !inside {
                Theirs::Bad
            } else {
                Theirs::Good
            };
            written_and_back(&c, dir, &args, "ln.sam", fa, expect)
                .unwrap_or_else(|e| panic!("LN {ln}, POS {pos}: {e}"));
        }
    }
    // POS 50 for all, POS 0 for all, and different ones (C's bytes for the last two)
    for (name, positions, same) in [
        ("one", vec![50], false),
        ("alike", vec![50; 5], false),
        ("zero", vec![0; 5], true),
        ("steps", vec![50, 60, 60], true),
        ("back", vec![50, 0, 50], true),
    ] {
        let mut sam = String::from("@SQ\tSN:c1\tLN:120\n");
        for (i, p) in positions.iter().enumerate() {
            let _ = writeln!(sam, "u{i}\t4\t*\t{p}\t0\t10M\t*\t0\t0\tACGTACGTAC\t*");
        }
        std::fs::write(dir.join("un.sam"), &sam).expect("un.sam");
        make(&c.reference, dir, &["view", "-b", "-o", "un.bam", "un.sam"]);
        // the same reads as mapped ones: BAM without BGZF, the flag 4 of each record cleared
        let packed = std::fs::read(dir.join("un.bam")).expect("un.bam");
        let mut raw = Vec::new();
        std::io::Read::read_to_end(
            &mut flate2::read::MultiGzDecoder::new(&packed[..]),
            &mut raw,
        )
        .expect("un.bam inflates");
        let int = |d: &[u8], p: usize| {
            u32::from_le_bytes(d[p..p + 4].try_into().expect("four bytes")) as usize
        };
        let mut p = 8 + int(&raw, 4);
        let n_ref = int(&raw, p);
        p += 4;
        for _ in 0..n_ref {
            p += 8 + int(&raw, p);
        }
        while p < raw.len() {
            raw[p + 18] &= !4;
            p += 4 + int(&raw, p);
        }
        std::fs::write(dir.join("mapped.bam"), &raw).expect("mapped.bam");
        for (input, mapped) in [("un.sam", false), ("mapped.bam", true)] {
            // a mapped read at POS 0 is refused by both
            if mapped && positions.contains(&0) {
                continue;
            }
            for (v, lost) in [("2.1", false), ("3.0", false), ("3.1", !same)] {
                let fmt = format!("cram,version={v}");
                let args = strs(&[
                    "view", "--no-PG", "-T", "ref.fa", "-O", &fmt, "-o", "x.cram", input,
                ]);
                let runs = fixed_runs(&c, dir, &args, &["x.cram"]);
                let what = format!("{name}, {input}, {v}");
                assert_eq!((runs[0].0.0, runs[1].0.0), (0, 0), "{what}");
                let err = show(&fix_ref_err(&runs[0].0.2));
                assert_eq!(show(&runs[1].0.2), err, "{what}");
                let (Some(cd), Some(od)) = (&runs[0].1[0], &runs[1].1[0]) else {
                    panic!("{what}: no x.cram");
                };
                assert_eq!(cd == od, !lost, "{what}: the same bytes");
                let inp = decoded(&c.reference, dir, input, "ref.fa", false).1;
                assert_eq!(inp.len(), positions.len(), "{what}");
                one_comes_back(&c, dir, od, &inp).unwrap_or_else(|e| panic!("{what}: {e}"));
                if lost {
                    let d = by_container(&c, dir, (cd, od), "ref.fa", &inp, false, false)
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!((d.no_contig, d.off_ref, d.pairs), (1, 0, 0), "{what}");
                }
            }
        }
    }
}

/// Every command that writes alignments, writing CRAM (`--no-PG`, the reference given), with
/// `--write-index` where the command offers it (view, sort, merge, addreplacerg, markdup,
/// split, depad): the CRAMs and their `.crai` byte for byte with the reference's, and each
/// CRAM decoded by both programs alike. Then `cat -r` on a whole contig of a CRAM whose
/// containers are all multi-reference (`multi_seq_per_slice=1`): the port refuses (C frees
/// the copied container twice, ledger D4), and `cat -r CHR:BEG-END` on it byte for byte.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn every_cram_writing_command_matches_the_reference() {
    let c = Check::new();
    let (_tmp, dir, _) = fixed_dir(&c, "p7d2cmd_");
    for a in [
        &["view", "--no-PG", "-b", "-o", "in.bam", "in.sam"][..],
        &["index", "in.bam"],
        &["sort", "--no-PG", "-n", "-o", "name.bam", "in.sam"],
        &["fixmate", "--no-PG", "-m", "name.bam", "fm.bam"],
        &["sort", "--no-PG", "-o", "fms.bam", "fm.bam"],
        &["fastq", "-o", "r.fq", "in.bam"],
        // depad takes no insertion against an unpadded reference, and turns a read with
        // `=` or IUPAC bases into one whose CIGAR and SEQ lengths differ, which the CRAM
        // writer refuses (both programs fail alike)
        &[
            "view",
            "--no-PG",
            "-e",
            "seq =~ \"^[ACGT]+$\" && cigar !~ \"I\"",
            "-b",
            "-o",
            "noi.bam",
            "in.bam",
        ],
    ] {
        make(&c.reference, &dir, a);
    }
    std::fs::write(
        dir.join("primers.bed"),
        "c1\t100\t130\tp1\t60\t+\nc1\t400\t430\tp2\t60\t-\n",
    )
    .expect("bed");
    let r = "ref.fa";
    let cases: Vec<(Vec<&str>, Vec<&str>)> = vec![
        (
            vec![
                "view",
                "--no-PG",
                "-T",
                r,
                "-O",
                "cram",
                "--write-index",
                "-o",
                "o.cram",
                "in.sam",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "sort",
                "--no-PG",
                "--reference",
                r,
                "-O",
                "cram",
                "--write-index",
                "-o",
                "o.cram",
                "in.bam",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "merge",
                "--no-PG",
                "-s",
                "1",
                "--reference",
                r,
                "-O",
                "cram",
                "--write-index",
                "-o",
                "o.cram",
                "in.bam",
                "fms.bam",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "addreplacerg",
                "--no-PG",
                "-r",
                "@RG\tID:zz\tSM:z",
                "--reference",
                r,
                "-O",
                "cram",
                "--write-index",
                "-o",
                "o.cram",
                "in.bam",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "markdup",
                "--no-PG",
                "--reference",
                r,
                "-O",
                "cram",
                "--write-index",
                "fms.bam",
                "o.cram",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "split",
                "--no-PG",
                "--reference",
                r,
                "--output-fmt",
                "cram",
                "--write-index",
                "-f",
                "sp_%!.%.",
                "in.bam",
            ],
            vec![
                "sp_g1.cram",
                "sp_g1.cram.crai",
                "sp_g2.cram",
                "sp_g2.cram.crai",
            ],
        ),
        (
            vec![
                "depad",
                "--no-PG",
                "-T",
                r,
                "--output-fmt",
                "cram",
                "--write-index",
                "-o",
                "o.cram",
                "noi.bam",
            ],
            vec!["o.cram", "o.cram.crai"],
        ),
        (
            vec![
                "fixmate",
                "--no-PG",
                "--reference",
                r,
                "-O",
                "cram",
                "name.bam",
                "o.cram",
            ],
            vec!["o.cram"],
        ),
        (
            vec![
                "calmd",
                "--no-PG",
                "--output-fmt",
                "cram",
                "--reference",
                r,
                "in.bam",
                r,
            ],
            vec![],
        ),
        (
            vec![
                "collate",
                "--no-PG",
                "--reference",
                r,
                "--output-fmt",
                "cram",
                "-o",
                "o.cram",
                "in.bam",
            ],
            vec!["o.cram"],
        ),
        (
            vec![
                "rmdup",
                "--no-PG",
                "--reference",
                r,
                "--output-fmt",
                "cram",
                "fms.bam",
                "o.cram",
            ],
            vec!["o.cram"],
        ),
        (
            vec![
                "ampliconclip",
                "--no-PG",
                "--reference",
                r,
                "-O",
                "cram",
                "-b",
                "primers.bed",
                "-o",
                "o.cram",
                "in.bam",
            ],
            vec!["o.cram"],
        ),
        (
            vec![
                "reset",
                "--no-PG",
                "--reference",
                r,
                "-O",
                "cram",
                "-o",
                "o.cram",
                "in.bam",
            ],
            vec!["o.cram"],
        ),
        (
            vec![
                "import", "--no-PG", "-O", "cram", "-0", "r.fq", "-o", "o.cram",
            ],
            vec!["o.cram"],
        ),
        (
            vec!["cat", "--no-PG", "-o", "o.cram", "fm_c.cram"],
            vec!["o.cram"],
        ),
    ];
    make(
        &c.reference,
        &dir,
        &[
            "view",
            "--no-PG",
            "-T",
            r,
            "-C",
            "-o",
            "fm_c.cram",
            "fms.bam",
        ],
    );
    let mut bad = Vec::new();
    for (args, files) in &cases {
        let a = strs(args);
        let runs = fixed_runs(&c, &dir, &a, files);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        if co.0 != oo.0 || co.0 != 0 {
            let tail = |v: &[u8]| {
                show(v)
                    .lines()
                    .rev()
                    .take(3)
                    .collect::<Vec<_>>()
                    .join(" | ")
            };
            bad.push(format!(
                "{args:?}: exit {} vs {}: {} --- ours: {}",
                co.0,
                oo.0,
                tail(&co.2),
                tail(&oo.2)
            ));
            continue;
        }
        // ampliconclip prints its command line (argv[0] its own, D2)
        if let Err(e) = compare_stderr(
            &fix_ref_err(&argv0_free(&co.2)),
            &argv0_free(&oo.2),
            args,
            no_table,
        ) {
            bad.push(format!("{args:?}: {e}"));
            continue;
        }
        if co.1 != oo.1 {
            bad.push(format!("{args:?}: stdout {}", byte_diff(&co.1, &oo.1)));
        }
        for (k, f) in files.iter().enumerate() {
            match (&cf[k], &of[k]) {
                (Some(x), Some(y)) if x == y => {
                    if has_ext(f, "cram") {
                        std::fs::write(dir.join("rb.cram"), y).expect("rb");
                        let rd = decoded(&c.reference, &dir, "rb.cram", r, false);
                        let od = decoded(&c.ours, &dir, "rb.cram", r, false);
                        if rd.0 != 0 || rd != od {
                            bad.push(format!(
                                "{args:?}: {f}: decoded differently ({} vs {})",
                                rd.0, od.0
                            ));
                        }
                    }
                }
                (Some(x), Some(y)) => bad.push(format!("{args:?}: {f}: {}", byte_diff(x, y))),
                (x, y) => bad.push(format!(
                    "{args:?}: {f}: present {} vs {}",
                    x.is_some(),
                    y.is_some()
                )),
            }
        }
    }
    if !bad.is_empty() {
        kept(&dir);
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    // cat -r over containers in multi-reference mode (mapped reads only: a container that
    // holds unmapped reads as well has two RI values and is filtered, not copied)
    make(
        &c.reference,
        &dir,
        &[
            "view",
            "--no-PG",
            "-h",
            "-F",
            "4",
            "-o",
            "mapped.sam",
            "in.sam",
        ],
    );
    make(
        &c.reference,
        &dir,
        &[
            "view",
            "--no-PG",
            "-T",
            r,
            "-O",
            "cram,multi_seq_per_slice=1,seqs_per_slice=50",
            "-o",
            "m.cram",
            "mapped.sam",
        ],
    );
    make(&c.reference, &dir, &["index", "m.cram"]);
    let mut refused = 0;
    for reg in ["c1", "c2", "c1:4000-4500", "c2:500-900", "."] {
        let a = strs(&["cat", "--no-PG", "-r", reg, "-o", "y.cram", "m.cram"]);
        let runs = fixed_runs(&c, &dir, &a, &["y.cram"]);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        if oo.0 != 0
            && show(&oo.2)
                .contains("then frees it twice when the input is closed (refused, ledger D4)")
        {
            refused += 1;
            continue;
        }
        assert_eq!(
            (co.0, oo.0),
            (0, 0),
            "cat -r {reg}: {} {}",
            show(&co.2),
            show(&oo.2)
        );
        assert!(
            cf[0].is_some() && cf[0] == of[0],
            "cat -r {reg}: the outputs differ"
        );
    }
    assert!(
        refused >= 1,
        "cat -r: no multi-reference container copied whole"
    );
    // a region starting on the last base of a read, and one past it: the filter of an edge
    // container leaves out a read that ends before the start (cram_external.c:870, the
    // range start one-based from `sam_itr_querys`), so the first keeps it, the second not
    let msam = std::fs::read(dir.join("mapped.sam")).expect("mapped.sam");
    let end = msam
        .split(|&b| b == b'\n')
        .filter(|l| !l.starts_with(b"@"))
        .find_map(|l| {
            let f: Vec<&[u8]> = l.split(|&b| b == b'\t').collect();
            let pos: usize = show(f[3]).parse().ok()?;
            if f[2] != b"c1" || pos < 2000 {
                return None;
            }
            let (mut span, mut n) = (0usize, 0usize);
            for &ch in f[5] {
                if ch.is_ascii_digit() {
                    n = n * 10 + usize::from(ch - b'0');
                } else {
                    if b"MDN=X".contains(&ch) {
                        span += n;
                    }
                    n = 0;
                }
            }
            Some(pos + span - 1)
        })
        .expect("a read of c1 past 2000");
    // and container numbers: `#:1-3` ends after the container that starts at the offset of
    // number 3 (bam_cat.c:654-655), `#:2` after number 2
    for reg in [
        format!("c1:{end}-{}", end + 40),
        format!("c1:{}-{}", end + 1, end + 40),
        "#:1-3".to_string(),
        "#:2".to_string(),
    ] {
        let a = strs(&["cat", "--no-PG", "-r", &reg, "-o", "y.cram", "m.cram"]);
        let runs = fixed_runs(&c, &dir, &a, &["y.cram"]);
        let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
        assert_eq!(
            (co.0, oo.0),
            (0, 0),
            "cat -r {reg}: {} {}",
            show(&co.2),
            show(&oo.2)
        );
        assert!(
            cf[0].is_some() && cf[0] == of[0],
            "cat -r {reg}: the outputs differ"
        );
    }
    // cat -r '*' over multi-reference containers of seven records, the last ones unmapped
    // reads alone: once a filtered container gave '*' alone, C copies the next ones whole
    // (bam_cat.c:612-616, `last_ref_id == -1` with the region '*'); byte for byte
    make(
        &c.reference,
        &dir,
        &[
            "view",
            "--no-PG",
            "-T",
            r,
            "-O",
            "cram,multi_seq_per_slice=1,seqs_per_slice=7",
            "-o",
            "u.cram",
            "in.sam",
        ],
    );
    make(&c.reference, &dir, &["index", "u.cram"]);
    let a = strs(&["cat", "--no-PG", "-r", "*", "-o", "y.cram", "u.cram"]);
    let runs = fixed_runs(&c, &dir, &a, &["y.cram"]);
    let ((co, cf), (oo, of)) = (&runs[0], &runs[1]);
    assert_eq!(
        (co.0, oo.0),
        (0, 0),
        "cat -r '*': {} {}",
        show(&co.2),
        show(&oo.2)
    );
    assert!(
        cf[0].is_some() && cf[0] == of[0],
        "cat -r '*': the outputs differ"
    );
}

// ---------------------------------------------------------------- 7e: the CRAM commands

/// The SAM with its read groups replaced: the `@RG` lines of `ids` in that order (none when
/// empty) and each record given one of them at random (no `RG:Z` when empty).
fn with_rgs(sam: &[u8], ids: &[&str], r: &mut Rng) -> Vec<u8> {
    let rg_lines = || -> Vec<u8> {
        let mut v = Vec::new();
        for id in ids {
            v.extend_from_slice(format!("@RG\tID:{id}\tSM:s{id}\n").as_bytes());
        }
        v
    };
    let mut out = Vec::new();
    let mut put = true;
    for l in sam.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
        if l.starts_with(b"@RG") {
            continue;
        }
        if l.starts_with(b"@") {
            out.extend_from_slice(l);
            out.push(b'\n');
            continue;
        }
        if put {
            out.extend_from_slice(&rg_lines());
            put = false;
        }
        let f: Vec<&[u8]> = l
            .split(|&b| b == b'\t')
            .enumerate()
            .filter(|(i, x)| *i < 11 || !x.starts_with(b"RG:"))
            .map(|(_, x)| x)
            .collect();
        out.extend_from_slice(&f.join(&b'\t'));
        if !ids.is_empty() {
            let id = ids[r.below(ids.len() as u64) as usize];
            out.extend_from_slice(format!("\tRG:Z:{id}").as_bytes());
        }
        out.push(b'\n');
    }
    if put {
        out.extend_from_slice(&rg_lines());
    }
    out
}

/// The options the reference writes an input CRAM with (`-O cram,OPTS`), and whether the
/// file keeps names (`lossy_names`) and a reference (`no_ref`) as a plain one does.
fn input_opts(r: &mut Rng, version: &str) -> (String, bool) {
    let mut o = vec![format!("version={version}")];
    if r.chance(25) {
        o.push(format!("seqs_per_slice={}", 1 + r.below(80)));
        if r.chance(50) {
            o.push(format!("slices_per_container={}", 1 + r.below(3)));
        }
    }
    if r.chance(10) {
        o.push("multi_seq_per_slice=1".into());
    }
    let mut odd = false;
    if r.chance(10) {
        o.push("no_ref=1".into());
        odd = true;
    } else if r.chance(8) {
        o.push("embed_ref=1".into());
        odd = true;
    }
    if r.chance(10) {
        o.push("lossy_names=1".into());
        odd = true;
    }
    if r.chance(10) {
        o.push(r.pick(&["fast", "normal", "small"]).into());
    }
    (o.join(","), odd)
}

/// The files a command run leaves: (name, bytes when present).
type Files = Vec<(String, Option<Vec<u8>>)>;

/// Whether `name` ends in the extension `ext` (ASCII case aside).
fn has_ext(name: &str, ext: &str) -> bool {
    Path::new(name)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case(ext))
}

/// One run of `args` by `exe` in `dir`: (exit, stdout, stderr, every file of `files` that
/// exists, renamed with `prefix` and read).
fn run_cmd(
    exe: &Path,
    dir: &Path,
    args: &[String],
    files: &[String],
    prefix: &str,
    fresh: Option<&str>,
) -> Option<(Out, Files)> {
    for f in files {
        let _ = std::fs::remove_file(dir.join(f));
    }
    if let Some(from) = fresh {
        std::fs::copy(dir.join(from), dir.join("w.cram")).expect("fresh copy");
    }
    let o = run_env(exe, dir, args, 600)?;
    let mut v = Vec::new();
    for f in files {
        let p = dir.join(f);
        let d = std::fs::read(&p).ok();
        if d.is_some() {
            let _ = std::fs::rename(&p, dir.join(format!("{prefix}{f}")));
        }
        v.push((f.clone(), d));
    }
    Some((o, v))
}

/// Two `.crai` files of CRAMs whose containers stand `shift` bytes apart (the port's
/// `@PG` line is longer): the same lines, each container offset moved by `shift`.
fn crai_shifted(c: &[u8], o: &[u8], shift: i64) -> bool {
    use std::io::Read as _;
    let un = |v: &[u8]| {
        let mut out = String::new();
        flate2::read::MultiGzDecoder::new(v)
            .read_to_string(&mut out)
            .ok()
            .map(|_| out)
    };
    let (Some(a), Some(b)) = (un(c), un(o)) else {
        return false;
    };
    let (la, lb): (Vec<&str>, Vec<&str>) = (a.lines().collect(), b.lines().collect());
    la.len() == lb.len()
        && la.iter().zip(&lb).all(|(x, y)| {
            let (fx, fy): (Vec<&str>, Vec<&str>) =
                (x.split('\t').collect(), y.split('\t').collect());
            fx.len() == 6
                && fy.len() == 6
                && (0..6).all(|i| {
                    if i == 3 {
                        let (p, q) = (fx[3].parse::<i64>(), fy[3].parse::<i64>());
                        matches!((p, q), (Ok(p), Ok(q)) if q == p + shift)
                    } else {
                        fx[i] == fy[i]
                    }
                })
        })
}

fn strs(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_string()).collect()
}

/// A command case of [`cram_commands_match_the_reference`]: the arguments, the files it
/// writes, the files that are text (CR LF folded, ledger D5), a file to copy afresh from
/// another before each program's run (`reheader -i`), and its stage.
struct Cmd {
    args: Vec<String>,
    files: Vec<String>,
    text: Vec<&'static str>,
    /// copied to `w.cram` before each run
    fresh: Option<String>,
    stage: &'static str,
}

fn cmd_case(c: &mut Check, r: &mut Rng, base: &Path) {
    let dir = base.join("w");
    std::fs::create_dir_all(&dir).expect("case dir");
    let reference = c.reference.clone();
    let contigs = rand_contigs(r);
    std::fs::write(dir.join("ref.fa"), fasta_text(r, &contigs)).expect("ref.fa");
    make(&reference, &dir, &["faidx", "ref.fa"]);
    let fa = dir.join("ref.fa").to_string_lossy().into_owned();
    // no read reaching past the reference end: C writes such reads into CRAMs that decode
    // to other records or not at all (a writer fault of its own, outside these commands)
    let mut sam = rand_sam(r, &contigs, false).0;
    for _ in 0..20 {
        if !reaches_past_end(&sam) {
            break;
        }
        sam = rand_sam(r, &contigs, false).0;
    }
    // mostly coordinate sorted (as the region options and the indexes want), by the reference
    if r.chance(75) {
        std::fs::write(dir.join("u.sam"), &sam).expect("u.sam");
        let o = run_env(
            &reference,
            &dir,
            &strs(&["sort", "--no-PG", "-O", "sam", "-o", "s.sam", "u.sam"]),
            120,
        );
        if o.is_some_and(|o| o.0 == 0)
            && let Ok(v) = std::fs::read(dir.join("s.sam"))
        {
            sam = v;
            c.hit("cmds: sorted input");
        }
    }
    // the inputs: one to three CRAMs of the same reads, each with its own read groups
    let version = r.pick(&["2.0", "2.1", "3.0", "3.0", "3.1", "3.1", "3.1"]);
    let groups: [&[&str]; 5] = [&[], &["ga"], &["gb"], &["ga", "gb"], &["gb", "ga"]];
    let n_in = 1 + r.below(3) as usize;
    let mut inputs: Vec<String> = Vec::new();
    let mut odd_inputs = false;
    let mut lossy_inputs = false;
    for i in 0..n_in {
        let ids = groups[r.below(5) as usize];
        let name = format!("i{i}");
        std::fs::write(dir.join(format!("{name}.sam")), with_rgs(&sam, ids, r)).expect("sam");
        let v = if r.chance(8) {
            r.pick(&["2.1", "3.0", "3.1"])
        } else {
            version
        };
        let (opts, odd) = input_opts(r, v);
        odd_inputs |= odd;
        lossy_inputs |= opts.contains("lossy_names");
        let o = run_env(
            &reference,
            &dir,
            &strs(&[
                "view",
                "--no-PG",
                "-T",
                "ref.fa",
                "-O",
                &format!("cram,{opts}"),
                "-o",
                &format!("{name}.cram"),
                &format!("{name}.sam"),
            ]),
            300,
        );
        if o.is_none_or(|o| o.0 != 0) {
            c.hit("cmds: an input the reference does not write");
            return;
        }
        inputs.push(format!("{name}.cram"));
    }
    if let Err(e) = ref_dirs_empty(&dir) {
        c.fail(format!("network safety (inputs): {e}"));
        return;
    }
    let first = inputs[0].clone();
    let no_pg = if r.chance(85) {
        vec!["--no-PG"]
    } else {
        vec![]
    };
    let cram_v = format!("cram,version={}", r.pick(&["2.1", "3.0", "3.1"]));
    let cmd = match r.below(100) {
        0..=29 => {
            let mut args = strs(&["cat"]);
            args.extend(strs(&no_pg));
            if r.chance(15) {
                args.push("-h".into());
                args.push(format!("i{}.sam", r.below(n_in as u64)));
            }
            let mut stage = "cmd: cat";
            if r.chance(45) {
                // the region options read each input's index
                for f in &inputs {
                    let _ = run_env(&reference, &dir, &strs(&["index", f]), 120);
                }
                match r.below(10) {
                    0 | 1 => {
                        let a = r.below(4);
                        let x = if r.chance(70) {
                            format!("#:{a}-{}", a + r.below(4))
                        } else {
                            format!("#:{a}")
                        };
                        args.extend(["-r".to_string(), x]);
                    }
                    2 => {
                        let n = 1 + r.below(4);
                        args.extend(["-p".to_string(), format!("{}/{n}", 1 + r.below(n))]);
                    }
                    _ => {
                        let k = &contigs[r.below(contigs.len() as u64) as usize];
                        let len = k.up.len() as u64;
                        let x = match r.below(10) {
                            0 => "*".to_string(),
                            1 => k.name.clone(),
                            2 => ".".to_string(),
                            _ => {
                                let b = 1 + r.below(len + 20);
                                format!("{}:{b}-{}", k.name, b + r.below(len / 2 + 50))
                            }
                        };
                        args.extend(["-r".to_string(), x]);
                        stage = "cmd: cat -r CHR:BEG-END";
                    }
                }
                if r.chance(30) {
                    args.push("-f".into());
                }
            }
            if !r.chance(20) {
                args.extend(strs(&["-o", "x.cram"]));
            }
            args.extend(inputs.iter().cloned());
            if r.chance(20) {
                args.push(first.clone());
            }
            Cmd {
                args,
                files: vec!["x.cram".into()],
                text: vec![],
                fresh: None,
                stage,
            }
        }
        30..=54 => {
            let inplace = r.chance(45);
            // the new header: the input's text with a comment, a read group renamed or gone
            let o = run_env(
                &reference,
                &dir,
                &strs(&["view", "-H", "--no-PG", &first]),
                60,
            )
            .unwrap_or_default();
            let mut h = crlf_to_lf(&o.1);
            match r.below(4) {
                0 => h.extend_from_slice(b"@CO\tnew header\n"),
                1 => h = replace_all(&h, b"ID:ga", b"ID:gz"),
                2 => {
                    let mut big = String::new();
                    for i in 0..200 {
                        let _ = writeln!(big, "@CO\tline {i} of a big header");
                    }
                    h.extend_from_slice(big.as_bytes());
                }
                _ => {}
            }
            std::fs::write(dir.join("new.sam"), &h).expect("new.sam");
            let mut a = vec!["reheader"];
            // in place, the @PG line (argv[0] in its CL) decides whether the header fits, so
            // `-i` always runs without one
            if !no_pg.is_empty() || inplace {
                a.push(if r.chance(50) { "-P" } else { "--no-PG" });
            }
            if inplace {
                a.extend(["-i", "new.sam", "w.cram"]);
                Cmd {
                    args: strs(&a),
                    files: vec!["w.cram".into()],
                    text: vec![],
                    fresh: Some(first.clone()),
                    stage: "cmd: reheader -i",
                }
            } else {
                let mut args = strs(&a);
                args.extend(["new.sam".to_string(), first.clone()]);
                Cmd {
                    args,
                    files: vec![],
                    text: vec![],
                    fresh: None,
                    stage: "cmd: reheader",
                }
            }
        }
        55..=66 => {
            let mut a = vec!["cram-size"];
            if r.chance(50) {
                a.push("-v");
            }
            if r.chance(50) {
                a.push("-e");
            }
            let to_file = r.chance(30);
            if to_file {
                a.extend(["-o", "size.txt"]);
            }
            let mut args = strs(&a);
            args.push(first.clone());
            Cmd {
                args,
                files: vec!["size.txt".into()],
                text: vec!["size.txt"],
                fresh: None,
                stage: "cmd: cram-size",
            }
        }
        67..=74 => {
            let mut args = strs(&["index"]);
            args.push(first.clone());
            let named = r.chance(20);
            if named {
                args.push("z.crai".into());
            }
            Cmd {
                args,
                files: vec![format!("{first}.crai"), "z.crai".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: index",
            }
        }
        75..=81 => {
            let mut a = vec!["view"];
            a.extend(&no_pg);
            a.extend([
                "-T",
                "ref.fa",
                "-O",
                &cram_v,
                "--write-index",
                "-o",
                "x.cram",
            ]);
            let mut args = strs(&a);
            args.push(if r.chance(50) {
                "i0.sam".into()
            } else {
                first.clone()
            });
            Cmd {
                args,
                files: vec!["x.cram".into(), "x.cram.crai".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: view --write-index",
            }
        }
        82..=87 => {
            let mut a = vec!["sort"];
            a.extend(&no_pg);
            a.extend(["--reference", "ref.fa", "-O", &cram_v]);
            if r.chance(25) {
                a.push("-n");
            } else if r.chance(60) {
                a.push("--write-index");
            }
            a.extend(["-o", "x.cram"]);
            let mut args = strs(&a);
            args.push(first.clone());
            Cmd {
                args,
                files: vec!["x.cram".into(), "x.cram.crai".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: sort",
            }
        }
        88..=91 => {
            let mut a = vec!["merge"];
            a.extend(&no_pg);
            // colliding @RG IDs get a random suffix, seeded by time(NULL) without -s
            // (bam_sort.c:1657, 409): two runs a second apart differ
            a.extend(["-s", "7"]);
            a.extend(["--reference", "ref.fa", "-O", &cram_v, "-o", "x.cram"]);
            let mut args = strs(&a);
            args.extend(inputs.iter().cloned());
            if inputs.len() == 1 {
                args.push(first.clone());
            }
            Cmd {
                args,
                files: vec!["x.cram".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: merge",
            }
        }
        92..=94 => {
            let mut a = vec!["fixmate"];
            a.extend(&no_pg);
            a.extend(["--reference", "ref.fa", "-O", &cram_v]);
            let mut args = strs(&a);
            args.extend([first.clone(), "x.cram".into()]);
            Cmd {
                args,
                files: vec!["x.cram".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: fixmate",
            }
        }
        95..=97 => {
            let mut a = vec!["addreplacerg"];
            a.extend(&no_pg);
            a.extend([
                "-r",
                "@RG\tID:zz\tSM:z",
                "--reference",
                "ref.fa",
                "-O",
                &cram_v,
                "-o",
                "x.cram",
            ]);
            let mut args = strs(&a);
            args.push(first.clone());
            Cmd {
                args,
                files: vec!["x.cram".into()],
                text: vec![],
                fresh: None,
                stage: "cmd: addreplacerg",
            }
        }
        _ => {
            let mut a = vec!["calmd"];
            a.extend(&no_pg);
            a.extend(["--output-fmt", &cram_v, "--reference", "ref.fa"]);
            let mut args = strs(&a);
            args.extend([first.clone(), "ref.fa".into()]);
            Cmd {
                args,
                files: vec![],
                text: vec![],
                fresh: None,
                stage: "cmd: calmd",
            }
        }
    };
    let _ = std::fs::write(dir.join("cmd.txt"), cmd.args.join(" "));
    let mut sides = Vec::new();
    let (ref_exe, our_exe) = (c.reference.clone(), c.ours.clone());
    for (exe, prefix) in [(&ref_exe, "c_"), (&our_exe, "o_")] {
        let got = run_cmd(
            exe,
            &dir,
            &cmd.args,
            &cmd.files,
            prefix,
            cmd.fresh.as_deref(),
        );
        if let Err(e) = ref_dirs_empty(&dir) {
            c.fail(format!("{:?}: network safety ({prefix}): {e}", cmd.args));
            return;
        }
        let Some(got) = got else {
            c.fail(format!("{:?}: {prefix} did not end", cmd.args));
            return;
        };
        sides.push(got);
    }
    let (co, cf) = &sides[0];
    let (oo, of) = &sides[1];
    let a: Vec<&str> = cmd.args.iter().map(String::as_str).collect();
    // ledger D4 (7d-1): a record whose CIGAR and sequence lengths differ is refused by the
    // port's writer where C reads past the sequence; the inputs, written by C, give such
    // records back when reads run past the reference end (C's writer, proposed ledger item)
    if oo.0 != 0
        && reaches_past_end(&sam)
        && String::from_utf8_lossy(&oo.2)
            .contains("[E::process_one_read] CIGAR and query sequence are of different length")
    {
        c.hit("d4: a record C's own CRAM gives back broken, refused by the port's writer");
        return;
    }
    // ledger D4: cat -r copying a multi-reference container whole leaves in->ctr naming a
    // container cat frees, which cram_close frees again (C crashes or not, by chance)
    if oo.0 != 0
        && String::from_utf8_lossy(&oo.2)
            .contains("then frees it twice when the input is closed (refused, ledger D4)")
    {
        c.hit("d4: cat -r, a multi-reference container C frees twice");
        return;
    }
    // ledger D4: cram_filter_container goes on with a slice that did not decode (C's own
    // input from reads past the reference end, see above) and reads it (C crashes or not,
    // by chance)
    if oo.0 != 0
        && reaches_past_end(&sam)
        && String::from_utf8_lossy(&oo.2)
            .contains("htslib 1.25 reads the slice it does not have (refused, ledger D4)")
    {
        c.hit("d4: cat -r, a slice C reads without having it");
        return;
    }
    if co.0 != oo.0 {
        c.fail(format!(
            "{:?}: exit {} vs {}\n--- ref stderr\n{}--- ours\n{}",
            cmd.args,
            co.0,
            oo.0,
            show(&co.2),
            show(&oo.2)
        ));
        return;
    }
    // ledger D17 (v): the port says that it wrote a container without a reference
    let (oerr, warned) = off_ref_warnings(&oo.2);
    if let Err(e) = compare_stderr(&fix_ref_err(&co.2), &oerr, &a, no_table) {
        c.fail(format!("{:?}: {e}", cmd.args));
        return;
    }
    let mut diffs: Vec<String> = Vec::new();
    // with @PG written (argv[0] in its CL), CRAM outputs are compared as `cram_same` does
    let pg = no_pg.is_empty();
    let cram_out = |d: &[u8]| d.starts_with(b"CRAM");
    if co.1 != oo.1
        && crlf_to_lf(&co.1) != oo.1
        && !(pg && cram_out(&co.1) && cram_same(&c.reference, &dir, &co.1, &oo.1, true).is_ok())
    {
        diffs.push(format!("stdout: {}", byte_diff(&co.1, &oo.1)));
    }
    // with @PG written, the CRAM's containers sit `shift` bytes further in the port's file
    let shift = {
        let end = |v: &[(String, Option<Vec<u8>>)]| {
            v.iter()
                .find(|(n, _)| has_ext(n, "cram"))
                .and_then(|(_, d)| d.as_ref())
                .and_then(|d| containers(d).first().map(|h| h.end as i64))
        };
        end(of).zip(end(cf)).map_or(0, |(o, c)| o - c)
    };
    for ((n, cd), (_, od)) in cf.iter().zip(of) {
        let same = match (cd, od) {
            (Some(x), Some(y)) if cmd.text.contains(&n.as_str()) => crlf_to_lf(x) == *y,
            (Some(x), Some(y)) if pg && cram_out(x) => {
                cram_same(&c.reference, &dir, x, y, true).is_ok()
            }
            (Some(x), Some(y)) if pg && has_ext(n, "crai") => crai_shifted(x, y, shift),
            (x, y) => x == y,
        };
        if !same {
            diffs.push(format!(
                "{n}: {}",
                match (cd, od) {
                    (Some(x), Some(y)) => byte_diff(x, y),
                    (x, y) => format!("present {} vs {}", x.is_some(), y.is_some()),
                }
            ));
        }
    }
    if !diffs.is_empty()
        && warned > 0
        && co.0 != 0
        && co.1 == oo.1
        && cf.iter().zip(of).all(|((n, cd), (_, od))| match (cd, od) {
            (Some(x), Some(y)) if has_ext(n, "cram") => {
                x == y || cut_short_but_for_off_ref(x, y, no_pg.is_empty())
            }
            (x, y) => x == y,
        })
    {
        c.hit("d17: both failed alike, a container before that without a reference");
        c.hit(cmd.stage);
        return;
    }
    if !diffs.is_empty() && warned > 0 && co.0 == 0 {
        // both programs give back the records of the input by a default read, as every write of
        // `cram_writing_matches_the_reference` has to (what CRAM 2 cannot hold is known there)
        let input = cmd.args.last().map_or("", String::as_str);
        let inp = decoded(&c.reference, &dir, input, &fa, false).1;
        let outs: Vec<(String, Vec<u8>)> = of
            .iter()
            .filter(|(n, _)| has_ext(n, "cram"))
            .filter_map(|(n, d)| Some((n.clone(), d.clone()?)))
            .collect();
        match comes_back(c, &dir, &outs, &fa, &inp, false) {
            Ok(()) if !outs.is_empty() => {
                c.hit("d17: a container C cannot read back, written without a reference");
                c.hit(cmd.stage);
                return;
            }
            Ok(()) => {}
            Err(e) => println!("{:?}: does not come back: {e}", cmd.args),
        }
    }
    if !diffs.is_empty() {
        // ledger D17: cat renumbering a read group keeps the input's RN and RR (C writes RN 1
        // and drops RR): BOTH programs decode the port's output to the inputs' records
        let cat_out = if cmd.stage.starts_with("cmd: cat") {
            of.iter()
                .find(|(n, _)| n == "x.cram")
                .and_then(|(_, d)| d.clone())
                .or_else(|| (!oo.1.is_empty()).then(|| oo.1.clone()))
        } else {
            None
        };
        if let Some(od) = cat_out
            && odd_inputs
        {
            let mut want: Vec<Vec<u8>> = Vec::new();
            let mut ok = true;
            for f in cmd
                .args
                .iter()
                .filter(|x| has_ext(x, "cram") && *x != "x.cram")
            {
                match records_by(&c.reference, &dir, f, &fa, lossy_inputs) {
                    Some(v) => want.extend(v),
                    None => ok = false,
                }
            }
            want.sort();
            std::fs::write(dir.join("d17cat.cram"), &od).expect("d17cat");
            for exe in [&c.reference, &c.ours] {
                if records_by(exe, &dir, "d17cat.cram", &fa, lossy_inputs).as_ref() != Some(&want) {
                    ok = false;
                }
            }
            if ok {
                c.hit("d17: cat keeps the input's RN and RR");
                c.hit(cmd.stage);
                return;
            }
        }
        c.fail(format!("{:?}: {}", cmd.args, diffs.join("; ")));
        return;
    }
    c.hit(cmd.stage);
    if co.0 == 0 {
        c.hit("cmds same, exit 0");
        if cmd.stage.starts_with("cmd: cat")
            && cmd.args.iter().filter(|x| has_ext(x, "cram")).count() > 2
        {
            c.hit("cat: several inputs");
        }
        if cmd.args.iter().any(|x| x == "-f") {
            c.hit("cat: -f");
        }
    } else {
        c.hit("cmds same, failed alike");
        if std::env::var_os("OPAQS_DIFF_SHOW_FAILED").is_some() {
            let e = String::from_utf8_lossy(&co.2);
            eprintln!(
                "failed alike: {:?}: {}",
                cmd.args,
                e.lines().last().unwrap_or("")
            );
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn cram_commands_match_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed ^ 0x7e7e_7e7e);
    let dir = tmpdir("p7e_");
    let n = iters();
    for i in 0..n {
        let base = dir.path().join(format!("case{i}"));
        let before = c.fails.len();
        cmd_case(&mut c, &mut r, &base);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&base);
        } else {
            kept(&base);
        }
    }
    c.finish(
        "differential_cram_commands",
        seed,
        &[
            ("cmds same, exit 0", by_chance(n * 70 / 100)),
            ("cmds same, failed alike", by_chance(n * 2 / 100)),
            ("cmd: cat", by_chance(n * 20 / 100)),
            ("cmd: cat -r CHR:BEG-END", by_chance(n * 6 / 100)),
            // 30% cat, two thirds of them with several inputs, about half of those failing
            // alike in C's header checks (read groups in another order, other versions) or
            // for want of an index: 8 to 23 of 200 in the first four seeds
            ("cat: several inputs", by_chance(n * 10 / 100)),
            ("cmd: reheader", by_chance(n * 13 / 100)),
            ("cmd: reheader -i", by_chance(n * 11 / 100)),
            ("cmd: cram-size", by_chance(n * 12 / 100)),
            ("cmd: index", by_chance(n * 8 / 100)),
            ("cmd: view --write-index", by_chance(n * 7 / 100)),
            ("cmd: sort", by_chance(n * 6 / 100)),
            ("cmd: merge", by_chance(n * 4 / 100)),
            ("cmd: fixmate", by_chance(n * 3 / 100)),
            ("cmd: addreplacerg", by_chance(n * 3 / 100)),
            ("cmd: calmd", by_chance(n * 2 / 100)),
        ],
    );
}
