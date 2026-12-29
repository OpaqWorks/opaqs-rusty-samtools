//! Differential tests of `fastq` / `fasta` / `bam2fq` against the
//! reference samtools binary, through the built EXE.
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe 1.25>`, optionally `OPAQS_DIFF_SEED`,
//! `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p opaqs-samtools --test
//! differential_fastq -- --ignored --nocapture --test-threads 1`.
//!
//! Inputs are SAM text written here; every BAM is made from it by the reference. Each
//! program runs in its own copy of the case folder. Compared for every run: exit status,
//! stdout, the whole stderr (getopt lines translated to glibc's, D3; strerror wordings, D5)
//! and every file the run made, BGZF files after inflating their blocks (D1). Mapped by name:
//! * `win32-isatty-errno` (D5): with standard input and no input operand the port's errno
//!   is ENOTTY (Linux `isatty`), the Windows reference's is not;
//! * `threads-change-reference` (D13): with `-@` the reference's run without it decides;
//! * `d1-unflushed-bgzf`: a failed run leaves BGZF outputs cut where the compressed bytes
//!   filled the file buffer; both inflated streams must be prefixes of one another;
//! * `d17-current-name-reused` (D17 (o)): C keeps the current read name as a pointer into a
//!   record buffer; when that buffer is reused by a read of another name, the read joins the
//!   wrong group. The model below replays C's slots and says when it happens; then the port
//!   is compared with the reference's run on the input without the copies that were replaced
//!   (the run C gets right), its `processed` count raised by their number;
//! * `d17-output-is-an-input`, `d17-two-handles-one-file` (D17 (f), (q)): refusals, accepted
//!   when the names say so (the reference is not run on the first: it destroys its input);
//! * `d4-*`: refusals accepted only when the input has the fact that makes them possible.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::doc_markdown,
    clippy::similar_names,
    clippy::format_push_string,
    clippy::too_many_arguments,
    clippy::many_single_char_names,
    clippy::fn_params_excessive_bools,
    clippy::struct_excessive_bools,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::range_plus_one,
    clippy::format_collect
)]

mod diff_harness;
use diff_harness::*;
use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;

/// The long options of bam_fastq.c.
fn long_options(cmd: &str) -> Option<Vec<LongOpt>> {
    if !matches!(cmd, "fastq" | "fasta" | "bam2fq") {
        return None;
    }
    let lo = |c: u8| i32::from(c) + 128;
    let mut v = global_lopts(*b"-\0--\0@");
    v.extend([
        ("require-flags", 1, i32::from(b'f')),
        ("excl-flags", 1, i32::from(b'F')),
        ("exclude-flags", 1, i32::from(b'F')),
        ("rf", 1, lo(b'g')),
        ("incl-flags", 1, lo(b'g')),
        ("include-flags", 1, lo(b'g')),
        ("i1", 1, 1),
        ("I1", 1, 1),
        ("i2", 1, 2),
        ("I2", 1, 2),
        ("if", 1, 3),
        ("IF", 1, 3),
        ("index-format", 1, 3),
        ("barcode-tag", 1, i32::from(b'b')),
        ("quality-tag", 1, i32::from(b'q')),
        ("tag", 1, i32::from(b'd')),
        ("tag-file", 1, i32::from(b'D')),
        ("no-sc", 0, 4),
        ("no-sc-bkp", 0, 5),
        ("sc-aux", 1, 6),
        ("UMI", 0, i32::from(b'U')),
        ("UMI-tag", 1, lo(b'U')),
    ]);
    Some(v)
}

/// The bytes of a stream with every whole BGZF block replaced by its content (D1).
fn inflate_bgzf(v: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(v.len() * 3);
    let mut i = 0;
    while i + 18 <= v.len() {
        let h = &v[i..];
        if !(h[0] == 0x1f && h[1] == 0x8b && h[2] == 8 && h[3] & 4 != 0) {
            break;
        }
        let xlen = usize::from(u16::from_le_bytes([h[10], h[11]]));
        if 12 + xlen > h.len() || xlen < 6 || &h[12..14] != b"BC" {
            break;
        }
        let bs = usize::from(u16::from_le_bytes([h[16], h[17]])) + 1;
        if i + bs > v.len() || bs < 12 + xlen + 8 {
            break;
        }
        let blk = &v[i..i + bs];
        let mut d = Vec::new();
        let isize = u32::from_le_bytes([blk[bs - 4], blk[bs - 3], blk[bs - 2], blk[bs - 1]]);
        if flate2::read::DeflateDecoder::new(&blk[12 + xlen..bs - 8])
            .read_to_end(&mut d)
            .is_err()
            || d.len() as u32 != isize
        {
            break;
        }
        out.extend_from_slice(&d);
        i += bs;
    }
    out.extend_from_slice(&v[i..]);
    out
}

// ---------------------------------------------------------------- records and the model

#[derive(Clone, Debug)]
struct Rec {
    name: String,
    flag: u16,
    rname: String,
    pos: u32,
    cigar: String,
    seq: String,
    qual: String,
    tags: Vec<(String, char, String)>,
}

impl Rec {
    fn sam(&self) -> String {
        let mut s = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t{}\t{}",
            self.name,
            self.flag,
            self.rname,
            self.pos,
            if self.rname == "*" { 0 } else { 30 },
            self.cigar,
            self.seq,
            self.qual
        );
        for (t, ty, v) in &self.tags {
            s.push_str(&format!("\t{t}:{ty}:{v}"));
        }
        s
    }
    fn tag(&self, t: &str) -> Option<&(String, char, String)> {
        self.tags.iter().find(|x| x.0 == t)
    }
    fn l_qseq(&self) -> usize {
        if self.seq == "*" { 0 } else { self.seq.len() }
    }
    /// (op, len) of the CIGAR.
    fn ops(&self) -> Vec<(char, u64)> {
        let mut v = Vec::new();
        if self.cigar == "*" {
            return v;
        }
        let mut n = 0u64;
        for c in self.cigar.chars() {
            if let Some(d) = c.to_digit(10) {
                n = n * 10 + u64::from(d);
            } else {
                v.push((c, n));
                n = 0;
            }
        }
        v
    }
}

/// The option set of a case, as the model needs it.
#[derive(Clone, Default, Debug)]
struct Model {
    flag_on: i32,
    flag_off: i32,
    flag_alloff: i32,
    flag_anyon: i32,
    filter_tag: Option<String>,
    filter_vals: Option<Vec<String>>,
    use_oq: bool,
    no_sc: bool,
    illumina: bool,
    /// the barcode tag `-i` copies and prints
    bc_tag: String,
    qt_tag: String,
    index_format: Option<String>,
    index_files: [bool; 2],
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Score {
    Zero,
    One,
    Two,
    Unknown,
}

fn less(s: Score, b: Score) -> Option<bool> {
    use Score::{One, Two, Unknown, Zero};
    match (s, b) {
        (Zero, _) | (One, Two) => Some(true),
        (Two, _) | (One | Unknown, One | Zero) => Some(false),
        (One | Unknown, Unknown) | (Unknown, Two) => None,
    }
}

/// What the model says about one record: filtered out, discarded by `--no-sc`, or kept with
/// a score; plus the refusal facts.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Fate {
    Filtered,
    Discarded,
    Kept(Score),
    /// `--no-sc` on a read whose CIGAR covers more bases than SEQ (D4)
    ScRefused,
}

fn fate(r: &Rec, m: &Model) -> Fate {
    if let Some(t) = &m.filter_tag {
        let Some((_, ty, v)) = r.tag(t) else {
            return Fate::Filtered;
        };
        if let Some(vals) = &m.filter_vals {
            let val = match ty {
                'i' => v.parse::<i64>().map(|x| x.to_string()).unwrap_or_default(),
                'A' | 'Z' => v.clone(),
                _ => return Fate::Filtered,
            };
            if !vals.contains(&val) {
                return Fate::Filtered;
            }
        }
    }
    let f = i32::from(r.flag);
    if (f & m.flag_on) != m.flag_on
        || (f & m.flag_off) != 0
        || ((f & m.flag_anyon) == 0 && m.flag_anyon != 0)
        || ((f & m.flag_alloff) != 0 && (f & m.flag_alloff) == m.flag_alloff)
    {
        return Fate::Filtered;
    }
    let len = r.l_qseq();
    let mut q: Vec<u8> = if r.qual == "*" || len == 0 {
        vec![0xff; len]
    } else {
        r.qual.bytes().map(|c| c - 33).collect()
    };
    if m.use_oq
        && let Some((_, 'Z', v)) = r.tag("OQ")
    {
        for (i, c) in v.bytes().enumerate().take(len) {
            q[i] = c.wrapping_sub(33);
        }
    }
    let mut l = len;
    if m.no_sc {
        let ops = r.ops();
        if ops.iter().any(|o| o.0 == 'S') {
            let qlen: u64 = ops
                .iter()
                .filter(|o| matches!(o.0, 'M' | 'I' | 'S' | '=' | 'X'))
                .map(|o| o.1)
                .sum();
            if qlen > len as u64 {
                return Fate::ScRefused;
            }
            let mut nq = Vec::new();
            let mut p = 0usize;
            for (op, n) in ops {
                if matches!(op, 'M' | 'I' | 'S' | '=' | 'X') {
                    if op != 'S' {
                        nq.extend_from_slice(&q[p..p + n as usize]);
                    }
                    p += n as usize;
                }
            }
            q = nq;
            l = q.len();
        }
        if l == 0 {
            return Fate::Discarded;
        }
    }
    let s = if l > 0 {
        if q[0] == 0xff { Score::One } else { Score::Two }
    } else if r.tags.is_empty() {
        Score::Unknown
    } else {
        Score::Two
    };
    Fate::Kept(s)
}

/// What the model predicts for a whole input.
#[derive(Default, Debug)]
struct Prediction {
    /// C's current-name pointer meets a reused buffer (D17 (o))
    alias: bool,
    /// indices of the records the intended run replaces by a better copy
    replaced: Vec<usize>,
    /// the run is refused: (stage, reason text the port prints)
    refusal: Option<(&'static str, &'static str)>,
}

/// The D17 (o) oracle input: the records without every copy the run replaces. Removing a
/// replaced copy can make a later copy of the same read the first one, which the best copy then
/// replaces in turn, so
/// the removal repeats until the model predicts no replacement. The best copies stay. Returns
/// the indices (into `recs`) of every copy taken out.
fn oracle_removed(recs: &[Rec], m: &Model) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..recs.len()).collect();
    let mut removed = Vec::new();
    for _ in 0..recs.len() {
        let keep: Vec<Rec> = idx.iter().map(|&i| recs[i].clone()).collect();
        let p = predict(&keep, m);
        if p.replaced.is_empty() {
            break;
        }
        removed.extend(p.replaced.iter().map(|&k| idx[k]));
        idx = idx
            .into_iter()
            .enumerate()
            .filter(|(k, _)| !p.replaced.contains(k))
            .map(|(_, i)| i)
            .collect();
    }
    removed.sort_unstable();
    removed
}

/// The D17 (o) oracle input itself.
fn oracle_records(recs: &[Rec], m: &Model) -> Vec<Rec> {
    let removed = oracle_removed(recs, m);
    recs.iter()
        .enumerate()
        .filter(|(k, _)| !removed.contains(k))
        .map(|(_, x)| x.clone())
        .collect()
}

fn which_rp(flag: u16) -> usize {
    match (flag & 64 != 0, flag & 128 != 0) {
        (true, false) => 1,
        (false, true) => 2,
        _ => 0,
    }
}

/// The C walk of `output_index` over one barcode: does an index part with a file read
/// bytes behind the barcode's NUL (D17 (p))?
fn index_oversteps(fmt: &[u8], bc: &[u8], files: [bool; 2]) -> bool {
    let at = |v: &[u8], i: usize| v.get(i).copied().unwrap_or(0);
    let (mut p, mut c, mut inum, mut past) = (0usize, 0usize, 0usize, false);
    while inum < 2 {
        if p > fmt.len() {
            return false;
        }
        let fc = at(fmt, p);
        p += 1;
        if fc == 0 {
            break;
        }
        let mut len = 0u64;
        if at(fmt, p).is_ascii_digit() {
            while at(fmt, p).is_ascii_digit() {
                len = len
                    .saturating_mul(10)
                    .saturating_add(u64::from(at(fmt, p) - b'0'));
                p += 1;
            }
        } else {
            p += 1;
        }
        if past {
            if fc == b'i' {
                if files[inum] {
                    return true;
                }
                inum += 1;
            }
            continue;
        }
        let mut e = c;
        if len != 0 {
            let mut rem = len;
            while at(bc, e) != 0 && rem != 0 {
                rem -= 1;
                e += 1;
            }
        } else {
            while at(bc, e).is_ascii_alphabetic() {
                e += 1;
            }
        }
        if fc == b'i' {
            inum += 1;
        }
        if len == 0 && e == bc.len() {
            past = true;
        }
        c = e + usize::from(len == 0);
    }
    false
}

fn predict(recs: &[Rec], m: &Model) -> Prediction {
    let mut pr = Prediction::default();
    let mut slot_name: [Option<String>; 4] = Default::default();
    let mut n = 0usize;
    let mut best = [usize::MAX; 3];
    let mut best_rec = [usize::MAX; 3];
    let mut score = [Score::Zero; 3];
    let mut cs: Option<usize> = None;
    let mut group: Option<String> = None;
    for (k, r) in recs.iter().enumerate() {
        slot_name[n] = Some(r.name.clone());
        let s = match fate(r, m) {
            Fate::Filtered | Fate::Discarded => continue,
            Fate::ScRefused => {
                pr.refusal = Some((
                    "d4-no-sc-cigar-past-seq",
                    "its CIGAR covers more bases than SEQ holds",
                ));
                return pr;
            }
            Fate::Kept(s) => s,
        };
        let c_new = cs.and_then(|i| slot_name[i].clone()).as_deref() != Some(r.name.as_str());
        let new = group.as_deref() != Some(r.name.as_str());
        if c_new != new {
            pr.alias = true;
        }
        if new {
            group = Some(r.name.clone());
            cs = Some(n);
            score = [Score::Zero; 3];
            best_rec = [usize::MAX; 3];
        }
        let rp = which_rp(r.flag);
        match less(score[rp], s) {
            Some(true) => {
                if best_rec[rp] != usize::MAX {
                    pr.replaced.push(best_rec[rp]);
                }
                score[rp] = s;
                best[rp] = n;
                best_rec[rp] = k;
                n = (0..4).find(|i| !best.contains(i)).unwrap_or(0);
            }
            Some(false) => {}
            None => {
                pr.refusal = Some((
                    "d4-quality-byte-outside",
                    "a copy without SEQ and without aux data",
                ));
                return pr;
            }
        }
    }
    pr
}

// ---------------------------------------------------------------- generation

const NAMECH: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.";

fn rand_name(r: &mut Rng) -> String {
    match r.below(20) {
        0 => format!(
            "M{}:{}:FC:1:{}:{}:{}#{}",
            r.below(9),
            r.below(99),
            r.below(9999),
            r.below(9999),
            r.below(9999),
            ["ACGT", "0", "NNA"][r.below(3) as usize]
        ),
        1 => (0..(240 + r.below(15)))
            .map(|_| char::from(NAMECH[r.below(52) as usize]))
            .collect(),
        2 => format!("q{}/{}", r.below(99), 1 + r.below(2)),
        _ => (0..(1 + r.below(10)))
            .map(|_| char::from(NAMECH[r.below(NAMECH.len() as u64) as usize]))
            .collect(),
    }
}

fn rand_seq(r: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| match r.below(40) {
            0 => 'N',
            1 => ['R', 'Y', 'K', 'M', '=', 'n', 'a'][r.below(7) as usize],
            _ => char::from(b"ACGT"[r.below(4) as usize]),
        })
        .collect()
}

fn rand_qual(r: &mut Rng, n: usize) -> String {
    (0..n)
        .map(|_| char::from(b'!' + r.below(60) as u8))
        .collect()
}

fn rand_bc(r: &mut Rng) -> String {
    let parts = 1 + r.below(3);
    let mut s = String::new();
    for k in 0..parts {
        if k > 0 {
            s.push(['-', '+', '1', '_'][r.below(4) as usize]);
        }
        for _ in 0..(1 + r.below(8)) {
            s.push(char::from(b"ACGTNacgt"[r.below(9) as usize]));
        }
    }
    if r.chance(5) {
        s.insert(0, '1');
    }
    s
}

/// A CIGAR for a mapped read of `len` query bases (soft clips often at the ends).
fn rand_cigar(r: &mut Rng, len: usize) -> String {
    if len == 0 {
        return format!("{}M", 1 + r.below(9));
    }
    let mut left = len as u64;
    let mut v: Vec<(u64, char)> = Vec::new();
    if left > 2 && r.chance(40) {
        let s = 1 + r.below(left / 2);
        v.push((s, 'S'));
        left -= s;
    }
    if r.chance(10) {
        v.insert(0, (1 + r.below(5), 'H'));
    }
    let mut tail = None;
    if left > 2 && r.chance(40) {
        let s = 1 + r.below(left / 2);
        tail = Some(s);
        left -= s;
    }
    while left > 0 {
        let m = 1 + r.below(left);
        v.push((m, if r.chance(10) { '=' } else { 'M' }));
        left -= m;
        if left > 1 && r.chance(20) {
            let i = 1 + r.below(left - 1);
            v.push((i, 'I'));
            left -= i;
        }
        if r.chance(15) {
            v.push((1 + r.below(4), 'D'));
        }
    }
    if let Some(s) = tail {
        v.push((s, 'S'));
    }
    if r.chance(3) {
        v.push((1 + r.below(3), 'S')); // past SEQ: a CIGAR longer than the read
    }
    v.iter().map(|(n, c)| format!("{n}{c}")).collect()
}

fn rand_tags(r: &mut Rng, seq_len: usize, umi_ok: bool) -> Vec<(String, char, String)> {
    let mut t: Vec<(String, char, String)> = Vec::new();
    let add = |t: &mut Vec<_>, k: &str, ty: char, v: String| t.push((k.to_string(), ty, v));
    if r.chance(50) {
        add(
            &mut t,
            "RG",
            'Z',
            ["g1", "g2"][r.below(2) as usize].to_string(),
        );
    }
    if r.chance(45) {
        let bc = rand_bc(r);
        let ql = if r.chance(75) {
            bc.len()
        } else {
            1 + r.below(6) as usize
        };
        add(&mut t, "BC", 'Z', bc);
        if r.chance(60) {
            add(&mut t, "QT", 'Z', rand_qual(r, ql));
        }
    } else if r.chance(4) {
        add(
            &mut t,
            "BC",
            ['i', 'A'][r.below(2) as usize],
            ["65", "x", "300"][r.below(3) as usize].to_string(),
        );
    }
    if umi_ok && r.chance(35) {
        let k = ["RX", "OX"][r.below(2) as usize];
        add(
            &mut t,
            k,
            'Z',
            format!("{}-{}", rand_seq(r, 3), rand_seq(r, 2).to_lowercase()),
        );
    }
    if r.chance(25) {
        let n = match r.below(4) {
            0 => seq_len + 2,
            1 => seq_len / 2,
            _ => seq_len,
        };
        add(&mut t, "OQ", 'Z', rand_qual(r, n.max(1)));
    }
    if r.chance(40) {
        add(&mut t, "NM", 'i', r.below(4).to_string());
    }
    if r.chance(20) {
        add(
            &mut t,
            "XZ",
            'Z',
            ["v1", "v2", "v3"][r.below(3) as usize].to_string(),
        );
    }
    if r.chance(15) {
        add(
            &mut t,
            "XA",
            'A',
            ["x", "y"][r.below(2) as usize].to_string(),
        );
    }
    if r.chance(10) {
        add(&mut t, "XB", 'B', "c,1,-2".to_string());
    }
    if r.chance(10) {
        add(&mut t, "XF", 'f', "1.5".to_string());
    }
    if r.chance(10) {
        add(&mut t, "s0", 'Z', "old".to_string());
    }
    if r.chance(10) {
        add(&mut t, "MD", 'Z', "10".to_string());
    }
    if r.chance(30) {
        let n = t.len();
        if n > 1 {
            let k = r.below(n as u64) as usize;
            t.swap(0, k);
        }
    }
    t
}

fn rand_rec(r: &mut Rng, name: &str, flag: u16) -> Rec {
    let len = 1 + r.below(24) as usize;
    let mapped = flag & 4 == 0;
    let star = r.chance(10);
    let seq = if star {
        "*".to_string()
    } else {
        rand_seq(r, len)
    };
    let qual = if star || r.chance(15) {
        "*".to_string()
    } else {
        rand_qual(r, len)
    };
    let (rname, pos, cigar) = if mapped {
        (
            ["chr1", "chr2"][r.below(2) as usize].to_string(),
            1 + r.below(900) as u32,
            {
                let ql = if star { r.below(12) as usize } else { len };
                rand_cigar(r, ql)
            },
        )
    } else {
        ("*".to_string(), 0, "*".to_string())
    };
    let mut tags = rand_tags(r, len, true);
    if star && r.chance(30) {
        tags.clear();
    }
    let rec = Rec {
        name: name.to_string(),
        flag,
        rname,
        pos,
        cigar,
        seq,
        qual,
        tags,
    };
    // keep the CIGAR valid for a read with SEQ (else the SAM parser refuses it)
    let ok_len = |x: &Rec| {
        x.seq == "*"
            || x.cigar == "*"
            || x.ops()
                .iter()
                .filter(|o| matches!(o.0, 'M' | 'I' | 'S' | '=' | 'X'))
                .map(|o| o.1)
                .sum::<u64>()
                == x.seq.len() as u64
    };
    if ok_len(&rec) {
        rec
    } else {
        Rec {
            cigar: format!("{}M", rec.seq.len()),
            ..rec
        }
    }
}

fn rand_records(r: &mut Rng) -> Vec<Rec> {
    let mut v = Vec::new();
    let groups = if r.chance(5) { 0 } else { 1 + r.below(30) };
    for _ in 0..groups {
        let name = rand_name(r);
        let mut flags: Vec<u16> = match r.below(20) {
            0..=9 => vec![1 | 64, 1 | 128],
            10..=11 => vec![1 | 64],
            12..=13 => vec![1 | 128],
            14..=16 => vec![0],
            17 => vec![1 | 64 | 128],
            18 => vec![1 | 128, 1 | 64],
            _ => vec![1 | 64, 1 | 128, 0],
        };
        for f in &mut flags {
            if r.chance(30) {
                *f |= 16;
            }
            if r.chance(5) {
                *f |= 512;
            }
            if r.chance(30) {
                *f |= 4;
            }
        }
        if r.chance(15) {
            let k = r.below(flags.len() as u64) as usize;
            flags.insert(k, flags[k] | [256, 2048][r.below(2) as usize]);
        }
        let mut group: Vec<Rec> = flags.iter().map(|&f| rand_rec(r, &name, f)).collect();
        if r.chance(8) {
            // a copy without qualities ahead of one with them (C's choice of copy)
            let k = r.below(group.len() as u64) as usize;
            let mut a = group[k].clone();
            a.qual = "*".to_string();
            if r.chance(30) {
                a.seq = "*".to_string();
                a.cigar = if a.cigar == "*" {
                    a.cigar
                } else {
                    "5M".to_string()
                };
                if r.chance(50) {
                    a.tags.clear();
                }
            }
            group.insert(k, a);
        }
        v.extend(group);
    }
    v
}

fn header(r: &mut Rng) -> String {
    let so = match r.below(10) {
        0 => "coordinate",
        1..=2 => "unsorted",
        _ => "queryname",
    };
    format!(
        "@HD\tVN:1.6\tSO:{so}\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:g1\tSM:s\n@RG\tID:g2\tSM:s\n"
    )
}

fn sam_text(hdr: &str, recs: &[Rec]) -> String {
    let mut s = hdr.to_string();
    for x in recs {
        s.push_str(&x.sam());
        s.push('\n');
    }
    s
}

/// An option set: (arguments, model, facts).
#[derive(Default, Debug, Clone)]
struct Facts {
    /// D17 (f): an output names the input
    same_input: bool,
    /// D17 (q): two handles on one file
    two_handles: bool,
    /// the index format ends in a code without a length (D4 when a barcode is walked)
    fmt_past_end: bool,
    /// no input operand: the port's errno is ENOTTY
    stdin_no_operand: bool,
    threads: bool,
    damaged: bool,
    /// D4: a non-string barcode / quality tag that `-i` reads with `strlen`
    casava_bc: bool,
    /// D4: two copies, one without SEQ and aux data
    qual_outside: bool,
    /// D4: `--no-sc` on a read whose CIGAR covers more bases than SEQ
    sc_past: bool,
    /// a fixed case whose facts make the port refuse it: a run must be a refusal
    must_refuse: bool,
}

/// The files C opens for a set of output options (in its order, deduplicated as C
/// deduplicates them): two of them naming one regular file is D17 (q).
fn two_handles(eff: &BTreeMap<&str, String>) -> bool {
    let get = |k: &str| eff.get(k).cloned();
    let mut opened: Vec<String> = Vec::new();
    if let Some(s) = get("-s") {
        opened.push(s);
    }
    let fnr = [get("-0"), get("-1"), get("-2")];
    for i in 0..3 {
        if let Some(n) = &fnr[i]
            && !(0..i).any(|j| fnr[j].as_ref() == Some(n))
        {
            opened.push(n.clone());
        }
    }
    let fpi = [get("--i1"), get("--i2")];
    for i in 0..2 {
        if let Some(n) = &fpi[i]
            && !fnr.iter().any(|x| x.as_ref() == Some(n))
            && !(0..i).any(|j| fpi[j].as_ref() == Some(n))
        {
            opened.push(n.clone());
        }
    }
    let norm = |n: &str| n.trim_start_matches("./").to_string();
    for a in 0..opened.len() {
        for b in a + 1..opened.len() {
            if opened[a] != "NUL" && opened[a] != "-" && norm(&opened[a]) == norm(&opened[b]) {
                return true;
            }
        }
    }
    false
}

fn rand_args(r: &mut Rng, input: &str, f: &mut Facts) -> (Vec<String>, Model) {
    let mut a: Vec<String> = Vec::new();
    let mut m = Model {
        flag_off: 0x900,
        bc_tag: "BC".to_string(),
        qt_tag: "QT".to_string(),
        ..Model::default()
    };
    let cmd = match r.below(10) {
        0..=6 => "fastq",
        7..=8 => "fasta",
        _ => "bam2fq",
    };
    a.push(cmd.to_string());
    let push = |a: &mut Vec<String>, x: &[&str]| a.extend(x.iter().map(|s| (*s).to_string()));
    // outputs (the effective name of each slot, `-o` being `-1` and `-2`)
    let names = [
        "r0.fq",
        "r1.fq",
        "r2.fq",
        "s.fq",
        "o.fq",
        "r1.fq.gz",
        "s.fq.bgzf",
        "x.fq",
    ];
    let mut eff: BTreeMap<&str, String> = BTreeMap::new();
    for opt in ["-0", "-1", "-2", "-s", "-o"] {
        if r.chance(25) {
            let n = if opt == "-0" && r.chance(30) {
                "NUL".to_string()
            } else if r.chance(5) {
                format!("./{}", names[r.below(names.len() as u64) as usize])
            } else {
                names[r.below(names.len() as u64) as usize].to_string()
            };
            push(&mut a, &[opt, &n]);
            if opt == "-o" {
                eff.insert("-1", n.clone());
                eff.insert("-2", n);
            } else {
                eff.insert(opt, n);
            }
        }
    }
    if input == "in.sam" && r.chance(3) {
        push(&mut a, &["-1", input]);
        eff.insert("-1", input.to_string());
        f.same_input = true;
    }
    // index
    if r.chance(30) {
        let fmt = [
            "i*i*", "n*i*", "i*", "i4i4", "n2i3", "i8n1i8", "i*n*i*", "i0i*", "n1i*", "i3",
        ][r.below(10) as usize];
        push(&mut a, &["--index-format", fmt]);
        m.index_format = Some(fmt.to_string());
        if r.chance(70) {
            let n = ["i1.fq", "i1.fq.gz", "r1.fq"][r.below(3) as usize];
            push(&mut a, &["--i1", n]);
            eff.insert("--i1", n.into());
            m.index_files[0] = true;
            if r.chance(50) {
                let n = ["i2.fq", "i1.fq"][r.below(2) as usize];
                push(&mut a, &["--i2", n]);
                eff.insert("--i2", n.into());
                m.index_files[1] = true;
            }
        }
        if r.chance(30) {
            push(&mut a, &["-i"]);
            m.illumina = true;
        }
    } else if r.chance(3) {
        push(&mut a, &["-i"]);
    }
    if r.chance(10) {
        let bt = ["XZ", "BC", "B"][r.below(3) as usize];
        push(&mut a, &["--barcode-tag", bt]);
        m.bc_tag = bt.to_string();
    }
    if r.chance(8) {
        push(&mut a, &["--quality-tag", "OQ"]);
        m.qt_tag = "OQ".to_string();
    }
    for (o, p) in [("-n", 15), ("-N", 15), ("-t", 15), ("-O", 15), ("-U", 15)] {
        if r.chance(p) {
            push(&mut a, &[o]);
            if o == "-O" {
                m.use_oq = true;
            }
        }
    }
    if r.chance(10) {
        push(
            &mut a,
            &[
                "--UMI-tag",
                ["RX", "OX,RX", "", "R", "1a", "RX,"][r.below(6) as usize],
            ],
        );
    }
    if r.chance(25) {
        let t = ["RG,BC", "*", "", "NM,XA,XB,XF", "1", "RGX", "MD,s0", "R"][r.below(8) as usize];
        push(&mut a, &["-T", t]);
    }
    if r.chance(10) {
        let v = ["0", "40", "93", "94", "-1", "x"][r.below(6) as usize];
        push(&mut a, &["-v", v]);
    }
    if r.chance(10) {
        let v = ["0", "9", "12", "-3", "257", "x"][r.below(6) as usize];
        push(&mut a, &["-c", v]);
    }
    if r.chance(15) {
        match r.below(5) {
            0 => {
                push(&mut a, &["-d", "XZ:v1"]);
                m.filter_tag = Some("XZ".into());
                m.filter_vals = Some(vec!["v1".into()]);
            }
            1 => {
                push(&mut a, &["-d", "NM:1", "-d", "NM:2"]);
                m.filter_tag = Some("NM".into());
                m.filter_vals = Some(vec!["1".into(), "2".into()]);
            }
            2 => {
                push(&mut a, &["-d", "XA"]);
                m.filter_tag = Some("XA".into());
            }
            3 => {
                push(&mut a, &["-D", "XZ:vals.txt"]);
                m.filter_tag = Some("XZ".into());
                m.filter_vals = Some(vec!["v2".into(), "v3".into(), String::new()]);
            }
            _ => push(
                &mut a,
                &[
                    "-d",
                    ["N", "NM-1", "XZ:v1"][r.below(3) as usize],
                    "-d",
                    "XA:x",
                ],
            ),
        }
    }
    let flagv = |r: &mut Rng| {
        [
            "0", "0x900", "0x800", "256", "1", "0x40", "4", "0x10", "bogus",
        ][r.below(9) as usize]
    };
    for (o, p) in [("-f", 8), ("-F", 15), ("-G", 8), ("--rf", 8)] {
        if r.chance(p) {
            let v = flagv(r);
            push(&mut a, &[o, v]);
            if let Ok(x) = i32::from_str_radix(
                v.trim_start_matches("0x"),
                if v.starts_with("0x") { 16 } else { 10 },
            ) {
                match o {
                    "-f" => m.flag_on |= x,
                    "-F" => m.flag_off = x,
                    "-G" => m.flag_alloff |= x,
                    _ => m.flag_anyon |= x,
                }
            }
        }
    }
    if r.chance(20) {
        push(&mut a, &["--no-sc"]);
        m.no_sc = true;
        if r.chance(30) {
            push(&mut a, &["--no-sc-bkp"]);
        }
        if r.chance(30) {
            push(
                &mut a,
                &["--sc-aux", ["s1", "s0", "bad"][r.below(3) as usize]],
            );
        }
    }
    if r.chance(15) {
        push(&mut a, &["-@", "2"]);
        f.threads = true;
    }
    if r.chance(3) {
        push(&mut a, &["--bogus"]);
    }
    if r.chance(3) {
        push(&mut a, &["-x"]);
    }
    // D17 (q): two names of one file that C opens through two handles
    f.two_handles = two_handles(&eff);
    (a, m)
}

// ---------------------------------------------------------------- the case runner

type Files = BTreeMap<String, Vec<u8>>;

/// A run with a time limit: `None` when the program had to be ended. The Windows reference
/// can hang when it exits early with a thread pool (`-@`) alive (seen on a truncated BAM:
/// five runs of six hung), so no run may wait for ever.
fn run_timed(exe: &Path, dir: &Path, args: &[String], stdin: Option<(&Path, bool)>) -> Option<Out> {
    let once = |args: &[&str], t| run_timed_once(exe, dir, args, stdin, t);
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    threads::twice(exe, Some(dir), &a, &once)
}

fn run_timed_once(
    exe: &Path,
    dir: &Path,
    args: &[&str],
    stdin: Option<(&Path, bool)>,
    threads: Option<u32>,
) -> Option<Out> {
    use std::process::{Command, Stdio};
    let mut c = Command::new(exe);
    threads::set(&mut c, threads);
    c.args(args)
        .current_dir(dir)
        .env_remove("POSIXLY_CORRECT")
        .env_remove("COLUMNS")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut feed = None;
    match stdin {
        Some((f, true)) => {
            c.stdin(Stdio::piped());
            feed = Some(std::fs::read(f).expect("stdin file"));
        }
        Some((f, false)) => {
            c.stdin(std::fs::File::open(f).expect("stdin file"));
        }
        None => {
            c.stdin(Stdio::null());
        }
    }
    let mut child = c.spawn().expect("spawn");
    let w = feed.and_then(|d| {
        let mut p = child.stdin.take()?;
        Some(std::thread::spawn(move || {
            use std::io::Write;
            let _ = p.write_all(&d);
        }))
    });
    let mut so = child.stdout.take().expect("stdout");
    let mut se = child.stderr.take().expect("stderr");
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
    let start = std::time::Instant::now();
    let status = loop {
        if let Ok(Some(s)) = child.try_wait() {
            break Some(s);
        }
        if start.elapsed() > std::time::Duration::from_secs(60) {
            let _ = child.kill();
            let _ = child.wait();
            break None;
        }
        std::thread::sleep(std::time::Duration::from_millis(5));
    };
    let out = to.join().unwrap_or_default();
    let err = te.join().unwrap_or_default();
    if let Some(w) = w {
        let _ = w.join();
    }
    status.map(|s| (s.code().unwrap_or(-1), out, err))
}

/// One program's run in a fresh copy of the case folder: its result and the files it made.
/// A run that hung is exit status -2 with the stderr line `TIME LIMIT`.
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
    let st = stdin.map(|(n, p)| (dir.join(n), p));
    let o = run_timed(exe, dir, args, st.as_ref().map(|(p, b)| (p.as_path(), *b))).unwrap_or((
        -2,
        Vec::new(),
        b"TIME LIMIT\n".to_vec(),
    ));
    let mut files = Files::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let n = e.file_name().to_string_lossy().into_owned();
        if inputs.iter().any(|(i, _)| *i == n) || !e.path().is_file() {
            continue;
        }
        files.insert(n, std::fs::read(e.path()).unwrap_or_default());
    }
    (o, files)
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

/// The comparison of two runs; `Err` names the first difference.
fn same(r: &(Out, Files), o: &(Out, Files), args: &[String], c: &mut Check) -> Result<(), String> {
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
    if rout != oout {
        return Err(format!(
            "stdout differs\n--- ref\n{}\n--- ours\n{}",
            String::from_utf8_lossy(rout),
            String::from_utf8_lossy(oout)
        ));
    }
    let rerr = crlf_to_lf(rerr);
    if let Err(e) = compare_stderr(&rerr, oerr, &a, long_options) {
        // D5: isatty's ENOTTY (Linux) where the Windows reference has no errno
        let o2 = String::from_utf8_lossy(oerr).replace(": Inappropriate ioctl for device", "");
        if o2.len() != oerr.len() && compare_stderr(&rerr, o2.as_bytes(), &a, long_options).is_ok()
        {
            c.hit("win32-isatty-errno");
        } else {
            return Err(e);
        }
    }
    let rk: Vec<&String> = rf.keys().collect();
    let ok: Vec<&String> = of.keys().collect();
    if rk != ok {
        return Err(format!("output files {rk:?} vs {ok:?}"));
    }
    for (n, rd) in rf {
        let gz = |v: &[u8]| v.starts_with(&[0x1f, 0x8b]);
        if gz(rd) != gz(&of[n]) {
            return Err(format!("file {n}: BGZF in one run only"));
        }
        let (ri, oi) = (inflate_bgzf(rd), inflate_bgzf(&of[n]));
        if ri == oi {
            if rd.starts_with(&[0x1f, 0x8b]) {
                // the compressed bytes are the reference's too (ledger D1
                // ended for libdeflate outputs)
                if *rd != of[n] {
                    return Err(format!("file {n}: same content, BGZF bytes differ"));
                }
                c.hit("bgzf-output-compared");
            }
            continue;
        }
        // D1: a failed run leaves its BGZF outputs where the compressed bytes cut them
        if *rc != 0 && rd.starts_with(&[0x1f, 0x8b]) && (ri.starts_with(&oi) || oi.starts_with(&ri))
        {
            c.hit("d1-unflushed-bgzf");
            continue;
        }
        return Err(format!(
            "file {n} differs\n--- ref\n{}\n--- ours\n{}",
            String::from_utf8_lossy(&ri),
            String::from_utf8_lossy(&oi)
        ));
    }
    Ok(())
}

/// One case. `recs` is the input as records (`None` for a damaged input the model cannot
/// read); `inputs` the files of the case folder.
fn case(
    c: &mut Check,
    base: &Path,
    inputs: &[(String, Vec<u8>)],
    args: &[String],
    stdin: Option<(&str, bool)>,
    model: Option<(&str, &[Rec], &Model)>,
    f: &Facts,
) {
    let ours = c.ours.clone();
    let reference = c.reference.clone();
    let o = run_side(&ours, &base.join("o"), inputs, args, stdin);
    let fail = |c: &mut Check, m: String| {
        kept(base);
        c.fail(format!("{args:?}: {m}"));
    };
    let oerr = String::from_utf8_lossy(&o.0.2).into_owned();
    // D17 (f): the reference is not run (it truncates its input)
    if oerr.contains("is the same file as the input") {
        if f.same_input && o.0.0 == 1 {
            c.hit("d17-output-is-an-input");
        } else {
            fail(
                c,
                format!("unexplained refusal of an output that is the input\n{oerr}"),
            );
        }
        return;
    }
    if oerr.contains("are the same file (samtools 1.25 writes them through two handles") {
        if f.two_handles && o.0.0 == 1 {
            c.hit("d17-two-handles-one-file");
        } else {
            fail(c, format!("unexplained refusal of two handles\n{oerr}"));
        }
        return;
    }
    let pred = model.map(|(_, recs, m)| predict(recs, m));
    let said = |s: &str| {
        pred.as_ref()
            .is_some_and(|p| p.refusal.is_some_and(|x| x.0 == s))
    };
    let casava_fact = f.casava_bc
        || f.damaged
        || model.is_some_and(|(_, recs, m)| {
            recs.iter().any(|x| {
                x.tags
                    .iter()
                    .any(|t| t.1 != 'Z' && (t.0 == m.bc_tag || t.0 == m.qt_tag))
            })
        });
    // D4 refusals
    for (stage, text, fact) in [
        (
            "d4-no-sc-cigar-past-seq",
            "its CIGAR covers more bases than SEQ holds",
            f.sc_past || said("d4-no-sc-cigar-past-seq"),
        ),
        (
            "d4-quality-byte-outside",
            "a copy without SEQ and without aux data",
            f.qual_outside || said("d4-quality-byte-outside"),
        ),
        (
            "d4-casava-barcode-past-record",
            "no NUL byte follows",
            casava_fact,
        ),
        (
            "d4-index-format-past-end",
            "the --index-format ends in a code",
            f.fmt_past_end,
        ),
    ] {
        if oerr.contains(text) {
            if fact && o.0.0 == 1 {
                c.hit(stage);
            } else {
                fail(c, format!("unexplained refusal {stage}\n{oerr}"));
            }
            return;
        }
    }
    if let Some(p) = &pred
        && let Some((stage, _)) = p.refusal
        && o.0.0 == 0
        && oerr.contains("[M::bam2fq_mainloop]")
        && !f.damaged
    {
        fail(
            c,
            format!("the model expects the refusal {stage}; the port ran\n{oerr}"),
        );
        return;
    }
    if f.must_refuse {
        fail(
            c,
            format!("the case's facts call for a refusal; the port ran\n{oerr}"),
        );
        return;
    }
    // D17 (o): compare with the reference's run on the input without the replaced copies
    if let Some(p) = &pred
        && p.alias
        && let Some((hdr, recs, m)) = model
    {
        let removed = oracle_removed(recs, m);
        let keep: Vec<Rec> = recs
            .iter()
            .enumerate()
            .filter(|(k, _)| !removed.contains(k))
            .map(|(_, x)| x.clone())
            .collect();
        let sam = sam_text(hdr, &keep);
        let mut ins: Vec<(String, Vec<u8>)> = inputs.to_vec();
        for (n, d) in &mut ins {
            if n == "in.sam" {
                *d = sam.clone().into_bytes();
            }
        }
        if ins.iter().any(|(n, _)| n == "in.bam") {
            let d = base.join("mk");
            let _ = std::fs::remove_dir_all(&d);
            std::fs::create_dir_all(&d).expect("mk");
            std::fs::write(d.join("in.sam"), &sam).expect("sam");
            c.make(&d, &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]);
            let bam = std::fs::read(d.join("in.bam")).expect("bam");
            for (n, dd) in &mut ins {
                if n == "in.bam" {
                    dd.clone_from(&bam);
                }
            }
        }
        let args1 = without_threads(args);
        let mut r = run_side(&reference, &base.join("r"), &ins, &args1, stdin);
        let m = model.map(|x| x.2).cloned().unwrap_or_default();
        // the copies taken out that the port reads before the oracle's run stops: those in
        // front of the oracle's last counted record
        // A run that stops before the end stops at the flush that the first read of a
        // group starts; in the port's input that read may be a copy the oracle lacks.
        let added = |n_o: usize| -> usize {
            let counted: Vec<usize> = (0..recs.len())
                .filter(|&k| matches!(fate(&recs[k], &m), Fate::Kept(_)))
                .collect();
            let in_oracle: Vec<usize> = counted
                .iter()
                .copied()
                .filter(|k| !removed.contains(k))
                .collect();
            if n_o >= in_oracle.len() {
                return removed.len();
            }
            if n_o == 0 {
                return 0;
            }
            let x = in_oracle[n_o - 1];
            let mut pos = counted.iter().position(|&k| k == x).unwrap_or(0);
            while pos > 0 && recs[counted[pos - 1]].name == recs[x].name {
                pos -= 1;
            }
            let start = counted[pos];
            removed.iter().filter(|&&i| i < start).count()
        };
        let e = String::from_utf8_lossy(&r.0.2).into_owned();
        let e = e
            .lines()
            .map(
                |l| match l.strip_prefix("[M::bam2fq_mainloop] processed ") {
                    Some(x) => {
                        let n: usize = x.trim_end_matches(" reads").parse().unwrap_or(0);
                        format!("[M::bam2fq_mainloop] processed {} reads", n + added(n))
                    }
                    None => l.to_string(),
                },
            )
            .fold(String::new(), |mut s, l| {
                s.push_str(&l);
                s.push('\n');
                s
            });
        r.0.2 = e.into_bytes();
        match same(&r, &o, args, c) {
            Ok(()) => c.hit("d17-current-name-reused"),
            Err(m) => fail(c, format!("D17 (o) oracle: {m}")),
        }
        return;
    }
    let r = run_side(&reference, &base.join("r"), inputs, args, stdin);
    match same(&r, &o, args, c) {
        Ok(()) => {
            c.hit("same");
            if o.0.0 == 0 {
                c.hit("ran-to-the-end");
            }
        }
        Err(m) => {
            if f.threads {
                let r1 = run_side(
                    &reference,
                    &base.join("r1"),
                    inputs,
                    &without_threads(args),
                    stdin,
                );
                if same(&r1, &o, args, c).is_ok() {
                    c.hit(if r.0.0 == -2 {
                        "threads-reference-hung"
                    } else {
                        "threads-change-reference"
                    });
                    return;
                }
            }
            fail(c, m);
        }
    }
}

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir()
        .expect("tmp")
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fastq_matches_the_reference() {
    let mut c = Check::new();
    let seed = seed();
    let mut r = Rng(seed);
    let iters = iters();
    let dir = tmpdir("p6a_");
    let mut expected: BTreeMap<&'static str, u64> = BTreeMap::new();
    for it in 0..iters {
        let base = dir.path().join(format!("c{it}"));
        std::fs::create_dir_all(&base).expect("case");
        let hdr = header(&mut r);
        let mut recs = rand_records(&mut r);
        let mut f = Facts::default();
        // the input: SAM, BAM, damaged; then how it is given (operand, pipe, redirected)
        let kind = r.below(12);
        let input = if kind >= 5 { "in.bam" } else { "in.sam" };
        let how = r.below(10);
        let operand = match how {
            0 => "-",
            1 => "",
            _ => input,
        };
        let (mut args, model) = rand_args(&mut r, operand, &mut f);
        // D17 (p) stays out of the random runs (fixed edge cases cover it): a barcode
        // that the C walk would read past is given more separators, or dropped
        if model.index_files.iter().any(|&x| x) {
            let fmt = model.index_format.clone().unwrap_or_else(|| "i*i*".into());
            for x in &mut recs {
                if let Some(t) = x
                    .tags
                    .iter_mut()
                    .find(|t| t.0 == model.bc_tag && t.1 == 'Z')
                {
                    let mut tries = 0;
                    while index_oversteps(fmt.as_bytes(), t.2.as_bytes(), model.index_files)
                        && tries < 4
                    {
                        t.2.push('-');
                        tries += 1;
                    }
                }
                let bad = x.tags.iter().any(|t| {
                    t.0 == model.bc_tag
                        && t.1 == 'Z'
                        && index_oversteps(fmt.as_bytes(), t.2.as_bytes(), model.index_files)
                });
                if bad {
                    x.tags.retain(|t| t.0 != model.bc_tag);
                }
            }
        }
        let sam = sam_text(&hdr, &recs);
        let mut inputs: Vec<(String, Vec<u8>)> = vec![
            ("in.sam".into(), sam.clone().into_bytes()),
            ("vals.txt".into(), b"v2\nv3\r\n\n".to_vec()),
        ];
        let alias = predict(&recs, &model).alias;
        let mut stdin: Option<(&str, bool)> = None;
        if kind >= 5 {
            std::fs::write(base.join("in.sam"), &sam).expect("sam");
            c.make(&base, &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]);
            let mut bam = std::fs::read(base.join("in.bam")).expect("bam");
            if kind == 11 && bam.len() > 40 && !alias {
                let cut = 30 + r.below(bam.len() as u64 - 30) as usize;
                bam.truncate(cut);
                f.damaged = true;
            }
            inputs.push(("in.bam".into(), bam));
        }
        if kind == 4 && !alias {
            let mut s = sam.clone();
            s.push_str("bad\tline\n");
            inputs[0].1 = s.into_bytes();
            f.damaged = true;
        }
        match how {
            0 => {
                stdin = Some((input, true));
                args.push("-".into());
            }
            1 => {
                stdin = Some((input, r.chance(50)));
                f.stdin_no_operand = true;
            }
            _ => args.push(input.to_string()),
        }
        if r.chance(2) {
            args.push("extra.sam".into());
        }
        // the model also reads a damaged input: its refusal facts hold for the records
        // before the damage (an input that C's reused name buffer would mix up is not
        // damaged: the oracle of D17 (o) needs the whole input)
        let m = Some((hdr.as_str(), recs.as_slice(), &model));
        let pr = m.map(|(_, recs, m)| predict(recs, m));
        if pr.as_ref().is_some_and(|p| p.alias) {
            *expected.entry("d17-current-name-reused").or_insert(0) += 1;
        }
        let n0 = c.fails.len();
        case(&mut c, &base, &inputs, &args, stdin, m, &f);
        if c.fails.len() == n0 {
            let _ = std::fs::remove_dir_all(&base);
        }
    }
    let mins: Vec<(&str, u64)> = vec![
        ("ran-to-the-end", by_chance(iters * 2 / 5)),
        ("bgzf-output-compared", by_chance(iters / 10)),
        (
            "d17-current-name-reused",
            by_chance(
                expected
                    .get("d17-current-name-reused")
                    .copied()
                    .unwrap_or(0)
                    / 2,
            ),
        ),
    ];
    c.finish("fastq", seed, &mins);
}

/// The fixed edge cases: `tests/data/fastq6a_edge_cases.txt`.
#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn fastq6a_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/fastq6a_edge_cases.txt");
    let text = std::fs::read_to_string(data).expect("edge cases");
    let dir = tmpdir("p6a_edge_");
    let d = dir.path();
    let mk = d.join("mk");
    std::fs::create_dir_all(&mk).expect("mk");
    // the fixtures: "=== NAME" then its lines (\t for a tab); a .sam also as .bam
    let mut inputs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cur: Option<(String, String)> = None;
    let mut cases: Vec<String> = Vec::new();
    for l in text.lines() {
        if let Some(n) = l.strip_prefix("=== ") {
            if let Some(x) = cur.take() {
                inputs.push((x.0, x.1.into_bytes()));
            }
            cur = Some((n.to_string(), String::new()));
        } else if let Some((_, t)) = &mut cur {
            t.push_str(&l.replace("\\t", "\t").replace("\\L252", &"L".repeat(252)));
            t.push('\n');
        } else if !l.starts_with('#') && !l.trim().is_empty() {
            cases.push(l.to_string());
        }
    }
    if let Some(x) = cur.take() {
        inputs.push((x.0, x.1.into_bytes()));
    }
    let sams: Vec<(String, Vec<u8>)> = inputs
        .iter()
        .filter(|(n, _)| n.ends_with(".sam"))
        .cloned()
        .collect();
    for (n, t) in sams {
        std::fs::write(mk.join(&n), &t).expect("fixture");
        let stem = n.trim_end_matches(".sam");
        let o = run_in(
            &c.reference,
            &mk,
            &["view", "-b", "--no-PG", "-o", &format!("{stem}.bam"), &n],
            None,
        );
        if o.0 == 0 {
            inputs.push((
                format!("{stem}.bam"),
                std::fs::read(mk.join(format!("{stem}.bam"))).expect("bam"),
            ));
        }
    }
    // damaged BAM fixtures: cut copies of one BAM
    if let Some((_, b)) = inputs.iter().find(|(n, _)| n == "pairs.bam").cloned() {
        inputs.push(("cut.bam".into(), b[..b.len() * 2 / 3].to_vec()));
        inputs.push(("noeof.bam".into(), b[..b.len() - 28].to_vec()));
    }
    let mut n = 0;
    for (k, l) in cases.iter().enumerate() {
        let (main, oracle) = match l.split_once(" == ") {
            Some((a, b)) => (a, Some(b)),
            None => (l.as_str(), None),
        };
        let mut w: Vec<&str> = main.split(' ').collect();
        let facts = w.remove(0);
        let mut f = Facts::default();
        let mut long = false;
        for x in facts.split(',') {
            match x {
                "-" => {}
                "long" => long = true,
                "same" => f.same_input = true,
                "two" => f.two_handles = true,
                "fmtend" => f.fmt_past_end = true,
                "dmg" => f.damaged = true,
                "thr" => f.threads = true,
                "casava" => f.casava_bc = true,
                "noqual" => f.qual_outside = true,
                "scpast" => f.sc_past = true,
                other => panic!("unknown fact {other}"),
            }
        }
        f.must_refuse = f.same_input
            || f.two_handles
            || f.fmt_past_end
            || f.casava_bc
            || f.qual_outside
            || f.sc_past;
        let mut stdin: Option<(&str, bool)> = None;
        if let Some(x) = w.first().and_then(|a| a.strip_prefix('<')) {
            stdin = Some((x, false));
            w.remove(0);
        } else if let Some(x) = w.first().and_then(|a| a.strip_prefix('|')) {
            stdin = Some((x, true));
            w.remove(0);
        }
        let args: Vec<String> = w.iter().map(|s| s.replace("''", "")).collect();
        let base = d.join(format!("e{k}"));
        // D5 (e): the model build of the Windows reference's 32-bit `long` is compared with
        // the reference as it is; the default build with its run of the Linux value
        let oracle = oracle.filter(|_| !(long && cfg!(feature = "model-win32-long")));
        if let Some(or) = oracle {
            // D17 (p) and friends: the port's run against the reference's run of ORACLE
            let ow: Vec<String> = or.split(' ').map(|s| s.replace("''", "")).collect();
            let o = run_side(&c.ours.clone(), &base.join("o"), &inputs, &args, stdin);
            let r = run_side(&c.reference.clone(), &base.join("r"), &inputs, &ow, stdin);
            match same(&r, &o, &args, &mut c) {
                Ok(()) => c.hit("oracle-same"),
                Err(m) => {
                    kept(&base);
                    c.fail(format!("{l}: {m}"));
                }
            }
        } else {
            case(&mut c, &base, &inputs, &args, stdin, None, &f);
        }
        n += 1;
    }
    println!("{n} edge cases");
    c.finish("fastq6a edge cases", 0, &[("same", 40), ("oracle-same", 3)]);
}

#[test]
fn the_index_walk_model_finds_the_step_past_the_barcode() {
    // i*i*: one part, a second index file: C reads what follows the NUL
    assert!(index_oversteps(b"i*i*", b"ACGT", [true, true]));
    assert!(!index_oversteps(b"i*i*", b"ACGT", [true, false]));
    assert!(!index_oversteps(b"i*i*", b"AC-GT", [true, true]));
    assert!(!index_oversteps(b"i4i4", b"AC", [true, true]));
    assert!(index_oversteps(b"n*i*", b"ACGT", [true, false]));
}

#[test]
fn the_slot_model_sees_the_reused_name_buffer() {
    let rec = |n: &str, f: u16, q: &str| Rec {
        name: n.into(),
        flag: f,
        rname: "*".into(),
        pos: 0,
        cigar: "*".into(),
        seq: "ACG".into(),
        qual: q.into(),
        tags: vec![],
    };
    let m = Model {
        flag_off: 0x900,
        ..Model::default()
    };
    // a: READ1 without qualities, then with them (slot 0 freed), b reuses slot 0
    let v = [rec("a", 65, "*"), rec("a", 65, "III"), rec("b", 65, "III")];
    let p = predict(&v, &m);
    assert!(p.alias);
    assert_eq!(p.replaced, vec![0]);
    assert_eq!(oracle_records(&v, &m).len(), 2);
    // two copies without qualities: dropping the replaced first one makes the second one first,
    // and the copy with qualities replaces it too; the oracle drops both
    let v = [
        rec("a", 65, "*"),
        rec("a", 65, "*"),
        rec("a", 65, "III"),
        rec("b", 65, "III"),
    ];
    assert_eq!(predict(&v, &m).replaced, vec![0]);
    assert_eq!(oracle_removed(&v, &m), vec![0, 1]);
    let o = oracle_records(&v, &m);
    assert_eq!(o.len(), 2);
    assert_eq!(o[0].qual, "III");
    assert!(!predict(&o, &m).alias);
    let v = [
        rec("a", 65, "III"),
        rec("a", 65, "III"),
        rec("b", 65, "III"),
    ];
    assert!(!predict(&v, &m).alias);
}
