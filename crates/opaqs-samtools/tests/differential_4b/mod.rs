//! Phase 4b of the differential: `targetcut`, `phase` and `consensus` against the reference
//! binary, through the built EXE (a module of `differential_pileup.rs`, whose harness it
//! uses). Inputs are made by the reference where samtools makes them. Named mappings:
//! * `d4-outside-record` (in `case`): a SEQ-`*` read where C reads outside the record;
//! * `d17-phase-tail-kept`: `phase -b` writes the reads that C never dumps (those after its
//!   last phase set, all of them without a het site); the reference's records are a prefix
//!   of ours in each of the three files and ours hold every read that passed the filter;
//! * `win32-text-mode-output-file` (in `case`): `consensus -o` (D5);
//! * `d4-past-reference-end`, `d4-no-reference-base`, `d4-phase-block-length` (in `case`):
//!   the refusals where C reads a reference past its end, computes BAQ from memory it never
//!   set, or shifts by `phase -k` beyond the width of the number (D4, proposed).
use super::*;

// ---------------------------------------------------------------- BAM files of phase -b

/// The decompressed BGZF data (plain data is returned as it is: SAM output).
fn inflate(v: &[u8]) -> Vec<u8> {
    use std::io::Read as _;
    if v.starts_with(&[0x1f, 0x8b]) {
        let mut o = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(v).read_to_end(&mut o);
        o
    } else {
        v.to_vec()
    }
}

/// (header with its `@PG` lines removed, records) of a decompressed BAM or a SAM text.
fn bam_split(v: &[u8]) -> Option<(Vec<u8>, Vec<Vec<u8>>)> {
    let drop_pg = |t: &[u8]| -> Vec<u8> {
        t.split_inclusive(|&c| c == b'\n')
            .filter(|l| !l.starts_with(b"@PG"))
            .flat_map(|l| l.iter().copied())
            .collect()
    };
    if !v.starts_with(b"BAM\x01") {
        // SAM text
        let v = crlf_to_lf(v);
        let (h, r): (Vec<&[u8]>, Vec<&[u8]>) = v
            .split_inclusive(|&c| c == b'\n')
            .partition(|l| l.starts_with(b"@"));
        let head: Vec<u8> = h.iter().flat_map(|l| l.iter().copied()).collect();
        return Some((drop_pg(&head), r.iter().map(|l| l.to_vec()).collect()));
    }
    let u32_at = |o: usize| -> Option<usize> {
        let b = v.get(o..o + 4)?;
        Some(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
    };
    let l_text = u32_at(4)?;
    let text = v.get(8..8 + l_text)?;
    let mut o = 8 + l_text;
    let n_ref = u32_at(o)?;
    let refs_start = o;
    o += 4;
    for _ in 0..n_ref {
        let l = u32_at(o)?;
        o += 4 + l + 4;
    }
    let mut head = drop_pg(text);
    head.extend_from_slice(v.get(refs_start..o)?);
    let mut recs = Vec::new();
    while o < v.len() {
        let bs = u32_at(o)?;
        recs.push(v.get(o..o + 4 + bs)?.to_vec());
        o += 4 + bs;
    }
    Some((head, recs))
}

/// The three output files of `phase -b PREFIX` (read, then removed).
fn phase_outputs(dir: &Path, prefix: &str) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::new();
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let n = e.file_name().to_string_lossy().into_owned();
        if n.starts_with(&format!("{prefix}.")) && e.path().is_file() {
            m.insert(n, std::fs::read(e.path()).unwrap_or_default());
            let _ = std::fs::remove_file(e.path());
        }
    }
    m
}

/// One `phase` case: stdout, stderr and exit status compared as `case` does, the `-b`
/// files as their records (header compared without `@PG`, ledger D2).
fn phase_case(c: &mut Check, dir: &Path, args: &[&str], prefix: Option<&str>, n_kept: usize) {
    let r = run_in(&c.reference.clone(), dir, args, None);
    if r.0 == 0 && r.1.windows(3).any(|w| w == b"\nPS") {
        c.hit("phase-ref-phase-sets");
    }
    let rf = prefix.map(|p| phase_outputs(dir, p)).unwrap_or_default();
    let o = run_in(&c.ours.clone(), dir, args, None);
    let of = prefix.map(|p| phase_outputs(dir, p)).unwrap_or_default();
    let mut why = String::new();
    if r.0 != o.0 {
        why.push_str(&format!("exit ref {} ours {}\n", r.0, o.0));
    }
    if r.1 != o.1 {
        let (a, b) = (lines(&r.1), lines(&o.1));
        let k = a
            .iter()
            .zip(&b)
            .position(|(x, y)| x != y)
            .unwrap_or(a.len().min(b.len()));
        why.push_str(&format!(
            "stdout differs at line {} (ref {} lines, ours {})\n ref : {}\n ours: {}\n",
            k + 1,
            a.len(),
            b.len(),
            String::from_utf8_lossy(a.get(k).copied().unwrap_or(b"")),
            String::from_utf8_lossy(b.get(k).copied().unwrap_or(b""))
        ));
    }
    if let Err(e) = compare_stderr(&crlf_to_lf(&r.2), &o.2, args) {
        why.push_str(&e);
    }
    let keys: std::collections::BTreeSet<&String> = rf.keys().chain(of.keys()).collect();
    if keys.len() != rf.len() || keys.len() != of.len() {
        why.push_str(&format!(
            "output files differ: ref {:?} ours {:?}\n",
            rf.keys().collect::<Vec<_>>(),
            of.keys().collect::<Vec<_>>()
        ));
    } else if !keys.is_empty() {
        let mut same = true;
        let mut prefix_ok = true;
        let mut n_ours = 0;
        for k in &keys {
            let a = bam_split(&inflate(&rf[*k]));
            let b = bam_split(&inflate(&of[*k]));
            let (Some((ha, ra)), Some((hb, rb))) = (a, b) else {
                why.push_str(&format!("{k}: not a BAM/SAM file\n"));
                same = false;
                prefix_ok = false;
                continue;
            };
            n_ours += rb.len();
            if ha != hb {
                why.push_str(&format!("{k}: header differs\n"));
                prefix_ok = false;
            }
            if ra != rb {
                same = false;
                if ra.len() > rb.len() || ra[..] != rb[..ra.len()] {
                    prefix_ok = false;
                }
            }
        }
        if same {
            c.hit("phase-outputs-same");
        } else if prefix_ok && n_ours == n_kept && r.0 == 0 && o.0 == 0 {
            c.hit("d17-phase-tail-kept");
        } else {
            why.push_str(&format!(
                "output records differ (ours hold {n_ours}, {n_kept} passed the filter)\n"
            ));
        }
    }
    if !why.is_empty() {
        c.fail(format!("{args:?}\n{why}"));
        kept(dir);
    }
}

// ---------------------------------------------------------------- haplotype inputs

/// A diploid sample: reads drawn from two haplotypes with het sites, as SAM text (sorted),
/// the FASTA of the reference, the het sites (0-based) and the number of reads `phase`
/// keeps (flags without UNMAP, SECONDARY, QCFAIL, DUP).
struct Hap {
    sam: String,
    fasta: String,
    sites: Vec<(String, i64)>,
    n_kept: usize,
}

fn rand_hap(r: &mut Rng, deep: bool) -> Hap {
    let nchr = 1 + r.below(2) as usize;
    let mut h = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    let mut fasta = String::new();
    let mut recs: Vec<(usize, i64, String)> = Vec::new();
    let mut sites = Vec::new();
    let mut k = 0;
    for ci in 0..nchr {
        let name = format!("chr{}", ci + 1);
        let len = if deep {
            120
        } else {
            300 + r.below(900) as usize
        };
        let refseq: Vec<u8> = (0..len).map(|_| ACGT[r.below(4) as usize]).collect();
        h.push_str(&format!("@SQ\tSN:{name}\tLN:{len}\n"));
        fasta.push_str(&format!(">{name}\n{}\n", String::from_utf8_lossy(&refseq)));
        let mut hp = [refseq.clone(), refseq.clone()];
        // the last chromosome sometimes has no het site (phase -b's lost reads, D17)
        let no_het = ci + 1 == nchr && nchr > 1 && r.chance(50);
        if !no_het {
            let step = 8 + r.below(50) as usize;
            let mut s = 5 + r.below(20) as usize;
            while s + 5 < len {
                let alt = loop {
                    let a = ACGT[r.below(4) as usize];
                    if a != refseq[s] {
                        break a;
                    }
                };
                hp[r.below(2) as usize][s] = alt;
                sites.push((name.clone(), s as i64));
                s += step / 2 + r.below(step as u64) as usize;
            }
        }
        let depth = if deep {
            280 + r.below(60)
        } else {
            3 + r.below(30)
        };
        let rl = 20 + r.below(60) as usize;
        let n = (len as u64 * depth / rl as u64).max(1);
        for _ in 0..n {
            k += 1;
            let which = r.below(2) as usize;
            let pos = r.below((len - rl.min(len - 1)) as u64) as usize;
            let l = rl.min(len - pos);
            let mut seq: Vec<u8> = hp[which][pos..pos + l].to_vec();
            if r.chance(5) {
                // a chimera: the other haplotype from the middle on
                let m = l / 2;
                seq[m..].copy_from_slice(&hp[1 - which][pos + m..pos + l]);
            }
            for b in &mut seq {
                if r.chance(1) {
                    *b = ACGT[r.below(4) as usize];
                }
            }
            let mut cig = format!("{l}M");
            if r.chance(6) && l > 6 {
                // a soft clip or an insertion
                if r.chance(50) {
                    cig = format!("2S{}M", l - 2);
                } else {
                    cig = format!("{}M1I{}M", l / 2, l - l / 2 - 1);
                }
            } else if r.chance(4) && l > 6 {
                cig = format!("{}M2D{}M", l / 2, l - l / 2);
            }
            let qual: String = (0..l)
                .map(|_| {
                    (33 + if r.chance(10) {
                        r.below(13)
                    } else {
                        10 + r.below(32)
                    }) as u8 as char
                })
                .collect();
            let mut flag = if r.chance(50) { 16 } else { 0 };
            for (p, f) in [(3, 256), (3, 512), (3, 1024), (2, 2048)] {
                if r.chance(p) {
                    flag |= f;
                }
            }
            let mapq = if r.chance(6) { 0 } else { 20 + r.below(41) };
            // mates share a name: one fragment
            let qn = if r.chance(20) && k > 1 {
                format!("q{}", k - 1)
            } else {
                format!("q{k}")
            };
            recs.push((
                ci,
                pos as i64,
                format!(
                    "{qn}\t{flag}\t{name}\t{}\t{mapq}\t{cig}\t*\t0\t0\t{}\t{qual}\n",
                    pos + 1,
                    String::from_utf8_lossy(&seq)
                ),
            ));
        }
    }
    recs.sort_by_key(|x| (x.0, x.1));
    let mut sam = h;
    let mut n_kept = 0;
    for (_, _, l) in &recs {
        let flag: u32 = l
            .split('\t')
            .nth(1)
            .and_then(|f| f.parse().ok())
            .unwrap_or(0);
        if flag & 0x704 == 0 {
            n_kept += 1;
        }
        sam.push_str(l);
    }
    Hap {
        sam,
        fasta,
        sites,
        n_kept,
    }
}

/// BGZF of stored deflate blocks, with the EOF block.
fn bgzf_stored(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in data.chunks(0xff00) {
        let n = u16::try_from(chunk.len()).expect("len");
        let mut z = vec![0x01];
        z.extend_from_slice(&n.to_le_bytes());
        z.extend_from_slice(&(!n).to_le_bytes());
        z.extend_from_slice(chunk);
        let bsize = u16::try_from(18 + z.len() + 8 - 1).expect("bsize");
        out.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
        ]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&z);
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&u32::from(n).to_le_bytes());
    }
    out.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    out
}

/// A BAM over c1, c2 (LN 100) and c3 (LN 50): a 10M read at 5, a read at 10 with the
/// CIGAR 5M 3<op> 5M (10 bases), a 10M read at 20.
fn bam_with_op(op: u32) -> Vec<u8> {
    let text =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n@SQ\tSN:c3\tLN:50\n";
    let mut d = b"BAM\x01".to_vec();
    d.extend_from_slice(&u32::try_from(text.len()).expect("text").to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&3u32.to_le_bytes());
    for (n, l) in [(b"c1\0", 100u32), (b"c2\0", 100), (b"c3\0", 50)] {
        d.extend_from_slice(&3u32.to_le_bytes());
        d.extend_from_slice(n);
        d.extend_from_slice(&l.to_le_bytes());
    }
    let rec = |name: &[u8], pos: i32, cigar: &[u32]| {
        let mut r = Vec::new();
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(u8::try_from(name.len() + 1).expect("name"));
        r.push(60);
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&u16::try_from(cigar.len()).expect("n").to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&10u32.to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name);
        r.push(0);
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        r.extend_from_slice(&[0x12, 0x48, 0x12, 0x48, 0x12]); // ACGTACGTAC
        r.extend_from_slice(&[30; 10]);
        let mut out = u32::try_from(r.len()).expect("rec").to_le_bytes().to_vec();
        out.extend_from_slice(&r);
        out
    };
    d.extend(rec(b"a1", 4, &[10 << 4]));
    d.extend(rec(b"x1", 9, &[5 << 4, 3 << 4 | op, 5 << 4]));
    d.extend(rec(b"a2", 19, &[10 << 4]));
    bgzf_stored(&d)
}

/// Whether a mapped record of a SAM text ends past the `LN` of its reference.
fn reads_past_end(sam: &str) -> bool {
    let mut ln: BTreeMap<&str, i64> = BTreeMap::new();
    for l in sam.lines() {
        if let Some(h) = l.strip_prefix("@SQ\t") {
            let mut name = "";
            let mut len = 0;
            for f in h.split('\t') {
                if let Some(v) = f.strip_prefix("SN:") {
                    name = v;
                } else if let Some(v) = f.strip_prefix("LN:") {
                    len = v.parse().unwrap_or(0);
                }
            }
            ln.insert(name, len);
            continue;
        }
        let x: Vec<&str> = l.split('\t').collect();
        if l.starts_with('@') || x.len() < 6 {
            continue;
        }
        let flag: u32 = x[1].parse().unwrap_or(0);
        if flag & 4 != 0 {
            continue;
        }
        let pos: i64 = x[3].parse().unwrap_or(0);
        let mut rl = 0i64;
        let mut num = 0i64;
        for ch in x[5].chars() {
            if let Some(d) = ch.to_digit(10) {
                num = num * 10 + i64::from(d);
            } else {
                if "MDN=X".contains(ch) {
                    rl += num;
                }
                num = 0;
            }
        }
        if ln.get(x[2]).is_some_and(|&n| pos - 1 + rl > n) {
            return true;
        }
    }
    false
}

/// MD tags (some true to form, some odd) added to a share of the records of a SAM text.
fn with_md(r: &mut Rng, sam: &str) -> String {
    let mut out = String::new();
    for l in sam.split_inclusive('\n') {
        if l.starts_with('@') || !r.chance(40) {
            out.push_str(l);
            continue;
        }
        let md = r.pick(&[
            "10A5^AC3",
            "0T0",
            "20",
            "3C^G4T2",
            "5^ACGT",
            "1A1A1A1A1",
            "x9",
            "^",
            "99999999999",
        ]);
        out.push_str(l.trim_end_matches('\n'));
        out.push_str(&format!("\tMD:Z:{md}\n"));
    }
    out
}

/// SAM + BAM + index of a haplotype sample in `dir` (`h.sam`, `h.bam`, `h.fa`).
fn write_hap(c: &Check, dir: &Path, h: &Hap, md: Option<&str>) {
    std::fs::write(dir.join("h.sam"), md.unwrap_or(&h.sam)).expect("sam");
    std::fs::write(dir.join("h.fa"), &h.fasta).expect("fa");
    c.make(dir, &["faidx", "h.fa"]);
    c.make(dir, &["view", "-b", "-o", "h.bam", "h.sam"]);
    c.make(dir, &["index", "h.bam"]);
}

// ---------------------------------------------------------------- targetcut

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn targetcut_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0x7a76_ce7c);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("tc{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let mut a: Vec<String> = vec!["targetcut".into()];
        let (input, facts) = if r.chance(30) {
            let deep = r.chance(30);
            let h = rand_hap(&mut r, deep);
            write_hap(&c, &dir, &h, None);
            std::fs::copy(dir.join("h.fa"), dir.join("ref.fa")).expect("fa");
            std::fs::copy(dir.join("h.fa.fai"), dir.join("ref.fa.fai")).expect("fai");
            c.hit("targetcut-haplotypes");
            (
                if r.chance(50) { "h.bam" } else { "h.sam" }.to_string(),
                Facts::default(),
            )
        } else {
            let go = GenOpt {
                seq_star: r.chance(15),
                mods: false,
                zero_ops: r.chance(10),
                unsorted: r.chance(5),
            };
            let (_, facts) = make_inputs(&c, &mut r, &dir, go);
            let names = input_names(&mut r, &facts, false);
            (names[0].to_string(), facts)
        };
        if r.chance(45) {
            a.push(r.pick(&["-f", "--reference"]).into());
            a.push("ref.fa".into());
            c.hit("targetcut-baq");
        }
        for (p, o) in [(30, "-Q"), (20, "-i"), (20, "-0"), (20, "-1"), (20, "-2")] {
            if r.chance(p) {
                a.push(o.into());
                a.push(
                    r.pick(&["0", "5", "13", "20", "40", "-3", "1000", "14000", "x"])
                        .into(),
                );
                c.hit("targetcut-option");
            }
        }
        if r.chance(3) {
            a.push(r.pick(&["-o", "-x", "--verbosity"]).into());
        }
        a.push(input);
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &[], &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "targetcut",
        seed,
        &[
            ("targetcut-haplotypes", m(30)),
            ("targetcut-baq", m(45)),
            ("targetcut-option", m(60)),
            ("targetcut-ref-output", m(50)),
        ],
    );
}

// ---------------------------------------------------------------- phase

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn phase_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0x9a5e_0001);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("ph{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let deep = r.chance(10);
        let h = rand_hap(&mut r, deep);
        write_hap(&c, &dir, &h, None);
        if deep {
            c.hit("phase-deep");
        }
        let mut a: Vec<String> = vec!["phase".into()];
        if r.chance(40) {
            a.push("-k".into());
            a.push((1 + r.below(16)).to_string());
            c.hit("phase-k");
        }
        if r.chance(30) {
            a.push("-q".into());
            a.push(r.pick(&["0", "10", "20", "37", "60"]).into());
        }
        if r.chance(25) {
            a.push(r.pick(&["-Q", "--min-BQ", "--min-bq"]).into());
            a.push(r.pick(&["0", "5", "13", "30"]).into());
        }
        if r.chance(20) || deep {
            a.push("-D".into());
            a.push(r.pick(&["5", "20", "256", "300", "1000", "0"]).into());
            c.hit("phase-max-depth");
        }
        for (p, o) in [(20, "-F"), (20, "-A")] {
            if r.chance(p) {
                a.push(o.into());
            }
        }
        if r.chance(25) {
            let mut l = String::new();
            for (chr, s) in &h.sites {
                if r.chance(50) {
                    l.push_str(&format!("{chr}\t{}\textra words\n", s + 1));
                }
            }
            for _ in 0..r.below(4) {
                l.push_str(r.pick(&["chr9 5\n", "chr1\n", "chr1 x\n", "\n", "# c\n", "chr1 7"]));
            }
            std::fs::write(dir.join("sites.txt"), l).expect("sites");
            a.push("-l".into());
            a.push("sites.txt".into());
            c.hit("phase-site-list");
            if r.chance(50) {
                a.push("-e".into());
                c.hit("phase-site-list-only");
            }
        }
        let mut prefix = None;
        if r.chance(60) {
            a.push("-b".into());
            a.push("out".into());
            prefix = Some("out");
            c.hit("phase-bam-output");
            if r.chance(25) {
                a.push("--output-fmt".into());
                a.push(r.pick(&["SAM", "BAM", "sam"]).into());
            }
            if r.chance(50) {
                a.push("--no-PG".into());
            }
        }
        if r.chance(3) {
            a.push(r.pick(&["-x", "--min-BQ", "-k"]).into());
        }
        a.push(if r.chance(70) { "h.bam" } else { "h.sam" }.into());
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        phase_case(&mut c, &dir, &args, prefix, h.n_kept);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "phase",
        seed,
        &[
            ("phase-k", m(40)),
            ("phase-max-depth", m(25)),
            ("phase-site-list", m(25)),
            ("phase-site-list-only", m(12)),
            ("phase-bam-output", m(60)),
            ("phase-outputs-same", m(30)),
            ("d17-phase-tail-kept", m(5)),
            ("phase-deep", m(10)),
            ("phase-ref-phase-sets", m(60)),
        ],
    );
}

// ---------------------------------------------------------------- consensus

/// A quality calibration file (`QUAL v s u o` lines, ascending, comments).
fn rand_qcal(r: &mut Rng) -> String {
    let mut s = String::from("# a calibration\n");
    let mut v = r.below(5);
    while v < 99 {
        s.push_str(&format!(
            "QUAL {v} {} {} {}\n",
            r.below(60),
            r.below(60),
            r.below(60)
        ));
        v += 1 + r.below(20);
    }
    s
}

#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn consensus_matches_the_reference() {
    let seed = seed();
    let n = iters();
    let mut r = Rng(seed ^ 0xc025_e7c5);
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    for it in 0..n {
        let dir = tmp.path().join(format!("cs{it}"));
        std::fs::create_dir(&dir).expect("mkdir");
        let mut a: Vec<String> = vec!["consensus".into()];
        let hap = r.chance(45);
        let (input, facts, g_regions): (String, Facts, Vec<(String, usize)>) = if hap {
            let deep = r.chance(10);
            let h = rand_hap(&mut r, deep);
            let md = with_md(&mut r, &h.sam);
            write_hap(&c, &dir, &h, Some(&md));
            std::fs::copy(dir.join("h.fa"), dir.join("ref.fa")).expect("fa");
            std::fs::copy(dir.join("h.fa.fai"), dir.join("ref.fa.fai")).expect("fai");
            let regs: Vec<(String, usize)> = h
                .fasta
                .lines()
                .collect::<Vec<_>>()
                .chunks(2)
                .map(|p| (p[0][1..].to_string(), p.get(1).map_or(0, |s| s.len())))
                .collect();
            c.hit("consensus-haplotypes");
            let f = Facts {
                past_end: reads_past_end(&md),
                ..Facts::default()
            };
            (
                if r.chance(70) { "h.bam" } else { "h.sam" }.to_string(),
                f,
                regs,
            )
        } else {
            let go = GenOpt {
                seq_star: r.chance(10),
                mods: false,
                zero_ops: r.chance(8),
                unsorted: r.chance(4),
            };
            let (g, _) = make_inputs(&c, &mut r, &dir, go);
            let sam = std::fs::read_to_string(dir.join("a.sam")).expect("sam");
            let md = with_md(&mut r, &sam);
            std::fs::write(dir.join("a.sam"), &md).expect("sam");
            // the facts of the one input used
            let mut facts = facts_of(&md);
            facts.past_end = reads_past_end(&md);
            if !facts.unsorted {
                c.make(&dir, &["view", "-b", "-o", "a.bam", "a.sam"]);
                c.make(&dir, &["index", "a.bam"]);
            }
            let regs = g.refs.iter().map(|(n, s)| (n.clone(), s.len())).collect();
            let name = if facts.unsorted || r.chance(30) {
                "a.sam"
            } else {
                "a.bam"
            };
            (name.to_string(), facts, regs)
        };
        let bam = input.ends_with(".bam");
        // mode
        let mode = r.below(7);
        match mode {
            0 | 1 => {
                a.push(r.pick(&["-m", "--mode"]).into());
                a.push(r.pick(&["simple", "SIMPLE"]).into());
                c.hit("consensus-simple");
                for (p, o, v) in [
                    (30, "-c", &["0.5", "0.6", "0.75", "1", "0"][..]),
                    (30, "-H", &["0.1", "0.3", "0.5", "1.0"][..]),
                ] {
                    if r.chance(p) {
                        a.push(o.into());
                        a.push(r.pick(v).into());
                    }
                }
                if r.chance(40) {
                    a.push(r.pick(&["-q", "--use-qual"]).into());
                }
            }
            2 => {
                a.push("-m".into());
                a.push(r.pick(&["bayesian_m", "bayesian_p"]).into());
                c.hit("consensus-bayes-mixed-precise");
            }
            3 => {
                a.push("-m".into());
                a.push("bayesian_116".into());
                c.hit("consensus-bayes-116");
            }
            _ => {
                if r.chance(50) {
                    a.push("-m".into());
                    a.push(r.pick(&["bayesian", "bayesian_r"]).into());
                }
                c.hit("consensus-bayes-recall");
            }
        }
        let fmt = r.below(3);
        if fmt > 0 || r.chance(30) {
            a.push(r.pick(&["-f", "--format"]).into());
            a.push(
                match fmt {
                    0 => "fasta",
                    1 => {
                        if r.chance(50) {
                            "fastq"
                        } else {
                            "FASTQ"
                        }
                    }
                    _ => "pileup",
                }
                .into(),
            );
        }
        c.hit(["consensus-fasta", "consensus-fastq", "consensus-pileup"][fmt as usize]);
        if r.chance(30) {
            a.push(r.pick(&["-a", "-aa"]).into());
            c.hit("consensus-all-bases");
        }
        if bam && !facts.unsorted && r.chance(25) {
            let (nm, len) = &g_regions[r.below(g_regions.len() as u64) as usize];
            let b = 1 + r.below(*len as u64);
            a.push("-r".into());
            a.push(match r.below(4) {
                0 => nm.clone(),
                1 => format!("{nm}:{b}"),
                _ => format!("{nm}:{b}-{}", b + r.below(120)),
            });
            c.hit("consensus-region");
        } else if bam && !facts.unsorted && r.chance(15) {
            let mut bed = String::new();
            for _ in 0..1 + r.below(4) {
                let (nm, len) = &g_regions[r.below(g_regions.len() as u64) as usize];
                let b = r.below(*len as u64 + 20);
                bed.push_str(&format!("{nm}\t{b}\t{}\n", b + r.below(100)));
            }
            if r.chance(15) {
                bed.push_str("chrZ\t1\t10\n");
            }
            std::fs::write(dir.join("r.bed"), bed).expect("bed");
            a.push("--regions-file".into());
            a.push("r.bed".into());
            c.hit("consensus-bed");
        }
        if r.chance(35) {
            a.push(r.pick(&["-T", "--reference"]).into());
            a.push("ref.fa".into());
            c.hit("consensus-reference");
            if r.chance(50) {
                a.push("--ref-qual".into());
                a.push(r.pick(&["0", "20", "40", "93"]).into());
            }
        }
        for (p, o, v) in [
            (25, "--show-del", &["yes", "no", "Y", "n"][..]),
            (25, "--show-ins", &["yes", "no", "y"][..]),
            (15, "-d", &["1", "2", "3", "5", "0"][..]),
            (15, "-C", &["0", "5", "10", "20", "40"][..]),
            (10, "-l", &["0", "7", "20", "-1"][..]),
            (10, "--min-MQ", &["0", "10", "30"][..]),
            (10, "--min-BQ", &["0", "10", "25"][..]),
            (8, "--default-qual", &["0", "10", "40"][..]),
            (8, "--NM-halo", &["0", "3", "20", "50"][..]),
            (8, "--SC-cost", &["0", "10", "60"][..]),
            (8, "--scale-MQ", &["0.5", "1", "2.5"][..]),
            (8, "--low-MQ", &["0", "1", "5", "20"][..]),
            (8, "--high-MQ", &["30", "60", "100"][..]),
            (8, "--P-het", &["0.001", "0.1", "1e-5"][..]),
            (8, "--P-indel", &["0.0002", "0.05"][..]),
            (8, "--het-scale", &["0.37", "1", "2"][..]),
            (6, "--homopoly-score", &["0.3", "0.5", "0.9"][..]),
            (6, "--homopoly-redux", &["0.01", "0.1", "0.5"][..]),
            (6, "-Z", &["10", "1000"][..]),
            (8, "--ff", &["0", "UNMAP", "0x704", "SECONDARY,DUP"][..]),
            (6, "--rf", &["PAIRED", "0x10", "READ1"][..]),
        ] {
            if r.chance(p) {
                a.push(o.into());
                a.push(r.pick(v).into());
            }
        }
        for (p, o) in [
            (20, "-A"),
            (8, "--mark-ins"),
            (8, "-p"),
            (8, "--no-adj-qual"),
            (8, "--no-use-MQ"),
            (8, "--no-adj-MQ"),
            (5, "--adj-qual"),
            (5, "--use-MQ"),
            (5, "--het-only"),
            (4, "--no-use-qual"),
        ] {
            if r.chance(p) {
                a.push(o.into());
            }
        }
        if r.chance(12) {
            a.push(r.pick(&["-X", "--config"]).into());
            a.push(
                r.pick(&["hifi", "hiseq", "r10.4_sup", "r10.4_dup", "ultima", "HiFi"])
                    .into(),
            );
            c.hit("consensus-config");
        }
        if r.chance(10) {
            a.push(r.pick(&["-t", "--qual-calibration"]).into());
            if r.chance(50) {
                std::fs::write(dir.join("q.cal"), rand_qcal(&mut r)).expect("cal");
                a.push("q.cal".into());
            } else {
                a.push(
                    r.pick(&[
                        ":hifi",
                        ":hiseq",
                        ":r10.4_sup",
                        ":r10.4_dup",
                        ":ultima",
                        ":flat",
                    ])
                    .into(),
                );
            }
            c.hit("consensus-calibration");
        }
        let mut outs = Vec::new();
        if r.chance(10) {
            a.push(r.pick(&["-o", "--output"]).into());
            a.push("out.txt".into());
            outs.push("out.txt");
            c.hit("consensus-output-file");
        }
        if r.chance(3) {
            a.push(r.pick(&["-x", "--cutoff", "-m"]).into());
        }
        a.push(input);
        let args: Vec<&str> = a.iter().map(String::as_str).collect();
        let before = c.fails.len();
        case(&mut c, &dir, &args, None, &outs, &facts);
        if c.fails.len() == before {
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
    let m = |p: u64| by_chance(n * p / 100);
    c.finish(
        "consensus",
        seed,
        &[
            ("consensus-haplotypes", m(45)),
            ("consensus-simple", m(28)),
            ("consensus-bayes-mixed-precise", m(14)),
            ("consensus-bayes-116", m(14)),
            ("consensus-bayes-recall", m(42)),
            ("consensus-fasta", m(33)),
            ("consensus-fastq", m(33)),
            ("consensus-pileup", m(33)),
            ("consensus-all-bases", m(30)),
            ("consensus-region", m(15)),
            ("consensus-bed", m(8)),
            ("consensus-reference", m(35)),
            ("consensus-config", m(12)),
            ("consensus-calibration", m(10)),
            ("consensus-output-file", m(10)),
            ("consensus-ref-output", m(60)),
        ],
    );
}

// ---------------------------------------------------------------- fixed cases

/// The fixed cases of `tests/data/pileup4b_edge_cases.txt` on the upstream consensus
/// fixtures and crafted inputs: everything rare, the error paths, the D4 refusals.
#[test]
#[ignore = "needs the reference samtools binary in OPAQS_SAMTOOLS"]
fn pileup4b_edge_cases_match_the_reference() {
    let mut c = Check::new();
    let tmp = tempfile::tempdir().expect("tmp");
    let d = tmp.path().join("e4b");
    std::fs::create_dir(&d).expect("mkdir");
    for e in std::fs::read_dir(src_test_dir().join("consensus"))
        .expect("fixtures")
        .flatten()
    {
        if e.path().is_file() {
            std::fs::copy(e.path(), d.join(e.file_name())).expect("copy");
        }
    }
    let w = |n: &str, s: &str| std::fs::write(d.join(n), s).expect("write");
    let h =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\n@SQ\tSN:c2\tLN:100\n@SQ\tSN:c3\tLN:50\n";
    let c1: String = (0..100)
        .map(|i| ACGT[(i * 7 + i / 3) % 4] as char)
        .collect();
    let c2: String = (0..100).map(|i| ACGT[(i * 5 + 1) % 4] as char).collect();
    let c3: String = (0..50).map(|i| ACGT[(i * 3 + 2) % 4] as char).collect();
    w("c.fa", &format!(">c1\n{c1}\n>c2\n{c2}\n>c3\n{c3}\n"));
    w(
        "short.fa",
        &format!(">c1\n{}\n>c2\n{c2}\n>c3\n{c3}\n", &c1[..40]),
    );
    w("nochr.fa", &format!(">c2\n{c2}\n"));
    for f in ["c.fa", "short.fa", "nochr.fa"] {
        c.make(&d, &["faidx", f]);
    }
    w("e.sam", h);
    // reads of every kind: homopolymers, MD tags, clips, '=' and 'X', pads, insertions at
    // the start, QUAL '*', the lowest and highest qualities, N bases, a reverse strand
    let mut x = String::from(h);
    let q = |n: usize, ch: char| ch.to_string().repeat(n);
    let s = |p: usize, n: usize| c1[p..p + n].to_string();
    for (k, (pos, cig, seq, qual, aux)) in [
        (5usize, "20M", s(4, 20), q(20, 'I'), "MD:Z:20"),
        (
            6,
            "3S17M",
            format!("GGG{}", s(5, 17)),
            q(20, '5'),
            "MD:Z:4A12\tNM:i:1",
        ),
        (
            8,
            "10M2D8M",
            format!("{}{}", s(7, 10), s(19, 8)),
            q(18, '~'),
            "MD:Z:10^AC8",
        ),
        (
            8,
            "5M3I10M",
            format!("{}TTT{}", s(7, 5), s(12, 10)),
            q(18, '!'),
            "",
        ),
        (10, "2I12M", format!("AA{}", s(9, 12)), "*".to_string(), ""),
        (
            10,
            "6=1X6=",
            format!("{}A{}", s(9, 6), s(16, 6)),
            q(13, 'F'),
            "MD:Z:6C6",
        ),
        (
            12,
            "4M1P2I6M",
            format!("{}CC{}", s(11, 4), s(15, 6)),
            q(12, '+'),
            "",
        ),
        (12, "2H10M3S", format!("{}NNN", s(11, 10)), q(13, '?'), ""),
        (
            14,
            "12M",
            "AAAAAAAACCCC".to_string(),
            q(12, 'A'),
            "MD:Z:0T0T0T9",
        ),
        (14, "12M", "NNNNNNACGTAC".to_string(), q(12, '2'), ""),
        (20, "15M", s(19, 15), q(15, '#'), "MD:Z:15"),
        (
            25,
            "5M20N5M",
            format!("{}{}", s(24, 5), s(49, 5)),
            q(10, 'D'),
            "",
        ),
        (60, "30M", s(59, 30), q(30, 'H'), ""),
    ]
    .into_iter()
    .enumerate()
    {
        let flag = if k % 3 == 0 { 16 } else { 0 };
        let tab = if aux.is_empty() {
            String::new()
        } else {
            format!("\t{aux}")
        };
        x.push_str(&format!(
            "x{k}\t{flag}\tc1\t{pos}\t{}\t{cig}\t*\t0\t0\t{seq}\t{qual}{tab}\n",
            [60, 0, 30, 255, 10][k % 5]
        ));
    }
    x.push_str(&format!(
        "y1\t0\tc2\t40\t60\t20M\t*\t0\t0\t{}\t{}\n",
        &c2[39..59],
        q(20, 'I')
    ));
    w("x.sam", &x);
    // SEQ '*' reads over matches and deletions
    w(
        "s.sam",
        &format!(
            "{h}s1\t0\tc1\t10\t60\t5M2D5M\t*\t0\t0\t*\t*\ns2\t0\tc1\t12\t60\t3M1D3M\t*\t0\t0\t*\t*\tNM:i:0\ns3\t0\tc1\t12\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n"
        ),
    );
    w(
        "unsorted.sam",
        &format!(
            "{h}u1\t0\tc1\t50\t60\t10M\t*\t0\t0\t{}\t{}\nu2\t0\tc1\t20\t60\t10M\t*\t0\t0\t{}\t{}\n",
            &c1[49..59],
            q(10, 'I'),
            &c1[19..29],
            q(10, 'I')
        ),
    );
    w(
        "beyond.sam",
        &format!(
            "{h}b1\t0\tc3\t45\t60\t10M\t*\t0\t0\tACGTACGTAC\t{}\n",
            q(10, 'I')
        ),
    );
    // 300 reads over one place: more than errmod's 255 (the shuffle)
    let mut deep = String::from(h);
    for k in 0..300 {
        let b = if k % 2 == 0 { &c1[19..27] } else { "ACGTTGCA" };
        deep.push_str(&format!(
            "d{k}\t{}\tc1\t20\t{}\t8M\t*\t0\t0\t{b}\t{}\n",
            if k % 3 == 0 { 16 } else { 0 },
            20 + k % 40,
            (0..8)
                .map(|i| (b'5' + ((k + i) % 30) as u8) as char)
                .collect::<String>()
        ));
    }
    w("deep.sam", &deep);
    for n in ["e", "x", "deep"] {
        c.make(
            &d,
            &["view", "-b", "-o", &format!("{n}.bam"), &format!("{n}.sam")],
        );
        c.make(&d, &["index", &format!("{n}.bam")]);
    }
    for n in [
        "consen1", "consen1b", "consen1c", "consen2", "consen3", "consen4",
    ] {
        c.make(
            &d,
            &[
                "view",
                "--write-index",
                &format!("{n}.sam"),
                "-o",
                &format!("{n}.bam"),
            ],
        );
    }
    // a haplotype sample and its sites
    let mut r = Rng(20_261_121);
    let hp = rand_hap(&mut r, false);
    write_hap(&c, &d, &hp, None);
    // a truncated BAM: the haplotype sample cut in its records
    let full = std::fs::read(d.join("h.bam")).expect("bam");
    std::fs::write(d.join("trunc.bam"), &full[..full.len() * 3 / 5]).expect("trunc");
    // CIGAR operations 9, 12 and 15 (only a BAM can hold them): on these consensus never
    // ends in samtools 1.25, so the reference is not run on them
    for op in [9u32, 12, 15] {
        std::fs::write(d.join(format!("op{op}.bam")), bam_with_op(op)).expect("op");
    }
    // a D or N of length 0 at a read's start: C's pileup never leaves it (not run on the
    // reference either)
    for (n, cig) in [("zd", "0D10M"), ("zn", "2S0N8M")] {
        w(
            &format!("{n}.sam"),
            &format!(
                "{h}a1\t0\tc1\t5\t60\t10M\t*\t0\t0\t{}\t{}\nz1\t0\tc1\t10\t60\t{cig}\t*\t0\t0\t{}\t{}\n",
                &c1[4..14],
                q(10, 'I'),
                &c1[9..19],
                q(10, 'I')
            ),
        );
    }
    // an MD number above 2^31-1 (the strtol of nm_init, D5 (e))
    w(
        "mdlong.sam",
        &format!(
            "{h}m1\t0\tc1\t10\t60\t20M\t*\t0\t0\t{}\t{}\tMD:Z:zz^^9999999999999999999A\n\
             m2\t0\tc1\t12\t60\t20M\t*\t0\t0\t{}\t{}\tMD:Z:5^A3000000000T2\n",
            &c1[9..29],
            q(20, 'I'),
            &c1[11..31],
            q(20, '5')
        ),
    );
    let sites: String = hp
        .sites
        .iter()
        .step_by(2)
        .map(|(n, p)| format!("{n} {}\n", p + 1))
        .collect();
    w("sites.txt", &sites);
    w(
        "sites_junk.txt",
        &format!("{sites}chrQ 4\nchr1\n\nchr1 abc more\n\tchr1 9"),
    );
    w("order.cal", "QUAL 10 10 10 10\nQUAL 5 5 5 5\n");
    w("line.cal", "QUAL 10 10 10\n");
    w(
        "ok.cal",
        "# comment\nQUAL 0 1 1 1\nQUAL 20 18 15 12\nQUAL 40 35 30 25\nQUAL 99 60 50 40\n",
    );
    w("r.bed", "c1\t3\t30\nc2\t30\t70\nc1\t50\t95\n");
    w("far.bed", "c1\t150\t160\nc3\t10\t20\n");
    w("other.bed", "cX\t1\t10\nc2\t0\t100\n");
    // a BED that names a reference again once three are in the table: C looks a name up
    // before its kh_put, so the table does not grow there, and consensus follows the bucket
    // order (with c1-c3 the grown table happens to keep the order, with chr1-chr3 it does not)
    w(
        "dupkey.sam",
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\n\
         @SQ\tSN:chr3\tLN:50\nr1\t0\tchr1\t5\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r2\t0\tchr2\t20\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         r4\t0\tchr2\t62\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n\
         r3\t0\tchr3\t20\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    );
    c.make(
        &d,
        &["view", "--write-index", "dupkey.sam", "-o", "dupkey.bam"],
    );
    w(
        "dupkey.bed",
        "chr3\t18\t38\nchr1\t0\t30\nchr2\t18\t25\nchr2\t60\t70\n",
    );
    let lines_of = |s: &str| -> Vec<String> { s.lines().map(str::to_string).collect() };
    for l in lines_of(include_str!("../data/pileup4b_edge_cases.txt")) {
        let l = l.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let (stage, rest) = l.split_once(' ').unwrap_or(("", l));
        let f = Facts {
            seq_star_query: stage == "d4",
            past_end: stage == "pastend",
            no_ref_base: stage == "noref",
            bad_block_length: stage == "badk",
            unknown_op: stage == "unkop",
            md_long: stage == "mdlong",
            ..Facts::default()
        };
        let mut args: Vec<&str> = rest.split_whitespace().collect();
        let stdin = args
            .first()
            .and_then(|a| a.strip_prefix('<'))
            .map(|n| d.join(n));
        if stdin.is_some() {
            args.remove(0);
        }
        let outs: &[&str] = if args.contains(&"-o") {
            &["out.txt"]
        } else {
            &[]
        };
        case(&mut c, &d, &args, stdin.as_deref(), outs, &f);
    }
    // phase -b: the three files as records
    for a in [
        vec!["phase", "-b", "out", "h.bam"],
        vec!["phase", "-b", "out", "--no-PG", "-A", "h.bam"],
        vec!["phase", "-b", "out", "--output-fmt", "SAM", "h.sam"],
        vec!["phase", "-b", "out", "e.bam"],
        vec!["phase", "-b", "out", "x.bam"],
        vec!["phase", "-b", "out", "-D", "1000", "deep.bam"],
    ] {
        let n_kept = std::fs::read_to_string(
            d.join(a.last().copied().unwrap_or("").replace(".bam", ".sam")),
        )
        .map(|s| {
            s.lines()
                .filter(|l| !l.starts_with('@'))
                .filter(|l| {
                    l.split('\t')
                        .nth(1)
                        .and_then(|x| x.parse::<u32>().ok())
                        .unwrap_or(0)
                        & 0x704
                        == 0
                })
                .count()
        })
        .unwrap_or(0);
        phase_case(&mut c, &d, &a, Some("out"), n_kept);
    }
    c.finish(
        "pileup 4b edge cases",
        0,
        &[
            ("d4-outside-record", 1),
            ("d4-past-reference-end", 2),
            ("d4-no-reference-base", 1),
            ("d4-phase-block-length", 1),
            ("win32-text-mode-output-file", 1),
            ("win32-directory-as-output", 1),
            ("phase-outputs-same", 3),
            ("d4-unknown-cigar-op", 5),
            ("d13-consensus-threads", 8),
            (
                "d5-md-strtol-long",
                u64::from(!cfg!(feature = "model-win32-long")),
            ),
        ],
    );
}
