//! Differential test: the libdeflate 1.26 compressor port
//! (`opaqs_hts::deflate`) and the BGZF writer built on it, byte for byte against the
//! reference bgzip and samtools 1.25 (which link mingw-w64-libdeflate 1.26).
//!
//! Run: `OPAQS_SAMTOOLS=<folder of samtools.exe and bgzip.exe 1.25>`, optionally
//! `OPAQS_DIFF_SEED`, `OPAQS_DIFF_ITERS` and `OPAQS_DIFF_KEEP_DIR`, then `cargo test -p
//! opaqs-samtools --test differential_deflate -- --ignored --nocapture`.
//!
//! Three parts:
//! - the shared corpus (`opaqs_hts::deflate::test_corpus`) at every BGZF level: each input
//!   of one block (at most 65 280 bytes) through `bgzip -l N`, the deflate payload of the
//!   block against `deflate_compress(bgzf_libdeflate_level(N))`, and the pinned values of the
//!   unit tests against the reference;
//! - random inputs of many shapes and sizes (up to 3 MB, so up to 48 blocks) through
//!   `bgzip -l N` (N from -1 to 9) against our `BgzfWriter`, every byte;
//! - generated SAM through `samtools view -b` with `-l N`, `-u`, `--output-fmt-option
//!   level=N` (N up to 15) or the `fast`/`small`/`archive` profiles, against ours.

#![allow(
    clippy::many_single_char_names,
    clippy::too_many_lines,
    clippy::format_push_string,
    clippy::range_plus_one
)]

mod diff_harness;

use diff_harness::{Check, Rng, iters, kept, run_in, seed};
use opaqs_hts::bgzfio::BgzfWriter;
use opaqs_hts::deflate::{bgzf_libdeflate_level, deflate_compress, test_corpus};
use std::path::{Path, PathBuf};

fn tmpdir(prefix: &str) -> tempfile::TempDir {
    // inside the build tree, not the user's %TEMP%
    tempfile::Builder::new()
        .prefix(prefix)
        .tempdir_in(env!("CARGO_TARGET_TMPDIR"))
        .expect("tmp")
}

fn bgzip(c: &Check) -> PathBuf {
    let p = c
        .reference
        .with_file_name(format!("bgzip{}", std::env::consts::EXE_SUFFIX));
    assert!(p.is_file(), "{} not found", p.display());
    p
}

/// `bgzip --binary -k -l <level> -o out.gz <input>`: `--binary` keeps bgzip from ending
/// blocks at newlines when it detects text (bgzip.c 425-500), so its blocks are those of
/// plain `bgzf_write`, as ours.
fn run_bgzip(bgzip: &Path, dir: &Path, level: i32, input: &str) -> Vec<u8> {
    let o = run_in(
        bgzip,
        dir,
        &[
            "--binary",
            "-k",
            "-f",
            "-l",
            &level.to_string(),
            "-o",
            "out.gz",
            input,
        ],
        None,
    );
    assert_eq!(o.0, 0, "bgzip: {}", String::from_utf8_lossy(&o.2));
    std::fs::read(dir.join("out.gz")).expect("out.gz")
}

/// Our BGZF file of `data` at `level` (bgzip's `bgzf_open(out, "w<level>")`, then
/// `bgzf_write` and `bgzf_close`).
fn ours_bgzf(data: &[u8], level: i32) -> Vec<u8> {
    let mut out = Vec::new();
    let mut w = BgzfWriter::new(Box::new(&mut out), level);
    w.write(data).expect("write");
    w.close().expect("close");
    out
}

/// The input of one case: `n` bytes of one of several shapes.
fn shaped(r: &mut Rng, n: usize) -> (Vec<u8>, &'static str) {
    let kind = r.pick(&[
        "acgt", "qual", "text", "noise", "runs", "mixed", "sam", "zeros",
    ]);
    let mut v = Vec::with_capacity(n);
    let mut q = 30u64;
    while v.len() < n {
        match kind {
            "acgt" => v.push(b"ACGTN"[(r.below(100) / 24).min(4) as usize]),
            "qual" => {
                q = (q + r.below(7)).saturating_sub(3).clamp(2, 41);
                v.push((q + 33) as u8);
            }
            "text" => {
                let w = r.pick(&[
                    "chr1", "\t", "60", "M", "read_", "SRR0001.", "\n", "*", "NM:i:",
                ]);
                v.extend_from_slice(w.as_bytes());
                v.extend_from_slice(r.below(1000).to_string().as_bytes());
            }
            "noise" => v.push(r.next() as u8),
            "runs" => {
                let b = r.next() as u8;
                let k = 1 + r.below(300) as usize;
                v.extend(std::iter::repeat_n(b, k));
            }
            "zeros" => v.push(if r.chance(1) { r.next() as u8 } else { 0 }),
            "sam" => {
                let l = 1 + r.below(150) as usize;
                let s: String = (0..l)
                    .map(|_| ['A', 'C', 'G', 'T'][r.below(4) as usize])
                    .collect();
                v.extend_from_slice(
                    format!(
                        "r{}\t0\tchr1\t{}\t60\t{l}M\t*\t0\t0\t{s}\t*\n",
                        r.below(1_000_000),
                        1 + r.below(1 << 20)
                    )
                    .as_bytes(),
                );
            }
            _ => {
                // switch shapes every few KiB (block splitting)
                let k = r.below(3);
                for _ in 0..(1 + r.below(8000)) {
                    v.push(match k {
                        0 => b"ACGT"[r.below(4) as usize],
                        1 => r.next() as u8,
                        _ => (33 + r.below(8)) as u8,
                    });
                }
            }
        }
    }
    v.truncate(n);
    (v, kind)
}

fn sam_text(r: &mut Rng) -> String {
    let mut s = String::from(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chr2\tLN:242193529\n",
    );
    let big = r.chance(20);
    let n = r.below(if big { 60_000 } else { 3000 }) as usize;
    for i in 0..n {
        let l = 1 + r.below(250) as usize;
        let seq: String = (0..l)
            .map(|_| ['A', 'C', 'G', 'T', 'N'][(r.below(97) / 24) as usize])
            .collect();
        let qual: String = if r.chance(10) {
            "*".to_string()
        } else {
            (0..l)
                .map(|_| char::from((35 + r.below(7)) as u8))
                .collect()
        };
        let chr = if r.chance(50) { "chr1" } else { "chr2" };
        s.push_str(&format!(
            "q{}:{i}\t{}\t{chr}\t{}\t{}\t{l}M\t=\t{}\t0\t{seq}\t{qual}\tNM:i:{}\tRG:Z:g{}\n",
            r.below(100),
            [0, 16, 99, 147, 4][r.below(5) as usize],
            1 + r.below(1 << 24),
            r.below(61),
            1 + r.below(1 << 24),
            r.below(5),
            r.below(3)
        ));
    }
    s
}

fn first_diff(a: &[u8], b: &[u8]) -> usize {
    a.iter()
        .zip(b)
        .position(|(x, y)| x != y)
        .unwrap_or(a.len().min(b.len()))
}

/// The corpus at every BGZF level: our raw deflate payload against bgzip's one block.
fn corpus_part(c: &mut Check, dir: &Path, bgzip: &Path) {
    for (name, data) in test_corpus() {
        if data.len() > 0xff00 || data.is_empty() {
            continue;
        }
        std::fs::write(dir.join("c.bin"), &data).expect("c.bin");
        for level in -1..=9 {
            let blk = &run_bgzip(bgzip, dir, level, "c.bin");
            let bsize = usize::from(u16::from_le_bytes([blk[16], blk[17]])) + 1;
            let ours = ours_bgzf(&data, level);
            if level == 0 {
                c.hit("corpus stored");
            } else {
                let z = deflate_compress(bgzf_libdeflate_level(level), &data, 65510).expect("fits");
                if z[..] == blk[18..bsize - 8] {
                    c.hit("corpus payload same");
                } else {
                    c.fail(format!(
                        "corpus {name} level {level}: payload differs at {}",
                        first_diff(&z, &blk[18..bsize - 8])
                    ));
                }
            }
            if ours != *blk {
                c.fail(format!("corpus {name} level {level}: BGZF file differs"));
            }
        }
    }
}

#[test]
#[ignore = "differential: needs OPAQS_SAMTOOLS"]
fn bgzf_matches_bgzip_and_samtools() {
    let mut c = Check::new();
    let bgzip = bgzip(&c);
    let seed = seed();
    let mut r = Rng(seed);
    let dir = tmpdir("p7c3_");
    corpus_part(&mut c, dir.path(), &bgzip);
    let (mut same, mut diff, mut bytes) = (0u64, 0u64, 0u64);
    for i in 0..iters() {
        let case = dir.path().join(format!("case{i}"));
        std::fs::create_dir_all(&case).expect("case dir");
        let ok = if r.chance(70) {
            // bgzip on a shaped input
            let n = match r.below(10) {
                0 => r.below(64) as usize,
                1 => 0xff00 * (1 + r.below(3) as usize) + r.below(3) as usize - 1,
                2..=3 => r.below(3_000_000) as usize,
                _ => r.below(200_000) as usize,
            };
            let (data, kind) = shaped(&mut r, n);
            let level = r.below(11) as i32 - 1;
            std::fs::write(case.join("in.bin"), &data).expect("in.bin");
            let o = (0, run_bgzip(&bgzip, &case, level, "in.bin"));
            let ours = ours_bgzf(&data, level);
            bytes += data.len() as u64;
            c.hit(if level <= 0 {
                "bgzip level <= 0"
            } else {
                "bgzip level 1-9"
            });
            if n > 3 * 0xff00 {
                c.hit("bgzip many blocks");
            }
            if ours == o.1 {
                true
            } else {
                std::fs::write(case.join("ref.gz"), &o.1).expect("ref");
                std::fs::write(case.join("ours.gz"), &ours).expect("ours");
                c.fail(format!(
                    "case {i}: bgzip -l {level} on {n} bytes of {kind}: differs at byte {} ({} vs {} bytes)",
                    first_diff(&ours, &o.1),
                    ours.len(),
                    o.1.len()
                ));
                false
            }
        } else {
            // samtools view -b
            let sam = sam_text(&mut r);
            std::fs::write(case.join("in.sam"), &sam).expect("in.sam");
            let lvl = r.below(16).to_string();
            let mut args: Vec<String> = vec!["view".into(), "--no-PG".into()];
            match r.below(6) {
                0 => args.extend(["-b".into()]),
                1 => args.extend(["-b".into(), "-l".into(), r.below(10).to_string()]),
                2 => args.extend(["-u".into()]),
                3 => args.extend([
                    "-b".into(),
                    "--output-fmt-option".into(),
                    format!("level={lvl}"),
                ]),
                4 => args.extend(["-O".into(), format!("bam,level={lvl}")]),
                _ => args.extend([
                    "-O".into(),
                    format!("bam,{}", r.pick(&["fast", "normal", "small", "archive"])),
                ]),
            }
            args.extend(["-o".into(), "out.bam".into(), "in.sam".into()]);
            let a: Vec<&str> = args.iter().map(String::as_str).collect();
            let ro = run_in(&c.reference, &case, &a, None);
            let rb = std::fs::read(case.join("out.bam")).unwrap_or_default();
            let _ = std::fs::rename(case.join("out.bam"), case.join("ref.bam"));
            let oo = run_in(&c.ours, &case, &a, None);
            let ob = std::fs::read(case.join("out.bam")).unwrap_or_default();
            bytes += sam.len() as u64;
            c.hit("view -b");
            if ro.0 == oo.0 && rb == ob {
                true
            } else {
                std::fs::write(case.join("args.txt"), args.join(" ")).expect("args");
                c.fail(format!(
                    "case {i}: samtools {}: exit {} vs {}, BAM differs at byte {} ({} vs {} bytes)",
                    args.join(" "),
                    ro.0,
                    oo.0,
                    first_diff(&ob, &rb),
                    ob.len(),
                    rb.len()
                ));
                false
            }
        };
        if ok {
            same += 1;
            let _ = std::fs::remove_dir_all(&case);
        } else {
            diff += 1;
            kept(&case);
        }
    }
    println!(
        "differential_deflate (seed {seed}): same {same}, different {diff}, {bytes} input bytes"
    );
    let n = iters();
    c.finish(
        "differential_deflate",
        seed,
        &[
            ("corpus payload same", 100),
            ("bgzip level 1-9", n / 4),
            ("bgzip many blocks", n / 40),
            ("view -b", n / 8),
        ],
    );
}
