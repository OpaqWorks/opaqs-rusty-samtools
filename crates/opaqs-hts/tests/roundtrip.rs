//! Round trips over every `*.sam` of the upstream test suites (`htslib-1.25/test/**` and
//! `test/dat/**`): SAM -> records -> SAM, SAM -> BAM -> records -> SAM, and the SAM output
//! read again must be a fixed point. Files htslib refuses, or whose records BAM cannot hold,
//! are listed in `EXPECTED` with the first error line they must produce.
//!
//! Upstream sources: `../../third_party/samtools-1.25` from this crate, or
//! the folder in `OPAQS_SAMTOOLS_SRC`.
#![allow(clippy::too_many_lines)]

use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::{HtsFile, HtsWriter, OutFormat};
use opaqs_hts::log::Log;
use opaqs_hts::record::Bam1;
use std::path::{Path, PathBuf};

fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

fn collect(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    let mut v: Vec<PathBuf> = rd.filter_map(|e| e.ok().map(|e| e.path())).collect();
    v.sort();
    for p in v {
        if p.is_dir() {
            collect(&p, out);
        } else if p.extension().is_some_and(|e| e == "sam") {
            out.push(p);
        }
    }
}

/// Every upstream SAM file, relative to the source root.
pub fn sam_files() -> Vec<(String, PathBuf)> {
    let root = src_dir();
    let mut v = Vec::new();
    collect(&root.join("htslib-1.25").join("test"), &mut v);
    collect(&root.join("test").join("dat"), &mut v);
    assert!(
        v.len() > 150,
        "upstream SAM fixtures not found under {}",
        root.display()
    );
    v.into_iter()
        .map(|p| {
            let rel = p
                .strip_prefix(&root)
                .map(|r| r.to_string_lossy().replace('\\', "/"))
                .unwrap_or_default();
            (rel, p)
        })
        .collect()
}

/// Files that do not round trip by design, with the stage and the first error line:
/// the long-reference tests hold positions past 2^31, which BAM cannot store (htslib
/// `bam_write1` refuses them with this message; SAM keeps them).
const EXPECTED: &[(&str, &str, &str)] = &[
    (
        "htslib-1.25/test/longrefs/longref.sam",
        "write-bam",
        "[E::bam_write1] Positional data is too large for BAM format",
    ),
    (
        "htslib-1.25/test/longrefs/longref_itr.expected.sam",
        "write-bam",
        "[E::bam_write1] Positional data is too large for BAM format",
    ),
    (
        "htslib-1.25/test/longrefs/longref_multi.expected.sam",
        "write-bam",
        "[E::bam_write1] Positional data is too large for BAM format",
    ),
];

struct Read {
    hdr: SamHdr,
    recs: Vec<Bam1>,
    err: String,
    end: i32,
    hdr_ok: bool,
}

fn read_all(path: &Path) -> Read {
    let mut errb = Vec::new();
    let mut log = Log::new(&mut errb);
    let mut fp = HtsFile::open(&path.to_string_lossy(), None, None, &mut log).expect("open");
    let (mut hdr, hdr_ok) = match fp.hdr_read(&mut log) {
        Ok(h) => (h, true),
        Err(_) => (SamHdr::new(), false),
    };
    let mut recs = Vec::new();
    let mut end = -1;
    if hdr_ok {
        loop {
            let mut b = Bam1::default();
            let r = fp.read1(&mut hdr, &mut b, &mut log);
            if r < 0 {
                end = r;
                break;
            }
            recs.push(b);
        }
    }
    Read {
        hdr,
        recs,
        err: String::from_utf8_lossy(&errb).into_owned(),
        end,
        hdr_ok,
    }
}

fn write(hdr: &SamHdr, recs: &[Bam1], fmt: OutFormat) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    let mut errb = Vec::new();
    let ok = {
        let mut log = Log::new(&mut errb);
        let mut w = HtsWriter::new(Box::new(&mut out), fmt);
        let mut ok = w.hdr_write(hdr).is_ok();
        for b in recs {
            if ok && w.write1(hdr, b, &mut log).is_err() {
                ok = false;
            }
        }
        ok && w.close().is_ok()
    };
    let e = String::from_utf8_lossy(&errb).into_owned();
    if ok && e.is_empty() { Ok(out) } else { Err(e) }
}

/// One file through every stage: `Err((stage, stderr))` at the first that fails.
fn round_trip(path: &Path) -> Result<(), (&'static str, String)> {
    let r = read_all(path);
    if !r.hdr_ok || r.end != -1 {
        return Err(("read", r.err));
    }
    let sam1 = write(&r.hdr, &r.recs, OutFormat::Sam).map_err(|e| ("write-sam", e))?;
    let bam = write(&r.hdr, &r.recs, OutFormat::Bam(-1)).map_err(|e| ("write-bam", e))?;
    let dir = tempfile::tempdir().expect("tmp");
    let pb = dir.path().join("x.bam");
    std::fs::write(&pb, &bam).expect("write");
    let back = read_all(&pb);
    if !back.hdr_ok || back.end != -1 {
        return Err(("read-our-bam", back.err));
    }
    if back.recs.len() != r.recs.len() {
        return Err((
            "bam-count",
            format!("{} vs {}", back.recs.len(), r.recs.len()),
        ));
    }
    for (i, (a, b)) in r.recs.iter().zip(&back.recs).enumerate() {
        if a != b {
            return Err(("bam-record", format!("record {i}: {a:?}\n vs {b:?}")));
        }
    }
    let sam2 = write(&back.hdr, &back.recs, OutFormat::Sam).map_err(|e| ("write-sam2", e))?;
    if sam1 != sam2 {
        return Err((
            "sam-vs-bam",
            format!(
                "{}\n----\n{}",
                String::from_utf8_lossy(&sam1),
                String::from_utf8_lossy(&sam2)
            ),
        ));
    }
    let ps = dir.path().join("y.sam");
    std::fs::write(&ps, &sam1).expect("write");
    let again = read_all(&ps);
    if !again.hdr_ok || again.end != -1 {
        return Err(("read-our-sam", again.err));
    }
    let sam3 = write(&again.hdr, &again.recs, OutFormat::Sam).map_err(|e| ("write-sam3", e))?;
    if sam1 != sam3 {
        return Err((
            "fixed-point",
            format!(
                "{}\n----\n{}",
                String::from_utf8_lossy(&sam1),
                String::from_utf8_lossy(&sam3)
            ),
        ));
    }
    Ok(())
}

#[test]
fn every_upstream_sam_round_trips() {
    let mut failures: Vec<String> = Vec::new();
    let mut seen_expected = Vec::new();
    let mut checked = 0;
    for (rel, path) in sam_files() {
        let exp = EXPECTED.iter().find(|(f, _, _)| *f == rel);
        match (round_trip(&path), exp) {
            (Ok(()), None) => checked += 1,
            (Ok(()), Some(_)) => {
                failures.push(format!("{rel}: listed in EXPECTED but round-trips"));
            }
            (Err((stage, err)), Some((_, want_stage, want))) => {
                let first = err.lines().next().unwrap_or("");
                if stage != *want_stage || first != *want {
                    failures.push(format!(
                        "{rel}: expected {want_stage} / {want:?}, got {stage} / {first:?}"
                    ));
                }
                seen_expected.push(rel);
            }
            (Err((stage, err)), None) => failures.push(format!("{rel}: {stage}: {err}")),
        }
    }
    assert!(
        failures.is_empty(),
        "{} files failed:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(
        seen_expected.len(),
        EXPECTED.len(),
        "some EXPECTED files were not found"
    );
    assert!(checked > 100, "only {checked} files round-tripped");
}
