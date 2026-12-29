//! What the header of a file may name as its reference (`cram_populate_ref`): a local file by
//! `UR`, a sequence by its MD5 in `M5`, and nothing else.
use opaqs_hts::cram::refs::RefStore;
use opaqs_hts::header::SamHdr;
use opaqs_hts::log::Log;
use std::path::PathBuf;

/// The bases 1-8 of `c1` as a header with `tags` on its `@SQ` line gives them, and what was
/// logged.
fn bases(tags: &str) -> (Option<Vec<u8>>, String) {
    let mut err = Vec::new();
    let got = {
        let mut log = Log::new(&mut err);
        let mut h = SamHdr::new();
        h.add_lines(format!("@SQ\tSN:c1\tLN:8\t{tags}\n").as_bytes(), &mut log)
            .expect("header");
        if h.hrecs.is_none() {
            h.fill_hrecs(&mut log).expect("header lines");
        }
        let mut st = RefStore::new(h.hrecs.as_ref());
        st.get_ref(&mut h, 0, 1, 8, &mut log)
            .map(|v| v.data.to_vec())
    };
    (got, String::from_utf8_lossy(&err).into_owned())
}

/// A folder in the build tree with `ref.fa` (and its `.fai`) and the bare sequence `seq`.
fn folder() -> (tempfile::TempDir, PathBuf) {
    let d = tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp");
    let p = d.path().to_path_buf();
    std::fs::write(p.join("ref.fa"), ">c1\nACGTTGCA\n").expect("ref.fa");
    std::fs::write(p.join("ref.fa.fai"), "c1\t8\t4\t8\t9\n").expect("ref.fa.fai");
    std::fs::write(p.join("seq"), "ACGTTGCA").expect("seq");
    (d, p)
}

/// `UR` of a local file is read; the same file by a device name (`\\?\C:\...`, which goes the
/// way of `\\host\share` without a host to contact) is not opened.
#[cfg(windows)]
#[test]
fn a_ur_tag_never_reaches_the_network_or_a_device() {
    let (_d, p) = folder();
    let fa = p.join("ref.fa").to_string_lossy().into_owned();
    for ur in [fa.clone(), format!("file:{fa}")] {
        let (got, err) = bases(&format!("UR:{ur}"));
        assert_eq!(got.as_deref(), Some(&b"ACGTTGCA"[..]), "{ur}: {err}");
    }
    // the full path as Windows gives it: \\?\C:\...
    let dev = std::fs::canonicalize(&fa).expect("ref.fa");
    let dev = dev.to_string_lossy().into_owned();
    assert!(dev.starts_with(r"\\?\"), "{dev}");
    for ur in [
        dev.clone(),
        format!("file:{dev}"),
        format!("{fa}##idx##{dev}.fai"),
    ] {
        let (got, err) = bases(&format!("UR:{ur}"));
        assert_eq!(got, None, "{ur}");
        assert!(
            err.contains("names a network or device path")
                && err.contains("Failed to populate reference \"c1\""),
            "{ur}: {err}"
        );
    }
}

/// An `M5` tag goes into a path only when it is an MD5. C looks for a file of any name it
/// holds (its search ends at `./`).
#[test]
fn an_m5_tag_that_is_no_md5_names_no_file() {
    let (_d, p) = folder();
    let seq = p.join("seq").to_string_lossy().replace('\\', "/");
    let (got, err) = bases(&format!("M5:{seq}"));
    assert_eq!(got, None, "{err}");
    assert!(err.contains("The M5 tag of @SQ c1 is not an MD5"), "{err}");
    // beside a UR that does not hold the reference either, the M5 string stays unused
    std::fs::write(p.join("other.fa"), ">c2\nACGTTGCA\n").expect("other.fa");
    std::fs::write(p.join("other.fa.fai"), "c2\t8\t4\t8\t9\n").expect("other.fa.fai");
    let other = p.join("other.fa").to_string_lossy().into_owned();
    let (got, err) = bases(&format!("M5:{seq}\tUR:{other}"));
    assert!(got.is_none_or(|b| b.is_empty()), "{err}");
    assert!(!err.contains(&seq), "{err}");
}
