//! The built EXE on outputs it cannot write or must not touch, and on damaged CRAM files
//!: a lost write never ends in exit 0, an output never overwrites a file
//! that is still to be read, a damaged container header is not the end of the file.
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::doc_markdown,
    clippy::format_push_string,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::too_many_lines
)]
use opaqs_hts::cram::io::{ITF8_BYTES, ltf8_bytes};
use std::collections::BTreeMap;
use std::path::Path;
use std::process::{Command, Stdio};

fn tmpdir() -> tempfile::TempDir {
    tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp")
}

/// One run in `dir`: exit status, stdout, stderr. No reference is ever looked up outside it.
fn run(dir: &Path, args: &[&str], stdin: Option<&str>) -> (i32, Vec<u8>, String) {
    let input = match stdin {
        Some(f) => Stdio::from(std::fs::File::open(dir.join(f)).expect("stdin")),
        None => Stdio::null(),
    };
    let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(dir)
        .env("REF_PATH", dir.join("none"))
        .env("REF_CACHE", dir.join("none"))
        .stdin(input)
        .output()
        .expect("run");
    (
        o.status.code().unwrap_or(-1),
        o.stdout,
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

fn ok(dir: &Path, args: &[&str]) {
    let (code, _, err) = run(dir, args, None);
    assert_eq!(code, 0, "{args:?}: {err}");
}

/// `in.sam`, `in.bam` (with `in.bam.bai`), `b.bam`, `ref.fa` (with `ref.fa.fai`), `p.bed`.
fn inputs(p: &Path) {
    let mut sam =
        String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:60\n@RG\tID:g1\n@RG\tID:g2\n");
    for i in 0..6 {
        sam.push_str(&format!(
            "r{i}\t0\tc1\t{}\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:g{}\n",
            1 + 4 * i,
            1 + i / 3
        ));
    }
    std::fs::write(p.join("in.sam"), sam).expect("in.sam");
    std::fs::write(p.join("ref.fa"), format!(">c1\n{}\n", "ACGT".repeat(15))).expect("ref.fa");
    std::fs::write(
        p.join("p.bed"),
        "c1\t0\t4\tx_LEFT\t60\t+\nc1\t40\t48\tx_RIGHT\t60\t-\n",
    )
    .expect("p.bed");
    ok(p, &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]);
    ok(p, &["index", "in.bam"]);
    ok(p, &["faidx", "ref.fa"]);
    std::fs::copy(p.join("in.bam"), p.join("b.bam")).expect("b.bam");
}

/// `in.sam` as CRAM without a reference, a container for every record.
fn cram(p: &Path, name: &str) -> Vec<u8> {
    let o = "cram,version=3.0,no_ref=1,seqs_per_slice=1";
    ok(p, &["view", "--no-PG", "-O", o, "-o", name, "in.sam"]);
    std::fs::read(p.join(name)).expect("cram")
}

/// Every write to the file fails while the guard lives, as on a full disk: `/dev/full`, or on
/// Windows, which has no such device, a file whose bytes another handle has locked (the open
/// succeeds, each write fails).
struct Unwritable(#[allow(dead_code)] Option<std::fs::File>);

fn unwritable(dir: &Path, name: &str) -> (String, Unwritable) {
    if cfg!(windows) {
        let f = std::fs::File::create(dir.join(name)).expect("locked file");
        f.lock().expect("lock");
        (name.to_string(), Unwritable(Some(f)))
    } else {
        let _ = std::fs::remove_file(dir.join(name));
        #[cfg(unix)]
        std::os::unix::fs::symlink("/dev/full", dir.join(name)).expect("link");
        (name.to_string(), Unwritable(None))
    }
}

/// A command run inside this process, with a stream as standard input and another as standard
/// output.
fn run_with(
    args: &[&str],
    stdin: &mut dyn std::io::Read,
    stdout: &mut dyn std::io::Write,
) -> (i32, String) {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().map(|s| (*s).to_string()));
    let mut err = Vec::new();
    let code = opaqs_samtools::bamtk::run(
        &argv,
        &mut opaqs_samtools::Io {
            stdin: opaqs_samtools::StdinSource::Stream(stdin),
            stdin_is_tty: false,
            stdout,
            stderr: &mut err,
            posixly_correct: false,
        },
    );
    (code, String::from_utf8_lossy(&err).into_owned())
}

/// A disk with room for so many bytes.
struct Room(usize, Vec<u8>);

impl std::io::Write for Room {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.1.len() + b.len() > self.0 {
            return Err(std::io::ErrorKind::StorageFull.into());
        }
        self.1.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// `cat` of CRAM files and `reset` write their buffered tail and the EOF container when the
/// output is closed; C looks at no result of that close (bam_cat.c:685, reset.c:624), so a
/// disk that fills up there gave a cut file and exit 0. So does `split` of an input sorted by
/// its tag, which closes each output when the next tag comes (bam_split.c). Nothing here is
/// a named file: the output is a writer with room for all bytes but the last (for `split`
/// the first read group is called `-`, so its file is standard output).
#[test]
fn a_close_that_fails_is_reported() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    cram(p, "x.cram");
    let name = |f: &str| p.join(f).to_string_lossy().replace('\\', "/");
    let (x, s, rg) = (name("x.cram"), name("in.sam"), name("rg.sam"));
    let sam = std::fs::read_to_string(p.join("in.sam")).expect("in.sam");
    let sam = sam
        .replace("SO:coordinate", "SO:unsorted\tSS:unsorted:RG:x")
        .replace("ID:g1", "ID:-")
        .replace("RG:Z:g1", "RG:Z:-")
        .replace("g2", &name("second.sam"));
    std::fs::write(p.join("rg.sam"), sam).expect("rg.sam");
    let mut wrong = Vec::new();
    for (args, message) in [
        (
            &["cat", "--no-PG", &x, &x][..],
            "samtools cat: error closing output file '-'",
        ),
        (
            &["reset", "--no-PG", &s],
            "samtools reset: error closing output file '-'",
        ),
        (
            &["split", "--no-PG", "-f", "%!", &rg],
            "samtools split: Error on closing output file \"-\"",
        ),
    ] {
        let mut all = Room(usize::MAX, Vec::new());
        let (code, err) = run_with(args, &mut std::io::empty(), &mut all);
        assert!(code == 0 && all.1.len() > 1, "{args:?}: {err}");
        let mut room = Room(all.1.len() - 1, vec![]);
        let (code, err) = run_with(args, &mut std::io::empty(), &mut room);
        if code != 1 || !err.contains(message) {
            wrong.push(format!("{args:?}: exit {code}: {err}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// An input that gives its first bytes and then a read error, as a failing disk or a lost
/// network drive does.
struct Failing(Vec<u8>, usize);

impl std::io::Read for Failing {
    fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
        let n = b.len().min(self.0.len() - self.1);
        if n == 0 {
            return Err(std::io::Error::other("read error"));
        }
        b[..n].copy_from_slice(&self.0[self.1..self.1 + n]);
        self.1 += n;
        Ok(n)
    }
}

/// Ledger D17: a read error is not the end of the input. `cat` of BAM files takes C's -1 for
/// it (bam_cat.c:761), `cat` and `reheader` of CRAM files a container whose length does not
/// read.
#[test]
fn a_read_error_is_not_the_end_of_the_input() {
    let t = tmpdir();
    let p = t.path();
    // enough records that the error comes long after the open, which reads ahead
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:9000\n");
    let mut x = 1u32;
    for i in 0..1500 {
        let seq: String = (0..100)
            .map(|_| {
                x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                char::from(b"ACGT"[(x >> 16) as usize % 4])
            })
            .collect();
        text.push_str(&format!(
            "r{i}\t0\tc1\t{}\t60\t100M\t*\t0\t0\t{seq}\t*\n",
            i + 1
        ));
    }
    std::fs::write(p.join("in.sam"), text).expect("in.sam");
    ok(p, &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]);
    let bam = std::fs::read(p.join("in.bam")).expect("in.bam");
    let whole = cram(p, "x.cram");
    let third = containers(&whole)[1000].0;
    assert!(bam.len() > 40_000 && third > 40_000);
    let sam = p.join("in.sam").to_string_lossy().into_owned();
    let mut wrong = Vec::new();
    for (args, data, message) in [
        // all the records, and the error where the EOF block should be
        (
            &["cat", "--no-PG", "-"][..],
            &bam[..bam.len() - 28],
            "samtools cat: error reading file '-'",
        ),
        (
            &["cat", "--no-PG", "-"],
            &whole[..third],
            "[E::cram_read_container] Error reading the input",
        ),
        (
            &["reheader", "--no-PG", &sam, "-"],
            &whole[..third],
            "[E::cram_read_container] A container does not read",
        ),
    ] {
        let mut out = Room(usize::MAX, Vec::new());
        let (code, err) = run_with(args, &mut Failing(data.to_vec(), 0), &mut out);
        if code == 0 || !err.contains(message) {
            wrong.push(format!("{args:?}: exit {code}: {err}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The last write of an output is made when it is closed. No command that has written all
/// but that may end with exit status 0 (C looks at no result of the writes or the close in
/// `markdup -f`, `ampliconclip -f`, `ampliconstats -o` and `stats -S`).
#[test]
fn a_write_that_is_lost_is_never_exit_0() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    let (full, _guard) = unwritable(p, "full");
    let (stat, _guard2) = unwritable(p, "st_g1.bamstat");
    let f = full.as_str();
    let mut wrong = Vec::new();
    for (args, names) in [
        (&["cat", "--no-PG", "-o", f, "in.bam", "b.bam"][..], "cat"),
        (&["view", "-b", "-o", f, "in.sam"], f),
        (
            &[
                "view",
                "-C",
                "--output-fmt-option",
                "no_ref=1",
                "-o",
                f,
                "in.sam",
            ],
            "full",
        ),
        (&["markdup", "-f", f, "in.bam", "o.bam"], f),
        (&["markdup", "-f", f, "--json", "in.bam", "o.bam"], f),
        (
            &[
                "ampliconclip",
                "-b",
                "p.bed",
                "-f",
                f,
                "-o",
                "o.bam",
                "in.bam",
            ],
            f,
        ),
        (
            &[
                "ampliconclip",
                "-b",
                "p.bed",
                "--primer-counts",
                f,
                "-o",
                "o.bam",
                "in.bam",
            ],
            f,
        ),
        (&["ampliconstats", "-o", f, "p.bed", "in.bam"], f),
        (&["depth", "-a", "-o", f, "in.bam"], f),
        (&["coverage", "-o", f, "in.bam"], f),
        (&["mpileup", "-o", f, "in.bam"], f),
        (&["consensus", "-o", f, "in.bam"], "consensus"),
        (&["samples", "-o", f, "in.bam"], "flush output"),
        (&["dict", "-o", f, "ref.fa"], f),
        (&["checksum", "-o", f, "in.bam"], "checksum"),
        (&["stats", "-S", "RG", "-P", "st", "in.bam"], &stat),
    ] {
        let (code, _, err) = run(p, args, None);
        if code <= 0 || !err.contains(names) {
            wrong.push(format!("{args:?}: exit {code}: {err}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

fn files(p: &Path) -> BTreeMap<String, Vec<u8>> {
    std::fs::read_dir(p)
        .expect("dir")
        .map(|e| {
            let e = e.expect("entry");
            (
                e.file_name().to_string_lossy().into_owned(),
                std::fs::read(e.path()).unwrap_or_default(),
            )
        })
        .collect()
}

/// Ledger D17 (f): an output, the second output, an index or a counts file that is a file
/// the command still has to read is refused; every input stays as it was.
#[test]
fn an_output_never_overwrites_a_file_still_to_be_read() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    std::fs::write(p.join("list"), "b.bam\nin.bam\n").expect("list");
    std::fs::copy(p.join("in.bam"), p.join("x.0.bam")).expect("copy");
    std::fs::copy(p.join("in.bam"), p.join("st_g2.bamstat")).expect("copy");
    let before = files(p);
    let mut wrong = Vec::new();
    for (args, stdin) in [
        (&["view", "-b", "-o", "in.bam", "in.bam"][..], None),
        (&["view", "-b", "-o", "./in.bam", "in.bam"], None),
        (
            &[
                "view",
                "-b",
                "-o",
                "in.bam##idx##o.bai",
                "--write-index",
                "in.bam",
            ],
            None,
        ),
        (
            &[
                "view",
                "-b",
                "-o",
                "o.bam##idx##in.bam",
                "--write-index",
                "in.bam",
            ],
            None,
        ),
        (
            &["view", "-f", "4", "-o", "o.sam", "-U", "in.bam", "in.bam"],
            None,
        ),
        (&["view", "-c", "-o", "in.bam", "in.bam"], None),
        (
            &["view", "--save-counts", "in.bam", "-o", "o.sam", "in.bam"],
            None,
        ),
        (
            &[
                "view",
                "-o",
                "in.bam.bai",
                "-X",
                "in.bam",
                "in.bam.bai",
                "c1",
            ],
            None,
        ),
        (&["view", "-T", "ref.fa", "-o", "ref.fa", "in.sam"], None),
        (
            &[
                "merge",
                "-f",
                "--write-index",
                "-o",
                "o.bam##idx##b.bam",
                "in.bam",
                "b.bam",
            ],
            None,
        ),
        (
            &["markdup", "--write-index", "in.bam", "o.bam##idx##in.bam"],
            None,
        ),
        (
            &[
                "addreplacerg",
                "--write-index",
                "-r",
                "ID:x",
                "-o",
                "o.bam##idx##in.bam",
                "in.bam",
            ],
            None,
        ),
        (
            &[
                "depad",
                "--write-index",
                "-T",
                "ref.fa",
                "-o",
                "o.bam##idx##in.bam",
                "in.bam",
            ],
            None,
        ),
        (&["depth", "-o", "in.bam", "in.bam"], None),
        (&["depth", "-o", "./b.bam", "-f", "list"], None),
        (&["coverage", "-o", "in.bam", "in.bam"], None),
        (&["coverage", "-o", "./b.bam", "-b", "list"], None),
        (&["mpileup", "-o", "in.bam", "in.bam"], None),
        (&["mpileup", "-o", "ref.fa", "-f", "ref.fa", "in.bam"], None),
        (&["consensus", "-o", "in.bam", "in.bam"], None),
        (
            &["consensus", "-T", "ref.fa", "-o", "ref.fa", "in.bam"],
            None,
        ),
        (&["samples", "-o", "in.bam", "in.bam"], None),
        (&["samples", "-o", "in.bam"], Some("list")),
        (&["samples", "-o", "ref.fa", "-f", "ref.fa", "in.bam"], None),
        (&["dict", "-o", "./ref.fa", "ref.fa"], None),
        (&["faidx", "-o", "./ref.fa", "ref.fa", "c1"], None),
        (&["phase", "-b", "x", "x.0.bam"], None),
        (&["stats", "-S", "RG", "-P", "st", "st_g2.bamstat"], None),
        (
            &[
                "split",
                "-f",
                "s_%!.sam",
                "-u",
                "in.bam##idx##o.bai",
                "in.bam",
            ],
            None,
        ),
        (
            &[
                "split",
                "-f",
                "s_%!.bam##idx##in.bam",
                "--write-index",
                "in.bam",
            ],
            None,
        ),
    ] {
        let (code, _, err) = run(p, args, stdin);
        let said = err.contains("is the same file as the input \"")
            || err.contains("Same input/output")
            || err.contains("is the input or an output already opened");
        if code != 1 || !said {
            wrong.push(format!("{args:?}: exit {code}: {err}"));
        }
        for (n, d) in &before {
            if std::fs::read(p.join(n)).expect("input") != *d {
                wrong.push(format!("{args:?}: {n} is overwritten"));
                std::fs::write(p.join(n), d).expect("restore");
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// An output that exists already and is no input is replaced whole, also where the port
/// opens it before it knows its inputs.
#[test]
fn an_output_that_exists_is_replaced() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    let old = "old line\n".repeat(1000);
    for args in [
        &["depth", "-o", "o.txt", "in.bam"][..],
        &["consensus", "-o", "o.txt", "in.bam"],
        &["samples", "-o", "o.txt", "in.bam"],
        &["view", "--write-index", "-o", "o.bam##idx##o.txt", "in.bam"],
    ] {
        std::fs::write(p.join("o.txt"), &old).expect("old");
        ok(p, args);
        let new = std::fs::read(p.join("o.txt")).expect("new");
        assert!(
            !new.is_empty() && !new.windows(8).any(|w| w == b"old line"),
            "{args:?}"
        );
    }
}

/// The containers of a CRAM 3 file: where each starts and where its header ends.
fn containers(d: &[u8]) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    let mut at = 26;
    while at + 4 <= d.len() {
        let end = header_end(d, at);
        let len = i32::from_le_bytes(d[at..at + 4].try_into().expect("length"));
        v.push((at, end));
        at = end + len as usize;
    }
    v
}

/// The end of the container header at `at`, its CRC32 included.
fn header_end(d: &[u8], at: usize) -> usize {
    let itf8 = |p: &mut usize| {
        let n = ITF8_BYTES[usize::from(d[*p] >> 4)];
        let v = if n == 1 { u32::from(d[*p]) } else { 0 };
        *p += n;
        v
    };
    let mut p = at + 4;
    for _ in 0..4 {
        itf8(&mut p);
    }
    for _ in 0..2 {
        p += ltf8_bytes(d[p]);
    }
    itf8(&mut p);
    for _ in 0..itf8(&mut p) {
        itf8(&mut p);
    }
    p + 4
}

/// Ledger D17: a container header that does not read, or that the file ends in, is no end of
/// the file: `index` fails and leaves no index (C writes a short one, exit 0). A file that
/// ends after a whole container is indexed as in C, with the EOF block or without.
#[test]
fn index_leaves_no_index_of_a_damaged_cram() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    let whole = cram(p, "x.cram");
    let cs = containers(&whole);
    // the header, six records, the EOF container
    assert_eq!(cs.len(), 8);
    let (at, _) = cs[4];
    let mut flipped = whole.clone();
    flipped[at + 6] ^= 1;
    for (what, d) in [
        ("a wrong CRC32", flipped),
        ("cut in a header", whole[..at + 9].to_vec()),
        ("cut in its first bytes", whole[..at + 2].to_vec()),
    ] {
        std::fs::write(p.join("bad.cram"), d).expect("bad.cram");
        let (code, _, err) = run(p, &["index", "bad.cram"], None);
        assert!(
            code == 1 && err.contains("is damaged or cut short"),
            "{what}: exit {code}: {err}"
        );
        assert!(
            !p.join("bad.cram.crai").exists(),
            "{what}: an index is left"
        );
    }
    let lines = |f: &str| {
        let mut s = String::new();
        let d = std::fs::read(p.join(f)).expect("crai");
        std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&d[..]), &mut s)
            .expect("gzip");
        s.lines().count()
    };
    ok(p, &["index", "x.cram"]);
    assert_eq!(lines("x.cram.crai"), 6);
    std::fs::write(p.join("cut.cram"), &whole[..at]).expect("cut.cram");
    ok(p, &["index", "cut.cram"]);
    assert_eq!(lines("cut.cram.crai"), 3);
    // a stray byte or two after the EOF container: nothing is lost
    std::fs::write(p.join("cut.cram"), [&whole[..], b"\n\n"].concat()).expect("cut.cram");
    ok(p, &["index", "cut.cram"]);
    assert_eq!(lines("cut.cram.crai"), 6);
}

/// The two other walks over the containers of a file stop at a damaged header with an error
/// too (ledger D17): `cram-size`, and `reference -e`, which wrote the reference of the
/// containers before it, exit 0.
#[test]
fn a_walk_over_a_damaged_cram_is_an_error() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    let o = "cram,version=3.0,embed_ref=1,seqs_per_slice=1";
    let w = [
        "view", "--no-PG", "-T", "ref.fa", "-O", o, "-o", "x.cram", "in.sam",
    ];
    ok(p, &w);
    let mut d = std::fs::read(p.join("x.cram")).expect("x.cram");
    let (at, _) = containers(&d)[4];
    d[at + 6] ^= 1;
    std::fs::write(p.join("bad.cram"), &d).expect("bad.cram");
    for args in [&["cram-size"][..], &["reference", "-e"]] {
        ok(p, &[args, &["x.cram"]].concat());
        let (code, _, err) = run(p, &[args, &["bad.cram"]].concat(), None);
        // `reference` gives C's -1 back
        assert!(
            code != 0 && err.contains("A container header does not read"),
            "{args:?}: exit {code}: {err}"
        );
    }
}

/// `reheader -i` keeps the total size of the header container and blanks out what the new
/// header does not fill. A length that leads into the data after it (its CRC32 right) is
/// refused before a byte is written (ledger D17; C blanks out the data).
#[test]
fn reheader_in_place_leaves_a_damaged_cram_alone() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    let whole = cram(p, "x.cram");
    std::fs::write(
        p.join("h.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:60\n@RG\tID:g1\n@RG\tID:g2\n",
    )
    .expect("h.sam");
    let args = ["reheader", "-P", "-i", "h.sam", "bad.cram"];
    let len = i32::from_le_bytes(whole[26..30].try_into().expect("length"));
    let end = header_end(&whole, 26);
    for change in [7i32, 1 << 20, -9] {
        let mut d = whole.clone();
        d[26..30].copy_from_slice(&(len + change).to_le_bytes());
        let crc = opaqs_hts::deflate::crc32(0, &d[26..end - 4]);
        d[end - 4..end].copy_from_slice(&crc.to_le_bytes());
        std::fs::write(p.join("bad.cram"), &d).expect("bad.cram");
        let (code, _, err) = run(p, &args, None);
        assert_ne!(code, 0, "{change}: {err}");
        // a length past the end of the file does not open at all
        assert!(
            err.contains("the file is damaged and is left as it is")
                || change == 1 << 20 && err.contains("fail to open file"),
            "{change}: {err}"
        );
        assert!(
            std::fs::read(p.join("bad.cram")).expect("bad.cram") == d,
            "{change}: the file is changed"
        );
    }
    // the whole file, and one with nothing but its header, are rewritten
    let first = containers(&whole)[1].0;
    for d in [&whole[..], &whole[..first]] {
        std::fs::write(p.join("bad.cram"), d).expect("bad.cram");
        let (code, _, err) = run(p, &args, None);
        assert_eq!(code, 0, "{err}");
        let new = std::fs::read(p.join("bad.cram")).expect("bad.cram");
        assert!(new.len() == d.len() && new[first..] == d[first..] && new != d);
    }
}

/// A record the CRAM encoder refuses without an errno of its own: C's commands print the
/// global one, which an NM tag that is no number leaves at EINVAL (`bam_aux2i_end`,
/// cram_encode.c:1189) after every lookup of a missing tag has set ENOENT. Measured on
/// samtools 1.25 with this input.
#[test]
fn a_failed_cram_write_names_the_errno_the_encoder_left() {
    let t = tmpdir();
    let p = t.path();
    let mut sam = String::from("@SQ\tSN:c1\tLN:60\n");
    for i in 0..3 {
        let pos = 1 + 4 * i;
        sam.push_str(&format!(
            "r{i}\t0\tc1\t{pos}\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tNM:Z:x\n"
        ));
    }
    std::fs::write(p.join("nm.sam"), sam).expect("nm.sam");
    let fmt = "cram,seqs_per_slice=1";
    for (args, said) in [
        (
            vec!["addreplacerg", "-r", "@RG\tID:g", "-O", fmt, "nm.sam"],
            "samtools addreplacerg: [readgroupise] Could not write read to output file",
        ),
        (
            vec!["rmdup", "-s", "--output-fmt", fmt, "nm.sam", "-"],
            "samtools rmdup: failed to write record",
        ),
        (
            vec!["fixmate", "-O", fmt, "nm.sam", "-"],
            "samtools fixmate: Couldn't write to output file",
        ),
    ] {
        let (code, _, err) = run(p, &args, None);
        assert_eq!(code, 1, "{args:?}: {err}");
        let last = err.lines().last().unwrap_or_default();
        assert_eq!(last, format!("{said}: Invalid argument"), "{args:?}: {err}");
    }
}

/// A damaged index that leads to a negative offset: `hseek` leaves EINVAL on the stream, and
/// `hclose` makes it the errno of `consensus`' close message, whatever errno was before
/// (hfile.c). Measured on samtools 1.25 with this file.
#[test]
fn consensus_names_the_errno_of_a_failed_seek() {
    let t = tmpdir();
    let p = t.path();
    inputs(p);
    cram(p, "x.cram");
    ok(p, &["index", "x.cram"]);
    // contig, start, span, offset of the container, offset and size of the slice
    std::fs::write(p.join("alt.crai"), "0\t1\t8\t-5\t199\t106\n").expect("alt.crai");
    for mode in ["bayesian", "simple"] {
        let name = "x.cram##idx##alt.crai";
        let (code, _, err) = run(p, &["consensus", "-m", mode, "-r", "c1", name], None);
        assert_eq!(code, 1, "{err}");
        assert!(
            err.contains(&format!(
                "samtools consensus: Closing input file \"{name}\": Invalid argument\n"
            )),
            "{mode}: {err}"
        );
    }
}
