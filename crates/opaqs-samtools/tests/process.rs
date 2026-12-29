//! The built EXE as a process: what `main.rs` adds around the commands.
use std::fmt::Write as _;
use std::io::Read;
use std::process::{Command, Stdio};

/// A closed stdout pipe ends the process at once with status 141 and nothing on stderr, as
/// SIGPIPE ends the C program on Linux (instead of decoding the rest of the input).
#[test]
fn a_closed_stdout_pipe_ends_the_process_with_141() {
    let dir = tempfile::tempdir().expect("tmp");
    let p = dir.path().join("big.sam");
    let mut s = String::from("@SQ\tSN:c1\tLN:1000000\n");
    let rec = "r\t0\tc1\t1\t60\t50M\t*\t0\t0\t\
               ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\t*\n";
    while s.len() < 6 * 1024 * 1024 {
        s.push_str(rec);
    }
    std::fs::write(&p, &s).expect("write");
    let mut child = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(["head", "-n", "100000000"])
        .arg(&p)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run");
    let mut out = child.stdout.take().expect("stdout");
    let mut first = [0u8; 1000];
    out.read_exact(&mut first).expect("read");
    assert!(first.starts_with(b"@SQ\tSN:c1\tLN:1000000\nr\t0\tc1"));
    drop(out);
    let mut err = child.stderr.take().expect("stderr");
    let reader = std::thread::spawn(move || {
        let mut e = Vec::new();
        let _ = err.read_to_end(&mut e);
        e
    });
    let st = child.wait().expect("wait");
    let e = reader.join().expect("stderr");
    assert_eq!(
        st.code(),
        Some(141),
        "stderr: {}",
        String::from_utf8_lossy(&e)
    );
    assert!(e.is_empty(), "stderr: {}", String::from_utf8_lossy(&e));
}

fn run_in(dir: &std::path::Path, args: &[&str], stdin: Option<&str>) -> (i32, String, String) {
    let input = match stdin {
        Some(f) => Stdio::from(std::fs::File::open(dir.join(f)).expect("stdin")),
        None => Stdio::null(),
    };
    let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(dir)
        .stdin(input)
        .output()
        .expect("run");
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// G4: `view -t LIST` follows `sam_hdr_build_from_sam_file` (header.c:1445-1488): a list
/// that cannot be read (a directory: Linux opens it, the read fails EISDIR) is "Error on
/// closing", then the header failure; `-t -` reads the list from standard input. The
/// faidx library reads a `.fai` / `.gzi` named "-" from standard input the same way.
#[test]
fn reference_lists_named_dir_or_dash() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::create_dir(p.join("adir")).expect("dir");
    std::fs::write(p.join("in.sam"), "q\t0\tc\t2\t9\t3M\t*\t0\t0\tACG\tIII\n").expect("sam");
    std::fs::write(p.join("l.fai"), "c\t8\tx\n").expect("fai");
    std::fs::write(p.join("r.fa"), ">c\nACGTACGT\n").expect("fa");
    std::fs::write(p.join("r.fai"), "c\t8\t3\t8\t9\n").expect("fai");
    assert_eq!(
        run_in(p, &["view", "-t", "adir", "in.sam"], None),
        (
            1,
            String::new(),
            "[E::sam_hdr_build_from_sam_file] Error on closing adir\n\
             [main_samview] fail to read the header from \"in.sam\".\n"
                .into()
        )
    );
    assert_eq!(
        run_in(
            p,
            &["view", "-h", "--no-PG", "-t", "-", "in.sam"],
            Some("l.fai")
        ),
        (
            0,
            "@SQ\tSN:c\tLN:8\nq\t0\tc\t2\t9\t3M\t*\t0\t0\tACG\tIII\n".into(),
            String::new()
        )
    );
    assert_eq!(
        run_in(
            p,
            &["faidx", "--fai-idx", "-", "r.fa", "c:2-3"],
            Some("r.fai")
        ),
        (0, ">c:2-3\nCG\n".into(), String::new())
    );
}

/// G5: an output name that is a directory fails as Linux `open(2)` does (EISDIR), and a
/// path through a file is ENOTDIR, in every command that opens files itself.
#[test]
fn output_names_fail_with_linux_errno() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::create_dir(p.join("adir")).expect("dir");
    std::fs::create_dir(p.join("o.fa.fai")).expect("dir");
    std::fs::write(p.join("in.sam"), "q\t4\t*\t0\t0\t*\t*\t0\t0\tACG\tIII\n").expect("sam");
    std::fs::write(p.join("r.fa"), ">c\nACGTACGT\n").expect("fa");
    let err = |a: &[&str]| {
        let (c, _, e) = run_in(p, a, None);
        (c, e)
    };
    assert_eq!(
        err(&["view", "-c", "-o", "adir", "in.sam"]),
        (
            1,
            "samtools view: can't create \"adir\": Is a directory\n".into()
        )
    );
    assert_eq!(
        err(&["view", "-c", "-o", "in.sam/x", "in.sam"]),
        (
            1,
            "samtools view: can't create \"in.sam/x\": Not a directory\n".into()
        )
    );
    assert_eq!(
        err(&["dict", "-o", "adir", "r.fa"]),
        (
            1,
            "samtools dict: Cannot open adir for writing: Is a directory\n".into()
        )
    );
    let (c, e) = err(&["faidx", "--write-index", "-o", "o.fa", "r.fa", "c"]);
    assert_eq!(c, 1);
    assert!(e.ends_with(": Is a directory\n"), "{e}");
}

/// G8: the `view` options that reach `fai_path` (`sam_view.c`: `if (fn_fai == 0 &&
/// ga.reference) fn_fai = fai_path(ga.reference)`): `-T`, `--reference` (separate or `=`
/// argument, abbreviated). The `.fai` is built and supplies the `@SQ` lines. With `-t`
/// given, `fai_path` is not called.
#[test]
fn view_reference_options_reach_fai_path() {
    for opts in [
        &["-T", "r.fa"][..],
        &["--reference", "r.fa"],
        &["--reference=r.fa"],
        &["--ref", "r.fa"],
    ] {
        let d = tempfile::tempdir().expect("tmp");
        let p = d.path();
        std::fs::write(p.join("in.sam"), "q\t0\tc\t2\t9\t3M\t*\t0\t0\tACG\tIII\n").expect("sam");
        std::fs::write(p.join("r.fa"), ">c\nACGTACGT\n").expect("fa");
        let mut a = vec!["view", "-h", "--no-PG"];
        a.extend_from_slice(opts);
        a.push("in.sam");
        assert_eq!(
            run_in(p, &a, None),
            (
                0,
                "@SQ\tSN:c\tLN:8\nq\t0\tc\t2\t9\t3M\t*\t0\t0\tACG\tIII\n".into(),
                String::new()
            ),
            "{opts:?}"
        );
        assert_eq!(
            std::fs::read_to_string(p.join("r.fa.fai")).expect("fai"),
            "c\t8\t3\t8\t9\n"
        );
        std::fs::remove_file(p.join("r.fa.fai")).expect("rm");
        std::fs::write(p.join("l.fai"), "c\t8\tx\n").expect("list");
        let mut a = vec!["view", "-h", "--no-PG", "-t", "l.fai"];
        a.extend_from_slice(opts);
        a.push("in.sam");
        assert_eq!(run_in(p, &a, None).0, 0, "{opts:?}");
        assert!(!p.join("r.fa.fai").exists(), "{opts:?}");
    }
}

/// A record that parses but cannot be written as SAM (`B:A` array): `sam_format1_append`
/// sets `errno = EINVAL` (sam.c:4412-4416), which `view` prints after both of its messages,
/// for standard output, `-o` and `-U` alike. Found by the differential, seed 20261201.
#[test]
fn view_unformattable_record_reports_einval() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("in.sam"),
        "@SQ\tSN:c\tLN:100\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n\
         r2\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\tWZ:B:A\nr3\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n",
    )
    .expect("sam");
    let log = "[E::sam_format1_append] Corrupted aux data for read r2 flag 4\n";
    let read = "samtools view: error reading file \"in.sam\": Invalid argument\n";
    assert_eq!(
        run_in(p, &["view", "-h", "--no-PG", "in.sam"], None),
        (
            1,
            "@SQ\tSN:c\tLN:100\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n".into(),
            format!(
                "{log}samtools view: writing to standard output failed: Invalid argument\n{read}"
            )
        )
    );
    assert_eq!(
        run_in(p, &["view", "--no-PG", "-o", "out.sam", "in.sam"], None),
        (
            1,
            String::new(),
            format!("{log}samtools view: writing to \"out.sam\" failed: Invalid argument\n{read}")
        )
    );
    assert_eq!(
        run_in(
            p,
            &["view", "--no-PG", "-U", "un.sam", "-f", "1", "in.sam"],
            None
        ),
        (
            1,
            String::new(),
            format!("{log}samtools view: writing to \"un.sam\" failed: Invalid argument\n{read}")
        )
    );
}

/// The whole output arrives through a pipe, in order, and the exit status is the command's.
#[test]
fn piped_output_is_complete() {
    let dir = tempfile::tempdir().expect("tmp");
    let p = dir.path().join("a.sam");
    let mut s = String::from("@SQ\tSN:c1\tLN:100\n");
    for i in 0..3000 {
        let _ = writeln!(s, "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*");
    }
    std::fs::write(&p, &s).expect("write");
    let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(["head", "-n", "100000"])
        .arg(&p)
        .stdin(Stdio::null())
        .output()
        .expect("run");
    assert_eq!(o.status.code(), Some(0));
    assert_eq!(o.stdout, s.as_bytes());
    assert_eq!(o.stderr, b"");
}

/// A BGZF stream of stored (uncompressed) deflate blocks, with the EOF block.
fn bgzf_stored(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in data.chunks(0xff00) {
        let len = u16::try_from(chunk.len()).expect("chunk");
        let mut b = vec![
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0, 1,
        ];
        b.extend_from_slice(&len.to_le_bytes());
        b.extend_from_slice(&(!len).to_le_bytes());
        b.extend_from_slice(chunk);
        let mut crc = flate2::Crc::new();
        crc.update(chunk);
        b.extend_from_slice(&crc.sum().to_le_bytes());
        b.extend_from_slice(&u32::from(len).to_le_bytes());
        let bsize = u16::try_from(b.len() - 1).expect("block");
        b[16..18].copy_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&b);
    }
    out.extend_from_slice(&[
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
        0, 0, 0, 0,
    ]);
    out
}

/// One BAM record on reference `tid` at the 0-based `pos`: forward, no CIGAR, `len` (even)
/// bases A. Written by hand because no SAM text can carry a position of -2.
fn bam_record(name: &str, tid: i32, pos: i32, len: usize) -> Vec<u8> {
    let mut r = Vec::new();
    r.extend_from_slice(&tid.to_le_bytes());
    r.extend_from_slice(&pos.to_le_bytes());
    r.push(u8::try_from(name.len() + 1).expect("name"));
    r.push(30);
    r.extend_from_slice(&4680u16.to_le_bytes());
    r.extend_from_slice(&0u16.to_le_bytes());
    r.extend_from_slice(&0u16.to_le_bytes());
    r.extend_from_slice(&u32::try_from(len).expect("len").to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(name.as_bytes());
    r.push(0);
    r.extend(std::iter::repeat_n(0x11u8, len / 2));
    r.extend(std::iter::repeat_n(30u8, len));
    let mut out = u32::try_from(r.len())
        .expect("record")
        .to_le_bytes()
        .to_vec();
    out.extend_from_slice(&r);
    out
}

/// A coordinate-sorted-by-claim BAM file with the references c1 and c2 and these records.
fn bam_file(records: &[Vec<u8>]) -> Vec<u8> {
    let text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n";
    let mut d = b"BAM\x01".to_vec();
    d.extend_from_slice(&u32::try_from(text.len()).expect("text").to_le_bytes());
    d.extend_from_slice(text.as_bytes());
    d.extend_from_slice(&2u32.to_le_bytes());
    for name in ["c1", "c2"] {
        d.extend_from_slice(&3u32.to_le_bytes());
        d.extend_from_slice(name.as_bytes());
        d.push(0);
        d.extend_from_slice(&100_000u32.to_le_bytes());
    }
    for r in records {
        d.extend_from_slice(r);
    }
    bgzf_stored(&d)
}

fn record_names(sam: &str) -> Vec<&str> {
    sam.lines()
        .filter(|l| !l.starts_with('@'))
        .filter_map(|l| l.split('\t').next())
        .collect()
}

/// Ledger D17: a record with `pos == -2` (only a damaged BAM has one) gets the heap position
/// samtools uses for "no more records". samtools 1.25 ends the merge when that record
/// reaches the root, writes none of the records still waiting and exits 0. The port writes
/// every record.
#[test]
fn merge_writes_the_records_behind_a_position_of_minus_two() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let a = [
        bam_record("a1", 0, 10, 2),
        bam_record("a2", 0, -2, 2),
        bam_record("a3", 1, 5, 2),
        bam_record("a4", 1, 7, 2),
    ];
    let b = [bam_record("b1", 0, 20, 2), bam_record("b2", 1, 6, 2)];
    std::fs::write(p.join("a.bam"), bam_file(&a)).expect("a");
    std::fs::write(p.join("b.bam"), bam_file(&b)).expect("b");
    let (code, out, err) = run_in(
        p,
        &["merge", "--no-PG", "-O", "sam", "-o", "-", "a.bam", "b.bam"],
        None,
    );
    assert_eq!(code, 0, "{err}");
    // a2 has the largest heap position of c1: after b1, before everything of c2
    assert_eq!(
        record_names(&out),
        ["a1", "b1", "a2", "a3", "b2", "a4"],
        "{out}"
    );
}

/// Ledger D17, the merge of `sort`'s temporary files: the same sentinel, and in samtools
/// 1.25 the same loss (here every record of c2, which sorts behind the damaged one).
#[test]
fn sort_writes_the_records_behind_a_position_of_minus_two() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let n = 9000usize;
    let mut recs = Vec::new();
    let mut want: Vec<String> = vec!["bad".into()];
    for i in 0..n {
        // positions out of order, a third of the records on c2
        let pos = i32::try_from((i * 7919) % 90_000).expect("pos");
        let name = format!("r{i}");
        recs.push(bam_record(&name, i32::from(i % 3 == 0), pos, 100));
        want.push(name);
        if i == 10 {
            recs.push(bam_record("bad", 0, -2, 100));
        }
    }
    std::fs::write(p.join("in.bam"), bam_file(&recs)).expect("in");
    let (code, out, err) = run_in(
        p,
        &[
            "sort", "-m", "1M", "--no-PG", "-O", "sam", "-o", "-", "in.bam",
        ],
        None,
    );
    assert_eq!(code, 0, "{err}");
    // the records went through temporary files and their merge
    assert!(
        err.contains("[bam_sort_core] merging from 2 files"),
        "{err}"
    );
    let mut names: Vec<String> = record_names(&out).into_iter().map(String::from).collect();
    assert_eq!(names.len(), n + 1);
    names.sort();
    want.sort();
    assert_eq!(names, want);
}

/// Ledger D17: a temporary name of `sort` that is taken. samtools 1.25 retries under the
/// next name, but its failed attempt has already consumed the first record of the block in
/// memory: one record is lost for every taken name, with exit status 0. The port loses
/// none: it writes what it writes when no name is taken, and leaves the taken files alone.
#[test]
fn sort_keeps_every_record_when_temporary_names_are_taken() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let n = 15_000usize;
    let mut s = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000000\n");
    let seq = "ACGT".repeat(25);
    for i in 0..n {
        let pos = 1 + (i * 7919) % 900_000;
        let _ = writeln!(s, "r{i}\t0\tc1\t{pos}\t60\t100M\t*\t0\t0\t{seq}\t*");
    }
    std::fs::write(p.join("in.sam"), &s).expect("in");
    let args = ["sort", "-m", "1M", "--no-PG", "-o", "out.sam", "in.sam"];
    let (code, _, err) = run_in(p, &args, None);
    assert_eq!(code, 0, "{err}");
    assert!(
        err.contains("[bam_sort_core] merging from 3 files"),
        "{err}"
    );
    assert!(!err.contains("File exists"), "{err}");
    let clean = std::fs::read_to_string(p.join("out.sam")).expect("out");
    assert_eq!(record_names(&clean).len(), n);
    std::fs::remove_file(p.join("out.sam")).expect("remove");
    let taken = [
        "out.sam.tmp.0000.bam",
        "out.sam.tmp.0001.bam",
        "out.sam.tmp.0001-001.bam",
    ];
    let stale = b"not a temporary file of this run";
    for t in taken {
        std::fs::write(p.join(t), stale).expect("taken");
    }
    let (code, _, err) = run_in(p, &args, None);
    assert_eq!(code, 0, "{err}");
    for t in taken {
        let line = format!("samtools sort: failed to create \"{t}\": File exists\n");
        assert!(err.contains(&line), "{err}");
        assert_eq!(std::fs::read(p.join(t)).expect("kept"), stale);
    }
    assert_eq!(
        std::fs::read_to_string(p.join("out.sam")).expect("out"),
        clean
    );
    let mut left: Vec<String> = std::fs::read_dir(p)
        .expect("dir")
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    left.sort();
    let mut want: Vec<String> = taken.iter().map(|t| (*t).to_string()).collect();
    want.extend(["in.sam".to_string(), "out.sam".to_string()]);
    want.sort();
    assert_eq!(left, want);
}

/// `collate` to standard output and `reheader -c` need a folder for temporary files. With
/// no `TMPDIR` the port takes the system's one on Windows (as C's `_WIN32` branches do with
/// `GetTempPath`), not Linux's fixed `/tmp`, which a Windows PC does not have: both
/// commands must work there with no setup, also when that folder's name holds a space (a
/// user name), and leave nothing behind (ledger D5).
#[cfg(windows)]
#[test]
fn the_systems_temporary_folder_serves_without_tmpdir() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let tmp = p.join("sys tmp");
    std::fs::create_dir(&tmp).expect("dir");
    std::fs::write(
        p.join("in.sam"),
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000\n@CO\tdrop me\n\
         r1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\nr1\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n",
    )
    .expect("sam");
    let run = |args: &[&str]| {
        let o = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
            .args(args)
            .current_dir(p)
            .env_remove("TMPDIR")
            .env("TMP", &tmp)
            .env("TEMP", &tmp)
            .stdin(Stdio::null())
            .output()
            .expect("run");
        (
            o.status.code().unwrap_or(-1),
            o.stdout,
            String::from_utf8_lossy(&o.stderr).into_owned(),
        )
    };
    let (code, out, err) = run(&["collate", "--no-PG", "-O", "--output-fmt", "SAM", "in.sam"]);
    assert_eq!((code, err.as_str()), (0, ""));
    assert_eq!(record_names(&String::from_utf8_lossy(&out)), ["r1", "r1"]);
    let (code, _, err) = run(&["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"]);
    assert_eq!((code, err.as_str()), (0, ""));
    let (code, out, err) = run(&["reheader", "-P", "-c", "findstr /V /B /C:\"@CO\"", "in.bam"]);
    assert_eq!((code, err.as_str()), (0, ""));
    std::fs::write(p.join("re.bam"), &out).expect("re");
    let (code, out, err) = run(&["view", "-h", "--no-PG", "re.bam"]);
    assert_eq!((code, err.as_str()), (0, ""));
    let text = String::from_utf8_lossy(&out).into_owned();
    assert!(text.contains("@SQ\tSN:c1\tLN:1000"), "{text}");
    assert!(!text.contains("@CO"), "{text}");
    assert_eq!(record_names(&text), ["r1", "r1"]);
    assert_eq!(
        std::fs::read_dir(&tmp).expect("dir").count(),
        0,
        "temporary files left"
    );
}

/// `merge -b LIST` with a list that cannot be read prints "Invalid file list", goes on with
/// the inputs of the command line, and still ends with exit status 1 (C sets `ret = 1` and
/// never takes it back, bam_sort.c:1721-1724 and :1817). Review, lens B: the
/// port returned 0.
#[test]
fn merge_remembers_an_unreadable_list_in_its_exit_status() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("a.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100\nr1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\t*\n",
    )
    .expect("sam");
    let (code, _, err) = run_in(
        p,
        &[
            "merge",
            "-s",
            "1",
            "--no-PG",
            "-b",
            "absent.txt",
            "-o",
            "out.sam",
            "a.sam",
        ],
        None,
    );
    assert!(
        err.contains("samtools merge: Invalid file list \"absent.txt\"\n"),
        "{err}"
    );
    assert_eq!(code, 1, "{err}");
    let out = std::fs::read_to_string(p.join("out.sam")).expect("the merge itself is done");
    assert_eq!(record_names(&out), ["r1"]);
}

/// Ledger D18: a file name that is not valid UTF-8, in a list of names, is refused. It is
/// never rewritten (the port once put U+FFFD in its place, which is another name).
#[test]
fn a_list_with_a_name_that_is_not_utf8_is_refused() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(p.join("list.txt"), b"caf\xe9.sam\n").expect("list");
    for args in [
        &[
            "merge", "-s", "1", "--no-PG", "-b", "list.txt", "-o", "out.sam",
        ][..],
        &["cat", "--no-PG", "-b", "list.txt", "-o", "out.bam"][..],
    ] {
        let (code, out, err) = run_in(p, args, None);
        assert_eq!((code, out.as_str()), (1, ""), "{err}");
        assert!(
            err.contains(
                "[E::hts_readlines] 'list.txt': a file name that is not valid UTF-8 is not \
                 supported in OpaqsRustySamtools\n"
            ),
            "{err}"
        );
        assert!(!err.contains('\u{fffd}'), "{err}");
        assert!(!p.join("out.sam").exists() && !p.join("out.bam").exists());
    }
}

fn file_names(dir: &std::path::Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .expect("dir")
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// `split -p N` reads N with `strtoul(optarg, &end, 10)` (`bam_split.c:168`): "08" and "010"
/// are 8 and 10 digits, "0x5" is invalid. Review, lens C: the port read it in
/// base 0 (octal, hex).
#[test]
fn split_reads_its_padding_width_in_base_ten() {
    let sam = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n@RG\tID:g1\n@RG\tID:g2\n\
               r1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\t*\tRG:Z:g1\n\
               r2\t0\tc1\t6\t60\t4M\t*\t0\t0\tACGT\t*\tRG:Z:g2\n";
    for (width, want) in [
        ("08", Some(["a.sam", "a_00000000.sam", "a_00000001.sam"])),
        (
            "010",
            Some(["a.sam", "a_0000000000.sam", "a_0000000001.sam"]),
        ),
        ("0x5", None),
        ("21", None),
        ("-1", None),
    ] {
        let d = tempfile::tempdir().expect("tmp");
        let p = d.path();
        std::fs::write(p.join("a.sam"), sam).expect("sam");
        let (code, _, err) = run_in(
            p,
            &[
                "split",
                "--no-PG",
                "--output-fmt",
                "sam",
                "-p",
                width,
                "a.sam",
            ],
            None,
        );
        if let Some(files) = want {
            assert_eq!((code, err.as_str()), (0, ""), "-p {width}");
            assert_eq!(file_names(p), files, "-p {width}");
        } else {
            assert_eq!(code, 1, "-p {width}");
            assert!(
                err.starts_with(&format!(
                    "samtools split: Invalid -p argument: \"{width}\"\n"
                )),
                "{err}"
            );
            assert_eq!(file_names(p), ["a.sam"], "-p {width}");
        }
    }
}

/// A CIGAR that is the `<length of SEQ>S` placeholder of a long CIGAR makes htslib look for
/// the `CG` tag (`bam_tag2cigar`), and `bam_aux_get` leaves `ENOENT` in `errno` when there
/// is none. Nothing clears it, so a read error later in the same run is printed with ": No
/// such file or directory" (`print_error_errno`). Phase 1 fuzz, seed 20270101: the port
/// printed the line without it.
#[test]
fn a_missing_cg_tag_leaves_enoent_for_a_later_read_error() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let head = "@SQ\tSN:c1\tLN:1000\n";
    let placeholder = "r1\t0\tc1\t5\t60\t4S\t*\t0\t0\tACGT\tIIII\n";
    let plain = "r1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    let bad = "r2\t0\tc1\t9\t60\t4M\t*\t0\t0\tACGT\t\u{1}\u{1}\u{1}\u{1}\n";
    std::fs::write(p.join("cg.sam"), format!("{head}{placeholder}{bad}")).expect("sam");
    std::fs::write(p.join("no.sam"), format!("{head}{plain}{bad}")).expect("sam");
    let log = "[E::sam_parse1] invalid QUAL character\n[W::sam_read1_sam] Parse error at line 3\n";
    let (code, out, err) = run_in(p, &["view", "--no-PG", "cg.sam"], None);
    assert_eq!(
        (code, out.as_str(), err.as_str()),
        (
            1,
            placeholder,
            format!(
                "{log}samtools view: error reading file \"cg.sam\": No such file or directory\n"
            )
            .as_str()
        )
    );
    // without the placeholder nothing has touched errno
    let (code, out, err) = run_in(p, &["view", "--no-PG", "no.sam"], None);
    assert_eq!(
        (code, out.as_str(), err.as_str()),
        (
            1,
            plain,
            format!("{log}samtools view: error reading file \"no.sam\"\n").as_str()
        )
    );
}

/// Ledger D18: an output name of `split` made from a tag value that is not valid UTF-8 is
/// refused. Rewritten (the port once put U+FFFD in place of each such byte), two values
/// fell on one name; and a rewritten name is another name.
#[test]
fn split_refuses_an_output_name_that_is_not_utf8() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let mut sam = b"@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n".to_vec();
    sam.extend_from_slice(b"r1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\t*\tXY:Z:caf\xe9\n");
    sam.extend_from_slice(b"r2\t0\tc1\t6\t60\t4M\t*\t0\t0\tACGT\t*\tXY:Z:caf\xe8\n");
    std::fs::write(p.join("hi.sam"), &sam).expect("sam");
    let (code, _, err) = run_in(
        p,
        &[
            "split",
            "--no-PG",
            "--output-fmt",
            "sam",
            "-d",
            "XY",
            "-u",
            "u.sam",
            "hi.sam",
        ],
        None,
    );
    assert_eq!(code, 1, "{err}");
    assert!(
        err.contains("is not valid UTF-8, which is not supported in OpaqsRustySamtools\n"),
        "{err}"
    );
    assert!(
        file_names(p).iter().all(|n| n == "hi.sam" || n == "u.sam"),
        "{:?}",
        file_names(p)
    );
}

// ------------------------------------------------------------------ phase 3 fix pass

/// [`run_in`] with environment variables set for the child.
fn run_env(
    dir: &std::path::Path,
    args: &[&str],
    env: &[(&std::ffi::OsStr, &std::ffi::OsStr)],
) -> (i32, String, String) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"));
    c.args(args).current_dir(dir).stdin(Stdio::null());
    for (k, v) in env {
        c.env(k, v);
    }
    let o = c.output().expect("run");
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// Item 1 (ledger D17): `collate -f` whose ring hands a record to a temporary file that
/// cannot take it (a position beyond BAM's range) ends the run as C's own branch means it:
/// "could not write line", exit 1, no temporary file left. samtools 1.25 tests the 1 that
/// `write_to_bin_file` returns with `< 0`, drops the record and exits 0.
#[test]
fn collate_fast_ends_when_a_record_cannot_go_to_a_temporary_file() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("lp.sam"),
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:3000000000\n\
         p1\t65\tc1\t2500000000\t60\t4M\t=\t100\t0\tACGT\tIIII\n\
         a1\t65\tc1\t100\t60\t4M\t=\t100\t0\tACGT\tIIII\n\
         b1\t65\tc1\t100\t60\t4M\t=\t100\t0\tACGT\tIIII\n\
         p1\t129\tc1\t100\t60\t4M\t=\t2500000000\t0\tACGT\tIIII\n\
         a1\t129\tc1\t100\t60\t4M\t=\t100\t0\tACGT\tIIII\n\
         b1\t129\tc1\t100\t60\t4M\t=\t100\t0\tACGT\tIIII\n",
    )
    .expect("sam");
    let (code, _, err) = run_in(
        p,
        &[
            "collate",
            "-f",
            "-r",
            "2",
            "--no-PG",
            "--output-fmt",
            "sam",
            "-o",
            "out.sam",
            "lp.sam",
            "pfx",
        ],
        None,
    );
    assert_eq!(code, 1, "{err}");
    assert_eq!(
        err,
        "[E::bam_write1] Positional data is too large for BAM format\n\
         samtools collate: Couldn't write to intermediate file \"pfx.0008.bam\"\n\
         [collate] ERROR: could not write line.\n"
    );
    assert_eq!(file_names(p), ["lp.sam", "out.sam"]);
}

/// Unplaced reads with random sequences (a fixed linear congruential generator).
fn unplaced_reads(n: usize) -> String {
    let mut s = String::from("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:1000\n");
    let mut x: u64 = 7;
    for i in 0..n {
        let _ = write!(s, "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\t");
        for _ in 0..100 {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            s.push(b"ACGT"[(x >> 62) as usize] as char);
        }
        s.push('\t');
        s.push_str(&"I".repeat(100));
        s.push('\n');
    }
    s
}

/// Item 2 (ledger D17): `sort -M` with an input filter and temporary files. C reopens its
/// temporary files with the input options, so the filter runs again on records whose pos
/// holds the minimiser hash: 12,000 reads in, 3,260 out, exit 0. The port reads its
/// temporary files back without the filter: the result equals the run all in memory.
#[test]
fn sort_reads_its_temporary_files_back_without_the_input_filter() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(p.join("u.sam"), unplaced_reads(12_000)).expect("sam");
    let sort = |extra: &[&str], out: &str| {
        let mut a = vec![
            "sort",
            "--no-PG",
            "-M",
            "-K",
            "10",
            "--input-fmt-option",
            "filter=pos<1",
            "-O",
            "sam",
            "-o",
            out,
        ];
        a.extend_from_slice(extra);
        a.push("u.sam");
        let (code, _, err) = run_in(p, &a, None);
        assert_eq!(code, 0, "{err}");
        err
    };
    let err = sort(&["-m", "1M"], "tmp.sam");
    assert!(
        err.starts_with("[bam_sort_core] merging from ") && !err.contains("from 0 files"),
        "{err}"
    );
    assert_eq!(sort(&[], "mem.sam"), "");
    let tmp = std::fs::read_to_string(p.join("tmp.sam")).expect("tmp");
    let mem = std::fs::read_to_string(p.join("mem.sam")).expect("mem");
    assert_eq!(tmp.lines().filter(|l| !l.starts_with('@')).count(), 12_000);
    assert!(
        tmp == mem,
        "the run with temporary files differs from the one in memory"
    );
}

/// A small coordinate-sorted BAM and SAM made by the port itself.
fn small_inputs(p: &std::path::Path) {
    std::fs::write(
        p.join("in.sam"),
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n@RG\tID:g1\n\
         r1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g1\n\
         r2\t0\tc1\t9\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g1\n",
    )
    .expect("sam");
    let (code, _, err) = run_in(
        p,
        &["view", "-b", "--no-PG", "-o", "in.bam", "in.sam"],
        None,
    );
    assert_eq!(code, 0, "{err}");
    std::fs::copy(p.join("in.bam"), p.join("b.bam")).expect("copy");
}

/// Item 3 (ledger D17): an output that is the same file as an input is refused before the
/// output is opened, the input stays as it was. samtools 1.25 truncates it (`cat -o X X Y`
/// exits 0 with a damaged output). The same file under another spelling is the same file;
/// distinct names and `-` are never refused.
#[test]
fn an_output_that_is_an_input_is_refused() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    let sam = std::fs::read(p.join("in.sam")).expect("sam");
    let bam = std::fs::read(p.join("in.bam")).expect("bam");
    let why = "(samtools 1.25 overwrites the input while it reads it and loses records); refused\n";
    for (args, out, inp) in [
        (
            &["cat", "--no-PG", "-o", "in.bam", "in.bam", "b.bam"][..],
            "in.bam",
            "in.bam",
        ),
        (
            &["cat", "--no-PG", "-o", "./b.bam", "in.bam", "b.bam"],
            "./b.bam",
            "b.bam",
        ),
        (
            &["merge", "-f", "--no-PG", "-o", "in.bam", "b.bam", "in.bam"],
            "in.bam",
            "in.bam",
        ),
        (
            &[
                "addreplacerg",
                "--no-PG",
                "-r",
                "ID:x",
                "-o",
                "in.sam",
                "in.sam",
            ],
            "in.sam",
            "in.sam",
        ),
        (
            &["reset", "--no-PG", "-o", "./in.sam", "in.sam"],
            "./in.sam",
            "in.sam",
        ),
        (
            &["collate", "--no-PG", "-o", "in.sam", "in.sam"],
            "in.sam",
            "in.sam",
        ),
        (&["collate", "--no-PG", "in.bam", "in"], "in.bam", "in.bam"),
    ] {
        let (code, out_text, err) = run_in(p, args, None);
        assert_eq!((code, out_text.as_str()), (1, ""), "{args:?}: {err}");
        assert_eq!(
            err,
            format!(
                "samtools {}: output file \"{out}\" is the same file as the input \"{inp}\" {why}",
                args[0]
            ),
            "{args:?}"
        );
        assert_eq!(
            std::fs::read(p.join("in.sam")).expect("sam"),
            sam,
            "{args:?}"
        );
        assert_eq!(
            std::fs::read(p.join("in.bam")).expect("bam"),
            bam,
            "{args:?}"
        );
        assert_eq!(
            std::fs::read(p.join("b.bam")).expect("bam"),
            bam,
            "{args:?}"
        );
        assert_eq!(file_names(p), ["b.bam", "in.bam", "in.sam"], "{args:?}");
    }
    #[cfg(windows)]
    {
        let (code, _, err) = run_in(p, &["cat", "--no-PG", "-o", "IN.BAM", "in.bam"], None);
        assert_eq!(code, 1, "{err}");
        assert!(err.contains("output file \"IN.BAM\" is the same file as the input \"in.bam\""));
        assert_eq!(std::fs::read(p.join("in.bam")).expect("bam"), bam);
    }
}

/// Item 3: distinct output names, and standard output, are never refused.
#[test]
fn distinct_outputs_and_standard_output_are_never_refused() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    for args in [
        &["cat", "--no-PG", "-o", "o.bam", "in.bam", "b.bam"][..],
        &["cat", "--no-PG", "in.bam", "b.bam"],
        &["merge", "-f", "--no-PG", "-o", "o.bam", "in.bam", "b.bam"],
        &["merge", "--no-PG", "-o", "-", "in.bam", "b.bam"],
        &[
            "addreplacerg",
            "--no-PG",
            "-r",
            "ID:x",
            "-o",
            "o.sam",
            "in.sam",
        ],
        &["addreplacerg", "--no-PG", "-r", "ID:x", "in.sam"],
        &["reset", "--no-PG", "-o", "o.sam", "in.sam"],
        &["reset", "--no-PG", "in.sam"],
        &["collate", "--no-PG", "-o", "o.sam", "in.sam"],
        &["collate", "--no-PG", "-O", "in.sam"],
        &["collate", "--no-PG", "in.bam", "o"],
    ] {
        let (code, _, err) = run_in(p, args, None);
        assert_eq!((code, err.as_str()), (0, ""), "{args:?}");
    }
}

/// Item 3: `sort -o X X` sorts in place (the output is opened after the whole input is
/// read, also with temporary files): the same records as a sort into another file.
#[test]
fn sort_sorts_a_file_in_place() {
    let dir = tempfile::tempdir().expect("tmp");
    let p = dir.path();
    let mut text = String::from("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100000\n");
    let mut state: u64 = 11;
    for i in 0..9000 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let pos = 1 + (state >> 40) % 99_000;
        let _ = writeln!(
            text,
            "r{i}\t0\tc1\t{pos}\t60\t50M\t*\t0\t0\t{}\t*",
            "ACGT".repeat(12) + "AC"
        );
    }
    for mem in [None, Some("1M")] {
        std::fs::write(p.join("x.sam"), &text).expect("sam");
        let mut in_place = vec!["sort", "--no-PG", "-O", "sam"];
        if let Some(m) = mem {
            in_place.extend(["-m", m]);
        }
        let mut other = in_place.clone();
        in_place.extend(["-o", "x.sam", "x.sam"]);
        other.extend(["-o", "y.sam", "x.sam"]);
        let (code, _, err) = run_in(p, &other, None);
        assert_eq!(code, 0, "{err}");
        let (code, _, err) = run_in(p, &in_place, None);
        assert_eq!(code, 0, "{mem:?}: {err}");
        let sorted = std::fs::read(p.join("x.sam")).expect("x");
        assert!(
            sorted == std::fs::read(p.join("y.sam")).expect("y"),
            "{mem:?}"
        );
        assert!(
            sorted.starts_with(b"@HD\tVN:1.6\tSO:coordinate\n"),
            "{mem:?}"
        );
    }
}

/// Item 4: a temporary-file name of `reheader -c` that is too long for C's buffer (1,038
/// bytes) is cut at a character boundary in the message, never inside a character (the
/// port panicked), and is `EINVAL` as glibc's mkstemp makes it of a cut template.
#[test]
fn reheader_cuts_a_long_temporary_name_at_a_character_boundary() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    // one of the two lengths puts byte 1,038 inside an "é", whatever the folder's length
    for lead in ["a", "ab"] {
        let tmpdir = format!(
            "{}/{lead}{}",
            p.join("missing").display(),
            "\u{e9}".repeat(600)
        );
        let (code, out, err) = run_env(
            p,
            &["reheader", "-c", "type", "in.bam"],
            &[("TMPDIR".as_ref(), tmpdir.as_ref())],
        );
        assert_eq!((code, out.as_str()), (1, ""), "{err}");
        assert!(!err.contains("panicked"), "{err}");
        let first = err.lines().next().unwrap_or("");
        let name = first
            .strip_prefix("samtools reheader: fail to open temp file '")
            .and_then(|r| r.strip_suffix("': Invalid argument"))
            .unwrap_or_else(|| panic!("{err}"));
        assert!(name.len() <= 1038 && name.len() >= 1037, "{}", name.len());
        assert!(tmpdir.starts_with(name));
    }
}

/// Item 6 (ledger D17, `split`): distinct output names are never refused; the input or the
/// `-u` file under another spelling is the same file, and is.
#[test]
fn split_refuses_the_same_file_under_another_spelling_only() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    let sam = std::fs::read(p.join("in.sam")).expect("sam");
    let base = ["split", "--no-PG", "--output-fmt", "sam"];
    let run = |extra: &[&str]| {
        let mut a = base.to_vec();
        a.extend_from_slice(extra);
        run_in(p, &a, None)
    };
    for extra in [
        &["-u", "u.sam", "in.sam"][..],
        &["-u", "u.sam", "-f", "%*_%!.%.", "in.sam"],
        &["-f", "o_%#.%.", "in.sam"],
        &["-u", "./u2.sam", "-f", "u_%#.%.", "in.sam"],
    ] {
        let (code, _, err) = run(extra);
        assert_eq!((code, err.as_str()), (0, ""), "{extra:?}");
    }
    let mut refused: Vec<&[&str]> = vec![
        &["-u", "./in.sam", "in.sam"],
        &["-f", "./in.%.", "-u", "u3.sam", "in.sam"],
        &["-u", "u4.sam", "-f", "./u4.sam", "in.sam"],
    ];
    if cfg!(windows) {
        refused.push(&["-u", "IN.SAM", "in.sam"]);
        refused.push(&["-u", "u5.sam", "-f", "U5.SAM", "in.sam"]);
    }
    for extra in refused {
        let (code, _, err) = run(extra);
        assert_eq!(code, 1, "{extra:?}: {err}");
        assert!(
            err.contains("overwrites it and loses records); refused"),
            "{extra:?}: {err}"
        );
        assert_eq!(
            std::fs::read(p.join("in.sam")).expect("sam"),
            sam,
            "{extra:?}"
        );
    }
}

/// A `$TMPDIR` that is not valid Unicode, as the platform's environment can hold it.
fn not_unicode() -> std::ffi::OsString {
    #[cfg(windows)]
    {
        use std::os::windows::ffi::OsStringExt;
        std::ffi::OsString::from_wide(&[u16::from(b'x'), 0xd800, u16::from(b'y')])
    }
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStringExt;
        std::ffi::OsString::from_vec(b"x\xffy".to_vec())
    }
}

/// Item 7 (ledger D18): a `$TMPDIR` that is not valid Unicode is refused by the two
/// commands that use it (`collate` without a prefix to standard output, `reheader -c`),
/// never replaced by the system's folder.
#[test]
fn a_tmpdir_that_is_not_unicode_is_refused() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    let bad = not_unicode();
    let env = [("TMPDIR".as_ref(), bad.as_os_str())];
    let line = "the folder named by TMPDIR is not valid UTF-8 text and cannot be used as it is; \
                refused\n";
    let (code, out, err) = run_env(p, &["collate", "--no-PG", "-O", "in.sam"], &env);
    assert_eq!(
        (code, out.as_str(), err.as_str()),
        (1, "", format!("samtools collate: {line}").as_str())
    );
    let (code, out, err) = run_env(p, &["reheader", "-c", "type", "in.bam"], &env);
    assert_eq!((code, out.as_str()), (1, ""), "{err}");
    assert!(
        err.starts_with(&format!("samtools reheader: {line}")),
        "{err}"
    );
    // a prefix of its own, or an output file, does not need the folder
    let (code, _, err) = run_env(p, &["collate", "--no-PG", "-O", "in.sam", "pre"], &env);
    assert_eq!((code, err.as_str()), (0, ""));
    assert_eq!(file_names(p), ["b.bam", "in.bam", "in.sam"]);
}

/// Item 8: `bam_aux_del` of a record's last tag goes through `bam_aux_remove`, which sets
/// `ENOENT`; a later `print_error_errno` of `addreplacerg` shows it. With
/// `RG` in the middle of the tags nothing sets errno.
#[test]
fn addreplacerg_shows_the_errno_of_removing_a_last_tag() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let head = "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:1000\n@RG\tID:g1\n";
    let rec = |name: &str, pos: u32, tags: &str| {
        format!("{name}\t0\tc1\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\t{tags}\n")
    };
    for (tags, tail) in [
        ("XX:i:1\tRG:Z:g1", ": No such file or directory"),
        ("RG:Z:g1\tXX:i:1", ""),
    ] {
        std::fs::write(
            p.join("in.sam"),
            format!("{head}{}{}", rec("r1", 500, tags), rec("r2", 100, tags)),
        )
        .expect("sam");
        let (code, _, err) = run_in(
            p,
            &[
                "addreplacerg",
                "-m",
                "overwrite_all",
                "-w",
                "-o",
                "out.bam",
                "--write-index",
                "--no-PG",
                "in.sam",
            ],
            None,
        );
        assert_eq!(code, 1, "{err}");
        assert_eq!(
            err,
            format!(
                "[E::hts_idx_push] Unsorted positions on sequence #1: 500 followed by 100\n\
                 [E::bam_write_idx1] Read 'r2' with ref_name='c1', ref_length=1000, flags=0, \
                 pos=100 cannot be indexed\n\
                 samtools addreplacerg: [readgroupise] Could not write read to output file{tail}\n"
            ),
            "{tags}"
        );
    }
}

/// Found by the phase 3 fuzz in the fix pass: the header read of a BAM from
/// a pipe leaves `ESPIPE` (`bgzf_check_EOF` cannot seek), and `split`'s later
/// `print_error_errno` lines show it, as `sort`'s do. From a file nothing sets errno.
#[test]
fn split_keeps_the_errno_of_a_bam_read_from_a_pipe() {
    use std::io::Write as _;
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    let bam = std::fs::read(p.join("in.bam")).expect("bam");
    let args = [
        "split",
        "--no-PG",
        "--write-index",
        "-d",
        "ZZ",
        "-u",
        "unk.sam",
        "-",
    ];
    let line = |tail: &str| {
        format!(
            "samtools auto_index: failed to open index \"unk.sam.csi\" for writing{tail}\n\
             samtools split: Creating index file for file \"unk.sam\" failed{tail}\n"
        )
    };
    let mut child = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(p)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run");
    let mut w = child.stdin.take().expect("stdin");
    let feeder = std::thread::spawn(move || {
        let _ = w.write_all(&bam);
    });
    let o = child.wait_with_output().expect("wait");
    let _ = feeder.join();
    assert_eq!(
        (
            o.status.code(),
            String::from_utf8_lossy(&o.stderr).into_owned()
        ),
        (Some(1), line(": Illegal seek"))
    );
    let (code, _, err) = run_in(p, &args, Some("in.bam"));
    assert_eq!((code, err), (1, line("")));
}

/// Ledger D18 in `samples`: names read from standard input and from the `-F` list.
#[test]
fn samples_refuses_a_listed_name_that_is_not_utf8() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(p.join("names.txt"), b"caf\xe9.bam\n").expect("names");
    std::fs::write(
        p.join("a.sam"),
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n@RG\tID:g1\tSM:s1\n",
    )
    .expect("sam");
    let line = "samtools samples: a file name that is not valid UTF-8 is not supported in \
                OpaqsRustySamtools\n";
    let (code, out, err) = run_in(p, &["samples"], Some("names.txt"));
    assert_eq!((code, out.as_str(), err.as_str()), (1, "", line));
    let (code, _, err) = run_in(p, &["samples", "-F", "names.txt", "a.sam"], None);
    assert_eq!(code, 1, "{err}");
    assert!(err.contains(line), "{err}");
}

/// Run the program in `dir` with `bytes` written to its standard input through a pipe.
fn run_piped(dir: &std::path::Path, args: &[&str], bytes: Vec<u8>) -> (i32, String, String) {
    use std::io::Write as _;
    let mut child = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"))
        .args(args)
        .current_dir(dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run");
    let mut w = child.stdin.take().expect("stdin");
    let feeder = std::thread::spawn(move || {
        let _ = w.write_all(&bytes);
    });
    let o = child.wait_with_output().expect("wait");
    let _ = feeder.join();
    (
        o.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// As for `split` above, found by hand at the close: the header read of a BAM
/// from a pipe leaves `ESPIPE`, and the `print_error_errno` lines of `addreplacerg` show it.
/// From a file nothing sets errno. Both checked on the reference (its C runtime words
/// `ESPIPE` "Invalid seek").
#[test]
fn addreplacerg_keeps_the_errno_of_a_bam_read_from_a_pipe() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("u.sam"),
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:1000\n@RG\tID:a\n\
         r1\t0\tc1\t500\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:a\tNM:i:0\n\
         r2\t0\tc1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:a\tNM:i:0\n",
    )
    .expect("sam");
    let (code, _, err) = run_in(p, &["view", "-b", "--no-PG", "-o", "u.bam", "u.sam"], None);
    assert_eq!(code, 0, "{err}");
    let bam = std::fs::read(p.join("u.bam")).expect("bam");
    let args = [
        "addreplacerg",
        "-m",
        "overwrite_all",
        "-r",
        "ID:x",
        "--no-PG",
        "--write-index",
        "-o",
        "o.bam",
        "-",
    ];
    let lines = |tail: &str| {
        format!(
            "[E::hts_idx_push] Unsorted positions on sequence #1: 500 followed by 100\n\
             [E::bam_write_idx1] Read 'r2' with ref_name='c1', ref_length=1000, flags=0, \
             pos=100 cannot be indexed\n\
             samtools addreplacerg: [readgroupise] Could not write read to output file{tail}\n"
        )
    };
    assert_eq!(
        run_piped(p, &args, bam),
        (1, String::new(), lines(": Illegal seek"))
    );
    assert_eq!(
        run_in(p, &args, Some("u.bam")),
        (1, String::new(), lines(""))
    );
}

/// Ledger D17 (f): one file named by its path and by a `file:` URL is one file.
#[test]
fn an_output_named_by_a_file_url_is_refused_like_its_path() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    small_inputs(p);
    let bam = std::fs::read(p.join("in.bam")).expect("bam");
    // `file:///P` is the path `/P`: on Windows without its drive letter, on the current
    // drive, which is the folder's (`run_in` starts the program there)
    let full = p.join("in.bam").to_string_lossy().replace('\\', "/");
    let rooted = match full.split_once(':') {
        Some((drive, rest)) if drive.len() == 1 => rest.to_string(),
        _ => full,
    };
    let url = format!("file://{rooted}");
    for (args, out, inp) in [
        (
            &["cat", "--no-PG", "-o", url.as_str(), "in.bam", "b.bam"][..],
            url.as_str(),
            "in.bam",
        ),
        (
            &["cat", "--no-PG", "-o", "in.bam", "b.bam", url.as_str()],
            "in.bam",
            url.as_str(),
        ),
    ] {
        let (code, out_text, err) = run_in(p, args, None);
        assert_eq!((code, out_text.as_str()), (1, ""), "{args:?}: {err}");
        assert_eq!(
            err,
            format!(
                "samtools cat: output file \"{out}\" is the same file as the input \"{inp}\" \
                 (samtools 1.25 overwrites the input while it reads it and loses records); \
                 refused\n"
            ),
            "{args:?}"
        );
        assert_eq!(
            std::fs::read(p.join("in.bam")).expect("bam"),
            bam,
            "{args:?}"
        );
    }
    // the URL is a name the program reads: no refusal when the output is another file
    let (code, _, err) = run_in(
        p,
        &["cat", "--no-PG", "-o", "o.bam", url.as_str(), "b.bam"],
        None,
    );
    assert_eq!((code, err.as_str()), (0, ""));
}

/// `samples` serves each line of the list on standard input when it is read, as C does:
/// what a later read of a damaged or unfinished compressed list would print never comes
/// once a line has ended the run. Both lists checked on the reference.
#[test]
fn samples_serves_each_line_of_its_list_when_it_is_read() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    std::fs::write(
        p.join("a.sam"),
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n@RG\tID:g1\tSM:s1\n",
    )
    .expect("sam");
    // one BGZF block, without the EOF block
    let block = |text: &[u8]| {
        let mut b = bgzf_stored(text);
        b.truncate(b.len() - 28);
        b
    };
    let absent = "[E::hts_open_format] Failed to open file \"absent.sam\" : No such file or \
                  directory\n\
                  samtools samples: Failed to open \"absent.sam\" for reading: No such file or \
                  directory\n";
    // the first line fails: the cut-off block behind it is never read
    let mut list = block(b"absent.sam\n");
    list.extend_from_slice(&block(b"a.sam\n")[..20]);
    assert_eq!(
        run_piped(p, &["samples"], list),
        (1, String::new(), absent.to_string())
    );
    // the second line fails: the end of the list, which has no EOF block, is never reached
    let mut list = block(b"a.sam\n");
    list.extend_from_slice(&block(b"absent.sam\n"));
    assert_eq!(
        run_piped(p, &["samples"], list),
        (1, "s1\ta.sam\n".to_string(), absent.to_string())
    );
}

/// zlib 1.4, the reference's, sets `errno` to 0 before every read of a file it has open.
/// Once `merge -L` has read its BED file, the ENOENT that merge's own `stat` of the missing
/// output left is gone: the failed index setup of a SAM output prints no errno text. With
/// `-R` nothing has cleared it. Both lines are the reference's.
#[test]
fn merge_loses_its_stale_errno_when_it_reads_a_bed_file() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000\n\
               r1\t0\tc1\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    for n in ["a", "b"] {
        std::fs::write(p.join(format!("{n}.sam")), sam).expect("sam");
        let (bam, idx) = (format!("{n}.bam"), format!("i{n}.bai"));
        let made = run_in(
            p,
            &["view", "--no-PG", "-b", "-o", &bam, &format!("{n}.sam")],
            None,
        );
        assert_eq!((made.0, made.2.as_str()), (0, ""));
        let made = run_in(p, &["index", &bam, &idx], None);
        assert_eq!((made.0, made.2.as_str()), (0, ""));
    }
    std::fs::write(p.join("reg.bed"), "c1\t500\t600\n").expect("bed");
    let tail = ["-X", "a.bam", "b.bam", "ia.bai", "ib.bai"];
    let run = |out: &str, region: [&str; 2]| {
        let mut args = vec!["merge", "-o", out, "--write-index", "--no-PG"];
        args.extend(region);
        args.extend(tail);
        run_in(p, &args, None)
    };
    let (code, out, err) = run("o1.sam", ["-L", "reg.bed"]);
    assert_eq!(
        (code, out.as_str(), err.as_str()),
        (
            1,
            "",
            "samtools auto_index: failed to open index \"o1.sam.csi\" for writing\n"
        )
    );
    let (code, out, err) = run("o2.sam", ["-R", "c1:500-600"]);
    assert_eq!(
        (code, out.as_str(), err.as_str()),
        (
            1,
            "",
            "samtools auto_index: failed to open index \"o2.sam.csi\" for writing: \
             No such file or directory\n"
        )
    );
}

/// `view --sanitize aux` (also `all`): the tag loop of an unmapped read ends on the ENOENT of
/// `bam_aux_first` / `bam_aux_next`, and C's errno still holds it when the record's filter
/// expression cannot be processed (the tag is there, so the lookup itself sets nothing).
/// Without that sanitize step there is no reason to print. Both lines are the reference's
#[test]
fn view_keeps_the_errno_its_sanitize_step_left() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    let sam = "@SQ\tSN:c1\tLN:1000\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tXH:Z:abc\n";
    std::fs::write(p.join("u.sam"), sam).expect("sam");
    let first = "[E::sam_passes_filter] Couldn't process filter expression\n";
    for (sanitize, reason) in [
        ("aux", ": No such file or directory"),
        ("all", ": No such file or directory"),
        ("mqual", ""),
    ] {
        let (code, out, err) = run_in(
            p,
            &["view", "--sanitize", sanitize, "-e", "~[XH]", "u.sam"],
            None,
        );
        assert_eq!(
            (code, out.as_str(), err),
            (
                1,
                "",
                format!("{first}samtools view: error reading file \"u.sam\"{reason}\n")
            ),
            "--sanitize {sanitize}"
        );
    }
    let (code, out, err) = run_in(p, &["view", "-e", "~[XH]", "u.sam"], None);
    assert_eq!(
        (code, out.as_str(), err),
        (
            1,
            "",
            format!("{first}samtools view: error reading file \"u.sam\"\n")
        )
    );
}

/// `samtools index X.cram OUT` (the legacy synopsis): probing OUT, which does not exist,
/// leaves ENOENT in C's errno; a CRAM whose open fails without an errno of its own (here a
/// container header CRC32 failure) then prints that one twice. Without the second operand
/// there is none. All lines are the reference's (crai differential).
#[test]
fn index_legacy_output_operand_leaves_its_errno_for_a_failed_cram_open() {
    let d = tempfile::tempdir().expect("tmp");
    let p = d.path();
    // file definition (CRAM 3.0) and a container header whose CRC32 is wrong
    let mut cram = b"CRAM\x03\x00x.cram".to_vec();
    cram.resize(26, 0);
    cram.extend_from_slice(&100i32.to_le_bytes());
    cram.extend_from_slice(&[0, 0, 0, 0, 0, 0, 1, 0]);
    cram.extend_from_slice(&0x1234_5678u32.to_le_bytes());
    cram.resize(cram.len() + 100, 0);
    std::fs::write(p.join("x.cram"), &cram).expect("cram");
    let head = "[E::cram_read_container] Container header CRC32 failure\n\
                [E::hts_hopen] Failed to open file x.cram\n";
    let (code, out, err) = run_in(p, &["index", "x.cram", "out.crai"], None);
    assert_eq!(
        (code, out.as_str(), err),
        (
            1,
            "",
            format!(
                "{head}[E::hts_open_format] Failed to open file \"x.cram\" : No such file or \
                 directory\nsamtools index: failed to open \"x.cram\": No such file or \
                 directory\n"
            )
        )
    );
    let (code, out, err) = run_in(p, &["index", "x.cram"], None);
    assert_eq!(
        (code, out.as_str(), err),
        (
            1,
            "",
            format!(
                "{head}[E::hts_open_format] Failed to open file \"x.cram\"\n\
                 samtools index: failed to open \"x.cram\"\n"
            )
        )
    );
    assert!(!p.join("out.crai").exists() && !p.join("x.cram.crai").exists());
}
