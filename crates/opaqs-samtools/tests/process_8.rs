//! `-@ N` on the command line of the built EXE: what a command does with worker threads is
//! what it does without them, output files, index files, stdout, stderr and exit status, on
//! sound input, on every cut of a small file and with a reader that goes away. A run that
//! does not end is a failure (samtools 1.25 hangs with threads on a BAM cut inside its first
//! block).
#![allow(clippy::format_push_string, clippy::many_single_char_names)]
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

fn tmpdir() -> tempfile::TempDir {
    tempfile::tempdir_in(env!("CARGO_TARGET_TMPDIR")).expect("tmp")
}

fn command(dir: &Path, args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_OpaqsRustySamtools"));
    c.args(args)
        .current_dir(dir)
        .env("REF_PATH", dir.join("none"))
        .env("REF_CACHE", dir.join("none"))
        .env_remove("OPAQS_TEST_THREADS")
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    c
}

/// Exit status, stdout, stderr; panics when the run takes longer than two minutes.
fn run(dir: &Path, args: &[&str]) -> (i32, Vec<u8>, String) {
    let mut ch = command(dir, args).spawn().expect("run");
    let mut so = ch.stdout.take().expect("stdout");
    let mut se = ch.stderr.take().expect("stderr");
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
    let start = Instant::now();
    let s = loop {
        if let Some(s) = ch.try_wait().expect("wait") {
            break s;
        }
        if start.elapsed() > Duration::from_secs(120) {
            let _ = ch.kill();
            panic!("{args:?} does not end");
        }
        std::thread::sleep(Duration::from_millis(1));
    };
    let (o, e) = (to.join().expect("stdout"), te.join().expect("stderr"));
    let e = String::from_utf8_lossy(&e).into_owned();
    (s.code().unwrap_or(-1), o, e)
}

fn ok(dir: &Path, args: &[&str]) {
    let (code, _, err) = run(dir, args);
    assert_eq!(code, 0, "{args:?}: {err}");
}

fn files(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    std::fs::read_dir(dir)
        .expect("dir")
        .flatten()
        .filter(|e| e.path().is_file())
        .map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            (name, std::fs::read(e.path()).expect("file"))
        })
        .collect()
}

/// stderr without the line in which `sort` says what C says with the same `-@`.
fn but_merging(e: &str) -> String {
    e.split_inclusive('\n')
        .filter(|l| !l.starts_with("[bam_sort_core] merging from "))
        .collect()
}

/// Runs `CMD ARGS` in one copy of the folder `from` and `CMD -@ N ARGS` in others.
fn same(from: &Path, args: &[&str]) -> (i32, Vec<u8>, String) {
    let side = |threads: Option<&str>| {
        let t = tmpdir();
        for (name, v) in files(from) {
            std::fs::write(t.path().join(name), v).expect("copy");
        }
        let mut a = args.to_vec();
        if let Some(n) = threads {
            a.splice(1..1, ["-@", n]);
        }
        let r = run(t.path(), &a);
        (r, files(t.path()))
    };
    let (r, f) = side(None);
    for n in ["1", "4"] {
        let (q, g) = side(Some(n));
        let ctx = format!("{args:?} with -@ {n}");
        // `stats` (stdout) and `ampliconclip` (stderr) print their command line
        let opt = format!(" -@ {n}");
        let err = but_merging(&q.2).replace(&opt, "");
        assert_eq!((q.0, err), (r.0, but_merging(&r.2)), "{ctx}");
        let said = String::from_utf8_lossy(&q.1).replace(&opt, "");
        assert!(
            q.1 == r.1 || said.as_bytes() == r.1,
            "{ctx}: stdout differs"
        );
        let names = |f: &BTreeMap<String, Vec<u8>>| f.keys().cloned().collect::<Vec<_>>();
        assert_eq!(names(&g), names(&f), "{ctx}");
        for (k, v) in &f {
            assert!(g[k] == *v, "{ctx}: {k} differs");
        }
    }
    r
}

const ACGT: [char; 4] = ['A', 'C', 'G', 'T'];

/// Pairs along two references, coordinates in no order; enough of them for a hundred BGZF
/// blocks.
fn big_sam(pairs: u32) -> String {
    let mut s = String::from(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:200000\n@SQ\tSN:c2\tLN:90000\n\
         @RG\tID:g1\tSM:s\tLB:l\n@RG\tID:g2\tSM:s\tLB:l\n",
    );
    let mut x = 88_172_645_463_325_252u64;
    let mut rnd = |n: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x >> 11) % n
    };
    for i in 0..pairs {
        let c = if rnd(3) == 0 { "c2" } else { "c1" };
        let p = 1 + rnd(80_000);
        let q = p + 150 + rnd(300);
        let tlen = (q + 100 - p).cast_signed();
        for (flag, a, b, tl) in [(99, p, q, tlen), (147, q, p, -tlen)] {
            let seq: String = (0..100).map(|_| ACGT[rnd(4) as usize]).collect();
            let qual: String = (0..100).map(|_| char::from(b'#' + rnd(38) as u8)).collect();
            s.push_str(&format!(
                "r{i}\t{flag}\t{c}\t{a}\t{}\t100M\t=\t{b}\t{tl}\t{seq}\t{qual}\tRG:Z:g{}\tXF:f:{}\n",
                rnd(61),
                1 + i % 2,
                rnd(1000)
            ));
        }
    }
    s
}

/// `u.bam` (as made), `s.bam` (sorted, with its `.bai`), `n.bam` (by name), `s.cram`,
/// `r.fq`, `ref.fa.gz` with its indexes, `p.bed`.
fn inputs(p: &Path, pairs: u32) {
    std::fs::write(p.join("u.sam"), big_sam(pairs)).expect("sam");
    ok(p, &["view", "-b", "--no-PG", "-o", "u.bam", "u.sam"]);
    ok(p, &["sort", "--no-PG", "-o", "s.bam", "u.bam"]);
    ok(p, &["index", "s.bam"]);
    ok(p, &["sort", "-n", "--no-PG", "-o", "n0.bam", "u.bam"]);
    ok(p, &["fixmate", "-m", "--no-PG", "n0.bam", "n.bam"]);
    ok(p, &["sort", "--no-PG", "-o", "f.bam", "n.bam"]);
    let o = "cram,no_ref=1,seqs_per_slice=900";
    ok(p, &["view", "--no-PG", "-O", o, "-o", "s.cram", "s.bam"]);
    ok(p, &["fastq", "-n", "-o", "r.fq", "n.bam"]);
    let mut fa = String::new();
    for (name, len) in [("c1", 200_000), ("c2", 90_000)] {
        fa.push_str(&format!(">{name}\n"));
        for i in 0..len / 50 {
            fa.extend((0..50).map(|k| ACGT[(i * 7 + k * 3) % 4]));
            fa.push('\n');
        }
    }
    std::fs::write(p.join("ref.fa"), fa).expect("fa");
    ok(p, &["faidx", "ref.fa"]);
    let bed = "c1\t0\t50000\tx\t1\t+\nc1\t60000\t60100\ty\t1\t-\n";
    std::fs::write(p.join("p.bed"), bed).expect("bed");
    for f in ["u.sam", "n0.bam"] {
        std::fs::remove_file(p.join(f)).expect("remove");
    }
}

#[test]
fn every_command_does_with_threads_what_it_does_without() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 4000);
    for line in COMMANDS.lines() {
        let args: Vec<&str> = line.split_whitespace().collect();
        let (code, _, err) = same(p, &args);
        assert_eq!(code, 0, "{line}: {err}");
    }
}

const COMMANDS: &str = "view -b --no-PG s.bam
view -h --no-PG s.bam
view -c s.cram
view -b --no-PG -o o.bam --write-index s.bam
view -b --no-PG -o o.bam##idx##o.bai --write-index s.bam
view -h --no-PG -O sam.gz -o o.sam.gz --write-index s.bam
view -u --no-PG -o o.bam -U o2.bam -f 16 s.bam
view -b --no-PG -1 s.bam c1:20000-30000 c2 c1:100-200
view -b --no-PG -M -L p.bed s.bam
view --no-PG -O cram,no_ref=1,seqs_per_slice=700 -o o.cram s.bam
view --no-PG -O cram,no_ref=1,use_fqz=1,level=7 -o o.cram --write-index s.bam
view -h --no-PG s.cram
sort --no-PG -o o.bam --write-index u.bam
sort -n -m 1M --no-PG -o o.bam s.bam
sort -m 1M -O cram,no_ref=1 --no-PG -o o.cram s.cram
merge --no-PG -s 1 o.bam s.bam f.bam s.cram
collate --no-PG -o o.bam s.bam pre
fixmate --no-PG n.bam o.bam
markdup --no-PG f.bam o.bam
split --no-PG -f o_%!.%. s.bam
addreplacerg --no-PG -R g1 -o o.bam s.bam
reset --no-PG -o o.bam s.bam
calmd -b --no-PG s.bam ref.fa
ampliconclip --no-PG -b p.bed -o o.bam s.bam
import --no-PG -0 r.fq -o o.bam
fastq -1 o1.fq.gz -2 o2.fq.gz -n n.bam
consensus -o o.fa s.bam
depth s.bam f.bam
stats s.bam
flagstat s.cram
idxstats s.bam
checksum s.bam
index -c -o o.csi s.bam
index -o o.crai s.cram
faidx -o o.fa.gz --write-index ref.fa c1 c2:5-80000
head -n 3 s.bam";

#[test]
fn any_number_of_threads_will_do() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 300);
    let (code, plain, err) = run(p, &["view", "-b", "--no-PG", "u.bam"]);
    assert_eq!((code, err.as_str()), (0, ""));
    for n in ["0", "-3", "1", "7", "1000", "2147483647", "-2147483648"] {
        let (code, out, err) = run(p, &["view", "-b", "--no-PG", "-@", n, "u.bam"]);
        assert_eq!((code, err.as_str()), (0, ""), "-@ {n}");
        assert!(out == plain, "-@ {n}");
    }
    // the option of a file
    let a = "view -b --no-PG --input-fmt-option nthreads=2 --output-fmt-option nthreads=3 u.bam";
    let (code, out, err) = run(p, &a.split(' ').collect::<Vec<_>>());
    assert_eq!((code, err.as_str()), (0, ""));
    assert!(out == plain, "nthreads=");
}

/// The file samtools 1.25 hangs on for ever (`index --threads=2 -c`, 60 runs of 60): a BAM
/// cut inside its first block. And every shorter one.
#[test]
fn a_bam_cut_inside_its_first_block_ends_the_run() {
    const BAD: [u8; 52] = [
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
        0x00, 0x5b, 0x00, 0x73, 0x72, 0xf4, 0x65, 0xd4, 0x61, 0x60, 0x60, 0x70, 0xf0, 0x70, 0xe1,
        0x0c, 0xf3, 0xb3, 0x32, 0xd4, 0x33, 0xe3, 0x0c, 0xf6, 0xb7, 0x4a, 0xce, 0xcf, 0x2f, 0x4a,
        0xc9, 0xcc, 0x4b, 0x2c, 0x49, 0xe5, 0x72,
    ];
    let t = tmpdir();
    let p = t.path();
    for cut in 1..=BAD.len() {
        std::fs::write(p.join("bad.bam"), &BAD[..cut]).expect("bam");
        let plain = run(p, &["index", "-c", "bad.bam"]);
        assert_ne!(plain.0, 0, "cut at {cut}");
        // (a shorter cut takes the same way for every number of threads)
        let threads = if cut == BAD.len() { "1 2 8" } else { "2" };
        for n in threads.split(' ') {
            let got = run(p, &["index", "-@", n, "-c", "bad.bam"]);
            assert_eq!(got, plain, "cut at {cut}, -@ {n}");
        }
    }
}

/// The same output, messages and exit status with 1, 2 and 8 threads as with none.
fn view_is_the_same(p: &Path, file: &[u8], ctx: &str) -> i32 {
    std::fs::write(p.join("bad"), file).expect("bad");
    let plain = run(p, &["view", "-h", "--no-PG", "bad"]);
    for t in ["1", "2", "8"] {
        let got = run(p, &["view", "-h", "--no-PG", "-@", t, "bad"]);
        assert_eq!((got.0, &got.2), (plain.0, &plain.2), "{ctx}, -@ {t}");
        assert!(got.1 == plain.1, "{ctx}, -@ {t}");
    }
    plain.0
}

/// A whole small BAM cut at places all over it, and a CRAM.
#[test]
fn files_cut_short_say_the_same_with_threads() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 700);
    for (name, n) in [("s.bam", 25), ("s.cram", 25)] {
        let whole = std::fs::read(p.join(name)).expect("file");
        for i in 1..n {
            // near the end every byte counts: the EOF block or container
            let cut = if i < n / 2 {
                whole.len() * i / n
            } else {
                whole.len() - 3 * (n - i)
            };
            view_is_the_same(p, &whole[..cut], &format!("{name} cut at {cut}"));
        }
    }
}

/// One bit wrong somewhere in the file: a block whose CRC does not match, mostly. What a
/// worker makes of it must not get out.
#[test]
fn damaged_files_say_the_same_with_threads() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 700);
    for name in ["s.bam", "s.cram"] {
        let whole = std::fs::read(p.join(name)).expect("file");
        let mut failed = 0;
        for i in 1..20 {
            let mut v = whole.clone();
            let at = whole.len() * i / 20;
            v[at] ^= 0x10;
            failed += view_is_the_same(p, &v, &format!("{name} damaged at {at}"));
        }
        assert!(failed >= 10, "{name}: {failed} of 19 runs met the damage");
    }
}

/// `samtools view -@ 8 x.bam | head -1`: the reader goes away, the run ends.
#[test]
fn a_reader_that_goes_away_ends_the_run() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 3000);
    for out in ["-h", "-b"] {
        let mut ch = command(p, &["view", out, "--no-PG", "-@", "8", "s.bam"])
            .spawn()
            .expect("run");
        let mut r = BufReader::with_capacity(512, ch.stdout.take().expect("stdout"));
        let mut line = Vec::new();
        assert_ne!(r.read_until(b'\n', &mut line).expect("a line"), 0);
        drop(r);
        let start = Instant::now();
        while ch.try_wait().expect("wait").is_none() {
            if start.elapsed() > Duration::from_secs(120) {
                let _ = ch.kill();
                panic!("view {out} does not end when nobody reads");
            }
            std::thread::sleep(Duration::from_millis(5));
        }
    }
}

/// Input through a pipe that gives its bytes little by little.
#[test]
fn input_from_a_slow_pipe() {
    let t = tmpdir();
    let p = t.path();
    inputs(p, 1500);
    for name in ["s.bam", "s.cram"] {
        let data = std::fs::read(p.join(name)).expect("file");
        let plain = run(p, &["view", "-h", "--no-PG", name]);
        let mut c = command(p, &["view", "-h", "--no-PG", "-@", "4", "-"]);
        let mut ch = c.stdin(Stdio::piped()).spawn().expect("run");
        let mut w = ch.stdin.take().expect("stdin");
        let feed = std::thread::spawn(move || {
            for (i, part) in data.chunks(5003).enumerate() {
                if i % 16 == 0 {
                    std::thread::sleep(Duration::from_millis(1));
                }
                w.write_all(part).expect("write");
            }
        });
        let o = ch.wait_with_output().expect("wait");
        feed.join().expect("feed");
        assert_eq!(o.status.code(), Some(0));
        assert!(o.stdout == plain.1, "{name}");
    }
}
