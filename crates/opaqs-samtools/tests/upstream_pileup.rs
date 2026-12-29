//! The upstream cases, transcribed: `test.pl` subs `test_mpileup`, `test_bedcov`
//! and `test_coverage`, and the regression files `test/mpileup/mpileup.reg` and
//! `test/mpileup/depth.reg` (driven upstream by `test/regression.sh`, which compares stdout
//! only, after removing CR). Fixtures are copied from the samtools tree (or the folder in
//! `OPAQS_SAMTOOLS_SRC`) into a temp folder; the BAMs, indexes and the bgzipped reference
//! that test.pl / the `INIT` lines make with samtools are made with this port's own `view`,
//! `index` and `faidx`. Every command runs in-process.
#![allow(
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::format_collect,
    clippy::doc_markdown,
    clippy::items_after_statements,
    clippy::format_push_string
)]

use std::path::{Path, PathBuf};

fn src_dir() -> PathBuf {
    std::env::var_os("OPAQS_SAMTOOLS_SRC").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/samtools-1.25"),
        PathBuf::from,
    )
}

fn test_dir() -> PathBuf {
    src_dir().join("test")
}

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn show(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

fn run_bytes(args: &[String], stdin: &[u8]) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(args.iter().cloned());
    let mut out = Vec::new();
    let mut err = Vec::new();
    let mut inp: &[u8] = stdin;
    let code = {
        let mut io = opaqs_samtools::Io {
            stdin: opaqs_samtools::StdinSource::Stream(&mut inp),
            stdin_is_tty: false,
            stdout: &mut out,
            stderr: &mut err,
            posixly_correct: false,
        };
        opaqs_samtools::bamtk::run(&argv, &mut io)
    };
    Run { code, out, err }
}

fn run(args: &[&str]) -> Run {
    let v: Vec<String> = args.iter().map(|s| (*s).to_string()).collect();
    run_bytes(&v, b"")
}

fn p(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

/// A temp copy of `test/mpileup` with the files of the `INIT` lines made.
struct MpDir {
    _tmp: tempfile::TempDir,
    dir: PathBuf,
}

fn ok(r: &Run, what: &str) {
    assert_eq!(r.code, 0, "{what}: {}", show(&r.err));
}

fn mp_dir() -> MpDir {
    let tmp = tempfile::tempdir().expect("tmp");
    let dir = tmp.path().join("mpileup");
    std::fs::create_dir(&dir).expect("mkdir");
    for e in std::fs::read_dir(test_dir().join("mpileup")).expect("fixtures") {
        let e = e.expect("entry");
        if e.file_type().expect("type").is_file() {
            std::fs::copy(e.path(), dir.join(e.file_name())).expect("copy");
        }
    }
    std::fs::create_dir(dir.join("expected")).expect("mkdir");
    for e in std::fs::read_dir(test_dir().join("mpileup/expected")).expect("expected") {
        let e = e.expect("entry");
        std::fs::copy(e.path(), dir.join("expected").join(e.file_name())).expect("copy");
    }
    let d = |n: &str| p(&dir.join(n));
    // INIT lines (the CRAM ones are not ported)
    ok(
        &run(&["view", "-h", &d("mpileup.1.bam"), "-o", &d("mpileup.1.sam")]),
        "init",
    );
    for s in ["overlap50", "anomalous", "indels"] {
        let r = run(&[
            "view",
            "-S",
            "-b",
            &d(&format!("{s}.sam")),
            "-o",
            &d(&format!("{s}.bam")),
        ]);
        ok(&r, s);
    }
    for n in 1..=3 {
        let sam = d(&format!("xx#depth{n}.sam"));
        let bam = d(&format!("xx#depth{n}.bam"));
        ok(&run(&["view", "-b", "-o", &bam, &sam]), "init");
        ok(&run(&["index", &bam]), "index");
    }
    ok(
        &run(&[
            "view",
            "-H",
            "-b",
            "-o",
            &d("xx#depth-noreads.bam"),
            &d("xx#depth1.sam"),
        ]),
        "init",
    );
    // expected/1.out: gunzip -c expected/1.out.f3-6.gz | awk '{print "CHROMOSOME_I", NR, $0}'
    let gz = std::fs::read(dir.join("expected/1.out.f3-6.gz")).expect("gz");
    let mut txt = String::new();
    use std::io::Read;
    flate2::read::MultiGzDecoder::new(&gz[..])
        .read_to_string(&mut txt)
        .expect("gunzip");
    let mut one = String::new();
    for (i, l) in txt.lines().enumerate() {
        one.push_str(&format!("CHROMOSOME_I\t{}\t{l}\n", i + 1));
    }
    std::fs::write(dir.join("expected/1.out"), one).expect("1.out");
    MpDir { _tmp: tmp, dir }
}

impl MpDir {
    /// A command line of a `.reg` file: tokens naming a file of the folder become its path.
    fn args(&self, line: &str) -> Vec<String> {
        line.split_whitespace()
            .flat_map(|t| {
                if t == "mpileup.[123].bam" {
                    return (1..=3)
                        .map(|n| p(&self.dir.join(format!("mpileup.{n}.bam"))))
                        .collect::<Vec<_>>();
                }
                if t.starts_with("../dat/") {
                    return vec![p(&test_dir().join(&t[3..]))];
                }
                let f = self.dir.join(t);
                vec![if !t.starts_with('-') && f.exists() {
                    p(&f)
                } else {
                    t.to_string()
                }]
            })
            .collect()
    }
    fn expected(&self, name: &str) -> Vec<u8> {
        let v = std::fs::read(self.dir.join("expected").join(name))
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        // regression.sh removes CR from the output, and the expected files have none
        v
    }
}

/// One `.reg` line: `P`/`F`, the expected file, the stdout of the command (CR removed).
fn reg_case(d: &MpDir, pass: bool, exp: &str, out: &[u8], line: &str) {
    let got: Vec<u8> = out.iter().copied().filter(|&c| c != b'\r').collect();
    let want = d.expected(exp);
    if pass {
        assert!(
            got == want,
            "{line}\n--- ours\n{}\n--- expected {exp}\n{}",
            show(&got),
            show(&want)
        );
    } else {
        assert!(got != want, "{line}: expected to differ from {exp}");
    }
}

/// `perl -lane 'print join "\t", @F[cols]'`.
fn fields(out: &[u8], cols: &[usize]) -> Vec<u8> {
    let mut v = Vec::new();
    for l in show(out).lines() {
        let f: Vec<&str> = l.split_whitespace().collect();
        let picked: Vec<&str> = cols
            .iter()
            .map(|&c| f.get(c).copied().unwrap_or(""))
            .collect();
        v.extend_from_slice(picked.join("\t").as_bytes());
        v.push(b'\n');
    }
    v
}

/// The single-command lines of mpileup.reg (`$fmt` = bam; the CRAM runs are ignored).
const MPILEUP_REG: &[(bool, &str, &str)] = &[
    (true, "1.out", "mpileup -B -Q0 -x -f ce.fa ce#large_seq.bam"),
    (true, "2.out", "mpileup -Q0 -x -f ce.fa ce#unmap.bam"),
    (true, "3.out", "mpileup -Q0 -x -f ce.fa ce#unmap1.bam"),
    (true, "4.out", "mpileup -Q0 -x -f ce.fa ce#unmap2.bam"),
    (true, "5.out", "mpileup -Q0 -x -f c1.fa c1#clip.bam"),
    (true, "6.out", "mpileup -Q0 -x -f c1.fa c1#pad1.bam"),
    (true, "7.out", "mpileup -Q0 -x -f c1.fa c1#pad2.bam"),
    (true, "8.out", "mpileup -Q0 -x -f c1.fa c1#pad3.bam"),
    (true, "9.out", "mpileup -Q0 -x -f xx.fa xx#minimal.bam"),
    (true, "10.out", "mpileup -Q0 -x -f xx.fa xx#triplet.bam"),
    (true, "13.out", "mpileup -x mpileup.1.bam"),
    (true, "14.out", "mpileup -x mpileup.[123].bam"),
    (true, "16.out", "mpileup -x -f mpileup.ref.fa mpileup.1.bam"),
    (
        true,
        "17.out",
        "mpileup -x -B -f mpileup.ref.fa mpileup.1.bam",
    ),
    (
        true,
        "18.out",
        "mpileup -x -B -f mpileup.ref.fa mpileup.1.bam",
    ),
    (true, "19.out", "mpileup -x -f mpileup.ref.fa mpileup.1.bam"),
    (
        true,
        "20.out",
        "mpileup -x -6 -f mpileup.ref.fa mpileup.1.bam",
    ),
    (
        true,
        "21.out",
        "mpileup -x -E -f mpileup.ref.fa mpileup.1.bam",
    ),
    (
        true,
        "22.out",
        "mpileup -x -R -f mpileup.ref.fa mpileup.1.bam",
    ),
    (true, "23.out", "mpileup -f mpileup.ref.fa overlap50.bam"),
    (true, "24.out", "mpileup -x -f mpileup.ref.fa overlap50.bam"),
    (
        true,
        "25.out",
        "mpileup -x -6 -f mpileup.ref.fa overlapIllumina.bam",
    ),
    (true, "26.out", "mpileup -x -Q0 anomalous.bam"),
    (true, "27.out", "mpileup -A -x -Q0 anomalous.bam"),
    (
        true,
        "28.out",
        "mpileup -B -x -Q1 -f mpileup.ref.fa mpileup.1.bam",
    ),
    (true, "29.out", "mpileup -q 61 1read.bam"),
    (true, "30.out", "mpileup -q 60 1read.bam"),
    (true, "31.out", "mpileup -Q 7 1read.bam"),
    (true, "32.out", "mpileup -Q 8 1read.bam"),
    (true, "33.out", "mpileup -x -f mpileup.ref.fa mpileup-E.bam"),
    (
        true,
        "34.out",
        "mpileup -E -x -f mpileup.ref.fa mpileup-E.bam",
    ),
    (true, "37.out", "mpileup -x -r 17 mpileup.1.bam"),
    (true, "38.out", "mpileup -x -r 17:4000 mpileup.1.bam"),
    (true, "39.out", "mpileup -x -r 17:4,000-4,010 mpileup.1.bam"),
    (true, "40.out", "mpileup -l regions ce#5b.bam"),
    (
        true,
        "41.out",
        "mpileup -l regions -r CHROMOSOME_V:40-60 ce#5b.bam",
    ),
    (
        true,
        "42.out",
        "mpileup -l regions -r CHROMOSOME_I:40-60 ce#5b.bam",
    ),
    (
        true,
        "76.out",
        "mpileup -Q0 -s -x -f mpileup.ref.fa mpileup.1.bam",
    ),
    (
        true,
        "77.out",
        "mpileup -Q0 -O -x -f mpileup.ref.fa mpileup.1.bam",
    ),
    (true, "80.out", "mpileup --output-BP output-BP.sam"),
    (true, "81.out", "mpileup --output-BP-5 output-BP.sam"),
    (true, "78.out", "mpileup --reverse-del mpileup.1.bam"),
    (
        true,
        "79.out",
        "mpileup -O --output-extra POS,FLAG,NM,QNAME,RG,ENDPOS ../dat/view.001.sam",
    ),
    (
        true,
        "a0.out",
        "mpileup -Q40 -r 17:1-4200 -f mpileup.ref.fa -a mpileup.1.bam",
    ),
    (true, "a1.out", "mpileup -ABQ0 -a xx#depth1.sam"),
    (true, "a2.out", "mpileup -ABQ0 -a xx#depth2.sam"),
    (
        true,
        "a3.out",
        "mpileup -ABQ0 -a xx#depth1.sam xx#depth2.sam",
    ),
    (true, "a4.out", "mpileup -ABQ0 -aa xx#depth1.sam"),
    (true, "a5.out", "mpileup -ABQ0 -aa xx#depth2.sam"),
    (
        true,
        "a6.out",
        "mpileup -ABQ0 -aa xx#depth1.sam xx#depth2.sam",
    ),
    (
        true,
        "a8.out",
        "mpileup -ABQ0 -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a9.out",
        "mpileup -ABQ0 -a -l xx.bed xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a10.out",
        "mpileup -ABQ0 -a -r xx:8-13 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a11.out",
        "mpileup -ABQ0 -a -l xx.bed2 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a13.out",
        "mpileup -ABQ0 -a -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a14.out",
        "mpileup -ABQ0 -a -a -l xx.bed xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "a15.out",
        "mpileup -ABQ0 -a -s xx#depth1.sam xx#depth2.sam",
    ),
    (
        true,
        "a16.out",
        "mpileup -ABQ0 -a -O xx#depth1.sam xx#depth2.sam",
    ),
    (
        true,
        "a17.out",
        "mpileup -ABQ0 -a -sO xx#depth1.sam xx#depth2.sam",
    ),
    (true, "m5_all1.out", "mpileup -ABQ0 xx#depth3.bam"),
    (true, "m5_all2.out", "mpileup -ABQ0 -a xx#depth3.bam"),
    (true, "m5_all3.out", "mpileup -ABQ0 -aa xx#depth3.bam"),
    (
        true,
        "m5_blank.out",
        "mpileup -ABQ0 -r xy:5-6 xx#depth3.bam",
    ),
    (
        true,
        "m5_blank.out",
        "mpileup -ABQ0 -a -r xy:5-6 xx#depth3.bam",
    ),
    (
        true,
        "m5_xy1.out",
        "mpileup -ABQ0 -aa -r xy:5-6 xx#depth3.bam",
    ),
    (true, "m5_xx1.out", "mpileup -ABQ0 -r xx:4-10 xx#depth3.bam"),
    (
        true,
        "m5_xx2.out",
        "mpileup -ABQ0 -a -r xx:4-10 xx#depth3.bam",
    ),
    (
        true,
        "m5_xx2.out",
        "mpileup -ABQ0 -aa -r xx:4-10 xx#depth3.bam",
    ),
    (true, "m5_blank.out", "mpileup -ABQ0 -r xx:9 xx#depth3.bam"),
    (
        true,
        "m5_blank.out",
        "mpileup -ABQ0 -a -r xx:9 xx#depth3.bam",
    ),
    (
        true,
        "m5_xx3.out",
        "mpileup -ABQ0 -aa -r xx:9 xx#depth3.bam",
    ),
    (true, "m5_b3.out", "mpileup -ABQ0 -l xx.bed3 xx#depth3.bam"),
    (
        true,
        "m5_b3aa.out",
        "mpileup -ABQ0 -aa -l xx.bed3 xx#depth3.bam",
    ),
    (
        false,
        "m5_b3a.out",
        "mpileup -ABQ0 -a -l xx.bed3 xx#depth3.bam",
    ),
    (
        true,
        "mp_2018a.out",
        "mpileup -aB -f mp_2018.fa mp_2018.sam",
    ),
    (
        true,
        "mp_2018aa.out",
        "mpileup -aaB -f mp_2018.fa mp_2018.sam",
    ),
    (true, "mp_D.out", "mpileup -ABQ0 -f mp.fa mp_D.sam"),
    (true, "mp_DI.out", "mpileup -ABQ0 -f mp.fa mp_DI.sam"),
    (true, "mp_I.out", "mpileup -ABQ0 -f mp.fa mp_I.sam"),
    (true, "mp_ID.out", "mpileup -ABQ0 -f mp.fa mp_ID.sam"),
    (true, "mp_N.out", "mpileup -ABQ0 -f mp.fa mp_N.sam"),
    (true, "mp_N2.out", "mpileup -ABQ0 -f mp.fa mp_N2.sam"),
    (true, "mp_P.out", "mpileup -ABQ0 -f mp.fa mp_P.sam"),
    (
        true,
        "mp_ID_rev.out",
        "mpileup -ABQ0 --reverse-del -f mp.fa mp_ID_rev.sam",
    ),
    (true, "mp1_d.out", "mpileup --no-output-del mpileup.1.bam"),
    (
        true,
        "mp1_dd.out",
        "mpileup --no-output-del --no-output-del mpileup.1.bam",
    ),
    (true, "mp1_i.out", "mpileup --no-output-ins mpileup.1.bam"),
    (
        true,
        "mp1_ii.out",
        "mpileup --no-output-ins --no-output-ins mpileup.1.bam",
    ),
    (
        true,
        "mp1_iidd.out",
        "mpileup --no-output-del --no-output-del --no-output-ins --no-output-ins mpileup.1.bam",
    ),
    (
        true,
        "mp1_ends.out",
        "mpileup --no-output-ends mpileup.1.bam",
    ),
    (true, "mp2.out", "mpileup -x -Q0 --output-mods mod1.sam"),
    (
        true,
        "mp2-noins.out",
        "mpileup -x -Q0 --output-mods --no-output-ins-mods mod1.sam",
    ),
];

#[test]
fn mpileup_reg() {
    let d = mp_dir();
    for &(pass, exp, line) in MPILEUP_REG {
        let r = run_bytes(&d.args(line), b"");
        reg_case(&d, pass, exp, &r.out, line);
    }
    // 15: ls -1 mpileup.[123].$fmt > 15.list.tmp; mpileup -x -b 15.list.tmp
    let list = d.dir.join("15.list.tmp");
    let names: String = (1..=3)
        .map(|n| format!("{}\n", p(&d.dir.join(format!("mpileup.{n}.bam")))))
        .collect();
    std::fs::write(&list, names).expect("list");
    let r = run(&["mpileup", "-x", "-b", &p(&list)]);
    reg_case(&d, true, "15.out", &r.out, "15");
    // 35: the read groups of mpileup.1.bam but ERR013140 (sed/sort -u/grep -v)
    let v = run(&["view", &p(&d.dir.join("mpileup.1.bam"))]);
    let mut rgs: Vec<String> = show(&v.out)
        .lines()
        .filter_map(|l| {
            let at = l.rfind("RG:Z:")?;
            let rest = &l[at + 5..];
            let n = rest
                .find(|c: char| !(c.is_ascii_uppercase() || c.is_ascii_digit()))
                .unwrap_or(rest.len());
            Some(rest[..n].to_string())
        })
        .collect();
    rgs.sort();
    rgs.dedup();
    let rgs: String = rgs
        .into_iter()
        .filter(|r| !r.contains("ERR013140"))
        .map(|r| r + "\n")
        .collect();
    let rgf = d.dir.join("35.rg.tmp");
    std::fs::write(&rgf, rgs).expect("rg");
    let r = run(&["mpileup", "-G", &p(&rgf), &p(&d.dir.join("mpileup.1.bam"))]);
    reg_case(&d, true, "35.out", &r.out, "35");
    // 43-46: view ... | mpileup -x [--rf/--ff] -
    let bam = p(&d.dir.join("mpileup.1.bam"));
    for (exp, view, mp) in [
        ("43.out", vec!["-h", "-f", "16"], vec!["-x"]),
        ("44.out", vec!["-h"], vec!["-x", "--rf", "0x10"]),
        ("45.out", vec!["-h", "-F", "16"], vec!["-x"]),
        ("46.out", vec!["-h"], vec!["-x", "--ff", "0x714"]),
    ] {
        let mut va: Vec<String> = vec!["view".into()];
        va.extend(view.iter().map(|s| (*s).to_string()));
        va.push(bam.clone());
        let sam = run_bytes(&va, b"");
        ok(&sam, "view");
        let mut ma: Vec<String> = vec!["mpileup".into()];
        ma.extend(mp.iter().map(|s| (*s).to_string()));
        ma.push("-".into());
        let r = run_bytes(&ma, &sam.out);
        reg_case(&d, true, exp, &r.out, exp);
    }
    // 47: -d 8500 ... deep.sam | awk '{print $4}'
    let r = run_bytes(
        &d.args("mpileup -x -d 8500 -B -f mpileup.ref.fa deep.sam"),
        b"",
    );
    reg_case(&d, true, "47.out", &fields(&r.out, &[3]), "47");
}

/// The single-command lines of depth.reg.
const DEPTH_REG: &[(bool, &str, &str)] = &[
    (true, "d1_1.out", "depth xx#depth1.sam"),
    (true, "d1_2.out", "depth xx#depth2.sam"),
    (true, "d1_12.out", "depth xx#depth1.sam xx#depth2.sam"),
    (
        true,
        "d1_12.out",
        "depth -r xx:5-16 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d1_12.out",
        "depth -b xx.bed xx#depth1.sam xx#depth2.sam",
    ),
    (
        true,
        "d2_12r.out",
        "depth -r xx:8-13 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d2_12r.out",
        "depth -b xx.bed2 xx#depth1.sam xx#depth2.sam",
    ),
    (
        true,
        "d3_12r1a.out",
        "depth -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d3_12r1a.out",
        "depth -a -b xx.bed xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d3_12r2a.out",
        "depth -a -r xx:8-13 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d3_12r2a.out",
        "depth -a -b xx.bed2 xx#depth1.bam xx#depth2.bam",
    ),
    (true, "d3_3.out", "depth -a xx#depth3.bam"),
    (true, "d4_12.out", "depth -a -a xx#depth1.bam xx#depth2.bam"),
    (
        true,
        "d4_12r.out",
        "depth -a -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
    ),
    (
        true,
        "d4_12b.out",
        "depth -a -a -b xx.bed xx#depth1.bam xx#depth2.bam",
    ),
    (true, "d5_all1.out", "depth xx#depth3.bam"),
    (true, "d5_all2.out", "depth -a xx#depth3.bam"),
    (true, "d5_all3.out", "depth -aa xx#depth3.bam"),
    (true, "d5_blank.out", "depth -r xy:5-6 xx#depth3.bam"),
    (true, "d5_xy1.out", "depth -a -r xy:5-6 xx#depth3.bam"),
    (true, "d5_xy1.out", "depth -aa -r xy:5-6 xx#depth3.bam"),
    (true, "d5_xx1.out", "depth -r xx:4-10 xx#depth3.bam"),
    (true, "d5_xx2.out", "depth -a -r xx:4-10 xx#depth3.bam"),
    (true, "d5_xx2.out", "depth -aa -r xx:4-10 xx#depth3.bam"),
    (true, "d5_blank.out", "depth -r xx:9 xx#depth3.bam"),
    (true, "d5_xx3.out", "depth -a -r xx:9 xx#depth3.bam"),
    (true, "d5_xx3.out", "depth -aa -r xx:9 xx#depth3.bam"),
    (true, "d5_b3.out", "depth -b xx.bed3 xx#depth3.bam"),
    (true, "d5_b3aa.out", "depth -aa -b xx.bed3 xx#depth3.bam"),
    (false, "d5_b3a.out", "depth -a -b xx.bed3 xx#depth3.bam"),
    (true, "d5_all4.out", "depth -aa xx#depth-noreads.bam"),
    (true, "d6_wdel.out", "depth -J depth_del.sam"),
    (true, "d6_nodel.out", "depth depth_del.sam"),
    (true, "d7_nodup.out", "depth -s xx#depth4.sam"),
    (true, "d7_nodup2.out", "depth -s xx#depth5.sam"),
    (true, "d8_noQC.out", "depth xx#depth4.sam"),
    (true, "d8_QC.out", "depth -g QCFAIL xx#depth4.sam"),
    (true, "d8_noSUPP.out", "depth -G 2048 xx#depth4.sam"),
    (
        true,
        "d8_noSUPP.out",
        "depth --excl-flags SUPPLEMENTARY xx#depth4.sam",
    ),
    (
        true,
        "d8_PROPER.out",
        "depth --incl-flags PROPER_PAIR xx#depth4.sam",
    ),
    (
        true,
        "d8_PROSUP.out",
        "depth --incl-flags 2050 xx#depth4.sam",
    ),
    (
        true,
        "d8_R1PROP.out",
        "depth --require-flags PROPER_PAIR,READ1 xx#depth4.sam",
    ),
];

/// The mpileup lines of depth.reg (`| perl -lane 'print "$F[0]\t$F[1]\t$F[3]..."'`).
const DEPTH_REG_MPILEUP: &[(&str, &str, &[usize])] = &[
    ("d1_1.out", "mpileup -ABQ0 xx#depth1.sam", &[0, 1, 3]),
    ("d1_2.out", "mpileup -ABQ0 xx#depth2.sam", &[0, 1, 3]),
    (
        "d1_12.out",
        "mpileup -ABQ0 xx#depth1.sam xx#depth2.sam",
        &[0, 1, 3, 6],
    ),
    (
        "d1_12.out",
        "mpileup -ABQ0 -r xx:5-16 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d1_12.out",
        "mpileup -ABQ0 -l xx.bed xx#depth1.sam xx#depth2.sam",
        &[0, 1, 3, 6],
    ),
    (
        "d2_12r.out",
        "mpileup -ABQ0 -r xx:8-13 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d2_12r.out",
        "mpileup -ABQ0 -l xx.bed2 xx#depth1.sam xx#depth2.sam",
        &[0, 1, 3, 6],
    ),
    (
        "d3_12r1a.out",
        "mpileup -ABQ0 -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d3_12r1a.out",
        "mpileup -ABQ0 -a -l xx.bed xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d3_12r2a.out",
        "mpileup -ABQ0 -a -r xx:8-13 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d3_12r2a.out",
        "mpileup -ABQ0 -a -l xx.bed2 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d4_12.out",
        "mpileup -ABQ0 -a -a xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d4_12r.out",
        "mpileup -ABQ0 -a -a -r xx:5-16 xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
    (
        "d4_12b.out",
        "mpileup -ABQ0 -a -a -l xx.bed xx#depth1.bam xx#depth2.bam",
        &[0, 1, 3, 6],
    ),
];

#[test]
fn depth_reg() {
    let d = mp_dir();
    for &(pass, exp, line) in DEPTH_REG {
        let r = run_bytes(&d.args(line), b"");
        reg_case(&d, pass, exp, &r.out, line);
    }
    for &(exp, line, cols) in DEPTH_REG_MPILEUP {
        let r = run_bytes(&d.args(line), b"");
        reg_case(&d, true, exp, &fields(&r.out, cols), line);
    }
}

#[test]
#[ignore = "CRAM is not yet ported (phase 7): the $fmt=cram runs of mpileup.reg (13-24, 26-28, 37-42, a0) and its CRAM INIT lines"]
fn mpileup_reg_cram() {}

/// `test_mpileup` of test.pl.
#[test]
fn test_mpileup() {
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    let dat = test_dir().join("dat");
    let mut bams = Vec::new();
    for f in ["mpileup.1", "mpileup.2", "mpileup.3"] {
        let bam = t.join(format!("{f}.bam"));
        ok(
            &run(&[
                "view",
                "-b",
                &p(&dat.join(format!("{f}.sam"))),
                "-o",
                &p(&bam),
            ]),
            "view",
        );
        ok(&run(&["index", &p(&bam)]), "index");
        bams.push(bam);
    }
    let list: String = bams.iter().map(|b| format!("{}\n", p(b))).collect();
    std::fs::write(t.join("mpileup.bam.list"), &list).expect("list");
    let urls: String = bams
        .iter()
        .map(|b| {
            let s = p(b).replace('\\', "/");
            let s = if s.starts_with('/') {
                s
            } else {
                format!("/{s}")
            };
            format!("file://{s}\n")
        })
        .collect();
    std::fs::write(t.join("mpileup.bam.urllist"), &urls).expect("urls");
    // cp mpileup.ref.fa; bgzip -fi; samtools faidx mpileup.ref.fa.gz
    let fa = std::fs::read(dat.join("mpileup.ref.fa")).expect("ref");
    let gz = t.join("mpileup.ref.fa.gz");
    {
        let f = std::fs::File::create(&gz).expect("gz");
        let mut w = opaqs_hts::bgzfio::BgzfWriter::new(Box::new(f), -1);
        w.write(&fa).expect("write");
        w.close().expect("close");
    }
    ok(&run(&["faidx", &p(&gz)]), "faidx");
    let want_out = std::fs::read(dat.join("mpileup.out.1")).expect("out.1");
    let want_err = std::fs::read(dat.join("mpileup.err.1")).expect("err.1");
    // the URL list names file:///C:/... on Windows, which the port reads as Linux does
    // (ledger D5: no drive-letter rule), so it runs on Unix only
    let lists: &[&str] = if cfg!(windows) {
        &["mpileup.bam.list"]
    } else {
        &["mpileup.bam.list", "mpileup.bam.urllist"]
    };
    for &l in lists {
        let r = run(&[
            "mpileup",
            "-b",
            &p(&t.join(l)),
            "-f",
            &p(&gz),
            "-r17:100-150",
        ]);
        assert_eq!(r.code, 0, "{l}: {}", show(&r.err));
        assert!(r.out == want_out, "{l}: {}", show(&r.out));
        assert!(r.err == want_err, "{l}: {}", show(&r.err));
    }
    // filter mask replaces (not just adds to) the default mask; | grep -v mpileup
    let r = run(&[
        "mpileup",
        "-B",
        "--ff",
        "0x14",
        "-f",
        &p(&gz),
        "-r17:1050-1060",
        &p(&bams[0]),
    ]);
    assert_eq!(r.code, 0);
    let grep_v: String = show(&r.out)
        .lines()
        .filter(|l| !l.contains("mpileup"))
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(
        grep_v.as_bytes(),
        &std::fs::read(dat.join("mpileup.out.3")).expect("out.3")[..]
    );
    // mpileup overlap.bam | grep 128814202
    let r = run(&["mpileup", &p(&test_dir().join("mpileup/overlap.bam"))]);
    assert_eq!(r.code, 0);
    let grep: String = show(&r.out)
        .lines()
        .filter(|l| l.contains("128814202"))
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(
        grep.as_bytes(),
        &std::fs::read(dat.join("mpileup.out.5")).expect("out.5")[..]
    );
    // reads beyond ref len and -a; issue 2363
    let m = test_dir().join("mpileup");
    for (exp, args) in [
        (
            "mpileup.out.6a",
            vec!["-Ba", "-f", "beyond_ref.fa", "beyond_ref.sam"],
        ),
        (
            "mpileup.out.6aa",
            vec!["-Baa", "-f", "beyond_ref.fa", "beyond_ref.sam"],
        ),
        (
            "mpileup.out.7",
            vec!["-B", "-f", "Issue2363.fa", "Issue2363.sam"],
        ),
    ] {
        let mut v = vec!["mpileup".to_string()];
        for a in args {
            v.push(if a.ends_with(".fa") || a.ends_with(".sam") {
                p(&m.join(a))
            } else {
                a.to_string()
            });
        }
        let r = run_bytes(&v, b"");
        assert_eq!(r.code, 0, "{exp}: {}", show(&r.err));
        let want = std::fs::read(dat.join(exp)).expect("expected");
        assert!(
            r.out == want,
            "{exp}\n{}\n---\n{}",
            show(&r.out),
            show(&want)
        );
    }
}

#[test]
#[ignore = "CRAM is not yet ported (phase 7): test_mpileup's mpileup.cram.list, mpileup.cram.urllist and the --ff 0x14 run on mpileup.1.cram"]
fn test_mpileup_cram() {}

/// `test_bedcov` of test.pl.
#[test]
fn test_bedcov() {
    let b = test_dir().join("bedcov");
    let bam = p(&b.join("bedcov.bam"));
    for (exp, args) in [
        ("bedcov.expected", vec!["bedcov.bed"]),
        ("bedcov_j.expected", vec!["-j", "bedcov.bed"]),
        (
            "bedcov_gG.expected",
            vec!["-g512", "-G2048", "bedcov_gG.bed"],
        ),
        ("bedcov_c.expected", vec!["-c", "bedcov_gG.bed"]),
    ] {
        let mut v = vec!["bedcov".to_string()];
        for a in args {
            v.push(if a.ends_with(".bed") {
                p(&b.join(a))
            } else {
                a.to_string()
            });
        }
        v.push(bam.clone());
        let r = run_bytes(&v, b"");
        assert_eq!(r.code, 0, "{exp}: {}", show(&r.err));
        let want = std::fs::read(b.join(exp)).expect("expected");
        assert!(r.out == want, "{exp}\n{}", show(&r.out));
    }
    let tmp = tempfile::tempdir().expect("tmp");
    let t = tmp.path();
    // with header
    let mut want = format!("#chrom\tchromStart\tchromEnd\t{bam}_cov\n").into_bytes();
    want.extend_from_slice(&std::fs::read(b.join("bedcov.expected")).expect("expected"));
    let r = run(&["bedcov", "-H", &p(&b.join("bedcov.bed")), &bam]);
    assert_eq!((r.code, show(&r.out)), (0, show(&want)));
    // with custom header; with an empty source header field
    for (bed, exp) in [
        (
            "#chrom\tchromStart\tchromEnd\tT1\nchr1\t12209228\t12209246\t10\n",
            format!(
                "#chrom\tchromStart\tchromEnd\tT1\t{bam}_cov\nchr1\t12209228\t12209246\t10\t24\n"
            ),
        ),
        (
            "#chrom\tchromStart\tchromEnd\t\nchr1\t12209228\t12209246\t10\n",
            format!(
                "#chrom\tchromStart\tchromEnd\t\t{bam}_cov\nchr1\t12209228\t12209246\t10\t24\n"
            ),
        ),
        (
            "chr1\t12209228\t12209246\t4\t5\t6\t7\t8\t9\t10\t11\t12\t13\t14\n",
            format!(
                "#chrom\tchromStart\tchromEnd\tname\tscore\tstrand\tthickStart\tthickEnd\titemRgb\tblockCount\tblockSizes\tblockStarts\t.\t.\t{bam}_cov\nchr1\t12209228\t12209246\t4\t5\t6\t7\t8\t9\t10\t11\t12\t13\t14\t24\n"
            ),
        ),
    ] {
        let f = t.join("h.bed");
        std::fs::write(&f, bed).expect("bed");
        let r = run(&["bedcov", "-H", &p(&f), &bam]);
        assert_eq!((r.code, show(&r.out)), (0, exp));
    }
}

/// `test_coverage` of test.pl.
#[test]
fn test_coverage() {
    let sample = test_dir().join("dat/sample.sam");
    let s = p(&sample);
    let c = test_dir().join("coverage");
    let tmp = tempfile::tempdir().expect("tmp");
    // sed '/A1/d'
    let s1 = tmp.path().join("sample1.sam");
    let txt: String = std::fs::read_to_string(&sample)
        .expect("sample")
        .lines()
        .filter(|l| !l.contains("A1"))
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(&s1, txt).expect("sample1");
    let s1 = p(&s1);
    for (exp, args) in [
        ("1.expected", vec![s.as_str()]),
        ("1.expected", vec!["--min-depth", "1", &s]),
        ("2.expected", vec!["--min-depth", "2", &s]),
        (
            "3.expected",
            vec!["--min-depth", "2", "-Q", "8", "-q", "45", &s],
        ),
        ("4.expected", vec!["--min-depth", "1", &s, &s1]),
        ("5.expected", vec!["--min-depth", "4", &s, &s1]),
    ] {
        let mut v = vec!["coverage"];
        v.extend(args);
        let r = run(&v);
        assert_eq!(r.code, 0, "{exp}: {}", show(&r.err));
        let want = std::fs::read(c.join(exp)).expect("expected");
        assert!(r.out == want, "{exp}\n{}", show(&r.out));
    }
}
