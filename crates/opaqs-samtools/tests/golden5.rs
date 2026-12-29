//! A small golden set made with the reference binary (kept in `tests/data/p5gold`), so that `cargo test` alone sees these
//! behaviours without the reference: fixmate's mate score (qualities from 15) and the flags
//! of a read without its mate; calmd's `-n` at its limit, `-C` between 10 and 20 and the NM
//! of a deletion; rmdup's quality sum; markdup's score (qualities from 15), hard clips in the
//! unclipped start and the single-read optical count of the chain check; ampliconclip's
//! binary search over primers that end at the same position.

use std::path::Path;

struct Run {
    code: i32,
    out: Vec<u8>,
    err: Vec<u8>,
}

fn run(words_in: &[&str]) -> Run {
    let mut argv = vec!["samtools".to_string()];
    argv.extend(words_in.iter().map(|s| (*s).to_string()));
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let mut inp: &[u8] = b"";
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

/// The text with markdup's COMMAND line put in words (it names the program and the paths).
fn words(v: &[u8]) -> Vec<u8> {
    let s = String::from_utf8_lossy(v).replace("\r\n", "\n");
    s.split('\n')
        .map(|l| {
            if l.starts_with("COMMAND:") {
                "COMMAND: X"
            } else {
                l
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        .into_bytes()
}

#[test]
fn phase5_golden_set_prints_what_the_reference_printed() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/p5gold");
    let tmp = tempfile::tempdir().expect("tmp");
    for e in std::fs::read_dir(&src).expect("data").flatten() {
        std::fs::copy(e.path(), tmp.path().join(e.file_name())).expect("copy");
    }
    let dir = format!("{}/", tmp.path().to_string_lossy());
    let cases = std::fs::read_to_string(src.join("cases.txt")).expect("cases");
    let mut count = 0;
    for line in cases.lines() {
        let mut fields = line.splitn(3, '\t');
        let (name, outf, line_args) = (
            fields.next().expect("name"),
            fields.next().expect("output"),
            fields.next().expect("args"),
        );
        // ampliconclip: the BED order in which this build's sort puts the two primers that
        // end at the same position as the reference's sort did (glibc keeps `ab`; the
        // reference's UCRT sort turned `ba` into `ab`; the model build sorts as UCRT does)
        let cmdline = if cfg!(feature = "model-win32-long") {
            line_args.to_string()
        } else {
            line_args.replace("eq_ba.bed", "eq_ab.bed")
        };
        let cmdline = cmdline.replace("{d}", &dir).replace("{o}", &dir);
        let words_in: Vec<&str> = cmdline.split(' ').collect();
        let res = run(&words_in);
        assert_eq!(res.code, 0, "{name}: {}", String::from_utf8_lossy(&res.err));
        let want = std::fs::read(src.join(format!("{name}.out"))).expect("expected");
        assert!(
            res.out == want,
            "{name}: stdout differs\n--- reference\n{}--- ours\n{}",
            String::from_utf8_lossy(&want),
            String::from_utf8_lossy(&res.out)
        );
        if outf != "-" {
            let got = std::fs::read(tmp.path().join(outf)).expect("output file");
            let want = std::fs::read(src.join(format!("{name}.file"))).expect("expected file");
            assert!(
                words(&got) == words(&want),
                "{name}: {outf} differs\n--- reference\n{}--- ours\n{}",
                String::from_utf8_lossy(&want),
                String::from_utf8_lossy(&got)
            );
            std::fs::remove_file(tmp.path().join(outf)).expect("rm");
        }
        count += 1;
    }
    assert_eq!(count, 10);
}
