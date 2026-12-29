//! `samtools quickcheck` (bam_quickcheck.c).
use crate::Io;
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::htsfile::{Category, HtsFile};
use opaqs_hts::log::Log;
use std::io::Write;

const QC_FAIL_OPEN: i32 = 2;
const QC_NOT_SEQUENCE: i32 = 4;
const QC_BAD_HEADER: i32 = 8;
const QC_NO_EOF_BLOCK: i32 = 16;
const QC_FAIL_CLOSE: i32 = 32;

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        concat!(
            "Usage: samtools quickcheck [options] <input> [...]\n",
            "Options:\n",
            "  -v              verbose output (repeat for more verbosity)\n",
            "  -q              suppress warning messages\n",
            "  -u              unmapped input (do not require targets in header)\n",
            "\n",
            "Notes:\n",
            "\n",
            "1. By default quickcheck will emit a warning message if and only if a file\n",
            "   fails the checks, in which case the exit status is non-zero.  Under normal\n",
            "   behaviour with valid data it will be silent and has a zero exit status.\n",
            "   The warning messages are purely for manual inspection and should not be \n",
            "   parsed by scripts.\n",
            "\n",
            "2. In order to use this command programmatically, you should check its exit\n",
            "   status.  One way to use quickcheck might be as a check that all BAM files in\n",
            "   a directory are okay:\n",
            "\n",
            "\tsamtools quickcheck *.bam && echo 'all ok' \\\n",
            "\t   || echo 'fail!'\n",
            "\n",
            "   The first level of verbosity lists only files that fail to stdout.\n",
            "   To obtain a parsable list of files that have failed, use this option:\n",
            "\n",
            "\tsamtools quickcheck -qv *.bam > bad_bams.fofn \\\n",
            "\t   && echo 'all ok' \\\n",
            "\t   || echo 'some files failed check, see bad_bams.fofn'\n",
        )
        .as_bytes(),
    );
}

/// `main_quickcheck`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    log.verbose = 0;
    let (mut verbose, mut quiet, mut unmapped) = (0, false, false);
    let mut g = Getopt::new_short(args, "vqu", io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        match u8::try_from(c).unwrap_or(0) {
            b'u' => unmapped = true,
            b'v' => verbose += 1,
            b'q' => quiet = true,
            _ => {
                usage(log.err());
                return 1;
            }
        }
    }
    let files = g.operands().to_vec();
    if files.is_empty() {
        usage(io.stdout);
        return 1;
    }
    if verbose >= 2 {
        let _ = writeln!(log.err(), "verbosity set to {verbose}");
    }
    if verbose >= 4 {
        log.verbose = 3;
    }
    let mut ret = 0;
    for fname in &files {
        let mut state = 0;
        let mut qc = |log: &mut Log<'_>, st: i32, msg: String| {
            state |= st;
            if !quiet || verbose >= 2 {
                let _ = log.err().write_all(msg.as_bytes());
            }
        };
        if verbose >= 3 {
            let _ = writeln!(log.err(), "checking {fname}");
        }
        match HtsFile::open(fname, Some(io.stdin.reborrow()), None, &mut log) {
            Err(_) => qc(
                &mut log,
                QC_FAIL_OPEN,
                format!("{fname} could not be opened for reading.\n"),
            ),
            Ok(mut fp) => {
                if verbose >= 3 {
                    let _ = writeln!(log.err(), "opened {fname}");
                }
                if fp.get_format().category == Category::SequenceData {
                    if verbose >= 3 {
                        let _ = writeln!(log.err(), "{fname} is sequence data");
                    }
                    match fp.hdr_read(&mut log) {
                        Err(_) => qc(
                            &mut log,
                            QC_BAD_HEADER,
                            format!("{fname} caused an error whilst reading its header.\n"),
                        ),
                        Ok(h) => {
                            if !unmapped && h.nref() == 0 {
                                qc(
                                    &mut log,
                                    QC_BAD_HEADER,
                                    format!("{fname} had no targets in header.\n"),
                                );
                            } else if verbose >= 3 {
                                let _ = writeln!(
                                    log.err(),
                                    "{fname} has {} targets in header.",
                                    h.nref()
                                );
                            }
                        }
                    }
                } else {
                    qc(
                        &mut log,
                        QC_NOT_SEQUENCE,
                        format!("{fname} was not identified as sequence data.\n"),
                    );
                }
                let r = fp.check_eof();
                if r < 0 {
                    qc(
                        &mut log,
                        QC_NO_EOF_BLOCK,
                        format!("{fname} caused an error whilst checking for EOF block.\n"),
                    );
                } else {
                    match r {
                        0 => qc(
                            &mut log,
                            QC_NO_EOF_BLOCK,
                            format!("{fname} was missing EOF block when one should be present.\n"),
                        ),
                        1 if verbose >= 3 => {
                            let _ = writeln!(log.err(), "{fname} has good EOF block.");
                        }
                        2 if verbose >= 3 => {
                            let _ = writeln!(
                                log.err(),
                                "{fname} cannot be checked for EOF block as it is not seekable."
                            );
                        }
                        3 if verbose >= 3 => {
                            let _ = writeln!(
                                log.err(),
                                "{fname} cannot be checked for EOF block because its filetype does not contain one."
                            );
                        }
                        _ => {}
                    }
                }
                if fp.close() < 0 {
                    qc(
                        &mut log,
                        QC_FAIL_CLOSE,
                        format!("{fname} did not close cleanly.\n"),
                    );
                }
            }
        }
        if state > 0 && verbose >= 1 {
            // fprintf(stdout, "%s\n", fn): one stdio call
            let _ = io.stdout.write_all(format!("{fname}\n").as_bytes());
        }
        ret |= state;
    }
    ret
}

#[cfg(test)]
mod tests {
    use crate::StdinSource;
    use crate::testutil::{run, run_io};
    use opaqs_hts::bgzfio::BgzfWriter;
    use std::path::Path;

    fn bgzf(data: &[u8], with_eof: bool) -> Vec<u8> {
        let mut out = Vec::new();
        {
            let mut w = BgzfWriter::new(Box::new(&mut out), -1);
            w.write(data).expect("write");
            w.close().expect("close");
        }
        if !with_eof {
            out.truncate(out.len() - 28);
        }
        out
    }

    /// A minimal BAM: header with one reference, no records.
    fn bam(with_eof: bool) -> Vec<u8> {
        let mut b = b"BAM\x01".to_vec();
        let text = b"@SQ\tSN:c\tLN:9\n";
        b.extend_from_slice(&(text.len() as u32).to_le_bytes());
        b.extend_from_slice(text);
        b.extend_from_slice(&1u32.to_le_bytes());
        b.extend_from_slice(&2u32.to_le_bytes());
        b.extend_from_slice(b"c\0");
        b.extend_from_slice(&9u32.to_le_bytes());
        bgzf(&b, with_eof)
    }

    fn qc(dir: &Path, name: &str, bytes: &[u8]) -> (i32, String) {
        let p = dir.join(name);
        std::fs::write(&p, bytes).expect("write");
        let ps = p.to_string_lossy().into_owned();
        let (c, o, _) = run(&["quickcheck", "-v", &ps]);
        let o = String::from_utf8(o).expect("utf8");
        (c, o.replace(&ps, "F"))
    }

    #[test]
    fn exit_bits_are_exact() {
        let d = tempfile::tempdir().expect("tmp");
        let p = d.path();
        // 4: not sequence data
        assert_eq!(
            qc(p, "a.vcf", b"##fileformat=VCFv4.2\n#CHROM\tPOS\n"),
            (4, "F\n".into())
        );
        let bcf = b"BCF\x02\x02\x05\x00\x00\x00##x\n\0";
        assert_eq!(qc(p, "a.bcf", &bgzf(bcf, true)), (4, "F\n".into()));
        assert_eq!(qc(p, "b.bcf", &bgzf(bcf, false)), (4 | 16, "F\n".into()));
        // an index is not a format hts_hopen opens (default: EFTYPE): 2, not 4
        assert_eq!(
            qc(p, "a.tbi", &bgzf(b"TBI\x01\0\0\0\0", true)),
            (2, "F\n".into())
        );
        assert_eq!(qc(p, "a.txt", b"hello world\n"), (4, "F\n".into()));
        assert_eq!(qc(p, "a.bed", b"chr1\t10\t20\n"), (4, "F\n".into()));
        assert_eq!(qc(p, "empty", b""), (4, "F\n".into()));
        assert_eq!(
            qc(p, "e.bz2", b"BZh9\x17\x72\x45\x38\x50\x90\0\0\0\0"),
            (4, "F\n".into())
        );
        // 2: cannot open
        let (c, o, _) = run(&["quickcheck", "-v", "no/such/file.bam"]);
        assert_eq!((c, o.as_slice()), (2, &b"no/such/file.bam\n"[..]));
        // 8: header error (and no targets)
        assert_eq!(qc(p, "bad.sam", b"@SQ\tSN:a\n"), (8, "F\n".into()));
        assert_eq!(qc(p, "none.sam", b"@CO\tx\n"), (8, "F\n".into()));
        // 16: no EOF block
        assert_eq!(qc(p, "t.bam", &bam(false)), (16, "F\n".into()));
        assert_eq!(qc(p, "ok.bam", &bam(true)), (0, String::new()));
        // bits combine across files
        let a = p.join("a.vcf").to_string_lossy().into_owned();
        let t = p.join("t.bam").to_string_lossy().into_owned();
        assert_eq!(run(&["quickcheck", &a, &t, "missing"]).0, 4 | 16 | 2);
    }

    #[test]
    fn stdin_redirected_from_a_file_is_checked_for_its_eof_block() {
        let d = tempfile::tempdir().expect("tmp");
        let p = d.path().join("t.bam");
        std::fs::write(&p, bam(false)).expect("write");
        let mut f = std::fs::File::open(&p).expect("open");
        let (c, o, e) = run_io(
            &["quickcheck", "-vvv", "-"],
            StdinSource::File(&mut f),
            false,
            false,
        );
        assert_eq!(c, 16);
        assert_eq!(o, b"-\n");
        let e = String::from_utf8(e).expect("utf8");
        // (quickcheck sets hts_verbose to 0: no [W::bam_hdr_read] line)
        assert!(
            e.contains("- was missing EOF block when one should be present.\n"),
            "{e}"
        );
        // a pipe-like stream cannot be checked
        let data = bam(false);
        let mut s: &[u8] = &data;
        let (c, _, e) = run_io(
            &["quickcheck", "-vvv", "-"],
            StdinSource::Stream(&mut s),
            false,
            false,
        );
        assert_eq!(c, 0);
        let e = String::from_utf8(e).expect("utf8");
        assert!(
            e.contains("- cannot be checked for EOF block as it is not seekable.\n"),
            "{e}"
        );
    }
}
