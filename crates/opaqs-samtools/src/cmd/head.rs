//! `samtools head` (`main_head` in sam_view.c).
use crate::Io;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno, strtoull0};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::Bam1;
use opaqs_hts::sam::sam_format1;
use std::io::Write;

fn usage(fp: &mut dyn Write) {
    let _ = fp.write_all(
        concat!(
            "Usage: samtools head [OPTION]... [FILE]\n",
            "Options:\n",
            "  -h, --headers INT   Display INT header lines [all]\n",
            "  -n, --records INT   Display INT alignment record lines [none]\n",
        )
        .as_bytes(),
    );
    sam_global_opt_help(fp, "-.--T@-.");
}

/// The C string at the start of `v` (`fputs`/`puts` stop at a NUL).
fn cstr(v: &[u8]) -> &[u8] {
    &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())]
}

/// `main_head`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut lopts = global_lopts([b'-', 0, b'-', b'-', b'T', b'@']);
    lopts.push(LongOpt::new("headers", HasArg::Required, i32::from(b'h')));
    lopts.push(LongOpt::new("records", HasArg::Required, i32::from(b'n')));
    let mut all_headers = true;
    let mut nheaders: u64 = 0;
    let mut nrecords: u64 = 0;
    let mut g = Getopt::new(args, "h:n:T:@:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        if c == i32::from(b'h') {
            all_headers = false;
            nheaders = strtoull0(g.optarg.as_deref().unwrap_or(""));
            continue;
        }
        if c == i32::from(b'n') {
            nrecords = strtoull0(g.optarg.as_deref().unwrap_or(""));
            continue;
        }
        if c != i32::from(b'?')
            && parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) == 0
        {
            continue;
        }
        usage(log.err());
        return 1;
    }
    let ops = g.operands().to_vec();
    if ops.is_empty() && io.stdin_is_tty {
        usage(io.stdout);
        return 0;
    } else if ops.len() > 1 {
        usage(log.err());
        return 1;
    }
    let fname = ops.first().cloned().unwrap_or_else(|| "-".to_string());
    let mut fp = match sam_open_in(&fname, &ga, io.stdin.reborrow(), &mut log) {
        Ok(f) => f,
        Err(e) => {
            let m = if fname == "-" {
                "failed to open standard input for reading".to_string()
            } else {
                format!("failed to open \"{fname}\" for reading")
            };
            print_error_errno(io.stdout, log.err(), "head", m.as_bytes(), Some(e));
            return 1;
        }
    };
    let Ok(mut h) = fp.hdr_read(&mut log) else {
        let m = if fname == "-" {
            "failed to read the header".to_string()
        } else {
            format!("failed to read the header from \"{fname}\"")
        };
        print_error(io.stdout, log.err(), "head", m.as_bytes());
        return 1;
    };
    let text = cstr(h.str().unwrap_or(b"")).to_vec();
    if all_headers {
        let _ = io.stdout.write_all(&text);
    } else if nheaders > 0 {
        let mut lim = Some(0usize);
        for _ in 0..nheaders {
            match lim.and_then(|l| {
                text[l..]
                    .iter()
                    .position(|&c| c == b'\n')
                    .map(|k| l + k + 1)
            }) {
                Some(n) => lim = Some(n),
                None => {
                    lim = None;
                    break;
                }
            }
        }
        match lim {
            Some(l) => {
                let _ = io.stdout.write_all(&text[..l]);
            }
            None => {
                let _ = io.stdout.write_all(&text);
            }
        }
    }
    if nrecords > 0 {
        let mut b = Bam1::default();
        let mut line = Vec::new();
        let mut n = 0u64;
        let mut r = 0;
        while n < nrecords {
            r = fp.read1(&mut h, &mut b, &mut log);
            if r < 0 {
                break;
            }
            if sam_format1(&h, &b, &mut line, &mut log).is_err() {
                print_error_errno(
                    io.stdout,
                    log.err(),
                    "head",
                    b"couldn't format record",
                    Some(Errno::Inval),
                );
                return 1;
            }
            let _ = io.stdout.write_all(cstr(&line));
            let _ = io.stdout.write_all(b"\n");
            n += 1;
        }
        if r < -1 {
            print_error(
                io.stdout,
                log.err(),
                "head",
                format!("\"{fname}\" is truncated").as_bytes(),
            );
            return 1;
        }
    }
    let _ = fp.close();
    0
}

#[cfg(test)]
mod tests {
    use crate::testutil::run_io;
    use crate::{Io, StdinSource};
    use std::cell::RefCell;
    use std::io::{BufWriter, Write};
    use std::rc::Rc;

    /// One sink for both streams, tagging each write with the stream it came from.
    #[derive(Clone)]
    struct Tape(Rc<RefCell<Vec<(char, Vec<u8>)>>>, char);

    impl Write for Tape {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            self.0.borrow_mut().push((self.1, b.to_vec()));
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn print_error_flushes_stdout_first() {
        // two good records then a broken line: head prints the header and the records
        // (into a buffered stdout), then "is truncated" after fflush(stdout)
        let sam = b"@SQ\tSN:c\tLN:9\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\n\
                    r2\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\nbroken\n";
        let tape = Rc::new(RefCell::new(Vec::new()));
        let mut out = BufWriter::with_capacity(1 << 16, Tape(tape.clone(), 'o'));
        let mut err = Tape(tape.clone(), 'e');
        let mut inp: &[u8] = sam;
        let argv: Vec<String> = ["samtools", "head", "-n", "5"]
            .iter()
            .map(|s| (*s).to_string())
            .collect();
        let code = crate::bamtk::run(
            &argv,
            &mut Io {
                stdin: StdinSource::Stream(&mut inp),
                stdin_is_tty: false,
                stdout: &mut out,
                stderr: &mut err,
                posixly_correct: false,
            },
        );
        drop(out);
        assert_eq!(code, 1);
        let t = tape.borrow();
        let last_out = t.iter().rposition(|(s, _)| *s == 'o').expect("stdout");
        let msg = t
            .iter()
            .position(|(s, b)| *s == 'e' && b.starts_with(b"samtools head: "))
            .expect("print_error");
        assert!(last_out < msg, "stdout was written after the error: {t:?}");
        assert_eq!(t[msg].1, b"samtools head: \"-\" is truncated\n");
    }

    #[test]
    fn posixly_correct_stops_option_parsing_at_the_file() {
        let sam = b"@SQ\tSN:c\tLN:9\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\n";
        let d = tempfile::tempdir().expect("tmp");
        let p = d.path().join("a.sam");
        std::fs::write(&p, sam).expect("write");
        let ps = p.to_string_lossy().into_owned();
        let mut e: &[u8] = b"";
        let (c, o, _) = run_io(
            &["head", &ps, "-n", "1"],
            StdinSource::Stream(&mut e),
            false,
            false,
        );
        assert_eq!((c, o.as_slice()), (0, &sam[..]));
        let mut e: &[u8] = b"";
        let (c, o, err) = run_io(
            &["head", &ps, "-n", "1"],
            StdinSource::Stream(&mut e),
            false,
            true,
        );
        // three operands: usage on stderr
        assert_eq!((c, o.as_slice()), (1, &b""[..]));
        assert!(err.starts_with(b"Usage: samtools head [OPTION]... [FILE]\n"));
    }
}
