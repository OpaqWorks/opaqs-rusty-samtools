//! `samtools dict` (dict.c: `dict_main`, `write_dict`, `read_alt_file`, `dict_usage`):
//! `kseq` over zlib's `gzread` ([`opaqs_hts::kseq`]) and htslib's MD5 ([`opaqs_hts::md5`]).
use crate::Io;
use crate::util::print_error_errno;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::htsfile::{HtsFile, OpenError};
use opaqs_hts::kseq::{GzFile, KSeq};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::md5::{Md5, hex};
use std::collections::HashSet;
use std::io::{Read, Write};

/// `args_t`.
#[derive(Debug, Default)]
struct Args {
    output_fname: Option<String>,
    alt_fname: Option<String>,
    assembly: Option<String>,
    species: Option<String>,
    uri: Option<String>,
    alias: bool,
    header: bool,
    is_alt: Option<HashSet<Vec<u8>>>,
}

fn dict_usage(err: &mut dyn Write) -> i32 {
    for l in [
        "\n",
        "About:   Create a sequence dictionary file from a fasta file\n",
        "Usage:   samtools dict [options] <file.fa|file.fa.gz>\n\n",
        "Options: -a, --assembly STR    assembly\n",
        "         -A, --alias, --alternative-name\n",
        "                               add AN tag by adding/removing 'chr'\n",
        "         -H, --no-header       do not print @HD line\n",
        "         -l, --alt FILE        add AH:* tag to alternate locus sequences\n",
        "         -o, --output FILE     file to write out dict file [stdout]\n",
        "         -s, --species STR     species\n",
        "         -u, --uri STR         URI [file:///abs/path/to/file.fa]\n",
        "\n",
    ] {
        let _ = err.write_all(l.as_bytes());
    }
    1
}

/// A reader that fails on the first read with `errno`: a directory, which Linux opens and
/// then cannot read (`EISDIR`).
struct FailingRead(Errno);

impl Read for FailingRead {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        let k = match self.0 {
            Errno::IsDir => std::io::ErrorKind::IsADirectory,
            _ => std::io::ErrorKind::Other,
        };
        Err(std::io::Error::new(k, self.0.strerror()))
    }
}

/// `realpath(fn, NULL)` (glibc: absolute, `.`/`..` and symbolic links resolved); `None`
/// when it fails. Written from knowledge of `realpath(3)`. On Windows, where the C code
/// would take its `_WIN32` branch (`_fullpath`), the canonical path without the `\\?\`
/// prefix std adds.
fn real_path(f: &str) -> Option<String> {
    let p = std::fs::canonicalize(f).ok()?;
    let s = p.to_string_lossy().into_owned();
    #[cfg(windows)]
    {
        if let Some(r) = s.strip_prefix(r"\\?\UNC\") {
            return Some(format!(r"\\{r}"));
        }
        if let Some(r) = s.strip_prefix(r"\\?\") {
            return Some(r.to_string());
        }
    }
    Some(s)
}

/// `write_dict(fn, args)`: 0, or 1 on failure.
fn write_dict(fname: &str, args: &Args, io: &mut Io<'_>) -> i32 {
    let src: Box<dyn Read + '_> = if fname == "-" {
        match &mut io.stdin {
            opaqs_hts::hfile::StdinSource::Stream(s) => Box::new(&mut **s),
            opaqs_hts::hfile::StdinSource::File(f) => Box::new(&mut **f),
            opaqs_hts::hfile::StdinSource::Closed => Box::new(FailingRead(Errno::BadF)),
        }
    } else if std::fs::metadata(fname).is_ok_and(|m| m.is_dir()) {
        Box::new(FailingRead(Errno::IsDir))
    } else {
        match opaqs_hts::hfile::open_file(std::path::Path::new(fname)) {
            Ok(f) => Box::new(f),
            Err(e) => {
                print_error_errno(
                    io.stdout,
                    io.stderr,
                    "dict",
                    format!("Cannot open {fname}").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        }
    };
    let fp = GzFile::new(src);
    let mut file_out = None;
    if let Some(of) = &args.output_fname {
        // ledger D17 (f): an -o that is the FASTA would be emptied before it is read
        if let Some(i) = crate::util::output_is_an_input(of, [fname]) {
            crate::util::print_error(
                io.stdout,
                io.stderr,
                "dict",
                &crate::util::output_is_an_input_message(of, i),
            );
            return 1;
        }
        // fopen(output, "w"): C stdio; Linux writes "\n" as "\n"
        match opaqs_hts::hfile::create_file(std::path::Path::new(of)) {
            Ok(f) => file_out = Some(std::io::BufWriter::new(f)),
            Err(e) => {
                print_error_errno(
                    &mut std::io::sink(),
                    io.stderr,
                    "dict",
                    format!("Cannot open {of} for writing").as_bytes(),
                    Some(e),
                );
                return 1;
            }
        }
    }
    let mut seq = KSeq::new(fp);
    let mut first_err: Option<Errno> = None;
    {
        let out: &mut dyn Write = match file_out.as_mut() {
            Some(f) => f,
            None => &mut *io.stdout,
        };
        // one write per fprintf; a failed write sets the stream's error flag
        let mut put = |b: &[u8]| {
            if let Err(e) = out.write_all(b)
                && first_err.is_none()
            {
                first_err = Some(Errno::from_io(&e));
            }
        };
        if args.header {
            put(b"@HD\tVN:1.0\tSO:unsorted\n");
        }
        let mut md5 = Md5::new();
        let real = if args.uri.is_none() && fname != "-" {
            real_path(fname)
        } else {
            None
        };
        // ledger D17: C (dict.c:81) takes any end of the reading for the end of the file, and
        // writes a dictionary of the part it saw, exit status 0
        let incomplete = loop {
            let r = seq.read();
            if r < -1 || seq.file().damaged() {
                break true;
            }
            if r < 0 {
                break false;
            }
            let s: Vec<u8> = seq
                .seq
                .iter()
                .filter(|&&c| (b'!'..=b'~').contains(&c))
                .map(u8::to_ascii_uppercase)
                .collect();
            md5.reset();
            md5.update(&s);
            let h = hex(&md5.finish());
            let name = &seq.name[..seq
                .name
                .iter()
                .position(|&c| c == 0)
                .unwrap_or(seq.name.len())];
            let mut line = b"@SQ\tSN:".to_vec();
            line.extend_from_slice(name);
            // LN:%d of an int count
            line.extend_from_slice(format!("\tLN:{}\tM5:{h}", s.len() as i32).as_bytes());
            put(&line);
            if args.is_alt.as_ref().is_some_and(|a| a.contains(name)) {
                put(b"\tAH:*");
            }
            if args.alias {
                let base: &[u8] = if let Some(rest) = name.strip_prefix(b"chr") {
                    put(&[b"\tAN:", rest].concat());
                    rest
                } else {
                    put(&[b"\tAN:chr", name].concat());
                    name
                };
                if base == b"M" {
                    put(b",chrMT,MT");
                } else if base == b"MT" {
                    put(b",chrM,M");
                }
            }
            if let Some(u) = &args.uri {
                put(format!("\tUR:{u}").as_bytes());
            } else if let Some(r) = &real {
                put(format!("\tUR:file://{r}").as_bytes());
            }
            if let Some(a) = &args.assembly {
                put(format!("\tAS:{a}").as_bytes());
            }
            if let Some(sp) = &args.species {
                put(format!("\tSP:{sp}").as_bytes());
            }
            put(b"\n");
        };
        if let Err(e) = out.flush()
            && first_err.is_none()
        {
            first_err = Some(Errno::from_io(&e));
        }
        if incomplete {
            print_error_errno(
                &mut std::io::sink(),
                io.stderr,
                "dict",
                format!(
                    "Error reading \"{fname}\": truncated or damaged, the dictionary is incomplete"
                )
                .as_bytes(),
                seq.file().errno,
            );
            return 1;
        }
    }
    if let Some(e) = first_err {
        let target = args.output_fname.as_deref().unwrap_or("stdout");
        print_error_errno(
            &mut std::io::sink(),
            io.stderr,
            "dict",
            format!("Error writing to \"{target}\"").as_bytes(),
            Some(e),
        );
        return 1;
    }
    0
}

/// `read_alt_file(is_alt, fname)`: 0, or -1 (message written).
fn read_alt_file(is_alt: &mut HashSet<Vec<u8>>, fname: &str, io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut fp = match HtsFile::open(fname, Some(io.stdin.reborrow()), None, &mut log) {
        Ok(f) => f,
        Err(OpenError(e)) => {
            print_error_errno(
                &mut std::io::sink(),
                log.err(),
                "dict",
                format!("Cannot open {fname}").as_bytes(),
                Some(e),
            );
            return -1;
        }
    };
    let mut line = Vec::new();
    let r = loop {
        let r = fp.hts_getline(&mut line, &mut log);
        if r < 0 {
            break r;
        }
        if line.is_empty() || line[0] == b'@' {
            continue;
        }
        let end = line
            .iter()
            .position(|&c| c == b'\t' || c == 0)
            .unwrap_or(line.len());
        is_alt.insert(line[..end].to_vec());
    };
    if r < -1 {
        let e = fp.errno();
        print_error_errno(
            &mut std::io::sink(),
            log.err(),
            "dict",
            format!("Error reading \"{fname}\"").as_bytes(),
            e,
        );
        return -1;
    }
    0
}

/// `dict_main`.
pub fn main(argv: &[String], io: &mut Io<'_>) -> i32 {
    let mut args = Args {
        header: true,
        ..Args::default()
    };
    let lopts = [
        LongOpt::new("help", HasArg::No, i32::from(b'h')),
        LongOpt::new("no-header", HasArg::No, i32::from(b'H')),
        LongOpt::new("alias", HasArg::No, i32::from(b'A')),
        LongOpt::new("alt", HasArg::Required, i32::from(b'l')),
        LongOpt::new("alternative-name", HasArg::No, i32::from(b'A')),
        LongOpt::new("assembly", HasArg::Required, i32::from(b'a')),
        LongOpt::new("species", HasArg::Required, i32::from(b's')),
        LongOpt::new("uri", HasArg::Required, i32::from(b'u')),
        LongOpt::new("output", HasArg::Required, i32::from(b'o')),
    ];
    let mut g = Getopt::new(argv, "?AhHa:l:s:u:o:", &lopts, io.posixly_correct);
    loop {
        let c = g.next(io.stderr);
        // while ((c = getopt_long(...)) > 0)
        if c == END || c <= 0 {
            break;
        }
        let a = g.optarg.clone();
        match u8::try_from(c).unwrap_or(0) {
            b'A' => args.alias = true,
            b'a' => args.assembly = a,
            b'l' => args.alt_fname = a,
            b's' => args.species = a,
            b'u' => args.uri = a,
            b'o' => args.output_fname = a,
            b'H' => args.header = false,
            _ => return dict_usage(io.stderr),
        }
    }
    let ops = g.operands().to_vec();
    let fname = match ops.first() {
        Some(f) => f.clone(),
        None if !io.stdin_is_tty => "-".to_string(),
        None => return dict_usage(io.stderr),
    };
    if let Some(alt) = args.alt_fname.clone() {
        let mut set = HashSet::new();
        if read_alt_file(&mut set, &alt, io) < 0 {
            return 1;
        }
        args.is_alt = Some(set);
    }
    write_dict(&fname, &args, io)
}
