//! The command front-end (`bamtk.c`): command names and aliases, `help`, `version`.
use crate::{Io, SAMTOOLS_COMPAT, VERSION, cmd};
use std::io::Write;

/// Every command name `bamtk.c` dispatches, with the C function it reaches.
const COMMANDS: &[(&str, &str)] = &[
    ("view", "view"),
    ("import", "import"),
    ("mpileup", "mpileup"),
    ("merge", "merge"),
    ("sort", "sort"),
    ("index", "index"),
    ("idxstat", "idxstats"),
    ("idxstats", "idxstats"),
    ("faidx", "faidx"),
    ("fqidx", "fqidx"),
    ("dict", "dict"),
    ("head", "head"),
    ("fixmate", "fixmate"),
    ("rmdup", "rmdup"),
    ("markdup", "markdup"),
    ("ampliconclip", "ampliconclip"),
    ("flagstat", "flagstat"),
    ("flagstats", "flagstat"),
    ("calmd", "calmd"),
    ("fillmd", "calmd"),
    ("reheader", "reheader"),
    ("cat", "cat"),
    ("targetcut", "targetcut"),
    ("phase", "phase"),
    ("depth", "depth"),
    ("coverage", "coverage"),
    ("bam2fq", "fastq"),
    ("fastq", "fastq"),
    ("fasta", "fastq"),
    ("pad2unpad", "depad"),
    ("depad", "depad"),
    ("bedcov", "bedcov"),
    ("bamshuf", "collate"),
    ("collate", "collate"),
    ("stat", "stats"),
    ("stats", "stats"),
    ("flag", "flags"),
    ("flags", "flags"),
    ("split", "split"),
    ("quickcheck", "quickcheck"),
    ("addreplacerg", "addreplacerg"),
    ("tview", "tview"),
    ("ampliconstats", "ampliconstats"),
    ("samples", "samples"),
    ("consensus", "consensus"),
    ("reference", "reference"),
    ("cram-size", "cram-size"),
    ("checksum", "checksum"),
    ("reset", "reset"),
];

/// The `Program:`/`Version:` lines (ledger D2: this program names itself).
fn program_lines() -> String {
    format!(
        "\nProgram: OpaqsRustySamtools (Tools for alignments in the SAM format; samtools {SAMTOOLS_COMPAT} compatible)\n\
         Version: {VERSION} (samtools {SAMTOOLS_COMPAT} compatible, pure Rust, no htslib)\n\n"
    )
}

fn usage(fp: &mut dyn Write) {
    let mut s = program_lines();
    s.push_str(
        r#"Usage:   samtools <command> [options]

Commands:
  -- Indexing
     dict           create a sequence dictionary file
     faidx          index/extract FASTA
     fqidx          index/extract FASTQ
     index          index alignment

  -- Editing
     calmd          recalculate MD/NM tags and '=' bases
     fixmate        fix mate information
     reheader       replace BAM header
     targetcut      cut fosmid regions (for fosmid pool only)
     addreplacerg   adds or replaces RG tags
     markdup        mark duplicates
     ampliconclip   clip oligos from the end of reads

  -- File operations
     collate        shuffle and group alignments by name
     cat            concatenate BAMs
     consensus      produce a consensus Pileup/FASTA/FASTQ
     merge          merge sorted alignments
     mpileup        multi-way pileup
     sort           sort alignment file
     split          splits a file by read group
     quickcheck     quickly check if SAM/BAM/CRAM file appears intact
     fastq          converts a BAM to a FASTQ
     fasta          converts a BAM to a FASTA
     import         Converts FASTA or FASTQ files to SAM/BAM/CRAM
     reference      Generates a reference from aligned data
     reset          Reverts aligner changes in reads

  -- Statistics
     bedcov         read depth per BED region
     coverage       alignment depth and percent coverage
     depth          compute the depth
     flagstat       simple stats
     idxstats       BAM index stats
     cram-size      list CRAM Content-ID and Data-Series sizes
     phase          phase heterozygotes
     stats          generate stats (former bamcheck)
     ampliconstats  generate amplicon specific stats
     checksum       produce order-agnostic checksums of sequence content

  -- Viewing
     flags          explain BAM flags
     head           header viewer
     tview          text alignment viewer
     view           SAM<->BAM<->CRAM conversion
     depad          convert padded BAM to unpadded BAM
     samples        list the samples in a set of SAM/BAM/CRAM files

  -- Misc
     help [cmd]     display this help message or help for [cmd]
     version        detailed version information

"#,
    );
    let _ = fp.write_all(s.as_bytes());
}

/// What `version` prints first when the test-only feature `model-win32-long` is built in
/// (Cargo.toml): such an EXE must never be taken for the program.
pub const MODEL_NOTE: &str = "TEST MODEL BUILD (model-win32-long): computes like the Windows build of samtools \
     with its 32-bit long. Not for use.\n";

/// `samtools version` / `--version` (ledger D2).
pub fn long_version() -> String {
    let mut s = format!(
        "OpaqsRustySamtools {VERSION} (samtools {SAMTOOLS_COMPAT} compatible)\n\
         Using opaqs-hts {VERSION} (htslib {SAMTOOLS_COMPAT} compatible, pure Rust)\n\
         Port of samtools and htslib, Copyright (C) 2026 Genome Research Ltd.\n\
         \n\
         Not samtools: an independent pure-Rust reimplementation of samtools {SAMTOOLS_COMPAT}.\n"
    );
    if cfg!(feature = "model-win32-long") {
        s.insert_str(0, MODEL_NOTE);
    }
    s.push_str("\nsamtools licence:\n");
    s.push_str(include_str!("../LICENSE-samtools"));
    s.push_str("\nhtslib licence:\n");
    s.push_str(include_str!("../LICENSE-htslib"));
    s
}

/// `samtools --version-only`.
pub fn version_only() -> String {
    format!("{SAMTOOLS_COMPAT}+htslib-{SAMTOOLS_COMPAT} (OpaqsRustySamtools {VERSION})\n")
}

/// The C function a command name reaches, if any.
pub fn resolve(name: &str) -> Option<&'static str> {
    COMMANDS.iter().find(|(n, _)| *n == name).map(|(_, f)| *f)
}

/// `main` of `bamtk.c`; `argv[0]` is the program name.
pub fn run(argv: &[String], io: &mut Io<'_>) -> i32 {
    if argv.len() < 2 {
        usage(io.stderr);
        return 1;
    }
    let mut args: Vec<String> = argv.to_vec();
    if args[1] == "help" || args[1] == "--help" {
        if args.len() == 2 {
            usage(io.stdout);
            return 0;
        }
        // "samtools help COMMAND [...]" becomes "samtools COMMAND" (argv++, argc = 2)
        args = vec![args[1].clone(), args[2].clone()];
    }
    let name = args[1].clone();
    let sub = &args[1..];
    let ret = match name.as_str() {
        "pileup" => {
            let _ = io.stderr.write_all(
                b"[main] The `pileup' command has been removed. Please use `mpileup' instead.\n",
            );
            return 1;
        }
        "version" | "--version" => {
            let _ = io.stdout.write_all(long_version().as_bytes());
            0
        }
        "--version-only" => {
            let _ = io.stdout.write_all(version_only().as_bytes());
            0
        }
        _ => match resolve(&name) {
            Some("flags") => cmd::flags::main(sub, io),
            Some("flagstat") => cmd::flagstat::main(sub, io),
            Some("idxstats") => cmd::idxstats::main(sub, io),
            Some("quickcheck") => cmd::quickcheck::main(sub, io),
            Some("head") => cmd::head::main(sub, io),
            Some("index") => cmd::index::main(sub, io),
            Some("faidx") => cmd::faidx::main(sub, io),
            Some("fqidx") => cmd::faidx::fqidx_main(sub, io),
            Some("dict") => cmd::dict::main(sub, io),
            Some("view") => cmd::view::main(&args, io),
            Some("sort") => cmd::bam_sort::sort_main(&args, io),
            Some("merge") => cmd::bam_sort::merge_main(&args, io),
            Some("cat") => cmd::bam_cat::main(&args, io),
            Some("collate") => cmd::bamshuf::main(&args, io),
            Some("split") => cmd::bam_split::main(&args, io),
            Some("reheader") => cmd::bam_reheader::main(&args, io),
            Some("addreplacerg") => cmd::bam_addrprg::main(&args, io),
            Some("samples") => cmd::bam_samples::main(&args, io),
            Some("reset") => cmd::reset::main(&args, io),
            Some("mpileup") => cmd::bam_plcmd::main(sub, io),
            Some("depth") => cmd::bam2depth::main(sub, io),
            Some("bedcov") => cmd::bedcov::main(sub, io),
            Some("coverage") => cmd::coverage::main(sub, io),
            Some("targetcut") => cmd::cut_target::main(sub, io),
            Some("phase") => cmd::phase::main(&args, io),
            Some("consensus") => cmd::bam_consensus::main(sub, io),
            Some("fixmate") => cmd::bam_mate::main(&args, io),
            Some("calmd") => cmd::bam_md::main(&args, io),
            Some("depad") => cmd::padding::main(&args, io),
            Some("rmdup") => cmd::bam_rmdup::main(&args, io),
            Some("markdup") => cmd::bam_markdup::main(&args, io),
            Some("ampliconclip") => cmd::bam_ampliconclip::main(&args, io),
            Some("ampliconstats") => cmd::amplicon_stats::main(&args, io),
            Some("fastq") => cmd::bam_fastq::main(&args, io),
            Some("import") => cmd::bam_import::main(&args, io),
            Some("checksum") => cmd::bam_checksum::main(sub, io),
            Some("reference") => cmd::reference::main(sub, io),
            Some("stats") => cmd::stats::main(sub, io),
            Some("cram-size") => cmd::cram_size::main(sub, io),
            Some("tview") => cmd::bam_tview::main(sub, io),
            // every name of COMMANDS has its line above (test `every_command_is_ported`)
            Some(_) | None => {
                let _ = writeln!(io.stderr, "[main] unrecognized command '{name}'");
                return 1;
            }
        },
    };
    if let Err(e) = io.stdout.flush() {
        let errno = opaqs_hts::log::Errno::from_io(&e);
        crate::util::print_error_errno(
            io.stdout,
            io.stderr,
            &name,
            b"closing standard output failed",
            Some(errno),
        );
        return 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run_args(args: &[&str]) -> (i32, String, String) {
        let mut argv = vec!["samtools".to_string()];
        argv.extend(args.iter().map(|s| (*s).to_string()));
        let mut inp: &[u8] = b"";
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = run(
            &argv,
            &mut Io {
                stdin: crate::StdinSource::Stream(&mut inp),
                stdin_is_tty: true,
                stdout: &mut out,
                stderr: &mut err,
                posixly_correct: false,
            },
        );
        (
            code,
            String::from_utf8_lossy(&out).into_owned(),
            String::from_utf8_lossy(&err).into_owned(),
        )
    }

    #[test]
    fn dispatch_messages_and_exit_codes() {
        assert_eq!(
            run_args(&["frobnicate"]),
            (
                1,
                String::new(),
                "[main] unrecognized command 'frobnicate'\n".into()
            )
        );
        // `bamshuf` is `collate` (main_bamshuf), its own name in getopt's messages
        assert_eq!(
            run_args(&["bamshuf", "-Z", "x.bam"]).2.lines().next(),
            Some("bamshuf: invalid option -- 'Z'")
        );
        assert_eq!(
            run_args(&["pileup"]),
            (
                1,
                String::new(),
                "[main] The `pileup' command has been removed. Please use `mpileup' instead.\n"
                    .into()
            )
        );
        let (c, o, e) = run_args(&["help"]);
        assert_eq!((c, e.as_str()), (0, ""));
        assert!(o.starts_with("\nProgram: OpaqsRustySamtools"));
        let (c, o, e) = run_args(&[]);
        assert_eq!((c, o.as_str()), (1, ""));
        assert!(
            e.contains("\nUsage:   samtools <command> [options]\n\nCommands:\n  -- Indexing\n")
        );
        // "help CMD ..." runs CMD with no arguments
        let (c, o, _) = run_args(&["help", "flags", "0x4"]);
        assert_eq!(c, 0);
        assert!(o.starts_with("About: Convert between textual and numeric flag representation\n"));
        assert_eq!(
            run_args(&["help", "help"]).2,
            "[main] unrecognized command 'help'\n"
        );
        assert_eq!(run_args(&["idxstat"]).0, 0);
        assert_eq!(run_args(&["flagstats"]).0, 0);
        assert_eq!(run_args(&["flag"]).0, 0);
    }

    #[test]
    fn every_command_is_ported() {
        for (name, _) in COMMANDS {
            // an option no command has: each says so itself
            let e = run_args(&[name, "--no-such-option"]).2;
            assert!(!e.contains("unrecognized command"), "{name}: {e}");
        }
    }

    #[test]
    fn version_texts_name_this_program() {
        let (c, o, _) = run_args(&["--version-only"]);
        assert_eq!(
            (c, o),
            (
                0,
                format!("1.25+htslib-1.25 (OpaqsRustySamtools {VERSION})\n")
            )
        );
        let (c, o, _) = run_args(&["version"]);
        assert_eq!(c, 0);
        // the note of the test-only model build comes first, and only in that build
        assert_eq!(
            o.starts_with(MODEL_NOTE),
            cfg!(feature = "model-win32-long")
        );
        let body = o.strip_prefix(MODEL_NOTE).unwrap_or(&o);
        assert!(body.starts_with(&format!(
            "OpaqsRustySamtools {VERSION} (samtools 1.25 compatible)\n"
        )));
        assert!(body.contains("Copyright (C) "));
        assert_eq!(run_args(&["--version"]).1, o);
    }
}
