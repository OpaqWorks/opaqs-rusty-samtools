//! OpaqsRustySamtools: the samtools 1.25 command set, ported to Rust.
//!
//! Derived from samtools (MIT/Expat, Copyright (C) Genome Research Ltd.); see
//! `LICENSE-samtools` and `LICENSE-htslib`.
//!
//! Every command is `fn main(args, io) -> i32` with `args[0]` the command name (the `argv`
//! that `bamtk.c` hands to `main_xxx`), writing to the injected streams of [`Io`].
#![allow(
    // command mains keep the shape and names (c, g, s, b, h) of the C source so that they
    // can be checked against it line by line; their output is built printf by printf
    clippy::too_many_lines,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::format_push_string,
    clippy::single_match_else,
    // C file and function names in the docs
    clippy::doc_markdown,
    // reference ids are C ints; conversions are the ones samtools does
    clippy::cast_possible_wrap,
    // htslib-style: the message is already written, the caller only needs "failed"
    clippy::result_unit_err,
    clippy::needless_raw_string_hashes
)]
pub mod bamtk;
pub mod bedidx;
pub mod cmd;
pub mod sam_opts;
pub mod sanitize;
pub mod stdio;
pub mod util;

use std::io::Write;

pub use opaqs_hts::hfile::StdinSource;

/// The process streams (and the one environment variable) a command sees.
pub struct Io<'a> {
    /// What `"-"` reads: the process's fd 0 as its own OS handle (seekable when redirected
    /// from a file, as in C), or an injected stream.
    pub stdin: StdinSource<'a>,
    /// `isatty(STDIN_FILENO)`: samtools prints usage instead of reading a terminal.
    pub stdin_is_tty: bool,
    pub stdout: &'a mut dyn Write,
    pub stderr: &'a mut dyn Write,
    /// `getenv("POSIXLY_CORRECT") != NULL` (glibc getopt stops at the first operand).
    pub posixly_correct: bool,
}

impl std::fmt::Debug for Io<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Io")
            .field("stdin_is_tty", &self.stdin_is_tty)
            .finish_non_exhaustive()
    }
}

/// The OpaqsRustySamtools version: [`SAMTOOLS_COMPAT`], and the count of this program for it
/// (`build.rs`).
pub const VERSION: &str = env!("OPAQS_VERSION");
/// The samtools release this port follows.
pub const SAMTOOLS_COMPAT: &str = "1.25";

#[cfg(test)]
pub(crate) mod testutil {
    use crate::{Io, StdinSource};

    /// Run `samtools ARGS` in-process: (exit, stdout, stderr).
    pub fn run_io(
        args: &[&str],
        mut stdin: StdinSource<'_>,
        tty: bool,
        posixly_correct: bool,
    ) -> (i32, Vec<u8>, Vec<u8>) {
        let mut argv = vec!["samtools".to_string()];
        argv.extend(args.iter().map(|s| (*s).to_string()));
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = crate::bamtk::run(
            &argv,
            &mut Io {
                stdin: stdin.reborrow(),
                stdin_is_tty: tty,
                stdout: &mut out,
                stderr: &mut err,
                posixly_correct,
            },
        );
        (code, out, err)
    }

    /// As [`run_io`] with an empty, non-terminal stdin.
    pub fn run(args: &[&str]) -> (i32, Vec<u8>, Vec<u8>) {
        let mut inp: &[u8] = b"";
        run_io(args, StdinSource::Stream(&mut inp), false, false)
    }
}
