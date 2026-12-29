//! The options of a command line, read the way `getopt` and `getopt_long` read them on Linux.
//!
//! Written for this program from the documented behaviour (POSIX `getopt`, the manual page
//! getopt(3)) and from what programs on Linux print:
//!
//! * options may stand behind operands: the scan passes over operands, and at its end the
//!   operands are together behind all options. A `+` at the start of the option string, or
//!   `POSIXLY_CORRECT`, ends the scan at the first operand instead; a `-` there returns each
//!   operand as an option with the value 1;
//! * `--` ends the options, `-` alone is an operand;
//! * short options may be joined (`-ab`), an argument follows in the same word or the next
//!   (`-n5`, `-n 5`), an optional one (`o::`) only in the same word;
//! * long options take `--name=value` or `--name value` and may be cut to a beginning that
//!   fits one option only (or several that mean the same);
//! * after `+` or `-`, a `:` keeps the scan silent and reports a missing argument as `:`.
//!
//! The scan itself changes nothing in the command line. It sorts the words it has passed into
//! two lists, and [`Getopt::argv`] is put together from them when it ends.
use std::io::Write;

/// Whether an option takes an argument.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HasArg {
    No,
    Required,
    Optional,
}

/// A long option.
#[derive(Debug, Clone, Copy)]
pub struct LongOpt {
    pub name: &'static str,
    pub has_arg: HasArg,
    /// What [`Getopt::next`] returns for it.
    pub val: i32,
}

impl LongOpt {
    pub const fn new(name: &'static str, has_arg: HasArg, val: i32) -> Self {
        Self { name, has_arg, val }
    }

    /// Two names for one thing.
    fn same_as(&self, o: &Self) -> bool {
        (self.has_arg, self.val) == (o.has_arg, o.val)
    }
}

/// What becomes of an operand in front of an option.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Operands {
    PassOver,
    EndScan,
    Return,
}

/// The scan of a command line.
#[derive(Debug)]
pub struct Getopt {
    argv: Vec<String>,
    /// The short options, without the signs in front.
    short: Vec<u8>,
    long: Vec<LongOpt>,
    operands: Operands,
    silent: bool,
    /// The word the scan looks at next, and at the end the first operand in [`Self::argv`].
    pub optind: usize,
    /// The argument of the option just returned.
    pub optarg: Option<String>,
    /// After an error the option it is about; 0 before the first, and for a long one that is not
    /// known.
    pub optopt: i32,
    /// The next byte of the word of joined short options at `optind`; 0: in no such word.
    inside: usize,
    /// The places of the operands passed over.
    passed: Vec<usize>,
    ended: bool,
}

/// [`Getopt::next`] returns this when there are no more options.
pub const END: i32 = -1;

const UNKNOWN: i32 = b'?' as i32;

impl Getopt {
    /// A scan of `argv` behind its first word, the name of the program, for the short options
    /// of `optstring` and `longopts`. `posixly_correct`: `POSIXLY_CORRECT` is set.
    pub fn new(
        argv: &[String],
        optstring: &str,
        longopts: &[LongOpt],
        posixly_correct: bool,
    ) -> Self {
        let (operands, rest) = match optstring.as_bytes() {
            [b'-', rest @ ..] => (Operands::Return, rest),
            [b'+', rest @ ..] => (Operands::EndScan, rest),
            all if posixly_correct => (Operands::EndScan, all),
            all => (Operands::PassOver, all),
        };
        let (silent, short) = match rest {
            [b':', short @ ..] => (true, short),
            short => (false, short),
        };
        Self {
            argv: argv.to_vec(),
            short: short.to_vec(),
            long: longopts.to_vec(),
            operands,
            silent,
            optind: 1,
            optarg: None,
            optopt: 0,
            inside: 0,
            passed: Vec::new(),
            ended: false,
        }
    }

    /// The scan of a program that knows no long options.
    pub fn new_short(argv: &[String], optstring: &str, posixly_correct: bool) -> Self {
        Self::new(argv, optstring, &[], posixly_correct)
    }

    /// The words; after the end of the scan with the operands behind the options.
    pub fn argv(&self) -> &[String] {
        &self.argv
    }

    /// The words from `optind` on: after the end of the scan the operands.
    pub fn operands(&self) -> &[String] {
        self.argv.get(self.optind..).unwrap_or(&[])
    }

    /// The next option: the byte of a short one, `val` of a long one, `?` after an error (told
    /// to `err`), [`END`] behind the last.
    pub fn next(&mut self, err: &mut dyn Write) -> i32 {
        self.optarg = None;
        if self.ended {
            return END;
        }
        if self.inside > 0 {
            return self.short_option(err);
        }
        loop {
            let Some(word) = self.argv.get(self.optind) else {
                return self.end();
            };
            match word.as_bytes() {
                b"--" => {
                    self.optind += 1;
                    return self.end();
                }
                [b'-', b'-', ..] if !self.long.is_empty() => {
                    let word = word.clone();
                    return self.long_option(&word[2..], err);
                }
                [b'-', _, ..] => {
                    self.inside = 1;
                    return self.short_option(err);
                }
                _ => match self.operands {
                    Operands::PassOver => {
                        self.passed.push(self.optind);
                        self.optind += 1;
                    }
                    Operands::EndScan => return self.end(),
                    Operands::Return => {
                        self.optarg = self.next_word();
                        return 1;
                    }
                },
            }
        }
    }

    /// Ends the scan: the operands passed over move behind the other words seen so far.
    fn end(&mut self) -> i32 {
        self.ended = true;
        let mut passed = std::mem::take(&mut self.passed).into_iter().peekable();
        let (mut seen, mut behind) = (Vec::new(), Vec::new());
        for (i, w) in std::mem::take(&mut self.argv).into_iter().enumerate() {
            if passed.next_if_eq(&i).is_some() || i >= self.optind {
                behind.push(w);
            } else {
                seen.push(w);
            }
        }
        self.optind = self.optind.min(seen.len());
        seen.append(&mut behind);
        self.argv = seen;
        END
    }

    fn next_word(&mut self) -> Option<String> {
        let w = self.argv.get(self.optind).cloned();
        self.optind += usize::from(w.is_some());
        w
    }

    /// The short option at byte `inside` of the word at `optind`.
    fn short_option(&mut self, err: &mut dyn Write) -> i32 {
        let word = &self.argv[self.optind];
        let c = word.as_bytes()[self.inside];
        let rest = word.as_bytes()[self.inside + 1..].to_vec();
        // `:` is a sign in the option string and no option, `;` is kept free
        let known = (!b":;".contains(&c))
            .then(|| self.short.iter().position(|&s| s == c))
            .flatten();
        let has_arg = known.map(|i| match &self.short[i + 1..] {
            [b':', b':', ..] => HasArg::Optional,
            [b':', ..] => HasArg::Required,
            _ => HasArg::No,
        });
        let word_ends =
            rest.is_empty() || matches!(has_arg, Some(HasArg::Required | HasArg::Optional));
        if word_ends {
            self.inside = 0;
            self.optind += 1;
        } else {
            self.inside += 1;
        }
        let Some(has_arg) = has_arg else {
            return self.error(
                i32::from(c),
                UNKNOWN,
                err,
                &[b"invalid option -- '", &[c], b"'"],
            );
        };
        if has_arg != HasArg::No && !rest.is_empty() {
            self.optarg = Some(String::from_utf8_lossy(&rest).into_owned());
        } else if has_arg == HasArg::Required {
            self.optarg = self.next_word();
            if self.optarg.is_none() {
                let what: [&[u8]; 3] = [b"option requires an argument -- '", &[c], b"'"];
                return self.error(i32::from(c), self.missing(), err, &what);
            }
        }
        i32::from(c)
    }

    /// The long option `text` (`name` or `name=value`), the word at `optind`.
    fn long_option(&mut self, text: &str, err: &mut dyn Write) -> i32 {
        self.optind += 1;
        let (name, value) = match text.split_once('=') {
            Some((n, v)) => (n, Some(v)),
            None => (text, None),
        };
        let fits: Vec<LongOpt> = match self.long.iter().find(|o| o.name == name) {
            Some(o) => vec![*o],
            None => (self
                .long
                .iter()
                .filter(|o| o.name.starts_with(name))
                .copied())
            .collect(),
        };
        let quoted = [b"option '--", text.as_bytes(), b"'"].concat();
        let Some(&found) = fits.first() else {
            return self.error(0, UNKNOWN, err, &[b"unrecognized ", &quoted]);
        };
        let others: Vec<&LongOpt> = fits.iter().filter(|o| !o.same_as(&found)).collect();
        if !others.is_empty() {
            let list: String = (std::iter::once(&found).chain(others))
                .map(|o| format!(" '--{}'", o.name))
                .collect();
            let what: [&[u8]; 3] = [&quoted, b" is ambiguous; possibilities:", list.as_bytes()];
            return self.error(0, UNKNOWN, err, &what);
        }
        let quoted = [b"option '--", found.name.as_bytes(), b"'"].concat();
        self.optarg = value.map(String::from);
        match found.has_arg {
            HasArg::No if value.is_some() => {
                self.optarg = None;
                let what: [&[u8]; 2] = [&quoted, b" doesn't allow an argument"];
                return self.error(found.val, UNKNOWN, err, &what);
            }
            HasArg::Required if value.is_none() => {
                self.optarg = self.next_word();
                if self.optarg.is_none() {
                    let what: [&[u8]; 2] = [&quoted, b" requires an argument"];
                    return self.error(found.val, self.missing(), err, &what);
                }
            }
            _ => {}
        }
        found.val
    }

    /// What a missing argument returns.
    fn missing(&self) -> i32 {
        if self.silent {
            i32::from(b':')
        } else {
            UNKNOWN
        }
    }

    /// Tells `what`, unless the scan is silent, notes the option and returns `code`.
    fn error(&mut self, opt: i32, code: i32, err: &mut dyn Write, what: &[&[u8]]) -> i32 {
        self.optopt = opt;
        if !self.silent {
            let program = self.argv.first().map_or("", String::as_str);
            let line = [program.as_bytes(), b": ", &what.concat(), b"\n"].concat();
            // (who reads the command line cannot do anything about a closed stderr)
            let _ = err.write_all(&line);
        }
        code
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| (*s).to_string()).collect()
    }

    /// Run a whole scan: (returned options with their arguments, operands, stderr).
    fn scan(
        v: &[&str],
        os: &str,
        lo: &[LongOpt],
    ) -> (Vec<(i32, Option<String>)>, Vec<String>, String) {
        scan_env(v, os, lo, false)
    }

    fn scan_env(
        v: &[&str],
        os: &str,
        lo: &[LongOpt],
        posixly_correct: bool,
    ) -> (Vec<(i32, Option<String>)>, Vec<String>, String) {
        let mut g = Getopt::new(&args(v), os, lo, posixly_correct);
        let mut err = Vec::new();
        let mut got = Vec::new();
        loop {
            let c = g.next(&mut err);
            if c == END {
                break;
            }
            got.push((c, g.optarg.clone()));
        }
        (
            got,
            g.operands().to_vec(),
            String::from_utf8(err).expect("utf8"),
        )
    }

    const LO: &[LongOpt] = &[
        LongOpt::new("input-fmt", HasArg::Required, 300),
        LongOpt::new("input-fmt-option", HasArg::Required, 301),
        LongOpt::new("write-index", HasArg::No, 302),
        LongOpt::new("records", HasArg::Required, b'n' as i32),
        LongOpt::new("opt", HasArg::Optional, 303),
    ];

    #[test]
    fn permutation_and_double_dash() {
        let (o, rest, e) = scan(
            &["p", "a", "-n", "5", "b", "-x", "--", "-c", "d"],
            "n:x",
            LO,
        );
        assert_eq!(
            o,
            vec![(i32::from(b'n'), Some("5".into())), (i32::from(b'x'), None)]
        );
        assert_eq!(rest, args(&["a", "b", "-c", "d"]));
        assert_eq!(e, "");
    }

    #[test]
    fn clusters_and_attached_arguments() {
        let (o, rest, _) = scan(&["p", "-vqn3", "-n", "-1", "f"], "vqn:", LO);
        assert_eq!(
            o,
            vec![
                (i32::from(b'v'), None),
                (i32::from(b'q'), None),
                (i32::from(b'n'), Some("3".into())),
                (i32::from(b'n'), Some("-1".into())),
            ]
        );
        assert_eq!(rest, args(&["f"]));
    }

    #[test]
    fn long_options_abbreviations_and_errors() {
        let (o, _, e) = scan(
            &["flagstat", "--input-fmt=sam", "--rec", "9", "--w"],
            "",
            LO,
        );
        assert_eq!(
            o,
            vec![
                (300, Some("sam".into())),
                (i32::from(b'n'), Some("9".into())),
                (302, None)
            ]
        );
        assert_eq!(e, "");
        let (o, _, e) = scan(&["flagstat", "--input=x"], "", LO);
        assert_eq!(o, vec![(i32::from(b'?'), None)]);
        assert_eq!(
            e,
            "flagstat: option '--input=x' is ambiguous; possibilities: '--input-fmt' '--input-fmt-option'\n"
        );
        let (_, _, e) = scan(
            &["head", "--nope=1", "--write-index=1", "--records"],
            "",
            LO,
        );
        assert_eq!(
            e,
            "head: unrecognized option '--nope=1'\n\
             head: option '--write-index' doesn't allow an argument\n\
             head: option '--records' requires an argument\n"
        );
        let (o, _, _) = scan(&["p", "--opt", "x", "--opt=y"], "", LO);
        assert_eq!(o, vec![(303, None), (303, Some("y".into()))]);
    }

    #[test]
    fn short_errors_and_colon_mode() {
        let (o, _, e) = scan(&["quickcheck", "-z", "-n"], "n:", LO);
        assert_eq!(o, vec![(i32::from(b'?'), None), (i32::from(b'?'), None)]);
        assert_eq!(
            e,
            "quickcheck: invalid option -- 'z'\nquickcheck: option requires an argument -- 'n'\n"
        );
        let (o, _, e) = scan(&["p", "-n"], ":n:", LO);
        assert_eq!(o, vec![(i32::from(b':'), None)]);
        assert_eq!(e, "");
    }

    #[test]
    fn invalid_non_ascii_option_prints_the_raw_byte() {
        // "-é" is the bytes C3 A9: glibc reports each byte with "%c", not as a character
        let mut g = Getopt::new(&args(&["head", "-\u{e9}"]), "n:", LO, false);
        let mut err = Vec::new();
        assert_eq!(g.next(&mut err), i32::from(b'?'));
        assert_eq!(g.optopt, 0xC3);
        assert_eq!(g.next(&mut err), i32::from(b'?'));
        assert_eq!(g.optopt, 0xA9);
        assert_eq!(g.next(&mut err), END);
        assert_eq!(
            err,
            b"head: invalid option -- '\xc3'\nhead: invalid option -- '\xa9'\n".to_vec()
        );
    }

    #[test]
    fn plain_getopt_treats_double_dash_words_as_short_clusters() {
        let mut g = Getopt::new_short(&args(&["quickcheck", "--v", "x"]), "vqu", false);
        let mut err = Vec::new();
        assert_eq!(g.next(&mut err), i32::from(b'?'));
        assert_eq!(g.next(&mut err), i32::from(b'v'));
        assert_eq!(g.next(&mut err), END);
        assert_eq!(g.operands(), &args(&["x"])[..]);
        assert_eq!(
            String::from_utf8(err).expect("utf8"),
            "quickcheck: invalid option -- '-'\n"
        );
    }

    #[test]
    fn posixly_correct_stops_at_the_first_operand() {
        let v = &["head", "f.sam", "-n", "3"];
        let (o, rest, _) = scan_env(v, "h:n:", LO, true);
        assert_eq!(o, vec![]);
        assert_eq!(rest, args(&["f.sam", "-n", "3"]));
        let (o, rest, _) = scan_env(v, "h:n:", LO, false);
        assert_eq!(o, vec![(i32::from(b'n'), Some("3".into()))]);
        assert_eq!(rest, args(&["f.sam"]));
        // a leading '-' in optstring wins over POSIXLY_CORRECT
        let (o, _, _) = scan_env(v, "-h:n:", LO, true);
        assert_eq!(
            o,
            vec![
                (1, Some("f.sam".into())),
                (i32::from(b'n'), Some("3".into()))
            ]
        );
    }

    #[test]
    fn plus_stops_at_first_operand_and_lone_dash_is_operand() {
        let (o, rest, _) = scan(&["p", "-", "-v"], "+v", &[]);
        assert_eq!(o, vec![]);
        assert_eq!(rest, args(&["-", "-v"]));
    }
}
