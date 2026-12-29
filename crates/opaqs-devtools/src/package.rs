//! The files of the package beside the EXE, and what may not be in them.
use sha2::{Digest, Sha256};

/// `README.txt`: what the program is and how it differs from samtools, in one screen.
pub fn readme(version: &str, compat: &str) -> String {
    let text = format!(
        "OpaqsRustySamtools {version}
Compatible with samtools {compat}. For Windows 10 and 11, 64 bit.

One program file, nothing to install: put OpaqsRustySamtools.exe in a folder
and call it as you call samtools:

    OpaqsRustySamtools view -b -o out.bam in.sam
    OpaqsRustySamtools help

For a short name copy or rename the file to opsam.exe and call opsam.

It is a port of samtools {compat} and of the parts of htslib it needs to the Rust
language, published under the MIT licence (LICENSE). samtools and htslib are the
work of Genome Research Ltd and others, under the MIT/Expat and BSD licences.
THIRD-PARTY-LICENSES.txt names everyone whose work is in here. This port is not
made or endorsed by them; please do not report its faults to them.

Commands, options, output and exit codes are those of samtools {compat}.
What differs on purpose:

  * The @PG line of a written file names OpaqsRustySamtools.
    Without it (--no-PG) a file is the same as from samtools, byte for byte,
    unless one of the next points applies.
  * Where samtools {compat} loses or changes data and still ends as a success,
    this program keeps the data or stops with a message. Examples: fixmate and
    view -z on a read with a deletion over the end of its contig; CRAM files
    that cannot be read back; view with one file for -o and -U.
  * The Windows build of samtools counts with 32 bits in some places, this
    program with 64: stats is right above 2,147,483,647, and sort -M may
    order reads without a position differently.
  * With -@ N every output is that of the run without -@.
  * CRAM 1.0 and 4.x are not read; use_lzma is not written.
  * Input files are local files or standard input. Web, FTP and cloud
    addresses are not opened.
  * Damaged input that makes samtools read outside its memory, or never end, is
    refused with a message.
  * An output file that is also one of the inputs is refused.
  * tview -X works. In samtools {compat} it always fails.
  * tview draws its interactive screen itself and needs a Windows console
    (Command Prompt, PowerShell, Windows Terminal).

SHA256SUMS.txt holds the checksum of every file of this package.
"
    );
    text.replace('\n', "\r\n")
}

/// The SHA-256 of `data` in hexadecimal.
pub fn sha256(data: &[u8]) -> String {
    use std::fmt::Write;
    Sha256::digest(data).iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

/// `SHA256SUMS.txt` as `sha256sum` writes it for binary files.
pub fn sums(files: &[(&str, &[u8])]) -> String {
    let lines: Vec<String> = files
        .iter()
        .map(|(n, d)| format!("{} *{n}\n", sha256(d)))
        .collect();
    lines.concat()
}

/// What a text of the package must not have: an e-mail address, a long dash.
pub fn text_fault(text: &str) -> Option<String> {
    for (i, line) in text.lines().enumerate() {
        let mail = line.match_indices('@').any(|(at, _)| {
            let word = |c: char| c.is_ascii_alphanumeric();
            line[..at].ends_with(word) && line[at + 1..].starts_with(word)
        });
        if mail || line.contains('\u{2014}') {
            return Some(format!("line {}: {line}", i + 1));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_readme_fits_one_screen() {
        let r = readme("1.0.0", "1.25");
        assert!(r.starts_with("OpaqsRustySamtools 1.0.0\r\nCompatible with samtools 1.25."));
        assert!(r.contains("Genome Research Ltd") && r.contains("MIT/Expat"));
        assert!(r.lines().count() <= 40, "{}", r.lines().count());
        assert!(r.lines().all(|l| l.len() <= 80 && l.is_ascii()));
        assert_eq!(text_fault(&r), None);
    }

    #[test]
    fn checksums_and_faults() {
        assert_eq!(
            sums(&[("a", b"abc"), ("b", b"")]),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad *a\n\
             e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 *b\n"
        );
        assert_eq!(text_fault("the @PG line\nx"), None);
        assert_eq!(
            text_fault("x\nme@there.org"),
            Some("line 2: me@there.org".into())
        );
        assert!(text_fault("a \u{2014} b").is_some());
    }
}
