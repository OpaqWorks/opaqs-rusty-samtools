//! `samtools flags` (bam_flags.c).
use crate::Io;
use crate::util::print_error;
use opaqs_hts::record::{flag2str, str2flag};
use std::io::Write;

const FLAGS: [(i32, &str); 12] = [
    (0x1, "paired-end / multiple-segment sequencing technology"),
    (0x2, "each segment properly aligned according to aligner"),
    (0x4, "segment unmapped"),
    (0x8, "next segment in the template unmapped"),
    (0x10, "SEQ is reverse complemented"),
    (0x20, "SEQ of next segment in template is rev.complemented"),
    (0x40, "the first segment in the template"),
    (0x80, "the last segment in the template"),
    (0x100, "secondary alignment"),
    (0x200, "not passing quality controls or other filters"),
    (0x400, "PCR or optical duplicate"),
    (0x800, "supplementary alignment"),
];

fn usage(fp: &mut dyn Write) {
    let mut s = String::from(
        "About: Convert between textual and numeric flag representation\n\
         Usage: samtools flags FLAGS...\n\
         \n\
         Each FLAGS argument is either an INT (in decimal/hexadecimal/octal) representing\n\
         a combination of the following numeric flag values, or a comma-separated string\n\
         NAME,...,NAME representing a combination of the following flag names:\n\
         \n",
    );
    for (bit, desc) in FLAGS {
        // "%#6x %5d  %-15s%s\n"
        let hex = format!("{bit:#x}");
        s.push_str(&format!("{hex:>6} {bit:>5}  {:<15}{desc}\n", flag2str(bit)));
    }
    let _ = fp.write_all(s.as_bytes());
}

/// `main_flags`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    if args.len() < 2 {
        usage(io.stdout);
        return 0;
    }
    for a in &args[1..] {
        let mask = str2flag(a);
        if mask < 0 {
            print_error(
                io.stdout,
                io.stderr,
                "flags",
                format!("Could not parse \"{a}\"").as_bytes(),
            );
            usage(io.stderr);
            return 1;
        }
        let line = format!("0x{:x}\t{mask}\t{}\n", mask as u32, flag2str(mask));
        let _ = io.stdout.write_all(line.as_bytes());
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(args: &[&str]) -> (i32, String, String) {
        let argv: Vec<String> = args.iter().map(|s| (*s).to_string()).collect();
        let mut inp: &[u8] = b"";
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = main(
            &argv,
            &mut Io {
                stdin: crate::StdinSource::Stream(&mut inp),
                stdin_is_tty: false,
                stdout: &mut out,
                stderr: &mut err,
                posixly_correct: false,
            },
        );
        (
            code,
            String::from_utf8(out).expect("utf8"),
            String::from_utf8(err).expect("utf8"),
        )
    }

    #[test]
    fn numbers_and_names() {
        let (c, o, e) = run(&["flags", "0x14", "PAIRED,dup", "0"]);
        assert_eq!((c, e.as_str()), (0, ""));
        assert_eq!(
            o,
            "0x14\t20\tUNMAP,REVERSE\n0x401\t1025\tPAIRED,DUP\n0x0\t0\t\n"
        );
    }

    #[test]
    fn long_is_64_bit_as_on_linux() {
        // bam_str2flag: strtol into a 64-bit long, then `return flag` truncates to int
        let (c, o, _) = run(&["flags", "9999999999"]);
        assert_eq!(c, 0);
        assert_eq!(
            o,
            "0x540be3ff\t1410065407\tPAIRED,PROPER_PAIR,UNMAP,MUNMAP,REVERSE,MREVERSE,READ1,READ2,SECONDARY,QCFAIL\n"
        );
    }

    #[test]
    fn bad_flag_prints_error_and_usage() {
        let (c, o, e) = run(&["flags", "PAIRED,"]);
        assert_eq!(c, 1);
        assert_eq!(o, "");
        assert!(e.starts_with("samtools flags: Could not parse \"PAIRED,\"\nAbout: Convert"));
        assert!(e.ends_with("\n 0x800  2048  SUPPLEMENTARY  supplementary alignment\n"));
        assert!(e.contains("\n   0x1     1  PAIRED         paired-end"));
    }
}
