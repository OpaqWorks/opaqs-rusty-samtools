//! `samtools checksum` (bam_checksum.c): order-agnostic products of CRC-32 values over the
//! flag, sequence, name, qualities, aux tags (and optionally position, CIGAR, mate) of every
//! record, per read group; and `-m`, the merge of such reports into the report of the merged
//! data (`sums_parse` / `combine`, bam_checksum.c:850-1177).
//!
//! Copied from C (not deviations): the "combined" column hashes `+flag+seq` twice and never
//! `+qual` (bam_checksum.c:318-320); only the low 8 bits of `-b` reach the checksums (a
//! `uint8_t`, :690); `-a` is `-b -1`; `parse_tags`' failure is not looked at (:1405, a bad
//! `-t` prints its line and goes on with no tags); `-N` counts per file the records that pass
//! the flag filters and a negative `-N` reads everything; with `-O` once the global group
//! takes the read group's position, with `-OO` its own (:267); `-B` turns on tabs, the pass
//! rows and verbosity for every later report (:540-543); `-m` forgets `-t` and `-a`'s tags
//! (:1148-1149) and prints `(null)` when no file names its tags; the column values of a file
//! of checksums keep the value of the line before when a column is missing; data lines
//! starting `all ` or `all\t` (a read group named `all` too) are skipped; `-o` is opened (and
//! cut) while the options are read, every `-o` of the command line.
//!
//! Ledger: D4 a tag name outside `0`..`z` when `-t` does not start with `*` (C loops forever,
//! :492-494), an `RG:Z` value without NUL at the end of the aux data, an integer tag cut by
//! the end of the record (C reads past the record), a column header of more than 11 columns
//! (C writes past `header[11]`) and more than 65536 `-t` tags: refused. D5: `strtoul`'s
//! 32-bit `unsigned long` and `sscanf`'s `%d` of the Windows build are modelled by the test
//! feature `model-win32-long`; a file of checksums is read as Linux reads it (no text mode;
//! a folder is an empty file). D13: `-@` accepted and ignored. D17 (f): `-o` naming an input.
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::sanitize::{FIX_ALL, FIX_CIGARX, bam_sanitize, bam_sanitize_options};
use crate::util::{print_error, print_error_errno};
use crate::{Io, StdinSource};
use opaqs_hts::bgzf::hts_crc32;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_FPAIRED, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FSECONDARY,
    BAM_FSUPPLEMENTARY, Bam1, SEQ_NT16_STR, bam_aux2i, flag2str, str2flag, strtol,
};
use std::collections::BTreeMap;
use std::io::Write;

/// The checksum columns: flag+seq, +name, +qual, +aux, +chr/pos, +cigar, +mate.
const SEQ: usize = 0;
const NAME: usize = 1;
const QUAL: usize = 2;
const AUX: usize = 3;
const POS: usize = 4;
const CIGAR: usize = 5;
const MATE: usize = 6;

/// `PRIME`: the hash is a product modulo 2^31 - 1.
const PRIME: u64 = (1 << 31) - 1;

/// The complement of each 4-bit base (`"=TGKCYSBAWRDMHVN"`, bam_checksum.c:147).
const REV_BASE: &[u8; 16] = b"=TGKCYSBAWRDMHVN";

#[derive(Debug, Clone)]
#[allow(clippy::struct_excessive_bools)]
struct Opts {
    req_flags: i32,
    excl_flags: i32,
    flag_mask: i32,
    rev_comp: bool,
    in_order: i32,
    sanitize: i32,
    check_pos: bool,
    check_cigar: bool,
    check_mate: bool,
    /// `tag_str`; `None` is C's NULL (a merge whose files name no tags).
    tag_str: Option<Vec<u8>>,
    /// The first two bytes of each entry of `tags[]` (`*,` gives `*` and `,`).
    tags: Vec<[u8; 2]>,
    nrec: i64,
    verbose: i32,
    show_pass: bool,
    show_fail: bool,
    show_combine: bool,
    tabs: bool,
    merge: bool,
    compat: bool,
}

/// `version_number`.
#[derive(Debug, Clone, Copy)]
struct Version {
    major: i32,
    minor: i32,
}

/// `sums_t`: per column the all / pass / fail products, and the counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Sums {
    h: [[u64; 3]; 7],
    count: [u64; 3],
}

impl Sums {
    /// `sums_init`: 1 (0 is banned in a product), the counts 0.
    fn new() -> Self {
        Self {
            h: [[1; 3]; 7],
            count: [0; 3],
        }
    }

    /// `sums_update_row`.
    fn update_row(&mut self, row: usize, c: &[u32; 7], count_crc: u32, n: u64) {
        for (k, &v) in c.iter().enumerate() {
            self.h[k][row] = update_hash(self.h[k][row], count_crc ^ v);
        }
        self.count[row] = self.count[row].wrapping_add(n);
    }
}

/// `update_hash`.
fn update_hash(hash: u64, crc: u32) -> u64 {
    let mut c = u64::from(crc) & PRIME;
    if c == 0 || c == PRIME {
        c = 1;
    }
    let x = hash.wrapping_mul(c);
    // `x % PRIME`: the prime is 2^31 - 1, so a multiple of 2^31 counts as that multiple of 1
    let x = (x & PRIME) + (x >> 31);
    let x = (x & PRIME) + (x >> 31);
    if x >= PRIME { x - PRIME } else { x }
}

/// The two bases of a byte of SEQ as text.
const PAIR: [[u8; 2]; 256] = {
    let mut t = [[0; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [SEQ_NT16_STR[i >> 4], SEQ_NT16_STR[i & 15]];
        i += 1;
    }
    t
};

/// The two bases of a byte of SEQ complemented, the second one first.
const PAIR_REV: [[u8; 2]; 256] = {
    let mut t = [[0; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [REV_BASE[i & 15], REV_BASE[i >> 4]];
        i += 1;
    }
    t
};

/// SEQ (`packed`) as text into `out`, one byte a base; `rev`: as it came off the machine.
fn unpack_seq(packed: &[u8], out: &mut [u8], rev: bool) {
    let odd = out.len() % 2;
    let last = packed.get(out.len() / 2).copied().unwrap_or(0) >> 4;
    if rev {
        let (one, pairs) = out.split_at_mut(odd);
        for (two, &b) in pairs.as_chunks_mut().0.iter_mut().rev().zip(packed) {
            *two = PAIR_REV[usize::from(b)];
        }
        one.fill(REV_BASE[usize::from(last)]);
    } else {
        let (pairs, one) = out.as_chunks_mut();
        for (two, &b) in pairs.iter_mut().zip(packed) {
            *two = PAIR[usize::from(b)];
        }
        one.fill(SEQ_NT16_STR[usize::from(last)]);
    }
}

/// QUAL as text into `out`: 33 added to each byte; `rev`: from the last to the first.
fn print_qual(qual: &[u8], out: &mut [u8], rev: bool) {
    const LOW: u64 = 0x7f7f_7f7f_7f7f_7f7f;
    if rev {
        // eight at a time: the bytes of the word turned round, 33 added to each on its own
        let (words, rest) = qual.as_chunks::<8>();
        let (head, tail) = out.split_at_mut(rest.len());
        for (o, w) in tail.as_chunks_mut::<8>().0.iter_mut().rev().zip(words) {
            let w = u64::from_be_bytes(*w);
            let sum = (w & LOW) + 0x2121_2121_2121_2121;
            *o = (sum ^ (w & !LOW)).to_le_bytes();
        }
        for (o, &q) in head.iter_mut().rev().zip(rest) {
            *o = q.wrapping_add(33);
        }
    } else {
        for (o, &q) in out.iter_mut().zip(qual) {
            *o = q.wrapping_add(33);
        }
    }
}

/// How a step failed: C's `goto err` (-1), or a refusal of this port (ledger D4, exit 1).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fail {
    Err,
    Refused,
}

/// `sums_update`: one record into the all row and its pass or fail row.
fn sums_update(qcfail: bool, s: &mut Sums, c: &[u32; 7], o: &Opts, count: u64) {
    let mut count_crc = 0;
    if o.in_order != 0 {
        let n = if o.in_order == 1 { count } else { s.count[0] };
        count_crc = hts_crc32(0, &n.to_le_bytes());
    }
    s.update_row(0, c, count_crc, 1);
    if o.show_pass && !qcfail {
        s.update_row(1, c, count_crc, 1);
    }
    if o.show_fail && qcfail {
        s.update_row(2, c, count_crc, 1);
    }
}

/// `%-Ns`: the bytes, padded with spaces on the right to `w`.
fn left(s: &[u8], w: usize) -> Vec<u8> {
    let mut v = s.to_vec();
    while v.len() < w {
        v.push(b' ');
    }
    v
}

/// `sums_report`: the rows of one group.
fn sums_report(o: &Opts, s: &Sums, set: &[u8], fp: &mut dyn Write) {
    const PASS: [&[u8]; 3] = [b"all", b"pass", b"fail"];
    for (r, pass) in PASS.iter().enumerate() {
        if (r == 1 && !o.show_pass) || (r == 2 && !o.show_fail) {
            continue;
        }
        if o.verbose == 0 && s.count[r] == 0 {
            continue;
        }
        let checks = [
            (o.check_pos, s.h[POS][r]),
            (o.check_cigar, s.h[CIGAR][r]),
            (o.check_mate, s.h[MATE][r]),
        ];
        let mut l = Vec::new();
        if o.tabs {
            l.extend_from_slice(set);
            l.push(b'\t');
            l.extend_from_slice(pass);
            l.extend_from_slice(
                format!(
                    "\t{}\t{}{:x}\t{:x}\t{:x}\t{:x}",
                    s.count[r],
                    if o.compat { "\t" } else { "" },
                    s.h[SEQ][r],
                    s.h[NAME][r],
                    s.h[QUAL][r],
                    s.h[AUX][r]
                )
                .as_bytes(),
            );
            let _ = fp.write_all(&l);
            for (on, v) in checks {
                if on {
                    let _ = fp.write_all(format!("\t{v:x}").as_bytes());
                }
            }
        } else {
            l.extend_from_slice(&left(set, 10));
            l.push(b' ');
            l.extend_from_slice(&left(pass, 4));
            l.extend_from_slice(
                format!(
                    " {:>12}  {:08x}  {:08x}  {:08x}  {:08x}",
                    s.count[r], s.h[SEQ][r], s.h[NAME][r], s.h[QUAL][r], s.h[AUX][r]
                )
                .as_bytes(),
            );
            let _ = fp.write_all(&l);
            for (on, v) in checks {
                if on {
                    let _ = fp.write_all(format!("  {v:08x}").as_bytes());
                }
            }
        }
        // "Merge all": +flag+seq twice and never +qual, as in C
        let mut hc = 1;
        hc = update_hash(hc, (s.count[r] >> 32) as u32);
        hc = update_hash(hc, (s.count[r] & 0xffff_ffff) as u32);
        hc = update_hash(hc, s.h[SEQ][r] as u32);
        hc = update_hash(hc, s.h[NAME][r] as u32);
        hc = update_hash(hc, s.h[SEQ][r] as u32);
        hc = update_hash(hc, s.h[AUX][r] as u32);
        for (on, v) in checks {
            if on {
                hc = update_hash(hc, v as u32);
            }
        }
        if o.show_combine {
            if o.tabs {
                let _ = fp.write_all(format!("\t{hc:x}\n").as_bytes());
            } else {
                let _ = fp.write_all(format!("  {hc:08x}\n").as_bytes());
            }
        } else {
            let _ = fp.write_all(b"\n");
        }
    }
}

/// The read groups in `strcmp` order (C sorts the hash keys with `qsort`; keys are unique).
type Groups = BTreeMap<Vec<u8>, Sums>;

/// `checksum_bamseqchksum`: biobambam2's layout; it turns on tabs, the pass rows and
/// verbosity for good.
fn checksum_bamseqchksum(o: &mut Opts, all: &Sums, no_rg: &Sums, h: &Groups, fp: &mut dyn Write) {
    let _ = fp.write_all(
        b"###\tset\tcount\t\tb_seq\tname_b_seq\tb_seq_qual\tb_seq_tags(BC,FI,QT,RT,TC)\n",
    );
    o.tabs = true;
    o.show_pass = true;
    o.verbose = 1;
    o.show_combine = false;
    sums_report(o, all, b"all", fp);
    sums_report(o, no_rg, b"", fp);
    for (k, v) in h {
        sums_report(o, v, k, fp);
    }
}

/// `checksum_report`.
fn checksum_report(
    fname: &[u8],
    o: &mut Opts,
    ver: Version,
    all: &Sums,
    no_rg: &Sums,
    h: &Groups,
    fp: &mut dyn Write,
) {
    if o.compat {
        checksum_bamseqchksum(o, all, no_rg, h, fp);
        return;
    }
    let mut l = format!(
        "# Checksum {}.{} for file:{}",
        ver.major,
        ver.minor,
        if o.tabs { "\t" } else { " " }
    )
    .into_bytes();
    l.extend_from_slice(fname);
    l.push(b'\n');
    let _ = fp.write_all(&l);
    let mut l = format!("# Aux tags:{}", if o.tabs { "\t" } else { "          " }).into_bytes();
    // printf("%s", NULL) prints "(null)" in glibc and in the Windows C runtime
    l.extend_from_slice(o.tag_str.as_deref().unwrap_or(b"(null)"));
    l.push(b'\n');
    let _ = fp.write_all(&l);
    let _ = fp.write_all(
        format!(
            "# BAM flags:{}{}\n",
            if o.tabs { "\t" } else { "         " },
            flag2str(o.flag_mask)
        )
        .as_bytes(),
    );
    if o.tabs {
        let _ = fp.write_all(b"\n# Group\tQC\tcount\tflag+seq\t+name\t+qual\t+aux");
    } else {
        let _ =
            fp.write_all(b"\n# Group    QC          count  flag+seq  +name     +qual     +aux    ");
    }
    if o.check_pos {
        let _ = fp.write_all(if o.tabs { b"\t+chr/pos" } else { b"  +chr/pos" });
    }
    if o.check_cigar {
        let _ = fp.write_all(if o.tabs { b"\t+cigar" } else { b"  +cigar  " });
    }
    if o.check_mate {
        let _ = fp.write_all(if o.tabs { b"\t+mate" } else { b"  +mate   " });
    }
    let _ = fp.write_all(if o.tabs {
        b"\tcombined\n"
    } else {
        b"  combined\n"
    });
    sums_report(o, all, b"all", fp);
    if o.verbose != 0 || no_rg.count[0].wrapping_add(no_rg.count[1]) != 0 {
        sums_report(o, no_rg, b"-", fp);
    }
    for (k, v) in h {
        sums_report(o, v, k, fp);
    }
}

/// `'0' <= c <= 'z'`: the tag names `tag_keep` has room for.
fn legal(c: u8) -> bool {
    (b'0'..=b'z').contains(&c)
}

/// The bytes of a tag (`len` from its name on) as `canonical_tag` gives them: an integer of
/// type `cCsSiI` in the smallest type of its sign, everything else as it is. `Err` when the
/// integer reaches past the record (ledger D4: C's `bam_aux2i` reads outside it).
/// Appended to `out`.
fn canonical_tag(d: &[u8], start: usize, len: usize, out: &mut Vec<u8>) -> Result<(), ()> {
    let t = d[start + 2];
    let size = match t {
        b'C' | b'c' => 1,
        b'S' | b's' => 2,
        b'I' | b'i' => 4,
        _ => {
            out.extend_from_slice(&d[start..start + len]);
            return Ok(());
        }
    };
    if start + 3 + size > d.len() {
        return Err(());
    }
    let val = bam_aux2i(d, start + 2);
    let code = if val >= 0 {
        if val <= 255 {
            b'C'
        } else if val <= 65535 {
            b'S'
        } else {
            b'I'
        }
    } else if (-128..=127).contains(&val) {
        b'c'
    } else if (-32768..=32767).contains(&val) {
        b's'
    } else {
        b'i'
    };
    if code == t {
        out.extend_from_slice(&d[start..start + len]);
        return Ok(());
    }
    out.extend_from_slice(&[d[start], d[start + 1], code]);
    match code {
        b'C' | b'c' => out.push(val as u8),
        b'S' | b's' => out.extend_from_slice(&(val as u16).to_le_bytes()),
        _ => out.extend_from_slice(&(val as u32).to_le_bytes()),
    }
    Ok(())
}

/// The per-run state of `checksum`: the tag table and the record buffers.
struct Run<'a> {
    keep: Box<[[i16; 75]; 75]>,
    o: &'a Opts,
    aux: Vec<u8>,
    tag_ptr: Vec<usize>,
    tag_len: Vec<usize>,
    /// The tags of a record under `-t '*,...'`: name and number, and where each stands.
    ids: Vec<(u8, u8, usize)>,
    ptrs: Vec<(usize, usize)>,
}

impl Run<'_> {
    /// `hash_aux`: the CRC of the chosen tags continued from `crc_seq`, and the offset of the
    /// value of the last `RG:Z` tag.
    fn hash_aux(
        &mut self,
        b: &Bam1,
        crc_seq: u32,
        log: &mut Log<'_>,
    ) -> Result<(u32, Option<usize>), Fail> {
        let d = &b.data;
        let end = d.len();
        let mut rgz = None;
        let mut aux = b.aux_first();
        self.aux.clear();
        let refuse_tag = |log: &mut Log<'_>| {
            let mut m = b"[checksum] read ".to_vec();
            m.extend_from_slice(b.qname());
            m.extend_from_slice(
                b" has an integer tag cut short by the end of the record (samtools 1.25 \
reads past the record here); refused\n",
            );
            let _ = log.err().write_all(&m);
            Fail::Refused
        };
        let star = self.o.tag_str.as_deref().and_then(<[u8]>::first) == Some(&b'*');
        if star {
            // all tags but the listed ones, sorted by name, then by position
            let mut ids = std::mem::take(&mut self.ids);
            let mut ptrs = std::mem::take(&mut self.ptrs);
            ids.clear();
            ptrs.clear();
            while let Some(a) = aux {
                if d[a - 2] == b'R' && d[a - 1] == b'G' && d[a] == b'Z' {
                    rgz = Some(a + 1);
                }
                let next = b.aux_next(a, log).unwrap_or(None);
                if !(legal(d[a - 2]) && legal(d[a - 1])) {
                    aux = next;
                    continue;
                }
                if self.keep[usize::from(d[a - 2] - b'0')][usize::from(d[a - 1] - b'0')] == 0 {
                    let sz = next.map_or(end - a + 2, |n| n - a);
                    ids.push((d[a - 2], d[a - 1], ids.len()));
                    ptrs.push((a - 2, sz));
                    if ids.len() >= 4000 {
                        return Err(Fail::Err);
                    }
                }
                aux = next;
            }
            ids.sort_unstable();
            for &(_, _, i) in &ids {
                let (s, l) = ptrs[i];
                canonical_tag(d, s, l, &mut self.aux).map_err(|()| refuse_tag(log))?;
            }
            (self.ids, self.ptrs) = (ids, ptrs);
        } else {
            let n = self.o.tags.len();
            self.tag_len[..n].fill(0);
            while let Some(a) = aux {
                if d[a - 2] == b'R' && d[a - 1] == b'G' && d[a] == b'Z' {
                    rgz = Some(a + 1);
                }
                let next = b.aux_next(a, log).unwrap_or(None);
                if !(legal(d[a - 2]) && legal(d[a - 1])) {
                    // C's `continue` does not move on: the loop never ends
                    let mut m = b"[checksum] read ".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(b" has a tag named '");
                    m.extend_from_slice(&d[a - 2..a]);
                    m.extend_from_slice(
                        b"', outside '0' to 'z' (samtools 1.25 loops forever on it unless the \
tag list starts with '*'); refused\n",
                    );
                    let _ = log.err().write_all(&m);
                    return Err(Fail::Refused);
                }
                let i = i32::from(
                    self.keep[usize::from(d[a - 2] - b'0')][usize::from(d[a - 1] - b'0')],
                ) - 1;
                if let Ok(i) = usize::try_from(i) {
                    self.tag_ptr[i] = a - 2;
                    self.tag_len[i] = next.map_or(end - a + 2, |x| x - a);
                }
                aux = next;
            }
            for i in 0..n {
                if self.tag_len[i] != 0 {
                    canonical_tag(d, self.tag_ptr[i], self.tag_len[i], &mut self.aux)
                        .map_err(|()| refuse_tag(log))?;
                }
            }
        }
        Ok((hts_crc32(crc_seq, &self.aux), rgz))
    }
}

/// The report's destination: standard output, or the last `-o` file (C's `FILE *`; its
/// first write error is kept for the `fclose`).
struct FileOut {
    w: std::io::BufWriter<std::fs::File>,
    err: Option<Errno>,
}

impl Write for FileOut {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        if self.err.is_none()
            && let Err(e) = self.w.write_all(b)
        {
            self.err = Some(Errno::from_io(&e));
        }
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        if self.err.is_none()
            && let Err(e) = self.w.flush()
        {
            self.err = Some(Errno::from_io(&e));
        }
        Ok(())
    }
}

/// `checksum(ga, o, ver, fn)`.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn checksum(
    ga: &GlobalArgs,
    o: &mut Opts,
    ver: Version,
    fname: &str,
    stdin: &mut StdinSource<'_>,
    stdout: &mut dyn Write,
    log: &mut Log<'_>,
    fp: &mut dyn Write,
) -> Result<(), Fail> {
    let ntags = o.tags.len();
    if ntags > 65536 {
        // C clears 65536 entries of its tables for each of them (memset past the end)
        let _ = log.err().write_all(
            b"[checksum] more than 65536 tags in -t (samtools 1.25 writes past its tables \
here); refused\n",
        );
        return Err(Fail::Refused);
    }
    let mut keep = Box::new([[0i16; 75]; 75]);
    for (i, t) in o.tags.iter().enumerate() {
        if t[0] != b'*' && !(legal(t[0]) && legal(t[1])) {
            let mut m = b"[checksum] Illegal tag ID '".to_vec();
            m.extend_from_slice(&t[..t.iter().position(|&c| c == 0).unwrap_or(2)]);
            m.extend_from_slice(b"'\n");
            let _ = log.err().write_all(&m);
            return Err(Fail::Err);
        }
        if t[0] != b'*' {
            // a `short`: i + 1 wraps past 32767 as C's conversion does
            keep[usize::from(t[0] - b'0')][usize::from(t[1] - b'0')] = (i + 1) as i16;
        }
    }
    let mut run = Run {
        keep,
        o,
        aux: Vec::new(),
        tag_ptr: vec![0; ntags],
        tag_len: vec![0; ntags],
        ids: Vec::new(),
        ptrs: Vec::new(),
    };
    let mut h32 = Sums::new();
    let mut no_rg = Sums::new();
    let mut groups = Groups::new();
    let mut fp_in = match sam_open_in(fname, ga, stdin.reborrow(), log) {
        Ok(f) => f,
        Err(e) => {
            print_error_errno(
                stdout,
                log.err(),
                "checksum",
                format!("Cannot open input file \"{fname}\"").as_bytes(),
                Some(e),
            );
            return Err(Fail::Err);
        }
    };
    let Ok(mut hdr) = fp_in.hdr_read(log) else {
        return Err(Fail::Err);
    };
    let mut b = Bam1::default();
    // name (with its NUL), flag, SEQ and QUAL of the record as text
    let mut text: Vec<u8> = Vec::new();
    let mut nrec = o.nrec;
    let r = loop {
        let r = fp_in.read1(&mut hdr, &mut b, log);
        if r < 0 {
            break r;
        }
        let flag = i32::from(b.core.flag);
        if flag & o.excl_flags != 0 || (flag & o.req_flags) != o.req_flags {
            continue;
        }
        if o.sanitize != 0 {
            let _ = bam_sanitize(&hdr, &mut b, o.sanitize, log);
        }
        let flags = (i32::from(b.core.flag) & o.flag_mask) as u8;
        let n = usize::try_from(b.core.l_qseq).unwrap_or(0);
        let (so, qo) = (b.seq_offset(), b.qual_offset());
        let d = &b.data;
        // the name without the extra NULs
        let qlen = usize::from(b.core.l_qname) - usize::from(b.core.l_extranul);
        if text.len() < qlen + 1 + 2 * n {
            text.resize(qlen + 1 + 2 * n, 0);
        }
        text[..qlen].copy_from_slice(&d[..qlen]);
        text[qlen] = flags;
        let (head, qual_buf) = text.split_at_mut(qlen + 1 + n);
        let qual_buf = &mut qual_buf[..n];
        let rev = b.core.flag & BAM_FREVERSE != 0 && o.rev_comp;
        unpack_seq(&d[so..qo], &mut head[qlen + 1..], rev);
        print_qual(&d[qo..qo + n], qual_buf, rev);
        let mut c = [0u32; 7];
        // flag + seq
        c[SEQ] = hts_crc32(0, &head[qlen..]);
        // name + flag + seq
        c[NAME] = hts_crc32(0, head);
        // flag + seq + qual
        c[QUAL] = hts_crc32(c[SEQ], qual_buf);
        let (crc_aux, rgz) = run.hash_aux(&b, c[SEQ], log)?;
        c[AUX] = crc_aux;
        let d = &b.data;
        if o.check_pos {
            let mut v = (b.core.tid as u32).to_le_bytes().to_vec();
            v.extend_from_slice(&(b.core.pos as u64).to_le_bytes());
            c[POS] = hts_crc32(c[SEQ], &v);
        }
        if o.check_mate {
            let mut v = (b.core.mtid as u32).to_le_bytes().to_vec();
            v.extend_from_slice(&(b.core.mpos as u64).to_le_bytes());
            v.extend_from_slice(&(b.core.isize as u64).to_le_bytes());
            // version 1 hashed only the first 12 bytes (its mistake, kept for -V)
            let used = if ver.major >= 2 { 20 } else { 12 };
            c[MATE] = hts_crc32(c[SEQ], &v[..used]);
        }
        if o.check_cigar {
            let co = b.cigar_offset();
            let crc = hts_crc32(c[SEQ], &u32::from(b.core.qual).to_le_bytes());
            c[CIGAR] = hts_crc32(crc, &d[co..co + 4 * b.core.n_cigar as usize]);
        }
        let qcfail = b.core.flag & BAM_FQCFAIL != 0;
        let count = if let Some(z) = rgz {
            let Some(len) = d[z..].iter().position(|&x| x == 0) else {
                let mut m = b"[checksum] read ".to_vec();
                m.extend_from_slice(b.qname());
                m.extend_from_slice(
                    b" has an RG:Z value without NUL at the end of its data (samtools 1.25 \
reads past the record here); refused\n",
                );
                let _ = log.err().write_all(&m);
                return Err(Fail::Refused);
            };
            let name = &d[z..z + len];
            if !groups.contains_key(name) {
                groups.insert(name.to_vec(), Sums::new());
            }
            let Some(g) = groups.get_mut(name) else {
                return Err(Fail::Err);
            };
            let count = g.count[0];
            sums_update(qcfail, g, &c, o, count);
            count
        } else {
            let count = no_rg.count[0];
            sums_update(qcfail, &mut no_rg, &c, o, count);
            count
        };
        sums_update(qcfail, &mut h32, &c, o, count);
        if nrec != 0 {
            nrec = nrec.wrapping_sub(1);
            if nrec == 0 {
                break 0;
            }
        }
    };
    if r < -1 {
        return Err(Fail::Err);
    }
    let e = fp_in.errno();
    if fp_in.close() < 0 {
        print_error_errno(
            stdout,
            log.err(),
            "checksum",
            format!("Closing input file \"{fname}\"").as_bytes(),
            e,
        );
        return Err(Fail::Err);
    }
    checksum_report(fname.as_bytes(), o, ver, &h32, &no_rg, &groups, fp);
    Ok(())
}

// ---------------------------------------------------------------- merging (`-m`)

/// C `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `kfgetline` over the bytes of a `fopen`ed file: `fgets` into a kstring that keeps its
/// capacity between lines (kstring.c:271-306); the part of a `fgets` chunk after a NUL is
/// lost (`s->l += strlen(...)`).
pub(crate) struct Lines<'d> {
    pub(crate) d: &'d [u8],
    pos: usize,
    m: usize,
}

impl<'d> Lines<'d> {
    /// A fresh kstring (no capacity) over the file's bytes.
    pub(crate) fn new(d: &'d [u8]) -> Self {
        Lines { d, pos: 0, m: 0 }
    }

    pub(crate) fn next_line(&mut self, line: &mut Vec<u8>) -> bool {
        line.clear();
        while line.last().is_none_or(|&c| c != b'\n') {
            if self.m - line.len() < 200 {
                // ks_resize(s, s->m + 200)
                let size = self.m + 200;
                self.m = if size > (usize::MAX >> 2) {
                    size
                } else {
                    size + (size >> 1)
                };
            }
            let cap = self.m - line.len() - 1;
            if self.pos >= self.d.len() {
                break;
            }
            let start = self.pos;
            while self.pos - start < cap && self.pos < self.d.len() {
                self.pos += 1;
                if self.d[self.pos - 1] == b'\n' {
                    break;
                }
            }
            let chunk = &self.d[start..self.pos];
            let k = chunk.iter().position(|&c| c == 0).unwrap_or(chunk.len());
            line.extend_from_slice(&chunk[..k]);
        }
        if line.is_empty() {
            return false;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
            if line.last() == Some(&b'\r') {
                line.pop();
            }
        }
        true
    }
}

/// `sscanf(s, "%Ns%n", ...)`: the token and the bytes consumed; `None` when only white space
/// is left (EOF).
fn scan_s(s: &[u8], max: usize) -> Option<(&[u8], usize)> {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    if i == s.len() {
        return None;
    }
    let st = i;
    while i < s.len() && !is_space(s[i]) && i - st < max {
        i += 1;
    }
    Some((&s[st..i], i))
}

/// `sscanf`'s `%d` at `s[i..]`: (value, end). glibc converts with `strtol` (64-bit `long`)
/// and stores `(int)`; the Windows C runtime saturates at the `int` range (seen on the
/// reference: `4294967298` reads as 2147483647), modelled by `model-win32-long`.
pub(crate) fn scan_d(s: &[u8], mut i: usize) -> Option<(i32, usize)> {
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let st = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let ds = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    if i == ds {
        return None;
    }
    let (v, _) = strtol(&s[st..i], 10);
    let v = if cfg!(feature = "model-win32-long") {
        v.clamp(i64::from(i32::MIN), i64::from(i32::MAX)) as i32
    } else {
        v as i32
    };
    Some((v, i))
}

/// `sscanf` literal and white-space directives of a format such as `"# Aux tags: "`: the
/// position after them, `None` on a mismatch.
fn scan_lit(s: &[u8], fmt: &[u8]) -> Option<usize> {
    let mut i = 0;
    for &f in fmt {
        if f == b' ' {
            while i < s.len() && is_space(s[i]) {
                i += 1;
            }
        } else if s.get(i) == Some(&f) {
            i += 1;
        } else {
            return None;
        }
    }
    Some(i)
}

/// `sscanf(line, "# Aux tags: %c%n", &c, &idx) == 1` (or `# BAM flags:`): the text from
/// the `%c` character on.
fn scan_rest<'s>(s: &'s [u8], fmt: &[u8]) -> Option<&'s [u8]> {
    let i = scan_lit(s, fmt)?;
    (i < s.len()).then(|| &s[i..])
}

/// C `strtoul(s, NULL, base)` / `strtoull` (base 10 or 16; `0x` taken in base 16): the value
/// of an `unsigned long` of `bits` bits, saturated at its maximum.
fn c_strtoul(s: &[u8], base: u64, bits: u32) -> u64 {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    if base == 16 && s.get(i) == Some(&b'0') && matches!(s.get(i + 1), Some(b'x' | b'X')) {
        i += 2;
    }
    let max = if bits == 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let mut acc: u64 = 0;
    let mut over = false;
    while i < s.len() {
        let d = match s[i] {
            c @ b'0'..=b'9' => u64::from(c - b'0'),
            c @ b'a'..=b'z' => u64::from(c - b'a') + 10,
            c @ b'A'..=b'Z' => u64::from(c - b'A') + 10,
            _ => break,
        };
        if d >= base {
            break;
        }
        match acc.checked_mul(base).and_then(|v| v.checked_add(d)) {
            Some(v) if v <= max => acc = v,
            _ => over = true,
        }
        i += 1;
    }
    if over {
        return max;
    }
    if neg { acc.wrapping_neg() & max } else { acc }
}

/// `strtoul(col, NULL, 16)` stored in a `uint32_t`: the low 32 bits of the 64-bit `unsigned
/// long` (Linux); the model build's 32-bit one saturates (ledger D5).
fn crc_col(s: &[u8]) -> u32 {
    let bits = if cfg!(feature = "model-win32-long") {
        32
    } else {
        64
    };
    c_strtoul(s, 16, bits) as u32
}

/// The column kinds of a header (`H_GROUP` ... `H_COMBINED`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Col {
    Group,
    Qc,
    Count,
    Crc(usize),
    Combined,
}

/// `sums_parse`: one file of checksums into `sums`, `no_rg` and `h`.
#[allow(clippy::too_many_lines)]
fn sums_parse(
    o: &mut Opts,
    ver: Version,
    fname: &str,
    sums: &mut Sums,
    no_rg: &mut Sums,
    h: &mut Groups,
    err: &mut dyn Write,
) -> Result<(), Fail> {
    let p = std::path::Path::new(fname);
    // fopen(fn, "r"): on Linux a folder opens and its first fgets fails (an empty file)
    let data = if std::fs::metadata(p).is_ok_and(|m| m.is_dir()) {
        Vec::new()
    } else {
        match std::fs::read(p) {
            Ok(d) => d,
            Err(e) => {
                let _ = err
                    .write_all(format!("{fname}: {}\n", Errno::from_io(&e).strerror()).as_bytes());
                return Err(Fail::Err);
            }
        }
    };
    let mut lines = Lines {
        d: &data,
        pos: 0,
        m: 0,
    };
    let mut line = Vec::new();
    let mut minfields = 8;
    // HDR_NF, HDR_SAMCHKSUM, HDR_BAMBAMCHKSUM
    let mut hdr = 0;
    let mut header: Vec<Col> = Vec::new();
    let mut crcs = [1u32; 7];
    let refuse_wide = |err: &mut dyn Write| {
        let _ = err.write_all(
            format!(
                "[checksum] {fname}: a column header of more than 11 columns (samtools 1.25 \
writes past its table here); refused\n"
            )
            .as_bytes(),
        );
        Fail::Refused
    };
    while lines.next_line(&mut line) {
        let l = line.as_slice();
        if l.starts_with(b"# Checksum") {
            if let Some((major, i)) = scan_lit(l, b"# Checksum ").and_then(|i| scan_d(l, i))
                && l.get(i) == Some(&b'.')
                && let Some((minor, _)) = scan_d(l, i + 1)
                && (major != ver.major || minor != ver.minor)
            {
                let _ = err.write_all(
                    format!(
                        "Not current checksum output version:found {major}.{minor}, expected {}.{}\n",
                        ver.major, ver.minor
                    )
                    .as_bytes(),
                );
                return Err(Fail::Err);
            }
            continue;
        }
        if l.starts_with(b"# Group") {
            if hdr != 0 {
                let _ = err.write_all(b"Invalid header, repeat of header line\n");
                return Err(Fail::Err);
            }
            hdr = 1;
            let mut ptr = 2;
            while let Some((tok, used)) = scan_s(&l[ptr..], 19) {
                let col = match tok {
                    b"Group" => Col::Group,
                    b"QC" => Col::Qc,
                    b"count" => Col::Count,
                    b"flag+seq" => Col::Crc(SEQ),
                    b"+name" => Col::Crc(NAME),
                    b"+qual" => Col::Crc(QUAL),
                    b"+aux" => Col::Crc(AUX),
                    b"+chr/pos" => {
                        o.check_pos = true;
                        Col::Crc(POS)
                    }
                    b"+cigar" => {
                        o.check_cigar = true;
                        Col::Crc(CIGAR)
                    }
                    b"+mate" => {
                        o.check_mate = true;
                        Col::Crc(MATE)
                    }
                    b"combined" => Col::Combined,
                    _ => {
                        let mut m = b"Unrecognised header token '".to_vec();
                        m.extend_from_slice(tok);
                        m.extend_from_slice(b"'\n");
                        let _ = err.write_all(&m);
                        return Err(Fail::Err);
                    }
                };
                if header.len() >= 11 {
                    return Err(refuse_wide(err));
                }
                header.push(col);
                ptr += used;
            }
            continue;
        }
        if l.starts_with(b"# Aux") {
            if let Some(rest) = scan_rest(l, b"# Aux tags: ") {
                match &o.tag_str {
                    None => o.tag_str = Some(rest.to_vec()),
                    Some(t) if t.as_slice() != rest => {
                        let mut m = b"Aux tag mismatch, ".to_vec();
                        m.extend_from_slice(t);
                        m.extend_from_slice(b" - ");
                        m.extend_from_slice(rest);
                        m.push(b'\n');
                        let _ = err.write_all(&m);
                        return Err(Fail::Err);
                    }
                    Some(_) => {}
                }
            }
            continue;
        }
        if l.starts_with(b"# BAM") {
            if let Some(rest) = scan_rest(l, b"# BAM flags: ") {
                o.flag_mask = str2flag(&String::from_utf8_lossy(rest));
            }
            continue;
        }
        if l.starts_with(b"###\t") {
            if hdr != 0 {
                let _ = err.write_all(b"Invalid header, repeat of header line\n");
                return Err(Fail::Err);
            }
            hdr = 2;
            minfields = 7;
            let mut ptr = 0;
            while let Some((tok, used)) = scan_s(&l[ptr..], 49) {
                let col = match tok {
                    b"###" => Col::Group,
                    b"set" => Col::Qc,
                    b"count" => Col::Count,
                    b"b_seq" => Col::Crc(SEQ),
                    b"name_b_seq" => Col::Crc(NAME),
                    b"b_seq_qual" => Col::Crc(QUAL),
                    t if t.starts_with(b"b_seq_tags(") => {
                        let mut tag = t[11..].to_vec();
                        // remove the ')' (or whatever the last byte is)
                        tag.pop();
                        match &o.tag_str {
                            None => o.tag_str = Some(tag),
                            Some(s) if *s != tag => {
                                let mut m = b"Aux tag mismatch, ".to_vec();
                                m.extend_from_slice(s);
                                m.extend_from_slice(b" - ");
                                m.extend_from_slice(&tag);
                                m.push(b'\n');
                                let _ = err.write_all(&m);
                                return Err(Fail::Err);
                            }
                            Some(_) => {}
                        }
                        Col::Crc(AUX)
                    }
                    _ => {
                        let mut m = b"Unrecognised header token '".to_vec();
                        m.extend_from_slice(tok);
                        m.extend_from_slice(b"'\n");
                        let _ = err.write_all(&m);
                        return Err(Fail::Err);
                    }
                };
                if header.len() >= 11 {
                    return Err(refuse_wide(err));
                }
                header.push(col);
                ptr += used;
            }
            continue;
        }
        if l.is_empty() || l[0] == b'#' {
            continue;
        }
        if l.starts_with(b"all ") || l.starts_with(b"all\t") {
            continue;
        }
        let mut col: Vec<&[u8]> = Vec::with_capacity(11);
        let mut ptr = 0;
        while col.len() < 11 {
            if col.is_empty() && hdr == 2 && l[ptr] == b'\t' {
                // biobambam's line of the reads without a read group
                col.push(b"");
                continue;
            }
            let Some((tok, used)) = scan_s(&l[ptr..], 127) else {
                break;
            };
            if tok.len() == 127 {
                let _ = err.write_all(b"Field too long\n");
                return Err(Fail::Err);
            }
            col.push(tok);
            ptr += used;
        }
        let nf = col.len();
        if nf < minfields || nf != header.len() {
            let mut m = b"Incorrect number of columns in line: ".to_vec();
            m.extend_from_slice(l);
            m.push(b'\n');
            let _ = err.write_all(&m);
            return Err(Fail::Err);
        }
        let mut qc = 0;
        let mut count = 0u64;
        for (i, c) in col.iter().enumerate() {
            match header[i] {
                Col::Qc => {
                    qc = match *c {
                        b"all" => 0,
                        b"pass" => 1,
                        b"fail" => 2,
                        _ => return Err(Fail::Err),
                    };
                }
                Col::Count => count = c_strtoul(c, 10, 64),
                Col::Crc(k) => crcs[k] = crc_col(c),
                Col::Group | Col::Combined => {}
            }
        }
        if col[0] == b"-" || col[0].is_empty() {
            no_rg.update_row(qc, &crcs, 0, count);
        } else {
            h.entry(col[0].to_vec())
                .or_insert_with(Sums::new)
                .update_row(qc, &crcs, 0, count);
        }
        sums.update_row(qc, &crcs, 0, count);
    }
    Ok(())
}

/// `combine`: merge the files and report; -1 on failure, 1 refused.
fn combine(
    o: &mut Opts,
    ver: Version,
    files: &[String],
    fp: &mut dyn Write,
    err: &mut dyn Write,
) -> i32 {
    let mut s = Sums::new();
    let mut no_rg = Sums::new();
    o.tag_str = None;
    let mut h = Groups::new();
    for f in files {
        match sums_parse(o, ver, f, &mut s, &mut no_rg, &mut h, err) {
            Ok(()) => {}
            Err(Fail::Refused) => return 1,
            Err(Fail::Err) => {
                let _ = err.write_all(format!("Failed to parse checksum file '{f}'\n").as_bytes());
                return -1;
            }
        }
    }
    checksum_report(b"merge", o, ver, &s, &no_rg, &h, fp);
    0
}

// ---------------------------------------------------------------- the command

/// `usage_exit(fp, ret)`: the option list always on stderr, the global options on `fp`.
fn usage(err: &mut dyn Write, fp: &mut dyn Write) {
    let _ = err.write_all(
        b"Usage: samtools checksum [options] [file.bam ...]\n\
or     samtools checksum [options] -m [file.chk ...]\n\n\
Options:\n\
\x20 -F, --exclude-flags FLAG    Filter if any FLAGs are present [0x900]\n\
\x20 -f, --require-flags FLAG    Filter unless all FLAGs are present [0]\n\
\x20 -b, --flag-mask FLAG        BAM FLAGs to use in checksums [0x0c1]\n\
\x20 -c, --no-rev-comp           Do not reverse-complement sequences [off]\n\
\x20 -t, --tags STR[,STR]        Select tags to checksum [BC,FI,QT,RT,TC]\n\
\x20 -O, --in-order              Use order-specific checksumming [off]\n\
\x20 -P, --check-pos             Also checksum CHR / POS [off]\n\
\x20 -C, --check-cigar           Also checksum MAPQ / CIGAR [off]\n\
\x20 -M, --check-mate            Also checksum PNEXT / RNEXT / TLEN [off]\n\
\x20 -z, --sanitize FLAGS        Perform sanity checks and fix records [off]\n\
\x20 -N, --count INT             Stop after INT number of records [0]\n\
\x20 -o, --output FILE           Write report to FILE [stdout]\n\
\x20 -q, --show-qc               Also show QC pass/fail lines\n\
\x20 -v, --verbose               Increase verbosity: show lines with 0 counts\n\
\x20 -a, --all                   Check all: -PCMOc -b 0xfff -f0 -F0 -z all,cigarx\n\
\x20 -T, --tabs                  Format output as tab delimited text\n\
\x20 -m, --merge FILE            Merge checksum output (-o opt) files\n\
\x20 -B, --bamseqchksum          Report in bamseqchksum format\n\
\x20 -V  --version-1             Use version 1 checksums\n",
    );
    let _ = fp.write_all(b"\nGlobal options:\n");
    sam_global_opt_help(fp, "-.---@--");
}

/// `parse_tags`: the tags of `tag_str` (their first two bytes); `Err` after its message.
fn parse_tags(s: &[u8], err: &mut dyn Write) -> Result<Vec<[u8; 2]>, ()> {
    let mut tags = Vec::new();
    let mut t = 0;
    while t < s.len() {
        let l = t;
        while t < s.len() && s[t] != b',' {
            t += 1;
        }
        if t - l != 2 && !(t - l == 1 && s[l] == b'*') {
            let _ = err.write_all(b"Bad tag string.  Should be XX,YY,... syntax\n");
            return Err(());
        }
        tags.push([s[l], s.get(l + 1).copied().unwrap_or(0)]);
        if t == s.len() {
            break;
        }
        t += 1;
    }
    Ok(tags)
}

/// `main_checksum`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut o = Opts {
        req_flags: 0,
        excl_flags: i32::from(BAM_FSECONDARY | BAM_FSUPPLEMENTARY),
        flag_mask: i32::from(BAM_FPAIRED | BAM_FREAD1 | BAM_FREAD2),
        rev_comp: true,
        in_order: 0,
        sanitize: 0,
        check_pos: false,
        check_cigar: false,
        check_mate: false,
        tag_str: Some(b"BC,FI,QT,RT,TC".to_vec()),
        tags: Vec::new(),
        nrec: 0,
        verbose: 0,
        show_pass: false,
        show_fail: false,
        show_combine: true,
        tabs: false,
        merge: false,
        compat: false,
    };
    let mut ga = GlobalArgs::default();
    let mut lopts = global_lopts(*b"-I--.@");
    for (name, has, v) in [
        ("exclude-flags", HasArg::Required, b'F'),
        ("require-flags", HasArg::Required, b'f'),
        ("flag-mask", HasArg::Required, b'b'),
        ("tags", HasArg::Required, b't'),
        ("no-rev-comp", HasArg::No, b'c'),
        ("in-order", HasArg::No, b'O'),
        ("check-pos", HasArg::No, b'P'),
        ("check-cigar", HasArg::No, b'C'),
        ("check-mate", HasArg::No, b'M'),
        ("count", HasArg::Required, b'N'),
        ("sanitize", HasArg::Required, b'z'),
        ("output", HasArg::Required, b'o'),
        ("show-qc", HasArg::No, b'q'),
        ("verbose", HasArg::No, b'v'),
        ("all", HasArg::No, b'a'),
        ("tabs", HasArg::No, b'T'),
        ("merge", HasArg::No, b'm'),
        ("bamseqchksum", HasArg::No, b'B'),
        ("version-1", HasArg::No, b'V'),
    ] {
        lopts.push(LongOpt::new(name, has, i32::from(v)));
    }
    let mut ver = Version { major: 2, minor: 0 };
    if args.len() == 1 && io.stdin_is_tty {
        usage(log.err(), io.stdout);
        return 0;
    }
    // every -o, opened (created) as C opens it; cut once the inputs are known (D17 (f))
    let mut outputs: Vec<String> = Vec::new();
    let mut g = Getopt::new(
        args,
        "@:f:F:t:cPCMOb:z:aN:vqo:TmBV",
        &lopts,
        io.posixly_correct,
    );
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let arg = g.optarg.clone().unwrap_or_default();
        let flag_opt = |log: &mut Log<'_>, out: &mut dyn Write| {
            let f = str2flag(&arg);
            if f < 0 {
                print_error(
                    out,
                    log.err(),
                    "checksum",
                    format!("could not parse flag {arg}").as_bytes(),
                );
            }
            f
        };
        match u8::try_from(c).unwrap_or(0) {
            b'O' => o.in_order += 1,
            b'F' => {
                o.excl_flags = flag_opt(&mut log, io.stdout);
                if o.excl_flags < 0 {
                    return 1;
                }
            }
            b'f' => {
                o.req_flags = flag_opt(&mut log, io.stdout);
                if o.req_flags < 0 {
                    return 1;
                }
            }
            b'b' => {
                o.flag_mask = flag_opt(&mut log, io.stdout);
                if o.flag_mask < 0 {
                    return 1;
                }
            }
            b'P' => o.check_pos = true,
            b'C' => o.check_cigar = true,
            b'M' => o.check_mate = true,
            b't' => o.tag_str = Some(arg.into_bytes()),
            b'c' => o.rev_comp = false,
            // strtoll(optarg, NULL, 0): 64 bits on both platforms
            b'N' => o.nrec = strtol(arg.as_bytes(), 0).0,
            b'B' => {
                o.compat = true;
                o.show_pass = true;
            }
            b'v' => o.verbose += 1,
            b'q' => {
                o.show_pass = true;
                o.show_fail = true;
            }
            b'T' => o.tabs = true,
            b'm' => o.merge = true,
            b'z' => {
                o.sanitize = bam_sanitize_options(io.stdout, log.err(), arg.as_bytes());
                if o.sanitize < 0 {
                    return 1;
                }
            }
            b'a' => {
                o.req_flags = 0;
                o.excl_flags = 0;
                o.flag_mask = -1;
                o.rev_comp = false;
                o.in_order = 1;
                o.check_pos = true;
                o.check_cigar = true;
                o.check_mate = true;
                o.sanitize = FIX_ALL | FIX_CIGARX;
                o.tag_str = Some(b"*,cF,MD,NM".to_vec());
            }
            b'o' => {
                let p = std::path::Path::new(&arg);
                let r = if std::fs::metadata(p).is_ok_and(|m| m.is_dir()) {
                    Err(Errno::IsDir)
                } else {
                    std::fs::OpenOptions::new()
                        .write(true)
                        .create(true)
                        .truncate(false)
                        .open(p)
                        .map(drop)
                        .map_err(|e| Errno::from_io(&e))
                };
                if let Err(e) = r {
                    // perror(optarg)
                    let _ = log
                        .err()
                        .write_all(format!("{arg}: {}\n", e.strerror()).as_bytes());
                    return 1;
                }
                outputs.push(arg);
            }
            b'V' => ver = Version { major: 1, minor: 0 },
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    // usage_exit(stderr, EXIT_FAILURE)
                    let mut e = Vec::new();
                    usage(&mut e, &mut Vec::new());
                    let mut f = Vec::new();
                    usage(&mut Vec::new(), &mut f);
                    e.extend_from_slice(&f);
                    let _ = log.err().write_all(&e);
                    return 1;
                }
            }
        }
    }
    let ops: Vec<String> = g.operands().to_vec();
    // ledger D17 (f): an output naming an input is refused before it is cut
    let inputs: Vec<&str> = if ops.is_empty() && !o.merge {
        vec!["-"]
    } else {
        ops.iter().map(String::as_str).collect()
    };
    for of in &outputs {
        if let Some(i) = crate::util::output_is_an_input(of, inputs.iter().copied()) {
            print_error(
                io.stdout,
                log.err(),
                "checksum",
                &crate::util::output_is_an_input_message(of, i),
            );
            return 1;
        }
    }
    let mut file_out: Option<FileOut> = None;
    for of in &outputs {
        match opaqs_hts::hfile::create_file(std::path::Path::new(of)) {
            Ok(f) => {
                file_out = Some(FileOut {
                    w: std::io::BufWriter::new(f),
                    err: None,
                });
            }
            Err(e) => {
                let _ = log
                    .err()
                    .write_all(format!("{of}: {}\n", e.strerror()).as_bytes());
                return 1;
            }
        }
    }
    if let Some(t) = &o.tag_str
        && let Ok(tags) = parse_tags(t, log.err())
    {
        o.tags = tags;
    }
    let mut ret: i32 = 0;
    let mut refused = false;
    if o.merge {
        // none of C's messages here flush standard output; the report comes after them
        let r = match file_out.as_mut() {
            Some(f) => combine(&mut o, ver, &ops, f, log.err()),
            None => combine(&mut o, ver, &ops, io.stdout, log.err()),
        };
        match r {
            1 => refused = true,
            r => ret = r,
        }
    } else {
        let files: Vec<String> = if ops.is_empty() {
            vec!["-".to_string()]
        } else {
            ops.clone()
        };
        for f in &files {
            // the report of a file is written after everything the file printed on stderr
            let mut buf: Vec<u8> = Vec::new();
            let r = checksum(
                &ga,
                &mut o,
                ver,
                f,
                &mut io.stdin,
                io.stdout,
                &mut log,
                &mut buf,
            );
            match file_out.as_mut() {
                Some(fo) => {
                    let _ = fo.write_all(&buf);
                }
                None => {
                    let _ = io.stdout.write_all(&buf);
                }
            }
            match r {
                Ok(()) => {}
                Err(Fail::Err) => ret |= 1,
                Err(Fail::Refused) => {
                    refused = true;
                    break;
                }
            }
        }
    }
    if let Some(mut f) = file_out {
        let _ = f.flush();
        if f.err.is_some() {
            ret |= 1;
        }
    }
    if refused {
        return 1;
    }
    if ret != 0 {
        let _ = log.err().write_all(b"[checksum] Failed to process data\n");
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `samtools ARGS` with `stdin` on standard input (not a terminal).
    fn run(args: &[&str], stdin: &[u8]) -> (i32, Vec<u8>, Vec<u8>) {
        let mut argv = vec!["samtools".to_string()];
        argv.extend(args.iter().map(|s| (*s).to_string()));
        let mut inp: &[u8] = stdin;
        let (mut out, mut err) = (Vec::new(), Vec::new());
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
        (code, out, err)
    }

    const SAM: &[u8] = b"@SQ\tSN:c1\tLN:800\n@RG\tID:g1\n\
r1\t99\tc1\t5\t30\t3M1D2M\t=\t20\t30\tACGTA\tIIIII\tMD:Z:3^G2\tRG:Z:g1\tBC:Z:x\n\
r2\t83\tc1\t20\t30\t5M\t=\t5\t-30\tACGTA\tIIIII\tMD:Z:2T2\tXA:i:1\n\
r3\t4\t*\t0\t0\t*\t*\t0\t0\tACG\t###\n";

    #[test]
    fn the_report_is_the_reference_s() {
        // the reference's report of this input (samtools 1.25)
        let (c, o, e) = run(&["checksum"], SAM);
        assert_eq!((c, e.as_slice()), (0, &b""[..]));
        assert_eq!(
            String::from_utf8(o).expect("ascii"),
            "# Checksum 2.0 for file: -\n# Aux tags:          BC,FI,QT,RT,TC\n\
# BAM flags:         PAIRED,READ1,READ2\n\n\
# Group    QC          count  flag+seq  +name     +qual     +aux      combined\n\
all        all             3  4ba994b6  7c53f151  0f6ca8bb  0341dd84  5d7ecb02\n\
-          all             2  1c933f98  35a56575  6510af16  1c933f98  3fb3b309\n\
g1         all             1  332d8c53  73d481ee  38ef6dbe  77bf5f64  5191f921\n"
        );
    }

    #[test]
    fn the_combined_column_hashes_seq_twice_and_never_qual() {
        let mut s = Sums::new();
        s.count[0] = 3;
        s.h[SEQ][0] = 0x4ba9_94b6;
        s.h[NAME][0] = 0x7c53_f151;
        s.h[QUAL][0] = 0x0f6c_a8bb;
        s.h[AUX][0] = 0x0341_dd84;
        let o = Opts {
            req_flags: 0,
            excl_flags: 0,
            flag_mask: 0,
            rev_comp: true,
            in_order: 0,
            sanitize: 0,
            check_pos: false,
            check_cigar: false,
            check_mate: false,
            tag_str: None,
            tags: Vec::new(),
            nrec: 0,
            verbose: 0,
            show_pass: false,
            show_fail: false,
            show_combine: true,
            tabs: true,
            merge: false,
            compat: false,
        };
        let mut v = Vec::new();
        sums_report(&o, &s, b"all", &mut v);
        assert_eq!(
            v,
            b"all\tall\t3\t4ba994b6\t7c53f151\tf6ca8bb\t341dd84\t5d7ecb02\n"
        );
        // another +qual does not change the combined value
        s.h[QUAL][0] = 7;
        let mut w = Vec::new();
        sums_report(&o, &s, b"all", &mut w);
        assert!(w.ends_with(b"\t5d7ecb02\n"));
    }

    #[test]
    fn update_hash_avoids_zero_and_the_prime() {
        assert_eq!(update_hash(5, 0), 5);
        assert_eq!(update_hash(5, 0x7fff_ffff), 5);
        assert_eq!(update_hash(5, 0xffff_ffff), 5);
        assert_eq!(update_hash(5, 0x8000_0002), 10);
        assert_eq!(update_hash(0x4000_0000, 4), 2);
    }

    /// The remainder without a division, the bases two at a time and the qualities eight at a
    /// time give what C's loops give, for every length up to 40 and any bytes.
    #[test]
    fn the_quick_loops_are_the_plain_ones() {
        let mut x = 20_274_302u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let edges = [0, 1, PRIME - 1, PRIME, PRIME + 1, u64::MAX, 1 << 62];
        for round in 0..100_000 {
            let hash = match round % 3 {
                0 => next() % PRIME,
                1 => next(),
                _ => edges[round / 3 % edges.len()],
            };
            let crc = next() as u32;
            let c = u64::from(crc) & PRIME;
            let c = if c == 0 || c == PRIME { 1 } else { c };
            assert_eq!(update_hash(hash, crc), hash.wrapping_mul(c) % PRIME);
        }
        for n in (0..40usize).chain([1000, 1001]) {
            let packed: Vec<u8> = (0..n.div_ceil(2)).map(|_| next() as u8).collect();
            let qual: Vec<u8> = (0..n).map(|_| next() as u8).collect();
            let nib = |i: usize| usize::from((packed[i >> 1] >> ((!i & 1) << 2)) & 0xf);
            let mut out = vec![1u8; n];
            unpack_seq(&packed, &mut out, false);
            let want: Vec<u8> = (0..n).map(|i| SEQ_NT16_STR[nib(i)]).collect();
            assert_eq!(out, want);
            unpack_seq(&packed, &mut out, true);
            let want: Vec<u8> = (0..n).rev().map(|i| REV_BASE[nib(i)]).collect();
            assert_eq!(out, want);
            print_qual(&qual, &mut out, false);
            let want: Vec<u8> = qual.iter().map(|q| q.wrapping_add(33)).collect();
            assert_eq!(out, want);
            print_qual(&qual, &mut out, true);
            let want: Vec<u8> = want.into_iter().rev().collect();
            assert_eq!(out, want);
        }
    }

    #[test]
    fn integer_tags_are_rewritten_in_their_smallest_type() {
        let t = |b: &[u8]| {
            let mut out = Vec::new();
            canonical_tag(b, 0, b.len(), &mut out).map(|()| out)
        };
        assert_eq!(t(b"XAi\x01\x00\x00\x00"), Ok(b"XAC\x01".to_vec()));
        assert_eq!(t(b"XBs\xfb\xff"), Ok(b"XBc\xfb".to_vec()));
        assert_eq!(t(b"XCS\x46\x00"), Ok(b"XCC\x46".to_vec()));
        assert_eq!(t(b"XEc\x05"), Ok(b"XEC\x05".to_vec()));
        assert_eq!(t(b"XGi\x00\x80\xff\xff"), Ok(b"XGs\x00\x80".to_vec()));
        assert_eq!(t(b"XHI\x10\x27\x00\x00"), Ok(b"XHS\x10\x27".to_vec()));
        assert_eq!(t(b"XIs\x80\xff"), Ok(b"XIc\x80".to_vec()));
        assert_eq!(t(b"XJi\x7f\xff\xff\xff"), Ok(b"XJs\x7f\xff".to_vec()));
        assert_eq!(
            t(b"XKi\x00\x00\x01\x00"),
            Ok(b"XKI\x00\x00\x01\x00".to_vec())
        );
        // the edges of each type
        assert_eq!(t(b"XLS\xff\x00"), Ok(b"XLC\xff".to_vec()));
        assert_eq!(t(b"XMI\xff\xff\x00\x00"), Ok(b"XMS\xff\xff".to_vec()));
        assert_eq!(t(b"XNs\x7f\xff"), Ok(b"XNs\x7f\xff".to_vec()));
        assert_eq!(
            t(b"XOi\xff\x7f\xff\xff"),
            Ok(b"XOi\xff\x7f\xff\xff".to_vec())
        );
        // already the smallest (also with bytes after it), and other types: as they are
        assert_eq!(
            t(b"XDI\xff\xff\xff\xff"),
            Ok(b"XDI\xff\xff\xff\xff".to_vec())
        );
        assert_eq!(
            t(b"XFi\x90\xee\xfe\xff"),
            Ok(b"XFi\x90\xee\xfe\xff".to_vec())
        );
        assert_eq!(t(b"XAC\x01\x07"), Ok(b"XAC\x01\x07".to_vec()));
        assert_eq!(t(b"XZZab\x00"), Ok(b"XZZab\x00".to_vec()));
        // the value cut by the end of the record (ledger D4)
        assert_eq!(t(b"XBi\x01\x02"), Err(()));
        assert_eq!(t(b"XBS\x01"), Err(()));
    }

    #[test]
    fn lines_are_read_as_fgets_into_a_kstring_reads_them() {
        let all = |d: &[u8]| {
            let mut l = Lines { d, pos: 0, m: 0 };
            let mut v = Vec::new();
            let mut line = Vec::new();
            while l.next_line(&mut line) {
                v.push(String::from_utf8_lossy(&line).into_owned());
            }
            v
        };
        // a NUL ends what fgets read; the next fgets continues after the newline
        assert_eq!(all(b"ab\0cd\nef\ngh"), ["abef", "gh"]);
        assert_eq!(all(b"\0\nx\r\n\r\r\n"), ["x", "\r"]);
        assert_eq!(all(b"\n\nz"), ["", "", "z"]);
        // the first fgets reads 299 bytes: what follows a NUL inside them is lost, the rest
        // of the line is read by the next fgets (with no limit "z" would join instead)
        let mut d = vec![b'a'; 297];
        d.extend_from_slice(b"\0xy\nz\n");
        let v = all(&d);
        assert_eq!(v.len(), 2);
        assert_eq!(v[0], format!("{}y", "a".repeat(297)));
        assert_eq!(v[1], "z");
        let mut d = vec![b'a'; 299];
        d.extend_from_slice(b"b\0c\nd\n");
        assert_eq!(all(&d), [format!("{}bd", "a".repeat(299))]);
    }

    #[test]
    fn scanf_and_strtoul_follow_this_build_s_long() {
        let d = |s: &[u8]| scan_d(s, 0).map(|x| x.0);
        assert_eq!(d(b" +7x"), Some(7));
        assert_eq!(d(b"-"), None);
        assert_eq!(d(b"x"), None);
        let big = if cfg!(feature = "model-win32-long") {
            2_147_483_647
        } else {
            2
        };
        assert_eq!(d(b"4294967298"), Some(big));
        assert_eq!(c_strtoul(b"0x1f", 16, 64), 31);
        assert_eq!(c_strtoul(b"1fz", 16, 64), 31);
        assert_eq!(c_strtoul(b"-1", 16, 64), u64::MAX);
        assert_eq!(c_strtoul(b"100000000", 16, 64), 1 << 32);
        assert_eq!(c_strtoul(b"100000000", 16, 32), 0xffff_ffff);
        assert_eq!(c_strtoul(b"-100000000", 16, 32), 0xffff_ffff);
        assert_eq!(c_strtoul(b"-5", 10, 64), u64::MAX - 4);
        assert_eq!(c_strtoul(b"0x10", 10, 64), 0);
        assert_eq!(c_strtoul(b"99999999999999999999", 10, 64), u64::MAX);
        let low = if cfg!(feature = "model-win32-long") {
            0xffff_ffff
        } else {
            0
        };
        assert_eq!(crc_col(b"100000000"), low);
    }

    #[test]
    fn tag_lists_are_split_as_parse_tags_splits_them() {
        let p = |s: &[u8]| parse_tags(s, &mut Vec::new());
        assert_eq!(p(b"BC,FI"), Ok(vec![*b"BC", *b"FI"]));
        assert_eq!(p(b"*,RG"), Ok(vec![*b"*,", *b"RG"]));
        assert_eq!(p(b"*X"), Ok(vec![*b"*X"]));
        assert_eq!(p(b"BC,"), Ok(vec![*b"BC"]));
        assert_eq!(p(b""), Ok(vec![]));
        assert_eq!(p(b"BC,,FI"), Err(()));
        assert_eq!(p(b"X"), Err(()));
        assert_eq!(p(b"XAB"), Err(()));
    }

    #[test]
    fn a_bad_tag_list_is_reported_and_ignored() {
        let (c, o, e) = run(&["checksum", "-t", "X"], SAM);
        assert_eq!(c, 0);
        assert_eq!(e, b"Bad tag string.  Should be XX,YY,... syntax\n");
        assert!(o.starts_with(b"# Checksum 2.0 for file: -\n# Aux tags:          X\n"));
        let (c, _, e) = run(&["checksum", "-t", "!!"], SAM);
        assert_eq!(
            (c, e.as_slice()),
            (
                1,
                &b"[checksum] Illegal tag ID '!!'\n[checksum] Failed to process data\n"[..]
            )
        );
    }

    #[test]
    fn a_tag_name_outside_0_to_z_is_refused_unless_the_list_starts_with_a_star() {
        let sam = b"@SQ\tSN:c1\tLN:9\nn\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\t#A:i:1\n";
        let (c, _, e) = run(&["checksum"], sam);
        assert_eq!(c, 1);
        assert!(String::from_utf8_lossy(&e).ends_with("; refused\n"));
        let (c, _, _) = run(&["checksum", "-t", "*"], sam);
        assert_eq!(c, 0);
    }

    #[test]
    fn merging_one_report_gives_it_back() {
        let (c, rep, _) = run(&["checksum", "-a", "-q", "-v"], SAM);
        assert_eq!(c, 0);
        let dir = tempfile::tempdir().expect("tmp");
        let f = dir.path().join("a.chk");
        std::fs::write(&f, &rep).expect("chk");
        let fs = f.to_string_lossy().into_owned();
        let (c, m, e) = run(&["checksum", "-m", "-q", "-v", &fs], b"");
        assert_eq!((c, e.as_slice()), (0, &b""[..]));
        let body = |v: &[u8]| {
            let s = String::from_utf8_lossy(v).into_owned();
            s.lines().skip(1).collect::<Vec<_>>().join("\n")
        };
        assert_eq!(body(&m), body(&rep));
        assert!(String::from_utf8_lossy(&m).starts_with("# Checksum 2.0 for file: merge\n"));
    }
}
