//! htslib 1.25's FASTQ / FASTA records: `fastq_state` with `fastq_state_init` and
//! `fastq_state_set` (sam.c:3788-3946, the options `FASTQ_OPT_CASAVA`, `_NAME2`, `_AUX`,
//! `_BARCODE`, `_UMI`, `_UMI_REGEX`, `_RNUM`), the writer `fastq_format1` (sam.c:4431-4567)
//! and the record half of the reader `fastq_parse1` (sam.c:3973-4150; the lines are read by
//! `HtsFile`, sam.c:3948-4035).
//!
//! One case of the writer is refused (ledger D4): with `FASTQ_OPT_CASAVA`, a `BC` tag that is
//! not of type `Z` is printed by C as the bytes behind its type byte up to the next NUL. When
//! no NUL follows inside the record, `strlen` reads past the record; the port refuses that
//! record. Inside the record the result is C's (always `0` after its own warning).
//!
//! One rule of the reader is not C's (ledger D17, proposed letter (r)): with both
//! `FASTQ_OPT_CASAVA` and `FASTQ_OPT_AUX`, C starts the aux scan `barcode_len` bytes into the
//! comment (sam.c:4146, `&kc->s[barcode_len]`), inside the CASAVA field; its first word then
//! runs over the barcode's terminator into the first tag, which is dropped with exit status 0
//! (`samtools fastq -i -T RG` output read back loses its `RG`). The port starts the scan
//! after the barcode's terminator, where C's own result for the same comment with its
//! separator written twice starts.
use crate::log::{Errno, Log};
use crate::record::{
    BAM_FMUNMAP, BAM_FPAIRED, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, BAM_FUNMAP, Bam1,
    SEQ_NT16_STR, SetAln, bam_set1, skip_aux,
};
use crate::regex::Regex;
use crate::sam::format_aux1;
use std::collections::HashSet;
use std::sync::OnceLock;

/// The default `fastq_umi_regex` of `fastq_state_init` (Illumina naming, sam.c:3814).
const DEFAULT_UMI_REGEX: &[u8] = b"^[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([^:#/]+)";

/// The default pattern, compiled once (it always compiles).
fn default_umi_regex() -> Option<&'static Regex> {
    static R: OnceLock<Option<Regex>> = OnceLock::new();
    R.get_or_init(|| crate::regex::regcomp(DEFAULT_UMI_REGEX).ok())
        .as_ref()
}

/// C `isspace` in the C locale.
fn isspace_c(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

/// `UMI_TAGS`.
const UMI_TAGS: usize = 5;

/// The complement table `fastq_format1` prints a reverse-strand read with (index 0, `=`,
/// becomes `!`).
const NT16_COMPLEMENT: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

/// The two letters for each byte of a sequence: as they are, and for a read from the reverse
/// strand, where the second base comes first.
static FORWARD: [[u8; 2]; 256] = letters(SEQ_NT16_STR, false);
static REVERSE: [[u8; 2]; 256] = letters(NT16_COMPLEMENT, true);

const fn letters(of: &[u8; 16], turned: bool) -> [[u8; 2]; 256] {
    let mut t = [[0; 2]; 256];
    let mut i = 0;
    while i < t.len() {
        let two = [of[i >> 4], of[i & 0xf]];
        t[i] = if turned { [two[1], two[0]] } else { two };
        i += 1;
    }
    t
}

/// Appends the letters of the `len` bases in `seq`, two to a byte.
fn push_bases(out: &mut Vec<u8>, seq: &[u8], len: usize, reverse: bool) {
    let (whole, last) = (&seq[..len / 2], seq.get(len / 2).filter(|_| len % 2 == 1));
    let high = last.map(|b| usize::from(b >> 4));
    if reverse {
        out.extend(high.map(|h| NT16_COMPLEMENT[h]));
    }
    let from = out.len();
    out.resize(from + 2 * whole.len(), 0);
    let pairs = out[from..].as_chunks_mut::<2>().0;
    if reverse {
        for (p, &b) in pairs.iter_mut().zip(whole.iter().rev()) {
            *p = REVERSE[usize::from(b)];
        }
    } else {
        for (p, &b) in pairs.iter_mut().zip(whole) {
            *p = FORWARD[usize::from(b)];
        }
        out.extend(high.map(|h| SEQ_NT16_STR[h]));
    }
}

/// `fastq_state`.
#[derive(Debug, Clone)]
pub struct FastqState {
    /// `nprefix`: `@` for FASTQ, `>` for FASTA.
    pub nprefix: u8,
    casava: bool,
    aux: bool,
    rnum: bool,
    /// `sra_names` (`FASTQ_OPT_NAME2`): read side only.
    pub sra_names: bool,
    /// `BC[3]`: the barcode tag (the first two bytes of the option, NUL-padded).
    bc: [u8; 2],
    /// `UMI[UMI_TAGS][3]`: the tags searched for a UMI; the UMI is on when `umi[0][0] != 0`.
    umi: [[u8; 2]; UMI_TAGS],
    /// `tags`: which aux tags `FASTQ_OPT_AUX` prints or reads (`None`: all). Only asked for
    /// membership.
    tags: Option<HashSet<i32>>,
    /// `regex` (`FASTQ_OPT_UMI_REGEX`): `None` is the default pattern of `fastq_state_init`.
    umi_regex: Option<Regex>,
}

/// Why `fastq_format1` failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FastqError {
    /// `fastq_format1` returned -1 (corrupt aux data in the `FASTQ_OPT_AUX` walk; C's
    /// `sam_format_aux1` sets `errno = EINVAL`, which the caller sees).
    Format,
    /// Ledger D4: C would read past the record here (the message is logged).
    Refused,
}

/// `strlen` of the C string at `d[s..]`, `None` when no NUL follows inside `d`.
fn strlen_in(d: &[u8], s: usize) -> Option<usize> {
    d.get(s..)?.iter().position(|&c| c == 0)
}

impl FastqState {
    /// `fastq_state_init(name_char)`.
    pub fn new(name_char: u8) -> Self {
        Self {
            nprefix: name_char,
            casava: false,
            aux: false,
            rnum: false,
            sra_names: false,
            bc: *b"BC",
            umi: [[0; 2]; UMI_TAGS],
            tags: None,
            umi_regex: None,
        }
    }

    /// `fastq_state_set(fp, FASTQ_OPT_UMI_REGEX, re)`: `Err` (logged as C logs it) when the
    /// pattern does not compile (glibc's ERE, ledger D5; D14's refusals count as failures).
    pub fn set_umi_regex(&mut self, re: &[u8], log: &mut Log<'_>) -> Result<(), ()> {
        match crate::regex::regcomp(re) {
            Ok(r) => {
                self.umi_regex = Some(r);
                Ok(())
            }
            Err(_) => {
                let mut m = b"Regular expression '".to_vec();
                m.extend_from_slice(&re[..re.iter().position(|&c| c == 0).unwrap_or(re.len())]);
                m.extend_from_slice(b"' is not supported");
                log.error("fastq_state_set", m);
                Err(())
            }
        }
    }

    /// `fastq_state_set(fp, FASTQ_OPT_CASAVA)`.
    pub fn set_casava(&mut self) {
        self.casava = true;
    }

    /// `fastq_state_set(fp, FASTQ_OPT_NAME2)`.
    pub fn set_name2(&mut self) {
        self.sra_names = true;
    }

    /// `fastq_state_set(fp, FASTQ_OPT_RNUM)`.
    pub fn set_rnum(&mut self) {
        self.rnum = true;
    }

    /// `fastq_state_set(fp, FASTQ_OPT_BARCODE, bc)`: `strncpy(x->BC, bc, 2)`.
    pub fn set_barcode(&mut self, bc: &[u8]) {
        let mut t = [0u8; 2];
        for (k, &c) in bc.iter().take(2).enumerate() {
            if c == 0 {
                break;
            }
            t[k] = c;
        }
        self.bc = t;
    }

    /// `fastq_state_set(fp, FASTQ_OPT_UMI, list)` (`None` is a NULL list: `RX`).
    pub fn set_umi(&mut self, list: Option<&[u8]>, log: &mut Log<'_>) {
        let orig = list;
        let mut bc: &[u8] = match list {
            None => b"RX",
            Some(l) if l == b"1" => b"RX",
            Some(l) => l,
        };
        let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
        let mut ntags = 0;
        let mut err = false;
        while at(bc, 0) != 0 && ntags < UMI_TAGS {
            if !at(bc, 0).is_ascii_alphabetic() || !at(bc, 1).is_ascii_alphanumeric() {
                err = true;
                break;
            }
            let t = [at(bc, 0), at(bc, 1)];
            bc = &bc[2..];
            if at(bc, 0) != 0 && at(bc, 0) != b',' {
                err = true;
                break;
            }
            if at(bc, 0) == b',' {
                bc = &bc[1..];
            }
            self.umi[ntags] = t;
            ntags += 1;
        }
        for u in &mut self.umi[ntags..] {
            *u = [0, 0];
        }
        if err {
            let mut m = b"Bad UMI tag list '".to_vec();
            match orig {
                Some(o) => m.extend_from_slice(o),
                None => m.extend_from_slice(b"(null)"),
            }
            m.push(b'\'');
            log.warning("fastq_state_set", m);
        }
    }

    /// `fastq_state_set(fp, FASTQ_OPT_AUX, list)` (`None` is a NULL list: every tag).
    pub fn set_aux(&mut self, list: Option<&[u8]>, log: &mut Log<'_>) {
        self.aux = true;
        let Some(tag) = list else { return };
        if tag == b"1" {
            return;
        }
        let tags = self.tags.get_or_insert_with(HashSet::new);
        let at = |i: usize| tag.get(i).copied().unwrap_or(0);
        let tlen = tag.len();
        let mut i = 0;
        while i + 3 <= tlen + 1 {
            if at(i) == b',' || at(i + 1) == b',' || !(at(i + 2) == b',' || at(i + 2) == 0) {
                // "%.3s" of tag + i
                let shown: Vec<u8> = tag[i..].iter().copied().take(3).collect();
                let mut m = b"Bad tag format '".to_vec();
                m.extend_from_slice(&shown);
                m.extend_from_slice(b"'; skipping option");
                log.warning("fastq_state_set", m);
                break;
            }
            // `tag[i+0]*256 + tag[i+1]` on (signed) `char`
            let tcode = i32::from(at(i) as i8) * 256 + i32::from(at(i + 1) as i8);
            tags.insert(tcode);
            i += 3;
        }
    }

    /// `bam_aux_get(b, tag)` with the `errno` it leaves on a miss (`ENOENT`) or on corrupt
    /// aux data (`EINVAL`, logged).
    fn aux_get(
        b: &Bam1,
        tag: [u8; 2],
        errno: &mut Option<Errno>,
        log: &mut Log<'_>,
    ) -> Option<usize> {
        match b.aux_get(&tag, log) {
            Ok(Some(o)) => Some(o),
            Ok(None) => {
                *errno = Some(Errno::NoEnt);
                None
            }
            Err(()) => {
                *errno = Some(Errno::Inval);
                None
            }
        }
    }

    /// `fastq_format1(x, b, str)`: the record's lines in `out` (cleared first). `errno` is
    /// updated as C's `errno` would be (the aux lookups, a corrupt tag).
    pub fn format1(
        &self,
        b: &Bam1,
        out: &mut Vec<u8>,
        errno: &mut Option<Errno>,
        log: &mut Log<'_>,
    ) -> Result<(), FastqError> {
        let flag = b.core.flag;
        let len = usize::try_from(b.core.l_qseq).unwrap_or(0);
        let d = &b.data;
        out.clear();
        // Name
        out.push(self.nprefix);
        out.extend_from_slice(b.qname());

        // UMI tag
        if self.umi[0][0] != 0 {
            // `str->s[len]` with `len == str->l` is the NUL terminator
            let ch = |out: &[u8], i: usize| out.get(i).copied().unwrap_or(0);
            let mut l = out.len();
            while l != 0 && ch(out, l) != b':' && ch(out, l) != b'#' {
                l -= 1;
            }
            let plex: Vec<u8> = if ch(out, l) == b'#' && out.len() - l < 255 {
                let p = out[l..].to_vec();
                out.truncate(l);
                p
            } else {
                Vec::new()
            };
            let mut bc = None;
            for t in &self.umi {
                if bc.is_some() {
                    break;
                }
                bc = Self::aux_get(b, *t, errno, log);
            }
            if let Some(o) = bc
                && d[o] == b'Z'
            {
                out.push(b':');
                // a Z value found by bam_aux_get ends in a NUL inside the record
                let v = &d[o + 1..o + 1 + strlen_in(d, o + 1).unwrap_or(0)];
                for &c in v {
                    out.push(if c.is_ascii_alphabetic() {
                        c.to_ascii_uppercase()
                    } else {
                        b'+'
                    });
                }
            }
            out.extend_from_slice(&plex);
        }

        // /1 or /2 suffix
        if self.rnum && flag & BAM_FPAIRED != 0 {
            let r12 = flag & (BAM_FREAD1 | BAM_FREAD2);
            if r12 == BAM_FREAD1 {
                out.extend_from_slice(b"/1");
            } else if r12 == BAM_FREAD2 {
                out.extend_from_slice(b"/2");
            }
        }

        // Illumina CASAVA tag: <rnum>:<Y/N qcfail>:<control-bits>:<barcode-or-zero>
        if self.casava {
            let rnum = if flag & BAM_FREAD1 != 0 {
                1
            } else if flag & BAM_FREAD2 != 0 {
                2
            } else {
                0
            };
            let filtered = if flag & BAM_FQCFAIL != 0 { 'Y' } else { 'N' };
            let bc = Self::aux_get(b, self.bc, errno, log);
            // "%s" of bc+1: the bytes behind the type byte up to the next NUL
            let val: &[u8] = match bc {
                None => b"0",
                Some(o) => {
                    let Some(n) = strlen_in(d, o + 1) else {
                        let mut m = b"read ".to_vec();
                        m.extend_from_slice(b.qname());
                        m.extend_from_slice(
                            format!(
                                ": its {} tag is of type '{}' and no NUL byte follows it inside \
                                 the record (htslib 1.25 reads past the record here); refused",
                                String::from_utf8_lossy(&self.bc),
                                char::from(d[o])
                            )
                            .as_bytes(),
                        );
                        log.error("fastq_format1", m);
                        return Err(FastqError::Refused);
                    };
                    &d[o + 1..o + 1 + n]
                }
            };
            out.extend_from_slice(format!(" {rnum}:{filtered}:0:").as_bytes());
            out.extend_from_slice(val);
            if let Some(o) = bc {
                let first = d.get(o + 1).copied().unwrap_or(0);
                if d[o] != b'Z' || !first.is_ascii_alphabetic() {
                    log.warning(
                        "fastq_format1",
                        "BC tag starts with non-sequence base; using '0'",
                    );
                    // `str->l -= strlen(bc)-2; s[l-1] = '0'`: one byte of the value is
                    // kept and becomes '0' (an empty value: the terminator becomes '0')
                    out.truncate(out.len() - val.len());
                    out.push(b'0');
                } else {
                    // Replace any non-alpha with '+'.  Ie seq-seq to seq+seq
                    let start = out.len() - val.len();
                    for c in &mut out[start..] {
                        if !c.is_ascii_alphabetic() {
                            *c = b'+';
                        } else if c.is_ascii_lowercase() {
                            *c = c.to_ascii_uppercase();
                        }
                    }
                }
            }
        }

        // Aux tags
        if self.aux {
            let end = d.len();
            let mut s = b.aux_offset();
            while (end as i64) - (s as i64) >= 4 {
                let tt = i32::from(d[s]) * 256 + i32::from(d[s + 1]);
                if self.tags.as_ref().is_none_or(|t| t.contains(&tt)) {
                    out.push(b'\t');
                    match format_aux1(d, s, end, out) {
                        Some(n) => s = n,
                        None => {
                            *errno = Some(Errno::Inval);
                            return Err(FastqError::Format);
                        }
                    }
                } else {
                    match skip_aux(d, s + 2, end) {
                        Some(n) => s = n,
                        None => break,
                    }
                }
            }
        }

        out.push(b'\n');
        // Seq line
        let so = b.seq_offset();
        if len > 0 {
            let seq = &d[so..so + len.div_ceil(2)];
            push_bases(out, seq, len, flag & BAM_FREVERSE != 0);
        }
        // Qual line
        if self.nprefix == b'@' {
            out.extend_from_slice(b"\n+\n");
            let qo = b.qual_offset();
            if len > 0 {
                let q = &d[qo..qo + len];
                if q[0] == 0xff {
                    out.resize(out.len() + len, b'B');
                } else if flag & BAM_FREVERSE != 0 {
                    out.extend(q.iter().rev().map(|&c| c.wrapping_add(33)));
                } else {
                    out.extend(q.iter().map(|&c| c.wrapping_add(33)));
                }
            }
        }
        out.push(b'\n');
        Ok(())
    }

    /// The record half of `fastq_parse1` (sam.c:3973-3995 and 4037-4150): the record made
    /// from the name line `line` (its first byte is the name prefix, already checked), the
    /// sequence and, for FASTQ, the qualities (already less `'!'`). Returns C's `ret`: the
    /// record's `l_data` from `bam_set1`, or -2; `errno` as C leaves it (`EINVAL` of
    /// `bam_set1`, `ENOMEM` of a record that would pass `INT32_MAX` bytes).
    pub fn parse_record(
        &self,
        line: &[u8],
        seq: &[u8],
        qual: Option<&[u8]>,
        b: &mut Bam1,
        errno: &mut Option<Errno>,
        log: &mut Log<'_>,
    ) -> i32 {
        // x->name: the line as a C string (the trailing NULs stand for its terminator and
        // make the C reads one past a field harmless)
        let l = line.len();
        let mut s = Vec::with_capacity(l + 4);
        s.extend_from_slice(line);
        s.extend_from_slice(&[0, 0, 0, 0]);
        let cstrlen = |s: &[u8], i: usize| s[i..].iter().position(|&c| c == 0).unwrap_or(0);

        // Reverse the SRA strangeness of putting the run_name.number before the read name
        let mut i = 0usize;
        let mut name_off = 1usize;
        if self.sra_names {
            let n = cstrlen(&s, 0);
            if let Some(mut cp) = s[..n].iter().position(|&c| c == b' ' || c == b'\t') {
                while s[cp] == b' ' || s[cp] == b'\t' {
                    cp += 1;
                }
                cp -= 1;
                s[cp] = b'@';
                i = cp;
                name_off = cp + 1;
            }
        }
        let mut name_l = l;
        while i < l && !isspace_c(s[i]) {
            i += 1;
        }
        if i < l {
            s[i] = 0;
            name_l = i;
            i += 1;
        }
        // Comment: a pointer into the name line
        while i < l && isspace_c(s[i]) {
            i += 1;
        }
        let kc = i;
        let kc_l = l - i;

        let mut flag = BAM_FUNMAP;
        let pflag = BAM_FMUNMAP | BAM_FPAIRED;
        if name_l > 2 && s[name_l - 2] == b'/' && s[name_l - 1].is_ascii_digit() {
            flag |= match s[name_l - 1] {
                b'1' => BAM_FREAD1 | pflag,
                b'2' => BAM_FREAD2 | pflag,
                _ => BAM_FREAD1 | BAM_FREAD2 | pflag,
            };
            name_l -= 2;
            s[name_l] = 0;
        }

        // Strip Illumina formatted UMI off read-name
        let mut umi: Vec<u8> = Vec::new();
        if self.umi[0][0] != 0 {
            let re = self.umi_regex.as_ref().or_else(|| default_umi_regex());
            if let Some(m) = re.and_then(|r| r.exec(&s, 2))
                && m[0].0 >= 0
                && m[1].0 >= 0
            {
                let (so, eo) = (m[1].0 as usize, m[1].1 as usize);
                let len = eo - so;
                if len > 255 {
                    log.error("fastq_parse1", "SAM read name is too long");
                    return -2;
                }
                // the SAMTags spec recommends separating barcodes with '-'
                umi.extend(s[so..eo].iter().map(
                    |&c| {
                        if c.is_ascii_alphabetic() { c } else { b'-' }
                    },
                ));
                // move any trailing #num earlier in the name
                if len > 0 {
                    umi.push(0);
                    name_l = so;
                    if name_l > 0 && s[name_l - 1] == b':' {
                        name_l -= 1; // remove colon too
                    }
                    let mut cp = eo;
                    while s[cp] != 0 {
                        s[name_l] = s[cp];
                        name_l += 1;
                        cp += 1;
                    }
                    s[name_l] = 0;
                }
            }
        }

        // Convert to BAM: `x->name.s + x->name.l - name` as a size_t (a name moved in front
        // of its start wraps: "Query name too long")
        let qn: Vec<u8> = if name_l >= name_off {
            s[name_off..name_l].to_vec()
        } else {
            vec![b'*'; 255]
        };
        let aln = SetAln {
            flag,
            tid: -1,
            pos: -1,
            mapq: 0,
            cigar: &[],
            mtid: -1,
            mpos: -1,
            isize: 0,
        };
        if bam_set1(b, &qn, &aln, seq, qual, 0, log).is_err() {
            *errno = Some(Errno::Inval);
            return -2;
        }
        let mut ret = i32::try_from(b.data.len()).unwrap_or(i32::MAX);

        // Add UMI tag if removed from read-name above
        if !umi.is_empty()
            && let Err(e) = b.aux_append(&self.umi[0], b'Z', &umi)
        {
            *errno = Some(e);
            ret = -2;
        }

        // Identify Illumina CASAVA strings: <read>:<is_filtered>:<control_bits>:<barcode>
        let mut barcode_len = 0usize;
        let mut barcode = 0usize;
        if self.casava && kc_l > 6 && (s[kc + 1] | s[kc + 3]) == b':' && s[kc].is_ascii_digit() {
            let n = cstrlen(&s, kc + 4);
            let (v, used) = crate::record::strtol(&s[kc + 4..kc + 4 + n], 10);
            let endptr = kc + 4 + used;
            if v >= 0 && used != 0 && s[endptr] == b':' {
                b.core.flag |= match s[kc] {
                    b'1' => BAM_FREAD1 | pflag,
                    b'2' => BAM_FREAD2 | pflag,
                    _ => BAM_FREAD1 | BAM_FREAD2 | pflag,
                };
                if s[kc + 2] == b'Y' {
                    b.core.flag |= BAM_FQCFAIL;
                }
                // Barcode, maybe numeric in which case we skip it
                if !s[endptr + 1].is_ascii_digit() {
                    barcode = endptr + 1;
                    let mut k = barcode - kc;
                    while k < kc_l && !isspace_c(s[kc + k]) {
                        k += 1;
                    }
                    s[kc + k] = 0;
                    barcode_len = k + 1 - (barcode - kc);
                }
            }
        }
        if ret >= 0
            && barcode_len != 0
            && let Err(e) = b.aux_append(&self.bc, b'Z', &s[barcode..barcode + barcode_len])
        {
            *errno = Some(e);
            ret = -2;
        }
        if !self.aux {
            return ret;
        }
        // Identify any SAM style aux tags in comments too. Ledger D17 (r): C starts at
        // `&kc->s[barcode_len]`, inside the CASAVA field; the port after the barcode.
        let start = if barcode_len != 0 {
            barcode + barcode_len
        } else {
            kc
        };
        if crate::sam::aux_parse_fastq(&s, start, kc + kc_l, b, self.tags.as_ref(), log).is_err() {
            ret = -2;
        }
        ret
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(sam: &str) -> Bam1 {
        let mut h = crate::header::SamHdr::new();
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let mut b = Bam1::default();
        let r = crate::sam::sam_parse1(sam.as_bytes(), &mut h, &mut b, &mut log);
        assert!(r >= 0, "{sam}: {}", String::from_utf8_lossy(&err));
        b
    }

    fn fmt(x: &FastqState, b: &Bam1) -> (Result<String, FastqError>, String, Option<Errno>) {
        let mut err = Vec::new();
        let mut out = Vec::new();
        let mut e = None;
        let r = {
            let mut log = Log::new(&mut err);
            x.format1(b, &mut out, &mut e, &mut log)
        };
        (
            r.map(|()| String::from_utf8_lossy(&out).into_owned()),
            String::from_utf8_lossy(&err).into_owned(),
            e,
        )
    }

    #[test]
    fn reverse_reads_are_reverse_complemented_and_missing_qualities_are_b() {
        let x = FastqState::new(b'@');
        let b = rec("r\t16\t*\t0\t0\t*\t*\t0\t0\tAC=N\t*");
        assert_eq!(fmt(&x, &b).0.unwrap(), "@r\nN!GT\n+\nBBBB\n");
        let b = rec("r\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\t!#%'");
        assert_eq!(fmt(&x, &b).0.unwrap(), "@r\nACGT\n+\n!#%'\n");
        let fa = FastqState::new(b'>');
        assert_eq!(fmt(&fa, &b).0.unwrap(), ">r\nACGT\n");
    }

    #[test]
    fn casava_barcode_rules() {
        let mut x = FastqState::new(b'@');
        x.set_casava();
        let b = rec("r\t577\t*\t0\t0\t*\t*\t0\t0\tA\tI\tBC:Z:acg-T1");
        assert!(fmt(&x, &b).0.unwrap().starts_with("@r 1:Y:0:ACG+T+\n"));
        let b = rec("r\t128\t*\t0\t0\t*\t*\t0\t0\tA\tI\tBC:Z:1ACG");
        let (o, e, _) = fmt(&x, &b);
        assert!(o.unwrap().starts_with("@r 2:N:0:0\n"));
        assert!(e.contains("[W::fastq_format1] BC tag starts with non-sequence base"));
        // a non-string BC with a NUL behind it inside the record: '0'
        let b = rec("r\t0\t*\t0\t0\t*\t*\t0\t0\tA\tI\tBC:A:x\tXY:Z:q");
        assert!(fmt(&x, &b).0.unwrap().starts_with("@r 0:N:0:0\n"));
        // ... and without one: C's strlen leaves the record (D4)
        let b = rec("r\t0\t*\t0\t0\t*\t*\t0\t0\tA\tI\tBC:A:x");
        assert_eq!(fmt(&x, &b).0, Err(FastqError::Refused));
        // no BC: "0", errno ENOENT from the lookup
        let b = rec("r\t0\t*\t0\t0\t*\t*\t0\t0\tA\tI");
        let (o, _, e) = fmt(&x, &b);
        assert!(o.unwrap().starts_with("@r 0:N:0:0\n"));
        assert_eq!(e, Some(Errno::NoEnt));
    }

    #[test]
    fn umi_and_aux_lists() {
        let mut err = Vec::new();
        let mut x = FastqState::new(b'@');
        let mut y = FastqState::new(b'@');
        {
            let mut log = Log::new(&mut err);
            x.set_umi(Some(b"OX,RX"), &mut log);
            x.set_aux(Some(b"RG,B"), &mut log);
            y.set_umi(Some(b"R"), &mut log);
            y.set_aux(Some(b"RGX"), &mut log);
        }
        let b = rec("a:b#7\t0\t*\t0\t0\t*\t*\t0\t0\tA\tI\tRX:Z:ac-g\tRG:Z:g\tBZ:i:1");
        assert_eq!(fmt(&x, &b).0.unwrap(), "@a:b:AC+G#7\tRG:Z:g\nA\n+\nI\n");
        assert_eq!(fmt(&y, &b).0.unwrap(), "@a:b#7\nA\n+\nI\n");
        let e = String::from_utf8_lossy(&err);
        assert!(
            e.contains("[W::fastq_state_set] Bad UMI tag list 'R'"),
            "{e}"
        );
        assert!(
            e.contains("[W::fastq_state_set] Bad tag format 'RGX'; skipping option"),
            "{e}"
        );
    }

    /// `parse_record` on one name line (the FASTQ sequence `AC`, qualities `II`), as SAM.
    fn read(x: &FastqState, line: &str) -> (i32, String, String) {
        let mut err = Vec::new();
        let mut b = Bam1::default();
        let mut e = None;
        let r = {
            let mut log = Log::new(&mut err);
            x.parse_record(
                line.as_bytes(),
                b"AC",
                Some(&[40, 40]),
                &mut b,
                &mut e,
                &mut log,
            )
        };
        let mut out = Vec::new();
        if r >= 0 {
            let h = crate::header::SamHdr::new();
            let mut sink = Vec::new();
            crate::sam::sam_format1(&h, &b, &mut out, &mut Log::new(&mut sink)).expect("format");
        }
        (
            r,
            String::from_utf8_lossy(&out).into_owned(),
            String::from_utf8_lossy(&err).into_owned(),
        )
    }

    #[test]
    fn names_suffixes_and_casava_are_read_as_c_reads_them() {
        let mut x = FastqState::new(b'@');
        assert_eq!(
            read(&x, "@r/1 1:N:0:AC").1,
            "r\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
        assert_eq!(read(&x, "@r/3").1, "r\t205\t*\t0\t0\t*\t*\t0\t0\tAC\tII");
        // `x->name.l > 2`: "@/1" loses its suffix, the empty name is "*"
        assert_eq!(read(&x, "@/1").1, "*\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII");
        x.set_casava();
        assert_eq!(
            read(&x, "@r 2:Y:0:ac-gt").1,
            "r\t653\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:ac-gt"
        );
        // `(kc->s[1] | kc->s[3]) == ':'`: '8' | '2' is ':' too; a numeric barcode is none
        assert_eq!(
            read(&x, "@r 18Y20:AC").1,
            "r\t589\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:AC"
        );
        assert_eq!(
            read(&x, "@r 1:N:0:2").1,
            "r\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
        assert_eq!(
            read(&x, "@r 1:N:-1:AC").1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
        // an empty barcode is an empty BC tag
        assert_eq!(
            read(&x, "@r 1:N: 7:").1,
            "r\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:"
        );
    }

    #[test]
    fn the_first_tag_after_a_casava_barcode_is_kept() {
        // ledger D17 (r): C drops RG here; the port reads it
        let mut x = FastqState::new(b'@');
        x.set_casava();
        x.set_aux(None, &mut Log::new(&mut Vec::new()));
        assert_eq!(
            read(&x, "@r 1:N:0:ACGT\tRG:Z:x\tXY:i:5").1,
            "r\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tBC:Z:ACGT\tRG:Z:x\tXY:i:5"
        );
        // without a barcode the scan starts at the comment, as in C
        assert_eq!(
            read(&x, "@r 1:N:0:2\tRG:Z:x").1,
            "r\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tRG:Z:x"
        );
    }

    #[test]
    fn comment_tags_are_parsed_leniently() {
        let mut x = FastqState::new(b'@');
        let mut sink = Vec::new();
        x.set_aux(None, &mut Log::new(&mut sink));
        // words that are no tags are skipped; a tag runs to the next tab
        assert_eq!(
            read(
                &x,
                "@r foo XX:i:-5\tbad\tYY:Z:a b\tH1:H:ABC\tZZ:Q:x\tAA:A:q"
            )
            .1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tXX:i:-5\tYY:Z:a b\tAA:A:q"
        );
        // a space after a value: the rest of the comment is junk of that field
        assert_eq!(
            read(&x, "@r XX:i:5 YY:i:6").1,
            "r	4	*	0	0	*	*	0	0	AC	II	XX:i:5"
        );
        // `(q[2] | q[4]) != ':'` (sam.c:2567): "XX:Z5" is no tag ('5' spoils the OR), "XY2Z8"
        // is one ('2' | '8' is ':'); the reference: `XY:Z:hi YY:i:1`
        assert_eq!(
            read(&x, "@r XX:Z5abc\tXY2Z8hi\tYY:i:1").1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tXY:Z:hi\tYY:i:1"
        );
        // out of range is clamped, not an error, when lenient
        assert!(read(&x, "@r CC:i:99999999999").0 >= 0);
        // a damaged B array is an error even when lenient
        let (r, _, e) = read(&x, "@r XX:B:x,1");
        assert_eq!(
            (r, e.as_str()),
            (-2, "[E::sam_parse_B_vals_r] Unrecognized type B:x\n")
        );
        // a whitelist skips an unlisted tag up to the next tab, not the next space
        let mut y = FastqState::new(b'@');
        y.set_aux(Some(b"ZZ"), &mut Log::new(&mut sink));
        assert_eq!(
            read(&y, "@r XX:i:1 ZZ:i:2\tZZ:i:3").1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tZZ:i:3"
        );
    }

    #[test]
    fn umi_and_sra_names() {
        let mut x = FastqState::new(b'@');
        let mut sink = Vec::new();
        x.set_umi(None, &mut Log::new(&mut sink));
        assert_eq!(
            read(&x, "@M:1:F:1:1101:10:20:AC+G1#2/1").1,
            "M:1:F:1:1101:10:20#2\t77\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tRX:Z:AC-G-"
        );
        assert_eq!(
            read(&x, "@short:1").1,
            "short:1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
        // a group that covers the whole name moves the name in front of its start
        assert!(x.set_umi_regex(b"^(.*)$", &mut Log::new(&mut sink)).is_ok());
        let (r, _, e) = read(&x, "@abc");
        assert_eq!((r, e.as_str()), (-2, "[E::bam_set1] Query name too long\n"));
        let mut e = Vec::new();
        assert!(x.set_umi_regex(b"(", &mut Log::new(&mut e)).is_err());
        assert_eq!(
            String::from_utf8_lossy(&e),
            "[E::fastq_state_set] Regular expression '(' is not supported\n"
        );
        let mut y = FastqState::new(b'@');
        y.set_name2();
        assert_eq!(
            read(&y, "@SRR1.1 \tname/2 x").1,
            "name\t141\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
        assert_eq!(
            read(&y, "@SRR1.3   ").1,
            "*\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII"
        );
    }

    /// Two at a time the bases are what they are one by one, for every byte and any length.
    #[test]
    fn bases_two_at_a_time() {
        let bytes: Vec<u8> = (0..=255).collect();
        for len in (0..40).chain([255, 256, 511, 512]) {
            for from in [0, 1, 37, 200] {
                let Some(seq) = bytes.get(from..from + usize::div_ceil(len, 2)) else {
                    continue;
                };
                let base = |i: usize| usize::from((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf);
                let forward: Vec<u8> = (0..len).map(|i| SEQ_NT16_STR[base(i)]).collect();
                let reverse: Vec<u8> = (0..len).rev().map(|i| NT16_COMPLEMENT[base(i)]).collect();
                for (want, turned) in [(forward, false), (reverse, true)] {
                    let mut out = b"@name\n".to_vec();
                    push_bases(&mut out, seq, len, turned);
                    assert_eq!(out[6..], want, "{len} from {from}, {turned}");
                }
            }
        }
    }
}
