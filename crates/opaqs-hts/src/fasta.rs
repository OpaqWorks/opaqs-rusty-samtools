//! Reference FASTA access through its `.fai` (plain FASTA, or bgzip with `.gzi`).
use crate::bgzf;
use anyhow::{Context, Result, bail};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Copy)]
pub struct FaiEntry {
    pub len: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

#[derive(Debug)]
pub struct Fasta {
    path: PathBuf,
    pub index: HashMap<String, FaiEntry>,
    /// (compressed, uncompressed) block starts for a bgzip file; `None` for plain FASTA.
    gzi: Option<Vec<(u64, u64)>>,
}

impl Fasta {
    pub fn open(path: &Path) -> Result<Self> {
        let fai = PathBuf::from(format!("{}.fai", path.display()));
        let text = std::fs::read_to_string(&fai).with_context(|| {
            format!(
                "reference index not found: {} (run `samtools faidx`)",
                fai.display()
            )
        })?;
        let mut index = HashMap::new();
        for l in text.lines().filter(|l| !l.is_empty()) {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() < 5 {
                bail!("malformed .fai line: {l}");
            }
            let n = |i: usize| -> Result<u64> {
                f[i].trim()
                    .parse()
                    .with_context(|| format!("malformed .fai line: {l}"))
            };
            let e = FaiEntry {
                len: n(1)?,
                offset: n(2)?,
                line_bases: n(3)?,
                line_width: n(4)?,
            };
            // htslib keeps the first of repeated names
            index.entry(f[0].to_string()).or_insert(e);
        }
        let mut magic = [0u8; 2];
        File::open(path)
            .with_context(|| format!("cannot open {}", path.display()))?
            .read_exact(&mut magic)?;
        let gzi = if magic == [31, 139] {
            Some(read_or_build_gzi(path)?)
        } else {
            None
        };
        Ok(Self {
            path: path.to_path_buf(),
            index,
            gzi,
        })
    }

    /// The whole sequence of `name` (bytes as stored, case kept), or `None` if it is not indexed.
    /// As htslib's `fai_retrieve`: read from the sequence's offset and keep the printable bytes
    /// until the indexed length is reached (so spaces inside lines and an unterminated last line
    /// read correctly). Running into the next header or the end first is an error.
    pub fn fetch_all(&self, name: &str) -> Result<Option<Vec<u8>>> {
        let Some(e) = self.index.get(name).copied() else {
            return Ok(None);
        };
        if e.len == 0 {
            return Ok(Some(Vec::new()));
        }
        if e.line_bases == 0 || e.line_width < e.line_bases {
            bail!("malformed .fai entry for {name}");
        }
        let short = |got: usize| {
            anyhow::anyhow!(
                "reference {name} is shorter than its .fai says ({got} of {} bases): the \
                 .fai belongs to another FASTA",
                e.len
            )
        };
        let mut seq = Vec::with_capacity(e.len as usize);
        let mut off = e.offset;
        let mut want = e.len.div_ceil(e.line_bases) * e.line_width;
        let mut at_line_start = false;
        loop {
            let (raw, eof) = self.read_upto(off, want)?;
            for &b in &raw {
                if at_line_start && b == b'>' {
                    return Err(short(seq.len()));
                }
                at_line_start = b == b'\n';
                if b.is_ascii_graphic() {
                    seq.push(b);
                    if seq.len() as u64 == e.len {
                        return Ok(Some(seq));
                    }
                }
            }
            if eof || raw.is_empty() {
                return Err(short(seq.len()));
            }
            off += raw.len() as u64;
            want = ((e.len - seq.len() as u64).div_ceil(e.line_bases) + 1) * e.line_width;
        }
    }

    /// Up to `len` bytes from uncompressed offset `off`, and whether the data ended first.
    fn read_upto(&self, off: u64, len: u64) -> Result<(Vec<u8>, bool)> {
        let mut f = File::open(&self.path)?;
        let Some(gzi) = &self.gzi else {
            f.seek(SeekFrom::Start(off))?;
            let mut v = Vec::new();
            (&mut f).take(len).read_to_end(&mut v)?;
            let eof = (v.len() as u64) < len;
            return Ok((v, eof));
        };
        // Block containing `off`, and the first block starting at or after the end.
        let i = gzi.partition_point(|&(_, u)| u <= off) - 1;
        let (c0, u0) = gzi[i];
        let c1 = gzi.iter().find(|&&(_, u)| u >= off + len).map(|&(c, _)| c);
        let clen = match c1 {
            Some(c) => c - c0,
            None => f.metadata()?.len() - c0,
        };
        f.seek(SeekFrom::Start(c0))?;
        let mut raw = vec![0u8; clen as usize];
        f.read_exact(&mut raw)?;
        let (ranges, _) = bgzf::split_blocks(&raw)?;
        let data = bgzf::inflate_blocks(&raw, &ranges)?;
        let s = ((off - u0) as usize).min(data.len());
        let e = (s + len as usize).min(data.len());
        Ok((data[s..e].to_vec(), c1.is_none() && e - s < len as usize))
    }
}

/// The `.gzi` block table (with the implicit first block), or one built by walking the blocks.
fn read_or_build_gzi(path: &Path) -> Result<Vec<(u64, u64)>> {
    let gzi = PathBuf::from(format!("{}.gzi", path.display()));
    let mut v = vec![(0u64, 0u64)];
    if let Ok(d) = std::fs::read(&gzi) {
        let n = d
            .get(..8)
            .map(|b| u64::from_le_bytes(b.try_into().expect("8 bytes")))
            .context("malformed .gzi")?;
        for k in 0..n as usize {
            let at = 8 + 16 * k;
            let e = d.get(at..at + 16).context("malformed .gzi")?;
            v.push((
                u64::from_le_bytes(e[..8].try_into().expect("8 bytes")),
                u64::from_le_bytes(e[8..].try_into().expect("8 bytes")),
            ));
        }
        return Ok(v);
    }
    // No .gzi: read every block header and footer (bgzip files only).
    let mut f = File::open(path)?;
    let size = f.metadata()?.len();
    let (mut c, mut u) = (0u64, 0u64);
    let mut head = [0u8; 18];
    while c < size {
        f.seek(SeekFrom::Start(c))?;
        f.read_exact(&mut head)
            .context("reference is gzip but not bgzip: recompress it with bgzip")?;
        let len = bgzf::block_len(&head)?.context("bad BGZF header")? as u64;
        let mut foot = [0u8; 4];
        f.seek(SeekFrom::Start(c + len - 4))?;
        f.read_exact(&mut foot)?;
        c += len;
        u += u64::from(u32::from_le_bytes(foot));
        if c < size {
            v.push((c, u));
        }
    }
    Ok(v)
}

/// Block starts after the first, as `bgzip -i` records them (the trailing empty EOF block is
/// not listed): (compressed offset, uncompressed offset).
pub fn scan_gzi(path: &Path) -> Result<Vec<(u64, u64)>> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let size = f.metadata()?.len();
    let (mut c, mut u) = (0u64, 0u64);
    let mut v = Vec::new();
    let mut head = [0u8; 18];
    while c < size {
        f.seek(SeekFrom::Start(c))?;
        f.read_exact(&mut head)
            .context("not a bgzip file (block header cut short)")?;
        let len = bgzf::block_len(&head)?.context("bad BGZF header")? as u64;
        let mut foot = [0u8; 4];
        f.seek(SeekFrom::Start(c + len - 4))?;
        f.read_exact(&mut foot)?;
        let isize = u64::from(u32::from_le_bytes(foot));
        if c > 0 && !(isize == 0 && c + len == size) {
            v.push((c, u));
        }
        c += len;
        u += isize;
    }
    Ok(v)
}

/// What `build_index` found.
#[derive(Debug, Clone, Default)]
pub struct IndexStats {
    pub sequences: usize,
    pub bases: u64,
    pub gzi_entries: Option<usize>,
    /// Sequences skipped because an earlier one had the same name (samtools warns and keeps
    /// the first).
    pub duplicates: usize,
}

/// `samtools faidx` without samtools: write `<fasta>.fai` (and `<fasta>.gzi` for a bgzip file)
/// next to the FASTA, or into `out_dir` when given. Plain gzip cannot be indexed; it must be
/// bgzip-compressed or decompressed first.
pub fn build_index(path: &Path, out_dir: Option<&Path>) -> Result<IndexStats> {
    let side = |ext: &str| -> PathBuf {
        let name = format!(
            "{}.{ext}",
            path.file_name()
                .map_or_else(String::new, |n| n.to_string_lossy().into_owned())
        );
        match out_dir {
            Some(d) => d.join(name),
            None => path.with_file_name(name),
        }
    };
    let mut head = [0u8; 18];
    let n = File::open(path)
        .with_context(|| format!("cannot open {}", path.display()))?
        .read(&mut head)?;
    let gz = n >= 2 && head[..2] == [31, 139];
    let bgz = gz && bgzf::block_len(&head[..n]).is_ok_and(|l| l.is_some());
    if gz && !bgz {
        bail!(
            "{} is plain gzip: it cannot be indexed for random access (decompress it, or \
             recompress it with bgzip)",
            path.display()
        );
    }
    let mut ix = FaiBuilder::default();
    if bgz {
        let mut st = bgzf::Stream::open(path, 0)?;
        while let Some(b) = st.next_batch()? {
            ix.feed(&b)?;
            st.recycle(b);
        }
    } else {
        let mut f = File::open(path)?;
        let mut buf = vec![0u8; 8 << 20];
        loop {
            let k = f.read(&mut buf)?;
            if k == 0 {
                break;
            }
            ix.feed(&buf[..k])?;
        }
    }
    let duplicates = ix.duplicates;
    let entries = ix.finish()?;
    let mut text: Vec<u8> = Vec::new();
    let mut bases = 0;
    for (name, e) in &entries {
        text.extend_from_slice(name);
        text.extend_from_slice(
            format!(
                "\t{}\t{}\t{}\t{}\n",
                e.len, e.offset, e.line_bases, e.line_width
            )
            .as_bytes(),
        );
        bases += e.len;
    }
    write_atomic(&side("fai"), &text)?;
    let gzi_entries = if bgz {
        let v = scan_gzi(path)?;
        let mut b = Vec::with_capacity(8 + 16 * v.len());
        b.extend_from_slice(&(v.len() as u64).to_le_bytes());
        for (c, u) in &v {
            b.extend_from_slice(&c.to_le_bytes());
            b.extend_from_slice(&u.to_le_bytes());
        }
        write_atomic(&side("gzi"), &b)?;
        Some(v.len())
    } else {
        None
    };
    Ok(IndexStats {
        sequences: entries.len(),
        bases,
        gzi_entries,
        duplicates,
    })
}

fn write_atomic(p: &Path, data: &[u8]) -> Result<()> {
    let tmp = PathBuf::from(format!("{}.part", p.display()));
    std::fs::write(&tmp, data).with_context(|| format!("cannot write {}", tmp.display()))?;
    std::fs::rename(&tmp, p).with_context(|| format!("cannot write {}", p.display()))?;
    Ok(())
}

/// Streaming `.fai` builder: htslib 1.24 `fai_build_core` for FASTA, rule for rule (checked
/// against `samtools faidx` on odd layouts in tests/differential.rs):
/// * the name is the first run of non-space bytes after '>' (it may be empty);
/// * the first line's length in BYTES (its '\n' included) fixes the layout: a shorter line
///   ends the sequence, a longer one is an error; the bases are a line's printable bytes;
/// * a blank line ends the sequence; only blank lines and a new header may follow;
/// * a header without sequence lines is skipped, unless it is the last one (an error);
/// * a repeated name is ignored, the first one is kept.
#[derive(Debug, Default)]
struct FaiBuilder {
    st: FaiState,
    /// Offset of the next byte.
    pos: u64,
    line_num: u64,
    name: Vec<u8>,
    read_done: bool,
    seq_len: u64,
    line_len: u64,
    char_len: u64,
    seq_offset: u64,
    ll: u64,
    cl: u64,
    out: Vec<(Vec<u8>, FaiEntry)>,
    seen: HashSet<Vec<u8>>,
    duplicates: usize,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
enum FaiState {
    /// between sequences: only '>' and line ends may come
    #[default]
    OutRead,
    /// just read '>': the next byte starts the name (and closes the previous sequence)
    NameStart,
    Name,
    /// the rest of a header line after its name
    NameRest,
    /// at the start of a line inside a sequence
    SeqStart,
    /// inside a sequence line
    Line,
}

/// C `isspace` in the C locale.
fn c_isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

impl FaiBuilder {
    fn feed(&mut self, data: &[u8]) -> Result<()> {
        let mut i = 0;
        while i < data.len() {
            if self.st == FaiState::Line {
                // the rest of this line, in one go
                let rest = &data[i..];
                let k = rest.iter().position(|&b| b == b'\n').unwrap_or(rest.len());
                self.ll += k as u64;
                self.cl += rest[..k].iter().filter(|b| b.is_ascii_graphic()).count() as u64;
                self.pos += k as u64;
                i += k;
                if i < data.len() {
                    // the '\n'
                    i += 1;
                    self.pos += 1;
                    self.end_line()?;
                }
                continue;
            }
            let c = data[i];
            i += 1;
            self.pos += 1;
            self.byte(c)?;
        }
        Ok(())
    }

    fn byte(&mut self, c: u8) -> Result<()> {
        match self.st {
            FaiState::OutRead => match c {
                b'>' => self.st = FaiState::NameStart,
                b'\n' | b'\r' => self.line_num += 1,
                b'@' => bail!("FASTQ is not supported (line {})", self.line_num + 1),
                _ => bail!(
                    "FASTA format error: unexpected {} at line {}",
                    if c.is_ascii_graphic() || c == b' ' {
                        format!("\"{}\"", c as char)
                    } else {
                        "character".into()
                    },
                    self.line_num + 1
                ),
            },
            FaiState::NameStart => {
                if self.read_done {
                    self.insert();
                    self.read_done = false;
                }
                self.name.clear();
                self.st = FaiState::Name;
                self.name_byte(c);
            }
            FaiState::Name => self.name_byte(c),
            FaiState::NameRest => {
                if c == b'\n' {
                    self.start_seq();
                }
            }
            FaiState::SeqStart => match c {
                b'\n' => {
                    self.st = FaiState::OutRead;
                    self.line_num += 1;
                }
                b'>' => self.st = FaiState::NameStart,
                _ => {
                    self.read_done = true;
                    self.ll = 1;
                    self.cl = u64::from(c.is_ascii_graphic());
                    self.st = FaiState::Line;
                }
            },
            FaiState::Line => {
                if c == b'\n' {
                    self.end_line()?;
                } else {
                    self.ll += 1;
                    self.cl += u64::from(c.is_ascii_graphic());
                }
            }
        }
        Ok(())
    }

    fn name_byte(&mut self, c: u8) {
        if !c_isspace(c) {
            self.name.push(c);
        } else if !self.name.is_empty() || c == b'\n' {
            if c == b'\n' {
                self.start_seq();
            } else {
                self.st = FaiState::NameRest;
            }
        }
    }

    fn start_seq(&mut self) {
        self.st = FaiState::SeqStart;
        self.seq_len = 0;
        self.line_len = 0;
        self.char_len = 0;
        self.seq_offset = self.pos;
        self.line_num += 1;
    }

    /// End of a sequence line (its '\n', or the end of the file).
    fn end_line(&mut self) -> Result<()> {
        self.ll += 1;
        self.seq_len += self.cl;
        if self.line_len == 0 {
            self.line_len = self.ll;
            self.char_len = self.cl;
            self.st = FaiState::SeqStart;
        } else if self.line_len > self.ll {
            self.st = FaiState::OutRead;
        } else if self.line_len < self.ll {
            bail!(
                "different line length in sequence '{}' at line {} (only the last line of a \
                 sequence may be shorter)",
                String::from_utf8_lossy(&self.name),
                self.line_num + 1
            );
        } else {
            self.st = FaiState::SeqStart;
        }
        self.line_num += 1;
        Ok(())
    }

    fn insert(&mut self) {
        if !self.seen.insert(self.name.clone()) {
            self.duplicates += 1;
            return;
        }
        self.out.push((
            self.name.clone(),
            FaiEntry {
                len: self.seq_len,
                offset: self.seq_offset,
                line_bases: self.char_len,
                line_width: self.line_len,
            },
        ));
    }

    fn finish(mut self) -> Result<Vec<(Vec<u8>, FaiEntry)>> {
        match self.st {
            // an unterminated last line counts as if it ended in '\n'
            FaiState::Line => self.end_line()?,
            FaiState::Name => bail!(
                "the last entry '{}' has no sequence",
                String::from_utf8_lossy(&self.name)
            ),
            _ => {}
        }
        if !self.read_done {
            bail!(
                "FASTA is truncated: no sequence after its last header (line {})",
                self.line_num + 1
            );
        }
        self.insert();
        Ok(self.out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Feed `text` in chunks of `step` bytes and return the `.fai` text, or `None` if refused.
    fn fai(text: &[u8], step: usize) -> Option<String> {
        let mut b = FaiBuilder::default();
        for c in text.chunks(step.max(1)) {
            b.feed(c).ok()?;
        }
        let out = b.finish().ok()?;
        Some(
            out.iter()
                .map(|(n, e)| {
                    format!(
                        "{}\t{}\t{}\t{}\t{}\n",
                        String::from_utf8_lossy(n),
                        e.len,
                        e.offset,
                        e.line_bases,
                        e.line_width
                    )
                })
                .collect(),
        )
    }

    /// What `samtools faidx` 1.24 wrote (or refused) for each layout, recorded 2026-11-18.
    #[test]
    fn index_rules_match_samtools() {
        let cases: &[(&[u8], Option<&str>)] = &[
            (b">\nACGT\n", Some("\t4\t2\t4\t5\n")),
            (b"> desc\nACGT\n", Some("desc\t4\t7\t4\t5\n")),
            (b">a\tdesc\nACGT\n", Some("a\t4\t8\t4\t5\n")),
            (b"ACGT\n>a\nAC\n", None),
            (b" >a\nACGT\n", None),
            (b"\n\n>a\nAC\n", Some("a\t2\t5\t2\t3\n")),
            (b"\r\n>a\r\nAC\r\n", Some("a\t2\t6\t2\t4\n")),
            (b">a\nACGT\n\nACGT\n", None),
            (b">a\n\nACGT\n", None),
            (
                b">a\nACGT\nAC\n\n>b\nGG\n",
                Some("a\t6\t3\t4\t5\nb\t2\t15\t2\t3\n"),
            ),
            (b">a\nACGT\nAC\n\n\n", Some("a\t6\t3\t4\t5\n")),
            (b">a\nACGT\n  \nACGT\n", None),
            (
                b">a\nACGT\n \n>b\nGG\n",
                Some("a\t4\t3\t4\t5\nb\t2\t13\t2\t3\n"),
            ),
            (b">a\nAC GT\nACGT\n", Some("a\t8\t3\t4\t6\n")),
            (b">a\nAC GT\nACGT\nACGT\n", None),
            (b">a\n  ACGT\nACGT\n", Some("a\t8\t3\t4\t7\n")),
            (b">a\nACGT  \nACGT  \nAC\n", Some("a\t10\t3\t4\t7\n")),
            (b">a\nACGT\nAC  \n", Some("a\t6\t3\t4\t5\n")),
            (b">a\nACGT\nAC    \n", None),
            (b">a\nACGT\nACGT \n", None),
            (b">a\nAC\nACGT\n", None),
            (b">a\nACGT\nACGTA\n", None),
            (b">a\nACGT\nAC\nAC\n", None),
            (b">a\r\nACGT\r\nAC\r\n", Some("a\t6\t4\t4\t6\n")),
            (b">a\nACGT\r\nACGT\nAC\n", None),
            (b">a\nACGT\r\nAC\n", Some("a\t6\t3\t4\t6\n")),
            (b">a\nACGT\nACGT", Some("a\t8\t3\t4\t5\n")),
            (b">a\nACGT", Some("a\t4\t3\t4\t5\n")),
            (b">a\nACGT\nAC", Some("a\t6\t3\t4\t5\n")),
            (b">a\r\nACGT", Some("a\t4\t4\t4\t5\n")),
            (b">a\r\nACGT\r\nACGT", Some("a\t8\t4\t4\t6\n")),
            (b">a\nACGT\n\r\n", Some("a\t4\t3\t4\t5\n")),
            (
                b">a\nACGT\n>b\n>c\nGG\n",
                Some("a\t4\t3\t4\t5\nc\t2\t14\t2\t3\n"),
            ),
            (
                b">a\nACGT\n>b\n\n>c\nGG\n",
                Some("a\t4\t3\t4\t5\nc\t2\t15\t2\t3\n"),
            ),
            (b">b\n>c\nGG\n", Some("c\t2\t6\t2\t3\n")),
            (b">a\n>\nACGT\n", Some("\t4\t5\t4\t5\n")),
            (b">a\nACGT\n>a\nGG\n", Some("a\t4\t3\t4\t5\n")),
            (
                b">a\nACGT\n>b\nTT\n>a\nGG\n",
                Some("a\t4\t3\t4\t5\nb\t2\t11\t2\t3\n"),
            ),
            (b">a\nACGT\n>b\n", None),
            (b">a\nACGT\n>b\n\n\n", None),
            (b">a\nACGT\n>b", None),
            (b">a\n", None),
            (b">a", None),
            (b"", None),
            (b">a\nAC>GT\nACGT\n", Some("a\t9\t3\t5\t6\n")),
            (b">a\nAC\tGT\nACGT\n", Some("a\t8\t3\t4\t6\n")),
            (b">a\nAC\x01GT\nACGT\n", Some("a\t8\t3\t4\t6\n")),
            (b">a\nAC\xe9GT\nACGT\n", Some("a\t8\t3\t4\t6\n")),
            (b">a\nA\nC\nG\n", Some("a\t3\t3\t1\t2\n")),
        ];
        for (text, want) in cases {
            for step in [1, 2, 3, 7, 1 << 20] {
                assert_eq!(
                    fai(text, step).as_deref(),
                    *want,
                    "{:?} fed in {step}-byte chunks",
                    String::from_utf8_lossy(text)
                );
            }
        }
    }

    #[test]
    fn fetch_keeps_printable_bytes_up_to_the_indexed_length() {
        let dir = tempfile::tempdir().expect("dir");
        for (text, want) in [
            (&b">a\nACGT\nACGT"[..], &b"ACGTACGT"[..]),
            (b">a\nAC GT\nACGT\n", b"ACGTACGT"),
            (b">a\nACGT\nAC  \n", b"ACGTAC"),
            (b">a\r\nACGT\r\nAC\r\n", b"ACGTAC"),
            (b">a\nACGT", b"ACGT"),
        ] {
            let p = dir.path().join("x.fa");
            std::fs::write(&p, text).expect("write");
            build_index(&p, None).expect("index");
            let fa = Fasta::open(&p).expect("open");
            assert_eq!(
                fa.fetch_all("a").expect("fetch").as_deref(),
                Some(want),
                "{:?}",
                String::from_utf8_lossy(text)
            );
        }
        // an index that claims more bases than the sequence has must not read into the next
        let p = dir.path().join("y.fa");
        std::fs::write(&p, b">a\nACGT\n>b\nTTTT\n").expect("write");
        std::fs::write(
            dir.path().join("y.fa.fai"),
            b"a\t6\t3\t4\t5\nb\t4\t11\t4\t5\n",
        )
        .expect("write");
        let fa = Fasta::open(&p).expect("open");
        assert!(fa.fetch_all("a").is_err());
        assert_eq!(fa.fetch_all("b").expect("b").as_deref(), Some(&b"TTTT"[..]));
    }
}
