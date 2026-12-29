//! SAM text on the worker threads of `-@` ([`crate::tpool`]): records are formatted
//! ([`FormatBehind`]) and lines are parsed ([`Lines`], [`TextAhead`]) by the workers.
//!
//! The rule is that of [`crate::bgzf_mt`]: the single-threaded code stays in charge.
//!
//! * Writing: only a record that is known to become a line without a word ([`formats`])
//!   goes to the workers. Before any other the lines under way are written, and then the
//!   record is formatted where it always was: so its message and the failure come at the
//!   same record, with the same records read and written before it.
//! * Reading: the workers parse whole lines behind the reader and keep those that parsed
//!   without a word. The reader takes a line by its address in the text; one that is not
//!   there it reads and parses itself, with everything there is to say about it. The
//!   reference names are looked up by the reader, in the header it has at that moment.
use crate::bgzf_mt::{Buffer, Buffers};
use crate::header::SamHdr;
use crate::hfile::{HFile, HFileW};
use crate::htsfile::InBlock;
use crate::log::{Errno, Log};
use crate::record::{Bam1, Core};
use crate::sam::{Names, format_named, parse_named};
use crate::tpool::{Pool, Seat, Ticket};
use std::collections::VecDeque;
use std::fs::File;
use std::io::Write as _;
use std::sync::{Arc, Mutex, PoisonError};

/// Record bytes formatted by the first job of a file, and by one in full swing: the first
/// lines come soon, and later the workers are not woken more often than it pays.
const FIRST_BATCH: usize = 1 << 14;
const BATCH: usize = 1 << 19;
/// The most blocks of the input that one job keeps.
const BLOCKS: usize = 16;
/// Text parsed by one job.
const CHUNK: usize = 1 << 15;
/// Less text than this is parsed sooner than handed over.
const SMALL: usize = 1 << 12;

/// Buffers that go round between the file's thread and the workers, those for records and
/// those for lines apart: they grow to their size once.
#[derive(Clone, Default)]
struct Spare(Arc<Mutex<(Vec<Records>, Vec<Text>)>>);

impl Spare {
    fn with<T>(&self, f: impl FnOnce(&mut (Vec<Records>, Vec<Text>)) -> T) -> T {
        f(&mut self.0.lock().unwrap_or_else(PoisonError::into_inner))
    }
    fn records(&self) -> Records {
        self.with(|s| s.0.pop()).unwrap_or_default()
    }
    fn text(&self) -> Text {
        self.with(|s| s.1.pop()).unwrap_or_default()
    }
    fn put_records(&self, mut r: Records) {
        r.clear();
        self.with(|s| s.0.push(r));
    }
    fn put_text(&self, mut t: Text) {
        t.text.clear();
        t.ends.clear();
        self.with(|s| s.1.push(t));
    }
}

/// Will `sam_format1` make a line of this record, without a word? `false` for everything
/// that makes it fail or index behind the data.
fn formats(b: &Bam1) -> bool {
    let c = &b.core;
    let d = &b.data[..];
    if usize::from(c.l_qname) < 1 + usize::from(c.l_extranul) || c.l_qseq < 0 {
        return false;
    }
    let aux = b.aux_offset();
    (c.l_qseq == 0 || b.qual_offset() < d.len()) && d.get(aux..).is_some_and(tags_format)
}

/// The same of the tags alone: all there is to see to in a record that [`crate::htsfile`]
/// finds ordinary.
pub(crate) fn tags_format(d: &[u8]) -> bool {
    let mut s = 0;
    while d.len() - s >= 4 {
        let left = d.len() - s - 3;
        let v = s + 3;
        let n = match d[s + 2] {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => match crate::record::find_nul(&d[v..]) {
                Some(n) => n + 1,
                None => return false,
            },
            b'B' => {
                let size = match d[v] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return false,
                };
                let Some(n) = d.get(v + 1..v + 5) else {
                    return false;
                };
                let n = u32::from_le_bytes([n[0], n[1], n[2], n[3]]) as usize;
                if n > (left - 5) / size {
                    return false;
                }
                5 + n * size
            }
            _ => return false,
        };
        if n > left {
            return false;
        }
        s = v + n;
    }
    true
}

/// Records on their way to a worker.
#[derive(Default)]
struct Records {
    recs: Vec<Rec>,
    /// Data and reference names.
    bytes: Vec<u8>,
    /// The blocks of the input some of them lie in.
    blocks: Vec<Buffer>,
    /// The bytes of the records in `blocks`.
    in_blocks: usize,
    /// The reference whose name was put into `bytes` last, and where.
    named: Option<(i32, Part)>,
    /// Where the blocks go.
    home: Buffers,
}

/// From where to where.
type Part = (usize, usize);

struct Rec {
    core: Core,
    data: Data,
    own: Part,
    mate: Part,
}

/// Where the data of a record are.
enum Data {
    /// In `bytes`, as in a [`Bam1`].
    Here(Part),
    /// In this one of `blocks`, as in the file: with no NULs added to the name.
    Block(usize, Part),
}

impl Records {
    fn size(&self) -> usize {
        self.bytes.len() + self.in_blocks
    }

    /// The name of reference `tid`, once more only when another one came in between.
    fn name(&mut self, h: &SamHdr, tid: i32) -> Part {
        if let Some((t, at)) = self.named
            && t == tid
        {
            return at;
        }
        let from = self.bytes.len();
        self.bytes.extend_from_slice(h.target_name(tid as usize));
        let at = (from, self.bytes.len());
        self.named = Some((tid, at));
        at
    }

    fn add(&mut self, h: &SamHdr, core: &Core, data: Data) {
        let own = match core.tid {
            0.. => self.name(h, core.tid),
            _ => (0, 0),
        };
        let mate = if core.mtid >= 0 && core.mtid != core.tid {
            self.name(h, core.mtid)
        } else {
            (0, 0)
        };
        self.recs.push(Rec {
            core: *core,
            data,
            own,
            mate,
        });
    }

    /// Lets go of everything but the room.
    fn clear(&mut self) {
        self.recs.clear();
        self.bytes.clear();
        self.in_blocks = 0;
        self.named = None;
        for b in self.blocks.drain(..) {
            self.home.put(b);
        }
    }
}

/// The lines made of them.
#[derive(Default)]
pub(crate) struct Text {
    pub(crate) text: Vec<u8>,
    ends: Vec<usize>,
}

impl Text {
    /// Each line with its newline.
    pub(crate) fn lines(&self) -> impl Iterator<Item = &[u8]> {
        let mut at = 0;
        self.ends.iter().map(move |&e| {
            let l = &self.text[at..e];
            at = e;
            l
        })
    }
}

fn format_batch(r: Records, spare: &Spare) -> Option<Text> {
    let mut said = Vec::new();
    let mut log = Log::new(&mut said);
    let mut t = spare.text();
    // the lines of usual reads take up less than twice the room of the records
    t.text.reserve(2 * r.size());
    t.ends.reserve(r.recs.len());
    let mut b = Bam1::default();
    for rec in &r.recs {
        b.core = rec.core;
        b.data.clear();
        match rec.data {
            Data::Here((from, to)) => b.data.extend_from_slice(&r.bytes[from..to]),
            Data::Block(i, (from, to)) => {
                let nuls = usize::from(rec.core.l_extranul);
                let name = usize::from(rec.core.l_qname) - nuls;
                let (name, rest) = r.blocks[i][from..to].split_at(name);
                b.data.extend_from_slice(name);
                b.data.extend_from_slice(&[0; 4][..nuls]);
                b.data.extend_from_slice(rest);
            }
        }
        let (own, mate) = (
            &r.bytes[rec.own.0..rec.own.1],
            &r.bytes[rec.mate.0..rec.mate.1],
        );
        format_named(own, mate, &b, &mut t.text, &mut log).ok()?;
        t.text.push(b'\n');
        t.ends.push(t.text.len());
    }
    spare.put_records(r);
    Some(t)
}

/// The write side: records formatted in any order, their lines handed back in order.
pub(crate) struct FormatBehind {
    seat: Seat,
    spare: Spare,
    filling: Records,
    /// How many bytes make the next job.
    batch: usize,
    jobs: VecDeque<Ticket<Option<Text>>>,
    /// Lines to be written when the file is back.
    waiting: Vec<Text>,
    out: Out,
    failed: bool,
}

/// Who writes the lines to the file.
enum Out {
    /// Not found out yet.
    Ask,
    /// The caller: it is no file on disk.
    Caller,
    /// The workers, one after the other; nobody at the moment.
    Here(File),
    /// One of them does: it gives the file back, the lines, and what went wrong.
    Away(Ticket<(File, Vec<Text>, Option<Errno>)>),
}

/// What [`FormatBehind::push`] did with a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Taken {
    /// The caller is to format it, after the lines that are under way.
    No,
    /// It waits for others.
    Kept,
    /// It went to the workers with those before it: time to look what they have done.
    Sent,
}

impl FormatBehind {
    pub(crate) fn new(pool: &Pool) -> Self {
        Self {
            seat: Seat::writer(pool),
            spare: Spare::default(),
            filling: Records::default(),
            batch: FIRST_BATCH,
            jobs: VecDeque::new(),
            waiting: Vec::new(),
            out: Out::Ask,
            failed: false,
        }
    }

    /// Takes the record over, or leaves it to the caller.
    pub(crate) fn push(&mut self, h: &SamHdr, b: &Bam1) -> Taken {
        if !formats(b) {
            return Taken::No;
        }
        let f = &mut self.filling;
        let from = f.bytes.len();
        f.bytes.extend_from_slice(&b.data);
        f.add(h, &b.core, Data::Here((from, f.bytes.len())));
        self.taken()
    }

    /// Takes over a record that lies `at` in `block` and is known to become a line
    /// ([`crate::htsfile::plain_records`]), without a look at its data. `home` is where the
    /// buffer of the block goes.
    pub(crate) fn push_in_block(
        &mut self,
        h: &SamHdr,
        core: &Core,
        (block, home): (&Buffer, &Buffers),
        at: InBlock,
    ) -> Taken {
        let f = &mut self.filling;
        if f.blocks.last().is_none_or(|b| !Arc::ptr_eq(b, block)) {
            if f.blocks.is_empty() {
                f.home = home.clone();
            }
            f.blocks.push(Arc::clone(block));
        }
        f.in_blocks += at.to - at.from;
        f.add(h, core, Data::Block(f.blocks.len() - 1, (at.from, at.to)));
        self.taken()
    }

    /// Sends the records off when there are enough of them.
    fn taken(&mut self) -> Taken {
        // (of blocks with few records of interest not too many are held)
        if self.filling.size() < self.batch && self.filling.blocks.len() < BLOCKS {
            return Taken::Kept;
        }
        self.batch = (2 * self.batch).min(BATCH);
        self.submit();
        Taken::Sent
    }

    fn submit(&mut self) {
        if self.filling.recs.is_empty() {
            return;
        }
        let r = std::mem::replace(&mut self.filling, self.spare.records());
        let spare = self.spare.clone();
        self.jobs
            .push_back(self.seat.pool.submit(move || format_batch(r, &spare)));
    }

    /// The oldest lines, if they are done or must be waited for: always with `all`,
    /// otherwise when too many are under way. The `Err` cannot happen (a record that
    /// [`formats`] does).
    pub(crate) fn next(&mut self, all: bool) -> Option<Result<Text, ()>> {
        if all {
            self.submit();
        }
        let first = self.jobs.front()?;
        if !(all || self.jobs.len() > self.seat.share(1) || first.is_ready()) {
            return None;
        }
        Some(self.jobs.pop_front()?.wait().ok().flatten().ok_or(()))
    }

    /// The caller has written these lines.
    pub(crate) fn done(&self, t: Text) {
        self.spare.put_text(t);
    }

    /// Has a worker write these lines to `hf`, behind all that is written so far: with real
    /// files the caller's thread had a fifth of its time in that. Gives them back when the
    /// caller is to write them. A failure is told by a later call.
    pub(crate) fn write(&mut self, t: Text, hf: &mut HFileW<'_>) -> Result<Option<Text>, Errno> {
        if matches!(self.out, Out::Ask) {
            self.out = hf.second_handle().map_or(Out::Caller, Out::Here);
        }
        if matches!(self.out, Out::Caller) {
            return Ok(Some(t));
        }
        if hf.is_waiting() {
            // the header, or a line the caller has made itself
            self.settle(hf)?;
            hf.flush_buffer()?;
        }
        self.waiting.push(t);
        self.write_on(hf, false)?;
        Ok(None)
    }

    /// Waits until the workers have written all there is.
    pub(crate) fn settle(&mut self, hf: &mut HFileW<'_>) -> Result<(), Errno> {
        self.write_on(hf, true)
    }

    fn write_on(&mut self, hf: &mut HFileW<'_>, all: bool) -> Result<(), Errno> {
        loop {
            match std::mem::replace(&mut self.out, Out::Caller) {
                Out::Away(k) => {
                    if !(all || k.is_ready() || self.waiting.len() > self.seat.share(1)) {
                        self.out = Out::Away(k);
                        return Ok(());
                    }
                    let (file, lines, e) = k.wait().map_err(|_| Errno::Inval)?;
                    self.out = Out::Here(file);
                    let n = lines.iter().map(|t| t.text.len()).sum();
                    for t in lines {
                        self.done(t);
                    }
                    hf.written_by_other(n, e)?;
                }
                Out::Here(mut file) if !self.waiting.is_empty() => {
                    let lines = std::mem::take(&mut self.waiting);
                    self.out = Out::Away(self.seat.pool.submit_file(move || {
                        let r = lines.iter().try_for_each(|t| file.write_all(&t.text));
                        (file, lines, r.err().map(|e| Errno::from_io(&e)))
                    }));
                    if !all {
                        return Ok(());
                    }
                }
                o => {
                    self.out = o;
                    return Ok(());
                }
            }
        }
    }

    /// After a write error: what is under way is forgotten, and so is every later record.
    /// Without threads they would never have been read.
    pub(crate) fn fail(&mut self) {
        self.failed = true;
        self.jobs.clear();
        self.waiting.clear();
        self.filling = Records::default();
    }

    pub(crate) fn has_failed(&self) -> bool {
        self.failed
    }
}

/// The reference names of a line, left for the reader to look up: a record on "the
/// reference it names" is on 0, a mate on a reference of its own on 1.
#[derive(Default)]
struct Noted {
    own: Vec<u8>,
    mate: Vec<u8>,
}

const OWN: i32 = 0;
const MATE: i32 = 1;

impl Names for Noted {
    fn own(&mut self, name: &[u8], _: &mut Log<'_>) -> Result<i32, ()> {
        self.own.extend_from_slice(name);
        Ok(OWN)
    }
    fn mate(&mut self, name: &[u8], _: &mut Log<'_>) -> i32 {
        self.mate.extend_from_slice(name);
        MATE
    }
}

struct Line {
    start: usize,
    /// With its newline.
    len: usize,
    core: Core,
    /// Where the record's data begins, and where it and the names end, in `Lines::bytes`.
    at: [usize; 4],
}

/// The lines of a piece of text that parsed without a word.
#[derive(Default)]
pub(crate) struct Lines {
    parsed: Vec<Line>,
    bytes: Vec<u8>,
    next: usize,
}

impl Lines {
    /// Parses every line that ends in `text`. The first one may be the rest of a line that
    /// began before it: whatever that gives, no reader stands at its address.
    pub(crate) fn parse(text: &[u8]) -> Self {
        let mut r = Self {
            bytes: Vec::with_capacity(text.len()),
            ..Self::default()
        };
        let mut said = Vec::new();
        let mut b = Bam1::default();
        let mut names = Noted::default();
        let mut start = 0;
        while let Some(n) = crate::record::find_byte(&text[start..], b'\n') {
            let line = &text[start..start + n];
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            // a header line, or damage: not worth the messages it would give
            if !line.is_empty() && line[0] != b'@' {
                names.own.clear();
                names.mate.clear();
                let mut log = Log::new(&mut said);
                log.verbose = i32::MAX;
                let mut errno = None;
                let ok = parse_named(line, &mut names, &mut b, &mut log, &mut errno).is_ok();
                if ok && errno.is_none() && said.is_empty() {
                    let from = r.bytes.len();
                    let mut end = |v: &[u8]| {
                        r.bytes.extend_from_slice(v);
                        r.bytes.len()
                    };
                    let at = [from, end(&b.data), end(&names.own), end(&names.mate)];
                    r.parsed.push(Line {
                        start,
                        len: n + 1,
                        core: b.core,
                        at,
                    });
                }
                said.clear();
            }
            start += n + 1;
        }
        r
    }

    /// The record of the line that starts at `at`, its length in the text returned; `None`
    /// when the reader is to read the line itself.
    pub(crate) fn take(&mut self, at: usize, h: &SamHdr, b: &mut Bam1) -> Option<usize> {
        if self.parsed.get(self.next).is_some_and(|l| l.start > at) && self.next > 0 {
            self.next = 0; // the reader went back
        }
        while self.parsed.get(self.next).is_some_and(|l| l.start < at) {
            self.next += 1;
        }
        let l = self.parsed.get(self.next).filter(|l| l.start == at)?;
        let look_up = |from: usize, to: usize| {
            let t = h.name2tid_parsed(&self.bytes[l.at[from]..l.at[to]]);
            (t >= 0 && h.n_targets() > 0).then_some(t)
        };
        let mut c = l.core;
        if c.tid == OWN {
            c.tid = look_up(1, 2)?;
        }
        c.mtid = match c.mtid {
            OWN => c.tid,
            MATE => look_up(2, 3)?,
            t => t,
        };
        b.core = c;
        b.data.clear();
        b.data.extend_from_slice(&self.bytes[l.at[0]..l.at[1]]);
        self.next += 1;
        Some(l.len)
    }
}

/// The read side of plain text: whole lines behind the reader, parsed ahead of it. (With
/// BGZF text [`crate::bgzf_mt`] parses each block as it is inflated.)
pub(crate) struct TextAhead {
    seat: Seat,
    /// Address, length and lines of each piece, one behind the other.
    pieces: VecDeque<(u64, usize, Ticket<Lines>)>,
    /// The piece the reader is in.
    current: (u64, usize, Lines),
    /// The address behind the last piece.
    next: u64,
    /// Up to here the reader is on its own.
    alone: u64,
}

impl TextAhead {
    pub(crate) fn new(pool: &Pool) -> Self {
        Self {
            seat: Seat::reader(pool),
            pieces: VecDeque::new(),
            current: (0, 0, Lines::default()),
            next: 0,
            alone: 0,
        }
    }

    /// The record of the line at the read position of `hf`, which is moved over it; `false`
    /// when the reader is to read the line itself.
    pub(crate) fn take(&mut self, hf: &mut HFile<'_>, h: &SamHdr, b: &mut Bam1) -> bool {
        let at = hf.tell();
        if at < self.alone {
            return false;
        }
        if at < self.current.0 || at >= self.current.0 + self.current.1 as u64 {
            self.next_piece(at, hf);
        }
        let Some(skip) = at.checked_sub(self.current.0) else {
            return false;
        };
        let Some(n) = self.current.2.take(skip as usize, h, b) else {
            return false;
        };
        hf.skip(n);
        true
    }

    fn next_piece(&mut self, at: u64, hf: &mut HFile<'_>) {
        self.current = (at, 0, Lines::default());
        while self.pieces.front().is_some_and(|p| p.0 != at) {
            self.pieces.pop_front();
        }
        if self.pieces.is_empty() {
            self.next = at;
        }
        while self.pieces.len() < self.seat.share(1) {
            let skip = (self.next - at) as usize;
            let seen = hf.look_ahead(skip + CHUNK);
            let rest = seen.get(skip..).unwrap_or(&[]);
            let rest = &rest[..rest.len().min(CHUNK)];
            let Some(n) = rest.iter().rposition(|&c| c == b'\n') else {
                break;
            };
            let n = n + 1;
            if n < SMALL && self.pieces.is_empty() {
                self.alone = at + n as u64;
                return;
            }
            let text = rest[..n].to_vec();
            let job = self.seat.pool.submit(move || Lines::parse(&text));
            self.pieces.push_back((self.next, n, job));
            self.next += n as u64;
        }
        if let Some((from, n, job)) = self.pieces.pop_front() {
            self.current = (from, n, job.wait().unwrap_or_default());
        }
    }
}

#[cfg(test)]
mod tests;
