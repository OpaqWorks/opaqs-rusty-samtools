//! The blocks of a CRAM file uncompressed by the worker threads of `-@`
//! ([`crate::tpool`]), ahead of the reader.
//!
//! As with BGZF ([`crate::bgzf_mt`]) the single-threaded reader stays in charge: it reads
//! the containers, slices and blocks one after the other and decodes the records. This
//! module looks at the bytes behind its position ([`HFile::look_ahead`]), finds the blocks
//! of the coming slices and hands them to the workers; a block the reader then reads from
//! the same address carries the claim on the finished work ([`Early`]), and
//! [`io::uncompress_block`] takes it instead of doing it. A block that does not uncompress
//! without a word is not taken: the reader does it itself and says what it always said.
//! Whatever this module makes of a damaged file, it can only be of no use.
//!
//! Where the reference of a slice is at hand, the worker goes on and decodes its records
//! too ([`super::early`]); the blocks are handed out one by one where it is not.
use super::decode::{self, CompHdr, Slice};
use super::early::{EarlySlice, Plan, Planner, Task};
use super::io::{self, Block};
use super::ready::Pile;
use crate::hfile::HFile;
use crate::log::Log;
use crate::tpool::{Pool, Seat, Ticket};
use std::collections::{BTreeMap, HashSet};
use std::sync::Arc;

/// A block on its way through a worker (`None` inside: it was refused).
#[derive(Default)]
pub struct Early {
    ticket: Option<Ticket<Option<Block>>>,
    /// The reader asked for the block to be uncompressed.
    used: bool,
}

impl std::fmt::Debug for Early {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Early")
            .field("ticket", &self.ticket.is_some())
            .field("used", &self.used)
            .finish()
    }
}

impl Clone for Early {
    /// A copy of a block does its own work.
    fn clone(&self) -> Self {
        Self {
            ticket: None,
            used: self.used,
        }
    }
}

impl Early {
    /// The block as [`io::uncompress_block`] leaves it, if a worker did it well.
    pub(super) fn take(&mut self) -> Option<Block> {
        self.used = true;
        self.ticket.take()?.wait().ok().flatten()
    }

    /// Has the block been asked for?
    pub(super) fn was_used(&self) -> bool {
        self.used
    }
}

/// `io::uncompress_block` of a block with these bytes; `None` when it fails or has
/// anything to say.
fn uncompress(mut b: Block) -> Option<Block> {
    let mut said = Vec::new();
    let done = io::uncompress_block(&mut b, &mut Log::new(&mut said)).is_ok();
    (done && said.is_empty()).then_some(b)
}

/// What `f` makes of these bytes, when it has nothing to say about them.
fn quietly<T>(b: &[u8], f: impl FnOnce(&mut HFile<'_>, &mut Log<'_>) -> Option<T>) -> Option<T> {
    let mut said = Vec::new();
    let mut log = Log::new(&mut said);
    log.verbose = i32::MAX;
    let r = f(&mut HFile::from_bytes(b.to_vec()), &mut log);
    r.filter(|_| said.is_empty())
}

/// The head of a block as [`io::read_block`] reads it.
struct Head {
    method: u8,
    content_type: u8,
    content_id: i32,
    comp_size: i32,
    uncomp_size: i32,
    /// Where the data begins, its length, and that of the whole block with its CRC.
    data: usize,
    len: usize,
    total: usize,
}

/// More than any head.
const HEAD: usize = 32;

impl Head {
    fn parse(b: &[u8], major: u8) -> Option<Self> {
        let (mut p, mut err) = (2usize, false);
        if b.len() < p {
            return None;
        }
        let mut itf8 = || io::itf8_get(b, &mut p, b.len(), &mut err);
        let (content_id, comp_size, uncomp_size) = (itf8(), itf8(), itf8());
        let len = usize::try_from(comp_size).ok()?;
        if err || uncomp_size < 0 || b[0] > io::TOK3 {
            return None;
        }
        Some(Self {
            method: b[0],
            content_type: b[1],
            content_id,
            comp_size,
            uncomp_size,
            data: p,
            len,
            total: p + len + if major >= 3 { 4 } else { 0 },
        })
    }
}

struct Job {
    ticket: Ticket<Option<Block>>,
    /// Method, sizes and CRCs: what was handed out.
    head: (u8, i32, i32, u32, u32),
    bytes: usize,
}

fn head(b: &Block) -> (u8, i32, i32, u32, u32) {
    (b.method, b.comp_size, b.uncomp_size, b.crc32, b.crc_part)
}

/// What one file may have in flight, for each worker and its share (bytes).
const PART: usize = 4 << 20;
/// How far the scan may run ahead of the reader (when most blocks are not wanted).
const FAR: u64 = 64 << 20;
/// More than any container header without a long list of slices.
const HEADER: usize = 4096;

pub(super) struct Ahead {
    seat: Seat,
    /// The blocks handed out, by the address of their data.
    jobs: BTreeMap<u64, Job>,
    /// The slices handed out, by the address of their header block, with their bytes.
    slices: BTreeMap<u64, (Ticket<Option<EarlySlice>>, usize)>,
    bytes: usize,
    /// How many bytes may be in flight now (as [`crate::bgzf_mt`]: little after a seek).
    allow: usize,
    /// The part of the file looked at: `[from, next)`, `end` being the end of the container
    /// `next` is in.
    from: u64,
    next: u64,
    end: u64,
    /// Of the container `next` is in: its `ref_seq_start`, its compression header once that
    /// is passed, and whether the slice there is one the reader will skip.
    start: i64,
    comp: Option<Arc<CompHdr>>,
    skip: bool,
    /// The reader has to load a reference before there is more to do.
    waited: bool,
    /// Nothing sensible at `next`.
    stopped: bool,
    /// The content ids of the blocks the reader had uncompressed so far: with
    /// `required_fields` it does not want them all.
    wanted: HashSet<i32>,
    /// The slices the reader is done with.
    pile: Pile,
}

impl Ahead {
    pub(super) fn new(pool: &Pool) -> Self {
        Self {
            seat: Seat::reader(pool),
            jobs: BTreeMap::new(),
            slices: BTreeMap::new(),
            bytes: 0,
            allow: 0,
            from: 0,
            next: 0,
            end: 0,
            start: 0,
            comp: None,
            skip: false,
            waited: false,
            stopped: false,
            wanted: HashSet::new(),
            pile: Pile::default(),
        }
    }

    /// The reader has read the header at `head` of a container whose blocks are
    /// `[body, end)`, its `ref_seq_start` being `start`.
    pub(super) fn container(&mut self, head: u64, (body, end): (u64, u64), start: i64) {
        if body < self.from || self.next < head {
            // the first one, or the reader went elsewhere
            self.jobs.clear();
            self.slices.clear();
            self.bytes = 0;
            if !std::mem::take(&mut self.waited) {
                self.allow = PART / 4;
            }
            self.next = head;
        }
        if self.next < body {
            // the look-ahead goes on with this container
            self.next = body;
            self.end = end;
            self.start = start;
            self.comp = None;
            self.skip = false;
            self.stopped = false;
        }
        self.from = body;
    }

    /// The reader has read the compression header of the container, up to `behind`. Where
    /// the look-ahead begins with this container it goes on from there.
    pub(super) fn comp_header(&mut self, behind: u64, comp: &Arc<CompHdr>) {
        if self.next < behind {
            self.next = behind;
            self.comp = Some(Arc::clone(comp));
        }
    }

    /// The reader is about to read a slice.
    pub(super) fn top_up(
        &mut self,
        hf: &mut HFile<'_>,
        version: (u8, u8),
        all: bool,
        reader: &Planner<'_>,
    ) {
        let at = hf.tell();
        while let Some(e) = self.jobs.first_entry()
            && *e.key() < at
        {
            self.bytes -= e.remove().bytes;
        }
        while let Some(e) = self.slices.first_entry()
            && *e.key() < at
        {
            self.bytes -= e.remove().1;
        }
        self.allow = (self.allow * 2).min(self.seat.share(PART));
        while self.bytes < self.allow
            && !self.stopped
            && self.next >= at
            && self.next - at < FAR
            && self.step(hf, (self.next - at) as usize, version, all, reader)
        {}
    }

    /// The slice whose header block is at `addr`, if a worker has it.
    pub(super) fn slice_at(&mut self, addr: u64) -> Option<Ticket<Option<EarlySlice>>> {
        let (t, bytes) = self.slices.remove(&addr)?;
        self.bytes -= bytes;
        Some(t)
    }

    /// Hands the slice at `next` out whole, `skip` bytes behind the reader, its header block
    /// being `len` bytes long. `false` as [`Ahead::step`].
    fn slice(
        &mut self,
        hf: &mut HFile<'_>,
        skip: usize,
        len: usize,
        version: (u8, u8),
        reader: &Planner<'_>,
    ) -> bool {
        self.skip = false;
        let step = |s: &mut Self, len: usize| {
            s.next += len as u64;
            true
        };
        let Some(comp) = self.comp.clone() else {
            return step(self, len);
        };
        let Some(b) = hf.look_ahead(skip + len).get(skip..skip + len) else {
            return false;
        };
        let c = &reader.ctx;
        let hdr = quietly(b, |h, log| {
            let mut b = io::read_block(h, c.major, c.ignore_md5, log)?;
            decode::decode_slice_header(&mut b, c.major, log)
        });
        let Some(hdr) = hdr.filter(|h| h.num_blocks > 0) else {
            return step(self, len);
        };
        let refs = match reader.plan(&hdr, &comp) {
            Plan::Go(refs) => refs,
            Plan::Wait => {
                self.waited = true;
                return false;
            }
            Plan::No => return step(self, len),
            Plan::Skip => {
                self.skip = true;
                return step(self, len);
            }
        };
        let (mut to, mut bytes) = (len, 0);
        for _ in 0..hdr.num_blocks {
            let seen = hf.look_ahead(skip + to + HEAD);
            let rest = seen.get(skip + to..).unwrap_or(&[]);
            match Head::parse(&rest[..rest.len().min(HEAD)], version.0) {
                Some(h) if self.next + (to + h.total) as u64 <= self.end => {
                    to += h.total;
                    bytes += h.len + h.uncomp_size as usize;
                }
                _ => return step(self, len), // the blocks one by one, as far as they go
            }
        }
        let Some(raw) = hf.look_ahead(skip + to).get(skip..skip + to) else {
            return false;
        };
        let mut own = self.pile.bytes();
        own.extend_from_slice(raw);
        let task = Task {
            raw: own,
            reading: hf.reading(),
            ctx: c.clone(),
            decode_md: reader.decode_md,
            comp,
            start: self.start,
            refs,
            names: reader.names.clone(),
            pile: self.pile.clone(),
        };
        self.bytes += bytes;
        let job = self.seat.pool.submit(move || task.run());
        self.slices.insert(self.next, (job, bytes));
        step(self, to)
    }

    /// Looks at the container header or the block at `next`, `skip` bytes behind the
    /// reader. `false` when its bytes are not to be had (now).
    fn step(
        &mut self,
        hf: &mut HFile<'_>,
        skip: usize,
        (major, minor): (u8, u8),
        all: bool,
        reader: &Planner<'_>,
    ) -> bool {
        let seen = hf.look_ahead(skip + HEADER);
        let rest = seen.get(skip..).unwrap_or(&[]);
        let rest = &rest[..rest.len().min(HEADER)];
        if self.next >= self.end {
            let mut h = HFile::from_bytes(rest.to_vec());
            let mut said = Vec::new();
            let mut log = Log::new(&mut said);
            let read = io::read_container(&mut h, major, minor, false, &mut log);
            let io::ContainerRead::Ok(c) = read else {
                return false;
            };
            self.next += h.tell();
            self.end = self.next + u64::try_from(c.length).unwrap_or(0);
            self.start = c.ref_seq_start;
            self.comp = None;
            self.skip = false;
            return true;
        }
        if rest.len() < 16 {
            return false;
        }
        let h = Head::parse(rest, major).filter(|h| self.next + h.total as u64 <= self.end);
        let Some(h) = h else {
            self.stopped = true;
            return false;
        };
        let (method, content_type, content_id) = (h.method, h.content_type, h.content_id);
        let (comp_size, uncomp_size, p, len) = (h.comp_size, h.uncomp_size, h.data, h.len);
        let (crc, total) = (h.total - p - len, h.total as u64);
        match content_type {
            io::COMPRESSION_HEADER => {
                let Some(b) = hf.look_ahead(skip + h.total).get(skip..skip + h.total) else {
                    return false;
                };
                let ignore = reader.ctx.ignore_md5;
                let comp = quietly(b, |hf, log| {
                    let mut b = io::read_block(hf, major, ignore, log)?;
                    decode::decode_compression_header(&mut b, major, log)
                });
                self.comp = comp.map(Arc::new);
            }
            io::MAPPED_SLICE | io::UNMAPPED_SLICE => {
                return self.slice(hf, skip, h.total, (major, minor), reader);
            }
            _ => {}
        }
        let data = matches!(content_type, io::EXTERNAL | io::CORE) && !self.skip;
        let wanted = data && (all || self.wanted.contains(&content_id));
        if wanted && method != io::RAW && uncomp_size > 0 {
            let Some(b) = hf.look_ahead(skip + h.total).get(skip..skip + h.total) else {
                return false;
            };
            let mut part = crc32fast::Hasher::new();
            part.update(&b[..p]);
            let t = &b[p + len..];
            let b = Block {
                method,
                orig_method: method,
                content_type,
                content_id,
                comp_size,
                uncomp_size,
                crc32: t.try_into().map_or(0, u32::from_le_bytes),
                crc_part: part.finalize(),
                crc32_checked: crc == 0,
                data: b[p..p + len].to_vec(),
                bit: 7,
                ..Block::default()
            };
            let bytes = len + uncomp_size as usize;
            self.bytes += bytes;
            let job = Job {
                head: head(&b),
                ticket: self.seat.pool.submit(move || uncompress(b)),
                bytes,
            };
            self.jobs.insert(self.next + p as u64, job);
        }
        self.next += total;
        true
    }

    /// The block the reader has just read, its data at `addr`: the work on it, if it was
    /// handed out.
    pub(super) fn claim(&mut self, addr: u64, b: &mut Block) {
        let Some(j) = self.jobs.remove(&addr) else {
            return;
        };
        self.bytes -= j.bytes;
        if j.head == head(b) {
            b.early.ticket = Some(j.ticket);
        }
    }

    /// The blocks of the slice the reader is about to decode that nobody has begun (after
    /// a seek, or read from a pipe): side by side at least.
    pub(super) fn hand_out(&self, blocks: &mut [Block], all: bool) {
        for b in blocks {
            if b.method != io::RAW
                && b.uncomp_size > 0
                && b.early.ticket.is_none()
                && (all || self.wanted.contains(&b.content_id))
            {
                let c = b.clone();
                b.early.ticket = Some(self.seat.pool.submit(move || uncompress(c)));
            }
        }
    }

    /// Which blocks of a slice the reader made use of.
    pub(super) fn learn(&mut self, s: &Slice) {
        if let Some(b) = &s.built {
            self.wanted.extend(&b.wanted);
        }
        let used = s.sb.blocks.iter().filter(|b| b.early.used);
        self.wanted.extend(used.map(|b| b.content_id));
    }

    /// The reader is done with `s`: a worker lets it go.
    pub(super) fn done_with(&self, s: Slice) {
        self.pile.put(s, self.seat.pool.threads());
    }
}
