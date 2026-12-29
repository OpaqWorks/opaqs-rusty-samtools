//! BGZF blocks on the worker threads of `-@` ([`crate::tpool`]).
//!
//! The rule is that a reader or writer with threads does what it does without them, so the
//! single-threaded code of [`crate::bgzfio`] stays in charge and only asks here for work
//! that was done early:
//!
//! * [`ReadAhead`]: the reader stands at a file address and wants the block there. If the
//!   workers have it inflated and its CRC was right, the reader takes it and moves its
//!   `hFILE` over the compressed bytes. Whatever is not a whole, sound block (the end of
//!   the file, a header that is not BGZF's, a block that does not inflate) is not here, and
//!   the reader goes on as it always did, at the same address, with the same bytes: so the
//!   messages, `errcode` and `errno` are those of the run without threads by construction.
//!   Blocks are found by address, so a seek needs no call here: what does not lie at the
//!   reader's address is dropped.
//! * [`WriteBehind`]: full blocks are compressed by the workers and written by the caller's
//!   thread in the order they were filled.
use crate::bgzfio::{BGZF_MAX_BLOCK_SIZE, BgzfWriter, try_inflate_block, whole_block_len};
use crate::header::SamHdr;
use crate::hfile::{HFile, read_at};
use crate::ldinflate::{AHEAD, Inflater, WINDOW, window};
use crate::record::Bam1;
use crate::sam_mt::Lines;
use crate::tpool::{Pool, Seat, Ticket};
use std::cell::RefCell;
use std::collections::VecDeque;
use std::fs::File;
use std::sync::{Arc, Mutex, PoisonError};

/// Blocks inflated by one job: one block takes a worker about 0.1 ms, too little to pay for
/// waking one up each time.
const BATCH: usize = 4;

/// Bytes asked from the file at a time, at least, once the reader is in full swing: so many
/// blocks in flight, or so many batches one after the other. (One of the many files of a
/// merge has few blocks in flight, and the caller's thread would wait for the disk at every
/// second block.)
const READ_STEP: usize = 1 << 19;
const FULL_SWING: usize = 3 * BATCH;
const STEADY: usize = 16;

/// What all files together have read ahead of their readers, about; a file has two or three
/// steps in memory.
const READ_ALL: usize = 1 << 25;

/// [`READ_STEP`], or less for each of very many files.
fn read_step(files: usize) -> usize {
    (READ_ALL / files).clamp(2 * BGZF_MAX_BLOCK_SIZE, READ_STEP)
}

/// Block buffers that go round between the reader and the workers.
#[derive(Clone)]
struct Buffers(Arc<Mutex<Vec<Buffer>>>);
type Buffer = Box<[u8; WINDOW]>;

impl Buffers {
    fn get(&self) -> Buffer {
        let b = self.0.lock().unwrap_or_else(PoisonError::into_inner).pop();
        b.unwrap_or_else(window)
    }
    fn put(&self, b: Buffer) {
        self.0
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .push(b);
    }
}

/// One inflated block: the buffer, how many bytes of it are the payload, and the lines in
/// it when the file is SAM text.
type Payload = (Buffer, usize, Option<Lines>);

struct Batch {
    addr: u64,
    /// Compressed length of each block.
    lens: Vec<u32>,
    /// The payloads, up to the first block that was refused.
    job: Ticket<Vec<Payload>>,
}

/// The read side: blocks in the order of the file, inflated ahead of the reader.
pub(crate) struct ReadAhead {
    seat: Seat,
    buffers: Buffers,
    batches: VecDeque<Batch>,
    /// Blocks in `batches`.
    in_flight: usize,
    /// The blocks of the batch the reader is in: address, compressed length, payload.
    ready: VecDeque<(u64, usize, Payload)>,
    /// The file address behind the last batch.
    next: u64,
    /// How many blocks may be in flight now: few after a seek (an index query may want no
    /// more than one), twice as many after each batch the reader used, up to
    /// [`ReadAhead::most`].
    allow: usize,
    /// The batches used since the last seek.
    steady: usize,
    /// The file is SAM text: its lines are parsed too.
    sam: bool,
    /// The address of the block the reader took last, and its lines.
    lines: (u64, Lines),
    reading: Reading,
}

/// Who reads the bytes.
enum Reading {
    /// Not found out yet.
    Ask,
    Workers(Source),
    /// The caller's thread, by looks ahead of the reader's `hFILE`: for what is not a file
    /// of its own on disk.
    Caller,
}

thread_local! {
    static INFLATER: RefCell<Inflater> = RefCell::new(Inflater::new());
}

fn inflate_batch(raw: &[u8], lens: &[u32], buffers: &Buffers, sam: bool) -> Vec<Payload> {
    let mut out = Vec::with_capacity(lens.len());
    INFLATER.with_borrow_mut(|d| {
        let mut at = 0;
        for &l in lens {
            let c = &raw[at..];
            at += l as usize;
            let mut b = buffers.get();
            match try_inflate_block(c, l as usize, &mut b, d) {
                Ok(n) => {
                    let lines = sam.then(|| Lines::parse(&b[..n]));
                    out.push((b, n, lines));
                }
                Err(_) => {
                    buffers.put(b);
                    break;
                }
            }
        }
    });
    out
}

impl ReadAhead {
    pub(crate) fn new(pool: &Pool) -> Self {
        Self {
            seat: Seat::reader(pool),
            buffers: Buffers(Arc::new(Mutex::new(Vec::new()))),
            batches: VecDeque::new(),
            in_flight: 0,
            ready: VecDeque::new(),
            next: 0,
            allow: 1,
            steady: 0,
            sam: false,
            lines: (0, Lines::default()),
            reading: Reading::Ask,
        }
    }

    /// The file is SAM text: from here on [`ReadAhead::take_line`] has its records.
    pub(crate) fn parse_lines(&mut self) {
        self.sam = true;
    }

    /// The record of the line at `offset` of the block at `block`, and the line's length.
    /// `None`: the reader is to read this line itself.
    pub(crate) fn take_line(
        &mut self,
        (block, offset): (u64, usize),
        h: &SamHdr,
        b: &mut Bam1,
    ) -> Option<usize> {
        if self.lines.0 != block {
            return None;
        }
        self.lines.1.take(offset, h, b)
    }

    /// The most blocks this reader may have in flight.
    fn most(&self) -> usize {
        self.seat.share(BATCH) + self.seat.extra()
    }

    /// The sound block at the read position of `hf`: its payload is swapped into `block`,
    /// and `hf` is moved over it. Returns the payload's length. `None`: the reader is to
    /// read this block itself.
    pub(crate) fn take(&mut self, hf: &mut HFile<'_>, block: &mut Buffer) -> Option<usize> {
        // after a read error the reader gets no further, whatever the workers could read
        if hf.err.is_some() && matches!(self.reading, Reading::Workers(_)) {
            return None;
        }
        let at = hf.tell();
        if self.ready.front().is_none_or(|b| b.0 != at) {
            self.next_batch(at, hf);
        }
        if self.ready.front()?.0 != at {
            return None;
        }
        let (_, clen, (buf, n, lines)) = self.ready.pop_front()?;
        self.lines = (at, lines.unwrap_or_default());
        // an empty block leaves the reader's buffer as it is
        let old = if n == 0 {
            buf
        } else {
            std::mem::replace(block, buf)
        };
        self.buffers.put(old);
        if matches!(self.reading, Reading::Workers(_)) {
            hf.pass_unread(clen);
        } else {
            hf.skip(clen);
        }
        Some(n)
    }

    /// Makes `ready` the batch that starts at `at`, if there is one.
    fn next_batch(&mut self, at: u64, hf: &mut HFile<'_>) {
        while let Some((_, _, p)) = self.ready.pop_front() {
            self.buffers.put(p.0);
        }
        // the reader went elsewhere: what lies in between is of no use
        while let Some(b) = self.batches.front()
            && b.addr != at
        {
            self.in_flight -= b.lens.len();
            self.batches.pop_front();
        }
        if self.batches.is_empty() && self.next != at {
            self.next = at;
            (self.allow, self.steady) = (1, 0);
        }
        self.top_up(at, hf);
        let Some(b) = self.batches.pop_front() else {
            return;
        };
        self.in_flight -= b.lens.len();
        self.steady += 1;
        if self.allow >= self.most() && !b.job.is_ready() {
            self.seat.ask_for_more(BATCH);
        }
        self.allow = (self.allow * 2).min(self.most());
        let Ok(payloads) = b.job.wait() else {
            return;
        };
        let mut addr = b.addr;
        for (&l, p) in b.lens.iter().zip(payloads) {
            self.ready.push_back((addr, l as usize, p));
            addr += u64::from(l);
        }
    }

    /// Cuts the bytes behind the last batch into more of them.
    fn top_up(&mut self, at: u64, hf: &mut HFile<'_>) {
        let full_swing = self.allow >= FULL_SWING || self.steady >= STEADY;
        let step = if full_swing {
            read_step(self.seat.files())
        } else {
            0
        };
        if let Reading::Ask = self.reading {
            self.reading = match hf.second_handle() {
                Some(f) => Reading::Workers(Source::new(Arc::new(f))),
                None => Reading::Caller,
            };
        }
        if let Reading::Workers(source) = &mut self.reading {
            while self.in_flight < self.allow {
                let want = BATCH.min(self.allow - self.in_flight);
                let pool = &self.seat.pool;
                let Some((raw, from, lens)) = source.blocks(pool, self.next, want, step) else {
                    return;
                };
                let len: usize = lens.iter().map(|&l| l as usize).sum();
                let (l, b, sam) = (lens.clone(), self.buffers.clone(), self.sam);
                let job = pool.submit_input(move || inflate_batch(&raw.data[from..], &l, &b, sam));
                self.in_flight += lens.len();
                self.batches.push_back(Batch {
                    addr: self.next,
                    lens,
                    job,
                });
                self.next += len as u64;
            }
            return;
        }
        while self.in_flight < self.allow {
            let blocks = BATCH.min(self.allow - self.in_flight);
            let Ok(skip) = usize::try_from(self.next - at) else {
                return;
            };
            let want = step.max(blocks * BGZF_MAX_BLOCK_SIZE);
            // `want` is asked for only when the bytes at hand hold no `blocks` blocks
            let mut lens = whole_blocks(hf.look_ahead(0), skip, blocks);
            if lens.len() < blocks {
                lens = whole_blocks(hf.look_ahead(skip + want), skip, blocks);
            }
            if lens.is_empty() {
                return;
            }
            let len: usize = lens.iter().map(|&l| l as usize).sum();
            let raw = hf.look_ahead(0)[skip..skip + len].to_vec();
            let (l, b, sam) = (lens.clone(), self.buffers.clone(), self.sam);
            let job = (self.seat.pool).submit_input(move || inflate_batch(&raw, &l, &b, sam));
            self.in_flight += lens.len();
            self.batches.push_back(Batch {
                addr: self.next,
                lens,
                job,
            });
            self.next += len as u64;
        }
    }
}

/// A stretch of the file, read by a worker.
struct Raw {
    /// The bytes read, and [`BEHIND`] more or so that mean nothing.
    data: Vec<u8>,
    /// Buffers that go round.
    home: Arc<Mutex<Vec<Vec<u8>>>>,
}

/// What the inflater likes to have behind its input.
const BEHIND: usize = AHEAD + 64;

impl Drop for Raw {
    fn drop(&mut self) {
        let b = std::mem::take(&mut self.data);
        let mut home = self.home.lock().unwrap_or_else(PoisonError::into_inner);
        if b.len() > 2 * BGZF_MAX_BLOCK_SIZE && home.len() < 4 {
            home.push(b);
        }
    }
}

/// The whole blocks at the start of a stretch: their lengths.
struct Stretch {
    raw: Arc<Raw>,
    lens: VecDeque<u32>,
}

/// A second handle on the input ([`HFile::second_handle`]): the workers do the reading too,
/// so that the caller's thread has less to do than any of them.
struct Source {
    file: Arc<File>,
    home: Arc<Mutex<Vec<Vec<u8>>>>,
    /// The stretch that batches are cut from, how far that has come, and the address there.
    now: Option<(Stretch, usize, u64)>,
    /// The stretch being read, and its address.
    coming: Option<(u64, Ticket<Stretch>)>,
}

impl Source {
    fn new(file: Arc<File>) -> Self {
        Self {
            file,
            home: Arc::default(),
            now: None,
            coming: None,
        }
    }

    /// Has the stretch of `n` bytes at `addr` read.
    fn read(&mut self, pool: &Pool, addr: u64, n: usize) {
        let (file, home) = (Arc::clone(&self.file), Arc::clone(&self.home));
        let job = pool.submit_input(move || {
            let b = home.lock().unwrap_or_else(PoisonError::into_inner).pop();
            let mut data = b.unwrap_or_default();
            if data.len() < n + BEHIND {
                data.resize(n + BEHIND, 0);
            }
            let got = read_at(&file, &mut data[..n], addr);
            // a read error leaves the blocks before it; the reader meets it when it gets there
            let lens = whole_blocks(&data[..got], 0, usize::MAX);
            Stretch {
                lens: lens.into(),
                raw: Arc::new(Raw { data, home }),
            }
        });
        self.coming = Some((addr, job));
    }

    /// Is the next block to be cut the one at `addr`?
    fn at(&self, addr: u64) -> bool {
        (self.now.as_ref()).is_some_and(|(s, _, a)| *a == addr && !s.lens.is_empty())
    }

    /// Up to `n` blocks from the file address `addr` on: where they lie, and their lengths.
    /// `None` when no whole block is there. `step`: so many bytes are read at a time, one
    /// stretch ahead (0: what the blocks may need, nothing ahead).
    fn blocks(
        &mut self,
        pool: &Pool,
        addr: u64,
        n: usize,
        step: usize,
    ) -> Option<(Arc<Raw>, usize, Vec<u32>)> {
        if !self.at(addr) {
            if self.coming.as_ref().is_none_or(|c| c.0 != addr) {
                self.read(pool, addr, step.max(n * BGZF_MAX_BLOCK_SIZE));
            }
            let (_, job) = self.coming.take()?;
            self.now = Some((job.wait().ok()?, 0, addr));
            if !self.at(addr) {
                return None;
            }
            if step > 0 {
                let len: usize = (self.now.iter())
                    .flat_map(|(s, _, _)| s.lens.iter().map(|&l| l as usize))
                    .sum();
                self.read(pool, addr + len as u64, step);
            }
        }
        let (s, from, a) = self.now.as_mut()?;
        let lens: Vec<u32> = s.lens.drain(..n.min(s.lens.len())).collect();
        let len: usize = lens.iter().map(|&l| l as usize).sum();
        let r = (Arc::clone(&s.raw), *from, lens);
        *from += len;
        *a += len as u64;
        Some(r)
    }
}

/// The lengths of up to `n` whole blocks that follow each other from `skip` on.
fn whole_blocks(data: &[u8], skip: usize, n: usize) -> Vec<u32> {
    let mut rest = data.get(skip..).unwrap_or(&[]);
    let mut lens = Vec::with_capacity(n.min(64));
    while lens.len() < n
        && let Some(l) = whole_block_len(rest)
    {
        lens.push(l as u32);
        rest = &rest[l..];
    }
    lens
}

/// Blocks that wait for each worker, about: enough to go on with while the caller's thread
/// waits for its input.
const WAITING: usize = 4;

/// The write side: blocks compressed in any order, handed back in the order they came.
pub(crate) struct WriteBehind {
    seat: Seat,
    /// The compressed block, and the length of its payload.
    jobs: VecDeque<(Ticket<Option<Vec<u8>>>, usize)>,
    failed: bool,
}

impl WriteBehind {
    pub(crate) fn new(pool: &Pool) -> Self {
        Self {
            seat: Seat::writer(pool),
            jobs: VecDeque::new(),
            failed: false,
        }
    }

    /// Hands a full block over. The caller then collects what [`WriteBehind::next`] gives.
    pub(crate) fn submit(&mut self, payload: Vec<u8>, level: i32) {
        let n = payload.len();
        let job = self
            .seat
            .pool
            .submit(move || BgzfWriter::compress_block(&payload, level));
        self.jobs.push_back((job, n));
    }

    /// The oldest block with the length of its payload, if it is done or must be waited
    /// for: always with `all`, otherwise when too many are under way. The inner `None` is a
    /// block that could not be compressed.
    pub(crate) fn next(&mut self, all: bool) -> Option<(Option<Vec<u8>>, usize)> {
        let first = &self.jobs.front()?.0;
        if !(all || self.jobs.len() > self.seat.share(WAITING) || first.is_ready()) {
            return None;
        }
        let (job, n) = self.jobs.pop_front()?;
        Some((job.wait().ok().flatten(), n))
    }

    /// After a write error: the blocks behind the one that failed are forgotten, and so is
    /// every later one. Without threads they would never have been filled.
    pub(crate) fn fail(&mut self) {
        self.failed = true;
        self.jobs.clear();
    }

    pub(crate) fn has_failed(&self) -> bool {
        self.failed
    }
}

#[cfg(test)]
mod tests;
