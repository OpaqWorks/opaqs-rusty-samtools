//! Whole slices decoded by the worker threads of `-@`, ahead of the reader.
//!
//! `cram_decode_slice` is the same code for the reader and for a worker
//! ([`decode::decode_slice`]); what differs is where it gets the reference from
//! ([`RefSide`]):
//!
//! * the reader has the reference store itself ([`Live`]), with everything a request does to
//!   it: files opened, sequences loaded, counted and let go, messages, `errno`;
//! * a worker has what the reader's thread found in the store when it handed the slice out
//!   ([`Early`]): the bases, or the place in the file to read them from. It touches nothing
//!   that is shared, and writes down what the store would have been asked for ([`Op`]).
//!
//! When the reader comes to the slice, it first makes sure that the store would still give
//! the answers the worker went by ([`EarlySlice::adopt`]), then asks for them, so that the
//! store ends up as if the reader had decoded the slice. A slice that did not decode without
//! a word, or whose answers have changed, is decoded by the reader as ever.
use super::decode::{self, CompHdr, DecodeCtx, RefView, Slice, SliceHdr};
use super::ready::{Built, Names, Pile};
use super::refs::{Fetch, RefStore};
use crate::header::SamHdr;
use crate::hfile::HFile;
use crate::log::Log;
use std::sync::Arc;

/// What `cram_decode_slice` asks about the references.
pub trait RefSide {
    /// `bfd->nref`.
    fn hdr_nref(&self) -> i32;
    /// `bfd->ref[id].len`: the @SQ length in the CRAM's own header (a `.fai` loaded while
    /// the slice decodes can change it).
    fn hdr_len(&self, id: i32) -> i64;
    /// `cram_get_ref`.
    fn get(&mut self, id: i32, start: i64, end: i64, log: &mut Log<'_>) -> Option<RefView>;
    /// `fd->refs->nref`.
    fn nref(&self) -> i32;
    /// `fd->refs->ref_id[id]->length`, `None` for a NULL entry.
    fn entry_len(&mut self, id: i32) -> Option<i64>;
    /// `cram_ref_decr`.
    fn decr(&mut self, id: i32);
    /// `cram_ref_decr` unless `v` is the portion C holds in `fd->ref_free`.
    fn release(&mut self, id: i32, v: Option<&RefView>);
    /// `fd->unsorted`.
    fn unsorted(&self) -> bool;
    fn set_unsorted(&mut self);
    /// The header and the store, for the messages about a slice that fails. A worker has
    /// none: it only has to fail.
    fn live(&mut self) -> Option<(&mut SamHdr, &mut RefStore)>;
}

/// The reader's own header and reference store.
pub struct Live<'h> {
    pub hdr: &'h mut SamHdr,
    pub store: &'h mut RefStore,
}

fn hdr_nref(hdr: &SamHdr) -> i32 {
    hdr.hrecs.as_ref().map_or(0, |h| h.refs.len() as i32)
}

fn hdr_len(hdr: &SamHdr, id: i32) -> i64 {
    hdr.hrecs
        .as_ref()
        .and_then(|h| h.refs.get(usize::try_from(id).ok()?))
        .map_or(0, |r| r.len)
}

impl RefSide for Live<'_> {
    fn hdr_nref(&self) -> i32 {
        hdr_nref(self.hdr)
    }
    fn hdr_len(&self, id: i32) -> i64 {
        hdr_len(self.hdr, id)
    }
    fn get(&mut self, id: i32, start: i64, end: i64, log: &mut Log<'_>) -> Option<RefView> {
        self.store.get_ref(self.hdr, id, start, end, log)
    }
    fn nref(&self) -> i32 {
        self.store.refs.borrow().nref()
    }
    fn entry_len(&mut self, id: i32) -> Option<i64> {
        self.store.refs.borrow().entry(id).map(|e| e.length)
    }
    fn decr(&mut self, id: i32) {
        self.store.refs.borrow_mut().decr(id);
    }
    fn release(&mut self, id: i32, v: Option<&RefView>) {
        if !self.store.is_portion(v) {
            self.decr(id);
        }
    }
    fn unsorted(&self) -> bool {
        self.store.unsorted
    }
    fn set_unsorted(&mut self) {
        self.store.unsorted = true;
    }
    fn live(&mut self) -> Option<(&mut SamHdr, &mut RefStore)> {
        Some((self.hdr, self.store))
    }
}

/// What a worker asked the reference side for, in order.
enum Op {
    Get(i32, i64, i64, Fetch, RefView),
    Len(i32, Option<i64>),
    Decr(i32),
    Release(i32, Option<RefView>),
    Unsorted,
}

/// Slices with reads on several references get a copy of the table of references; not when
/// it is this long.
const MANY: usize = 10_000;

/// The references of one slice, as the store had them when it was handed out.
pub struct Early {
    nref: i32,
    hdr_nref: i32,
    unsorted: bool,
    /// The header's length of the slice's reference, or of all of them.
    hdr_lens: Vec<i64>,
    /// The slice's reference (0 with `hdr_lens` for all).
    first: i32,
    /// What the store has for each reference the slice may ask for, from `first` on.
    has: Vec<Known>,
    ops: Vec<Op>,
}

/// What the store has for a reference: the start and the end that will be asked for with
/// the answer, and the length of the sequence.
struct Known {
    answer: Option<(i64, i64, Fetch)>,
    len: Option<i64>,
}

/// What is known about a slice before it is decoded.
pub enum Plan {
    /// Decode it.
    Go(Early),
    /// Its reference is not in memory yet; the reader will load it.
    Wait,
    /// It is not one for a worker, but its blocks are.
    No,
    /// It is outside the range the reader wants.
    Skip,
}

/// What the look-ahead knows of the reader.
pub(super) struct Planner<'p> {
    pub ctx: DecodeCtx,
    pub decode_md: i32,
    pub hdr: &'p SamHdr,
    pub store: &'p RefStore,
    /// The header says `SO:coordinate`.
    pub so_coord: bool,
    /// Whether a slice with this `ref_seq_id`, start and span is in the range.
    pub inside: &'p dyn Fn(i32, i64, i64) -> bool,
    /// For the reads of the slices, when it is reads the reader wants.
    pub names: Option<Arc<Names>>,
}

impl Planner<'_> {
    pub(super) fn plan(&self, s: &SliceHdr, comp: &CompHdr) -> Plan {
        if !(self.inside)(s.ref_seq_id, s.ref_seq_start, s.ref_seq_span) {
            return Plan::Skip;
        }
        // the reader sets the store's `unsorted` when it reads the container's header
        let unsorted = !comp.ap_delta && !self.so_coord;
        let wants_seq = self.ctx.required_fields & decode::SAM_SEQ != 0;
        Early::plan(self.hdr, self.store, s, comp, wants_seq, unsorted)
    }
}

impl Early {
    /// `wants_seq`: the reader wants SEQ, and so the reference; `unsorted`: the store will
    /// be "unsorted" by the time the reader gets there.
    fn plan(
        hdr: &SamHdr,
        store: &RefStore,
        s: &SliceHdr,
        comp: &CompHdr,
        wants_seq: bool,
        unsorted: bool,
    ) -> Plan {
        let unsorted = unsorted || store.unsorted;
        let refs = store.refs.borrow();
        let id = s.ref_seq_id;
        let entry = |id: i32| refs.entry(id).map(|e| e.length);
        let mut e = Self {
            nref: refs.nref(),
            hdr_nref: hdr_nref(hdr),
            unsorted,
            hdr_lens: Vec::new(),
            first: 0,
            has: Vec::new(),
            ops: Vec::new(),
        };
        if id >= 0 {
            e.first = id;
            e.hdr_lens = vec![hdr_len(hdr, id)];
            let mut one = None;
            if s.ref_base_id < 0 && !comp.no_ref && wants_seq {
                let (start, end) = (s.ref_seq_start, s.ref_seq_start + s.ref_seq_span - 1);
                match store.peek(id, start, end, unsorted) {
                    Some(f) => one = Some((start, end, f)),
                    None => return Plan::Wait,
                }
            }
            e.has = vec![Known {
                answer: one,
                len: entry(id),
            }];
        } else if id == -2 {
            let n = e.hdr_nref.max(e.nref);
            if n as usize > MANY {
                return Plan::No;
            }
            e.hdr_lens = (0..e.hdr_nref).map(|i| hdr_len(hdr, i)).collect();
            e.has = (0..n)
                .map(|i| {
                    // only a sequence in memory: a whole one is what will be asked for
                    let f = refs.entry(i).filter(|e| e.seq.is_some());
                    let f = f.and_then(|_| store.peek(i, 1, 0, unsorted));
                    Known {
                        answer: f.map(|f| (1, 0, f)),
                        len: entry(i),
                    }
                })
                .collect();
            // at the beginning of a file without an order: the first slice loads most of
            // what the others need
            if wants_seq && !comp.no_ref && e.has.iter().all(|h| h.answer.is_none()) {
                return Plan::Wait;
            }
        }
        Plan::Go(e)
    }

    fn of(&self, id: i32) -> Option<&Known> {
        let k = id.checked_sub(self.first)?;
        self.has.get(usize::try_from(k).ok()?)
    }

    /// Whether the store would answer what the worker was told.
    fn still(&self, live: &Live<'_>) -> bool {
        let refs = live.store.refs.borrow();
        let hdr = |(k, &l): (usize, &i64)| hdr_len(live.hdr, self.first + k as i32) == l;
        self.unsorted == live.store.unsorted
            && self.nref == refs.nref()
            && self.hdr_nref == hdr_nref(live.hdr)
            && self.hdr_lens.iter().enumerate().all(hdr)
            && self.ops.iter().all(|op| match op {
                Op::Get(id, start, end, f, _) => live
                    .store
                    .peek(*id, *start, *end, self.unsorted)
                    .is_some_and(|g| g.same(f)),
                Op::Len(id, l) => refs.entry(*id).map(|e| e.length) == *l,
                Op::Decr(_) | Op::Release(..) | Op::Unsorted => true,
            })
    }
}

impl RefSide for Early {
    fn hdr_nref(&self) -> i32 {
        self.hdr_nref
    }
    fn hdr_len(&self, id: i32) -> i64 {
        let k = id.checked_sub(self.first);
        k.and_then(|k| self.hdr_lens.get(usize::try_from(k).ok()?))
            .map_or(0, |&l| l)
    }
    fn get(&mut self, id: i32, start: i64, end: i64, log: &mut Log<'_>) -> Option<RefView> {
        let f = match self.of(id).and_then(|h| h.answer.as_ref()) {
            Some((s, e, f)) if (*s, *e) == (start, end) => f.clone(),
            _ => {
                // whatever the store would do now: the reader has to do it
                log.error("cram_get_ref", "not loaded");
                return None;
            }
        };
        let v = f.view(log)?;
        self.ops.push(Op::Get(id, start, end, f, v.clone()));
        Some(v)
    }
    fn nref(&self) -> i32 {
        self.nref
    }
    fn entry_len(&mut self, id: i32) -> Option<i64> {
        let l = self.of(id).and_then(|h| h.len);
        // asked for with every change of reference: noted once
        if !matches!(self.ops.last(), Some(Op::Len(i, _)) if *i == id) {
            self.ops.push(Op::Len(id, l));
        }
        l
    }
    fn decr(&mut self, id: i32) {
        self.ops.push(Op::Decr(id));
    }
    fn release(&mut self, id: i32, v: Option<&RefView>) {
        self.ops.push(Op::Release(id, v.cloned()));
    }
    fn unsorted(&self) -> bool {
        self.unsorted
    }
    fn set_unsorted(&mut self) {
        self.ops.push(Op::Unsorted);
    }
    fn live(&mut self) -> Option<(&mut SamHdr, &mut RefStore)> {
        None
    }
}

/// A slice in a worker's hands: its bytes in the file and what it takes to decode it.
pub(super) struct Task {
    pub raw: Vec<u8>,
    /// [`HFile::reading`] when they were seen.
    pub reading: u64,
    pub ctx: DecodeCtx,
    pub decode_md: i32,
    pub comp: Arc<CompHdr>,
    /// The `ref_seq_start` of its container.
    pub start: i64,
    pub refs: Early,
    /// For its reads, when they are wanted.
    pub names: Option<Arc<Names>>,
    pub pile: Pile,
}

/// A slice as `cram_decode_slice` leaves it.
pub(super) struct EarlySlice {
    /// Its bytes in the file.
    raw: Vec<u8>,
    reading: u64,
    ctx: DecodeCtx,
    /// The header and `s->decode_md` as the slice was read.
    hdr: SliceHdr,
    decode_md: i32,
    slice: Slice,
    refs: Early,
    names: Option<Arc<Names>>,
}

impl Task {
    /// `cram_read_slice` and `cram_decode_slice`; `None` when anything is to be said.
    pub(super) fn run(self) -> Option<EarlySlice> {
        let mut said = Vec::new();
        let mut log = Log::new(&mut said);
        log.verbose = i32::MAX;
        let len = self.raw.len();
        let mut hf = HFile::over(self.raw);
        let (c, mut refs) = (&self.ctx, self.refs);
        let mut slice = decode::read_slice(
            &mut hf,
            c.major,
            c.ignore_md5,
            self.decode_md,
            &mut None,
            &mut log,
        )?;
        let whole = hf.tell() == len as u64;
        let raw = hf.into_buffer();
        // the decoding turns it off when the tags are not wanted
        let (hdr, decode_md) = (slice.hdr.clone(), slice.decode_md);
        let mut spare = self.pile.spare();
        spare.lend(&mut slice);
        let r = decode::decode_slice(c, &mut refs, &self.comp, self.start, &mut slice, &mut log);
        // unsorted from here on: the store would have gone another way
        let turned = !refs.unsorted && refs.ops.iter().any(|o| matches!(o, Op::Unsorted));
        if r != 0 || !said.is_empty() || turned || !whole {
            return None;
        }
        if let Some(names) = &self.names {
            slice.max_rec = hdr.num_records.max(0) as usize;
            slice.built = Built::of(&mut slice, c.required_fields, names, spare);
        }
        Some(EarlySlice {
            names: self.names,
            raw,
            reading: self.reading,
            ctx: self.ctx,
            hdr,
            decode_md,
            slice,
            refs,
        })
    }
}

impl EarlySlice {
    /// What `cram_read_slice` does for the reader when the slice is the one at `hf`: the
    /// position moves behind it, and there was nothing to say about its bytes, which are the
    /// same. Then the slice as it was read, but without its blocks: they are here, or come
    /// from [`EarlySlice::blocks_again`].
    pub(super) fn read(&self, hf: &mut HFile<'_>, decode_md: i32) -> Option<Slice> {
        let n = self.raw.len();
        let seen = hf.reading() == self.reading;
        let there = hf.look_ahead(n).get(..n)?;
        if self.decode_md != decode_md || !(seen || there == &self.raw[..]) {
            return None;
        }
        hf.skip(n);
        Some(Slice::new(self.hdr.clone(), Vec::new(), decode_md))
    }

    /// The slice [`EarlySlice::read`] has given, whole: for a reader that decodes it itself.
    pub(super) fn blocks_again(self) -> Option<Slice> {
        let mut said = Vec::new();
        let c = &self.ctx;
        decode::read_slice(
            &mut HFile::from_bytes(self.raw),
            c.major,
            c.ignore_md5,
            self.decode_md,
            &mut None,
            &mut Log::new(&mut said),
        )
    }

    /// Is the decoded slice what the reader would make of it now, under `ctx`?
    pub(super) fn holds(
        &self,
        ctx: &DecodeCtx,
        live: &Live<'_>,
        names: Option<&Arc<Names>>,
    ) -> bool {
        // the reads are there only as this reader wants them, with these very names
        let same = match (&self.slice.built, &self.names, names) {
            (None, ..) => true,
            (_, Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        };
        same && *ctx == self.ctx && self.refs.still(live)
    }

    /// The slice [`EarlySlice::read`] has given, decoded, when it [`EarlySlice::holds`]: what
    /// `cram_decode_slice` returns, everything done to `s` and to the store that it does.
    pub(super) fn adopt(self, s: &mut Slice, live: &mut Live<'_>, log: &mut Log<'_>) -> i32 {
        for op in self.refs.ops {
            match op {
                Op::Get(id, start, end, _, v) => {
                    let given = Some(v.data);
                    let got = (live.store).get_ref_given(live.hdr, id, start, end, given, log);
                    if got.is_none() {
                        return -1;
                    }
                }
                Op::Len(..) => {}
                Op::Decr(id) => live.decr(id),
                Op::Release(id, v) => live.release(id, v.as_ref()),
                Op::Unsorted => live.set_unsorted(),
            }
        }
        let (curr_rec, max_rec) = (s.curr_rec, s.max_rec);
        *s = self.slice;
        (s.curr_rec, s.max_rec) = (curr_rec, max_rec);
        if let Some(b) = &mut s.built {
            b.raw = self.raw;
            #[cfg(test)]
            BUILT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        #[cfg(test)]
        ADOPTED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        0
    }
}

/// How many slices the readers took from workers, and how many of them with their reads.
#[cfg(test)]
static ADOPTED: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
#[cfg(test)]
static BUILT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

#[cfg(test)]
mod tests;
