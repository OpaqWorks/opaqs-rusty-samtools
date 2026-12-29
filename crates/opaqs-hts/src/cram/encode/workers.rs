//! Whole containers encoded by the worker threads, several at a time.
//!
//! What the writer does must not depend on the threads, down to the messages and their
//! order. So only a container nobody can have anything to say about leaves the main thread:
//! [`EncFd::look`] sees every read as it comes in and knows the cases the encoder warns
//! about, refuses or sets `errno` for, and [`EncFd::send`] compares the container with its
//! reference. Any other container is encoded where it always was, when all before it are
//! done.
//!
//! What the containers share is the reference, which is loaded and checked before the worker
//! begins, and the list of the tags with their metrics: the worker writes down the tags it
//! meets, and [`EncFd::receive`], called in the order of the file, puts the metrics in.
//!
//! Should a worker have something to say all the same, its work is thrown away and the
//! container is encoded once more in the old way: that costs time and nothing else.

use super::{CRec, Container, EBlock, EncFd, Feature, RecFd, RefCtx, Res, name_len, small};
use crate::codecs::utils::find_byte;
use crate::log::{Errno, Log};
use crate::record::{BAM_FUNMAP, Bam1, cigar_type};
use crate::tpool::Ticket;

/// What is known about the reads of a container that is being filled.
#[derive(Debug, Clone, Default)]
pub struct Look {
    /// The encoder may have something to say about one of them.
    odd: bool,
    /// The last base one of them reaches (1-based).
    end: i64,
    /// One of them has no `MD` or no `NM` tag (looking for one leaves `ENOENT` in `errno`).
    no_md: bool,
    no_nm: bool,
    /// There may be no making a reference from the reads (`cram_generate_reference` fails, or
    /// what it makes ends too early for the reader).
    rough: bool,
    /// Of the slice being filled: its first position, the last one, the bases of its reads
    /// and an end none of them can push the reference beyond.
    from: i64,
    last: i64,
    bases: i64,
    reach: i64,
}

impl Look {
    /// For a container whose reference is made from its reads: `seen` of read `b`, the first
    /// of a slice or not.
    fn for_reference(&mut self, b: &Bam1, seen: &Seen, first: bool) {
        let (pos, len) = (b.core.pos, i64::from(b.core.l_qseq));
        if first {
            self.end_slice();
            (self.from, self.last, self.bases, self.reach) = (pos, pos, 0, pos);
        }
        self.rough |= seen.rough || pos < self.last.max(0);
        self.last = pos;
        self.bases += len;
        self.reach = self.reach.max(seen.end + len + 1);
    }

    /// C gives up below one base in a hundred places, and beyond some 59 million places.
    fn end_slice(&mut self) {
        let span = self.reach - self.from;
        self.rough |= span > 50_000_000 || self.bases * 50 < span;
    }
}

/// What [`plain`] finds out about a read.
struct Seen {
    /// Its last base on the contig (1-based).
    end: i64,
    md: bool,
    nm: bool,
    /// Nothing to make a reference from: it ends in a deletion, its `MD` has a number larger
    /// than the read, or it is unmapped and has a CIGAR.
    rough: bool,
}

/// A container as it was before it was encoded, without its records, and what
/// `container_reference` found for it.
#[derive(Debug)]
pub struct Before {
    pub c: Container,
    pub refs: (i32, bool),
}

/// What [`EncFd::send`] did.
#[derive(Debug)]
pub enum Sent {
    Away(Ticket<Encoded>),
    /// It is one for the main thread.
    Back(Box<(Container, Box<Before>)>),
}

/// The work of a worker.
#[derive(Debug)]
pub struct Encoded {
    c: Container,
    /// The container as it was when it was sent away, without its records.
    sent: Container,
    before: Box<Before>,
    met: Vec<u32>,
    last_ri_count: i32,
    /// Done, and nothing said.
    fine: bool,
}

/// What [`plain`] needs to remember between two reads: the last read group that was found.
#[derive(Debug, Default)]
pub struct LastGroup(Vec<u8>);

/// What there is to know about `b`, or `None` when the encoder may have something to say about
/// it. `group` finds a read group in the header.
fn plain(b: &Bam1, mut group: impl FnMut(&[u8]) -> bool) -> Option<Seen> {
    const FAR: i64 = i32::MAX as i64;
    let (core, d) = (&b.core, &b.data);
    let on_file = |p: i64| (-1..FAR).contains(&p);
    if core.l_qseq < 0
        || !on_file(core.pos)
        || !on_file(core.mpos)
        || i32::try_from(core.isize).is_err()
        || b.aux_offset() > d.len()
        || name_len(b) != b.qname().len() + 1
    {
        return None;
    }
    let mut end = core.pos + 1;
    let mut rough = core.flag & BAM_FUNMAP != 0 && core.n_cigar != 0;
    if core.flag & BAM_FUNMAP == 0 {
        if core.tid < 0 || core.pos < 0 {
            return None;
        }
        let (mut bases, mut to) = (0i64, core.pos);
        for op in b.cigar_ops() {
            let (kind, len) = (op & 0xf, i64::from(op >> 4));
            if kind > 8 {
                return None;
            }
            let uses = cigar_type(kind);
            bases += if uses & 1 != 0 { len } else { 0 };
            if uses & 2 != 0 {
                to += len;
                rough = uses & 1 == 0;
            }
        }
        if to >= FAR || (core.l_qseq != 0 && bases != i64::from(core.l_qseq)) {
            return None;
        }
        end = end.max(to);
    }
    let (mut md, mut nm, mut groups) = (false, false, 0);
    let mut a = &d[b.aux_offset()..];
    while !a.is_empty() {
        let &[t0, t1, ty, ..] = a else {
            return None;
        };
        if t0 == 0 || t1 == 0 || a.len() < 4 {
            return None;
        }
        let v = &a[3..];
        let n = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => {
                let n = find_byte(v, 0)?;
                if find_byte(&v[..n], b'\t').is_some() {
                    return None;
                }
                n + 1
            }
            b'B' => {
                let &[sub, n0, n1, n2, n3, ..] = v else {
                    return None;
                };
                let one = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                let n = u64::from(u32::from_le_bytes([n0, n1, n2, n3])) * one + 5;
                usize::try_from(n).ok().filter(|_| n <= FAR as u64)?
            }
            _ => return None,
        };
        if n > v.len() {
            return None;
        }
        match [t0, t1] {
            [b'M', b'D'] => {
                md = true;
                rough |= !small_numbers(&v[..n], core.l_qseq);
            }
            [b'N', b'M'] if !matches!(ty, b'c' | b'C' | b's' | b'S' | b'i' | b'I') => return None,
            [b'N', b'M'] => nm = true,
            [b'R', b'G'] if ty == b'Z' => {
                groups += 1;
                if groups > 1 || !group(&v[..n - 1]) {
                    return None;
                }
            }
            _ => {}
        }
        a = &v[n..];
    }
    Some(Seen { end, md, nm, rough })
}

/// Is no number in `md` larger than `most`?
fn small_numbers(md: &[u8], most: i32) -> bool {
    let mut n = 0i64;
    md.iter().all(|&c| {
        n = if c.is_ascii_digit() {
            n * 10 + i64::from(c - b'0')
        } else {
            0
        };
        n <= i64::from(most)
    })
}

impl RecFd {
    /// `cram_encode_container` for a container [`EncFd::send`] lets go, but for the
    /// compressing. `length`: its contig's, for a reference made here.
    fn encode_plain(
        &mut self,
        c: &mut Container,
        refs: (i32, bool),
        length: i64,
        log: &mut Log<'_>,
    ) -> Res {
        let mut slices = std::mem::take(&mut c.slices);
        let bams = std::mem::take(&mut c.bams);
        let mut rc = RefCtx {
            data: c.ref_data.clone(),
            ref_start: c.ref_start,
            ref_end: c.ref_end,
        };
        let res = (|| {
            let mut todo = &bams[..];
            for s in &mut slices {
                if todo.is_empty() {
                    break;
                }
                let mut base = (i64::MAX, i64::MIN);
                self.begin_slice(c, s, todo, 0, log);
                if refs.0 == 2 {
                    rc = Self::build_reference(c, s, todo, length, log)?.ok_or(())?;
                }
                let n = todo.len().min(s.hdr.num_records.max(0) as usize);
                for (i, b) in todo[..n].iter().enumerate() {
                    self.read(c, s, i, b, &rc, refs, &mut base, log)?;
                }
                s.hdr.num_records = n as i32;
                self.end_slice(c, s, &todo[..n], base);
                todo = &todo[n..];
            }
            if todo.is_empty() { Ok(()) } else { Err(()) }
        })();
        (c.slices, c.bams) = (slices, bams);
        res?;
        self.begin_blocks(c, log)?;
        for i in 0..c.curr_slice as usize {
            self.encode_slice(c, i, refs.0, log)?;
            c.slices[i].hdr_block = Some(self.encode_slice_header(&c.slices[i], log)?);
        }
        self.end_blocks(c, refs.0, log)
    }
}

impl EncFd {
    /// Looks at read `b`, the next of container `c`.
    pub fn look(&mut self, c: &mut Container, b: &Bam1) {
        if c.look.odd || self.pool.is_none() {
            return;
        }
        self.learn_groups();
        let (rec, last) = (&self.rec, &mut self.last_group.0);
        let known = |g: &[u8]| {
            if g != &last[..] {
                if rec.group(g) < 0 {
                    return false;
                }
                last.clear();
                last.extend_from_slice(g);
            }
            true
        };
        match plain(b, known) {
            Some(seen) => {
                let l = &mut c.look;
                l.end = l.end.max(seen.end);
                l.no_md |= !seen.md;
                l.no_nm |= !seen.nm;
                if c.embed_ref == 2 {
                    l.for_reference(b, &seen, c.curr_rec == 0);
                }
            }
            None => c.look.odd = true,
        }
    }

    /// Could the workers encode this container?
    pub fn can_send(&self, c: &Container) -> bool {
        !c.look.odd
            && !c.multi_seq
            && self.multi_seq != 1
            && c.refs_used.is_none()
            && matches!(c.embed_ref, -1 | 0 | 2)
            && self.no_ref_counter == 0
            && self.lossy_names == 0
            && c.curr_c_rec > 0
            && c.bams.len() == c.curr_c_rec as usize
    }

    /// Gives container `c` to the workers, if its reference allows it.
    pub fn send(&mut self, mut c: Container, log: &mut Log<'_>) -> Result<Sent, ()> {
        let Some(pool) = self.pool.clone() else {
            return Err(());
        };
        self.learn_groups();
        c.look.end_slice();
        let bams = std::mem::take(&mut c.bams);
        let before = c.clone();
        c.bams = bams;
        let refs = self.container_reference(&mut c, log)?;
        let before = Box::new(Before { c: before, refs });
        // (a container whose reads were not seen as those of one with embed_ref=2)
        let rough = refs.0 == 2 && (before.c.embed_ref != 2 || c.look.rough);
        // so that `unreadable` finds nothing
        let lengths = self.reader_lengths(c.ref_id, c.ref_end, refs.0);
        let fits = refs.1 || c.ref_id < 0 || (lengths.0 == lengths.1 && c.look.end <= lengths.0);
        if refs.0 == 1 || rough || !fits {
            return Ok(Sent::Back(Box::new((c, before))));
        }
        if c.ref_id >= 0 && !c.ref_free {
            // the end of `cram_encode_container`; the worker holds the bases themselves
            self.ref_decr(c.ref_id);
        }
        let length = self.contig_length(c.ref_id);
        let left = (c.look.no_md || (refs.0 == 2 && c.look.no_nm)).then_some(Errno::NoEnt);
        if let Some(e) = left {
            self.set_errno(e);
        }
        let mut rec = RecFd {
            met: Some(Vec::new()),
            errno: None,
            errno_changed: false,
            ..self.rec.clone()
        };
        let bams = std::mem::take(&mut c.bams);
        let sent = c.clone();
        c.bams = bams;
        Ok(Sent::Away(pool.submit(move || {
            let mut said = Vec::new();
            let done = rec.encode_plain(&mut c, refs, length, &mut Log::new(&mut said));
            let sound = done.is_ok() && EncFd::unreadable(&c, |_, _| lengths).is_none();
            let fine = sound && said.is_empty() && rec.errno == left;
            for s in &mut c.slices {
                // in the blocks by now
                (s.crecs, s.features) = (Vec::<CRec>::new(), Vec::<Feature>::new());
                let blocks = s.raw.iter_mut().flat_map(|r| r.blocks.iter_mut().flatten());
                blocks
                    .filter(|b| b.uncomp_size != 0)
                    .for_each(EBlock::share);
            }
            if fine {
                c.bams = small(std::mem::take(&mut c.bams));
            }
            Encoded {
                c,
                sent,
                before,
                met: rec.met.take().unwrap_or_default(),
                last_ri_count: rec.last_ri_count,
                fine,
            }
        })))
    }

    /// Takes a container back from the worker, all before it being back: ready for
    /// [`EncFd::hand_out`], or (`Err`) as it was, to be encoded here.
    pub fn receive(&mut self, done: Encoded) -> Result<Container, Box<(Container, Box<Before>)>> {
        #[cfg(test)]
        watch::TAKEN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        debug_assert!(done.fine, "a container the workers should not have got");
        #[cfg(test)]
        let done = Encoded {
            fine: !watch::doubt(),
            ..done
        };
        let mut c = done.c;
        let bams = std::mem::take(&mut c.bams);
        if !done.fine {
            let c = Container { bams, ..done.sent };
            if c.ref_id >= 0 && !c.ref_free {
                self.ref_incr(c.ref_id);
            }
            return Err(Box::new((c, done.before)));
        }
        self.keep(bams);
        self.last_ri_count = done.last_ri_count;
        // in the order the main thread would have met them; a full table is no metrics
        let at: Vec<Option<usize>> = (done.met.iter())
            .map(|&key| self.metrics_of(key).unwrap_or(None))
            .collect();
        for raw in c.slices.iter_mut().filter_map(|s| s.raw.as_mut()) {
            for m in &mut raw.aux_m {
                *m = m.and_then(|i| at[i]);
            }
        }
        Ok(c)
    }
}

/// For the tests: how many containers came back, and a way not to trust them.
#[cfg(test)]
pub mod watch {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

    pub static TAKEN: AtomicUsize = AtomicUsize::new(0);
    pub static DOUBT: AtomicBool = AtomicBool::new(false);

    /// With `DOUBT` every third container is encoded once more, by the main thread.
    pub fn doubt() -> bool {
        DOUBT.load(Ordering::Relaxed) && TAKEN.load(Ordering::Relaxed).is_multiple_of(3)
    }
}
