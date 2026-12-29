//! `cram_to_bam`, and the reads of a whole slice made by the worker that decoded it.
//!
//! With `-@` the reader's thread is what a CRAM file waits for: it hands out the reads one
//! by one, whatever the number of workers. So it does as little as possible for each: the
//! worker that has decoded a slice also makes the BAM records of it, all in one buffer
//! ([`Built`]), and the reader copies them out. A slice of which one read cannot be made, or
//! not without a word, is left to the reader as it is.
//!
//! What a slice held is let go by a worker too: the reader puts it on a [`Pile`], and the
//! next worker that begins a slice takes it from there, and its buffer for the new reads.
use super::codecs::SliceBlocks;
use super::decode::{self, Slice};
use super::tobam;
use crate::header::{Hrecs, SamHdr};
use crate::log::Log;
use crate::record::{Bam1, Core, SetAln, bam_set1};
use crate::room;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

/// D4: a record pointing outside the data its slice decoded.
fn refuse_buffer(log: &mut Log<'_>) -> i32 {
    log.error(
        "cram_to_bam",
        "CRAM record points outside its slice's data (htslib 1.25 reads outside its buffer \
         here); refused",
    );
    -1
}

/// `cram_to_bam` of the record `rec` of `s`: its `l_data`, or < 0. `rf` is what the reader
/// wants (`required_fields`), `prefix` what the names that are not in the file begin with,
/// `group` gives the names of the `nrg` read groups. The first `from` bytes of `bam.data`
/// stay as they are: the data of the records before this one.
#[allow(clippy::too_many_arguments)]
pub(super) fn to_bam<'g>(
    s: &Slice,
    rec: usize,
    rf: i32,
    prefix: &[u8],
    (nrg, group): (i32, impl Fn(usize) -> Option<&'g [u8]>),
    from: usize,
    bam: &mut Bam1,
    log: &mut Log<'_>,
) -> i32 {
    let cr = &s.crecs[rec];
    let mut made: Vec<u8>;
    let name: &[u8];
    if rf & decode::SAM_QNAME != 0 {
        if cr.name_len != 0 {
            name = &s.source(cr.name_src, &s.names)[cr.name..cr.name + cr.name_len as usize];
        } else {
            let ml = cr.mate_line;
            let mate = usize::try_from(ml)
                .ok()
                .filter(|&m| m < s.max_rec)
                .map(|m| &s.crecs[m]);
            if let Some(m) = mate.filter(|m| m.name_len > 0) {
                if m.name_len > 254 {
                    log.error("cram_to_bam", "Mate name too long");
                    return -1;
                }
                name = &s.source(m.name_src, &s.names)[m.name..m.name + m.name_len as usize];
            } else {
                let n = prefix.len().min(254 - 21);
                made = prefix[..n].to_vec();
                made.push(b':');
                let k = if ml >= 0 && (ml as usize) < rec {
                    i64::from(ml)
                } else {
                    rec as i64
                };
                let v = s.hdr.record_counter.wrapping_add(k).wrapping_add(1) as u64;
                made.extend_from_slice(v.to_string().as_bytes());
                name = &made;
            }
        }
    } else {
        name = b"?";
    }
    if cr.rg < -1 || cr.rg >= nrg {
        return -1;
    }
    let rg_name: Option<&[u8]> = if cr.rg == -1 {
        None
    } else {
        group(cr.rg as usize)
    };
    let mut len = cr.len.max(0) as usize;
    let no_bases = rf & (decode::SAM_SEQ | decode::SAM_QUAL) == 0;
    let seq: &[u8] = if no_bases {
        len = 0;
        b""
    } else {
        match s.seqs.get(cr.seq..cr.seq + len) {
            Some(x) => x,
            None => return refuse_buffer(log),
        }
    };
    let qual: Option<&[u8]> = if rf & decode::SAM_QUAL != 0 {
        match s.source(cr.qual_src, &s.quals).get(cr.qual..cr.qual + len) {
            Some(x) => Some(x),
            None => return refuse_buffer(log),
        }
    } else {
        None
    };
    let Some(cigar) = s.cigar.get(cr.cigar..cr.cigar + cr.ncigar as usize) else {
        return refuse_buffer(log);
    };
    let aln = SetAln {
        flag: cr.flags as u16,
        tid: cr.ref_id,
        pos: cr.apos - 1,
        mapq: cr.mqual as u8,
        cigar,
        mtid: cr.mate_ref_id,
        mpos: cr.mate_pos - 1,
        isize: cr.tlen,
    };
    let aux_size = cr.aux_size.max(0) as usize;
    let aux = if aux_size == 0 {
        Some(&b""[..])
    } else {
        s.aux.get(cr.aux..cr.aux + aux_size)
    };
    let quick = (from == 0 || cr.has_cg == 0)
        && aux.is_some_and(|a| tobam::set_record(bam, from, name, &aln, seq, qual, a, rg_name));
    if !quick && from > 0 {
        // a rare one: made alone, then put behind the others
        let mut one = Bam1::default();
        let r = to_bam(s, rec, rf, prefix, (nrg, group), 0, &mut one, log);
        bam.data.truncate(from);
        if r < 0 || !room::grow(&mut bam.data, one.data.len()) {
            return -1;
        }
        bam.core = one.core;
        bam.data.extend_from_slice(&one.data);
        return r;
    }
    if !quick {
        let rg_len = rg_name.map_or(0, |n| n.len() + 4);
        if bam_set1(bam, name, &aln, seq, qual, aux_size + rg_len, log).is_err() {
            return -1;
        }
        let Some(aux) = aux else {
            return refuse_buffer(log);
        };
        bam.data.extend_from_slice(aux);
        if let Some(n) = rg_name {
            bam.data.extend_from_slice(b"RGZ");
            bam.data.extend_from_slice(n);
            bam.data.push(0);
        }
    }
    if cr.has_cg != 0 && bam.tag2cigar(true, true, log) < 0 {
        return -1;
    }
    i32::try_from(bam.data.len() - from).unwrap_or(i32::MAX)
}

/// What the reads of a slice take from outside it, as the reader had it when the slice was
/// handed out.
pub(super) struct Names {
    prefix: Vec<u8>,
    groups: Vec<Vec<u8>>,
}

fn groups(hdr: &SamHdr) -> impl Iterator<Item = &[u8]> {
    let h = hdr.hrecs.as_ref();
    let n = h.map_or(0, Hrecs::nrg);
    (0..n).map(move |i| h.and_then(|h| h.rg_name(i)).unwrap_or(b""))
}

impl Names {
    /// `old`, or new ones when the reader's have changed since.
    pub(super) fn now(old: &mut Option<Arc<Self>>, prefix: &[u8], hdr: &SamHdr) -> Arc<Self> {
        if let Some(o) = old
            && o.prefix == prefix
            && o.groups.iter().map(Vec::as_slice).eq(groups(hdr))
        {
            return Arc::clone(o);
        }
        let new = Arc::new(Self {
            prefix: prefix.to_vec(),
            groups: groups(hdr).map(<[u8]>::to_vec).collect(),
        });
        *old = Some(Arc::clone(&new));
        new
    }
}

/// More bytes than this are not made ahead (a slice of 10,000 short reads has 4 MB).
const MOST: usize = 64 << 20;
/// A larger buffer is not kept for the next slice.
const KEEP: usize = 16 << 20;

/// The reads of a slice, as [`to_bam`] makes them.
#[derive(Default)]
pub(super) struct Built {
    /// The fixed fields of each, and where its data end.
    reads: Vec<(Core, usize)>,
    data: Vec<u8>,
    /// The content ids of the blocks that were made use of.
    pub(super) wanted: Vec<i32>,
    /// The bytes the slice was read from, for the next one to be read into.
    pub(super) raw: Vec<u8>,
    /// The buffers the slice was decoded into, for the next one: they are empty.
    seqs: Vec<u8>,
    quals: Vec<u8>,
    names: Vec<u8>,
    aux: Vec<u8>,
    cigar: Vec<u32>,
}

/// `v` without what is in it; a very large one is let go.
fn emptied<T>(v: &mut Vec<T>) -> Vec<T> {
    let mut v = std::mem::take(v);
    v.clear();
    if v.capacity() * size_of::<T>() > KEEP {
        return Vec::new();
    }
    v
}

impl Built {
    /// Gives `s`, which is not decoded yet, the buffers of an earlier slice.
    pub(super) fn lend(&mut self, s: &mut Slice) {
        s.seqs = std::mem::take(&mut self.seqs);
        s.quals = std::mem::take(&mut self.quals);
        s.names = std::mem::take(&mut self.names);
        s.aux = std::mem::take(&mut self.aux);
        s.cigar = std::mem::take(&mut self.cigar);
    }

    /// All the reads of `s`, which is then without what they were made from. `None` when
    /// one could not be made or there is something to say: `s` is as before.
    pub(super) fn of(s: &mut Slice, rf: i32, names: &Names, spare: Self) -> Option<Self> {
        let mut o = spare;
        o.reads.clear();
        o.data.clear();
        if !room::grow(&mut o.reads, s.max_rec) {
            return None;
        }
        let mut said = Vec::new();
        let mut log = Log::new(&mut said);
        log.verbose = i32::MAX;
        let nrg = names.groups.len() as i32;
        // all of them in the data of one
        let mut b = Bam1 {
            data: std::mem::take(&mut o.data),
            ..Bam1::default()
        };
        for rec in 0..s.max_rec {
            let group = |i: usize| names.groups.get(i).map(Vec::as_slice);
            let from = b.data.len();
            let r = to_bam(
                s,
                rec,
                rf,
                &names.prefix,
                (nrg, group),
                from,
                &mut b,
                &mut log,
            );
            if r < 0 || b.data.len() > MOST {
                return None;
            }
            o.reads.push((b.core, b.data.len()));
        }
        if !said.is_empty() {
            return None;
        }
        o.data = b.data;
        let used = s.sb.blocks.iter().filter(|b| b.early.was_used());
        o.wanted.clear();
        o.wanted.extend(used.map(|b| b.content_id));
        s.sb = SliceBlocks::new(Vec::new());
        (o.seqs, o.quals) = (emptied(&mut s.seqs), emptied(&mut s.quals));
        (o.names, o.aux) = (emptied(&mut s.names), emptied(&mut s.aux));
        o.cigar = emptied(&mut s.cigar);
        Some(o)
    }

    /// The read `rec` in `bam`; what [`to_bam`] returns.
    #[inline]
    pub(super) fn give(&self, rec: usize, bam: &mut Bam1) -> i32 {
        let from = rec.checked_sub(1).map_or(0, |p| self.reads[p].1);
        let (core, end) = &self.reads[rec];
        bam.core = *core;
        bam.data.clear();
        bam.data.extend_from_slice(&self.data[from..*end]);
        i32::try_from(bam.data.len()).unwrap_or(i32::MAX)
    }
}

/// Slices the reader is done with, and what is left of them.
#[derive(Clone, Default)]
pub(super) struct Pile(Arc<Mutex<Used>>);

#[derive(Default)]
struct Used {
    slices: Vec<Slice>,
    raw: Vec<Vec<u8>>,
}

impl Pile {
    fn used(&self) -> MutexGuard<'_, Used> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// More slices than workers on the pile are not worth their memory.
    pub(super) fn put(&self, mut s: Slice, workers: usize) {
        let raw = s.built.as_mut().map(|b| std::mem::take(&mut b.raw));
        let mut g = self.used();
        if let Some(r) = raw
            && r.capacity() <= KEEP
            && g.raw.len() < 2
        {
            g.raw.push(r);
        }
        if g.slices.len() < workers {
            g.slices.push(s);
        }
    }

    /// Lets one slice go, but for its buffers.
    pub(super) fn spare(&self) -> Built {
        let s = self.used().slices.pop();
        let b = s.and_then(|mut s| s.built.take());
        b.filter(|b| b.data.capacity() <= KEEP).unwrap_or_default()
    }

    /// A buffer for the bytes of a slice.
    pub(super) fn bytes(&self) -> Vec<u8> {
        let mut b = self.used().raw.pop().unwrap_or_default();
        b.clear();
        b
    }
}
