//! `samtools rmdup` (bam_rmdup.c and bam_rmdupse.c, the whole files): duplicates of a
//! coordinate-sorted input removed, pairs by (position, insert size) per library, single
//! reads (`-s`, `-S`) by their 5' end per strand and library.
//!
//! * The library table is C's khash (`KHASH_MAP_INIT_STR`): its bucket order decides the
//!   order of the statistics lines. The other tables (best per position, names to delete)
//!   are only asked for membership or cleared, so standard maps stand for them.
//! * `-s` keeps C's queue as C has it: a `klist` whose nodes come from a memory pool and
//!   go back to it when written, while the hash of the best reads may still name them. A
//!   duplicate found through such a name is compared with whatever the node holds, as in
//!   C; when the node holds another read again, C would mark or overwrite that read and so
//!   lose it with exit status 0: the port refuses there (proposed ledger D17).
//! * Pairs: the best read of a position is freed when the next position starts, but the
//!   hash keeps its name; a later read with the same key (an input not sorted by position,
//!   or keys that collide in their 32-bit halves) makes C use freed memory: refused (D4).
//! * An output that is the input is refused before it is opened (ledger D17 (f)).
//! * `--output-fmt` and `--write-index` are accepted as in C (the index is never written).
use crate::Io;
use crate::cmd::bam_sort::{Cx, add_pg_line, out_fmt_of, stringify_argv};
use crate::cmd::sam_open_in;
use crate::cmd::view::sam_open_mode;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::khash::KhStr;
use opaqs_hts::log::Errno;
use opaqs_hts::record::{BAM_FMUNMAP, BAM_FPAIRED, BAM_FREVERSE, BAM_FUNMAP, Bam1};
use opaqs_hts::samout::{OpenOutError, SamOut};
use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::io::Write;

/// `BUFFER_SIZE`.
const BUFFER_SIZE: usize = 0x40000;
/// `QUEUE_CLEAR_SIZE`, `MAX_POS`.
const QUEUE_CLEAR_SIZE: usize = 0x10_0000;
const MAX_POS: i32 = 0x7fff_ffff;

/// `QUEUE_CLEAR_SIZE` as the queue uses it: the unit tests set a small one, so that the
/// pool-reuse cases (checked against the reference with two million reads,
/// a script) run with a few.
#[cfg(not(test))]
fn queue_clear_size() -> usize {
    QUEUE_CLEAR_SIZE
}

#[cfg(test)]
thread_local! {
    static CLEAR_SIZE: std::cell::Cell<usize> = const { std::cell::Cell::new(QUEUE_CLEAR_SIZE) };
}

#[cfg(test)]
fn queue_clear_size() -> usize {
    CLEAR_SIZE.with(std::cell::Cell::get)
}

fn rmdup_usage(fp: &mut dyn Write) -> i32 {
    let _ = fp.write_all(
        b"\n\
Usage:  samtools rmdup [-sS] <input.srt.bam> <output.bam>\n\n\
Option: -s    rmdup for SE reads\n\
\x20       -S    treat PE reads as SE in rmdup (force -s)\n\
\x20       --no-PG\n\
\x20             do not add a PG line\n",
    );
    sam_global_opt_help(fp, "-....--.");
    1
}

/// `sum_qual(b)` (an `int` sum, wrapping as x86 does).
fn sum_qual(b: &Bam1) -> i32 {
    let qo = b.qual_offset();
    let n = usize::try_from(b.core.l_qseq).unwrap_or(0);
    b.data[qo..qo + n]
        .iter()
        .fold(0i32, |s, &q| s.wrapping_add(i32::from(q)))
}

/// `bam_get_library(hdr, b)` with the `errno` its `bam_aux_get` leaves.
fn library(cx: &mut Cx<'_, '_, '_>, h: &mut SamHdr, b: &Bam1) -> Option<Vec<u8>> {
    let miss = std::cell::Cell::new(None);
    let r = opaqs_hts::expr::bam_get_library_miss(h, b, true, &miss, &mut cx.log);
    if let Some(e) = miss.get() {
        cx.errno = Some(e);
    }
    r
}

/// The library table: C's khash, the values in a vector.
struct Libs<T> {
    h: KhStr<usize>,
    v: Vec<T>,
}

impl<T> Libs<T> {
    fn new() -> Self {
        Self {
            h: KhStr::new(),
            v: Vec::new(),
        }
    }

    /// `get_aux(aux, lib)`: the index of the library's entry, made when it is new.
    fn get(&mut self, lib: &[u8], new: impl FnOnce() -> T) -> usize {
        let k = self.h.get_key(&lib.to_vec());
        if k != self.h.end() {
            return *self.h.val(k);
        }
        let (k, _) = self.h.put_key(lib.to_vec()).expect("khash put");
        let i = self.v.len();
        self.v.push(new());
        *self.h.val_mut(k) = i;
        i
    }

    /// The entries in bucket order (`kh_begin` .. `kh_end`).
    fn in_order(&self) -> Vec<(Vec<u8>, usize)> {
        (0..self.h.end())
            .filter(|&k| self.h.exist(k))
            .map(|k| (self.h.key_ref(k).clone(), *self.h.val(k)))
            .collect()
    }
}

// ------------------------------------------------------------------ pairs

/// `lib_aux_t` of bam_rmdup.c: the best read per key is a stack index and the dump round in
/// which it was made (a record of an earlier round has been freed).
#[derive(Default)]
struct PeAux {
    n_checked: u64,
    n_removed: u64,
    best: HashMap<u64, (usize, u64)>,
}

/// The refusal of a key whose best read C has freed already.
fn freed(b: &Bam1) -> Vec<u8> {
    let mut m = b"[bam_rmdup_core] ERROR: read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(
        b"' has the key of a read already written (the input is not sorted by position, or \
          two keys collide); samtools 1.25 uses that read's freed memory here; refused\n",
    );
    m
}

/// `dump_best(stack, out, hdr)`: -1 on a write failure.
fn dump_best(
    cx: &mut Cx<'_, '_, '_>,
    stack: &mut Vec<Bam1>,
    round: &mut u64,
    out: &mut SamOut<'_>,
    h: &SamHdr,
) -> Result<(), Option<Errno>> {
    let r = (|| {
        for b in stack.iter() {
            out.write1(h, b, &mut cx.log)?;
        }
        Ok(())
    })();
    stack.clear();
    *round += 1;
    r
}

/// `bam_rmdup_core`: 0, or 1 on failure.
fn bam_rmdup_core(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    out: &mut SamOut<'_>,
) -> i32 {
    let mut libs: Libs<PeAux> = Libs::new();
    let mut del_set: HashSet<Vec<u8>> = HashSet::new();
    let mut stack: Vec<Bam1> = Vec::new();
    let mut round: u64 = 0;
    let (mut last_tid, mut last_pos): (i32, i32) = (-1, -1);
    let mut b = Bam1::default();
    let write_fail = |cx: &mut Cx<'_, '_, '_>, e: Option<Errno>| {
        let e = e.or(cx.errno);
        cx.perr_errno("rmdup", b"failed to write record", e);
        1
    };
    let r = loop {
        let r = inp.read1(h, &mut b, &mut cx.log);
        cx.note_read(inp);
        if r < 0 {
            break r;
        }
        let c = b.core;
        if c.tid != last_tid || i64::from(last_pos) != c.pos {
            if let Err(e) = dump_best(cx, &mut stack, &mut round, out, h) {
                return write_fail(cx, e);
            }
            // clear_best(aux, BUFFER_SIZE)
            for a in &mut libs.v {
                if a.best.len() >= BUFFER_SIZE {
                    a.best.clear();
                }
            }
            if c.tid != last_tid {
                for a in &mut libs.v {
                    a.best.clear();
                }
                if !del_set.is_empty() {
                    cx.eprint(
                        format!("[bam_rmdup_core] {} unmatched pairs\n", del_set.len()).as_bytes(),
                    );
                    del_set.clear();
                }
                if c.tid == -1 {
                    // append the unmapped reads
                    if let Err(e) = out.write1(h, &b, &mut cx.log) {
                        return write_fail(cx, e);
                    }
                    let r = loop {
                        let r = inp.read1(h, &mut b, &mut cx.log);
                        cx.note_read(inp);
                        if r < 0 {
                            break r;
                        }
                        if let Err(e) = out.write1(h, &b, &mut cx.log) {
                            return write_fail(cx, e);
                        }
                    };
                    break r;
                }
                last_tid = c.tid;
                let mut m = b"[bam_rmdup_core] processing reference ".to_vec();
                m.extend_from_slice(h.tid2name(c.tid).unwrap_or(b"(null)"));
                m.extend_from_slice(b"...\n");
                cx.eprint(&m);
            }
        }
        if c.flag & BAM_FPAIRED == 0
            || c.flag & (BAM_FUNMAP | BAM_FMUNMAP) != 0
            || (c.mtid >= 0 && c.tid != c.mtid)
        {
            if let Err(e) = out.write1(h, &b, &mut cx.log) {
                return write_fail(cx, e);
            }
        } else if c.isize > 0 {
            // paired, head
            let key = ((c.pos as u64) << 32) | (c.isize as u64);
            let lib = library(cx, h, &b).unwrap_or_else(|| b"\t".to_vec());
            let qi = libs.get(&lib, PeAux::default);
            let q = &mut libs.v[qi];
            q.n_checked += 1;
            if let Some(&(si, rd)) = q.best.get(&key) {
                // found in the best hash
                if rd != round {
                    cx.eprint(&freed(&b));
                    return 1;
                }
                q.n_removed += 1;
                let p = &mut stack[si];
                let present = if sum_qual(p) < sum_qual(&b) {
                    // the current alignment is better: p will be removed, replaced by b
                    let ok = del_set.insert(p.qname().to_vec());
                    *p = b.clone();
                    !ok
                } else {
                    // b will be removed
                    !del_set.insert(b.qname().to_vec())
                };
                if present {
                    let mut m = b"[bam_rmdup_core] inconsistent BAM file for pair '".to_vec();
                    m.extend_from_slice(b.qname());
                    m.extend_from_slice(b"'. Continue anyway.\n");
                    cx.eprint(&m);
                }
            } else {
                // not found
                q.best.insert(key, (stack.len(), round));
                stack.push(b.clone());
            }
        } else {
            // paired, tail
            if !del_set.remove(b.qname())
                && let Err(e) = out.write1(h, &b, &mut cx.log)
            {
                return write_fail(cx, e);
            }
        }
        last_pos = c.pos as i32;
    };
    if r < -1 {
        cx.eprint(b"[bam_rmdup_core] failed to read input file\n");
        return 1;
    }
    for (name, i) in libs.in_order() {
        if let Err(e) = dump_best(cx, &mut stack, &mut round, out, h) {
            return write_fail(cx, e);
        }
        let q = &libs.v[i];
        let mut m = format!(
            "[bam_rmdup_core] {} / {} = {:.4} in library '",
            q.n_removed,
            q.n_checked,
            q.n_removed as f64 / q.n_checked as f64
        )
        .into_bytes();
        m.extend_from_slice(&name);
        m.extend_from_slice(b"'\n");
        cx.eprint(&m);
    }
    0
}

// ------------------------------------------------------------------ single reads

/// `elem_t`: `endpos` is an `int`, `score` a 31-bit field.
#[derive(Default, Clone)]
struct Elem {
    endpos: i32,
    score: u32,
    discarded: bool,
    b: Bam1,
}

/// A `klist` node and its data slot.
#[derive(Default)]
struct Node {
    data: Elem,
    next: Option<usize>,
    /// How often the slot was filled by `push_queue`: a name in the best hash is valid
    /// while this is what it was when the name was taken and the node is in the queue.
    filled: u64,
    live: bool,
}

/// `klist_t(q)` with its memory pool (`kmp`): nodes are never freed, only handed back.
struct Queue {
    nodes: Vec<Node>,
    pool: Vec<usize>,
    head: usize,
    tail: usize,
    size: usize,
}

impl Queue {
    /// `kl_init`.
    fn new() -> Self {
        let mut q = Self {
            nodes: Vec::new(),
            pool: Vec::new(),
            head: 0,
            tail: 0,
            size: 0,
        };
        let n = q.alloc();
        q.head = n;
        q.tail = n;
        q
    }

    /// `kmp_alloc`: the last node handed back, else a new zeroed one.
    fn alloc(&mut self) -> usize {
        if let Some(n) = self.pool.pop() {
            n
        } else {
            self.nodes.push(Node::default());
            self.nodes.len() - 1
        }
    }

    /// `push_queue(queue, b, endpos, score)`: the node whose slot now holds `b` (`kl_pushp`
    /// fills the old tail; the new node becomes the tail).
    fn push(&mut self, b: &Bam1, endpos: i32, score: i32) -> (usize, u64) {
        let p = self.alloc();
        let q = self.tail;
        self.nodes[p].next = None;
        self.nodes[q].next = Some(p);
        self.tail = p;
        self.size += 1;
        let n = &mut self.nodes[q];
        n.data.discarded = false;
        n.data.endpos = endpos;
        n.data.score = (score as u32) & 0x7fff_ffff;
        n.data.b.clone_from(b);
        n.filled += 1;
        n.live = true;
        (q, n.filled)
    }

    /// `kl_shift(q, queue, 0)`.
    fn shift(&mut self) {
        let p = self.head;
        self.head = self.nodes[p].next.expect("a next node");
        self.size -= 1;
        self.nodes[p].live = false;
        self.pool.push(p);
    }
}

/// `lib_aux_t` of bam_rmdupse.c: the best per key and strand, as (node, fill count).
#[derive(Default)]
struct SeAux {
    n_checked: u64,
    n_removed: u64,
    left: HashMap<u32, (usize, u64)>,
    rght: HashMap<u32, (usize, u64)>,
}

/// `clear_besthash(h, pos)`: drop the entries whose node's `endpos` is at most `pos`.
fn clear_besthash(q: &Queue, h: &mut HashMap<u32, (usize, u64)>, pos: i32) {
    h.retain(|_, (n, _)| q.nodes[*n].data.endpos > pos);
}

/// `dump_alignment(out, hdr, queue, pos, h)`.
fn dump_alignment(
    cx: &mut Cx<'_, '_, '_>,
    out: &mut SamOut<'_>,
    h: &SamHdr,
    queue: &mut Queue,
    pos: i32,
    libs: &mut Libs<SeAux>,
) -> Result<(), Option<Errno>> {
    if queue.size > queue_clear_size() || pos == MAX_POS {
        loop {
            if queue.head == queue.tail {
                break;
            }
            let q = &queue.nodes[queue.head].data;
            if q.discarded {
                queue.shift();
                continue;
            }
            if q.b.core.flag & BAM_FREVERSE != 0 && q.endpos > pos {
                break;
            }
            out.write1(h, &q.b, &mut cx.log)?;
            queue.shift();
        }
        for a in &mut libs.v {
            clear_besthash(queue, &mut a.left, pos);
            clear_besthash(queue, &mut a.rght, pos);
        }
    }
    Ok(())
}

/// The refusal of a name in the best hash whose node holds another read again.
fn reused(b: &Bam1) -> Vec<u8> {
    let mut m = b"[bam_rmdupse_core] ERROR: read '".to_vec();
    m.extend_from_slice(b.qname());
    m.extend_from_slice(
        b"' duplicates a read already written whose queue slot now holds another read; \
          samtools 1.25 would mark or overwrite that read and lose it; refused\n",
    );
    m
}

/// `bam_rmdupse_core`: 0, or 1 on failure.
fn bam_rmdupse_core(
    cx: &mut Cx<'_, '_, '_>,
    inp: &mut HtsFile<'_>,
    h: &mut SamHdr,
    out: &mut SamOut<'_>,
    force_se: bool,
) -> i32 {
    let mut libs: Libs<SeAux> = Libs::new();
    let mut queue = Queue::new();
    let mut last_tid: i32 = -2;
    let mut b = Bam1::default();
    let write_fail = |cx: &mut Cx<'_, '_, '_>, e: Option<Errno>| {
        let e = e.or(cx.errno);
        cx.perr_errno("rmdup", b"failed to write record", e);
        1
    };
    let r = loop {
        let r = inp.read1(h, &mut b, &mut cx.log);
        cx.note_read(inp);
        if r < 0 {
            break r;
        }
        let c = b.core;
        let endpos = b.endpos() as i32;
        let score = sum_qual(&b);
        if last_tid != c.tid {
            if last_tid >= 0
                && let Err(e) = dump_alignment(cx, out, h, &mut queue, MAX_POS, &mut libs)
            {
                return write_fail(cx, e);
            }
            last_tid = c.tid;
        } else if let Err(e) = dump_alignment(cx, out, h, &mut queue, c.pos as i32, &mut libs) {
            return write_fail(cx, e);
        }
        if c.flag & BAM_FUNMAP != 0 || (c.flag & BAM_FPAIRED != 0 && !force_se) {
            queue.push(&b, endpos, score);
        } else {
            let lib = library(cx, h, &b).unwrap_or_else(|| b"\t".to_vec());
            let qi = libs.get(&lib, SeAux::default);
            let reverse = c.flag & BAM_FREVERSE != 0;
            let key: u32 = if reverse { endpos as u32 } else { c.pos as u32 };
            let q = &mut libs.v[qi];
            q.n_checked += 1;
            let hm = if reverse { &mut q.rght } else { &mut q.left };
            if let Some(&(n, filled)) = hm.get(&key) {
                // in the hash table
                q.n_removed += 1;
                let node = &queue.nodes[n];
                if node.live && node.filled != filled {
                    cx.eprint(&reused(&b));
                    return 1;
                }
                if (node.data.score as i32) < score {
                    if reverse {
                        // mark "discarded" and push the queue
                        queue.nodes[n].data.discarded = true;
                        let v = queue.push(&b, endpos, score);
                        let q = &mut libs.v[qi];
                        q.rght.insert(key, v);
                    } else {
                        // replace
                        let d = &mut queue.nodes[n].data;
                        d.score = (score as u32) & 0x7fff_ffff;
                        d.endpos = endpos;
                        d.b.clone_from(&b);
                    }
                } // otherwise, discard the alignment
            } else {
                let v = queue.push(&b, endpos, score);
                let q = &mut libs.v[qi];
                if reverse {
                    q.rght.insert(key, v);
                } else {
                    q.left.insert(key, v);
                }
            }
        }
    };
    if r < -1 {
        cx.eprint(b"[bam_rmdupse_core] error reading input file\n");
        return 1;
    }
    if let Err(e) = dump_alignment(cx, out, h, &mut queue, MAX_POS, &mut libs) {
        return write_fail(cx, e);
    }
    for (name, i) in libs.in_order() {
        let q = &libs.v[i];
        let mut m = format!(
            "[bam_rmdupse_core] {} / {} = {:.4} in library '",
            q.n_removed,
            q.n_checked,
            q.n_removed as f64 / q.n_checked as f64
        )
        .into_bytes();
        m.extend_from_slice(&name);
        m.extend_from_slice(b"'\n");
        cx.eprint(&m);
    }
    0
}

/// `bam_rmdup`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    use HasArg::No;
    let argv = &args[1..];
    let stdout_cell: RefCell<&mut dyn Write> = RefCell::new(&mut *io.stdout);
    let mut cx = Cx::plain(&stdout_cell, &mut *io.stderr);
    let mut lopts = global_lopts([b'-', 0, 0, 0, 0, b'-']);
    lopts.push(LongOpt::new("no-PG", No, 1));
    let mut ga = GlobalArgs::default();
    let (mut is_se, mut force_se, mut no_pg) = (false, false, false);
    let mut g = Getopt::new(argv, "sS", &lopts, io.posixly_correct);
    loop {
        let c = g.next(cx.log.err());
        if c == END {
            break;
        }
        match c {
            0x73 => is_se = true, // 's'
            0x53 => {
                // 'S'
                force_se = true;
                is_se = true;
            }
            1 => no_pg = true,
            0x3f => return rmdup_usage(cx.log.err()),
            _ => {
                if parse_sam_global_opt(c, g.optarg.as_deref(), &lopts, &mut ga, &mut cx.log) != 0 {
                    return rmdup_usage(cx.log.err());
                }
            }
        }
    }
    let operands: Vec<String> = g.operands().to_vec();
    if operands.len() < 2 {
        return rmdup_usage(cx.log.err());
    }
    let (inname, outname) = (operands[0].clone(), operands[1].clone());
    let mut inp = match sam_open_in(&inname, &ga, io.stdin.reborrow(), &mut cx.log) {
        Ok(f) => f,
        Err(e) => {
            cx.perr_errno(
                "rmdup",
                format!("failed to open \"{inname}\" for input").as_bytes(),
                Some(e),
            );
            return 1;
        }
    };
    let header = inp.hdr_read(&mut cx.log).ok();
    if let Some(e) = inp.errno() {
        cx.errno = Some(e);
    }
    let Some(mut header) = header.filter(|h| h.nref() != 0) else {
        cx.eprint(b"[bam_rmdup] input SAM does not have header. Abort!\n");
        return 1;
    };
    let mut wmode = "wb".to_string();
    if let Some(m) = sam_open_mode(&outname) {
        wmode = format!("w{m}");
    }
    // ledger D17 (f): an output that is the input would be truncated while it is read
    if let Some(i) = crate::util::output_is_an_input(&outname, [inname.as_str()]) {
        cx.perr(
            "rmdup",
            &crate::util::output_is_an_input_message(&outname, i),
        );
        return 1;
    }
    let cap = crate::util::stdout_hfile_capacity();
    let mut sh = crate::cmd::bam_sort::Sh(&stdout_cell);
    let mut out = match SamOut::open(
        &outname,
        &wmode,
        &out_fmt_of(&ga),
        Some(&mut sh),
        cap,
        &mut cx.log,
    ) {
        Ok(o) => o,
        Err(e) => {
            let OpenOutError::Errno(e) = e;
            cx.perr_errno(
                "rmdup",
                format!("failed to open \"{outname}\" for output").as_bytes(),
                e,
            );
            return 1;
        }
    };
    let arg_list = (!no_pg).then(|| stringify_argv(&args[0], g.argv()));
    if add_pg_line(&mut header, arg_list.as_deref(), no_pg, &mut cx.log).is_err() {
        cx.perr("rmdup", b"failed to add PG line to header");
        return 1;
    }
    if let Err(e) = out.hdr_write_log(&header, &mut cx.log) {
        let e = e.or(cx.errno);
        cx.perr_errno("rmdup", b"failed to write header", e);
        return 1;
    }
    let mut ret = if is_se {
        bam_rmdupse_core(&mut cx, &mut inp, &mut header, &mut out, force_se)
    } else {
        bam_rmdup_core(&mut cx, &mut inp, &mut header, &mut out)
    };
    let _ = inp.close();
    if out.close_log(&mut cx.log) < 0 {
        cx.eprint(b"[bam_rmdup] error closing output file\n");
        ret = 1;
    }
    ret
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run_sam(sam: &str, name: &str) -> (i32, String, String) {
        let tmp = tempfile::tempdir().expect("tmp");
        let p = tmp.path().join(name);
        std::fs::write(&p, sam).expect("sam");
        let (code, out, err) = crate::testutil::run(&[
            "rmdup",
            "-s",
            "--no-PG",
            "--output-fmt",
            "sam",
            &p.to_string_lossy(),
            "-",
        ]);
        (
            code,
            String::from_utf8_lossy(&out).into_owned(),
            String::from_utf8_lossy(&err).into_owned(),
        )
    }

    /// `rmdup -s` with the queue limit at 2: the cases of
    /// a script, which the reference ran with 2,097,170
    /// reads at one position. (a) F0 is written when the queue drains, its name stays in the
    /// best hash; R (same key, better score) is written into F0's node in the memory pool and
    /// so dropped, as the reference drops it ("1 / 3", R not written). (b) a reverse read
    /// then blocks the queue while paired reads take F0's node again: the reference
    /// overwrites one of them with R (a read lost, exit 0); the port refuses.
    #[test]
    fn the_queue_reuses_its_nodes_as_c_does() {
        CLEAR_SIZE.with(|c| c.set(2));
        let mut sam = String::from("@SQ\tSN:c1\tLN:5000000\n");
        sam.push_str("F0\t0\tc1\t100\t30\t1M1000N1M\t*\t0\t0\tAC\t##\n");
        for i in 0..4 {
            sam.push_str(&format!("p{i}\t1\tc1\t100\t30\t1M\t*\t0\t0\tA\tI\n"));
        }
        let tail = "R\t0\tc1\t100\t30\t1M1000N1M\t*\t0\t0\tAC\tII\n\
                    z\t0\tc1\t101\t30\t1M\t*\t0\t0\tA\tI\n";
        let (code, out, err) = run_sam(&format!("{sam}{tail}"), "a.sam");
        assert_eq!(code, 0, "{err}");
        let names: Vec<&str> = out
            .lines()
            .filter(|l| !l.starts_with('@'))
            .map(|l| l.split('\t').next().unwrap_or(""))
            .collect();
        assert_eq!(names, ["F0", "p0", "p1", "p2", "p3", "z"]);
        assert_eq!(err, "[bam_rmdupse_core] 1 / 3 = 0.3333 in library '\t'\n");
        sam.push_str("B0\t16\tc1\t100\t30\t1M5000N1M\t*\t0\t0\tAC\tII\n");
        for i in 0..6 {
            sam.push_str(&format!("q{i}\t1\tc1\t100\t30\t1M\t*\t0\t0\tA\tI\n"));
        }
        let (code, _, err) = run_sam(&format!("{sam}{tail}"), "b.sam");
        assert_eq!(code, 1, "{err}");
        assert!(
            err.contains(
                "read 'R' duplicates a read already written whose queue slot now holds \
                 another read"
            ),
            "{err}"
        );
        CLEAR_SIZE.with(|c| c.set(QUEUE_CLEAR_SIZE));
    }
}
