//! `samtools consensus` (bam_consensus.c with its own pileup, consensus_pileup.c): a
//! consensus sequence as FASTA, FASTQ or pileup, by base frequency ("simple") or by the
//! Bayesian model of Gap5.
//!
//! `-@` is accepted and ignored (ledger D13): the output is that of the reference's serial
//! code path (`pileup_loop_serial`), which is what it prints without `-@`.
// a literal port: C's order of branches and terms, C's arithmetic (f64::midpoint and
// f64::clamp are not the same operations), its exact float comparisons and loops
#![allow(
    clippy::if_not_else,
    clippy::manual_clamp,
    clippy::manual_midpoint,
    clippy::float_cmp,
    clippy::needless_range_loop,
    clippy::items_after_statements,
    clippy::overly_complex_bool_expr,
    clippy::nonminimal_bool,
    clippy::struct_excessive_bools
)]
use crate::Io;
use crate::bedidx::{ALL, RegHash, bed_read, bed_reglist};
use crate::cmd::bam_consensus_tab::{MQUAL_POW_1M, Q2P, STATIC_QCAL};
use crate::cmd::bam_plcmd::fai_load;
use crate::cmd::sam_open_in_after;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cnum::{atoi, c_int};
use opaqs_hts::faidx::Faidx;
use opaqs_hts::getopt::{END, Getopt, HasArg, LongOpt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::itr::{HtsItr, sam_itr_next, sam_itr_queryi_fp, sam_itr_querys_fp};
use opaqs_hts::kstring::{kputll, put_g_prec};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::record::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CPAD, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FDUP, BAM_FQCFAIL, BAM_FREVERSE, BAM_FSECONDARY, BAM_FUNMAP, Bam1,
    bam_aux2z, str2flag,
};
use std::io::Write;

#[path = "bam_consensus_fast.rs"]
mod fast;
#[cfg(test)]
#[path = "bam_consensus_tests.rs"]
mod tests;
use fast::{CODE_BASE, CODE_NONE, CODE_PAD, CODE_SKIP, Cell, QualOpts, Scratch, Sums, Tables};

/// `HTS_POS_MAX`.
const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

// ------------------------------------------------------------------ errors

/// Why a step stopped: C's -1 (a failure it reports as "failed"), or a read of memory
/// outside the record or a table, refused (ledger D4) with the message already written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fail {
    C,
    Refused,
}

/// A D4 refusal: the message, then [`Fail::Refused`].
fn refuse(log: &mut Log<'_>, what: &str) -> Fail {
    log.error("consensus", format!("{what}; refused"));
    Fail::Refused
}

// ------------------------------------------------------------------ the pileup

/// `pileup_t`, the part that every column reads. C chains its nodes; here the nodes on the
/// pileup lie side by side in the order of C's chain, and the free ones on a stack, so that
/// a new read gets the node (with what its last read left in it) that C gives it.
struct PNode {
    pos: i64,
    /// The place of the read and its cells in [`Pile`].
    id: u32,
    /// How many columns the read goes on inside a match without anything to look at: while
    /// it is above 0, the position, `seq_offset` and `cigar_len` stand still and
    /// [`PNode::settle`] brings them up to date.
    fast: i32,
    /// The cell of the current base is `fend - fast`.
    fend: i32,
    nth: i32,
    seq_offset: i32,
    cigar_ind: i32,
    cigar_op: i32,
    cigar_len: i32,
    eof: u8,
    start: u8,
    /// `base` and `base4` ([`CODE_BASE`], [`PNode::base4`]).
    code: u8,
    /// `qual`: always a byte of QUAL, 0 or 0xff.
    raw: u8,
    mapq: u8,
    /// What a quality of 0 stands for: 255 when the first quality of the read is 255.
    zero: u8,
    ref_skip: bool,
    b_is_rev: bool,
    first_del: bool,
}

impl PNode {
    fn new(id: u32) -> Self {
        Self {
            pos: 0,
            id,
            fast: 0,
            fend: 0,
            nth: 0,
            seq_offset: 0,
            cigar_ind: 0,
            cigar_op: 0,
            cigar_len: 0,
            eof: 0,
            start: 0,
            code: CODE_NONE,
            raw: 0,
            mapq: 0,
            zero: 0,
            ref_skip: false,
            b_is_rev: false,
            first_del: false,
        }
    }

    fn base4(&self) -> i32 {
        match self.code {
            CODE_SKIP | CODE_NONE => 0,
            c => i32::from(c),
        }
    }

    /// The simple steps end: the fields they left behind, for the column (`pos`, `nth`) that
    /// comes next. Every read on the pileup is taken through every column.
    fn settle(&mut self, pos: i64, nth: i32) {
        if self.fend == 0 {
            return;
        }
        let k = self.offset() - self.seq_offset;
        if k > 0 {
            self.seq_offset += k;
            self.cigar_len -= k;
            self.pos = if nth == 0 { pos - 1 } else { pos };
            self.nth = 0;
        }
        self.fast = 0;
        self.fend = 0;
    }

    /// `seq_offset` as it is now.
    fn offset(&self) -> i32 {
        if self.fend > 0 {
            self.fend - self.fast - 1
        } else {
            self.seq_offset
        }
    }

    /// After a step that ended on a base inside a match: how far the simple steps go. They
    /// need a next base in the match behind each base they take, and one in the read.
    fn look_ahead(&mut self, l_qseq: i32) {
        let m = self.cigar_op;
        if (m == BAM_CMATCH as i32 || m == BAM_CEQUAL as i32 || m == BAM_CDIFF as i32)
            && self.eof == 0
            && !self.ref_skip
            && self.nth == 0
            && self.seq_offset >= 0
        {
            let n = (self.cigar_len - 1).min(l_qseq.saturating_sub(1) - self.seq_offset);
            if n > 0 {
                self.fast = n;
                self.fend = self.seq_offset + 1 + n;
                // the next call takes both away before anything looks at them
                self.start = 0;
                self.first_del = false;
            }
        }
    }
}

/// The reads on the pileup and what belongs to them.
#[derive(Default)]
struct Pile {
    /// The nodes of the column, in C's order.
    act: Vec<PNode>,
    /// The free nodes, the next one last.
    free: Vec<PNode>,
    bam: Vec<Bam1>,
    /// By read: its bases ([`Cell`]).
    cells: Vec<Vec<Cell>>,
    sc: Scratch,
    /// Every step the long way (a test compares the two).
    #[cfg(test)]
    literal: bool,
}

impl Pile {
    /// The contig of the column.
    fn tid(&self) -> i32 {
        self.bam[self.act[0].id as usize].core.tid
    }
}

/// A byte of the record's data at `qual_offset + k` (C's `b_qual[k]`, which can name the
/// bytes in front of QUAL or the aux data behind it): `None` outside the data.
fn qual_at(b: &Bam1, k: i64) -> Option<u8> {
    let i = (b.qual_offset() as i64).checked_add(k)?;
    b.data.get(usize::try_from(i).ok()?).copied()
}

fn seqi(b: &Bam1, i: i32) -> u8 {
    let i = i as usize;
    let byte = b.data[b.seq_offset() + (i >> 1)];
    (byte >> ((!i & 1) << 2)) & 0xf
}

fn outside(log: &mut Log<'_>, b: &Bam1) -> Fail {
    refuse(
        log,
        &format!(
            "Read {}: its CIGAR covers more bases than SEQ/QUAL hold (samtools 1.25 reads \
             outside the record here)",
            String::from_utf8_lossy(b.qname())
        ),
    )
}

/// `get_next_base(p, pos, nth, &is_insert)`: 1, 0 (off the end) or -1 (an unknown CIGAR
/// operation, reported; C goes on with the fields as they were).
fn get_next_base(
    p: &mut PNode,
    b: &Bam1,
    pos: i64,
    nth: i32,
    is_insert: &mut i32,
    err: &mut dyn Write,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let n_cigar = b.core.n_cigar as i32;
    let cig = |_: &PNode, k: i32| b.cigar_op(k as usize);
    let mut op = p.cigar_op;
    p.start -= u8::from(p.start > 0);
    if p.first_del && op != BAM_CPAD as i32 {
        p.first_del = false;
    }
    *is_insert = 0;
    // find pos first
    while p.pos < pos {
        p.nth = 0;
        if p.cigar_len == 0 {
            if p.cigar_ind >= n_cigar {
                p.eof = 1;
                return Ok(0);
            }
            let c = cig(p, p.cigar_ind);
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
        }
        let mex = op == BAM_CMATCH as i32 || op == BAM_CEQUAL as i32 || op == BAM_CDIFF as i32;
        if mex && i64::from(p.cigar_len) <= pos - p.pos {
            p.seq_offset = p.seq_offset.wrapping_add(p.cigar_len);
            p.pos += i64::from(p.cigar_len);
            p.cigar_len = 0;
        } else {
            match op as u32 {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL | BAM_CREF_SKIP => {
                    if !mex && p.cigar_len == 0 {
                        // a D or N of length 0 stepped into here (at the read's start, after
                        // a clip or an insertion): C's count goes to -1 and never back to 0,
                        // the operation is never left and the read never ends (ledger D4)
                        return Ok(-2);
                    }
                    if mex {
                        p.seq_offset = p.seq_offset.wrapping_add(1);
                    }
                    p.pos += 1;
                    p.cigar_len -= 1;
                }
                BAM_CINS | BAM_CSOFT_CLIP | BAM_CPAD | BAM_CHARD_CLIP => {
                    if op == BAM_CINS as i32 || op == BAM_CSOFT_CLIP as i32 {
                        p.seq_offset = p.seq_offset.wrapping_add(p.cigar_len);
                    }
                    p.cigar_len = 0;
                }
                _ => {
                    let _ = writeln!(err, "Unhandled cigar_op {op}");
                    return Ok(-1);
                }
            }
        }
    }
    // now at pos, find nth base
    let mut at_nth = false;
    while p.nth < nth {
        if p.cigar_len == 0 {
            if p.cigar_ind >= n_cigar {
                p.eof = 1;
                return Ok(0); // off end of seq
            }
            let c = cig(p, p.cigar_ind);
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
        }
        match op as u32 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CSOFT_CLIP | BAM_CDEL | BAM_CREF_SKIP => {
                at_nth = true;
                break;
            }
            BAM_CINS | BAM_CPAD => {
                if op == BAM_CINS as i32 {
                    p.seq_offset = p.seq_offset.wrapping_add(1);
                }
                p.cigar_len -= 1;
                p.nth += 1;
            }
            BAM_CHARD_CLIP => p.cigar_len = 0,
            _ => {
                let _ = writeln!(err, "Unhandled cigar_op {op}");
                return Ok(-1);
            }
        }
    }
    let _ = at_nth;
    // fill out base & qual fields
    let l_qseq = b.core.l_qseq;
    p.ref_skip = false;
    if p.nth < nth && op != BAM_CINS as i32 {
        p.code = CODE_PAD;
        if p.seq_offset < l_qseq {
            let Some(q) = qual_at(b, i64::from(p.seq_offset) + 1) else {
                return Err(outside(log, b));
            };
            p.raw = p.raw.min(q);
        } else {
            p.raw = 0;
        }
    } else {
        match op as u32 {
            BAM_CDEL | BAM_CPAD => {
                p.code = CODE_PAD;
                let k = if p.seq_offset.wrapping_add(1) < l_qseq {
                    i64::from(p.seq_offset) + 1
                } else {
                    i64::from(p.seq_offset)
                };
                let Some(q) = qual_at(b, k) else {
                    return Err(outside(log, b));
                };
                p.raw = p.raw.min(q);
            }
            BAM_CREF_SKIP => {
                p.code = CODE_SKIP;
                p.raw = 0;
                // end of fragment, but not sequence
                p.eof = if p.eof != 0 { 2 } else { 3 };
                p.ref_skip = true;
            }
            _ => {
                if p.seq_offset < l_qseq && p.seq_offset >= 0 {
                    p.raw = b.data[b.qual_offset() + p.seq_offset as usize];
                    p.code = seqi(b, p.seq_offset);
                } else if p.seq_offset < l_qseq {
                    // a negative offset (C reads in front of SEQ and QUAL)
                    return Err(outside(log, b));
                } else {
                    p.code = 15;
                    p.raw = 0xff;
                }
            }
        }
    }
    // handle moving out of N (skip) into sequence again
    if p.eof != 0 && p.code != CODE_SKIP {
        p.start = 1;
        p.ref_skip = true;
        p.eof = 0;
    }
    // starting with an indel needs a minor fudge
    if p.start != 0 && p.cigar_op == BAM_CDEL as i32 {
        p.first_del = true;
    }
    // check if next op is an insertion of some sort
    if p.cigar_len == 0 {
        if p.cigar_ind < n_cigar {
            let c = cig(p, p.cigar_ind);
            op = (c & 0xf) as i32;
            p.cigar_op = op;
            p.cigar_len = (c >> 4) as i32;
            p.cigar_ind += 1;
            if op == BAM_CREF_SKIP as i32 {
                p.eof = 3;
                p.ref_skip = true;
            }
        } else {
            p.eof = 1;
        }
    }
    match op as u32 {
        BAM_CPAD | BAM_CINS => *is_insert = p.cigar_len,
        BAM_CSOFT_CLIP => {
            // last op 'S' => eof
            p.eof = u8::from(
                p.cigar_ind == n_cigar
                    || (p.cigar_ind + 1 == n_cigar
                        && (cig(p, p.cigar_ind) & 0xf) == BAM_CHARD_CLIP),
            );
        }
        BAM_CHARD_CLIP => p.eof = 1,
        _ => {}
    }
    Ok(1)
}

/// The callbacks of `pileup_loop`.
trait PlClient {
    /// `seq_fetch`: >= 0 a record, -1 the end, < -1 an error.
    fn fetch(&mut self, b: &mut Bam1, log: &mut Log<'_>) -> i32;
    /// `seq_init` (`None` when C passes NULL): 1 keep, 0 discard, -1 error. It leaves the
    /// bases of the read in [`Scratch::seq`] and `local_nm` in [`Scratch::nm`].
    fn init(&mut self, b: &mut Bam1, sc: &mut Scratch, log: &mut Log<'_>) -> Option<i32>;
    /// `seq_column`: 0 to go on, 1 to stop, else an error.
    fn column(
        &mut self,
        pl: &Pile,
        pos: i64,
        nth: i32,
        is_insert: i32,
        log: &mut Log<'_>,
    ) -> Result<i32, Fail>;
    /// The tables of the Bayesian caller and the column it wants filled in; `None` when the
    /// client calls by base frequency.
    fn tables(&mut self) -> Option<&mut Tables>;
}

/// What became of a column's step.
enum Step {
    /// Goes on; the length of the longest insertion that comes next, and the reads that ended.
    Done { is_insert: i32, ended: usize },
    /// `get_next_base` returned -1 or -2 for this node.
    Stuck(usize, i32),
}

/// One column: `get_next_base` for every read on the pileup, and what the column's callers
/// need of it. `B`: the column of the Bayesian caller is filled into `t`.
fn step_column<const B: bool>(
    pl: &mut Pile,
    t: &mut Tables,
    col: i64,
    nth: i32,
    log: &mut Log<'_>,
) -> Result<Step, Fail> {
    let depth = pl.act.len();
    let shallow = (B && t.begin(depth)).then_some(depth);
    let mut is_insert = 0;
    let mut ended = 0;
    #[cfg(test)]
    let literal = pl.literal;
    #[cfg(not(test))]
    let literal = false;
    for (i, p) in pl.act.iter_mut().enumerate() {
        let cells = pl.cells[p.id as usize].as_slice();
        if p.fast > 0 {
            let c = if nth == 0 {
                // one base on in the match: what get_next_base does there
                p.fast -= 1;
                let c = cells[(p.fend - p.fast) as usize];
                p.code = c.code;
                p.raw = c.raw;
                c
            } else {
                // padding beside another read's insertion
                let k = (p.fend - p.fast) as usize;
                p.code = CODE_PAD;
                p.raw = p.raw.min(cells[k + 1].raw);
                Cell {
                    code: CODE_PAD,
                    raw: p.raw,
                    ..cells[k]
                }
            };
            if B {
                t.push(c, p.zero, p.mapq, shallow);
            }
            continue;
        }
        p.settle(col, nth);
        let b = &pl.bam[p.id as usize];
        let mut ins = 0;
        match get_next_base(p, b, col, nth, &mut ins, &mut std::io::sink(), log)? {
            0 => p.eof = 1,
            r if r < 0 => return Ok(Step::Stuck(i, r)),
            _ => {
                if !literal {
                    p.look_ahead(cells.len() as i32 - 1);
                }
            }
        }
        ended += usize::from(p.eof == 1);
        is_insert = is_insert.max(ins);
        if B && !p.ref_skip {
            let l_qseq = cells.len() - 1;
            match usize::try_from(i64::from(p.offset()) + 1) {
                // (a quality of 0 asks for the first quality, which only a read with bases has)
                Ok(k) if p.raw != 0 || l_qseq > 0 => {
                    let c = Cell {
                        code: p.code,
                        raw: p.raw,
                        ..cells[k.min(l_qseq)]
                    };
                    t.push(c, p.zero, p.mapq, shallow);
                }
                _ => t.odd = true,
            }
        }
    }
    Ok(Step::Done { is_insert, ended })
}

/// `pileup_loop(fp, h, seq_fetch, seq_init, seq_column, seq_free, client_data)`.
fn pileup_loop<C: PlClient>(cl: &mut C, log: &mut Log<'_>) -> Result<(), Fail> {
    pileup_loop_on(&mut Pile::default(), cl, log)
}

/// [`pileup_loop`] on an empty pileup.
fn pileup_loop_on<C: PlClient>(pl: &mut Pile, cl: &mut C, log: &mut Log<'_>) -> Result<(), Fail> {
    let mut no_tables = Tables::none();
    let new_node = |pl: &mut Pile| {
        pl.bam.push(Bam1::default());
        pl.cells.push(Vec::new());
        PNode::new((pl.bam.len() - 1) as u32)
    };
    let mut nth = 0i32;
    let mut col: i64 = 0;
    let mut last_ref = -1i32;
    let mut pnew = new_node(pl);
    let mut ret = Ok(());
    'error: {
        loop {
            let new = pnew.id as usize;
            let r = cl.fetch(&mut pl.bam[new], log);
            if r < -1 {
                let _ = log.err().write_all(b"pileup_loop() seq_fetch failure.\n");
                ret = Err(Fail::C);
                break 'error;
            }
            let pos: i64;
            {
                let b = &pl.bam[new];
                if r >= 0 {
                    if b.core.flag & BAM_FUNMAP != 0 || b.core.tid == -1 {
                        continue;
                    }
                    pos = if b.core.tid == last_ref {
                        b.core.pos + 1
                    } else {
                        HTS_POS_MAX
                    };
                } else {
                    pos = HTS_POS_MAX;
                }
            }
            if col > pos {
                let _ = log
                    .err()
                    .write_all(b"BAM/SAM file is not sorted by position. Aborting\n");
                ret = Err(Fail::C);
                break 'error;
            }
            // process data between the last column and our latest addition
            while col < pos && !pl.act.is_empty() {
                let step = match cl.tables() {
                    Some(t) => step_column::<true>(pl, t, col, nth, log),
                    None => step_column::<false>(pl, &mut no_tables, col, nth, log),
                };
                let (is_insert, ended) = match step {
                    Ok(Step::Done { is_insert, ended }) => (is_insert, ended),
                    Err(e) => {
                        ret = Err(e);
                        break 'error;
                    }
                    Ok(Step::Stuck(i, r)) => {
                        let p = &pl.act[i];
                        let name = pl.bam[p.id as usize].qname();
                        let name = String::from_utf8_lossy(name).into_owned();
                        if r == -1 {
                            // C goes on with the read: it never moves past the operation,
                            // never ends, and the column loop runs on to HTS_POS_MAX,
                            // printing this line every column (ledger D4: refused)
                            let op = p.cigar_op;
                            let _ = writeln!(log.err(), "Unhandled cigar_op {op}");
                            ret = Err(refuse(
                                log,
                                &format!(
                                    "Read {name}: its CIGAR has the operation {op}, which has \
                                     no meaning (samtools 1.25 never ends here)"
                                ),
                            ));
                        } else {
                            let op = if p.cigar_op == BAM_CDEL as i32 {
                                'D'
                            } else {
                                'N'
                            };
                            ret = Err(refuse(
                                log,
                                &format!(
                                    "Read {name}: its CIGAR has a {op} of length 0 that the \
                                     pileup steps into (samtools 1.25 never ends here)"
                                ),
                            ));
                        }
                        break 'error;
                    }
                };
                // call our function on the column
                let v = match cl.column(pl, col, nth, is_insert, log) {
                    Ok(v) => v,
                    Err(e) => {
                        ret = Err(e);
                        break 'error;
                    }
                };
                // remove dead seqs
                if ended > 0 {
                    let Pile {
                        act, free, cells, ..
                    } = &mut *pl;
                    for p in act.extract_if(.., |p| p.eof == 1) {
                        // the cells of a long read are not kept for a short one
                        let c = &mut cells[p.id as usize];
                        if c.capacity() > 4096 {
                            *c = Vec::new();
                        }
                        free.push(p);
                    }
                }
                if v == 1 {
                    break; // early abort
                }
                if v != 0 {
                    ret = Err(Fail::C);
                    break 'error;
                }
                // next column
                if is_insert != 0 {
                    nth += 1;
                } else {
                    nth = 0;
                    col += 1;
                }
            }
            // may happen if we have a hole in the contig
            col = pos;
            // new contig
            let (btid, bpos) = (pl.bam[new].core.tid, pl.bam[new].core.pos);
            let mut pos = pos;
            if btid != last_ref {
                last_ref = btid;
                pos = bpos + 1;
                nth = 0;
                col = pos;
            }
            // add this seq
            if r >= 0 {
                let b = &mut pl.bam[new];
                let n = &mut pnew;
                n.start = 2;
                n.eof = 0;
                n.pos = pos - 1;
                n.cigar_ind = 0;
                n.cigar_len = 0;
                n.cigar_op = -1;
                n.seq_offset = -1;
                n.first_del = false;
                n.b_is_rev = b.core.flag & BAM_FREVERSE != 0;
                n.mapq = b.core.qual;
                match cl.init(b, &mut pl.sc, log) {
                    Some(-1) => {
                        // C puts the node back on the free list and stops
                        ret = Err(Fail::C);
                        break 'error;
                    }
                    Some(1) | None => {
                        // keep this seq
                        let (cells, qo) = (&mut pl.cells[new], b.qual_offset());
                        let quals = b.data.get(qo..qo + pl.sc.seq.len()).unwrap_or(&[]);
                        n.zero = if quals.first() == Some(&255) { 255 } else { 0 };
                        pl.sc.cells(quals, cells);
                        if let Some(t) = cl.tables() {
                            t.set_mapq(n.mapq, cells);
                        }
                        // allocate the next pileup rec
                        let next = pl.free.pop().unwrap_or_else(|| new_node(pl));
                        pl.act.push(std::mem::replace(&mut pnew, next));
                    }
                    // back on the free list, where the next read takes it from
                    Some(_) => {}
                }
            }
            if r < 0 {
                break;
            }
        }
    }
    ret
}

// ------------------------------------------------------------------ the options

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fmt {
    Fastq,
    Fasta,
    Pileup,
}

const MODE_SIMPLE: i32 = 0;
const MODE_BAYES_116: i32 = 1;
const MODE_RECALL: i32 = 2;
const MODE_PRECISE: i32 = 3;
const MODE_MIXED: i32 = 4;

const QCAL_FLAT: usize = 0;
const QCAL_HIFI: usize = 1;
const QCAL_HISEQ: usize = 2;
const QCAL_ONT_R10_4_SUP: usize = 3;
const QCAL_ONT_R10_4_DUP: usize = 4;
const QCAL_ULTIMA: usize = 5;

const P_HET: f64 = 1e-3;
const P_INDEL: f64 = 2e-4;
const P_HOMOPOLY: f64 = 0.5;
const P_HET_SCALE: f64 = 1.0;
const TENLOG2OVERLOG10: f64 = 3.0103;

const CONS_DISCREP: i32 = 4;
const CONS_MQUAL: i32 = 16;

/// `qcal_t`.
#[derive(Clone)]
struct Qcal {
    smap: [i32; 101],
    umap: [i32; 101],
    omap: [i32; 101],
}

/// `set_qcal(q, id)`: the static table (its 101st values are 0, as C's initialisers give).
fn set_qcal(id: usize) -> Qcal {
    let t = &STATIC_QCAL[id];
    let mut q = Qcal {
        smap: [0; 101],
        umap: [0; 101],
        omap: [0; 101],
    };
    q.smap[..100].copy_from_slice(&t[0]);
    q.umap[..100].copy_from_slice(&t[1]);
    q.omap[..100].copy_from_slice(&t[2]);
    q
}

/// `sscanf(line, "QUAL %d %d %d %d", ...)`: the number of values converted.
fn scan_qual_line(s: &[u8]) -> (i32, [i32; 4]) {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    let ws = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    // the literal "QUAL" must match at the start (no white space is skipped before it)
    if !s.starts_with(b"QUAL") {
        return (0, [0; 4]);
    }
    let mut i = 4;
    let mut v = [0i32; 4];
    for (n, slot) in v.iter_mut().enumerate() {
        while ws(at(i)) {
            i += 1;
        }
        let mut k = i;
        let neg = at(k) == b'-';
        if at(k) == b'-' || at(k) == b'+' {
            k += 1;
        }
        if !at(k).is_ascii_digit() {
            return (n as i32, v);
        }
        // %d: strtol, then the low 32 bits (glibc stores the long in the int)
        let mut x: i128 = 0;
        while at(k).is_ascii_digit() {
            x = (x * 10 + i128::from(at(k) - b'0')).min(i128::from(i64::MAX) + 1);
            k += 1;
        }
        let x = if neg { -x } else { x };
        *slot = x.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64 as i32;
        i = k;
    }
    (4, v)
}

/// `load_qcal(q, fn)`: 0, -1 (unreadable or bad line), -2 (close failed).
fn load_qcal(q: &mut Qcal, fname: &str, err: &mut dyn Write) -> i32 {
    match fname {
        ":hifi" => {
            *q = set_qcal(QCAL_HIFI);
            return 0;
        }
        ":hiseq" => {
            *q = set_qcal(QCAL_HISEQ);
            return 0;
        }
        ":r10.4_sup" => {
            *q = set_qcal(QCAL_ONT_R10_4_SUP);
            return 0;
        }
        ":r10.4_dup" => {
            *q = set_qcal(QCAL_ONT_R10_4_DUP);
            return 0;
        }
        ":ultima" => {
            *q = set_qcal(QCAL_ULTIMA);
            return 0;
        }
        _ => {}
    }
    // default
    for i in 0..101 {
        q.smap[i] = i as i32;
        q.umap[i] = i as i32;
        q.omap[i] = i as i32;
    }
    if fname == ":flat" {
        return 0;
    }
    let data = match opaqs_hts::hfile::open_file(std::path::Path::new(fname)) {
        Ok(mut f) => {
            let mut v = Vec::new();
            if std::io::Read::read_to_end(&mut f, &mut v).is_err() {
                return -1;
            }
            v
        }
        Err(_) => return -1,
    };
    let mut max = 0i32;
    let mut last_qual = 0i32;
    // khgetline: lines with their newline kept; the last one may lack it
    for line in data.split_inclusive(|&c| c == b'\n') {
        let line = &line[..line.iter().position(|&c| c == 0).unwrap_or(line.len())];
        if line.first() == Some(&b'#') {
            continue;
        }
        let (n, [v, s, u, o]) = scan_qual_line(line);
        if n != 4 {
            return -1;
        }
        while v > last_qual {
            let lq = last_qual as usize;
            if lq + 1 > 100 {
                // load_qcal writes q->smap[last_qual+1] past the table (ledger D4)
                return -3;
            }
            q.smap[lq + 1] = q.smap[lq];
            q.umap[lq + 1] = q.umap[lq];
            q.omap[lq + 1] = q.omap[lq];
            last_qual += 1;
        }
        if (0..100).contains(&v) {
            q.smap[v as usize] = s;
            q.umap[v as usize] = u;
            q.omap[v as usize] = o;
        }
        if v < max {
            let _ = err.write_all(b"Qual calibration file is not in ascending order\n");
            return -1;
        }
        max = v;
    }
    let m = max as usize;
    for i in m + 1..101 {
        q.smap[i] = q.smap[m];
        q.umap[i] = q.umap[m];
        q.omap[i] = q.omap[m];
    }
    0
}

/// `cons_probs`.
#[derive(Clone)]
struct ConsProbs {
    lprior15: [f64; 15],
    p_mm: [f64; 101],
    pxx: [f64; 101],
    px_m: [f64; 101],
    pox: [f64; 101],
    po_m: [f64; 101],
    poo: [f64; 101],
    puu: [f64; 101],
    pum: [f64; 101],
    pmm: [f64; 101],
    poly_mul: f64,
}

impl Default for ConsProbs {
    fn default() -> Self {
        Self {
            lprior15: [0.0; 15],
            p_mm: [0.0; 101],
            pxx: [0.0; 101],
            px_m: [0.0; 101],
            pox: [0.0; 101],
            po_m: [0.0; 101],
            poo: [0.0; 101],
            puu: [0.0; 101],
            pum: [0.0; 101],
            pmm: [0.0; 101],
            poly_mul: 0.0,
        }
    }
}

/// `e_tab`, `e_tab2` (index + 500) and `e_log`.
struct ETab {
    e_tab: Vec<f64>,
    e_tab2: Vec<f64>,
}

impl ETab {
    fn new() -> Self {
        let mut e_tab = vec![0.0; 1001];
        let mut e_tab2 = vec![0.0; 1001];
        for i in -500i32..=500 {
            e_tab[(i + 500) as usize] = f64::from(i).exp();
        }
        for i in -500i32..=500 {
            e_tab2[(i + 500) as usize] = (f64::from(i) / 10.).exp();
        }
        Self { e_tab, e_tab2 }
    }

    /// `fast_exp(y)`: `None` where C indexes outside its tables (a NaN).
    fn fast_exp(&self, mut y: f64) -> Option<f64> {
        if (-50.0..=50.0).contains(&y) {
            let i = c_int(y * 10.0);
            return self.e_tab2.get(usize::try_from(i + 500).ok()?).copied();
        }
        if y < -500.0 {
            y = -500.0;
        }
        if y > 500.0 {
            y = 500.0;
        }
        let i = c_int(y);
        self.e_tab
            .get(usize::try_from(i.checked_add(500)?).ok()?)
            .copied()
    }
}

/// `consensus_init(p_het, p_indel, het_scale, poly_mul, qcal, mode, cp)`.
fn consensus_init(
    p_het: f64,
    p_indel: f64,
    het_scale: f64,
    poly_mul: f64,
    qcal: &Qcal,
    mode: i32,
) -> ConsProbs {
    let mut cp = ConsProbs {
        poly_mul,
        ..ConsProbs::default()
    };
    let mut prior = [0.0f64; 25];
    for p in &mut prior {
        *p = p_het / 6.0; // AC AG AT CG CT GT
    }
    for i in [0, 6, 12, 18, 24] {
        prior[i] = 1.0;
    }
    // heterozygous deletion
    let mut i = 4;
    while i < 24 {
        prior[i] = p_indel / 6.0;
        i += 5;
    }
    // heterozygous insertion
    for p in &mut prior[20..24] {
        *p = p_indel / 6.0;
    }
    for (k, &j) in [0, 1, 2, 3, 4, 6, 7, 8, 9, 12, 13, 14, 18, 19, 24]
        .iter()
        .enumerate()
    {
        cp.lprior15[k] = prior[j].ln();
    }
    for i in 1..101 {
        let mut prob = 1.0 - 10f64.powf(f64::from(-qcal.smap[i]) / 10.0);
        cp.p_mm[i] = prob.ln();
        cp.pxx[i] = ((1.0 - prob) / 3.0).ln();
        cp.px_m[i] = ((cp.p_mm[i].exp() + cp.pxx[i].exp()) / 2.0).ln();
        cp.px_m[i] += het_scale.ln();
        if mode == MODE_BAYES_116 {
            cp.pmm[i] = cp.p_mm[i];
            cp.po_m[i] = cp.px_m[i];
            cp.pum[i] = cp.px_m[i];
            cp.pox[i] = cp.pxx[i];
            cp.poo[i] = cp.pxx[i];
            cp.puu[i] = cp.pxx[i];
        } else {
            prob = 1.0 - 10f64.powf(f64::from(-qcal.omap[i]) / 10.0);
            cp.poo[i] = ((1.0 - prob) / 3.0).ln();
            if cp.poo[i] > cp.p_mm[i] - 0.5 {
                cp.poo[i] = cp.p_mm[i] - 0.5;
            }
            cp.pox[i] = ((cp.poo[i].exp() + cp.pxx[i].exp()) / 2.0).ln();
            cp.po_m[i] = ((cp.poo[i].exp() + cp.p_mm[i].exp()) / 2.0).ln();
            if cp.po_m[i] > cp.px_m[i] + 0.5 {
                cp.po_m[i] = cp.px_m[i] + 0.5;
            }
            prob = 1.0 - 10f64.powf(f64::from(-qcal.umap[i]) / 10.0);
            cp.pmm[i] = prob.ln();
            cp.puu[i] = ((1.0 - prob) / 3.0).ln();
            if cp.puu[i] > cp.p_mm[i] - 0.5 {
                cp.puu[i] = cp.p_mm[i] - 0.5;
            }
            cp.pum[i] = ((cp.puu[i].exp() + cp.pmm[i].exp()) / 2.0).ln();
        }
    }
    cp.p_mm[0] = cp.p_mm[1];
    cp.pxx[0] = cp.pxx[1];
    cp.px_m[0] = cp.px_m[1];
    cp.pmm[0] = cp.pmm[1];
    cp.poo[0] = cp.poo[1];
    cp.pox[0] = cp.pox[1];
    cp.po_m[0] = cp.po_m[1];
    cp.puu[0] = cp.puu[1];
    cp.pum[0] = cp.pum[1];
    cp
}

/// `fast_log2(val)`: a Taylor (degree 3) log2 over the bits of the double.
fn fast_log2(val: f64) -> f64 {
    let mut x = val.to_bits();
    let e = ((x >> 52) & 2047) as i32 - 1024; // exponent E
    x &= !(2047u64 << 52);
    x = x.wrapping_add(1023u64 << 52);
    let d = f64::from_bits(x);
    let v = ((-1.0 / 3.) * d + 2.0) * d - 2.0 / 3.;
    f64::from(e) + v
}

/// `ph_log(x)`.
fn ph_log(x: f64) -> f64 {
    -TENLOG2OVERLOG10 * fast_log2(x)
}

/// `consensus_opts` (the user options).
#[derive(Clone)]
struct Opts {
    reg: Option<String>,
    use_qual: bool,
    min_qual: i32,
    adj_qual: bool,
    use_mqual: bool,
    scale_mqual: f64,
    nm_adjust: bool,
    nm_halo: i32,
    sc_cost: i32,
    low_mqual: i32,
    high_mqual: i32,
    min_depth: i32,
    call_fract: f64,
    het_fract: f64,
    mode: i32,
    fmt: Fmt,
    cons_cutoff: i32,
    ambig: bool,
    line_len: i32,
    default_qual: i32,
    all_bases: i32,
    show_del: bool,
    show_ins: bool,
    mark_ins: bool,
    excl_flags: i32,
    incl_flags: i32,
    min_mqual: i32,
    p_het: f64,
    p_indel: f64,
    het_scale: f64,
    homopoly_fix: f64,
    homopoly_redux: f64,
    qcal: Qcal,
    ref_fn: Option<String>,
    ref_qual: i32,
    bed: Option<RegHash>,
}

impl Opts {
    /// What the quality of a base in the Bayesian caller depends on.
    fn quals(&self) -> QualOpts {
        QualOpts {
            use_mqual: self.use_mqual,
            nm_adjust: self.nm_adjust,
            scale: self.scale_mqual,
            low: self.low_mqual,
            high: self.high_mqual,
            default_qual: self.default_qual,
            min_qual: self.min_qual,
        }
    }
}

// ------------------------------------------------------------------ nm_init

/// `homopoly_qual_fix(b)` on the bases `seq` and the qualities of a read.
fn homopoly_qual_fix(seq: &[u8], quals: &mut [u8], ph2err: &[f64; 256]) {
    let mut at = 0;
    for run in seq.chunk_by(|a, b| a == b) {
        let q = &mut quals[at..at + run.len()];
        at += run.len();
        let n = q.len();
        let (front, back) = q.split_at_mut(n / 2);
        for (a, b) in front.iter_mut().zip(back.iter_mut().rev()) {
            let e = ph2err[usize::from(*a)] + ph2err[usize::from(*b)];
            let q = c_int(-fast_log2(e / 2.0) * 3.0104 + 0.49) as u8;
            *a = q;
            *b = q;
        }
    }
}

/// `cig[k]` of C with `k` possibly outside the CIGAR (`n_cigar` 0): the four bytes at that
/// place of the record's data; `None` outside the data.
fn cig_word(b: &Bam1, k: i64) -> Option<u32> {
    let off = i64::from(b.core.l_qname).checked_add(k.checked_mul(4)?)?;
    let o = usize::try_from(off).ok()?;
    let w = b.data.get(o..o + 4)?;
    Some(u32::from_le_bytes([w[0], w[1], w[2], w[3]]))
}

/// `nm_init(client_data, fp, h, p)`: 1 keep, 0 discard.
fn nm_init(
    opts: &Opts,
    ph2err: &[f64; 256],
    b: &mut Bam1,
    sc: &mut Scratch,
    log: &mut Log<'_>,
) -> Result<i32, Fail> {
    let local_nm = &mut sc.nm;
    local_nm.clear();
    if !opts.use_mqual {
        return Ok(1);
    }
    let qlen = b.core.l_qseq;
    if qlen <= 0 {
        return Ok(0);
    }
    let qn = qlen as usize;
    local_nm.resize(qn, 0);
    let seq = &sc.seq[..qn];
    let seqi = |i: i32| seq[i as usize];
    let qo = b.qual_offset();
    // without --homopoly-fix (and outside bayesian_116) the cost of a base depends on it and
    // the one before alone
    let plain = opts.homopoly_fix == 0.0 && opts.mode != MODE_BAYES_116;
    let poly_adj = if opts.homopoly_fix != 0.0 {
        opts.homopoly_fix
    } else {
        1.0
    };
    if opts.adj_qual && plain {
        adjust_quals(seq, &b.data[qo..qo + qn], local_nm);
    } else if opts.adj_qual {
        let quals = &b.data[qo..qo + qn];
        let qual = |i: i32| i32::from(quals[i as usize]);
        const QHALO: i32 = 8; // window size for base qual
        const QHALOP: i32 = 2; // window size for homopolymer qual
        let mut qmin = qual(0);
        let mut qminp = qual(0);
        let mut base = seqi(0);
        let mut polyl = 0i32;
        let mut polyr: i32;
        // minimum quality of the initial homopolymer
        let mut i = 1;
        while i < qlen {
            if seqi(i) != base {
                break;
            }
            if i < QHALOP && qminp > qual(i) {
                qminp = qual(i);
            }
            i += 1;
        }
        // minimum quality for general bases
        i = 0;
        while i < qlen && i < QHALO {
            if qmin > qual(i) {
                qmin = qual(i);
            }
            i += 1;
        }
        while i < qlen - QHALO {
            if opts.homopoly_fix != 0.0 && seqi(i) != base {
                polyl = i;
                base = seqi(i);
                qminp = qual(i);
                let mut j = i + 1;
                while j < qlen {
                    if seqi(j) != base {
                        break;
                    }
                    if i < QHALOP && qminp > qual(j) {
                        qminp = qual(j);
                    }
                    j += 1;
                }
                polyr = j - 1;
            } else {
                polyr = polyl;
            }
            let pl = polyr - polyl;
            let t = if opts.mode == MODE_BAYES_116 {
                (qual(i) + 5 * qmin) / 4
            } else {
                c_int(f64::from(qual(i) / 3) + f64::from(qminp - pl * 2) * poly_adj)
            };
            local_nm[i as usize] =
                local_nm[i as usize].wrapping_add(if t < qual(i) { qual(i) - t } else { 0 });
            // brute force qminp in polyl to polyr range
            qminp = qual(i);
            let mut k = polyl.max(i - QHALOP);
            while k <= polyr.min(i + QHALOP) {
                if qminp > qual(k) {
                    qminp = qual(k);
                }
                k += 1;
            }
            if qmin > qual(i + QHALO) {
                qmin = qual(i + QHALO);
            } else if qmin <= qual(i - QHALO) {
                qmin = 99;
                for j in i - QHALO + 1..=i + QHALO {
                    if qmin > qual(j) {
                        qmin = qual(j);
                    }
                }
            }
            i += 1;
        }
        while i < qlen {
            let t = if opts.mode == MODE_BAYES_116 {
                (qual(i) + 5 * qmin) / 4
            } else {
                c_int(f64::from(qual(i) / 3) + f64::from(qminp) * poly_adj)
            };
            local_nm[i as usize] =
                local_nm[i as usize].wrapping_add(if t < qual(i) { qual(i) - t } else { 0 });
            i += 1;
        }
    }
    // fix e.g. PacBio homopolymer qualities
    if opts.homopoly_fix != 0.0 {
        homopoly_qual_fix(seq, &mut b.data[qo..qo + qn], ph2err);
    }
    let b = &*b;
    // local_nm[i] & ((1<<24)-1) is for SNP score adjustment; poly-X length in >> 24
    let mut i = 0;
    while i < qn {
        let base = seq[i];
        if plain && seq.get(i + 1) != Some(&base) {
            // a run of one leaves the small costs there are as they are
            i += 1;
            continue;
        }
        let n = seq[i..].iter().take_while(|&&s| s == base).count();
        let poly = (n - 1).min(100) as i32;
        for v in &mut local_nm[i..i + n] {
            *v = (poly.max(*v >> 24) << 24) | (*v & ((1 << 24) - 1));
        }
        i += n;
    }
    // adjust local_nm by the number of edits within pos +/- halo
    let halo = opts.nm_halo;
    // bam_aux2Z: of type Z or H
    let tag = b.aux_get(b"MD", log).ok().flatten();
    let Some(md) = tag.and_then(|t| bam_aux2z(&b.data, t)) else {
        return Ok(1);
    };
    // handle cost of being near a soft-clip
    let ncig = i64::from(b.core.n_cigar);
    let cw = |k: i64, log: &mut Log<'_>| {
        cig_word(b, k).ok_or_else(|| {
            refuse(
                log,
                &format!(
                    "Read {}: it has no CIGAR (samtools 1.25 reads the CIGAR in front of the \
                     record here)",
                    String::from_utf8_lossy(b.qname())
                ),
            )
        })
    };
    let c0 = cw(0, log)?;
    let lead = (c0 & 0xf) == BAM_CSOFT_CLIP
        || ((c0 & 0xf) == BAM_CHARD_CLIP && ncig > 1 && (cw(1, log)? & 0xf) == BAM_CSOFT_CLIP);
    if lead {
        let mut i = 0;
        while i < halo && i < qlen {
            local_nm[i as usize] = local_nm[i as usize].wrapping_add(opts.sc_cost);
            i += 1;
        }
        while i < halo.wrapping_mul(2) && i < qlen {
            local_nm[i as usize] = local_nm[i as usize].wrapping_add(opts.sc_cost >> 1);
            i += 1;
        }
    }
    let cl = cw(ncig - 1, log)?;
    let trail = (cl & 0xf) == BAM_CSOFT_CLIP
        || ((cl & 0xf) == BAM_CHARD_CLIP
            && ncig > 1
            && (cw(ncig - 2, log)? & 0xf) == BAM_CSOFT_CLIP);
    if trail {
        let mut i = qlen - 1;
        while i >= qlen.wrapping_sub(halo) && i >= 0 {
            local_nm[i as usize] = local_nm[i as usize].wrapping_add(opts.sc_cost);
            i -= 1;
        }
        while i >= qlen.wrapping_sub(halo.wrapping_mul(2)) && i >= 0 {
            local_nm[i as usize] = local_nm[i as usize].wrapping_add(opts.sc_cost >> 1);
            i -= 1;
        }
    }
    // now iterate over the MD tag
    let mut pos: i32 = 0;
    let mut k = 0;
    while k < md.len() {
        let c = md[k];
        if c.is_ascii_digit() {
            // strtol: digits, saturating at LONG_MAX: 2^63-1 with LP64 (Linux); 2^31-1 with
            // the 32-bit long of the Windows build, which the test-only model feature
            // computes (ledger D5 (e))
            let long_max = if cfg!(feature = "model-win32-long") {
                i64::from(i32::MAX)
            } else {
                i64::MAX
            };
            let mut v: i64 = 0;
            while k < md.len() && md[k].is_ascii_digit() {
                v = v
                    .saturating_mul(10)
                    .saturating_add(i64::from(md[k] - b'0'))
                    .min(long_max);
                k += 1;
            }
            pos = pos.wrapping_add(v as i32);
            continue;
        }
        // deletion
        if c == b'^' {
            k += 1;
            while k < md.len() && !md[k].is_ascii_digit() {
                k += 1;
            }
            continue;
        }
        // substitution
        let h2 = halo.wrapping_mul(2);
        let i = pos.wrapping_sub(h2).max(0) as usize;
        let i = fast::add_up_to(local_nm, i, pos.wrapping_sub(halo), 5);
        let i = fast::add_up_to(local_nm, i, pos.wrapping_add(halo), 10);
        fast::add_up_to(local_nm, i, pos.wrapping_add(h2), 5);
        k += 1;
    }
    Ok(1)
}

/// The cost of each base for its own quality against the one before it: the `adj_qual` part
/// of [`nm_init`] without `--homopoly-fix`, where the homopolymer window it keeps is empty
/// from the ninth base on.
fn adjust_quals(seq: &[u8], quals: &[u8], local_nm: &mut [i32]) {
    let n = quals.len();
    // the first eight bases cost nothing, the last eight are held against the same quality
    let beg = n.min(8);
    let end = beg.max(n.saturating_sub(8));
    let cost = |q: u8, before: u8| {
        let q = u16::from(q);
        i32::from(q.saturating_sub(q / 3 + u16::from(before)))
    };
    let mut before = quals[0];
    if n > 1 && seq[1] == seq[0] {
        before = before.min(quals[1]);
    }
    if end > beg {
        local_nm[beg] = cost(quals[beg], before);
        let mid = local_nm[beg + 1..end].iter_mut();
        for ((v, &q), &p) in mid.zip(&quals[beg + 1..end]).zip(&quals[beg..end - 1]) {
            *v = cost(q, p);
        }
        before = quals[end - 1];
    }
    for (v, &q) in local_nm[end..].iter_mut().zip(&quals[end..]) {
        *v = cost(q, before);
    }
}

/// `nm_local(p, b, pos)` at the base after the one of the node, from its cells: the cost of
/// that base over 10, outside the read the cost of the first or last base itself.
fn nm_local(p: &PNode, cells: &[Cell]) -> f64 {
    let pos = i64::from(p.offset()) + 1;
    if pos < 0 {
        return f64::from(cells[0].nm);
    }
    f64::from(cells[(pos as usize).min(cells.len() - 1)].nm) / 10.0
}

/// `poly_len(p, b, pos)` at the same base.
fn poly_len(p: &PNode, cells: &[Cell]) -> i32 {
    match usize::try_from(i64::from(p.offset()) + 1) {
        Ok(pos) if pos < cells.len() - 1 => i32::from(cells[pos].poly),
        _ => 0,
    }
}

// ------------------------------------------------------------------ the callers

/// `consensus_t`.
#[derive(Debug, Clone, Copy, Default)]
struct Cons {
    call: i32,
    het_call: i32,
    het_logodd: i32,
    phred: i32,
    depth: i32,
    discrep: f32,
}

const MAP_SING: [i32; 15] = [0, 5, 5, 5, 5, 1, 5, 5, 5, 2, 5, 5, 3, 5, 4];
const MAP_HET: [i32; 15] = [0, 1, 2, 3, 4, 6, 7, 8, 9, 12, 13, 14, 18, 19, 24];
/// `=ACM GRSV TWYH KDBN *` to `ACGT*N`.
const LMAP: [u8; 32] = [
    5, 0, 1, 5, 2, 5, 5, 5, 3, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
];

/// The shared state of the consensus callers.
struct Model {
    et: ETab,
    recall: ConsProbs,
    precise: ConsProbs,
    /// `recall` and `precise` made ready for whole columns, when the mode asks for them.
    recall_sums: Option<Sums>,
    precise_sums: Option<Sums>,
    ph2err: [f64; 256],
    /// `DBL_MIN_EXP * M_LN2 + 1`.
    min_e_exp: f64,
}

/// A table of 101 values at `i`, refused outside it (ledger D4).
fn tab(t: &[f64; 101], i: i32, log: &mut Log<'_>) -> Result<f64, Fail> {
    match usize::try_from(i).ok().and_then(|u| t.get(u)) {
        Some(&v) => Ok(v),
        None => Err(refuse(
            log,
            &format!(
                "a quality of {i} indexes the probability tables of 101 values (samtools 1.25 \
                 reads outside them here)"
            ),
        )),
    }
}

/// `calculate_consensus_gap5(pos, flags, depth, plp, opts, cons, default_qual, cp)`: the sums
/// over the reads from the tables when the column has them, and literally when not.
fn calculate_consensus_gap5(
    flags: i32,
    pl: &Pile,
    opts: &Opts,
    m: &Model,
    t: &Tables,
    precise: bool,
    log: &mut Log<'_>,
) -> Result<Cons, Fail> {
    let (cp, sums) = if precise {
        (&m.precise, &m.precise_sums)
    } else {
        (&m.recall, &m.recall_sums)
    };
    if flags & CONS_DISCREP == 0
        && let Some((s, depth, none)) = sums.as_ref().and_then(|sums| fast::sums(t, sums))
    {
        return call_column(flags, s, depth, none, &[0.0; 6], m, cp, log);
    }
    let mut s = [0.0f64; 15];
    let mut sums_c = [0.0f64; 6];
    let mut counts = [0i32; 6];
    let td = pl.act.len() as i32; // original depth
    let mut depth = 0;
    for p in &pl.act {
        if i32::from(p.raw) < opts.min_qual {
            continue;
        }
        if p.ref_skip {
            continue;
        }
        let b = &pl.bam[p.id as usize];
        let cells = pl.cells[p.id as usize].as_slice();
        let base4 = p.base4();
        let mut qual = p.raw; // uint8_t qual = p->qual
        if qual == 255 {
            qual = opts.default_qual as u8;
        } else if qual == 0 {
            let Some(q0) = qual_at(b, 0) else {
                return Err(outside(log, b));
            };
            if q0 == 255 {
                qual = opts.default_qual as u8;
            }
        }
        let base = usize::from(LMAP[(base4 & 31) as usize]);
        if flags & CONS_MQUAL != 0 {
            let mut mqual = f64::from(b.core.qual);
            if opts.nm_adjust {
                mqual /= nm_local(p, cells) + 1.0;
                mqual *= 1.0 + 2.0 * (0.5 - f64::from(if td > 30 { 30 } else { td }) / 60.0);
            }
            mqual *= opts.scale_mqual;
            if mqual < f64::from(opts.low_mqual) {
                mqual = f64::from(opts.low_mqual);
            }
            if mqual > f64::from(opts.high_mqual) {
                mqual = f64::from(opts.high_mqual);
            }
            let Some(&pq) = Q2P.get(usize::from(qual)) else {
                return Err(refuse(
                    log,
                    &format!(
                        "a base quality of {qual} indexes the table of 101 error \
                         probabilities (samtools 1.25 reads outside it here)"
                    ),
                ));
            };
            let mi = c_int(mqual);
            let Some(&mm) = usize::try_from(mi).ok().and_then(|u| MQUAL_POW_1M.get(u)) else {
                return Err(refuse(
                    log,
                    &format!(
                        "a mapping quality of {mi} indexes the table of 256 mapping \
                         probabilities (samtools 1.25 reads outside it here)"
                    ),
                ));
            };
            qual = c_int(ph_log(pq + 0.75 * mm - pq * mm)) as u8;
        }
        // quality 0 should never be permitted as it breaks the maths
        if qual < 1 {
            qual = 1;
        }
        let poly = f64::from(poly_len(p, cells));
        let q2x = f64::from(qual) - (poly - 2.0) * cp.poly_mul;
        let qual2 = c_int(if 1.0 > q2x { 1.0 } else { q2x });
        let q = i32::from(qual);
        let xx = tab(&cp.pxx, q, log)?;
        let mm = tab(&cp.p_mm, q, log)? - xx;
        let x_m = tab(&cp.px_m, q, log)? - xx;
        let oo = tab(&cp.poo, qual2, log)? - xx;
        let o_m = tab(&cp.po_m, qual2, log)? - xx;
        let ox = tab(&cp.pox, qual2, log)? - xx;
        let uu = tab(&cp.puu, qual2, log)? - xx;
        let um = tab(&cp.pum, qual2, log)? - xx;
        let mmp = tab(&cp.pmm, qual2, log)? - xx;
        if flags & CONS_DISCREP != 0 {
            let qe = Q2P.get(usize::from(qual)).copied().unwrap_or(0.0);
            sums_c[base] += 1.0 - qe;
        }
        counts[base] += 1;
        match base {
            0 => {
                s[0] += mm;
                s[1] += x_m;
                s[2] += x_m;
                s[3] += x_m;
                s[4] += o_m;
                s[8] += ox;
                s[11] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            1 => {
                s[1] += x_m;
                s[5] += mm;
                s[6] += x_m;
                s[7] += x_m;
                s[8] += o_m;
                s[4] += ox;
                s[11] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            2 => {
                s[2] += x_m;
                s[6] += x_m;
                s[9] += mm;
                s[10] += x_m;
                s[11] += o_m;
                s[4] += ox;
                s[8] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            3 => {
                s[3] += x_m;
                s[7] += x_m;
                s[10] += x_m;
                s[12] += mm;
                s[13] += o_m;
                s[4] += ox;
                s[8] += ox;
                s[11] += ox;
                s[14] += oo;
            }
            4 => {
                s[0] += uu;
                s[1] += uu;
                s[2] += uu;
                s[3] += uu;
                s[4] += um;
                s[5] += uu;
                s[6] += uu;
                s[7] += uu;
                s[8] += um;
                s[9] += uu;
                s[10] += uu;
                s[11] += um;
                s[12] += uu;
                s[13] += um;
                s[14] += mmp;
            }
            _ => {
                // N => equal weight to all A,C,G,T but not a pad
                s[0] += mm;
                s[1] += mm;
                s[2] += mm;
                s[3] += mm;
                s[4] += o_m;
                s[5] += mm;
                s[6] += mm;
                s[7] += mm;
                s[8] += o_m;
                s[9] += mm;
                s[10] += mm;
                s[11] += o_m;
                s[12] += mm;
                s[13] += o_m;
                s[14] += oo;
            }
        }
        depth += 1;
    }
    call_column(flags, s, depth, counts[5], &sums_c, m, cp, log)
}

/// The end of `calculate_consensus_gap5`: the call from the sums `s` over `depth` bases, of
/// which `none` were none of `ACGT*`.
#[allow(clippy::too_many_arguments)]
fn call_column(
    flags: i32,
    mut s: [f64; 15],
    depth: i32,
    none: i32,
    sums_c: &[f64; 6],
    m: &Model,
    cp: &ConsProbs,
    log: &mut Log<'_>,
) -> Result<Cons, Fail> {
    // we've accumulated stats, so now we speculate on the consensus call
    let mut shift = -f64::MAX;
    let mut max = -f64::MAX;
    let mut max_het = -f64::MAX;
    let mut norm = [0.0f64; 15];
    let (mut call, mut het_call) = (0usize, 0usize);
    let (mut tot1, mut tot2) = (0.0f64, 0.0f64);
    for j in 0..15 {
        s[j] += cp.lprior15[j];
        if shift < s[j] {
            shift = s[j];
        }
        // only call pure AA, CC, GG, TT, ** for now
        if j != 0 && j != 5 && j != 9 && j != 12 && j != 14 {
            if max_het < s[j] {
                max_het = s[j];
                het_call = j;
            }
            continue;
        }
        if max < s[j] {
            max = s[j];
            call = j;
        }
    }
    for j in 0..15 {
        s[j] -= shift;
        let Some(e) = m.et.fast_exp(s[j]) else {
            return Err(refuse(
                log,
                "a likelihood is not a number (samtools 1.25 indexes its exp() table with it \
                 here)",
            ));
        };
        s[j] = if s[j] > m.min_e_exp {
            e
        } else {
            f64::MIN_POSITIVE
        };
        norm[j] = 0.0;
    }
    for j in 0..15 {
        norm[j] += tot1;
        norm[14 - j] += tot2;
        tot1 += s[j];
        tot2 += s[14 - j];
    }
    // and store the result
    if depth == 0 || depth == none {
        return Ok(Cons {
            call: 4,
            ..Cons::default()
        });
    }
    let mut cons = Cons {
        depth,
        ..Cons::default()
    };
    if norm[call] == 0.0 {
        norm[call] = f64::MIN_POSITIVE;
    }
    let ph = if s[call] == 1.0 && norm[call] < 0.01 {
        c_int(ph_log(norm[call]) + 0.5)
    } else {
        c_int(ph_log(1.0 - s[call] / (norm[call] + s[call])) + 0.5)
    };
    cons.call = MAP_SING[call];
    cons.phred = if ph < 0 { 0 } else { ph };
    if norm[het_call] == 0.0 {
        norm[het_call] = f64::MIN_POSITIVE;
    }
    let ph = c_int(TENLOG2OVERLOG10 * (fast_log2(s[het_call]) - fast_log2(norm[het_call])) + 0.5);
    cons.het_call = MAP_HET[het_call];
    cons.het_logodd = ph;
    if flags & CONS_DISCREP != 0 {
        let mm = sums_c[0] + sums_c[1] + sums_c[2] + sums_c[3] + sums_c[4];
        let c = if cons.het_logodd > 0 {
            sums_c[(cons.het_call % 5) as usize] + sums_c[(cons.het_call / 5) as usize]
        } else {
            sums_c[cons.call as usize]
        };
        cons.discrep = ((mm - c) / mm.sqrt()) as f32;
    }
    Ok(cons)
}

/// `calculate_consensus_gap5m(...)`.
fn calculate_consensus_gap5m(
    flags: i32,
    pl: &Pile,
    opts: &Opts,
    m: &Model,
    t: &Tables,
    log: &mut Log<'_>,
) -> Result<Cons, Fail> {
    if opts.mode != MODE_MIXED {
        let precise = opts.mode == MODE_PRECISE;
        return calculate_consensus_gap5(flags, pl, opts, m, t, precise, log);
    }
    // EXPERIMENTAL: mixed mode
    let cons_p = calculate_consensus_gap5(flags, pl, opts, m, t, true, log)?;
    let mut cons_r = calculate_consensus_gap5(flags, pl, opts, m, t, false, log)?;
    let mut cons = cons_p;
    if cons_p.phred > 0 && cons_r.phred > 0 && cons_p.call == cons_r.call {
        cons.phred += 20.min(cons_r.phred);
    } else if cons_p.het_logodd >= 0 && cons_r.het_logodd >= 0 && cons_p.het_call == cons_r.het_call
    {
        cons.het_logodd += 20.min(cons_r.het_logodd);
    } else if cons_p.het_logodd >= 0 {
        let q2 = cons_r.phred.max(cons_r.het_logodd);
        cons.het_logodd = 1.max(cons.het_logodd - q2 / 2);
    } else if cons_r.het_logodd >= 70 {
        let q1 = cons_p.phred;
        let q2 = cons_r.het_logodd;
        cons = cons_r;
        let a = f64::from((q2 - q1 * 2) / 2);
        let b = 1.0 + f64::from(q2) / (f64::from(q1) + 1.0);
        let mx = if a > b { a } else { b };
        cons.het_logodd = c_int(if 15.0 < mx { 15.0 } else { mx });
    } else if cons_r.het_logodd >= 0 {
        let q1 = cons_p.phred;
        let q2 = cons_r.het_logodd;
        cons = cons_r;
        let x = f64::from(q2) - 0.3 * f64::from(q1);
        let mx = if 1.0 > x { 1.0 } else { x };
        cons.het_logodd =
            c_int(mx + 5.0 * f64::from(i32::from(cons_p.het_call == cons_r.het_call)));
        cons.phred = 0;
    } else if cons_r.het_logodd < 0 {
        cons_r.phred /= 2;
        if cons_r.phred > cons_p.phred {
            cons = cons_r;
        }
        cons.phred = 10.max(cons.phred);
    }
    Ok(cons)
}

const SEQI2A: [u64; 16] = [0, 8, 0, 4, 0, 4, 0, 2, 0, 4, 0, 2, 0, 2, 0, 1];
const SEQI2C: [u64; 16] = [0, 0, 8, 4, 0, 0, 4, 2, 0, 0, 4, 2, 0, 0, 2, 1];
const SEQI2G: [u64; 16] = [0, 0, 0, 0, 8, 4, 4, 1, 0, 0, 0, 0, 4, 2, 2, 1];
const SEQI2T: [u64; 16] = [0, 0, 0, 0, 0, 0, 0, 0, 8, 4, 4, 2, 8, 2, 2, 1];

/// `calculate_consensus_simple(plp, opts, &qual)`: the call and its quality.
fn calculate_consensus_simple(pl: &Pile, opts: &Opts) -> (u8, i32) {
    let mut tot_depth = 0i32;
    let mut freq = [0i32; 17];
    let mut score = [0u64; 17];
    for p in &pl.act {
        let q = i32::from(p.raw);
        if q < opts.min_qual {
            continue;
        }
        let b = p.base4();
        let w = |t: &[u64; 16]| -> i64 {
            (t[b as usize] as i64).wrapping_mul(if opts.use_qual { i64::from(q) } else { 1 })
        };
        if b < 16 {
            for (slot, t) in [(1, &SEQI2A), (2, &SEQI2C), (4, &SEQI2G), (8, &SEQI2T)] {
                let qv = w(t) as i32;
                freq[slot] += i32::from(qv != 0);
                score[slot] =
                    score[slot].wrapping_add(if qv != 0 { i64::from(qv) as u64 } else { 0 });
            }
        } else {
            freq[16] += 1;
            score[16] =
                score[16].wrapping_add(i64::from(8 * if opts.use_qual { q } else { 1 }) as u64);
        }
        tot_depth += 1;
    }
    let _ = freq;
    // total usable depth
    let mut tscore: u64 = 0;
    for i in 0..5 {
        tscore = tscore.wrapping_add(score[1 << i]);
    }
    // best and second best potential calls
    let (mut call1, mut call2) = (15usize, 15usize);
    let (mut score1, mut score2) = (0u64, 0u64);
    for i in 0..5 {
        let c = 1usize << i; // A C G T *
        if score1 < score[c] {
            score2 = score1;
            call2 = call1;
            score1 = score[c];
            call1 = c;
        } else if score2 < score[c] {
            score2 = score[c];
            call2 = c;
        }
    }
    let mut used_score = score1;
    let mut used_base = call1;
    if score2 as f64 >= opts.het_fract * score1 as f64 && opts.ambig {
        used_base |= call2;
        used_score = used_score.wrapping_add(score2);
    }
    if tot_depth < opts.min_depth || (used_score as f64) < opts.call_fract * tscore as f64 {
        used_base = if call1 == 16 { 16 } else { 0 }; // * or N
    }
    const HET: &[u8; 32] = b"NACMGRSVTWYHKDBN*ac?g???t???????";
    let qual = if used_base != 0 {
        c_int(100.0 * used_score as f64 / tscore as f64)
    } else {
        0
    };
    (HET[used_base & 31], qual)
}

/// `consensus_base(opts, p, pos, depth, &base, &qual)`.
fn consensus_base(
    opts: &Opts,
    m: &Model,
    t: &Tables,
    pl: &Pile,
    log: &mut Log<'_>,
) -> Result<(u8, i32), Fail> {
    if opts.mode != MODE_SIMPLE {
        let flags = if opts.use_mqual { CONS_MQUAL } else { 0 };
        let cons = calculate_consensus_gap5m(flags, pl, opts, m, t, log)?;
        let (mut cb, mut cq);
        if cons.depth < opts.min_depth && cons.call != 4 {
            cb = b'N';
            cq = 0;
        } else if cons.het_logodd > 0 && opts.ambig {
            cb = b"AMRWaMCSYcRSGKgWYKTtacgt*"[cons.het_call as usize];
            cq = cons.het_logodd;
        } else {
            cb = b"ACGT*"[cons.call as usize];
            cq = cons.phred;
        }
        if cq < opts.cons_cutoff && cb != b'*' && cons.het_call % 5 != 4 && cons.het_call / 5 != 4 {
            cb = b'N';
            cq = 0;
        }
        Ok((cb, cq))
    } else {
        Ok(calculate_consensus_simple(pl, opts))
    }
}

// ------------------------------------------------------------------ output

/// `opts->fp_out`.
enum Out<'a> {
    Std(&'a mut dyn Write),
    File(crate::util::TextFile),
}

impl Write for Out<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            Out::Std(w) => w.write(buf),
            Out::File(f) => f.write(buf),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Out::Std(w) => w.flush(),
            Out::File(f) => f.flush(),
        }
    }
}

/// The per-run state of `ctx` and `thread_data_t` (serial).
struct Ctx<'a, 'o> {
    opts: &'a Opts,
    model: &'a Model,
    /// The quality tables of the Bayesian caller, and its column.
    tables: Tables,
    h: &'a SamHdr,
    out: &'a mut Out<'o>,
    /// A write to the output failed (C's `fwrite` / `fprintf` result).
    write_err: bool,
    fp: HtsFile<'a>,
    hdr_rd: SamHdr,
    fai: Option<Faidx<'static>>,
    ks_ins_seq: Vec<u8>,
    ks_ins_qual: Vec<u8>,
    ks_ins_start: i64,
    first_pos: i64,
    last_pos: i64,
    last_tid: i32,
    iter: Option<HtsItr>,
    /// `tdata->ref` (`None` = NULL), its tid and length; `c->ref` is set (`has_ref`).
    tref: Option<Vec<u8>>,
    tref_tid: i32,
    tref_len: i64,
    has_ref: bool,
    /// The line of a column, for its memory.
    line: Vec<u8>,
}

impl Ctx<'_, '_> {
    fn put(&mut self, v: &[u8]) {
        if self.out.write_all(v).is_err() {
            self.write_err = true;
        }
    }

    /// `update_ref(c, tid)`: >= 0 (the length), -1 on failure.
    fn update_ref(&mut self, tid: i32, log: &mut Log<'_>) -> i64 {
        if self.opts.ref_fn.is_none() {
            return 0;
        }
        if tid == self.tref_tid && self.tref.is_some() {
            self.has_ref = true;
            return self.tref_len;
        }
        self.tref = None;
        self.tref_tid = tid;
        self.has_ref = false;
        let Some(chr) = self.h.tid2name(tid).map(<[u8]>::to_vec) else {
            return -1;
        };
        let Some(fai) = self.fai.as_mut() else {
            return -1;
        };
        let (s, len) = fai.fetch64(&chr, log);
        let Some(s) = s else {
            return -1;
        };
        self.tref = Some(s);
        self.tref_len = len;
        self.has_ref = true;
        len
    }

    /// `c->ref[i]`: refused outside the sequence (ledger D4).
    fn ref_at(&self, i: i64, log: &mut Log<'_>) -> Result<u8, Fail> {
        let r = self.tref.as_deref().unwrap_or(&[]);
        match usize::try_from(i).ok().and_then(|u| r.get(u)) {
            Some(&c) if i < self.tref_len => Ok(c),
            _ => Err(refuse(
                log,
                &format!(
                    "position {} lies outside the reference sequence of {} bases (samtools \
                     1.25 reads outside its buffer here)",
                    i + 1,
                    self.tref_len
                ),
            )),
        }
    }

    /// `ks_expand` of both strings by `n` bytes, C's -1 when there is no room (the length comes
    /// from the header or a position of the file, ledger D15).
    fn expand(&mut self, n: i64) -> Result<(), Fail> {
        let ok = crate::util::expand(&mut self.ks_ins_seq, n)
            && crate::util::expand(&mut self.ks_ins_qual, n);
        if ok { Ok(()) } else { Err(Fail::C) }
    }

    /// `dump_fastq(opts, name, seq, seq_l, qual, qual_l)`.
    fn dump_fastq(&mut self, name: &[u8], seq: &[u8], qual: &[u8]) {
        let seq_l = seq.len();
        if seq_l == 0 {
            return;
        }
        let fq = self.opts.fmt == Fmt::Fastq;
        let ll = self.opts.line_len as usize;
        let mut v = vec![if fq { b'@' } else { b'>' }];
        v.extend_from_slice(name);
        v.push(b'\n');
        self.put(&v);
        let mut i = 0;
        while i < seq_l {
            let n = ll.min(seq_l - i);
            let mut v = seq[i..i + n].to_vec();
            v.push(b'\n');
            self.put(&v);
            i += ll;
        }
        if fq {
            self.put(b"+\n");
            let mut i = 0;
            while i < seq_l {
                let n = ll.min(seq_l - i);
                let mut v = qual.get(i..i + n).unwrap_or(&[]).to_vec();
                // %.*s stops at a NUL
                if let Some(z) = v.iter().position(|&c| c == 0) {
                    v.truncate(z);
                }
                v.push(b'\n');
                self.put(&v);
                i += ll;
            }
        }
    }

    /// `empty_pileup2(c, h, tid, 0, start, end)`.
    fn empty_pileup2(
        &mut self,
        tid: i32,
        start: i64,
        end: i64,
        log: &mut Log<'_>,
    ) -> Result<(), Fail> {
        let name = self
            .h
            .tid2name(tid)
            .map_or_else(|| b"(null)".to_vec(), <[u8]>::to_vec);
        let mut err = false;
        let mut rseq = false;
        if self.opts.ref_fn.is_some() {
            err |= self.update_ref(tid, log) <= 0;
            if !err {
                rseq = true;
            }
        }
        let mut i = start;
        let mut v = name;
        v.push(b'\t');
        let name_len = v.len();
        while i < end {
            let c = if rseq { self.ref_at(i, log)? } else { b'N' };
            v.truncate(name_len);
            kputll(i + 1, &mut v);
            v.extend_from_slice(&[b'\t', b'0', b'\t', b'0', b'\t', c]);
            v.extend_from_slice(b"\t0\t*\t*\n");
            self.put(&v);
            i += 1;
        }
        if err { Err(Fail::C) } else { Ok(()) }
    }
}

/// The client of `pileup_loop` for the two output kinds.
struct Client<'c, 'a, 'o> {
    c: &'c mut Ctx<'a, 'o>,
    pileup: bool,
}

impl PlClient for Client<'_, '_, '_> {
    /// `readaln2`.
    fn fetch(&mut self, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
        let c = &mut *self.c;
        loop {
            let ret = match c.iter.as_mut() {
                Some(it) => sam_itr_next(&mut c.fp, it, &mut c.hdr_rd, b, log),
                None => c.fp.read1(&mut c.hdr_rd, b, log),
            };
            if ret < 0 {
                return ret;
            }
            let f = i32::from(b.core.flag);
            let o = c.opts;
            if o.incl_flags != 0 && f & o.incl_flags == 0 {
                continue;
            }
            if o.excl_flags != 0 && f & o.excl_flags != 0 {
                continue;
            }
            if i32::from(b.core.qual) < o.min_mqual {
                continue;
            }
            return ret;
        }
    }

    fn init(&mut self, b: &mut Bam1, sc: &mut Scratch, log: &mut Log<'_>) -> Option<i32> {
        let o = self.c.opts;
        let seq = b.data.get(b.seq_offset()..b.qual_offset()).unwrap_or(&[]);
        sc.unpack(seq, usize::try_from(b.core.l_qseq).unwrap_or(0));
        if o.mode == MODE_SIMPLE {
            sc.nm.clear();
            return None;
        }
        Some(nm_init(o, &self.c.model.ph2err, b, sc, log).unwrap_or(-1))
    }

    fn column(
        &mut self,
        pl: &Pile,
        pos: i64,
        nth: i32,
        _is_insert: i32,
        log: &mut Log<'_>,
    ) -> Result<i32, Fail> {
        let r = if self.pileup {
            basic_pileup(self.c, pl, pos, nth, log)
        } else {
            basic_fasta(self.c, pl, pos, nth, log)
        };
        match r {
            Ok(()) => Ok(0),
            Err(Fail::C) => Ok(-1),
            Err(e) => Err(e),
        }
    }

    fn tables(&mut self) -> Option<&mut Tables> {
        (self.c.opts.mode != MODE_SIMPLE).then_some(&mut self.c.tables)
    }
}

/// `basic_pileup(cd, fp, h, p, depth, pos, nth, is_insert)`.
fn basic_pileup(
    c: &mut Ctx<'_, '_>,
    pl: &Pile,
    pos: i64,
    nth: i32,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    let opts = c.opts;
    let tid = pl.tid();
    if !opts.show_ins && nth != 0 {
        return Ok(());
    }
    if let Some(it) = &c.iter
        && (it.beg >= pos || it.end < pos)
    {
        return Ok(());
    }
    if opts.all_bases != 0 {
        if tid != c.last_tid && c.last_tid >= -1 {
            if c.last_tid >= 0 {
                // remainder of the previous ref
                let mut len = c.h.tid2len(c.last_tid);
                if let Some(it) = &c.iter {
                    len = it.end.min(len);
                }
                let (lt, lp) = (c.last_tid, c.last_pos);
                c.empty_pileup2(lt, lp, len, log)?;
            }
            c.last_pos = c.iter.as_ref().map_or(0, |it| it.beg);
        }
        // any refs between last_tid and tid
        if c.iter.is_none() && tid > c.last_tid && opts.all_bases > 1 {
            loop {
                c.last_tid += 1;
                if c.last_tid >= tid {
                    break;
                }
                let len = c.h.tid2len(c.last_tid);
                let lt = c.last_tid;
                c.empty_pileup2(lt, 0, len, log)?;
            }
        }
        // any gaps in this ref (same tid) or at the start of this new tid
        if c.last_pos >= 0 && pos > c.last_pos + 1 {
            let lp = c.last_pos;
            c.empty_pileup2(tid, lp, pos - 1, log)?;
        } else if c.last_pos < 0 {
            let beg = c.iter.as_ref().map_or(0, |it| it.beg);
            c.empty_pileup2(tid, beg, pos - 1, log)?;
        }
        // Ledger D17: everything in front of `pos` is written now. C notes that only for a
        // column it prints; at one it leaves out (a deletion, `--show-del no`) it writes the
        // gap a second time at the next one, so a deletion or intron of L bases costs L * L / 2
        // lines, each position again and again
        c.last_pos = c.last_pos.max(pos - 1);
        c.last_tid = tid;
    }
    let (cb, cq) = consensus_base(opts, c.model, &c.tables, pl, log)?;
    if !opts.show_del && cb == b'*' {
        return Ok(());
    }
    // ref, pos, nth, score, seq, qual
    let mut ks = std::mem::take(&mut c.line);
    ks.clear();
    ks.extend_from_slice(c.h.tid2name(tid).unwrap_or(b"(null)"));
    for v in [pos as i32, nth, pl.act.len() as i32] {
        ks.push(b'\t');
        kputll(i64::from(v), &mut ks);
    }
    ks.extend_from_slice(&[b'\t', cb, b'\t']);
    kputll(i64::from(cq), &mut ks);
    ks.push(b'\t');
    ks.extend(pl.act.iter().map(|p| {
        let base = CODE_BASE[usize::from(p.code)];
        match (p.b_is_rev, base) {
            (true, b'*') => b'#',
            (true, _) => base.to_ascii_lowercase(),
            (false, _) => base,
        }
    }));
    ks.push(b'\t');
    ks.extend(pl.act.iter().map(|p| p.raw.min(93) + 33));
    ks.push(b'\n');
    c.put(&ks);
    c.line = ks;
    if c.write_err {
        return Err(Fail::C);
    }
    c.last_pos = pos;
    c.last_tid = tid;
    Ok(())
}

/// `basic_fasta(cd, fp, h, p, depth, pos, nth, is_insert)`.
fn basic_fasta(
    c: &mut Ctx<'_, '_>,
    pl: &Pile,
    pos: i64,
    nth: i32,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    let opts = c.opts;
    let tid = pl.tid();
    if !opts.show_ins && nth != 0 {
        return Ok(());
    }
    if let Some(it) = &c.iter
        && (it.beg >= pos || it.end < pos)
    {
        return Ok(());
    }
    if c.first_pos > pos {
        c.first_pos = pos;
    }
    // next_ref:
    loop {
        if tid == c.last_tid {
            break;
        }
        if c.last_tid != -1 {
            if opts.all_bases != 0 {
                // fill in the remainder of the previous reference
                let n = if let Some(it) = &c.iter {
                    c.last_pos = c.last_pos.max(it.beg - 1);
                    it.end
                } else {
                    HTS_POS_MAX
                };
                let n = n.min(c.h.tid2len(c.last_tid)) - c.last_pos;
                if n > 0 {
                    c.expand(n)?;
                    if c.has_ref {
                        let lt = c.last_tid;
                        if c.update_ref(lt, log) < 0 {
                            return Err(Fail::C);
                        }
                        for i in 0..n {
                            let b = c.ref_at(c.last_pos + i, log)?;
                            c.ks_ins_seq.push(b);
                            c.ks_ins_qual.push((opts.ref_qual + 33) as u8);
                        }
                    } else {
                        for _ in 0..n {
                            c.ks_ins_seq.push(b'N');
                            c.ks_ins_qual.push(b'!');
                        }
                    }
                }
            }
            let name = c.h.tid2name(c.last_tid).unwrap_or(b"(null)").to_vec();
            let seq = std::mem::take(&mut c.ks_ins_seq);
            let qual = std::mem::take(&mut c.ks_ins_qual);
            c.dump_fastq(&name, &seq, &qual);
            c.ks_ins_seq = seq;
            c.ks_ins_qual = qual;
        }
        if c.update_ref(tid, log) < 0 {
            return Err(Fail::C);
        }
        c.ks_ins_seq.clear();
        c.ks_ins_qual.clear();
        if c.iter.is_none() && opts.all_bases > 1 && {
            c.last_tid += 1;
            c.last_tid < tid
        } {
            c.last_pos = 0;
            continue;
        }
        c.last_tid = tid;
        c.last_pos = match &c.iter {
            Some(it) => {
                if opts.all_bases != 0 {
                    it.beg
                } else {
                    pos - 1
                }
            }
            None => {
                if opts.all_bases != 0 {
                    0
                } else {
                    pos - 1
                }
            }
        };
        break;
    }
    let (cb, cq) = consensus_base(opts, c.model, &c.tables, pl, log)?;
    if !opts.show_del && cb == b'*' {
        c.last_pos = pos;
        c.last_tid = tid;
        return Ok(());
    }
    if opts.mark_ins && nth != 0 && cb != b'*' {
        c.ks_ins_seq.push(b'_');
        c.ks_ins_qual.push(b'_');
    }
    // append the consensus base/qual to the seqs
    if pos > c.last_pos && (c.last_pos > 0 || opts.all_bases != 0) {
        let n = pos - (c.last_pos + 1);
        c.expand(n + 1)?;
        if c.update_ref(tid, log) < 0 {
            return Err(Fail::C);
        }
        if c.has_ref {
            // last bases of the previous reference
            for i in 0..n.max(0) {
                let b = c.ref_at(c.last_pos + i, log)?;
                c.ks_ins_seq.push(b);
                if opts.fmt == Fmt::Fastq {
                    c.ks_ins_qual.push((opts.ref_qual + 33) as u8);
                }
            }
        } else {
            for _ in 0..n.max(0) {
                c.ks_ins_seq.push(b'N');
                if opts.fmt == Fmt::Fastq {
                    c.ks_ins_qual.push(b'!');
                }
            }
        }
        if opts.fmt != Fmt::Fastq {
            // C adds the length to qual->l without writing the bytes (they are never shown)
            let l = c.ks_ins_qual.len() + n.max(0) as usize;
            c.ks_ins_qual.resize(l, 0);
        }
    }
    if (nth != 0 && opts.show_ins && cb != b'*')
        || cb != b'*'
        || (pos > c.last_pos && opts.show_del)
    {
        if c.ks_ins_start == -1 {
            c.ks_ins_start = c.ks_ins_seq.len() as i64;
        }
        c.ks_ins_seq.push(cb);
        c.ks_ins_qual
            .push((cq.min(i32::from(b'~' - b'!')) + 33) as u8);
    }
    c.last_pos = pos;
    c.last_tid = tid;
    Ok(())
}

/// `next_interval(rl, nregs, &curr_reg, &curr_int, &chr, &start, &end)`.
fn next_interval(
    rl: &[opaqs_hts::itr::RegList],
    curr_reg: &mut usize,
    curr_int: &mut usize,
) -> Option<(i32, i64, i64)> {
    let r = rl.get(*curr_reg)?;
    let (beg, end) = r.intervals[*curr_int];
    let chr = r.tid;
    *curr_int += 1;
    if *curr_int >= r.intervals.len() {
        *curr_int = 0;
        *curr_reg += 1;
    }
    Some((chr, beg, end))
}

/// `fill_reglist_tid(h, rl, &nregs)`.
fn fill_reglist_tid(
    h: &mut SamHdr,
    rl: Vec<opaqs_hts::itr::RegList>,
    log: &mut Log<'_>,
) -> Result<Vec<opaqs_hts::itr::RegList>, ()> {
    let mut out = Vec::with_capacity(rl.len());
    for mut r in rl {
        let name = r.reg.clone().unwrap_or_default();
        let tid = h.name2tid(&name, log);
        if tid < 0 {
            if tid < -1 {
                log.error("fill_reglist_tid", "Failed to parse header");
                return Err(());
            }
            log.warning(
                "fill_reglist_tid",
                format!(
                    "Region '{}' specifies an unknown reference name",
                    String::from_utf8_lossy(&name)
                ),
            );
        } else {
            r.tid = tid;
            out.push(r);
        }
    }
    Ok(out)
}

/// `pileup_loop_serial(opts)`: `Err` where C returns -1.
fn pileup_loop_serial(
    c: &mut Ctx<'_, '_>,
    idx: Option<&opaqs_hts::index::Index>,
    log: &mut Log<'_>,
) -> Result<(), Fail> {
    let opts = c.opts;
    let mut reglist: Vec<opaqs_hts::itr::RegList> = Vec::new();
    let (mut reg_num, mut reg_ivl) = (0usize, 0usize);
    let mut h_rd = c.hdr_rd.clone();
    if let Some(bed) = &opts.bed {
        let Some(rl) = bed_reglist(bed, ALL) else {
            return Err(Fail::C);
        };
        let Ok(rl) = fill_reglist_tid(&mut h_rd, rl, log) else {
            return Err(Fail::C);
        };
        if rl.is_empty() {
            return Err(Fail::C);
        }
        reglist = rl;
    } else if let Some(reg) = &opts.reg {
        // ledger D17: "." is the whole file, as in `view`. C reads every record, takes the
        // iterator's empty 0 to 0 for the region asked for and writes nothing, exit status 0
        let whole_file = reg == "." && idx.is_some();
        let it = idx
            .filter(|_| !whole_file)
            .and_then(|idx| sam_itr_querys_fp(idx, &mut c.fp, &mut h_rd, reg.as_bytes(), log));
        if it.is_none() && !whole_file {
            let m = format!("Failed to parse region \"{reg}\"");
            print_error(c.out, log.err(), "consensus", m.as_bytes());
            return Err(Fail::C);
        }
        c.iter = it;
    }
    c.hdr_rd = h_rd;
    let nregs = reglist.len();
    loop {
        if !reglist.is_empty() {
            // reset the context
            c.ks_ins_seq.clear();
            c.ks_ins_qual.clear();
            c.last_tid = -1;
            c.last_pos = -1;
            c.iter = None;
            let Some((chr, start, end)) = next_interval(&reglist, &mut reg_num, &mut reg_ivl)
            else {
                break; // no more regions
            };
            let tlen = i64::from(c.h.target_len.get(chr as usize).copied().unwrap_or(0));
            if start > end || start > tlen {
                let name =
                    String::from_utf8_lossy(c.h.tid2name(chr).unwrap_or(b"(null)")).into_owned();
                let _ = writeln!(
                    log.err(),
                    "[consensus] Warning: Invalid region \"{name}:{start}-{end}\""
                );
                if reg_num < nregs {
                    continue;
                }
                break;
            }
            let start = start.max(0);
            let end = end.min(tlen);
            c.iter =
                idx.and_then(|idx| sam_itr_queryi_fp(Some(idx), &mut c.fp, chr, start, end, log));
            let Some(it) = &c.iter else {
                let name =
                    String::from_utf8_lossy(c.h.tid2name(chr).unwrap_or(b"(null)")).into_owned();
                let m = format!("Failed to find region \"{name}:{start}-{end}\"");
                print_error(c.out, log.err(), "consensus", m.as_bytes());
                return Err(Fail::C);
            };
            c.last_pos = it.beg;
        }
        if opts.fmt == Fmt::Pileup {
            pileup_loop(&mut Client { c, pileup: true }, log)?;
            if opts.all_bases != 0 {
                let tid = c.iter.as_ref().map_or(c.last_tid, |it| it.tid);
                let mut len = c.h.tid2len(tid);
                let mut pos = c.last_pos;
                if let Some(it) = &c.iter {
                    len = it.end.min(len);
                    pos = it.beg.max(pos);
                }
                c.empty_pileup2(tid, pos, len, log)?;
            }
            while c.iter.is_none() && opts.all_bases > 1 && {
                c.last_tid += 1;
                (c.last_tid as usize) < c.h.n_targets()
            } {
                let len = i64::from(c.h.tid2len(c.last_tid) as i32);
                let lt = c.last_tid;
                c.empty_pileup2(lt, 0, len, log)?;
            }
        } else {
            pileup_loop(&mut Client { c, pileup: false }, log)?;
            // next_ref_q:
            loop {
                if opts.all_bases != 0 {
                    // fill out the terminator
                    let tid = c.iter.as_ref().map_or(c.last_tid, |it| it.tid);
                    let mut len = c.h.tid2len(tid);
                    let mut pos = c.last_pos;
                    if let Some(it) = &c.iter {
                        len = it.end.min(len);
                        pos = it.beg.max(pos);
                        c.last_tid = it.tid;
                    }
                    if pos < len {
                        let lt = c.last_tid;
                        if c.update_ref(lt, log) < 0 {
                            return Err(Fail::C);
                        }
                        c.expand(len - pos)?;
                        while pos < len {
                            pos += 1;
                            let (b, q) = if c.has_ref {
                                (c.ref_at(pos - 1, log)?, opts.ref_qual + 33)
                            } else {
                                (b'N', 33)
                            };
                            c.ks_ins_seq.push(b);
                            c.ks_ins_qual.push(q as u8);
                        }
                    }
                }
                if c.last_tid >= 0 {
                    let tid = c.iter.as_ref().map_or(c.last_tid, |it| it.tid);
                    let len = c.h.tid2len(tid) as i32;
                    let nm = c.h.tid2name(c.last_tid).unwrap_or(b"(null)").to_vec();
                    let name: Vec<u8> = match &c.iter {
                        Some(it) if it.beg > 0 || it.end < i64::from(len) => {
                            let mut v = nm;
                            v.extend_from_slice(
                                format!(":{}-{}", it.beg + 1, it.end.min(i64::from(len)))
                                    .as_bytes(),
                            );
                            v
                        }
                        _ => nm,
                    };
                    let name = &name[..name.len().min(1023)];
                    let seq = std::mem::take(&mut c.ks_ins_seq);
                    let qual = std::mem::take(&mut c.ks_ins_qual);
                    c.dump_fastq(name, &seq, &qual);
                    c.ks_ins_seq = seq;
                    c.ks_ins_qual = qual;
                }
                if c.iter.is_none() && opts.all_bases > 1 && {
                    c.last_tid += 1;
                    (c.last_tid as usize) < c.h.n_targets()
                } {
                    c.last_pos = 0;
                    c.ks_ins_seq.clear();
                    c.ks_ins_qual.clear();
                    continue;
                }
                break;
            }
        }
        if reg_num >= nregs {
            break;
        }
    }
    if c.write_err {
        return Err(Fail::C);
    }
    Ok(())
}

// ------------------------------------------------------------------ main

fn usage_exit(fp: &mut dyn Write) {
    let mut s = String::new();
    s.push_str("Usage: samtools consensus [options] <in.bam>\n");
    s.push_str("\nOptions:\n");
    s.push_str("  -r, --region REG      Limit query to REG. Requires an index\n");
    s.push_str("      --regions-file FILE\n                        Output regions listed in the BED FILE\n");
    s.push_str("  -f, --format FMT      Output in format FASTA, FASTQ or PILEUP [FASTA]\n");
    s.push_str("  -l, --line-len INT    Wrap FASTA/Q at line length INT [70]\n");
    s.push_str("  -o, --output FILE     Output consensus to FILE\n");
    s.push_str(
        "  -m, --mode STR        Switch consensus mode to \"simple\"/\"bayesian\" [bayesian]\n",
    );
    s.push_str("  -a                    Output all bases (start/end of reference)\n");
    s.push_str("  --rf, --incl-flags STR|INT\n");
    s.push_str("                        Only include reads with any flag bit set [0]\n");
    s.push_str("  --ff, --excl-flags STR|INT\n");
    s.push_str("                        Exclude reads with any flag bit set\n");
    s.push_str("                        [UNMAP,SECONDARY,QCFAIL,DUP]\n");
    s.push_str("  --min-MQ INT          Exclude reads with mapping quality below INT [0]\n");
    s.push_str("  --min-BQ INT          Exclude reads with base quality below INT [0]\n");
    s.push_str("  --show-del yes/no     Whether to show deletion as \"*\" [no]\n");
    s.push_str("  --show-ins yes/no     Whether to show insertions [yes]\n");
    s.push_str("  --mark-ins            Add '+' before every inserted base/qual [off]\n");
    s.push_str("  -A, --ambig           Enable IUPAC ambiguity codes [off]\n");
    s.push_str("  -d, --min-depth INT   Minimum depth of INT [1]\n");
    s.push_str("  -Z, --block-size INT  Size of chromosome block (bp) when threading [100000]\n");
    s.push_str("      --ref-qual INT    QUAL to use for reference bases [0]\n");
    s.push_str("\nFor simple consensus mode:\n");
    s.push_str("  -q, --(no-)use-qual   Use quality values in calculation [off]\n");
    s.push_str("  -c, --call-fract INT  At least INT portion of bases must agree [0.75]\n");
    s.push_str("  -H, --het-fract INT   Minimum fraction of 2nd-most to most common base [0.15]\n");
    s.push_str("\nFor default \"Bayesian\" consensus mode:\n");
    s.push_str("  -C, --cutoff C        Consensus cutoff quality C [10]\n");
    s.push_str("      --(no-)adj-qual   Modify quality with local minima [on]\n");
    s.push_str("      --(no-)use-MQ     Use mapping quality in calculation [on]\n");
    s.push_str("      --(no-)adj-MQ     Modify mapping quality by local NM [on]\n");
    s.push_str("      --NM-halo INT     Size of window for NM count in --adj-MQ [50]\n");
    s.push_str("      --scale-MQ FLOAT  Scale mapping quality by FLOAT [1.00]\n");
    s.push_str("      --low-MQ  INT     Cap minimum mapping quality [1]\n");
    s.push_str("      --high-MQ INT     Cap maximum mapping quality [60]\n");
    s.push_str("      --P-het FLOAT     Probability of heterozygous site[1.0e-03]\n");
    s.push_str("      --P-indel FLOAT   Probability of indel sites[2.0e-04]\n");
    s.push_str("      --het-scale FLOAT Heterozygous SNP probability multiplier[1.0e+00]\n");
    s.push_str("  -p, --homopoly-fix    Spread low-qual bases to both ends of homopolymers\n");
    s.push_str("      --homopoly-score FLOAT\n");
    let mut g = Vec::new();
    put_g_prec(P_HOMOPOLY, 6, &mut g);
    s.push_str(&format!(
        "                        Qual fraction adjustment for -p option [{}]\n",
        String::from_utf8_lossy(&g)
    ));
    s.push_str("  -t, --qual-calibration FILE / :config (see man page)\n");
    s.push_str("                        Load quality calibration file\n");
    s.push('\n');
    s.push_str("  -X, --config STR      Use pre-defined configuration set. STR from:\n");
    s.push_str("                        hiseq, hifi, r10.4_sup, r10.4_dup and ultima\n");
    s.push_str("\nGlobal options:\n");
    s.push_str("      --input-fmt-option OPT[=VAL]\n");
    s.push_str("               Specify a single input file format option in the form\n");
    s.push_str("               of OPTION or OPTION=VALUE\n");
    s.push_str("  -T, --reference FILE\n");
    s.push_str("               Reference sequence FASTA FILE [null]\n");
    s.push_str("  -@, --threads INT\n");
    s.push_str("               Number of additional decompression threads to use [0]\n");
    s.push_str("      --verbosity INT\n");
    s.push_str("               Set level of verbosity\n");
    let _ = fp.write_all(s.as_bytes());
}

/// `atof`: `strtod` of the longest valid prefix, 0 without one.
fn atof(s: &str) -> f64 {
    opaqs_hts::sam::strtod(s.as_bytes(), 0).0
}

/// The options before the command line is read.
fn default_opts() -> Opts {
    Opts {
        reg: None,
        use_qual: false,
        min_qual: 0,
        adj_qual: true,
        use_mqual: true,
        scale_mqual: 1.00,
        nm_adjust: true,
        nm_halo: 50,
        sc_cost: 60,
        low_mqual: 1,
        high_mqual: 60,
        min_depth: 1,
        call_fract: 0.75,
        het_fract: 0.5,
        mode: MODE_RECALL,
        fmt: Fmt::Fasta,
        cons_cutoff: 10,
        ambig: false,
        line_len: 70,
        default_qual: 10,
        all_bases: 0,
        show_del: false,
        show_ins: true,
        mark_ins: false,
        excl_flags: i32::from(BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP),
        incl_flags: 0,
        min_mqual: 0,
        p_het: P_HET,
        p_indel: P_INDEL,
        het_scale: P_HET_SCALE,
        homopoly_fix: 0.0,
        homopoly_redux: 0.01,
        qcal: set_qcal(QCAL_FLAT),
        ref_fn: None,
        ref_qual: 0,
        bed: None,
    }
}

/// The tables of the callers (`consensus_init` as `main_consensus` calls it).
fn make_model(o: &Opts) -> Model {
    let mut recall = ConsProbs::default();
    let mut precise = ConsProbs::default();
    if o.mode != MODE_SIMPLE {
        if o.mode == MODE_PRECISE {
            precise = consensus_init(
                o.p_het,
                o.p_indel,
                0.3 * o.het_scale,
                o.homopoly_redux,
                &o.qcal,
                MODE_PRECISE,
            );
        }
        if o.mode == MODE_MIXED {
            precise = consensus_init(
                o.p_het.powf(0.7),
                o.p_indel.powf(0.7),
                0.3 * o.het_scale,
                o.homopoly_redux,
                &o.qcal,
                MODE_PRECISE,
            );
        }
        recall = consensus_init(
            o.p_het,
            o.p_indel,
            o.het_scale,
            if o.mode == MODE_RECALL {
                o.homopoly_redux
            } else {
                0.01
            },
            &o.qcal,
            MODE_RECALL,
        );
    }
    let mut ph2err = [0.0f64; 256];
    for (i, v) in ph2err.iter_mut().enumerate() {
        *v = 10f64.powf(i as f64 / -10.0);
    }
    Model {
        et: ETab::new(),
        recall_sums: (!matches!(o.mode, MODE_SIMPLE | MODE_PRECISE)).then(|| Sums::new(&recall)),
        precise_sums: matches!(o.mode, MODE_PRECISE | MODE_MIXED).then(|| Sums::new(&precise)),
        recall,
        precise,
        ph2err,
        min_e_exp: f64::from(f64::MIN_EXP) * 2f64.ln() + 1.0,
    }
}

/// `main_consensus`.
#[allow(clippy::too_many_lines)]
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut o = default_opts();
    let mut span: i32 = 500_000;
    let mut out_files: Vec<(std::fs::File, String)> = Vec::new();
    let mut lopts = global_lopts([b'-', 0, b'O', b'-', b'T', b'@']);
    let c = |ch: u8| i32::from(ch);
    for (name, has, val) in [
        ("use-qual", false, c(b'q')),
        ("no-use-qual", false, c(b'q') + 1000),
        ("adj-qual", false, c(b'q') + 100),
        ("no-adj-qual", false, c(b'q') + 101),
        ("use-MQ", false, c(b'm') + 1000),
        ("no-use-MQ", false, c(b'm') + 1001),
        ("adj-MQ", false, c(b'm') + 100),
        ("no-adj-MQ", false, c(b'm') + 101),
        ("NM-halo", true, c(b'h') + 100),
        ("SC-cost", true, c(b'h') + 101),
        ("scale-MQ", true, 14),
        ("low-MQ", true, 9),
        ("high-MQ", true, 10),
        ("min-depth", true, c(b'd')),
        ("call-fract", true, c(b'c')),
        ("het-fract", true, c(b'H')),
        ("region", true, c(b'r')),
        ("regions-file", true, c(b'r') + 1000),
        ("format", true, c(b'f')),
        ("cutoff", true, c(b'C')),
        ("ambig", false, c(b'A')),
        ("line-len", true, c(b'l')),
        ("default-qual", true, 1),
        ("het-only", false, 6),
        ("show-del", true, 7),
        ("show-ins", true, 8),
        ("mark-ins", false, 18),
        ("output", true, c(b'o')),
        ("incl-flags", true, 11),
        ("rf", true, 11),
        ("excl-flags", true, 12),
        ("ff", true, 12),
        ("min-MQ", true, 13),
        ("min-BQ", true, 16),
        ("P-het", true, 15),
        ("P-indel", true, 17),
        ("het-scale", true, 19),
        ("mode", true, c(b'm')),
        ("homopoly-fix", false, c(b'p')),
        ("homopoly-score", true, c(b'p') + 100),
        ("homopoly-redux", true, c(b'p') + 200),
        ("qual-calibration", true, c(b't')),
        ("config", true, c(b'X')),
        ("ref-qual", true, 20),
        ("block-size", true, c(b'Z')),
    ] {
        lopts.push(LongOpt::new(
            name,
            if has { HasArg::Required } else { HasArg::No },
            val,
        ));
    }
    let mut g = Getopt::new(
        args,
        "@:qd:c:H:r:5f:C:aAl:o:m:pt:X:T:Z:",
        &lopts,
        io.posixly_correct,
    );
    let mut last_optarg: Option<String>;
    loop {
        let ch = g.next(log.err());
        if ch == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        last_optarg = oa.clone();
        let _ = &last_optarg;
        let ai = |s: &str| atoi(s.as_bytes());
        match ch {
            0x61 => o.all_bases += 1,    // 'a'
            0x71 => o.use_qual = true,   // 'q'
            1113 => o.use_qual = false,  // 'q'+1000
            1109 => o.use_mqual = true,  // 'm'+1000
            1110 => o.use_mqual = false, // 'm'+1001
            14 => o.scale_mqual = atof(&oas),
            9 => o.low_mqual = ai(&oas),
            10 => o.high_mqual = ai(&oas),
            0x64 => o.min_depth = ai(&oas),    // 'd'
            0x63 => o.call_fract = atof(&oas), // 'c'
            0x48 => o.het_fract = atof(&oas),  // 'H'
            0x72 => {
                // 'r'
                if o.bed.is_some() {
                    print_error(
                        io.stdout,
                        log.err(),
                        "consensus",
                        b"option -r and --regions-file are incompatible",
                    );
                    return 1;
                }
                o.reg = Some(oas);
            }
            1114 => {
                // 'r'+1000
                if o.reg.is_some() {
                    print_error(
                        io.stdout,
                        log.err(),
                        "consensus",
                        b"option -r and --regions-file are incompatible",
                    );
                    return 1;
                }
                match bed_read(&oas, Some(io.stdin.reborrow()), &mut log) {
                    Ok(h) => o.bed = Some(h),
                    Err(crate::bedidx::BedReadError::Errno(e)) => {
                        print_error_errno(
                            io.stdout,
                            log.err(),
                            "consensus",
                            format!("Could not read file \"{oas}\"").as_bytes(),
                            e,
                        );
                        return 1;
                    }
                }
            }
            0x43 => o.cons_cutoff = ai(&oas),     // 'C'
            0x41 => o.ambig = true,               // 'A'
            0x70 => o.homopoly_fix = P_HOMOPOLY,  // 'p'
            212 => o.homopoly_fix = atof(&oas),   // 'p'+100
            312 => o.homopoly_redux = atof(&oas), // 'p'+200
            1 => o.default_qual = ai(&oas),
            6 => {} // het_only (unused)
            7 => o.show_del = matches!(oas.as_bytes().first(), Some(b'y' | b'Y')),
            8 => o.show_ins = matches!(oas.as_bytes().first(), Some(b'y' | b'Y')),
            18 => o.mark_ins = true,
            13 => o.min_mqual = ai(&oas),
            16 => o.min_qual = ai(&oas),
            15 => o.p_het = atof(&oas),
            17 => o.p_indel = atof(&oas),
            19 => o.het_scale = atof(&oas),
            213 => o.adj_qual = true,    // 'q'+100
            214 => o.adj_qual = false,   // 'q'+101
            209 => o.nm_adjust = true,   // 'm'+100
            210 => o.nm_adjust = false,  // 'm'+101
            204 => o.nm_halo = ai(&oas), // 'h'+100
            205 => o.sc_cost = ai(&oas), // 'h'+101
            0x5a => {
                // 'Z'
                span = ai(&oas);
                if span < 2 {
                    span = 2;
                }
            }
            0x6d => {
                // 'm'
                let l = oas.to_ascii_lowercase();
                o.mode = match l.as_str() {
                    "simple" => MODE_SIMPLE,
                    "bayesian_m" => MODE_MIXED,
                    "bayesian_p" => MODE_PRECISE,
                    "bayesian_r" | "bayesian" => MODE_RECALL,
                    "bayesian_116" => MODE_BAYES_116,
                    _ => {
                        let _ = writeln!(log.err(), "Unknown mode {oas}");
                        return 1;
                    }
                };
            }
            0x6c => {
                // 'l'
                o.line_len = ai(&oas);
                if o.line_len <= 0 {
                    o.line_len = i32::MAX;
                }
            }
            0x66 => {
                // 'f'
                match oas.to_ascii_lowercase().as_str() {
                    "fasta" => o.fmt = Fmt::Fasta,
                    "fastq" => o.fmt = Fmt::Fastq,
                    "pileup" => {
                        o.fmt = Fmt::Pileup;
                        if span == 500_000 {
                            span = 100_000;
                        }
                    }
                    _ => {
                        let _ = writeln!(log.err(), "Unknown format {oas}");
                        return 1;
                    }
                }
            }
            0x6f => {
                // 'o': opened at once as C does, emptied when it is known to be no input
                match opaqs_hts::hfile::open_to_write(std::path::Path::new(&oas)) {
                    Ok(f) => out_files.push((f, oas)),
                    Err(e) => {
                        let _ = writeln!(log.err(), "{oas}: {}", e.strerror());
                        return 1;
                    }
                }
            }
            0x58 => {
                // 'X'
                match oas.to_ascii_lowercase().as_str() {
                    "hifi" => {
                        o.qcal = set_qcal(QCAL_HIFI);
                        o.mode = MODE_RECALL;
                        o.homopoly_fix = 0.3;
                        o.homopoly_redux = 0.01;
                        o.low_mqual = 5;
                        o.scale_mqual = 1.5;
                        o.het_scale = 0.37;
                    }
                    "hiseq" => {
                        o.mode = MODE_RECALL;
                        o.qcal = set_qcal(QCAL_HISEQ);
                        o.homopoly_redux = 0.01;
                    }
                    "r10.4_sup" | "r10.4_dup" => {
                        o.qcal = set_qcal(if oas.eq_ignore_ascii_case("r10.4_sup") {
                            QCAL_ONT_R10_4_SUP
                        } else {
                            QCAL_ONT_R10_4_DUP
                        });
                        o.mode = MODE_RECALL;
                        o.homopoly_fix = 0.3;
                        o.homopoly_redux = 0.01;
                        o.low_mqual = 5;
                        o.scale_mqual = 1.5;
                        o.het_scale = 0.37;
                    }
                    "ultima" => {
                        o.mode = MODE_RECALL;
                        o.qcal = set_qcal(QCAL_ULTIMA);
                        o.homopoly_fix = 0.3;
                        o.homopoly_redux = 0.01;
                        o.het_scale = 0.37;
                        o.scale_mqual = 2.0;
                        o.low_mqual = 10;
                    }
                    _ => {
                        let _ = writeln!(log.err(), "Unrecognised configuration name: \"{oas}\"");
                        return 1;
                    }
                }
            }
            11 => {
                o.incl_flags = str2flag(&oas);
                if o.incl_flags < 0 {
                    let m = format!("could not parse --rf {oas}");
                    print_error(io.stdout, log.err(), "consensus", m.as_bytes());
                    return 1;
                }
            }
            12 => {
                o.excl_flags = str2flag(&oas);
                if o.excl_flags < 0 {
                    let m = format!("could not parse --ff {oas}");
                    print_error(io.stdout, log.err(), "consensus", m.as_bytes());
                    return 1;
                }
            }
            0x74 => {
                // 't'
                let r = load_qcal(&mut o.qcal, &oas, log.err());
                if r == -3 {
                    let _ = refuse(
                        &mut log,
                        &format!(
                            "the quality calibration \"{oas}\" names a quality above 100 \
                             (samtools 1.25 reads and writes past its table of 101 values here)"
                        ),
                    );
                    return 1;
                }
                if r < 0 {
                    let m = format!("failed to load quality calibration '{oas}'");
                    print_error(io.stdout, log.err(), "consensus", m.as_bytes());
                    return 1;
                }
            }
            0x54 => o.ref_fn = Some(oas), // 'T'
            20 => o.ref_qual = ai(&oas),
            _ => {
                if ch == i32::from(b'?')
                    || parse_sam_global_opt(ch, oa.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    usage_exit(log.err());
                    return 1;
                }
            }
        }
    }
    let _ = span;
    let model = make_model(&o);
    let ops = g.operands().to_vec();
    if ops.len() != 1 {
        if ops.is_empty() {
            usage_exit(io.stdout);
            return 0;
        }
        usage_exit(log.err());
        return 1;
    }
    let fname = &ops[0];
    // ledger D17 (f): an -o that names the input or the reference (C has emptied it by now)
    for (f, name) in &out_files {
        let ins = std::iter::once(fname).chain(&o.ref_fn).map(String::as_str);
        if let Some(i) = crate::util::output_is_an_input(name, ins) {
            let m = crate::util::output_is_an_input_message(name, i);
            print_error(io.stdout, log.err(), "consensus", &m);
            return 1;
        }
        if let Err(e) = crate::util::cut(f) {
            let _ = writeln!(log.err(), "{name}: {}", Errno::from_io(&e).strerror());
            return 1;
        }
    }
    let out_file = out_files.pop().map(|(f, _)| crate::util::TextFile::new(f));
    // fai_load("-") reads fd 0 through its own handle (as in mpileup)
    let mut fai_dup = if o.ref_fn.as_deref() == Some("-") {
        io.stdin.try_dup()
    } else {
        None
    };
    // an open that fails without an errno of its own (a CRAM whose header cannot be read)
    // reports consensus_init's ERANGE (see below)
    let prior = (o.mode != MODE_SIMPLE).then_some(Errno::Range);
    let mut fp = match sam_open_in_after(fname, &ga, io.stdin.reborrow(), prior, &mut log) {
        Ok(f) => f,
        Err(e) => {
            let m = format!("Cannot open input file \"{fname}\"");
            print_error_errno(io.stdout, log.err(), "consensus", m.as_bytes(), Some(e));
            print_error(io.stdout, log.err(), "consensus", b"failed");
            return 1;
        }
    };
    // CRAM: "EOF marker is absent" comes from sam_close, by the reader's last state (every
    // BED region seeks again)
    fp.defer_eof_warning();
    let mut fai = None;
    if let Some(r) = o.ref_fn.clone() {
        let mut src = match fai_dup.as_mut() {
            Some(f) => opaqs_hts::hfile::StdinSource::File(f),
            None => opaqs_hts::hfile::StdinSource::Closed,
        };
        fai = fai_load(&r, &mut src, &mut log);
        if fai.is_none() {
            // C prints optarg, which getopt left NULL
            let _ = writeln!(log.err(), "Failed to load fai for (null)");
            return 1;
        }
    }
    let mut ret = 1;
    let Ok(hdr) = fp.hdr_read(&mut log) else {
        let _ = writeln!(log.err(), "Failed to read header for \"{fname}\"");
        let _ = fp.close_log(&mut log);
        print_error(io.stdout, log.err(), "consensus", b"failed");
        return 1;
    };
    // C's errno, as it reaches the close message at the end: consensus_init's log(0) (of
    // e_log[0] and of the 101st calibration value, 0) sets ERANGE; the header read of a BGZF
    // stream that cannot seek (bgzf_check_EOF on a pipe) sets ESPIPE after it; the search
    // for an index leaves what its failed stat calls set. Read errors of the BGZF layer
    // leave errno alone.
    let mut errno = (o.mode != MODE_SIMPLE).then_some(Errno::Range);
    if let Some(e) = fp.errno() {
        errno = Some(e);
    }
    let mut idx = None;
    if o.reg.is_some() || o.bed.is_some() {
        let (i, e) = opaqs_hts::index::sam_index_load_fp(&mut fp, fname, None, false, &mut log);
        idx = i;
        if e.is_some() {
            errno = e;
        }
        if idx.is_none() {
            let m = format!("Cannot load index for input file \"{fname}\"");
            print_error(io.stdout, log.err(), "consensus", m.as_bytes());
        }
    }
    // (bam_consensus.c:3543: with threads C looks for an index even so. With one it runs
    // threaded code whose lines around the ends of its blocks can differ; without one it
    // says that threads only help the decompression, which is all they do here (ledger
    // D13), and keeps the pileup lines in a buffer it never writes (ledger D17). The port
    // does with threads what it does without them.)
    let mut out = match out_file {
        Some(f) => Out::File(f),
        None => Out::Std(&mut *io.stdout),
    };
    let mut close_failed = false;
    if idx.is_some() || (o.reg.is_none() && o.bed.is_none()) {
        let h = hdr.clone();
        let mut c = Ctx {
            opts: &o,
            model: &model,
            tables: if o.mode == MODE_SIMPLE {
                Tables::none()
            } else {
                Tables::new(o.quals())
            },
            h: &h,
            out: &mut out,
            write_err: false,
            fp,
            hdr_rd: hdr,
            fai,
            ks_ins_seq: Vec::new(),
            ks_ins_qual: Vec::new(),
            ks_ins_start: 0,
            first_pos: 0,
            last_pos: -1,
            last_tid: -1,
            iter: None,
            tref: None,
            tref_tid: -1,
            tref_len: 0,
            has_ref: false,
            line: Vec::new(),
        };
        let r = pileup_loop_serial(&mut c, idx.as_ref(), &mut log);
        let fpc = c.fp;
        if r.is_ok() {
            ret = 0;
        }
        // a seek to where a damaged index points (a negative offset: EINVAL) stays on the
        // stream until it is closed, and `hclose` makes it the errno
        let left = fpc.close_errno();
        if fpc.close_log(&mut log) < 0 {
            close_failed = true;
            errno = left.or(errno);
        }
    } else {
        let _ = fp.close_log(&mut log);
    }
    if close_failed {
        let m = format!("Closing input file \"{fname}\"");
        print_error_errno(&mut out, log.err(), "consensus", m.as_bytes(), errno);
        ret = 1;
    }
    let flush_failed = out.flush().is_err();
    if flush_failed {
        ret = 1;
    }
    if ret != 0 {
        print_error(&mut out, log.err(), "consensus", b"failed");
    }
    drop(out);
    ret
}
