//! `samtools tview` (bam_tview.c, bam_tview_html.c): reads drawn above each other, as text,
//! as HTML, or on the terminal (`bam_tview_curses`).
//!
//! C draws through callbacks into ncurses or into an array of cells. Here every display draws
//! into the same [`Grid`] of characters and attributes; what differs is how the grid is
//! written out. The interactive screen is therefore the first rows of what `-d T` shows.
//!
//! Where samtools 1.25 reads outside a buffer, the port does what the neighbouring code means
//! (ledger D4): a column between two covered ones beyond the end of the reference sequence is
//! `N` (C: whatever follows the sequence in memory); a base beyond QUAL has quality 0, one
//! beyond SEQ is `N`; colours beyond the `CS` / `CQ` string count as absent.
use super::bam_lpileup::LplBuf;
use super::bam_plcmd::fai_load;
use crate::Io;
use crate::cmd::sam_open_in;
use crate::sam_opts::{GlobalArgs, global_lopts, parse_sam_global_opt, sam_global_opt_help};
use crate::util::{print_error, print_error_errno};
use opaqs_hts::cnum::{atoi, c_int};
use opaqs_hts::errmod::Errmod;
use opaqs_hts::faidx::{Faidx, hts_parse_region};
use opaqs_hts::getopt::{END, Getopt};
use opaqs_hts::header::SamHdr;
use opaqs_hts::hfile::StdinSource;
use opaqs_hts::htsfile::HtsFile;
use opaqs_hts::index::{Index, sam_index_load_fp};
use opaqs_hts::itr::{sam_itr_next, sam_itr_queryi_fp};
use opaqs_hts::log::{Errno, Log};
use opaqs_hts::pileup::{Pileup1, Plp, PlpSource, plp_insertion_mod};
use opaqs_hts::rand48::Rand48;
use opaqs_hts::realn::SEQ_NT16_INT;
use opaqs_hts::record::{
    BAM_CDEL, BAM_CHARD_CLIP, BAM_CREF_SKIP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FUNMAP, Bam1, SEQ_NT16_STR, SEQ_NT16_TABLE, bam_aux2z, strtol,
};
use std::collections::HashSet;
use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};

/// Positions from here on take 20 columns in the scale line instead of 10.
const TEN_DIGITS: i64 = 1_000_000_000;
/// `TV_MIN_ALNROW`: the reads start below scale, reference and consensus.
const TV_MIN_ALNROW: i64 = 2;

/// `tv->my_underline()`; the other attribute bits are `1 << colour pair`.
pub(crate) const UNDERLINE: u16 = 1 << UNDERLINE_FLAG;
const UNDERLINE_FLAG: u32 = 10;

/// Whether fd 1 of this process is a terminal, as `main` found it. It stays false where the
/// commands run with other streams (the tests).
static STDOUT_IS_TERMINAL: AtomicBool = AtomicBool::new(false);

/// Told by `main` before the command runs.
pub fn set_stdout_is_terminal(yes: bool) {
    STDOUT_IS_TERMINAL.store(yes, Ordering::Relaxed);
}

/// An error that ends the command with exit status 1: its text for standard error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fail(pub Vec<u8>);

impl Fail {
    /// `print_error("tview", ...)`.
    pub(crate) fn tview(msg: &[u8]) -> Self {
        let mut v = Vec::new();
        print_error(&mut std::io::sink(), &mut v, "tview", msg);
        Self(v)
    }

    fn errno(msg: &[u8], e: Option<Errno>) -> Self {
        let mut v = Vec::new();
        print_error_errno(&mut std::io::sink(), &mut v, "tview", msg, e);
        Self(v)
    }
}

/// `tixel_t`: one character with its attributes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cell {
    pub ch: u8,
    pub attr: u16,
}

const BLANK: Cell = Cell { ch: b' ', attr: 0 };

/// The screen of a view: rows are made when something is drawn in them, nothing is drawn
/// outside `cols` and `max_rows`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Grid {
    cols: usize,
    max_rows: usize,
    rows: Vec<Vec<Cell>>,
    no_memory: bool,
}

impl Grid {
    pub fn new(cols: usize, max_rows: usize) -> Self {
        Self {
            cols,
            max_rows,
            rows: Vec::new(),
            no_memory: false,
        }
    }

    pub fn rows(&self) -> &[Vec<Cell>] {
        &self.rows
    }

    pub fn cols(&self) -> usize {
        self.cols
    }

    /// The cell, blank where nothing was drawn.
    pub fn at(&self, y: usize, x: usize) -> Cell {
        self.rows
            .get(y)
            .and_then(|r| r.get(x))
            .copied()
            .unwrap_or(BLANK)
    }

    /// `html_mvaddch`.
    pub fn put(&mut self, y: usize, x: usize, ch: u8, attr: u16) {
        if x >= self.cols || y >= self.max_rows || self.no_memory {
            return;
        }
        while self.rows.len() <= y {
            let mut r = Vec::new();
            if r.try_reserve_exact(self.cols).is_err() {
                self.no_memory = true;
                return;
            }
            r.resize(self.cols, BLANK);
            self.rows.push(r);
        }
        self.rows[y][x] = Cell { ch, attr };
    }

    /// `mvwprintw` of plain text.
    pub fn text(&mut self, y: usize, x: usize, s: &[u8]) {
        for (i, &c) in s.iter().enumerate() {
            self.put(y, x + i, c, 0);
        }
    }
}

/// `tv->my_colorpair(n)`.
fn color_pair(n: i32) -> u16 {
    1 << n
}

/// `TV_COLOR_*`: what the colour of a base shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColorFor {
    MapQ,
    BaseQ,
    Nucl,
    Col,
    ColQ,
}

/// The switches of a view that the keys change.
#[derive(Debug, Clone, Copy)]
#[allow(clippy::struct_excessive_bools)]
pub struct View {
    pub mrow: i32,
    pub mcol: i32,
    pub row_shift: i32,
    pub color_for: ColorFor,
    /// `base_for == TV_BASE_COLOR_SPACE`.
    pub color_space: bool,
    pub is_dot: bool,
    pub ins: bool,
    pub no_skip: bool,
    pub show_name: bool,
    pub inverse: bool,
}

/// Where the drawing is: `left_pos`, `last_pos`, `ccol`, `ref` of `tview_t`.
struct Canvas {
    grid: Grid,
    left_pos: i64,
    last_pos: i64,
    mcol: i64,
    ccol: i64,
    refseq: Option<Vec<u8>>,
}

impl Canvas {
    /// The reference base at `pos`, `N` where there is none.
    fn ref_at(&self, pos: i64) -> u8 {
        self.refseq
            .as_ref()
            .and_then(|r| r.get(usize::try_from(pos - self.left_pos).ok()?))
            .copied()
            .unwrap_or(b'N')
    }

    /// The position on the scale line, if one belongs above this column.
    fn scale(&mut self, pos: i64) {
        let interval = if pos < TEN_DIGITS { 10 } else { 20 };
        if pos % interval == 0 && self.mcol - self.ccol >= 10 {
            self.grid
                .text(0, self.ccol as usize, (pos + 1).to_string().as_bytes());
        }
    }

    /// The next column of the reference line.
    fn next_ref(&mut self, ch: u8, attr: u16) {
        self.grid.put(1, self.ccol as usize, ch, attr);
        self.ccol += 1;
    }

    /// A column without reads.
    fn uncovered(&mut self, pos: i64) {
        self.scale(pos);
        self.next_ref(self.ref_at(pos), 0);
    }
}

/// `bcf_callaux_t` and `bcf_call_glfgen` (bam2bcf.c), as far as tview uses them.
struct Caller {
    e: Errmod,
    rng: Rand48,
    bases: Vec<u16>,
}

impl Caller {
    /// `bcf_call_init(0.83, 13)`.
    fn new() -> Self {
        Self {
            e: Errmod::new(1. - 0.83),
            rng: Rand48::default(),
            bases: Vec::new(),
        }
    }

    /// `bcf_call_glfgen(n, pl, ref_base, bca, &bcr)` with `ref_base >= 0`: `qsum` and `p`.
    fn glfgen(&mut self, plp: &Plp<Pushed>, pl: &[Pileup1], ref_base: u8) -> ([f32; 4], [f32; 25]) {
        let (mut qsum, mut lk) = ([0f32; 4], [0f32; 25]);
        self.bases.clear();
        for p in pl {
            let rec = plp.rec(p.node);
            if p.is_del || p.is_refskip || rec.core.flag & BAM_FUNMAP != 0 {
                continue;
            }
            // the special case of MAPQ 255 is DEF_MAPQ
            let mapq = if rec.core.qual < 255 {
                i32::from(rec.core.qual)
            } else {
                20
            };
            let inside = p.qpos < rec.core.l_qseq;
            let mut q = if inside {
                i32::from(rec.data[rec.qual_offset() + p.qpos as usize])
            } else {
                0
            };
            if q < 13 {
                continue;
            }
            // seqQ 99, capQ 60; MQ=0 reads count as BQ=4
            q = q.min(99).min(mapq.min(60)).clamp(4, 63);
            let b = if inside {
                let b = seqi(rec, i64::from(p.qpos));
                SEQ_NT16_INT[usize::from(if b != 0 { b } else { ref_base })]
            } else {
                4
            };
            let rev = u16::from(rec.core.flag & BAM_FREVERSE != 0);
            self.bases.push((q as u16) << 5 | rev << 4 | u16::from(b));
            if let Some(s) = qsum.get_mut(usize::from(b)) {
                *s += q as f32;
            }
        }
        let n = self.bases.len() as i32;
        self.e.cal(n, 5, &mut self.bases, &mut lk, &mut self.rng);
        (qsum, lk)
    }

    /// The consensus letter of a column and its colour pair (1 to 4).
    fn call(&mut self, plp: &Plp<Pushed>, pl: &[Pileup1], rb: u8) -> (u8, i32) {
        let (qs, lk) = self.glfgen(plp, pl, SEQ_NT16_TABLE[usize::from(rb)]);
        let prior = 30f64;
        let mut qsum = [0i32; 4];
        for i in 0..4 {
            qsum[i] = c_int(f64::from(qs[i])).wrapping_shl(2) | i as i32;
        }
        for i in 1..4 {
            // insertion sort
            let mut j = i;
            while j > 0 && qsum[j] > qsum[j - 1] {
                qsum.swap(j, j - 1);
                j -= 1;
            }
        }
        let (a1, a2) = ((qsum[0] & 3) as usize, (qsum[1] & 3) as usize);
        let mut p = [
            f64::from(lk[a1 * 5 + a1]),
            f64::from(lk[a1 * 5 + a2]) + prior,
            f64::from(lk[a2 * 5 + a2]),
        ];
        let up = rb.to_ascii_uppercase();
        if b"ACGT"[a1] != up {
            p[0] += prior + 3.;
        }
        if b"ACGT"[a2] != up {
            p[2] += prior + 3.;
        }
        let less = |a: f64, b: f64| if a < b { a } else { b };
        let (alleles, d) = if p[0] < p[1] && p[0] < p[2] {
            (1 << a1, less(p[1], p[2]) - p[0])
        } else if p[2] < p[1] && p[2] < p[0] {
            (1 << a2, less(p[0], p[1]) - p[2])
        } else {
            (1 << a1 | 1 << a2, less(p[0], p[2]) - p[1])
        };
        let call = (alleles << 16 | c_int(d + 0.499)) as u32;
        let ch = b",ACMGRSVTWYHKDBN"[(call >> 16 & 0xf) as usize];
        (
            if ch == up { b'.' } else { ch },
            ((call & 0xffff) as i32 / 10 + 1).min(4),
        )
    }
}

/// `bam_seqi(bam_get_seq(b), i)` for `i` inside SEQ.
fn seqi(b: &Bam1, i: i64) -> u8 {
    let i = i as usize;
    b.data[b.seq_offset() + (i >> 1)] >> ((!i & 1) << 2) & 0xf
}

/// The 4-bit base `i`, or N's where the CIGAR runs past SEQ.
fn seqi_or_n(b: &Bam1, i: i64) -> u8 {
    if (0..i64::from(b.core.l_qseq)).contains(&i) {
        seqi(b, i)
    } else {
        15
    }
}

fn is_rev(b: &Bam1) -> bool {
    b.core.flag & BAM_FREVERSE != 0
}

/// A `Z` tag (C hands other types on as a null pointer or ends; here they count as absent).
fn ztag<'b>(b: &'b Bam1, tag: [u8; 2], log: &mut Log<'_>) -> Option<&'b [u8]> {
    let s = b.aux_get(&tag, log).ok()??;
    bam_aux2z(&b.data, s)
}

/// Where base `i` is in a string in sequencing order: from its end for a reverse read,
/// less the leading hard clip.
fn from_the_end(b: &Bam1, len: usize, i: i64) -> i64 {
    let mut i = len as i64 - 1 - i;
    if b.core.n_cigar > 0 {
        let c = b.cigar_op(0);
        if c & 0xf == BAM_CHARD_CLIP {
            i -= i64::from(c >> 4);
        }
    }
    i
}

/// The byte at `i`, 0 outside the string (at its end that is C's own NUL).
fn char_at(s: &[u8], i: i64) -> u8 {
    usize::try_from(i)
        .ok()
        .and_then(|i| s.get(i))
        .copied()
        .unwrap_or(0)
}

/// `bam_aux_getCSi`: the colour of base `i` (bam_color.c), 0 without one.
fn cs_at(b: &Bam1, i: i64, log: &mut Log<'_>) -> u8 {
    let Some(cs) = ztag(b, *b"CS", log) else {
        return 0;
    };
    let i = if is_rev(b) {
        from_the_end(b, cs.len(), i)
    } else {
        i + 1
    };
    char_at(cs, i)
}

/// `bam_aux_getCQi`: the colour's quality character, 0 without one.
fn cq_at(b: &Bam1, i: i64, log: &mut Log<'_>) -> u8 {
    let Some(cq) = ztag(b, *b"CQ", log) else {
        return 0;
    };
    let i = if is_rev(b) {
        from_the_end(b, cq.len(), i)
    } else {
        i
    };
    char_at(cq, i)
}

/// `bam_aux_nt2int`.
fn nt2int(c: u8) -> usize {
    b"ACGT"
        .iter()
        .position(|&x| x == c.to_ascii_uppercase())
        .unwrap_or(4)
}

/// `bam_aux_getCEi`: the colour of base `i` if it is an error, `-` if not, 0 without colours.
fn ce_at(b: &Bam1, i: i64, log: &mut Log<'_>) -> u8 {
    let Some(cs) = ztag(b, *b"CS", log) else {
        return 0;
    };
    let base = |i: i64| SEQ_NT16_STR[usize::from(seqi_or_n(b, i))];
    let (cur_color, prev) = if is_rev(b) {
        let ci = from_the_end(b, cs.len(), i);
        let prev = if ci == 1 {
            b"TGCAN"[nt2int(char_at(cs, 0))]
        } else {
            base(i + 1)
        };
        (char_at(cs, ci), prev)
    } else {
        let prev = if i == 0 { char_at(cs, 0) } else { base(i - 1) };
        (char_at(cs, i + 1), prev)
    };
    // bam_aux_ntnt2cs
    let (p, c) = (nt2int(prev), nt2int(base(i)));
    let cor_color = if p == 4 || c == 4 {
        b'4'
    } else {
        b"0123"[p ^ c]
    };
    if cur_color == cor_color {
        b'-'
    } else {
        cur_color
    }
}

/// The pileup is fed by `bam_plp_push`; it never reads by itself.
struct Pushed;

impl PlpSource for Pushed {
    type Ctx = ();
    type Cd = ();
    fn read(&mut self, (): &mut (), _b: &mut Bam1, _log: &mut Log<'_>) -> i32 {
        -1
    }
}

/// `tview_t`.
pub struct TView<'a> {
    fp: HtsFile<'a>,
    pub header: SamHdr,
    idx: Index,
    fai: Option<Faidx<'static>>,
    /// The read groups of `-s`.
    rg: Option<HashSet<Vec<u8>>>,
    caller: Caller,
    plp: Plp<Pushed>,
    lpl: LplBuf,
    pub view: View,
    pub curr_tid: i32,
    canvas: Canvas,
}

impl std::fmt::Debug for TView<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TView")
            .field("view", &self.view)
            .field("curr_tid", &self.curr_tid)
            .field("left_pos", &self.canvas.left_pos)
            .finish_non_exhaustive()
    }
}

/// `get_rg_sample`: the IDs of the read groups whose ID or sample is `sample`.
fn get_rg_sample(h: &mut SamHdr, sample: &str, log: &mut Log<'_>) -> Result<HashSet<Vec<u8>>, ()> {
    let mut set = HashSet::new();
    let n = h.count_lines(b"RG", log)?;
    for i in 0..n as i32 {
        let Some(id) = h.find_tag_pos(b"RG", i, b"ID", log)? else {
            continue;
        };
        if id == sample.as_bytes()
            || h.find_tag_pos(b"RG", i, b"SM", log)?.as_deref() == Some(sample.as_bytes())
        {
            set.insert(id);
        }
    }
    Ok(set)
}

/// `sam_parse_region(h, s, &tid, &beg, &end, 0)`: the reference and the start.
pub(crate) fn parse_region(h: &mut SamHdr, s: &[u8], log: &mut Log<'_>) -> Option<(i32, i64)> {
    let filled = h.hrecs.is_some() || h.fill_hrecs(log).is_ok();
    let h: &SamHdr = h;
    let getid = |n: &[u8]| {
        if filled { h.name2tid_parsed(n) } else { -2 }
    };
    let (tid, beg, _, _) = hts_parse_region(s, &getid, 0, log).ok()?;
    Some((tid, beg))
}

impl<'a> TView<'a> {
    /// `base_tv_init(tv, fn, fn_fa, fn_idx, samples, fmt)`.
    pub fn open(
        name: &str,
        reference: Option<&str>,
        index: Option<&str>,
        samples: Option<&str>,
        ga: &GlobalArgs,
        stdin: StdinSource<'a>,
        log: &mut Log<'_>,
    ) -> Result<Self, Fail> {
        // a FASTA named "-" is fd 0 once more
        let mut fa_stdin = if reference == Some("-") {
            stdin.try_dup()
        } else {
            None
        };
        let mut fp = sam_open_in(name, ga, stdin, log)
            .map_err(|e| Fail::errno(format!("can't open \"{name}\"").as_bytes(), Some(e)))?;
        let mut header = fp
            .hdr_read(log)
            .map_err(|_| Fail::tview(format!("cannot read \"{name}\"").as_bytes()))?;
        let Some(idx) = sam_index_load_fp(&mut fp, name, index, false, log).0 else {
            return Err(Fail::tview(
                format!("cannot read index for \"{name}\"").as_bytes(),
            ));
        };
        let fai = reference.and_then(|r| {
            let mut s = fa_stdin
                .as_mut()
                .map_or(StdinSource::Closed, StdinSource::File);
            fai_load(r, &mut s, log)
        });
        let rg = match samples {
            None => None,
            Some(s) => {
                let set = get_rg_sample(&mut header, s, log)
                    .map_err(|()| Fail::tview(b"couldn't parse header"))?;
                if set.is_empty() {
                    return Err(Fail::tview(
                        format!("The sample or read group \"{s}\" not present.").as_bytes(),
                    ));
                }
                Some(set)
            }
        };
        Ok(Self {
            fp,
            header,
            idx,
            fai,
            rg,
            caller: Caller::new(),
            plp: Plp::new(Pushed),
            lpl: LplBuf::new(),
            view: View {
                mrow: 24,
                mcol: 80,
                row_shift: 0,
                color_for: ColorFor::MapQ,
                color_space: false,
                is_dot: true,
                ins: true,
                no_skip: false,
                show_name: false,
                inverse: false,
            },
            curr_tid: 0,
            canvas: Canvas {
                grid: Grid::new(0, 0),
                left_pos: 0,
                last_pos: 0,
                mcol: 0,
                ccol: 0,
                refseq: None,
            },
        })
    }

    /// `-p`, or the first reference that is in the FASTA too (`bam_tview_main`).
    pub fn go_to_start(&mut self, position: Option<&str>, log: &mut Log<'_>) -> Result<(), Fail> {
        if let Some(p) = position {
            let Some((tid, beg)) = parse_region(&mut self.header, p.as_bytes(), log) else {
                return Err(Fail(b"Unknown reference or malformed region\n".to_vec()));
            };
            self.curr_tid = tid;
            self.canvas.left_pos = beg;
        } else if let Some(fai) = &self.fai {
            let h = &self.header;
            let Some(i) = (0..h.nref() as i32)
                .find(|&i| h.tid2name(i).is_some_and(|n| fai.idx.name2id(n) >= 0))
            else {
                return Err(Fail(
                    b"None of the BAM sequence names present in the fasta file\n".to_vec(),
                ));
            };
            self.curr_tid = i;
        }
        Ok(())
    }

    pub fn left_pos(&self) -> i64 {
        self.canvas.left_pos
    }

    /// What the last [`TView::draw`] drew.
    pub fn grid(&self) -> &Grid {
        &self.canvas.grid
    }

    /// The name of a reference as C prints it.
    fn name(&self, tid: i32) -> &[u8] {
        self.header.tid2name(tid).unwrap_or(b"(null)")
    }

    /// `tv_push_aln`, then `bam_plbuf_push`.
    fn push(&mut self, b: &mut Bam1, log: &mut Log<'_>) {
        if let Some(rg) = &self.rg {
            // without an RG:Z tag, or with one that is not in the list: not shown
            let Ok(Some(s)) = b.aux_get(b"RG", log) else {
                return;
            };
            if b.data[s] != b'Z' || !bam_aux2z(&b.data, s).is_some_and(|v| rg.contains(v)) {
                return;
            }
        }
        if self.view.no_skip {
            for i in 0..b.core.n_cigar as usize {
                let c = b.cigar_op(i);
                if c & 0xf == BAM_CREF_SKIP {
                    let o = b.cigar_offset() + 4 * i;
                    b.data[o..o + 4].copy_from_slice(&(c >> 4 << 4 | BAM_CDEL).to_le_bytes());
                }
            }
        }
        self.plbuf_push(Some(b), log);
    }

    /// `bam_plbuf_push(b, buf)` with `tview_func` and `tv_pl_func` as its callbacks.
    fn plbuf_push(&mut self, b: Option<&Bam1>, log: &mut Log<'_>) {
        if self.plp.push(&mut (), b, log) < 0 {
            return;
        }
        loop {
            let r = self.plp.next(&mut (), log);
            if !r.has {
                return;
            }
            let pl = self.plp.entries()[..usize::try_from(r.n).unwrap_or(0)].to_vec();
            let levels = self.lpl.levels(&pl);
            self.canvas.column(
                &self.view,
                &mut self.caller,
                &self.plp,
                &pl,
                levels,
                r.pos,
                log,
            );
            self.lpl.done(&pl);
        }
    }

    /// `base_draw_aln(tv, tid, pos)`.
    pub fn draw(&mut self, tid: i32, pos: i64, log: &mut Log<'_>) -> Result<(), Fail> {
        // reset
        self.curr_tid = tid;
        let mcol = i64::from(self.view.mcol);
        self.canvas = Canvas {
            grid: Grid::new(
                usize::try_from(mcol).unwrap_or(0),
                usize::try_from(self.view.mrow).unwrap_or(0),
            ),
            left_pos: pos,
            last_pos: pos - 1,
            mcol,
            ccol: 0,
            refseq: None,
        };
        if let Some(fai) = self.fai.as_mut() {
            let name = self.header.tid2name(tid).unwrap_or(b"");
            self.canvas.refseq = fai
                .fetch_seq64(name, pos, pos.wrapping_add(mcol - 1), log)
                .0;
            if self.canvas.refseq.is_none() {
                return Err(Fail(
                    b"Could not read the reference sequence. Is it seekable (plain text or compressed + .gzi indexed with bgzip)?\n"
                        .to_vec(),
                ));
            }
        }
        // draw aln
        self.plp.reset();
        self.lpl.reset();
        let iter = sam_itr_queryi_fp(
            Some(&self.idx),
            &mut self.fp,
            tid,
            pos,
            pos.wrapping_add(mcol),
            log,
        );
        let ret = if let Some(mut iter) = iter {
            let mut b = Bam1::default();
            loop {
                let ret = sam_itr_next(&mut self.fp, &mut iter, &mut self.header, &mut b, log);
                if ret < 0 {
                    break ret;
                }
                self.push(&mut b, log);
            }
        } else {
            log.error("sam_itr_next", "Null iterator");
            -2
        };
        if ret < -1 {
            return Err(Fail::tview(b"could not read from input file"));
        }
        self.plbuf_push(None, log);
        while self.canvas.ccol < mcol && !self.canvas.grid.no_memory {
            self.canvas.uncovered(self.canvas.last_pos + 1);
            self.canvas.last_pos += 1;
        }
        if self.canvas.grid.no_memory {
            return Err(Fail::tview(b"out of memory"));
        }
        Ok(())
    }

    /// `text_drawaln` after its drawing: the grid row by row, with colours on a terminal.
    pub fn write_text(&self, is_term: bool, out: &mut dyn Write) {
        for row in self.grid().rows() {
            let mut line = Vec::with_capacity(row.len() + 1);
            for c in row {
                if !is_term {
                    line.push(c.ch);
                    continue;
                }
                let colour: &[u8] = match c.attr.trailing_zeros() {
                    1 | 9 => b"\x1b[34m",
                    2 | 5 => b"\x1b[32m",
                    3 | 7 => b"\x1b[33m",
                    6 => b"\x1b[36m",
                    8 => b"\x1b[31m",
                    _ => b"",
                };
                line.extend_from_slice(colour);
                if c.attr & UNDERLINE != 0 {
                    line.extend_from_slice(b"\x1b[4m");
                }
                line.push(c.ch);
                line.extend_from_slice(b"\x1b[0m");
                if c.attr & UNDERLINE != 0 {
                    line.extend_from_slice(b"\x1b[0m");
                }
            }
            line.push(b'\n');
            let _ = out.write_all(&line);
        }
    }

    /// `html_drawaln` after its drawing.
    pub fn write_html(&self, out: &mut dyn Write) {
        let name = self.name(self.curr_tid);
        let pos = (self.left_pos() + 1).to_string();
        let mut s = b"<html><head><title>".to_vec();
        s.extend_from_slice(name);
        s.push(b':');
        s.extend_from_slice(pos.as_bytes());
        s.extend_from_slice(
            b"</title><style type='text/css'>\n\
              .tviewbody { margin:5px; background-color:white;text-align:center;}\n\
              .tviewtitle {text-align:center;}\n\
              .tviewpre { margin:5px; background-color:white;}\n",
        );
        let colours = [
            "black", "blue", "green", "yellow", "black", "green", "cyan", "yellow", "red", "blue",
        ];
        for (i, c) in colours.iter().enumerate() {
            s.extend_from_slice(
                format!(
                    ".tviewc{i} {{color:{c};}}\n.tviewcu{i} {{color:{c};text-decoration:underline;}}\n"
                )
                .as_bytes(),
            );
        }
        s.extend_from_slice(
            b"</style></head><body><div class='tviewbody'><div class='tviewtitle'>",
        );
        s.extend_from_slice(name);
        s.push(b':');
        s.extend_from_slice(pos.as_bytes());
        s.extend_from_slice(b"</div><pre class='tviewpre'>");
        let _ = out.write_all(&s);
        for (y, row) in self.grid().rows().iter().enumerate() {
            s.clear();
            if y > 0 {
                s.extend_from_slice(b"<br/>");
            }
            // one span for every run of cells with the same attributes
            for run in row.chunk_by(|a, b| a.attr == b.attr) {
                let attr = run[0].attr;
                s.extend_from_slice(b"<span");
                if attr != 0 {
                    let u = if attr & UNDERLINE != 0 { "u" } else { "" };
                    s.extend_from_slice(
                        format!(" class='tviewc{u}{}'", attr.trailing_zeros()).as_bytes(),
                    );
                }
                s.push(b'>');
                for c in run {
                    match c.ch {
                        b'<' => s.extend_from_slice(b"&lt;"),
                        b'>' => s.extend_from_slice(b"&gt;"),
                        b'&' => s.extend_from_slice(b"&amp;"),
                        ch => s.push(ch),
                    }
                }
                s.extend_from_slice(b"</span>");
            }
            let _ = out.write_all(&s);
        }
        let _ = out.write_all(b"</pre></div></body></html>");
    }
}

impl Canvas {
    /// `tv_pl_func`: the pileup of one position.
    #[allow(clippy::too_many_arguments)]
    fn column(
        &mut self,
        v: &View,
        caller: &mut Caller,
        plp: &Plp<Pushed>,
        pl: &[Pileup1],
        levels: &[i32],
        pos: i64,
        log: &mut Log<'_>,
    ) {
        if pos < self.left_pos || self.ccol > self.mcol {
            return; // out of screen
        }
        // print reference
        let rb = self.ref_at(pos);
        for cp in self.last_pos + 1..pos {
            self.uncovered(cp);
        }
        self.scale(pos);
        // call consensus
        let (ch, colour) = caller.call(plp, pl, rb);
        self.grid
            .put(2, self.ccol as usize, ch, UNDERLINE | color_pair(colour));
        // the inserted bases after this position, and the longest insertion
        let mut ins: Vec<Vec<u8>> = Vec::new();
        let mut max_ins = 0;
        if v.ins {
            ins.resize(pl.len(), Vec::new());
            for (p, s) in pl.iter().zip(&mut ins) {
                plp_insertion_mod(p, plp.rec(p.node), None, s, None);
                max_ins = max_ins.max(s.len());
            }
        }
        // core loop
        for j in 0..=max_ins {
            if self.ccol >= self.mcol {
                // nothing more is seen of this insertion
                self.ccol += (max_ins - j) as i64 + 1;
                break;
            }
            for (i, (p, &level)) in pl.iter().zip(levels).enumerate() {
                let row = TV_MIN_ALNROW + i64::from(level) - i64::from(v.row_shift);
                if row <= TV_MIN_ALNROW || row >= i64::from(v.mrow) {
                    continue;
                }
                let b = plp.rec(p.node);
                let ch = if j == 0 {
                    base_char(v, p, b, rb, log)
                } else {
                    ins[i]
                        .get(j - 1)
                        .map_or(b'*', |&c| inserted_char(v, p, b, j as i64, c, log))
                };
                let ch = if is_rev(b) {
                    ch.to_ascii_lowercase()
                } else {
                    ch.to_ascii_uppercase()
                };
                self.grid.put(
                    row as usize,
                    self.ccol as usize,
                    ch,
                    base_attr(v, p, b, log),
                );
            }
            let ch = if j > 0 { b'*' } else { rb };
            self.next_ref(ch, if ch == b'*' { color_pair(8) } else { 0 });
        }
        self.last_pos = pos;
    }
}

/// `.` or `,`: the read agrees with the reference.
fn dot(b: &Bam1) -> u8 {
    if is_rev(b) { b',' } else { b'.' }
}

/// The read name written along the read.
fn name_char(b: &Bam1, i: i64) -> u8 {
    match char_at(b.qname(), i) {
        0 => b' ',
        c => c,
    }
}

/// The character of a read at a position of the reference.
fn base_char(v: &View, p: &Pileup1, b: &Bam1, rb: u8, log: &mut Log<'_>) -> u8 {
    let qpos = i64::from(p.qpos);
    if p.is_del {
        return match (p.is_refskip, is_rev(b)) {
            (false, _) => b'*',
            (true, true) => b'<',
            (true, false) => b'>',
        };
    }
    if v.color_space {
        let ch = cs_at(b, qpos, log);
        if ch != 0 {
            let same = v.is_dot && ce_at(b, qpos, log) == b'-';
            return if same { dot(b) } else { ch };
        }
    }
    if v.show_name {
        return name_char(b, qpos);
    }
    let ch = SEQ_NT16_STR[usize::from(seqi_or_n(b, qpos))];
    if v.is_dot && ch == rb.to_ascii_uppercase() {
        dot(b)
    } else {
        ch
    }
}

/// The character of the `j`-th inserted base `ins` after a position.
fn inserted_char(v: &View, p: &Pileup1, b: &Bam1, j: i64, ins: u8, log: &mut Log<'_>) -> u8 {
    let q = i64::from(p.qpos) + j;
    if v.color_space {
        // C draws a NUL where there is no colour; the base then, as at the other positions
        return match cs_at(b, q, log) {
            0 => ins,
            _ if v.is_dot && ce_at(b, q, log) == b'-' => dot(b),
            ch => ch,
        };
    }
    if v.show_name { name_char(b, q) } else { ins }
}

/// The underline (secondary alignments and orphans) and the colour of a read's base.
fn base_attr(v: &View, p: &Pileup1, b: &Bam1, log: &mut Log<'_>) -> u16 {
    let flag = b.core.flag;
    let mut attr = 0;
    if (flag & BAM_FPAIRED != 0 && flag & BAM_FPROPER_PAIR == 0) || flag & BAM_FSECONDARY != 0 {
        attr |= UNDERLINE;
    }
    let qpos = i64::from(p.qpos);
    let level = |q: u8| (i32::from(q) / 10 + 1).min(4);
    let qual = || {
        if qpos < i64::from(b.core.l_qseq) {
            b.data[b.qual_offset() + qpos as usize]
        } else {
            0
        }
    };
    let nucl = || i32::from(SEQ_NT16_INT[usize::from(seqi_or_n(b, qpos))]) + 5;
    let x = match v.color_for {
        ColorFor::BaseQ => level(qual()),
        ColorFor::MapQ => level(b.core.qual),
        ColorFor::Nucl if qpos < i64::from(b.core.l_qseq) => nucl(),
        ColorFor::Nucl => 4,
        ColorFor::Col => match cs_at(b, qpos, log) {
            c @ b'0'..=b'4' => i32::from(c - b'0') + 5,
            _ => nucl(),
        },
        ColorFor::ColQ => match cq_at(b, qpos, log) {
            0 => level(qual()),
            c => level(c),
        },
    };
    attr | color_pair(x)
}

fn usage(err: &mut dyn Write) {
    let _ = err.write_all(
        b"Usage: samtools tview [options] <aln.bam> [ref.fasta]\n\
Options:\n   -d display      output as (H)tml or (C)urses or (T)ext \n   \
-X              include customized index file\n   \
-p chr:pos      go directly to this position\n   \
-s STR          display only reads from this sample or group\n   \
-w INT          display width (with -d T only)\n   \
-i              hide inserts\n",
    );
    sam_global_opt_help(err, "-.--.--.");
}

/// The width of `-d T` and `-d H`: `$COLUMNS` when it is a number from 10.
fn columns(env: Option<&str>) -> i32 {
    match env.map(|s| atoi(s.as_bytes())) {
        Some(n) if n >= 10 => n,
        _ => 80,
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Display {
    Curses,
    Html,
    Text,
}

/// `bam_tview_main`.
pub fn main(args: &[String], io: &mut Io<'_>) -> i32 {
    let mut log = Log::new(&mut *io.stderr);
    let mut ga = GlobalArgs::default();
    let mut mode = Display::Curses;
    let mut width = 0;
    let (mut samples, mut position) = (None, None);
    let (mut show_inserts, mut has_index_file) = (true, false);
    let lopts = global_lopts([b'-', 0, b'-', b'-', 0, b'-']);
    let mut g = Getopt::new(args, "s:p:d:Xw:i", &lopts, io.posixly_correct);
    loop {
        let c = g.next(log.err());
        if c == END {
            break;
        }
        let oa = g.optarg.clone();
        let oas = oa.clone().unwrap_or_default();
        match c {
            0x77 => {
                // 'w'
                let (v, used) = strtol(oas.as_bytes(), 10);
                width = v as i32;
                if used == 0 || used < oas.len() || width < 1 {
                    let _ = log
                        .err()
                        .write_all(format!("Could not parse: -w {oas}\n").as_bytes());
                    return 1;
                }
            }
            0x73 => samples = oa,          // 's'
            0x70 => position = oa,         // 'p'
            0x58 => has_index_file = true, // 'X'
            0x69 => show_inserts = false,  // 'i'
            0x64 => {
                // 'd'
                mode = match oas.as_bytes().first() {
                    Some(b'H' | b'h') => Display::Html,
                    Some(b'T' | b't') => Display::Text,
                    _ => Display::Curses,
                }
            }
            _ => {
                if c == i32::from(b'?')
                    || parse_sam_global_opt(c, oa.as_deref(), &lopts, &mut ga, &mut log) != 0
                {
                    usage(log.err());
                    return 1;
                }
            }
        }
    }
    let ops = g.operands().to_vec();
    if ops.is_empty() {
        usage(log.err());
        return 1;
    }
    if width != 0 && mode == Display::Curses {
        let _ = log
            .err()
            .write_all(b"The -w option is currently supported only with -d T and -d H\n");
        return 1;
    }
    // samtools 1.25 opens the index as the alignment file with -X, which always fails; the
    // operands are used as the usage text and the other commands have them (ledger D17)
    let index = if has_index_file {
        if ops.len() < 2 {
            let _ = log
                .err()
                .write_all(b"Incorrect number of arguments provided! Aborting...\n");
            return 1;
        }
        Some(ops[1].as_str())
    } else {
        None
    };
    let reference = ops
        .get(1 + usize::from(has_index_file))
        .cloned()
        .or_else(|| ga.reference.clone());

    let mut run = |log: &mut Log<'_>| -> Result<i32, Fail> {
        let mut tv = TView::open(
            &ops[0],
            reference.as_deref(),
            index,
            samples.as_deref(),
            &ga,
            io.stdin.reborrow(),
            log,
        )?;
        tv.view.ins = show_inserts;
        let is_term = STDOUT_IS_TERMINAL.load(Ordering::Relaxed);
        if mode == Display::Curses {
            super::bam_tview_curses::check_terminal(io.stdin_is_tty, is_term)?;
            tv.go_to_start(position.as_deref(), log)?;
            return super::bam_tview_curses::interactive(&mut tv, io.stdout, log);
        }
        tv.view.mrow = 99999;
        tv.view.mcol = if width != 0 {
            width
        } else {
            columns(std::env::var("COLUMNS").ok().as_deref())
        };
        tv.go_to_start(position.as_deref(), log)?;
        let (tid, pos) = (tv.curr_tid, tv.left_pos());
        tv.draw(tid, pos, log)?;
        if mode == Display::Html {
            tv.write_html(io.stdout);
        } else {
            let colours = is_term && super::bam_tview_curses::ansi_works();
            tv.write_text(colours, io.stdout);
        }
        Ok(0)
    };
    match run(&mut log) {
        Ok(status) => status,
        Err(Fail(m)) => {
            let _ = log.err().write_all(&m);
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::run;

    #[test]
    fn width_from_the_environment() {
        for (e, want) in [
            (None, 80),
            (Some(""), 80),
            (Some("9"), 80),
            (Some("10"), 10),
            (Some("132"), 132),
            (Some(" 40x"), 40),
            (Some("-5"), 80),
        ] {
            assert_eq!(columns(e), want, "{e:?}");
        }
    }

    #[test]
    fn options_and_their_messages() {
        let err = |a: &[&str]| {
            let r = run(a);
            assert_eq!((r.0, r.1.len()), (1, 0), "{a:?}");
            String::from_utf8(r.2).expect("utf-8")
        };
        assert!(err(&["tview"]).starts_with("Usage: samtools tview [options] <aln.bam>"));
        assert!(
            err(&["tview", "-d", "T"]).contains("\n   -i              hide inserts\n      --in")
        );
        for w in ["0", "-1", "x", "", "5x", "4294967296"] {
            assert_eq!(
                err(&["tview", "-w", w, "x.bam"]),
                format!("Could not parse: -w {w}\n")
            );
        }
        assert_eq!(
            err(&["tview", "-w", "5", "x.bam"]),
            "The -w option is currently supported only with -d T and -d H\n"
        );
        assert_eq!(
            err(&["tview", "-X", "-d", "T", "x.bam"]),
            "Incorrect number of arguments provided! Aborting...\n"
        );
        let e = err(&["tview", "-d", "t", "no-such-file.bam"]);
        assert!(
            e.ends_with(
                "samtools tview: can't open \"no-such-file.bam\": No such file or directory\n"
            ),
            "{e}"
        );
    }

    /// A read with these tags, bases and flag.
    fn read(flag: u16, cigar: &str, seq: &str, tags: &str) -> Bam1 {
        let sam =
            format!("@SQ\tSN:c\tLN:100\nr\t{flag}\tc\t1\t30\t{cigar}\t*\t0\t0\t{seq}\t*{tags}\n");
        let dir = tempfile::tempdir().expect("tmp");
        let p = dir.path().join("r.sam");
        std::fs::write(&p, sam).expect("write");
        let mut e = Vec::new();
        let mut log = Log::new(&mut e);
        let mut fp = HtsFile::open(&p.to_string_lossy(), None, None, &mut log).expect("open");
        let mut h = fp.hdr_read(&mut log).expect("header");
        let mut b = Bam1::default();
        assert!(fp.read1(&mut h, &mut b, &mut log) >= 0);
        b
    }

    #[test]
    fn colours_of_colour_space_reads() {
        let mut e = Vec::new();
        let log = &mut Log::new(&mut e);
        // T + ACGG: T>A 3, A>C 1, C>G 3, G>G 0; the third colour is wrong here (2)
        let f = read(0, "4M", "ACGG", "\tCS:Z:T3120\tCQ:Z:!5?I");
        assert_eq!(
            (0..5).map(|i| cs_at(&f, i, log)).collect::<Vec<_>>(),
            b"3120\0"
        );
        assert_eq!(
            (0..4).map(|i| ce_at(&f, i, log)).collect::<Vec<_>>(),
            b"--2-"
        );
        assert_eq!(
            (0..5).map(|i| cq_at(&f, i, log)).collect::<Vec<_>>(),
            b"!5?I\0"
        );
        // the same read on the reverse strand: SEQ is CCGT, colours from the end
        let r = read(16, "4M", "CCGT", "\tCS:Z:T3130\tCQ:Z:!5?I");
        assert_eq!(
            (0..5).map(|i| cs_at(&r, i, log)).collect::<Vec<_>>(),
            b"0313T"
        );
        assert_eq!(
            (0..4).map(|i| ce_at(&r, i, log)).collect::<Vec<_>>(),
            b"----"
        );
        assert_eq!(
            (0..5).map(|i| cq_at(&r, i, log)).collect::<Vec<_>>(),
            b"I?5!\0"
        );
        // hard-clipped at its left end: two colours fewer from the end
        let h = read(16, "2H2M", "GT", "\tCS:Z:T3130");
        assert_eq!(cs_at(&h, 0, log), b'1');
        // no tag, or one of another type
        let n = read(0, "4M", "ACGG", "\tCS:i:5");
        assert_eq!((cs_at(&n, 0, log), ce_at(&n, 0, log)), (0, 0));
        // SEQ *: bases count as N
        let s = read(0, "4M", "*", "\tCS:Z:T3130");
        assert_eq!(ce_at(&s, 1, log), b'1');
        assert_eq!(seqi_or_n(&s, 0), 15);
    }

    #[test]
    fn grid_makes_rows_and_clips() {
        let mut g = Grid::new(4, 3);
        g.put(1, 2, b'x', 5);
        g.put(1, 4, b'y', 0);
        g.put(3, 0, b'z', 0);
        g.text(0, 2, b"123");
        assert_eq!(g.rows().len(), 2);
        assert_eq!(g.at(1, 2), Cell { ch: b'x', attr: 5 });
        assert_eq!(g.at(0, 3).ch, b'2');
        assert_eq!(g.at(7, 7), BLANK);
        let mut g = Grid::new(usize::MAX / 8, 3);
        g.put(0, 0, b'x', 0);
        assert!(g.no_memory);
    }
}
