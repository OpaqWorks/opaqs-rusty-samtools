//! The quick ways of `consensus` against its literal code, on made-up reads.
use super::*;

/// Numbers for the tests (xorshift).
struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as usize % n
    }
}

/// A base of a column: code, quality, reference skip, place in the read, strand.
type Base = (u8, u8, bool, i32, bool);
/// Call, heterozygous call and odds, quality, depth; `None` for a refusal.
type Call = Option<(i32, i32, i32, i32, i32)>;

/// What a column looks like to its caller, and what it is called.
#[derive(Debug, PartialEq)]
struct Column {
    pos: i64,
    nth: i32,
    bases: Vec<Base>,
    calls: Vec<Call>,
}

struct Reads<'a> {
    left: std::vec::IntoIter<Bam1>,
    o: &'a Opts,
    m: &'a Model,
    t: Tables,
    seen: Vec<Column>,
    /// Columns that the tables did and did not have.
    quick: [usize; 2],
}

impl PlClient for Reads<'_> {
    fn fetch(&mut self, b: &mut Bam1, _: &mut Log<'_>) -> i32 {
        match self.left.next() {
            Some(n) => {
                *b = n;
                0
            }
            None => -1,
        }
    }

    fn init(&mut self, b: &mut Bam1, sc: &mut Scratch, log: &mut Log<'_>) -> Option<i32> {
        let seq = &b.data[b.seq_offset()..b.qual_offset()];
        sc.unpack(seq, b.core.l_qseq as usize);
        Some(nm_init(self.o, &self.m.ph2err, b, sc, log).unwrap_or(-1))
    }

    fn column(
        &mut self,
        pl: &Pile,
        pos: i64,
        nth: i32,
        _: i32,
        log: &mut Log<'_>,
    ) -> Result<i32, Fail> {
        let mut calls = Vec::new();
        for precise in [false, true] {
            let sums = if precise {
                &self.m.precise_sums
            } else {
                &self.m.recall_sums
            };
            let Some(sums) = sums else { continue };
            self.quick[usize::from(fast::sums(&self.t, sums).is_none())] += 1;
            let mut call = |flags| {
                calculate_consensus_gap5(flags, pl, self.o, self.m, &self.t, precise, log)
                    .ok()
                    .map(|c| (c.call, c.het_call, c.het_logodd, c.phred, c.depth))
            };
            let flags = if self.o.use_mqual { CONS_MQUAL } else { 0 };
            // CONS_DISCREP is not in the tables: the literal code
            let (quick, literal) = (call(flags), call(flags | CONS_DISCREP));
            assert_eq!(quick, literal, "column {pos} {nth}");
            calls.push(literal);
        }
        let bases = pl
            .act
            .iter()
            .map(|p| (p.code, p.raw, p.ref_skip, p.offset(), p.b_is_rev))
            .collect();
        self.seen.push(Column {
            pos,
            nth,
            bases,
            calls,
        });
        Ok(0)
    }

    fn tables(&mut self) -> Option<&mut Tables> {
        Some(&mut self.t)
    }
}

/// A read of random operations at `pos`.
fn read(g: &mut Rng, pos: i64, kind: usize) -> Bam1 {
    let mut cigar = Vec::new();
    if g.below(4) == 0 {
        cigar.push((1 + g.below(5) as u32) << 4 | [BAM_CSOFT_CLIP, BAM_CHARD_CLIP][g.below(2)]);
    }
    for _ in 0..=g.below(7) {
        let op = match g.below(12) {
            0 | 1 => BAM_CINS,
            2 => BAM_CDEL,
            3 => [BAM_CREF_SKIP, BAM_CPAD, BAM_CEQUAL, BAM_CDIFF][g.below(4)],
            _ => BAM_CMATCH,
        };
        cigar.push((1 + g.below(if op == BAM_CMATCH { 40 } else { 4 }) as u32) << 4 | op);
    }
    cigar.push(3 << 4 | BAM_CMATCH);
    if g.below(4) == 0 {
        cigar.push((1 + g.below(5) as u32) << 4 | BAM_CSOFT_CLIP);
    }
    let len: usize = cigar
        .iter()
        .filter(|&c| matches!(c & 15, 0 | 1 | 4 | 7 | 8))
        .map(|c| (c >> 4) as usize)
        .sum();
    let mut b = Bam1::default();
    b.core.pos = pos;
    b.core.qual = [60, 60, 0, 255, g.below(61) as u8][g.below(5)];
    b.core.flag = if g.below(2) == 0 { BAM_FREVERSE } else { 0 };
    b.core.l_qname = 4;
    b.core.n_cigar = cigar.len() as u32;
    b.core.l_qseq = len as i32;
    b.data = b"r\0\0\0".to_vec();
    for c in &cigar {
        b.data.extend_from_slice(&c.to_le_bytes());
    }
    let mut last = 1;
    for _ in 0..len.div_ceil(2) {
        let mut two = 0;
        for _ in 0..2 {
            if g.below(3) > 0 {
                last = match g.below(40) {
                    0 => g.below(16) as u8,
                    _ => 1 << g.below(4),
                };
            }
            two = two << 4 | last;
        }
        b.data.push(two);
    }
    for i in 0..len {
        b.data.push(match kind {
            0 => 2 + g.below(40) as u8,
            1 => g.below(101) as u8,
            2 if i == 0 => 255,
            2 => [0, 255, 30][g.below(3)],
            // some that no table holds
            _ => g.below(102) as u8,
        });
    }
    if g.below(5) > 0 {
        b.data.extend_from_slice(b"MDZ");
        for _ in 0..g.below(5) {
            b.data.extend_from_slice(g.below(30).to_string().as_bytes());
            b.data
                .extend_from_slice([&b"A"[..], b"^AC", b"T"][g.below(3)]);
        }
        b.data.extend_from_slice(b"7\0");
    }
    b
}

/// The simple steps through a match, the tables of the qualities and the sums over whole
/// columns give the columns and the calls that the literal code gives, under options that
/// change each part of them, also with values that no table holds.
#[test]
fn quick_columns_are_the_literal_ones() {
    let mut g = Rng(20_274_304);
    let mut quick = [0, 0];
    for round in 0..400 {
        let mut o = default_opts();
        o.mode = [MODE_RECALL, MODE_MIXED, MODE_PRECISE, MODE_BAYES_116][g.below(4)];
        o.nm_halo = [50, 3, 0, -4][g.below(4)];
        match round % 12 {
            0 => o.use_mqual = false,
            1 => o.nm_adjust = false,
            2 => o.adj_qual = false,
            3 => (o.low_mqual, o.high_mqual) = (0, 255),
            4 => (o.low_mqual, o.high_mqual, o.scale_mqual) = (90, 20, 1.7),
            5 => o.high_mqual = 300,
            6 => o.homopoly_fix = 0.3,
            7 => o.homopoly_redux = [0.7, -2.0, 30.0][g.below(3)],
            8 => (o.min_qual, o.default_qual) = (20, 0),
            9 => o.sc_cost = [-70, 1 << 25][g.below(2)],
            10 => o.scale_mqual = f64::NAN,
            _ => {}
        }
        let m = make_model(&o);
        let mut pos = 100;
        let deep = [2, 12, 60][g.below(3)];
        let kind = g.below(4);
        let reads: Vec<Bam1> = (0..deep * 3)
            .map(|_| {
                pos += (g.below(3 * 40) / deep) as i64;
                read(&mut g, pos, kind)
            })
            .collect();
        let mut run = |literal: bool| {
            let mut err = Vec::new();
            let mut c = Reads {
                left: reads.clone().into_iter(),
                o: &o,
                m: &m,
                t: Tables::new(o.quals()),
                seen: Vec::new(),
                quick: [0; 2],
            };
            let mut pl = Pile {
                literal,
                ..Pile::default()
            };
            let r = pileup_loop_on(&mut pl, &mut c, &mut Log::new(&mut err));
            if !literal {
                quick[0] += c.quick[0];
                quick[1] += c.quick[1];
            }
            (r, c.seen)
        };
        let (a, b) = (run(false), run(true));
        assert!(!b.1.is_empty() || b.0.is_err(), "round {round}");
        assert_eq!(a, b, "round {round}");
    }
    // the tables did most of the columns, and there were columns they do not hold
    assert!(quick[0] > 2 * quick[1] && quick[1] > 1000, "{quick:?}");
}

/// The cost of the base qualities, as C's loop with an empty homopolymer window has it, for
/// reads of every length around its borders.
#[test]
fn quality_costs_are_those_of_the_loop() {
    let mut g = Rng(20_274_305);
    for round in 0..3000 {
        let n = 1 + round % 45;
        let seq: Vec<u8> = (0..n).map(|_| 1 << g.below(2)).collect();
        let quals: Vec<u8> = (0..n).map(|_| g.below(256) as u8).collect();
        let q = |i: usize| i32::from(quals[i]);
        let mut want = vec![0; n];
        let mut before = q(0);
        if n > 1 && seq[1] == seq[0] {
            before = before.min(q(1));
        }
        for i in n.min(8)..n {
            let t = c_int(f64::from(q(i) / 3) + f64::from(before) * 1.0);
            want[i] = if t < q(i) { q(i) - t } else { 0 };
            if i + 8 < n {
                before = q(i);
            }
        }
        let mut got = vec![0; n];
        adjust_quals(&seq, &quals, &mut got);
        assert_eq!(got, want, "{n}");
    }
}
