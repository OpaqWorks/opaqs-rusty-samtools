//! The counters of `stats` that every base, read or position of the coverage goes through.
//!
//! The tables that are printed ([`super::Stats`]) are wide or grow with what they count. What
//! nearly all the data falls into (reads of up to [`CYCLES`] bases, qualities below
//! [`QUALS`], insert sizes and depths up to some thousands) is counted in small tables here,
//! one addition a base, and added to the printed ones by [`super::Stats::fold`] before anybody
//! looks at them. Sums of whole numbers: the way they are put together does not matter.
use super::Acgtno;

/// The longest read that is counted here.
pub(super) const CYCLES: usize = 1024;
/// Qualities from here on are not.
pub(super) const QUALS: usize = 64;
/// Insert sizes and depths from here on are not.
const NEAR: usize = 4096;

/// The class of a base: `A C G T N` and everything else, 0 to 5.
const fn class(base: usize) -> u8 {
    match base {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        15 => 4,
        _ => 5,
    }
}

/// Of a byte of SEQ: the classes of its two bases, and how many of them are C or G.
const PAIR: [[u8; 3]; 256] = {
    let mut t = [[0; 3]; 256];
    let mut i = 0;
    while i < 256 {
        let (a, b) = (class(i >> 4), class(i & 15));
        t[i] = [a, b, (a == 1 || a == 2) as u8 + (b == 1 || b == 2) as u8];
        i += 1;
    }
    t
};

#[derive(Default)]
pub(super) struct Quick {
    /// By first / last read and strand, by cycle of the machine: the classes of the bases.
    bases: [Vec<[u32; 8]>; 4],
    /// By first / last read, by cycle: the qualities.
    quals: [Vec<[u32; QUALS]>; 2],
    /// Reads since the last [`Quick::fold`]: no counter above is higher.
    reads: u32,
    /// By place in the coverage table.
    pub cov: Vec<u64>,
}

/// The counter `at` of a table for small numbers, `None` when `at` is no small one.
#[inline]
pub(super) fn near<T: Clone + Default>(v: &mut Vec<T>, at: i32) -> Option<&mut T> {
    let at = usize::try_from(at).ok().filter(|&at| at < NEAR)?;
    if v.len() <= at {
        v.resize((at + 1).next_power_of_two(), T::default());
    }
    v.get_mut(at)
}

/// `+1` for the bases of a read, `seq` as BAM packs it, in the row of their cycle; `reverse`:
/// the last base came first. The count of C and G.
fn count_bases(rows: &mut [[u32; 8]], seq: &[u8], reverse: bool) -> i32 {
    let odd = rows.len() % 2;
    let last = seq.get(rows.len() / 2).copied().unwrap_or(0);
    let mut gc = 0u32;
    let one = if reverse {
        let (one, pairs) = rows.split_at_mut(odd);
        for (two, &b) in pairs.as_chunks_mut::<2>().0.iter_mut().rev().zip(seq) {
            let [x, y, n] = PAIR[usize::from(b)];
            two[1][usize::from(x & 7)] += 1;
            two[0][usize::from(y & 7)] += 1;
            gc += u32::from(n);
        }
        one
    } else {
        let (pairs, one) = rows.as_chunks_mut::<2>();
        for (two, &b) in pairs.iter_mut().zip(seq) {
            let [x, y, n] = PAIR[usize::from(b)];
            two[0][usize::from(x & 7)] += 1;
            two[1][usize::from(y & 7)] += 1;
            gc += u32::from(n);
        }
        one
    };
    if let Some(row) = one.first_mut() {
        let x = class(usize::from(last >> 4));
        row[usize::from(x & 7)] += 1;
        gc += u32::from(x == 1 || x == 2);
    }
    gc as i32
}

/// `+1` for the qualities of a read, all below [`QUALS`], in the row of their cycle.
fn count_quals(rows: &mut [[u32; QUALS]], quals: &[u8], reverse: bool) {
    if reverse {
        for (row, &q) in rows.iter_mut().rev().zip(quals) {
            row[usize::from(q) % QUALS] += 1;
        }
    } else {
        for (row, &q) in rows.iter_mut().zip(quals) {
            row[usize::from(q) % QUALS] += 1;
        }
    }
}

impl Quick {
    /// The counters take no further read before they are folded.
    pub(super) fn full(&self) -> bool {
        self.reads == u32::MAX
    }

    /// The bases of a first (`last` false) or last read of `n` bases, `n` up to [`CYCLES`]:
    /// the count of C and G.
    pub(super) fn bases(&mut self, last: bool, reverse: bool, seq: &[u8], n: usize) -> i32 {
        self.reads += 1;
        let rows = &mut self.bases[usize::from(last) * 2 + usize::from(reverse)];
        if rows.len() < n {
            rows.resize(n, [0; 8]);
        }
        count_bases(&mut rows[..n], seq, reverse)
    }

    /// Its qualities.
    pub(super) fn quals(&mut self, last: bool, reverse: bool, quals: &[u8]) {
        let rows = &mut self.quals[usize::from(last)];
        if rows.len() < quals.len() {
            rows.resize(quals.len(), [0; QUALS]);
        }
        count_quals(&mut rows[..quals.len()], quals, reverse);
    }

    /// Moves the bases and qualities into the tables of the cycles (bases of first and of
    /// last reads, and on the strand of the reference), the qualities (first, last) and their
    /// sum.
    pub(super) fn fold(
        &mut self,
        cycles: [&mut [Acgtno]; 2],
        revcomp: &mut [Acgtno],
        quals: [&mut [Vec<u64>]; 2],
        sum_qual: &mut f64,
    ) {
        self.reads = 0;
        for (last, cycles) in cycles.into_iter().enumerate() {
            for reverse in [false, true] {
                let rows = std::mem::take(&mut self.bases[last * 2 + usize::from(reverse)]);
                for ((row, sum), strand) in rows.iter().zip(&mut *cycles).zip(&mut *revcomp) {
                    let [a, c, g, t, n, other, ..] = row.map(u64::from);
                    sum.add(&Acgtno {
                        a,
                        c,
                        g,
                        t,
                        n,
                        other,
                    });
                    let (a, c, g, t) = if reverse { (t, g, c, a) } else { (a, c, g, t) };
                    strand.add(&Acgtno {
                        a,
                        c,
                        g,
                        t,
                        n: 0,
                        other: 0,
                    });
                }
            }
        }
        let mut sum = 0u64;
        for (last, table) in quals.into_iter().enumerate() {
            let rows = std::mem::take(&mut self.quals[last]);
            for (i, row) in rows.iter().enumerate() {
                for (q, &count) in row.iter().enumerate() {
                    if count != 0 {
                        table[q][i] += u64::from(count);
                        sum += q as u64 * u64::from(count);
                    }
                }
            }
        }
        // (whole numbers below 2^53: exact in any order)
        *sum_qual += sum as f64;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::stats::{OF_BASE, ON_STRAND};

    fn sums(v: &[Acgtno]) -> Vec<[u64; 6]> {
        v.iter()
            .map(|x| [x.a, x.c, x.g, x.t, x.n, x.other])
            .collect()
    }

    /// Reads of every length up to 40 and some longer ones, with any bases and qualities below
    /// 64, first and last, both strands, counted here and base by base as C does it.
    #[test]
    fn the_small_tables_add_up_to_the_printed_ones() {
        let mut x = 20_274_303u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x >> 8
        };
        let n = 64;
        let mut quick = Quick::default();
        let mut want = [vec![Acgtno::NONE; n], vec![Acgtno::NONE; n]];
        let mut want_strand = vec![Acgtno::NONE; n];
        let mut want_quals = [vec![vec![0u64; n]; 64], vec![vec![0u64; n]; 64]];
        let mut want_sum = 0.;
        let mut got = [vec![Acgtno::NONE; n], vec![Acgtno::NONE; n]];
        let mut got_strand = vec![Acgtno::NONE; n];
        let mut got_quals = want_quals.clone();
        let mut got_sum = 0.;
        for round in 0..4000usize {
            let len = 1 + round % n;
            let seq: Vec<u8> = (0..len.div_ceil(2))
                .map(|_| {
                    if round % 2 == 0 {
                        next() as u8
                    } else {
                        1 << (next() % 4) | 16 << (next() % 4)
                    }
                })
                .collect();
            let quals: Vec<u8> = (0..len).map(|_| (next() % 64) as u8).collect();
            let (last, reverse) = (next() % 2 == 1, next() % 2 == 1);
            let mut gc = 0;
            for i in 0..len {
                let rc = if reverse { len - i - 1 } else { i };
                let base = usize::from((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf);
                want[usize::from(last)][rc].add(&OF_BASE[base]);
                want_strand[rc].add(&ON_STRAND[usize::from(reverse)][base]);
                gc += i32::from(base == 2 || base == 4);
                want_quals[usize::from(last)][usize::from(quals[i])][rc] += 1;
                want_sum += f64::from(quals[i]);
            }
            assert_eq!(quick.bases(last, reverse, &seq, len), gc);
            quick.quals(last, reverse, &quals);
            if round % 1500 == 1499 || round == 3999 {
                let [a, b] = &mut got;
                let [qa, qb] = &mut got_quals;
                quick.fold([a, b], &mut got_strand, [qa, qb], &mut got_sum);
            }
        }
        for k in 0..2 {
            assert_eq!(sums(&got[k]), sums(&want[k]));
        }
        assert_eq!(sums(&got_strand), sums(&want_strand));
        assert_eq!(got_quals, want_quals);
        assert!((got_sum - want_sum).abs() < 0.5);
    }
}
