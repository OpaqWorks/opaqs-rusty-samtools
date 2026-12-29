//! `bam_lpileup.c`: the row ("level") every read of a pileup is drawn in, kept from its first
//! base to its last. Only `tview` uses it.
//!
//! The free list is ported node by node, with the memory pool behind it: a node that comes
//! from the pool is held back for `TV_GAP` positions before its row is given away again, a
//! newly allocated one (`calloc`) is not, so the rows depend on which of the two it was.
use opaqs_hts::pileup::Pileup1;

/// `TV_GAP`: empty positions between two reads in one row.
const TV_GAP: u8 = 2;

const NIL: usize = usize::MAX;

/// `freenode_t`.
#[derive(Debug, Clone, Copy)]
struct FreeNode {
    level: i32,
    cnt: u8,
    next: usize,
}

/// `bam_lplbuf_t`, without the pileup buffer in it.
#[derive(Debug)]
pub struct LplBuf {
    cur_level: Vec<i32>,
    pre_level: Vec<i32>,
    max_level: i32,
    nodes: Vec<FreeNode>,
    /// `mp->buf[0..mp->n]`.
    pool: Vec<usize>,
    head: usize,
    tail: usize,
}

impl Default for LplBuf {
    fn default() -> Self {
        Self::new()
    }
}

impl LplBuf {
    /// `bam_lplbuf_init`.
    pub fn new() -> Self {
        let mut b = Self {
            cur_level: Vec::new(),
            pre_level: Vec::new(),
            max_level: 0,
            nodes: Vec::new(),
            pool: Vec::new(),
            head: NIL,
            tail: NIL,
        };
        let n = b.mp_alloc();
        b.head = n;
        b.tail = n;
        b
    }

    fn mp_alloc(&mut self) -> usize {
        self.pool.pop().unwrap_or_else(|| {
            self.nodes.push(FreeNode {
                level: 0,
                cnt: 0,
                next: NIL,
            });
            self.nodes.len() - 1
        })
    }

    fn mp_free(&mut self, p: usize) {
        self.nodes[p].next = NIL;
        self.nodes[p].cnt = TV_GAP;
        self.pool.push(p);
    }

    /// `bam_lplbuf_reset` (the pool stays as it is, as in C).
    pub fn reset(&mut self) {
        while self.head != self.tail {
            let p = self.head;
            self.head = self.nodes[p].next;
            self.mp_free(p);
        }
        self.max_level = 0;
        self.pre_level.clear();
    }

    /// `tview_func` up to its call of the drawing function: the level of every read at this
    /// position (from 1), in the order of `pl`. [`LplBuf::done`] must follow.
    pub fn levels(&mut self, pl: &[Pileup1]) -> &[i32] {
        // update cnt
        let mut p = self.head;
        while p != self.tail {
            let n = &mut self.nodes[p];
            n.cnt = n.cnt.saturating_sub(1);
            p = n.next;
        }
        self.cur_level.clear();
        let mut l = 0;
        for p in pl {
            let level = if p.is_head {
                if self.head != self.tail && self.nodes[self.head].cnt == 0 {
                    // take a free slot
                    let h = self.head;
                    self.head = self.nodes[h].next;
                    self.mp_free(h);
                    self.nodes[h].level
                } else {
                    self.max_level += 1;
                    self.max_level
                }
            } else {
                // C asserts that every read which is not at its first base was seen before
                let v = self.pre_level.get(l).copied().unwrap_or(0);
                l += 1;
                if p.is_tail {
                    // return a free slot
                    let n = self.mp_alloc();
                    let t = self.tail;
                    self.nodes[t].level = v;
                    self.nodes[t].next = n;
                    self.tail = n;
                }
                v
            };
            self.cur_level.push(level);
        }
        debug_assert_eq!(l, self.pre_level.len());
        &self.cur_level
    }

    /// The rest of `tview_func`: free rows below the last used one are forgotten, the others
    /// sorted by how soon they may be used again, then by row; the levels of the reads that
    /// go on are kept for the next position.
    pub fn done(&mut self, pl: &[Pileup1]) {
        let max_level = self.cur_level.iter().copied().fold(0, i32::max);
        let mut aux = Vec::new();
        let mut p = self.head;
        while p != self.tail {
            let next = self.nodes[p].next;
            if self.nodes[p].level > max_level {
                self.mp_free(p);
            } else {
                aux.push(p);
            }
            p = next;
        }
        aux.sort_by_key(|&i| (self.nodes[i].cnt, self.nodes[i].level));
        self.head = aux.first().copied().unwrap_or(self.tail);
        for (i, &n) in aux.iter().enumerate() {
            self.nodes[n].next = aux.get(i + 1).copied().unwrap_or(self.tail);
        }
        self.max_level = max_level;
        self.pre_level.clear();
        for (p, &l) in pl.iter().zip(&self.cur_level) {
            if !p.is_tail {
                self.pre_level.push(l);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(reads: &[(i64, i64)], pos: i64) -> Vec<Pileup1> {
        reads
            .iter()
            .filter(|r| r.0 <= pos && pos <= r.1)
            .map(|r| Pileup1 {
                is_head: r.0 == pos,
                is_tail: r.1 == pos,
                ..Pileup1::default()
            })
            .collect()
    }

    fn rows(b: &mut LplBuf, reads: &[(i64, i64)], n: i64) -> Vec<Vec<i32>> {
        (0..n)
            .map(|pos| at(reads, pos))
            .filter(|pl| !pl.is_empty())
            .map(|pl| {
                let l = b.levels(&pl).to_vec();
                b.done(&pl);
                l
            })
            .collect()
    }

    #[test]
    fn a_row_is_kept_and_given_away_again() {
        // the nodes of the first two freed rows are new ones: usable at once
        let reads = [(0, 3), (1, 12), (4, 6), (7, 9), (10, 12)];
        let mut b = LplBuf::new();
        let first = rows(&mut b, &reads, 13);
        assert_eq!(first[0], [1]);
        assert_eq!(first[3], [1, 2]);
        assert_eq!(first[4], [2, 1]);
        assert_eq!(first[7], [2, 1]);
        // the third one comes from the pool: held back for TV_GAP positions
        assert_eq!(first[10], [2, 3]);
        assert_eq!(first[12], [2, 3]);
        // after a reset the pool is as it was left: now the second one is held back too
        b.reset();
        let again = rows(&mut b, &reads, 13);
        assert_eq!(again[4], [2, 1]);
        assert_eq!(again[7], [2, 3]);
    }

    #[test]
    fn a_read_of_one_base_does_not_give_its_row_back() {
        let reads = [(0, 9), (2, 2), (3, 5)];
        let mut b = LplBuf::new();
        let r = rows(&mut b, &reads, 10);
        assert_eq!(r[2], [1, 2]);
        assert_eq!(r[3], [1, 3]);
    }
}
