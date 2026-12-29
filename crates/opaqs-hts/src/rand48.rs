//! `os/rand.c` (htslib 1.25, the FreeBSD `drand48` family): `hts_srand48`, `hts_lrand48`,
//! `hts_drand48`, `hts_erand48`.
//!
//! On Linux htslib calls glibc's `srand48` / `lrand48` instead (`hts_os.c`, and samtools'
//! `lrand48()` is glibc's there). Written from knowledge of glibc, not from a source in the
//! tree: glibc uses the same generator (a = 0x5DEECE66D, c = 0xB), seeds it the same way
//! (`x = (seed & 0xffffffff) << 16 | 0x330e`) and returns the same 31 bits from `lrand48`,
//! so both give one sequence after a seed. Without one (`phase` and `targetcut` never call
//! `srand48`) they differ: glibc starts from `x = 0`, this file from 0x1234abcd330e. The port
//! draws the sequence of this file on every system, the one of the reference build it is
//! compared with (ledger D5). The Windows build's `unsigned long` is 32 bits wide; the
//! middle sum of `_dorand48` can overflow there, but only bits that the 16-bit results drop
//! are lost, so its sequence is the same too.

/// The generator state (`_rand48_seed`, `_rand48_mult`, `_rand48_add`).
#[derive(Debug, Clone)]
pub struct Rand48 {
    seed: [u16; 3],
    mult: [u64; 3],
    add: u64,
}

const RAND48_SEED: [u16; 3] = [0x330e, 0xabcd, 0x1234];
const RAND48_MULT: [u64; 3] = [0xe66d, 0xdeec, 0x0005];
const RAND48_ADD: u64 = 0x000b;

impl Default for Rand48 {
    fn default() -> Self {
        Self {
            seed: RAND48_SEED,
            mult: RAND48_MULT,
            add: RAND48_ADD,
        }
    }
}

impl Rand48 {
    /// `_dorand48(xseed)`.
    fn dorand48(&self, x: &mut [u16; 3]) {
        let mut accu: u64 = self.mult[0] * u64::from(x[0]) + self.add;
        let t0 = accu as u16;
        accu >>= 16;
        accu += self.mult[0] * u64::from(x[1]) + self.mult[1] * u64::from(x[0]);
        let t1 = accu as u16;
        accu >>= 16;
        accu += self.mult[0] * u64::from(x[2])
            + self.mult[1] * u64::from(x[1])
            + self.mult[2] * u64::from(x[0]);
        x[0] = t0;
        x[1] = t1;
        x[2] = accu as u16;
    }

    /// `hts_srand48(seed)` (`seed` is a C `long`).
    pub fn srand48(&mut self, seed: i64) {
        self.seed = [RAND48_SEED[0], seed as u16, (seed >> 16) as u16];
        self.mult = RAND48_MULT;
        self.add = RAND48_ADD;
    }

    /// `hts_erand48(xseed)`.
    pub fn erand48(&self, x: &mut [u16; 3]) -> f64 {
        self.dorand48(x);
        f64::from(x[0]) * 2f64.powi(-48)
            + f64::from(x[1]) * 2f64.powi(-32)
            + f64::from(x[2]) * 2f64.powi(-16)
    }

    /// `hts_drand48()`.
    pub fn drand48(&mut self) -> f64 {
        let mut s = self.seed;
        let r = self.erand48(&mut s);
        self.seed = s;
        r
    }

    /// `hts_lrand48()`: 31 bits, never negative.
    pub fn lrand48(&mut self) -> i64 {
        let mut s = self.seed;
        self.dorand48(&mut s);
        self.seed = s;
        (i64::from(self.seed[2]) << 15) + (i64::from(self.seed[1]) >> 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// glibc's documented generator, computed directly: x' = (a x + c) mod 2^48 with
    /// x0 = seed << 16 | 0x330e; lrand48 = x' >> 17.
    fn reference(seed: i64, n: usize) -> Vec<i64> {
        let mut x: u64 = ((seed as u64 & 0xffff_ffff) << 16) | 0x330e;
        (0..n)
            .map(|_| {
                x = (0x5_DEEC_E66D_u64.wrapping_mul(x).wrapping_add(0xb)) & ((1 << 48) - 1);
                (x >> 17) as i64
            })
            .collect()
    }

    #[test]
    fn lrand48_is_the_48_bit_generator() {
        for seed in [0i64, 1, 42, 0x1234_330e, -1, i64::from(i32::MAX), 1 << 40] {
            let mut r = Rand48::default();
            r.srand48(seed);
            let got: Vec<i64> = (0..50).map(|_| r.lrand48()).collect();
            assert_eq!(got, reference(seed, 50), "seed {seed}");
        }
    }

    #[test]
    fn drand48_matches_the_state() {
        let mut r = Rand48::default();
        r.srand48(7);
        let d = r.drand48();
        let mut r2 = Rand48::default();
        r2.srand48(7);
        let l = r2.lrand48();
        // the same step: lrand48 is the top 31 of the 48 bits drand48 scales
        assert_eq!((d * 2f64.powi(31)).floor() as i64, l);
    }
}
