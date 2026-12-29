//! The error model of htslib's `errmod.c`: genotype likelihoods of a pileup column.
//!
//! `lfact(n)` is `lgamma(n+1)`. The reference (the MSYS2 ucrt64 build of htslib) imports
//! `exp log log1p pow` from the UCRT but not `lgamma`: that one is linked in statically from
//! mingw-w64's math library, whose `lgamma` is Cephes' `lgam` by Stephen Moshier. Its
//! coefficient tables (A, B, C, `LS2PI`, `LOGPI`, `MAXLGM` and the three constants of the
//! `x >= 1000` branch) stand bit for bit, side by side, in the `.rdata` of the reference's
//! `hts-3.dll`; [`lgamma`] is that function, its logarithms through the UCRT's `log` (the
//! method `f64::ln`) as in the reference.
// the Cephes constants as the C source writes them (they round to the bits the test checks),
// and its exact comparisons of integers held in doubles
#![allow(clippy::excessive_precision, clippy::float_cmp)]

use crate::cnum::c_int;
use crate::rand48::Rand48;

const A: [f64; 5] = [
    8.116_141_674_705_084_503e-4,
    -5.950_619_042_843_014_383_24e-4,
    7.936_503_404_577_169_439_45e-4,
    -2.777_777_777_300_996_872_05e-3,
    8.333_333_333_333_319_277_22e-2,
];
const B: [f64; 6] = [
    -1.378_251_525_691_208_591e3,
    -3.880_163_151_346_378_409_24e4,
    -3.316_129_927_388_711_847_44e5,
    -1.162_370_974_927_623_073_83e6,
    -1.721_737_008_208_396_621_46e6,
    -8.535_556_642_457_654_656_27e5,
];
const C: [f64; 6] = [
    -3.518_157_014_365_234_705_49e2,
    -1.706_421_066_518_811_592_23e4,
    -2.205_285_905_538_544_548_39e5,
    -1.139_334_443_679_825_072_07e6,
    -2.532_523_071_775_829_512_85e6,
    -2.018_891_414_335_327_732_31e6,
];
/// `log(sqrt(2*pi))`.
const LS2PI: f64 = 0.918_938_533_204_672_741_78;
/// `log(pi)`.
const LOGPI: f64 = 1.144_729_885_849_400_174_14;
const MAXLGM: f64 = 2.556_348e305;

/// Cephes `polevl`: `coef[0]*x^n + ... + coef[n]`.
fn polevl(x: f64, coef: &[f64]) -> f64 {
    let mut ans = coef[0];
    for &c in &coef[1..] {
        ans = ans * x + c;
    }
    ans
}

/// Cephes `p1evl`: as `polevl` with a leading coefficient of 1 that is not stored.
fn p1evl(x: f64, coef: &[f64]) -> f64 {
    let mut ans = x + coef[0];
    for &c in &coef[1..] {
        ans = ans * x + c;
    }
    ans
}

/// mingw-w64's `lgamma(x)` (Cephes `lgam`), the sign dropped.
#[must_use]
pub fn lgamma(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    if x < -34.0 {
        let q = -x;
        let w = lgamma(q);
        let p = q.floor();
        if p == q {
            return f64::INFINITY;
        }
        let mut z = q - p;
        if z > 0.5 {
            z = (p + 1.0) - q;
        }
        z = q * (std::f64::consts::PI * z).sin();
        if z == 0.0 {
            return f64::INFINITY;
        }
        return LOGPI - z.ln() - w;
    }
    if x < 13.0 {
        let mut z = 1.0;
        let mut p = 0.0;
        let mut u = x;
        while u >= 3.0 {
            p -= 1.0;
            u = x + p;
            z *= u;
        }
        while u < 2.0 {
            if u == 0.0 {
                return f64::INFINITY;
            }
            z /= u;
            p += 1.0;
            u = x + p;
        }
        if z < 0.0 {
            z = -z;
        }
        if u == 2.0 {
            return z.ln();
        }
        p -= 2.0;
        let x = x + p;
        let p = x * polevl(x, &B) / p1evl(x, &C);
        return z.ln() + p;
    }
    if x > MAXLGM {
        return f64::INFINITY;
    }
    let mut q = (x - 0.5) * x.ln() - x + LS2PI;
    if x > 1.0e8 {
        return q;
    }
    let p = 1.0 / (x * x);
    if x >= 1000.0 {
        q += ((7.936_507_936_507_936_507_936_5e-4 * p - 2.777_777_777_777_777_777_777_8e-3) * p
            + 0.083_333_333_333_333_333_333_3)
            / x;
    } else {
        q += polevl(p, &A) / x;
    }
    q
}

/// `lfact(n)`.
fn lfact(n: i32) -> f64 {
    lgamma(f64::from(n + 1))
}

/// `errmod_t`.
pub struct Errmod {
    pub depcorr: f64,
    fk: Vec<f64>,
    beta: Vec<f64>,
    lhet: Vec<f64>,
}

impl std::fmt::Debug for Errmod {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Errmod")
            .field("depcorr", &self.depcorr)
            .finish_non_exhaustive()
    }
}

/// `logbinomial_table(n_size)`.
fn logbinomial_table(n_size: usize) -> Vec<f64> {
    let mut logbinom = vec![0.0f64; n_size * n_size];
    for n in 1..n_size as i32 {
        let lfn = lfact(n);
        for k in 1..=n {
            logbinom[(n << 8 | k) as usize] = lfn - lfact(k) - lfact(n - k);
        }
    }
    logbinom
}

impl Errmod {
    /// `errmod_init(depcorr)` (`cal_coef(em, depcorr, 0.03)`).
    #[must_use]
    pub fn new(depcorr: f64) -> Self {
        let eta = 0.03;
        // initialize ->fk
        let mut fk = vec![0.0f64; 256];
        fk[0] = 1.0;
        for (n, f) in fk.iter_mut().enumerate().skip(1) {
            *f = (1.0 - depcorr).powf(n as f64) * (1.0 - eta) + eta;
        }
        // initialize ->beta
        let mut beta = vec![0.0f64; 256 * 256 * 64];
        let lc = logbinomial_table(256);
        for q in 1i32..64 {
            let e = 10.0f64.powf(f64::from(-q) / 10.0);
            let le = e.ln();
            let le1 = (1.0 - e).ln();
            for n in 1i32..=255 {
                let base = (q << 16 | n << 8) as usize;
                let mut sum1 = lc[(n << 8 | n) as usize] + f64::from(n) * le;
                beta[base + n as usize] = f64::INFINITY;
                let mut k = n - 1;
                while k >= 0 {
                    let sum = sum1
                        + (lc[(n << 8 | k) as usize] + f64::from(k) * le + f64::from(n - k) * le1
                            - sum1)
                            .exp()
                            .ln_1p();
                    beta[base + k as usize] = -10. / std::f64::consts::LN_10 * (sum1 - sum);
                    k -= 1;
                    sum1 = sum;
                }
            }
        }
        // initialize ->lhet
        let mut lhet = vec![0.0f64; 256 * 256];
        for n in 0..256usize {
            for k in 0..256usize {
                lhet[n << 8 | k] = lc[n << 8 | k] - std::f64::consts::LN_2 * n as f64;
            }
        }
        Self {
            depcorr,
            fk,
            beta,
            lhet,
        }
    }

    /// `errmod_cal(em, n, m, bases, q)`: `q[i*m+j]`, the phred-scaled likelihood of each
    /// genotype. Above 255 bases `bases` is shuffled with `rng` (`ks_shuffle`, which draws
    /// from htslib's one `drand48` state) and cut to 255; then sorted.
    pub fn cal(&self, n: i32, m: i32, bases: &mut [u16], q: &mut [f32], rng: &mut Rand48) -> i32 {
        if n < 0 || m < 0 {
            return -1;
        }
        let mu = m as usize;
        q[..mu * mu].fill(0.0);
        if n == 0 {
            return 0;
        }
        let mut n = n;
        if n > 255 {
            // ks_shuffle(uint16_t, n, bases)
            let mut i = n;
            while i > 1 {
                let j = c_int(rng.drand48() * f64::from(i)) as usize;
                bases.swap(j, (i - 1) as usize);
                i -= 1;
            }
            n = 255;
        }
        // ks_introsort of plain numbers: any correct sort gives the same array
        bases[..n as usize].sort_unstable();
        let mut w = [0usize; 32];
        let mut fsum = [0.0f64; 16];
        let mut bsum = [0.0f64; 16];
        let mut c = [0u32; 16];
        for j in (0..n as usize).rev() {
            let b = bases[j];
            let mut qual = if b >> 5 < 4 { 4 } else { i32::from(b >> 5) };
            if qual > 63 {
                qual = 63;
            }
            let basestrand = usize::from(b & 0x1f);
            let base = usize::from(b & 0xf);
            fsum[base] += self.fk[w[basestrand]];
            bsum[base] += self.fk[w[basestrand]]
                * self.beta[(qual << 16 | n << 8) as usize + c[base] as usize];
            c[base] += 1;
            w[basestrand] += 1;
        }
        // generate likelihood
        for j in 0..mu {
            // homozygous
            let mut tmp1 = 0.0f32;
            let mut tmp2 = 0u32;
            for k in 0..mu {
                if k == j {
                    continue;
                }
                tmp1 = (f64::from(tmp1) + bsum[k]) as f32;
                tmp2 = tmp2.wrapping_add(c[k]);
            }
            if tmp2 != 0 {
                q[j * mu + j] = tmp1;
            }
            // heterozygous
            for k in j + 1..mu {
                let cjk = (c[j] + c[k]) as usize;
                let mut tmp1 = 0.0f32;
                let mut tmp2 = 0u32;
                for i in 0..mu {
                    if i == j || i == k {
                        continue;
                    }
                    tmp1 = (f64::from(tmp1) + bsum[i]) as f32;
                    tmp2 = tmp2.wrapping_add(c[i]);
                }
                let l = self.lhet[cjk << 8 | c[k] as usize];
                let v = if tmp2 != 0 {
                    (-4.343 * l + f64::from(tmp1)) as f32
                } else {
                    (-4.343 * l) as f32 // all the bases are either j or k
                };
                q[j * mu + k] = v;
                q[k * mu + j] = v;
            }
            // clamp to greater than 0
            for k in 0..mu {
                if q[j * mu + k] < 0.0 {
                    q[j * mu + k] = 0.0;
                }
            }
        }
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lgamma_of_small_integers_is_the_log_of_the_factorial() {
        assert_eq!(lgamma(1.0), 0.0);
        assert_eq!(lgamma(2.0), 0.0);
        assert_eq!(lgamma(5.0), 24.0f64.ln());
        // the values of the Cephes algorithm (computed apart from this code); for 130 of the
        // 256 values lfact(0..=255) they are 1-2 units in the last place off the correctly
        // rounded logarithm, ln(13!) = lgamma(14.0) for one
        assert_eq!(
            lgamma(14.0).to_bits(),
            22.552_163_853_123_425f64.to_bits() - 1
        );
        assert_eq!(lgamma(13.0), 19.987_214_495_661_885);
        assert_eq!(lgamma(100.0), 359.134_205_369_575_4);
        assert_eq!(lgamma(256.0), 1_161.712_101_118_400_6);
    }

    #[test]
    fn the_coefficients_are_the_bits_of_the_reference_library() {
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(
            bits(&A),
            [
                0x3f4a_9850_2733_6661,
                0xbf43_7fbd_b580_e943,
                0x3f4a_019f_20dc_5ebb,
                0xbf66_c16c_16b0_a5a1,
                0x3fb5_5555_5555_554b
            ]
        );
        assert_eq!(
            bits(&B),
            [
                0xc095_8901_8ff3_6761,
                0xc0e2_f234_355b_b93e,
                0xc114_3d73_f890_89e5,
                0xc131_bc82_f994_db51,
                0xc13a_4589_0219_f20b,
                0xc12a_0c67_5418_055e
            ]
        );
        assert_eq!(
            bits(&C),
            [
                0xc075_fd0d_1cf3_12b2,
                0xc0d0_aa0d_7b89_d757,
                0xc10a_eb84_b974_4c9b,
                0xc131_6286_7195_0043,
                0xc143_5255_892f_f34c,
                0xc13e_ce4b_6a11_e14a
            ]
        );
    }

    #[test]
    fn a_column_of_one_base_favours_its_homozygote() {
        let em = Errmod::new(0.17);
        let mut bases = [30u16 << 5, 30 << 5, 30 << 5 | 2];
        let mut q = [0.0f32; 16];
        let mut rng = Rand48::default();
        assert_eq!(em.cal(3, 4, &mut bases, &mut q, &mut rng), 0);
        assert!(q[0] < q[2 * 4 + 2]);
        assert_eq!(q[2], q[8]);
        assert_eq!(em.cal(-1, 4, &mut bases, &mut q, &mut rng), -1);
    }
}
