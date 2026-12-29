//! `rle.c` (htscodecs): the run-length step of the X_RLE form of rANS Nx16 and arith.

use super::utils::hist8;
use super::varint::{var_get_u32, var_put_u32};
use super::{OOB_WRITE, R};

/// `rle_find_syms` (rle.c 48-98): symbols that repeat more often than they change.
/// The unrolled C loop for inputs over 256 bytes sums the same per-byte +1/-1. Also the
/// literals there will be with these symbols, and the runs of them.
fn rle_find_syms(data: &[u8]) -> (Vec<u8>, usize, usize) {
    // how often each byte is there, and how often behind itself
    let all = hist8(data);
    let mut again = [[0u32; 256]; 2];
    let Some((&first, rest)) = data.split_first() else {
        return (Vec::new(), 0, 0);
    };
    let mut last = first;
    let (eights, few) = rest.as_chunks::<8>();
    for e in eights {
        if *e == [last; 8] {
            again[0][usize::from(last)] += 8;
            continue;
        }
        for &[a, b] in e.as_chunks::<2>().0 {
            again[0][usize::from(a)] += u32::from(a == last);
            again[1][usize::from(b)] += u32::from(b == a);
            last = b;
        }
    }
    for &a in few {
        again[0][usize::from(a)] += u32::from(a == last);
        last = a;
    }
    let (mut syms, mut lits, mut runs) = (Vec::new(), data.len(), 0);
    for i in 0..=255u8 {
        let k = usize::from(i);
        let (n, same) = (all[k], again[0][k] + again[1][k]);
        if u64::from(same) * 2 > u64::from(n) {
            syms.push(i);
            lits -= same as usize;
            runs += (n - same) as usize;
        }
    }
    (syms, lits, runs)
}

/// Literals, runs and the symbols that have runs.
type Rle = (Vec<u8>, Vec<u8>, Vec<u8>);

/// Whether [`hts_rle_encode_below`] would give anything.
pub(crate) fn rle_may_pay(data: &[u8], most: f64) -> bool {
    let (syms, lits, runs) = rle_find_syms(data);
    ((lits + runs + syms.len() + 1) as f64) < most
}

/// [`hts_rle_encode`] for a caller that wants it only when the literals, the runs, the symbols
/// and one byte more are less than `most`: `None` when that is known to be not so beforehand
/// (it may still be so afterwards).
pub(crate) fn hts_rle_encode_below(data: &[u8], most: f64) -> R<Option<Rle>> {
    let (syms, lits, runs) = rle_find_syms(data);
    if (lits + runs + syms.len() + 1) as f64 >= most {
        return Ok(None);
    }
    rle_encode_with(data, syms, lits, runs).map(Some)
}

/// `hts_rle_encode` (rle.c 100-138) with `*rle_nsyms == 0` (the symbols are found here):
/// `(literals, runs, rle symbols)`. A run of a chosen symbol is its first byte as a
/// literal plus a varint of the extra length.
#[cfg(test)]
pub(crate) fn hts_rle_encode(data: &[u8]) -> R<Rle> {
    let (syms, lits, runs) = rle_find_syms(data);
    rle_encode_with(data, syms, lits, runs)
}

/// [`hts_rle_encode`] once the symbols and the sizes are known.
// `&` between two bytes looked at already: `&&` would be a branch nobody can foretell
#[allow(clippy::needless_bitwise_bool)]
fn rle_encode_with(data: &[u8], syms: Vec<u8>, n_lits: usize, n_runs: usize) -> R<Rle> {
    let mut saved = [false; 256];
    for &s in &syms {
        saved[usize::from(s)] = true;
    }
    if syms.is_empty() {
        return Ok((data.to_vec(), Vec::new(), syms));
    }
    // Every byte is written as a literal and the length of its run so far as a run; whether
    // the place moves on is no branch. One byte more of each for the last such write, and room
    // for the run lengths of two to five bytes: there are at least 129 bytes to each.
    let mut lits = vec![0u8; n_lits + 1];
    let mut runs = vec![0u8; n_runs + 1 + data.len() / 32];
    let (mut lp, mut rp) = (0usize, 0usize);
    let (mut last, mut open, mut len) = (0u8, false, 0u32);
    let mut rest = data;
    'next: while !rest.is_empty() {
        // eight at a time: all of them the run going on, or one by one
        let (eight, behind) = rest.split_at(rest.len().min(8));
        if open && len < 120 && eight == [last; 8] {
            len += 8;
            runs[rp] = len as u8;
            rest = behind;
            continue;
        }
        for (i, &b) in eight.iter().enumerate() {
            let goes_on = open & (b == last);
            rp += usize::from(open & !goes_on);
            len = if goes_on { len + 1 } else { 0 };
            if len >= 128 {
                // the end of this run, and then on without one
                let more = rest[i + 1..].iter().take_while(|&&x| x == last).count();
                // int rlen: inputs are below INT_MAX
                rp += var_put_u32(&mut runs, rp, None, len + more as u32)?;
                open = false;
                rest = &rest[i + 1 + more..];
                continue 'next;
            }
            open = saved[usize::from(b)];
            last = b;
            lits[lp] = b;
            lp += usize::from(!goes_on);
            runs[rp] = len as u8;
        }
        rest = behind;
    }
    lits.truncate(lp);
    runs.truncate(rp + usize::from(open));
    Ok((lits, runs, syms))
}

/// [`hts_rle_encode`] as C has it.
#[cfg(test)]
fn rle_encode_plain(data: &[u8], saved: &[bool; 256], syms: Vec<u8>) -> R<Rle> {
    let mut lits = Vec::with_capacity(data.len());
    let mut runs = Vec::new();
    let mut i = 0usize;
    let mut tmp = [0u8; 5];
    while i < data.len() {
        let b = data[i];
        lits.push(b);
        if saved[usize::from(b)] {
            let start = i;
            while i < data.len() && data[i] == b {
                i += 1;
            }
            i -= 1;
            // int rlen: inputs are below INT_MAX
            let n = var_put_u32(&mut tmp, 0, None, (i - start) as u32)?;
            runs.extend_from_slice(&tmp[..n]);
        }
        i += 1;
    }
    Ok((lits, runs, syms))
}

/// Every byte value 16 times.
static SIXTEEN: [[u8; 16]; 256] = {
    let mut t = [[0u8; 16]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [i as u8; 16];
        i += 1;
    }
    t
};

/// `hts_rle_decode` (rle.c 142-189) into `out` (C's buffer, `*out_len` = `out.len()`):
/// the bytes written, or `None` where C fails.
pub(crate) fn hts_rle_decode(
    lit: &[u8],
    run: &[u8],
    syms: &[u8],
    out: &mut [u8],
) -> R<Option<usize>> {
    let mut saved = [false; 256];
    // 255 for a symbol with a run length
    let mut mask = [0u8; 256];
    for &s in syms {
        saved[usize::from(s)] = true;
        mask[usize::from(s)] = 255;
    }
    let out_end = out.len();
    let run_end = run.len();
    let mut rp = 0usize;
    // While 16 bytes of output and a run length are left, every literal is written 16 times
    // over and the place then moves on by its run length: no branch on whether this symbol
    // has one. What was written too far is written again by the next one.
    let mut done = 0;
    let mut rest = &mut *out;
    for &b in lit {
        let Some(&r) = run.get(rp) else { break };
        let here = rest;
        let Some(room) = here.first_chunk_mut::<16>() else {
            rest = here;
            break;
        };
        *room = SIXTEEN[usize::from(b)];
        let m = mask[usize::from(b)];
        rp += usize::from(m & 1);
        let mut rlen = usize::from(r & m);
        if rlen >= 16 {
            if rlen >= 128 {
                let (v, n) = var_get_u32(run, rp - 1, Some(run_end))?;
                rlen = v as usize;
                rp += n - 1;
            }
            if rlen >= here.len() {
                return Ok(None);
            }
            here[..=rlen].fill(b);
        }
        rest = &mut here[rlen + 1..];
        done += 1;
    }
    let mut op = out_end - rest.len();
    for &b in &lit[done..] {
        if op >= out_end {
            return Ok(None);
        }
        if saved[usize::from(b)] {
            let (rlen, n) = var_get_u32(run, rp, Some(run_end))?;
            rp += n;
            if rlen != 0 {
                let rlen = rlen as usize;
                if op + rlen >= out_end {
                    return Ok(None);
                }
                out.get_mut(op..=op + rlen).ok_or(OOB_WRITE)?.fill(b);
                op += rlen + 1;
            } else {
                out[op] = b;
                op += 1;
            }
        } else {
            out[op] = b;
            op += 1;
        }
    }
    Ok(Some(op))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The encoder against C's loops written out, and the decoder back, on inputs with short
    /// and very long runs.
    #[test]
    fn rle_same_as_the_plain_loops() {
        let mut r = super::super::tests::Rng(20_274_203);
        for round in 0..3000 {
            let len = [r.below(20), r.below(700), r.below(9000)][round % 3] as usize;
            let mut d = Vec::with_capacity(len);
            let syms = 1 + r.below(6) as usize;
            let long = [2, 5, 40, 300, 40_000][r.below(5) as usize];
            while d.len() < len {
                let b = [0u8, 7, 37, 200, 255, 9][r.below(syms as u64) as usize];
                let n = 1 + r.below(if b == 37 { 2 } else { long });
                d.extend(std::iter::repeat_n(b, (n as usize).min(len - d.len())));
            }
            let (mut score, mut last) = ([0i64; 256], -1i32);
            for &b in &d {
                let same = i32::from(b) == last;
                score[usize::from(b)] += if same { 1 } else { -1 };
                last = i32::from(b);
            }
            let want: Vec<u8> = (0..=255u8).filter(|&i| score[usize::from(i)] > 0).collect();
            let saved = std::array::from_fn(|i| want.contains(&(i as u8)));
            let plain = rle_encode_plain(&d, &saved, want).unwrap();
            let got = hts_rle_encode(&d).unwrap();
            assert_eq!(got, plain);
            let size = (got.0.len() + got.1.len() + got.2.len() + 1) as f64;
            for most in [size - 1.0, size, size + 1.0] {
                let below = hts_rle_encode_below(&d, most).unwrap();
                assert!(below.is_some() || size >= most);
            }
            let mut out = vec![9u8; d.len()];
            let n = hts_rle_decode(&got.0, &got.1, &got.2, &mut out).unwrap();
            assert_eq!((n, &out), (Some(d.len()), &d));
            // less room than it takes, and run lengths cut short
            if !d.is_empty() {
                let room = r.below(d.len() as u64) as usize;
                let n = hts_rle_decode(&got.0, &got.1, &got.2, &mut out[..room]).unwrap();
                assert_eq!(n, None);
                let cut = &got.1[..r.below(got.1.len() as u64 + 1) as usize];
                let n = hts_rle_decode(&got.0, cut, &got.2, &mut out).unwrap();
                assert!(n.is_some_and(|n| n >= got.0.len()));
            }
        }
    }

    #[test]
    fn rle_round_trip_and_limits() {
        let cases: [&[u8]; 6] = [
            b"",
            b"a",
            b"aaaa",
            b"abababab",
            b"aaabbbcxxxxxxxxxxxxxxx",
            &[7u8; 300],
        ];
        for d in cases {
            let (lits, runs, syms) = hts_rle_encode(d).unwrap();
            let mut out = vec![0u8; d.len()];
            let n = hts_rle_decode(&lits, &runs, &syms, &mut out).unwrap();
            assert_eq!(n, Some(d.len()));
            assert_eq!(&out, d);
        }
        // a run that would end at the buffer's end is C's failure (outp + rlen >= out_end)
        let (lits, runs, syms) = hts_rle_encode(b"aaaa").unwrap();
        assert_eq!(
            hts_rle_decode(&lits, &runs, &syms, &mut [0u8; 3]).unwrap(),
            None
        );
        // runs that end early read as 0: one byte per literal
        let mut out = [0u8; 4];
        assert_eq!(hts_rle_decode(b"aa", &[], b"a", &mut out).unwrap(), Some(2));
    }
}
