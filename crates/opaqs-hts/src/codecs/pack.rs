//! `pack.c` (htscodecs): bit-packing of inputs with at most 16 distinct symbols, used by
//! the X_PACK form of both rANS Nx16 and arith.

use super::{OOB_WRITE, R, rd, wr};

/// Whether [`hts_pack`] packs the input: it has at most 16 distinct symbols.
pub(crate) fn packable(data: &[u8]) -> bool {
    let mut seen = [false; 256];
    data.chunks(1 << 12).all(|d| {
        for &b in d {
            seen[usize::from(b)] = true;
        }
        seen.iter().filter(|&&s| s).count() <= 16
    })
}

/// `hts_pack` (pack.c 56-147). Writes the symbol map to `out[meta_at..]` (C writes it
/// even when it then gives up with more than 16 symbols) and returns
/// `(out_meta_len, packed bytes)`, or `None` where C returns NULL.
pub(crate) fn hts_pack(data: &[u8], out: &mut [u8], meta_at: usize) -> R<Option<(usize, Vec<u8>)>> {
    let mut p = [0u8; 256];
    let mut seen = [false; 256];
    let roomy = out.len() > meta_at + 256;
    for d in data.chunks(1 << 12) {
        for &b in d {
            seen[usize::from(b)] = true;
        }
        // too many already: what C writes to the map then, the caller writes over
        if roomy && seen.iter().filter(|&&s| s).count() > 16 {
            return Ok(None);
        }
    }
    let mut n = 0usize;
    for i in 0..256 {
        if seen[i] {
            p[i] = n as u8;
            n += 1;
            wr(out, meta_at + n, i as u8)?;
        }
    }
    wr(out, meta_at, n as u8)?; // 256 wraps to 0
    let meta_len = n + 1;
    if n > 16 {
        return Ok(None);
    }
    let code = |b: u8| p[usize::from(b)];
    let len = data.len();
    let mut packed = Vec::with_capacity(len + 1);
    if n > 4 {
        // 2 values per byte
        let (ch, rest) = data.as_chunks::<2>();
        for c in ch {
            packed.push(code(c[0]) | (code(c[1]) << 4));
        }
        if let [b] = rest {
            packed.push(code(*b));
        }
    } else if n > 2 {
        // 4 values per byte
        let (ch, rest) = data.as_chunks::<4>();
        for c in ch {
            packed.push(code(c[0]) | (code(c[1]) << 2) | (code(c[2]) << 4) | (code(c[3]) << 6));
        }
        if !rest.is_empty() {
            let mut v = 0u8;
            for (x, &b) in rest.iter().enumerate() {
                v |= code(b) << (2 * x);
            }
            packed.push(v);
        }
    } else if n > 1 {
        // 8 values per byte
        let (ch, rest) = data.as_chunks::<8>();
        for c in ch {
            let mut v = 0u8;
            for (x, &b) in c.iter().enumerate() {
                v |= code(b) << x;
            }
            packed.push(v);
        }
        if !rest.is_empty() {
            let mut v = 0u8;
            for (x, &b) in rest.iter().enumerate() {
                v |= code(b) << x;
            }
            packed.push(v);
        }
    }
    // one symbol (or none): nothing to store
    Ok(Some((meta_len, packed)))
}

/// `hts_unpack_meta` (pack.c 161-194): `(bytes used, nsym)`; 0 bytes is C's failure.
/// `nsym` is 1 for "not packed" (more than 16 symbols), else the values per byte.
pub(crate) fn hts_unpack_meta(data: &[u8], map: &mut [u8; 16]) -> (usize, i32) {
    let Some(&first) = data.first() else {
        return (0, 0);
    };
    let n = if first == 0 { 256 } else { usize::from(first) };
    let nsym = if n <= 1 {
        0
    } else if n <= 2 {
        8
    } else if n <= 4 {
        4
    } else if n <= 16 {
        2
    } else {
        return (1, 1);
    };
    if data.len() <= 1 {
        return (0, nsym);
    }
    let (mut j, mut c) = (1usize, 0usize);
    loop {
        map[c] = data[j];
        c += 1;
        j += 1;
        if !(c < n && j < data.len()) {
            break;
        }
    }
    (if c < n { 0 } else { j }, nsym)
}

/// The `N` values of every whole packed byte, from a table of all 256 bytes: how many
/// values were written.
fn unpack_bytes<const N: usize>(data: &[u8], out: &mut [u8], bits: usize, p: &[u8; 16]) -> usize {
    let mask = (1usize << bits) - 1;
    let mut table = [[0u8; N]; 256];
    for (b, t) in table.iter_mut().enumerate() {
        for (k, v) in t.iter_mut().enumerate() {
            *v = p[(b >> (bits * k)) & mask];
        }
    }
    let (whole, _) = out.as_chunks_mut::<N>();
    for (o, &b) in whole.iter_mut().zip(data) {
        *o = table[usize::from(b)];
    }
    whole.len().min(data.len()) * N
}

/// `hts_unpack` (pack.c 207-341): expands `data` into `out[..out_len]` (`out` is the C
/// buffer); `false` where C returns NULL.
pub(crate) fn hts_unpack(
    data: &[u8],
    out: &mut [u8],
    out_len: u64,
    nsym: i32,
    p: &[u8; 16],
) -> R<bool> {
    let len = data.len() as u64;
    let olen = usize::try_from(out_len).map_err(|_| OOB_WRITE)?;
    match nsym {
        1 => {
            out.get_mut(..data.len())
                .ok_or(OOB_WRITE)?
                .copy_from_slice(data);
            return Ok(true);
        }
        8 | 4 | 2 => {
            let per = nsym as u64;
            if out_len.div_ceil(per) > len {
                return Ok(false);
            }
            let o = out.get_mut(..olen).ok_or(OOB_WRITE)?;
            let bits = 8 / nsym as usize;
            let mask = (1u8 << bits).wrapping_sub(1);
            // the values of a whole packed byte at once
            let done = if olen >= 512 {
                match nsym {
                    8 => unpack_bytes::<8>(data, o, 1, p),
                    4 => unpack_bytes::<4>(data, o, 2, p),
                    _ => unpack_bytes::<2>(data, o, 4, p),
                }
            } else {
                0
            };
            for (i, v) in o.iter_mut().enumerate().skip(done) {
                let b = rd(data, i / nsym as usize)?;
                *v = p[usize::from((b >> (bits * (i % nsym as usize))) & mask)];
            }
        }
        0 => {
            out.get_mut(..olen).ok_or(OOB_WRITE)?.fill(p[0]);
        }
        _ => return Ok(false),
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_unpack_every_width() {
        for nsyms in [1usize, 2, 3, 4, 5, 16, 17] {
            for len in [0usize, 1, 2, 3, 7, 8, 9, 31, 33] {
                let data: Vec<u8> = (0..len).map(|i| (i % nsyms) as u8 * 3 + 1).collect();
                let mut meta = [0u8; 300];
                let r = hts_pack(&data, &mut meta, 0).unwrap();
                let distinct = data.iter().collect::<std::collections::BTreeSet<_>>().len();
                if distinct > 16 {
                    assert!(r.is_none());
                    continue;
                }
                let (mlen, packed) = r.unwrap();
                let mut map = [0u8; 16];
                let (used, nsym) = hts_unpack_meta(&meta[..mlen], &mut map);
                if distinct == 0 {
                    // n = 0 reads as 256 symbols: "not packed"
                    assert_eq!((used, nsym), (1, 1));
                    continue;
                }
                assert_eq!(used, mlen);
                let mut out = vec![0u8; len];
                assert!(hts_unpack(&packed, &mut out, len as u64, nsym, &map).unwrap());
                assert_eq!(out, data, "{nsyms} symbols, {len} bytes");
            }
        }
        // too short a packed stream is C's NULL, not a read past the end
        let map = [0u8; 16];
        let mut out = [0u8; 9];
        assert!(!hts_unpack(&[0], &mut out, 9, 8, &map).unwrap());
        assert_eq!(hts_unpack(&[0], &mut out, 9, 3, &map), Ok(false));
        assert_eq!(hts_unpack_meta(&[3, 1], &mut [0; 16]), (0, 4));
        assert!(hts_unpack(&[0, 1], &mut [0u8; 1], 1, 1, &map).is_err());
    }
}
