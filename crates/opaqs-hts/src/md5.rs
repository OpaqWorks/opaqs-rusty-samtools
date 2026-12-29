//! htslib's built-in MD5 (`md5.c`, the Alexander Peslyak / Solar Designer implementation
//! used when htslib is built without OpenSSL), ported step for step.

/// `hts_md5_context`.
#[derive(Debug, Clone)]
pub struct Md5 {
    lo: u32,
    hi: u32,
    a: u32,
    b: u32,
    c: u32,
    d: u32,
    buffer: [u8; 64],
}

fn f(x: u32, y: u32, z: u32) -> u32 {
    z ^ (x & (y ^ z))
}
fn g(x: u32, y: u32, z: u32) -> u32 {
    y ^ (z & (x ^ y))
}
fn h(x: u32, y: u32, z: u32) -> u32 {
    (x ^ y) ^ z
}
fn h2(x: u32, y: u32, z: u32) -> u32 {
    x ^ (y ^ z)
}
fn i(x: u32, y: u32, z: u32) -> u32 {
    y ^ (x | !z)
}

/// `STEP(f, a, b, c, d, x, t, s)`.
#[allow(clippy::too_many_arguments)]
fn step(
    fun: fn(u32, u32, u32) -> u32,
    a: &mut u32,
    b: u32,
    c: u32,
    d: u32,
    x: u32,
    t: u32,
    s: u32,
) {
    *a = a.wrapping_add(fun(b, c, d)).wrapping_add(x).wrapping_add(t);
    *a = a.rotate_left(s);
    *a = a.wrapping_add(b);
}

impl Default for Md5 {
    fn default() -> Self {
        Self::new()
    }
}

impl Md5 {
    /// `hts_md5_init`.
    pub fn new() -> Self {
        let mut m = Self {
            lo: 0,
            hi: 0,
            a: 0,
            b: 0,
            c: 0,
            d: 0,
            buffer: [0; 64],
        };
        m.reset();
        m
    }

    /// `hts_md5_reset`.
    pub fn reset(&mut self) {
        self.a = 0x6745_2301;
        self.b = 0xefcd_ab89;
        self.c = 0x98ba_dcfe;
        self.d = 0x1032_5476;
        self.lo = 0;
        self.hi = 0;
    }

    /// `body`: whole 64-byte blocks.
    fn body(&mut self, data: &[u8]) {
        let (mut a, mut b, mut c, mut d) = (self.a, self.b, self.c, self.d);
        for blk in data.as_chunks::<64>().0 {
            let x: [u32; 16] = std::array::from_fn(|n| {
                u32::from_le_bytes([blk[n * 4], blk[n * 4 + 1], blk[n * 4 + 2], blk[n * 4 + 3]])
            });
            let (sa, sb, sc, sd) = (a, b, c, d);
            // round 1
            step(f, &mut a, b, c, d, x[0], 0xd76a_a478, 7);
            step(f, &mut d, a, b, c, x[1], 0xe8c7_b756, 12);
            step(f, &mut c, d, a, b, x[2], 0x2420_70db, 17);
            step(f, &mut b, c, d, a, x[3], 0xc1bd_ceee, 22);
            step(f, &mut a, b, c, d, x[4], 0xf57c_0faf, 7);
            step(f, &mut d, a, b, c, x[5], 0x4787_c62a, 12);
            step(f, &mut c, d, a, b, x[6], 0xa830_4613, 17);
            step(f, &mut b, c, d, a, x[7], 0xfd46_9501, 22);
            step(f, &mut a, b, c, d, x[8], 0x6980_98d8, 7);
            step(f, &mut d, a, b, c, x[9], 0x8b44_f7af, 12);
            step(f, &mut c, d, a, b, x[10], 0xffff_5bb1, 17);
            step(f, &mut b, c, d, a, x[11], 0x895c_d7be, 22);
            step(f, &mut a, b, c, d, x[12], 0x6b90_1122, 7);
            step(f, &mut d, a, b, c, x[13], 0xfd98_7193, 12);
            step(f, &mut c, d, a, b, x[14], 0xa679_438e, 17);
            step(f, &mut b, c, d, a, x[15], 0x49b4_0821, 22);
            // round 2
            step(g, &mut a, b, c, d, x[1], 0xf61e_2562, 5);
            step(g, &mut d, a, b, c, x[6], 0xc040_b340, 9);
            step(g, &mut c, d, a, b, x[11], 0x265e_5a51, 14);
            step(g, &mut b, c, d, a, x[0], 0xe9b6_c7aa, 20);
            step(g, &mut a, b, c, d, x[5], 0xd62f_105d, 5);
            step(g, &mut d, a, b, c, x[10], 0x0244_1453, 9);
            step(g, &mut c, d, a, b, x[15], 0xd8a1_e681, 14);
            step(g, &mut b, c, d, a, x[4], 0xe7d3_fbc8, 20);
            step(g, &mut a, b, c, d, x[9], 0x21e1_cde6, 5);
            step(g, &mut d, a, b, c, x[14], 0xc337_07d6, 9);
            step(g, &mut c, d, a, b, x[3], 0xf4d5_0d87, 14);
            step(g, &mut b, c, d, a, x[8], 0x455a_14ed, 20);
            step(g, &mut a, b, c, d, x[13], 0xa9e3_e905, 5);
            step(g, &mut d, a, b, c, x[2], 0xfcef_a3f8, 9);
            step(g, &mut c, d, a, b, x[7], 0x676f_02d9, 14);
            step(g, &mut b, c, d, a, x[12], 0x8d2a_4c8a, 20);
            // round 3
            step(h, &mut a, b, c, d, x[5], 0xfffa_3942, 4);
            step(h2, &mut d, a, b, c, x[8], 0x8771_f681, 11);
            step(h, &mut c, d, a, b, x[11], 0x6d9d_6122, 16);
            step(h2, &mut b, c, d, a, x[14], 0xfde5_380c, 23);
            step(h, &mut a, b, c, d, x[1], 0xa4be_ea44, 4);
            step(h2, &mut d, a, b, c, x[4], 0x4bde_cfa9, 11);
            step(h, &mut c, d, a, b, x[7], 0xf6bb_4b60, 16);
            step(h2, &mut b, c, d, a, x[10], 0xbebf_bc70, 23);
            step(h, &mut a, b, c, d, x[13], 0x289b_7ec6, 4);
            step(h2, &mut d, a, b, c, x[0], 0xeaa1_27fa, 11);
            step(h, &mut c, d, a, b, x[3], 0xd4ef_3085, 16);
            step(h2, &mut b, c, d, a, x[6], 0x0488_1d05, 23);
            step(h, &mut a, b, c, d, x[9], 0xd9d4_d039, 4);
            step(h2, &mut d, a, b, c, x[12], 0xe6db_99e5, 11);
            step(h, &mut c, d, a, b, x[15], 0x1fa2_7cf8, 16);
            step(h2, &mut b, c, d, a, x[2], 0xc4ac_5665, 23);
            // round 4
            step(i, &mut a, b, c, d, x[0], 0xf429_2244, 6);
            step(i, &mut d, a, b, c, x[7], 0x432a_ff97, 10);
            step(i, &mut c, d, a, b, x[14], 0xab94_23a7, 15);
            step(i, &mut b, c, d, a, x[5], 0xfc93_a039, 21);
            step(i, &mut a, b, c, d, x[12], 0x655b_59c3, 6);
            step(i, &mut d, a, b, c, x[3], 0x8f0c_cc92, 10);
            step(i, &mut c, d, a, b, x[10], 0xffef_f47d, 15);
            step(i, &mut b, c, d, a, x[1], 0x8584_5dd1, 21);
            step(i, &mut a, b, c, d, x[8], 0x6fa8_7e4f, 6);
            step(i, &mut d, a, b, c, x[15], 0xfe2c_e6e0, 10);
            step(i, &mut c, d, a, b, x[6], 0xa301_4314, 15);
            step(i, &mut b, c, d, a, x[13], 0x4e08_11a1, 21);
            step(i, &mut a, b, c, d, x[4], 0xf753_7e82, 6);
            step(i, &mut d, a, b, c, x[11], 0xbd3a_f235, 10);
            step(i, &mut c, d, a, b, x[2], 0x2ad7_d2bb, 15);
            step(i, &mut b, c, d, a, x[9], 0xeb86_d391, 21);
            a = a.wrapping_add(sa);
            b = b.wrapping_add(sb);
            c = c.wrapping_add(sc);
            d = d.wrapping_add(sd);
        }
        (self.a, self.b, self.c, self.d) = (a, b, c, d);
    }

    /// `hts_md5_update`.
    pub fn update(&mut self, mut data: &[u8]) {
        let size = data.len() as u64;
        let saved_lo = self.lo;
        self.lo = (saved_lo.wrapping_add(size as u32)) & 0x1fff_ffff;
        if self.lo < saved_lo {
            self.hi = self.hi.wrapping_add(1);
        }
        self.hi = self.hi.wrapping_add((size >> 29) as u32);
        let used = (saved_lo & 0x3f) as usize;
        if used != 0 {
            let available = 64 - used;
            if data.len() < available {
                self.buffer[used..used + data.len()].copy_from_slice(data);
                return;
            }
            self.buffer[used..].copy_from_slice(&data[..available]);
            data = &data[available..];
            let buf = self.buffer;
            self.body(&buf);
        }
        if data.len() >= 64 {
            let whole = data.len() & !0x3f;
            self.body(&data[..whole]);
            data = &data[whole..];
        }
        self.buffer[..data.len()].copy_from_slice(data);
    }

    /// `hts_md5_final`: the digest (the context is wiped, as in C).
    pub fn finish(&mut self) -> [u8; 16] {
        let mut used = (self.lo & 0x3f) as usize;
        self.buffer[used] = 0x80;
        used += 1;
        let mut available = 64 - used;
        if available < 8 {
            self.buffer[used..].fill(0);
            let buf = self.buffer;
            self.body(&buf);
            used = 0;
            available = 64;
        }
        self.buffer[used..used + available - 8].fill(0);
        self.lo <<= 3;
        self.buffer[56..60].copy_from_slice(&self.lo.to_le_bytes());
        self.buffer[60..64].copy_from_slice(&self.hi.to_le_bytes());
        let buf = self.buffer;
        self.body(&buf);
        let mut r = [0u8; 16];
        r[0..4].copy_from_slice(&self.a.to_le_bytes());
        r[4..8].copy_from_slice(&self.b.to_le_bytes());
        r[8..12].copy_from_slice(&self.c.to_le_bytes());
        r[12..16].copy_from_slice(&self.d.to_le_bytes());
        *self = Self {
            lo: 0,
            hi: 0,
            a: 0,
            b: 0,
            c: 0,
            d: 0,
            buffer: [0; 64],
        };
        r
    }
}

/// `hts_md5_hex`.
pub fn hex(digest: &[u8; 16]) -> String {
    const H: &[u8; 16] = b"0123456789abcdef";
    let mut s = String::with_capacity(32);
    for &b in digest {
        s.push(H[usize::from(b >> 4)] as char);
        s.push(H[usize::from(b & 0xf)] as char);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn md5_of(parts: &[&[u8]]) -> String {
        let mut m = Md5::new();
        for p in parts {
            m.update(p);
        }
        hex(&m.finish())
    }

    /// RFC 1321 appendix A.5 test suite, plus split updates across block borders.
    #[test]
    fn rfc1321_vectors() {
        assert_eq!(md5_of(&[b""]), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(md5_of(&[b"a"]), "0cc175b9c0f1b6a831c399e269772661");
        assert_eq!(md5_of(&[b"abc"]), "900150983cd24fb0d6963f7d28e17f72");
        assert_eq!(
            md5_of(&[b"message digest"]),
            "f96b697d7cb7938d525a2f31aaf161d0"
        );
        assert_eq!(
            md5_of(&[b"abcdefghijklmnopqrstuvwxyz"]),
            "c3fcd3d76192e4007dfb496cca67e13b"
        );
        assert_eq!(
            md5_of(&[b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"]),
            "d174ab98d277d9f5a5611c2c9f419d9f"
        );
        let digits =
            b"12345678901234567890123456789012345678901234567890123456789012345678901234567890";
        assert_eq!(md5_of(&[digits]), "57edf4a22be3c955ac49da2e2107b67a");
        assert_eq!(
            md5_of(&[&digits[..3], &digits[3..64], &digits[64..70], &digits[70..]]),
            "57edf4a22be3c955ac49da2e2107b67a"
        );
        // 55 and 56 bytes: the padding fits / does not fit the last block
        assert_eq!(md5_of(&[&[b'A'; 55]]), md5_of(&[&[b'A'; 50], &[b'A'; 5]]));
        assert_ne!(md5_of(&[&[b'A'; 55]]), md5_of(&[&[b'A'; 56]]));
    }
}
