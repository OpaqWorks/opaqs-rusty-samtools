//! The integrity checks of liblzma 5.8.4 (`check\`): CRC32 (`crc32_fast.c`), CRC64
//! (`crc64_fast.c`) and SHA-256 (`sha256.c`). The table, slicing and CLMUL variants of the
//! C all give the same values; these are the plain forms. `check.c`: `lzma_check_size`,
//! `lzma_check_is_supported`, and the stored form of each result (`lzma_check_finish`:
//! CRC32 and CRC64 little-endian, SHA-256 as its digest bytes).

/// `LZMA_CHECK_NONE`.
pub const CHECK_NONE: u8 = 0;
/// `LZMA_CHECK_CRC32`.
pub const CHECK_CRC32: u8 = 1;
/// `LZMA_CHECK_CRC64`.
pub const CHECK_CRC64: u8 = 4;
/// `LZMA_CHECK_SHA256`.
pub const CHECK_SHA256: u8 = 10;

/// `lzma_check_size` (check.c 37-51): the stored size of every check ID 0-15, supported or
/// not.
#[must_use]
pub fn check_size(id: u8) -> usize {
    const SIZES: [usize; 16] = [0, 4, 4, 4, 8, 8, 8, 16, 16, 16, 32, 32, 32, 64, 64, 64];
    SIZES[usize::from(id & 15)]
}

/// `lzma_check_is_supported` (check.c 15-34) for the reference build, which has all three.
#[must_use]
pub fn check_is_supported(id: u8) -> bool {
    matches!(id, CHECK_NONE | CHECK_CRC32 | CHECK_CRC64 | CHECK_SHA256)
}

/// `lzma_crc32` from 0 (the same CRC as zlib's).
#[must_use]
pub fn crc32(data: &[u8]) -> u32 {
    crc32fast::hash(data)
}

const fn crc64_table() -> [u64; 256] {
    let mut t = [0u64; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u64;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 {
                (c >> 1) ^ 0xC96C_5795_D787_0F42
            } else {
                c >> 1
            };
            k += 1;
        }
        t[i] = c;
        i += 1;
    }
    t
}

static CRC64_TABLE: [u64; 256] = crc64_table();

/// `lzma_crc64(buf, size, crc)` (ECMA-182, reflected): continue `crc` over `data`.
#[must_use]
pub fn crc64_update(crc: u64, data: &[u8]) -> u64 {
    let mut c = !crc;
    for &b in data {
        c = CRC64_TABLE[((c ^ u64::from(b)) & 0xFF) as usize] ^ (c >> 8);
    }
    !c
}

/// `lzma_crc64` from 0.
#[must_use]
pub fn crc64(data: &[u8]) -> u64 {
    crc64_update(0, data)
}

const SHA_K: [u32; 64] = [
    0x428a_2f98,
    0x7137_4491,
    0xb5c0_fbcf,
    0xe9b5_dba5,
    0x3956_c25b,
    0x59f1_11f1,
    0x923f_82a4,
    0xab1c_5ed5,
    0xd807_aa98,
    0x1283_5b01,
    0x2431_85be,
    0x550c_7dc3,
    0x72be_5d74,
    0x80de_b1fe,
    0x9bdc_06a7,
    0xc19b_f174,
    0xe49b_69c1,
    0xefbe_4786,
    0x0fc1_9dc6,
    0x240c_a1cc,
    0x2de9_2c6f,
    0x4a74_84aa,
    0x5cb0_a9dc,
    0x76f9_88da,
    0x983e_5152,
    0xa831_c66d,
    0xb003_27c8,
    0xbf59_7fc7,
    0xc6e0_0bf3,
    0xd5a7_9147,
    0x06ca_6351,
    0x1429_2967,
    0x27b7_0a85,
    0x2e1b_2138,
    0x4d2c_6dfc,
    0x5338_0d13,
    0x650a_7354,
    0x766a_0abb,
    0x81c2_c92e,
    0x9272_2c85,
    0xa2bf_e8a1,
    0xa81a_664b,
    0xc24b_8b70,
    0xc76c_51a3,
    0xd192_e819,
    0xd699_0624,
    0xf40e_3585,
    0x106a_a070,
    0x19a4_c116,
    0x1e37_6c08,
    0x2748_774c,
    0x34b0_bcb5,
    0x391c_0cb3,
    0x4ed8_aa4a,
    0x5b9c_ca4f,
    0x682e_6ff3,
    0x748f_82ee,
    0x78a5_636f,
    0x84c8_7814,
    0x8cc7_0208,
    0x90be_fffa,
    0xa450_6ceb,
    0xbef9_a3f7,
    0xc671_78f2,
];

/// SHA-256 (FIPS 180-4), fed in pieces.
#[derive(Clone, Debug)]
pub struct Sha256 {
    h: [u32; 8],
    buf: [u8; 64],
    n: usize,
    len: u64,
}

impl Default for Sha256 {
    fn default() -> Self {
        Self {
            h: [
                0x6a09_e667,
                0xbb67_ae85,
                0x3c6e_f372,
                0xa54f_f53a,
                0x510e_527f,
                0x9b05_688c,
                0x1f83_d9ab,
                0x5be0_cd19,
            ],
            buf: [0; 64],
            n: 0,
            len: 0,
        }
    }
}

impl Sha256 {
    fn block(&mut self, b: &[u8; 64]) {
        let mut w = [0u32; 64];
        for (i, c) in b.as_chunks::<4>().0.iter().enumerate() {
            w[i] = u32::from_be_bytes([c[0], c[1], c[2], c[3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut bb, mut c, mut d, mut e, mut f, mut g, mut h] = self.h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ (!e & g);
            let t1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(SHA_K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & bb) ^ (a & c) ^ (bb & c);
            let t2 = s0.wrapping_add(maj);
            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = bb;
            bb = a;
            a = t1.wrapping_add(t2);
        }
        for (x, y) in self.h.iter_mut().zip([a, bb, c, d, e, f, g, h]) {
            *x = x.wrapping_add(y);
        }
    }

    /// Hash more bytes.
    pub fn update(&mut self, mut data: &[u8]) {
        self.len = self.len.wrapping_add(data.len() as u64);
        while !data.is_empty() {
            let take = (64 - self.n).min(data.len());
            self.buf[self.n..self.n + take].copy_from_slice(&data[..take]);
            self.n += take;
            data = &data[take..];
            if self.n == 64 {
                let b = self.buf;
                self.block(&b);
                self.n = 0;
            }
        }
    }

    /// The digest.
    #[must_use]
    pub fn finish(mut self) -> [u8; 32] {
        let bits = self.len.wrapping_mul(8);
        self.update(&[0x80]);
        while self.n != 56 {
            self.update(&[0]);
        }
        let b = self.buf;
        let mut last = b;
        last[56..].copy_from_slice(&bits.to_be_bytes());
        self.block(&last);
        let mut out = [0u8; 32];
        for (i, x) in self.h.iter().enumerate() {
            out[i * 4..i * 4 + 4].copy_from_slice(&x.to_be_bytes());
        }
        out
    }
}

/// SHA-256 of `data`.
#[must_use]
pub fn sha256(data: &[u8]) -> [u8; 32] {
    let mut s = Sha256::default();
    s.update(data);
    s.finish()
}

/// `lzma_check_state` for one check ID (`lzma_check_init`, `_update`, `_finish`). An
/// unsupported ID keeps no state: `lzma_check_init` does nothing for it.
#[derive(Clone, Debug)]
pub enum CheckState {
    /// None or an unsupported ID.
    Nothing,
    /// CRC32 so far.
    Crc32(crc32fast::Hasher),
    /// CRC64 so far.
    Crc64(u64),
    /// SHA-256 so far.
    Sha256(Box<Sha256>),
}

impl CheckState {
    /// `lzma_check_init`.
    #[must_use]
    pub fn new(id: u8) -> Self {
        match id {
            CHECK_CRC32 => Self::Crc32(crc32fast::Hasher::new()),
            CHECK_CRC64 => Self::Crc64(0),
            CHECK_SHA256 => Self::Sha256(Box::default()),
            _ => Self::Nothing,
        }
    }

    /// `lzma_check_update`.
    pub fn update(&mut self, data: &[u8]) {
        match self {
            Self::Nothing => {}
            Self::Crc32(h) => h.update(data),
            Self::Crc64(c) => *c = crc64_update(*c, data),
            Self::Sha256(s) => s.update(data),
        }
    }

    /// `lzma_check_finish`: the bytes the stored check must equal.
    #[must_use]
    pub fn finish(&self) -> Vec<u8> {
        match self {
            Self::Nothing => Vec::new(),
            Self::Crc32(h) => h.clone().finalize().to_le_bytes().to_vec(),
            Self::Crc64(c) => c.to_le_bytes().to_vec(),
            Self::Sha256(s) => s.as_ref().clone().finish().to_vec(),
        }
    }
}
