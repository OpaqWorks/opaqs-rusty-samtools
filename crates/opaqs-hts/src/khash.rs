//! `khash.h` with integer keys (`KHASH_MAP_INIT_INT`, `kh_int_hash_func` = the key itself),
//! ported operation for operation: the same bucket count, flags, quadratic probing, rehash
//! "kick-out" order and deleted-slot reuse. htslib writes index bins in bucket order
//! (`kh_begin` .. `kh_end`), so the bucket a key lands in decides the bytes of a `.bai`.
//! (khash.h lines 196-406.)

/// `__ac_HASH_UPPER`.
const HASH_UPPER: f64 = 0.77;

/// A map by read name (or another string of bytes) whose order nobody sees.
pub type NameMap<V> = std::collections::HashMap<Vec<u8>, V, Quick>;

/// The hasher of tables whose order is not C's and is not seen: a multiplication for every
/// eight bytes. The standard one costs several times that for the names and coordinates that
/// `markdup` and the overlap search look up for every read. Like the standard one it starts
/// from a number of this run, so that no input can be made to fill one bucket.
#[derive(Debug, Clone, Copy)]
pub struct Quick(u64);

impl Default for Quick {
    fn default() -> Self {
        use std::hash::{BuildHasher, RandomState};
        static SEED: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
        Self(*SEED.get_or_init(|| RandomState::new().hash_one(1u8)))
    }
}

impl std::hash::BuildHasher for Quick {
    type Hasher = QuickHasher;
    #[inline]
    fn build_hasher(&self) -> QuickHasher {
        QuickHasher(self.0)
    }
}

/// See [`Quick`].
#[derive(Debug, Clone, Copy)]
pub struct QuickHasher(u64);

impl QuickHasher {
    #[inline]
    fn mix(&mut self, v: u64) {
        let x = u128::from(self.0 ^ v) * 0x9e37_79b9_7f4a_7c15;
        self.0 = (x as u64) ^ ((x >> 64) as u64);
    }
}

impl std::hash::Hasher for QuickHasher {
    #[inline]
    fn write(&mut self, b: &[u8]) {
        let (words, rest) = b.as_chunks::<8>();
        for w in words {
            self.mix(u64::from_le_bytes(*w));
        }
        let mut last = [0; 8];
        last[..rest.len()].copy_from_slice(rest);
        self.mix(u64::from_le_bytes(last) ^ (b.len() as u64) << 56);
    }
    #[inline]
    fn write_u8(&mut self, v: u8) {
        self.mix(u64::from(v));
    }
    #[inline]
    fn write_u32(&mut self, v: u32) {
        self.mix(u64::from(v));
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        self.mix(v);
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.mix(v as u64);
    }
    #[inline]
    fn write_i32(&mut self, v: i32) {
        self.mix(v as u64);
    }
    #[inline]
    fn write_i64(&mut self, v: i64) {
        self.mix(v as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

/// `kroundup32` on a `khint_t` (wraps exactly as the C macro does: 0 stays 0).
pub fn kroundup32(x: u32) -> u32 {
    let mut x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// `__ac_fsize(m)`.
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

fn isempty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
fn isdel(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
fn iseither(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}

/// A key of a khash table: its hash function (`kh_int_hash_func` = the key itself,
/// `kh_str_hash_func` = `__ac_FNV1a_hash_string` in htslib 1.25).
pub trait KhKey: Clone + Default + PartialEq {
    fn kh_hash(&self) -> u32;
}

impl KhKey for u32 {
    fn kh_hash(&self) -> u32 {
        *self
    }
}

/// `kh_int64_hash_func`: `(khint32_t)((key)>>33^(key)^(key)<<11)`.
impl KhKey for u64 {
    fn kh_hash(&self) -> u32 {
        let k = *self;
        ((k >> 33) ^ k ^ (k << 11)) as u32
    }
}

impl KhKey for Vec<u8> {
    fn kh_hash(&self) -> u32 {
        fnv1a_hash_string(self)
    }
}

/// `__ac_FNV1a_hash_string(s)` up to the first NUL.
pub fn fnv1a_hash_string(s: &[u8]) -> u32 {
    let mut h: u32 = 2_166_136_261;
    for &c in s {
        if c == 0 {
            break;
        }
        h = (h ^ u32::from(c)).wrapping_mul(16_777_619);
    }
    h
}

/// `__ac_Wang_hash(key)`.
pub fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// `__ac_X31_hash_string(s)` up to the first NUL, with C's `char` signed as on x86-64
/// (a byte >= 0x80 is sign-extended before the cast to `khint_t`).
pub fn x31_hash_string(s: &[u8]) -> u32 {
    let c = |b: u8| i32::from(b as i8) as u32;
    let s = &s[..s.iter().position(|&b| b == 0).unwrap_or(s.len())];
    let Some((&first, rest)) = s.split_first() else {
        return 0;
    };
    let mut h = c(first);
    if h != 0 {
        for &b in rest {
            h = (h << 5).wrapping_sub(h).wrapping_add(c(b));
        }
    }
    h
}

/// `khash_t`: a map from `K` keys to `V`.
#[derive(Debug, Clone, Default)]
pub struct KhMap<K, V> {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<K>,
    vals: Vec<V>,
}

/// `kh_bin_t` and friends (`KHASH_MAP_INIT_INT`).
pub type KhInt<V> = KhMap<u32, V>;
/// `KHASH_MAP_INIT_STR` (keys without their NUL).
pub type KhStr<V> = KhMap<Vec<u8>, V>;

impl<V: Default> KhInt<V> {
    /// `kh_get`: the bucket of `key`, or [`KhMap::end`] when absent.
    pub fn get(&self, key: u32) -> u32 {
        self.get_key(&key)
    }

    /// `kh_key(h, x)`.
    pub fn key(&self, x: u32) -> u32 {
        self.keys[x as usize]
    }

    /// `kh_put`.
    pub fn put(&mut self, key: u32) -> Result<(u32, i32), ()> {
        self.put_key(key)
    }
}

impl<K: KhKey, V: Default> KhMap<K, V> {
    /// `kh_init`.
    pub fn new() -> Self {
        Self {
            n_buckets: 0,
            size: 0,
            n_occupied: 0,
            upper_bound: 0,
            flags: Vec::new(),
            keys: Vec::new(),
            vals: Vec::new(),
        }
    }

    /// `kh_end`.
    pub fn end(&self) -> u32 {
        self.n_buckets
    }

    /// `kh_size`.
    pub fn size(&self) -> u32 {
        self.size
    }

    /// `kh_exist(h, x)`.
    pub fn exist(&self, x: u32) -> bool {
        !iseither(&self.flags, x)
    }

    /// `kh_key(h, x)`.
    pub fn key_ref(&self, x: u32) -> &K {
        &self.keys[x as usize]
    }

    /// `kh_val(h, x)`.
    pub fn val(&self, x: u32) -> &V {
        &self.vals[x as usize]
    }

    /// `kh_val(h, x)` for writing.
    pub fn val_mut(&mut self, x: u32) -> &mut V {
        &mut self.vals[x as usize]
    }

    /// `kh_get`: the bucket of `key`, or [`KhMap::end`] when absent.
    pub fn get_key(&self, key: &K) -> u32 {
        if self.n_buckets == 0 {
            return 0;
        }
        let mask = self.n_buckets - 1;
        let mut step = 0u32;
        let mut i = key.kh_hash() & mask;
        let last = i;
        while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != *key) {
            step = step.wrapping_add(1);
            i = i.wrapping_add(step) & mask;
            if i == last {
                return self.n_buckets;
            }
        }
        if iseither(&self.flags, i) {
            self.n_buckets
        } else {
            i
        }
    }

    /// `kh_resize`: `Err(())` where C fails (more than 2^31 buckets asked for).
    pub fn resize(&mut self, new_n_buckets: u32) -> Result<(), ()> {
        if new_n_buckets > 1u32 << 31 {
            return Err(());
        }
        let mut new_n_buckets = kroundup32(new_n_buckets);
        if new_n_buckets < 4 {
            new_n_buckets = 4;
        }
        if self.size >= (f64::from(new_n_buckets) * HASH_UPPER + 0.5) as u32 {
            // requested size is too small
            return Ok(());
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n_buckets)];
        if self.n_buckets < new_n_buckets {
            self.keys.resize(new_n_buckets as usize, K::default());
            self.vals.resize_with(new_n_buckets as usize, V::default);
        }
        let new_mask = new_n_buckets - 1;
        for j in 0..self.n_buckets {
            if iseither(&self.flags, j) {
                continue;
            }
            let mut key = std::mem::take(&mut self.keys[j as usize]);
            let mut val = std::mem::take(&mut self.vals[j as usize]);
            set_isdel_true(&mut self.flags, j);
            loop {
                // kick-out process; sort of like in Cuckoo hashing
                let mut step = 0u32;
                let mut i = key.kh_hash() & new_mask;
                while !isempty(&new_flags, i) {
                    step = step.wrapping_add(1);
                    i = i.wrapping_add(step) & new_mask;
                }
                set_isempty_false(&mut new_flags, i);
                if i < self.n_buckets && !iseither(&self.flags, i) {
                    // kick out the existing element
                    std::mem::swap(&mut self.keys[i as usize], &mut key);
                    std::mem::swap(&mut self.vals[i as usize], &mut val);
                    set_isdel_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    self.vals[i as usize] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n_buckets {
            self.keys.truncate(new_n_buckets as usize);
            self.vals.truncate(new_n_buckets as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n_buckets;
        self.n_occupied = self.size;
        self.upper_bound = (f64::from(self.n_buckets) * HASH_UPPER + 0.5) as u32;
        Ok(())
    }

    /// `kh_put`: (bucket, ret) with ret 1 = new, 2 = a deleted slot reused, 0 = present;
    /// `Err(())` where C returns `ret = -1`.
    pub fn put_key(&mut self, key: K) -> Result<(u32, i32), ()> {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                // clear "deleted" elements
                self.resize(self.n_buckets - 1)?;
            } else {
                self.resize(self.n_buckets + 1)?;
            }
        }
        let mask = self.n_buckets - 1;
        let mut step = 0u32;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = key.kh_hash() & mask;
        if isempty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            while !isempty(&self.flags, i)
                && (isdel(&self.flags, i) || self.keys[i as usize] != key)
            {
                if isdel(&self.flags, i) {
                    site = i;
                }
                step = step.wrapping_add(1);
                i = i.wrapping_add(step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                if isempty(&self.flags, i) && site != self.n_buckets {
                    x = site;
                } else {
                    x = i;
                }
            }
        }
        if isempty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            Ok((x, 1))
        } else if isdel(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            Ok((x, 2))
        } else {
            Ok((x, 0))
        }
    }

    /// `kh_del`.
    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !iseither(&self.flags, x) {
            set_isdel_true(&mut self.flags, x);
            self.size -= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundup_wraps_like_the_macro() {
        assert_eq!(kroundup32(0), 0);
        assert_eq!(kroundup32(1), 1);
        assert_eq!(kroundup32(5), 8);
        assert_eq!(kroundup32(8), 8);
        assert_eq!(kroundup32(0x8000_0001), 0);
    }

    /// The bucket order of a small table, worked by hand from khash.h: 4 buckets, upper
    /// bound 3; the 4th insertion grows the table to 8 and rehashes in bucket order.
    /// `__ac_X31_hash_string`: h = h * 31 + c over signed chars, starting from the first;
    /// FNV-1a with its offset basis and prime; the Wang mix.
    #[test]
    fn string_hashes_follow_khash() {
        assert_eq!(fnv1a_hash_string(b""), 2_166_136_261);
        assert_eq!(fnv1a_hash_string(b"a"), 0xe40c_292c);
        assert_eq!(fnv1a_hash_string(b"a\0b"), 0xe40c_292c);
        // __ac_Wang_hash(1), worked step by step: 0xfffe8001 after `+= ~(k << 15)`, then
        // ^ (>> 10), + (<< 3), ^ (>> 6), + ~(<< 11), ^ (>> 16)
        let mut k: u32 = 1;
        k = k.wrapping_add(!(k << 15));
        k ^= k >> 10;
        k = k.wrapping_add(k << 3);
        k ^= k >> 6;
        k = k.wrapping_add(!(k << 11));
        k ^= k >> 16;
        assert_eq!(wang_hash(1), k);
        assert_eq!(x31_hash_string(b""), 0);
        assert_eq!(x31_hash_string(b"a"), 97);
        assert_eq!(x31_hash_string(b"ab"), 97 * 31 + 98);
        assert_eq!(x31_hash_string(b"ab\0cd"), 97 * 31 + 98);
        // 0xff is (char)-1 on x86: 0xffffffff, then * 31 + 'a'
        assert_eq!(
            x31_hash_string(b"\xffa"),
            0xffff_ffffu32.wrapping_mul(31).wrapping_add(97)
        );
        let mut h: KhStr<i32> = KhStr::new();
        for (i, k) in [&b"chr1"[..], b"chr2", b"x"].iter().enumerate() {
            let (x, r) = h.put_key(k.to_vec()).expect("put");
            assert_eq!(r, 1);
            *h.val_mut(x) = i as i32;
        }
        assert_eq!(*h.val(h.get_key(&b"chr2".to_vec())), 1);
        assert_eq!(h.get_key(&b"chr3".to_vec()), h.end());
    }

    #[test]
    fn bucket_order_follows_khash() {
        let mut h: KhInt<u32> = KhInt::new();
        for k in [4681u32, 37450, 585, 4682] {
            let (x, r) = h.put(k).expect("put");
            assert_eq!(r, 1);
            *h.val_mut(x) = k;
        }
        let order: Vec<u32> = (0..h.end())
            .filter(|&x| h.exist(x))
            .map(|x| h.key(x))
            .collect();
        // 4 buckets: 4681 -> 1, 37450 -> 2, 585 -> 1, 2 taken -> 0. The 4th put grows to 8
        // and rehashes old buckets 0..3: 585 -> 1 kicks 4681 out of old bucket 1, 4681 ->
        // 2 kicks 37450 out of old bucket 2, 37450 -> 3 (old bucket 3 empty). 4682 -> 2, 3
        // taken -> 5.
        assert_eq!(h.end(), 8);
        assert_eq!(order, vec![585, 4681, 37450, 4682]);
        for k in [4681u32, 37450, 585, 4682] {
            assert_eq!(*h.val(h.get(k)), k);
        }
        // a deleted slot is skipped by get and reused by put
        let x = h.get(585);
        h.del(x);
        assert_eq!(h.get(585), h.end());
        assert_eq!(h.size(), 3);
        let (y, r) = h.put(585).expect("put");
        assert_eq!((y, r), (x, 2));
    }
}
