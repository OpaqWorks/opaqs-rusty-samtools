//! The rANS and arithmetic codecs of CRAM: htscodecs 1.6.7 as bundled in htslib 1.25,
//! decode and encode, byte for byte.
//!
//! * [`rans4x8`]: `rANS_static.c` with `rANS_byte.h` (CRAM 3.0 "rANS", method 4).
//! * [`rans_nx16`]: `rANS_static4x16pr.c`, `rANS_static16_int.h` and `rANS_word.h`
//!   (CRAM 3.1 "rANS Nx16", method 5); [`rans32x16`]: the scalar `rANS_static32x16pr.c`
//!   behind its X_32 flag. The SIMD files are not ported: they write the scalar bytes.
//! * [`arith`]: `arith_dynamic.c` with `c_range_coder.h` and `c_simple_model.h`
//!   (CRAM 3.1 "adaptive arithmetic", method 6).
//! * [`fqzcomp`]: `fqzcomp_qual.c` (CRAM 3.1 "fqzcomp", method 7), on the same range coder.
//! * [`tok3`]: `tokenise_name3.c` (CRAM 3.1 "name tokeniser", method 8), on [`rans_nx16`]
//!   and [`arith`].
//! * [`pack`], [`rle`], [`varint`], [`utils`]: `pack.c`, `rle.c`, `varint.h`, `utils.h`.
//!
//! Errors. Where C returns NULL the port returns [`CodecError::Failed`]. Where C's
//! behaviour is undefined (a read or write outside its buffers, a read of memory it never
//! wrote) the port refuses with [`CodecError::Undefined`] (ledger D4). A decoder never
//! allocates more than the caller's `max_out` from a count in the stream (ledger D15):
//! CRAM passes the block's declared raw size and fails on any other size anyway.
//! Malformed input never panics.
// ported loops index several tables by the same symbol, as the C does
#![allow(clippy::needless_range_loop)]

pub mod arith;
pub mod bzip2;
pub mod fqzcomp;
pub mod pack;
pub mod rans32x16;
pub mod rans4x8;
mod rans_fast;
pub mod rans_nx16;
pub mod rle;
pub mod tok3;
pub mod utils;
pub mod varint;
pub mod xz;

pub use arith::{
    arith_compress, arith_compress_bound, arith_compress_to, arith_uncompress, arith_uncompress_to,
};
pub use bzip2::{
    Bz2Error, Bz2Stream, bz2_compress, bz2_compress_cram, bz2_decompress, bz2_decompress_stream,
};
pub use fqzcomp::{FqzDecoded, fqz_compress, fqz_decompress};
pub use rans_nx16::{
    rans_compress_4x16, rans_compress_bound_4x16, rans_compress_to_4x16, rans_uncompress_4x16,
    rans_uncompress_to_4x16,
};
pub use rans4x8::{rans_compress, rans_uncompress};
pub use tok3::{tok3_decode_names, tok3_encode_names};
pub use xz::{XzError, xz_decompress};

/// Why a codec call gave no output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CodecError {
    /// C returns NULL here (malformed stream, output buffer too small, input too big).
    Failed(&'static str),
    /// C's behaviour is undefined here: refused (ledger D4).
    Undefined(&'static str),
    /// The stream declares more output than the caller allows (ledger D15).
    TooLarge,
    /// A form C supports through a library this port does not carry (none in these codecs
    /// since bzip2 became native).
    Unsupported(&'static str),
}

impl std::fmt::Display for CodecError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Failed(w) => write!(f, "codec failed: {w}"),
            Self::Undefined(w) => write!(f, "undefined behaviour in the C code refused: {w}"),
            Self::TooLarge => f.write_str("declared size above the caller's limit"),
            Self::Unsupported(w) => write!(f, "unsupported codec form: {w}"),
        }
    }
}

impl std::error::Error for CodecError {}

/// Result of a codec step.
pub type R<T> = Result<T, CodecError>;

/// Order flags of `rANS_static4x16.h` and `arith_dynamic.h`.
pub mod flags {
    /// Order-1 model.
    pub const ORDER: i32 = 0x01;
    /// arith: order-0/1 externally coded (bzip2).
    pub const X_EXT: i32 = 0x04;
    /// rANS Nx16: 32 interleaved states.
    pub const X_32: i32 = 0x04;
    /// N-way byte striping.
    pub const X_STRIPE: i32 = 0x08;
    /// No size field (the caller knows the size).
    pub const X_NOSZ: i32 = 0x10;
    /// Uncompressed ("cat").
    pub const X_CAT: i32 = 0x20;
    /// Run-length encoding before the entropy coder.
    pub const X_RLE: i32 = 0x40;
    /// Bit-packing of up to 16 symbols.
    pub const X_PACK: i32 = 0x80;
    /// Striping: do not try order 0 for the sub-streams.
    pub const STRIPE_NO0: i32 = 1 << 16;
    /// Let the coder pick X_32 for large inputs (CRAM passes it).
    pub const SIMD_AUTO: i32 = 1 << 17;
}

/// A read past the end of a C buffer.
pub(crate) const OOB_READ: CodecError = CodecError::Undefined("read past a buffer");
/// A write outside a C buffer.
pub(crate) const OOB_WRITE: CodecError = CodecError::Undefined("write outside a buffer");

/// The output or scratch buffer of a decoder, whose size the stream gives; no room is
/// C's failed `malloc`: no output (ledger D15).
pub(crate) fn zeroed(n: usize) -> R<Vec<u8>> {
    crate::room::zeroed(n).ok_or(CodecError::Failed("out of memory"))
}

/// A 256 x 256 table made on the heap (`Box::new([[v; 256]; 256])` builds it on the stack
/// first: 256 KiB to 1 MiB).
pub(crate) fn table256<T: Copy>(v: T) -> Box<[[T; 256]; 256]> {
    vec![[v; 256]; 256]
        .into_boxed_slice()
        .try_into()
        .unwrap_or_else(|_| unreachable!("256 rows"))
}

/// `p[i]`, refused when C would read outside the buffer.
#[inline]
pub(crate) fn rd(p: &[u8], i: usize) -> R<u8> {
    p.get(i).copied().ok_or(OOB_READ)
}

/// `p[i] = v`, refused when C would write outside the buffer.
#[inline]
pub(crate) fn wr(p: &mut [u8], i: usize, v: u8) -> R<()> {
    *p.get_mut(i).ok_or(OOB_WRITE)? = v;
    Ok(())
}

/// C's `unsigned int` length of an input; inputs C cannot be given are refused.
#[inline]
pub(crate) fn len32(p: &[u8]) -> R<u32> {
    u32::try_from(p.len()).map_err(|_| CodecError::Failed("input over 4 GiB"))
}

/// A little-endian `uint32_t` at `p[i..i + 4]`.
#[inline]
pub(crate) fn le32(p: &[u8], i: usize) -> R<u32> {
    let b = p.get(i..i + 4).ok_or(OOB_READ)?;
    Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests7b;
