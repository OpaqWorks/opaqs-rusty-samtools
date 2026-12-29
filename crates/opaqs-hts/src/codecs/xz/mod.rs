//! xz decoding as liblzma 5.8.4 does it, outcome for outcome, for the CRAM LZMA block
//! (method 3). Sources (the mingw-w64-xz 5.8.4 build the reference samtools links):
//! `common\common.c` (`lzma_code`), `stream_decoder.c`, `stream_flags_*.c`,
//! `block_decoder.c`, `block_header_decoder.c`, `block_util.c`, `filter_*.c`,
//! `index_hash.c`, `vli_decoder.c`, `easy_decoder_memusage.c`, `lz\lz_decoder.[ch]`,
//! `lzma\lzma_decoder.c`, `lzma\lzma2_decoder.c`, `rangecoder\range_decoder.h`, `check\`,
//! `delta\delta_decoder.c` and the BCJ decoders of `simple\`.
//!
//! The C is a chain of resumable coders driven by `lzma_code`; the port keeps that shape
//! (each coder takes `in`/`in_pos`/`in_size` and `out`/`out_pos`/`out_size` and may stop
//! at any byte), because htslib's `lzma_mem_inflate` (cram_io.c 1049-1100) hands the
//! decoder growing output rooms and stops at the first call that uses up the input: where
//! the decoder stops inside a call decides what that function returns on a damaged or
//! truncated stream. [`xz_decompress`] is that function; [`XzDecoder`] is
//! `lzma_stream_decoder` + `lzma_code` with liblzma's return codes ([`Ret`]).
//!
//! The dictionary is allocated only after the memory limit test of the stream decoder
//! passed (ledger D15); [`xz_decompress`] keeps at most `limit + 1` bytes of output (the
//! caller compares the size anyway), counting the rest, and gives each `lzma_code` call a
//! room of the C's size, which its formula bounds by five times the input plus 32 KiB.
//! Malformed input never panics.

mod check;
mod filters;
mod lz;
mod stream;

#[cfg(test)]
mod tests;
#[cfg(test)]
pub(crate) mod testwriter;

pub use check::{
    CHECK_CRC32, CHECK_CRC64, CHECK_NONE, CHECK_SHA256, CheckState, Sha256, check_is_supported,
    check_size, crc32, crc64, crc64_update, sha256,
};

use std::fmt;

/// `lzma_ret` (api\lzma\base.h): the codes `lzma_code` gives, with the C's numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ret {
    /// `LZMA_OK`
    Ok = 0,
    /// `LZMA_STREAM_END`
    StreamEnd = 1,
    /// `LZMA_NO_CHECK`
    NoCheck = 2,
    /// `LZMA_UNSUPPORTED_CHECK`
    UnsupportedCheck = 3,
    /// `LZMA_GET_CHECK`
    GetCheck = 4,
    /// `LZMA_MEM_ERROR`
    MemError = 5,
    /// `LZMA_MEMLIMIT_ERROR`
    MemlimitError = 6,
    /// `LZMA_FORMAT_ERROR`
    FormatError = 7,
    /// `LZMA_OPTIONS_ERROR`
    OptionsError = 8,
    /// `LZMA_DATA_ERROR`
    DataError = 9,
    /// `LZMA_BUF_ERROR`
    BufError = 10,
    /// `LZMA_PROG_ERROR`
    ProgError = 11,
}

impl Ret {
    /// The number htslib prints with `%d`.
    #[must_use]
    pub fn code(self) -> i32 {
        self as i32
    }
}

impl fmt::Display for Ret {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.code())
    }
}

/// `lzma_action`: the two the stream decoder supports (`LZMA_RUN`, `LZMA_FINISH`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Action {
    /// `LZMA_RUN`
    Run,
    /// `LZMA_FINISH`
    Finish,
}

/// `LZMA_TELL_NO_CHECK`
pub const TELL_NO_CHECK: u32 = 0x01;
/// `LZMA_TELL_UNSUPPORTED_CHECK`
pub const TELL_UNSUPPORTED_CHECK: u32 = 0x02;
/// `LZMA_TELL_ANY_CHECK`
pub const TELL_ANY_CHECK: u32 = 0x04;
/// `LZMA_CONCATENATED`
pub const CONCATENATED: u32 = 0x08;
/// `LZMA_IGNORE_CHECK`
pub const IGNORE_CHECK: u32 = 0x10;
/// `LZMA_FAIL_FAST` (only the threaded decoder looks at it)
pub const FAIL_FAST: u32 = 0x20;

/// `LZMA_VLI_UNKNOWN`
pub(crate) const VLI_UNKNOWN: u64 = u64::MAX;
/// `LZMA_VLI_MAX`
pub(crate) const VLI_MAX: u64 = u64::MAX / 2;

/// `LZMA_MEMUSAGE_BASE` (common.h 143).
const MEMUSAGE_BASE: u64 = 1 << 15;
/// What an LZMA2 decoder needs besides its dictionary: `sizeof(lzma_lzma2_coder)`,
/// `sizeof(lzma_lzma1_decoder)`, `sizeof(lzma_coder)` of lz_decoder.c, `2 *
/// LZ_DICT_REPEAT_MAX` and `LZ_DICT_EXTRA` (lzma2_decoder.c 297, lzma_decoder.c 1237,
/// lz_decoder.c 329). The struct sizes are nominal: every limit test compares a chain with
/// the preset 9 chain, which holds the same LZMA2 part, so only the dictionary sizes and
/// the other filters of the chain decide (see [`EASY_DECODER_MEMUSAGE_9`]).
pub(crate) const LZMA2_FIXED: u64 = 28_800 + 2 * 288 + 32;
/// `sizeof(lzma_delta_coder)` (delta_common.c 69), nominal: any positive size decides the
/// same, see [`LZMA2_FIXED`].
pub(crate) const DELTA_MEMUSAGE: u64 = 352;
/// A BCJ filter: no memusage function, so 1 KiB (filter_common.c 370-377).
pub(crate) const BCJ_MEMUSAGE: u64 = 1024;

/// `lzma_easy_decoder_memusage(9)`: LZMA2 with a 64 MiB dictionary
/// (lzma_encoder_presets.c, easy_decoder_memusage.c). A stream whose chain needs more fails
/// with [`Ret::MemlimitError`]: an LZMA2 dictionary over 64 MiB, or 64 MiB with any other
/// filter in front.
pub const EASY_DECODER_MEMUSAGE_9: u64 = LZMA2_FIXED + (1 << 26) + MEMUSAGE_BASE;

/// `lzma_bufcpy` (common.c 95-118).
pub(crate) fn bufcpy(
    inp: &[u8],
    in_pos: &mut usize,
    in_size: usize,
    out: &mut [u8],
    out_pos: &mut usize,
    out_size: usize,
) -> usize {
    let n = (in_size - *in_pos).min(out_size - *out_pos);
    out[*out_pos..*out_pos + n].copy_from_slice(&inp[*in_pos..*in_pos + n]);
    *in_pos += n;
    *out_pos += n;
    n
}

/// `lzma_internal_sequence` of common.h.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ISeq {
    Run,
    Finish,
    End,
    Error,
}

/// One `lzma_code` call: its return code and the bytes it took and gave.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Step {
    /// The code `lzma_code` returned.
    pub ret: Ret,
    /// Input bytes consumed.
    pub used: usize,
    /// Output bytes written.
    pub written: usize,
}

/// `lzma_stream` set up by `lzma_stream_decoder(&strm, memlimit, flags)`, driven by
/// [`XzDecoder::code`] (`lzma_code`, common.c 205-397).
pub struct XzDecoder {
    sd: stream::StreamDecoder,
    seq: ISeq,
    allow_buf_error: bool,
    /// `strm->internal->avail_in`
    internal_avail_in: usize,
    /// `strm->total_in`
    pub total_in: u64,
    /// `strm->total_out`
    pub total_out: u64,
}

impl std::fmt::Debug for XzDecoder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("XzDecoder")
            .field("total_in", &self.total_in)
            .field("total_out", &self.total_out)
            .finish_non_exhaustive()
    }
}

impl XzDecoder {
    /// `lzma_stream_decoder`: `Err(Ret::OptionsError)` for flags it does not know.
    ///
    /// # Errors
    /// [`Ret::OptionsError`] as the C.
    pub fn new(memlimit: u64, flags: u32) -> Result<Self, Ret> {
        if flags
            & !(TELL_NO_CHECK
                | TELL_UNSUPPORTED_CHECK
                | TELL_ANY_CHECK
                | CONCATENATED
                | IGNORE_CHECK
                | FAIL_FAST)
            != 0
        {
            return Err(Ret::OptionsError);
        }
        Ok(Self {
            sd: stream::StreamDecoder::new(memlimit.max(1), flags),
            seq: ISeq::Run,
            allow_buf_error: false,
            internal_avail_in: 0,
            total_in: 0,
            total_out: 0,
        })
    }

    /// `lzma_code(strm, action)` with `next_in`/`avail_in` = `input` and
    /// `next_out`/`avail_out` = `out`.
    pub fn code(&mut self, input: &[u8], out: &mut [u8], action: Action) -> Step {
        let none = |ret| Step {
            ret,
            used: 0,
            written: 0,
        };
        match self.seq {
            ISeq::Run => {
                if action == Action::Finish {
                    self.seq = ISeq::Finish;
                }
            }
            ISeq::Finish => {
                if action != Action::Finish || self.internal_avail_in != input.len() {
                    return none(Ret::ProgError);
                }
            }
            ISeq::End => return none(Ret::StreamEnd),
            ISeq::Error => return none(Ret::ProgError),
        }
        let (mut in_pos, mut out_pos) = (0usize, 0usize);
        let out_size = out.len();
        let mut ret = self.sd.decode(
            input,
            &mut in_pos,
            input.len(),
            out,
            &mut out_pos,
            out_size,
            action,
        );
        self.total_in += in_pos as u64;
        self.total_out += out_pos as u64;
        self.internal_avail_in = input.len() - in_pos;
        match ret {
            Ret::Ok => {
                if out_pos == 0 && in_pos == 0 {
                    if self.allow_buf_error {
                        ret = Ret::BufError;
                    } else {
                        self.allow_buf_error = true;
                    }
                } else {
                    self.allow_buf_error = false;
                }
            }
            Ret::StreamEnd => {
                self.seq = ISeq::End;
                self.allow_buf_error = false;
            }
            Ret::NoCheck | Ret::UnsupportedCheck | Ret::GetCheck | Ret::MemlimitError => {
                self.allow_buf_error = false;
            }
            _ => self.seq = ISeq::Error,
        }
        Step {
            ret,
            used: in_pos,
            written: out_pos,
        }
    }
}

/// Why [`xz_decompress`] gave no output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum XzError {
    /// An `lzma_code(LZMA_RUN)` call failed: htslib logs "LZMA decode failure (error %d)".
    Run(Ret),
    /// The closing `lzma_code(LZMA_FINISH)` failed: htslib logs "Call to lzma_code failed
    /// with error %d".
    Finish(Ret),
    /// The C succeeded with this many bytes, more than the caller's limit (the bytes past
    /// the limit were counted, not kept).
    Longer(u64),
}

impl fmt::Display for XzError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Run(r) => write!(f, "LZMA decode failure (error {r})"),
            Self::Finish(r) => write!(f, "Call to lzma_code failed with error {r}"),
            Self::Longer(n) => write!(f, "{n} bytes, more than the declared size"),
        }
    }
}

impl std::error::Error for XzError {}

/// htslib's `lzma_mem_inflate(cdata, csize, &size)` (cram_io.c 1049-1100): one stream
/// (flags 0, so bytes after it are ignored), memory limit `lzma_easy_decoder_memusage(9)`,
/// the C's output growth (`avail_in * 4 + 32768` whenever the room is below the input
/// left), `LZMA_RUN` until the input is used up or the stream ends, then one
/// `LZMA_FINISH`. `Ok` holds what the C returns (it may be shorter than the stream's data:
/// a truncated stream that the closing call cannot finish still "succeeds" in C). An
/// output over `limit` bytes is [`XzError::Longer`]: the C returns it and the caller's size
/// test fails it.
///
/// # Errors
/// As above.
pub fn xz_decompress(input: &[u8], limit: usize) -> Result<Vec<u8>, XzError> {
    let mut d = XzDecoder::new(EASY_DECODER_MEMUSAGE_9, 0).map_err(XzError::Run)?;
    let mut kept: Vec<u8> = Vec::new();
    let mut scratch: Vec<u8> = Vec::new();
    let keep = limit.saturating_add(1);
    // no memory is `LZMA_MEM_ERROR` (C's realloc fails and the output is NULL)
    let no_room = XzError::Run(Ret::MemError);
    let take = |kept: &mut Vec<u8>, s: &[u8]| {
        let room = keep.saturating_sub(kept.len()).min(s.len());
        if !crate::room::grow(kept, room) {
            return Err(no_room);
        }
        kept.extend_from_slice(&s[..room]);
        Ok(())
    };
    let widen = |scratch: &mut Vec<u8>, n: usize| {
        let more = n.saturating_sub(scratch.len());
        if !crate::room::grow(scratch, more) {
            return Err(no_room);
        }
        scratch.resize(scratch.len() + more, 0);
        Ok(())
    };
    let (mut out_size, mut out_pos) = (0u64, 0u64);
    let mut next_in = 0usize;
    let mut avail_out = 0usize;
    while next_in < input.len() {
        let avail_in = input.len() - next_in;
        if avail_in as u64 > out_size - out_pos {
            out_size += avail_in as u64 * 4 + 32768;
        }
        avail_out = usize::try_from(out_size - out_pos).unwrap_or(usize::MAX);
        widen(&mut scratch, avail_out)?;
        let s = d.code(&input[next_in..], &mut scratch[..avail_out], Action::Run);
        take(&mut kept, &scratch[..s.written])?;
        next_in += s.used;
        avail_out -= s.written;
        if s.ret != Ret::Ok && s.ret != Ret::StreamEnd {
            return Err(XzError::Run(s.ret));
        }
        out_pos = d.total_out;
        if s.ret == Ret::StreamEnd {
            break;
        }
    }
    widen(&mut scratch, avail_out)?;
    let s = d.code(&input[next_in..], &mut scratch[..avail_out], Action::Finish);
    take(&mut kept, &scratch[..s.written])?;
    if s.ret != Ret::Ok && s.ret != Ret::StreamEnd {
        return Err(XzError::Finish(s.ret));
    }
    if d.total_out > limit as u64 {
        return Err(XzError::Longer(d.total_out));
    }
    Ok(kept)
}
