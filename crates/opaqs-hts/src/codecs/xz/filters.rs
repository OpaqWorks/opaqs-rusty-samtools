//! The decoder chain in front of LZMA2: `delta\delta_decoder.c` (with `delta_common.c`)
//! and `simple\simple_coder.c` with the BCJ decoders of `simple\` (x86, PowerPC, IA-64,
//! ARM, ARM-Thumb, ARM64, SPARC, RISC-V). Each filter is the `is_encoder == false` half
//! of its C function.

use super::lz::LzDecoder;
use super::{Action, Ret, bufcpy};

/// One coder of a decoder chain (`lzma_next_coder`).
pub(super) enum Coder {
    Lz(Box<LzDecoder>),
    Delta(Box<Delta>),
    Simple(Box<Simple>),
}

impl Coder {
    /// `next.code(...)`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn code(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        match self {
            Self::Lz(c) => c.code(inp, in_pos, in_size, out, out_pos, out_size),
            Self::Delta(c) => c.code(inp, in_pos, in_size, out, out_pos, out_size, action),
            Self::Simple(c) => c.code(inp, in_pos, in_size, out, out_pos, out_size, action),
        }
    }
}

/// `lzma_delta_coder` (delta_private.h) for decoding.
pub(super) struct Delta {
    next: Coder,
    distance: usize,
    pos: u8,
    history: [u8; 256],
}

impl Delta {
    /// `lzma_delta_decoder_init`: `dist` is 1-256 (from the property byte).
    pub(super) fn new(dist: usize, next: Coder) -> Self {
        Self {
            next,
            distance: dist,
            pos: 0,
            history: [0; 256],
        }
    }

    /// `delta_decode` (delta_decoder.c 30-52).
    #[allow(clippy::too_many_arguments)]
    fn code(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        let out_start = *out_pos;
        let ret = self
            .next
            .code(inp, in_pos, in_size, out, out_pos, out_size, action);
        for b in &mut out[out_start..*out_pos] {
            *b = b.wrapping_add(self.history[(self.distance + usize::from(self.pos)) & 0xFF]);
            self.history[usize::from(self.pos)] = *b;
            self.pos = self.pos.wrapping_sub(1);
        }
        ret
    }
}

/// The BCJ filters (filter IDs 4-11).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BcjKind {
    X86,
    PowerPc,
    Ia64,
    Arm,
    ArmThumb,
    Sparc,
    Arm64,
    RiscV,
}

impl BcjKind {
    /// The kind of filter ID `id`.
    pub(super) fn of(id: u64) -> Option<Self> {
        Some(match id {
            4 => Self::X86,
            5 => Self::PowerPc,
            6 => Self::Ia64,
            7 => Self::Arm,
            8 => Self::ArmThumb,
            9 => Self::Sparc,
            0x0A => Self::Arm64,
            0x0B => Self::RiscV,
            _ => return None,
        })
    }

    /// The `unfiltered_max` and `alignment` arguments of each `lzma_simple_coder_init` call.
    pub(super) fn unfiltered_max_alignment(self) -> (usize, u32) {
        match self {
            Self::X86 => (5, 1),
            Self::PowerPc | Self::Arm | Self::Sparc | Self::Arm64 => (4, 4),
            Self::Ia64 => (16, 16),
            Self::ArmThumb => (4, 2),
            Self::RiscV => (8, 2),
        }
    }
}

/// The filter function of a simple coder and its state.
struct Bcj {
    kind: BcjKind,
    prev_mask: u32,
    prev_pos: u32,
    now_pos: u32,
}

impl Bcj {
    /// `call_filter` (simple_coder.c 59-68).
    fn call(&mut self, buf: &mut [u8]) -> usize {
        let n = match self.kind {
            BcjKind::X86 => x86(&mut self.prev_mask, &mut self.prev_pos, self.now_pos, buf),
            BcjKind::PowerPc => powerpc(self.now_pos, buf),
            BcjKind::Ia64 => ia64(self.now_pos, buf),
            BcjKind::Arm => arm(self.now_pos, buf),
            BcjKind::ArmThumb => armthumb(self.now_pos, buf),
            BcjKind::Sparc => sparc(self.now_pos, buf),
            BcjKind::Arm64 => arm64(self.now_pos, buf),
            BcjKind::RiscV => riscv(self.now_pos, buf),
        };
        self.now_pos = self.now_pos.wrapping_add(n as u32);
        n
    }
}

/// `lzma_simple_coder` (simple_private.h) for decoding.
pub(super) struct Simple {
    next: Coder,
    bcj: Bcj,
    end_was_reached: bool,
    pos: usize,
    filtered: usize,
    size: usize,
    buffer: Vec<u8>,
}

impl Simple {
    /// `lzma_simple_coder_init` (simple_coder.c 230-278) after the start offset passed its
    /// alignment test.
    pub(super) fn new(kind: BcjKind, start_offset: u32, next: Coder) -> Self {
        let (unfiltered_max, _) = kind.unfiltered_max_alignment();
        Self {
            next,
            bcj: Bcj {
                kind,
                prev_mask: 0,
                prev_pos: 0u32.wrapping_sub(5),
                now_pos: start_offset,
            },
            end_was_reached: false,
            pos: 0,
            filtered: 0,
            size: 0,
            buffer: vec![0; 2 * unfiltered_max],
        }
    }

    /// `copy_or_code` (simple_coder.c 18-55) for a decoder (the next coder always exists).
    #[allow(clippy::too_many_arguments)]
    fn copy_or_code(
        next: &mut Coder,
        end_was_reached: &mut bool,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        let ret = next.code(inp, in_pos, in_size, out, out_pos, out_size, action);
        if ret == Ret::StreamEnd {
            *end_was_reached = true;
        } else if ret != Ret::Ok {
            return ret;
        }
        Ret::Ok
    }

    /// `simple_code` (simple_coder.c 71-211).
    #[allow(clippy::too_many_arguments)]
    fn code(
        &mut self,
        inp: &[u8],
        in_pos: &mut usize,
        in_size: usize,
        out: &mut [u8],
        out_pos: &mut usize,
        out_size: usize,
        action: Action,
    ) -> Ret {
        if self.pos < self.filtered {
            bufcpy(
                &self.buffer,
                &mut self.pos,
                self.filtered,
                out,
                out_pos,
                out_size,
            );
            if self.pos < self.filtered {
                return Ret::Ok;
            }
            if self.end_was_reached {
                return Ret::StreamEnd;
            }
        }
        self.filtered = 0;
        let out_avail = out_size - *out_pos;
        let buf_avail = self.size - self.pos;
        if out_avail > buf_avail || buf_avail == 0 {
            let out_start = *out_pos;
            out[*out_pos..*out_pos + buf_avail]
                .copy_from_slice(&self.buffer[self.pos..self.pos + buf_avail]);
            *out_pos += buf_avail;
            let ret = Self::copy_or_code(
                &mut self.next,
                &mut self.end_was_reached,
                inp,
                in_pos,
                in_size,
                out,
                out_pos,
                out_size,
                action,
            );
            if ret != Ret::Ok {
                return ret;
            }
            let size = *out_pos - out_start;
            let filtered = if size == 0 {
                0
            } else {
                self.bcj.call(&mut out[out_start..out_start + size])
            };
            let unfiltered = size - filtered;
            self.pos = 0;
            self.size = unfiltered;
            if self.end_was_reached {
                self.size = 0;
            } else if unfiltered > 0 {
                *out_pos -= unfiltered;
                self.buffer[..unfiltered].copy_from_slice(&out[*out_pos..*out_pos + unfiltered]);
            }
        } else if self.pos > 0 {
            self.buffer.copy_within(self.pos..self.pos + buf_avail, 0);
            self.size -= self.pos;
            self.pos = 0;
        }
        if self.size > 0 {
            let allocated = self.buffer.len();
            let mut size = self.size;
            let ret = Self::copy_or_code(
                &mut self.next,
                &mut self.end_was_reached,
                inp,
                in_pos,
                in_size,
                &mut self.buffer,
                &mut size,
                allocated,
                action,
            );
            self.size = size;
            if ret != Ret::Ok {
                return ret;
            }
            self.filtered = self.bcj.call(&mut self.buffer[..self.size]);
            if self.end_was_reached {
                self.filtered = self.size;
            }
            bufcpy(
                &self.buffer,
                &mut self.pos,
                self.filtered,
                out,
                out_pos,
                out_size,
            );
        }
        if self.end_was_reached && self.pos == self.size {
            return Ret::StreamEnd;
        }
        Ret::Ok
    }
}

fn rd32le(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

fn rd32be(b: &[u8], i: usize) -> u32 {
    u32::from_be_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

fn wr32le(b: &mut [u8], i: usize, v: u32) {
    b[i..i + 4].copy_from_slice(&v.to_le_bytes());
}

/// `x86_code` decoding (x86.c 24-110).
fn x86(prev_mask: &mut u32, prev_pos: &mut u32, now_pos: u32, buf: &mut [u8]) -> usize {
    const MASK_TO_BIT_NUMBER: [u32; 5] = [0, 1, 2, 2, 3];
    let ms = |b: u8| b == 0 || b == 0xFF;
    let size = buf.len();
    if size < 5 {
        return 0;
    }
    let mut pm = *prev_mask;
    let mut pp = *prev_pos;
    if now_pos.wrapping_sub(pp) > 5 {
        pp = now_pos.wrapping_sub(5);
    }
    let limit = size - 5;
    let mut i = 0usize;
    while i <= limit {
        let mut b = buf[i];
        if b != 0xE8 && b != 0xE9 {
            i += 1;
            continue;
        }
        let here = now_pos.wrapping_add(i as u32);
        let offset = here.wrapping_sub(pp);
        pp = here;
        if offset > 5 {
            pm = 0;
        } else {
            for _ in 0..offset {
                pm &= 0x77;
                pm <<= 1;
            }
        }
        b = buf[i + 4];
        if ms(b) && (pm >> 1) <= 4 && (pm >> 1) != 3 {
            let mut src = (u32::from(b) << 24)
                | (u32::from(buf[i + 3]) << 16)
                | (u32::from(buf[i + 2]) << 8)
                | u32::from(buf[i + 1]);
            let mut dest;
            loop {
                dest = src.wrapping_sub(here.wrapping_add(5));
                if pm == 0 {
                    break;
                }
                let k = MASK_TO_BIT_NUMBER[(pm >> 1) as usize];
                b = (dest >> (24 - k * 8)) as u8;
                if !ms(b) {
                    break;
                }
                src = dest ^ ((1u32 << (32 - k * 8)).wrapping_sub(1));
            }
            buf[i + 4] = !(((dest >> 24) & 1).wrapping_sub(1)) as u8;
            buf[i + 3] = (dest >> 16) as u8;
            buf[i + 2] = (dest >> 8) as u8;
            buf[i + 1] = dest as u8;
            i += 5;
            pm = 0;
        } else {
            i += 1;
            pm |= 1;
            if ms(b) {
                pm |= 0x10;
            }
        }
    }
    *prev_mask = pm;
    *prev_pos = pp;
    i
}

/// `powerpc_code` decoding (powerpc.c 18-50).
fn powerpc(now_pos: u32, buf: &mut [u8]) -> usize {
    let size = buf.len() & !3;
    let mut i = 0;
    while i < size {
        if (buf[i] >> 2) == 0x12 && (buf[i + 3] & 3) == 1 {
            let src = ((u32::from(buf[i]) & 3) << 24)
                | (u32::from(buf[i + 1]) << 16)
                | (u32::from(buf[i + 2]) << 8)
                | (u32::from(buf[i + 3]) & !3);
            let dest = src.wrapping_sub(now_pos.wrapping_add(i as u32));
            buf[i] = 0x48 | ((dest >> 24) & 0x03) as u8;
            buf[i + 1] = (dest >> 16) as u8;
            buf[i + 2] = (dest >> 8) as u8;
            buf[i + 3] &= 0x03;
            buf[i + 3] |= dest as u8;
        }
        i += 4;
    }
    i
}

/// `ia64_code` decoding (ia64.c 18-86).
#[allow(clippy::verbose_bit_mask)] // the C's tests, kept as written
fn ia64(now_pos: u32, buf: &mut [u8]) -> usize {
    const BRANCH_TABLE: [u32; 32] = [
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 6, 6, 0, 0, 7, 7, 4, 4, 0, 0, 4, 4,
        0, 0,
    ];
    let size = buf.len() & !15;
    let mut i = 0;
    while i < size {
        let mask = BRANCH_TABLE[usize::from(buf[i] & 0x1F)];
        let mut bit_pos = 5u32;
        for slot in 0..3 {
            if (mask >> slot) & 1 != 0 {
                let byte_pos = (bit_pos >> 3) as usize;
                let bit_res = bit_pos & 7;
                let mut instruction = 0u64;
                for j in 0..6 {
                    instruction += u64::from(buf[i + j + byte_pos]) << (8 * j);
                }
                let mut inst_norm = instruction >> bit_res;
                if ((inst_norm >> 37) & 0xF) == 0x5 && ((inst_norm >> 9) & 0x7) == 0 {
                    let mut src = ((inst_norm >> 13) & 0xF_FFFF) as u32;
                    src |= (((inst_norm >> 36) & 1) as u32) << 20;
                    src <<= 4;
                    let mut dest = src.wrapping_sub(now_pos.wrapping_add(i as u32));
                    dest >>= 4;
                    inst_norm &= !(0x8F_FFFFu64 << 13);
                    inst_norm |= u64::from(dest & 0xF_FFFF) << 13;
                    inst_norm |= u64::from(dest & 0x10_0000) << (36 - 20);
                    instruction &= (1u64 << bit_res) - 1;
                    instruction |= inst_norm << bit_res;
                    for j in 0..6 {
                        buf[i + j + byte_pos] = (instruction >> (8 * j)) as u8;
                    }
                }
            }
            bit_pos += 41;
        }
        i += 16;
    }
    i
}

/// `arm_code` decoding (arm.c 18-45).
fn arm(now_pos: u32, buf: &mut [u8]) -> usize {
    let size = buf.len() & !3;
    let mut i = 0;
    while i < size {
        if buf[i + 3] == 0xEB {
            let mut src =
                (u32::from(buf[i + 2]) << 16) | (u32::from(buf[i + 1]) << 8) | u32::from(buf[i]);
            src <<= 2;
            let mut dest = src.wrapping_sub(now_pos.wrapping_add(i as u32).wrapping_add(8));
            dest >>= 2;
            buf[i + 2] = (dest >> 16) as u8;
            buf[i + 1] = (dest >> 8) as u8;
            buf[i] = dest as u8;
        }
        i += 4;
    }
    i
}

/// `armthumb_code` decoding (armthumb.c 18-53).
fn armthumb(now_pos: u32, buf: &mut [u8]) -> usize {
    if buf.len() < 4 {
        return 0;
    }
    let size = buf.len() - 4;
    let mut i = 0;
    while i <= size {
        if (buf[i + 1] & 0xF8) == 0xF0 && (buf[i + 3] & 0xF8) == 0xF8 {
            let mut src = ((u32::from(buf[i + 1]) & 7) << 19)
                | (u32::from(buf[i]) << 11)
                | ((u32::from(buf[i + 3]) & 7) << 8)
                | u32::from(buf[i + 2]);
            src <<= 1;
            let mut dest = src.wrapping_sub(now_pos.wrapping_add(i as u32).wrapping_add(4));
            dest >>= 1;
            buf[i + 1] = 0xF0 | ((dest >> 19) & 0x7) as u8;
            buf[i] = (dest >> 11) as u8;
            buf[i + 3] = 0xF8 | ((dest >> 8) & 0x7) as u8;
            buf[i + 2] = dest as u8;
            i += 2;
        }
        i += 2;
    }
    i
}

/// `sparc_code` decoding (sparc.c 18-56).
fn sparc(now_pos: u32, buf: &mut [u8]) -> usize {
    let size = buf.len() & !3;
    let mut i = 0;
    while i < size {
        if (buf[i] == 0x40 && (buf[i + 1] & 0xC0) == 0x00)
            || (buf[i] == 0x7F && (buf[i + 1] & 0xC0) == 0xC0)
        {
            let mut src = (u32::from(buf[i]) << 24)
                | (u32::from(buf[i + 1]) << 16)
                | (u32::from(buf[i + 2]) << 8)
                | u32::from(buf[i + 3]);
            src <<= 2;
            let mut dest = src.wrapping_sub(now_pos.wrapping_add(i as u32));
            dest >>= 2;
            dest = ((0u32.wrapping_sub((dest >> 22) & 1) << 22) & 0x3FFF_FFFF)
                | (dest & 0x3F_FFFF)
                | 0x4000_0000;
            buf[i..i + 4].copy_from_slice(&dest.to_be_bytes());
        }
        i += 4;
    }
    i
}

/// `arm64_code` decoding (arm64.c 26-106).
fn arm64(now_pos: u32, buf: &mut [u8]) -> usize {
    let size = buf.len() & !3;
    let mut i = 0;
    while i < size {
        let mut pc = now_pos.wrapping_add(i as u32);
        let mut instr = rd32le(buf, i);
        if (instr >> 26) == 0x25 {
            let src = instr;
            instr = 0x9400_0000;
            pc >>= 2;
            pc = 0u32.wrapping_sub(pc);
            instr |= src.wrapping_add(pc) & 0x03FF_FFFF;
            wr32le(buf, i, instr);
        } else if (instr & 0x9F00_0000) == 0x9000_0000 {
            let src = ((instr >> 29) & 3) | ((instr >> 3) & 0x001F_FFFC);
            if (src.wrapping_add(0x0002_0000) & 0x001C_0000) == 0 {
                instr &= 0x9000_001F;
                pc >>= 12;
                pc = 0u32.wrapping_sub(pc);
                let dest = src.wrapping_add(pc);
                instr |= (dest & 3) << 29;
                instr |= (dest & 0x0003_FFFC) << 3;
                instr |= 0u32.wrapping_sub(dest & 0x0002_0000) & 0x00E0_0000;
                wr32le(buf, i, instr);
            }
        }
        i += 4;
    }
    i
}

/// `riscv_decode` (riscv.c 619-748).
fn riscv(now_pos: u32, buf: &mut [u8]) -> usize {
    if buf.len() < 8 {
        return 0;
    }
    let size = buf.len() - 8;
    let mut i = 0;
    while i <= size {
        let mut inst = u32::from(buf[i]);
        if inst == 0xEF {
            let b1 = u32::from(buf[i + 1]);
            if (b1 & 0x0D) != 0 {
                i += 2;
                continue;
            }
            let b2 = u32::from(buf[i + 2]);
            let b3 = u32::from(buf[i + 3]);
            let pc = now_pos.wrapping_add(i as u32);
            let mut addr = ((b1 & 0xF0) << 13) | (b2 << 9) | (b3 << 1);
            addr = addr.wrapping_sub(pc);
            buf[i + 1] = ((b1 & 0x0F) | ((addr >> 8) & 0xF0)) as u8;
            buf[i + 2] =
                (((addr >> 16) & 0x0F) | ((addr >> 7) & 0x10) | ((addr << 4) & 0xE0)) as u8;
            buf[i + 3] = (((addr >> 4) & 0x7F) | ((addr >> 13) & 0x80)) as u8;
            i += 4;
        } else if (inst & 0x7F) == 0x17 {
            inst |= u32::from(buf[i + 1]) << 8;
            inst |= u32::from(buf[i + 2]) << 16;
            inst |= u32::from(buf[i + 3]) << 24;
            let mut inst2;
            if inst & 0xE80 != 0 {
                inst2 = rd32le(buf, i + 4);
                // NOT_AUIPC_PAIR (riscv.c 308)
                if ((inst << 8) ^ inst2.wrapping_sub(3)) & 0xF8003 != 0 {
                    i += 6;
                    continue;
                }
                let mut addr = inst & 0xFFFF_F000;
                addr = addr.wrapping_add(inst2 >> 20);
                inst = 0x17 | (2 << 7) | (inst2 << 12);
                inst2 = addr;
            } else {
                let inst2_rs1 = inst >> 27;
                // NOT_SPECIAL_AUIPC (riscv.c 343)
                if (inst.wrapping_sub(0x3117) << 18) >= (inst2_rs1 & 0x1D) {
                    i += 4;
                    continue;
                }
                let mut addr = rd32be(buf, i + 4);
                addr = addr.wrapping_sub(now_pos.wrapping_add(i as u32));
                inst2 = (inst >> 12) | (addr << 20);
                inst = 0x17 | (inst2_rs1 << 7) | (addr.wrapping_add(0x800) & 0xFFFF_F000);
            }
            wr32le(buf, i, inst);
            wr32le(buf, i + 4, inst2);
            i += 8;
        } else {
            i += 2;
        }
    }
    i
}
