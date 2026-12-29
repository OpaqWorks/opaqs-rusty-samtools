//! Base modifications (`sam_mods.c`): the `MM`/`ML`/`MN` tags parsed into a state and walked
//! along the sequence. C keeps pointers into the record's aux data; the port keeps offsets
//! into `Bam1::data` and reads through [`at`], which gives 0 (a NUL) outside the record
//! (C's pointers stay inside the tags for every record htslib accepts: the `MM` string is
//! NUL-terminated and the `ML` array lies inside the record, both checked by `bam_aux_get`).
use crate::log::Log;
use crate::record::{BAM_FREVERSE, Bam1, SEQ_NT16_STR, bam_aux2i};

/// `MAX_BASE_MOD`.
pub const MAX_BASE_MOD: usize = 256;
/// `HTS_MOD_UNKNOWN`: in `MM` but not in `ML`.
pub const HTS_MOD_UNKNOWN: i32 = -1;
/// `HTS_MOD_UNCHECKED`: not in `MM`, explicit mode.
pub const HTS_MOD_UNCHECKED: i32 = -2;
/// `HTS_MOD_REPORT_UNCHECKED`.
pub const HTS_MOD_REPORT_UNCHECKED: u32 = 1;

/// `hts_base_mod`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct BaseMod {
    pub modified_base: i32,
    pub canonical_base: i32,
    pub strand: i32,
    pub qual: i32,
}

/// `struct hts_base_mod_state`.
#[derive(Debug, Clone)]
pub struct ModState {
    typ: [i32; MAX_BASE_MOD],
    canonical: [i32; MAX_BASE_MOD],
    strand: [u8; MAX_BASE_MOD],
    mmcount: [i32; MAX_BASE_MOD],
    /// `MM[i]`: offset in `data` of the next delta.
    mm: [usize; MAX_BASE_MOD],
    /// `MMend[i]` (`None` = NULL).
    mmend: [Option<usize>; MAX_BASE_MOD],
    /// `ML[i]` (`None` = NULL): offset of the next quality.
    ml: [Option<i64>; MAX_BASE_MOD],
    mlstride: [i32; MAX_BASE_MOD],
    implicit: [i32; MAX_BASE_MOD],
    seq_pos: i32,
    nmods: i32,
    flags: u32,
}

impl Default for ModState {
    /// `hts_base_mod_state_alloc` (calloc).
    fn default() -> Self {
        Self {
            typ: [0; MAX_BASE_MOD],
            canonical: [0; MAX_BASE_MOD],
            strand: [0; MAX_BASE_MOD],
            mmcount: [0; MAX_BASE_MOD],
            mm: [0; MAX_BASE_MOD],
            mmend: [None; MAX_BASE_MOD],
            ml: [None; MAX_BASE_MOD],
            mlstride: [0; MAX_BASE_MOD],
            implicit: [0; MAX_BASE_MOD],
            seq_pos: 0,
            nmods: 0,
            flags: 0,
        }
    }
}

/// `seqi_rc[]`: the complement of a `seq_nt16` code.
const SEQI_RC: [i32; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// The byte at `off` of the record's data, 0 outside it.
fn at(b: &Bam1, off: i64) -> u8 {
    usize::try_from(off)
        .ok()
        .and_then(|o| b.data.get(o).copied())
        .unwrap_or(0)
}

fn seqi(b: &Bam1, i: i32) -> i32 {
    let o = b.seq_offset() as i64 + i64::from(i >> 1);
    i32::from((at(b, o) >> ((!i & 1) << 2)) & 0xf)
}

/// `hts_str2uint(in, &end, bits, &failed)` over the record's data: (value, end offset).
fn str2uint(b: &Bam1, start: i64, bits: u32, failed: &mut bool) -> (u64, i64) {
    let mut n: u64 = 0;
    let limit: u64 = (if bits < 64 { 1u64 << bits } else { 0 }).wrapping_sub(1);
    let mut v = start;
    let mut fast: u32 = bits * 1000 / 3322 + 1;
    if at(b, v) == b'+' {
        v += 1;
    }
    loop {
        fast -= 1;
        if fast == 0 {
            break;
        }
        let c = at(b, v);
        if !c.is_ascii_digit() {
            break;
        }
        n = n.wrapping_mul(10).wrapping_add(u64::from(c - b'0'));
        v += 1;
    }
    if at(b, v).wrapping_sub(b'0') < 10 && fast == 0 {
        let limit_d_10 = limit / 10;
        let limit_m_10 = limit - 10 * limit_d_10;
        loop {
            let d = u64::from(at(b, v).wrapping_sub(b'0'));
            if d >= 10 {
                break;
            }
            if n < limit_d_10 || (n == limit_d_10 && d <= limit_m_10) {
                n = n * 10 + d;
                v += 1;
            } else {
                loop {
                    v += 1;
                    if at(b, v).wrapping_sub(b'0') >= 10 {
                        break;
                    }
                }
                n = limit;
                *failed = true;
                break;
            }
        }
    }
    (n, v)
}

fn seq_nt16_table(c: u8) -> i32 {
    match c {
        b'=' => 0,
        b'A' | b'a' => 1,
        b'C' | b'c' => 2,
        b'M' | b'm' => 3,
        b'G' | b'g' => 4,
        b'R' | b'r' => 5,
        b'S' | b's' => 6,
        b'V' | b'v' => 7,
        b'T' | b't' | b'U' | b'u' => 8,
        b'W' | b'w' => 9,
        b'Y' | b'y' => 10,
        b'H' | b'h' => 11,
        b'K' | b'k' => 12,
        b'D' | b'd' => 13,
        b'B' | b'b' => 14,
        _ => 15,
    }
}

fn qname_msg(b: &Bam1, what: &str) -> Vec<u8> {
    let mut m = b.qname().to_vec();
    m.extend_from_slice(b": ");
    m.extend_from_slice(what.as_bytes());
    m
}

/// `bam_parse_basemod2(b, state, flags)`: 0, or -1 on a malformed tag (most cases logged).
pub fn bam_parse_basemod2(b: &Bam1, st: &mut ModState, flags: u32, log: &mut Log<'_>) -> i32 {
    // reset position, else upcoming calls may fail on seq pos - length comparison
    st.seq_pos = 0;
    st.nmods = 0;
    st.flags = flags;

    // read MM and ML tags
    let mut mm = b.aux_get(b"MM", log).ok().flatten();
    if mm.is_none() {
        mm = b.aux_get(b"Mm", log).ok().flatten();
    }
    let Some(mm) = mm else {
        return 0;
    };
    if b.data[mm] != b'Z' {
        log.error(
            "bam_parse_basemod2",
            qname_msg(b, "MM tag is not of type Z"),
        );
        return -1;
    }
    let mi = b.aux_get(b"MN", log).ok().flatten();
    if let Some(mi) = mi
        && bam_aux2i(&b.data, mi) != i64::from(b.core.l_qseq)
        && b.core.l_qseq != 0
    {
        log.error(
            "bam_parse_basemod2",
            qname_msg(b, "MM/MN data length is incompatible with SEQ length"),
        );
        return -1;
    }
    let mut ml = b.aux_get(b"ML", log).ok().flatten();
    if ml.is_none() {
        ml = b.aux_get(b"Ml", log).ok().flatten();
    }
    let mut ml: Option<i64> = ml.map(|o| o as i64);
    if let Some(o) = ml
        && (at(b, o) != b'B' || at(b, o + 1) != b'C')
    {
        log.error(
            "bam_parse_basemod2",
            qname_msg(b, "ML tag is not of type B,C"),
        );
        return -1;
    }
    let ml_end: Option<i64> = ml.map(|o| {
        let n = u32::from_le_bytes([at(b, o + 2), at(b, o + 3), at(b, o + 4), at(b, o + 5)]);
        o + 6 + i64::from(n)
    });
    if let Some(o) = ml.as_mut() {
        *o += 6;
    }

    let reverse = b.core.flag & BAM_FREVERSE != 0;
    // aggregate freqs of ACGTN if reversed, to get final-delta (later)
    let mut freq = [0i32; 16];
    if reverse {
        for i in 0..b.core.l_qseq {
            freq[seqi(b, i) as usize] += 1;
        }
        freq[15] = b.core.l_qseq;
    }

    let mut cp: i64 = mm as i64 + 1;
    let mut mod_num: usize = 0;
    let mut failed = false;
    while at(b, cp) != 0 {
        // cp should be [ACGTNU][+-]([a-zA-Z]+|[0-9]+)[.?]?(,\d+)*;
        let mut btype = at(b, cp);
        cp += 1;
        if !matches!(btype, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
            return -1;
        }
        if btype == b'U' {
            btype = b'T';
        }
        let btype = seq_nt16_table(btype);
        // strand
        if at(b, cp) != b'+' && at(b, cp) != b'-' {
            return -1; // malformed
        }
        let strand = at(b, cp);
        cp += 1;
        // list of modification types
        let mut ms = cp;
        let mut cp_end: Option<i64> = None;
        let mut chebi: i32 = 0;
        if at(b, cp).is_ascii_digit() {
            let (v, e) = str2uint(b, cp, 31, &mut failed);
            chebi = v as i32;
            if e == cp || failed {
                log.error(
                    "bam_parse_basemod2",
                    qname_msg(b, "malformed MM tag (invalid ChEBI code)"),
                );
                return -1;
            }
            cp_end = Some(e);
            cp = e;
            ms = cp - 1;
        } else {
            while at(b, cp) != 0 && at(b, cp).is_ascii_alphabetic() {
                cp += 1;
            }
            if at(b, cp) == 0 {
                return -1;
            }
        }
        let me = cp;
        // optional explicit vs implicit marker
        let mut implicit = 1;
        if at(b, cp) == b'.' {
            cp += 1;
        } else if at(b, cp) == b'?' {
            implicit = 0;
            cp += 1;
        } else if at(b, cp) != b',' && at(b, cp) != b';' {
            // parse error
            return -1;
        }
        let mut delta: i64;
        let mut n: i64 = 0;
        let stride = (me - ms) as i32;
        let mut ndelta: i64 = 0;
        if reverse {
            // we process the sequence left to right, but the deltas count right to left:
            // step through the MM list in reverse; the left-end remainder is computed
            let mut total_seq: i32 = 0;
            loop {
                if at(b, cp) == b',' {
                    cp += 1;
                }
                if at(b, cp) == 0 || at(b, cp) == b';' {
                    break;
                }
                let (v, e) = str2uint(b, cp, 31, &mut failed);
                if e == cp || failed {
                    log.error(
                        "bam_parse_basemod2",
                        qname_msg(b, "Hit end of MM tag. Missing semicolon?"),
                    );
                    return -1;
                }
                cp_end = Some(e);
                delta = v as i64;
                cp = e;
                // int total_seq += long delta + 1: the sum in long, cut to int
                total_seq = (i64::from(total_seq) + delta + 1) as i32;
                ndelta += 1;
            }
            // remainder: int - int, as x86 wraps it
            delta = i64::from(freq[SEQI_RC[btype as usize] as usize].wrapping_sub(total_seq));
        } else if at(b, cp) == b',' {
            let (v, e) = str2uint(b, cp + 1, 31, &mut failed);
            if e == cp + 1 || failed {
                log.error(
                    "bam_parse_basemod2",
                    qname_msg(b, "Failed to parse integer from MM tag"),
                );
                return -1;
            }
            delta = v as i64;
            cp_end = Some(e);
        } else {
            delta = i64::from(i32::MAX);
            cp_end = Some(cp);
        }
        // now delta is first in list or computed remainder, and cp_end is either start or
        // end of the MM list
        while ms < me {
            st.typ[mod_num] = if chebi != 0 {
                -chebi
            } else {
                // *ms is a (signed) char
                i32::from(at(b, ms) as i8)
            };
            st.strand[mod_num] = u8::from(strand == b'-');
            st.canonical[mod_num] = btype;
            st.mlstride[mod_num] = stride;
            st.implicit[mod_num] = implicit;
            if delta < 0 {
                log.error(
                    "bam_parse_basemod2",
                    qname_msg(b, "MM tag refers to bases beyond sequence length"),
                );
                return -1;
            }
            st.mmcount[mod_num] = delta as i32;
            if reverse {
                st.mm[mod_num] = (me + 1) as usize;
                st.mmend[mod_num] = cp_end.map(|e| e as usize);
                st.ml[mod_num] = ml.map(|o| o + n + (ndelta - 1) * i64::from(stride));
            } else {
                st.mm[mod_num] = cp_end.map_or(0, |e| e as usize);
                st.mmend[mod_num] = None;
                st.ml[mod_num] = ml.map(|o| o + n);
            }
            mod_num += 1;
            if mod_num >= MAX_BASE_MOD {
                log.error(
                    "bam_parse_basemod2",
                    qname_msg(b, "Too many base modification types"),
                );
                return -1;
            }
            ms += 1;
            n += 1;
        }
        // skip modification deltas
        if let Some(o) = ml.as_mut() {
            if reverse {
                *o += ndelta * i64::from(stride);
            } else {
                while at(b, cp) != 0 && at(b, cp) != b';' {
                    if at(b, cp) == b',' {
                        *o += i64::from(stride);
                    }
                    cp += 1;
                }
            }
            if Some(*o) > ml_end {
                log.error(
                    "bam_parse_basemod2",
                    qname_msg(b, "Insufficient number of entries in ML tag"),
                );
                return -1;
            }
        } else if let (Some(e), true) = (cp_end, reverse) {
            // cp_end already known if FREVERSE
            cp = e;
        } else {
            while at(b, cp) != 0 && at(b, cp) != b';' {
                cp += 1;
            }
        }
        if at(b, cp) == 0 {
            log.error(
                "bam_parse_basemod2",
                qname_msg(b, "Hit end of MM tag. Missing semicolon?"),
            );
            return -1;
        }
        // the for loop's cp++: over the ';'
        cp += 1;
    }
    if ml.is_some() && ml != ml_end {
        log.error(
            "bam_parse_basemod2",
            qname_msg(b, "Too many entries in ML tag"),
        );
        return -1;
    }
    st.nmods = mod_num as i32;
    0
}

/// `bam_parse_basemod(b, state)`.
pub fn bam_parse_basemod(b: &Bam1, st: &mut ModState, log: &mut Log<'_>) -> i32 {
    bam_parse_basemod2(b, st, 0, log)
}

/// `bam_mods_at_next_pos(b, state, mods, n_mods)`: the number of modifications at the next
/// position (may exceed `mods.len()`), -1 on error.
pub fn bam_mods_at_next_pos(
    b: &Bam1,
    st: &mut ModState,
    mods: &mut [BaseMod],
    log: &mut Log<'_>,
) -> i32 {
    if st.seq_pos >= b.core.l_qseq {
        return 0;
    }
    let n_mods = mods.len() as i32;
    let reverse = b.core.flag & BAM_FREVERSE != 0;
    let mut n: i32 = 0;
    let mut base = seqi(b, st.seq_pos);
    st.seq_pos += 1;
    if reverse {
        base = SEQI_RC[base as usize];
    }
    let mut i: i32 = 0;
    while i < st.nmods {
        let iu = i as usize;
        let mut unchecked = false;
        if st.canonical[iu] != base && st.canonical[iu] != 15 {
            i += 1;
            continue;
        }
        let was = st.mmcount[iu];
        st.mmcount[iu] = was.wrapping_sub(1);
        if was > 0 {
            if st.implicit[iu] == 0 && st.flags & HTS_MOD_REPORT_UNCHECKED != 0 {
                unchecked = true;
            } else {
                i += 1;
                continue;
            }
        }
        let mmptr = st.mm[iu];
        if n < n_mods {
            let m = &mut mods[n as usize];
            m.modified_base = st.typ[iu];
            m.canonical_base = i32::from(SEQ_NT16_STR[st.canonical[iu] as usize]);
            m.strand = i32::from(st.strand[iu]);
            m.qual = if unchecked {
                HTS_MOD_UNCHECKED
            } else {
                st.ml[iu].map_or(HTS_MOD_UNKNOWN, |o| i32::from(at(b, o)))
            };
        }
        n += 1;
        if unchecked {
            i += 1;
            continue;
        }
        if let Some(o) = st.ml[iu].as_mut() {
            *o += if reverse {
                -i64::from(st.mlstride[iu])
            } else {
                i64::from(st.mlstride[iu])
            };
        }
        let mut failed = false;
        if reverse {
            // process MM list backwards
            let Some(end) = st.mmend[iu] else {
                log.error(
                    "bam_mods_at_next_pos",
                    "Assert failed while processing base modification states",
                );
                return -1;
            };
            if (end as i64) - 1 < st.mm[iu] as i64 {
                // should be impossible to hit if coding is correct
                log.error(
                    "bam_mods_at_next_pos",
                    "Assert failed while processing base modification states",
                );
                return -1;
            }
            let mut cp = end - 1;
            while cp != st.mm[iu] {
                if at(b, cp as i64) == b',' {
                    break;
                }
                cp -= 1;
            }
            st.mmend[iu] = Some(cp);
            if cp == st.mm[iu] {
                st.mmcount[iu] = i32::MAX;
            } else {
                st.mmcount[iu] = str2uint(b, cp as i64 + 1, 31, &mut failed).0 as i32;
            }
        } else if at(b, st.mm[iu] as i64) == b',' {
            let (v, e) = str2uint(b, st.mm[iu] as i64 + 1, 31, &mut failed);
            st.mmcount[iu] = v as i32;
            st.mm[iu] = e as usize;
        } else {
            st.mmcount[iu] = i32::MAX;
        }
        if failed {
            log.error(
                "bam_mods_at_next_pos",
                qname_msg(b, "Error parsing unsigned integer from MM tag"),
            );
            return -1;
        }
        // multiple mods at the same coords
        let mut j = i + 1;
        while j < st.nmods && st.mm[j as usize] == mmptr {
            let ju = j as usize;
            if n < n_mods {
                let m = &mut mods[n as usize];
                m.modified_base = st.typ[ju];
                m.canonical_base = i32::from(SEQ_NT16_STR[st.canonical[ju] as usize]);
                m.strand = i32::from(st.strand[ju]);
                m.qual = st.ml[ju].map_or(-1, |o| i32::from(at(b, o)));
            }
            n += 1;
            st.mmcount[ju] = st.mmcount[iu];
            st.mm[ju] = st.mm[iu];
            if let Some(o) = st.ml[ju].as_mut() {
                *o += if reverse {
                    -i64::from(st.mlstride[ju])
                } else {
                    i64::from(st.mlstride[ju])
                };
            }
            j += 1;
        }
        i = j - 1;
        i += 1;
    }
    n
}

/// `bam_next_basemod(b, state, mods, n_mods, &pos)`: the modifications at the next modified
/// position, 0 at the end, -1 on error; `pos` is set.
pub fn bam_next_basemod(
    b: &Bam1,
    st: &mut ModState,
    mods: &mut [BaseMod],
    pos: &mut i32,
    log: &mut Log<'_>,
) -> i32 {
    // look through the MMcount arrays to see when the next lowest is per base type
    let mut next = [0x7f7f_7f7fi32; 16];
    let mut freq = [0i32; 16];
    let unchecked = st.flags & HTS_MOD_REPORT_UNCHECKED != 0;
    let reverse = b.core.flag & BAM_FREVERSE != 0;
    for i in 0..st.nmods as usize {
        let mut base = st.canonical[i];
        if reverse {
            base = SEQI_RC[base as usize];
        }
        let bu = base as usize;
        if unchecked && st.implicit[i] == 0 {
            next[bu] = 0;
        } else if next[bu] > st.mmcount[i] {
            next[bu] = st.mmcount[i];
        }
    }
    // now step through the sequence counting off base types
    let mut i = st.seq_pos;
    while i < b.core.l_qseq {
        let bc = seqi(b, i) as usize;
        if next[bc] <= freq[bc] || next[15] <= freq[15] {
            break;
        }
        freq[bc] += 1;
        if bc != 15 {
            freq[15] += 1;
        }
        i += 1;
    }
    st.seq_pos = i;
    *pos = i;
    for k in 0..st.nmods as usize {
        let c = if reverse {
            SEQI_RC[st.canonical[k] as usize]
        } else {
            st.canonical[k]
        };
        st.mmcount[k] = st.mmcount[k].wrapping_sub(freq[c as usize]);
    }
    if b.core.l_qseq != 0 && st.seq_pos >= b.core.l_qseq {
        if !reverse {
            // spots +ve orientation run-overs
            for k in 0..st.nmods as usize {
                let c = at(b, st.mm[k] as i64);
                if st.mmcount[k] < 0x7f00_0000 || (c != 0 && c != b';') {
                    log.warning(
                        "bam_next_basemod",
                        "MM tag refers to bases beyond sequence length",
                    );
                    return -1;
                }
            }
        }
        return 0;
    }
    let r = bam_mods_at_next_pos(b, st, mods, log);
    if r > 0 { r } else { 0 }
}

/// `bam_mods_at_qpos(b, qpos, state, mods, n_mods)`.
pub fn bam_mods_at_qpos_log(
    b: &Bam1,
    qpos: i32,
    st: &mut ModState,
    mods: &mut [BaseMod],
    log: &mut Log<'_>,
) -> i32 {
    let mut r = 0;
    while st.seq_pos <= qpos && st.seq_pos < b.core.l_qseq {
        r = bam_mods_at_next_pos(b, st, mods, log);
        if r < 0 {
            break;
        }
    }
    r
}

/// [`bam_mods_at_qpos_log`] with its messages dropped (only `bam_mods_at_next_pos`'s
/// "impossible" assertion and an MM integer overflow after a successful parse log there;
/// the parse has already rejected both).
pub fn bam_mods_at_qpos(b: &Bam1, qpos: i32, st: &mut ModState, mods: &mut [BaseMod]) -> i32 {
    let mut sink = std::io::sink();
    let mut log = Log::new(&mut sink);
    bam_mods_at_qpos_log(b, qpos, st, mods, &mut log)
}

/// `bam_mods_recorded(state, &ntype)`.
pub fn bam_mods_recorded(st: &ModState) -> &[i32] {
    &st.typ[..st.nmods as usize]
}

/// `bam_mods_query_type(state, code, &strand, &implicit, &canonical)`:
/// `Some((strand, implicit, canonical))`, `None` if the code is not recorded.
pub fn bam_mods_query_type(st: &ModState, code: i32) -> Option<(i32, i32, u8)> {
    let i = (0..st.nmods as usize).find(|&i| st.typ[i] == code)?;
    Some(query_i(st, i))
}

/// `bam_mods_queryi(state, i, ...)`.
pub fn bam_mods_queryi(st: &ModState, i: i32) -> Option<(i32, i32, u8)> {
    if i < 0 || i >= st.nmods {
        return None;
    }
    Some(query_i(st, i as usize))
}

fn query_i(st: &ModState, i: usize) -> (i32, i32, u8) {
    (
        i32::from(st.strand[i]),
        st.implicit[i],
        b"?AC?G???T??????N"[st.canonical[i] as usize],
    )
}
