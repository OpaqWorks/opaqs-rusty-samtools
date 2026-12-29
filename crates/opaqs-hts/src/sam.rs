//! SAM text <-> `bam1_t`: `sam_parse1`, `aux_parse`, the B-array parsers, `bam_parse_cigar`
//! and `sam_format1` / `sam_format_aux1` of htslib 1.25 `sam.c` / `sam.h`, rule for rule.
//!
//! The parser works on a NUL-terminated copy of the line and keeps htslib's C-string
//! behaviour: `strchr`/`strlen` stop at an embedded NUL, `char` comparisons are signed
//! (bytes >= 0x80 compare below `'\t'`), numbers go through `hts_str2int`/`hts_str2uint`
//! and floats through a port of C `strtod`.
use crate::header::SamHdr;
use crate::kstring::{kputd, kputuw, kputw, put_g};
use crate::log::Log;
use crate::record::{
    BAM_FUNMAP, Bam1, Core, HTS_POS_MAX, aux_type2size, cigar_len, cigar_op_of, find_nul,
    find_nul_or, possibly_expand, reg2bin,
};
use line::Line;

mod line;

/// `grow_B_array(b, n, size)`: room for half as many values again, before the value that
/// does not fit is stored.
fn grow_b_array(b: &Bam1, n: &mut u32, size: u32, log: &mut Log<'_>) -> Result<(), ()> {
    // "Avoid overflow on 32-bit platforms": *n > INT32_MAX*0.666 (a double compare), no log
    if f64::from(*n) > f64::from(i32::MAX) * 0.666 {
        return Err(());
    }
    let bytes = size as usize * (*n >> 1) as usize;
    if possibly_expand(b.data.len(), bytes).is_err() {
        log.error("grow_B_array", "Out of memory");
        return Err(());
    }
    *n += *n >> 1;
    Ok(())
}

/// Signed-`char` view of a byte (htslib compares plain `char`, which is signed on x86).
fn sc(b: u8) -> i8 {
    b as i8
}

/// `hts_str2int(in, &end, bits, &failed)`.
pub fn str2int(s: &[u8], i: usize, bits: u32, failed: &mut bool) -> (i64, usize) {
    let mut n: u64 = 0;
    let mut limit: u64 = (1u64 << (bits - 1)) - 1;
    let mut fast: u32 = (bits - 1) * 1000 / 3322 + 1;
    let mut v = i;
    let at = |k: usize| -> u8 { s.get(k).copied().unwrap_or(0) };
    let neg;
    match at(v) {
        b'-' => {
            limit += 1;
            neg = true;
            v += 1;
        }
        b'+' => {
            neg = false;
            v += 1;
        }
        _ => neg = false,
    }
    loop {
        fast -= 1;
        if fast == 0 || !at(v).is_ascii_digit() {
            break;
        }
        n = n * 10 + u64::from(at(v) - b'0');
        v += 1;
    }
    if at(v) >= b'0' && fast == 0 {
        let ld = limit / 10;
        let lm = limit - 10 * ld;
        while at(v).is_ascii_digit() {
            let d = u64::from(at(v) - b'0');
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                v += 1;
            } else {
                loop {
                    v += 1;
                    if !at(v).is_ascii_digit() {
                        break;
                    }
                }
                n = limit;
                *failed = true;
                break;
            }
        }
    }
    let r = if neg {
        (n as i64).wrapping_neg()
    } else {
        n as i64
    };
    (r, v)
}

/// `hts_str2uint(in, &end, bits, &failed)`.
pub fn str2uint(s: &[u8], i: usize, bits: u32, failed: &mut bool) -> (u64, usize) {
    let mut n: u64 = 0;
    let limit: u64 = if bits < 64 {
        (1u64 << bits) - 1
    } else {
        u64::MAX
    };
    // the digits that cannot overflow
    let fast = (bits * 1000 / 3322) as usize;
    let mut v = i;
    let at = |k: usize| -> u8 { s.get(k).copied().unwrap_or(0) };
    if at(v) == b'+' {
        v += 1;
    }
    for &c in s.get(v..).unwrap_or_default().iter().take(fast) {
        let digit = c.wrapping_sub(b'0');
        if digit > 9 {
            return (n, v);
        }
        n = n * 10 + u64::from(digit);
        v += 1;
    }
    if at(v).is_ascii_digit() {
        let ld = limit / 10;
        let lm = limit - 10 * ld;
        while at(v).is_ascii_digit() {
            let d = u64::from(at(v) - b'0');
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                v += 1;
            } else {
                loop {
                    v += 1;
                    if !at(v).is_ascii_digit() {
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

/// C `strtod(s + i, &end)` as glibc parses it: decimal, hexadecimal (`0x...p...`), `inf`,
/// `infinity` and `nan(...)`, after optional white space and sign. Returns (value, end).
pub fn strtod(s: &[u8], i: usize) -> (f64, usize) {
    let at = |k: usize| -> u8 { s.get(k).copied().unwrap_or(0) };
    let mut p = i;
    while matches!(at(p), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        p += 1;
    }
    let mut neg = false;
    if at(p) == b'+' || at(p) == b'-' {
        neg = at(p) == b'-';
        p += 1;
    }
    let sign = |v: f64| if neg { -v } else { v };
    let lower = |k: usize| at(k).to_ascii_lowercase();
    // inf / infinity
    if lower(p) == b'i' && lower(p + 1) == b'n' && lower(p + 2) == b'f' {
        let mut e = p + 3;
        if (0..5).all(|k| lower(e + k) == b"inity"[k]) {
            e += 5;
        }
        return (sign(f64::INFINITY), e);
    }
    if lower(p) == b'n' && lower(p + 1) == b'a' && lower(p + 2) == b'n' {
        // glibc (strtod_l.c + strtod_nan_main.c; from knowledge of glibc, there is no glibc
        // source in this tree): "nan(n-char-sequence)" takes the sequence as a payload when
        // `strtoull(seq, &end, 0)` consumes all of it; SET_NAN_PAYLOAD puts its low 51 bits
        // into the mantissa below the quiet bit, unless they are all zero (then the default
        // quiet NaN stays). An unclosed "(" matches only "nan".
        let mut e = p + 3;
        let mut v = f64::NAN;
        if at(e) == b'(' {
            let mut k = e + 1;
            while at(k).is_ascii_alphanumeric() || at(k) == b'_' {
                k += 1;
            }
            if at(k) == b')' {
                let seq = &s[e + 1..k];
                let (mant, used) = strtoull0(seq);
                if used == seq.len() {
                    let payload = mant & ((1u64 << 51) - 1);
                    if payload != 0 {
                        v = f64::from_bits(f64::NAN.to_bits() | payload);
                    }
                }
                e = k + 1;
            }
        }
        return (sign(v), e);
    }
    // hexadecimal
    if at(p) == b'0' && (at(p + 1) == b'x' || at(p + 1) == b'X') {
        let mut k = p + 2;
        let mut mant: u128 = 0;
        let mut exp2: i64 = 0;
        let mut sticky = false;
        let mut any = false;
        let mut digits_kept = 0;
        while at(k).is_ascii_hexdigit() {
            any = true;
            let d = (at(k) as char).to_digit(16).unwrap_or(0);
            if mant == 0 && d == 0 {
                // leading zero
            } else if digits_kept < 30 {
                mant = (mant << 4) | u128::from(d);
                digits_kept += 1;
            } else {
                exp2 += 4;
                sticky |= d != 0;
            }
            k += 1;
        }
        if at(k) == b'.' {
            k += 1;
            while at(k).is_ascii_hexdigit() {
                any = true;
                let d = (at(k) as char).to_digit(16).unwrap_or(0);
                if mant == 0 && d == 0 {
                    exp2 -= 4;
                } else if digits_kept < 30 {
                    mant = (mant << 4) | u128::from(d);
                    digits_kept += 1;
                    exp2 -= 4;
                } else {
                    sticky |= d != 0;
                }
                k += 1;
            }
        }
        if any {
            if lower(k) == b'p' {
                let mut q = k + 1;
                let mut eneg = false;
                if at(q) == b'+' || at(q) == b'-' {
                    eneg = at(q) == b'-';
                    q += 1;
                }
                if at(q).is_ascii_digit() {
                    let mut e: i64 = 0;
                    while at(q).is_ascii_digit() {
                        e = (e * 10 + i64::from(at(q) - b'0')).min(1 << 40);
                        q += 1;
                    }
                    exp2 += if eneg { -e } else { e };
                    k = q;
                }
            }
            return (sign(make_f64(mant, exp2, sticky)), k);
        }
        // "0x" without hex digits: just the 0
        return (sign(0.0), p + 1);
    }
    // decimal
    let start = p;
    let mut k = p;
    let mut digits = 0;
    while at(k).is_ascii_digit() {
        k += 1;
        digits += 1;
    }
    if at(k) == b'.' {
        k += 1;
        while at(k).is_ascii_digit() {
            k += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return (0.0, i);
    }
    if lower(k) == b'e' {
        let mut q = k + 1;
        if at(q) == b'+' || at(q) == b'-' {
            q += 1;
        }
        if at(q).is_ascii_digit() {
            while at(q).is_ascii_digit() {
                q += 1;
            }
            k = q;
        }
    }
    let text = String::from_utf8_lossy(&s[start..k]).into_owned();
    let v = text.parse::<f64>().unwrap_or(0.0);
    (sign(v), k)
}

/// `strtoull(s, &end, 0)` on an n-char-sequence (letters, digits, `_`; no space or sign):
/// (value, bytes used). Saturates at `u64::MAX` as glibc does on overflow.
fn strtoull0(s: &[u8]) -> (u64, usize) {
    let at = |k: usize| -> u8 { s.get(k).copied().unwrap_or(0) };
    let (base, mut k) = if at(0) == b'0' && (at(1) | 0x20) == b'x' && at(2).is_ascii_hexdigit() {
        (16, 2)
    } else if at(0) == b'0' {
        (8, 0)
    } else {
        (10, 0)
    };
    let start = k;
    let mut v: u64 = 0;
    let mut over = false;
    while let Some(d) = (at(k) as char).to_digit(base) {
        match v
            .checked_mul(u64::from(base))
            .and_then(|x| x.checked_add(u64::from(d)))
        {
            Some(x) => v = x,
            None => over = true,
        }
        k += 1;
    }
    if k == start {
        return (0, 0);
    }
    (if over { u64::MAX } else { v }, k)
}

/// A `double` NaN converted to `float` as x86 `cvtsd2ss` does (what a C `(float)` cast
/// compiles to): sign kept, quiet bit set, the top 22 payload bits kept.
fn nan_to_f32(v: f64) -> f32 {
    let b = v.to_bits();
    let sign = ((b >> 63) as u32) << 31;
    let payload = ((b >> 29) & 0x3f_ffff) as u32;
    f32::from_bits(sign | 0x7fc0_0000 | payload)
}

/// C's `(float)d`.
pub fn double_to_float(v: f64) -> f32 {
    if v.is_nan() { nan_to_f32(v) } else { v as f32 }
}

/// Correctly rounded `mant * 2^exp2` (+ a sticky bit below the mantissa) as an `f64`.
fn make_f64(mant: u128, exp2: i64, sticky: bool) -> f64 {
    if mant == 0 {
        return 0.0;
    }
    let bits = 128 - i64::from(mant.leading_zeros());
    // value = mant * 2^exp2; the leading bit is 2^(bits-1+exp2)
    let top = bits - 1 + exp2;
    if top > 1023 {
        return f64::INFINITY;
    }
    // number of mantissa bits we can keep (53 normal, fewer for subnormals)
    let keep = (top + 1075).min(53);
    if keep <= 0 {
        // below half the smallest subnormal, or rounds to it
        if keep == 0 {
            // exactly representable as rounding between 0 and 2^-1074
            let half_exact = mant.is_power_of_two() && !sticky;
            return if half_exact { 0.0 } else { f64::from_bits(1) };
        }
        return 0.0;
    }
    let shift = bits - keep;
    let (mut m, mut e) = if shift > 0 {
        let sh = shift as u32;
        let kept = mant >> sh;
        let rem = mant & ((1u128 << sh) - 1);
        let half = 1u128 << (sh - 1);
        let round_up = rem > half || (rem == half && (sticky || kept & 1 == 1));
        (kept + u128::from(round_up), exp2 + shift)
    } else {
        (mant << ((-shift) as u32), exp2 + shift)
    };
    // rounding may have carried into a new bit
    if m >> keep != 0 {
        m >>= 1;
        e += 1;
    }
    let top2 = (128 - i64::from(m.leading_zeros())) - 1 + e;
    if top2 > 1023 {
        return f64::INFINITY;
    }
    // m < 2^53, exact in f64; scale by 2^e exactly (in two steps to stay in range)
    let mf = m as f64;
    let e1 = e.clamp(-1000, 1000);
    let e2 = e - e1;
    mf * 2f64.powi(e1 as i32) * 2f64.powi(e2 as i32)
}

/// `hts_strprint(buf, 40, quote, s, len)`: printable, escaped, truncated with "...".
pub fn strprint(quote: u8, s: &[u8], buflen: usize) -> Vec<u8> {
    let mut t: Vec<u8> = Vec::new();
    let qlen = usize::from(quote != 0);
    if quote != 0 {
        t.push(quote);
    }
    for &c in s {
        let (ch, clen) = match c {
            b'\n' => (b'n', 2),
            b'\r' => (b'r', 2),
            b'\t' => (b't', 2),
            0 => (b'0', 2),
            b'\\' => (b'\\', 2),
            _ => {
                if c == quote {
                    (c, 2)
                } else if (0x20..0x7f).contains(&c) {
                    (c, 1)
                } else {
                    (c, 4)
                }
            }
        };
        if t.len() + clen + qlen >= buflen {
            while t.len() + 3 + qlen >= buflen {
                t.pop();
            }
            if quote != 0 {
                t.push(quote);
            }
            t.extend_from_slice(b"...");
            return t;
        }
        if clen == 4 {
            t.extend_from_slice(format!("\\x{c:02X}").as_bytes());
        } else {
            if clen == 2 {
                t.push(b'\\');
            }
            t.push(ch);
        }
    }
    if quote != 0 {
        t.push(quote);
    }
    t
}

fn le_put_i16(v: i64, d: &mut Vec<u8>) {
    d.extend_from_slice(&(v as i16).to_le_bytes());
}
fn le_put_u16(v: u64, d: &mut Vec<u8>) {
    d.extend_from_slice(&(v as u16).to_le_bytes());
}
fn le_put_i32(v: i64, d: &mut Vec<u8>) {
    d.extend_from_slice(&(v as i32).to_le_bytes());
}
fn le_put_u32(v: u64, d: &mut Vec<u8>) {
    d.extend_from_slice(&(v as u32).to_le_bytes());
}

/// `skip_to_comma_`.
fn skip_to_comma(s: &[u8], mut q: usize) -> usize {
    while sc(s[q]) > sc(b'\t') && s[q] != b',' {
        q += 1;
    }
    q
}

/// `sam_parse_B_vals_r`.
fn parse_b_vals(
    btype: u8,
    nalloc: u32,
    s: &[u8],
    input: usize,
    b: &mut Bam1,
    ctr: &mut i32,
    log: &mut Log<'_>,
) -> Result<usize, ()> {
    *ctr += 1;
    if *ctr > 2 {
        log.error(
            "sam_parse_B_vals_r",
            [b"Malformed data in B:".as_slice(), &[btype], b" array"].concat(),
        );
        return Err(());
    }
    let orig_l = b.data.len();
    let mut q = input;
    let mut overflow = false;
    let size = aux_type2size(btype);
    if size == 0 || size > 4 {
        log.error(
            "sam_parse_B_vals_r",
            [b"Unrecognized type B:".as_slice(), &[btype]].concat(),
        );
        return Err(());
    }
    // room for the type, the count and nalloc values (7 on the first pass; on a retry the
    // count grown by the first pass); then grow_B_array whenever a value does not fit
    let mut nalloc = if nalloc == 0 { 7 } else { nalloc };
    if possibly_expand(b.data.len(), nalloc as usize * size as usize + 2 + 4).is_err() {
        log.error("sam_parse_B_vals_r", "Out of memory");
        return Err(());
    }
    b.data.push(b'B');
    b.data.push(btype);
    let len_idx = b.data.len();
    b.data.extend_from_slice(&[0, 0, 0, 0]);
    let mut nused: u32 = 0;
    // `if ((*nused)++ >= (*nalloc)) grow_B_array(...)` before each value
    let mut room = |b: &Bam1, nused: &mut u32, log: &mut Log<'_>| -> Result<(), ()> {
        let full = *nused >= nalloc;
        *nused += 1;
        if full {
            grow_b_array(b, &mut nalloc, size, log)?;
        }
        Ok(())
    };
    match btype {
        b'c' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                let (v, e) = str2int(s, q + 1, 8, &mut overflow);
                q = e;
                b.data.push(v as u8);
            }
        }
        b'C' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                if s[q + 1] == b'-' {
                    overflow = true;
                    q = skip_to_comma(s, q + 1);
                } else {
                    let (v, e) = str2uint(s, q + 1, 8, &mut overflow);
                    q = e;
                    b.data.push(v as u8);
                }
            }
        }
        b's' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                let (v, e) = str2int(s, q + 1, 16, &mut overflow);
                q = e;
                le_put_i16(v, &mut b.data);
            }
        }
        b'S' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                if s[q + 1] == b'-' {
                    overflow = true;
                    q = skip_to_comma(s, q + 1);
                } else {
                    let (v, e) = str2uint(s, q + 1, 16, &mut overflow);
                    q = e;
                    le_put_u16(v, &mut b.data);
                }
            }
        }
        b'i' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                let (v, e) = str2int(s, q + 1, 32, &mut overflow);
                q = e;
                le_put_i32(v, &mut b.data);
            }
        }
        b'I' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                if s[q + 1] == b'-' {
                    overflow = true;
                    q = skip_to_comma(s, q + 1);
                } else {
                    let (v, e) = str2uint(s, q + 1, 32, &mut overflow);
                    q = e;
                    le_put_u32(v, &mut b.data);
                }
            }
        }
        b'f' => {
            while s[q] == b',' {
                room(b, &mut nused, log)?;
                let (v, e) = strtod(s, q + 1);
                q = e;
                b.data.extend_from_slice(&double_to_float(v).to_le_bytes());
            }
        }
        _ => {}
    }
    if s[q] != b'\t' && s[q] != 0 {
        log.error(
            "sam_parse_B_vals_r",
            [b"Malformed B:".as_slice(), &[btype]].concat(),
        );
        return Err(());
    }
    b.data[len_idx..len_idx + 4].copy_from_slice(&nused.to_le_bytes());
    if !overflow {
        return Ok(q);
    }
    // the given type was wrong: find the range of the values and retry
    let r = q;
    let mut q = input;
    let mut of = false;
    b.data.truncate(orig_l);
    let mut max: i64 = 0;
    let mut min: i64 = 0;
    while q < r {
        let (val, e) = str2int(s, q + 1, 64, &mut of);
        q = e;
        max = max.max(val);
        min = min.min(val);
        q = skip_to_comma(s, q);
    }
    if !of {
        let t = if min < 0 {
            if min >= i64::from(i8::MIN) && max <= i64::from(i8::MAX) {
                Some(b'c')
            } else if min >= i64::from(i16::MIN) && max <= i64::from(i16::MAX) {
                Some(b's')
            } else if min >= i64::from(i32::MIN) && max <= i64::from(i32::MAX) {
                Some(b'i')
            } else {
                None
            }
        } else if max < i64::from(u8::MAX) {
            Some(b'C')
        } else if max <= i64::from(u16::MAX) {
            Some(b'S')
        } else if max <= i64::from(u32::MAX) {
            Some(b'I')
        } else {
            None
        };
        if let Some(t) = t {
            return parse_b_vals(t, nalloc, s, input, b, ctr, log);
        }
    }
    log.error(
        "sam_parse_B_vals_r",
        "Numeric value in B array out of allowed range",
    );
    Err(())
}

/// `aux_parse(start, end, b, lenient = 0, NULL)` over `s[start..end]`.
fn aux_parse(
    s: &[u8],
    start: usize,
    end: usize,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    aux_parse_x(s, start, end, b, false, None, log)
}

/// `aux_parse(start, end, b, lenient = 1, tag_whitelist)` of `fastq_parse1` (sam.c:4146):
/// the SAM-style tags of a FASTQ comment `s[start..end]` (`s` holds a NUL at `end`). A
/// field that does not look like a tag is skipped up to the next white space; a tag not in
/// `whitelist` up to the next tab (sam.c:2564-2583). Only a damaged `B` array and a record
/// past `INT32_MAX` bytes fail.
pub(crate) fn aux_parse_fastq(
    s: &[u8],
    start: usize,
    end: usize,
    b: &mut Bam1,
    whitelist: Option<&std::collections::HashSet<i32>>,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    aux_parse_x(s, start, end, b, true, whitelist, log)
}

/// C `isspace` in the C locale.
fn isspace_c(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

fn aux_parse_x(
    s: &[u8],
    start: usize,
    end: usize,
    b: &mut Bam1,
    lenient: bool,
    whitelist: Option<&std::collections::HashSet<i32>>,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let mut overflow = false;
    let mut q = start;
    let p = end;
    let err = |log: &mut Log<'_>, m: &[u8]| {
        log.error("aux_parse", m);
    };
    // the lenient `_parse_err`: the word and the white space after it are skipped, what the
    // field appended is dropped, the next field follows (C's `goto loop` enters the body
    // without the `q < p` test; the body's first test then ends the loop the same way)
    let skip = |q: &mut usize| {
        while *q < p && !isspace_c(s[*q]) {
            *q += 1;
        }
        while *q < p && isspace_c(s[*q]) {
            *q += 1;
        }
    };
    while q < p {
        let checkpoint = b.data.len();
        if p - q < 5 {
            if lenient {
                break;
            }
            err(log, b"Incomplete aux field");
            return Err(());
        }
        if sc(s[q]) < sc(b'!') || sc(s[q + 1]) < sc(b'!') {
            if lenient {
                skip(&mut q);
                b.data.truncate(checkpoint);
                continue;
            }
            err(log, b"invalid aux tag id");
            return Err(());
        }
        if lenient && (s[q + 2] | s[q + 4]) != b':' {
            skip(&mut q);
            continue;
        }
        if let Some(wl) = whitelist {
            // `q[0]*256 + q[1]` on (signed) char
            let tt = i32::from(sc(s[q])) * 256 + i32::from(sc(s[q + 1]));
            if !wl.contains(&tt) {
                while q < p && s[q] != b'\t' {
                    q += 1;
                }
                continue;
            }
        }
        // copy over id
        possibly_expand(b.data.len(), 2)?;
        b.data.extend_from_slice(&s[q..q + 2]);
        q += 3;
        let ty = s[q];
        q += 1;
        q += 1;
        if ty != b'Z' && ty != b'H' && sc(s[q]) <= sc(b'\t') {
            if lenient {
                skip(&mut q);
                b.data.truncate(checkpoint);
                continue;
            }
            err(log, b"incomplete aux field");
            return Err(());
        }
        // "Ensure enough space for a double + type allocated."
        possibly_expand(b.data.len(), 16)?;
        match ty {
            b'A' | b'a' | b'c' | b'C' => {
                b.data.push(b'A');
                b.data.push(s[q]);
                q += 1;
            }
            b'i' | b'I' => {
                if s[q] == b'-' {
                    let (x, e) = str2int(s, q, 32, &mut overflow);
                    q = e;
                    let x = x as i32;
                    if x >= i32::from(i8::MIN) {
                        b.data.push(b'c');
                        b.data.push(x as u8);
                    } else if x >= i32::from(i16::MIN) {
                        b.data.push(b's');
                        b.data.extend_from_slice(&(x as i16).to_le_bytes());
                    } else {
                        b.data.push(b'i');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                } else {
                    let (x, e) = str2uint(s, q, 32, &mut overflow);
                    q = e;
                    let x = x as u32;
                    if u8::try_from(x).is_ok() {
                        b.data.push(b'C');
                        b.data.push(x as u8);
                    } else if u16::try_from(x).is_ok() {
                        b.data.push(b'S');
                        b.data.extend_from_slice(&(x as u16).to_le_bytes());
                    } else {
                        b.data.push(b'I');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                }
            }
            b'f' => {
                b.data.push(b'f');
                let (v, e) = strtod(s, q);
                q = e;
                b.data.extend_from_slice(&double_to_float(v).to_le_bytes());
            }
            b'd' => {
                b.data.push(b'd');
                let (v, e) = strtod(s, q);
                q = e;
                b.data.extend_from_slice(&v.to_le_bytes());
            }
            b'Z' | b'H' => {
                // strchr(q, '\t'), else q + strlen(q)
                let e = q + find_nul_or(&s[q..], b'\t').expect("a NUL at the end");
                if ty == b'H' && ((e - q) & 1) != 0 {
                    if lenient {
                        skip(&mut q);
                        b.data.truncate(checkpoint);
                        continue;
                    }
                    err(log, b"hex field does not have an even number of digits");
                    return Err(());
                }
                b.data.push(ty);
                possibly_expand(b.data.len(), e - q + 1)?;
                b.data.extend_from_slice(&s[q..e]);
                b.data.push(0);
                q = e;
            }
            b'B' => {
                let sub = s[q];
                q += 1;
                if s[q] != 0 && s[q] != b',' && s[q] != b'\t' {
                    if lenient {
                        skip(&mut q);
                        b.data.truncate(checkpoint);
                        continue;
                    }
                    err(log, b"B aux field type not followed by ','");
                    return Err(());
                }
                let mut ctr = 0;
                q = parse_b_vals(sub, 0, s, q, b, &mut ctr, log)?;
            }
            _ => {
                if lenient {
                    skip(&mut q);
                    b.data.truncate(checkpoint);
                    continue;
                }
                let mut m = b"unrecognized type ".to_vec();
                m.extend(strprint(b'\'', &[ty], 40));
                err(log, &m);
                return Err(());
            }
        }
        while sc(s[q]) > sc(b'\t') {
            q += 1;
        }
        q += 1;
    }
    if !lenient && overflow {
        err(log, b"numeric value out of allowed range");
        return Err(());
    }
    Ok(())
}

/// `read_ncigar`.
fn read_ncigar(s: &[u8], mut q: usize, log: &mut Log<'_>) -> u32 {
    let mut n: u64 = 0;
    while s[q] != 0 && s[q] != b'\t' {
        if !s[q].is_ascii_digit() {
            n += 1;
        }
        q += 1;
    }
    if n == 0 {
        log.error("read_ncigar", "No CIGAR operations");
        return 0;
    }
    if n >= 2_147_483_647 {
        log.error("read_ncigar", "Too many CIGAR operations");
        return 0;
    }
    n as u32
}

/// `parse_cigar`: characters consumed, 0 on error.
fn parse_cigar(
    s: &[u8],
    input: usize,
    out: &mut Vec<u8>,
    n_cigar: u32,
    log: &mut Log<'_>,
) -> usize {
    let mut overflow = false;
    let mut p = input;
    for i in 0..n_cigar {
        let (len, q) = str2uint(s, p, 28, &mut overflow);
        if q == p {
            let mut m = format!("CIGAR length invalid at position {} (", i + 1).into_bytes();
            m.extend_from_slice(cstr(s, p));
            m.push(b')');
            log.error("parse_cigar", m);
            return 0;
        }
        if overflow {
            let mut m = format!("CIGAR length too long at position {} (", i + 1).into_bytes();
            let n = q - p + 1;
            let avail = cstr(s, p);
            m.extend_from_slice(&avail[..n.min(avail.len())]);
            m.push(b')');
            log.error("parse_cigar", m);
            return 0;
        }
        p = q;
        let op = cigar_op_of(s[p]);
        p += 1;
        if op < 0 {
            log.error("parse_cigar", "Unrecognized CIGAR operator");
            return 0;
        }
        let v = ((len as u32) << 4) | op as u32;
        out.extend_from_slice(&v.to_le_bytes());
    }
    p - input
}

/// The C string starting at `i` (up to the first NUL).
fn cstr(s: &[u8], i: usize) -> &[u8] {
    let e = s[i..]
        .iter()
        .position(|&c| c == 0)
        .map_or(s.len(), |k| i + k);
    &s[i..e]
}

/// `sam_parse1(line, h, b)`: 0 on success, -2 on a parse error (already logged as htslib
/// logs it; some errors are silent in htslib too).
pub fn sam_parse1(line: &[u8], h: &mut SamHdr, b: &mut Bam1, log: &mut Log<'_>) -> i32 {
    sam_parse1_errno(line, h, b, log).0
}

/// [`sam_parse1`] with the `errno` its `bam_tag2cigar` call leaves behind, if any (`ENOENT`
/// after a placeholder CIGAR without a `CG` tag: the record is fine, the value stays).
pub fn sam_parse1_errno(
    line: &[u8],
    h: &mut SamHdr,
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> (i32, Option<crate::log::Errno>) {
    let mut errno = None;
    let mut names = OfHeader { h, null: false };
    match parse_named(line, &mut names, b, log, &mut errno) {
        Ok(()) => (0, errno),
        Err(()) => (-2, errno),
    }
}

/// Where the parser gets the ids of the reference names from.
pub(crate) trait Names {
    /// The record's own reference: its id, -1 when the name is not known; `Err` after the
    /// message when no name could be.
    fn own(&mut self, name: &[u8], log: &mut Log<'_>) -> Result<i32, ()>;
    /// The mate's.
    fn mate(&mut self, name: &[u8], log: &mut Log<'_>) -> i32;
}

/// The names of a header (`null`: C's `h == NULL`, [`sam_parse1_null_header`]).
struct OfHeader<'a> {
    h: &'a mut SamHdr,
    null: bool,
}

impl Names for OfHeader<'_> {
    fn own(&mut self, name: &[u8], log: &mut Log<'_>) -> Result<i32, ()> {
        if self.null {
            log.error(
                "sam_parse1",
                b"a record with a reference name read without a header (samtools 1.25 \
                  dereferences a NULL header here); refused",
            );
            return Err(());
        }
        if self.h.n_targets() == 0 {
            log.error("sam_parse1", b"no SQ lines present in the header");
            return Err(());
        }
        Ok(self.h.name2tid(name, log))
    }
    fn mate(&mut self, name: &[u8], log: &mut Log<'_>) -> i32 {
        self.h.name2tid(name, log)
    }
}

/// `sam_parse1(line, NULL, b)`, as `import` reads a SAM file whose header it never read
/// (bam_import.c:334). The header is only asked for a reference name: a mate's name is
/// unknown as in an empty header (`sam_hdr_name2tid(NULL)` is -1); a record's own name
/// makes C dereference the NULL header (`h->n_targets`, sam.c:2743; a crash, status 139 on
/// the reference), which the port refuses (ledger D4) with a message and -2.
pub fn sam_parse1_null_header(
    line: &[u8],
    b: &mut Bam1,
    log: &mut Log<'_>,
) -> (i32, Option<crate::log::Errno>) {
    let mut errno = None;
    let mut names = OfHeader {
        h: &mut SamHdr::new(),
        null: true,
    };
    match parse_named(line, &mut names, b, log, &mut errno) {
        Ok(()) => (0, errno),
        Err(()) => (-2, errno),
    }
}

thread_local! {
    /// The buffer of the parser's working copy, kept from line to line (not after an error).
    static COPY: std::cell::Cell<Vec<u8>> = const { std::cell::Cell::new(Vec::new()) };
}

/// `sam_parse1` with the reference names looked up by `names`.
pub(crate) fn parse_named(
    line: &[u8],
    names: &mut impl Names,
    b: &mut Bam1,
    log: &mut Log<'_>,
    errno: &mut Option<crate::log::Errno>,
) -> Result<(), ()> {
    // NUL-terminated working copy; extra NULs make every C over-read harmless
    let l = line.len();
    let mut s = COPY.take();
    s.clear();
    s.reserve(l + 4);
    s.extend_from_slice(line);
    s.extend_from_slice(&[0, 0, 0, 0]);
    b.data.clear();
    b.core = Core::default();
    let mut c = Core::default();
    let mut overflow = false;

    // _read_token
    let read_token = |s: &mut Vec<u8>, p: &mut usize| -> Result<usize, ()> {
        let q = *p;
        // the copy ends in NULs, and `p` never passes the first of them
        let k = q + find_nul_or(&s[q..], b'\t').ok_or(())?;
        if s[k] != b'\t' {
            return Err(());
        }
        s[k] = 0;
        *p = k + 1;
        Ok(q)
    };
    let perr = |log: &mut Log<'_>, m: &[u8]| log.error("sam_parse1", m);
    let pwarn = |log: &mut Log<'_>, m: &[u8]| log.warning("sam_parse1", m);

    let mut p = 0usize;
    // qname
    let q = read_token(&mut s, &mut p)?;
    if p - q <= 1 {
        pwarn(log, b"empty query name");
    }
    if p - q > 255 {
        perr(log, b"query name too long");
        return Err(());
    }
    // "resize large enough for name + extranul"
    possibly_expand(b.data.len(), (p - q) + 4)?;
    b.data.extend_from_slice(&s[q..p]);
    let extranul = (4 - (b.data.len() & 3)) & 3;
    b.data.extend(std::iter::repeat_n(0u8, extranul));
    c.l_extranul = extranul as u8;
    c.l_qname = (p - q + extranul) as u16;

    // flag
    let (flag, np) = parse_sam_flag(&s, p, &mut overflow);
    p = np;
    c.flag = flag as u16;
    if s[p] != b'\t' {
        return Err(());
    }
    p += 1;

    // chr
    let q = read_token(&mut s, &mut p)?;
    let rname = &s[q..p - 1];
    if rname == b"*" {
        c.tid = -1;
    } else {
        c.tid = names.own(rname, log)?;
        if c.tid < -1 {
            perr(log, b"failed to parse header");
            return Err(());
        }
        if c.tid < 0 {
            let mut m = b"unrecognized reference name ".to_vec();
            m.extend(strprint(b'"', rname, 40));
            m.extend_from_slice(b"; treated as unmapped");
            pwarn(log, &m);
        }
    }

    // pos
    let (v, np) = str2uint(&s, p, 62, &mut overflow);
    c.pos = (v as i64) - 1;
    p = np;
    if s[p] != b'\t' {
        return Err(());
    }
    p += 1;
    if c.pos < 0 && c.tid >= 0 {
        pwarn(
            log,
            b"mapped query cannot have zero coordinate; treated as unmapped",
        );
        c.tid = -1;
    }
    if c.tid < 0 {
        c.flag |= BAM_FUNMAP;
    }

    // mapq
    let (v, np) = str2uint(&s, p, 8, &mut overflow);
    c.qual = v as u8;
    p = np;
    if s[p] != b'\t' {
        return Err(());
    }
    p += 1;

    // cigar
    let cigreflen: i64 = if s[p] == b'*' {
        if c.flag & BAM_FUNMAP == 0 {
            pwarn(log, b"mapped query must have a CIGAR; treated as unmapped");
        }
        c.flag |= BAM_FUNMAP;
        read_token(&mut s, &mut p)?;
        1
    } else {
        let n_cigar = read_ncigar(&s, p, log);
        if n_cigar == 0 {
            return Err(());
        }
        // bam_parse_cigar: cig_diff = n_cigar - b->core.n_cigar (0 here, the core is cleared)
        if possibly_expand(b.data.len(), n_cigar as usize * 4).is_err() {
            log.error("bam_parse_cigar", "Memory allocation error");
            return Err(());
        }
        let old = b.data.len();
        let diff = parse_cigar(&s, p, &mut b.data, n_cigar, log);
        if diff == 0 {
            return Err(());
        }
        p += diff;
        c.n_cigar = n_cigar;
        if s[p] != b'\t' {
            return Err(());
        }
        p += 1;
        let cig = b.data[old..].as_chunks::<4>().0.iter();
        let mut r = if c.flag & BAM_FUNMAP == 0 {
            cigar_len(cig.map(|x| u32::from_le_bytes(*x)), 2)
        } else {
            1
        };
        if r == 0 {
            r = 1;
        }
        r
    };
    if HTS_POS_MAX - cigreflen <= c.pos {
        perr(log, b"read ends beyond highest supported position");
        return Err(());
    }
    c.bin = reg2bin(c.pos, c.pos + cigreflen, 14, 5) as u16;

    // mate chr
    let q = read_token(&mut s, &mut p)?;
    let rnext = &s[q..p - 1];
    if rnext == b"=" {
        c.mtid = c.tid;
    } else if rnext == b"*" {
        c.mtid = -1;
    } else {
        c.mtid = names.mate(rnext, log);
        if c.mtid < -1 {
            perr(log, b"failed to parse header");
            return Err(());
        }
        if c.mtid < 0 {
            let mut m = b"unrecognized mate reference name ".to_vec();
            m.extend(strprint(b'"', rnext, 40));
            m.extend_from_slice(b"; treated as unmapped");
            pwarn(log, &m);
        }
    }

    // mpos
    let (v, np) = str2uint(&s, p, 62, &mut overflow);
    c.mpos = (v as i64) - 1;
    p = np;
    if s[p] != b'\t' {
        return Err(());
    }
    p += 1;
    if c.mpos < 0 && c.mtid >= 0 {
        pwarn(
            log,
            b"mapped mate cannot have zero coordinate; treated as unmapped",
        );
        c.mtid = -1;
    }

    // tlen
    let (v, np) = str2int(&s, p, 63, &mut overflow);
    c.isize = v;
    p = np;
    if s[p] != b'\t' {
        return Err(());
    }
    p += 1;
    if overflow {
        perr(log, b"number outside allowed range");
        return Err(());
    }

    // seq
    let q = read_token(&mut s, &mut p)?;
    let seq = &s[q..p - 1];
    if seq == b"*" {
        c.l_qseq = 0;
    } else {
        let len = p - q - 1;
        if len > i32::MAX as usize {
            perr(log, b"read sequence is too long");
            return Err(());
        }
        c.l_qseq = len as i32;
        let packed_len = (len + 1) >> 1;
        possibly_expand(b.data.len(), packed_len)?;
        line::pack_bases(seq, &mut b.data);
    }

    // qual
    let lq = c.l_qseq as usize;
    // _get_mem for QUAL comes before QUAL is looked at
    possibly_expand(b.data.len(), lq)?;
    if s[p] == b'*' && (s[p + 1] == b'\t' || s[p + 1] == 0) {
        b.data.extend(std::iter::repeat_n(0xffu8, lq));
        p += 2;
    } else {
        if l - p < lq || (s[p + lq] != b'\t' && s[p + lq] != 0) {
            perr(log, b"SEQ and QUAL are of different length");
            return Err(());
        }
        let quals = s[p..p + lq].iter().map(|&c| c.wrapping_sub(33));
        b.data.extend(quals.clone());
        if quals.fold(0, |a, v| a | v) & 0x80 != 0 {
            perr(log, b"invalid QUAL character");
            return Err(());
        }
        p += lq + 1;
    }

    b.core = c;
    // aux
    aux_parse(&s, p, l, b, log)?;
    COPY.set(s);

    let (t2c, left) = b.tag2cigar_errno(true, true, log);
    if left.is_some() {
        *errno = left;
    }
    if t2c == 0 {
        if b.core.l_qseq != 0 {
            let ql = cigar_len(b.cigar_ops(), 1);
            if b.core.n_cigar != 0 && ql != i64::from(b.core.l_qseq) {
                perr(log, b"CIGAR and query sequence are of different length");
                return Err(());
            }
        }
    } else if t2c < 0 {
        return Err(());
    }
    Ok(())
}

/// `parse_sam_flag`.
fn parse_sam_flag(s: &[u8], v: usize, overflow: &mut bool) -> (u32, usize) {
    match s[v] {
        b'1'..=b'9' => {
            let (n, e) = str2uint(s, v, 16, overflow);
            (n as u32, e)
        }
        b'0' => {
            if s[v + 1] == b'\t' {
                return (0, v + 1);
            }
            let (n, used) = crate::record::strtoul(cstr(s, v));
            if n > 65535 {
                *overflow = true;
                return (65535, v + used);
            }
            (n as u32, v + used)
        }
        _ => (0, v),
    }
}

/// `sam_format_aux1`: format one tag starting at `key` (offset of its 2-byte key);
/// returns the offset after it, `None` on corrupt data.
pub fn format_aux1(d: &[u8], key: usize, end: usize, ks: &mut Vec<u8>) -> Option<usize> {
    let ty = d[key + 2];
    let mut s = key + 3;
    ks.extend_from_slice(&d[key..key + 2]);
    ks.push(b':');
    let avail = |s: usize| (end as i64) - (s as i64);
    match ty {
        b'C' => {
            ks.extend_from_slice(b"i:");
            kputw(i32::from(d[s]), ks);
            s += 1;
        }
        b'c' => {
            ks.extend_from_slice(b"i:");
            kputw(i32::from(d[s] as i8), ks);
            s += 1;
        }
        b'S' => {
            if avail(s) < 2 {
                return None;
            }
            ks.extend_from_slice(b"i:");
            kputuw(u32::from(u16::from_le_bytes([d[s], d[s + 1]])), ks);
            s += 2;
        }
        b's' => {
            if avail(s) < 2 {
                return None;
            }
            ks.extend_from_slice(b"i:");
            kputw(i32::from(i16::from_le_bytes([d[s], d[s + 1]])), ks);
            s += 2;
        }
        b'I' => {
            if avail(s) < 4 {
                return None;
            }
            ks.extend_from_slice(b"i:");
            kputuw(u32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]), ks);
            s += 4;
        }
        b'i' => {
            if avail(s) < 4 {
                return None;
            }
            ks.extend_from_slice(b"i:");
            kputw(i32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]), ks);
            s += 4;
        }
        b'A' => {
            ks.extend_from_slice(b"A:");
            ks.push(d[s]);
            s += 1;
        }
        b'f' => {
            if avail(s) < 4 {
                return None;
            }
            ks.extend_from_slice(b"f:");
            put_g(
                f64::from(f32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]])),
                ks,
            );
            s += 4;
        }
        b'd' => {
            if avail(s) < 8 {
                return None;
            }
            ks.extend_from_slice(b"d:");
            let mut a = [0u8; 8];
            a.copy_from_slice(&d[s..s + 8]);
            put_g(f64::from_le_bytes(a), ks);
            s += 8;
        }
        b'Z' | b'H' => {
            ks.push(ty);
            ks.push(b':');
            let rest = d.get(s..end).unwrap_or_default();
            let n = find_nul(rest);
            ks.extend_from_slice(&rest[..n.unwrap_or(rest.len())]);
            s += n? + 1;
        }
        b'B' => {
            let sub = d[s];
            s += 1;
            let size: u32 = match sub {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => 0,
            };
            if size == 0 || avail(s) < 4 {
                return None;
            }
            let n = u32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]);
            s += 4;
            if (avail(s) as u64) / u64::from(size) < u64::from(n) {
                return None;
            }
            ks.extend_from_slice(b"B:");
            ks.push(sub);
            for _ in 0..n {
                match sub {
                    b'c' => {
                        ks.push(b',');
                        kputw(i32::from(d[s] as i8), ks);
                        s += 1;
                    }
                    b'C' => {
                        ks.push(b',');
                        kputuw(u32::from(d[s]), ks);
                        s += 1;
                    }
                    b's' => {
                        ks.push(b',');
                        kputw(i32::from(i16::from_le_bytes([d[s], d[s + 1]])), ks);
                        s += 2;
                    }
                    b'S' => {
                        ks.push(b',');
                        kputuw(u32::from(u16::from_le_bytes([d[s], d[s + 1]])), ks);
                        s += 2;
                    }
                    b'i' => {
                        ks.push(b',');
                        kputw(i32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]), ks);
                        s += 4;
                    }
                    b'I' => {
                        ks.push(b',');
                        kputuw(u32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]]), ks);
                        s += 4;
                    }
                    b'f' => {
                        ks.push(b',');
                        kputd(
                            f64::from(f32::from_le_bytes([d[s], d[s + 1], d[s + 2], d[s + 3]])),
                            ks,
                        );
                        s += 4;
                    }
                    _ => return None,
                }
            }
            if n == 0 && !matches!(sub, b'c' | b'C' | b's' | b'S' | b'i' | b'I' | b'f') {
                return None;
            }
        }
        _ => return None,
    }
    Some(s)
}

/// `sam_format1(h, b, str)`: the SAM line without its newline; `Err` after logging.
pub fn sam_format1(h: &SamHdr, b: &Bam1, out: &mut Vec<u8>, log: &mut Log<'_>) -> Result<(), ()> {
    let c = &b.core;
    let name = |tid: i32| match usize::try_from(tid) {
        Ok(t) if c.l_qname != 0 => h.target_name(t),
        _ => &[],
    };
    let mate = if c.mtid == c.tid { -1 } else { c.mtid };
    format_line(name(c.tid), name(mate), b, Line::over(out), log)
}

/// `sam_format1_append` with the names of the two references (read only where the line
/// shows them).
pub(crate) fn format_named(
    own: &[u8],
    mate: &[u8],
    b: &Bam1,
    out: &mut Vec<u8>,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    format_line(own, mate, b, Line::new(out), log)
}

fn format_line(
    own: &[u8],
    mate: &[u8],
    b: &Bam1,
    mut l: Line<'_>,
    log: &mut Log<'_>,
) -> Result<(), ()> {
    let c = &b.core;
    // C computes `l_qname-1-l_extranul` in size_t: for a record built with l_extranul >=
    // l_qname that wraps and kputsn_ writes out of bounds; here it is a format error
    let Some(qn) = usize::from(c.l_qname)
        .checked_sub(1 + usize::from(c.l_extranul))
        .filter(|&q| c.l_qname != 0 && q <= b.data.len())
    else {
        l.end();
        return Err(());
    };
    // the separators, FLAG, MAPQ and "*" for what is missing; POS, PNEXT and TLEN
    l.room(qn + own.len() + mate.len() + 32 + 3 * 12);
    l.bytes(&b.data, 0, qn);
    l.byte(b'\t');
    l.num(u32::from(c.flag));
    l.byte(b'\t');
    if c.tid >= 0 {
        l.bytes(own, 0, own.len());
    } else {
        l.byte(b'*');
    }
    l.byte(b'\t');
    l.signed(c.pos + 1);
    l.byte(b'\t');
    l.num(u32::from(c.qual));
    l.byte(b'\t');
    if c.n_cigar != 0 {
        let ops = b.cigar_ops();
        // nine digits and the letter; and the fields behind once more
        l.room(10 * ops.len() + mate.len() + 32 + 2 * 12);
        l.cigar(ops);
    } else {
        l.byte(b'*');
    }
    l.byte(b'\t');
    if c.mtid < 0 {
        l.byte(b'*');
    } else if c.mtid == c.tid {
        l.byte(b'=');
    } else {
        l.bytes(mate, 0, mate.len());
    }
    l.byte(b'\t');
    l.signed(c.mpos + 1);
    l.byte(b'\t');
    l.signed(c.isize);
    l.byte(b'\t');
    if c.l_qseq != 0 {
        let n = c.l_qseq as usize;
        let so = b.seq_offset();
        l.room(2 * n + 2);
        l.bases(&b.data[so..so + n.div_ceil(2)], n);
        l.byte(b'\t');
        let qo = b.qual_offset();
        if b.data[qo] == 0xff {
            l.byte(b'*');
        } else {
            l.quals(&b.data[qo..qo + n]);
        }
    } else {
        l.word(*b"*\t*", 3);
    }
    let end = b.data.len();
    let mut s = b.aux_offset();
    while (end as i64) - (s as i64) >= 4 {
        if let Some(n) = common_aux(&b.data, s, &mut l) {
            s = n;
            continue;
        }
        let out = l.as_vec();
        out.push(b'\t');
        let r = format_aux1(&b.data, s, end, out);
        l.again();
        match r {
            Some(n) => s = n,
            None => {
                let mut m = b"Corrupted aux data for read ".to_vec();
                m.extend_from_slice(b.qname());
                m.extend_from_slice(format!(" flag {}", c.flag).as_bytes());
                log.error("sam_format1_append", m);
                return Err(());
            }
        }
    }
    l.end();
    Ok(())
}

/// A tab and the tag at `key` (4 bytes of `d` at least are left there) as [`format_aux1`]
/// writes it; returns the offset behind it. `None`, and nothing written, for what is left to
/// that function: floating point numbers, unknown types and damage.
#[inline]
fn common_aux(d: &[u8], key: usize, l: &mut Line<'_>) -> Option<usize> {
    let w = d.get(key..key + 4)?;
    let (ty, s) = (w[2], key + 3);
    let two = |s: usize| Some([*d.get(s)?, *d.get(s + 1)?]);
    let four = |s: usize| Some([*d.get(s)?, *d.get(s + 1)?, *d.get(s + 2)?, *d.get(s + 3)?]);
    let (value, next) = match ty {
        b'C' => (i64::from(w[3]), s + 1),
        b'c' => (i64::from(w[3] as i8), s + 1),
        b'S' => (i64::from(u16::from_le_bytes(two(s)?)), s + 2),
        b's' => (i64::from(i16::from_le_bytes(two(s)?)), s + 2),
        b'I' => (i64::from(u32::from_le_bytes(four(s)?)), s + 4),
        b'i' => (i64::from(i32::from_le_bytes(four(s)?)), s + 4),
        b'A' => {
            l.room(8);
            l.word([b'\t', w[0], w[1], b':', b'A', b':', w[3], 0], 7);
            return Some(s + 1);
        }
        b'Z' | b'H' => {
            let n = find_nul(&d[s..])?;
            l.room(n + 8);
            l.word([b'\t', w[0], w[1], b':', ty, b':', 0, 0], 6);
            l.bytes(d, s, s + n);
            return Some(s + n + 1);
        }
        b'B' => {
            let sub = w[3];
            let size = match sub {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' => 4,
                _ => return None,
            };
            let n = u32::from_le_bytes(four(s + 1)?) as usize;
            let v = d.get(s + 5..s + 5 + n.checked_mul(size)?)?;
            l.room(8);
            l.word([b'\t', w[0], w[1], b':', b'B', b':', sub, 0], 7);
            let (w2, w4) = (v.as_chunks::<2>().0, v.as_chunks::<4>().0);
            match sub {
                b'C' => l.byte_values(v),
                b'c' => l.values(v.iter().map(|&x| i64::from(x as i8))),
                b'S' => l.values(w2.iter().map(|&x| i64::from(u16::from_le_bytes(x)))),
                b's' => l.values(w2.iter().map(|&x| i64::from(i16::from_le_bytes(x)))),
                b'I' => l.values(w4.iter().map(|&x| i64::from(u32::from_le_bytes(x)))),
                _ => l.values(w4.iter().map(|&x| i64::from(i32::from_le_bytes(x)))),
            }
            return Some(s + 5 + v.len());
        }
        _ => return None,
    };
    l.room(20);
    l.word([b'\t', w[0], w[1], b':', b'i', b':', 0, 0], 6);
    l.signed(value);
    Some(next)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The word-wise and table-wise helpers against the plain loops they stand for.
    #[test]
    fn fast_helpers_match_the_plain_loops() {
        let bytes: Vec<u8> = (0..64u32).map(|i| (i * 37 % 251) as u8 | 1).collect();
        for n in 0..40 {
            for hit in 0..=n {
                for c in [0, b'\t', 0x80] {
                    let mut d = bytes[..n].to_vec();
                    if let Some(x) = d.get_mut(hit) {
                        *x = c;
                    }
                    let plain = d.iter().position(|&x| x == 0 || x == b'\t');
                    assert_eq!(find_nul_or(&d, b'\t'), plain, "{d:?}");
                    assert_eq!(find_nul(&d), d.iter().position(|&x| x == 0), "{d:?}");
                }
            }
        }
        let mut x = 1u64;
        for i in 0..200u32 {
            for v in [
                x,
                x.wrapping_sub(1),
                10u64.pow(i % 20),
                10u64.pow(i % 20) - 1,
            ] {
                let mut s = Vec::new();
                crate::kstring::put_u64(v, &mut s);
                assert_eq!(s, v.to_string().into_bytes());
            }
            x = x.rotate_left(7).wrapping_mul(3);
        }
    }

    #[test]
    fn str2int_limits_and_fast_path() {
        let mut f = false;
        assert_eq!(str2uint(b"255\t", 0, 8, &mut f), (255, 3));
        assert!(!f);
        assert_eq!(str2uint(b"256\t", 0, 8, &mut f), (255, 3));
        assert!(f);
        let mut f = false;
        assert_eq!(str2int(b"-128,", 0, 8, &mut f), (-128, 4));
        assert!(!f);
        assert_eq!(str2int(b"-", 0, 32, &mut f), (0, 1));
        assert_eq!(str2uint(b"+7x", 0, 32, &mut f), (7, 2));
        assert_eq!(str2uint(b"x", 0, 32, &mut f), (0, 0));
        let mut f = false;
        assert_eq!(
            str2uint(b"00000000000000000000000001", 0, 8, &mut f),
            (1, 26)
        );
        assert!(!f);
    }

    #[test]
    fn strtod_like_glibc() {
        assert_eq!(strtod(b"1.5x", 0), (1.5, 3));
        assert_eq!(strtod(b" -2e3,", 0), (-2000.0, 5));
        assert_eq!(strtod(b"1e+", 0), (1.0, 1));
        assert_eq!(strtod(b"abc", 0), (0.0, 0));
        assert_eq!(strtod(b"0x1p3", 0), (8.0, 5));
        assert_eq!(strtod(b"0x.8", 0), (0.5, 4));
        assert_eq!(strtod(b"0xg", 0), (0.0, 1));
        assert_eq!(strtod(b"INFINITY", 0).1, 8);
        assert_eq!(strtod(b"infin", 0).1, 3);
        assert!(strtod(b"nan(abc)", 0).0.is_nan());
        assert_eq!(strtod(b"nan(abc)", 0).1, 8);
        assert_eq!(strtod(b".5", 0), (0.5, 2));
        assert_eq!(strtod(b"5.", 0), (5.0, 2));
        assert_eq!(strtod(b".", 0), (0.0, 0));
        assert_eq!(strtod(b"0x1.fffffffffffff8p0", 0).0, 2.0);
        assert_eq!(strtod(b"0x1p-1074", 0).0, f64::from_bits(1));
    }

    #[test]
    fn nan_payloads_like_glibc() {
        let bits = |t: &[u8]| strtod(t, 0).0.to_bits();
        assert_eq!(bits(b"nan(0x1)"), 0x7ff8_0000_0000_0001);
        assert_eq!(bits(b"-nan(0x1)"), 0xfff8_0000_0000_0001);
        assert_eq!(bits(b"nan(010)"), 0x7ff8_0000_0000_0008);
        assert_eq!(bits(b"NAN(12)"), 0x7ff8_0000_0000_000c);
        // zero payload, a sequence strtoull does not consume whole, only bit 51 set
        assert_eq!(bits(b"nan(0)"), 0x7ff8_0000_0000_0000);
        assert_eq!(bits(b"nan(1x)"), 0x7ff8_0000_0000_0000);
        assert_eq!(bits(b"nan(0x)"), 0x7ff8_0000_0000_0000);
        assert_eq!(bits(b"nan(0x8000000000000)"), 0x7ff8_0000_0000_0000);
        assert_eq!(bits(b"nan()"), 0x7ff8_0000_0000_0000);
        assert_eq!(strtod(b"nan(0x1", 0).1, 3);
        assert_eq!(bits(b"nan(0x1"), 0x7ff8_0000_0000_0000);
        // (float) keeps the top 22 payload bits
        assert_eq!(
            double_to_float(strtod(b"nan(0x20000000)", 0).0).to_bits(),
            0x7fc0_0001
        );
        assert_eq!(
            double_to_float(strtod(b"nan(0x1)", 0).0).to_bits(),
            0x7fc0_0000
        );
        assert_eq!(
            double_to_float(strtod(b"-nan(0x7ffffe0000000)", 0).0).to_bits(),
            0xffff_ffff
        );
    }

    #[test]
    fn nan_payload_reaches_the_bam_bytes() {
        let mut errb = Vec::new();
        let mut log = Log::new(&mut errb);
        let mut h = SamHdr::new();
        let mut b = Bam1::default();
        let line = b"r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXD:d:nan(0x1)\tXF:f:nan(0x20000000)";
        assert_eq!(sam_parse1(line, &mut h, &mut b, &mut log), 0);
        let aux = b.aux();
        assert_eq!(&aux[..3], b"XDd");
        assert_eq!(&aux[3..11], &[0x01, 0, 0, 0, 0, 0, 0xf8, 0x7f]);
        assert_eq!(&aux[11..14], b"XFf");
        assert_eq!(&aux[14..18], &[0x01, 0, 0xc0, 0x7f]);
    }

    #[test]
    fn a_caller_built_record_with_too_many_extra_nuls_is_a_format_error() {
        let mut errb = Vec::new();
        let mut log = Log::new(&mut errb);
        let h = SamHdr::new();
        let b = Bam1 {
            core: crate::record::Core {
                l_qname: 2,
                l_extranul: 2,
                tid: -1,
                mtid: -1,
                ..Default::default()
            },
            data: vec![b'a', 0],
        };
        let mut out = Vec::new();
        assert!(sam_format1(&h, &b, &mut out, &mut log).is_err());
    }

    #[test]
    fn strprint_escapes_and_truncates() {
        assert_eq!(
            strprint(b'"', b"a\tb\x01\"", 40),
            b"\"a\\tb\\x01\\\"\"".to_vec()
        );
        let long = [b'x'; 60];
        let r = strprint(b'"', &long, 40);
        assert_eq!(r.len(), 39);
        assert!(r.ends_with(b"\"..."));
    }

    /// Parse one line against a header with `@SQ SN:c1 LN:100`: (return, SAM out, stderr).
    fn one(line: &str) -> (i32, String, String) {
        let mut errb = Vec::new();
        let mut log = Log::new(&mut errb);
        let mut h = SamHdr::new();
        let mut hr = crate::header::Hrecs::new();
        let (mut sq, mut an) = (0, 0);
        let (id, _) = hr
            .parse_single_line(b"@SQ\tSN:c1\tLN:100", 1, &mut sq, &mut an, &mut log)
            .expect("sq");
        hr.update_hashes(id, &mut log).expect("hash");
        h.text = Some(b"@SQ\tSN:c1\tLN:100\n".to_vec());
        h.hrecs = Some(hr);
        h.update_target_arrays(0);
        let mut b = Bam1::default();
        let r = sam_parse1(line.as_bytes(), &mut h, &mut b, &mut log);
        let mut out = Vec::new();
        if r == 0 {
            sam_format1(&h, &b, &mut out, &mut log).expect("format");
        }
        (
            r,
            String::from_utf8_lossy(&out).into_owned(),
            String::from_utf8_lossy(&errb).into_owned(),
        )
    }

    /// Every growth site of the record data checks `possibly_expand_bam_data`'s INT32_MAX
    /// limit at C's place (here lowered so that the steps of one small line can be walked).
    #[test]
    fn record_data_limit_is_checked_where_c_checks_it() {
        use crate::record::with_data_limit;
        // qname 'r' (expand 2+4 at 0; 4 bytes kept), 2M (4 at 4), seq (1 at 8), qual (2 at
        // 9), aux id (2 at 11), the 16-byte reserve (at 13), the Z value (6 at 14)
        let line = "r\t0\tc1\t5\t9\t2M\t*\t0\t0\tAC\tII\tXZ:Z:hello";
        let cig = "[E::bam_parse_cigar] Memory allocation error\n";
        for (limit, want) in [
            (5, ""),
            (6, cig),
            (7, cig),
            (8, ""),
            (10, ""),
            (12, ""),
            (13, ""),
            (28, ""),
        ] {
            let (r, _, e) = with_data_limit(limit, || one(line));
            assert_eq!((r, e.as_str()), (-2, want), "limit {limit}");
        }
        let (r, o, e) = with_data_limit(29, || one(line));
        assert_eq!((r, e.as_str()), (0, ""));
        assert_eq!(o, line);

        // B arrays: room for 7 values first, then grow_B_array by half (7 -> 10 -> 15)
        let b12 = "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXB:B:c,1,2,3,4,5,6,7,8,9,10,11,12";
        let grow = "[E::grow_B_array] Out of memory\n";
        for limit in [22, 26] {
            let (r, _, e) = with_data_limit(limit, || one(b12));
            assert_eq!((r, e.as_str()), (-2, grow), "limit {limit}");
        }
        assert_eq!(with_data_limit(27, || one(b12)).0, 0);
        let bi = "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXB:B:i,1";
        let (r, _, e) = with_data_limit(39, || one(bi));
        assert_eq!(
            (r, e.as_str()),
            (-2, "[E::sam_parse_B_vals_r] Out of memory\n")
        );
        assert_eq!(with_data_limit(40, || one(bi)).0, 0);
        // the retry with the right type starts from the count the first pass grew to
        let retry = "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXB:B:c,1,2,3,4,5,6,7,300";
        // 'c' pass: 7 + 6 at 6 (19), grow 3 at 19 (22); 'S' retry: 10 * 2 + 6 at 6 (32),
        // where a retry starting again from 7 would need only 26
        let (r, _, e) = with_data_limit(31, || one(retry));
        assert_eq!(
            (r, e.as_str()),
            (-2, "[E::sam_parse_B_vals_r] Out of memory\n")
        );
        assert_eq!(with_data_limit(32, || one(retry)).0, 0);

        // bam_tag2cigar: the CG array needs 4 more bytes where the fake CIGAR was
        let mut errb = Vec::new();
        let mut log = Log::new(&mut errb);
        let mut h = SamHdr::new();
        let mut b = Bam1::default();
        let cg = b"r\t4\t*\t0\t0\t2S\t*\t0\t0\tAC\tII\tCG:B:I,16,16";
        assert_eq!(sam_parse1(cg, &mut h, &mut b, &mut log), 0);
        assert_eq!(b.data.len(), 27);
        b.core.tid = 0;
        b.core.pos = 4;
        let mut b2 = b.clone();
        assert_eq!(
            with_data_limit(30, || b.tag2cigar(false, false, &mut log)),
            -1
        );
        assert_eq!(
            with_data_limit(31, || b2.tag2cigar(false, false, &mut log)),
            1
        );
        assert_eq!(b2.cigar(), vec![16, 16]);
    }

    #[test]
    fn parse_rules_from_sam_c() {
        // a placed read with CIGAR "*" is made unmapped, with a warning
        let (r, o, e) = one("r\t0\tc1\t5\t9\t*\t*\t0\t0\tAC\tII");
        assert_eq!(r, 0);
        assert_eq!(o, "r\t4\tc1\t5\t9\t*\t*\t0\t0\tAC\tII");
        assert_eq!(
            e,
            "[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped\n"
        );
        // an empty FLAG field is 0; FLAG 0x10 is hex
        assert_eq!(
            one("r\t\t*\t0\t0\t*\t*\t0\t0\t*\t*").1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*"
        );
        assert_eq!(
            one("r\t0x10\tc1\t1\t0\t1M\t*\t0\t0\tA\t*").1,
            "r\t16\tc1\t1\t0\t1M\t*\t0\t0\tA\t*"
        );
        // a tag id byte >= 0x80 is a negative char: "invalid aux tag id"
        let (r, _, e) = one("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\t\u{e9}a:i:1");
        assert_eq!((r, e.as_str()), (-2, "[E::aux_parse] invalid aux tag id\n"));
        // integer width follows the value; B arrays are re-typed when a value does not fit
        assert_eq!(
            one("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXa:i:-129\tXb:i:70000\tXc:B:C,1,-1\tXd:B:c,300")
                .1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXa:i:-129\tXb:i:70000\tXc:B:c,1,-1\tXd:B:S,300"
        );
        // floats: f is printed with %g, B:f with kputd
        assert_eq!(
            one("r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXf:f:1e-5\tXg:B:f,1e-5,0.125,123456.5").1,
            "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXf:f:1e-05\tXg:B:f,1e-05,0.125,123456"
        );
        // a long CIGAR in CG replaces the <l_seq>S<rlen>N placeholder
        let (r, o, e) = one("r\t0\tc1\t1\t0\t3S4N\t*\t0\t0\tACG\t*\tCG:B:I,32,17");
        assert_eq!(r, 0, "{e}");
        assert_eq!(o, "r\t0\tc1\t1\t0\t2M1I\t*\t0\t0\tACG\t*");
        assert_eq!(
            e,
            "[W::bam_tag2cigar] r encodes a CIGAR with 2 operators at the CG tag\n"
        );
        // CIGAR / SEQ mismatch is checked after the aux fields (1.25 order)
        let (r, _, e) = one("r\t0\tc1\t1\t0\t5M\t*\t0\t0\tACG\tIII\tXX:Q:1");
        assert_eq!(
            (r, e.as_str()),
            (-2, "[E::aux_parse] unrecognized type 'Q'\n")
        );
        let (r, _, e) = one("r\t0\tc1\t1\t0\t5M\t*\t0\t0\tACG\tIII");
        assert_eq!(
            (r, e.as_str()),
            (
                -2,
                "[E::sam_parse1] CIGAR and query sequence are of different length\n"
            )
        );
        // unknown reference: warning, read made unmapped
        let (r, o, e) = one("r\t0\tchrX\t7\t0\t1M\t*\t0\t0\tA\t*");
        assert_eq!(r, 0);
        assert_eq!(o, "r\t4\t*\t7\t0\t1M\t*\t0\t0\tA\t*");
        assert_eq!(
            e,
            "[W::sam_parse1] unrecognized reference name \"chrX\"; treated as unmapped\n"
        );
    }
}
