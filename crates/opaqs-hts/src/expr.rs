//! The filter expression language (htslib 1.25 `hts_expr.c`) and the SAM symbol lookup of
//! `sam.c` (`bam_sym_lookup`, `sam_passes_filter`).
//!
//! The evaluator is ported function by function, keeping C's quirks that decide results:
//! a value structure reused across loop iterations keeps its `is_true` and its string
//! buffer; a string is "null" (unset) only while its `kstring_t` has never been allocated,
//! which [`ExprVal::s`] models as `None`; strings compare as C strings (up to a NUL) while
//! `length`, `min`, `max` and `avg` see every byte; compiled regular expressions are cached
//! by their position in the evaluation (`curr_regex`), not by their text.
use crate::header::SamHdr;
use crate::log::Log;
use crate::record::{
    BAM_CHARD_CLIP, BAM_CIGAR_STR, BAM_CSOFT_CLIP, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP,
    BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, Bam1, SEQ_NT16_STR, cigar2qlen, cigar2rlen,
};
use crate::regex::{RegErr, Regex, regcomp};

/// `hts_expr_val_t`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ExprVal {
    pub is_str: bool,
    /// `char is_true`.
    pub is_true: i32,
    /// The `kstring_t`: `None` while `s.s == NULL`.
    pub s: Option<Vec<u8>>,
    pub d: f64,
}

/// Width of a comparison operator, its string test and its number test.
type CmpOp = (usize, fn(std::cmp::Ordering) -> bool, fn(f64, f64) -> bool);

impl ExprVal {
    /// `hts_expr_val_exists`.
    pub fn exists(&self) -> bool {
        if self.is_str {
            self.s.is_some()
        } else {
            !self.d.is_nan()
        }
    }

    /// `hts_expr_val_existsT`.
    pub fn exists_t(&self) -> bool {
        self.is_true != 0 || self.exists()
    }

    /// `hts_expr_val_undef`.
    pub fn undef(&mut self) {
        if let Some(s) = &mut self.s {
            s.clear();
        }
        self.is_true = 0;
        self.is_str = false;
        self.d = f64::NAN;
    }

    /// `hts_expr_val_free`.
    pub fn free(&mut self) {
        self.s = None;
    }

    /// `kputs(text, ks_clear(&res->s))` and friends: the string set (always allocated).
    pub fn set_str(&mut self, text: &[u8]) {
        let s = self.s.get_or_insert_with(Vec::new);
        s.clear();
        s.extend_from_slice(text);
    }

    /// `res->s.s` as a C string (up to the first NUL).
    fn cstr(&self) -> Option<&[u8]> {
        self.s
            .as_deref()
            .map(|s| &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())])
    }

    /// `x->is_true || (x->is_str && x->s.s) || x->d`.
    fn truthy(&self) -> bool {
        self.is_true != 0 || (self.is_str && self.s.is_some()) || self.d != 0.0
    }
}

/// `MAX_REGEX`.
const MAX_REGEX: usize = 10;

/// `hts_filter_t`.
#[derive(Debug, Clone)]
pub struct HtsFilter {
    /// The expression, followed by 100 NUL bytes (C over-allocates so that `memcmp` may
    /// look past the end; the bytes there never decide a comparison).
    buf: Vec<u8>,
    len: usize,
    curr_regex: usize,
    max_regex: usize,
    preg: Vec<Regex>,
    depth: i32,
    /// What evaluation left in C's `errno`: `ENOENT` from an aux lookup that found
    /// nothing, `ERANGE` / `EDOM` from `log`, `exp`, `pow`, `sqrt` (glibc libm, written
    /// from knowledge); the latest one. Shared with the symbol lookup.
    pub errno: std::rc::Rc<std::cell::Cell<Option<crate::log::Errno>>>,
}

/// A symbol lookup (`hts_expr_sym_func`): parse a name at `pos` of the expression, set
/// `*end` and the value; 0 on success, -1 when the text is not a symbol.
pub type SymFn<'a> = dyn FnMut(&[u8], usize, &mut usize, &mut ExprVal, &mut Log<'_>) -> i32 + 'a;

/// `IS_VALID(d)`.
fn is_valid(d: f64) -> bool {
    d.is_finite() && d > -((1i64 << 53) as f64) && d < (1i64 << 53) as f64
}

/// `strcmp` of two C strings.
fn strcmp(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    a.cmp(b)
}

/// `hts_str2dbl(in, &end, &failed)`: (value, end).
fn str2dbl(b: &[u8], start: usize) -> (f64, usize) {
    const D: [f64; 22] = [
        1.0, 1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
        1e16, 1e17, 1e18, 1e19, 1e20,
    ];
    let at = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut v = start;
    while matches!(at(v), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        v += 1;
    }
    let mut neg = false;
    if at(v) == b'-' {
        neg = true;
        v += 1;
    } else if at(v) == b'+' {
        v += 1;
    }
    let strtod = || {
        let (d, e) = crate::sam::strtod(b, start);
        (d, e)
    };
    match at(v) {
        b'1'..=b'9' => {}
        b'0' if at(v + 1) != b'x' && at(v + 1) != b'X' => {}
        _ => return strtod(),
    }
    while at(v) == b'0' {
        v += 1;
    }
    let st = v;
    let mut max_len = 15i32;
    let mut n: u64 = 0;
    let mut point: i64 = -1;
    loop {
        max_len -= 1;
        if !(max_len != 0 && at(v).is_ascii_digit()) {
            break;
        }
        n = n * 10 + u64::from(at(v) - b'0');
        v += 1;
    }
    if max_len != 0 && at(v) == b'.' {
        point = (v - st) as i64;
        v += 1;
        loop {
            max_len -= 1;
            if !(max_len != 0 && at(v).is_ascii_digit()) {
                break;
            }
            n = n * 10 + u64::from(at(v) - b'0');
            v += 1;
        }
    }
    if point < 0 {
        point = (v - st) as i64;
    }
    if max_len == 0 || at(v) == b'e' || at(v) == b'E' {
        return strtod();
    }
    let d = n as f64 / D[(v as i64 - st as i64 - point) as usize];
    (if neg { -d } else { d }, v)
}

fn ws(b: &[u8], mut i: usize) -> usize {
    while i < b.len() && (b[i] == b' ' || b[i] == b'\t') {
        i += 1;
    }
    i
}

fn starts(b: &[u8], i: usize, lit: &[u8]) -> bool {
    b.len() >= i + lit.len() && &b[i..i + lit.len()] == lit
}

impl HtsFilter {
    /// `hts_filter_init(str)`.
    pub fn new(s: &[u8]) -> Self {
        let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
        let mut buf = s.to_vec();
        buf.resize(s.len() + 101, 0);
        Self {
            buf,
            len: s.len(),
            curr_regex: 0,
            max_regex: 0,
            preg: Vec::new(),
            depth: 0,
            errno: std::rc::Rc::new(std::cell::Cell::new(None)),
        }
    }

    /// The expression text (`filt->str`).
    pub fn text(&self) -> &[u8] {
        &self.buf[..self.len]
    }

    fn at(&self, i: usize) -> u8 {
        self.buf.get(i).copied().unwrap_or(0)
    }

    /// `func_expr`.
    fn func_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        let b = self.buf.clone();
        let mut func_ok = -1;
        match self.at(st) {
            b'a' => {
                if starts(&b, st, b"avg(") {
                    if self.expression(f, st + 4, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = if res.is_str {
                        let s = res.s.as_deref().unwrap_or(&[]);
                        let mut v = 0.0f64;
                        for &c in s {
                            v += f64::from(c);
                        }
                        if !s.is_empty() {
                            v /= s.len() as f64;
                        }
                        res.is_str = false;
                        res.d = v;
                        0
                    } else {
                        -1
                    };
                }
            }
            b'd' => {
                if starts(&b, st, b"default(") {
                    if self.expression(f, st + 8, end, res, log) != 0 {
                        return -1;
                    }
                    if self.at(*end) != b',' {
                        return -1;
                    }
                    *end += 1;
                    let mut val = ExprVal::default();
                    let p = ws(&b, *end);
                    if self.expression(f, p, end, &mut val, log) != 0 {
                        return -1;
                    }
                    func_ok = 1;
                    if !res.exists_t() {
                        // *res = val, with the buffers swapped (val's string is freed)
                        let swap = res.s.take();
                        *res = val;
                        let _ = swap;
                    }
                }
            }
            b'e' => {
                if starts(&b, st, b"exists(") {
                    if self.expression(f, st + 7, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = 1;
                    let t = i32::from(res.exists_t());
                    res.is_true = t;
                    res.d = f64::from(t);
                    res.is_str = false;
                } else if starts(&b, st, b"exp(") {
                    if self.expression(f, st + 4, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = 1;
                    let x = res.d;
                    res.d = x.exp();
                    // glibc: overflow and underflow of a finite argument set ERANGE
                    if x.is_finite()
                        && (res.d.is_infinite() || (res.d == 0.0 || res.d.is_subnormal()))
                    {
                        self.errno.set(Some(crate::log::Errno::Range));
                    }
                    res.is_str = false;
                    if res.d.is_nan() {
                        res.undef();
                    }
                }
            }
            b'l' => {
                if starts(&b, st, b"length(") {
                    if self.expression(f, st + 7, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = if res.is_str {
                        res.is_str = false;
                        res.d = res.s.as_ref().map_or(0, Vec::len) as f64;
                        0
                    } else {
                        -1
                    };
                } else if starts(&b, st, b"log(") {
                    if self.expression(f, st + 4, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = 1;
                    let x = res.d;
                    res.d = x.ln();
                    // glibc: log(0) is a pole error (ERANGE), log(x < 0) a domain error (EDOM)
                    if x == 0.0 {
                        self.errno.set(Some(crate::log::Errno::Range));
                    } else if x < 0.0 {
                        self.errno.set(Some(crate::log::Errno::Dom));
                    }
                    res.is_str = false;
                    if res.d.is_nan() {
                        res.undef();
                    }
                }
            }
            b'm' => {
                let is_min = starts(&b, st, b"min(");
                if is_min || starts(&b, st, b"max(") {
                    if self.expression(f, st + 4, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = if res.is_str {
                        let s = res.s.as_deref().unwrap_or(&[]);
                        let v = if is_min {
                            s.iter().min().map_or(f64::NAN, |&c| f64::from(c))
                        } else {
                            s.iter().max().map_or(f64::NAN, |&c| f64::from(c))
                        };
                        res.is_str = false;
                        res.d = v;
                        0
                    } else {
                        -1
                    };
                }
            }
            b'p' => {
                if starts(&b, st, b"pow(") {
                    if self.expression(f, st + 4, end, res, log) != 0 {
                        return -1;
                    }
                    func_ok = 1;
                    if self.at(*end) != b',' {
                        return -1;
                    }
                    *end += 1;
                    let mut val = ExprVal::default();
                    let p = ws(&b, *end);
                    if self.expression(f, p, end, &mut val, log) != 0 {
                        return -1;
                    }
                    if !res.exists() || !val.exists() {
                        res.undef();
                    } else if res.is_str || val.is_str {
                        // arith on strings
                        return -1;
                    } else {
                        func_ok = 1;
                        let (x, y) = (res.d, val.d);
                        res.d = x.powf(y);
                        // glibc: x < 0 with a non-integer y is EDOM, 0 to a negative power a
                        // pole error, overflow / underflow of finite operands ERANGE
                        if x.is_finite() && y.is_finite() {
                            if x < 0.0 && y.fract() != 0.0 {
                                self.errno.set(Some(crate::log::Errno::Dom));
                            } else if (x == 0.0 && y < 0.0)
                                || res.d.is_infinite()
                                || (res.d == 0.0 && x != 0.0)
                                || res.d.is_subnormal()
                            {
                                self.errno.set(Some(crate::log::Errno::Range));
                            }
                        }
                        res.is_str = false;
                    }
                    if res.d.is_nan() {
                        res.undef();
                    }
                }
            }
            b's' if starts(&b, st, b"sqrt(") => {
                if self.expression(f, st + 5, end, res, log) != 0 {
                    return -1;
                }
                func_ok = 1;
                let x = res.d;
                res.d = x.sqrt();
                if x < 0.0 {
                    self.errno.set(Some(crate::log::Errno::Dom));
                }
                res.is_str = false;
                if res.d.is_nan() {
                    res.undef();
                }
            }
            _ => {}
        }
        if func_ok < 0 {
            return -1;
        }
        let p = ws(&b, *end);
        if self.at(p) != b')' {
            let _ = log.err().write_all(b"Missing ')'\n");
            return -1;
        }
        *end = p + 1;
        0
    }

    /// `simple_expr`.
    fn simple_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        let b = self.buf.clone();
        let st = ws(&b, st);
        if self.at(st) == b'(' {
            if self.expression(f, st + 1, end, res, log) != 0 {
                return -1;
            }
            let p = ws(&b, *end);
            if self.at(p) != b')' {
                let _ = log.err().write_all(b"Missing ')'\n");
                return -1;
            }
            *end = p + 1;
            return 0;
        }
        let (d, e) = str2dbl(&b, st);
        *end = e;
        if st != *end {
            res.is_str = false;
            res.d = d;
        } else if self.at(st) == b'"' {
            res.is_str = true;
            let mut e = st + 1;
            let mut backslash = false;
            while self.at(e) != 0 && self.at(e) != b'"' {
                if self.at(e) == b'\\' {
                    backslash = true;
                    e += 1 + usize::from(self.at(e + 1) != 0);
                } else {
                    e += 1;
                }
            }
            let raw = b[st + 1..e].to_vec();
            let s = if backslash {
                let mut o = Vec::with_capacity(raw.len());
                let mut i = 0;
                while i < raw.len() {
                    o.push(raw[i]);
                    if raw[i] == b'\\' {
                        i += 1;
                        // C reads the byte after the backslash (the NUL terminator when
                        // the backslash is last)
                        let c = raw.get(i).copied().unwrap_or(0);
                        let j = o.len() - 1;
                        match c {
                            b'"' => o[j] = b'"',
                            b'\\' => o[j] = b'\\',
                            b't' => o[j] = b'\t',
                            b'n' => o[j] = b'\n',
                            b'r' => o[j] = b'\r',
                            _ => o.push(c),
                        }
                    }
                    i += 1;
                }
                o
            } else {
                raw
            };
            res.set_str(&s);
            if self.at(e) != b'"' {
                return -1;
            }
            *end = e + 1;
        } else {
            // try a variable, then a function
            if f(&b, st, end, res, log) == 0 {
                return 0;
            }
            return self.func_expr(f, st, end, res, log);
        }
        0
    }

    /// `unary_expr`. C calls itself for each `!` and `~`; here they are gathered first and
    /// applied from the innermost out, so that a long row of them cannot end the stack.
    fn unary_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        let mut st = ws(&self.buf, st);
        let mut ops: Vec<u8> = Vec::new();
        while matches!(self.at(st), b'!' | b'~') {
            ops.push(self.at(st));
            st = ws(&self.buf, st + 1);
        }
        let mut err = self.signed_expr(f, st, end, res, log);
        while let Some(op) = ops.pop() {
            err = Self::prefix_op(op, err, res);
        }
        err
    }

    /// The part of `unary_expr` for `+x`, `-x` and `x`: 0 or -1.
    fn signed_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        let c = self.at(st);
        let err = if c == b'+' || c == b'-' {
            let mut e = self.simple_expr(f, st + 1, end, res, log);
            if res.exists() {
                e |= i32::from(res.is_str);
                if c == b'-' {
                    res.d = -res.d;
                }
                res.is_true = i32::from(res.d != 0.0);
            } else {
                res.undef();
            }
            e
        } else {
            self.simple_expr(f, st, end, res, log)
        };
        if err != 0 { -1 } else { 0 }
    }

    /// The part of `unary_expr` for `!x` and `~x`: `res` is `x`, `e` what its evaluation gave.
    fn prefix_op(op: u8, mut e: i32, res: &mut ExprVal) -> i32 {
        if op == b'!' {
            if res.is_true != 0 {
                // any explicitly true value becomes false
                res.d = 0.0;
                res.is_true = 0;
            } else if !res.exists() {
                // undef values can still be negated by toggling is_true
                let t = i32::from(res.is_true == 0);
                res.is_true = t;
                res.d = f64::from(t);
            } else if res.is_str {
                // !null = true, !"foo" = false, NOTE: !"" = false also
                let t = i32::from(res.s.is_none());
                res.is_true = t;
                res.d = f64::from(t);
            } else if is_valid(res.d) {
                res.d = f64::from(u8::from((res.d as i64) == 0));
                res.is_true = i32::from(res.d != 0.0);
            } else {
                res.undef();
                e = 1;
            }
            res.is_str = false;
        } else if res.exists() {
            e |= i32::from(res.is_str);
            if !res.exists() {
                res.undef();
            } else if is_valid(res.d) {
                res.d = !(res.d as i64) as f64;
                res.is_true = i32::from(res.d != 0.0);
            } else {
                res.undef();
            }
        } else {
            res.undef();
        }
        if e != 0 { -1 } else { 0 }
    }

    /// `mul_expr`.
    fn mul_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        if self.unary_expr(f, st, end, res, log) != 0 {
            return -1;
        }
        let mut s = *end;
        let mut val = ExprVal::default();
        while self.at(s) != 0 {
            s = ws(&self.buf, s);
            let op = self.at(s);
            if op == b'*' || op == b'/' || op == b'%' {
                if self.unary_expr(f, s + 1, end, &mut val, log) != 0 {
                    return -1;
                }
                if !val.exists() || !res.exists() {
                    res.undef();
                } else if val.is_str || res.is_str {
                    // arith on strings
                    return -1;
                }
            }
            match op {
                b'*' => res.d *= val.d,
                b'/' => res.d /= val.d,
                b'%' => {
                    if is_valid(res.d) && is_valid(val.d) && (val.d as i64) != 0 {
                        res.d = ((res.d as i64) % (val.d as i64)) as f64;
                    } else {
                        res.undef();
                    }
                }
                _ => break,
            }
            res.is_true = i32::from(res.exists() && res.d != 0.0);
            s = *end;
        }
        0
    }

    /// `add_expr`.
    fn add_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        if self.mul_expr(f, st, end, res, log) != 0 {
            return -1;
        }
        let mut s = *end;
        let mut val = ExprVal::default();
        while self.at(s) != 0 {
            s = ws(&self.buf, s);
            let op = self.at(s);
            let mut undef = false;
            if op == b'+' || op == b'-' {
                if self.mul_expr(f, s + 1, end, &mut val, log) != 0 {
                    return -1;
                }
                if !val.exists() || !res.exists() {
                    undef = true;
                } else if val.is_str || res.is_str {
                    return -1;
                }
            }
            match op {
                b'+' => res.d += val.d,
                b'-' => res.d -= val.d,
                _ => break,
            }
            if undef {
                res.undef();
            } else {
                res.is_true = i32::from(res.d != 0.0);
            }
            s = *end;
        }
        0
    }

    /// `bitand_expr`, `bitxor_expr`, `bitor_expr` (level 0, 1, 2).
    fn bit_expr(
        &mut self,
        level: u8,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        let sub = |me: &mut Self,
                   f: &mut SymFn<'_>,
                   st: usize,
                   end: &mut usize,
                   r: &mut ExprVal,
                   log: &mut Log<'_>| {
            if level == 0 {
                me.add_expr(f, st, end, r, log)
            } else {
                me.bit_expr(level - 1, f, st, end, r, log)
            }
        };
        if sub(self, f, st, end, res, log) != 0 {
            return -1;
        }
        let mut val = ExprVal::default();
        let mut undef = false;
        loop {
            let s = ws(&self.buf, *end);
            let c = self.at(s);
            let hit = match level {
                0 => c == b'&' && self.at(s + 1) != b'&',
                1 => c == b'^',
                _ => c == b'|' && self.at(s + 1) != b'|',
            };
            if !hit {
                break;
            }
            if sub(self, f, s + 1, end, &mut val, log) != 0 {
                return -1;
            }
            if !val.exists() || !res.exists() {
                undef = true;
            } else if res.is_str || val.is_str {
                return -1;
            } else if is_valid(res.d) && is_valid(val.d) {
                let (a, b) = (res.d as i64, val.d as i64);
                res.d = match level {
                    0 => a & b,
                    1 => a ^ b,
                    _ => a | b,
                } as f64;
                res.is_true = i32::from(res.d != 0.0);
            } else {
                res.undef();
                return -1;
            }
        }
        if undef {
            res.undef();
        }
        0
    }

    /// `cmp_expr`.
    fn cmp_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        use std::cmp::Ordering;
        if self.bit_expr(2, f, st, end, res, log) != 0 {
            return -1;
        }
        let s = ws(&self.buf, *end);
        let mut val = ExprVal::default();
        let (c0, c1) = (self.at(s), self.at(s + 1));
        let op: Option<CmpOp> = if c0 == b'>' && c1 == b'=' {
            Some((2, |o| o != Ordering::Less, |a, b| a >= b))
        } else if c0 == b'>' {
            Some((1, |o| o == Ordering::Greater, |a, b| a > b))
        } else if c0 == b'<' && c1 == b'=' {
            Some((2, |o| o != Ordering::Greater, |a, b| a <= b))
        } else if c0 == b'<' {
            Some((1, |o| o == Ordering::Less, |a, b| a < b))
        } else {
            None
        };
        let mut err = 0;
        if let Some((n, so, no)) = op {
            err = self.cmp_expr(f, s + n, end, &mut val, log);
            if !res.exists() || !val.exists() {
                res.undef();
            } else {
                let t = if res.is_str && res.s.is_some() && val.is_str && val.s.is_some() {
                    so(strcmp(res.cstr().unwrap_or(&[]), val.cstr().unwrap_or(&[])))
                } else {
                    !res.is_str && !val.is_str && no(res.d, val.d)
                };
                res.is_true = i32::from(t);
                res.d = f64::from(u8::from(t));
                res.is_str = false;
            }
            if !val.exists() || !res.exists() {
                res.undef();
            }
        }
        if err != 0 { -1 } else { 0 }
    }

    /// `eq_expr`.
    fn eq_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        if self.cmp_expr(f, st, end, res, log) != 0 {
            return -1;
        }
        let s = ws(&self.buf, *end);
        let (c0, c1) = (self.at(s), self.at(s + 1));
        let mut err = 0;
        let mut eq_done = false;
        let mut val = ExprVal::default();
        if (c0 == b'=' || c0 == b'!') && c1 == b'=' {
            eq_done = true;
            let is_eq = c0 == b'=';
            err = self.eq_expr(f, s + 2, end, &mut val, log);
            if err != 0 {
                res.is_true = 0;
                res.d = 0.0;
            } else if !res.exists() || !val.exists() {
                res.undef();
            } else {
                let t = if is_eq {
                    if res.is_str {
                        match (res.cstr(), val.cstr()) {
                            (Some(a), Some(b)) => a == b,
                            _ => false,
                        }
                    } else {
                        !res.is_str && !val.is_str && res.d == val.d
                    }
                } else if res.is_str {
                    match (res.cstr(), val.cstr()) {
                        (Some(a), Some(b)) => a != b,
                        _ => true,
                    }
                } else {
                    res.is_str != val.is_str || res.d != val.d
                };
                res.is_true = i32::from(t);
                res.d = f64::from(u8::from(t));
            }
            res.is_str = false;
        } else if (c0 == b'=' || c0 == b'!') && c1 == b'~' {
            eq_done = true;
            err = self.eq_expr(f, s + 2, end, &mut val, log);
            if !val.is_str || !res.is_str {
                return -1;
            }
            if val.s.is_some() && res.s.is_some() && val.is_true >= 0 && res.is_true >= 0 {
                let compiled: Option<Regex>;
                let use_cache;
                if self.curr_regex >= self.max_regex {
                    // compile a regex not seen before
                    let pat = val.s.clone().unwrap_or_default();
                    let mut nquant = 0;
                    for &c in &pat {
                        if c == b'+' || c == b'*' || c == b'?' {
                            nquant += 1;
                            if nquant >= 5 {
                                break;
                            }
                        } else if c != b')' {
                            nquant = 0;
                        }
                    }
                    let r = if nquant < 5 {
                        regcomp(&pat)
                    } else {
                        Err(RegErr::BadRpt)
                    };
                    match r {
                        Err(e) => {
                            let msg = e.message().as_bytes();
                            let mut m = b"Failed regex: ".to_vec();
                            m.extend_from_slice(&msg[..msg.len().min(1024)]);
                            m.push(b'\n');
                            let _ = log.err().write_all(&m);
                            res.undef();
                            return -1;
                        }
                        Ok(re) => {
                            if self.curr_regex >= MAX_REGEX {
                                compiled = Some(re);
                                use_cache = false;
                            } else {
                                self.preg.push(re);
                                self.max_regex += 1;
                                compiled = None;
                                use_cache = true;
                            }
                        }
                    }
                } else {
                    compiled = None;
                    use_cache = true;
                }
                let subject = res.cstr().unwrap_or(&[]).to_vec();
                let matched = if use_cache {
                    self.preg[self.curr_regex].is_match(&subject)
                } else {
                    compiled.as_ref().is_some_and(|r| r.is_match(&subject))
                };
                let t = if matched { c0 == b'=' } else { c0 == b'!' };
                res.is_true = i32::from(t);
                res.d = f64::from(u8::from(t));
                self.curr_regex += 1;
            } else {
                // a null regexp or input is false
                res.is_true = 0;
            }
            res.is_str = false;
        }
        if eq_done && (!val.exists() || !res.exists()) {
            res.undef();
        }
        if err != 0 { -1 } else { 0 }
    }

    /// `and_expr`.
    fn and_expr(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        if self.eq_expr(f, st, end, res, log) != 0 {
            return -1;
        }
        loop {
            let mut val = ExprVal::default();
            let s = ws(&self.buf, *end);
            let (c0, c1) = (self.at(s), self.at(s + 1));
            if c0 == b'&' && c1 == b'&' {
                if self.eq_expr(f, s + 2, end, &mut val, log) != 0 {
                    return -1;
                }
                if !res.exists_t() || !val.exists_t() {
                    res.undef();
                    res.d = 0.0;
                } else {
                    let t = res.truthy() && val.truthy();
                    res.is_true = i32::from(t);
                    res.d = f64::from(u8::from(t));
                    res.is_str = false;
                }
            } else if c0 == b'|' && c1 == b'|' {
                if self.eq_expr(f, s + 2, end, &mut val, log) != 0 {
                    return -1;
                }
                if (!res.exists_t() && !val.exists_t())
                    || (!res.exists_t() && !val.truthy())
                    || (!val.exists_t() && !res.truthy())
                {
                    res.undef();
                    res.d = 0.0;
                } else {
                    let t = res.truthy() || val.truthy();
                    res.is_true = i32::from(t);
                    res.d = f64::from(u8::from(t));
                    res.is_str = false;
                }
            } else {
                break;
            }
        }
        0
    }

    /// `expression`.
    fn expression(
        &mut self,
        f: &mut SymFn<'_>,
        st: usize,
        end: &mut usize,
        res: &mut ExprVal,
        log: &mut Log<'_>,
    ) -> i32 {
        self.depth += 1;
        if self.depth > 100 {
            log.error("expression", "Expression depth too high");
            res.undef();
            return -1;
        }
        let r = self.and_expr(f, st, end, res, log);
        self.depth -= 1;
        r
    }

    /// `hts_filter_eval2(filt, data, fn, res)`: 0, or -1 (messages written).
    pub fn eval2(&mut self, f: &mut SymFn<'_>, res: &mut ExprVal, log: &mut Log<'_>) -> i32 {
        *res = ExprVal::default();
        self.curr_regex = 0;
        self.depth = 0;
        let mut end = 0usize;
        if self.expression(f, 0, &mut end, res, log) != 0 {
            return -1;
        }
        let p = ws(&self.buf, end);
        if self.at(p) != 0 {
            let mut m = b"Unable to parse expression at ".to_vec();
            m.extend_from_slice(self.text());
            m.push(b'\n');
            let _ = log.err().write_all(&m);
            return -1;
        }
        if res.is_str {
            res.is_true |= i32::from(res.s.is_some());
            res.d = f64::from(res.is_true);
        } else if res.exists() {
            res.is_true |= i32::from(res.d != 0.0);
        }
        0
    }
}

/// `bam_aux2i` on the value at `s` (type byte first).
fn aux2i(d: &[u8], s: usize) -> i64 {
    let le = |n: usize| -> u64 {
        let mut v = 0u64;
        for i in 0..n {
            v |= u64::from(d.get(s + 1 + i).copied().unwrap_or(0)) << (8 * i);
        }
        v
    };
    match d[s] {
        b'c' => i64::from(le(1) as u8 as i8),
        b'C' => le(1) as i64,
        b's' => i64::from(le(2) as u16 as i16),
        b'S' => le(2) as i64,
        b'i' => i64::from(le(4) as u32 as i32),
        b'I' => le(4) as i64,
        _ => 0,
    }
}

/// `bam_aux2f` for 'f' / 'd' (integer types through `bam_aux2i`).
fn aux2f(d: &[u8], s: usize) -> f64 {
    let le = |n: usize| -> u64 {
        let mut v = 0u64;
        for i in 0..n {
            v |= u64::from(d.get(s + 1 + i).copied().unwrap_or(0)) << (8 * i);
        }
        v
    };
    match d[s] {
        b'd' => f64::from_bits(le(8)),
        b'f' => f64::from(f32::from_bits(le(4) as u32)),
        _ => aux2i(d, s) as f64,
    }
}

/// `bam_get_library` (samtools `bam.c` / htslib's static copy): the `LB` of the read's
/// `RG` group, at most 1023 bytes; `None` without one.
pub fn bam_get_library(
    h: &mut SamHdr,
    b: &Bam1,
    require_z: bool,
    log: &mut Log<'_>,
) -> Option<Vec<u8>> {
    bam_get_library_miss(h, b, require_z, &std::cell::Cell::new(None), log)
}

/// [`bam_get_library`], recording in `miss` that `bam_aux_get` found no `RG` (it sets
/// `errno` to `ENOENT` then).
pub fn bam_get_library_miss(
    h: &mut SamHdr,
    b: &Bam1,
    require_z: bool,
    miss: &std::cell::Cell<Option<crate::log::Errno>>,
    log: &mut Log<'_>,
) -> Option<Vec<u8>> {
    // bam_aux_get leaves ENOENT (absent) or EINVAL (corrupt aux data)
    let rg = match b.aux_get_errno(b"RG", log) {
        Ok(o) => o,
        Err(e) => {
            miss.set(Some(e));
            return None;
        }
    };
    if require_z && b.data[rg] != b'Z' {
        return None;
    }
    let v = &b.data[rg + 1..];
    let v = &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())];
    let lib = h.find_tag_id(b"RG", b"ID", v, b"LB", log)?;
    Some(lib[..lib.len().min(1023)].to_vec())
}

/// `bam_sym_lookup` (sam.c).
pub fn bam_sym_lookup(
    h: &mut SamHdr,
    b: &Bam1,
    buf: &[u8],
    st: usize,
    end: &mut usize,
    res: &mut ExprVal,
    miss: &std::cell::Cell<Option<crate::log::Errno>>,
    log: &mut Log<'_>,
) -> i32 {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let is = |lit: &[u8]| starts(buf, st, lit);
    let c = &b.core;
    res.is_str = false;
    let cig = || b.cigar();
    match at(st) {
        b'c' if is(b"cigar") => {
            *end = st + 5;
            res.is_str = true;
            let mut s = Vec::new();
            if c.n_cigar > 0 {
                for op in cig() {
                    crate::kstring::kputuw(op >> 4, &mut s);
                    s.push(BAM_CIGAR_STR[(op & 0xf) as usize]);
                }
            } else {
                s.push(b'*');
            }
            res.set_str(&s);
            return 0;
        }
        b'e' if is(b"endpos") => {
            *end = st + 6;
            res.d = b.endpos() as f64;
            return 0;
        }
        b'f' if is(b"flag") => {
            let p = st + 4;
            *end = p;
            if at(p) != b'.' {
                res.d = f64::from(c.flag);
                return 0;
            }
            let p = p + 1;
            for (name, bit) in [
                (&b"paired"[..], BAM_FPAIRED),
                (b"proper_pair", BAM_FPROPER_PAIR),
                (b"unmap", BAM_FUNMAP),
                (b"munmap", BAM_FMUNMAP),
                (b"reverse", BAM_FREVERSE),
                (b"mreverse", BAM_FMREVERSE),
                (b"read1", BAM_FREAD1),
                (b"read2", BAM_FREAD2),
                (b"secondary", BAM_FSECONDARY),
                (b"qcfail", BAM_FQCFAIL),
                (b"dup", BAM_FDUP),
                (b"supplementary", BAM_FSUPPLEMENTARY),
            ] {
                if starts(buf, p, name) {
                    *end = p + name.len();
                    res.d = f64::from(c.flag & bit);
                    return 0;
                }
            }
            log.error("bam_sym_lookup", "Unrecognised flag string");
            return -1;
        }
        b'h' if is(b"hclen") => {
            let cg = cig();
            let n = cg.len();
            let mut hclen = 0u32;
            if n > 0 && cg[0] & 0xf == BAM_CHARD_CLIP {
                hclen = cg[0] >> 4;
            }
            if n > 1 && cg[n - 1] & 0xf == BAM_CHARD_CLIP {
                hclen = hclen.wrapping_add(cg[n - 1] >> 4);
            }
            *end = st + 5;
            res.d = f64::from(hclen as i32);
            return 0;
        }
        b'l' if is(b"library") => {
            *end = st + 7;
            res.is_str = true;
            let lib = bam_get_library_miss(h, b, false, miss, log).unwrap_or_default();
            res.set_str(&lib);
            return 0;
        }
        b'm' => {
            if is(b"mapq") {
                *end = st + 4;
                res.d = f64::from(c.qual);
                return 0;
            } else if is(b"mpos") {
                *end = st + 4;
                res.d = (c.mpos + 1) as f64;
                return 0;
            } else if is(b"mrname") {
                *end = st + 6;
                res.is_str = true;
                let rn = h.tid2name(c.mtid).map(<[u8]>::to_vec);
                res.set_str(rn.as_deref().unwrap_or(b"*"));
                return 0;
            } else if is(b"mrefid") {
                *end = st + 6;
                res.d = f64::from(c.mtid);
                return 0;
            }
        }
        b'n' if is(b"ncigar") => {
            *end = st + 6;
            res.d = f64::from(c.n_cigar);
            return 0;
        }
        b'p' => {
            if is(b"pos") {
                *end = st + 3;
                res.d = (c.pos + 1) as f64;
                return 0;
            } else if is(b"pnext") {
                *end = st + 5;
                res.d = (c.mpos + 1) as f64;
                return 0;
            }
        }
        b'q' => {
            if is(b"qlen") {
                *end = st + 4;
                res.d = cigar2qlen(&cig()) as f64;
                return 0;
            } else if is(b"qname") {
                *end = st + 5;
                res.is_str = true;
                res.set_str(b.qname());
                return 0;
            } else if is(b"qual") {
                *end = st + 4;
                let q = b.qual_offset();
                let n = c.l_qseq.max(0) as usize;
                res.set_str(&b.data[q..q + n]);
                res.is_str = true;
                return 0;
            }
        }
        b'r' => {
            if is(b"rlen") {
                *end = st + 4;
                res.d = cigar2rlen(&cig()) as f64;
                return 0;
            } else if is(b"rname") {
                *end = st + 5;
                res.is_str = true;
                let rn = h.tid2name(c.tid).map(<[u8]>::to_vec);
                res.set_str(rn.as_deref().unwrap_or(b"*"));
                return 0;
            } else if is(b"rnext") {
                *end = st + 5;
                res.is_str = true;
                let rn = h.tid2name(c.mtid).map(<[u8]>::to_vec);
                res.set_str(rn.as_deref().unwrap_or(b"*"));
                return 0;
            } else if is(b"refid") {
                *end = st + 5;
                res.d = f64::from(c.tid);
                return 0;
            }
        }
        b's' => {
            if is(b"seq") {
                *end = st + 3;
                let so = b.seq_offset();
                let n = c.l_qseq.max(0) as usize;
                let s: Vec<u8> = (0..n)
                    .map(|i| {
                        let x = b.data[so + i / 2];
                        let nib = if i % 2 == 0 { x >> 4 } else { x & 0xf };
                        SEQ_NT16_STR[usize::from(nib)]
                    })
                    .collect();
                res.set_str(&s);
                res.is_str = true;
                return 0;
            } else if is(b"sclen") {
                let cg = cig();
                let n = cg.len() as i64;
                let op = |i: i64| cg[i as usize] & 0xf;
                let len = |i: i64| cg[i as usize] >> 4;
                let mut sclen: u32 = 0;
                let mut left = 0i64;
                if n > 0 && op(0) == BAM_CSOFT_CLIP {
                    left = 0;
                    sclen = sclen.wrapping_add(len(0));
                } else if n > 1 && op(0) == BAM_CHARD_CLIP && op(1) == BAM_CSOFT_CLIP {
                    left = 1;
                    sclen = sclen.wrapping_add(len(1));
                }
                if n - 1 > left && op(n - 1) == BAM_CSOFT_CLIP {
                    sclen = sclen.wrapping_add(len(n - 1));
                } else if n - 2 > left && op(n - 1) == BAM_CHARD_CLIP && op(n - 2) == BAM_CSOFT_CLIP
                {
                    sclen = sclen.wrapping_add(len(n - 2));
                }
                *end = st + 5;
                res.d = f64::from(sclen as i32);
                return 0;
            }
        }
        b't' if is(b"tlen") => {
            *end = st + 4;
            res.d = c.isize as f64;
            return 0;
        }
        b'[' if at(st + 1) != 0 && at(st + 2) != 0 && at(st + 3) == b']' => {
            *end = st + 4;
            let tag = [at(st + 1), at(st + 2)];
            // bam_aux_get: a corrupt aux block is logged and reads as "absent"; errno is
            // ENOENT for an absent tag, EINVAL for corrupt aux data
            match b.aux_get_errno(&tag, log) {
                Ok(a) => {
                    // the truth of a tag is its presence, even if 0
                    res.is_true = 1;
                    match b.data[a] {
                        b'Z' | b'H' => {
                            res.is_str = true;
                            let v = &b.data[a + 1..];
                            let v = &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())];
                            res.set_str(v);
                        }
                        b'A' => {
                            res.is_str = true;
                            res.set_str(&b.data[a + 1..a + 2]);
                        }
                        b'i' | b'I' | b's' | b'S' | b'c' | b'C' => {
                            res.is_str = false;
                            res.d = aux2i(&b.data, a) as f64;
                        }
                        b'f' | b'd' => {
                            res.is_str = false;
                            res.d = aux2f(&b.data, a);
                        }
                        t => {
                            let mut m = b"Aux type '".to_vec();
                            m.push(t);
                            m.extend_from_slice(b" not yet supported by filters");
                            log.error("bam_sym_lookup", m);
                            return -1;
                        }
                    }
                    return 0;
                }
                Err(e) => {
                    // absent tags are always false (and strings)
                    miss.set(Some(e));
                    res.is_str = true;
                    if let Some(s) = &mut res.s {
                        s.clear();
                    }
                    res.d = 0.0;
                    res.is_true = 0;
                    return 0;
                }
            }
        }
        _ => {}
    }
    -1
}

/// `sam_passes_filter(h, b, filt)`: 1 accepted, 0 not, -1 on error (logged).
pub fn sam_passes_filter(h: &mut SamHdr, b: &Bam1, filt: &mut HtsFilter, log: &mut Log<'_>) -> i32 {
    sam_passes_filter_errno(h, b, filt, log).0
}

/// [`sam_passes_filter`] and the `errno` the evaluation left (`None`: unchanged).
pub fn sam_passes_filter_errno(
    h: &mut SamHdr,
    b: &Bam1,
    filt: &mut HtsFilter,
    log: &mut Log<'_>,
) -> (i32, Option<crate::log::Errno>) {
    let cell = filt.errno.clone();
    cell.set(None);
    let r = sam_passes_filter_miss(h, b, filt, &cell, log);
    (r, cell.get())
}

/// [`sam_passes_filter`], recording in `miss` whether an aux lookup found nothing (C's
/// `errno` is `ENOENT` after that).
pub fn sam_passes_filter_miss(
    h: &mut SamHdr,
    b: &Bam1,
    filt: &mut HtsFilter,
    miss: &std::cell::Cell<Option<crate::log::Errno>>,
    log: &mut Log<'_>,
) -> i32 {
    let mut res = ExprVal::default();
    let mut f = |buf: &[u8], st: usize, end: &mut usize, r: &mut ExprVal, log: &mut Log<'_>| {
        bam_sym_lookup(h, b, buf, st, end, r, miss, log)
    };
    if filt.eval2(&mut f, &mut res, log) != 0 {
        log.error("sam_passes_filter", "Couldn't process filter expression");
        return -1;
    }
    res.is_true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Evaluate with no symbols: (return code, is_true, d, stderr).
    fn ev(e: &str) -> (i32, i32, f64, String) {
        let mut err = Vec::new();
        let mut log = Log::new(&mut err);
        let mut filt = HtsFilter::new(e.as_bytes());
        let mut res = ExprVal::default();
        let mut f = |_: &[u8], _: usize, _: &mut usize, _: &mut ExprVal, _: &mut Log<'_>| -1;
        let r = filt.eval2(&mut f, &mut res, &mut log);
        (
            r,
            res.is_true,
            res.d,
            String::from_utf8_lossy(&err).into_owned(),
        )
    }

    /// A table worked from hts_expr.c: precedence (bit operators below + and above the
    /// comparisons), integer % and bit ops, three-valued logic with NaN, strings.
    #[test]
    fn expressions_follow_hts_expr() {
        let t = |e: &str| {
            let (r, t, _, _) = ev(e);
            assert_eq!(r, 0, "{e}");
            t
        };
        let d = |e: &str| ev(e).2;
        assert_eq!(d("1+2*3"), 7.0);
        assert_eq!(d("(1+2)*3"), 9.0);
        assert_eq!(d("7%3"), 1.0);
        assert_eq!(d("-7%3"), -1.0);
        assert_eq!(d("6&3"), 2.0);
        assert_eq!(d("6^3"), 5.0);
        assert_eq!(d("6|3"), 7.0);
        assert_eq!(d("1|2&3"), 3.0);
        assert_eq!(d("2+3&6"), 4.0);
        assert_eq!(d("~5"), -6.0);
        assert_eq!(d("!5"), 0.0);
        assert_eq!(d("! ! 5"), 1.0);
        assert_eq!(d("!~5"), 0.0);
        assert_eq!(d("~!5"), -1.0);
        assert_eq!(d("~ ~ -5"), -5.0);
        assert_eq!(d("!!\"a\""), 1.0);
        assert_eq!(d("!!nan"), 0.0);
        assert_eq!(ev("~\"a\"").0, -1);
        assert_eq!(ev("!~\"a\"").0, -1);
        assert_eq!(ev("!~nan").0, 0);
        assert_eq!(t("1 < 2 && 3 > 2"), 1);
        assert_eq!(t("1 == 1 == 1"), 1);
        assert_eq!(t("\"abc\" < \"abd\""), 1);
        assert_eq!(t("\"abc\" == \"abc\""), 1);
        assert_eq!(t("\"a\" == 1"), 0);
        assert_eq!(t("\"a\" != 1"), 1);
        assert_eq!(t("\"\""), 1);
        assert_eq!(t("0"), 0);
        assert_eq!(t("nan"), 0);
        assert_eq!(t("!nan"), 1);
        assert_eq!(t("nan || 1"), 1);
        assert_eq!(t("nan && 1"), 0);
        assert_eq!(t("length(\"abc\") == 3"), 1);
        assert_eq!(d("min(\"bac\")"), 97.0);
        assert_eq!(d("max(\"bac\")"), 99.0);
        assert_eq!(d("avg(\"ab\")"), 97.5);
        assert_eq!(d("pow(2, 10)"), 1024.0);
        assert_eq!(d("sqrt(16)"), 4.0);
        assert_eq!(t("default(nan, 5) == 5"), 1);
        assert_eq!(t("exists(nan)"), 0);
        assert_eq!(t("\"ab\" =~ \"^a\""), 1);
        assert_eq!(t("\"ab\" !~ \"^a\""), 0);
        assert_eq!(d("0x10"), 16.0);
        assert_eq!(d("1.5e1"), 15.0);
        assert_eq!(d("00.25"), 0.25);
        assert_eq!(d("\"a\\tb\" == \"a\tb\""), 1.0);
    }

    #[test]
    fn errors_follow_hts_expr() {
        assert_eq!(ev("(1+2").3, "Missing ')'\n");
        assert_eq!(ev("1 2").3, "Unable to parse expression at 1 2\n");
        assert_eq!(ev("\"a\"+1").0, -1);
        assert_eq!(ev("sqrt(1").3, "Missing ')'\n");
        assert_eq!(
            ev("\"a\" =~ \"[a\"").3,
            "Failed regex: Unmatched [, [^, [:, [., or [=\n"
        );
        assert_eq!(
            ev("\"a\" =~ \"(a)\\\\1\"").3,
            "Failed regex: back-references are not supported in OpaqsRustySamtools\n"
        );
        assert_eq!(
            ev("\"a\" =~ \"a+++++\"").3,
            "Failed regex: Invalid preceding regular expression\n"
        );
        let deep = format!("{}1{}", "(".repeat(101), ")".repeat(101));
        assert_eq!(ev(&deep).3, "[E::expression] Expression depth too high\n");
    }
}
