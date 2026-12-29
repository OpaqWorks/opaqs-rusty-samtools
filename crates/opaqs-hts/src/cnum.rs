//! C number conversions whose result the C standard leaves open, done as the x86-64
//! machine code of gcc (Linux) and of the mingw/ucrt build of the reference does them.
//!
//! * `(int)x` of a `double` is `cvttsd2si`: truncation toward zero, and the "integer
//!   indefinite" value `INT_MIN` for NaN and for every value outside the range of `int`.
//!   Rust's `as i32` saturates instead (and gives 0 for NaN), so it must not be used where
//!   such a value can occur (`probaln.c`: `(int)(-4.343 * log(1. - max) + .499)` with
//!   `max == 1` is `(int)inf`).
//! * An invalid operation of SSE (`0.0 / 0.0`, `inf - inf`, ...) without a NaN operand gives
//!   the "default NaN", whose sign bit is set: glibc prints it as `-nan`. Rust gives the same
//!   value at run time, but a division folded at compile time gives a positive NaN, so the
//!   divisions that can be `0/0` go through [`c_div`].

/// `(int)x` for a `double`, as x86-64 `cvttsd2si` computes it.
pub fn c_int(x: f64) -> i32 {
    // the range of int after truncation: (-2147483649, 2147483648)
    if x.is_nan() || x >= 2_147_483_648.0 || x <= -2_147_483_649.0 {
        i32::MIN
    } else {
        // in range: truncation toward zero, exactly what `as` does here
        x as i32
    }
}

/// `(int64_t)x` / `(long)x` for a `double` on x86-64 (`cvttsd2si` with a 64-bit target).
pub fn c_i64(x: f64) -> i64 {
    if x.is_nan() || x >= 9_223_372_036_854_775_808.0 || x < -9_223_372_036_854_775_808.0 {
        i64::MIN
    } else {
        x as i64
    }
}

/// The x86 default NaN (sign bit set), what an invalid SSE operation produces.
pub const DEFAULT_NAN: f64 = f64::from_bits(0xfff8_0000_0000_0000);

/// `a / b` in `double` as SSE computes it: a NaN that arises from operands that are not
/// NaN is the default NaN (negative).
pub fn c_div(a: f64, b: f64) -> f64 {
    let r = a / b;
    if r.is_nan() && !a.is_nan() && !b.is_nan() {
        DEFAULT_NAN
    } else {
        r
    }
}

/// `a * b` in `double` as SSE computes it (`0 * inf` is the default NaN).
pub fn c_mul(a: f64, b: f64) -> f64 {
    let r = a * b;
    if r.is_nan() && !a.is_nan() && !b.is_nan() {
        DEFAULT_NAN
    } else {
        r
    }
}

/// C `atoi(s)`: glibc's `(int) strtol(s, NULL, 10)` (leading white space, a sign, decimal
/// digits; 0 when there are none; the `long` result of LP64 cut to `int`, the bits of a
/// value beyond `int` dropped as the conversion does on x86-64).
pub fn atoi(s: &[u8]) -> i32 {
    let (v, _) = crate::record::strtol(s, 10);
    v as i32
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn int_conversion_is_cvttsd2si() {
        assert_eq!(c_int(1.9), 1);
        assert_eq!(c_int(-1.9), -1);
        assert_eq!(c_int(f64::INFINITY), i32::MIN);
        assert_eq!(c_int(f64::NEG_INFINITY), i32::MIN);
        assert_eq!(c_int(f64::NAN), i32::MIN);
        assert_eq!(c_int(2_147_483_647.9), i32::MAX);
        assert_eq!(c_int(2_147_483_648.0), i32::MIN);
        assert_eq!(c_int(-2_147_483_648.9), i32::MIN);
        assert_eq!(c_int(-2_147_483_649.0), i32::MIN);
        assert_eq!(c_i64(f64::NAN), i64::MIN);
        assert_eq!(c_i64(-3.5), -3);
    }

    #[test]
    fn invalid_operations_give_the_negative_default_nan() {
        let zero = std::hint::black_box(0.0);
        assert!(c_div(zero, zero).is_sign_negative());
        assert!(c_div(zero, zero).is_nan());
        assert!(c_mul(zero, f64::INFINITY).is_sign_negative());
        assert_eq!(c_div(1.0, 4.0), 0.25);
        // a NaN operand passes through as it is
        let pos_nan = f64::from_bits(0x7ff8_0000_0000_0000);
        assert!(c_div(pos_nan, 1.0).is_sign_positive());
    }

    #[test]
    fn atoi_is_strtol_cut_to_int() {
        assert_eq!(atoi(b" 42x"), 42);
        assert_eq!(atoi(b"-7"), -7);
        assert_eq!(atoi(b"x"), 0);
        assert_eq!(atoi(b""), 0);
        // strtol saturates at LONG_MAX, the cut keeps the low 32 bits
        assert_eq!(atoi(b"99999999999999999999"), -1);
        assert_eq!(atoi(b"4294967297"), 1);
    }
}
