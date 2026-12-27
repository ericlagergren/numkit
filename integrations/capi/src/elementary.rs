//! Elementary functions on the BID words.

use numkit::{Bid32, Bid64, Bid128};

use crate::{
    abi::{Word32, Word64, Word128},
    bid::rounded,
    boundary::{guard, raise, store},
};

rounded! {
    /// Compute the real cube root of `x`.
    fn cbrt_round(x) as numkit_bid32_cbrt, numkit_bid64_cbrt, numkit_bid128_cbrt;
    /// Compute `e^x`.
    fn exp_round(x) as numkit_bid32_exp, numkit_bid64_exp, numkit_bid128_exp;
    /// Compute `2^x`.
    fn exp2_round(x) as numkit_bid32_exp2, numkit_bid64_exp2, numkit_bid128_exp2;
    /// Compute `e^x - 1` without cancellation near zero.
    fn exp_m1_round(x) as numkit_bid32_expm1, numkit_bid64_expm1, numkit_bid128_expm1;
    /// Compute the natural logarithm of `x`.
    fn ln_round(x) as numkit_bid32_log, numkit_bid64_log, numkit_bid128_log;
    /// Compute the natural logarithm of `1 + x`.
    fn ln_1p_round(x) as numkit_bid32_log1p, numkit_bid64_log1p, numkit_bid128_log1p;
    /// Compute the base-two logarithm of `x`.
    fn log2_round(x) as numkit_bid32_log2, numkit_bid64_log2, numkit_bid128_log2;
    /// Compute the base-ten logarithm of `x`.
    fn log10_round(x) as numkit_bid32_log10, numkit_bid64_log10, numkit_bid128_log10;
    /// Compute the logarithm of `x` to the base `y`, which must be positive,
    /// finite and other than one.
    fn log_base_round(x, y) as numkit_bid32_log_base, numkit_bid64_log_base, numkit_bid128_log_base;
    /// Compute `x^y` as defined by General Decimal Arithmetic. A negative
    /// base needs an integral exponent.
    fn pow_round(x, y) as numkit_bid32_pow, numkit_bid64_pow, numkit_bid128_pow;
    /// Compute `e^(y ln x)`, the IEEE 754 `powr`. Negative bases, `0^0`,
    /// `inf^0` and `1^inf` are invalid.
    fn powr_round(x, y) as numkit_bid32_powr, numkit_bid64_powr, numkit_bid128_powr;
    /// Compute the sine of `x` radians.
    fn sin_round(x) as numkit_bid32_sin, numkit_bid64_sin, numkit_bid128_sin;
    /// Compute the cosine of `x` radians.
    fn cos_round(x) as numkit_bid32_cos, numkit_bid64_cos, numkit_bid128_cos;
    /// Compute the tangent of `x` radians.
    fn tan_round(x) as numkit_bid32_tan, numkit_bid64_tan, numkit_bid128_tan;
    /// Compute the sine of `x` half turns, `sin(pi x)`.
    fn sin_pi_round(x) as numkit_bid32_sinpi, numkit_bid64_sinpi, numkit_bid128_sinpi;
    /// Compute the cosine of `x` half turns, `cos(pi x)`.
    fn cos_pi_round(x) as numkit_bid32_cospi, numkit_bid64_cospi, numkit_bid128_cospi;
    /// Compute the inverse sine of `x` in radians.
    fn asin_round(x) as numkit_bid32_asin, numkit_bid64_asin, numkit_bid128_asin;
    /// Compute the inverse cosine of `x` in radians.
    fn acos_round(x) as numkit_bid32_acos, numkit_bid64_acos, numkit_bid128_acos;
    /// Compute the inverse tangent of `x` in radians.
    fn atan_round(x) as numkit_bid32_atan, numkit_bid64_atan, numkit_bid128_atan;
    /// Compute the angle in radians of the point with ordinate `y` and
    /// abscissa `x`. The arguments have the order of `atan2` in C.
    fn atan2_round(y, x) as numkit_bid32_atan2, numkit_bid64_atan2, numkit_bid128_atan2;
    /// Compute the hyperbolic sine of `x`.
    fn sinh_round(x) as numkit_bid32_sinh, numkit_bid64_sinh, numkit_bid128_sinh;
    /// Compute the hyperbolic cosine of `x`.
    fn cosh_round(x) as numkit_bid32_cosh, numkit_bid64_cosh, numkit_bid128_cosh;
    /// Compute the hyperbolic tangent of `x`.
    fn tanh_round(x) as numkit_bid32_tanh, numkit_bid64_tanh, numkit_bid128_tanh;
    /// Compute the inverse hyperbolic sine of `x`.
    fn asinh_round(x) as numkit_bid32_asinh, numkit_bid64_asinh, numkit_bid128_asinh;
    /// Compute the inverse hyperbolic cosine of `x`.
    fn acosh_round(x) as numkit_bid32_acosh, numkit_bid64_acosh, numkit_bid128_acosh;
    /// Compute the inverse hyperbolic tangent of `x`.
    fn atanh_round(x) as numkit_bid32_atanh, numkit_bid64_atanh, numkit_bid128_atanh;
}

/// Define the function with two results.
macro_rules! sin_cos {
    ($($name:ident, $word:ident, $bid:ident;)*) => {$(
        /// Compute the sine and the cosine of `x` radians together.
        /// `flags` receives the conditions of both.
        ///
        /// # Safety
        ///
        /// `sin` and `cos` must each be null, which skips that result, or
        /// point to a writable value. `flags` must be null or point to an
        /// initialized `uint32_t`.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(
            x: $word,
            mode: i32,
            sin: *mut $word,
            cos: *mut $word,
            flags: *mut u32,
        ) {
            let nan = ($bid::NAN, $bid::NAN);
            let ((s, c), status) = guard(nan, mode, |mode| {
                let ((s, first), (c, second)) = $bid::from(x).sin_cos_round(mode);
                ((s, c), first | second)
            });
            // SAFETY: the caller upholds the same conditions on the pointers.
            unsafe {
                store(sin, s.into());
                store(cos, c.into());
                raise(flags, status);
            }
        }
    )*};
}
sin_cos! {
    numkit_bid32_sincos, Word32, Bid32;
    numkit_bid64_sincos, Word64, Bid64;
    numkit_bid128_sincos, Word128, Bid128;
}
