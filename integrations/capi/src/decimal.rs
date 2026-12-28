//! Arbitrary-precision decimals behind an owned pointer.

use core::ffi::c_char;
use std::panic::{UnwindSafe, catch_unwind};

use numkit::{Context, Decimal, DecimalClassify, MAX_PRECISION, Status};

use crate::{
    abi::{Class, Flagged, NUMKIT_MAX_PRECISION, Order, status_bits},
    bid::{class, compare},
    boundary::{borrow, copy, guard},
};

const _: () = assert!(NUMKIT_MAX_PRECISION as usize == MAX_PRECISION);

/// An immutable decimal of any precision, behind a pointer.
///
/// Each returned pointer (including the value in a result) is non-null.
/// Release it exactly once with `numkit_decimal_free`. A failed
/// operation returns a NaN, which must be released too. Several threads may
/// read one value.
#[derive(Debug)]
pub struct Handle(Decimal);

// Threads may share a value and release it from any of them.
const _: () = {
    const fn shareable<T: Send + Sync>() {}
    shareable::<Handle>();
};

/// Move a value to the heap for the caller.
fn own(x: Decimal) -> *mut Handle {
    Box::into_raw(Box::new(Handle(x)))
}

/// Borrow an operand. Null reads as a quiet NaN.
///
/// # Safety
///
/// `x` must be null or a live pointer from this library, which nothing may
/// release while the result is in use.
unsafe fn operand<'a>(x: *const Handle) -> Option<&'a Decimal> {
    // SAFETY: the caller guarantees that a pointer other than null is live.
    // Values are never modified.
    unsafe { x.as_ref() }.map(|x| &x.0)
}

/// Stands for a missing operand.
static MISSING: Decimal = Decimal::NAN;

/// Replace missing operands and report whether there were any.
fn present<const N: usize>(operands: [Option<&Decimal>; N]) -> ([&Decimal; N], Status) {
    let status = if operands.iter().any(Option::is_none) {
        Status::INVALID_OPERATION
    } else {
        Status::EMPTY
    };
    (operands.map(|x| x.unwrap_or(&MISSING)), status)
}

/// Run an operation in a new context. A precision out of range is reported
/// like a bad rounding mode.
fn calculate<const N: usize, T: Clone + UnwindSafe>(
    nan: T,
    operands: [Option<&Decimal>; N],
    precision: u32,
    mode: i32,
    f: impl FnOnce(&mut Context, [&Decimal; N]) -> T + UnwindSafe,
) -> (T, u32) {
    guard(nan.clone(), mode, move |mode| {
        let context = usize::try_from(precision).map(Context::new);
        let Ok(Ok(context)) = context else {
            return (nan, Status::INVALID_CONTEXT | Status::INVALID_OPERATION);
        };
        let mut cx = context.with_rounding(mode);
        let (operands, missing) = present(operands);
        cx.raise(missing);
        (f(&mut cx, operands), cx.status())
    })
}

/// Define arithmetic with a precision, a rounding mode and flags.
macro_rules! operations {
    ($($(#[$doc:meta])* fn $name:ident($($x:ident),* $(; $n:ident: $ty:ty)?) => |$cx:ident| $body:expr;)*) => {$(
        $(#[$doc])*
        ///
        /// Uses `precision` decimal digits, from 1 to
        /// `NUMKIT_MAX_PRECISION`. The caller owns the result.
        ///
        /// # Safety
        ///
        /// Each operand must be null, which reads as a quiet NaN and raises
        /// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
        /// library that has not been released.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(
            $($x: *const Handle,)*
            $($n: $ty,)?
            precision: u32,
            mode: i32,
        ) -> Flagged<*mut Handle> {
            // SAFETY: the caller upholds the same condition on the operands,
            // which are not used after this call.
            let operands = unsafe { [$(operand($x)),*] };
            let (z, status) = calculate(Decimal::NAN, operands, precision, mode, |$cx, [$($x),*]| $body);
            Flagged { value: own(z), flags: status }
        }
    )*};
}
operations! {
    /// Round `x`.
    fn numkit_decimal_round(x) => |cx| cx.round(x);
    /// Compute `x + y`.
    fn numkit_decimal_add(x, y) => |cx| cx.add(x, y);
    /// Compute `x - y`.
    fn numkit_decimal_sub(x, y) => |cx| cx.sub(x, y);
    /// Compute `x * y`.
    fn numkit_decimal_mul(x, y) => |cx| cx.mul(x, y);
    /// Compute `x / y`.
    fn numkit_decimal_div(x, y) => |cx| cx.div(x, y);
    /// Compute `x * y + z`.
    fn numkit_decimal_fma(x, y, z) => |cx| cx.fma(x, y, z);
    /// Compute the square root of `x`.
    fn numkit_decimal_sqrt(x) => |cx| cx.sqrt_round(x, cx.rounding);
    /// Remainder after division with the quotient truncated toward zero.
    fn numkit_decimal_rem(x, y) => |cx| cx.rem(x, y);
    /// Remainder with quotient rounded to the nearest integer, ties to even.
    fn numkit_decimal_rem_near(x, y) => |cx| cx.rem_near(x, y);
    /// Compute the real nth root of x.
    fn numkit_decimal_nth_root(x; n: u32) => |cx| cx.nth_root(x, n);
    /// Compute the reciprocal of the real nth root of x.
    fn numkit_decimal_recip_nth_root(x; n: u32) => |cx| cx.recip_nth_root(x, n);
    /// Compute (1 + x) raised to the signed integer power n.
    fn numkit_decimal_compound(x; n: i32) => |cx| cx.compound(x, n);
    /// Compute 2^x − 1.
    fn numkit_decimal_exp2m1(x) => |cx| cx.exp2m1(x);
    /// Compute 10^x − 1.
    fn numkit_decimal_exp10m1(x) => |cx| cx.exp10m1(x);
    /// Compute the base-two logarithm of 1 + x.
    fn numkit_decimal_log2p1(x) => |cx| cx.log2p1(x);
    /// Compute the base-ten logarithm of 1 + x.
    fn numkit_decimal_log10p1(x) => |cx| cx.log10p1(x);
    /// Compute the error function.
    fn numkit_decimal_erf(x) => |cx| cx.erf(x);
    /// Compute the complementary error function.
    fn numkit_decimal_erfc(x) => |cx| cx.erfc(x);
    /// Compute the logarithmic derivative of gamma.
    fn numkit_decimal_digamma(x) => |cx| cx.digamma(x);
    /// Compute the real exponential integral Ei(x).
    fn numkit_decimal_ei(x) => |cx| cx.ei(x);
    /// Compute the real part of the dilogarithm on the real axis.
    fn numkit_decimal_dilog(x) => |cx| cx.dilog_real(x);
    /// Compute the Airy function Ai(x).
    fn numkit_decimal_airy_ai(x) => |cx| cx.airy_ai(x);
    /// Compute the Bessel function of the first kind of integer order n.
    fn numkit_decimal_bessel_j(x; n: i32) => |cx| cx.bessel_j(n, x);
    /// Compute the Bessel function of the second kind of integer order n.
    fn numkit_decimal_bessel_y(x; n: i32) => |cx| cx.bessel_y(n, x);
    /// Raise `x` to the power `y`.
    fn numkit_decimal_pow(x, y) => |cx| cx.pow(x, y);
    /// Compute the exponential of `x`.
    fn numkit_decimal_exp(x) => |cx| cx.exp_certified(x);
    /// Compute `exp(x) - 1`.
    fn numkit_decimal_expm1(x) => |cx| cx.exp_m1(x);
    /// Compute the natural logarithm of `x`.
    fn numkit_decimal_log(x) => |cx| cx.ln_certified(x);
    /// Compute the natural logarithm of `1 + x`.
    fn numkit_decimal_log1p(x) => |cx| cx.ln_1p(x);
    /// Compute sin with u units per full turn.
    fn numkit_decimal_sin_u(x; u: u64) => |cx| cx.sin_u(x, u);
    /// Compute cos with u units per full turn.
    fn numkit_decimal_cos_u(x; u: u64) => |cx| cx.cos_u(x, u);
    /// Compute tan with u units per full turn.
    fn numkit_decimal_tan_u(x; u: u64) => |cx| cx.tan_u(x, u);
    /// Compute asin with u units per full turn.
    fn numkit_decimal_asin_u(x; u: u64) => |cx| cx.asin_u(x, u);
    /// Compute acos with u units per full turn.
    fn numkit_decimal_acos_u(x; u: u64) => |cx| cx.acos_u(x, u);
    /// Compute atan with u units per full turn.
    fn numkit_decimal_atan_u(x; u: u64) => |cx| cx.atan_u(x, u);
    /// Compute atan2 with u units per full turn.
    fn numkit_decimal_atan2_u(y, x; u: u64) => |cx| cx.atan2_u(y, x, u);
    /// Compute the sine of `x` radians.
    fn numkit_decimal_sin(x) => |cx| cx.sin(x);
    /// Compute the cosine of `x` radians.
    fn numkit_decimal_cos(x) => |cx| cx.cos(x);
    /// Compute the tangent of `x` radians.
    fn numkit_decimal_tan(x) => |cx| cx.tan(x);
    /// Compute the inverse tangent of `x` in radians.
    fn numkit_decimal_atan(x) => |cx| cx.atan(x);
    /// Compute the angle in radians of the point (x, y).
    fn numkit_decimal_atan2(y, x) => |cx| cx.atan2(y, x);
    /// Compute the hyperbolic sine of `x`.
    fn numkit_decimal_sinh(x) => |cx| cx.sinh(x);
    /// Compute the hyperbolic cosine of `x`.
    fn numkit_decimal_cosh(x) => |cx| cx.cosh(x);
    /// Compute the hyperbolic tangent of `x`.
    fn numkit_decimal_tanh(x) => |cx| cx.tanh(x);
    /// Compute the inverse hyperbolic sine of `x`.
    fn numkit_decimal_asinh(x) => |cx| cx.asinh(x);
    /// Compute the inverse hyperbolic cosine of `x`.
    fn numkit_decimal_acosh(x) => |cx| cx.acosh(x);
    /// Compute the inverse hyperbolic tangent of `x`.
    fn numkit_decimal_atanh(x) => |cx| cx.atanh(x);
    /// Compute the real gamma function at `x`. The noninteger path
    /// supports up to 4096 requested digits.
    fn numkit_decimal_gamma(x) => |cx| cx.gamma(x);
    /// Compute the real Riemann zeta function at `x`. The series supports
    /// up to 128 requested digits and reflection for negative inputs up
    /// to 256. Unsupported inputs return a quiet NaN with `NUMKIT_STATUS_INSUFFICIENT_STORAGE`.
    fn numkit_decimal_zeta(x) => |cx| cx.zeta(x);
    /// Round `x` to the exponent of `y`. A result that needs more digits than
    /// `precision` raises `NUMKIT_STATUS_INVALID_OPERATION` and is a NaN.
    fn numkit_decimal_quantize(x, y) => |cx| cx.quantize_like(x, y);
}

/// Logarithm of the magnitude of gamma, with a separate sign.
#[repr(C)]
#[derive(Debug)]
pub struct LogGamma {
    /// Caller-owned logarithm, released with `numkit_decimal_free`.
    pub value: *mut Handle,
    /// Sign of Γ(x), +1 or −1, or zero for a NaN result.
    pub sign: i32,
    /// Status bits for this call.
    pub flags: u32,
}

/// Compute ln|Γ(x)| and the sign of Γ(x). The caller owns the returned
/// decimal. The operation supports up to 4096 requested digits.
///
/// # Safety
///
/// `x` must be null, which reads as a quiet NaN and raises
/// `NUMKIT_STATUS_INVALID_OPERATION`, or a live pointer from this library.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_log_gamma(
    x: *const Handle,
    precision: u32,
    mode: i32,
) -> LogGamma {
    // SAFETY: the caller keeps any non-null operand live during the call.
    let operands = [unsafe { operand(x) }];
    let ((value, sign), flags) =
        calculate((Decimal::NAN, 0), operands, precision, mode, |cx, [x]| {
            cx.log_gamma(x)
        });
    LogGamma {
        value: own(value),
        sign: i32::from(sign),
        flags,
    }
}

/// Read `len` bytes such as `-1.50` or `1E+3`, keeping every digit. No
/// terminator is needed and none may be counted. Malformed text and adjusted
/// exponents beyond the range give a quiet NaN with
/// `NUMKIT_STATUS_CONVERSION_SYNTAX` and `NUMKIT_STATUS_INVALID_OPERATION`.
/// The locale has no effect. The caller owns the result.
///
/// # Safety
///
/// `text` must be null, which reads as empty text, or point to `len` readable
/// bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_parse(
    text: *const c_char,
    len: usize,
) -> Flagged<*mut Handle> {
    // SAFETY: the caller upholds the same condition on the text, which is not
    // used after this call.
    let text = unsafe { borrow(text, len) };
    // Parsing does not round, so any valid mode will do.
    let (z, status) = guard(Decimal::NAN, 0, |_| {
        match text.and_then(|text| text.parse().ok()) {
            Some(x) => (x, Status::EMPTY),
            None => (
                Decimal::NAN,
                Status::CONVERSION_SYNTAX | Status::INVALID_OPERATION,
            ),
        }
    });
    Flagged {
        value: own(z),
        flags: status,
    }
}

/// Copy a value. The caller owns the result.
///
/// # Safety
///
/// `x` must be null, which reads as a quiet NaN, or a pointer from this
/// library that has not been released.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_clone(x: *const Handle) -> *mut Handle {
    // SAFETY: the caller upholds the same condition on the operand.
    own(unsafe { operand(x) }.unwrap_or(&MISSING).clone())
}

/// Release a value.
///
/// # Safety
///
/// `x` must be null, which does nothing, or a pointer from this library that
/// has not been released. Nothing may use it afterwards.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_free(x: *mut Handle) {
    if !x.is_null() {
        // SAFETY: every pointer from this library comes from Box::into_raw,
        // and the caller gives up this one.
        drop(unsafe { Box::from_raw(x) });
    }
}

/// Write `x` as text with a terminating zero byte. Returns the length without
/// the terminator. If the length is not less than `size` the text does not
/// fit and `buf` receives an empty string, never part of a number. The text
/// has no maximum length.
///
/// # Safety
///
/// `x` must be null, which reads as a quiet NaN, or a pointer from this
/// library that has not been released. `buf` must be null, which only queries
/// the length, or have room for `size` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_format(
    x: *const Handle,
    buf: *mut c_char,
    size: usize,
) -> usize {
    // SAFETY: the caller upholds the same condition on the operand, which is
    // not used after this call.
    let x = unsafe { operand(x) }.unwrap_or(&MISSING);
    let text = catch_unwind(|| x.to_string()).unwrap_or_default();
    // SAFETY: the caller upholds the same condition on the buffer. The text is
    // a new allocation, so the two cannot overlap.
    unsafe { copy(text.as_bytes(), buf, size) }
}

/// Define both numerical comparisons.
macro_rules! comparisons {
    ($($(#[$doc:meta])* fn $name:ident => $signaling:literal;)*) => {$(
        $(#[$doc])*
        ///
        /// # Safety
        ///
        /// Each operand must be null, which reads as a quiet NaN and raises
        /// `NUMKIT_STATUS_INVALID_OPERATION`, or be a pointer from this
        /// library that has not been released.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(
            x: *const Handle,
            y: *const Handle,
        ) -> Flagged<Order> {
            // SAFETY: the caller upholds the same condition on the operands,
            // which are not used after this call.
            let ([x, y], missing) = present(unsafe { [operand(x), operand(y)] });
            let mut result = compare(x, y, $signaling);
            result.flags |= status_bits(missing);
            result
        }
    )*};
}
comparisons! {
    /// Compare numerical values. Raises
    /// `NUMKIT_STATUS_INVALID_OPERATION` for a signaling NaN only.
    fn numkit_decimal_compare => false;
    /// Compare numerical values. Raises
    /// `NUMKIT_STATUS_INVALID_OPERATION` for every NaN.
    fn numkit_decimal_compare_signaling => true;
}

/// Compare representations by the order of `numkit_bid64_total_order`.
///
/// # Safety
///
/// Each operand must be null, which reads as a quiet NaN, or a pointer from
/// this library that has not been released.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_total_order(x: *const Handle, y: *const Handle) -> Order {
    // SAFETY: the caller upholds the same condition on the operands, which
    // are not used after this call.
    let ([x, y], _) = present(unsafe { [operand(x), operand(y)] });
    x.total_cmp(y).into()
}

/// Classify a value. No value of this type is subnormal.
///
/// # Safety
///
/// `x` must be null, which reads as a quiet NaN, or a pointer from this
/// library that has not been released.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_class(x: *const Handle) -> Class {
    // SAFETY: the caller upholds the same condition on the operand, which is
    // not used after this call.
    class(unsafe { operand(x) }.unwrap_or(&MISSING), false)
}

/// Whether the sign bit is set, including on zeros and NaNs.
///
/// # Safety
///
/// `x` must be null, which reads as a quiet NaN, or a pointer from this
/// library that has not been released.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_decimal_is_negative(x: *const Handle) -> bool {
    // SAFETY: the caller upholds the same condition on the operand, which is
    // not used after this call.
    unsafe { operand(x) }.is_some_and(DecimalClassify::is_sign_negative)
}
