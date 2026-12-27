//! Fixed-point decimals with a scale chosen at run time.

use core::ffi::c_char;

use numkit::{ConversionError, Rounding, Scaled128};

use crate::{
    abi::{Error, Order, Scaled, rounding},
    boundary::{borrow, deliver, format},
};

/// Run an operation that rounds after checking its mode.
fn rounded(
    mode: i32,
    f: impl FnOnce(Rounding) -> Result<Scaled128, ConversionError>,
) -> Result<Scaled128, Error> {
    Ok(f(rounding(mode).ok_or(Error::InvalidRounding)?)?)
}

/// Define functions that return a value or an error. The arguments with a
/// type are passed through and the others are decimals.
macro_rules! operations {
    ($($(#[$doc:meta])* fn $name:ident($($x:ident),*; $($arg:ident: $ty:ty),*) => $body:expr;)*) => {$(
        $(#[$doc])*
        ///
        /// # Safety
        ///
        /// `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
        /// point to a writable value.
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name($($x: Scaled,)* $($arg: $ty,)* out: *mut Scaled) -> Error {
            $(let $x = Scaled128::from($x);)*
            // SAFETY: the caller upholds the same condition on the pointer.
            unsafe { deliver(out, move || $body) }
        }
    )*};
}

operations! {
    /// Compute `x + y` exactly at the finer scale. Trailing zeros are dropped
    /// only if the coefficient would not fit.
    fn numkit_scaled128_add(x, y;) => x.checked_add(y);
    /// Compute `x - y` exactly at the finer scale. Trailing zeros are dropped
    /// only if the coefficient would not fit.
    fn numkit_scaled128_sub(x, y;) => x.checked_sub(y);
    /// Compute `x * y` at the sum of the scales, rounding only if the
    /// coefficient would not fit.
    fn numkit_scaled128_mul(x, y; mode: i32) => rounded(mode, |mode| x.checked_mul(y, mode));
    /// Compute `x * y`, or return `NUMKIT_ERROR_INEXACT`.
    fn numkit_scaled128_mul_exact(x, y;) => x.checked_mul_exact(y);
    /// Compute `x / y` with as many digits as fit if the quotient is inexact.
    fn numkit_scaled128_div(x, y; mode: i32) => rounded(mode, |mode| x.checked_div(y, mode));
    /// Compute `x / y` rounded once to `scale` decimal places.
    fn numkit_scaled128_div_to(x, y; scale: i32, mode: i32) =>
        rounded(mode, |mode| x.checked_div_to(y, scale, mode));
    /// Compute `x / y`, or return `NUMKIT_ERROR_INEXACT`.
    fn numkit_scaled128_div_exact(x, y;) => x.checked_div_exact(y);
    /// Compute `x * y / z` rounded once to `scale` decimal places. The
    /// product need not fit.
    fn numkit_scaled128_mul_div_to(x, y, z; scale: i32, mode: i32) =>
        rounded(mode, |mode| x.checked_mul_div_to(y, z, scale, mode));
    /// Compute the exact remainder of `x / y` with the sign of `x`.
    fn numkit_scaled128_rem(x, y;) => x.checked_rem(y);
    /// Negate `x`.
    fn numkit_scaled128_neg(x;) => x.checked_neg();
    /// Round `x` to `scale` decimal places.
    fn numkit_scaled128_rescale(x; scale: i32, mode: i32) =>
        rounded(mode, |mode| x.rescale(scale, mode));
    /// Change the scale of `x`, or return `NUMKIT_ERROR_INEXACT` if that
    /// would discard a nonzero digit.
    fn numkit_scaled128_rescale_exact(x; scale: i32) => x.rescale_exact(scale);
}

/// Construct `coefficient * 10^(-scale)`. Fill in the members of the struct
/// for a wider coefficient.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_scaled128_new(coefficient: i64, scale: i32) -> Scaled {
    Scaled128::new(coefficient.into(), scale).into()
}

/// Compare numerical values. Returns a `numkit_order` value other than
/// `NUMKIT_ORDER_UNORDERED`.
#[unsafe(no_mangle)]
pub extern "C" fn numkit_scaled128_compare(x: Scaled, y: Scaled) -> Order {
    Scaled128::from(x).cmp(&y.into()).into()
}

/// Read `len` bytes such as `-1.50` or `1E+3`, rounding only if the
/// coefficient would not fit. No terminator is needed and none may be
/// counted. The locale has no effect.
///
/// # Safety
///
/// `text` must be null, which reads as empty text, or point to `len` readable
/// bytes. `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
/// point to a writable value.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_scaled128_parse(
    text: *const c_char,
    len: usize,
    mode: i32,
    out: *mut Scaled,
) -> Error {
    // SAFETY: the caller upholds the same condition on the text, which is not
    // used after this call.
    let text = unsafe { borrow(text, len) };
    let parse = move || {
        let text = text.ok_or(Error::Invalid)?;
        rounded(mode, |mode| Scaled128::parse_round(text, mode))
    };
    // SAFETY: the caller upholds the same condition on the pointer.
    unsafe { deliver(out, parse) }
}

/// Read `len` bytes such as `-1.50` or `1E+3`, or return
/// `NUMKIT_ERROR_INEXACT` if the digits do not fit. No terminator is needed
/// and none may be counted. The locale has no effect.
///
/// # Safety
///
/// `text` must be null, which reads as empty text, or point to `len` readable
/// bytes. `out` must be null, which returns `NUMKIT_ERROR_NULL_POINTER`, or
/// point to a writable value.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_scaled128_parse_exact(
    text: *const c_char,
    len: usize,
    out: *mut Scaled,
) -> Error {
    // SAFETY: the caller upholds the same condition on the text, which is not
    // used after this call.
    let text = unsafe { borrow(text, len) };
    let parse = move || Scaled128::parse_exact(text.ok_or(ConversionError::Invalid)?);
    // SAFETY: the caller upholds the same condition on the pointer.
    unsafe { deliver(out, parse) }
}

/// Write `x` as text with a terminating zero byte. Returns the length without
/// the terminator. If the length is not less than `size` the text does not
/// fit and `buf` receives an empty string, never part of a number. The text
/// preserves the scale.
///
/// # Safety
///
/// `buf` must be null, which only queries the length, or have room for `size`
/// bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn numkit_scaled128_format(
    x: Scaled,
    buf: *mut c_char,
    size: usize,
) -> usize {
    // SAFETY: the caller upholds the same condition on the buffer.
    unsafe { format(Scaled128::from(x), buf, size) }
}
