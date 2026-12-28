//! Opt-in saturation for fixed-point expressions.

use core::fmt;

use super::{
    DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision,
};
use crate::{
    ConversionError, Rounding,
    operators::{negate, operators},
};

/// Use saturating arithmetic on a signed fixed-point decimal.
///
/// Wrap a [`Fixed32`], [`Fixed64`], [`Fixed96`], [`Fixed128`], [`Fixed256`],
/// [`Numeric`] or [`DotNetDecimal`]. The operators `+`, `-`, `*`, unary
/// `-` and their assignment forms clamp each result separately. Products
/// round to nearest with ties to even. Fixed scales stay unchanged.
/// [`DotNetDecimal`] can reduce its scale before reaching a limit.
///
/// Use `mul_add` for one final rounding and saturation. Division stays
/// fallible through `try_div` and `try_div_round`, including for 0/0.
///
/// ```
/// use numkit::{ConversionError, Numeric, Rounding, Saturating};
///
/// type Amount = Numeric<3, 1>;
/// let a = Saturating(Amount::from_i128(500)?); // 50.0
/// let b = Saturating(Amount::from_i128(20)?);  // 2.0
/// let c = Saturating(Amount::from_i128(-10)?); // −1.0
/// assert_eq!((a * b + c).to_string(), "98.9"); // product capped at 99.9
/// assert_eq!(a.mul_add(b, c, Rounding::HalfEven).to_string(), "99.0");
/// assert_eq!(a.try_div(Saturating(Amount::ZERO)), Err(ConversionError::DivisionByZero));
/// # Ok::<(), ConversionError>(())
/// ```
///
/// This wrapper is separate from [`core::num::Saturating`] for integers.
/// It provides no `/` operator.
///
/// ```compile_fail,E0369
/// use numkit::{Fixed64, Saturating};
/// let x = Saturating(Fixed64::<0>::from_raw(4));
/// let _ = x / x;
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(transparent)]
pub struct Saturating<T>(pub T);

impl<T: fmt::Display> fmt::Display for Saturating<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

/// Reuse the concrete saturation methods. A generic range error does
/// not say which endpoint to use, or if changing the scale could help.
macro_rules! arithmetic {
    ([$($g:tt)*] $t:ty, [$($w:tt)*]; $mul:ident, $div:ident, $abs:ident) => {
        operators! {
            [$($g)*] Saturating<$t>, [$($w)*];
            + |a,b| Saturating(a.0.saturating_add(b.0));
            - |a,b| Saturating(a.0.saturating_sub(b.0));
            * |a,b| a.mul_round(*b, Rounding::HalfEven);
        }

        impl<$($g)*> Saturating<$t> $($w)* {
            /// Absolute value, clamping an asymmetric minimum to the maximum.
            pub const fn abs(self) -> Self {
                Self(self.0.$abs())
            }

            /// Round the full product once, then clamp on overflow.
            pub const fn mul_round(self, rhs: Self, mode: Rounding) -> Self {
                Self(self.0.$mul(rhs.0,mode))
            }

            /// Round and clamp only the result of `self * rhs + add`.
            pub const fn mul_add(self, rhs: Self, add: Self, mode: Rounding) -> Self {
                Self(self.0.saturating_mul_add(rhs.0,add.0,mode))
            }

            /// Divide with ties to even and clamp on overflow.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor.
            pub const fn try_div(self, rhs: Self) -> Result<Self,ConversionError> {
                self.try_div_round(rhs,Rounding::HalfEven)
            }

            /// Round a quotient once and clamp on overflow.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor.
            pub const fn try_div_round(self, rhs: Self, mode: Rounding) -> Result<Self,ConversionError> {
                match self.0.$div(rhs.0,mode) {
                    Ok(value) => Ok(Self(value)),
                    Err(error) => Err(error),
                }
            }
        }
    };
}

/// Only the signed fixed coefficients can overflow on negation.
macro_rules! fixed {
    ($($g:tt $t:ty, $w:tt;)+) => {$(
        arithmetic!($g $t, $w; saturating_mul, saturating_div, saturating_abs);
        negate!($g Saturating<$t>, $w; |x| Saturating(x.0.saturating_neg()));
    )+};
}
fixed! {
    [const S: i16] Fixed32<S>, [];
    [const S: i16] Fixed64<S>, [];
    [const S: i16] Fixed96<S>, [];
    [const S: i16] Fixed128<S>, [];
    [const S: i16] Fixed256<S>, [];
    [const P: i16, const S: i16] Numeric<P, S>, [where (): NumericPrecision<P>];
}

arithmetic!([] DotNetDecimal, []; saturating_mul_round, saturating_div_round, abs);
negate!([] Saturating<DotNetDecimal>, []; |x| Saturating(-x.0));
