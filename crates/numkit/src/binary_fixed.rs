//! Binary fixed point in one signed or unsigned 64-bit or 128-bit word.
//!
//! A raw integer `n` represents `n / 2^F` for `F` from zero through the
//! word width. Choose [`Q64`] or [`Q128`] for signed values and [`UQ64`]
//! or [`UQ128`] for unsigned values. Arithmetic
//! checks the raw range after rounding. [`Rounding::ZeroFiveUp`] uses
//! the last binary digit and rounds inexact results to an odd raw integer.
//!
//! ```
//! use numkit::{ConversionError, Rational128, Rounding, binary_fixed::Q64};
//!
//! let gain = Q64::<8>::from_raw(384); // 1.5
//! let sample = Q64::<8>::from_raw(-64); // −0.25
//! let product = gain.checked_mul(sample, Rounding::HalfEven)?;
//! assert_eq!(product.rescale_exact::<3>()?.raw(), -3);
//! assert_eq!(Rational128::from(product), Rational128::new(-3, 8)?);
//! # Ok::<(), ConversionError>(())
//! ```
//!
//! Convert directly from a bounded decimal with `to_q64_round`,
//! `to_uq64_round`, `to_q128_round` or `to_uq128_round`. The reverse
//! conversion uses the destination's rounding.
//!
//! ```
//! use numkit::{Fixed64, Rounding, Status};
//! let tenth = Fixed64::<1>::from_raw(1);
//! let (q, flags) = tenth.to_q64_round::<8>(Rounding::HalfEven)?;
//! assert_eq!(q.raw(), 26);
//! assert!(flags.contains(Status::INEXACT));
//! let (x, _) = Fixed64::<7>::from_q64_round(q, Rounding::HalfEven)?;
//! assert_eq!(x.raw(), 1015625);
//! # Ok::<(), numkit::ConversionError>(())
//! ```

mod decimal;
mod decimal128;
mod wide;
pub use wide::{Q128, UQ128};

use crate::{
    ConversionError, Rational128, Rounding, Status,
    limbs::{divide, pair, unpair},
    midpoint::compare_half,
};

/// A fractional width supported by a 64-bit word. Generic functions
/// over `F` need the bound `where (): FractionalBits<F>`.
///
/// ```compile_fail
/// use numkit::binary_fixed::UQ64;
/// let _ = UQ64::<65>::ZERO;
/// ```
pub trait FractionalBits<const F: u8> {}

/// A fractional width supported by a 128-bit word. Generic functions
/// over `F` need the bound `where (): FractionalBits128<F>`.
///
/// ```compile_fail
/// use numkit::binary_fixed::Q128;
/// let _ = Q128::<129>::ZERO;
/// ```
pub trait FractionalBits128<const F: u8> {}

/// Restrict the type parameter itself so every shift fits a wide word.
macro_rules! widths {
    ($($f:literal),*) => { $(
        impl FractionalBits<$f> for () {}
        impl FractionalBits128<$f> for () {}
    )* };
}
widths!(
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25,
    26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49,
    50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64
);

/// Only the wider formats admit fractional widths above 64.
macro_rules! wide_widths {
    ($($f:literal),*) => { $(impl FractionalBits128<$f> for () {})* };
}
wide_widths!(
    65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88,
    89, 90, 91, 92, 93, 94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109,
    110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120, 121, 122, 123, 124, 125, 126, 127, 128
);

/// Signed binary fixed point. At `F = 64` the range is `[-1/2, 1/2)`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[must_use]
pub struct Q64<const F: u8>(i64)
where
    (): FractionalBits<F>;

/// Unsigned binary fixed point. At `F = 64` the range is `[0, 1)`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[must_use]
pub struct UQ64<const F: u8>(u64)
where
    (): FractionalBits<F>;

/// Divide `n * 2^f` by `d` for a rational input. The scaled numerator
/// can use all 256 bits. The wide divider normalizes the remainder and divisor
/// by the same factor, preserving the fraction needed for rounding.
const fn scaled_parts(n: u128, d: u128, f: u8) -> Option<(u128, u128, u128)> {
    let lo = if f == 128 { 0 } else { n << f };
    let hi = if f == 0 { 0 } else { n >> (128 - f) };
    if hi == 0 {
        return Some((lo / d, lo % d, d));
    }
    if hi >= d {
        return None; // Quotient needs at least 129 bits.
    }
    let v = divide::<2>((unpair(lo), unpair(hi)), unpair(d));
    Some((pair(v.quotient), pair(v.rem), pair(v.divisor)))
}

/// Share the magnitude arithmetic while retaining native raw types.
macro_rules! binary_fixed {
    ($name:ident, $word:ty) => {
        impl<const F: u8> $name<F>
        where
            (): FractionalBits<F>,
        {
            /// Number of bits to the right of the binary point.
            pub const FRAC_BITS: u8 = F;
            /// Least representable value.
            pub const MIN: Self = Self(<$word>::MIN);
            /// Greatest representable value.
            pub const MAX: Self = Self(<$word>::MAX);
            /// Additive identity.
            pub const ZERO: Self = Self(0);

            /// Interpret the word in units of `2^(-F)`.
            pub const fn from_raw(raw: $word) -> Self {
                Self(raw)
            }

            /// Return the stored word.
            pub const fn raw(self) -> $word {
                self.0
            }

            /// Check the full signed or unsigned word range.
            const fn narrow(n: i128) -> Result<Self, ConversionError> {
                if n < <$word>::MIN as i128 || n > <$word>::MAX as i128 {
                    Err(ConversionError::Range)
                } else {
                    Ok(Self(n as $word))
                }
            }

            /// Round the raw magnitude and apply the sign before narrowing.
            const fn rounded(
                q: u128,
                r: u128,
                d: u128,
                negative: bool,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                if q > u64::MAX as u128 {
                    return Err(ConversionError::Range);
                }
                let inc = r != 0 && mode.increment(negative, (q & 1) as u8, compare_half(r, d));
                let m = q as i128 + inc as i128;
                Self::narrow(if negative { -m } else { m })
            }

            /// Exact addition.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow.
            pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
                Self::narrow(self.0 as i128 + rhs.0 as i128)
            }

            /// Exact subtraction.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow or unsigned underflow.
            pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
                Self::narrow(self.0 as i128 - rhs.0 as i128)
            }

            /// Multiply at full width and round once to `F` fractional bits.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the rounded product overflows.
            pub const fn checked_mul(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let (a, b) = (self.0 as i128, rhs.0 as i128);
                let n = a.unsigned_abs() * b.unsigned_abs();
                let d = 1u128 << F;
                Self::rounded(n >> F, n & (d - 1), d, (a < 0) != (b < 0), mode)
            }

            /// Divide and round once to `F` fractional bits.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor or
            /// [`ConversionError::Range`] if the rounded quotient overflows.
            pub const fn checked_div(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let (a, b) = (self.0 as i128, rhs.0 as i128);
                if b == 0 {
                    return Err(ConversionError::DivisionByZero);
                }
                let (n, d) = (a.unsigned_abs() << F, b.unsigned_abs());
                Self::rounded(n / d, n % d, d, (a < 0) != (b < 0), mode)
            }

            /// Change the fractional width, rounding once in the output format.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the output overflows.
            pub const fn checked_rescale<const OUT: u8>(
                self,
                mode: Rounding,
            ) -> Result<$name<OUT>, ConversionError>
            where
                (): FractionalBits<OUT>,
            {
                let a = self.0 as i128;
                let n = a.unsigned_abs() << OUT;
                let d = 1u128 << F;
                $name::<OUT>::rounded(n >> F, n & (d - 1), d, a < 0, mode)
            }

            /// Change fractional width without losing any set bits.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Inexact`] for a discarded fraction or
            /// [`ConversionError::Range`] on overflow.
            pub const fn rescale_exact<const OUT: u8>(self) -> Result<$name<OUT>, ConversionError>
            where
                (): FractionalBits<OUT>,
            {
                if OUT < F && self.0.trailing_zeros() < (F - OUT) as u32 {
                    return Err(ConversionError::Inexact);
                }
                self.checked_rescale(Rounding::Down)
            }

            /// Round a fraction once and return [`Status::ROUNDED`] and
            /// [`Status::INEXACT`] together if the value changed.
            /// A negative input rounded to zero fits an unsigned destination.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the rounded value does not fit.
            pub const fn from_rational_round(
                x: Rational128,
                mode: Rounding,
            ) -> Result<(Self, Status), ConversionError> {
                let (n, d) = x.into_parts();
                let Some((q, r, divisor)) = scaled_parts(n.unsigned_abs(), d, F) else {
                    return Err(ConversionError::Range);
                };
                let status = if r == 0 {
                    Status::EMPTY
                } else {
                    Status(Status::ROUNDED.0 | Status::INEXACT.0)
                };
                match Self::rounded(q, r, divisor, n < 0, mode) {
                    Ok(v) => Ok((v, status)),
                    Err(e) => Err(e),
                }
            }

            /// Convert an exactly representable fraction.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the nearest-even result
            /// overflows or [`ConversionError::Inexact`] if rounding was needed.
            pub const fn from_rational_exact(x: Rational128) -> Result<Self, ConversionError> {
                match Self::from_rational_round(x, Rounding::HalfEven) {
                    Ok((v, s)) if s.is_empty() => Ok(v),
                    Ok(_) => Err(ConversionError::Inexact),
                    Err(e) => Err(e),
                }
            }
        }

        impl<const F: u8> From<$name<F>> for Rational128
        where
            (): FractionalBits<F>,
        {
            fn from(value: $name<F>) -> Self {
                // Both 64-bit integers and the positive denominator fit.
                crate::operators::check(Self::new(value.0 as i128, 1u128 << F))
            }
        }

        impl<const F: u8> TryFrom<Rational128> for $name<F>
        where
            (): FractionalBits<F>,
        {
            type Error = ConversionError;

            fn try_from(value: Rational128) -> Result<Self, Self::Error> {
                Self::from_rational_exact(value)
            }
        }
    };
}

binary_fixed!(Q64, i64);
binary_fixed!(UQ64, u64);

impl<const F: u8> Q64<F>
where
    (): FractionalBits<F>,
{
    /// Negate a signed value.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for [`Self::MIN`].
    pub const fn checked_neg(self) -> Result<Self, ConversionError> {
        Self::narrow(-(self.0 as i128))
    }
}
