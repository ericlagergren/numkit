//! Full-width intermediate arithmetic for 128-bit Q formats.

use core::cmp::Ordering;

use super::{FractionalBits, FractionalBits128, Q64, UQ64, scaled_parts};
use crate::{
    ConversionError, Fixed256, Rational256, Rounding, Status, limbs, midpoint::compare_half,
};

/// Signed binary fixed point in 128 bits. At `F = 128` the range is
/// `[-1/2, 1/2)`.
///
/// ```
/// use numkit::{ConversionError, Rational256, Rounding, binary_fixed::Q128};
/// let half = Q128::<96>::from_raw(1 << 95);
/// let quarter = half.checked_mul(half, Rounding::HalfEven)?;
/// assert_eq!(quarter.rescale_exact::<2>()?.raw(), 1);
/// assert_eq!(Q128::try_from(Rational256::from(quarter))?, quarter);
/// # Ok::<(), ConversionError>(())
/// ```
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[must_use]
pub struct Q128<const F: u8>(i128)
where
    (): FractionalBits128<F>;

/// Unsigned binary fixed point in 128 bits. At `F = 128` the range is
/// `[0, 1)`.
#[repr(transparent)]
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[must_use]
pub struct UQ128<const F: u8>(u128)
where
    (): FractionalBits128<F>;

impl<const F: u8> Q128<F>
where
    (): FractionalBits128<F>,
{
    /// Preserve the asymmetric signed endpoint.
    pub(super) const fn magnitude(self) -> (bool, u128) {
        (self.0 < 0, self.0.unsigned_abs())
    }

    /// Restore a sign after rounding a magnitude, including 2^127.
    pub(super) const fn narrow(neg: bool, m: u128) -> Result<Self, ConversionError> {
        if m > i128::MAX as u128 + neg as u128 {
            return Err(ConversionError::Range);
        }
        Ok(Self(if neg {
            m.wrapping_neg() as i128
        } else {
            m as i128
        }))
    }

    /// Negate a signed value.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for [`Self::MIN`].
    pub const fn checked_neg(self) -> Result<Self, ConversionError> {
        match self.0.checked_neg() {
            Some(v) => Ok(Self(v)),
            None => Err(ConversionError::Range),
        }
    }
}

impl<const F: u8> UQ128<F>
where
    (): FractionalBits128<F>,
{
    /// Keep the top bit of an unsigned input.
    pub(super) const fn magnitude(self) -> (bool, u128) {
        (false, self.0)
    }

    /// A negative input can round to unsigned zero.
    pub(super) const fn narrow(neg: bool, m: u128) -> Result<Self, ConversionError> {
        if neg && m != 0 {
            Err(ConversionError::Range)
        } else {
            Ok(Self(m))
        }
    }
}

/// Divide a double word by 2^f. For f = 128 the low word is the
/// remainder and 2^127 is the exact midpoint.
const fn cut(lo: u128, hi: u128, f: u8) -> Option<(u128, bool, Ordering)> {
    if f == 128 {
        let half = if lo < 1 << 127 {
            Ordering::Less
        } else if lo == 1 << 127 {
            Ordering::Equal
        } else {
            Ordering::Greater
        };
        return Some((hi, lo != 0, half));
    }
    let d = 1u128 << f;
    if hi >= d {
        return None;
    }
    let q = if f == 0 {
        lo
    } else {
        (hi << (128 - f)) | (lo >> f)
    };
    let r = lo & (d - 1);
    Some((q, r != 0, compare_half(r, d)))
}

/// For a 256-bit fraction, shift the numerator in a 512-bit workspace.
/// The scaled magnitude uses at most 384 bits. The divider normalizes
/// its divisor and remainder together, preserving their comparison.
const fn ratio(value: Rational256, f: u8) -> Option<(bool, u128, bool, Ordering)> {
    let (n, d) = value.into_parts();
    let neg = n.is_sign_negative();
    let [a, b, c, e] = if neg {
        limbs::sub([0; 4], n.raw(), false).0
    } else {
        n.raw()
    };
    let [a, b, c, e, u, v, w, z] = limbs::shift_left([a, b, c, e, 0, 0, 0, 0], f as u32);
    match quotient([a, b, c, e], [u, v, w, z], d) {
        Some((q, lost, half)) => Some((neg, q, lost, half)),
        None => None,
    }
}

/// Return a quotient fitting 128 bits and the exact rounding decision.
/// The long divider requires the high half to be below the divisor.
pub(super) const fn quotient<const N: usize>(
    low: [u64; N],
    high: [u64; N],
    d: [u64; N],
) -> Option<(u128, bool, Ordering)> {
    if !limbs::sub(high, d, false).1 {
        return None;
    }
    let result = limbs::divide((low, high), d);
    if limbs::bits(&result.quotient) > 128 {
        return None;
    }
    let complement = limbs::sub(result.divisor, result.rem, false).0;
    let (difference, less) = limbs::sub(result.rem, complement, false);
    let half = if less {
        Ordering::Less
    } else if limbs::is_zero(&difference) {
        Ordering::Equal
    } else {
        Ordering::Greater
    };
    Some((
        limbs::pair(result.quotient),
        !limbs::is_zero(&result.rem),
        half,
    ))
}

/// Common operations on signed and unsigned binary magnitudes.
macro_rules! wide {
    ($name:ident, $word:ty, $small:ident, $smallword:ty) => {
        impl<const F: u8> $name<F>
        where
            (): FractionalBits128<F>,
        {
            /// Number of bits to the right of the binary point.
            pub const FRAC_BITS: u8 = F;
            /// Least representable value.
            pub const MIN: Self = Self(<$word>::MIN);
            /// Greatest representable value.
            pub const MAX: Self = Self(<$word>::MAX);
            /// Additive identity.
            pub const ZERO: Self = Self(0);

            /// Interpret the word in units of 2^−F.
            pub const fn from_raw(raw: $word) -> Self {
                Self(raw)
            }

            /// Return the stored word.
            pub const fn raw(self) -> $word {
                self.0
            }

            /// Check the extra rounding carry before restoring the sign.
            const fn rounded(
                neg: bool,
                q: u128,
                lost: bool,
                half: Ordering,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let up = lost && mode.increment(neg, (q & 1) as u8, half);
                match q.checked_add(up as u128) {
                    Some(m) => Self::narrow(neg, m),
                    None => Err(ConversionError::Range),
                }
            }

            /// Exact addition.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow.
            pub const fn checked_add(self, rhs: Self) -> Result<Self, ConversionError> {
                match self.0.checked_add(rhs.0) {
                    Some(n) => Ok(Self(n)),
                    None => Err(ConversionError::Range),
                }
            }

            /// Exact subtraction.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow or unsigned underflow.
            pub const fn checked_sub(self, rhs: Self) -> Result<Self, ConversionError> {
                match self.0.checked_sub(rhs.0) {
                    Some(n) => Ok(Self(n)),
                    None => Err(ConversionError::Range),
                }
            }

            /// Multiply at 256 bits and round once on the original grid.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] if the rounded product overflows.
            pub const fn checked_mul(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let (sa, a) = self.magnitude();
                let (sb, b) = rhs.magnitude();
                let (lo, hi) = limbs::mul::<2>(limbs::unpair(a), limbs::unpair(b));
                let Some((q, lost, half)) = cut(limbs::pair(lo), limbs::pair(hi), F) else {
                    return Err(ConversionError::Range);
                };
                Self::rounded(sa != sb, q, lost, half, mode)
            }

            /// Divide and round once on the original grid.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor or
            /// [`ConversionError::Range`] for overflow.
            pub const fn checked_div(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                let (sa, a) = self.magnitude();
                let (sb, b) = rhs.magnitude();
                if b == 0 {
                    return Err(ConversionError::DivisionByZero);
                }
                let Some((q, r, d)) = scaled_parts(a, b, F) else {
                    return Err(ConversionError::Range);
                };
                Self::rounded(sa != sb, q, r != 0, compare_half(r, d), mode)
            }

            /// Change the fractional width, rounding once in the output format.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] on overflow.
            pub const fn checked_rescale<const OUT: u8>(
                self,
                mode: Rounding,
            ) -> Result<$name<OUT>, ConversionError>
            where
                (): FractionalBits128<OUT>,
            {
                let (neg, n) = self.magnitude();
                if OUT >= F {
                    if n == 0 {
                        return Ok($name::<OUT>::ZERO);
                    }
                    let shift = (OUT - F) as u32;
                    if shift > n.leading_zeros() {
                        return Err(ConversionError::Range);
                    }
                    return $name::<OUT>::narrow(neg, n << shift);
                }
                let Some((q, lost, half)) = cut(n, 0, F - OUT) else {
                    return Err(ConversionError::Range);
                };
                $name::<OUT>::rounded(neg, q, lost, half, mode)
            }

            /// Change the fractional width without losing any set bits.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Inexact`] for a discarded fraction or
            /// [`ConversionError::Range`] on overflow.
            pub const fn rescale_exact<const OUT: u8>(self) -> Result<$name<OUT>, ConversionError>
            where
                (): FractionalBits128<OUT>,
            {
                if OUT < F && self.0.trailing_zeros() < (F - OUT) as u32 {
                    return Err(ConversionError::Inexact);
                }
                self.checked_rescale(Rounding::Down)
            }

            /// Convert a fraction, reporting [`Status::ROUNDED`] and
            /// [`Status::INEXACT`] together if the value changed.
            /// A negative input can round to unsigned zero.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] for an out-of-range result.
            pub const fn from_rational_round(
                x: Rational256,
                mode: Rounding,
            ) -> Result<(Self, Status), ConversionError> {
                let Some((neg, q, lost, half)) = ratio(x, F) else {
                    return Err(ConversionError::Range);
                };
                Self::convert(neg, q, lost, half, mode)
            }

            /// Common single rounding and status for rational and decimal inputs.
            pub(super) const fn convert(
                neg: bool,
                q: u128,
                lost: bool,
                half: Ordering,
                mode: Rounding,
            ) -> Result<(Self, Status), ConversionError> {
                let status = if lost {
                    Status(Status::ROUNDED.0 | Status::INEXACT.0)
                } else {
                    Status::EMPTY
                };
                match Self::rounded(neg, q, lost, half, mode) {
                    Ok(v) => Ok((v, status)),
                    Err(e) => Err(e),
                }
            }

            /// Convert an exactly representable fraction.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] for nearest-even overflow or
            /// [`ConversionError::Inexact`] when rounding would be required.
            pub const fn from_rational_exact(x: Rational256) -> Result<Self, ConversionError> {
                match Self::from_rational_round(x, Rounding::HalfEven) {
                    Ok((v, s)) if s.is_empty() => Ok(v),
                    Ok(_) => Err(ConversionError::Inexact),
                    Err(e) => Err(e),
                }
            }
        }

        impl<const F: u8> From<$name<F>> for Rational256
        where
            (): FractionalBits128<F>,
        {
            fn from(value: $name<F>) -> Self {
                let (neg, n) = value.magnitude();
                let words = limbs::unpair::<4>(n);
                let raw = if neg {
                    limbs::sub([0; 4], words, false).0
                } else {
                    words
                };
                let d = limbs::shift_left(limbs::word(1), F as u32);
                crate::operators::check(Self::new(Fixed256::from_raw(raw), d))
            }
        }

        impl<const F: u8> TryFrom<Rational256> for $name<F>
        where
            (): FractionalBits128<F>,
        {
            type Error = ConversionError;

            fn try_from(value: Rational256) -> Result<Self, Self::Error> {
                Self::from_rational_exact(value)
            }
        }

        impl<const F: u8> From<$small<F>> for $name<F>
        where
            (): FractionalBits<F> + FractionalBits128<F>,
        {
            fn from(value: $small<F>) -> Self {
                Self(value.raw() as $word)
            }
        }

        impl<const F: u8> TryFrom<$name<F>> for $small<F>
        where
            (): FractionalBits<F> + FractionalBits128<F>,
        {
            type Error = ConversionError;

            fn try_from(value: $name<F>) -> Result<Self, Self::Error> {
                <$smallword>::try_from(value.raw())
                    .map(Self::from_raw)
                    .map_err(|_| ConversionError::Range)
            }
        }
    };
}

wide!(Q128, i128, Q64, i64);
wide!(UQ128, u128, UQ64, u64);
