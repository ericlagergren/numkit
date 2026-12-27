//! Arithmetic that replaces an overflow instead of reporting it.
//!
//! The checked methods return a range error exactly when the correctly
//! rounded coefficient does not fit. That decision stays with them, so these
//! methods only choose the replacement.

use ruint::aliases::U256;

use super::{DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, kernel};
use crate::{ConversionError, Rounding, limbs};

/// The declared scale is fixed, so the limits are the minimum and maximum
/// coefficient.
macro_rules! saturating {
    ($ty:ident $(<$p:ident>)?) => {
        impl<$(const $p: i16,)? const S: i16> $ty<$($p,)? S>
        $(where (): crate::NumericPrecision<$p>)?
        {
            /// Replace an overflow with the limit on its side of zero.
            const fn limited(z: Result<Self, ConversionError>, neg: bool) -> Self {
                match z {
                    Ok(z) => z,
                    Err(_) if neg => Self::MIN,
                    Err(_) => Self::MAX,
                }
            }

            /// Add, returning [`Self::MIN`] or [`Self::MAX`] on overflow.
            #[inline]
            pub const fn saturating_add(self, rhs: Self) -> Self {
                // Only operands of the same sign overflow.
                Self::limited(self.checked_add(rhs), self.is_sign_negative())
            }

            /// Subtract, returning [`Self::MIN`] or [`Self::MAX`] on overflow.
            #[inline]
            pub const fn saturating_sub(self, rhs: Self) -> Self {
                // Zero minus the most negative number is above the maximum.
                Self::limited(self.checked_sub(rhs), self.is_sign_negative())
            }

            /// Reverse the sign, returning [`Self::MAX`] on overflow.
            #[inline]
            pub const fn saturating_neg(self) -> Self {
                Self::limited(self.checked_neg(), false)
            }

            /// Clear the sign, returning [`Self::MAX`] on overflow.
            #[inline]
            pub const fn saturating_abs(self) -> Self {
                Self::limited(self.checked_abs(), false)
            }

            /// Multiply and round once, returning [`Self::MIN`] or
            /// [`Self::MAX`] if the rounded product does not fit.
            #[inline]
            pub const fn saturating_mul(self, rhs: Self, mode: Rounding) -> Self {
                let neg = self.is_sign_negative() != rhs.is_sign_negative();
                Self::limited(self.checked_mul(rhs, mode), neg)
            }

            /// Multiply and add with one rounding, returning [`Self::MIN`] or
            /// [`Self::MAX`] if the rounded result does not fit. The product
            /// alone never saturates.
            #[inline]
            pub const fn saturating_mul_add(self, rhs: Self, add: Self, mode: Rounding) -> Self {
                // The addend fits and rounding is monotonic. An overflow
                // therefore has the sign of the product.
                let neg = self.is_sign_negative() != rhs.is_sign_negative();
                Self::limited(self.checked_mul_add(rhs, add, mode), neg)
            }

            /// Divide and round once, returning [`Self::MIN`] or [`Self::MAX`]
            /// if the rounded quotient does not fit.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::DivisionByZero`] for a zero divisor,
            /// even if the dividend is zero.
            #[inline]
            pub const fn saturating_div(
                self,
                rhs: Self,
                mode: Rounding,
            ) -> Result<Self, ConversionError> {
                match self.checked_div(rhs, mode) {
                    Err(ConversionError::Range) => {
                        let neg = self.is_sign_negative() != rhs.is_sign_negative();
                        Ok(if neg { Self::MIN } else { Self::MAX })
                    }
                    z => z,
                }
            }

            /// Change scale with one rounding, returning the minimum or
            /// maximum at the new scale if the result does not fit.
            #[inline]
            pub const fn saturating_rescale<const OUT: i16>(
                self,
                mode: Rounding,
            ) -> $ty<$($p,)? OUT> {
                $ty::<$($p,)? OUT>::limited(self.checked_rescale(mode), self.is_sign_negative())
            }
        }
    };
}
saturating!(Fixed32);
saturating!(Fixed64);
saturating!(Fixed96);
saturating!(Fixed128);
saturating!(Fixed256);
saturating!(Numeric<P>);

/// The scale cannot become negative. A result overflows only if its magnitude
/// exceeds the maximum after rounding to an integer.
impl DotNetDecimal {
    /// Replace an overflow with the limit on its side of zero.
    const fn limited(z: Result<Self, ConversionError>, neg: bool) -> Self {
        match z {
            Ok(z) => z,
            Err(_) if neg => Self::MIN,
            Err(_) => Self::MAX,
        }
    }

    /// Add as in [`Self::checked_add`], returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded sum does not fit at any scale.
    #[inline]
    pub const fn saturating_add(self, rhs: Self) -> Self {
        Self::limited(self.checked_add(rhs), self.is_sign_negative())
    }

    /// Subtract as in [`Self::checked_sub`], returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded difference does not fit at any scale.
    #[inline]
    pub const fn saturating_sub(self, rhs: Self) -> Self {
        Self::limited(self.checked_sub(rhs), self.is_sign_negative())
    }

    /// Multiply as in [`Self::checked_mul`], returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded product does not fit at any scale.
    #[inline]
    pub const fn saturating_mul(self, rhs: Self) -> Self {
        self.saturating_mul_round(rhs, Rounding::HalfEven)
    }

    /// Multiply with explicit rounding, returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded product does not fit at any scale.
    #[inline]
    pub const fn saturating_mul_round(self, rhs: Self, mode: Rounding) -> Self {
        let neg = self.is_sign_negative() != rhs.is_sign_negative();
        Self::limited(self.checked_mul_round(rhs, mode), neg)
    }

    /// Multiply and add with one rounding, returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded result does not fit at any scale. The
    /// product alone never saturates.
    #[inline]
    pub const fn saturating_mul_add(self, rhs: Self, add: Self, mode: Rounding) -> Self {
        // As at a fixed scale, only the product can cause an overflow.
        let neg = self.is_sign_negative() != rhs.is_sign_negative();
        Self::limited(self.checked_mul_add(rhs, add, mode), neg)
    }

    /// Divide as in [`Self::checked_div`], returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded quotient does not fit at any scale.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a zero divisor, even if
    /// the dividend is zero.
    #[inline]
    pub const fn saturating_div(self, rhs: Self) -> Result<Self, ConversionError> {
        self.saturating_div_round(rhs, Rounding::HalfEven)
    }

    /// Divide with explicit rounding, returning [`Self::MIN`] or
    /// [`Self::MAX`] if the rounded quotient does not fit at any scale.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] for a zero divisor, even if
    /// the dividend is zero.
    #[inline]
    pub const fn saturating_div_round(
        self,
        rhs: Self,
        mode: Rounding,
    ) -> Result<Self, ConversionError> {
        match self.checked_div_round(rhs, mode) {
            Err(ConversionError::Range) => {
                let neg = self.is_sign_negative() != rhs.is_sign_negative();
                Ok(if neg { Self::MIN } else { Self::MAX })
            }
            z => z,
        }
    }
}

/// Arithmetic on the low bits of a coefficient of at most 128 bits.
macro_rules! low_bits {
    ($ty:ident, |$n:ident| $low:expr) => {
        impl<const S: i16> $ty<S> {
            /// Drop the bits above the coefficient.
            const fn low($n: i128) -> Self {
                $low
            }

            /// The low bits of a sum or difference.
            const fn low_sum(self, rhs: Self, subtract: bool) -> Self {
                let (a, b) = (self.raw() as i128, rhs.raw() as i128);
                Self::low(if subtract {
                    a.wrapping_sub(b)
                } else {
                    a.wrapping_add(b)
                })
            }

            /// The low bits of a rounded product.
            const fn low_product(self, rhs: Self, mode: Rounding) -> Self {
                let (a, b) = (self.raw() as i128, rhs.raw() as i128);
                let neg = (a < 0) != (b < 0);
                let (a, b) = (kernel::limbs(a), kernel::limbs(b));
                let [low, high, ..] = kernel::low_product(neg, a, b, S as i32, mode);
                let m = limbs::pair([low, high]) as i128;
                Self::low(if neg { m.wrapping_neg() } else { m })
            }
        }
    };
}
low_bits!(Fixed32, |n| Self(n as i32));
low_bits!(Fixed64, |n| Self(n as i64));
low_bits!(Fixed96, |n| Self([
    n as u32,
    (n >> 32) as u32,
    (n >> 64) as u32
]));
low_bits!(Fixed128, |n| Self(n));

impl<const S: i16> Fixed256<S> {
    /// The low bits of a sum or difference.
    const fn low_sum(self, rhs: Self, subtract: bool) -> Self {
        let (a, b) = (U256::from_limbs(self.raw()), U256::from_limbs(rhs.raw()));
        let n = if subtract {
            a.wrapping_sub(b)
        } else {
            a.wrapping_add(b)
        };
        Self::from_raw(n.into_limbs())
    }

    /// The low bits of a rounded product.
    const fn low_product(self, rhs: Self, mode: Rounding) -> Self {
        let neg = self.is_sign_negative() != rhs.is_sign_negative();
        let (a, b) = (self.magnitude().into_limbs(), rhs.magnitude().into_limbs());
        let [a, b, c, d, ..] = kernel::low_product(neg, a, b, S as i32, mode);
        let m = U256::from_limbs([a, b, c, d]);
        Self::from_raw(if neg { m.wrapping_neg() } else { m }.into_limbs())
    }
}

/// Wrap at the width of the coefficient, which needs a binary range.
macro_rules! wrapping {
    ($ty:ident) => {
        impl<const S: i16> $ty<S> {
            /// Add and keep the low bits of the coefficient in two's
            /// complement. The flag reports overflow.
            #[inline]
            pub const fn overflowing_add(self, rhs: Self) -> (Self, bool) {
                match self.checked_add(rhs) {
                    Ok(z) => (z, false),
                    Err(_) => (self.low_sum(rhs, false), true),
                }
            }

            /// Add and keep the low bits of the coefficient.
            #[inline]
            pub const fn wrapping_add(self, rhs: Self) -> Self {
                self.low_sum(rhs, false)
            }

            /// Subtract and keep the low bits of the coefficient in two's
            /// complement. The flag reports overflow.
            #[inline]
            pub const fn overflowing_sub(self, rhs: Self) -> (Self, bool) {
                match self.checked_sub(rhs) {
                    Ok(z) => (z, false),
                    Err(_) => (self.low_sum(rhs, true), true),
                }
            }

            /// Subtract and keep the low bits of the coefficient.
            #[inline]
            pub const fn wrapping_sub(self, rhs: Self) -> Self {
                self.low_sum(rhs, true)
            }

            /// Reverse the sign. Only [`Self::MIN`] overflows, and it stays
            /// unchanged.
            #[inline]
            pub const fn overflowing_neg(self) -> (Self, bool) {
                Self::ZERO.overflowing_sub(self)
            }

            /// Reverse the sign, leaving [`Self::MIN`] unchanged.
            #[inline]
            pub const fn wrapping_neg(self) -> Self {
                Self::ZERO.wrapping_sub(self)
            }

            /// Clear the sign. Only [`Self::MIN`] overflows, and it stays
            /// unchanged.
            #[inline]
            pub const fn overflowing_abs(self) -> (Self, bool) {
                if self.is_sign_negative() {
                    self.overflowing_neg()
                } else {
                    (self, false)
                }
            }

            /// Clear the sign, leaving [`Self::MIN`] unchanged.
            #[inline]
            pub const fn wrapping_abs(self) -> Self {
                self.overflowing_abs().0
            }

            /// Multiply, round once and keep the low bits of the rounded
            /// coefficient in two's complement. The flag reports overflow.
            #[inline]
            pub const fn overflowing_mul(self, rhs: Self, mode: Rounding) -> (Self, bool) {
                match self.checked_mul(rhs, mode) {
                    Ok(z) => (z, false),
                    Err(_) => (self.low_product(rhs, mode), true),
                }
            }

            /// Multiply, round once and keep the low bits of the coefficient.
            #[inline]
            pub const fn wrapping_mul(self, rhs: Self, mode: Rounding) -> Self {
                self.overflowing_mul(rhs, mode).0
            }
        }
    };
}
wrapping!(Fixed32);
wrapping!(Fixed64);
wrapping!(Fixed96);
wrapping!(Fixed128);
wrapping!(Fixed256);
