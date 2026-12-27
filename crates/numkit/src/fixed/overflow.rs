//! Arithmetic that replaces an overflow instead of reporting it.
//!
//! The checked methods return a range error exactly when the correctly
//! rounded coefficient does not fit. That decision stays with them, so these
//! methods only choose the replacement.

use super::{Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric};
use crate::{ConversionError, Rounding};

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
