//! Finite augmented operations. Never return a pair with a rounded residual.

use crate::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    Rounding, Status,
};

/// Same-format leading term and residual, both usable in constant expressions.
macro_rules! augmented {
    ($($ty:ident),+) => {$(
        impl $ty {
            /// Split the exact sum into a nearest value (ties toward zero)
            /// and its signed residual. An exact sum has a +0 residual.
            ///
            /// # Errors
            ///
            /// Returns `NonFinite` for nonfinite operands and `Range` if the
            /// leading term overflows. Unlike the residual of a product, that
            /// of a finite sum always fits in the format.
            pub const fn try_augmented_add(self, rhs: Self) -> Result<(Self, Self), ConversionError> {
                if !self.is_finite() || !rhs.is_finite() {
                    return Err(ConversionError::NonFinite);
                }
                let (hi, flags) = self.const_add_round(rhs, Rounding::HalfDown);
                if !hi.is_finite() {
                    return Err(ConversionError::Range);
                }
                if !flags.contains(Status::INEXACT) {
                    return Ok((hi, Self::ZERO));
                }
                // FastTwoSum. Subtract the larger magnitude first so hi - a
                // recovers the part of b included in hi. Check both steps
                // for exactness, even at the bottom of the exponent range.
                let (a, b) = if self.total_cmp_abs(&rhs).is_lt() {
                    (rhs, self)
                } else {
                    (self, rhs)
                };
                let (part, first) = hi.const_sub_round(a, Rounding::HalfDown);
                if first.contains(Status::INEXACT) {
                    return Self::augmented_carry(a, b, hi);
                }
                let (lo, second) = b.const_sub_round(part, Rounding::HalfDown);
                if second.contains(Status::INEXACT) {
                    return Err(ConversionError::Inexact);
                }
                Ok((hi, lo))
            }

            /// Recover the residual when hi - a needs an extra digit. Both
            /// operands then lie just below the same power of ten and hi is
            /// twice that power, as in 99 + 99 = 200 - 2 with two digits.
            /// Subtract half of hi from each operand. The differences are
            /// a few units in the last place, so all three steps are exact.
            const fn augmented_carry(a: Self, b: Self, hi: Self) -> Result<(Self, Self), ConversionError> {
                let mode = Rounding::HalfDown;
                let (two, _) = Self::ONE.const_add_round(Self::ONE, mode);
                let (half, s0) = hi.const_div_round(two, mode);
                let (x, s1) = a.const_sub_round(half, mode);
                let (y, s2) = b.const_sub_round(half, mode);
                let (lo, s3) = x.const_add_round(y, mode);
                if s0.contains(Status::INEXACT)
                    || s1.contains(Status::INEXACT)
                    || s2.contains(Status::INEXACT)
                    || s3.contains(Status::INEXACT)
                {
                    return Err(ConversionError::Inexact);
                }
                Ok((hi, lo))
            }

            /// Split the exact difference into a nearest value (ties toward
            /// zero) and its signed residual. An exact difference has a +0 residual.
            ///
            /// # Errors
            ///
            /// See [`Self::try_augmented_add`].
            pub const fn try_augmented_sub(self, rhs: Self) -> Result<(Self, Self), ConversionError> {
                self.try_augmented_add(rhs.with_sign(!rhs.is_sign_negative()))
            }

            /// Split the exact product into a nearest value (ties toward zero)
            /// and its signed residual. An exact product has a +0 residual.
            ///
            /// # Errors
            ///
            /// Returns `NonFinite` for nonfinite operands, `Range` if the leading
            /// term overflows and `Inexact` if the residual needs a finer quantum
            /// than the least subnormal.
            pub const fn try_augmented_mul(self, rhs: Self) -> Result<(Self, Self), ConversionError> {
                if !self.is_finite() || !rhs.is_finite() {
                    return Err(ConversionError::NonFinite);
                }
                let (hi, flags) = self.const_mul_round(rhs, Rounding::HalfDown);
                if !hi.is_finite() {
                    return Err(ConversionError::Range);
                }
                if !flags.contains(Status::INEXACT) {
                    return Ok((hi, Self::ZERO));
                }
                // Subtract before rounding the product. A nonzero tail below
                // the least representable quantum cannot fit in any pair.
                let neg_hi = hi.with_sign(!hi.is_sign_negative());
                let (lo, status) = self.const_mul_add_round(rhs, neg_hi, Rounding::HalfDown);
                if status.contains(Status::INEXACT) {
                    return Err(ConversionError::Inexact);
                }
                Ok((hi, lo))
            }
        }
    )+};
}

augmented!(
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
);
