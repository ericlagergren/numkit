//! Rounding conditions for signed runtime-scale decimals.

use crate::{
    Status,
    bounded::{Value, greater},
};

/// Compare two exact terms before and after rounding. For a quotient
/// these are the numerator and the returned value times the divisor.
/// Both products fit in 512 bits. Using the original scales in both
/// products also preserves the comparison with the preferred quantum.
#[inline]
pub(in crate::fixed) const fn flags(mut exact: Value, mut actual: Value) -> Status {
    // A numerical change implies that nonzero digits were discarded.
    const LOST: Status = Status(Status::INEXACT.0 | Status::ROUNDED.0);
    // Zero has no significant digits to discard. Do not strip its zeros
    // across a potentially enormous exponent gap.
    if exact.exact_zero() && actual.exact_zero() {
        return Status::EMPTY;
    }
    if exact.exact_zero() || actual.exact_zero() || exact.neg != actual.neg {
        return LOST;
    }

    // Each exponent is a sum of at most two negated i32 scales.
    // A nonzero coefficient is at most 2^510 (154 decimal digits).
    // Remove zeros rather than expanding the other term.
    let gap = actual.e - exact.e;
    if gap > 153 || gap < -153 {
        return LOST;
    }
    if gap > 0 {
        exact.strip(gap);
    } else if gap < 0 {
        actual.strip(-gap);
    }
    if exact.e != actual.e || greater(exact.m, actual.m) || greater(actual.m, exact.m) {
        LOST
    } else if gap > 0 {
        Status::ROUNDED
    } else {
        Status::EMPTY
    }
}

/// Keep reporting opt-in. Existing entry points perform no additional
/// work. Successful calls reuse their exact stored result and scale.
macro_rules! methods {
    () => {
        /// Compare the numerator to the result times the optional denominator.
        #[inline]
        const fn report_rounding(
            self,
            result: Result<Self, ConversionError>,
            factor: Option<Self>,
            divisor: Option<Self>,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            use $crate::fixed::products::product;
            let z = match result {
                Ok(z) => z,
                Err(e) => return Err(e),
            };
            let exact = match factor {
                Some(b) => product(self.term(), b.term()),
                None => self.term(),
            };
            let actual = match divisor {
                Some(d) => product(z.term(), d.term()),
                None => z.term(),
            };
            Ok((z, $crate::fixed::scaled::conditions::flags(exact, actual)))
        }

        /// Like [`Self::rescale`], reporting discarded digits relative to
        /// the input scale. A numerical change raises both [`crate::Status::INEXACT`]
        /// and [`crate::Status::ROUNDED`]. Removing only trailing zeros from
        /// a nonzero value raises just `ROUNDED`. Adding digits or changing
        /// an exact zero's scale raises neither.
        ///
        /// These methods report only those two conditions. They do not
        /// apply a context, signal exponent conditions or set `CLAMPED`.
        ///
        /// # Errors
        ///
        /// Rejects an unsupported scale or coefficient overflow.
        #[inline]
        pub const fn rescale_with_status(
            self,
            scale: i32,
            mode: Rounding,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            self.report_rounding(self.rescale(scale, mode), None, None)
        }

        /// Like [`Self::checked_mul`], reporting rounding relative to the
        /// sum of the input scales. See [`Self::rescale_with_status`] for
        /// the conditions, including exact trailing zeros.
        ///
        /// # Errors
        ///
        /// Rejects overflow.
        #[inline]
        pub const fn checked_mul_with_status(
            self,
            rhs: Self,
            mode: Rounding,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            self.report_rounding(self.checked_mul(rhs, mode), Some(rhs), None)
        }

        /// Like [`Self::checked_div`], reporting rounding relative to the
        /// dividend scale minus the divisor scale. An exact quotient
        /// needing additional places is quiet. Removing zeros below the
        /// preferred scale follows [`Self::rescale_with_status`].
        ///
        /// # Errors
        ///
        /// Rejects a zero divisor or overflow.
        #[inline]
        pub const fn checked_div_with_status(
            self,
            rhs: Self,
            mode: Rounding,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            self.report_rounding(self.checked_div(rhs, mode), None, Some(rhs))
        }

        /// Like [`Self::checked_div_to`], reporting rounding at the chosen
        /// scale. The preferred scale is the dividend scale minus the divisor
        /// scale, as for [`Self::checked_div_with_status`].
        ///
        /// # Errors
        ///
        /// Rejects a zero divisor, unsupported scale or overflow.
        #[inline]
        pub const fn checked_div_to_with_status(
            self,
            rhs: Self,
            scale: i32,
            mode: Rounding,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            self.report_rounding(self.checked_div_to(rhs, scale, mode), None, Some(rhs))
        }

        /// Like [`Self::checked_mul_div_to`], reporting only the single
        /// rounding of the final quotient. The preferred scale is the sum
        /// of the factor scales minus the divisor scale. See
        /// [`Self::rescale_with_status`] for the conditions.
        ///
        /// # Errors
        ///
        /// Rejects a zero divisor, unsupported scale or overflow.
        #[inline]
        pub const fn checked_mul_div_to_with_status(
            self,
            factor: Self,
            divisor: Self,
            scale: i32,
            mode: Rounding,
        ) -> Result<(Self, $crate::Status), ConversionError> {
            self.report_rounding(
                self.checked_mul_div_to(factor, divisor, scale, mode),
                Some(factor),
                Some(divisor),
            )
        }
    };
}
pub(in crate::fixed) use methods;
