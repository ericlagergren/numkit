//! Finite intervals for inverse circular and hyperbolic functions.

#[cfg(feature = "alloc")]
mod decimal;

use super::{
    Ceiling, ConversionError, DecimalInterchange, Floor, Interval, Rounding, Status, finite,
};
use crate::{DecimalHyperbolicRound, DecimalTrigRound};

/// The caller supplies the arguments of the minimum and maximum in that order.
fn extrema<T: DecimalInterchange>(
    a: T,
    b: T,
    f: impl Fn(T, Rounding) -> (T, Status),
) -> Result<Interval<T>, ConversionError> {
    Interval::new(finite(f(a, Floor))?, finite(f(b, Ceiling))?)
}

impl<T: DecimalTrigRound> Interval<T> {
    /// Enclose the principal inverse sine in radians.
    ///
    /// # Errors
    ///
    /// Rejects any part outside `[-1, 1]` and undecidable rounding.
    pub fn try_asin(self) -> Result<Self, ConversionError> {
        if self.try_magnitude()? > T::ONE {
            return Err(ConversionError::Invalid);
        }
        extrema(self.lo, self.hi, T::asin_round)
    }

    /// Enclose the principal inverse cosine in radians.
    ///
    /// # Errors
    ///
    /// Rejects any part outside `[-1, 1]` and undecidable rounding.
    pub fn try_acos(self) -> Result<Self, ConversionError> {
        if self.try_magnitude()? > T::ONE {
            return Err(ConversionError::Invalid);
        }
        extrema(self.hi, self.lo, T::acos_round)
    }

    /// Enclose the principal inverse tangent in radians.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_atan(self) -> Result<Self, ConversionError> {
        extrema(self.lo, self.hi, T::atan_round)
    }

    /// Enclose the principal polar angles of the rectangle `(x, self)`.
    /// If both sides of the negative x-axis occur, return the outward
    /// hull of `[-π, π]`. Signed zero endpoints select the side of the cut.
    ///
    /// # Errors
    ///
    /// Rejects rectangles containing the origin and undecidable rounding.
    ///
    /// ```
    /// use numkit::{Bid32, Interval};
    /// let y = Interval::new(-Bid32::ONE, Bid32::ONE)?;
    /// let x = Interval::singleton(-Bid32::ONE)?;
    /// let angles = y.try_atan2(x)?;
    /// assert_eq!(angles.to_string(), "[-3.141593, 3.141593]");
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_atan2(self, x: Self) -> Result<Self, ConversionError> {
        if self.contains_zero() {
            if x.contains_zero() {
                return Err(ConversionError::Invalid);
            }
            if x.hi < T::ZERO && self.lo.is_sign_negative() != self.hi.is_sign_negative() {
                // The cut is an interior extremum even when no corner is on it.
                return extrema(T::ZERO.try_neg()?, T::ZERO, |y, r| y.atan2_round(x.lo, r));
            }
            if self.is_singleton() {
                // Comparing equal numerical corners would lose one zero sign.
                return extrema(self.lo, self.hi, |y, r| y.atan2_round(x.lo, r));
            }
        }
        // Off the cut, each partial derivative keeps its sign on any
        // edge, so taking the four corners captures both extrema.
        self.corners(&x, |y, x, r| finite(y.atan2_round(*x, r)))
    }
}

impl<T: DecimalHyperbolicRound> Interval<T> {
    /// Enclose the hyperbolic sine.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable rounding.
    pub fn try_sinh(self) -> Result<Self, ConversionError> {
        extrema(self.lo, self.hi, T::sinh_round)
    }

    /// Enclose the hyperbolic cosine. The minimum is one if zero is included.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable rounding.
    pub fn try_cosh(self) -> Result<Self, ConversionError> {
        let a = self.try_abs()?;
        extrema(a.lo, a.hi, T::cosh_round)
    }

    /// Enclose the hyperbolic tangent.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_tanh(self) -> Result<Self, ConversionError> {
        extrema(self.lo, self.hi, T::tanh_round)
    }

    /// Enclose the inverse hyperbolic sine.
    ///
    /// # Errors
    ///
    /// Rejects undecidable rounding.
    pub fn try_asinh(self) -> Result<Self, ConversionError> {
        extrema(self.lo, self.hi, T::asinh_round)
    }

    /// Enclose the inverse hyperbolic cosine.
    ///
    /// # Errors
    ///
    /// Rejects any part below one and undecidable rounding.
    pub fn try_acosh(self) -> Result<Self, ConversionError> {
        if self.lo < T::ONE {
            return Err(ConversionError::Invalid);
        }
        extrema(self.lo, self.hi, T::acosh_round)
    }

    /// Enclose the inverse hyperbolic tangent.
    ///
    /// # Errors
    ///
    /// Rejects any part outside `(-1, 1)`, including both poles,
    /// and undecidable rounding.
    pub fn try_atanh(self) -> Result<Self, ConversionError> {
        if self.try_magnitude()? >= T::ONE {
            return Err(ConversionError::Invalid);
        }
        extrema(self.lo, self.hi, T::atanh_round)
    }
}
