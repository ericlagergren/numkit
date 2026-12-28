//! Recover one interval operand from a sum or a difference.

#[cfg(feature = "alloc")]
mod decimal;

use super::{Ceiling, ConversionError, DecimalMean, Floor, Interval, IntervalEndpoint, Rounding};

impl<T: IntervalEndpoint + DecimalMean> Interval<T> {
    /// Tightest enclosure of the interval `z` with `z + b` equal to `self`.
    ///
    /// This undoes an addition without the widening of [`Self::try_sub`],
    /// which treats its operands as independent. The outward result always
    /// satisfies `z + b` containing `self`. It says nothing about the
    /// difference of two unrelated values.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] if `b` is wider than `self`,
    /// comparing the exact widths. Both outward bounds must fit.
    ///
    /// ```
    /// use numkit::{ConversionError, Fixed64, Interval};
    /// let x: Interval<Fixed64<0>> = "[1, 3]".parse()?;
    /// let y = "[10, 11]".parse()?;
    /// let sum = x.try_add(y)?;
    /// assert_eq!(sum.try_cancel_sub(y)?, x);
    /// assert_eq!(sum.try_sub(y)?.to_string(), "[0, 4]");
    /// assert_eq!(y.try_cancel_sub(sum), Err(ConversionError::Invalid));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn try_cancel_sub(self, b: Self) -> Result<Self, ConversionError> {
        self.cancel_sub(b)?.ok_or(ConversionError::Invalid)
    }

    /// Tightest enclosure of the interval `z` with `z - b` equal to `self`.
    /// This is [`Self::try_cancel_sub`] with the negation of `b`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] if `b` is wider than `self`,
    /// comparing the exact widths. Both outward bounds must fit.
    pub fn try_cancel_add(self, b: Self) -> Result<Self, ConversionError> {
        self.cancel_add(b)?.ok_or(ConversionError::Invalid)
    }

    /// [`Self::try_cancel_sub`] with `None` for a wider `b`.
    pub(crate) fn cancel_sub(self, b: Self) -> Result<Option<Self>, ConversionError> {
        if self.narrower(b)? {
            return Ok(None);
        }
        Self::new(
            self.lo.sum_bound(b.lo, true, Floor)?,
            self.hi.sum_bound(b.hi, true, Ceiling)?,
        )
        .map(Some)
    }

    /// [`Self::try_cancel_add`] with `None` for a wider `b`.
    pub(crate) fn cancel_add(self, b: Self) -> Result<Option<Self>, ConversionError> {
        if self.narrower(b)? {
            return Ok(None);
        }
        Self::new(
            self.lo.sum_bound(b.hi, false, Floor)?,
            self.hi.sum_bound(b.lo, false, Ceiling)?,
        )
        .map(Some)
    }

    /// The signed sum is the exact width difference. Taking its mean
    /// avoids overflow, and rounding away from zero preserves its sign.
    fn narrower(self, b: Self) -> Result<bool, ConversionError> {
        if self.is_singleton() || b.is_singleton() {
            return Ok(!b.is_singleton());
        }
        if self.lo == b.lo {
            return Ok(self.hi < b.hi);
        }
        if self.hi == b.hi {
            return Ok(self.lo > b.lo);
        }
        // A signed minimum has no negation, even at an upper endpoint
        // when scales differ. Its even coefficient can be halved exactly
        // at the same scale. Negate the two halves separately.
        let negate = |x: T| -> Result<_, ConversionError> {
            if let Ok(y) = x.try_neg() {
                return Ok((y, T::ORIGIN));
            }
            let half = T::try_mean_exact(&[x, T::ORIGIN])?.try_neg()?;
            Ok((half, half))
        };
        let (a1, a2) = negate(self.lo)?;
        let (b1, b2) = negate(b.hi)?;
        let terms = [self.hi, b.lo, a1, a2, b1, b2];
        Ok(T::try_mean_round(&terms, Rounding::Up)?.0 < T::ORIGIN)
    }
}
