//! Recover one interval operand from a sum or a difference.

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
    /// Two unequal lower endpoints that both store the minimum coefficient
    /// of a runtime scale return [`ConversionError::Range`].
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
    /// Two unequal lower endpoints that both store the minimum coefficient
    /// of a runtime scale return [`ConversionError::Range`].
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

    /// Compare exact widths. The mean of the four signed endpoints is a
    /// quarter of the difference. It accumulates exactly, cannot overflow
    /// and keeps its sign when a nonzero value rounds away from zero.
    fn narrower(self, b: Self) -> Result<bool, ConversionError> {
        if self.is_singleton() || b.is_singleton() {
            return Ok(!b.is_singleton());
        }
        if self.lo == b.lo {
            return Ok(self.hi < b.hi);
        }
        // A signed fixed-point minimum has no negation. Negate the other
        // pair if one of the lower endpoints is that minimum. Both can be
        // minima only for runtime scales, which then report the overflow.
        let difference = |a: Self, b: Self| {
            let terms = [a.hi, b.lo, a.lo.try_neg()?, b.hi.try_neg()?];
            Ok(T::try_mean_round(&terms, Rounding::Up)?.0)
        };
        difference(self, b)
            .map(|x| x < T::ORIGIN)
            .or_else(|_: ConversionError| Ok(difference(b, self)? > T::ORIGIN))
    }
}
