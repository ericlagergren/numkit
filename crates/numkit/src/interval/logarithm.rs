//! Directed logarithms with a single, fixed base. The function decreases
//! when the base lies strictly between zero and one.

use super::{
    Ceiling, ConversionError, DecimalArithmetic, DecimalConvert, DecimalExpRound, Floor, Interval,
    Rounding, finite,
};
#[cfg(feature = "alloc")]
use super::{Context, Decimal, directed};
use crate::{Ball, DecimalMean, Decoration, ExtendedInterval, IntervalEndpoint};

/// Check a scalar base before evaluating any bound.
fn decreasing<T: DecimalArithmetic>(base: &T, one: &T) -> Result<bool, ConversionError> {
    if !base.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if base.is_zero() || base.is_sign_negative() || base == one {
        return Err(ConversionError::Invalid);
    }
    Ok(base < one)
}

impl<T: DecimalArithmetic + DecimalConvert> Interval<T> {
    /// Evaluate only the two extremal values, reversing their inputs
    /// before rounding for a decreasing logarithm.
    fn log_image(
        &self,
        reverse: bool,
        mut bound: impl FnMut(&T, Rounding) -> Result<T, ConversionError>,
    ) -> Result<Self, ConversionError> {
        if self.lo.is_sign_negative() || self.lo.is_zero() {
            return Err(ConversionError::Invalid);
        }
        let (lo, hi) = if reverse {
            (&self.hi, &self.lo)
        } else {
            self.as_bounds()
        };
        Self::new(bound(lo, Floor)?, bound(hi, Ceiling)?)
    }
}

impl<T: DecimalArithmetic + DecimalConvert> ExtendedInterval<T> {
    /// Clip first. A missing lower bound then represents the one-sided
    /// limit at zero. Both limits are infinite for every admissible base.
    fn log_image(
        &self,
        reverse: bool,
        mut bound: impl FnMut(&T, Rounding) -> Result<T, ConversionError>,
    ) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let positive = |x: &T| !x.is_sign_negative() && !x.is_zero();
        if hi.is_some_and(|x| !positive(x)) {
            return Ok(Self::empty());
        }
        let lo = lo.filter(|x| positive(x));
        let cap = if lo.is_none() {
            Decoration::Trv
        } else {
            self.decoration()
        };
        let (lo, hi) = if reverse { (hi, lo) } else { (lo, hi) };
        Ok(Self::new(
            lo.map(|x| bound(x, Floor)).transpose()?,
            hi.map(|x| bound(x, Ceiling)).transpose()?,
        )
        .weaken(cap))
    }
}

impl<T: DecimalExpRound> Interval<T> {
    /// Enclose logarithms in a fixed positive finite base other than one.
    ///
    /// # Errors
    ///
    /// Rejects invalid bases, nonpositive inputs, finite overflow or
    /// unresolved rounding.
    pub fn try_log_base(self, base: T) -> Result<Self, ConversionError> {
        self.log_image(decreasing(&base, &T::ONE)?, |x, r| {
            finite(x.log_base_round(base, r))
        })
    }
}

impl<T: DecimalExpRound> ExtendedInterval<T> {
    /// Enclose logarithms of the positive part in a fixed base. Clipping
    /// nonpositive inputs gives [`Decoration::Trv`]. A base below one
    /// reverses the two endpoints.
    ///
    /// # Errors
    ///
    /// Rejects bases outside the positive finite values other than one,
    /// finite overflow and unresolved rounding. Empty sets and NaI pass
    /// through unchanged.
    pub fn try_log_base(self, base: T) -> Result<Self, ConversionError> {
        if self.as_bounds().is_none() {
            return Ok(self);
        }
        self.log_image(decreasing(&base, &T::ONE)?, |x, r| {
            finite(x.log_base_round(base, r))
        })
    }
}

#[cfg(feature = "alloc")]
impl Interval<Decimal> {
    /// Enclose base-ten logarithms using [`Context::log10_certified`].
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs, overflow and exhausted precision.
    pub fn log10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.log_image(false, |x, r| directed(cx, r, |c| c.log10_certified(x)))
    }

    /// Enclose base-two logarithms using [`Context::log_base_certified`].
    ///
    /// # Errors
    ///
    /// As for [`Self::log_base_with`].
    pub fn log2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.log_base_with(&Decimal::from(2), cx)
    }

    /// Enclose logarithms in a fixed base, applying the caller's context
    /// to the final outward results. A base below one reverses the order.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs, nonpositive, nonfinite or unit bases,
    /// finite overflow and precision exhaustion. The budgets of
    /// [`Context::log_base_certified`] apply, except that base ten uses
    /// [`Context::log10_certified`].
    pub fn log_base_with(&self, base: &Decimal, cx: &mut Context) -> Result<Self, ConversionError> {
        if *base == Decimal::from(10) {
            return self.log10_with(cx);
        }
        self.log_image(decreasing(base, &Decimal::ONE)?, |x, r| {
            directed(cx, r, |c| c.log_base_certified(x, base))
        })
    }
}

#[cfg(feature = "alloc")]
impl ExtendedInterval<Decimal> {
    /// Enclose base-ten logarithms of the positive part. Clipping
    /// nonpositive arguments gives [`Decoration::Trv`].
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and exhaustion of the working precision of
    /// [`Context::log10_certified`].
    pub fn log10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.log_image(false, |x, r| directed(cx, r, |c| c.log10_certified(x)))
    }

    /// Enclose base-two logarithms of the positive part.
    ///
    /// # Errors
    ///
    /// As for [`Self::log_base_with`].
    pub fn log2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.log_base_with(&Decimal::from(2), cx)
    }

    /// Enclose logarithms of the positive part in a fixed base. For a
    /// base below one the limit at zero is positive infinity.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive, nonfinite and unit bases. Empty sets and NaI
    /// pass through unchanged. Required finite bounds must fit and be
    /// certifiable within [`Context::log_base_certified`]'s budget.
    /// Base ten uses [`Context::log10_certified`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Decoration, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(Decimal::ZERO), Some(Decimal::from(4)));
    /// let y = x.log_base_with(&Decimal::new(5, 1), &mut Context::new(4)?)?;
    /// assert_eq!(y.decoration(), Decoration::Trv);
    /// assert_eq!(y.into_bounds(), Some((Some(Decimal::from(-2)), None)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn log_base_with(&self, base: &Decimal, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.as_bounds().is_none() {
            return Ok(self.clone());
        }
        if *base == Decimal::from(10) {
            return self.log10_with(cx);
        }
        self.log_image(decreasing(base, &Decimal::ONE)?, |x, r| {
            directed(cx, r, |c| c.log_base_certified(x, base))
        })
    }
}

impl<T: IntervalEndpoint + DecimalMean + DecimalExpRound> Ball<T> {
    /// Enclose logarithms of the ball in a fixed base, including the
    /// rounding error of the new center in the radius.
    ///
    /// # Errors
    ///
    /// The base must be positive, finite and different from one.
    /// Propagates errors from [`Interval::try_log_base`] on the outward
    /// input interval. Both endpoints, center and radius must fit.
    pub fn try_log_base(self, base: T) -> Result<Self, ConversionError> {
        decreasing(&base, &T::ONE)?;
        Self::try_from_interval(self.try_interval()?.try_log_base(base)?)
    }
}

#[cfg(feature = "alloc")]
impl Ball<Decimal> {
    /// Enclose logarithms in a fixed base. The base is a scalar, so
    /// bases below one reverse the order of the input endpoints.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal};
    /// let x = Ball::new(Decimal::new(25, 1), Decimal::new(15, 1))?;
    /// let y = x.log_base_with(&Decimal::new(5, 1), &mut Context::new(8)?)?;
    /// assert_eq!(y.into_parts(), (-Decimal::ONE, Decimal::ONE));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonpositive, nonfinite and unit bases before rounding the
    /// input endpoints. The outward input interval must be positive.
    /// Propagates precision and range errors from [`Interval::log_base_with`]
    /// and from converting between balls and intervals.
    pub fn log_base_with(&self, base: &Decimal, cx: &mut Context) -> Result<Self, ConversionError> {
        decreasing(base, &Decimal::ONE)?;
        let input = self.interval_with(cx)?;
        Self::from_interval_with(input.log_base_with(base, cx)?, cx)
    }

    /// Enclose base-two logarithms of a strictly positive ball.
    ///
    /// # Errors
    ///
    /// As for [`Self::log_base_with`] with base two.
    pub fn log2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.log2_with(cx)?, cx)
    }

    /// Enclose base-ten logarithms of a strictly positive ball.
    ///
    /// # Errors
    ///
    /// As for [`Self::log_base_with`] with base ten.
    pub fn log10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.log10_with(cx)?, cx)
    }
}
