//! Finite decimal interval measurements and subdivision.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Interval, Rounding, directed};

impl Interval<Decimal> {
    /// Round the greatest absolute value upward. Only the farther
    /// endpoint participates in the rounding and status flags.
    /// Equal magnitudes select the lower endpoint's scale.
    ///
    /// # Errors
    ///
    /// The magnitude must fit the context.
    pub fn magnitude_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let far = if self.lo.cmp_mag(&self.hi).is_lt() {
            &self.hi
        } else {
            &self.lo
        };
        directed(cx, Ceiling, |c| c.abs(far))
    }

    /// Round the least absolute value downward. An interval containing
    /// zero has mignitude positive zero.
    ///
    /// # Errors
    ///
    /// The mignitude must fit the context.
    pub fn mignitude_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let zero = Decimal::ZERO;
        let near = if self.contains_zero() {
            &zero
        } else if self.lo.cmp_mag(&self.hi).is_gt() {
            &self.hi
        } else {
            &self.lo
        };
        directed(cx, Floor, |c| c.abs(near))
    }

    /// Enclose the absolute values of the interval.
    ///
    /// # Errors
    ///
    /// Both [`Self::mignitude_with`] and [`Self::magnitude_with`]
    /// must fit the supplied context.
    pub fn abs_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(self.mignitude_with(cx)?, self.magnitude_with(cx)?)
    }

    /// Round the arithmetic midpoint once to nearest, ties to even.
    /// The sum and difference of the endpoints need not fit. A valid
    /// midpoint belongs to this interval and can equal either endpoint.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on overflow, insufficient
    /// storage or a rounded midpoint outside the original interval.
    /// This can occur when neither endpoint fits the requested precision.
    pub fn midpoint_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        const HALF: Decimal = Decimal::new(5, 1);
        let mid = directed(cx, Rounding::HalfEven, |c| {
            if self.is_singleton() {
                // Cancellation of opposite zero signs gives +0.
                if self.lo.is_sign_negative() != self.hi.is_sign_negative() {
                    return c.round(&Decimal::ZERO);
                }
                return c.round(&self.lo);
            }
            // A zero at a distant scale need not force exact padding.
            if self.lo.is_zero() {
                return c.mul(&self.hi, &HALF);
            }
            if self.hi.is_zero() {
                return c.mul(&self.lo, &HALF);
            }
            c.mul_add_mul(&self.lo, &HALF, &self.hi, &HALF)
        })?;
        if mid < self.lo || mid > self.hi {
            return Err(ConversionError::Range);
        }
        Ok(mid)
    }

    /// Round the greatest distance to [`Self::midpoint_with`] upward.
    /// The midpoint rounds to nearest, ties to even, regardless of
    /// the caller's rounding mode. The radius covers its rounding error.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the rounded midpoint
    /// lies outside the interval, even for a singleton, or if the
    /// midpoint or an endpoint distance exceeds arithmetic limits.
    pub fn radius_with(&self, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let mid = self.midpoint_with(cx)?;
        if self.is_singleton() {
            return directed(cx, Ceiling, |c| c.round(&Decimal::ZERO));
        }
        if mid.is_zero() {
            return self.magnitude_with(cx);
        }
        let left = directed(cx, Ceiling, |c| {
            if self.lo.is_zero() {
                c.abs(&mid)
            } else {
                c.sub(&mid, &self.lo)
            }
        })?;
        let right = directed(cx, Ceiling, |c| {
            if self.hi.is_zero() {
                c.abs(&mid)
            } else {
                c.sub(&self.hi, &mid)
            }
        })?;
        Ok(if left >= right { left } else { right })
    }

    /// Split into two strictly smaller closed intervals sharing the
    /// rounded midpoint. Return `None` if that midpoint is an endpoint.
    /// The two original outer endpoints are preserved exactly.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::from(100), Decimal::from(103))?;
    /// let mut cx = Context::new(3)?;
    /// let (a, b) = x.bisect_with(&mut cx)?.unwrap();
    /// assert_eq!(a.as_bounds().1, &Decimal::from(102));
    /// assert!(b.bisect_with(&mut cx)?.is_none());
    /// assert_eq!(a.hull(b), x);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates [`Self::midpoint_with`] errors, including insufficient
    /// precision to represent a point in this interval.
    pub fn bisect_with(&self, cx: &mut Context) -> Result<Option<(Self, Self)>, ConversionError> {
        let mid = self.midpoint_with(cx)?;
        if mid == self.lo || mid == self.hi {
            return Ok(None);
        }
        Ok(Some((
            Self {
                lo: self.lo.clone(),
                hi: mid.clone(),
            },
            Self {
                lo: mid,
                hi: self.hi.clone(),
            },
        )))
    }
}
