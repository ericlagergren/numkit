//! Decimal ball roots with guarded input endpoints.

use super::{
    Ball, Context, ConversionError, Decimal, Floor, Interval, directed, division::guarded,
};

impl Ball<Decimal> {
    /// Enclose real nth roots by rounding the endpoint images outward
    /// and accounting for any error in the new midpoint. Nonzero radii
    /// use guarded input endpoints, with the full decimal exponent
    /// range and up to four extra digits.
    ///
    /// # Errors
    ///
    /// The restrictions of [`Interval::nth_root_with`] apply. The
    /// guarded endpoints and recentered result must also fit.
    pub fn nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        self.root_ball(n, false, cx)
    }

    /// Enclose the real cube root. See [`Self::nth_root_with`].
    ///
    /// # Errors
    ///
    /// Endpoint and midpoint arithmetic must fit their respective
    /// contexts and the integer root budget.
    pub fn cbrt_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.nth_root_with(3, cx)
    }

    /// Enclose reciprocal nth roots directly on a ball avoiding zero.
    /// Endpoint preparation and recentering follow [`Self::nth_root_with`].
    ///
    /// # Errors
    ///
    /// The restrictions of [`Interval::recip_nth_root_with`] apply.
    /// A nonzero endpoint rounded to zero in the guarded context or
    /// an unrepresentable output gives [`ConversionError::Range`].
    pub fn recip_nth_root_with(&self, n: u32, cx: &mut Context) -> Result<Self, ConversionError> {
        self.root_ball(n, true, cx)
    }

    /// Validate the exact domain first. Do not round a singleton
    /// before applying the root, even at the caller's exponent limits.
    fn root_ball(
        &self,
        n: u32,
        reciprocal: bool,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        if n == 0 || (n.is_multiple_of(2) && self.center < self.radius) {
            return Err(ConversionError::Invalid);
        }
        if reciprocal && !self.center.cmp_mag(&self.radius).is_gt() {
            return Err(ConversionError::DivisionByZero);
        }
        let input = if self.is_singleton() {
            if self.center.is_zero() {
                let center = directed(cx, Floor, |c| c.nth_root(&self.center, n))?;
                return Self::new(center, cx.round(&Decimal::ZERO));
            }
            Interval::singleton(self.center.clone())?
        } else {
            guarded(cx, |_, work| self.interval_with(work))?
        };
        let output = if reciprocal {
            if input.contains_zero() {
                return Err(ConversionError::Range);
            }
            input.recip_nth_root_with(n, cx)?
        } else {
            input.nth_root_with(n, cx)?
        };
        Self::from_interval_with(output, cx)
    }
}
