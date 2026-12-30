//! Correct rounding for exp(x) − 1, including tiny corrections to x or −1.

use crate::{Context, Decimal, math::correction};

impl Context {
    /// Correctly round exp(x) − 1 in the context's rounding mode.
    /// Preserve signed zeros and apply the destination exponent limits.
    /// Subtraction near zero can need substantially more working places
    /// than the requested precision. An exact context rejects nonzero
    /// finite inputs as [`Self::exp_certified`] does. See
    /// [`Self::exp_m1`] for the ordinary entry point.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Ceiling);
    /// let z = cx.exp_m1_certified(&Decimal::new(1, 30));
    /// assert_eq!(z.to_string(), "1.001E-30");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp_m1_certified(&mut self, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if x.neg {
                self.round(&-Decimal::ONE)
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            return self.round(x);
        }
        if !self.refinable() {
            return self.limit();
        }
        let a = x.adjusted();
        // exp(3) > 10, so exp(x) is strictly below 10^(-p-1).
        if x.neg && *x <= -Decimal::from(3 * (self.p + 1)) {
            return correction::round(self, &-Decimal::ONE, false);
        }
        if a > 18 {
            return self.overflow(false);
        }
        // This condition implies |x| < 1/2. The positive second-order
        // remainder is less than x², hence below both grid spacings.
        if correction::tiny(x, self.p) {
            return correction::round(self, x, false);
        }
        // The test above fails only if x has more than |a| digits or if
        // |a| is below about p, so the input bounds these places.
        let start = self.p + 12 + a.unsigned_abs() as usize;
        self.refine_exp(
            x,
            start,
            Self::MAX_PRECISION,
            super::signed_bounds,
            |work, endpoint| work.sub(endpoint, &Decimal::ONE),
        )
    }
}
