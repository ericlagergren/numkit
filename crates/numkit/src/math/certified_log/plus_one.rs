//! Correctly rounded logarithm of one plus a decimal.

mod scaled;

use super::bounds;
use crate::{BigInt, Context, Decimal, Status, math::correction};

/// Bound ln(1 + x) in units of 10^-places, given x > −1 and x ≠ 0.
fn shifted(x: &Decimal, places: usize) -> Option<(BigInt, BigInt)> {
    if x.adjusted() >= places as i64 {
        // 0 < ln(1 + 1/x) < 1/x ≤ 10^-places. Do not form 1 + x
        // near the largest supported exponent.
        let (lo, hi) = bounds(x, places, false);
        return Some((lo, hi + 1u8));
    }

    // The exact sum is no longer than the digits of x and the working
    // places. Keeping all of it avoids cancellation next to −1.
    let mut exact = Context::UNLIMITED;
    let sum = exact.add(&Decimal::ONE, x);
    sum.is_finite().then(|| bounds(&sum, places, false))
}

impl Context {
    /// Correctly round ln(1 + x) in the context's rounding mode.
    /// Preserve signed zero within the context's exponent limits. At −1
    /// return negative infinity and raise [`Status::DIVISION_BY_ZERO`].
    /// Below −1 return a quiet NaN and raise [`Status::INVALID_OPERATION`].
    /// See [`Self::ln_certified`] for the work and exact contexts and
    /// [`Self::ln_1p`] for the guarded approximation.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// let z = cx.ln_1p_certified(&Decimal::new(1, 30));
    /// assert_eq!(z.to_string(), "9.999E-31");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn ln_1p_certified(&mut self, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if *x == -Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return -Decimal::INFINITY;
        }
        if *x < -Decimal::ONE {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY;
        }
        if x.is_zero() {
            return self.round(x);
        }
        if !self.refinable() {
            return self.limit();
        }
        if correction::tiny(x, self.p) {
            // Integrating t/(1+t) from 0 to x gives a strictly positive
            // correction x − ln(1+x), smaller than x² on |x| < 1/2.
            return correction::round(self, x, true);
        }
        // Beyond the test above the precision and the digits of x bound
        // the leading zeros that the working places have to cover.
        let start = self.p + 16 + x.adjusted().min(0).unsigned_abs() as usize;
        self.refine_log(start, Self::MAX_PRECISION, |places| shifted(x, places))
    }
}
