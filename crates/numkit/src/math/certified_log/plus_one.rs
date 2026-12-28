//! Correctly rounded logarithm of one plus a decimal.

mod scaled;

use super::{super::MATH_PLACES, bounds};
use crate::{BigInt, Context, Decimal, Rounding, Status, math::correction};

/// Bound ln(1 + x) in units of 10^-places, given x > −1 and x ≠ 0.
fn shifted(x: &Decimal, places: usize) -> Option<(BigInt, BigInt)> {
    if x.adjusted() >= places as i64 {
        // 0 < ln(1 + 1/x) < 1/x ≤ 10^-places. Do not form 1 + x
        // near the largest supported exponent.
        let (lo, hi) = bounds(x, places, false);
        return Some((lo, hi + 1u8));
    }

    // Round before addition to bound the size of a cancellation near
    // −1. The two directed roundings preserve inclusion.
    let shift = |rounding| {
        let mut work = Context {
            p: places,
            rounding,
            ..Context::DEFAULT
        };
        let input = work.round(x);
        work.add(&Decimal::ONE, &input)
    };
    let lo = shift(Rounding::Floor);
    if !lo.is_finite() || lo <= Decimal::ZERO {
        return None;
    }
    let hi = shift(Rounding::Ceiling);
    if !hi.is_finite() {
        return None;
    }
    let (left, right) = bounds(&lo, places, false);
    if lo == hi {
        Some((left, right))
    } else {
        Some((left, bounds(&hi, places, false).1))
    }
}

impl Context {
    /// Correctly round ln(1 + x) in the context's rounding mode.
    /// See [`Self::ln_1p_certified_with_limit`] for the domain and budget
    /// and [`Self::ln_1p`] for the guarded approximation.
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
        self.ln_1p_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::ln_1p_certified`], limiting working decimal places
    /// to the smaller of `max_precision` and 100,000. Preserve signed
    /// zero within the context's exponent limits. At −1 return negative
    /// infinity and raise [`Status::DIVISION_BY_ZERO`]. Below −1 return
    /// a quiet NaN and raise [`Status::INVALID_OPERATION`].
    ///
    /// Special values, domain checks and zeros bypass the budget.
    /// Remaining inputs require finite context precision and a budget
    /// at least that large. If the result and its conditions cannot be
    /// certified, return a quiet NaN and raise only
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub fn ln_1p_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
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
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        if correction::tiny(x, self.p) {
            // Integrating t/(1+t) from 0 to x gives a strictly positive
            // correction x − ln(1+x), smaller than x² on |x| < 1/2.
            return correction::round(self, x, true);
        }
        let a = x.adjusted();
        if a < -(limit as i64) {
            // The shifted argument still encloses one at the cap.
            return self.limit();
        }
        let start = self.p + 16 + a.min(0).unsigned_abs() as usize;
        self.refine_log(start, limit, |places| shifted(x, places))
    }
}
