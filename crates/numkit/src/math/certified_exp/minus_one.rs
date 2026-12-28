//! Correct rounding for exp(x) − 1, including tiny corrections to x or −1.

use super::super::MATH_PLACES;
use crate::{Context, Decimal, Small};

/// Round x + d for 0 < d < min(10^x.exp, H), H = 10^(adj(x) − p − 1).
/// Every rounding boundary near x is a multiple of H, even one decade
/// closer to zero. The correction stays in the same open cell as this
/// proxy. Retain at most p + 2 digits before appending its guard digit.
fn positive_tail(cx: &mut Context, x: &Decimal) -> Decimal {
    let e = x.adjusted() - cx.p as i64 - 1;
    let (units, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(e - x.exp, false);
        (q, lost)
    };
    // If x is a negative grid point, move towards zero. Otherwise a
    // discarded nonzero fraction keeps |x + d| above the truncated |x|.
    let scaled = units.scale(1);
    let proxy = if x.neg && !lost {
        scaled.sub(&Small(1))
    } else {
        scaled.add(&Small(1))
    };
    cx.finish(Decimal::raw(x.neg, proxy, e - 1), false)
}

impl Context {
    /// Correctly round exp(x) − 1 in the context's rounding mode.
    /// Preserve signed zeros and apply the destination exponent limits.
    /// See [`Self::exp_m1_certified_with_limit`] for the work limit and
    /// [`Self::exp_m1`] for the guarded approximation.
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
        self.exp_m1_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::exp_m1_certified`], limiting working decimal places to
    /// the smaller of `max_precision` and 100,000. Exact products can use
    /// twice this many digits plus carry space. Subtraction near zero can
    /// require substantially more places than the requested precision.
    ///
    /// Handle zeros, infinities and NaNs before checking the budget. Other
    /// inputs need a finite-precision context and a budget at least as
    /// large as its precision. If the result and its conditions cannot be
    /// certified, return a quiet NaN and raise only
    /// [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn exp_m1_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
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
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let a = x.adjusted();
        // exp(3) > 10, so exp(x) is strictly below 10^(-p-1).
        if x.neg && *x <= -Decimal::from(3 * (self.p + 1)) {
            return positive_tail(self, &-Decimal::ONE);
        }
        if a > 18 {
            return self.overflow(false);
        }
        // This condition implies |x| < 1/2. The positive second-order
        // remainder is less than x², hence below both grid spacings.
        if 2 * (a + 1) <= x.exp.min(a - self.p as i64 - 1) {
            return positive_tail(self, x);
        }
        if a <= -(limit as i64) {
            // At every allowed resolution the reduced argument has a
            // zero lower bound, leaving one endpoint exactly at exp(0).
            return self.limit();
        }
        let start = self.p + 12 + a.unsigned_abs() as usize;
        self.refine_exp(x, start, limit, |work, endpoint| {
            work.sub(endpoint, &Decimal::ONE)
        })
    }
}
