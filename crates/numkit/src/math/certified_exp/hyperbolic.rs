//! Correctly rounded hyperbolic sine and cosine from exponential bounds.

use super::{quotient, signed_bounds};
use crate::{Context, Decimal, MAX_EXPONENT, Small, Status, math::MATH_PLACES};

/// Increase |x| by a positive tail smaller than the input quantum and
/// the unit at p + 2 digits. Truncating to that width keeps all guards.
/// Any omitted input fraction plus the correction is still below one
/// such unit, so a single sticky bit represents both.
fn outward_tail(cx: &mut Context, x: &Decimal) -> Decimal {
    let e = x.adjusted() - cx.p as i64 - 1;
    let m = if x.exp >= e {
        x.coeff.scale((x.exp - e) as usize)
    } else {
        x.coeff.discard(e - x.exp, false).0
    };
    cx.finish(Decimal::raw(x.neg, m, e), true)
}

/// Both (z − 1/z)/2 and (z + 1/z)/2 increase on z ≥ 1. Round the
/// reciprocal outward before the exact division by two, then try both
/// endpoints in the destination. Negating sinh reverses their order.
fn decide(mut work: Context, x: &Decimal, cosine: bool, w: usize) -> Option<(Decimal, Status)> {
    let (lo, hi) = signed_bounds(x, w, false)?;
    let negative = !cosine && x.neg;
    let mut project = |z: Decimal, upper: bool| {
        // Reject overly coarse bounds before subtracting exponents.
        // With d ≤ w + 1 the gap |2e + d + w| then fits easily in i64.
        if z.exp.unsigned_abs() > 2 * MAX_EXPONENT as u64 {
            return None;
        }
        // z = m × 10^e. Rounding 10^(d+w) / m leaves at least w
        // significant digits in 1/z, with the exponent kept separately.
        let places = w + z.precision();
        let unit = Small(1).scale(places);
        let reciprocal = quotient(&unit, &z.coeff, false, upper == cosine);
        let a = Decimal::raw(negative, z.coeff.mul(&Small(5)), z.exp - 1);
        let b = Decimal::raw(
            negative,
            reciprocal.mul(&Small(5)),
            -z.exp - places as i64 - 1,
        );
        work.clear_status();
        let y = if cosine {
            work.add(&a, &b)
        } else {
            work.sub(&a, &b)
        };
        let flags = work.status();
        if y.is_nan()
            || flags.intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
            || !flags.contains(Status::INEXACT)
        {
            return None;
        }
        Some((y, flags))
    };
    let (a, left) = project(lo, false)?;
    let (b, right) = project(hi, true)?;
    (left == right && a.total_cmp(&b).is_eq()).then_some((a, left))
}

impl Context {
    /// Correctly round the hyperbolic sine in the context's rounding
    /// mode. Signed zero and infinity retain their signs.
    /// See [`Self::sinh_certified_with_limit`] for the work limit.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.sinh_certified(&-Decimal::ONE).to_string(), "-1.176");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sinh_certified(&mut self, x: &Decimal) -> Decimal {
        self.sinh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sinh_certified`], with at most `max_precision` working
    /// decimal places capped at 100,000. Exact products and divisions
    /// can need twice this many digits plus carry space. NaNs, zeros
    /// and infinities bypass the limit. Other inputs need a finite
    /// context precision within the budget. If the rounding and flags
    /// cannot be certified, return a quiet NaN and raise only
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub fn sinh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_hyperbolic(x, false, max_precision)
    }

    /// Correctly round the hyperbolic cosine in the context's rounding
    /// mode. Either zero gives the context-rounded one. Either infinity
    /// gives positive infinity. See [`Self::cosh_certified_with_limit`].
    pub fn cosh_certified(&mut self, x: &Decimal) -> Decimal {
        self.cosh_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::cosh_certified`], with the same working budget and
    /// exhaustion behavior as [`Self::sinh_certified_with_limit`].
    pub fn cosh_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_hyperbolic(x, true, max_precision)
    }

    /// Handle exact cases and local inequalities before refinement.
    fn certified_hyperbolic(&mut self, x: &Decimal, cosine: bool, limit: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return Decimal::INFINITY.with_sign(!cosine && x.neg);
        }
        if x.is_zero() {
            return if cosine {
                self.round(&Decimal::ONE)
            } else {
                self.round(x)
            };
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        // exp(3) > 10. At and beyond this threshold even the smaller
        // magnitude (z − 1/z)/2 exceeds 10^(emax+1).
        if x.cmp_mag(&Decimal::from(3 * (self.emax + 2))).is_ge() {
            return self.overflow(!cosine && x.neg);
        }
        let a = x.adjusted();
        // For 0 < t < 1/2 the positive tails of cosh(t) and sinh(t)
        // beyond 1 and t are less than t² and t³ respectively.
        if cosine {
            if 2 * (a + 1) < -(self.p as i64) {
                return outward_tail(self, &Decimal::ONE);
            }
        } else if 3 * (a + 1) <= x.exp && 3 * (a + 1) < a - self.p as i64 {
            return outward_tail(self, x);
        }
        if a <= -(limit as i64) {
            // The exponential's lower endpoint remains exactly one.
            return self.limit();
        }

        let mut w = (self.p + 16 + a.unsigned_abs() as usize).min(limit);
        loop {
            if let Some((z, flags)) = decide(*self, x, cosine, w) {
                self.raise(flags);
                return z;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
