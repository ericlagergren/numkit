//! Certified log-sum-exp. Keep the correction's exponent separate from
//! the larger argument until the final directed enclosure is projected.

use crate::{
    Context, Decimal, Rounding, Small, Status,
    math::{MATH_PLACES, certified_log},
};

/// Enclose exp(g) for a nonpositive directed endpoint g. For an
/// unbounded or extremely negative lower endpoint, zero suffices.
/// The caller handles this case on the upper side before refinement.
fn exponential(g: &Decimal, w: usize) -> Option<(Decimal, Decimal)> {
    if g.is_zero() {
        return Some((Decimal::ONE, Decimal::ONE));
    }
    if g.is_infinite() || g.adjusted() > 18 {
        return Some((Decimal::ZERO, Decimal::ONE));
    }
    super::bounds(g, w)
}

/// Bound ln(1+t) for 0 <= t <= 1. A tiny t can carry a raw exponent
/// far below the minimum destination exponent.
fn correction(mut t: Decimal, w: usize, up: bool) -> Option<Decimal> {
    if t.is_zero() {
        return Some(t);
    }
    if t.adjusted() < -(w as i64) {
        // Integrating 1/(1+s) gives t(1−10^-w) <= ln(1+t) <= t.
        // Multiplication leaves the tail's scale intact.
        if !up {
            t.coeff = t.coeff.mul(&Small(1).scale(w).sub(&Small(1)));
            t.exp -= w as i64;
        }
        return Some(t);
    }
    // The exponential endpoint has at most w+1 significant digits.
    // Align exactly here, even if the following logarithm is tiny.
    if t.exp > 0 || t.exp < -((2 * w) as i64) {
        return None;
    }
    t.coeff = t.coeff.add(&Small(1).scale((-t.exp) as usize));
    let (lo, hi) = certified_log::bounds(&t, w, false);
    let mut y = Decimal::from(if up { hi } else { lo });
    y.exp = -(w as i64);
    Some(y)
}

/// Ordered exponential and logarithm endpoints. Equal ends need
/// only one exponential enclosure.
fn corrections(lo: &Decimal, hi: &Decimal, w: usize) -> Option<(Decimal, Decimal)> {
    let (left, mut right) = exponential(lo, w)?;
    if lo != hi {
        right = exponential(hi, w)?.1;
    }
    Some((correction(left, w, false)?, correction(right, w, true)?))
}

impl Context {
    /// Correctly round ln(exp(x) + exp(y)) in the caller's rounding mode.
    /// Negative infinity is an identity, positive infinity dominates,
    /// and NaNs propagate first. See [`Self::logaddexp_certified_with_limit`]
    /// for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(6)?.with_rounding(Rounding::Ceiling);
    /// let x = Decimal::from(10_000);
    /// assert_eq!(cx.logaddexp_certified(&x, &x).to_string(), "10000.7");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn logaddexp_certified(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.logaddexp_certified_with_limit(x, y, MATH_PLACES)
    }

    /// As [`Self::logaddexp_certified`], limiting working places to the
    /// smaller of `max_precision` and 100,000. Exact products can use
    /// twice this many digits plus carry space. Subtraction and final
    /// addition may also need the full input coefficients.
    ///
    /// Nonfinite arguments bypass the budget. Two finite inputs require
    /// a finite-precision context and at least the destination precision.
    /// Unresolved rounding and budget failures return a quiet NaN and
    /// raise only [`Status::INSUFFICIENT_STORAGE`].
    pub fn logaddexp_certified_with_limit(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        let (a, b) = if x >= y { (x, y) } else { (y, x) };
        if a.is_infinite() || b.is_infinite() {
            return self.round(a);
        }
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let mut w = (self.p + 24).min(limit);
        loop {
            let mut gap = Self {
                p: w,
                rounding: Rounding::Ceiling,
                ..Self::DEFAULT
            };
            let hi = gap.sub(b, a);
            if hi.is_nan() {
                return self.limit();
            }
            if !hi.is_zero() && (hi.is_infinite() || hi.adjusted() > 18) {
                // g <= −10^19 gives 0 < ln(1+exp(g)) < 10^(−4·10^18)
                // since 10^2 < e^5. Even the finest Decimal quantum,
                // and every destination grid including Etiny, is above
                // 10^(−2·10^18). Preserve the open side of a.
                return if a.is_zero() {
                    self.extreme(false, false)
                } else {
                    self.near(a, false)
                };
            }
            gap.rounding = Rounding::Floor;
            let lo = gap.sub(b, a);
            if lo.is_nan() {
                return self.limit();
            }
            if let Some((left, right)) = corrections(&lo, &hi, w) {
                let mut work = *self;
                work.clear_status();
                let lower = work.add(a, &left);
                let flags = work.clear_status();
                let upper = work.add(a, &right);
                // A rational result would give a nonzero polynomial
                // relation in exp(1/D) after clearing denominators D
                // and negative powers. That number is transcendental.
                if flags.contains(Status::INEXACT)
                    && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
                    && flags == work.status()
                    && lower.total_cmp(&upper).is_eq()
                {
                    self.raise(flags);
                    return lower;
                }
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
