//! Certified arctangent and polar angles in units of π.

use core::cmp::Ordering;

use num_integer::Integer;
use num_traits::CheckedSub;

use super::{Bounds, MATH_PLACES, circle, decide, finite, quotient, ten};
use crate::{BigUint, Context, Decimal};

/// Exact magnitude on the vertical axis.
const HALF: Decimal = Decimal::new(5, 1);

/// The exact nearest axis or diagonal supplies the rounding side
/// when more places would merely reproduce the same fraction.
fn nearby(
    cx: &mut Context,
    y: &Decimal,
    x: &Decimal,
    gap: i64,
    limit: usize,
    diagonal: Decimal,
) -> Option<Decimal> {
    let large = cx.p as i64 + 3;
    if gap > large {
        // The smaller ratio is below 10^(−p−3). Its normalized
        // arctangent lies strictly between zero and the ratio.
        return Some(cx.near(&HALF.with_sign(y.neg), y.neg ^ !x.neg));
    }
    if gap < -large && x.neg {
        return Some(cx.near(&Decimal::ONE.with_sign(y.neg), !y.neg));
    }

    let k = cx.p + 2;
    if gap.unsigned_abs() > 1 || limit < k {
        return None;
    }
    let smaller_y = y.cmp_mag(x).is_lt();
    let (n, d) = if smaller_y { (y, x) } else { (x, y) };
    let t = quotient(n, d, k - gap.unsigned_abs() as usize, k);
    // t <= 1 exactly. By the unit slope bound, if t >= 1−3·10^−k
    // the magnitude differs from the diagonal by < 10^−k. The exact
    // comparison above determines the side even if p = 1 (a tie).
    if t.lo + 3u8 < ten(k) {
        return None;
    }
    Some(cx.near(&diagonal.with_sign(y.neg), y.neg ^ smaller_y ^ x.neg))
}

/// Enclose the polar angle without rounding either the radian angle
/// or π to destination precision.
fn normalized(y: &Decimal, x: &Decimal, gap: i64, w: usize) -> Option<(Bounds, i64)> {
    let (angle, exponent) = if !x.neg && 2 * i128::from(gap) + 3 <= -(w as i128) {
        // For t = |y/x| < 10^(gap+1), 0 < t−atan(t) < t³/3.
        // The correction is less than one 10^(gap−w) grid unit.
        let mut t = quotient(y, x, w, w);
        t.lo = t.lo.checked_sub(&BigUint::from(1u8))?;
        (t, gap - w as i64)
    } else {
        (finite(y, x, w), -(w as i64))
    };
    let scale = ten(w);
    let pi = circle(w, 1, 1);
    if pi.lo == BigUint::ZERO {
        return None;
    }
    let ratio = Bounds {
        lo: angle.lo * &scale / pi.hi,
        hi: (angle.hi * scale).div_ceil(&pi.lo),
    };
    Some((ratio, exponent))
}

impl Context {
    /// Correctly round atan(x)/π. Signed zeros give the corresponding
    /// signed zero, infinities give ±½ and ±1 give ±¼.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(5)?;
    /// assert_eq!(cx.atan_pi_certified(&-Decimal::ONE), Decimal::new(-25, 2));
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.atan_pi_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::atan_pi_certified`] with the budget and exhaustion
    /// behavior of [`Self::atan2_pi_certified_with_limit`].
    pub fn atan_pi_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.atan2_pi_certified_with_limit(x, &Decimal::ONE, max_precision)
    }

    /// Correctly round atan2(y, x)/π in [−1, 1]. The sign of y
    /// distinguishes both sides of the negative axis. Axes and
    /// diagonals round directly from exact fractions.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(1)?.with_rounding(Rounding::HalfEven);
    /// assert_eq!(cx.atan2_pi_certified(&Decimal::ONE, &-Decimal::ONE), Decimal::new(8, 1));
    /// assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan2_pi_certified(&mut self, y: &Decimal, x: &Decimal) -> Decimal {
        self.atan2_pi_certified_with_limit(y, x, MATH_PLACES)
    }

    /// As [`Self::atan2_pi_certified`], limiting working decimal places to
    /// the smaller of `max_precision` and 100,000. Exact products may use
    /// twice this many places plus carry space. NaNs, axes, diagonals and
    /// infinite inputs bypass the budget. Other cases require a finite
    /// precision within the limit. Unresolved rounding or exhaustion returns
    /// a quiet NaN and raises only [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn atan2_pi_certified_with_limit(
        &mut self,
        y: &Decimal,
        x: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        if let Some(nan) = self.nan(&[y, x]) {
            return nan;
        }
        if y.is_zero() || (x.is_infinite() && y.is_finite()) {
            let axis = if x.neg { Decimal::ONE } else { Decimal::ZERO };
            return self.round(&axis.with_sign(y.neg));
        }
        if x.is_zero() || (y.is_infinite() && x.is_finite()) {
            return self.round(&HALF.with_sign(y.neg));
        }
        let diagonal = Decimal::new(if x.neg { 75 } else { 25 }, 2);
        if y.is_infinite() || y.cmp_mag(x) == Ordering::Equal {
            return self.round(&diagonal.with_sign(y.neg));
        }
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let gap = y.adjusted() - x.adjusted();
        if let Some(value) = nearby(self, y, x, gap, limit, diagonal) {
            return value;
        }

        // If θ/π were rational, 2cos(2θ) would be both a rational
        // number and an algebraic integer. The only finite rational
        // slopes allowed are 0 and ±1, already handled above.
        let mut w = (self.p + 16).min(limit);
        loop {
            if let Some((angle, exp)) = normalized(y, x, gap, w)
                && let Some(value) = decide(self, angle, y.neg, exp, false)
            {
                return value;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
