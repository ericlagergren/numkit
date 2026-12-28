//! Integer enclosures for the principal arctangent. The error argument
//! and reference generator are in docs/math/certified-atan.md.

mod arcs;
mod polar;

use num_integer::Integer;
use num_traits::CheckedSub;

use super::{
    MATH_PLACES,
    constants::{Bounds, circle},
};
use crate::{BigUint, Context, Decimal, Small, Status, coeff::ten};

/// Subtract bounds on nonnegative quantities whose exact difference
/// is known to be nonnegative. Coarse bounds can overlap.
fn difference(a: Bounds, b: Bounds) -> Bounds {
    Bounds {
        lo: a.lo.checked_sub(&b.hi).unwrap_or_default(),
        hi: a.hi - b.lo,
    }
}

/// Enclose atan(n/d) in units of 1/B for B = 10^w and 0 ≤ n/d ≤ 1/2.
fn series(n: &BigUint, d: &BigUint, scale: &BigUint) -> Bounds {
    if *n == BigUint::ZERO {
        return Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::ZERO,
        };
    }
    // Work in units of 1/D for D = 2^bits > B. Rounding the argument
    // down loses less than one such unit since atan has slope at most 1.
    let bits = scale.bits() as usize;
    let mut power = (n << bits) / d;
    let square = (&power * &power) >> bits;
    let mut sum = BigUint::ZERO;
    let mut j = 0_u64;
    // The powers decrease by at least a factor of four per step. Each
    // negative term is bounded by its preceding positive term.
    while power != BigUint::ZERO {
        let term = &power / (2 * j + 1);
        if j.is_multiple_of(2) {
            sum += term;
        } else {
            sum -= term;
        }
        power = (power * &square) >> bits;
        j += 1;
    }
    // The power error E starts at 0 for the rounded argument and stays
    // below 2 since E' ≤ E/4 + 1/2 + 1. Each included term and the
    // alternating tail cost at most two units. Widen once for the input
    // and once on the upper side for the conversion back to decimal.
    let error = BigUint::from(2 * j + 3);
    let mid = (sum * scale) >> bits;
    Bounds {
        lo: mid.checked_sub(&error).unwrap_or_default(),
        hi: mid + error + 1_u8,
    }
}

/// Bound t = min(|x|, 1/|x|) on the grid 10^-w, avoiding large shifts
/// even for arguments close to the supported decimal exponent limits.
fn unit(x: &Decimal, w: usize) -> Bounds {
    let a = x.adjusted();
    if a >= w as i64 || a < -(w as i64) {
        return Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::from(1_u8),
        };
    }
    if a < 0 {
        let shift = x.exp + w as i64;
        let (q, tail) = if shift < 0 {
            let (q, tail, _) = x.coeff.discard(-shift, false);
            (q.big(), tail)
        } else {
            (x.coeff.scale(shift as usize).big(), false)
        };
        return Bounds {
            hi: &q + u8::from(tail),
            lo: q,
        };
    }
    // With r retained digits, |x| = (head + tail) × 10^(a+1-r).
    // Here 0 ≤ a < w and 1 ≤ r ≤ w+1, so 1 ≤ w-a-1+r ≤ 2w.
    let r = x.precision().min(w + 1);
    let cut = x.precision() - r;
    let (q, tail, _) = x.coeff.discard(cut as i64, false);
    let head = q.big();
    let n = ten(w - a as usize - 1 + r);
    Bounds {
        lo: &n / (&head + u8::from(tail)),
        hi: n.div_ceil(&head),
    }
}

/// Evaluate the lower endpoint of t, then use the unit slope bound for
/// the entire input width. Use the complementary angle above one.
fn bounds(x: &Decimal, w: usize) -> Bounds {
    if x.is_infinite() {
        return circle(w, 1, 2);
    }
    let angle = unit_angle(unit(x, w), w);
    if x.adjusted() >= 0 {
        difference(circle(w, 1, 2), angle)
    } else {
        angle
    }
}

/// Enclose the angle of t in [0,1] using a lower endpoint and a
/// Lipschitz allowance for the width. Both use the grid 10^-w.
fn unit_angle(t: Bounds, w: usize) -> Bounds {
    let scale = ten(w);
    let mut angle = if (&t.lo << 1usize) <= scale {
        series(&t.lo, &scale, &scale)
    } else {
        // atan(t) = π/4 − atan((1−t)/(1+t)), with ratio below 1/3.
        let small = series(&(&scale - &t.lo), &(&scale + &t.lo), &scale);
        difference(circle(w, 1, 4), small)
    };
    angle.hi += t.hi - t.lo;
    angle
}

/// For u = |x| > 0, atan moves inward and asin moves outward. In
/// either case the correction is positive and less than u³ for u < 1/2.
/// Require it below both the input quantum and the grid at p+2 digits.
/// An off-grid input then stays in the same open cell.
fn tiny(cx: &mut Context, x: &Decimal, inward: bool) -> Option<Decimal> {
    let a = x.adjusted();
    let e = a - cx.p as i64 - 1;
    if 3 * (i128::from(a) + 1) > i128::from(x.exp.min(e)) {
        return None;
    }
    let (q, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, tail, _) = x.coeff.discard(e - x.exp, false);
        (q, tail)
    };
    // Even a power of ten retains p+1 digits after the decrement.
    let m = if inward && !lost { q.sub(&Small(1)) } else { q };
    Some(cx.finish(Decimal::raw(x.neg, m, e), true))
}

/// Test both endpoint representations in the destination context.
/// Nonzero arctangents of rationals and the nonzero axis angles are
/// transcendental, so exact endpoints cannot certify the result.
/// A sticky input represents an open cell with an explicit guard digit.
fn decide(
    cx: &mut Context,
    range: Bounds,
    negative: bool,
    exp: i64,
    sticky: bool,
) -> Option<Decimal> {
    let endpoint = |m: BigUint| Decimal::raw(negative, m.into(), exp);
    let mut work = *cx;
    work.clear_status();
    let a = work.finish(endpoint(range.lo), sticky);
    let flags = work.clear_status();
    let b = work.finish(endpoint(range.hi), sticky);
    if flags.contains(Status::INEXACT)
        && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
        && flags == work.status()
        && a.total_cmp(&b).is_eq()
    {
        cx.raise(flags);
        Some(a)
    } else {
        None
    }
}

impl Context {
    /// Correctly round the principal arctangent in radians using the
    /// context's rounding mode. Infinities give the corresponding signed
    /// limit ±π/2. See [`Self::atan_certified_with_limit`] for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.atan_certified(&Decimal::ONE).to_string(), "0.78539");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan_certified(&mut self, x: &Decimal) -> Decimal {
        self.atan_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::atan_certified`], using at most `max_precision` working
    /// decimal places, capped at 100,000. Zeros and NaNs bypass the
    /// budget. Other inputs require a finite precision within the budget.
    /// If the result and conditions cannot be determined, return a quiet
    /// NaN and raise only [`Status::INSUFFICIENT_STORAGE`].
    pub fn atan_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return self.round(x);
        }
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let mut w = self.p + 16;
        if x.is_finite() && x.adjusted() < 0 {
            if let Some(value) = tiny(self, x, true) {
                return value;
            }
            let loss = x.adjusted().unsigned_abs();
            if loss > limit as u64 {
                return self.limit();
            }
            w += loss as usize;
        }
        w = w.min(limit);
        loop {
            if let Some(value) = decide(self, bounds(x, w), x.neg, -(w as i64), false) {
                return value;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
