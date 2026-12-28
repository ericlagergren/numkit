//! Principal inverse sine and cosine via nonnegative half-angle ratios.

mod turn;

use num_integer::Integer;

use super::{Bounds, MATH_PLACES, circle, decide, difference, tiny, unit, unit_angle};
use crate::{BigUint, Context, Decimal, coeff::ten};

/// For a = uB in [0,B] and r = B√(1−u²), enclose the tangent of the
/// half angle. The sine ratio is a/(B+r), the cosine ratio r/(B+a).
/// Both denominators are at least B, including at the endpoints.
fn half(a: &BigUint, scale: &BigUint, cosine: bool) -> Bounds {
    let square = (scale - a) * (scale + a);
    let lo = square.sqrt();
    let hi = &lo + u8::from(&lo * &lo < square);
    if cosine {
        let d = scale + a;
        Bounds {
            lo: lo * scale / &d,
            hi: (hi * scale).div_ceil(&d),
        }
    } else {
        let n = a * scale;
        Bounds {
            lo: &n / (scale + hi),
            hi: n.div_ceil(&(scale + lo)),
        }
    }
}

/// For u in (0,1) the sine ratio increases and the cosine ratio
/// decreases. Evaluate both rounded input endpoints if necessary.
fn angle(x: &Decimal, w: usize, cosine: bool) -> Bounds {
    let u = unit(x, w);
    let scale = ten(w);
    let mut t = half(&u.lo, &scale, cosine);
    if u.lo != u.hi {
        let other = half(&u.hi, &scale, cosine);
        if cosine {
            t.lo = other.lo;
        } else {
            t.hi = other.hi;
        }
    }
    let mut range = unit_angle(t, w);
    range.lo <<= 1usize;
    range.hi <<= 1usize;
    if cosine && x.neg {
        difference(circle(w, 1, 1), range)
    } else {
        range
    }
}

impl Context {
    /// Correctly round the principal inverse sine in radians on [−1,1].
    /// Preserve signed zeros with destination clamping. See
    /// [`Self::asin_certified_with_limit`] for work limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.asin_certified(&Decimal::new(5, 1)).to_string(), "0.52360");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn asin_certified(&mut self, x: &Decimal) -> Decimal {
        self.asin_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::asin_certified`], limiting working decimal places to
    /// `max_precision`, capped at 100,000. NaNs, invalid arguments and
    /// exact zeros bypass the budget. Other inputs need a finite precision
    /// within the budget. Failure to certify the result and its conditions
    /// returns a quiet NaN and raises only [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn asin_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_arc(x, max_precision, false)
    }

    /// Correctly round the principal inverse cosine in radians on [−1,1].
    /// Near one, compute the small angle directly using a half-angle
    /// identity. At one return positive zero with destination clamping.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.acos_certified(&Decimal::new(5, 1)).to_string(), "1.0471");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn acos_certified(&mut self, x: &Decimal) -> Decimal {
        self.acos_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::acos_certified`], with the same work and exhaustion
    /// policy as [`Self::asin_certified_with_limit`]. Inputs extremely
    /// close to one may require places through the first differing digit.
    pub fn acos_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_arc(x, max_precision, true)
    }

    /// Check the exact input domain before truncation. Every nonzero
    /// answer is transcendental, so exact endpoint flags cannot decide it.
    fn certified_arc(&mut self, x: &Decimal, limit: usize, cosine: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        let side = x.cmp_mag(&Decimal::ONE);
        if side.is_gt() {
            return self.invalid();
        }
        if cosine && side.is_eq() && !x.neg {
            return self.round(&Decimal::ZERO);
        }
        if !cosine && x.is_zero() {
            return self.round(x);
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let mut w = self.p + 16;
        if !cosine && side.is_lt() {
            if let Some(value) = tiny(self, x, false) {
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
            let range = if side.is_eq() || x.is_zero() {
                // Negative cosine endpoint gives π. The two sine
                // endpoints and either cosine zero input use π/2.
                circle(w, 1, if cosine && side.is_eq() { 1 } else { 2 })
            } else {
                angle(x, w, cosine)
            };
            if let Some(value) = decide(self, range, !cosine && x.neg, -(w as i64), false) {
                return value;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
