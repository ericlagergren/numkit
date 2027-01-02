//! Principal inverse sine and cosine in units of π.

use num_integer::Integer;

use super::{Bounds, angle, circle, decide, finer};
use crate::{BigUint, Context, Decimal, coeff::ten};

/// Half a unit, used for endpoints and the rational interior cases.
const HALF: Decimal = Decimal::new(5, 1);

/// Enclose |x|·10^(places−a). Callers use either its adjusted exponent
/// or the preceding even exponent, so the shift is at most places+1.
fn scaled(x: &Decimal, places: usize, a: i64) -> Bounds {
    let shift = x.exp - a + places as i64;
    let (n, lost) = if shift < 0 {
        let (n, lost, _) = x.coeff.discard(-shift, false);
        (n.big(), lost)
    } else {
        (x.coeff.scale(shift as usize).big(), false)
    };
    Bounds {
        hi: &n + u8::from(lost),
        lo: n,
    }
}

/// Tiny positive angle acos(1−d) = 2 asin(√(d/2)). If a=floor(adj(d)/2),
/// then 1 ≤ d·10^(−2a) < 100 for both even and odd adjusted exponents.
fn near_one(d: &Decimal, w: usize) -> (Bounds, i64) {
    let a = d.adjusted().div_euclid(2);
    let square = scaled(d, 2 * w, 2 * a);
    let lo = (square.lo << 1usize).sqrt();
    let hi = (square.hi << 1usize).sqrt();
    // One unit for the integer root. One more for the correction
    // 0 < acos(1−d)−√(2d) < d·√(2d)/2, since √(2d)·10^−a < 15
    // and d·10^w < 1/10.
    (Bounds { lo, hi: hi + 2u8 }, a - w as i64)
}

/// Divide unrounded radian endpoints by opposite endpoints for π.
/// Keep a separate exponent for angles too small for the absolute grid.
fn normalized(
    x: &Decimal,
    cosine: bool,
    distance: Option<&Decimal>,
    w: usize,
) -> Option<(Bounds, i64)> {
    let a = x.adjusted();
    let (radians, exp) = if !cosine && 2 * i128::from(a) + 3 <= -(w as i128) {
        // 0 < asin(u)−u < u³ for 0 < u < 1/2. One unit at 10^(a−w)
        // covers the correction to u = |x|.
        let mut small = scaled(x, w, a);
        small.hi += 1u8;
        (small, a - w as i64)
    } else if let Some(d) = distance
        && d.adjusted() + 2 <= -(w as i64)
    {
        near_one(d, w)
    } else {
        (angle(x, w, cosine), -(w as i64))
    };
    let scale = ten(w);
    let pi = circle(w, 1, 1);
    if pi.lo == BigUint::ZERO {
        return None;
    }
    let range = Bounds {
        lo: radians.lo * &scale / pi.hi,
        hi: (radians.hi * scale).div_ceil(&pi.lo),
    };
    Some((range, exp))
}

impl Context {
    /// Correctly round asin(x)/π on [−1, 1]. Both signed zeros
    /// preserve their sign with destination clamping.
    ///
    /// Rational results are exact fractions. At ±½, repeating quotients
    /// follow [`Self::div`] including invalid operation in an exact
    /// context. For other inputs the working places grow until directed
    /// bounds decide the result and its conditions, and an exact context
    /// gives a quiet NaN and raises only
    /// [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(5)?;
    /// assert_eq!(cx.asin_pi_certified(&Decimal::new(5, 1)).to_string(), "0.16667");
    /// assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn asin_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_inverse_turn(x, false)
    }

    /// Correctly round acos(x)/π on [−1, 1]. At one return positive
    /// zero. At minus one return one. See [`Self::asin_pi_certified`]
    /// for the work and exact contexts.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(4)?;
    /// assert_eq!(cx.acos_pi_certified(&-Decimal::ONE), Decimal::ONE);
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn acos_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_inverse_turn(x, true)
    }

    /// For a rational half-turn answer, twice x is both rational and
    /// an algebraic integer. Remove all five possibilities first.
    fn certified_inverse_turn(&mut self, x: &Decimal, cosine: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        let side = x.cmp_mag(&Decimal::ONE);
        if side.is_gt() {
            return self.invalid();
        }
        if x.is_zero() {
            return if cosine {
                self.round(&HALF)
            } else {
                self.round(x)
            };
        }
        if side.is_eq() {
            return if !cosine {
                self.round(&HALF.with_sign(x.neg))
            } else if x.neg {
                self.round(&Decimal::ONE)
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        let half = x.cmp_mag(&HALF);
        if half.is_eq() {
            return if cosine {
                self.div(&Decimal::from(if x.neg { 2 } else { 1 }), &Decimal::from(3))
            } else {
                self.div(&Decimal::ONE.with_sign(x.neg), &Decimal::from(6))
            };
        }

        if !self.refinable() {
            return self.limit();
        }
        if cosine && x.adjusted() <= -(self.p as i64) - 3 {
            // The displacement from 1/2 is at most |x|.
            return self.near(&HALF, !x.neg);
        }
        let mut distance = None;
        if half.is_gt() {
            let mut exact = Self::UNLIMITED;
            let d = exact.sub(&Decimal::ONE, &x.abs());
            if !exact.status().is_empty() || !d.is_finite() || d.is_zero() {
                return self.limit();
            }
            if cosine && !x.neg {
                distance = Some(d);
            } else if d.adjusted() <= -2 * self.p as i64 - 5 {
                // The normalized distance from the endpoint is at most
                // √d, strictly inside the adjacent open half-spacing.
                return if cosine {
                    self.near(&Decimal::ONE, true)
                } else {
                    self.near(&HALF.with_sign(x.neg), !x.neg)
                };
            }
        }
        let mut w = self.p + 16;
        loop {
            if let Some((range, exp)) = normalized(x, cosine, distance.as_ref(), w)
                && let Some(value) = decide(self, range, !cosine && x.neg, exp, false)
            {
                return value;
            }
            let Some(next) = finer(w) else {
                return self.limit();
            };
            w = next;
        }
    }
}
