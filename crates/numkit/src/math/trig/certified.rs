//! Directed radian sine, cosine and tangent. See docs/math/certified-trig.md.

mod turn;

use num_integer::Integer;
use num_traits::Signed;

use super::super::{MATH_PLACES, constants::circle, phase};
use crate::{Bid256, BigUint, Context, Decimal, Small, Status, coeff::ten};

/// One reduction shared by both series, in units of 1/B for B = 10^w.
struct Angle {
    /// Decimal grid denominator B.
    scale: BigUint,
    /// Quadrant before restoring the sign of the original input.
    quadrant: u8,
    /// Whether the reduced angle is below the quadrant axis.
    negative: bool,
    /// Approximate magnitude, at most B.
    magnitude: BigUint,
    /// Absolute phase error in decimal units.
    error: BigUint,
}

/// Return the parity of the reduced series and the final sign.
const fn orientation(quadrant: u8, below: bool, neg: bool, cosine: bool) -> (bool, bool) {
    let swap = quadrant & 1 != 0;
    let even = cosine ^ swap;
    let negative = (quadrant >= 2) ^ (cosine && swap) ^ (!even && below) ^ (!cosine && neg);
    (even, negative)
}

impl Angle {
    /// The caller limits w and the adjusted exponent before any expansion.
    fn reduce(x: &Decimal, w: usize) -> Option<Self> {
        let scale = ten(w);
        let shift = x.exp + w as i64;
        if x.adjusted() < 0 {
            // Direct radians below one. Drop at most one working unit.
            let magnitude = if shift < 0 {
                x.coeff.discard(-shift, false).0.big()
            } else {
                x.coeff.scale(shift as usize).big()
            };
            return Some(Self {
                scale,
                quadrant: 0,
                negative: false,
                magnitude,
                error: 1u8.into(),
            });
        }
        // Truncate once before the phase reducer if the operand has
        // excess fractional places. The retained exponent is at least
        // -w, so even the long fallback makes no further input cut.
        let cut = (-shift).max(0);
        let coeff = x.coeff.discard(cut, false).0;
        let (quadrant, offset) = phase::reduce(&coeff.big(), x.exp + cut, w)?;
        let pi = circle(w, 1, 2);
        // The offset differs by <2 quarter-turn units including the
        // input cut. Conversion to radians multiplies this by π/2 < 2.
        // |offset| ≤ B/2, so the entire π/2 width covers its error.
        // Allow one additional unit for the final division.
        let magnitude = offset.magnitude() * &pi.lo / &scale;
        let error = pi.hi - pi.lo + 5u8;
        Some(Self {
            scale,
            quadrant,
            negative: offset.is_negative(),
            magnitude,
            error,
        })
    }

    /// Restore quadrant, parity and sign before destination rounding.
    fn component(&self, cx: &mut Context, w: usize, neg: bool, cosine: bool) -> Option<Decimal> {
        self.bounds(neg, cosine)?.project(cx, w)
    }

    /// Retain the unrounded magnitude bounds for use in quotients.
    fn bounds(&self, neg: bool, cosine: bool) -> Option<SignedBounds> {
        let (even, negative) = orientation(self.quadrant, self.negative, neg, cosine);
        let (mid, radius) = series(&self.magnitude, &self.scale, even);
        let radius = radius + &self.error;
        if mid <= radius {
            return None;
        }
        Some(SignedBounds {
            negative,
            lo: &mid - &radius,
            hi: mid + radius,
        })
    }

    /// Divide outward only after both signs are determined. In
    /// particular, a denominator enclosing zero requires refinement.
    fn tangent(&self, cx: &mut Context, w: usize, neg: bool) -> Option<Decimal> {
        let sine = self.bounds(neg, false)?;
        let cosine = self.bounds(neg, true)?;
        SignedBounds {
            negative: sine.negative ^ cosine.negative,
            lo: sine.lo * &self.scale / cosine.hi,
            hi: (sine.hi * &self.scale).div_ceil(&cosine.lo),
        }
        .project(cx, w)
    }
}

/// An interval on one side of zero in units of 10^-w.
struct SignedBounds {
    /// Sign of every nonzero magnitude.
    negative: bool,
    /// Lower bound on the magnitude.
    lo: BigUint,
    /// Upper bound on the magnitude.
    hi: BigUint,
}

impl SignedBounds {
    /// Project a bound in units of 10^-w after excluding rational answers.
    fn project(self, cx: &mut Context, w: usize) -> Option<Decimal> {
        self.project_at(cx, -(w as i64))
    }

    /// Apply a separate exponent for tiny half-turn distances and their
    /// reciprocals. An exact endpoint projection cannot certify the result.
    fn project_at(self, cx: &mut Context, exponent: i64) -> Option<Decimal> {
        let Self { negative, lo, hi } = self;
        let endpoint = |m: BigUint| Decimal::raw(negative, m.into(), exponent);
        let mut trial = *cx;
        trial.clear_status();
        let a = trial.finish(endpoint(lo), false);
        let flags = trial.clear_status();
        let b = trial.finish(endpoint(hi), false);
        if flags.contains(Status::INEXACT)
            && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
            && flags == trial.status()
            && a.total_cmp(&b).is_eq()
        {
            cx.raise(flags);
            Some(a)
        } else {
            None
        }
    }
}

/// Sine (odd) or cosine (even) of 0 ≤ a/B ≤ 1. Compute at binary
/// scale D > B and convert back with an absolute error in decimal units.
fn series(a: &BigUint, scale: &BigUint, even: bool) -> (BigUint, BigUint) {
    let bits = scale.bits() as usize;
    let r = (a << bits) / scale;
    let square = (&r * &r) >> bits;
    let mut term = if even { BigUint::from(1u8) << bits } else { r };
    let mut sum = BigUint::ZERO;
    let mut j = 0u64;
    while term != BigUint::ZERO {
        if j.is_multiple_of(2) {
            sum += &term;
        } else {
            sum -= &term;
        }
        let n = 2 * j + u64::from(!even) + 1;
        term = ((term * &square) >> bits) / (n * (n + 1));
        j += 1;
    }
    // Each term shrinks by at least a factor of two. Relative to the
    // series at r/D, absolute term errors satisfy E' ≤ (E + 1)/2 + 1
    // in units of 1/D, hence stay below 3. Include the alternating
    // tail, input conversion by unit slope, and final decimal floor.
    ((sum * scale) >> bits, BigUint::from(3 * j + 5))
}

/// Round a magnitude displaced from |x| by less than 10^bound.
/// Require this below both an input quantum and one grid unit. An
/// off-grid anchor is then farther from either edge than the correction.
fn corrected(cx: &mut Context, x: &Decimal, bound: i128, inward: bool) -> Option<Decimal> {
    let e = x.adjusted() - cx.p as i64 - 1;
    if bound > i128::from(x.exp.min(e)) {
        return None;
    }
    let (q, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(e - x.exp, false);
        (q, lost)
    };
    let m = if inward && !lost { q.sub(&Small(1)) } else { q };
    Some(cx.finish(Decimal::raw(x.neg, m, e), true))
}

impl Context {
    /// Correctly round the sine of a Decimal argument in radians.
    /// Only sine must pass the rounding test. See
    /// [`Self::sin_cos_certified_with_limit`] for work and range limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.sin_certified(&Decimal::ONE).to_string(), "0.84147");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sin_certified(&mut self, x: &Decimal) -> Decimal {
        self.sin_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sin_certified`], with the working decimal place budget
    /// described by [`Self::sin_cos_certified_with_limit`].
    pub fn sin_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certify_trig::<true, false>(x, max_precision).0
    }

    /// Correctly round the cosine of a Decimal argument in radians.
    /// Only cosine must pass the rounding test. See
    /// [`Self::sin_cos_certified_with_limit`] for work and range limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.cos_certified(&Decimal::ONE).to_string(), "0.54031");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn cos_certified(&mut self, x: &Decimal) -> Decimal {
        self.cos_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::cos_certified`], with the working decimal place budget
    /// described by [`Self::sin_cos_certified_with_limit`].
    pub fn cos_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certify_trig::<false, true>(x, max_precision).1
    }

    /// Correctly round sine and cosine in radians, sharing phase
    /// reduction. Both components must pass the rounding test. See
    /// [`Self::sin_cos_certified_with_limit`] for work and range limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(5)?;
    /// let (s, c) = cx.sin_cos_certified(&Decimal::ONE);
    /// assert_eq!((s.to_string(), c.to_string()), ("0.84147".into(), "0.54030".into()));
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sin_cos_certified(&mut self, x: &Decimal) -> (Decimal, Decimal) {
        self.sin_cos_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sin_cos_certified`], limiting working decimal places to
    /// `max_precision`, capped at 100,000. NaNs propagate, infinities are
    /// invalid, and either zero gives the signed input and one, rounded
    /// in the destination context. These cases bypass the budget.
    ///
    /// Other inputs need a finite precision within the budget and an
    /// adjusted exponent at most 1,572,864. Phase reduction can require
    /// scratch proportional to the integer digits in addition to the
    /// fractional place budget. Outside these limits or if the value
    /// and conditions of either result remain undecided, return two quiet
    /// NaNs and raise only [`Status::INSUFFICIENT_STORAGE`]. The single
    /// operations return one NaN on failure and skip the other result.
    pub fn sin_cos_certified_with_limit(
        &mut self,
        x: &Decimal,
        max_precision: usize,
    ) -> (Decimal, Decimal) {
        self.certify_trig::<true, true>(x, max_precision)
    }

    /// Correctly round the tangent of a Decimal argument in radians.
    /// Require a definite cosine sign and divide unrounded enclosures.
    /// See [`Self::tan_certified_with_limit`] for work and range limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.tan_certified(&Decimal::ONE).to_string(), "1.5575");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn tan_certified(&mut self, x: &Decimal) -> Decimal {
        self.tan_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::tan_certified`], with the same place budget and input
    /// limits as [`Self::sin_cos_certified_with_limit`]. Signed zeros pass
    /// through destination rounding. An unresolved pole or projection
    /// yields a quiet NaN and adds only [`Status::INSUFFICIENT_STORAGE`].
    pub fn tan_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(x);
        }
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit || x.adjusted() > Bid256::EMAX {
            return self.limit();
        }
        // The grid test implies u = |x| < 1/2. Integrate tan²(t)
        // from 0 to u, using |tan(t)| ≤ 8t/7, for 0 < tan(u) − u < u³.
        let a = x.adjusted();
        if let Some(t) = corrected(self, x, 3 * (i128::from(a) + 1), false) {
            return t;
        }
        if a < -(limit as i64) {
            return self.limit();
        }
        let mut w = (self.p + 16).min(limit);
        loop {
            if let Some(t) = Angle::reduce(x, w).and_then(|angle| angle.tangent(self, w, x.neg)) {
                return t;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }

    /// Keep all speculative flags private, even when just one result
    /// needs another iteration or one was obtained from a tiny input.
    fn certify_trig<const SIN: bool, const COS: bool>(
        &mut self,
        x: &Decimal,
        limit: usize,
    ) -> (Decimal, Decimal) {
        if let Some(n) = self.nan(&[x]) {
            return (n.clone(), n);
        }
        if x.is_infinite() {
            return (self.invalid(), Decimal::NAN);
        }
        if x.is_zero() {
            let s = if SIN { self.round(x) } else { Decimal::ZERO };
            let c = if COS {
                self.round(&Decimal::ONE)
            } else {
                Decimal::ZERO
            };
            return (s, c);
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit || x.adjusted() > Bid256::EMAX {
            return (self.limit(), Decimal::NAN);
        }
        let mut trial = *self;
        trial.clear_status();
        let a = i128::from(x.adjusted()) + 1;
        // For 0 < u < 1 we have 0 < u − sin(u) < u³ and
        // 0 < 1 − cos(u) < u². Larger inputs fail the grid tests.
        let mut sine = if SIN {
            corrected(&mut trial, x, 3 * a, true)
        } else {
            Some(Decimal::ZERO)
        };
        let mut cosine = if COS {
            corrected(&mut trial, &Decimal::ONE, 2 * a, true)
        } else {
            Some(Decimal::ZERO)
        };
        // Even the finest grid would still contain zero for the
        // sine, and the small correction test was inconclusive.
        if sine.is_none() && x.adjusted() < -(limit as i64) {
            return (self.limit(), Decimal::NAN);
        }
        let mut w = (self.p + 16).min(limit);
        while sine.is_none() || cosine.is_none() {
            if let Some(angle) = Angle::reduce(x, w) {
                if sine.is_none() {
                    sine = angle.component(&mut trial, w, x.neg, false);
                }
                if cosine.is_none() {
                    cosine = angle.component(&mut trial, w, x.neg, true);
                }
            }
            if w == limit {
                break;
            }
            w = (2 * w).min(limit);
        }
        if let (Some(s), Some(c)) = (sine, cosine) {
            self.raise(trial.status());
            (s, c)
        } else {
            (self.limit(), Decimal::NAN)
        }
    }
}
