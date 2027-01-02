//! Directed radian sine, cosine and tangent. See docs/math/certified-trig.md.

mod burst;
mod turn;

use num_integer::Integer;
use num_traits::Signed;

use super::super::{constants::circle, finer, phase};
use crate::{
    BigUint, Context, Decimal, Small, Status,
    coeff::{fits, ten},
};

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
    /// Reduce x to a quadrant and a magnitude in radians in units of 10^-w.
    /// None means that w digits cannot decide the quadrant.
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
        self.bounds(neg, cosine, self.burst(w).as_ref())?
            .project(cx, w)
    }

    /// Try one joint evaluation on the grid used for phase reduction.
    fn burst(&self, w: usize) -> Option<burst::Pair> {
        burst::evaluate(&self.magnitude, w)
    }

    /// Retain the unrounded magnitude bounds for use in quotients.
    fn bounds(&self, neg: bool, cosine: bool, pair: Option<&burst::Pair>) -> Option<SignedBounds> {
        let (even, negative) = orientation(self.quadrant, self.negative, neg, cosine);
        let (mid, radius) = match pair {
            Some(b) => (
                if even { &b.cosine } else { &b.sine }.clone(),
                b.radius.clone(),
            ),
            None => series(&self.magnitude, &self.scale, even),
        };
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
        let pair = self.burst(w);
        let sine = self.bounds(neg, false, pair.as_ref())?;
        let cosine = self.bounds(neg, true, pair.as_ref())?;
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
    /// [`Self::sin_cos_certified`] for the work and exact contexts.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.sin_certified(&Decimal::ONE).to_string(), "0.84147");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sin_certified(&mut self, x: &Decimal) -> Decimal {
        self.certify_trig::<true, false>(x).0
    }

    /// Correctly round the cosine of a Decimal argument in radians.
    /// Only cosine must pass the rounding test. See
    /// [`Self::sin_cos_certified`] for the work and exact contexts.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.cos_certified(&Decimal::ONE).to_string(), "0.54031");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn cos_certified(&mut self, x: &Decimal) -> Decimal {
        self.certify_trig::<false, true>(x).1
    }

    /// Correctly round sine and cosine in radians, sharing phase
    /// reduction. Both components must pass the rounding test. NaNs
    /// propagate, infinities are invalid, and either zero gives the signed
    /// input and one, rounded in the destination context.
    ///
    /// Working places grow until directed bounds decide both results and
    /// their conditions. Reducing an argument with many integer digits
    /// needs about as many digits of π. If the allocator refuses that
    /// space, and in an exact context, return two quiet NaNs and raise only
    /// [`Status::INSUFFICIENT_STORAGE`].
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
        self.certify_trig::<true, true>(x)
    }

    /// Correctly round the tangent of a Decimal argument in radians.
    /// Require a definite cosine sign and divide unrounded enclosures.
    /// Signed zeros pass through destination rounding. See
    /// [`Self::sin_cos_certified`] for the work and exact contexts.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.tan_certified(&Decimal::ONE).to_string(), "1.5575");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn tan_certified(&mut self, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(x);
        }
        if !self.refinable() {
            return self.limit();
        }
        // The grid test implies u = |x| < 1/2. Integrate tan²(t)
        // from 0 to u, using |tan(t)| ≤ 8t/7, for 0 < tan(u) − u < u³.
        let a = x.adjusted();
        if let Some(t) = corrected(self, x, 3 * (i128::from(a) + 1), false) {
            return t;
        }
        if !self.reducible(x) {
            return self.limit();
        }
        let mut w = self.p + 16;
        loop {
            if let Some(t) = Angle::reduce(x, w).and_then(|angle| angle.tangent(self, w, x.neg)) {
                return t;
            }
            let Some(next) = finer(w) else {
                return self.limit();
            };
            w = next;
        }
    }

    /// An argument with k integer digits needs k + p digits of 2/π. Check
    /// that the allocator can supply them.
    pub(in crate::math) fn reducible(&self, x: &Decimal) -> bool {
        fits(x.adjusted().max(0) as u64 + self.p as u64)
    }

    /// Keep all speculative flags private, even when just one result
    /// needs another iteration or one was obtained from a tiny input.
    fn certify_trig<const SIN: bool, const COS: bool>(
        &mut self,
        x: &Decimal,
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
        if !self.refinable() {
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
        if (sine.is_none() || cosine.is_none()) && !self.reducible(x) {
            return (self.limit(), Decimal::NAN);
        }
        let mut w = self.p + 16;
        while sine.is_none() || cosine.is_none() {
            if let Some(angle) = Angle::reduce(x, w) {
                let pair = angle.burst(w);
                if sine.is_none() {
                    sine = angle
                        .bounds(x.neg, false, pair.as_ref())
                        .and_then(|bounds| bounds.project(&mut trial, w));
                }
                if cosine.is_none() {
                    cosine = angle
                        .bounds(x.neg, true, pair.as_ref())
                        .and_then(|bounds| bounds.project(&mut trial, w));
                }
            }
            let Some(next) = finer(w) else {
                break;
            };
            w = next;
        }
        if let (Some(s), Some(c)) = (sine, cosine) {
            self.raise(trial.status());
            (s, c)
        } else {
            (self.limit(), Decimal::NAN)
        }
    }
}
