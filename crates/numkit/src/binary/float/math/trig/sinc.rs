//! Sine, cosine and normalized sinc after exact half-turn reduction.

use super::{super::turn_pi_bounds, Context, Float};
use crate::{Rounding, Status};

/// Apply the corresponding directed π bound to a positive argument.
pub(super) fn angle(c: &mut Context, f: &Float, pi: &Float) -> Option<Float> {
    let angle = c.mul(f, pi);
    (angle.is_finite() && angle > Float::ZERO).then_some(angle)
}

/// Enclose sin(πf) or cos(πf) for 0 < f ≤ 1/4.
pub(super) fn component(
    f: &Float,
    cosine: bool,
    bits: usize,
    pi: &(Float, Float),
) -> Option<(Float, Float)> {
    let work = Context::new(bits).ok()?;
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let shift = f.adjusted();
    if !cosine && 2 * shift + 6 <= -(bits as i64) {
        // For t = πf, sin(t)/t lies strictly between 1 − t² and 1,
        // with t² < 2^-bits. A single step down from a positive
        // normal covers at least this relative correction.
        // Scale before multiplication so that even a subnormal input
        // gets normal endpoints. Do not drop the correction near a tie.
        let mut u = f.clone();
        u.exp -= shift;
        let a = angle(&mut down, &u, &pi.0)?;
        let mut lo = down.next_minus(&a);
        let mut hi = angle(&mut up, &u, &pi.1)?;
        lo.exp += shift;
        hi.exp += shift;
        return Some((lo, hi));
    }
    let a = angle(&mut down, f, &pi.0)?;
    let b = angle(&mut up, f, &pi.1)?;
    let (lo, hi) = series(work, &a, &b, cosine)?;
    if cosine {
        Some((lo, hi))
    } else {
        Some((down.mul(&lo, &a), up.mul(&hi, &b)))
    }
}

/// Enclose the magnitude (f/|x|) sinc(f) for 0 < f ≤ 1/2.
/// Consecutive term magnitudes have ratio ≤ π²/24 < 1/2.
fn magnitude(x: &Float, f: &Float, bits: usize, pi: &(Float, Float)) -> Option<(Float, Float)> {
    let work = Context::new(bits).ok()?;
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let a = angle(&mut down, f, &pi.0)?;
    let b = angle(&mut up, f, &pi.1)?;
    let (mut lo, mut hi) = series(work, &a, &b, false)?;
    if f != x {
        lo = down.mul(&lo, f);
        lo = down.div(&lo, x);
        hi = up.mul(&hi, f);
        hi = up.div(&hi, x);
    }
    (lo > Float::ZERO && lo < hi && hi.is_finite()).then_some((lo, hi))
}

/// Enclose sin(t)/t for 0 < t ≤ π/2 or cos(t) for 0 < t ≤ π/4.
/// Both alternating series have term ratios below 1/2.
pub(super) fn series(
    work: Context,
    lower: &Float,
    upper: &Float,
    cosine: bool,
) -> Option<(Float, Float)> {
    let bits = work.precision();
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let z_lo = down.mul(lower, lower);
    let z_hi = up.mul(upper, upper);
    if !z_hi.is_finite() || z_lo <= Float::ZERO {
        return None;
    }
    let (mut lo, mut hi) = (Float::ONE, Float::ONE);
    let (mut a, mut b) = (Float::ONE, Float::ONE);
    for j in 1..=bits {
        let k = 2 * j as u128;
        let d = Float::from(k * if cosine { k - 1 } else { k + 1 });
        a = down.mul(&a, &z_lo);
        a = down.div(&a, &d);
        b = up.mul(&b, &z_hi);
        b = up.div(&b, &d);
        // If this term is small enough, include only its outer
        // endpoint. The alternating tail lies strictly between
        // the two consecutive partial sums.
        let stop = b.adjusted() < -(bits as i64);
        if j % 2 == 1 {
            lo = down.sub(&lo, &b);
            if !stop {
                hi = up.sub(&hi, &a);
            }
        } else {
            hi = up.add(&hi, &b);
            if !stop {
                lo = down.add(&lo, &a);
            }
        }
        if stop {
            return (lo > Float::ZERO && lo < hi && hi.is_finite()).then_some((lo, hi));
        }
    }
    None
}

impl Context {
    /// Normalized sinc, sin(πx)/(πx), rounded in the context.
    /// Either signed zero gives one. Nonzero integers give positive
    /// zero. Infinite arguments signal invalid operation. An exact
    /// context with a noninteger input or exhaustion during refinement
    /// gives a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::new(8)?;
    /// assert_eq!(c.sinc_pi(&Float::from(-0.5)), Float::from(0.63671875));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sinc_pi(&mut self, x: &Float) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_zero() {
            return Float::ONE;
        }
        if x.is_integer() {
            return Float::ZERO;
        }
        if self.exact {
            return self.storage();
        }
        // 0 < 1 − sinc(x) < 2x². Keep this correction strictly
        // below half the spacing on the low side of one.
        if 2 * x.adjusted() + 4 <= -(self.precision() as i64) {
            return self.near(&Float::ONE, true);
        }
        let negative = x.sig.bit((-x.exp) as u64);
        let x = x.abs();
        let mut f = Self::reduced_fraction(&x);
        if f > Float::from(0.5) {
            f = Float::ONE - f;
        }
        self.refine_turn(negative, |bits, pi| magnitude(&x, &f, bits, pi))
    }

    /// Project strict positive magnitude bounds after applying the sign.
    /// The caller has already resolved every rational result.
    pub(super) fn refine_turn(
        &mut self,
        negative: bool,
        bounds: impl Fn(usize, &(Float, Float)) -> Option<(Float, Float)>,
    ) -> Float {
        let precision = self.precision();
        for bits in self.refinement_bits().filter(|&bits| bits > precision) {
            let Some(pi) = turn_pi_bounds(bits) else {
                break;
            };
            let Some((lo, hi)) = bounds(bits, &pi) else {
                break;
            };
            // Round just inside the strict bounds, reversing the
            // direction of each infinitesimal for a negative result.
            let mut left = *self;
            let mut right = *self;
            left.clear_status();
            right.clear_status();
            let a = left.near(&lo.with_sign(negative), negative);
            let b = right.near(&hi.with_sign(negative), !negative);
            if a.total_cmp(&b).is_eq()
                && left.status() == right.status()
                && left.status().contains(Status::INEXACT)
            {
                self.flags |= left.status();
                return a;
            }
        }
        self.storage()
    }
}
