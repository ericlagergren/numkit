//! Directed inverse circular functions measured in half-turns.

mod arcs;

use super::{Context, Float, Rounding, Status};
use crate::{MAX_PRECISION, math::binary_pi_bounds};

/// Enclose atan(t)/t for t in [a,b] × 2^k and 0 < t ≤ 3/5.
/// Each alternating tail lies between two consecutive partial sums.
fn factor(
    a: &Float,
    b: &Float,
    k: i64,
    down: &mut Context,
    up: &mut Context,
) -> Option<(Float, Float)> {
    let mut lower = down.mul(a, a);
    let mut upper = up.mul(b, b);
    lower.exp += 2 * k;
    upper.exp += 2 * k;
    let (mut lo, mut hi) = (Float::ONE, Float::ONE);
    let (mut l, mut h) = (Float::ONE, Float::ONE);
    let bits = down.precision();
    for j in 1..=bits {
        let n = Float::from(2 * j + 1);
        l = down.mul(&l, &lower);
        h = up.mul(&h, &upper);
        let stop = h.adjusted() < -(bits as i64);
        let left = down.div(&l, &n);
        let right = up.div(&h, &n);
        if j % 2 == 1 {
            lo = down.sub(&lo, &right);
            if !stop {
                hi = up.sub(&hi, &left);
            }
        } else {
            hi = up.add(&hi, &right);
            if !stop {
                lo = down.add(&lo, &left);
            }
        }
        if stop {
            return Some((lo, hi));
        }
    }
    None
}

/// Bound the positive distance in half-turns to the closest selected
/// axis or diagonal. Only the final projection needs the original scale.
fn distance(
    small: &Float,
    large: &Float,
    gap: i64,
    work: Context,
    pi: &(Float, Float),
) -> Option<(Float, Float)> {
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let k = if gap < 2 { 0 } else { -gap };
    let u = Float::finite(false, small.sig.clone(), small.exp - large.adjusted() - k);
    let v = Float::finite(false, large.sig.clone(), large.exp - large.adjusted());
    let (a, b) = if gap < 2 {
        // 1/4 < u/v < 1, so (v−u)/(v+u) < 3/5.
        let lo = down.sub(&v, &u);
        let hi = up.sub(&v, &u);
        let den_lo = down.add(&v, &u);
        let den_hi = up.add(&v, &u);
        (down.div(&lo, &den_hi), up.div(&hi, &den_lo))
    } else {
        // 1 ≤ u,v < 2. Restore the factor 2^−gap after division.
        (down.div(&u, &v), up.div(&u, &v))
    };
    let (l, h) = factor(&a, &b, k, &mut down, &mut up)?;
    let lo = down.mul(&a, &l);
    let hi = up.mul(&b, &h);
    let mut lo = down.div(&lo, &pi.1);
    let mut hi = up.div(&hi, &pi.0);
    lo.exp += k;
    hi.exp += k;
    Some((lo, hi))
}

/// Keep the dyadic center separate until the destination rounding.
#[derive(Clone)]
struct Bound {
    /// Axis or diagonal in signed half-turns.
    center: Float,
    /// Signed displacement from the center.
    delta: Float,
}

/// Signed, ordered polar bounds for two nonzero finite components.
fn polar(y: &Float, x: &Float, work: Context, pi: &(Float, Float)) -> Option<(Bound, Bound)> {
    let diagonal = Float::from(if x.neg { 0.75 } else { 0.25 });
    let order = y.cmp_abs(x);
    if order.is_eq() {
        let exact = Bound {
            center: diagonal.with_sign(y.neg),
            delta: Float::ZERO,
        };
        return Some((exact.clone(), exact));
    }
    let swap = order.is_gt();
    let (small, large) = if swap { (x, y) } else { (y, x) };
    let gap = large.adjusted() - small.adjusted();
    // Express the positive angle as center ± a small correction.
    let (center, subtract) = if gap < 2 {
        (diagonal, swap == x.neg)
    } else if swap {
        (Float::from(0.5), !x.neg)
    } else if x.neg {
        (Float::ONE, true)
    } else {
        (Float::ZERO, false)
    };
    let center = center.with_sign(y.neg);
    let negative = subtract ^ y.neg;
    let (lo, hi) = distance(small, large, gap, work, pi)?;
    let (lo, hi) = if negative { (-hi, -lo) } else { (lo, hi) };
    Some((
        Bound {
            center: center.clone(),
            delta: lo,
        },
        Bound { center, delta: hi },
    ))
}

impl Context {
    /// Inverse tangent divided by π. Preserve signed zero and map
    /// infinities to signed half turns. See [`Self::atan2_pi`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::UNLIMITED;
    /// assert_eq!(c.atan_pi(&-Float::ONE), Float::from(-0.25));
    /// ```
    pub fn atan_pi(&mut self, x: &Float) -> Float {
        self.atan2_pi(x, &Float::ONE)
    }

    /// Polar angle of (x,y) divided by π, in [−1,1]. The sign follows
    /// y, including at signed zeros. The sign of x distinguishes ±0
    /// from ±1 on the horizontal axis. Two infinities select a diagonal.
    /// An exact context off the axes and diagonals or exhausted
    /// refinement returns NaN with [`Status::INSUFFICIENT_STORAGE`].
    pub fn atan2_pi(&mut self, y: &Float, x: &Float) -> Float {
        if let Some(z) = self.nan(&[y, x]) {
            return z;
        }
        if y.is_zero() || (x.is_infinite() && !y.is_infinite()) {
            return (if x.neg { Float::ONE } else { Float::ZERO }).with_sign(y.neg);
        }
        if x.is_zero() || (y.is_infinite() && !x.is_infinite()) {
            return self.round(&Float::from(0.5).with_sign(y.neg));
        }
        if y.cmp_abs(x).is_eq() {
            let diagonal = Float::from(if x.neg { 0.75 } else { 0.25 });
            return self.round(&diagonal.with_sign(y.neg));
        }
        self.refine_inverse_turn(|work, pi| polar(y, x, work, pi))
    }

    /// All exact and rational cases have already been dispatched.
    /// Share one π interval across every endpoint of the same attempt.
    fn refine_inverse_turn(
        &mut self,
        bounds: impl Fn(Context, &(Float, Float)) -> Option<(Bound, Bound)>,
    ) -> Float {
        if self.exact {
            return self.storage();
        }
        let mut bits = self.precision().saturating_add(32).min(MAX_PRECISION);
        while bits > self.precision() {
            let Ok(work) = Self::new(bits) else {
                break;
            };
            let (pi_lo, pi_hi) = binary_pi_bounds(bits);
            let pi = (
                Float::finite(false, pi_lo, -(bits as i64)),
                Float::finite(false, pi_hi, -(bits as i64)),
            );
            let Some((lo, hi)) = bounds(work, &pi) else {
                break;
            };
            let mut left = *self;
            let mut right = *self;
            left.clear_status();
            right.clear_status();
            let a = left.add(&lo.center, &lo.delta);
            let b = right.add(&hi.center, &hi.delta);
            if a.total_cmp(&b).is_eq()
                && left.status() == right.status()
                && left.status().contains(Status::INEXACT)
            {
                self.flags |= left.status();
                return a;
            }
            if bits == MAX_PRECISION {
                break;
            }
            bits = bits.saturating_mul(2).min(MAX_PRECISION);
        }
        self.storage()
    }
}
