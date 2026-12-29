//! Binary log-sum-exp with a positive correction to the larger operand.

use super::{Context, Float, MAX_EXPONENT, Rounding, Status};

/// Enclose exp(−g) for a nonnegative interval. Halve until the
/// alternating series has ratio at most 1/2, then square back.
fn exponential(
    mut lo: Float,
    mut hi: Float,
    down: &mut Context,
    up: &mut Context,
) -> Option<(Float, Float)> {
    if hi.is_zero() {
        return Some((Float::ONE, Float::ONE));
    }
    let shifts = (hi.adjusted() + 2).max(0);
    if !lo.is_zero() {
        lo.exp -= shifts;
    }
    hi.exp -= shifts;
    let (mut a, mut b) = (Float::ONE, Float::ONE);
    let (mut lower, mut upper) = (Float::ONE, Float::ONE);
    let bits = down.precision();
    for j in 1..=bits + 1 {
        let d = Float::from(j);
        a = down.mul(&a, &lo);
        a = down.div(&a, &d);
        b = up.mul(&b, &hi);
        b = up.div(&b, &d);
        if a.is_nan() || b.is_nan() {
            return None;
        }
        let stop = b.adjusted() < -(bits as i64);
        if j % 2 == 1 {
            lower = down.sub(&lower, &b);
            if !stop {
                upper = up.sub(&upper, &a);
            }
        } else {
            upper = up.add(&upper, &b);
            if !stop {
                lower = down.add(&lower, &a);
            }
        }
        if lower.is_nan() || upper.is_nan() {
            return None;
        }
        if stop {
            // Intersect with [0, 1] before monotone squaring.
            if lower < Float::ZERO {
                lower = Float::ZERO;
            }
            if upper > Float::ONE {
                upper = Float::ONE;
            }
            for _ in 0..shifts {
                lower = down.mul(&lower, &lower);
                upper = up.mul(&upper, &upper);
            }
            return Some((lower, upper));
        }
    }
    None
}

/// Enclose log(1+t) = 2z(1 + z²/3 + z⁴/5 + ...) for z = t/(2+t).
/// With 0 ≤ t ≤ 2 the exact z is at most 1/2.
pub(super) fn correction(
    lo: &Float,
    hi: &Float,
    down: &mut Context,
    up: &mut Context,
) -> Option<(Float, Float)> {
    let two = Float::from(2);
    let x = down.div(lo, &up.add(&two, lo));
    let y = up.div(hi, &down.add(&two, hi));
    let (lower, upper) = series(&x, &y, down, up)?;
    let left = down.mul(&two, &x);
    let right = up.mul(&two, &y);
    Some((down.mul(&left, &lower), up.mul(&right, &upper)))
}

/// Enclose 1 + z²/3 + z⁴/5 + ... for 0 ≤ x ≤ z ≤ y and z ≤ 1/2.
pub(super) fn series(
    x: &Float,
    y: &Float,
    down: &mut Context,
    up: &mut Context,
) -> Option<(Float, Float)> {
    if x.is_nan() || y.is_nan() {
        return None;
    }
    let two = Float::from(2);
    let l = down.mul(x, x);
    let h = up.mul(y, y);
    let (mut a, mut b) = (Float::ONE, Float::ONE);
    let (mut lower, mut upper) = (Float::ONE, Float::ONE);
    let bits = down.precision();
    for j in 1..=bits {
        a = down.mul(&a, &l);
        b = up.mul(&b, &h);
        if b.is_zero() || b.adjusted() < -(bits as i64) {
            // All omitted terms together are below twice the first
            // omitted power, even without their odd denominators.
            let tail = up.mul(&two, &b);
            upper = up.add(&upper, &tail);
            return (!upper.is_nan()).then_some((lower, upper));
        }
        let d = Float::from(2 * j + 1);
        let term = down.div(&a, &d);
        lower = down.add(&lower, &term);
        let term = up.div(&b, &d);
        upper = up.add(&upper, &term);
        if lower.is_nan() || upper.is_nan() {
            return None;
        }
    }
    None
}

/// The correction is positive, even when its lower bound underflows.
fn above(c: &mut Context, a: &Float) -> Float {
    if a.is_zero() {
        c.extreme(false, false)
    } else {
        c.near(a, false)
    }
}

impl Context {
    /// Round ln(exp(x) + exp(y)) without overflowing the individual
    /// exponentials. Negative infinity is an identity, positive infinity
    /// dominates, and NaNs propagate first. Two finite inputs require a
    /// finite-precision context. If refinement exhausts the binary precision
    /// limit or available storage, return NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::new(8)?;
    /// let x = Float::from(128);
    /// assert_eq!(c.logaddexp(&x, &x), Float::from(129));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn logaddexp(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        let (a, b) = if x >= y { (x, y) } else { (y, x) };
        if a.is_infinite() || b.is_infinite() {
            return self.round(a);
        }
        if self.exact {
            return self.storage();
        }
        if self.precision() as i64 >= Self::PROBE_BITS
            && Context::DEFAULT.with_rounding(Rounding::Floor).sub(a, b)
                >= Float::from(2 * MAX_EXPONENT)
        {
            return above(self, a);
        }
        for bits in self.refinement_bits() {
            if !Self::fits_bits(2 * bits + 1) {
                return self.storage();
            }
            let Ok(work) = Self::new(bits) else {
                return self.storage();
            };
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let gap_lo = down.sub(a, b);
            if gap_lo >= Float::from(2 * MAX_EXPONENT) {
                // log(1 + exp(−g)) < 2^−g, below even the last input
                // bit and the finest possible midpoint spacing.
                return above(self, a);
            }
            let gap_hi = up.sub(a, b);
            if !gap_lo.is_finite() || !gap_hi.is_finite() {
                return self.storage();
            }
            let Some((lo, hi)) = exponential(gap_lo, gap_hi, &mut down, &mut up)
                .and_then(|(l, h)| correction(&l, &h, &mut down, &mut up))
            else {
                return self.storage();
            };
            let mut left = *self;
            let mut right = *self;
            left.clear_status();
            right.clear_status();
            let lower = if lo.is_zero() {
                above(&mut left, a)
            } else {
                left.add(a, &lo)
            };
            let upper = right.add(a, &hi);
            if lower.is_nan() || upper.is_nan() {
                return self.storage();
            }
            if lower.total_cmp(&upper).is_eq()
                && left.status() == right.status()
                && left.status().contains(Status::INEXACT)
            {
                self.flags |= left.status();
                return lower;
            }
        }
        self.storage()
    }
}

#[cfg(test)]
mod tests {
    use super::Context;

    #[test]
    fn refinement_keeps_requested_bits_and_tries_capacity_once() {
        let wide = Context::new(10_000_001).unwrap();
        assert_eq!(wide.refinement_bits().next(), Some(10_000_033));
        assert_eq!(wide.refinement_bits().last(), Some(Context::MAX_PRECISION));
        let edge = Context::new(Context::MAX_PRECISION - 1).unwrap();
        assert!(edge.refinement_bits().eq([Context::MAX_PRECISION]));
    }
}
