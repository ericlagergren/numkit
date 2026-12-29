//! Correctly rounded tangent in half-turns.

use super::{Context, Float, Status, sinc};
use crate::Rounding;

/// Bound tan(πf), or its reciprocal, for 0 < f < 1/4.
fn magnitude(
    f: &Float,
    reciprocal: bool,
    bits: usize,
    pi: &(Float, Float),
) -> Option<(Float, Float)> {
    let work = Context::new(bits).ok()?;
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let (mut lo, mut hi, shift) = if 2 * f.adjusted() + 6 <= -(bits as i64) {
        // With t = πf < 1, 1 < tan(t)/t < 1 + t² ≤ 1 + 2^-bits.
        // Scale before multiplication so even the smallest input stays
        // normal. One upward step bounds the relative correction.
        let shift = f.adjusted();
        let mut u = f.clone();
        u.exp -= shift;
        let a = sinc::angle(&mut down, &u, &pi.0)?;
        let b = sinc::angle(&mut up, &u, &pi.1)?;
        (a, up.next_plus(&b), shift)
    } else {
        let a = sinc::angle(&mut down, f, &pi.0)?;
        let b = sinc::angle(&mut up, f, &pi.1)?;
        let (s_lo, s_hi) = sinc::series(work, &a, &b, false)?;
        let (c_lo, c_hi) = sinc::series(work, &a, &b, true)?;
        let lower = down.mul(&a, &s_lo);
        let upper = up.mul(&b, &s_hi);
        (down.div(&lower, &c_hi), up.div(&upper, &c_lo), 0)
    };
    if reciprocal {
        (lo, hi) = (down.div(&Float::ONE, &hi), up.div(&Float::ONE, &lo));
        lo.exp -= shift;
        hi.exp -= shift;
    } else {
        lo.exp += shift;
        hi.exp += shift;
    }
    (lo > Float::ZERO && lo < hi && hi.is_finite()).then_some((lo, hi))
}

impl Context {
    /// Tangent of π times x, rounded in the context. At integers return
    /// signed zero and at half-integers signed infinity with division by
    /// zero. Reverse the sign of x at either boundary when the integer
    /// part of |x| is odd. Odd quarter-integers give ±1 exactly.
    ///
    /// Infinite inputs signal invalid operation. For other nonexact
    /// cases an exact context or exhausted refinement gives a quiet NaN
    /// with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Status, binary::{Context, Float}};
    /// let mut c = Context::BINARY64;
    /// assert_eq!(c.tan_pi(&Float::from(0.75)), -Float::ONE);
    /// assert_eq!(c.tan_pi(&Float::from(1.5)), -Float::INFINITY);
    /// assert_eq!(c.status(), Status::DIVISION_BY_ZERO);
    /// ```
    pub fn tan_pi(&mut self, x: &Float) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return self.invalid();
        }
        let odd = x.exp <= 0 && x.sig.bit((-x.exp) as u64);
        if x.is_integer() {
            return Float::ZERO.with_sign(x.neg ^ odd);
        }
        let mut f = Self::reduced_fraction(x);
        let half = Float::from(0.5);
        if f == half {
            self.flags |= Status::DIVISION_BY_ZERO;
            return Float::INFINITY.with_sign(x.neg ^ odd);
        }
        let negative = x.neg ^ (f > half);
        if f > half {
            f = Float::ONE - f;
        }
        let quarter = Float::from(0.25);
        if f == quarter {
            return Float::ONE.with_sign(negative);
        }
        if self.exact {
            return self.storage();
        }
        let reciprocal = f > quarter;
        if reciprocal {
            f = half - f;
        }
        self.refine_turn(negative, |bits, pi| magnitude(&f, reciprocal, bits, pi))
    }
}
