//! Normalized sinc with a scaled denominator and exact integer limits.

use num_integer::Integer;

use super::{HALF, SignedBounds, Turn, normalized};
use crate::{Coeff, Context, Decimal, Status, coeff::ten, math::MATH_PLACES};

/// Form sin(π|x|) with an independent decimal exponent. Only a tiny
/// offset about a whole integer needs the scaled sine expansion.
fn numerator(turn: &Turn, w: usize) -> Option<(SignedBounds, i64)> {
    let a = turn.d.adjusted();
    if turn.quadrant & 1 == 0 && 2 * i128::from(a) + 6 <= -(w as i128) {
        let (lo, hi) = normalized(&turn.d, w)?;
        return Some((
            SignedBounds {
                negative: (turn.quadrant == 2) ^ turn.d.neg,
                lo: lo - 1u8,
                hi,
            },
            a,
        ));
    }
    Some((turn.angle(w).bounds(false, false)?, 0))
}

/// If |x| = k+d is extremely close to an integer k > 0 and the
/// ratio |d|/k is a short terminating decimal, preserve the direction
/// of the first correction even at exact rounding boundaries.
fn near_integer(cx: &mut Context, turn: &Turn, mut k: Coeff, limit: usize) -> Option<Decimal> {
    let d = &turn.d;
    if turn.quadrant & 1 != 0 || d.adjusted() >= -(cx.p as i64) - 6 || limit < cx.p + 2 {
        return None;
    }
    if d.neg {
        k.increment();
    }
    let k = Decimal::raw(false, k, 0);
    if k.is_zero() {
        return None;
    }
    // The exact magnitude relative to |d|/k is sinc(d)/(1+d/k).
    // For |d| <= 1/4, d² < 1−sinc(d) < 2d². With d negative
    // this suffices when k|d| >= 1 or k|d| < 1/10.
    let order = k.adjusted().checked_add(d.adjusted())?;
    let above = if !d.neg || order >= 0 {
        false
    } else if order <= -3 {
        true
    } else {
        return None;
    };
    let mut work = Context {
        p: cx.p + 2,
        ..Context::DEFAULT
    };
    let q = work.div(&d.abs(), &k);
    if !q.is_finite()
        || q.is_zero()
        || work
            .status()
            .intersects(Status::INEXACT | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
    {
        return None;
    }
    // Relative displacement < 2(|d|/k + 2d²) < 3·10^(−p−6).
    // Both q and all relevant boundaries lie on a grid at least
    // 10^(adjusted(q)−p−1) apart. Keep the strict side of q.
    let negative = (turn.quadrant == 2) ^ d.neg;
    Some(cx.near(&q.with_sign(negative), negative == above))
}

impl Context {
    /// Correctly round the normalized sinc sin(πx)/(πx), including
    /// the limit one at either signed zero. Nonzero integers give
    /// positive zero. See [`Self::sinc_pi_certified_with_limit`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(6)?;
    /// assert_eq!(cx.sinc_pi_certified(&Decimal::new(-5, 1)).to_string(), "0.636620");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sinc_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.sinc_pi_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sinc_pi_certified`] with the working-place budget
    /// and exhaustion behavior of [`Self::sin_pi_certified_with_limit`].
    /// The exact integer and signed-zero cases bypass the budget.
    pub fn sinc_pi_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(&Decimal::ONE);
        }
        if x.is_integer() {
            return self.round(&Decimal::ZERO);
        }
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        if 2 * i128::from(x.adjusted()) + 4 <= -(self.p as i128) {
            // 0 < 1−sinc(x) < 2x² < 0.02·10^-p.
            return self.near(&Decimal::ONE, true);
        }

        let whole = x.coeff.discard(-x.exp, false).0;
        let odd = whole.odd();
        let places = (-x.exp).min(x.precision() as i64) as usize;
        let f = Decimal::raw(false, x.coeff.low(places), x.exp);
        let turn = if f == HALF {
            None
        } else {
            let Some(offset) = Turn::reduce(f, odd) else {
                return self.limit();
            };
            if let Some(y) = near_integer(self, &offset, whole, limit) {
                return y;
            }
            Some(offset)
        };
        let mut w = (self.p + 16).min(limit);
        loop {
            if let Some(y) = quotient(self, x, turn.as_ref(), odd, w) {
                return y;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}

/// Divide unrounded magnitudes outwards. The sine of a nonintegral
/// rational multiple of π is nonzero algebraic, so this quotient by
/// π|x| is transcendental and requires inexact endpoint agreement.
fn quotient(
    cx: &mut Context,
    x: &Decimal,
    turn: Option<&Turn>,
    odd: bool,
    w: usize,
) -> Option<Decimal> {
    let scale = ten(w);
    let (sine, shift) = if let Some(turn) = turn {
        numerator(turn, w)?
    } else {
        // At half-integers the magnitude of sine is exactly one.
        (
            SignedBounds {
                negative: odd,
                lo: scale.clone(),
                hi: scale.clone(),
            },
            0,
        )
    };
    let (lo, hi) = normalized(x, w)?;
    let exponent = shift.checked_sub(x.adjusted())?.checked_sub(w as i64)?;
    SignedBounds {
        negative: sine.negative,
        lo: sine.lo * &scale / hi,
        hi: (sine.hi * &scale).div_ceil(&lo),
    }
    .project_at(cx, exponent)
}
