//! Certified polar angles without rounding an intermediate quotient.

mod turn;

use core::cmp::Ordering;

use num_integer::Integer;

use super::{Bounds, MATH_PLACES, circle, decide, difference, unit_angle};
use crate::{BigUint, Context, Decimal, coeff::ten};

/// Enclose the normalized magnitude in 10^-w units, independently of
/// the exponent. Both endpoints lie between 10^w and 10^(w+1).
fn prefix(x: &Decimal, w: usize) -> Bounds {
    let digits = x.precision();
    let (n, lost) = if digits > w + 1 {
        let (n, lost, _) = x.coeff.discard((digits - w - 1) as i64, false);
        (n.big(), lost)
    } else {
        (x.coeff.scale(w + 1 - digits).big(), false)
    };
    Bounds {
        hi: &n + u8::from(lost),
        lo: n,
    }
}

/// Divide normalized magnitudes outwards after shifting the numerator
/// by k places. The only calls have k ≤ w+2.
fn quotient(y: &Decimal, x: &Decimal, k: usize, w: usize) -> Bounds {
    let y = prefix(y, w);
    let x = prefix(x, w);
    let scale = ten(k);
    Bounds {
        lo: y.lo * &scale / x.hi,
        hi: (y.hi * scale).div_ceil(&x.lo),
    }
}

/// For a small positive ratio t = |y/x|, keep its decade separate.
/// Write G = 10^(a-g-2) where a is the adjusted exponent gap. Choose
/// p ≤ g ≤ w so that the inward correction t³/3 is less than G.
fn small(cx: &mut Context, y: &Decimal, x: &Decimal, a: i64, w: usize) -> Option<Decimal> {
    // 3(a+1) ≤ a-g-2. Avoid narrowing a large gap until after capping.
    let max_grid = -2 * i128::from(a) - 5;
    if max_grid < cx.p as i128 {
        return None;
    }
    let g = max_grid.min(w as i128) as usize;
    let t = quotient(y, x, g + 2, w);
    // L ≤ t/G ≤ H implies L−1 < atan(t)/G < H. Project the open
    // cells at L−1 and H−1. Since L ≥ 10^(g+1), both decrements are
    // safe and leave at least p+1 digits for a sticky finish.
    let cells = Bounds {
        lo: t.lo - 1_u8,
        hi: t.hi - 1_u8,
    };
    decide(cx, cells, y.neg, a - g as i64 - 2, true)
}

/// Enclose the smaller ratio and reconstruct the quadrant. Both inputs
/// are finite and nonzero. Equal magnitudes select an exact diagonal.
fn finite(y: &Decimal, x: &Decimal, w: usize) -> Bounds {
    let (n, d, complement) = match y.cmp_mag(x) {
        Ordering::Less => (y, x, false),
        Ordering::Greater => (x, y, true),
        Ordering::Equal => return circle(w, if x.neg { 3 } else { 1 }, 4),
    };
    let gap = d.adjusted() - n.adjusted();
    let t = if gap > w as i64 {
        Bounds {
            lo: BigUint::ZERO,
            hi: BigUint::from(1_u8),
        }
    } else {
        quotient(n, d, w - gap as usize, w)
    };
    let mut angle = unit_angle(t, w);
    if complement {
        angle = difference(circle(w, 1, 2), angle);
    }
    if x.neg {
        angle = difference(circle(w, 1, 1), angle);
    }
    angle
}

impl Context {
    /// Correctly round the polar angle in radians using the sign of y
    /// for the two sides of the negative axis, including signed zeros.
    /// See [`Self::atan2_certified_with_limit`] for the work budget.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// let y = cx.atan2_certified(&-Decimal::ZERO, &-Decimal::ONE);
    /// assert_eq!(y.to_string(), "-3.1416");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn atan2_certified(&mut self, y: &Decimal, x: &Decimal) -> Decimal {
        self.atan2_certified_with_limit(y, x, MATH_PLACES)
    }

    /// As [`Self::atan2_certified`], with at most `max_precision` working
    /// places, capped at 100,000. NaNs and exact zero results bypass the
    /// budget. Other inputs require a finite precision within the budget.
    /// Return a quiet NaN and raise only [`crate::Status::INSUFFICIENT_STORAGE`]
    /// if the result and conditions cannot be certified.
    pub fn atan2_certified_with_limit(
        &mut self,
        y: &Decimal,
        x: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        if let Some(n) = self.nan(&[y, x]) {
            return n;
        }
        let axis = if y.is_zero() || (x.is_infinite() && y.is_finite()) {
            if !x.neg {
                return self.round(&Decimal::ZERO.with_sign(y.neg));
            }
            Some((1, 1))
        } else if x.is_zero() || (y.is_infinite() && x.is_finite()) {
            Some((1, 2))
        } else if y.is_infinite() {
            Some((if x.neg { 3 } else { 1 }, 4))
        } else {
            None
        };
        let limit = max_precision.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let mut w = (self.p + 16).min(limit);
        loop {
            let angle = if let Some((n, d)) = axis {
                circle(w, n, d)
            } else {
                // Each adjusted exponent is bounded by the decimal
                // range, so their difference fits comfortably in i64.
                let a = y.adjusted() - x.adjusted();
                if !x.neg
                    && a < 0
                    && let Some(value) = small(self, y, x, a, w)
                {
                    return value;
                }
                finite(y, x, w)
            };
            if let Some(value) = decide(self, angle, y.neg, -(w as i64), false) {
                return value;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
