//! Certified decimal powers. See docs/math/certified-power.md.

mod exact;

use super::bounds;
use crate::{
    BigInt, Context, Decimal, Small, Status,
    math::{MATH_PLACES, certified_log},
};

/// Enclose |y ln |x||. Work with a positive mantissa prefix for y and
/// keep its decimal scale separate even for a very large exponent.
fn product(x: &Decimal, y: &Decimal, below: bool, w: usize) -> (Decimal, Decimal) {
    // Log bounds read only the magnitude's coefficient and scale.
    let (lo, hi) = certified_log::bounds(x, w, false);
    let (lo, hi) = if below { (-hi, -lo) } else { (lo, hi) };
    let (head, lost) = if y.precision() > w + 1 {
        let cut = y.precision() - w - 1;
        let (m, tail, _) = y.coeff.discard(cut as i64, false);
        (m.big(), tail)
    } else {
        (y.coeff.scale(w + 1 - y.precision()).big(), false)
    };
    let e = y.adjusted() - 2 * w as i64;
    let a = lo.max(BigInt::ZERO).into_parts().1 * &head;
    let b = hi.into_parts().1 * (head + u8::from(lost));
    (
        Decimal::raw(false, a.into(), e),
        Decimal::raw(false, b.into(), e),
    )
}

/// An argument of zero may arise from an enclosure that touches one.
fn exponential(t: &Decimal, w: usize) -> Option<(Decimal, Decimal)> {
    if t.is_zero() {
        Some((Decimal::ONE, Decimal::ONE))
    } else {
        bounds(t, w)
    }
}

/// Given bounds on the argument magnitude, restore its sign and use
/// exponential monotonicity. Apply the result sign before rounding.
fn project(
    cx: &mut Context,
    a: Decimal,
    b: Decimal,
    decreasing: bool,
    negative: bool,
    w: usize,
) -> Option<Decimal> {
    if !a.is_zero() && a.adjusted() > 18 {
        // |t| ≥ 10^19 implies |log10(exp(t))| > 3·10^18.
        return Some(cx.extreme(negative, !decreasing));
    }
    if b.adjusted() > 18 {
        return None;
    }
    if b.adjusted() < -(cx.p as i64) - 2 {
        // The true displacement from one is nonzero and smaller
        // than twice the upper argument, inside half either spacing.
        let unit = Small(1).scale(cx.p + 1);
        let m = if decreasing {
            unit.sub(&Small(1))
        } else {
            unit.add(&Small(1))
        };
        return Some(cx.finish(Decimal::raw(negative, m, -(cx.p as i64) - 1), false));
    }
    let (left, right) = if decreasing { (-b, -a) } else { (a, b) };
    let lo = exponential(&left, w)?.0;
    let hi = exponential(&right, w)?.1;
    let mut trial = *cx;
    trial.clear_status();
    let first = trial.finish(lo.with_sign(negative), false);
    let flags = trial.clear_status();
    let second = trial.finish(hi.with_sign(negative), false);
    // Fractional powers require inexactness by the Decimal contract.
    // Every integer power reaching this path has more than p significant
    // digits or a nonterminating reciprocal, as proved by exact::integer.
    if flags.contains(Status::INEXACT)
        && !flags.intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE)
        && flags == trial.status()
        && first.total_cmp(&second).is_eq()
    {
        cx.raise(flags);
        Some(first)
    } else {
        None
    }
}

impl Context {
    /// Correctly round a Decimal power using the context rounding mode.
    /// Integer powers preserve the preferred exponent. Fractional powers
    /// require a nonnegative base and signal inexact and rounded for
    /// finite nonzero results, including representable values. For exact
    /// rational-exponent semantics see [`Self::pow_ratio`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    /// let x = Decimal::from(4);
    /// assert_eq!(cx.pow_certified(&x, &Decimal::new(15, 1)).to_string(), "8.0000");
    /// assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    /// assert_eq!(cx.pow_certified(&x, &Decimal::from(-2)).to_string(), "0.0625");
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn pow_certified(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.pow_certified_with_limit(x, y, MATH_PLACES)
    }

    /// As [`Self::pow_certified`], with a working decimal place budget
    /// capped at 100,000. NaNs, zero exponents and special bases bypass
    /// the budget. Other finite-precision calls require the destination
    /// precision p within budget. Limit any dense integer power to
    /// `min(max_precision, 4p)` coefficient digits before one possible
    /// padding guard. Enclosure products and reciprocal scratch can use
    /// twice the working digits plus guards. The exact context supports bounded integral
    /// powers and rejects nonintegral exponents.
    ///
    /// If the enclosure cannot decide both the representation and the
    /// conditions, return a quiet NaN and add only
    /// [`Status::INSUFFICIENT_STORAGE`]. A fractional power at an exact
    /// rounding boundary outside the supported root budget can exhaust it.
    pub fn pow_certified_with_limit(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if y.is_zero() {
            return if x.is_zero() {
                self.invalid()
            } else {
                Decimal::ONE
            };
        }
        let integral = y.is_integer();
        if x.neg && !x.is_zero() && !integral {
            return self.invalid();
        }
        let negative = x.neg && integral && y.is_odd();
        if x.is_zero() || x.is_infinite() {
            // The Decimal power operation treats 0^negative as exact.
            return if x.is_zero() == y.neg {
                Decimal::INFINITY
            } else {
                Decimal::ZERO
            }
            .with_sign(negative);
        }
        let side = x.cmp_mag(&Decimal::ONE);
        if y.is_infinite() && !side.is_eq() {
            return if side.is_gt() ^ y.neg {
                Decimal::INFINITY
            } else {
                Decimal::ZERO
            };
        }
        let limit = max_precision.min(MATH_PLACES);
        if limit == 0 || (!self.exact && self.p > limit) {
            return self.limit();
        }
        if integral {
            // An exact product or reciprocal below Etiny can set
            // SUBNORMAL before discovering it cannot be stored.
            let mut trial = *self;
            trial.clear_status();
            if let Some(v) = exact::integer(&mut trial, x, y, negative, limit) {
                if trial.status().contains(Status::INSUFFICIENT_STORAGE) {
                    return self.limit();
                }
                self.raise(trial.status());
                return v;
            }
        } else {
            if self.exact {
                return self.invalid();
            }
            if side.is_eq() {
                self.raise(Status::INEXACT | Status::ROUNDED);
                return Decimal::raw(false, Small(1).scale(self.p - 1), 1 - self.p as i64);
            }
            if let Some(v) = exact::fractional(self, x, y, limit) {
                return v;
            }
        }
        let mut w = (self.p + 16).min(limit);
        loop {
            let (a, b) = product(x, y, side.is_lt(), w);
            if let Some(v) = project(self, a, b, side.is_lt() ^ y.neg, negative, w) {
                return v;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
