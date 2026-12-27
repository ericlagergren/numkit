//! Integer enclosures for the arithmetic-geometric mean.

use crate::{Coeff, Context, Decimal, DecimalOperand, Small, Status, math::MATH_PLACES};

/// Enclose x on the grid with unit 10^e.
fn grid(x: &Decimal, e: i64) -> (Coeff, Coeff) {
    let (lo, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (lo, lost, _) = x.coeff.discard(e - x.exp, false);
        (lo, lost)
    };
    let mut hi = lo.clone();
    if lost {
        hi.increment();
    }
    (lo, hi)
}

/// One simultaneous step, directed the same way for both coordinates.
fn step((g, a): (Coeff, Coeff), up: bool) -> (Coeff, Coeff) {
    let (mut next_g, square) = g.mul(&a).sqrt();
    let (mut next_a, remainder) = g.add(&a).div_rem(&Small(2));
    if up {
        if !square {
            next_g.increment();
        }
        if remainder != Small(0) {
            next_a.increment();
        }
    }
    (next_g, next_a)
}

/// Enclose both iterates at every step. Each new pair is increasing
/// in both previous coordinates. The exact common limit lies between
/// the exact geometric and arithmetic iterates, even before convergence.
fn bounds(x: &Decimal, y: &Decimal, digits: usize) -> (Decimal, Decimal) {
    let e = y.adjusted() + 1 - digits as i64;
    let (x_lo, x_hi) = grid(x, e);
    let (y_lo, y_hi) = grid(y, e);
    let mut lower = (x_lo, y_lo);
    let mut upper = (x_hi, y_hi);
    for _ in 0..64 {
        if lower.0 == lower.1 && upper.0 == upper.1 {
            break;
        }
        lower = step(lower, false);
        upper = step(upper, true);
    }
    (
        Decimal::raw(false, lower.0, e),
        Decimal::raw(false, upper.1, e),
    )
}

impl Context {
    /// Correctly round the arithmetic-geometric mean of two finite
    /// nonnegative operands. Domain and zero rules follow
    /// [`Self::geometric_mean`]. Equal positive inputs give their common
    /// value, preferring the finer input exponent.
    ///
    /// An unresolved result, including distinct positive inputs in an
    /// exact context, returns a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    /// See [`Self::arithmetic_geometric_mean_with_limit`] for the work budget.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(6)?;
    /// let a = cx.arithmetic_geometric_mean(&Decimal::ONE, &Decimal::from(2));
    /// assert_eq!(a, Decimal::new(145679, 5));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn arithmetic_geometric_mean(
        &mut self,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> Decimal {
        self.arithmetic_geometric_mean_with_limit(x, y, MATH_PLACES)
    }

    /// As [`Self::arithmetic_geometric_mean`], limiting the working grid
    /// to `max_digits` decimal digits, capped at 100,000. The grid covers
    /// the adjusted exponent gap. Products can require twice that width.
    /// Each grid uses at most 64 simultaneous steps. Zero and equal
    /// inputs bypass the grid.
    pub fn arithmetic_geometric_mean_with_limit(
        &mut self,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        max_digits: usize,
    ) -> Decimal {
        let (x, y) = (x.as_decimal(), y.as_decimal());
        if let Some(z) = self.mean_special(&x, &y) {
            return z;
        }
        if x == y {
            return self.round(if x.exp <= y.exp { &x } else { &y });
        }
        let (x, y) = if x < y { (&*x, &*y) } else { (&*y, &*x) };
        let limit = max_digits.min(MATH_PLACES);
        let gap = y.adjusted() - x.adjusted();
        if self.exact || limit < self.p || gap >= limit as i64 {
            return self.limit();
        }
        let mut digits = (self.p + gap as usize + 16).min(limit);
        loop {
            let (lo, hi) = bounds(x, y, digits);
            let mut work = *self;
            work.clear_status();
            let result = work.round(&lo);
            let flags = work.clear_status();
            let other = work.round(&hi);
            // Excluding the rounded value proves inexactness without
            // any assumption about irrationality of the limit.
            if flags == work.status()
                && flags.contains(Status::INEXACT)
                && result.total_cmp(&other).is_eq()
                && (result < lo || result > hi)
            {
                self.raise(flags);
                return result;
            }
            if digits == limit {
                return self.limit();
            }
            digits = (2 * digits).min(limit);
        }
    }
}
