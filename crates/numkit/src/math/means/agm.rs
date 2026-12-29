//! Integer enclosures for the arithmetic-geometric mean.

use crate::{Coeff, Context, Decimal, Operand, Rounding, Small, Status, math::finer};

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

/// Bring two distant operands together before they share a grid. Each
/// floating step halves the exponent gap. Rounding every operation in one
/// direction bounds the mean, which increases in both operands.
fn approach(mut x: Decimal, mut y: Decimal, digits: usize, mode: Rounding) -> (Decimal, Decimal) {
    let mut cx = Context {
        p: digits,
        rounding: mode,
        ..Context::DEFAULT
    };
    while y.adjusted() - x.adjusted() > 2 {
        let product = Decimal::raw(false, x.coeff.mul(&y.coeff), x.exp + y.exp);
        // Halve first. The sum of two huge operands can overflow.
        let half = cx.mul(&y, &Decimal::new(5, 1));
        y = cx.fma(&x, &Decimal::new(5, 1), &half);
        x = cx.sqrt_round(&product, mode);
    }
    (x, y)
}

/// Enclose both iterates at every step. Each new pair is increasing
/// in both previous coordinates. The exact common limit lies between
/// the exact geometric and arithmetic iterates, even before convergence.
///
/// The gap of a pair at most halves, plus one unit. Pairs one or two units
/// apart meet in the next two steps, so both loops end.
fn bounds(x: &Decimal, y: &Decimal, digits: usize) -> (Decimal, Decimal) {
    let end = |mode, up| {
        let (x, y) = approach(x.clone(), y.clone(), digits, mode);
        let e = y.adjusted() + 1 - digits as i64;
        let side = |(lo, hi)| if up { hi } else { lo };
        let mut pair = (side(grid(&x, e)), side(grid(&y, e)));
        while pair.0 != pair.1 {
            pair = step(pair, up);
        }
        Decimal::raw(false, pair.0, e)
    };
    (end(Rounding::Floor, false), end(Rounding::Ceiling, true))
}

impl Context {
    /// Correctly round the arithmetic-geometric mean of two finite
    /// nonnegative operands. Domain and zero rules follow
    /// [`Self::geometric_mean`]. Equal positive inputs give their common
    /// value, preferring the finer input exponent.
    ///
    /// Working digits grow until directed bounds decide the result. The
    /// mean of distinct positive inputs is transcendental by a theorem of
    /// Schneider, so this ends. Such inputs give a quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`] in an exact context.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(6)?;
    /// let a = cx.arithmetic_geometric_mean(&Decimal::ONE, &Decimal::from(2));
    /// assert_eq!(a, Decimal::new(145679, 5));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn arithmetic_geometric_mean(&mut self, x: &impl Operand, y: &impl Operand) -> Decimal {
        let (x, y) = (x.as_decimal(), y.as_decimal());
        if let Some(z) = self.mean_special(&x, &y) {
            return z;
        }
        if x == y {
            return self.round(if x.exp <= y.exp { &x } else { &y });
        }
        let (x, y) = if x < y { (&*x, &*y) } else { (&*y, &*x) };
        if !self.refinable() {
            return self.limit();
        }
        let mut digits = self.p + 16;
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
            let Some(next) = finer(digits) else {
                return self.limit();
            };
            digits = next;
        }
    }
}
