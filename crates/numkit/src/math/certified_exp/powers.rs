//! Correctly rounded powers of two and ten for decimal exponents.

mod minus_one;

use crate::{
    Context, Decimal, Small, Status,
    math::{MATH_PLACES, certified_log},
};

/// Enclose x ln(b). Each logarithm bound is a nonnegative integer in
/// units of 10^-w. Keep at most w+1 significant digits of |x| plus
/// evidence of an omitted fraction.
fn product(x: &Decimal, base: u8, w: usize) -> Option<(Decimal, Decimal)> {
    let cut = i64::try_from(x.precision().saturating_sub(w + 1)).ok()?;
    let exp = x.exp.checked_add(cut)?.checked_sub(w as i64)?;
    let (head, lost, _) = x.coeff.discard(cut, false);
    let (a, b) = certified_log::bounds(&Decimal::from(base), w, false);
    let lower = Decimal::raw(x.neg, head.mul(&Decimal::from(a).coeff), exp);
    let mut upper = head;
    if lost {
        upper.increment();
    }
    let upper = Decimal::raw(x.neg, upper.mul(&Decimal::from(b).coeff), exp);
    Some(if x.neg {
        (upper, lower)
    } else {
        (lower, upper)
    })
}

/// Pass both directed endpoints through the monotone exponential.
fn power_bounds(x: &Decimal, base: u8, w: usize) -> Option<(Decimal, Decimal)> {
    let (lo, hi) = product(x, base, w)?;
    Some((super::bounds(&lo, w)?.0, super::bounds(&hi, w)?.1))
}

impl Context {
    /// Correctly round 2 raised to a decimal exponent in the context's
    /// rounding mode. See [`Self::exp2_certified_with_limit`] for the
    /// conditions and workspace limit.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.exp2_certified(&Decimal::new(5, 1)).to_string(), "1.4143");
    /// assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    /// assert_eq!(cx.exp2_certified(&Decimal::from(-3)), Decimal::new(125, 3));
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp2_certified(&mut self, x: &Decimal) -> Decimal {
        self.exp2_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::exp2_certified`], limiting working decimal places to the
    /// smaller of `max_precision` and 100,000. Exact products can use
    /// twice this many digits plus carry space.
    ///
    /// Zeros, infinities and NaNs bypass the budget. All other inputs need
    /// a finite-precision context and a budget at least as large as its
    /// precision. A failed certification returns a quiet NaN and raises
    /// only [`Status::INSUFFICIENT_STORAGE`].
    pub fn exp2_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_power(x, 2, max_precision)
    }

    /// Correctly round 10 raised to a decimal exponent in the context's
    /// rounding mode. An integer exponent selects the exact power of ten
    /// before the destination exponent limits are applied.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.exp10_certified(&Decimal::new(-5, 1)).to_string(), "0.3162");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp10_certified(&mut self, x: &Decimal) -> Decimal {
        self.exp10_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::exp10_certified`], with the work limit and exhaustion
    /// behavior of [`Self::exp2_certified_with_limit`].
    pub fn exp10_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_power(x, 10, max_precision)
    }

    /// Exclude every exactly representable result and midpoint before
    /// deciding from bounds. Both bases are greater than one.
    fn certified_power(&mut self, x: &Decimal, base: u8, limit: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if x.neg {
                self.round(&Decimal::ZERO)
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            return self.round(&Decimal::ONE);
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }

        // 2^4 > 10. At the lower cutoff the result is at most one
        // tenth of the least positive value. With p <= 100,000 and
        // |emin|, emax < 10^18, both cutoffs fit i64.
        let factor = if base == 10 { 1 } else { 4 };
        if *x >= Decimal::from(factor * (self.exponents().1 + 1)) {
            return self.extreme(false, true);
        }
        if *x <= Decimal::from(factor * (self.etiny() - 1)) {
            return self.extreme(false, false);
        }
        let adjusted = x.adjusted();
        if adjusted < -(self.p as i64) - 2 {
            // |b^x - 1| < 6|x|, inside the same open half gap as the
            // proxy. Both values have the same pre-rounding tininess.
            let unit = Small(1).scale(self.p + 1);
            let m = if x.neg {
                unit.sub(&Small(1))
            } else {
                unit.add(&Small(1))
            };
            return self.finish(Decimal::raw(false, m, -(self.p as i64) - 1), false);
        }
        if let Ok(n) = i64::try_from(x) {
            if base == 10 {
                return self.finish(Decimal::raw(false, Small(1), n), false);
            }
            let (m, k) = if n < 0 { (Small(5), 2) } else { (Small(2), 4) };
            // 2^4 and 5^2 both lie between 10 and 100. Up to this
            // cutoff the coefficient fits 2(p+1) digits. Beyond it,
            // at least two digits are discarded and the last is nonzero.
            if n.unsigned_abs() <= (k * (self.p + 1)) as u64 {
                let coefficient = m.pow(n.unsigned_abs() as usize);
                return self.finish(Decimal::raw(false, coefficient, n.min(0)), false);
            }
        }

        // Every noninteger decimal exponent gives an irrational result
        // since the exponent of the prime 2 in either base is one.
        self.refine_power(x, base, limit, power_bounds)
    }

    /// Both power families commit only matching inexact projections.
    fn refine_power(
        &mut self,
        x: &Decimal,
        base: u8,
        limit: usize,
        bounds: fn(&Decimal, u8, usize) -> Option<(Decimal, Decimal)>,
    ) -> Decimal {
        let adjusted = x.adjusted();
        // Both range cutoffs give adjusted <= 18. Doubling is bounded
        // by twice the working cap, including on 32-bit targets.
        let mut w = (self.p + 16 + adjusted.max(0) as usize).min(limit);
        loop {
            if let Some((lo, hi)) = bounds(x, base, w) {
                let mut work = *self;
                work.clear_status();
                let a = work.round(&lo);
                let flags = work.clear_status();
                let b = work.round(&hi);
                if flags.contains(Status::INEXACT)
                    && !flags.intersects(Status::INSUFFICIENT_STORAGE | Status::INVALID_OPERATION)
                    && flags == work.status()
                    && a.total_cmp(&b).is_eq()
                {
                    self.raise(flags);
                    return a;
                }
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}
