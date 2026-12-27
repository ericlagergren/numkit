//! Effective and nominal annual rates with equally spaced periods.

use crate::{Context, Decimal, DecimalOperand, Rounding, Status};

/// Match the largest degree supported by the certified root kernel.
const PERIODS: u32 = 1024;
/// Limit dense alignment, integer powers and scaled root radicands.
const DIGITS: usize = 100_000;

/// Translate an exact root or directed root bound to nominal rate units.
/// At most DIGITS + 4 places are needed to align one or multiply by m.
fn nominal(root: &Decimal, m: &Decimal) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let rate = exact.sub(root, &Decimal::ONE);
    exact.mul(&rate, m)
}

impl Context {
    /// Convert a nominal annual rate j, compounded m times each year,
    /// to the effective annual rate (1 + j/m)^m − 1.
    ///
    /// Use fractional rates, so 0.12 denotes 12 percent. Requires a finite
    /// rate at least −m and a positive period count. Invalid inputs signal
    /// invalid operation. NaNs propagate. Signed zeros keep their sign.
    /// More than 1024 periods signal insufficient storage.
    ///
    /// Raise m+j and m separately, subtract the integer power of m and
    /// divide once in the caller's rounding mode. An exact context rejects
    /// a repeating quotient. The finite precision for nontrivial
    /// conversions, alignments and each powered coefficient are limited
    /// to 100,000 places using conservative size bounds. Exhaustion
    /// signals insufficient storage.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// assert_eq!(cx.effective_rate(&Decimal::new(12, 2), 12).to_string(), "0.12682503");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn effective_rate(&mut self, rate: &impl DecimalOperand, periods: u32) -> Decimal {
        self.convert_rate(&rate.as_decimal(), periods, false)
    }

    /// Convert a finite effective annual rate i ≥ −1 to the nominal annual
    /// rate m((1 + i)^(1/m) − 1) for m equal compounding periods per year.
    /// The input and output use fractional rates. Periods, diagnostics
    /// and signed zeros follow [`Self::effective_rate`].
    ///
    /// Perfect roots are transformed exactly before rounding. Otherwise
    /// refine directed root bounds until both transformed endpoints round
    /// identically with the same flags. An exact context rejects irrational
    /// roots. Alignment and scaled integer radicands are limited to 100,000
    /// digits. Unresolved rounding signals insufficient storage.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::UNLIMITED;
    /// assert_eq!(cx.nominal_rate(&Decimal::new(1025, 4), 2), Decimal::new(1, 1));
    /// ```
    pub fn nominal_rate(&mut self, rate: &impl DecimalOperand, periods: u32) -> Decimal {
        self.convert_rate(&rate.as_decimal(), periods, true)
    }

    /// Validate both directions before expanding either base.
    fn convert_rate(&mut self, rate: &Decimal, periods: u32, inverse: bool) -> Decimal {
        if let Some(q) = self.nan(&[rate]) {
            return q;
        }
        let m = Decimal::from(periods);
        let shift = if inverse { &Decimal::ONE } else { &m };
        if !rate.is_finite() || periods == 0 || *rate < -shift.clone() {
            return self.invalid();
        }
        if periods > PERIODS {
            return self.limit();
        }
        if periods == 1 || rate.is_zero() {
            return self.round(rate);
        }
        if *rate == -shift.clone() {
            return self.round(&if inverse { -m } else { -Decimal::ONE });
        }
        if (!self.exact && self.p > DIGITS)
            || rate.adjusted().max(shift.adjusted()) - rate.exp.min(0) >= DIGITS as i64
        {
            return self.limit();
        }
        let mut exact = Self::UNLIMITED;
        let base = exact.add(rate, shift);
        let base = exact.reduce(&base);
        if inverse {
            return self.convert_root(&base, &m, periods);
        }
        let n = periods as usize;
        let span = base.precision().max(base.exp.unsigned_abs() as usize);
        if span > DIGITS / n {
            return self.limit();
        }
        let power = Decimal::raw(false, base.coeff.pow(n), base.exp * i64::from(periods));
        let denominator = Decimal::raw(false, m.coeff.pow(n), 0);
        if power.adjusted().max(denominator.adjusted()) - power.exp.min(0) >= DIGITS as i64 {
            return self.limit();
        }
        let numerator = exact.sub(&power, &denominator);
        self.div(&numerator, &denominator)
    }

    /// Since a rational root of a terminating decimal also terminates, a
    /// failed perfect-root test with invalid operation proves irrationality.
    fn convert_root(&mut self, base: &Decimal, m: &Decimal, periods: u32) -> Decimal {
        let mut exact = Self::UNLIMITED;
        let root = exact.nth_root(base, periods);
        if root.is_finite() {
            return self.round(&nominal(&root, m));
        }
        if !exact.status().contains(Status::INVALID_OPERATION) {
            return self.limit();
        }
        if self.exact {
            return self.invalid();
        }
        let max = DIGITS / periods as usize - 1;
        let mut p = (self.p + 12).min(max);
        loop {
            let mut guard = Self {
                p,
                rounding: Rounding::Floor,
                ..Self::DEFAULT
            };
            let lo = guard.nth_root(base, periods);
            guard.rounding = Rounding::Ceiling;
            let hi = guard.nth_root(base, periods);
            if !lo.is_finite() || !hi.is_finite() {
                return self.limit();
            }
            let mut trial = *self;
            trial.clear_status();
            let lower = trial.round(&nominal(&lo, m));
            let flags = trial.clear_status();
            let upper = trial.round(&nominal(&hi, m));
            if flags.contains(Status::INEXACT)
                && flags == trial.status()
                && lower.total_cmp(&upper).is_eq()
            {
                self.raise(flags);
                return lower;
            }
            if p == max {
                return self.limit();
            }
            p = (2 * p).min(max);
        }
    }
}
