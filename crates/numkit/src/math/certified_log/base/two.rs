//! Certified base-two logarithms without a general rational-base test.

use crate::{Context, Decimal, MAX_EXPONENT, Rounding, Small, Status};

/// For rational x, log2(x) can be rational only at integer powers of
/// two. After stripping fractional zeros, 2^(-k) has coefficient 5^k.
/// Since 5² > 10, a candidate k is bounded by twice the input length.
fn exponent(x: &Decimal) -> Option<i64> {
    if x.exp > 0 || x.exp.unsigned_abs() > 2 * x.precision() as u64 {
        return None;
    }
    let x = x.trim();
    if x.exp == 0 {
        let n = x.coefficient();
        let k = n.trailing_zeros()?;
        return (n.bits() == k + 1).then_some(k as i64);
    }
    (x.coeff.digit(0) == 5 && x.coeff == Small(5).pow((-x.exp) as usize)).then_some(x.exp)
}

/// Directed logarithms at a common significant precision. Near one,
/// align only digits present in the input and retain the exponent of
/// x−1 so that tiny displacements need no dense logarithm workspace.
fn logs(mut c: Context, x: &Decimal, delta: Option<&Decimal>) -> Option<(Decimal, Decimal)> {
    let b = c.ln_certified(&Decimal::from(2));
    if !b.is_finite() || b.is_zero() {
        return None;
    }
    let y = match delta {
        Some(d) => c.ln_1p_certified(d),
        None => c.ln_certified(x),
    };
    (y.is_finite() && !y.is_zero()).then_some((y.abs(), b))
}

impl Context {
    /// Base-two logarithm, certified for the context's rounding mode.
    /// Powers of two give their integer exponent rounded in the context.
    /// Domain and special values follow [`Self::ln_certified`]. Unresolved
    /// bounds or an irrational answer in an exact context return a quiet
    /// NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut c = Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(c.log2_certified(&Decimal::new(125, 3)), Decimal::from(-3));
    /// assert_eq!(c.status(), Status::EMPTY);
    /// assert_eq!(c.log2_certified(&Decimal::from(3)).to_string(), "1.5850");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn log2_certified(&mut self, x: &Decimal) -> Decimal {
        if !x.is_finite() || x.neg || x.is_zero() || *x == Decimal::ONE {
            return self.ln_certified(x);
        }
        if let Some(k) = exponent(x) {
            return self.round(&Decimal::from(k));
        }
        if self.exact {
            return self.limit();
        }
        let neg = *x < Decimal::ONE;
        let delta = if (-1..=0).contains(&x.adjusted()) {
            let mut exact = Self::UNLIMITED;
            Some(exact.sub(x, &Decimal::ONE))
        } else {
            None
        };
        let mut p = self.p + 16;
        while p <= Self::MAX_PRECISION {
            // Preserve the caller's work settings but keep destination
            // exponent limits and flags out of the intermediate results.
            let work = Self {
                p,
                emin: -MAX_EXPONENT,
                emax: MAX_EXPONENT,
                clamp: false,
                flags: Status::EMPTY,
                ..*self
            };
            let Some((a, bl)) = logs(work.with_rounding(Rounding::Floor), x, delta.as_ref()) else {
                return self.limit();
            };
            let Some((b, bh)) = logs(work.with_rounding(Rounding::Ceiling), x, delta.as_ref())
            else {
                return self.limit();
            };
            let numerator = if neg { (b, a) } else { (a, b) };
            if let Some((value, flags)) = super::quotient(*self, numerator, (bl, bh), neg) {
                self.raise(flags);
                return value;
            }
            p *= 2;
        }
        self.limit()
    }
}
