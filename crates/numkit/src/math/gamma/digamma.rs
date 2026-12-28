//! Guarded logarithmic derivative of the real gamma function.

use num_traits::Signed;

use super::{GAMMA_PRECISION, Work};
use crate::{BigInt, Context, Decimal, DecimalOperand, Status};

impl Work {
    /// Raise 1 + |x| into the Stirling range. Subtract the recurrence
    /// terms and the derivative of the Bernoulli correction there.
    fn psi_one_plus(&self, x: &Decimal) -> Decimal {
        if x.adjusted() >= self.places as i64 {
            // ψ(1+t) = ln(t) + O(1/t) for large t.
            return self.decimal(&self.ln(x));
        }
        let unit = self.one();
        let mut z = self.fixed(x).abs() + &unit;
        let target = &unit * self.places;
        let mut sum = BigInt::ZERO;
        while z < target {
            sum += self.div(&unit, &z);
            z += &unit;
        }
        let leading = self.ln(&self.decimal(&z)) - self.div(&unit, &z) / 2;
        self.decimal(&(leading - self.correction(&z, &self.pi(), true) - sum))
    }
}

impl Context {
    /// Logarithmic derivative Γ′(x)/Γ(x) for real arguments.
    ///
    /// Signed zeros signal division by zero with opposite-signed infinities.
    /// Negative integers and negative infinity signal invalid operation.
    /// Positive infinity maps to itself. Finite non-poles use guarded
    /// approximations and the caller's rounding mode.
    ///
    /// Exact contexts, exceeding the work budget, exhausted half-turn
    /// reduction or unresolved cancellation signal insufficient storage.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(12)?;
    /// assert_eq!(cx.digamma(&Decimal::ONE).to_string(), "-0.577215664902");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn digamma(&mut self, x: &impl DecimalOperand) -> Decimal {
        let x = x.as_decimal();
        if let Some(n) = self.nan(&[&x]) {
            return n;
        }
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(!x.neg);
        }
        if x.neg && (x.is_infinite() || x.is_integer()) {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY;
        }
        if self.exact || self.p > self.budget(GAMMA_PRECISION) {
            return self.limit();
        }
        if let Some(z) = self.psi_near_pole(&x) {
            return z;
        }
        for places in [self.p + 48, 2 * self.p + 96, 3 * self.p + 640] {
            if places > self.math_places() {
                break;
            }
            let mut guard = Self {
                p: places,
                work_limit: self.work_limit,
                ..Self::DEFAULT
            };
            let w = Work::new(places);
            let regular = w.psi_one_plus(&x);
            let term = if x.neg {
                // ψ(x) = ψ(1−x) − π cot(πx). Reduce the original
                // decimal angle before rounding, including near poles.
                let sine = guard.sin_pi(&*x);
                let cosine = guard.cos_pi(&*x);
                if !sine.is_finite() || !cosine.is_finite() || sine.is_zero() {
                    return self.limit();
                }
                let num = guard.mul(&w.decimal(&w.pi()), &cosine);
                guard.div(&num, &sine)
            } else {
                guard.div(&Decimal::ONE, &*x)
            };
            if term.is_infinite() {
                return self.extreme(!term.neg, true);
            }
            if !term.is_finite() {
                return self.limit();
            }
            let z = guard.sub(&regular, &term);
            if !z.is_finite() || z.is_zero() {
                continue;
            }
            let loss = regular.adjusted().max(term.adjusted()).max(0) - z.adjusted();
            if loss + self.p as i64 + 24 <= places as i64 && self.certain(&z) {
                return self.approximate(z, false);
            }
        }
        self.limit()
    }

    /// At x = −k + d, ψ(x) = −1/d + H_k − γ + O(d). The correction
    /// is negative only for k = 0. Its magnitude grows at most
    /// logarithmically since H_k ≤ 1 + ln(k) for positive k.
    /// Preserve this side of an exact reciprocal at a rounding boundary.
    fn psi_near_pole(&mut self, x: &Decimal) -> Option<Decimal> {
        let threshold = -(self.p as i64 + 48);
        let (mut d, zero_pole) = if x.adjusted() < threshold {
            (x.clone(), true)
        } else if x.neg
            && x.exp < threshold
            && x.precision() <= self.math_places().saturating_sub(100)
        {
            let mut c = Self {
                p: x.precision() + 2,
                ..Self::DEFAULT
            };
            let k = c.quantize(x, 0);
            c.clear_status();
            let d = c.sub(x, &k);
            if !d.is_finite()
                || d.is_zero()
                || d.adjusted() >= threshold
                || c.status().contains(Status::INEXACT)
            {
                return None;
            }
            (d, k.is_zero())
        } else {
            return None;
        };
        let mut c = Self {
            p: self.p + 24,
            ..Self::DEFAULT
        };
        // Divide the significand alone. At the exponent limit the
        // reciprocal can overflow before the correction moves the
        // result back below the next decade.
        let e = d.adjusted();
        if e < -crate::MAX_EXPONENT - 1 {
            return Some(self.extreme(!d.neg, true));
        }
        d.exp -= e;
        let mut first = c.div(&-Decimal::ONE, &d);
        first.exp -= e;
        if !first.is_finite() || first.exp < 8 || c.status().contains(Status::INEXACT) {
            return None;
        }
        Some(self.near(&first, zero_pole))
    }
}
