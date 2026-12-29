//! Directed logarithmic derivative of the real gamma function.
use super::Function;
use crate::{Context, Decimal, Operand, Status};

impl Context {
    /// Logarithmic derivative Γ′(x)/Γ(x) for real arguments.
    ///
    /// Signed zeros signal division by zero with opposite-signed infinities.
    /// Negative integers and negative infinity signal invalid operation.
    /// Positive infinity maps to itself. Finite non-poles use directed
    /// enclosures and the caller's rounding mode.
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
    pub fn digamma(&mut self, x: &impl Operand) -> Decimal {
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
        if !self.refinable() {
            return self.limit();
        }
        if let Some(z) = self.psi_near_pole(&x) {
            return z;
        }
        self.directed_gamma(&x, Function::Psi).0
    }

    /// At x = −k + d, ψ(x) = −1/d + H_k − γ + O(d). The correction
    /// is negative only for k = 0. Its magnitude grows at most
    /// logarithmically since H_k ≤ 1 + ln(k) for positive k.
    /// Preserve this side of an exact reciprocal at a rounding boundary.
    fn psi_near_pole(&mut self, x: &Decimal) -> Option<Decimal> {
        let threshold = -(self.p as i64 + 48);
        let (mut d, zero_pole) = if x.adjusted() < threshold {
            (x.clone(), true)
        } else if x.neg && x.exp < threshold && x.precision() <= Self::MAX_PRECISION - 2 {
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
