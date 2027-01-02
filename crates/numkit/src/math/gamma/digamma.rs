//! Directed logarithmic derivative of the real gamma function.
use super::Function;
use crate::{Context, Decimal, Operand, Rounding, Status};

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

    /// At x = −k + d, the correction to −1/d is
    /// ψ(1+d) + sum_{j=1}^k 1/(j−d). It is negative only for k = 0
    /// and smaller than 10^19 in magnitude. See docs/math/digamma.md
    /// for the sign, size and grid separation bounds.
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
        if self.p > Self::MAX_PRECISION - 24 || d.precision() > Self::MAX_PRECISION {
            return None;
        }
        let mut c = Self {
            p: self.p + 24,
            rounding: Rounding::Down,
            ..Self::DEFAULT
        };
        // Divide the significand alone. At the exponent limit the
        // reciprocal can overflow before the correction moves the
        // result back below the next decade.
        let e = d.adjusted();
        // Below this decade, even a normalized reciprocal just above
        // 0.1 is separated from it by more than the scaled correction.
        if e < -crate::MAX_EXPONENT - 1 {
            return Some(self.extreme(!d.neg, true));
        }
        d.exp -= e;
        let mut first = c.div(&-Decimal::ONE, &d);
        first.exp -= e;
        if !first.is_finite() || first.exp < 20 {
            return None;
        }
        if !c.status().contains(Status::INEXACT) {
            return Some(self.near(&first, zero_pole));
        }
        // For a coefficient C with n digits, the normalized reciprocal
        // 10^(n−1)/C is at least 1/(C·10^w) from either endpoint of
        // its open w-place cell. The scaled correction is < 10^(e+19).
        // Only pass the sticky bit when it cannot leave that cell.
        if -e < c.p as i64 + d.precision() as i64 + 19 || first.precision() != c.p {
            return None;
        }
        Some(self.finish(first, true))
    }
}
