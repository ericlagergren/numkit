//! Shifted and scaled exponentials and logarithms.
use crate::{Context, Decimal, Operand};

impl Context {
    /// Correctly rounded base-two logarithm of 1 + x. Preserves signed zero.
    /// At −1 signals division by zero. Smaller inputs are invalid.
    pub fn log2p1(&mut self, x: &impl Operand) -> Decimal {
        self.log2p1_certified(&x.as_decimal())
    }

    /// Correctly rounded base-ten logarithm of 1 + x, using the context rounding
    /// mode. Domain and signed zero follow [`Self::log2p1`].
    pub fn log10p1(&mut self, x: &impl Operand) -> Decimal {
        self.log10p1_certified(&x.as_decimal())
    }

    /// Correctly rounded 2^x − 1 with the context rounding mode. Preserves signed zero.
    pub fn exp2m1(&mut self, x: &impl Operand) -> Decimal {
        self.exp2m1_certified(&x.as_decimal())
    }

    /// Correctly rounded 10^x with the context rounding mode. Integer exponents
    /// use a direct decimal exponent shift.
    pub fn exp10(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if self.exact
            && let Ok(n) = i64::try_from(x.as_ref())
        {
            let bound = 2 * crate::MAX_EXPONENT;
            return self.finish(
                Decimal::raw(false, crate::Small(1), n.clamp(-bound, bound)),
                false,
            );
        }
        self.exp10_certified(&x)
    }

    /// Correctly rounded 10^x − 1, preserving signed zero and tiny results.
    pub fn exp10m1(&mut self, x: &impl Operand) -> Decimal {
        self.exp10m1_certified(&x.as_decimal())
    }

    /// Correctly rounded natural logarithm of exp(x) + exp(y). Factoring out the
    /// larger exponential keeps the smaller exponential at most one.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let x = Decimal::from(10_000);
    /// assert_eq!(cx.logaddexp(&x, &x).to_string(), "10000.693");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn logaddexp(&mut self, x: &impl Operand, y: &impl Operand) -> Decimal {
        self.logaddexp_certified(&x.as_decimal(), &y.as_decimal())
    }
}
