//! Pairwise means with no intermediate context rounding.

use crate::{Context, Decimal, DecimalOperand, Small};

mod agm;

impl Context {
    /// Correctly round the geometric mean of two finite nonnegative
    /// operands, using the context's rounding mode. The exact product
    /// need not fit the destination exponent range.
    ///
    /// NaNs propagate. Infinities and negative nonzero values signal
    /// [`crate::Status::INVALID_OPERATION`]. Either sign of zero yields
    /// positive zero for a valid pair. An exact context rejects irrational
    /// answers. Finite precision and the sum of the operand digit counts
    /// are each limited by default to 100,000. Exceeding a limit returns a quiet NaN
    /// with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    /// let g = cx.geometric_mean(&Decimal::from(400), &Decimal::from(900));
    /// assert_eq!(g, Decimal::from(600));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn geometric_mean(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        let (x, y) = (x.as_decimal(), y.as_decimal());
        if let Some(z) = self.mean_special(&x, &y) {
            return z;
        }
        let product = Decimal::raw(false, x.coeff.mul(&y.coeff), x.exp + y.exp);
        self.sqrt_round(&product, self.rounding)
    }

    /// Correctly round the harmonic mean `2xy / (x+y)` of two finite
    /// nonnegative operands. Extend the mean continuously to positive
    /// zero when either operand is zero, including two zeros.
    ///
    /// Domains and resource limits follow [`Self::geometric_mean`].
    /// An exact context rejects nonterminating quotients. Alignment for
    /// the denominator is limited by default to 100,000 digits. For sufficiently
    /// separated inputs, finite precision can avoid alignment altogether.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// let h = cx.harmonic_mean(&Decimal::from(2), &Decimal::from(8));
    /// assert_eq!(h, Decimal::new(32, 1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn harmonic_mean(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        let (x, y) = (x.as_decimal(), y.as_decimal());
        if let Some(z) = self.mean_special(&x, &y) {
            return z;
        }
        let (a, b) = if x <= y { (&*x, &*y) } else { (&*y, &*x) };
        if !self.exact && b.adjusted() - a.adjusted() > (self.p + 2).max(a.precision() + 1) as i64 {
            // Write 2a = M * U with at least p+2 digits in M. The
            // correction M*a/(a+b) lies strictly between zero and one.
            // Thus floor(H/U) = M-1, with a nonzero tail.
            let twice = a.coeff.add(&a.coeff);
            let shift = (self.p + 2).saturating_sub(twice.digits());
            let q = twice.scale(shift).sub(&Small(1));
            return self.finish(Decimal::raw(false, q, a.exp - shift as i64), true);
        }

        // Cancel the smaller exponent before dividing. Check the span
        // before converting an exponent difference to a machine index.
        let min = a.exp.min(b.exp);
        if b.adjusted() - min >= self.math_places() as i64 {
            return self.limit();
        }
        let left = a.coeff.scale((a.exp - min) as usize);
        let right = b.coeff.scale((b.exp - min) as usize);
        let denominator = Decimal::raw(false, left.add(&right), 0);
        let product = a.coeff.mul(&b.coeff);
        let numerator = Decimal::raw(false, product.add(&product), a.exp.max(b.exp));
        self.div(&numerator, &denominator)
    }

    /// Shared domain, zero convention and coefficient budget.
    fn mean_special(&mut self, x: &Decimal, y: &Decimal) -> Option<Decimal> {
        if let Some(nan) = self.nan(&[x, y]) {
            return Some(nan);
        }
        if !x.is_finite() || !y.is_finite() || x < &Decimal::ZERO || y < &Decimal::ZERO {
            return Some(self.invalid());
        }
        if x.is_zero() || y.is_zero() {
            return Some(self.round(&Decimal::ZERO));
        }
        if (!self.exact && self.p > self.math_places())
            || x.precision().saturating_add(y.precision()) > self.math_places()
        {
            return Some(self.limit());
        }
        None
    }
}
