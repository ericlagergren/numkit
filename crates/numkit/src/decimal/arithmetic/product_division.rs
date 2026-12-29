//! Product division with a natural exponent or an explicit output scale.

use core::cmp::Ordering;

use crate::{Coeff, Context, Decimal, Operand, Small, Status};

impl Context {
    /// Evaluate `x * factor / divisor`, rounding only the final quotient.
    /// The preferred exponent is the sum of the factor exponents minus
    /// the divisor exponent. Zero times infinity is invalid, as in FMA.
    /// Otherwise NaNs propagate and [`Self::div`] handles special values.
    pub fn mul_div(
        &mut self,
        x: &impl Operand,
        factor: &impl Operand,
        divisor: &impl Operand,
    ) -> Decimal {
        self.product_division(
            &x.as_decimal(),
            &factor.as_decimal(),
            &divisor.as_decimal(),
            None,
        )
    }

    /// Divide once at the requested number of decimal places. Negative
    /// scales round to tens, hundreds and larger units. The requested
    /// exponent must be storable and the rounded coefficient must fit the
    /// precision, otherwise this returns quiet NaN with `INVALID_OPERATION`.
    /// Refused storage for alignment signals `INSUFFICIENT_STORAGE`.
    ///
    /// NaNs, infinite dividends and zero divisors follow [`Self::div`].
    /// A finite value divided by infinity gives signed zero at the requested
    /// scale. As with [`Self::quantize`], this operation never signals underflow.
    pub fn div_to_scale(
        &mut self,
        x: &impl Operand,
        divisor: &impl Operand,
        scale: i64,
    ) -> Decimal {
        self.divide_at(&x.as_decimal(), &divisor.as_decimal(), scale)
    }

    /// Evaluate `x * factor / divisor` directly at the requested scale,
    /// with the special-value rules of [`Self::mul_div`] and scale rules
    /// of [`Self::div_to_scale`]. The product need not fit the context.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut context = Context::new(3)?;
    /// let x = Decimal::from(999);
    /// let two = Decimal::from(2);
    /// assert_eq!(context.mul_div_to_scale(&x, &two, &two, 0), x);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn mul_div_to_scale(
        &mut self,
        x: &impl Operand,
        factor: &impl Operand,
        divisor: &impl Operand,
        scale: i64,
    ) -> Decimal {
        self.product_division(
            &x.as_decimal(),
            &factor.as_decimal(),
            &divisor.as_decimal(),
            Some(scale),
        )
    }

    /// Evaluate the exact product after the FMA special-value checks.
    fn product_division(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        d: &Decimal,
        scale: Option<i64>,
    ) -> Decimal {
        if (x.is_infinite() && y.is_zero()) || (x.is_zero() && y.is_infinite()) {
            return self.invalid();
        }
        if let Some(n) = self.nan(&[x, y, d]) {
            return n;
        }
        let p = self.product(x, y);
        match scale {
            Some(s) => self.divide_at(&p, d, s),
            None => self.div(&p, d),
        }
    }

    /// Form only as many digits as the exact output scale requires.
    fn divide_at(&mut self, x: &Decimal, d: &Decimal, scale: i64) -> Decimal {
        if !x.is_finite() || d.is_nan() || d.is_zero() {
            return self.div(x, d);
        }
        let Some(e) = scale.checked_neg() else {
            return self.invalid();
        };
        if e < self.etiny() || e > self.etop() {
            return self.invalid();
        }
        let neg = x.neg ^ d.neg;
        if x.is_zero() || d.is_infinite() {
            return Decimal::raw(neg, Small(0), e);
        }

        // delta bounds the leading digit position in destination units.
        // Avoid expanding exponents that cannot affect the decision.
        let delta = x.adjusted() - d.adjusted() - e;
        if delta > self.p as i64 {
            return self.invalid();
        }
        let shift = x.exp - d.exp - e;
        let (q, changed) = if delta < -1 {
            let up = self.rounding.increment(neg, 0, Ordering::Less);
            (Small(u128::from(up)), true)
        } else {
            let Some(result) = self.round_ratio(&x.coeff, &d.coeff, shift, neg) else {
                return self.limit();
            };
            result
        };
        let z = Decimal::raw(neg, q, e);
        if z.precision() > self.p || z.adjusted() > self.emax {
            return self.invalid();
        }
        if changed {
            self.raise(Status::INEXACT | Status::ROUNDED);
        } else if shift < 0 {
            self.raise(Status::ROUNDED);
        }
        self.finish(z, false)
    }

    /// Round an integer quotient after bounded alignment. Both callers
    /// have excluded shifts larger than the input and output digit budgets.
    pub(super) fn round_ratio(
        &self,
        a: &Coeff,
        b: &Coeff,
        shift: i64,
        neg: bool,
    ) -> Option<(Coeff, bool)> {
        // A wide precision budget can still exceed available storage.
        if shift > 0 && !crate::coeff::fits(a.digits() as u64 + shift as u64) {
            return None;
        }
        let scaled;
        let divisor = if shift < 0 {
            scaled = b.scale((-shift) as usize);
            &scaled
        } else {
            b
        };
        let (mut count, r) = a.scaled_div(divisor, shift.max(0) as usize);
        let changed = r != Small(0);
        if changed
            && self
                .rounding
                .increment(neg, count.last(), r.cmp(&divisor.sub(&r)))
        {
            count.increment();
        }
        Some((count, changed))
    }
}
