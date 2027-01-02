//! Product division with a natural exponent or an explicit output scale.

use core::cmp::Ordering;

use crate::{Coeff, Context, Decimal, Operand, Small, Status, bounded::compact::POW10, limbs};

/// Normalize a nonzero coefficient to 37 or 38 leading digits.
#[inline]
fn leading<const WIDTH: usize>(x: &Decimal, digits: usize) -> Option<u128> {
    if let Small(n) = x.coeff {
        return if digits <= WIDTH {
            Some(n * POW10.get(WIDTH - digits)?)
        } else {
            Some(n / POW10.get(digits - WIDTH)?)
        };
    }
    let head = x
        .decimal_ref(&mut [0; 5])
        .leading_digits(digits as i64, true)?;
    Some(if WIDTH == 37 { head / 10 } else { head })
}

/// Certify the exact quotient or a prefix with at least 35 digits and a
/// nonzero tail. Read only three radix words per coefficient and use one
/// fixed-width multiplication and division. An ambiguous prefix falls back
/// to the exact product.
fn product_quotient_prefix(x: &Decimal, y: &Decimal, d: &Decimal) -> Option<(u128, i64, bool)> {
    let (dx, dy, dd) = (x.precision(), y.precision(), d.precision());
    let a = leading::<37>(x, dx)?;
    let b = leading::<37>(y, dy)?;
    let c = leading::<38>(d, dd)?;
    let preferred = x.exp + y.exp - d.exp;
    let exp = preferred + dx as i64 + dy as i64 - dd as i64 - 36;

    // 10^34 <= floor(a*b/c) < 10^37 <= c. The quotient fits two limbs.
    let n = limbs::mul::<2>(limbs::unpair(a), limbs::unpair(b));
    let z = limbs::divide(n, limbs::unpair(c));
    let q = limbs::pair(z.quotient);
    let r = limbs::pair(z.rem) >> z.shift;
    if dx <= 37 && dy <= 37 && dd <= 38 {
        if r == 0 {
            // Strip only up to the preferred exponent. If exp already
            // exceeds it, the 35 or more digits will force a precision cut.
            let (q, zeros) = limbs::strip_by_inverse(z.quotient, preferred - exp);
            return Some((limbs::pair(q), exp + zeros, false));
        }
        return Some((q, exp, true));
    }

    // The scaled quotient is (a+alpha)(b+beta)/(c+gamma), with each tail
    // in [0, 1). Subtract q times the denominator from the numerator.
    // The residual is strictly between r-q and r+a+b+1.
    let upper = r + a + b + 1;
    if r >= q && upper <= c {
        return Some((q, exp, true));
    }

    // The quotient lies strictly between q-1 and q+3, since q<c
    // and a+b+1<2c. Try dropping one or two digits while keeping 35.
    let (prefix, step, drop) = if q >= 10u128.pow(36) {
        (q / 100, 100, 2)
    } else if q >= 10u128.pow(35) {
        (q / 10, 10, 1)
    } else {
        return None;
    };
    // Prove the quotient is strictly between prefix*step and the next
    // multiple of step. Only gaps of one or two need an upper-bound test.
    let tail = q - prefix * step;
    let gap = step - tail;
    if (tail != 0 || r >= q) && (gap >= 3 || upper <= gap * c) {
        Some((prefix, exp + drop, true))
    } else {
        None
    }
}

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

    /// Evaluate the quotient after the FMA special-value checks.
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
        let p = if let (Small(a), Small(b)) = (&x.coeff, &y.coeff)
            && x.is_finite()
            && y.is_finite()
            && let Some(n) = a.checked_mul(*b)
        {
            Decimal::raw(x.neg ^ y.neg, Small(n), x.exp + y.exp)
        } else {
            if scale.is_none()
                && !self.exact
                && self.p <= 34
                && x.is_finite()
                && y.is_finite()
                && d.is_finite()
                && !x.is_zero()
                && !y.is_zero()
                && !d.is_zero()
                && let Some((q, exp, sticky)) = product_quotient_prefix(x, y, d)
            {
                return self.finish(Decimal::raw(x.neg ^ y.neg ^ d.neg, Small(q), exp), sticky);
            }
            self.product(x, y)
        };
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
