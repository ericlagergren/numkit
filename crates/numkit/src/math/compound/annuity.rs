//! Level payments in arrears. See docs/math/annuities.md.

use super::{MATH_PLACES, exact_power, factor, power, workspace};
use crate::{Context, Decimal, DecimalOperand, Rounding, Status};

/// Which variable to solve for in an ordinary annuity.
#[derive(Clone, Copy, PartialEq)]
enum Value {
    /// Equal payment at each period end.
    Payment,
    /// Discounted sum at time zero.
    Present,
    /// Accumulated sum at maturity.
    Future,
}

/// Exact coefficient product without applying destination limits.
fn product(a: &Decimal, b: &Decimal) -> Decimal {
    Decimal::raw(a.neg ^ b.neg, a.coeff.mul(&b.coeff), a.exp + b.exp)
}

/// Sum n terms in O(log n) steps without subtracting almost equal
/// powers. A block consists of its geometric sum and its growth factor.
fn sum(rate: &Decimal, mut n: u32, discount: bool, p: usize, mode: Rounding) -> Decimal {
    let mut cx = workspace(p, mode);
    let mut growth = factor(rate, discount, p, mode);
    let mut block = if discount {
        growth.clone()
    } else {
        Decimal::ONE
    };
    let mut total = Decimal::ZERO;
    while n != 0 {
        if n & 1 != 0 {
            total = if total.is_zero() {
                block.clone()
            } else {
                cx.fma(&total, &growth, &block)
            };
        }
        n >>= 1;
        if n != 0 {
            block = cx.fma(&block, &growth, &block);
            growth = cx.mul(&growth, &growth);
        }
    }
    total
}

impl Context {
    /// Level payment at each period end for the given present principal.
    /// The payment keeps the principal's sign. The rate is per period,
    /// finite and greater than −1. The principal must be finite and
    /// the period count positive. NaNs propagate. Other domain errors
    /// signal [`Status::INVALID_OPERATION`].
    ///
    /// The payment is rounded once, without intermediate postings.
    /// The finite precision and combined operand digit count are each
    /// limited to 100,000. Unresolved results return a quiet NaN and
    /// signal [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(5)?;
    /// let p = cx.payment(&Decimal::new(5, 3), 6, &Decimal::from(1000));
    /// assert_eq!(p, Decimal::new(16960, 2));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn payment(
        &mut self,
        rate: &impl DecimalOperand,
        periods: u32,
        principal: &impl DecimalOperand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &principal.as_decimal(),
            Value::Payment,
        )
    }

    /// Present value of equal end-of-period payments. Zero periods give
    /// positive zero. Other domain and limit rules follow [`Self::payment`].
    pub fn present_value(
        &mut self,
        rate: &impl DecimalOperand,
        periods: u32,
        payment: &impl DecimalOperand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Present,
        )
    }

    /// Value immediately after the last end-of-period payment. Zero periods
    /// give positive zero. Other domain and limit rules follow [`Self::payment`].
    pub fn future_value(
        &mut self,
        rate: &impl DecimalOperand,
        periods: u32,
        payment: &impl DecimalOperand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Future,
        )
    }

    /// Dispatch domain checks, exact quotients and adaptive sums.
    fn annuity(&mut self, rate: &Decimal, n: u32, amount: &Decimal, value: Value) -> Decimal {
        if let Some(nan) = self.nan(&[rate, amount]) {
            return nan;
        }
        let payment = value == Value::Payment;
        let discount = value != Value::Future;
        if !rate.is_finite() || !amount.is_finite() || *rate <= -Decimal::ONE || (payment && n == 0)
        {
            return self.invalid();
        }
        if n == 0 {
            return self.round(&Decimal::ZERO);
        }
        if amount.is_zero() {
            return self.round(amount);
        }
        let digits = amount.precision().saturating_add(rate.precision());
        if digits > MATH_PLACES || (!self.exact && self.p > MATH_PLACES) {
            return self.limit();
        }
        let periods = Decimal::from(n);
        if rate.is_zero() {
            return if payment {
                self.div(amount, &periods)
            } else {
                self.mul(amount, &periods)
            };
        }
        if n == 1 {
            if payment {
                return self.fma(amount, rate, amount);
            }
            if !discount {
                return self.round(amount);
            }
        }

        // Clear the denominator before any context rounding.
        if let Some(v) = exact_power(rate, n) {
            let mut exact = Context::UNLIMITED;
            let delta = exact.sub(&v, &Decimal::ONE);
            let divisor = if discount {
                product(rate, &v)
            } else {
                rate.clone()
            };
            return if payment {
                self.div(&product(amount, &divisor), &delta)
            } else {
                self.div(&product(amount, &delta), &divisor)
            };
        }
        if self.exact {
            return self.limit();
        }

        // In both limiting regimes the exact magnitude lies on a
        // known side of a rational within one small relative step.
        let width = digits + self.p + 16;
        if rate.adjusted() < -(width as i64) - 12 {
            let increases = rate.neg == (value == Value::Present);
            return if payment {
                self.perturb(amount, &periods, width, increases)
            } else {
                self.perturb(&product(amount, &periods), &Decimal::ONE, width, increases)
            };
        }
        if rate.neg != discount {
            let tail = power(rate, n, discount, 32, Rounding::Ceiling);
            if tail.adjusted() < -(width as i64) - 2 {
                let magnitude = rate.abs();
                return if payment {
                    self.perturb(&product(amount, &magnitude), &Decimal::ONE, width, true)
                } else {
                    self.perturb(amount, &magnitude, width, false)
                };
            }
        }

        let mut p = (self.p + 18).min(MATH_PLACES);
        loop {
            let lo = sum(rate, n, discount, p, Rounding::Floor);
            let hi = sum(rate, n, discount, p, Rounding::Ceiling);
            if let Some(z) = self.round_annuity(amount, payment, &lo, &hi, p) {
                return z;
            }
            if p == MATH_PLACES {
                return self.limit();
            }
            p = (p * 2).min(MATH_PLACES);
        }
    }

    /// Perturb the magnitude of a/b by a relative factor of 1 ± 10^-w.
    fn perturb(&mut self, a: &Decimal, b: &Decimal, w: usize, up: bool) -> Decimal {
        let m = a.coeff.scale(w);
        let q = if up { m.add(&a.coeff) } else { m.sub(&a.coeff) };
        self.div(&Decimal::raw(a.neg, q, a.exp - w as i64), b)
    }

    /// The true multiplier is in [lo,hi]. Require agreement on flags
    /// and rule out an exact answer by enclosing the implied multiplier.
    fn round_annuity(
        &mut self,
        amount: &Decimal,
        payment: bool,
        lo: &Decimal,
        hi: &Decimal,
        p: usize,
    ) -> Option<Decimal> {
        // A very large geometric sum can overflow even the working
        // range. The finite lower bound can still decide the result.
        if payment && amount.adjusted() + 1 - lo.adjusted() < self.etiny() - 1 {
            return Some(self.extreme(amount.neg, false));
        }
        if !payment && amount.adjusted() + lo.adjusted() > self.emax {
            return Some(self.overflow(amount.neg));
        }
        let apply = |cx: &mut Self, m: &Decimal| {
            if payment {
                cx.div(amount, m)
            } else {
                cx.mul(amount, m)
            }
        };
        if lo == hi {
            return Some(apply(self, lo));
        }
        let mut cx = *self;
        cx.clear_status();
        let a = apply(&mut cx, lo);
        let flags = cx.clear_status();
        let b = apply(&mut cx, hi);
        if !a.total_cmp(&b).is_eq() || flags != cx.status() || !flags.contains(Status::INEXACT) {
            return None;
        }
        if a.is_finite() && !a.is_zero() {
            let (num, den) = if payment { (amount, &a) } else { (&a, amount) };
            if workspace(p, Rounding::Ceiling).div(num, den) >= *lo
                && workspace(p, Rounding::Floor).div(num, den) <= *hi
            {
                return None;
            }
        }
        self.raise(flags);
        Some(a)
    }
}
