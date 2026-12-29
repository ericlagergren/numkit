//! Level payments in arrears or in advance. See docs/math/annuities.md.

use super::{exact_power, factor, finer, power, span, workspace};
use crate::{Context, Decimal, Operand, Rounding, Status};

/// Which variable to solve for in a level annuity.
#[derive(Clone, Copy, PartialEq)]
enum Value {
    /// Equal payment each period.
    Payment,
    /// Discounted sum at time zero.
    Present,
    /// Accumulated sum at maturity.
    Future,
}

/// When each period's payment is made.
#[derive(Clone, Copy, PartialEq)]
enum Timing {
    /// Ordinary annuity, with payments at times 1 through n.
    End,
    /// Annuity due, with payments at times 0 through n−1.
    Start,
}

/// Exact coefficient product without applying destination limits.
fn product(a: &Decimal, b: &Decimal) -> Decimal {
    Decimal::raw(a.neg ^ b.neg, a.coeff.mul(&b.coeff), a.exp + b.exp)
}

/// Sum n terms in O(log n) steps without subtracting almost equal
/// powers. A block consists of its geometric sum and its growth factor.
fn sum(
    rate: &Decimal,
    mut n: u32,
    discount: bool,
    timing: Timing,
    p: usize,
    mode: Rounding,
) -> Decimal {
    let mut cx = workspace(p, mode);
    let mut growth = factor(rate, discount, p, mode);
    // An immediate payment is undiscounted at time zero and earns
    // one period of growth by the end of the first period.
    let mut block = match (timing, discount) {
        (Timing::Start, true) | (Timing::End, false) => Decimal::ONE,
        (Timing::Start, false) | (Timing::End, true) => growth.clone(),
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
    /// Working precision grows until the rounding is decided. If the
    /// allocator refuses the space, the result is a quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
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
        rate: &impl Operand,
        periods: u32,
        principal: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &principal.as_decimal(),
            Value::Payment,
            Timing::End,
        )
    }

    /// Present value of equal end-of-period payments. Zero periods give
    /// positive zero. Other domain and storage rules follow [`Self::payment`].
    pub fn present_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Present,
            Timing::End,
        )
    }

    /// Value immediately after the last end-of-period payment. Zero periods
    /// give positive zero. Other domain and storage rules follow [`Self::payment`].
    pub fn future_value(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Future,
            Timing::End,
        )
    }

    /// Level payment at the start of each period for the given principal.
    /// The first payment is immediate. The result rounds once, with the
    /// sign, domain and resource rules of [`Self::payment`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(8)?;
    /// let rate = Decimal::new(25, 2);
    /// let cash = cx.payment_due(&rate, 2, &Decimal::from(180));
    /// assert_eq!(cash, Decimal::from(100));
    /// assert_eq!(cx.present_value_due(&rate, 2, &cash), Decimal::from(180));
    /// assert_eq!(cx.future_value_due(&rate, 2, &cash), Decimal::new(28125, 2));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn payment_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        principal: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &principal.as_decimal(),
            Value::Payment,
            Timing::Start,
        )
    }

    /// Value at time zero of equal payments starting immediately.
    /// Zero periods give positive zero. Other domain, rounding and
    /// storage rules follow [`Self::payment_due`].
    pub fn present_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Present,
            Timing::Start,
        )
    }

    /// Value one period after the last start-of-period payment.
    /// Zero periods give positive zero. Other domain, rounding and
    /// storage rules follow [`Self::payment_due`].
    pub fn future_value_due(
        &mut self,
        rate: &impl Operand,
        periods: u32,
        payment: &impl Operand,
    ) -> Decimal {
        self.annuity(
            &rate.as_decimal(),
            periods,
            &payment.as_decimal(),
            Value::Future,
            Timing::Start,
        )
    }

    /// Dispatch domain checks, exact quotients and adaptive sums.
    fn annuity(
        &mut self,
        rate: &Decimal,
        n: u32,
        amount: &Decimal,
        value: Value,
        timing: Timing,
    ) -> Decimal {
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
        let digits = amount.precision() + rate.precision();
        let periods = Decimal::from(n);
        if rate.is_zero() {
            return if payment {
                self.div(amount, &periods)
            } else {
                self.mul(amount, &periods)
            };
        }
        if n == 1 {
            match (timing, value) {
                (Timing::Start, Value::Future) | (Timing::End, Value::Payment) => {
                    return self.fma(amount, rate, amount);
                }
                (Timing::Start, _) | (Timing::End, Value::Future) => return self.round(amount),
                (Timing::End, Value::Present) => {}
            }
        }

        if let Some(v) = exact_power(rate, n, self.direct_digits()) {
            return self.exact_annuity(rate, amount, &v, value, timing);
        }
        if !self.refinable() {
            return self.limit();
        }

        // In the limiting regimes the exact magnitude lies on a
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
            // For an annuity due at a huge positive rate, 1 < P < 1+1/r.
            // Avoid ever aligning 1 and r across an unbounded exponent gap.
            if timing == Timing::Start && rate.adjusted() > width as i64 {
                return self.perturb(amount, &Decimal::ONE, width, !payment);
            }
            let tail = power(rate, n, discount, 32, Rounding::Ceiling);
            if tail.adjusted() < -(width as i64) - 2 {
                let magnitude = rate.abs();
                // Include the additional coefficient in the rational
                // separation bound for (1+r)/|r| and its reciprocal.
                let (base, w) = if timing == Timing::Start {
                    let mut exact = Context::UNLIMITED;
                    let base = exact.add(&Decimal::ONE, rate);
                    let w = width + base.precision();
                    (base, w)
                } else {
                    (Decimal::ONE, width)
                };
                if tail.adjusted() < -(w as i64) - 2 {
                    return if payment {
                        self.perturb(&product(amount, &magnitude), &base, w, true)
                    } else {
                        self.perturb(&product(amount, &base), &magnitude, w, false)
                    };
                }
            }
        }

        // An accumulated value is a finite sum of exact powers, so its
        // bounds become equal. A discounted one can be a boundary without a
        // terminating multiplier. The growth factor is then short, which
        // docs/math/annuities.md proves. Test for that after a first attempt.
        let mut short = discount;
        let mut p = self.p + 18;
        loop {
            let lo = sum(rate, n, discount, timing, p, Rounding::Floor);
            let hi = sum(rate, n, discount, timing, p, Rounding::Ceiling);
            if let Some(z) = self.round_annuity(amount, payment, &lo, &hi, p) {
                return z;
            }
            if short {
                short = false;
                let mut rate = rate.clone();
                rate.exp += rate.coeff.strip(rate.precision()) as i64;
                let limit = 16 * ((self.p + digits + 32) as u64 + span(&rate));
                if let Some(v) = exact_power(&rate, n, limit) {
                    return self.exact_annuity(&rate, amount, &v, value, timing);
                }
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }

    /// Evaluate from the exact growth factor v = (1+r)^n. Clear the
    /// denominator before any context rounding.
    fn exact_annuity(
        &mut self,
        rate: &Decimal,
        amount: &Decimal,
        v: &Decimal,
        value: Value,
        timing: Timing,
    ) -> Decimal {
        let mut exact = Self::UNLIMITED;
        let mut delta = exact.sub(v, &Decimal::ONE);
        if timing == Timing::Start {
            // Move every payment one period earlier before rounding.
            delta = product(&delta, &exact.add(&Decimal::ONE, rate));
        }
        let divisor = if value == Value::Future {
            rate.clone()
        } else {
            product(rate, v)
        };
        if value == Value::Payment {
            self.div(&product(amount, &divisor), &delta)
        } else {
            self.div(&product(amount, &delta), &divisor)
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
