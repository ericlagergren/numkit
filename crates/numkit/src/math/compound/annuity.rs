//! Level payments in arrears or in advance. See docs/math/annuities.md.

use core::cmp::Ordering;

use super::{exact_power, finer, power, span, workspace};
use crate::{Context, Decimal, Operand, Rounding, Small, Status, coeff::fits};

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

/// Positive value `sig * 10^shift` with `sig` normalized to `[1, 10)` so
/// intermediate sums and products stay clear of exponent limits. When
/// `strict` is set, the true quantity lies strictly away from this bound
/// (`>` for `Floor`, `<` for `Ceiling`).
#[derive(Clone)]
struct Scaled {
    /// Positive significand normalized into `[1, 10)`.
    sig: Decimal,
    /// Base-ten exponent shift applied to `sig`.
    shift: i128,
    /// Whether the true value lies strictly away from this bound.
    strict: bool,
}

impl Scaled {
    /// Exact unit value `1`.
    const ONE: Self = Self {
        sig: Decimal::ONE,
        shift: 0,
        strict: false,
    };

    /// Normalize a finite positive decimal into `[1, 10)`.
    fn normalize(mut sig: Decimal, shift: i128, strict: bool) -> Self {
        debug_assert!(sig.is_finite() && !sig.is_zero() && !sig.neg);
        let adj = sig.adjusted();
        sig.exp -= adj;
        Self {
            sig,
            shift: shift + i128::from(adj),
            strict,
        }
    }

    /// A workspace operation that runs out of storage returns a NaN.
    fn from_bound(sig: Decimal, shift: i128, strict: bool) -> Option<Self> {
        sig.is_finite().then(|| Self::normalize(sig, shift, strict))
    }

    /// Normalize the magnitude of an existing finite nonzero decimal.
    fn from_decimal(x: &Decimal) -> Self {
        let mut mag = x.clone();
        mag.neg = false;
        Self::normalize(mag, 0, false)
    }

    /// Compare magnitudes of two normalized positive values.
    fn cmp_mag(&self, other: &Self) -> Ordering {
        self.shift
            .cmp(&other.shift)
            .then_with(|| self.sig.total_cmp(&other.sig))
    }

    /// Multiply two positive bounds outward at precision `p`.
    fn mul(&self, other: &Self, p: usize, mode: Rounding) -> Option<Self> {
        let mut cx = workspace(p, mode);
        let sig = cx.mul(&self.sig, &other.sig);
        let strict = self.strict || other.strict || cx.status().contains(Status::INEXACT);
        Self::from_bound(sig, self.shift + other.shift, strict)
    }

    /// Compute `self * growth + block` outward at precision `p`.
    fn fma(&self, growth: &Self, block: &Self, p: usize, mode: Rounding) -> Option<Self> {
        let prod_shift = self.shift + growth.shift;
        let gap = prod_shift - block.shift;
        let mut cx = workspace(p, mode);
        if gap > p as i128 + 3 {
            // 0 < block / 10^prod_shift < 10^(1 - gap) <= 10^(-p - 3) < 10^(-p - 2).
            let sig = if mode == Rounding::Floor {
                cx.mul(&self.sig, &growth.sig)
            } else {
                let tiny = Decimal::raw(false, Small(1), -(p as i64) - 2);
                cx.fma(&self.sig, &growth.sig, &tiny)
            };
            return Self::from_bound(sig, prod_shift, true);
        }
        if gap < -(p as i128) - 4 {
            // 0 < (self * growth) / 10^block.shift < 10^(2 + gap) <= 10^(-p - 3) < 10^(-p - 2).
            return if mode == Rounding::Floor {
                Some(Self {
                    sig: block.sig.clone(),
                    shift: block.shift,
                    strict: true,
                })
            } else {
                let tiny = Decimal::raw(false, Small(1), -(p as i64) - 2);
                let sig = cx.add(&block.sig, &tiny);
                Self::from_bound(sig, block.shift, true)
            };
        }
        let mut shifted = block.sig.clone();
        shifted.exp -= gap as i64;
        let sig = cx.fma(&self.sig, &growth.sig, &shifted);
        let strict =
            self.strict || growth.strict || block.strict || cx.status().contains(Status::INEXACT);
        Self::from_bound(sig, prod_shift, strict)
    }
}

/// Outwardly enclose `1 + rate` (or its reciprocal when `inverse` is true)
/// without depending on global exponent headroom.
fn factor_scaled(rate: &Decimal, inverse: bool, p: usize, mode: Rounding) -> Option<Scaled> {
    let base_mode = if inverse {
        if mode == Rounding::Floor {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        }
    } else {
        mode
    };
    let mut cx = workspace(p, base_mode);
    let adj = rate.adjusted();
    let base = if !rate.neg && adj > p as i64 + 3 {
        // 1 + rate > rate and (1 + rate) / 10^adj = rate_norm + 10^(-adj) < rate_norm + 10^(-p - 2).
        let norm = Scaled::from_decimal(rate);
        let sig = if base_mode == Rounding::Floor {
            cx.round(&norm.sig)
        } else {
            let tiny = Decimal::raw(false, Small(1), -(p as i64) - 2);
            cx.add(&norm.sig, &tiny)
        };
        Scaled::from_bound(sig, norm.shift, true)?
    } else if adj < -(p as i64) - 3 {
        // |rate| < 10^(-p - 3) < 10^(-p - 2).
        let sig = match (rate.neg, base_mode) {
            (false, Rounding::Floor) | (true, Rounding::Ceiling) => Decimal::ONE,
            (false, _) => {
                let tiny = Decimal::raw(false, Small(1), -(p as i64) - 2);
                cx.add(&Decimal::ONE, &tiny)
            }
            (true, _) => {
                let tiny = Decimal::raw(true, Small(1), -(p as i64) - 2);
                cx.add(&Decimal::ONE, &tiny)
            }
        };
        Scaled::from_bound(sig, 0, true)?
    } else {
        let sum = cx.add(&Decimal::ONE, rate);
        let strict = cx.status().contains(Status::INEXACT);
        Scaled::from_bound(sum, 0, strict)?
    };
    if !inverse {
        return Some(base);
    }
    let mut inv_cx = workspace(p, mode);
    let q = inv_cx.div(&Decimal::ONE, &base.sig);
    let strict = base.strict || inv_cx.status().contains(Status::INEXACT);
    Scaled::from_bound(q, -base.shift, strict)
}

/// Outwardly enclose `num / den` for positive finite decimals using normalized
/// significands and an `i128` shift.
fn div_scaled(num: &Decimal, den: &Decimal, p: usize, mode: Rounding) -> Option<Scaled> {
    let n = Scaled::from_decimal(num);
    let d = Scaled::from_decimal(den);
    let mut cx = workspace(p, mode);
    let q = cx.div(&n.sig, &d.sig);
    let strict = cx.status().contains(Status::INEXACT);
    Scaled::from_bound(q, n.shift - d.shift, strict)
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
) -> Option<Scaled> {
    let mut growth = factor_scaled(rate, discount, p, mode)?;
    // An immediate payment is undiscounted at time zero and earns
    // one period of growth by the end of the first period.
    let mut block = match (timing, discount) {
        (Timing::Start, true) | (Timing::End, false) => Scaled::ONE,
        (Timing::Start, false) | (Timing::End, true) => growth.clone(),
    };
    let mut total: Option<Scaled> = None;
    while n != 0 {
        if n & 1 != 0 {
            total = Some(match total {
                None => block.clone(),
                Some(t) => t.fma(&growth, &block, p, mode)?,
            });
        }
        n >>= 1;
        if n != 0 {
            block = block.fma(&growth, &block, p, mode)?;
            growth = growth.mul(&growth, p, mode)?;
        }
    }
    Some(total.unwrap_or(Scaled::ONE))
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
            let Some(lo) = sum(rate, n, discount, timing, p, Rounding::Floor) else {
                return self.limit();
            };
            let Some(hi) = sum(rate, n, discount, timing, p, Rounding::Ceiling) else {
                return self.limit();
            };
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

    /// Round `amount * bound` with an optional infinitesimal nudge in `dir`
    /// (`-1` below, `0` exact, `+1` above) on the magnitude.
    fn round_product_bound(&mut self, amount: &Decimal, bound: &Scaled, dir: i8) -> Decimal {
        let exp128 = i128::from(amount.exp) + i128::from(bound.sig.exp) + bound.shift;
        let coeff = amount.coeff.mul(&bound.sig.coeff);
        let adj128 = exp128 + coeff.digits() as i128 - 1;
        if adj128 > i128::from(self.emax) {
            return self.overflow(amount.neg);
        }
        if adj128 < i128::from(self.etiny()) - 1 {
            return self.extreme(amount.neg, false);
        }
        let mut x = Decimal::raw(amount.neg, coeff, exp128 as i64);
        if dir == 0 {
            return self.finish(x, false);
        }
        let adj = x.adjusted();
        let target = if adj < self.emin {
            self.etiny() - 2
        } else {
            adj - self.p as i64 - 2
        };
        let f = x.exp.min(target);
        let pad = (x.exp - f).max(0) as u64;
        if pad > 0 {
            if !fits(x.precision() as u64 + pad) {
                return self.limit();
            }
            x.coeff = x.coeff.scale(pad as usize);
            x.exp = f;
        }
        if dir < 0 {
            x.coeff = x.coeff.sub(&Small(1));
        }
        self.finish(x, true)
    }

    /// Round `amount / bound` with an optional infinitesimal nudge in `dir`
    /// (`-1` below, `0` exact, `+1` above) on the magnitude.
    fn round_quotient_bound(&mut self, amount: &Decimal, bound: &Scaled, dir: i8) -> Decimal {
        let amount_norm = Scaled::from_decimal(amount);
        let q_shift = amount_norm.shift - bound.shift;
        let adj = if amount_norm.sig.total_cmp(&bound.sig) != Ordering::Less {
            q_shift
        } else {
            q_shift - 1
        };
        if adj > i128::from(self.emax) {
            return self.overflow(amount.neg);
        }
        if adj < i128::from(self.etiny()) - 1 {
            return self.extreme(amount.neg, false);
        }
        let target = if adj < i128::from(self.emin) {
            i128::from(self.etiny()) - 2
        } else {
            adj - self.p as i128 - 2
        };
        let e_num = i128::from(amount_norm.sig.exp) + q_shift - target - i128::from(bound.sig.exp);
        let (num_digits, den_digits) = if e_num >= 0 {
            let Some(n) = (amount_norm.sig.precision() as u64).checked_add(e_num as u64) else {
                return self.limit();
            };
            (n, bound.sig.precision() as u64)
        } else {
            let Some(d) = (bound.sig.precision() as u64).checked_add((-e_num) as u64) else {
                return self.limit();
            };
            (amount_norm.sig.precision() as u64, d)
        };
        if !fits(num_digits) || !fits(den_digits) {
            return self.limit();
        }
        let (scaled_num, scaled_den) = if e_num >= 0 {
            (
                amount_norm.sig.coeff.scale(e_num as usize),
                bound.sig.coeff.clone(),
            )
        } else {
            (
                amount_norm.sig.coeff,
                bound.sig.coeff.scale((-e_num) as usize),
            )
        };
        let (mut q, rem) = scaled_num.div_rem(&scaled_den);
        let mut sticky = rem != Small(0);
        if dir > 0 {
            sticky = true;
        } else if dir < 0 && !sticky {
            q = q.sub(&Small(1));
            sticky = true;
        }
        let mut exp = target as i64;
        if !sticky {
            let preferred = i128::from(amount.exp) - (i128::from(bound.sig.exp) + bound.shift);
            if preferred > target {
                let limit = (preferred - target).min(q.digits().saturating_sub(1) as i128) as usize;
                exp += q.strip(limit) as i64;
            }
        }
        self.finish(Decimal::raw(amount.neg, q, exp), sticky)
    }

    /// The true multiplier lies in `[lo, hi]` (open at an endpoint when its
    /// `strict` bit is set). Require agreement on value and flags and rule out
    /// an exact answer by enclosing the implied multiplier.
    fn round_annuity(
        &mut self,
        amount: &Decimal,
        payment: bool,
        lo: &Scaled,
        hi: &Scaled,
        p: usize,
    ) -> Option<Decimal> {
        let amt_adj = i128::from(amount.adjusted());
        if payment {
            if amt_adj + 1 - lo.shift < i128::from(self.etiny()) - 1 {
                return Some(self.extreme(amount.neg, false));
            }
            if amt_adj - 1 - hi.shift > i128::from(self.emax) {
                return Some(self.overflow(amount.neg));
            }
        } else {
            if amt_adj + lo.shift > i128::from(self.emax) {
                return Some(self.overflow(amount.neg));
            }
            if amt_adj + 1 + hi.shift < i128::from(self.etiny()) - 1 {
                return Some(self.extreme(amount.neg, false));
            }
        }
        let apply = |cx: &mut Self, m: &Scaled, dir: i8| {
            if payment {
                cx.round_quotient_bound(amount, m, dir)
            } else {
                cx.round_product_bound(amount, m, dir)
            }
        };
        if lo.cmp_mag(hi).is_eq() && !lo.strict && !hi.strict {
            return Some(apply(self, lo, 0));
        }
        let lo_dir = if payment {
            -i8::from(lo.strict)
        } else {
            i8::from(lo.strict)
        };
        let hi_dir = if payment {
            i8::from(hi.strict)
        } else {
            -i8::from(hi.strict)
        };
        let mut cx = *self;
        cx.clear_status();
        let a = apply(&mut cx, lo, lo_dir);
        let flags = cx.clear_status();
        if flags.contains(Status::INSUFFICIENT_STORAGE) {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Some(a);
        }
        let b = apply(&mut cx, hi, hi_dir);
        if cx.status().contains(Status::INSUFFICIENT_STORAGE) {
            self.raise(Status::INSUFFICIENT_STORAGE);
            return Some(b);
        }
        if !a.total_cmp(&b).is_eq() || flags != cx.status() || !flags.contains(Status::INEXACT) {
            return None;
        }
        if a.is_finite() && !a.is_zero() {
            let (num, den) = if payment { (amount, &a) } else { (&a, amount) };
            let Some(implied_hi) = div_scaled(num, den, p, Rounding::Ceiling) else {
                return Some(self.limit());
            };
            let Some(implied_lo) = div_scaled(num, den, p, Rounding::Floor) else {
                return Some(self.limit());
            };
            let above_lo = match implied_hi.cmp_mag(lo) {
                Ordering::Greater => true,
                Ordering::Equal => !lo.strict && !implied_hi.strict,
                Ordering::Less => false,
            };
            let below_hi = match implied_lo.cmp_mag(hi) {
                Ordering::Less => true,
                Ordering::Equal => !hi.strict && !implied_lo.strict,
                Ordering::Greater => false,
            };
            if above_lo && below_hi {
                return None;
            }
        }
        self.raise(flags);
        Some(a)
    }
}
