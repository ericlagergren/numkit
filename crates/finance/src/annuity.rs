//! Level payments in arrears or in advance. See docs/math/annuities.md.

use core::cmp::Ordering;

use numkit::{Context, Decimal, DecimalUint, Operand, Rounding, Status};

use crate::{
    rates::direct_digits,
    support::{
        exact_product, finer, fits, shift_exponent, span_one as span, unit_decimal, wide_decimal,
        workspace,
    },
};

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

/// Build `(1+x)^n` exactly when both alignment and growth take at most
/// `limit` digits that the allocator can supply.
fn exact_power(x: &Decimal, n: u32, limit: u64) -> Option<Decimal> {
    if span(x) > limit || !fits(span(x)) {
        return None;
    }
    let mut exact = Context::UNLIMITED;
    let base = exact.add(&Decimal::ONE, x);
    let width = (base.precision() as u64).max(base.exponent().unsigned_abs());
    let digits = width.checked_mul(n.into())?;
    if digits > limit || !fits(digits) {
        return None;
    }
    let exp = base.exponent().checked_mul(i64::from(n))?;
    wide_decimal(false, base.into_coefficient().pow(n as usize), exp)
}

/// Reverse the initial rounding at a reciprocal denominator.
fn factor(x: &Decimal, inverse: bool, p: usize, mode: Rounding) -> Option<Decimal> {
    let mut cx = workspace(p, mode).ok()?;
    if inverse {
        let opposite = if mode == Rounding::Floor {
            Rounding::Ceiling
        } else {
            Rounding::Floor
        };
        let denominator = workspace(p, opposite).ok()?.add(&Decimal::ONE, x);
        Some(cx.div(&Decimal::ONE, &denominator))
    } else {
        Some(cx.add(&Decimal::ONE, x))
    }
}

/// One outward power. For a negative exponent raise the reciprocal
/// to |n| instead of rounding a large positive power first.
fn power(x: &Decimal, mut n: u32, inverse: bool, p: usize, mode: Rounding) -> Option<Decimal> {
    let mut cx = workspace(p, mode).ok()?;
    let mut base = factor(x, inverse, p, mode)?;
    let mut result = Decimal::ONE;
    while n != 0 {
        if n & 1 != 0 {
            result = cx.mul(&result, &base);
        }
        n >>= 1;
        if n != 0 {
            base = cx.mul(&base, &base);
        }
    }
    Some(result)
}

/// Exact coefficient product without applying destination limits.
fn product(a: &Decimal, b: &Decimal) -> Option<Decimal> {
    exact_product(a, b).ok()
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
    fn normalize(sig: Decimal, shift: i128, strict: bool) -> Option<Self> {
        debug_assert!(sig.is_finite() && !sig.is_zero() && !sig.is_sign_negative());
        let adj = sig.adjusted();
        let sig = shift_exponent(&sig, adj.checked_neg()?).ok()?;
        Some(Self {
            sig,
            shift: shift + i128::from(adj),
            strict,
        })
    }

    /// A workspace operation that runs out of storage returns a NaN.
    fn from_bound(sig: Decimal, shift: i128, strict: bool) -> Option<Self> {
        if !sig.is_finite() {
            return None;
        }
        Self::normalize(sig, shift, strict)
    }

    /// Normalize the magnitude of an existing finite nonzero decimal.
    fn from_decimal(x: &Decimal) -> Option<Self> {
        Self::normalize(x.abs(), 0, false)
    }

    /// Compare magnitudes of two normalized positive values.
    fn cmp_mag(&self, other: &Self) -> Ordering {
        self.shift
            .cmp(&other.shift)
            .then_with(|| self.sig.total_cmp(&other.sig))
    }

    /// Multiply two positive bounds outward at precision `p`.
    fn mul(&self, other: &Self, p: usize, mode: Rounding) -> Option<Self> {
        let mut cx = workspace(p, mode).ok()?;
        let sig = cx.mul(&self.sig, &other.sig);
        let strict = self.strict || other.strict || cx.status().contains(Status::INEXACT);
        Self::from_bound(sig, self.shift + other.shift, strict)
    }

    /// Compute `self * growth + block` outward at precision `p`.
    fn fma(&self, growth: &Self, block: &Self, p: usize, mode: Rounding) -> Option<Self> {
        let prod_shift = self.shift + growth.shift;
        let gap = prod_shift - block.shift;
        let mut cx = workspace(p, mode).ok()?;
        if gap > p as i128 + 3 {
            // 0 < block / 10^prod_shift < 10^(1 - gap) <= 10^(-p - 3) < 10^(-p - 2).
            let sig = if mode == Rounding::Floor {
                cx.mul(&self.sig, &growth.sig)
            } else {
                let tiny = unit_decimal(false, -(p as i64) - 2)?;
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
                let tiny = unit_decimal(false, -(p as i64) - 2)?;
                let sig = cx.add(&block.sig, &tiny);
                Self::from_bound(sig, block.shift, true)
            };
        }
        let shifted = shift_exponent(&block.sig, (gap as i64).checked_neg()?).ok()?;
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
    let mut cx = workspace(p, base_mode).ok()?;
    let adj = rate.adjusted();
    let base = if !rate.is_sign_negative() && adj > p as i64 + 3 {
        // 1 + rate > rate and (1 + rate) / 10^adj = rate_norm + 10^(-adj) < rate_norm + 10^(-p - 2).
        let norm = Scaled::from_decimal(rate)?;
        let sig = if base_mode == Rounding::Floor {
            cx.round(&norm.sig)
        } else {
            let tiny = unit_decimal(false, -(p as i64) - 2)?;
            cx.add(&norm.sig, &tiny)
        };
        Scaled::from_bound(sig, norm.shift, true)?
    } else if adj < -(p as i64) - 3 {
        // |rate| < 10^(-p - 3) < 10^(-p - 2).
        let sig = match (rate.is_sign_negative(), base_mode) {
            (false, Rounding::Floor) | (true, Rounding::Ceiling) => Decimal::ONE,
            (false, _) => {
                let tiny = unit_decimal(false, -(p as i64) - 2)?;
                cx.add(&Decimal::ONE, &tiny)
            }
            (true, _) => {
                let tiny = unit_decimal(true, -(p as i64) - 2)?;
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
    let mut inv_cx = workspace(p, mode).ok()?;
    let q = inv_cx.div(&Decimal::ONE, &base.sig);
    let strict = base.strict || inv_cx.status().contains(Status::INEXACT);
    Scaled::from_bound(q, -base.shift, strict)
}

/// Outwardly enclose `num / den` for positive finite decimals using normalized
/// significands and an `i128` shift.
fn div_scaled(num: &Decimal, den: &Decimal, p: usize, mode: Rounding) -> Option<Scaled> {
    let n = Scaled::from_decimal(num)?;
    let d = Scaled::from_decimal(den)?;
    let mut cx = workspace(p, mode).ok()?;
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
/// use numkit_finance::payment;
/// let mut cx = Context::new(5)?;
/// let p = payment(&mut cx, &Decimal::new(5, 3), 6, &Decimal::from(1000));
/// assert_eq!(p, Decimal::new(16960, 2));
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
pub fn payment(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    principal: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &principal.as_decimal(),
        Value::Payment,
        Timing::End,
    )
}

/// Present value of equal end-of-period payments. Zero periods give
/// positive zero. Other domain and storage rules follow [`payment`].
pub fn present_value(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    amount: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &amount.as_decimal(),
        Value::Present,
        Timing::End,
    )
}

/// Value immediately after the last end-of-period payment. Zero periods
/// give positive zero. Other domain and storage rules follow [`payment`].
pub fn future_value(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    amount: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &amount.as_decimal(),
        Value::Future,
        Timing::End,
    )
}

/// Level payment at the start of each period for the given principal.
/// The first payment is immediate. The result rounds once, with the
/// sign, domain and resource rules of [`payment`].
///
/// ```
/// use numkit::{Context, Decimal};
/// use numkit_finance::{future_value_due, payment_due, present_value_due};
/// let mut cx = Context::new(8)?;
/// let rate = Decimal::new(25, 2);
/// let cash = payment_due(&mut cx, &rate, 2, &Decimal::from(180));
/// assert_eq!(cash, Decimal::from(100));
/// assert_eq!(present_value_due(&mut cx, &rate, 2, &cash), Decimal::from(180));
/// assert_eq!(future_value_due(&mut cx, &rate, 2, &cash), Decimal::new(28125, 2));
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
pub fn payment_due(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    principal: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &principal.as_decimal(),
        Value::Payment,
        Timing::Start,
    )
}

/// Value at time zero of equal payments starting immediately.
/// Zero periods give positive zero. Other domain, rounding and
/// storage rules follow [`payment_due`].
pub fn present_value_due(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    amount: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &amount.as_decimal(),
        Value::Present,
        Timing::Start,
    )
}

/// Value one period after the last start-of-period payment.
/// Zero periods give positive zero. Other domain, rounding and
/// storage rules follow [`payment_due`].
pub fn future_value_due(
    cx: &mut Context,
    rate: &impl Operand,
    periods: u32,
    amount: &impl Operand,
) -> Decimal {
    annuity(
        cx,
        &rate.as_decimal(),
        periods,
        &amount.as_decimal(),
        Value::Future,
        Timing::Start,
    )
}

/// Dispatch domain checks, exact quotients and adaptive sums.
fn annuity(
    cx: &mut Context,
    rate: &Decimal,
    n: u32,
    amount: &Decimal,
    value: Value,
    timing: Timing,
) -> Decimal {
    if let Some(nan) = cx.propagate_nan(&[rate, amount]) {
        return nan;
    }
    let is_payment = value == Value::Payment;
    let discount = value != Value::Future;
    if !rate.is_finite() || !amount.is_finite() || *rate <= -Decimal::ONE || (is_payment && n == 0)
    {
        return cx.signal_invalid();
    }
    if n == 0 {
        return cx.round(&Decimal::ZERO);
    }
    if amount.is_zero() {
        return cx.round(amount);
    }
    let digits = amount.precision() + rate.precision();
    let periods = Decimal::from(n);
    if rate.is_zero() {
        return if is_payment {
            cx.div(amount, &periods)
        } else {
            cx.mul(amount, &periods)
        };
    }
    if n == 1 {
        match (timing, value) {
            (Timing::Start, Value::Future) | (Timing::End, Value::Payment) => {
                return cx.fma(amount, rate, amount);
            }
            (Timing::Start, _) | (Timing::End, Value::Future) => return cx.round(amount),
            (Timing::End, Value::Present) => {}
        }
    }

    if let Some(v) = exact_power(rate, n, direct_digits(cx)) {
        return exact_annuity(cx, rate, amount, &v, value, timing);
    }
    if cx.is_exact() || !fits(cx.precision() as u64) {
        return cx.signal_insufficient_storage();
    }

    // In the limiting regimes the exact magnitude lies on a
    // known side of a rational within one small relative step.
    let width = digits + cx.precision() + 16;
    if rate.adjusted() < -(width as i64) - 12 {
        let increases = rate.is_sign_negative() == (value == Value::Present);
        return if is_payment {
            perturb(cx, amount, &periods, width, increases)
        } else {
            let Some(p) = product(amount, &periods) else {
                return cx.signal_insufficient_storage();
            };
            perturb(cx, &p, &Decimal::ONE, width, increases)
        };
    }
    if rate.is_sign_negative() != discount {
        // For an annuity due at a huge positive rate, 1 < P < 1+1/r.
        // Avoid ever aligning 1 and r across an unbounded exponent gap.
        if timing == Timing::Start && rate.adjusted() > width as i64 {
            return perturb(cx, amount, &Decimal::ONE, width, !is_payment);
        }
        let Some(tail) = power(rate, n, discount, 32, Rounding::Ceiling) else {
            return cx.signal_insufficient_storage();
        };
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
                return if is_payment {
                    let Some(num) = product(amount, &magnitude) else {
                        return cx.signal_insufficient_storage();
                    };
                    perturb(cx, &num, &base, w, true)
                } else {
                    let Some(num) = product(amount, &base) else {
                        return cx.signal_insufficient_storage();
                    };
                    perturb(cx, &num, &magnitude, w, false)
                };
            }
        }
    }

    // An accumulated value is a finite sum of exact powers, so its
    // bounds become equal. A discounted one can be a boundary without a
    // terminating multiplier. The growth factor is then short, which
    // docs/math/annuities.md proves. Test for that after a first attempt.
    let mut short = discount;
    let mut p = cx.precision() + 18;
    loop {
        let Some(lo) = sum(rate, n, discount, timing, p, Rounding::Floor) else {
            return cx.signal_insufficient_storage();
        };
        let Some(hi) = sum(rate, n, discount, timing, p, Rounding::Ceiling) else {
            return cx.signal_insufficient_storage();
        };
        if let Some(z) = round_annuity(cx, amount, is_payment, &lo, &hi, p) {
            return z;
        }
        if short {
            short = false;
            let mut coeff = rate.clone().into_coefficient();
            let stripped = coeff.strip_zeros(rate.precision()) as i64;
            let Ok(rate) = Decimal::from_wide_coefficient(
                rate.is_sign_negative(),
                coeff,
                rate.exponent() + stripped,
            ) else {
                return cx.signal_insufficient_storage();
            };
            let limit = 16 * ((cx.precision() + digits + 32) as u64 + span(&rate));
            if let Some(v) = exact_power(&rate, n, limit) {
                return exact_annuity(cx, &rate, amount, &v, value, timing);
            }
        }
        let Some(next) = finer(p) else {
            return cx.signal_insufficient_storage();
        };
        p = next;
    }
}

/// Evaluate from the exact growth factor v = (1+r)^n. Clear the
/// denominator before any context rounding.
fn exact_annuity(
    cx: &mut Context,
    rate: &Decimal,
    amount: &Decimal,
    v: &Decimal,
    value: Value,
    timing: Timing,
) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let mut delta = exact.sub(v, &Decimal::ONE);
    if timing == Timing::Start {
        // Move every payment one period earlier before rounding.
        let Some(next) = product(&delta, &exact.add(&Decimal::ONE, rate)) else {
            return cx.signal_insufficient_storage();
        };
        delta = next;
    }
    let divisor = if value == Value::Future {
        rate.clone()
    } else {
        let Some(d) = product(rate, v) else {
            return cx.signal_insufficient_storage();
        };
        d
    };
    if value == Value::Payment {
        let Some(num) = product(amount, &divisor) else {
            return cx.signal_insufficient_storage();
        };
        cx.div(&num, &delta)
    } else {
        let Some(num) = product(amount, &delta) else {
            return cx.signal_insufficient_storage();
        };
        cx.div(&num, &divisor)
    }
}

/// Perturb the magnitude of a/b by a relative factor of 1 ± 10^-w.
fn perturb(cx: &mut Context, a: &Decimal, b: &Decimal, w: usize, up: bool) -> Decimal {
    let ac = a.clone().into_coefficient();
    let m = ac.scale10(w);
    let q = if up { m + ac } else { m - ac };
    let Some(exp) = a.exponent().checked_sub(w as i64) else {
        return cx.signal_insufficient_storage();
    };
    let Some(num) = wide_decimal(a.is_sign_negative(), q, exp) else {
        return cx.signal_insufficient_storage();
    };
    cx.div(&num, b)
}

/// Round `amount * bound` with an optional infinitesimal nudge in `dir`
/// (`-1` below, `0` exact, `+1` above) on the magnitude.
fn round_product_bound(cx: &mut Context, amount: &Decimal, bound: &Scaled, dir: i8) -> Decimal {
    let (emin, emax) = cx.exponents();
    let exp128 = i128::from(amount.exponent()) + i128::from(bound.sig.exponent()) + bound.shift;
    let coeff = amount
        .clone()
        .into_coefficient()
        .mul(&bound.sig.clone().into_coefficient());
    let adj128 = exp128 + coeff.digits() as i128 - 1;
    if adj128 > i128::from(emax) {
        return cx.signal_overflow(amount.is_sign_negative());
    }
    if adj128 < i128::from(cx.etiny()) - 1 {
        return cx.signal_underflow(amount.is_sign_negative());
    }
    let exp = exp128 as i64;
    if dir == 0 {
        return cx.finish_coefficient(amount.is_sign_negative(), coeff, exp, false);
    }
    let adj = adj128 as i64;
    let target = if adj < emin {
        cx.etiny() - 2
    } else {
        adj - cx.precision() as i64 - 2
    };
    let f = exp.min(target);
    let pad = (exp - f).max(0) as u64;
    let (coeff, exp) = if pad > 0 {
        if !fits(coeff.digits() as u64 + pad) {
            return cx.signal_insufficient_storage();
        }
        (coeff.scale10(pad as usize), f)
    } else {
        (coeff, exp)
    };
    let coeff = if dir < 0 {
        coeff - DecimalUint::new(1)
    } else {
        coeff
    };
    cx.finish_coefficient(amount.is_sign_negative(), coeff, exp, true)
}

/// Round `amount / bound` with an optional infinitesimal nudge in `dir`
/// (`-1` below, `0` exact, `+1` above) on the magnitude.
fn round_quotient_bound(cx: &mut Context, amount: &Decimal, bound: &Scaled, dir: i8) -> Decimal {
    let (emin, emax) = cx.exponents();
    let Some(amount_norm) = Scaled::from_decimal(amount) else {
        return cx.signal_insufficient_storage();
    };
    let q_shift = amount_norm.shift - bound.shift;
    let adj = if amount_norm.sig >= bound.sig {
        q_shift
    } else {
        q_shift - 1
    };
    if adj > i128::from(emax) {
        return cx.signal_overflow(amount.is_sign_negative());
    }
    if adj < i128::from(cx.etiny()) - 1 {
        return cx.signal_underflow(amount.is_sign_negative());
    }
    let target = if adj < i128::from(emin) {
        i128::from(cx.etiny()) - 2
    } else {
        adj - cx.precision() as i128 - 2
    };
    let e_num = i128::from(amount_norm.sig.exponent()) + q_shift
        - target
        - i128::from(bound.sig.exponent());
    let (num_digits, den_digits) = if e_num >= 0 {
        let Some(n) = (amount_norm.sig.precision() as u64).checked_add(e_num as u64) else {
            return cx.signal_insufficient_storage();
        };
        (n, bound.sig.precision() as u64)
    } else {
        let Some(d) = (bound.sig.precision() as u64).checked_add((-e_num) as u64) else {
            return cx.signal_insufficient_storage();
        };
        (amount_norm.sig.precision() as u64, d)
    };
    if !fits(num_digits) || !fits(den_digits) {
        return cx.signal_insufficient_storage();
    }
    let (scaled_num, scaled_den) = if e_num >= 0 {
        (
            amount_norm
                .sig
                .clone()
                .into_coefficient()
                .scale10(e_num as usize),
            bound.sig.clone().into_coefficient(),
        )
    } else {
        (
            amount_norm.sig.clone().into_coefficient(),
            bound
                .sig
                .clone()
                .into_coefficient()
                .scale10((-e_num) as usize),
        )
    };
    let Some((mut q, rem)) = scaled_num.div_rem(&scaled_den) else {
        return cx.signal_invalid();
    };
    let mut sticky = !rem.is_zero();
    if dir > 0 {
        sticky = true;
    } else if dir < 0 && !sticky {
        q -= DecimalUint::new(1);
        sticky = true;
    }
    let mut exp = target as i64;
    if !sticky {
        let preferred =
            i128::from(amount.exponent()) - (i128::from(bound.sig.exponent()) + bound.shift);
        if preferred > target {
            let limit = (preferred - target).min(q.digits().saturating_sub(1) as i128) as usize;
            exp += q.strip_zeros(limit) as i64;
        }
    }
    cx.finish_coefficient(amount.is_sign_negative(), q, exp, sticky)
}

/// The true multiplier lies in `[lo, hi]` (open at an endpoint when its
/// `strict` bit is set). Require agreement on value and flags and rule out
/// an exact answer by enclosing the implied multiplier.
fn round_annuity(
    cx: &mut Context,
    amount: &Decimal,
    is_payment: bool,
    lo: &Scaled,
    hi: &Scaled,
    p: usize,
) -> Option<Decimal> {
    let emax = cx.exponents().1;
    let amt_adj = i128::from(amount.adjusted());
    if is_payment {
        if amt_adj + 1 - lo.shift < i128::from(cx.etiny()) - 1 {
            return Some(cx.signal_underflow(amount.is_sign_negative()));
        }
        if amt_adj - 1 - hi.shift > i128::from(emax) {
            return Some(cx.signal_overflow(amount.is_sign_negative()));
        }
    } else {
        if amt_adj + lo.shift > i128::from(emax) {
            return Some(cx.signal_overflow(amount.is_sign_negative()));
        }
        if amt_adj + 1 + hi.shift < i128::from(cx.etiny()) - 1 {
            return Some(cx.signal_underflow(amount.is_sign_negative()));
        }
    }
    let apply = |c: &mut Context, m: &Scaled, dir: i8| {
        if is_payment {
            round_quotient_bound(c, amount, m, dir)
        } else {
            round_product_bound(c, amount, m, dir)
        }
    };
    if lo.cmp_mag(hi).is_eq() && !lo.strict && !hi.strict {
        return Some(apply(cx, lo, 0));
    }
    let lo_dir = if is_payment {
        -i8::from(lo.strict)
    } else {
        i8::from(lo.strict)
    };
    let hi_dir = if is_payment {
        i8::from(hi.strict)
    } else {
        -i8::from(hi.strict)
    };
    let mut work = *cx;
    work.clear_status();
    let a = apply(&mut work, lo, lo_dir);
    let flags = work.clear_status();
    if flags.contains(Status::INSUFFICIENT_STORAGE) {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Some(a);
    }
    let b = apply(&mut work, hi, hi_dir);
    if work.status().contains(Status::INSUFFICIENT_STORAGE) {
        cx.raise(Status::INSUFFICIENT_STORAGE);
        return Some(b);
    }
    if !a.total_cmp(&b).is_eq() || flags != work.status() || !flags.contains(Status::INEXACT) {
        return None;
    }
    if a.is_finite() && !a.is_zero() {
        let (num, den) = if is_payment {
            (amount, &a)
        } else {
            (&a, amount)
        };
        let Some(implied_hi) = div_scaled(num, den, p, Rounding::Ceiling) else {
            return Some(cx.signal_insufficient_storage());
        };
        let Some(implied_lo) = div_scaled(num, den, p, Rounding::Floor) else {
            return Some(cx.signal_insufficient_storage());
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
    cx.raise(flags);
    Some(a)
}
