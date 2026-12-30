//! Cash flows on arbitrary dates. Year fractions are exact, so the only
//! irrational quantities are roots of the growth factor. The exactness
//! test and the error argument are in docs/math/dated-flows.md.

use alloc::vec::Vec;
use core::cmp::Ordering;

use num_integer::Integer;

use super::{exact, growth, rate_from_growth};
use crate::{
    CivilDate, Coeff, Context, ConversionError, DayCount, Decimal, Interval, MAX_EXPONENT, Operand,
    RootBracket, Rounding, Small, Status, coeff::fits, interval::directed, math::finer,
    roots::bisect,
};

/// First working precision when only the sign is needed.
const SIGN_DIGITS: usize = 32;
/// Initial exact-power digit budget before falling back to enclosures.
const DIRECT_DIGITS: u64 = 100_000;

/// Starting working precision for an enclosure, with guard digits.
fn start_precision(base: usize, guard: usize) -> Option<usize> {
    let p = base.saturating_add(guard).min(Context::MAX_PRECISION);
    (p >= base && fits(p as u64)).then_some(p)
}

/// Conservative upper bound on the decimal digits of `coeff^n`, or `None` on overflow.
fn power_digits(coeff: &Coeff, n: u64) -> Option<u64> {
    if n == 0 || matches!(coeff, Small(0 | 1)) {
        return Some(1);
    }
    let bits = match coeff {
        Small(v) => u128::from(128 - v.leading_zeros()),
        Coeff::Large(w) => 64u128.checked_mul(w.len() as u128)?,
    };
    let digits = bits
        .checked_mul(u128::from(n))?
        .checked_mul(30_103)?
        .div_ceil(100_000);
    u64::try_from(digits).ok()
}

/// Why constructing a dated schedule failed.
enum ScheduleError {
    /// Empty schedule, invalid date, or calendar arithmetic overflow.
    Invalid(ConversionError),
    /// Allocation failed while building the schedule.
    Storage,
}

impl ScheduleError {
    /// Map schedule construction errors to a [`ConversionError`].
    const fn into_conversion(self) -> ConversionError {
        match self {
            Self::Invalid(error) => error,
            Self::Storage => ConversionError::Range,
        }
    }
}

/// Why an exact rational evaluation did not finish.
enum ExactError {
    /// The soft digit budget ran out; a larger budget may succeed.
    Budget,
    /// A hard limit (allocator, exponent range, integer overflow, or root degree) was hit.
    Limit,
}

/// Exact value of a schedule at one growth factor.
enum Value {
    /// A numerator over a positive denominator.
    Rational(Decimal, Decimal),
    /// The sum is not a rational number, so it is neither zero nor a tie.
    Irrational,
    /// The exact calculation exceeded the soft budget and may succeed with more.
    BudgetExceeded,
    /// The exact calculation hit a hard limit.
    Unavailable,
}

/// Payments sorted by time.
struct Schedule<'a> {
    /// Time in units of 1/unit years and the amount due.
    flows: Vec<(i64, &'a Decimal)>,
    /// Common denominator of the year fractions.
    unit: i64,
}

/// Sum payments discounted by whole powers of a base. Return the numerator
/// over the base raised to the last time. The times are nondecreasing.
fn horner(
    flows: impl IntoIterator<Item = (i64, Decimal)>,
    base: &Decimal,
    rounding: Rounding,
    mut left: Option<u64>,
) -> Result<Decimal, ExactError> {
    let mut cx = Context::UNLIMITED.with_rounding(rounding);
    let mut flows = flows.into_iter();
    let Some((mut last, mut sum)) = flows.next() else {
        return Ok(Decimal::ZERO);
    };
    for (t, amount) in flows {
        let step = t.checked_sub(last).ok_or(ExactError::Limit)?;
        let q = power(base, step, &mut left)?;
        if let Some(budget) = left.as_mut()
            && !sum.is_zero()
            && !amount.is_zero()
        {
            // Guard against aligning a wide exponent gap inside a soft-budget probe.
            let prod_top = i128::from(sum.adjusted()) + i128::from(q.adjusted()) + 1;
            let prod_low = i128::from(sum.exp) + i128::from(q.exp);
            let top = prod_top.max(i128::from(amount.adjusted()));
            let low = prod_low.min(i128::from(amount.exp));
            let span = top.abs_diff(low).saturating_add(1);
            let span = u64::try_from(span).map_err(|_| ExactError::Limit)?;
            if !fits(span) {
                return Err(ExactError::Limit);
            }
            *budget = budget.checked_sub(span).ok_or(ExactError::Budget)?;
        }
        sum = cx.fma(&sum, &q, &amount);
        if !sum.is_finite()
            || cx
                .status()
                .intersects(Status::INEXACT | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW)
        {
            return Err(ExactError::Limit);
        }
        last = t;
    }
    exact(&cx, sum).map_err(|_| ExactError::Limit)
}

/// Raise a positive base exactly, spending from an optional soft digit budget.
fn power(base: &Decimal, n: i64, left: &mut Option<u64>) -> Result<Decimal, ExactError> {
    if n == 0 || *base == Decimal::ONE {
        return Ok(Decimal::ONE);
    }
    let n_u64 = u64::try_from(n).map_err(|_| ExactError::Limit)?;
    let n_usize = usize::try_from(n_u64).map_err(|_| ExactError::Limit)?;
    let exp = base.exp.checked_mul(n).ok_or(ExactError::Limit)?;
    if exp.unsigned_abs() > MAX_EXPONENT as u64 {
        return Err(ExactError::Limit);
    }
    let digits = power_digits(&base.coeff, n_u64).ok_or(ExactError::Limit)?;
    if !fits(digits) {
        return Err(ExactError::Limit);
    }
    if let Some(budget) = left.as_mut() {
        *budget = budget.checked_sub(digits).ok_or(ExactError::Budget)?;
    }
    if n_u64 == 1 {
        return Ok(base.clone());
    }
    let coeff = if matches!(base.coeff, Small(1)) {
        Small(1)
    } else {
        base.coeff.pow(n_usize)
    };
    Ok(Decimal::raw(false, coeff, exp))
}

/// Take exact roots for as long as the degree allows. On return the base
/// is not a perfect p-th power for any prime p dividing the degree.
/// A rational root of a terminating decimal also terminates.
fn extract(mut base: Decimal, mut degree: i64) -> Result<(Decimal, i64), ConversionError> {
    if base == Decimal::ONE {
        return Ok((base, 1));
    }
    let (mut rest, mut prime) = (degree, 2i64);
    while rest > 1 {
        if prime > rest / prime {
            prime = rest;
        }
        if rest % prime != 0 {
            prime += 1;
            continue;
        }
        while rest % prime == 0 {
            rest /= prime;
        }
        let n = u32::try_from(prime).map_err(|_| ConversionError::Range)?;
        while degree % prime == 0 {
            let mut cx = Context::UNLIMITED;
            let root = cx.nth_root(&base, n);
            if cx.status().contains(Status::INVALID_OPERATION) {
                break;
            }
            let root = cx.reduce(&root);
            base = exact(&cx, root)?;
            degree /= prime;
        }
    }
    Ok((base, degree))
}

impl<'a> Schedule<'a> {
    /// Measure every payment from the first entry and find a common unit.
    fn new(flows: &'a [(CivilDate, Decimal)], basis: DayCount) -> Result<Self, ScheduleError> {
        let Some((start, _)) = flows.first() else {
            return Err(ScheduleError::Invalid(ConversionError::Invalid));
        };
        let mut unit = 1i64;
        let mut times = Vec::new();
        times
            .try_reserve_exact(flows.len())
            .map_err(|_| ScheduleError::Storage)?;
        for (date, amount) in flows {
            let t = basis
                .year_fraction(*start, *date)
                .map_err(ScheduleError::Invalid)?;
            let d = i64::try_from(t.denominator())
                .map_err(|_| ScheduleError::Invalid(ConversionError::Range))?;
            unit = (unit / unit.gcd(&d))
                .checked_mul(d)
                .ok_or(ScheduleError::Invalid(ConversionError::Range))?;
            times.push((t.numerator(), d, amount));
        }
        let mut out = Vec::new();
        out.try_reserve_exact(times.len())
            .map_err(|_| ScheduleError::Storage)?;
        for (n, d, amount) in times {
            let scaled = n
                .checked_mul(unit / d)
                .ok_or(ScheduleError::Invalid(ConversionError::Range))?;
            out.push((scaled, amount));
        }
        out.sort_by_key(|(t, _)| *t);
        Ok(Self { flows: out, unit })
    }

    /// Whether every payment is due on the valuation date.
    fn immediate(&self) -> bool {
        self.flows.iter().all(|(t, _)| *t == 0)
    }

    /// Add the payments without discounting them.
    fn total(&self, rounding: Rounding) -> Result<Decimal, ConversionError> {
        let flows = self.flows.iter().map(|(_, c)| (0, (*c).clone()));
        horner(flows, &Decimal::ONE, rounding, None).map_err(|_| ConversionError::Range)
    }

    /// Add the payments without discounting them, within a soft digit budget.
    fn total_within(&self, rounding: Rounding, budget: u64) -> Result<Decimal, ExactError> {
        let flows = self.flows.iter().map(|(_, c)| (0, (*c).clone()));
        horner(flows, &Decimal::ONE, rounding, Some(budget))
    }

    /// Decide whether the present value is rational, and find it if so.
    ///
    /// Write q as s^e with e the largest such divisor of the unit, and let
    /// m = unit/e. The powers s^(−j/m) for 0 ≤ j < m are linearly
    /// independent over the rationals. Group the payments by j. The sum
    /// is rational if and only if every group with j ≠ 0 cancels.
    fn value(&self, q: &Decimal, rounding: Rounding, budget: Option<u64>) -> Value {
        let Ok((base, degree)) = extract(q.clone(), self.unit) else {
            return Value::Unavailable;
        };
        let mut flows = Vec::new();
        if flows.try_reserve_exact(self.flows.len()).is_err() {
            return Value::Unavailable;
        }
        flows.extend(self.flows.iter().map(|(t, c)| (t.mod_floor(&degree), t, c)));
        // The stable sort leaves each group in order of time.
        flows.sort_by_key(|(j, ..)| *j);
        let mut budget_exceeded = false;
        let mut unavailable = false;
        // Check j ≠ 0 groups first: any nonzero group proves irrationality
        // without evaluating the j = 0 group.
        for group in flows.chunk_by(|a, b| a.0 == b.0).rev() {
            let whole = group
                .iter()
                .map(|(_, t, c)| (t.div_floor(&degree), (**c).clone()));
            if group.first().is_some_and(|(j, ..)| *j == 0) {
                if unavailable {
                    return Value::Unavailable;
                }
                if budget_exceeded {
                    return Value::BudgetExceeded;
                }
                // Time zero is in this group, so the last is not negative.
                let last = whole.clone().next_back().map_or(0, |(t, _)| t);
                let mut left = budget;
                let d = match power(&base, last, &mut left) {
                    Ok(d) => d,
                    Err(ExactError::Budget) => return Value::BudgetExceeded,
                    Err(ExactError::Limit) => return Value::Unavailable,
                };
                return match horner(whole, &base, rounding, budget) {
                    Ok(n) => Value::Rational(n, d),
                    Err(ExactError::Budget) => Value::BudgetExceeded,
                    Err(ExactError::Limit) => Value::Unavailable,
                };
            }
            // One nonzero payment has nothing to cancel with.
            let mut whole = whole.filter(|(_, c)| !c.is_zero());
            if whole.clone().nth(1).is_none() {
                if whole.next().is_some() {
                    return Value::Irrational;
                }
                continue;
            }
            match horner(whole, &base, rounding, budget) {
                Ok(n) if n.is_zero() => {}
                Ok(_) => return Value::Irrational,
                Err(ExactError::Budget) => budget_exceeded = true,
                Err(ExactError::Limit) => unavailable = true,
            }
        }
        if unavailable {
            Value::Unavailable
        } else if budget_exceeded {
            Value::BudgetExceeded
        } else {
            Value::Unavailable
        }
    }

    /// Enclose the present value with p-digit outward arithmetic, using
    /// q^(−t) = exp(−t ln q). Near q = 1 with small exponents, split off the
    /// undiscounted sum and enclose expm1(−t ln(1 + r)) to avoid cancellation.
    /// Equal times share one exponential.
    fn enclose(&self, q: &Decimal, p: usize) -> Result<Interval<Decimal>, ConversionError> {
        if p == 0 || p > Context::MAX_PRECISION || !fits(p as u64) {
            return Err(ConversionError::Range);
        }
        // Leave headroom outside the range of any destination context.
        let mut cx = Context {
            p,
            emin: -2 * MAX_EXPONENT,
            emax: 2 * MAX_EXPONENT,
            ..Context::DEFAULT
        };
        let near_one = if (q.adjusted() == 0 && *q < Decimal::from(2))
            || (q.adjusted() == -1 && *q >= Decimal::new(5, 1))
        {
            rate_from_growth(q).ok()
        } else {
            None
        };
        let ln = if let Some(ref r) = near_one {
            Interval::new(
                directed(&mut cx, Rounding::Floor, |c| c.ln_1p_certified(r))?,
                directed(&mut cx, Rounding::Ceiling, |c| c.ln_1p_certified(r))?,
            )?
        } else {
            Interval::singleton(q.clone())?.ln_with(&mut cx)?
        };
        let unit = Interval::singleton(Decimal::from(self.unit))?;
        let (ln_lo, ln_hi) = ln.as_bounds();
        let max_t = self
            .flows
            .first()
            .map_or(0, |(t, _)| t.unsigned_abs())
            .max(self.flows.last().map_or(0, |(t, _)| t.unsigned_abs()));
        let use_expm1 =
            near_one.is_some() && max_t > 0 && (!ln_lo.is_zero() || !ln_hi.is_zero()) && {
                let ln_mag = ln_lo.adjusted().max(ln_hi.adjusted());
                let t_scale = i64::from(max_t.ilog10()) + 1;
                let u_scale = i64::from(self.unit.unsigned_abs().ilog10());
                ln_mag.saturating_add(t_scale).saturating_sub(u_scale) < -1
            };
        if use_expm1 {
            let mut sum = match self.total_within(
                Rounding::HalfEven,
                (p as u64).saturating_mul(4).max(DIRECT_DIGITS),
            ) {
                Ok(total) => Interval::singleton(total)?,
                Err(_) => {
                    let mut s = Interval::singleton(Decimal::ZERO)?;
                    for (_, c) in &self.flows {
                        if !c.is_zero() {
                            s = s.add_with(&Interval::singleton((*c).clone())?, &mut cx)?;
                        }
                    }
                    s
                }
            };
            for group in self.flows.chunk_by(|a, b| a.0 == b.0) {
                let mut group = group.iter().filter(|(_, c)| !c.is_zero()).peekable();
                let Some((t, _)) = group.peek() else {
                    continue;
                };
                if *t == 0 {
                    continue;
                }
                let arg = Interval::singleton(Decimal::from(-i128::from(*t)))?
                    .mul_with(&ln, &mut cx)?
                    .div_with(&unit, &mut cx)?;
                let (arg_lo, arg_hi) = arg.as_bounds();
                let delta = Interval::new(
                    directed(&mut cx, Rounding::Floor, |c| c.exp_m1_certified(arg_lo))?,
                    directed(&mut cx, Rounding::Ceiling, |c| c.exp_m1_certified(arg_hi))?,
                )?;
                for (_, c) in group {
                    let c = Interval::singleton((*c).clone())?;
                    sum = delta.mul_add_with(&c, &sum, &mut cx)?;
                }
            }
            return Ok(sum);
        }
        let mut sum = Interval::singleton(Decimal::ZERO)?;
        for group in self.flows.chunk_by(|a, b| a.0 == b.0) {
            let mut group = group.iter().filter(|(_, c)| !c.is_zero()).peekable();
            let Some((t, _)) = group.peek() else {
                continue;
            };
            let factor = if *t == 0 {
                Interval::singleton(Decimal::ONE)?
            } else {
                Interval::singleton(Decimal::from(-i128::from(*t)))?
                    .mul_with(&ln, &mut cx)?
                    .div_with(&unit, &mut cx)?
                    .exp_with(&mut cx)?
            };
            for (_, c) in group {
                let c = Interval::singleton((*c).clone())?;
                sum = factor.mul_add_with(&c, &sum, &mut cx)?;
            }
        }
        Ok(sum)
    }

    /// Find the sign, or `None` when working precision runs out. Zero
    /// requires the exact test, since no enclosure can establish it.
    fn sign(&self, q: &Decimal) -> Result<Option<Ordering>, ConversionError> {
        let initial_budget = DIRECT_DIGITS.max((q.precision() as u64).saturating_mul(4));
        let mut tried_budget = 0u64;
        let mut retry_exact = true;
        let try_exact =
            |budget: Option<u64>, retry: &mut bool| match self.value(q, Rounding::HalfEven, budget)
            {
                Value::Rational(n, _) => n.partial_cmp(&Decimal::ZERO),
                Value::Irrational | Value::Unavailable => {
                    *retry = false;
                    None
                }
                Value::BudgetExceeded => None,
            };

        let integral = self.unit == 1;
        if integral {
            tried_budget = initial_budget;
            if let Some(sign) = try_exact(Some(tried_budget), &mut retry_exact) {
                return Ok(Some(sign));
            }
        }
        let mut p = SIGN_DIGITS;
        loop {
            let x = match self.enclose(q, p) {
                Ok(x) => x,
                Err(ConversionError::Range) => {
                    if retry_exact {
                        return Ok(try_exact(None, &mut retry_exact));
                    }
                    return Ok(None);
                }
                Err(error) => return Err(error),
            };
            let (lo, hi) = x.as_bounds();
            if !x.contains_zero() {
                return Ok(lo.partial_cmp(&Decimal::ZERO));
            }
            if lo.is_zero() && hi.is_zero() {
                return Ok(Some(Ordering::Equal));
            }
            if retry_exact {
                let next_budget = if tried_budget == 0 {
                    initial_budget
                } else {
                    tried_budget.saturating_mul(2)
                };
                let probe = (next_budget > tried_budget).then_some(next_budget);
                tried_budget = next_budget;
                if probe.is_none() {
                    retry_exact = false;
                }
                if let Some(sign) = try_exact(probe, &mut retry_exact) {
                    return Ok(Some(sign));
                }
            }
            let Some(next) = finer(p) else {
                if retry_exact {
                    return Ok(try_exact(None, &mut retry_exact));
                }
                return Ok(None);
            };
            p = next;
        }
    }
}

impl Context {
    /// Net present value of dated payments at an effective annual rate.
    /// Positive amounts are receipts.
    ///
    /// The first entry sets the valuation date. Correctly round, once and
    /// in the caller's mode, the sum of each amount divided by
    /// (1 + rate)^t. Here t is the exact year fraction from the first date
    /// under `basis`. Entries can be in any order. A payment before the
    /// first date has negative t and grows to the valuation date.
    ///
    /// NaNs, infinities, empty schedules, rates ≤ −1 and the limits on
    /// aligning the rate follow [`Self::npv`]. When t equals the zero-based entry index,
    /// the value also agrees with that method. A zero rate, or payments all
    /// due at time zero, give the undiscounted sum. A date rejected by
    /// `basis` signals invalid operation.
    ///
    /// An exact context rejects irrational sums and repeating quotients.
    /// Rounded contexts refine directed enclosures up to [`Self::MAX_PRECISION`]
    /// and allocator capacity. Exceeding a limit signals insufficient storage.
    ///
    /// ```
    /// use numkit::{CivilDate, Context, DayCount, Decimal};
    /// let flows = [
    ///     (CivilDate::new(2024, 1, 15)?, Decimal::from(-100)),
    ///     (CivilDate::new(2024, 7, 15)?, Decimal::from(55)),
    ///     (CivilDate::new(2025, 1, 15)?, Decimal::from(55)),
    /// ];
    /// let mut cx = Context::new(8)?;
    /// let pv = cx.xnpv(&Decimal::new(8, 2), &flows, DayCount::Thirty360);
    /// assert_eq!(pv.to_string(), "3.8497006");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn xnpv(
        &mut self,
        rate: &impl Operand,
        flows: &[(CivilDate, Decimal)],
        basis: DayCount,
    ) -> Decimal {
        let rate = rate.as_decimal();
        let operands = core::iter::once(&*rate).chain(flows.iter().map(|(_, c)| c));
        if let Some(x) = operands
            .clone()
            .find(|x| x.is_signaling())
            .or_else(|| operands.clone().find(|x| x.is_nan()))
        {
            return self.round(x);
        }
        if operands.clone().any(|x| !x.is_finite()) || *rate <= -Decimal::ONE {
            return self.invalid();
        }
        let schedule = match Schedule::new(flows, basis) {
            Ok(schedule) => schedule,
            Err(ScheduleError::Invalid(_)) => return self.invalid(),
            Err(ScheduleError::Storage) => return self.limit(),
        };
        if rate.is_zero() || schedule.immediate() {
            return match schedule.total(self.rounding) {
                Ok(x) => self.round(&x),
                Err(_) => self.limit(),
            };
        }
        let Ok(q) = growth(&rate) else {
            return self.limit();
        };
        let initial_budget = (self.p as u64)
            .saturating_mul(4)
            .max(DIRECT_DIGITS)
            .max((q.precision() as u64).saturating_mul(4));
        let budget = (!self.exact).then_some(initial_budget);
        let mut retry_exact = false;
        match schedule.value(&q, self.rounding, budget) {
            Value::Rational(n, d) => return self.div(&n, &d),
            Value::Irrational if self.exact => return self.invalid(),
            _ if self.exact => return self.limit(),
            Value::Irrational | Value::Unavailable => {}
            Value::BudgetExceeded => retry_exact = true,
        }
        let Some(mut p) = start_precision(self.p, 20) else {
            return self.limit();
        };
        let mut tried_budget = initial_budget;
        loop {
            let Ok(x) = schedule.enclose(&q, p) else {
                if retry_exact
                    && let Value::Rational(n, d) = schedule.value(&q, self.rounding, None)
                {
                    return self.div(&n, &d);
                }
                return self.limit();
            };
            if let Some(x) = self.decide(&x) {
                return x;
            }
            if retry_exact {
                let next_budget = tried_budget.saturating_mul(2);
                let probe = (next_budget > tried_budget).then_some(next_budget);
                tried_budget = next_budget;
                if probe.is_none() {
                    retry_exact = false;
                }
                match schedule.value(&q, self.rounding, probe) {
                    Value::Rational(n, d) => return self.div(&n, &d),
                    Value::Irrational | Value::Unavailable => retry_exact = false,
                    Value::BudgetExceeded => {}
                }
            }
            let Some(next) = finer(p) else {
                if retry_exact
                    && let Value::Rational(n, d) = schedule.value(&q, self.rounding, None)
                {
                    return self.div(&n, &d);
                }
                return self.limit();
            };
            p = next;
        }
    }

    /// Round when both bounds give one result with the same conditions.
    /// Rounding is monotone, so the enclosed value also rounds there. A
    /// result outside the bounds differs from it, so it is inexact.
    fn decide(&mut self, x: &Interval<Decimal>) -> Option<Decimal> {
        let (lo, hi) = x.as_bounds();
        let mut work = *self;
        work.clear_status();
        let a = work.round(lo);
        let flags = work.clear_status();
        let b = work.round(hi);
        if flags != work.status()
            || !flags.contains(Status::INEXACT)
            || !a.total_cmp(&b).is_eq()
            || (*lo <= a && a <= *hi)
        {
            return None;
        }
        self.raise(flags);
        Some(a)
    }
}

impl Decimal {
    /// Bisect a bracket for the internal rate of return of dated payments,
    /// as an effective annual rate. Dates, times and amounts follow
    /// [`Context::xnpv`]. Supply two finite rates above −1 with opposite
    /// NPV signs or an exact endpoint root.
    ///
    /// Each step decides the sign from an outward enclosure that excludes
    /// zero, or from an exact calculation. [`RootStop::Exact`] therefore
    /// certifies a return. If working precision reaches [`Context::MAX_PRECISION`]
    /// or allocator capacity without deciding the sign, stop with
    /// [`RootStop::UncertainSign`] and keep the last valid bracket. A schedule
    /// with several sign changes may have multiple returns. A bracket does not
    /// guarantee uniqueness or detect all even-multiplicity roots.
    ///
    /// ```
    /// use numkit::{CivilDate, DayCount, Decimal, RootStop};
    /// let flows = [
    ///     (CivilDate::new(2024, 1, 15)?, Decimal::from(-100)),
    ///     (CivilDate::new(2024, 7, 15)?, Decimal::from(110)),
    /// ];
    /// // Growth of 10 percent in half a year is 21 percent in a year.
    /// let (lower, upper) = (Decimal::new(1, 2), Decimal::new(41, 2));
    /// let r = Decimal::xirr(&flows, DayCount::Thirty360, lower, upper, 10)?;
    /// assert_eq!(r.stop, RootStop::Exact);
    /// assert_eq!(r.lower, Decimal::new(21, 2));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects the schedules and brackets rejected by [`Self::irr`] and any
    /// date rejected by [`DayCount::year_fraction`]. An undecided sign at
    /// an endpoint returns [`ConversionError::Inexact`].
    ///
    /// [`RootStop::Exact`]: crate::RootStop::Exact
    /// [`RootStop::UncertainSign`]: crate::RootStop::UncertainSign
    pub fn xirr(
        flows: &[(CivilDate, Self)],
        basis: DayCount,
        lower: Self,
        upper: Self,
        limit: u32,
    ) -> Result<RootBracket<Self>, ConversionError> {
        let amounts = flows.iter().map(|(_, c)| c);
        if flows.len() < 2 || amounts.clone().all(Self::is_zero) {
            return Err(ConversionError::Invalid);
        }
        let schedule = Schedule::new(flows, basis).map_err(ScheduleError::into_conversion)?;
        let mut bracket = bisect(
            amounts,
            growth(&lower)?,
            growth(&upper)?,
            limit,
            |q| schedule.sign(q),
            Self::mean_exact,
        )?;
        bracket.lower = rate_from_growth(&bracket.lower)?;
        bracket.upper = rate_from_growth(&bracket.upper)?;
        Ok(bracket)
    }
}

#[cfg(test)]
mod tests {
    use core::cmp::Ordering;

    use super::{
        CivilDate, Context, ConversionError, DIRECT_DIGITS, DayCount, Decimal, ExactError,
        MAX_EXPONENT, Rounding, Schedule, ScheduleError, Small, Value, extract, power,
    };

    #[test]
    fn extract_rejects_prime_above_u32_max() {
        // Smallest prime above u32::MAX is 4_294_967_311.
        let big_prime = 4_294_967_311i64;
        assert_eq!(
            extract(Decimal::from(2), big_prime),
            Err(ConversionError::Range)
        );
        assert_eq!(extract(Decimal::ONE, big_prime), Ok((Decimal::ONE, 1)));
    }

    #[test]
    fn enclose_validates_precision() -> Result<(), ConversionError> {
        let flows = [
            (CivilDate::new(2024, 1, 1)?, -Decimal::ONE),
            (CivilDate::new(2024, 7, 1)?, Decimal::ONE),
        ];
        let schedule =
            Schedule::new(&flows, DayCount::Thirty360).map_err(ScheduleError::into_conversion)?;
        let q = Decimal::new(11, 1);
        assert_eq!(schedule.enclose(&q, 0), Err(ConversionError::Range));
        assert_eq!(
            schedule.enclose(&q, Context::MAX_PRECISION + 1),
            Err(ConversionError::Range)
        );
        Ok(())
    }

    #[test]
    fn power_guards_exponent_overflow() {
        let base = Decimal::raw(false, Small(1), MAX_EXPONENT);
        let mut budget = None;
        assert!(matches!(
            power(&base, 2, &mut budget),
            Err(ExactError::Limit)
        ));
        assert!(matches!(
            power(&base, i64::MAX, &mut budget),
            Err(ExactError::Limit)
        ));
    }

    #[test]
    fn sparse_exponent_exact_root_not_overcharged() -> Result<(), ConversionError> {
        let q = Decimal::raw(false, Small(1), -5_000_000);
        let flows = [
            (CivilDate::new(1, 1, 1)?, -Decimal::ONE),
            (
                CivilDate::new(9001, 1, 1)?,
                Decimal::raw(false, Small(1), -45_000_000_000),
            ),
        ];
        let schedule =
            Schedule::new(&flows, DayCount::Thirty360).map_err(ScheduleError::into_conversion)?;
        assert!(matches!(
            schedule.value(&q, Rounding::HalfEven, Some(DIRECT_DIGITS)),
            Value::Rational(ref n, _) if n.is_zero()
        ));
        assert_eq!(schedule.sign(&q), Ok(Some(Ordering::Equal)));
        Ok(())
    }
}
