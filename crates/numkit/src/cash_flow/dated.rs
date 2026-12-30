//! Cash flows on arbitrary dates. Year fractions are exact, so the only
//! irrational quantities are roots of the growth factor. The exactness
//! test and the error argument are in docs/math/dated-flows.md.

use alloc::vec::Vec;
use core::cmp::Ordering;

use num_integer::Integer;

use super::{exact, growth, rate_from_growth};
use crate::{
    CivilDate, Context, ConversionError, DayCount, Decimal, Interval, MAX_EXPONENT, Operand,
    RootBracket, Rounding, Status, roots::bisect,
};

/// Budget for the exact rational test before falling back to enclosures.
const MAX_DIGITS: usize = 100_000;
/// Cap the working digits of each logarithm and exponential.
const WORKING_DIGITS: usize = 10_000;
/// First working precision when only the sign is needed.
const SIGN_DIGITS: usize = 32;

/// Exact value of a schedule at one growth factor.
enum Value {
    /// A numerator over a positive denominator.
    Rational(Decimal, Decimal),
    /// The sum is not a rational number, so it is neither zero nor a tie.
    Irrational,
    /// The exact calculation exceeds its budget.
    Unknown,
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
) -> Result<Decimal, ConversionError> {
    let mut cx = Context::UNLIMITED.with_rounding(rounding);
    let mut flows = flows.into_iter();
    let Some((mut last, mut sum)) = flows.next() else {
        return Ok(Decimal::ZERO);
    };
    let mut left = MAX_DIGITS;
    for (t, amount) in flows {
        let q = power(base, t - last, &mut left)?;
        sum = cx.fma(&sum, &q, &amount);
        last = t;
    }
    exact(&cx, sum)
}

/// Raise a positive base exactly, spending from a digit budget.
fn power(base: &Decimal, n: i64, left: &mut usize) -> Result<Decimal, ConversionError> {
    if n == 0 || *base == Decimal::ONE {
        return Ok(Decimal::ONE);
    }
    let digits = usize::try_from(n)
        .ok()
        .and_then(|n| n.checked_mul(base.precision()))
        .ok_or(ConversionError::Range)?;
    *left = left.checked_sub(digits).ok_or(ConversionError::Range)?;
    // The growth factor bounds the exponent and the budget bounds n.
    Ok(Decimal::raw(
        false,
        base.coeff.pow(n as usize),
        base.exp * n,
    ))
}

/// Take exact roots for as long as the degree allows. On return the base
/// is not a perfect p-th power for any prime p dividing the degree.
/// A rational root of a terminating decimal also terminates.
fn extract(mut base: Decimal, mut degree: i64) -> Result<(Decimal, i64), ConversionError> {
    let (mut rest, mut prime) = (degree, 2);
    while rest > 1 {
        if prime * prime > rest {
            prime = rest;
        }
        if rest % prime != 0 {
            prime += 1;
            continue;
        }
        while rest % prime == 0 {
            rest /= prime;
        }
        while degree % prime == 0 {
            let mut cx = Context::UNLIMITED;
            // A larger degree exceeds the limit of the root itself.
            let root = cx.nth_root(&base, u32::try_from(prime).unwrap_or(u32::MAX));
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
    fn new(flows: &'a [(CivilDate, Decimal)], basis: DayCount) -> Result<Self, ConversionError> {
        let Some((start, _)) = flows.first() else {
            return Err(ConversionError::Invalid);
        };
        let mut unit = 1i64;
        let mut times = Vec::with_capacity(flows.len());
        for (date, amount) in flows {
            let t = basis.year_fraction(*start, *date)?;
            let d = i64::try_from(t.denominator()).map_err(|_| ConversionError::Range)?;
            unit = (unit / unit.gcd(&d))
                .checked_mul(d)
                .ok_or(ConversionError::Range)?;
            times.push((t.numerator(), d, amount));
        }
        let mut flows = times
            .into_iter()
            .map(|(n, d, amount)| Some((n.checked_mul(unit / d)?, amount)))
            .collect::<Option<Vec<_>>>()
            .ok_or(ConversionError::Range)?;
        flows.sort_by_key(|(t, _)| *t);
        Ok(Self { flows, unit })
    }

    /// Whether every payment is due on the valuation date.
    fn immediate(&self) -> bool {
        self.flows.iter().all(|(t, _)| *t == 0)
    }

    /// Add the payments without discounting them.
    fn total(&self, rounding: Rounding) -> Result<Decimal, ConversionError> {
        let flows = self.flows.iter().map(|(_, c)| (0, (*c).clone()));
        horner(flows, &Decimal::ONE, rounding)
    }

    /// Decide whether the present value is rational, and find it if so.
    ///
    /// Write q as s^e with e the largest such divisor of the unit, and let
    /// m = unit/e. The powers s^(−j/m) for 0 ≤ j < m are linearly
    /// independent over the rationals. Group the payments by j. The sum
    /// is rational if and only if every group with j ≠ 0 cancels.
    fn value(&self, q: &Decimal, rounding: Rounding) -> Value {
        let Ok((base, degree)) = extract(q.clone(), self.unit) else {
            return Value::Unknown;
        };
        let mut flows = Vec::with_capacity(self.flows.len());
        flows.extend(self.flows.iter().map(|(t, c)| (t.mod_floor(&degree), t, c)));
        // The stable sort leaves each group in order of time.
        flows.sort_by_key(|(j, ..)| *j);
        let mut value = Value::Unknown;
        let mut unknown = false;
        for group in flows.chunk_by(|a, b| a.0 == b.0) {
            let whole = group
                .iter()
                .map(|(_, t, c)| (t.div_floor(&degree), (**c).clone()));
            let last = whole.clone().next_back().map_or(0, |(t, _)| t);
            if group.first().is_some_and(|(j, ..)| *j == 0) {
                // Time zero is in this group, so the last is not negative.
                let mut left = MAX_DIGITS;
                match (
                    horner(whole, &base, rounding),
                    power(&base, last, &mut left),
                ) {
                    (Ok(n), Ok(d)) => value = Value::Rational(n, d),
                    _ => unknown = true,
                }
                continue;
            }
            // One nonzero payment has nothing to cancel with.
            let mut whole = whole.filter(|(_, c)| !c.is_zero());
            if whole.clone().nth(1).is_none() {
                if whole.next().is_some() {
                    return Value::Irrational;
                }
                continue;
            }
            match horner(whole, &base, rounding) {
                Ok(n) if n.is_zero() => {}
                Ok(_) => return Value::Irrational,
                Err(_) => unknown = true,
            }
        }
        if unknown { Value::Unknown } else { value }
    }

    /// Enclose the present value with p-digit outward arithmetic, using
    /// q^(−t) = exp(−t ln q). Equal times share one exponential.
    fn enclose(&self, q: &Decimal, p: usize) -> Result<Interval<Decimal>, ConversionError> {
        // Leave headroom outside the range of any destination context.
        let mut cx = Context {
            p,
            emin: -2 * MAX_EXPONENT,
            emax: 2 * MAX_EXPONENT,
            ..Context::DEFAULT
        };
        let ln = Interval::singleton(q.clone())?.ln_with(&mut cx)?;
        let unit = Interval::singleton(Decimal::from(self.unit))?;
        let mut sum = Interval::singleton(Decimal::ZERO)?;
        for group in self.flows.chunk_by(|a, b| a.0 == b.0) {
            let mut group = group.iter().filter(|(_, c)| !c.is_zero()).peekable();
            let Some((t, _)) = group.peek() else {
                continue;
            };
            let factor = Interval::singleton(Decimal::from(-*t))?
                .mul_with(&ln, &mut cx)?
                .div_with(&unit, &mut cx)?
                .exp_with(&mut cx)?;
            for (_, c) in group {
                let c = Interval::singleton((*c).clone())?;
                sum = factor.mul_add_with(&c, &sum, &mut cx)?;
            }
        }
        Ok(sum)
    }

    /// Find the sign, or `None` when the working digits run out. Zero
    /// requires the exact test, since no enclosure can establish it.
    fn sign(&self, q: &Decimal) -> Result<Option<Ordering>, ConversionError> {
        // A rate very close to zero can exhaust the logarithm's
        // fractional places even when the exact numerator is small.
        let exact_sign = || match self.value(q, Rounding::HalfEven) {
            Value::Rational(n, _) => n.partial_cmp(&Decimal::ZERO),
            _ => None,
        };
        let integral = self.unit == 1;
        if integral && let Some(sign) = exact_sign() {
            return Ok(Some(sign));
        }
        let mut p = SIGN_DIGITS;
        loop {
            let x = match self.enclose(q, p) {
                Ok(x) => x,
                Err(ConversionError::Range) if p == SIGN_DIGITS && !integral => {
                    return Ok(exact_sign());
                }
                Err(ConversionError::Range) => return Ok(None),
                Err(error) => return Err(error),
            };
            let (lo, hi) = x.as_bounds();
            if !x.contains_zero() {
                return Ok(lo.partial_cmp(&Decimal::ZERO));
            }
            if lo.is_zero() && hi.is_zero() {
                return Ok(Some(Ordering::Equal));
            }
            if p == SIGN_DIGITS
                && !integral
                && let Some(sign) = exact_sign()
            {
                return Ok(Some(sign));
            }
            if p == WORKING_DIGITS {
                return Ok(None);
            }
            p = (2 * p).min(WORKING_DIGITS);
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
    /// The enclosure path limits context precision and working digits to 10,000.
    /// Exceeding a limit signals insufficient storage.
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
        let Ok(schedule) = Schedule::new(flows, basis) else {
            return self.invalid();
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
        match schedule.value(&q, self.rounding) {
            Value::Rational(n, d) => return self.div(&n, &d),
            Value::Irrational if self.exact => return self.invalid(),
            _ if self.exact || self.p > WORKING_DIGITS => return self.limit(),
            _ => {}
        }
        let mut p = (self.p + 20).min(WORKING_DIGITS);
        loop {
            let Ok(x) = schedule.enclose(&q, p) else {
                return self.limit();
            };
            if let Some(x) = self.decide(&x) {
                return x;
            }
            if p == WORKING_DIGITS {
                return self.limit();
            }
            p = (2 * p).min(WORKING_DIGITS);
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
    /// certifies a return. If neither decides within 10,000 working digits,
    /// stop with [`RootStop::UncertainSign`] and keep the last valid
    /// bracket. A schedule with several sign changes may have multiple
    /// returns. A bracket does not guarantee uniqueness or detect all
    /// even-multiplicity roots.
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
        let schedule = Schedule::new(flows, basis)?;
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
