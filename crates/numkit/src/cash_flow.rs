//! Equally spaced cash flows, starting at time zero.

pub(crate) mod bond;

use crate::{
    Context, ConversionError, Decimal, Operand, PolynomialRoot, RootBracket, Rounding, Status,
    coeff::fits,
    math::{finer, workspace},
    rates::{align_span, decide_bounds, direct_digits, power_within},
};

mod dated;

/// Reject approximate intermediates even when the rounded value is finite.
fn exact(cx: &Context, x: Decimal) -> Result<Decimal, ConversionError> {
    if x.is_finite()
        && !cx
            .status()
            .intersects(Status::INEXACT | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW)
    {
        Ok(x)
    } else {
        Err(ConversionError::Range)
    }
}

/// Form the positive growth factor without rounding away any rate digits.
fn growth(rate: &Decimal) -> Result<Decimal, ConversionError> {
    if !rate.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if *rate <= -Decimal::ONE {
        return Err(ConversionError::Invalid);
    }
    if rate.is_zero() {
        return Ok(Decimal::ONE);
    }
    let span = align_span(rate, &Decimal::ONE);
    if u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
        return Err(ConversionError::Range);
    }
    let mut cx = Context::UNLIMITED;
    let q = cx.add(&Decimal::ONE, rate);
    let q = cx.reduce(&q);
    exact(&cx, q)
}

/// Evaluate `1 + rate` in one directed workspace, returning whether rounding occurred.
fn den_bound(
    rate: &Decimal,
    exact_den: Option<&Decimal>,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    if let Some(d) = exact_den {
        return (d.clone(), false, Status::EMPTY);
    }
    let mut cx = workspace(p, mode);
    let d = cx.add(&Decimal::ONE, rate);
    let flags = cx.status();
    (d, flags.contains(Status::INEXACT), flags)
}

/// Starting precision for an outward-rounded evaluation.
fn start_precision(cx: &Context) -> Option<usize> {
    let p = cx.p.saturating_add(16).min(Context::MAX_PRECISION);
    fits(p as u64).then_some(p)
}

/// Run outward-rounded reverse Horner evaluation for `flows` at precision `p`.
fn horner_bounds(
    flows: &[Decimal],
    df_lo: &Decimal,
    df_lo_strict: bool,
    df_hi: &Decimal,
    df_hi_strict: bool,
    p: usize,
) -> Result<(Decimal, bool, Decimal, bool), Status> {
    let Some((last, head)) = flows.split_last() else {
        return Err(Status::INVALID_OPERATION);
    };
    let (mut lo, mut lo_strict) = (last.clone(), false);
    let (mut hi, mut hi_strict) = (last.clone(), false);
    let mut lo_cx = workspace(p, Rounding::Floor);
    let mut hi_cx = workspace(p, Rounding::Ceiling);
    for cash in head.iter().rev() {
        lo_cx.clear_status();
        let lo_mul = if lo.is_zero() {
            Decimal::ZERO
        } else if !lo.neg {
            let v = lo_cx.mul(&lo, df_lo);
            lo_strict |= df_lo_strict || lo_cx.status().contains(Status::INEXACT);
            v
        } else {
            let v = lo_cx.mul(&lo, df_hi);
            lo_strict |= df_hi_strict || lo_cx.status().contains(Status::INEXACT);
            v
        };
        if lo_cx.status().contains(Status::INSUFFICIENT_STORAGE) {
            return Err(Status::INSUFFICIENT_STORAGE);
        }
        lo_cx.clear_status();
        lo = lo_cx.add(&lo_mul, cash);
        lo_strict |= lo_cx.status().contains(Status::INEXACT);
        if lo_cx.status().contains(Status::INSUFFICIENT_STORAGE) {
            return Err(Status::INSUFFICIENT_STORAGE);
        }

        hi_cx.clear_status();
        let hi_mul = if hi.is_zero() {
            Decimal::ZERO
        } else if !hi.neg {
            let v = hi_cx.mul(&hi, df_hi);
            hi_strict |= df_hi_strict || hi_cx.status().contains(Status::INEXACT);
            v
        } else {
            let v = hi_cx.mul(&hi, df_lo);
            hi_strict |= df_lo_strict || hi_cx.status().contains(Status::INEXACT);
            v
        };
        if hi_cx.status().contains(Status::INSUFFICIENT_STORAGE) {
            return Err(Status::INSUFFICIENT_STORAGE);
        }
        hi_cx.clear_status();
        hi = hi_cx.add(&hi_mul, cash);
        hi_strict |= hi_cx.status().contains(Status::INEXACT);
        if hi_cx.status().contains(Status::INSUFFICIENT_STORAGE) {
            return Err(Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok((lo, lo_strict, hi, hi_strict))
}

impl Context {
    /// Net present value of equally spaced payments at a rate per period.
    /// The first flow is due immediately. Positive amounts are receipts.
    /// Round the exact sum of flows indexed by t divided by (1 + rate)^t
    /// once, in the caller's mode. A zero rate gives the undiscounted sum.
    ///
    /// Empty schedules, infinities and rates ≤ −1 signal invalid operation.
    /// NaNs propagate. Rounded contexts refine outward-rounded Horner bounds
    /// when exact alignment or denominator powers exceed the direct budget.
    /// Allocator or exponent exhaustion signals insufficient storage. An
    /// exact context rejects a repeating result.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let flows = [-100, 55, 66].map(Decimal::from);
    /// let mut cx = Context::new(8)?;
    /// let pv = cx.npv(&Decimal::new(1, 1), &flows);
    /// assert_eq!(pv.to_string(), "4.5454545");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn npv(&mut self, rate: &impl Operand, flows: &[Decimal]) -> Decimal {
        let rate = rate.as_decimal();
        let operands = core::iter::once(&*rate).chain(flows);
        if let Some(x) = operands
            .clone()
            .find(|x| x.is_signaling())
            .or_else(|| operands.clone().find(|x| x.is_nan()))
        {
            return self.round(x);
        }
        if flows.is_empty() || flows.iter().any(|x| !x.is_finite()) {
            return self.invalid();
        }
        if !rate.is_finite() || *rate <= -Decimal::ONE {
            return self.invalid();
        }
        if let [immediate] = flows {
            return self.round(immediate);
        }
        if rate.is_zero() {
            let mut cx = Self::UNLIMITED.with_rounding(self.rounding);
            let sum = cx.polyval(&Decimal::ONE, flows);
            let Ok(sum) = exact(&cx, sum) else {
                return self.limit();
            };
            return self.round(&sum);
        }

        let limit = direct_digits(self);
        if let Some(res) = self.npv_exact(&rate, flows, limit) {
            return res;
        }
        if self.exact {
            return self.limit();
        }
        self.npv_interval(&rate, flows)
    }

    /// Clear the common denominator `(1 + rate)^n` before summing when every
    /// intermediate fits `limit` digits and the allocator.
    fn npv_exact(&mut self, rate: &Decimal, flows: &[Decimal], limit: u64) -> Option<Decimal> {
        let span = align_span(rate, &Decimal::ONE);
        if span > u128::from(limit) || u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
            return None;
        }
        let q = growth(rate).ok()?;
        let periods = flows.len() - 1;
        let Ok(periods_u32) = u32::try_from(periods) else {
            return None;
        };
        if !power_within(&q.coeff, periods_u32, limit) {
            return None;
        }
        let pow_exp = q.exp.checked_mul(i64::try_from(periods).ok()?)?;
        let exp_digits = q
            .exp
            .unsigned_abs()
            .checked_mul(u64::try_from(periods).ok()?)?;
        if exp_digits > limit || !fits(exp_digits) {
            return None;
        }

        // Clear the common denominator before summing. Horner evaluation
        // keeps the signed payments together until cancellation is complete.
        let mut cx = Self::UNLIMITED.with_rounding(self.rounding);
        let numerator = cx.polyval(&q, flows);
        let numerator = exact(&cx, numerator).ok()?;
        let denominator = Decimal::raw(false, q.coeff.pow(periods), pow_exp);
        Some(self.div(&numerator, &denominator))
    }

    /// Refine directed reverse-Horner enclosures until rounding and flags match.
    fn npv_interval(&mut self, rate: &Decimal, flows: &[Decimal]) -> Decimal {
        let span = align_span(rate, &Decimal::ONE);
        let exact_den =
            if rate.neg && rate.adjusted() == -1 && u64::try_from(span).ok().is_some_and(fits) {
                growth(rate).ok()
            } else {
                None
            };
        let Some(mut p) = start_precision(self) else {
            return self.limit();
        };
        let mut tried_exact = false;
        loop {
            let (den_lo, den_lo_strict, dl_flags) =
                den_bound(rate, exact_den.as_ref(), p, Rounding::Floor);
            let (den_hi, den_hi_strict, dh_flags) =
                den_bound(rate, exact_den.as_ref(), p, Rounding::Ceiling);
            if (dl_flags | dh_flags).contains(Status::INSUFFICIENT_STORAGE) {
                return self.limit();
            }
            if den_lo.is_zero() || !den_lo.is_finite() || !den_hi.is_finite() {
                if exact_den.is_some() {
                    return self.limit();
                }
                let Some(next) = finer(p) else {
                    return self.limit();
                };
                p = next;
                continue;
            }
            let mut df_lo_cx = workspace(p, Rounding::Floor);
            let df_lo = df_lo_cx.div(&Decimal::ONE, &den_hi);
            let df_lo_strict = den_hi_strict || df_lo_cx.status().contains(Status::INEXACT);

            let mut df_hi_cx = workspace(p, Rounding::Ceiling);
            let df_hi = df_hi_cx.div(&Decimal::ONE, &den_lo);
            let df_hi_strict = den_lo_strict || df_hi_cx.status().contains(Status::INEXACT);

            if (df_lo_cx.status() | df_hi_cx.status()).contains(Status::INSUFFICIENT_STORAGE) {
                return self.limit();
            }
            if !df_lo.is_finite() || !df_hi.is_finite() {
                return self.limit();
            }

            let Ok((lo, lo_strict, hi, hi_strict)) =
                horner_bounds(flows, &df_lo, df_lo_strict, &df_hi, df_hi_strict, p)
            else {
                return self.limit();
            };
            if lo == hi && !lo_strict && !hi_strict {
                return self.round(&lo);
            }
            if let Some(res) = decide_bounds(self, &lo, lo_strict, &hi, hi_strict) {
                return res;
            }
            if !lo.is_finite() || !hi.is_finite() {
                return self.limit();
            }
            if !tried_exact && span <= p as u128 {
                tried_exact = true;
                let budget = (p as u64).saturating_mul(4).max(100_000);
                if let Some(res) = self.npv_exact(rate, flows, budget) {
                    return res;
                }
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}

/// Convert a positive growth factor back to a rate without losing the bracket.
fn rate_from_growth(q: &Decimal) -> Result<Decimal, ConversionError> {
    let mut cx = Context::UNLIMITED;
    let r = cx.sub(q, &Decimal::ONE);
    exact(&cx, r)
}

impl Decimal {
    /// Bisect a bracket for an internal rate of return, in rate units.
    /// The flow at index zero is due immediately. Supply two finite rates
    /// above −1 with opposite NPV signs or an exact endpoint root.
    ///
    /// Multiplication by the strictly positive common denominator preserves
    /// the sign. Bisection uses exact polynomial signs. A schedule with
    /// several sign changes may have multiple solutions. A bracket does
    /// not guarantee uniqueness or detect all even-multiplicity roots.
    ///
    /// ```
    /// use numkit::{Decimal, RootStop};
    /// let flows = [-100, 110].map(Decimal::from);
    /// let r = Decimal::irr(&flows, Decimal::ZERO, Decimal::new(2, 1), 10)?;
    /// assert_eq!(r.stop, RootStop::Exact);
    /// assert_eq!(r.lower, Decimal::new(1, 1));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, fewer than two flows, all-zero schedules,
    /// invalid or unbracketed rates and arithmetic range errors. Exact
    /// alignment and polynomial search are subject to [`Context::UNLIMITED`]
    /// and allocator limits.
    pub fn irr(
        flows: &[Self],
        lower: Self,
        upper: Self,
        limit: u32,
    ) -> Result<RootBracket<Self>, ConversionError> {
        if flows.len() < 2 || flows.iter().all(Self::is_zero) {
            return Err(ConversionError::Invalid);
        }
        let mut bracket = Self::try_polyroot(flows, growth(&lower)?, growth(&upper)?, limit)?;
        bracket.lower = rate_from_growth(&bracket.lower)?;
        bracket.upper = rate_from_growth(&bracket.upper)?;
        Ok(bracket)
    }
}
