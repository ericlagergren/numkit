//! Equally spaced cash flows, starting at time zero.

pub(crate) mod bond;

use numkit::{
    Context, ConversionError, Decimal, Operand, PolynomialRoot, RootBracket, Rounding, Status,
};

use crate::{
    rates::{align_span, decide_bounds, direct_digits},
    support::{finer, fits, power_within, wide_decimal, workspace},
};

pub(crate) mod dated;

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
    let Ok(mut cx) = workspace(p, mode) else {
        return (Decimal::NAN, true, Status::INSUFFICIENT_STORAGE);
    };
    let d = cx.add(&Decimal::ONE, rate);
    let flags = cx.status();
    (d, flags.contains(Status::INEXACT), flags)
}

/// Starting precision for an outward-rounded evaluation.
fn start_precision(cx: &Context) -> Option<usize> {
    let p = cx
        .precision()
        .saturating_add(16)
        .min(Context::MAX_PRECISION);
    fits(p as u64).then_some(p)
}

/// Raise a positive discount factor to `k >= 1` in one directed workspace.
fn pow_df(df: &Decimal, df_strict: bool, mut k: usize, cx: &mut Context) -> (Decimal, bool) {
    let mut base = df.clone();
    let mut out = Decimal::ONE;
    while k != 0 {
        if k & 1 != 0 {
            out = cx.mul(&out, &base);
        }
        k >>= 1;
        if k != 0 {
            base = cx.mul(&base, &base);
        }
    }
    (out, df_strict || cx.status().contains(Status::INEXACT))
}

/// Evaluate the exact numerator polynomial `Σ flows[t] * q^(n - t)`, batching
/// runs of zero flows via binary powering.
fn exact_polyval(q: &Decimal, flows: &[Decimal]) -> Result<Decimal, ConversionError> {
    let mut work = Context::UNLIMITED;
    let mut acc = Decimal::ZERO;
    let mut zeros = 0usize;
    let q_coeff = q.clone().into_coefficient();
    for cash in flows {
        if cash.is_zero() {
            if !acc.is_zero() {
                zeros += 1;
            }
            continue;
        }
        if acc.is_zero() {
            acc = cash.clone();
            zeros = 0;
            continue;
        }
        let shift = zeros + 1;
        zeros = 0;
        let step = if shift == 1 {
            q.clone()
        } else {
            let exp = q
                .exponent()
                .checked_mul(i64::try_from(shift).map_err(|_| ConversionError::Range)?)
                .ok_or(ConversionError::Range)?;
            wide_decimal(false, q_coeff.pow(shift), exp).ok_or(ConversionError::Range)?
        };
        let prod = work.mul(&acc, &step);
        acc = exact(&work, prod)?;
        let sum = work.add(&acc, cash);
        acc = exact(&work, sum)?;
    }
    if zeros > 0 {
        let exp = q
            .exponent()
            .checked_mul(i64::try_from(zeros).map_err(|_| ConversionError::Range)?)
            .ok_or(ConversionError::Range)?;
        let step = wide_decimal(false, q_coeff.pow(zeros), exp).ok_or(ConversionError::Range)?;
        let prod = work.mul(&acc, &step);
        acc = exact(&work, prod)?;
    }
    Ok(acc)
}

/// Directed lower and upper discount-factor bounds and strictness flags.
struct DiscountBounds<'a> {
    /// Lower bound on `1 / (1 + rate)`.
    lo: &'a Decimal,
    /// Whether `lo < 1 / (1 + rate)` strictly.
    lo_strict: bool,
    /// Upper bound on `1 / (1 + rate)`.
    hi: &'a Decimal,
    /// Whether `1 / (1 + rate) < hi` strictly.
    hi_strict: bool,
}

/// Apply a discount step `x * df^shift + cash` in one directed workspace.
fn step_bound(
    val: &mut Decimal,
    strict: &mut bool,
    dfs: &DiscountBounds<'_>,
    shift: usize,
    cash: &Decimal,
    cx: &mut Context,
) -> Result<(), Status> {
    cx.clear_status();
    let mul = if val.is_zero() {
        Decimal::ZERO
    } else {
        let (df, df_s) = if !val.is_sign_negative() {
            if cx.rounding == Rounding::Floor {
                (dfs.lo, dfs.lo_strict)
            } else {
                (dfs.hi, dfs.hi_strict)
            }
        } else if cx.rounding == Rounding::Floor {
            (dfs.hi, dfs.hi_strict)
        } else {
            (dfs.lo, dfs.lo_strict)
        };
        let (factor, f_s) = if shift == 1 {
            (df.clone(), df_s)
        } else {
            pow_df(df, df_s, shift, cx)
        };
        let v = cx.mul(val, &factor);
        *strict |= f_s || cx.status().contains(Status::INEXACT);
        v
    };
    if cx.status().contains(Status::INSUFFICIENT_STORAGE) {
        return Err(Status::INSUFFICIENT_STORAGE);
    }
    cx.clear_status();
    *val = cx.add(&mul, cash);
    *strict |= cx.status().contains(Status::INEXACT);
    if cx.status().contains(Status::INSUFFICIENT_STORAGE) {
        return Err(Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

/// Run outward-rounded reverse Horner evaluation for `flows` at precision `p`,
/// batching consecutive zero cash flows in `O(log k)` steps.
fn horner_bounds(
    flows: &[Decimal],
    dfs: &DiscountBounds<'_>,
    p: usize,
) -> Result<(Decimal, bool, Decimal, bool), Status> {
    let Some((last, head)) = flows.split_last() else {
        return Err(Status::INVALID_OPERATION);
    };
    let (mut lo, mut lo_strict) = (last.clone(), false);
    let (mut hi, mut hi_strict) = (last.clone(), false);
    let mut lo_cx = workspace(p, Rounding::Floor).map_err(|_| Status::INSUFFICIENT_STORAGE)?;
    let mut hi_cx = workspace(p, Rounding::Ceiling).map_err(|_| Status::INSUFFICIENT_STORAGE)?;
    let mut zeros = 0usize;
    for cash in head.iter().rev() {
        if cash.is_zero() {
            zeros += 1;
            continue;
        }
        let shift = zeros + 1;
        zeros = 0;
        step_bound(&mut lo, &mut lo_strict, dfs, shift, cash, &mut lo_cx)?;
        step_bound(&mut hi, &mut hi_strict, dfs, shift, cash, &mut hi_cx)?;
    }
    if zeros > 0 {
        step_bound(
            &mut lo,
            &mut lo_strict,
            dfs,
            zeros,
            &Decimal::ZERO,
            &mut lo_cx,
        )?;
        step_bound(
            &mut hi,
            &mut hi_strict,
            dfs,
            zeros,
            &Decimal::ZERO,
            &mut hi_cx,
        )?;
    }
    Ok((lo, lo_strict, hi, hi_strict))
}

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
/// use numkit_finance::npv;
/// let flows = [-100, 55, 66].map(Decimal::from);
/// let mut cx = Context::new(8)?;
/// let pv = npv(&mut cx, &Decimal::new(1, 1), &flows);
/// assert_eq!(pv.to_string(), "4.5454545");
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
pub fn npv(cx: &mut Context, rate: &impl Operand, flows: &[Decimal]) -> Decimal {
    let rate = rate.as_decimal();
    let operands = core::iter::once(&*rate).chain(flows);
    if let Some(x) = operands
        .clone()
        .find(|x| x.is_signaling())
        .or_else(|| operands.clone().find(|x| x.is_nan()))
    {
        return cx.round(x);
    }
    if flows.is_empty() || flows.iter().any(|x| !x.is_finite()) {
        return cx.signal_invalid();
    }
    if !rate.is_finite() || *rate <= -Decimal::ONE {
        return cx.signal_invalid();
    }
    if let [immediate] = flows {
        return cx.round(immediate);
    }
    if rate.is_zero() {
        let mut work = Context::UNLIMITED.with_rounding(cx.rounding);
        let sum = work.polyval(&Decimal::ONE, flows);
        let Ok(sum) = exact(&work, sum) else {
            return cx.signal_insufficient_storage();
        };
        return cx.round(&sum);
    }

    let limit = direct_digits(cx);
    if let Some(res) = npv_exact(cx, &rate, flows, limit) {
        return res;
    }
    if cx.is_exact() {
        return cx.signal_insufficient_storage();
    }
    npv_interval(cx, &rate, flows)
}

/// Clear the common denominator `(1 + rate)^n` before summing when every
/// intermediate fits `limit` digits and the allocator.
fn npv_exact(cx: &mut Context, rate: &Decimal, flows: &[Decimal], limit: u64) -> Option<Decimal> {
    let span = align_span(rate, &Decimal::ONE);
    if span > u128::from(limit) || u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
        return None;
    }
    let q = growth(rate).ok()?;
    let periods = flows.len() - 1;
    let Ok(periods_u32) = u32::try_from(periods) else {
        return None;
    };
    let q_coeff = q.clone().into_coefficient();
    if !power_within(&q_coeff, periods_u32, limit) {
        return None;
    }
    let pow_exp = q.exponent().checked_mul(i64::try_from(periods).ok()?)?;
    let exp_digits = q
        .exponent()
        .unsigned_abs()
        .checked_mul(u64::try_from(periods).ok()?)?;
    if exp_digits > limit || !fits(exp_digits) {
        return None;
    }

    // Clear the common denominator before summing. Horner evaluation
    // keeps the signed payments together until cancellation is complete.
    let numerator = exact_polyval(&q, flows).ok()?;
    let denominator = wide_decimal(false, q_coeff.pow(periods), pow_exp)?;
    Some(cx.div(&numerator, &denominator))
}

/// Refine directed reverse-Horner enclosures until rounding and flags match.
fn npv_interval(cx: &mut Context, rate: &Decimal, flows: &[Decimal]) -> Decimal {
    let span = align_span(rate, &Decimal::ONE);
    let exact_den = if rate.is_sign_negative()
        && rate.adjusted() == -1
        && u64::try_from(span).ok().is_some_and(fits)
    {
        growth(rate).ok()
    } else {
        None
    };
    let Some(mut p) = start_precision(cx) else {
        return cx.signal_insufficient_storage();
    };
    let mut tried_budget = 0u64;
    loop {
        let (den_lo, den_lo_strict, dl_flags) =
            den_bound(rate, exact_den.as_ref(), p, Rounding::Floor);
        let (den_hi, den_hi_strict, dh_flags) =
            den_bound(rate, exact_den.as_ref(), p, Rounding::Ceiling);
        if (dl_flags | dh_flags).contains(Status::INSUFFICIENT_STORAGE) {
            return cx.signal_insufficient_storage();
        }
        if den_lo.is_zero() || !den_lo.is_finite() || !den_hi.is_finite() {
            if exact_den.is_some() {
                return cx.signal_insufficient_storage();
            }
            let Some(next) = finer(p) else {
                return cx.signal_insufficient_storage();
            };
            p = next;
            continue;
        }
        let Ok(mut df_lo_cx) = workspace(p, Rounding::Floor) else {
            return cx.signal_insufficient_storage();
        };
        let df_lo = df_lo_cx.div(&Decimal::ONE, &den_hi);
        let df_lo_strict = den_hi_strict || df_lo_cx.status().contains(Status::INEXACT);

        let Ok(mut df_hi_cx) = workspace(p, Rounding::Ceiling) else {
            return cx.signal_insufficient_storage();
        };
        let df_hi = df_hi_cx.div(&Decimal::ONE, &den_lo);
        let df_hi_strict = den_lo_strict || df_hi_cx.status().contains(Status::INEXACT);

        if (df_lo_cx.status() | df_hi_cx.status()).contains(Status::INSUFFICIENT_STORAGE) {
            return cx.signal_insufficient_storage();
        }
        if !df_lo.is_finite() || !df_hi.is_finite() {
            return cx.signal_insufficient_storage();
        }

        let dfs = DiscountBounds {
            lo: &df_lo,
            lo_strict: df_lo_strict,
            hi: &df_hi,
            hi_strict: df_hi_strict,
        };
        let Ok((lo, lo_strict, hi, hi_strict)) = horner_bounds(flows, &dfs, p) else {
            return cx.signal_insufficient_storage();
        };
        if lo == hi && !lo_strict && !hi_strict {
            return cx.round(&lo);
        }
        if let Some(res) = decide_bounds(cx, &lo, lo_strict, &hi, hi_strict) {
            return res;
        }
        if !lo.is_finite() || !hi.is_finite() {
            return cx.signal_insufficient_storage();
        }
        let budget = (p as u64).saturating_mul(4).max(100_000);
        if budget > tried_budget && span <= p as u128 {
            tried_budget = budget;
            if let Some(res) = npv_exact(cx, rate, flows, budget) {
                return res;
            }
        }
        let Some(next) = finer(p) else {
            return cx.signal_insufficient_storage();
        };
        p = next;
    }
}

/// Convert a positive growth factor back to a rate without losing the bracket.
fn rate_from_growth(q: &Decimal) -> Result<Decimal, ConversionError> {
    let mut cx = Context::UNLIMITED;
    let r = cx.sub(q, &Decimal::ONE);
    exact(&cx, r)
}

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
/// use numkit_finance::irr;
/// let flows = [-100, 110].map(Decimal::from);
/// let r = irr(&flows, Decimal::ZERO, Decimal::new(2, 1), 10)?;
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
    flows: &[Decimal],
    lower: Decimal,
    upper: Decimal,
    limit: u32,
) -> Result<RootBracket<Decimal>, ConversionError> {
    if flows.len() < 2 || flows.iter().all(Decimal::is_zero) {
        return Err(ConversionError::Invalid);
    }
    let mut bracket = Decimal::try_polyroot(flows, growth(&lower)?, growth(&upper)?, limit)?;
    bracket.lower = rate_from_growth(&bracket.lower)?;
    bracket.upper = rate_from_growth(&bracket.upper)?;
    Ok(bracket)
}
