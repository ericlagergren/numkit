//! Effective and nominal annual rates with equally spaced periods.

use numkit::{Context, Decimal, DecimalUint, Operand, Rounding, Status};

use crate::support::{finer, fits, power_within, unit_decimal, wide_decimal, workspace};

/// Digits required to align two finite decimals exactly.
pub(crate) fn align_span(a: &Decimal, b: &Decimal) -> u128 {
    let top = i128::from(a.adjusted().max(b.adjusted()));
    let bottom = i128::from(a.exponent().min(b.exponent()));
    (top - bottom).unsigned_abs().saturating_add(1)
}

/// Largest exact working size attempted before falling back to directed bounds.
pub(crate) const fn direct_digits(cx: &Context) -> u64 {
    if cx.is_exact() {
        u64::MAX
    } else {
        let scaled = (cx.precision() as u64).saturating_mul(4);
        if scaled > 100_000 { scaled } else { 100_000 }
    }
}

/// Round one interval endpoint, nudging exact values slightly inward when a
/// strict bound rules out equality.
fn round_edge(cx: &Context, bound: &Decimal, strict: bool, up: bool) -> (Decimal, Status) {
    let mut trial = *cx;
    trial.clear_status();
    let r = trial.round(bound);
    let flags = trial.status();
    if !strict || flags.contains(Status::INEXACT) {
        return (r, flags);
    }
    let eps_exp = if bound.is_zero() {
        trial.etiny() - 2
    } else {
        (bound.adjusted() - trial.precision() as i64 - 2).min(bound.exponent() - 2)
    };
    let Some(eps) = unit_decimal(!up, eps_exp) else {
        return (trial.signal_insufficient_storage(), trial.status());
    };
    trial.clear_status();
    let r = trial.add(bound, &eps);
    (r, trial.status())
}

/// Decide rounding when the exact value lies in `[lo, hi]`, with strict
/// inequalities where indicated. Requires matching flags and inexactness,
/// and rules out an exact representable value inside the enclosure.
pub(crate) fn decide_bounds(
    cx: &mut Context,
    lo: &Decimal,
    lo_strict: bool,
    hi: &Decimal,
    hi_strict: bool,
) -> Option<Decimal> {
    if lo.is_nan() || hi.is_nan() {
        return Some(cx.signal_insufficient_storage());
    }
    let emax = cx.exponents().1;
    if !lo.is_finite() {
        return (!lo.is_sign_negative()).then(|| cx.signal_overflow(false));
    }
    if !hi.is_finite() {
        return hi.is_sign_negative().then(|| cx.signal_overflow(true));
    }
    if !lo.is_sign_negative() && !lo.is_zero() && lo.adjusted() > emax + 1 {
        return Some(cx.signal_overflow(false));
    }
    if hi.is_sign_negative() && !hi.is_zero() && hi.adjusted() > emax + 1 {
        return Some(cx.signal_overflow(true));
    }
    if lo == hi {
        return Some(cx.round(lo));
    }
    let (a, flags_a) = round_edge(cx, lo, lo_strict, true);
    let (b, flags_b) = round_edge(cx, hi, hi_strict, false);
    if flags_a != flags_b || !flags_a.contains(Status::INEXACT) || !a.total_cmp(&b).is_eq() {
        return None;
    }
    let outside = (if lo_strict { a <= *lo } else { a < *lo })
        || (if hi_strict { a >= *hi } else { a > *hi });
    if !outside {
        return None;
    }
    cx.raise(flags_a);
    Some(a)
}

/// Strip factors of 2 and 5 to test whether dividing a decimal by `m` terminates.
const fn non_decimal_part(mut m: u32) -> u32 {
    m >>= m.trailing_zeros();
    while m.is_multiple_of(5) {
        m /= 5;
    }
    m
}

/// Compute `coeff mod d` for a nonzero `u32` without allocating.
fn coeff_mod(x: &Decimal, d: u32) -> u32 {
    let limbs = x.coefficient_limbs();
    let d64 = u128::from(d);
    let radix = u128::from(DecimalUint::RADIX);
    let mut rem = 0u128;
    for &word in limbs.as_slice().iter().rev() {
        rem = (rem * radix + u128::from(word)) % d64;
    }
    rem as u32
}

/// Translate an exact root to nominal rate units without rounding.
fn nominal_exact(root: &Decimal, m: &Decimal) -> Option<Decimal> {
    let mut exact = Context::UNLIMITED;
    let rate = exact.sub(root, &Decimal::ONE);
    let out = exact.mul(&rate, m);
    (out.is_finite()
        && !exact
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT))
    .then_some(out)
}

/// Raise `(m + j) / m` to `periods` in one directed workspace, returning the
/// power and whether any rounding occurred (making the bound strict).
fn effective_power(
    j: &Decimal,
    m: &Decimal,
    exact_sum: Option<&Decimal>,
    periods: u32,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let Ok(mut cx) = workspace(p, mode) else {
        return (Decimal::NAN, true, Status::INSUFFICIENT_STORAGE);
    };
    let num = match exact_sum {
        Some(s) => s.clone(),
        None => cx.add(m, j),
    };
    let mut base = cx.div(&num, m);
    let mut result = Decimal::ONE;
    let mut n = periods;
    while n != 0 {
        if n & 1 != 0 {
            result = cx.mul(&result, &base);
        }
        n >>= 1;
        if n != 0 {
            base = cx.mul(&base, &base);
        }
    }
    let flags = cx.status();
    (result, flags.contains(Status::INEXACT), flags)
}

/// Starting working precision allowing room for cancellation while respecting
/// context and allocator bounds.
fn initial_precision(cx: &Context, extra: usize) -> Option<usize> {
    let target = cx.precision().saturating_add(16).saturating_add(extra);
    let p = target.min(Context::MAX_PRECISION);
    fits(p as u64).then_some(p)
}

/// Convert a nominal annual rate j, compounded m times each year,
/// to the effective annual rate (1 + j/m)^m − 1.
///
/// Use fractional rates, so 0.12 denotes 12 percent. Requires a finite
/// rate at least −m and a positive period count. Invalid inputs signal
/// invalid operation. NaNs propagate. Signed zeros keep their sign.
///
/// Raise m+j and m separately when they fit the direct exact budget,
/// subtract the integer power of m and divide once in the caller's
/// rounding mode. Otherwise refine directed bounds until both endpoints
/// round identically with the same flags. An exact context rejects a
/// repeating quotient and signals [`Status::INSUFFICIENT_STORAGE`] if
/// the allocator or exponent range cannot hold the exact computation.
///
/// ```
/// use numkit::{Context, Decimal};
/// use numkit_finance::effective_rate;
/// let mut cx = Context::new(8)?;
/// assert_eq!(effective_rate(&mut cx, &Decimal::new(12, 2), 12).to_string(), "0.12682503");
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
pub fn effective_rate(cx: &mut Context, rate: &impl Operand, periods: u32) -> Decimal {
    convert_rate(cx, &rate.as_decimal(), periods, false)
}

/// Convert a finite effective annual rate i ≥ −1 to the nominal annual
/// rate m((1 + i)^(1/m) − 1) for m equal compounding periods per year.
/// The input and output use fractional rates. Periods, diagnostics
/// and signed zeros follow [`effective_rate`].
///
/// Perfect roots are transformed exactly before rounding. Otherwise
/// refine directed root bounds until both transformed endpoints round
/// identically with the same flags. An exact context rejects irrational
/// roots and signals [`Status::INSUFFICIENT_STORAGE`] if the allocator
/// or exponent range cannot hold the exact computation.
///
/// ```
/// use numkit::{Context, Decimal};
/// use numkit_finance::nominal_rate;
/// let mut cx = Context::UNLIMITED;
/// assert_eq!(nominal_rate(&mut cx, &Decimal::new(1025, 4), 2), Decimal::new(1, 1));
/// ```
pub fn nominal_rate(cx: &mut Context, rate: &impl Operand, periods: u32) -> Decimal {
    convert_rate(cx, &rate.as_decimal(), periods, true)
}

/// Validate both directions before expanding either base.
fn convert_rate(cx: &mut Context, rate: &Decimal, periods: u32, inverse: bool) -> Decimal {
    if let Some(q) = cx.propagate_nan(&[rate]) {
        return q;
    }
    let m = Decimal::from(periods);
    let shift = if inverse { &Decimal::ONE } else { &m };
    if !rate.is_finite() || periods == 0 || *rate < -shift.clone() {
        return cx.signal_invalid();
    }
    if periods == 1 || rate.is_zero() {
        return cx.round(rate);
    }
    if *rate == -shift.clone() {
        return cx.round(&if inverse { -m } else { -Decimal::ONE });
    }
    if inverse {
        convert_nominal(cx, rate, &m, periods)
    } else {
        convert_effective(cx, rate, &m, periods)
    }
}

/// Compute `(1 + j/m)^m - 1`, using the exact ratio when it fits or
/// directed interval evaluation otherwise.
fn convert_effective(cx: &mut Context, j: &Decimal, m: &Decimal, periods: u32) -> Decimal {
    let odd = non_decimal_part(periods);
    if cx.is_exact() && odd > 1 && coeff_mod(j, odd) != 0 {
        return cx.signal_invalid();
    }
    let limit = direct_digits(cx);
    if let Some(res) = effective_exact(cx, j, m, periods, limit) {
        return res;
    }
    if cx.is_exact() || !fits(cx.precision() as u64) {
        return cx.signal_insufficient_storage();
    }

    // For m >= 2 and nonzero |j| <= 1, j < (1 + j/m)^m - 1 < j + j^2.
    if j.adjusted() < cx.etiny() - 2 && j.adjusted() < -2 {
        return cx.finish_coefficient(
            j.is_sign_negative(),
            DecimalUint::new(1),
            cx.etiny() - 2,
            true,
        );
    }
    let width = j.precision().max(cx.precision() + 2) + 1;
    if j.adjusted() < -(width as i64) - 2 && fits(width as u64) {
        let pad = width - j.precision();
        if let Some(exp) = j.exponent().checked_sub(pad as i64) {
            let scaled = j.clone().into_coefficient().scale10(pad);
            let q = if j.is_sign_negative() {
                scaled - DecimalUint::new(1)
            } else {
                scaled + DecimalUint::new(1)
            };
            return cx.finish_coefficient(j.is_sign_negative(), q, exp, true);
        }
    }

    // Avoid cancellation when j is close to -m.
    let sum_span = align_span(j, m);
    let exact_sum = if j.is_sign_negative()
        && j.adjusted() <= m.adjusted()
        && u64::try_from(sum_span).ok().is_some_and(fits)
    {
        let mut exact = Context::UNLIMITED;
        let s = exact.add(m, j);
        (s.is_finite()
            && !exact
                .status()
                .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT))
        .then_some(s)
    } else {
        None
    };
    let extra = usize::try_from((-j.adjusted()).max(0)).unwrap_or(Context::MAX_PRECISION);
    let Some(mut p) = initial_precision(cx, extra) else {
        return cx.signal_insufficient_storage();
    };
    loop {
        let (lo, lo_strict, lo_flags) =
            effective_power(j, m, exact_sum.as_ref(), periods, p, Rounding::Floor);
        let (hi, hi_strict, hi_flags) =
            effective_power(j, m, exact_sum.as_ref(), periods, p, Rounding::Ceiling);
        if (lo_flags | hi_flags).contains(Status::INSUFFICIENT_STORAGE) {
            return cx.signal_insufficient_storage();
        }
        if !lo.is_finite() && !lo.is_sign_negative() && lo_flags.contains(Status::OVERFLOW) {
            return cx.signal_overflow(false);
        }
        if !lo_strict && lo.is_finite() {
            return cx.sub(&lo, &Decimal::ONE);
        }
        if !hi_strict && hi.is_finite() {
            return cx.sub(&hi, &Decimal::ONE);
        }
        if cx.exponents().1 >= 0
            && hi.is_finite()
            && (hi.is_zero() || hi.adjusted() < -(cx.precision() as i64) - 2)
        {
            let e = (-1_i64).min(-(cx.precision() as i64)) - 5;
            let Some(tiny) = unit_decimal(false, e) else {
                return cx.signal_insufficient_storage();
            };
            return cx.add(&-Decimal::ONE, &tiny);
        }
        let (lo_val, lo_val_strict) = if lo.is_finite() {
            let Ok(mut w) = workspace(p, Rounding::Floor) else {
                return cx.signal_insufficient_storage();
            };
            let v = w.sub(&lo, &Decimal::ONE);
            (v, lo_strict || w.status().contains(Status::INEXACT))
        } else {
            (lo, lo_strict)
        };
        let (hi_val, hi_val_strict) = if hi.is_finite() {
            let Ok(mut w) = workspace(p, Rounding::Ceiling) else {
                return cx.signal_insufficient_storage();
            };
            let v = w.sub(&hi, &Decimal::ONE);
            (v, hi_strict || w.status().contains(Status::INEXACT))
        } else {
            (hi, hi_strict)
        };
        if let Some(result) = decide_bounds(cx, &lo_val, lo_val_strict, &hi_val, hi_val_strict) {
            return result;
        }
        if !lo_val.is_finite() || !hi_val.is_finite() {
            return cx.signal_insufficient_storage();
        }
        let Some(next) = finer(p) else {
            return cx.signal_insufficient_storage();
        };
        p = next;
    }
}

/// Evaluate `((m + j)^m - m^m) / m^m` exactly when every intermediate fits
/// `limit` digits and the allocator.
fn effective_exact(
    cx: &mut Context,
    j: &Decimal,
    m: &Decimal,
    periods: u32,
    limit: u64,
) -> Option<Decimal> {
    let sum_span = align_span(j, m);
    if sum_span > u128::from(limit) || u64::try_from(sum_span).ok().is_none_or(|d| !fits(d)) {
        return None;
    }
    let mut exact = Context::UNLIMITED;
    let base = exact.add(j, m);
    if !base.is_finite()
        || exact
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT)
    {
        return None;
    }
    let base = exact.reduce(&base);
    let base_coeff = base.clone().into_coefficient();
    let m_coeff = m.clone().into_coefficient();
    if !power_within(&base_coeff, periods, limit) || !power_within(&m_coeff, periods, limit) {
        return None;
    }
    let pow_exp = base.exponent().checked_mul(i64::from(periods))?;
    let n = periods as usize;
    let power = wide_decimal(false, base_coeff.pow(n), pow_exp)?;
    let denominator = wide_decimal(false, m_coeff.pow(n), 0)?;
    let sub_span = align_span(&power, &denominator);
    if sub_span > u128::from(limit) || u64::try_from(sub_span).ok().is_none_or(|d| !fits(d)) {
        return None;
    }
    let numerator = exact.sub(&power, &denominator);
    if !numerator.is_finite()
        || exact
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT)
    {
        return None;
    }
    Some(cx.div(&numerator, &denominator))
}

/// Compute `m * ((1 + i)^(1/m) - 1)` with exact-root detection and
/// directed interval refinement.
fn convert_nominal(cx: &mut Context, i: &Decimal, m: &Decimal, periods: u32) -> Decimal {
    let span = align_span(i, &Decimal::ONE);
    if cx.is_exact() {
        if u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
            return cx.signal_insufficient_storage();
        }
        let mut exact = Context::UNLIMITED;
        let base = exact.add(i, &Decimal::ONE);
        if !base.is_finite()
            || exact
                .status()
                .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT)
        {
            return cx.signal_insufficient_storage();
        }
        let base = exact.reduce(&base);
        let root = exact.nth_root(&base, periods);
        if root.is_finite() {
            return match nominal_exact(&root, m) {
                Some(v) => cx.round(&v),
                None => cx.signal_insufficient_storage(),
            };
        }
        return if exact.status().contains(Status::INVALID_OPERATION) {
            cx.signal_invalid()
        } else {
            cx.signal_insufficient_storage()
        };
    }

    if !fits(cx.precision() as u64) {
        return cx.signal_insufficient_storage();
    }
    // For m >= 2 and nonzero |i| <= 1/2, i - i^2 < m((1 + i)^(1/m) - 1) < i.
    if i.adjusted() < cx.etiny() - 2 && i.adjusted() < -2 {
        return cx.finish_coefficient(
            i.is_sign_negative(),
            DecimalUint::new(1),
            cx.etiny() - 2,
            true,
        );
    }
    let width = i.precision().max(cx.precision() + 2) + 1;
    if i.adjusted() < -(width as i64) - 2 && fits(width as u64) {
        let pad = width - i.precision();
        if let Some(exp) = i.exponent().checked_sub(pad as i64) {
            let scaled = i.clone().into_coefficient().scale10(pad);
            let q = if i.is_sign_negative() {
                scaled + DecimalUint::new(1)
            } else {
                scaled - DecimalUint::new(1)
            };
            return cx.finish_coefficient(i.is_sign_negative(), q, exp, true);
        }
    }

    let limit = direct_digits(cx);
    let mut exact_base = if (span <= u128::from(limit)
        || (i.is_sign_negative() && i.adjusted() == -1))
        && u64::try_from(span).ok().is_some_and(fits)
    {
        let mut exact = Context::UNLIMITED;
        let b = exact.add(i, &Decimal::ONE);
        (b.is_finite()
            && !exact
                .status()
                .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT))
        .then(|| exact.reduce(&b))
    } else {
        None
    };
    let mut checked_exact = false;
    let cancel = usize::try_from(m.adjusted().max(0))
        .unwrap_or(Context::MAX_PRECISION)
        .saturating_add(usize::try_from((-i.adjusted()).max(0)).unwrap_or(Context::MAX_PRECISION));
    let Some(mut p) = initial_precision(cx, cancel) else {
        return cx.signal_insufficient_storage();
    };
    loop {
        let Ok(mut lo_cx) = workspace(p, Rounding::Floor) else {
            return cx.signal_insufficient_storage();
        };
        let lo_base = match &exact_base {
            Some(b) => b.clone(),
            None => lo_cx.add(i, &Decimal::ONE),
        };
        let lo_root = lo_cx.nth_root(&lo_base, periods);
        let lo_diff = lo_cx.sub(&lo_root, &Decimal::ONE);
        let lo_nom = lo_cx.mul(&lo_diff, m);

        let Ok(mut hi_cx) = workspace(p, Rounding::Ceiling) else {
            return cx.signal_insufficient_storage();
        };
        let hi_base = match &exact_base {
            Some(b) => b.clone(),
            None => hi_cx.add(i, &Decimal::ONE),
        };
        let hi_root = hi_cx.nth_root(&hi_base, periods);
        let hi_diff = hi_cx.sub(&hi_root, &Decimal::ONE);
        let hi_nom = hi_cx.mul(&hi_diff, m);

        if (lo_cx.status() | hi_cx.status()).contains(Status::INSUFFICIENT_STORAGE)
            || !lo_nom.is_finite()
            || !hi_nom.is_finite()
        {
            return cx.signal_insufficient_storage();
        }
        let lo_strict = lo_cx.status().contains(Status::INEXACT);
        let hi_strict = hi_cx.status().contains(Status::INEXACT);
        if !lo_strict {
            return cx.round(&lo_nom);
        }
        if !hi_strict {
            return cx.round(&hi_nom);
        }
        if let Some(result) = decide_bounds(cx, &lo_nom, true, &hi_nom, true) {
            return result;
        }
        if !checked_exact {
            if exact_base.is_none()
                && span <= p as u128
                && u64::try_from(span).ok().is_some_and(fits)
            {
                let mut exact = Context::UNLIMITED;
                let b = exact.add(i, &Decimal::ONE);
                if b.is_finite()
                    && !exact.status().intersects(
                        Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT,
                    )
                {
                    exact_base = Some(exact.reduce(&b));
                }
            }
            if let Some(b) = &exact_base {
                checked_exact = true;
                let mut exact = Context::UNLIMITED;
                let root = exact.nth_root(b, periods);
                if root.is_finite() {
                    return match nominal_exact(&root, m) {
                        Some(v) => cx.round(&v),
                        None => cx.signal_insufficient_storage(),
                    };
                }
                if !exact.status().contains(Status::INVALID_OPERATION) {
                    return cx.signal_insufficient_storage();
                }
            }
        }
        let Some(next) = finer(p) else {
            return cx.signal_insufficient_storage();
        };
        p = next;
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Status, decide_bounds};

    #[test]
    fn failed_enclosure_reports_storage_limit() {
        let mut cx = Context::DEFAULT;
        for (lo, hi) in [(Decimal::NAN, Decimal::ONE), (Decimal::ZERO, -Decimal::NAN)] {
            let result = decide_bounds(&mut cx, &lo, true, &hi, true);
            assert!(result.is_some_and(|value| value.is_nan()));
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
}
