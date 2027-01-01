//! Shared internal decimal helpers for `numkit-finance`.

use numkit::{Context, ConversionError, Decimal, DecimalUint, Rounding, Status};

/// Build an unclamped wide-exponent workspace (`±2 * MAX_EXPONENT`) at precision `p`.
pub(crate) fn workspace(p: usize, rounding: Rounding) -> Result<Context, ConversionError> {
    Context::wide_workspace(p.min(Context::MAX_PRECISION), rounding)
        .map_err(|_| ConversionError::Range)
}

/// Double the working places after an undecided attempt. `None` means the
/// allocator refuses the space or no context has so many digits.
pub(crate) fn finer(places: usize) -> Option<usize> {
    let next = places.checked_mul(2)?;
    (next <= Context::MAX_PRECISION && DecimalUint::fits_digits(next as u64)).then_some(next)
}

/// Whether the allocator can supply a coefficient of `digits` decimal digits.
pub(crate) fn fits(digits: u64) -> bool {
    DecimalUint::fits_digits(digits)
}

/// Conservative upper bound on the decimal digits of `coeff^n`, or `None` on overflow.
pub(crate) fn power_digits(coeff: &DecimalUint, n: u64) -> Option<u64> {
    if n == 0 || coeff.is_zero() || *coeff == DecimalUint::new(1) {
        return Some(1);
    }
    let limbs = coeff.limbs();
    let slice = limbs.as_slice();
    let top = slice.last().copied().unwrap_or(0);
    let bits = if slice.len() == 1 {
        u128::from(64 - top.leading_zeros())
    } else {
        let high_bits = 64u128.saturating_sub(u128::from(top.leading_zeros()));
        u128::try_from(slice.len() - 1)
            .ok()?
            .checked_mul(64)?
            .checked_add(high_bits)?
    };
    let digits = bits
        .checked_mul(u128::from(n))?
        .checked_mul(30_103)?
        .div_ceil(100_000);
    u64::try_from(digits).ok()
}

/// Whether `coeff^n` stays within `limit` decimal digits and fits the allocator.
pub(crate) fn power_within(coeff: &DecimalUint, n: u32, limit: u64) -> bool {
    power_digits(coeff, u64::from(n)).is_some_and(|digits| digits <= limit && fits(digits))
}

/// Build a finite decimal from a coefficient and exponent inside workspace bounds.
/// Returns `None` if the exponent exceeds `Context::wide_workspace` limits.
pub(crate) fn wide_decimal(negative: bool, coeff: DecimalUint, exponent: i64) -> Option<Decimal> {
    Decimal::from_wide_coefficient(negative, coeff, exponent).ok()
}

/// Build a unit power of ten `±10^exponent` inside workspace bounds.
pub(crate) fn unit_decimal(negative: bool, exponent: i64) -> Option<Decimal> {
    Decimal::from_wide_coefficient(negative, DecimalUint::new(1), exponent).ok()
}

/// Run a single operation in a copy of `cx` with rounding mode `rounding`,
/// propagating accumulated flags into `cx`.
pub(crate) fn directed(
    cx: &mut Context,
    rounding: Rounding,
    op: impl FnOnce(&mut Context) -> Decimal,
) -> Result<Decimal, ConversionError> {
    let mut work = cx.with_rounding(rounding);
    work.clear_status();
    let x = op(&mut work);
    let flags = work.status();
    cx.raise(flags);
    if flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    if !x.is_finite() {
        return Err(ConversionError::Invalid);
    }
    Ok(x)
}

/// Exact product of two finite decimals without applying destination limits.
pub(crate) fn exact_product(a: &Decimal, b: &Decimal) -> Result<Decimal, ConversionError> {
    let exp = a
        .exponent()
        .checked_add(b.exponent())
        .ok_or(ConversionError::Range)?;
    let coeff = a
        .clone()
        .into_coefficient()
        .mul(&b.clone().into_coefficient());
    Decimal::from_wide_coefficient(a.is_sign_negative() ^ b.is_sign_negative(), coeff, exp)
}

/// Build a decimal matching `x` with its exponent shifted by `delta`.
pub(crate) fn shift_exponent(x: &Decimal, delta: i64) -> Result<Decimal, ConversionError> {
    let exp = x
        .exponent()
        .checked_add(delta)
        .ok_or(ConversionError::Range)?;
    Decimal::from_wide_coefficient(x.is_sign_negative(), x.clone().into_coefficient(), exp)
}

/// Digits needed to align `1` with `x`.
pub(crate) const fn span_one(x: &Decimal) -> u64 {
    let (top, bottom) = (x.adjusted(), x.exponent());
    let top = if top > 0 { top as u64 } else { 0 };
    let bottom = if bottom < 0 { bottom.unsigned_abs() } else { 0 };
    top + bottom + 1
}

/// An uncertain sign must never discard either half of the bracket.
pub(crate) fn bisect<'a>(
    c: impl IntoIterator<Item = &'a Decimal>,
    mut lower: Decimal,
    mut upper: Decimal,
    limit: u32,
    sign: impl Fn(&Decimal) -> Result<Option<core::cmp::Ordering>, ConversionError>,
    mean: impl Fn(&[Decimal]) -> Result<Decimal, ConversionError>,
) -> Result<numkit::RootBracket<Decimal>, ConversionError> {
    use core::cmp::Ordering;

    use numkit::{RootBracket, RootStop};

    let exact = |x: Decimal, iterations: u32| RootBracket {
        lower: x.clone(),
        upper: x,
        iterations,
        stop: RootStop::Exact,
    };

    let mut c = c.into_iter().peekable();
    if c.peek().is_none() || lower > upper {
        return Err(ConversionError::Invalid);
    }
    if !lower.is_finite() || !upper.is_finite() || c.any(|a| !a.is_finite()) {
        return Err(ConversionError::NonFinite);
    }
    let left = sign(&lower)?;
    if left == Some(Ordering::Equal) {
        return Ok(exact(lower, 0));
    }
    let right = sign(&upper)?;
    if right == Some(Ordering::Equal) {
        return Ok(exact(upper, 0));
    }
    if left.is_none() || right.is_none() {
        return Err(ConversionError::Inexact);
    }
    if left == right {
        return Err(ConversionError::Invalid);
    }
    let mut iterations = 0;
    let stop = loop {
        if iterations == limit {
            break RootStop::Limit;
        }
        let mid = mean(&[lower.clone(), upper.clone()])?;
        if mid <= lower || mid >= upper {
            break RootStop::Resolution;
        }
        iterations += 1;
        match sign(&mid)? {
            Some(Ordering::Equal) => return Ok(exact(mid, iterations)),
            None => break RootStop::UncertainSign,
            side if side == left => lower = mid,
            _ => upper = mid,
        }
    };
    Ok(RootBracket {
        lower,
        upper,
        iterations,
        stop,
    })
}
