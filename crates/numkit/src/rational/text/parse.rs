//! Shared decimal grammar, digit budget and bounded reconstruction.
use super::{Parts, Wide};
use crate::{
    ConversionError::{self, Invalid, Range},
    bounded::power,
};

/// Split a decimal suffix into the nonrepeating and repeating digits.
fn suffix(s: &str) -> Result<(&str, &str), ConversionError> {
    let Some((prefix, rest)) = s.split_once('(') else {
        return Ok((s, ""));
    };
    let cycle = rest.strip_suffix(')').ok_or(Invalid)?;
    if cycle.is_empty() {
        return Err(Invalid);
    }
    Ok((prefix, cycle))
}

/// Parse the signed exponent and count its digits, including leading zeros.
fn exponent(s: &str) -> Result<(isize, usize), ConversionError> {
    let digits = s.strip_prefix(['+', '-']).unwrap_or(s);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(Invalid);
    }
    Ok((s.parse().map_err(|_| Range)?, digits.len()))
}

/// Validated ASCII digits and shift for a finite or recurring decimal.
pub(super) struct Input<'a> {
    /// Sign of the mantissa.
    pub neg: bool,
    /// Digits before the point.
    pub whole: &'a str,
    /// Nonrepeating digits after the point.
    pub frac: &'a str,
    /// Repeating block, or empty for a finite decimal.
    pub period: &'a str,
    /// Decimal exponent before adjusting for the fractional prefix.
    pub exp: isize,
}

/// Both the total digit count and the expanded decimal must fit the limit.
pub(super) fn parse(s: &str, limit: usize) -> Result<Input<'_>, ConversionError> {
    // At most two signs, a point, two parentheses and an exponent marker.
    if s.len() > limit.saturating_add(6) {
        return Err(Range);
    }
    let neg = s.starts_with('-');
    let s = s.strip_prefix(['+', '-']).unwrap_or(s);
    let (m, (exp, exp_len)) = match s.split_once(['e', 'E']) {
        Some((m, e)) => (m, exponent(e)?),
        None => (s, (0, 0)),
    };
    let (whole, (frac, period)) = match m.split_once('.') {
        Some((a, b)) => (a, suffix(b)?),
        None => (m, ("", "")),
    };
    let digits = whole.len() + frac.len() + period.len();
    if digits == 0
        || ![whole, frac, period]
            .iter()
            .all(|part| part.bytes().all(|c| c.is_ascii_digit()))
    {
        return Err(Invalid);
    }
    if digits > limit || exp_len.max(exp.unsigned_abs()) > limit - digits {
        return Err(Range);
    }

    Ok(Input {
        neg,
        whole,
        frac,
        period,
        exp,
    })
}

/// 10^154 fits in 512 bits, even before reducing a recurring expansion.
pub(super) const LIMIT: usize = 154;

/// Form the exact ratio before checking either component against its width.
pub(super) fn bounded(s: &str, limit: usize) -> Result<Parts, ConversionError> {
    let Input {
        neg,
        whole,
        frac,
        period,
        exp,
    } = parse(s, limit.min(LIMIT))?;
    let digits = |part: &str| {
        if part.is_empty() {
            Ok(Wide::ZERO)
        } else {
            Wide::from_str_radix(part, 10).map_err(|_| Range)
        }
    };
    // Each intermediate is at most 10^(mantissa digits + |exp|).
    let mut n = digits(whole)? * power(frac.len()) + digits(frac)?;
    let mut d = Wide::ONE;
    if !period.is_empty() {
        d = power(period.len()) - Wide::ONE;
        n = n * d + digits(period)?;
    }
    let shift = exp - frac.len() as isize;
    if shift > 0 {
        n *= power(shift as usize);
    } else if shift < 0 {
        d *= power(shift.unsigned_abs());
    }
    Ok(Parts { neg, n, d }.reduced())
}
