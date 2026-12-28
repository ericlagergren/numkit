//! Fixed-scale logarithms of x or 1+x. See docs/math/fixed-logs.md.

use super::{
    Int, Q, TEN, TWO, Value, Wide, by_word, div_rem, endpoint, extend, log_abs, lt, narrow,
    product, ratio, ten, times, word,
};
use crate::{
    ConversionError,
    bounded::{digits, power},
    elementary::approx::Log,
};

/// Exact integer logarithm of a positive m * 10^e.
const fn exact(m: Wide, e: i64, d: i64, op: Log) -> Option<Value> {
    let k = if matches!(op, Log::Natural | Log::PlusOne) {
        if e + d != 1 || !m.const_eq(&power((d - 1) as usize)) {
            return None;
        }
        0
    } else if matches!(op, Log::Decimal | Log::DecimalPlusOne) {
        if !m.const_eq(&power((d - 1) as usize)) {
            return None;
        }
        e + d - 1
    } else {
        // A positive exponent contributes a factor five. For negative
        // exponents the coefficient must contain at least 5^(-e).
        // 5^111 exceeds every input coefficient (and aligned 1+x
        // calls here always have e >= -78).
        if e > 0 || e < -110 {
            return None;
        }
        let places = -e as usize;
        let fives = power(places).wrapping_shr(places);
        let (q, rem) = div_rem(extend(m), extend(fives));
        if !rem.const_is_zero() || q.const_is_zero() {
            return None;
        }
        let bit = q.bit_len() - 1;
        if !q.const_eq(&Int::ONE.wrapping_shl(bit)) {
            return None;
        }
        e + bit as i64
    };
    Some(Value::new(k < 0, narrow(word(k.unsigned_abs())), 0))
}

/// Enclose |ln(1+x)| / 10^a, preserving the leading scale a.
/// x has magnitude below 0.01. Terms alternate only for positive x.
const fn normalized(x: Value, a: i64) -> Int {
    let p = ratio(Q, extend(x.m), ten(a - x.e));
    // 10 Q < 10^291. Larger shifts would still give a zero quotient.
    let t = if a <= -291 {
        Int::ZERO
    } else {
        div_rem(p, ten(-a)).0
    };
    let mut sum = p;
    let mut term = p;
    let mut k = 2;
    while !term.const_is_zero() {
        term = times(term, t);
        let add = by_word(term, k);
        sum = if !x.neg && k.is_multiple_of(2) {
            sum.wrapping_sub(add)
        } else {
            sum.wrapping_add(add)
        };
        k += 1;
    }
    sum
}

/// Convert an absolute natural logarithm in units of 2^-960.
const fn convert(log: Int, op: Log) -> Int {
    match op {
        Log::Natural | Log::PlusOne => log,
        Log::Binary | Log::BinaryPlusOne => ratio(log, Q, TWO),
        Log::Decimal | Log::DecimalPlusOne => ratio(log, Q, TEN),
    }
}

/// A single rounding input, or two endpoints.
pub(crate) const fn fixed_log(
    x: Value,
    op: Log,
) -> Result<(Value, Option<Value>), ConversionError> {
    if op.shifted() {
        return shifted(x, op);
    }
    if x.exact_zero() {
        return Err(ConversionError::DivisionByZero);
    }
    if x.neg {
        return Err(ConversionError::NonFinite);
    }
    let d = digits(x.m);
    if let Some(v) = exact(x.m, x.e, d, op) {
        return Ok((v, None));
    }
    let a = x.e + d - 1;
    let mut y = convert(log_abs(extend(x.m), d, a), op);
    let mut error = word(1 << 53);
    // Normalize before transferring 100 fractional digits. For a
    // nonunit input with <=77 digits the smallest log magnitude
    // exceeds 10^-78. Scale the two endpoints together.
    let mut shift = 0;
    while shift > -78 && lt(y, Q) {
        y = product(y, word(10));
        error = product(error, word(10));
        shift -= 1;
    }
    Ok((
        endpoint(y.wrapping_sub(error), shift, a < 0),
        Some(endpoint(y.wrapping_add(error), shift, a < 0)),
    ))
}

/// Logarithms of 1+x preserve the sign and scale of zero.
const fn shifted(x: Value, op: Log) -> Result<(Value, Option<Value>), ConversionError> {
    if x.exact_zero() {
        return Ok((x, None));
    }
    let a = x.adjusted();
    if x.neg && a >= 0 {
        return if a == 0 && x.m.const_eq(&power(-x.e as usize)) {
            Err(ConversionError::DivisionByZero)
        } else {
            Err(ConversionError::NonFinite)
        };
    }

    if matches!(op, Log::PlusOne) && a <= -84 {
        // 0 < x - ln(1+x) < x² < 10^(a-81), inside the same
        // rounding cell even when x is an exact decade.
        let m = x.m.wrapping_mul(power((81 - (a - x.e)) as usize));
        let m = if x.neg {
            m.wrapping_add(Wide::ONE)
        } else {
            m.wrapping_sub(Wide::ONE)
        };
        return Ok((Value::new(x.neg, m, a - 81), None));
    }
    if matches!(op, Log::DecimalPlusOne) && a >= 90 && x.m.const_eq(&power((a - x.e) as usize)) {
        // x = 10^a. Its shifted logarithm lies strictly above a,
        // closer than 10^-90. Keep that side even at exact midpoints.
        let m = narrow(word(a as u64))
            .wrapping_mul(power(80))
            .wrapping_add(Wide::ONE);
        return Ok((Value::new(false, m, -80), None));
    }

    let (log, shift, error) = if a < -2 {
        (normalized(x, a), a, word(1 << 20))
    } else if x.e <= 0 {
        // -78 <= e <= 0. Alignment fits 79 decimal digits in U512.
        let one = power(-x.e as usize);
        let m = if x.neg {
            one.wrapping_sub(x.m)
        } else {
            one.wrapping_add(x.m)
        };
        let d = digits(m);
        if let Some(v) = exact(m, x.e, d, op) {
            return Ok((v, None));
        }
        (log_abs(extend(m), d, d - 1 + x.e), 0, word(1 << 53))
    } else if a < 280 {
        // x is a positive integer ending in zero. Adding one cannot
        // change the decade or produce an exact power of either base.
        // Keep the full aligned integer in U1024 through log reduction.
        let n = product(extend(x.m), ten(x.e)).wrapping_add(Int::ONE);
        (log_abs(n, a + 1, a), 0, word(1 << 53))
    } else {
        // 0 < ln(1+x) - ln(x) < 10^-280. Include the displacement
        // in the error allowance without expanding x.
        (log_abs(extend(x.m), digits(x.m), a), 0, word(1 << 53))
    };
    let y = convert(log, op);
    Ok((
        endpoint(y.wrapping_sub(error), shift, x.neg),
        Some(endpoint(y.wrapping_add(error), shift, x.neg)),
    ))
}
