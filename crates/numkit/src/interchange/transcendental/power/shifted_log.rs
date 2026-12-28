//! Real logarithms of 1+x in the power workspace. See docs/math/stable-logs.md.

use super::{
    Int, Q, TEN, TWO, Value, Wide, by_word, div_rem, endpoint, extend, log_abs, narrow, product,
    ratio, ten, times, word,
};
use crate::{
    ConversionError,
    bounded::{digits, power},
};

/// Exact logarithm of m * 10^e, where e <= 0 and m > 0. Dividing
/// by 5^(-e) removes every factor of five required by a binary power.
const fn exact(m: Wide, e: i64, d: i64, decimal: bool) -> Option<Value> {
    let k = if decimal {
        if !m.const_eq(&power((d - 1) as usize)) {
            return None;
        }
        e + d - 1
    } else {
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

/// A single exact input to destination rounding, or two endpoints.
pub(crate) const fn fixed_log_p1(
    x: Value,
    decimal: bool,
) -> Result<(Value, Option<Value>), ConversionError> {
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

    if decimal && a >= 90 && x.m.const_eq(&power((a - x.e) as usize)) {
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
        if let Some(v) = exact(m, x.e, d, decimal) {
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
    let base = if decimal { TEN } else { TWO };
    let y = ratio(log, Q, base);
    Ok((
        endpoint(y.wrapping_sub(error), shift, x.neg),
        Some(endpoint(y.wrapping_add(error), shift, x.neg)),
    ))
}
