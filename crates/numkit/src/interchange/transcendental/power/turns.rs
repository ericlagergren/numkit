//! Half-turns on signed fixed and runtime scales. See docs/math/fixed-turns.md.

use super::{
    Int, Q, Value, Wide, by_word, div_rem, endpoint, extend, lt, narrow, product, ratio, ten,
    times, word,
};
use crate::{
    ConversionError,
    bounded::power,
    elementary::{Trig, constants::PI_FINE},
};

/// Existing 150-place floor of π, truncated again to the binary grid.
const CIRCLE: Int = ratio(PI_FINE, Q, ten(150));

/// Split |x| = n/2 + d. Retain n mod 4, signed d with |d| <= 1/4
/// and a flag for the exact quarters. Break midpoint ties toward zero.
const fn reduce(mut x: Value) -> (u8, Value, bool) {
    if x.e >= 0 {
        let odd = x.e == 0 && x.m.as_limbs()[0] & 1 != 0;
        return (
            if odd { 2 } else { 0 },
            Value::new(false, Wide::ZERO, 0),
            false,
        );
    }
    if x.adjusted() < -1 {
        x.neg = false;
        return (0, x, false);
    }
    // At most 77 places. The exact residue times five has <= 78 digits.
    let unit = ten(-x.e);
    let (n, r) = div_rem(extend(x.m).wrapping_shl(1), unit);
    let twice = r.wrapping_shl(1);
    let back = lt(unit, twice);
    let distance = if back { unit.wrapping_sub(r) } else { r };
    let m = narrow(product(distance, word(5)));
    let quadrant = ((n.as_limbs()[0] as u8 & 3) + back as u8) & 3;
    (
        quadrant,
        Value::new(back, m, x.e - 1),
        twice.const_eq(&unit),
    )
}

/// Same signed axes as the interchange words. A pole has no finite image.
const fn axis(neg: bool, q: u8, op: Trig) -> Result<(Value, Option<Value>), ConversionError> {
    let half = q & 1 != 0;
    let (sign, unit) = match op {
        Trig::Sin => (neg ^ (q == 3), half),
        Trig::Cos => (q == 2, !half),
        Trig::Tan if half => return Err(ConversionError::DivisionByZero),
        Trig::Tan => (neg ^ (q == 2), false),
    };
    let m = if unit { Wide::ONE } else { Wide::ZERO };
    Ok((Value::new(sign, m, 0), None))
}

/// π |x| / 10^a with a = adjusted(x), including at i32::MAX scale.
const fn normalized(x: Value, a: i64) -> Int {
    ratio(CIRCLE, extend(x.m), ten(a - x.e))
}

/// sin(t) / 10^a or sin(t) / t, and cos(t) for t = π |d|.
const fn series(d: Value, a: i64, sinc: bool) -> (Int, Int) {
    let p = normalized(d, a);
    // p < 32 and 32 Q < 10^291.
    let t = if a <= -291 {
        Int::ZERO
    } else {
        div_rem(p, ten(-a)).0
    };
    let square = times(t, t);
    let first = if sinc { Q } else { p };
    let (mut s, mut c) = (first, Q);
    let (mut odd, mut even) = (first, Q);
    let mut k = 2;
    while !odd.const_is_zero() || !even.const_is_zero() {
        odd = by_word(times(odd, square), k * (k + 1));
        even = by_word(times(even, square), k * (k - 1));
        if k & 2 != 0 {
            s = s.wrapping_sub(odd);
            c = c.wrapping_sub(even);
        } else {
            s = s.wrapping_add(odd);
            c = c.wrapping_add(even);
        }
        k += 2;
    }
    (s, c)
}

/// Return one sufficient rounding input or the two enclosing endpoints.
pub(crate) const fn fixed_turn(
    x: Value,
    op: Trig,
) -> Result<(Value, Option<Value>), ConversionError> {
    if x.exact_zero() && !matches!(op, Trig::Cos) {
        return Ok((x, None));
    }
    let (q, d, quarter) = reduce(x);
    if d.exact_zero() {
        return axis(x.neg, q, op);
    }
    let swap = q & 1 != 0;
    let (cosine, neg) = match op {
        Trig::Sin => (swap, x.neg ^ (q >= 2) ^ (!swap && d.neg)),
        Trig::Cos => (!swap, matches!(q, 1 | 2) ^ (swap && d.neg)),
        Trig::Tan => (false, x.neg ^ swap ^ d.neg),
    };
    if quarter && matches!(op, Trig::Tan) {
        return Ok((Value::new(neg, Wide::ONE, 0), None));
    }
    let a = d.adjusted();
    if cosine && a <= -43 {
        // Strictly below unit magnitude by less than 5 * 10^-84.
        let m = power(80).wrapping_sub(Wide::ONE);
        return Ok((Value::new(neg, m, -80), None));
    }
    let (s, c) = series(d, a, false);
    let (m, e) = match op {
        Trig::Tan if swap => (ratio(c, Q, s), -a),
        Trig::Tan => (ratio(s, Q, c), a),
        _ if cosine => (c, 0),
        _ => (s, a),
    };
    // Both quotient denominators exceed 0.7 on this normalized grid.
    let error = Int::ONE.wrapping_shl(492);
    Ok((
        endpoint(m.wrapping_sub(error), e, neg),
        Some(endpoint(m.wrapping_add(error), e, neg)),
    ))
}

/// Normalized sinc is even. Reduce |x| and keep the numerator and
/// denominator scales separate, especially near a nonzero integer.
pub(crate) const fn fixed_sinc(x: Value) -> (Value, Option<Value>) {
    if x.exact_zero() {
        return (Value::new(false, Wide::ONE, 0), None);
    }
    let b = x.adjusted();
    if b <= -43 {
        // 0 < 1 - sinc(x) < 2 x². Keep the strict side of one.
        let m = power(80).wrapping_sub(Wide::ONE);
        return (Value::new(false, m, -80), None);
    }
    let (q, d, _) = reduce(x);
    if d.exact_zero() && q & 1 == 0 {
        return (Value::new(false, Wide::ZERO, 0), None);
    }
    let general = Int::ONE.wrapping_shl(492);
    let (m, e, neg, error) = if q & 1 != 0 {
        let c = if d.exact_zero() {
            Q
        } else {
            series(d, d.adjusted(), false).1
        };
        (ratio(c, Q, normalized(x, b)), -b, q == 3, general)
    } else {
        // |sinc(x)| = sinc(d) |d/x|. Start the series at exactly one,
        // so the uncertainty in π affects only the quadratic and
        // higher terms. The ratio of decimal mantissas is exact.
        let a = d.adjusted();
        let s = series(d, a, true).0;
        let num = product(extend(d.m), ten(b - x.e));
        let den = product(extend(x.m), ten(a - d.e));
        let error = if a <= -33 {
            Int::ONE.wrapping_shl(300)
        } else {
            general
        };
        (ratio(s, num, den), a - b, (q == 2) ^ d.neg, error)
    };
    (
        endpoint(m.wrapping_sub(error), e, neg),
        Some(endpoint(m.wrapping_add(error), e, neg)),
    )
}
