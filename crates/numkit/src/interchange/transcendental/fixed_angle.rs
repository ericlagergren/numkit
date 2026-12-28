//! Inverse angles for signed fixed and runtime decimals. See docs/math/fixed-arcs.md.

use super::{
    Int, Trig, Value, Wide, extend, isqrt, lt, narrow, product, quotient, small, ten, word,
};
use crate::{
    ConversionError,
    bounded::{digits, power},
    elementary::{
        arith::{by_word, div_rem},
        constants::PI_FINE,
    },
};

/// Use the existing decimal grid with 150 fractional places throughout.
const UNIT: Int = small::one();

/// Downward grid value of π/2.
const HALF_PI: Int = PI_FINE.wrapping_shr(1);

/// atan2(y, x) in the first quadrant. Both inputs are at most one,
/// with the larger above 0.7. Reduce the slope by eight half-angles.
const fn angle(y: Int, x: Int) -> Int {
    let swap = lt(x, y);
    let (a, b) = if swap { (x, y) } else { (y, x) };
    let mut t = quotient(product(a, UNIT), b);
    let mut i = 0;
    while i < 8 {
        let root = isqrt(product(UNIT, UNIT).wrapping_add(product(t, t)));
        t = quotient(product(t, UNIT), UNIT.wrapping_add(root));
        i += 1;
    }
    let mut result = t;
    let square = small::mul(t, t);
    let mut k = 3;
    while !t.const_is_zero() {
        t = small::mul(t, square);
        let term = by_word(t, k);
        result = if k & 2 != 0 {
            result.wrapping_sub(term)
        } else {
            result.wrapping_add(term)
        };
        k += 2;
    }
    let result = result.wrapping_shl(8);
    if swap {
        HALF_PI.wrapping_sub(result)
    } else {
        result
    }
}

/// Endpoints on the fine grid, optionally with a separate leading scale.
const fn endpoints(m: Int, a: i64, neg: bool) -> (Value, Option<Value>) {
    let error = word(1 << 20);
    let e = a - small::PLACES;
    (
        Value::new(neg, narrow(m.wrapping_sub(error)), e),
        Some(Value::new(neg, narrow(m.wrapping_add(error)), e)),
    )
}

/// For 0 < |x| < 10^-42 the cubic correction is below every fitting
/// quantum. In half-turns keep the leading scale through division by π.
const fn tiny(x: Value, a: i64, sine: bool, turns: bool) -> (Value, Option<Value>) {
    if !turns {
        let m = x.m.wrapping_mul(power((81 - (a - x.e)) as usize));
        let m = if sine {
            m.wrapping_add(Wide::ONE)
        } else {
            m.wrapping_sub(Wide::ONE)
        };
        return (Value::new(x.neg, m, a - 81), None);
    }
    let t = small::fixed(x.m, x.e);
    let square = small::mul(t, t);
    let factor = if sine {
        UNIT.wrapping_add(by_word(square, 6))
    } else {
        UNIT.wrapping_sub(by_word(square, 3))
    };
    let m = quotient(product(small::significand(x.m), factor), PI_FINE);
    endpoints(m, a, x.neg)
}

/// Exact angle in units of π or exact zero in radians.
const fn exact(neg: bool, m: u64, e: i64) -> (Value, Option<Value>) {
    (Value::new(neg, narrow(word(m)), e), None)
}

/// Return a rounding witness just inside or outside magnitude 1/2.
const fn beside_half(neg: bool, above: bool) -> (Value, Option<Value>) {
    let half = power(80).wrapping_shr(1);
    let m = if above {
        half.wrapping_add(Wide::ONE)
    } else {
        half.wrapping_sub(Wide::ONE)
    };
    (Value::new(neg, m, -80), None)
}

/// Positive argument of atan, or the magnitude of the right triangle
/// angle for asin and acos. Avoid squares of large operands.
const fn radians(x: Value, a: i64, op: Trig) -> Int {
    if matches!(op, Trig::Tan) {
        if a >= 0 {
            // Here e >= -76. A remote positive exponent gives
            // a reciprocal below a single unit of the grid.
            let inverse = if x.e > small::PLACES {
                Int::ZERO
            } else {
                quotient(ten(small::PLACES - x.e), extend(x.m))
            };
            return angle(UNIT, inverse);
        }
        return angle(small::fixed(x.m, x.e), UNIT);
    }

    let t = small::fixed(x.m, x.e);
    let other = isqrt(product(UNIT.wrapping_sub(t), UNIT.wrapping_add(t)));
    if matches!(op, Trig::Sin) {
        angle(t, other)
    } else {
        let v = angle(other, t);
        if x.neg { PI_FINE.wrapping_sub(v) } else { v }
    }
}

/// Real inverse sine, cosine or tangent, optionally divided by π.
pub(crate) const fn fixed_inverse_angle(
    x: Value,
    op: Trig,
    turns: bool,
) -> Result<(Value, Option<Value>), ConversionError> {
    let cosine = matches!(op, Trig::Cos);
    let tangent = matches!(op, Trig::Tan);
    if x.exact_zero() {
        return Ok(if !cosine {
            (x, None)
        } else if turns {
            exact(false, 5, -1)
        } else {
            endpoints(HALF_PI, 0, false)
        });
    }
    let a = x.adjusted();
    let one = a == 0 && x.m.const_eq(&power(-x.e as usize));
    if !tangent && a >= 0 && !one {
        return Err(ConversionError::NonFinite);
    }
    if one && cosine && !x.neg {
        return Ok(exact(false, 0, 0));
    }
    if one && turns {
        return Ok(match op {
            Trig::Sin => exact(x.neg, 5, -1),
            Trig::Cos => exact(false, 1, 0),
            Trig::Tan => exact(x.neg, 25, -2),
        });
    }
    if !cosine && a <= -43 {
        return Ok(tiny(x, a, !tangent, turns));
    }
    if turns && cosine && a <= -84 {
        return Ok(beside_half(false, x.neg));
    }
    if turns && tangent && a >= 84 {
        return Ok(beside_half(x.neg, false));
    }
    let v = radians(x, a, op);
    let m = if turns {
        quotient(product(v, UNIT), PI_FINE)
    } else {
        v
    };
    Ok(endpoints(m, 0, !cosine && x.neg))
}

/// Transfer a positive value on the 165-place grid. All relevant
/// boundaries are already present at 78 places, so keep 100 and sticky.
const fn transfer(m: Int, d: i64, neg: bool) -> Value {
    let (q, rem) = div_rem(m, ten(65));
    Value {
        neg,
        m: narrow(q),
        e: d - 100,
        tail: !rem.const_is_zero(),
    }
}

/// Tiny atan2 in radians. Preserve rational distances to decimal
/// midpoints through the cubic correction, even for two 77-digit inputs.
const fn tiny_radians(y: Value, x: Value, d: i64) -> (Value, Option<Value>) {
    // q is the ratio of the two decimal significands. The power
    // exponent is in [89, 241] and the dividend is below 10^242.
    let places = 165 + digits(x.m) - digits(y.m);
    let (q, rem) = div_rem(product(extend(y.m), ten(places)), extend(x.m));
    if rem.const_is_zero() && div_rem(q, ten(87)).1.const_is_zero() {
        // On the grid, move strictly below. The displacement of the
        // true magnitude is < 10^-83 in units of 10^d.
        return (transfer(q.wrapping_sub(Int::ONE), d, y.neg), None);
    }
    if d <= -84 {
        // Every distinct boundary is farther away than 10^-155.
        return (transfer(q, d, y.neg), None);
    }
    // At -83 <= d <= -43, q^3 * 10^(165+2d)/3 costs < 1 unit
    // to approximate from the leading 90 places before truncation.
    let u = quotient(q, ten(75));
    let cube = product(product(u, u), u);
    let correction = by_word(quotient(cube, ten(105 - 2 * d)), 3);
    let m = q.wrapping_sub(correction);
    (
        transfer(m.wrapping_sub(word(4)), d, y.neg),
        Some(transfer(m.wrapping_add(word(4)), d, y.neg)),
    )
}

/// Form the ratio of significands on the ordinary grid and retain the
/// scale of atan(t)/π when the angle is close to zero.
const fn tiny_turns(y: Value, x: Value, d: i64) -> (Value, Option<Value>) {
    let q = quotient(
        product(small::significand(y.m), UNIT),
        small::significand(x.m),
    );
    let t = shrink(q, -d);
    let factor = UNIT.wrapping_sub(by_word(small::mul(t, t), 3));
    endpoints(quotient(product(q, factor), PI_FINE), d, y.neg)
}

/// A ratio of significands is below ten, so 151 places suffice to
/// truncate it to zero on this grid.
const fn shrink(v: Int, gap: i64) -> Int {
    if gap > small::PLACES {
        Int::ZERO
    } else {
        quotient(v, ten(gap))
    }
}

/// Polar angle of nonzero coordinates. Scale the longer leg to one.
const fn polar_radians(y: Int, x: Int, d: i64, reflect: bool) -> Int {
    let swap = d > 0 || d == 0 && lt(x, y);
    let (a, b) = if swap { (x, y) } else { (y, x) };
    let slope = shrink(quotient(product(a, UNIT), b), d.abs());
    let first = if swap {
        angle(UNIT, slope)
    } else {
        angle(slope, UNIT)
    };
    if reflect {
        PI_FINE.wrapping_sub(first)
    } else {
        first
    }
}

/// Signed principal argument atan2(y, x), optionally in half-turns.
pub(crate) const fn fixed_polar(y: Value, x: Value, turns: bool) -> (Value, Option<Value>) {
    if y.exact_zero() {
        return if !x.neg {
            exact(y.neg, 0, 0)
        } else if turns {
            exact(y.neg, 1, 0)
        } else {
            endpoints(PI_FINE, 0, y.neg)
        };
    }
    if x.exact_zero() {
        return if turns {
            exact(y.neg, 5, -1)
        } else {
            endpoints(HALF_PI, 0, y.neg)
        };
    }
    let d = y.adjusted() - x.adjusted();
    if !x.neg && d <= -43 {
        return if turns {
            tiny_turns(y, x, d)
        } else {
            tiny_radians(y, x, d)
        };
    }
    if turns && d >= 84 {
        return beside_half(y.neg, x.neg);
    }
    if turns && d <= -84 {
        return (
            Value::new(y.neg, power(80).wrapping_sub(Wide::ONE), -80),
            None,
        );
    }
    let a = small::significand(y.m);
    let b = small::significand(x.m);
    if turns && d == 0 && a.const_eq(&b) {
        return exact(y.neg, if x.neg { 75 } else { 25 }, -2);
    }
    let v = polar_radians(a, b, d, x.neg);
    let m = if turns {
        quotient(product(v, UNIT), PI_FINE)
    } else {
        v
    };
    endpoints(m, 0, y.neg)
}
