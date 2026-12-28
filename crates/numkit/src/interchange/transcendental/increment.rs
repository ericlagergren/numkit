//! Single-rounding compound increments from a positive geometric sum.

use super::{
    Answer, INVALID, Int, Kind, Layout, Math, Rounding, Status, UNCERTAIN, Value, Wide, Word,
    div_rem, extend, infinity, integer, lt, narrow, product, quiet, same, ten,
};
use crate::{
    bounded::{digits, greater, mul_digit, power},
    fixed::fused_sum,
    traits::inspect::zeros,
};

/// Each positive endpoint has exactly 150 digits. Products and scaled
/// dividends stay below 10^300, within the 1024-bit workspace.
const WIDTH: i64 = 150;
/// The leading coefficient of a power of ten.
const UNIT: Wide = power(WIDTH as usize - 1);
/// Normalized exact one.
const ONE: Value = Value::new(false, UNIT, 1 - WIDTH);

/// Round a 150-digit integer with an optional remainder. A carry
/// across the next decade still leaves a normalized endpoint.
const fn endpoint(mut m: Wide, e: i64, lost: bool, upper: bool) -> Value {
    if upper && lost {
        m = m.wrapping_add(Wide::ONE);
        if m.const_eq(&power(WIDTH as usize)) {
            return Value::new(false, UNIT, e + 1);
        }
    }
    Value::new(false, m, e)
}

/// Expand a magnitude or round it after the 157-position sum.
const fn normalized(v: Value, upper: bool) -> Value {
    let cut = digits(v.m) - WIDTH;
    if cut < 0 {
        debug_assert!(!v.tail);
        let m = v.m.wrapping_mul(power((-cut) as usize));
        return Value::new(false, m, v.e + cut);
    }
    let (q, lost, _) = v.cut(cut);
    endpoint(q, v.e + cut, lost, upper)
}

/// Divide an integer by a positive scaling factor.
const fn divide(m: Int, d: Int, e: i64, upper: bool) -> Value {
    let (q, r) = div_rem(m, d);
    endpoint(narrow(q), e, !r.const_is_zero(), upper)
}

/// The full product has either 299 or 300 digits.
const fn mul(a: Value, b: Value, upper: bool) -> Value {
    let m = product(extend(a.m), extend(b.m));
    let shift = if lt(m, ten(2 * WIDTH - 1)) {
        WIDTH - 1
    } else {
        WIDTH
    };
    divide(m, ten(shift), a.e + b.e + shift, upper)
}

/// Expand the dividend so that the quotient again has WIDTH digits.
const fn ratio(a: Value, b: Value, upper: bool) -> Value {
    let shift = if greater(b.m, a.m) { WIDTH } else { WIDTH - 1 };
    divide(
        product(extend(a.m), ten(shift)),
        extend(b.m),
        a.e - b.e - shift,
        upper,
    )
}

/// Add one, aligning through the wide fused-sum window.
const fn plus_one(v: Value, upper: bool) -> Value {
    normalized(fused_sum(ONE, v, false), upper)
}

/// For the binary prefix j maintain P = (1+x)^j and S = sum (1+x)^i,
/// 0 <= i < j. Doubling gives (P², S(P+1)). Appending a one bit then
/// gives (PB, SB+1), B = 1+x. All intermediate values are positive.
const fn growth(x: Value, b: Value, k: u32, upper: bool) -> (Value, Value) {
    let base = normalized(b, upper);
    let mut p = base;
    let mut s = ONE;
    let mut bit = 1u32 << k.ilog2();
    while bit > 1 {
        bit >>= 1;
        s = mul(s, plus_one(p, upper), upper);
        p = mul(p, p, upper);
        if k & bit != 0 {
            s = plus_one(mul(s, base, upper), upper);
            p = mul(p, base, upper);
        }
    }
    (p, mul(normalized(x, upper), s, upper))
}

/// Strip only the zeros introduced by normalization. If the ideal
/// exponent is even finer, WIDTH > p already ensures ROUNDED is set.
const fn preferred(mut v: Value, ideal: i64) -> Value {
    if ideal > v.e {
        let z = zeros(v.m) as i64;
        let cut = if z < ideal - v.e { z } else { ideal - v.e };
        v.m = v.cut(cut).0;
        v.e += cut;
    }
    v
}

/// For y=nx sufficiently small and n outside {0,1}, Taylor's theorem
/// gives y < (1+x)^n - 1 < y + 2y². See docs/math/compound.md.
const fn tiny(x: Value, k: u32, neg: bool, p: i64) -> Option<Value> {
    let linear = mul_digit(x.m, k as u64);
    let d = digits(linear);
    let width = if d > p + 2 { d } else { p + 2 };
    let adjusted = x.e + d - 1;
    if adjusted >= -width - 2 {
        return None;
    }
    let pad = width - d;
    let m = linear.wrapping_mul(power(pad as usize));
    Some(Value {
        m: if neg { m.wrapping_sub(Wide::ONE) } else { m },
        neg,
        e: x.e - pad,
        tail: true,
    })
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Round (1+x)^n − 1 without subtracting nearly equal numbers.
    pub(in crate::interchange) const fn compound_m1(self, x: Word, n: i32, r: Rounding) -> Answer {
        match x.kind {
            Kind::Signaling => return quiet(x),
            Kind::Quiet if n != 0 => return quiet(x),
            Kind::Quiet => return integer(false, 0),
            _ => {}
        }
        let unit = x.magnitude(Word::finite(false, 1, 0));
        if x.neg && unit.is_gt() {
            return INVALID;
        }
        if n == 0 {
            return integer(false, 0);
        }
        if matches!(x.kind, Kind::Infinite) {
            return if n > 0 {
                infinity(false, Status::EMPTY)
            } else {
                integer(true, 1)
            };
        }
        if x.neg && unit.is_eq() {
            return if n > 0 {
                integer(true, 1)
            } else {
                infinity(false, Status::DIVISION_BY_ZERO)
            };
        }
        let neg = x.neg ^ (n < 0);
        if x.coeff.const_is_zero() {
            return integer(neg, 0);
        }
        if n == 1 {
            return self.round(&x.wide(), r);
        }

        let k = n.unsigned_abs();
        if let Some(v) = tiny(x.wide(), k, neg, T::P as i64) {
            return self.round(&v, r);
        }
        // For negative n the numerator 1-B^k and denominator B^k
        // have the same preferred exponent, hence an ideal zero.
        let ideal = if n > 0 && x.exp < 0 {
            x.exp * k as i64
        } else {
            0
        };
        let base = fused_sum(ONE, x.wide(), false);
        if !base.tail && base.m.const_eq(&power((digits(base.m) - 1) as usize)) {
            // An exact power of ten can land directly on a destination
            // boundary. Keep the strict side of the final subtraction
            // even when the geometric sum would need millions of digits.
            let p = Value {
                e: ONE.e + base.adjusted() * n as i64,
                ..ONE
            };
            let z = fused_sum(p, Value { neg: true, ..ONE }, false);
            return self.round(&if z.tail { z } else { preferred(z, ideal) }, r);
        }
        let (pl, mut lo) = growth(x.wide(), base, k, false);
        let (ph, mut hi) = growth(x.wide(), base, k, true);
        if n < 0 {
            lo = ratio(lo, ph, false);
            hi = ratio(hi, pl, true);
        }
        lo.neg = neg;
        if lo.e == hi.e && lo.m.const_eq(&hi.m) {
            return self.round(&preferred(lo, ideal), r);
        }

        // A first nonzero remainder introduces strict bounds. Positivity
        // and strict monotonicity in each subsequent argument preserve
        // them. A negative increment is also strictly greater than -1.
        if neg && hi.adjusted() >= 0 {
            hi = ONE;
        }
        hi.neg = neg;
        lo.tail = true;
        hi.m = hi.m.wrapping_sub(Wide::ONE);
        hi.tail = true;
        let (a, flags) = self.round(&lo, r);
        let (b, other) = self.round(&hi, r);
        // Requiring the same floor on both open sides excludes any
        // representable number in the interior, even for nearest modes.
        if same(a, b)
            && flags.0 == other.0
            && flags.contains(Status::INEXACT)
            && same(
                self.round(&lo, Rounding::Floor).0,
                self.round(&hi, Rounding::Floor).0,
            )
        {
            return (a, flags);
        }
        UNCERTAIN
    }
}
