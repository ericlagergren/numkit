//! Growth over an integral number of periods. Form 1 + x exactly, resolve
//! short powers, then enclose exp(n ln(1 + x)). See docs/math/compound.md.

use super::{
    Answer, Bounds, INVALID, Int, Kind, Layout, Math, Rounding, Status, Value, Word, elementary,
    extend, infinity, integer, logarithm, lt, narrow, order, power::log_abs, product, quiet, ten,
    word,
};
use crate::bounded;

/// Above this order the second workspace cannot tell 1 + x from x.
const LARGE: i64 = 280;

/// The exact sum of one and an operand between −1 and 10^(LARGE + 1).
struct Sum {
    /// Coefficient at the lesser of the two exponents.
    m: Int,
    /// Its number of digits.
    digits: i64,
    /// Its exponent.
    e: i64,
}

impl Sum {
    /// The operand must have an exponent of at least −282.
    const fn new(x: Word) -> Self {
        let (shift, e) = if x.exp > 0 { (x.exp, 0) } else { (0, x.exp) };
        let (a, one) = (product(extend(x.coeff), ten(shift)), ten(-e));
        let m = if x.neg {
            one.wrapping_sub(a)
        } else {
            one.wrapping_add(a)
        };
        let mut digits = if order(x) > 0 { order(x) } else { 0 } - e + 2;
        while lt(m, ten(digits - 1)) {
            digits -= 1;
        }
        Self { m, digits, e }
    }

    /// The sum if it fits an exact intermediate.
    const fn value(&self) -> Option<Value> {
        if self.digits > 154 {
            return None;
        }
        Some(Value::new(false, narrow(self.m), self.e))
    }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Round (1 + x)^n once.
    pub(in crate::interchange) const fn compound(self, x: Word, n: i32, r: Rounding) -> Answer {
        let one = Word::finite(false, 1, 0);
        match x.kind {
            Kind::Signaling => return quiet(x),
            Kind::Quiet if n != 0 => return quiet(x),
            Kind::Quiet => return (one, Status::EMPTY),
            _ => {}
        }
        let unit = x.magnitude(one);
        if x.neg && unit.is_gt() {
            return INVALID;
        }
        let infinite = matches!(x.kind, Kind::Infinite);
        if n == 0 || (!infinite && x.coeff.const_is_zero()) {
            return (one, Status::EMPTY);
        }
        if infinite {
            return if n > 0 {
                infinity(false, Status::EMPTY)
            } else {
                integer(false, 0)
            };
        }
        if x.neg && unit.is_eq() {
            return if n > 0 {
                integer(false, 0)
            } else {
                infinity(false, Status::DIVISION_BY_ZERO)
            };
        }

        let (k, e) = (n.unsigned_abs(), order(x));
        let below = x.neg ^ (n < 0);
        // |nx| < 10^places. The power differs from one by less than 2|nx|.
        let places = e + k.ilog10() as i64 + 2;
        if places <= -(T::P as i64 + 1) {
            return self.beside(one, !below, r);
        }
        // From here on x is at least 10^-82, with at most 151 places.
        let sum = if e <= LARGE { Some(Sum::new(x)) } else { None };
        if let Some(sum) = &sum
            && let Some(v) = sum.value()
            && let Some(v) = elementary::integer_power(&v.elementary(), k, n < 0, false)
        {
            return self.round(&v, r);
        }
        if e > 90
            && let Some(v) = self.nudged(x, k, n < 0)
        {
            return self.agree(v, v, r);
        }

        // Neither a representable number nor a midpoint.
        let (m, order) = match &sum {
            Some(s) => (Bounds::exact(s.m).shift(129 - s.digits), s.digits - 1 + s.e),
            None => {
                let m = Bounds::decimal(x, -e);
                // The omitted one is far below a unit.
                (Bounds::around(m.lo, Int::ONE), e)
            }
        };
        let (_, l) = logarithm(m, order);
        let v = Bounds {
            lo: product(l.lo, word(k as u64)),
            hi: product(l.hi, word(k as u64)),
        };
        if let Some(answer) = self.bounded_power(false, below, v, r) {
            return answer;
        }
        let log = match &sum {
            Some(s) => log_abs(s.m, s.digits, order),
            None => log_abs(extend(x.coeff), x.precision() as i64, e),
        };
        let arg = product(log, word(k as u64));
        self.refined_power(false, below, arg, ten(k.ilog10() as i64 + 1), r)
    }

    /// For x beyond 10^90, a number just beside a short exact x^±k. The
    /// ratio of the powers differs from one by less than 2k/x, which has to
    /// be below one unit of the exact coefficient.
    #[expect(clippy::indexing_slicing, reason = "no layout has over 70 digits")]
    const fn nudged(self, x: Word, k: u32, invert: bool) -> Option<Value> {
        let Some(mut v) = elementary::integer_power(&x.elementary(), k, invert, false) else {
            return None;
        };
        if v.tail {
            return None;
        }
        let digits = bounded::digits(v.m);
        let pad = T::P as i64 + 3 - digits;
        let pad = if pad > 0 { pad } else { 0 };
        if order(x) <= digits + pad + 12 {
            return None;
        }
        v.m = v.m.wrapping_mul(bounded::POWERS[pad as usize]);
        v.e -= pad;
        if invert {
            v.m = v.m.wrapping_sub(super::Wide::ONE);
        }
        v.tail = true;
        Some(v)
    }
}
