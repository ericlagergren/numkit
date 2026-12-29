//! Regularized incomplete beta on a bounded pair of shapes.
//! The evaluation point is always the first operand. See docs/math/beta.md.

use super::{
    Answer, Bounds, INVALID, Int, Kind, Layout, Math, ONE, Rounding, Status, UNCERTAIN, UNIT,
    Value, Word, div_rem, integer, logarithm, lt, narrow, natural, normalize, order, product,
    quiet, shifted, ten, word,
};
use crate::elementary::arith::{extend, isqrt, power};

/// Exact nonnegative shape, possibly fractional. The caller enforces
/// the bounds 10^-16 ≤ a ≤ 64, so this fits at working precision.
const fn shape(a: Word) -> Option<Bounds> {
    if a.magnitude(Word::finite(false, 1, -16)).is_lt()
        || a.magnitude(Word::finite(false, 64, 0)).is_gt()
    {
        None
    } else {
        Some(Bounds::decimal(a, 0))
    }
}

/// Normalize a ratio between one and 1 + 64·10^16.
const fn log_ratio(mut m: Bounds) -> Bounds {
    let mut e = 0;
    while !lt(m.lo, ten(129)) {
        m = m.shift(-1);
        e += 1;
    }
    logarithm(m, e).1
}

/// Negative log of t^u (1−t)^v / (u B(u,v)). The direct series
/// starts at one, so the logarithm of the prefactor is nonpositive.
const fn attenuation(u: Bounds, v: Bounds, t: Bounds, log_t: Bounds) -> Bounds {
    let (a, b) = shifted(u);
    let (c, d) = shifted(v);
    let (e, f) = shifted(u.plus(v));
    let positive = a
        .plus(c)
        .plus(f)
        .plus(log_ratio(u.plus(v).ratio(v)))
        .plus(u.times(log_t))
        .plus(v.times(UNIT.ratio(UNIT.minus(t)).ln()));
    positive.minus(b.plus(d).plus(e))
}

/// Positive hypergeometric series at 0 < t ≤ 1/2. Once k ≥ 126
/// every following ratio is below 3/4, so the remaining sum is at
/// most three times the final term. The complete sum is at most 2^64.
const fn series(u: Bounds, v: Bounds, t: Bounds) -> Bounds {
    let (mut term, mut sum) = (UNIT, UNIT);
    let total = u.plus(v);
    let mut k = 0;
    while k < 1536 {
        term = term
            .times(t)
            .times(total.plus(natural(k)))
            .ratio(u.plus(natural(k + 1)));
        sum = sum.plus(term);
        k += 1;
        if k >= 126 && lt(term.hi, word(100_000)) {
            break;
        }
    }
    sum.hi = sum.hi.wrapping_add(product(term.hi, word(3)));
    sum
}

/// Exact binomial sum over (a+b−1) trials. The numerator and every
/// intermediate are bounded by the denominator 10^(n·s). Remove
/// trailing zeros before rounding to match the probability quantum.
const fn binomial(x: Word, a: Bounds, b: Bounds, upper: bool) -> Option<Value> {
    let (a, ar) = div_rem(a.lo, ONE);
    let (b, br) = div_rem(b.lo, ONE);
    if !ar.const_is_zero() || !br.const_is_zero() {
        return None;
    }
    let a = a.as_limbs()[0] as u32;
    let n = a + b.as_limbs()[0] as u32 - 1;
    if n > 64 {
        return None;
    }
    let mut s = -x.exp;
    let mut m = extend(x.coeff);
    while s > 0 {
        let (q, r) = div_rem(m, word(10));
        if !r.const_is_zero() {
            break;
        }
        m = q;
        s -= 1;
    }
    let scale = s * n as i64;
    // The requested tail may be just x^n or (1−x)^n. Keep its
    // denominator as an exponent even when 10^(n·s) would not fit.
    let sum = if (a == n && !upper) || (a == 1 && upper && s <= 300) {
        let base = if upper { ten(s).wrapping_sub(m) } else { m };
        if scale > 300 && !lt(base, ten(300 / n as i64)) {
            return None;
        }
        power(base, n)
    } else if scale <= 300 {
        binomial_sum(a, n, m, ten(s).wrapping_sub(m), upper)
    } else {
        return None;
    };
    Some(probability_value(sum, scale))
}

/// Sum of integer weights in the requested tail at a common denominator.
const fn binomial_sum(a: u32, n: u32, m: Int, rest: Int, upper: bool) -> Int {
    let mut choose = 1_u128;
    let mut sum = Int::ZERO;
    let mut j = 0;
    while j <= n {
        if (j < a) == upper {
            let term = product(power(m, j), power(rest, n - j));
            sum = sum.wrapping_add(product(term, word(choose as u64)));
        }
        // choose(64,j) < 2^64. The product fits in 70 bits.
        choose = choose * (n - j) as u128 / (j + 1) as u128;
        j += 1;
    }
    sum
}

/// Strip trailing zeros and keep a guard and sticky remainder.
const fn probability_value(mut sum: Int, mut scale: i64) -> Value {
    while scale > 0 {
        let (q, r) = div_rem(sum, word(10));
        if !r.const_is_zero() {
            break;
        }
        sum = q;
        scale -= 1;
    }
    let mut tail = false;
    // Keep at least 76 digits whenever any digits are discarded.
    while !lt(sum, ten(150)) {
        let (q, r) = div_rem(sum, ten(75));
        tail |= !r.const_is_zero();
        sum = q;
        scale -= 75;
    }
    Value {
        tail,
        ..Value::new(false, narrow(sum), -scale)
    }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Round a terminating probability m·10^-s or its complement.
    /// If s > 150 the coefficient has at most 70 digits (or 36 in
    /// a direct square root). The complement lies just below one.
    const fn exact_beta(self, m: Int, s: i64, complement: bool, r: Rounding) -> Answer {
        let m = if complement {
            if s > 150 {
                return self.beside(Word::finite(false, 1, 0), false, r);
            }
            ten(s).wrapping_sub(m)
        } else {
            m
        };
        self.round(&Value::new(false, narrow(m), -s), r)
    }

    /// Square-root laws. Test the radicand before any rounding.
    const fn square_beta(self, x: Word, flip: bool, upper: bool, r: Rounding) -> Option<Answer> {
        let s = -x.exp;
        let mut m = extend(x.coeff);
        if flip {
            if s > 300 {
                return None;
            }
            m = ten(s).wrapping_sub(m);
        }
        if s & 1 == 1 {
            m = product(m, word(10));
        }
        let root = isqrt(m);
        if !product(root, root).const_eq(&m) {
            return None;
        }
        Some(self.exact_beta(root, (s + 1) / 2, upper != flip, r))
    }

    /// Interior t and shape limits have already been checked.
    const fn beta_tail(self, x: Word, a: Bounds, b: Bounds, upper: bool, r: Rounding) -> Answer {
        if let Some(value) = binomial(x, a, b, upper) {
            return self.round(&value, r);
        }
        let flip = x.magnitude(Word::finite(false, 5, -1)).is_gt();
        let t = Bounds::decimal(x, 0);
        let (u, v, t, m, e) = if flip {
            let t = UNIT.minus(t);
            let (m, e) = normalize(t.lo);
            (b, a, t, m, e)
        } else {
            let e = order(x);
            (a, b, t, Bounds::decimal(x, -e), e)
        };
        let direct = upper == flip;
        let d = attenuation(u, v, t, logarithm(m, e).1);
        let (m, k) = match self.decay(d, direct, r) {
            Ok(pair) => pair,
            Err(answer) => return answer,
        };
        self.probability(series(u, v, t).ratio(m), k, direct, r)
    }

    /// Endpoints, exact identities and bounded interior evaluation.
    pub(in crate::interchange) const fn beta_probability(
        self,
        x: Word,
        a: Word,
        b: Word,
        upper: bool,
        r: Rounding,
    ) -> Answer {
        match (x.kind, a.kind, b.kind) {
            (Kind::Signaling, _, _) => return quiet(x),
            (_, Kind::Signaling, _) => return quiet(a),
            (_, _, Kind::Signaling) => return quiet(b),
            (Kind::Quiet, _, _) => return quiet(x),
            (_, Kind::Quiet, _) => return quiet(a),
            (_, _, Kind::Quiet) => return quiet(b),
            (Kind::Finite, Kind::Finite, Kind::Finite) => (),
            _ => return INVALID,
        }
        if a.neg || b.neg || a.coeff.const_is_zero() || b.coeff.const_is_zero() {
            return INVALID;
        }
        let one = Word::finite(false, 1, 0);
        let half = Word::finite(false, 5, -1);
        if x.coeff.const_is_zero() {
            return integer(false, upper as u128);
        }
        if x.neg || x.magnitude(one).is_gt() {
            return INVALID;
        }
        if x.magnitude(one).is_eq() {
            return integer(false, !upper as u128);
        }
        let a_one = a.magnitude(one).is_eq();
        let b_one = b.magnitude(one).is_eq();
        if a_one && b_one {
            return self.exact_beta(extend(x.coeff), -x.exp, upper, r);
        }
        if a.magnitude(b).is_eq() && x.magnitude(half).is_eq() {
            return (half, Status::EMPTY);
        }
        let flip = a_one && b.magnitude(half).is_eq();
        if (flip || (b_one && a.magnitude(half).is_eq()))
            && let Some(answer) = self.square_beta(x, flip, upper, r)
        {
            return answer;
        }
        let (Some(a), Some(b)) = (shape(a), shape(b)) else {
            return UNCERTAIN;
        };
        self.beta_tail(x, a, b, upper, r)
    }
}
