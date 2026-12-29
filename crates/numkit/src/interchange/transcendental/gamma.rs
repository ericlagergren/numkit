//! Signed log-gamma. Enclose positive terms separately so cancellation
//! never wraps the unsigned workspace. See docs/math/log-gamma.md.

mod beta;
mod digamma;
mod incomplete;

use super::{
    Answer, Bounds, INVALID, Int, Kind, Layout, Math, ONE, PI, Rounding, Status, UNCERTAIN, UNIT,
    Value, Wide, Word, div_rem, infinity, integer, logarithm, lt, narrow, order, product, quiet,
    same, ten, word,
};
use crate::elementary::{
    STIRLING,
    constants::{EULER, ZETA3},
};

/// Whole number in the fixed workspace.
const fn natural(k: u64) -> Bounds {
    Bounds::exact(product(ONE, word(k)))
}

/// One half at the working scale.
const HALF: Bounds = Bounds::exact(ONE.wrapping_shr(1));
/// An interval containing only zero.
const ZERO: Bounds = Bounds::exact(Int::ZERO);
/// The circle constant at the working scale.
const CIRCLE: Bounds = Bounds::constant(PI);
/// The constant term in Stirling’s expansion.
const BASE: Bounds = CIRCLE.plus(CIRCLE).ln().divide(word(2));

/// The Stirling correction at z >= 256, given 1/z. The series alternates.
/// For the digamma series multiply coefficient k by 2k−1 and use
/// the even powers. In both cases term 30 is in (−10^-111, 0).
const fn correction(inverse: Bounds, derivative: bool) -> Bounds {
    let square = inverse.times(inverse);
    let mut c = ZERO;
    let mut terms = STIRLING;
    while let [rest @ .., (n, d)] = terms {
        let n = word(*n as u64).wrapping_add(word((*n >> 64) as u64).wrapping_shl(64));
        let n = if derivative {
            product(n, word(2 * terms.len() as u64 - 1))
        } else {
            n
        };
        let coefficient = Bounds::exact(product(ONE, n)).divide(word(*d));
        c = coefficient.minus(c.times(square));
        terms = rest;
    }
    let mut result = c.times(if derivative { square } else { inverse });
    result.lo = result.lo.saturating_sub(ten(17));
    result
}

/// Split ln Γ(1+a) as positive minus negative terms for 0 < a ≤ 256.
/// Keep the product of the recurrence factors in normalized decades.
const fn shifted(a: Bounds) -> (Bounds, Bounds) {
    let mut z = UNIT.plus(a);
    let mut p = UNIT;
    let mut e = 0;
    while lt(z.lo, ONE.wrapping_shl(8)) {
        p = p.times(z);
        if !lt(p.lo, ten(136)) {
            p = p.shift(-8);
            e += 8;
        }
        z = z.plus(UNIT);
    }
    while !lt(p.lo, ten(129)) {
        p = p.shift(-1);
        e += 1;
    }
    let l = logarithm(z.shift(-2), 2).1;
    let leading = z.minus(HALF).times(l);
    (
        leading.plus(BASE).plus(correction(UNIT.ratio(z), false)),
        z.plus(logarithm(p, e).1),
    )
}

/// Enclose sin(πf)/(πf) at 0 ≤ f ≤ 1/2. Sum the normalized
/// series to avoid cancellation near integer poles. Successive ratios
/// never exceed π²/24. The even partial sum ends above the exact value.
const fn sinc(f: Bounds) -> Bounds {
    let t = f.times(CIRCLE);
    let square = t.times(t);
    let (mut sum, mut term) = (UNIT, UNIT);
    let mut k = 1;
    while k <= 64 {
        term = term.times(square).divide(word(2 * k * (2 * k + 1)));
        sum = if k & 1 == 0 {
            sum.plus(term)
        } else {
            sum.minus(term)
        };
        k += 1;
    }
    sum.lo = sum.lo.saturating_sub(term.hi);
    if lt(ONE, sum.hi) {
        sum.hi = ONE;
    }
    sum
}

/// Negative logarithm of the normalized sine for reflection.
const fn log_sinc(f: Bounds) -> Bounds {
    UNIT.ratio(sinc(f)).ln()
}

/// Exact reduction at a noninteger a ≥ 0.1 with negative exponent.
/// Return the sign of Γ(−a), the sign bit of cot(πa) and the distance
/// to the nearest integer. At a half integer the cotangent is zero.
const fn reduce(a: Bounds) -> Option<(i8, bool, Int)> {
    let (whole, rem) = div_rem(a.lo, ONE);
    if rem.const_is_zero() {
        return None;
    }
    let sign = if whole.as_limbs()[0] & 1 == 0 { -1 } else { 1 };
    let neg = lt(HALF.lo, rem);
    Some((sign, neg, if neg { ONE.wrapping_sub(rem) } else { rem }))
}

/// Return -ln(|sin πx|/π) and the sign of Γ(x) for a negative x.
/// Noninteger words with |x| >= 0.1 have at most 70 fractional digits.
const fn reflection(x: Word, e: i64, log: Bounds) -> Option<(Bounds, i8)> {
    if x.exp >= 0 {
        return None;
    }
    let a = Bounds::decimal(x, 0);
    if e < -1 {
        return Some((log.plus(log_sinc(a)), -1));
    }
    let Some((sign, _, f)) = reduce(a) else {
        return None;
    };
    let (m, k) = normalize(f);
    Some((logarithm(m, k).1.plus(log_sinc(Bounds::exact(f))), sign))
}

/// Normalize a nonzero exact fraction at the working scale.
const fn normalize(mut m: Int) -> (Bounds, i64) {
    debug_assert!(!m.const_is_zero());
    let mut e = 0;
    while lt(m, ONE) {
        m = product(m, word(10));
        e -= 1;
    }
    (Bounds::exact(m), e)
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// A nonzero tail smaller than half the least positive subnormal
    /// for every destination. Its complement is strictly below one.
    const fn saturated_tail(self, direct: bool, r: Rounding) -> Answer {
        if direct {
            self.round(&Value::new(false, Wide::ONE, -2_000_000), r)
        } else {
            self.beside(Word::finite(false, 1, 0), false, r)
        }
    }

    /// Common factor exp(−d) for the incomplete gamma and beta tails.
    /// Each multiplier is positive and bounded by 2^64. The error
    /// variant carries a final answer when the series can be skipped.
    const fn decay(self, d: Bounds, direct: bool, r: Rounding) -> Result<(Bounds, i64), Answer> {
        if !lt(d.lo, natural(4_200_000).lo) {
            // The multiplier is at most 2^64.
            return Err(self.saturated_tail(direct, r));
        }
        if lt(natural(6_000_000).lo, d.hi) || lt(ten(50), d.hi.wrapping_sub(d.lo)) {
            return Err(UNCERTAIN);
        }
        let (m, k) = d.exp();
        if !direct && k >= 100 {
            return Err(self.beside(Word::finite(false, 1, 0), false, r));
        }
        Ok((m, k))
    }

    /// Round the direct probability v × 10^-k or its complement.
    const fn probability(self, v: Bounds, k: i64, direct: bool, r: Rounding) -> Answer {
        if direct {
            self.gamma_project(false, v, -k, r)
        } else {
            self.gamma_project(false, UNIT.minus(v.shift(-k)), 0, r)
        }
    }

    /// Demand a strict open rounding cell before raising inexact. The
    /// logarithm can have either sign for either sign of gamma.
    const fn gamma_project(self, neg: bool, v: Bounds, e: i64, r: Rounding) -> Answer {
        if v.lo.const_is_zero() || v.hi.bit_len() > 512 {
            return UNCERTAIN;
        }
        let lo = Value::new(neg, narrow(v.lo), e - 128);
        let hi = Value::new(neg, narrow(v.hi), e - 128);
        let (down, flags) = self.round(&lo, Rounding::Down);
        if !flags.contains(Status::INEXACT) || !same(down, self.round(&hi, Rounding::Down).0) {
            return UNCERTAIN;
        }
        self.agree(lo, hi, r)
    }

    /// Factor out h before enclosing ln Γ(k+h) near k = 1 or 2. Through
    /// h² in the quotient, the remaining magnitude is at most
    /// 2|h|³/(1−|h|) < 10^-89. These inputs are exact at the common scale.
    const fn near_zero(self, a: Int, r: Rounding) -> Option<Answer> {
        let two = lt(ONE.wrapping_add(HALF.lo), a);
        let k = if two { ONE.wrapping_shl(1) } else { ONE };
        let below = lt(a, k);
        let h = if below {
            k.wrapping_sub(a)
        } else {
            a.wrapping_sub(k)
        };
        if h.const_is_zero() {
            return Some(integer(false, 0));
        }
        if lt(ten(98), h) {
            return None;
        }
        let u = Bounds::exact(h);
        let gamma = Bounds::constant(EULER);
        let delta = if two { UNIT } else { ZERO };
        let q = CIRCLE
            .times(CIRCLE)
            .divide(word(6))
            .minus(delta)
            .times(u)
            .divide(word(2));
        let c = Bounds::constant(ZETA3)
            .minus(delta)
            .times(u.times(u))
            .divide(word(3));
        let v = if two {
            UNIT.minus(gamma).minus(c)
        } else {
            gamma.plus(c)
        };
        let neg = below == two;
        let mut v = if neg { v.minus(q) } else { v.plus(q) };
        v.lo = v.lo.saturating_sub(ten(39));
        v.hi = v.hi.wrapping_add(ten(39));
        let (m, e) = normalize(h);
        Some(self.gamma_project(neg, m.times(v), e, r))
    }

    /// For large inputs, divide the whole formula by 10^e. The two
    /// leading factors are x−1/2 for Γ(x) and |x|+1/2 for Γ(1+|x|).
    const fn log_magnitude(self, x: Word, r: Rounding) -> (Answer, i8) {
        let e = order(x);
        let m = Bounds::decimal(x, -e);
        let (below, l) = logarithm(m, e);
        let (extra, sign) = if x.neg {
            let Some(pair) = reflection(x, e, l) else {
                return (INVALID, 0);
            };
            pair
        } else {
            (ZERO, 1)
        };
        let (pos, neg, scale) = if x.magnitude(Word::finite(false, 256, 0)).is_ge() {
            let t = UNIT.shift(-e);
            let half = t.divide(word(2));
            let c = BASE.plus(correction(t.ratio(m), false)).times(t);
            if x.neg {
                (m.plus(extra.times(t)), m.plus(half).times(l).plus(c), e)
            } else {
                (m.minus(half).times(l).plus(c), m, e)
            }
        } else {
            let a = Bounds::decimal(x, 0);
            if !x.neg
                && matches!(e, -1 | 0)
                && let Some(answer) = self.near_zero(a.lo, r)
            {
                return (answer, 1);
            }
            let (p, n) = shifted(a);
            if x.neg {
                (n.plus(extra), p, 0)
            } else if below {
                (p.plus(l), n, 0)
            } else {
                (p, n.plus(l), 0)
            }
        };
        let answer = if lt(neg.hi, pos.lo) {
            self.gamma_project(false, pos.minus(neg), scale, r)
        } else if lt(pos.hi, neg.lo) {
            self.gamma_project(true, neg.minus(pos), scale, r)
        } else {
            UNCERTAIN
        };
        (answer, sign)
    }

    /// Special values and the independent sign of Γ(x).
    pub(in crate::interchange) const fn log_gamma(self, x: Word, r: Rounding) -> (Answer, i8) {
        match x.kind {
            Kind::Quiet | Kind::Signaling => (quiet(x), 0),
            Kind::Infinite if x.neg => (INVALID, 0),
            Kind::Infinite => (infinity(false, Status::EMPTY), 1),
            Kind::Finite if x.coeff.const_is_zero() => (
                infinity(false, Status::DIVISION_BY_ZERO),
                if x.neg { -1 } else { 1 },
            ),
            Kind::Finite => {
                let (answer, sign) = self.log_magnitude(x, r);
                (
                    answer,
                    if matches!(answer.0.kind, Kind::Quiet) {
                        0
                    } else {
                        sign
                    },
                )
            }
        }
    }
}
