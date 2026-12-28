//! Regularized incomplete gamma for a bounded range of shapes.
//! Evaluate the selected tail directly and complement before rounding.
//! See docs/math/incomplete-gamma.md for the series and integral bounds.

use super::{
    super::{Wide, diagnostic},
    Answer, Bounds, INVALID, Kind, Layout, Math, ONE, Rounding, UNCERTAIN, UNIT, Value, Word,
    div_rem, integer, logarithm, lt, narrow, order, product, shifted, ten, word,
};
use crate::{
    bounded::digits,
    elementary::arith::{extend, power},
};

/// Whole number in the fixed workspace.
const fn natural(k: u64) -> Bounds {
    Bounds::exact(product(ONE, word(k)))
}

/// For x ≤ a+16 the sum is below 10^10. From term 16 on, the
/// geometric majorant for all subsequent terms is at most 272 times
/// the last term. At k ≥ 288 each ratio is at most one half.
const fn series(a: Bounds, x: Bounds) -> Bounds {
    let (mut sum, mut term) = (UNIT, UNIT);
    let mut k = 1;
    while k <= 832 {
        term = term.times(x).ratio(a.plus(natural(k)));
        sum = sum.plus(term);
        if k >= 16 && lt(term.hi, word(100_000)) {
            break;
        }
        k += 1;
    }
    sum.hi = sum.hi.wrapping_add(product(term.hi, word(272)));
    sum
}

/// For x > a+16 use the moment ratio recurrence for the upper tail.
/// Each R_k is in (0,1), so the interval [0,1] at depth 513 is valid
/// independently of convergence. Integer a terminates at k = a−1.
const fn fraction(a: Bounds, x: Bounds) -> Bounds {
    let (n, rem) = div_rem(a.lo, ONE);
    let mut k = if rem.const_is_zero() {
        n.as_limbs()[0] - 1
    } else {
        512
    };
    let mut ratio = Bounds {
        lo: word(0),
        hi: ONE,
    };
    loop {
        let b = x.plus(natural(2 * k + 1)).minus(a);
        let j = natural(k + 1);
        // Denominator ≥ x+k when a < k+1 and ≥ x+2k+1−a otherwise.
        let d = if lt(a.lo, j.lo) {
            b.minus(j.minus(a).times(ratio))
        } else {
            b.plus(a.minus(j).times(ratio))
        };
        if k == 0 {
            return a.ratio(d);
        }
        ratio = natural(k).ratio(d);
        if lt(ONE, ratio.hi) {
            ratio.hi = ONE;
        }
        k -= 1;
    }
}

/// Negative log of x^a exp(−x) / Γ(a+1). Nonnegative because the
/// lower series starts at one and P(a,x) ≤ 1.
const fn attenuation(a: Bounds, x: Word, t: Bounds) -> Bounds {
    let (p, n) = shifted(a);
    let e = order(x);
    let (below, l) = logarithm(Bounds::decimal(x, -e), e);
    if below {
        p.plus(t).plus(a.times(l)).minus(n)
    } else {
        p.plus(t).minus(n.plus(a.times(l)))
    }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// A nonzero tail smaller than half the least positive subnormal
    /// for every destination. Its complement is strictly below one.
    const fn saturated_gamma(self, direct: bool, r: Rounding) -> Answer {
        if direct {
            self.round(&Value::new(false, Wide::ONE, -2_000_000), r)
        } else {
            self.beside(Word::finite(false, 1, 0), false, r)
        }
    }

    /// For a small integer shape n and tiny x, (1−x)Y < P < Y
    /// with Y = x^n/n!. Preserve the side of exact rational boundaries
    /// even if the correction is far beyond the working precision.
    const fn tiny_lower(self, a: Bounds, x: Word, upper: bool, r: Rounding) -> Option<Answer> {
        let e = order(x);
        let p = T::P as i64;
        if e > -p - 5 {
            return None;
        }
        let (whole, rem) = div_rem(a.lo, ONE);
        let n = whole.as_limbs()[0];
        if !rem.const_is_zero() || n > 64 {
            return None;
        }
        // Equivalent inputs must spend the same digit budget on x^n.
        let mut x = x.wide();
        x.strip(p);
        if n as i64 * digits(x.m) > 150 {
            return None;
        }
        if upper {
            return Some(self.beside(Word::finite(false, 1, 0), false, r));
        }
        let mut numerator = power(extend(x.m), n as u32);
        let mut denominator = word(1);
        let mut k = 2;
        while k <= n {
            denominator = product(denominator, word(k));
            k += 1;
        }
        // Align the quotient to p+3 or p+4 significant digits. Both
        // operands fit in 164 digits since n! < 10^90 and c^n < 10^150.
        let shift = p + 3 + digits(narrow(denominator)) - digits(narrow(numerator));
        if shift >= 0 {
            numerator = product(numerator, ten(shift));
        } else {
            denominator = product(denominator, ten(-shift));
        }
        let (mut q, rem) = div_rem(numerator, denominator);
        // The loss is below one quotient unit. If there is a remainder,
        // check it covers the entire loss before using a sticky digit.
        if rem.const_is_zero() {
            q = q.wrapping_sub(word(1));
        } else if lt(rem, Bounds::exact(numerator).shift(e + 1).hi) {
            return None;
        }
        let mut value = Value::new(false, narrow(q), x.e * n as i64 - shift);
        value.tail = true;
        Some(self.round(&value, r))
    }

    /// Finite nonzero input after domain and shape checks.
    const fn gamma_tail(self, a: Bounds, x: Word, upper: bool, r: Rounding) -> Answer {
        if x.magnitude(Word::finite(false, 4_200_000, 0)).is_ge() {
            // Markov on exp(0.9t) gives Q ≤ 10^a exp(−0.9x).
            return self.saturated_gamma(upper, r);
        }
        if let Some(answer) = self.tiny_lower(a, x, upper, r) {
            return answer;
        }
        let t = Bounds::decimal(x, 0);
        let use_q = lt(a.plus(natural(16)).lo, t.lo);
        let direct = upper == use_q;
        let d = attenuation(a, x, t);
        if !lt(d.lo, natural(4_200_000).lo) {
            // Either multiplier is below 10^10.
            return self.saturated_gamma(direct, r);
        }
        if lt(natural(6_000_000).lo, d.hi) || lt(ten(50), d.hi.wrapping_sub(d.lo)) {
            return UNCERTAIN;
        }
        let (m, k) = d.exp();
        if !direct && k >= 100 {
            return self.beside(Word::finite(false, 1, 0), false, r);
        }
        let factor = if use_q { fraction(a, t) } else { series(a, t) };
        let v = factor.ratio(m);
        if direct {
            self.gamma_project(false, v, -k, r)
        } else {
            self.gamma_project(false, UNIT.minus(v.shift(-k)), 0, r)
        }
    }

    /// Require finite positive shape and nonnegative argument. Exact
    /// endpoints are independent of the interior shape budget.
    pub(in crate::interchange) const fn gamma_pq(
        self,
        a: Word,
        x: Word,
        upper: bool,
        r: Rounding,
    ) -> Answer {
        if let Some(n) = diagnostic(a, x) {
            return n;
        }
        if a.neg || !matches!(a.kind, Kind::Finite) || a.coeff.const_is_zero() {
            return INVALID;
        }
        let infinite = matches!(x.kind, Kind::Infinite);
        if !infinite && x.coeff.const_is_zero() {
            return integer(false, upper as u128);
        }
        if x.neg {
            return INVALID;
        }
        if infinite {
            return integer(false, !upper as u128);
        }
        if a.magnitude(Word::finite(false, 1, -16)).is_lt()
            || a.magnitude(Word::finite(false, 256, 0)).is_gt()
        {
            return UNCERTAIN;
        }
        self.gamma_tail(Bounds::decimal(a, 0), x, upper, r)
    }
}
