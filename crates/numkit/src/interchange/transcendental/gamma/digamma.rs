//! The logarithmic derivative ψ(x) = Γ′(x)/Γ(x) on interchange words.
//! Bound the smooth ψ(1+|x|) separately from any near-pole term.

use super::{
    Answer, Bounds, CIRCLE, EULER, HALF, INVALID, Kind, Layout, Math, ONE, Rounding, Status,
    UNCERTAIN, UNIT, Value, Word, ZERO, correction, div_rem, infinity, logarithm, lt, narrow,
    normalize, order, quiet, reduce, sinc, ten, word,
};

/// Enclose ψ(1+|x|) as a difference. At |x| >= 256 expand at |x|
/// and include the recurrence 1/|x| in the leading term. Otherwise
/// raise 1+|x| first, subtracting the reciprocals along the way.
const fn regular(x: Word, m: Bounds, e: i64) -> (Bounds, Bounds) {
    if x.magnitude(Word::finite(false, 256, 0)).is_ge() {
        let inv = UNIT.shift(-e).ratio(m);
        return (
            logarithm(m, e).1.plus(inv.divide(word(2))),
            correction(inv, true),
        );
    }
    let mut z = UNIT.plus(Bounds::decimal(x, 0));
    let mut sum = ZERO;
    while lt(z.lo, ONE.wrapping_shl(8)) {
        sum = sum.plus(UNIT.ratio(z));
        z = z.plus(UNIT);
    }
    let inv = UNIT.ratio(z);
    (
        logarithm(z.shift(-2), 2).1,
        sum.plus(inv.divide(word(2))).plus(correction(inv, true)),
    )
}

/// Return sign, magnitude and scale of π cot(π|x|). For the distance
/// f = m·10^k to the nearest integer, evaluate cos(πf)/(m sinc(πf))
/// and carry 10^-k separately. Use the complementary distance for cosine.
const fn cotangent(x: Word, m: Bounds, e: i64) -> Option<(bool, Bounds, i64)> {
    if x.exp >= 0 {
        return None;
    }
    let a = Bounds::decimal(x, 0);
    let (neg, f, m, k) = if e < -1 {
        (false, a, m, e)
    } else {
        let Some((_, neg, f)) = reduce(a) else {
            return None;
        };
        let (m, k) = normalize(f);
        (neg, Bounds::exact(f), m, k)
    };
    let d = HALF.minus(f);
    let cosine = CIRCLE.times(d).times(sinc(d));
    Some((neg, cosine.ratio(m.times(sinc(f))), k))
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// ψ(x) = −1/x + ψ(1+x). For |x| < 10^-74, the second term
    /// is negative with magnitude within 3|x| of Euler's constant.
    const fn tiny_psi(self, x: Word, m: Bounds, e: i64, r: Rounding) -> Answer {
        if e <= -150 {
            // 1/m = 10^d/c with c < 10^70. Its distance to the 72-place
            // grid is either zero or greater than 10^-142. The scaled
            // correction is below 10^-150. Only exact grid contacts
            // can change cell, always in the numerically lower direction.
            let (mut q, rem) = div_rem(ten(200), m.lo);
            if x.neg && rem.const_is_zero() {
                q = q.wrapping_sub(word(1));
            }
            let mut v = Value::new(!x.neg, narrow(q), -e - 72);
            v.tail = true;
            return self.round(&v, r);
        }
        // Evaluate the scaled reciprocal on a finer 150-place grid.
        // 10^278 fits in 1024 bits, the quotient fits in 512.
        let inv = UNIT.shift(22).ratio(m);
        let error = Bounds::decimal(x, 0).hi;
        let error = error.wrapping_add(error.wrapping_shl(1));
        let shift = Bounds {
            lo: EULER.wrapping_sub(error),
            hi: EULER.wrapping_add(error).wrapping_add(word(1)),
        }
        .shift(e + 22);
        let value = if x.neg {
            inv.minus(shift)
        } else {
            inv.plus(shift)
        };
        self.gamma_project(!x.neg, value, -e - 22, r)
    }

    /// Subtract 1/x on the positive axis. Reflection adds π cot(π|x|)
    /// on the negative axis. Resolve the sign before rounding.
    const fn finite_psi(self, x: Word, r: Rounding) -> Answer {
        let e = order(x);
        let m = Bounds::decimal(x, -e);
        if e <= -75 {
            return self.tiny_psi(x, m, e, r);
        }
        let (neg, term, k) = if x.neg {
            let Some(t) = cotangent(x, m, e) else {
                return INVALID;
            };
            t
        } else if e < 0 {
            (true, UNIT.ratio(m), e)
        } else {
            (true, UNIT.shift(-e).ratio(m), 0)
        };
        let (p, n) = regular(x, m, e);
        let (p, n) = if neg {
            (p.shift(k), n.shift(k).plus(term))
        } else {
            (p.shift(k).plus(term), n.shift(k))
        };
        if lt(n.hi, p.lo) {
            self.gamma_project(false, p.minus(n), -k, r)
        } else if lt(p.hi, n.lo) {
            self.gamma_project(true, n.minus(p), -k, r)
        } else {
            UNCERTAIN
        }
    }

    /// Special values and real poles of the digamma function.
    pub(in crate::interchange) const fn digamma(self, x: Word, r: Rounding) -> Answer {
        match x.kind {
            Kind::Quiet | Kind::Signaling => quiet(x),
            Kind::Infinite if x.neg => INVALID,
            Kind::Infinite => infinity(false, Status::EMPTY),
            Kind::Finite if x.coeff.const_is_zero() => infinity(!x.neg, Status::DIVISION_BY_ZERO),
            Kind::Finite => self.finite_psi(x, r),
        }
    }
}
