//! Tangent and inverse trigonometric functions in half turns.
//! Resolve every rational angle first. All other angles are irrational,
//! or multiples of a sixth, which repeat in decimal. See docs/math/half-turn.md
//! for the bounds.

use super::{
    Answer, Bounds, Even, INVALID, Inverse, Kind, Layout, Math, Op, Rounding, Status, UNIT, Word,
    angle, diagnostic, fine, fine_square, order, quiet, quotient, small, ten, word,
};
use crate::elementary::constants::{ONE, PI, PI_FINE};

/// One right angle at the workspace scale.
const HALF: Bounds = Bounds::exact(ONE.wrapping_shr(1));

/// An exact multiple of a quarter, reduced to at most two digits.
const fn quarters(neg: bool, n: u8) -> Answer {
    let (m, e) = match n {
        0 | 4 => (n as u128 / 4, 0),
        2 => (5, -1),
        _ => (n as u128 * 25, -2),
    };
    (Word::finite(neg, m, e), Status::EMPTY)
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Round tan(πx) for |x| < 10^-16 on the fine scale.
    pub(super) const fn tiny_tan_pi(self, x: Word, r: Rounding) -> Answer {
        // The square errs by far less than one unit of the common bound.
        let t = small::mul(small::fixed(x.wide().m, x.exp), PI_FINE);
        let v = fine(x, Even::Tan.at(small::mul(t, t))).fine_times(PI_FINE);
        self.decide(x.neg, v, order(x) - small::EXTRA, r)
    }

    /// Inverse sine, cosine or tangent divided by π.
    pub(super) const fn inverse_turns(self, x: Word, op: Inverse, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let tangent = matches!(op, Inverse::Atan);
        let cosine = matches!(op, Inverse::Acos);
        if matches!(x.kind, Kind::Infinite) {
            return if tangent { quarters(x.neg, 2) } else { INVALID };
        }
        if x.coeff.const_is_zero() {
            return if cosine {
                quarters(false, 2)
            } else {
                (x, Status::EMPTY)
            };
        }
        let cmp = x.magnitude(Word::finite(false, 1, 0));
        if cmp.is_eq() {
            return match op {
                Inverse::Atan => quarters(x.neg, 1),
                Inverse::Acos => quarters(false, if x.neg { 4 } else { 0 }),
                _ => quarters(x.neg, 2),
            };
        }
        if cmp.is_gt() && !tangent {
            return INVALID;
        }
        if let Some(answer) = self.attempt(Op::InverseTurns(op, x.arg()), r) {
            return answer;
        }
        self.inverse_turns_interval(x, op, r)
    }

    /// Enclose the angle of a nonzero operand other than ±1 in the domain.
    pub(super) const fn inverse_turns_interval(self, x: Word, op: Inverse, r: Rounding) -> Answer {
        let e = order(x);
        let far = T::P as i64 + 2;
        let half = Word::finite(x.neg && !matches!(op, Inverse::Acos), 5, -1);
        if matches!(op, Inverse::Acos) {
            if e < -far {
                // The distance |x|/π from ½ is below 0.4 × 10^-(P+2).
                return self.beside(half, x.neg, r);
            }
        } else if e < -16 {
            let f = if matches!(op, Inverse::Asin) {
                Even::Asin
            } else {
                Even::Atan
            };
            let v = fine(x, f.at(fine_square(x))).fine_ratio(PI_FINE);
            return self.decide(x.neg, v, e - small::EXTRA, r);
        } else if e > far {
            // Only the tangent gets here, within 1/(π|x|) of ±½.
            return self.beside(half, false, r);
        }
        if !matches!(op, Inverse::Atan)
            && let Some((_, d)) = small::near_one(x.wide().m, x.exp)
        {
            // acos|x| has the relative precision of the fine scale.
            let (v, k) = Self::unit_angle(d, x.exp, Inverse::Acos);
            let v = v.fine_ratio(PI_FINE);
            let k = k - small::EXTRA;
            return if !matches!(op, Inverse::Acos) {
                self.decide(x.neg, HALF.minus(v.shift(k)), 0, r)
            } else if x.neg {
                self.decide(false, UNIT.minus(v.shift(k)), 0, r)
            } else {
                self.decide(false, v, k, r)
            };
        }
        let k = if e > 0 { e } else { 0 };
        let a = Bounds::decimal(x, -k);
        let b = if matches!(op, Inverse::Atan) {
            UNIT.shift(-k)
        } else {
            UNIT.minus(a.times(a)).sqrt()
        };
        let pi = Bounds::constant(PI);
        if matches!(op, Inverse::Acos) {
            let v = angle(b, a).ratio(pi);
            return self.decide(false, if x.neg { UNIT.minus(v) } else { v }, 0, r);
        }
        self.decide(x.neg, angle(a, b).ratio(pi), 0, r)
    }

    /// Polar angle of (x, y) divided by π. The sign is always that of y.
    pub(in crate::interchange) const fn polar_turns(self, y: Word, x: Word, r: Rounding) -> Answer {
        if let Some(answer) = diagnostic(y, x) {
            return answer;
        }
        let (yi, xi) = (
            matches!(y.kind, Kind::Infinite),
            matches!(x.kind, Kind::Infinite),
        );
        let (yz, xz) = (
            !yi && y.coeff.const_is_zero(),
            !xi && x.coeff.const_is_zero(),
        );
        if yz || (xi && !yi) {
            return quarters(y.neg, if x.neg { 4 } else { 0 });
        }
        if xz || (yi && !xi) {
            return quarters(y.neg, 2);
        }
        if y.magnitude(x).is_eq() {
            return quarters(y.neg, if x.neg { 3 } else { 1 });
        }
        if let Some(answer) = self.attempt(Op::PolarTurns(y.arg(), x.arg()), r) {
            return answer;
        }
        self.polar_turns_interval(y, x, r)
    }

    /// Enclose the angle for finite nonzero operands of different magnitude.
    pub(super) const fn polar_turns_interval(self, y: Word, x: Word, r: Rounding) -> Answer {
        let (ey, ex) = (order(y), order(x));
        let gap = ey - ex;
        let far = T::P as i64 + 2;
        // The smaller magnitude is below 10^-(P+2) times the larger one.
        if gap > far {
            return self.beside(Word::finite(y.neg, 5, -1), x.neg, r);
        }
        if gap < -far && x.neg {
            return self.beside(Word::finite(y.neg, 1, 0), false, r);
        }
        if gap < -17 && !x.neg {
            // The quotient of the significands lies in (0.1, 10). Truncation
            // costs one unit before the factor atan(t)/t.
            let m = quotient(
                super::product(small::significand(y.wide().m), small::one()),
                small::significand(x.wide().m),
            );
            let t = if gap < -200 {
                super::Int::ZERO
            } else {
                quotient(m, ten(-gap))
            };
            let v = small::mul(m, Even::Atan.at(small::mul(t, t)));
            let v = Bounds::around(v, word(10 * small::ERROR + 2)).fine_ratio(PI_FINE);
            return self.decide(y.neg, v, gap - small::EXTRA, r);
        }
        let k = if gap > 0 { ey } else { ex };
        let v = angle(Bounds::decimal(y, -k), Bounds::decimal(x, -k)).ratio(Bounds::constant(PI));
        self.decide(y.neg, if x.neg { UNIT.minus(v) } else { v }, 0, r)
    }
}
