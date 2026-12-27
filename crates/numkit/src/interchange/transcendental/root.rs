//! Real nth roots and their reciprocals. Resolve rational roots first, then
//! enclose exp(±ln|x| / n). See docs/math/roots.md.

use super::{
    Answer, Bounds, INVALID, Kind, Layout, Math, Rounding, Status, Word, elementary, extend,
    infinity, logarithm, order, power::log_abs, quiet, word,
};
use crate::elementary::arith::by_word;

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// The nth root of x, or the reciprocal of the root.
    pub(in crate::interchange) const fn root(
        self,
        x: Word,
        n: u32,
        reciprocal: bool,
        r: Rounding,
    ) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let zero = matches!(x.kind, Kind::Finite) && x.coeff.const_is_zero();
        if n == 0 || (x.neg && !zero && n.is_multiple_of(2)) {
            return INVALID;
        }
        if zero {
            return if reciprocal {
                infinity(x.neg, Status::DIVISION_BY_ZERO)
            } else {
                let e = x.exp.div_euclid(n as i64);
                (Word::finite(x.neg, 0, e), Status::EMPTY)
            };
        }
        if matches!(x.kind, Kind::Infinite) {
            return if reciprocal {
                // One divided by an infinity.
                (Word::finite(x.neg, 0, T::LOW), Status::CLAMPED)
            } else {
                infinity(x.neg, Status::EMPTY)
            };
        }
        if let Some(root) = elementary::rational_root(&x.elementary(), n) {
            if !reciprocal {
                return self.round(&root, r);
            }
            // The first power of a number that fits is always exact.
            if let Some(v) = elementary::integer_power(&root.elementary(), 1, true, x.neg) {
                return self.round(&v, r);
            }
        }

        // Every other root is irrational.
        let e = order(x);
        let below = (e < 0) ^ reciprocal;
        let (_, l) = logarithm(Bounds::decimal(x, -e), e);
        let v = l.divide(word(n as u64));
        if let Some(answer) = self.bounded_power(x.neg, below, v, r) {
            return answer;
        }
        let log = log_abs(extend(x.coeff), x.precision() as i64, e);
        self.refined_power(x.neg, below, by_word(log, n as u64), word(1), r)
    }
}
