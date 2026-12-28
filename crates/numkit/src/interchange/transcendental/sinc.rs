//! Normalized sinc on decimal words. All intervals use the fine scale
//! (150 places) until the final rounding.

use super::{
    Answer, Bounds, INVALID, Int, Kind, Layout, Math, Rounding, Word, ceil, integer, lt, order,
    product, quiet, quotient, small, word,
};
use crate::{
    bounded::{digits, greater, power},
    elementary::constants::PI_FINE,
    traits::integer::divide,
};

/// Multiply nonnegative fine-scale intervals and round outward.
const fn times(a: Bounds, b: Bounds) -> Bounds {
    Bounds {
        lo: small::mul(a.lo, b.lo),
        hi: ceil(product(a.hi, b.hi), small::one()),
    }
}

/// Bound sin(πd)/(πd) for an exactly represented d in (0, 1/2].
/// Successive terms alternate and contract by (πd)^2/(2n(2n+1)) < 0.42.
/// Even on reaching the step cap, two successive sums bracket the limit.
const fn series(d: Int) -> Bounds {
    let t = Bounds::exact(d).fine_times(PI_FINE);
    let square = times(t, t);
    let mut term = Bounds::exact(small::one());
    let mut sum = term;
    let mut n = 1;
    loop {
        term = times(term, square).divide(word(2 * n * (2 * n + 1)));
        let odd = n & 1 != 0;
        let next = if odd { sum.minus(term) } else { sum.plus(term) };
        if n == 64 || !lt(Int::ONE, term.hi) {
            return if odd {
                Bounds {
                    lo: next.lo,
                    hi: sum.hi,
                }
            } else {
                Bounds {
                    lo: sum.lo,
                    hi: next.hi,
                }
            };
        }
        sum = next;
        n += 1;
    }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Separate the small distance to the nearest integer from the
    /// argument magnitude, preserving relative precision near a zero.
    pub(super) const fn sinc_pi(self, x: Word, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        if matches!(x.kind, Kind::Infinite) {
            return INVALID;
        }
        if x.coeff.const_is_zero() {
            return integer(false, 1);
        }
        if x.exp >= 0 {
            return integer(false, 0);
        }
        let e = order(x);
        if 2 * e + 4 <= -(T::P as i64) {
            // 0 < 1 - sinc(x) < 2x² < 0.02 * 10^-p, below half of
            // the predecessor spacing at one.
            return self.beside(Word::finite(false, 1, 0), false, r);
        }

        // Now x.exp >= -106, so the distance is exact on the fine scale.
        let m = x.wide().m;
        let (neg, d) = if -x.exp > T::P as i64 {
            // |x| < 0.1
            (false, m)
        } else {
            let unit = power((-x.exp) as usize);
            let (k, f) = divide(m, unit);
            if f.const_is_zero() {
                return integer(false, 0);
            }
            let other = unit.wrapping_sub(f);
            let d = if greater(f, other) { other } else { f };
            (k.as_limbs()[0] & 1 != 0, d)
        };

        // |sinc(x)| = sinc(d*10^x.exp) * d/m. Divide significands in
        // [1,10) and retain the exponent separately. Every product
        // has magnitude below 10^302 in the 1024-bit workspace.
        let v = series(small::fixed(d, x.exp));
        let a = small::significand(d);
        let b = small::significand(m);
        let bounds = Bounds {
            lo: quotient(product(v.lo, a), b),
            hi: ceil(product(v.hi, a), b),
        };
        // For rational nonintegers sin(πx) is nonzero algebraic, while
        // πx is transcendental. Any decided result is inexact.
        self.decide(neg, bounds, digits(d) - digits(m) - small::EXTRA, r)
    }
}
