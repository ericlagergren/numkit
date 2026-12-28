//! Real rational powers. Resolve rational roots first, then enclose
//! exp(±m ln|x| / n). See docs/math/roots.md.

use super::{
    Answer, Bounds, INVALID, Kind, Layout, Math, Rounding, Status, Value, Wide, Word, elementary,
    extend, infinity, integer, logarithm, order, power::log_abs, product, quiet, word,
};
use crate::{
    bounded::{digits, power},
    cancel,
    elementary::arith::by_word,
};

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Raise x to a signed rational power, including roots and their reciprocals.
    pub(in crate::interchange) const fn pow_ratio(
        self,
        x: Word,
        numerator: i32,
        denominator: u32,
        r: Rounding,
    ) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let zero = matches!(x.kind, Kind::Finite) && x.coeff.const_is_zero();
        if denominator == 0 || (zero && numerator == 0) {
            return INVALID;
        }
        if numerator == 0 {
            return integer(false, 1);
        }
        let reciprocal = numerator < 0;
        let a = numerator.unsigned_abs();
        let (m, n) = if a == 1 {
            (a, denominator)
        } else {
            let g = cancel::word(a as u64, denominator as u64) as u32;
            (a / g, denominator / g)
        };
        if x.neg && !zero && n.is_multiple_of(2) {
            return INVALID;
        }
        let neg = x.neg && !m.is_multiple_of(2);
        // Even the widest word has |exp| < 2^21, and m <= 2^31.
        let preferred = (x.exp * m as i64).div_euclid(n as i64);
        if zero {
            return if reciprocal {
                infinity(neg, Status::DIVISION_BY_ZERO)
            } else {
                self.round(&Value::new(neg, Wide::ZERO, preferred), r)
            };
        }
        if matches!(x.kind, Kind::Infinite) {
            return if reciprocal {
                // One divided by an infinity.
                (Word::finite(neg, 0, T::LOW), Status::CLAMPED)
            } else {
                infinity(neg, Status::EMPTY)
            };
        }
        if let Some(mut root) = elementary::rational_root(&x.elementary(), n) {
            if m == 1 && !reciprocal {
                return self.round(&root, r);
            }
            // Restore the preferred floor(exp*m/n). One extra
            // digit records a cut even if we drop only preferred zeros.
            root.strip(T::P as i64);
            if let Some(mut v) = elementary::integer_power(&root.elementary(), m, reciprocal, neg) {
                if !reciprocal && v.e > preferred {
                    let room = T::P as i64 + 1 - digits(v.m);
                    if room > 0 {
                        let gap = v.e - preferred;
                        let pad = if gap < room { gap } else { room };
                        v.m = v.m.wrapping_mul(power(pad as usize));
                        v.e -= pad;
                    }
                }
                return self.round(&v, r);
            }
        }

        // Since m and n are coprime, an irrational root stays irrational.
        // The remaining rational powers exceed the size of any possible tie.
        let e = order(x);
        let below = (e < 0) ^ reciprocal;
        let (_, l) = logarithm(Bounds::decimal(x, -e), e);
        let factor = word(m as u64);
        let scaled = if m == 1 {
            l
        } else {
            Bounds {
                lo: product(l.lo, factor),
                hi: product(l.hi, factor),
            }
        };
        let v = scaled.divide(word(n as u64));
        if let Some(answer) = self.bounded_power(neg, below, v, r) {
            return answer;
        }
        // |ln(x)| < 2^22, so the scaled product fits in 960+22+31 bits.
        // Division shrinks the log error and adds less than one unit.
        let log = log_abs(extend(x.coeff), x.precision() as i64, e);
        let arg = by_word(product(log, factor), n as u64);
        self.refined_power(neg, below, arg, factor, r)
    }
}
