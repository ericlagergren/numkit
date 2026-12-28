//! Standard normal probabilities and density. Keep the exponential scale
//! separate for very small positive tails. See docs/math/normal.md.

use super::{
    Answer, Bounds, Int, Kind, Layout, Math, ONE, PI, Rounding, Status, UNCERTAIN, UNIT, Value,
    Wide, Word, ceil, integer, lt, narrow, order, product, quiet, quotient, same, word,
};

/// Standard normal functions, all nonnegative.
#[derive(Clone, Copy)]
pub(super) enum Normal {
    /// Lower probability.
    Cdf,
    /// Upper probability.
    Sf,
    /// Density.
    Pdf,
}

/// 1/sqrt(2π), also the density at zero.
const PEAK: Bounds = UNIT.ratio(Bounds::constant(PI).plus(Bounds::constant(PI)).sqrt());

/// For a = |x| < 8 the integral from 0 to a is a φ(a) times this series.
/// Term k is (a²)^k / (2k+1)!!. From k = 64 on, the ratio is below 1/2,
/// so one more copy of the last term encloses the entire omitted tail.
const fn series(square: Bounds) -> Bounds {
    let (mut sum, mut term) = (UNIT, UNIT);
    let mut k = 0;
    loop {
        k += 1;
        term = term.times(square).divide(word(2 * k + 1));
        sum = sum.plus(term);
        if k == 320 || (k >= 64 && lt(term.hi, word(1024))) {
            sum.hi = sum.hi.wrapping_add(term.hi);
            return sum;
        }
    }
}

/// For a >= 8 use Laplace's fraction for Φ(-a) / φ(a). Start with
/// a <= D_k <= a + (k+1)/a, then D_{k-1} = a + k/D_k, reversing bounds.
const fn mills(a: Bounds) -> Bounds {
    const SQUARE: Int = product(ONE, ONE);
    let mut k = if lt(a.lo, ONE.wrapping_shl(4)) {
        512
    } else if lt(a.lo, ONE.wrapping_shl(5)) {
        256
    } else {
        128
    };
    let mut d = Bounds {
        lo: a.lo,
        hi: a.hi.wrapping_add(ceil(product(SQUARE, word(k + 1)), a.lo)),
    };
    while k > 0 {
        let numerator = product(SQUARE, word(k));
        d = Bounds {
            lo: a.lo.wrapping_add(quotient(numerator, d.hi)),
            hi: a.hi.wrapping_add(ceil(numerator, d.lo)),
        };
        k -= 1;
    }
    UNIT.ratio(d)
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Accept an inexact result only if the interval lies strictly between
    /// consecutive grid points. The requested mode must also agree at both ends.
    const fn normal_round(self, v: Bounds, e: i64, r: Rounding) -> Answer {
        if v.lo.const_is_zero() || v.hi.bit_len() > 512 {
            return UNCERTAIN;
        }
        let lo = Value::new(false, narrow(v.lo), e - 128);
        let hi = Value::new(false, narrow(v.hi), e - 128);
        let (down, flags) = self.round(&lo, Rounding::Down);
        if !flags.contains(Status::INEXACT) || !same(down, self.round(&hi, Rounding::Down).0) {
            return UNCERTAIN;
        }
        self.agree(lo, hi, r)
    }

    /// Reflect only after NaN propagation. The smaller probability is
    /// computed directly even when the larger probability rounds to one.
    pub(super) const fn normal(self, x: Word, op: Normal, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let pdf = matches!(op, Normal::Pdf);
        let small = x.neg ^ matches!(op, Normal::Sf);
        if matches!(x.kind, Kind::Infinite) {
            return integer(false, (!pdf && !small) as u128);
        }
        let half = Word::finite(false, 5, -1);
        if x.coeff.const_is_zero() {
            return if pdf {
                self.normal_round(PEAK, 0, r)
            } else {
                (half, Status::EMPTY)
            };
        }
        // φ(t) < 1/2, so the displacement is strictly below half an ulp.
        if !pdf && order(x) < -(T::P as i64) {
            return self.beside(half, !small, r);
        }
        // Φ(-a) < φ(a)/a. At 20 this is already below 10^-88.
        if !pdf && !small && x.magnitude(Word::finite(false, 20, 0)).is_ge() {
            return self.beside(Word::finite(false, 1, 0), false, r);
        }
        // φ(3000) is below half the least decimal256 subnormal.
        if x.magnitude(Word::finite(false, 3000, 0)).is_ge() {
            return self.round(&Value::new(false, Wide::ONE, -2_000_000), r);
        }
        let a = Bounds::decimal(x, 0);
        let square = a.times(a);
        let (exp, k) = square.divide(word(2)).exp();
        let density = PEAK.ratio(exp);
        if pdf {
            return self.normal_round(density, -k, r);
        }
        if lt(a.lo, ONE.wrapping_shl(3)) {
            let shift = a.times(series(square)).times(density).shift(-k);
            let center = Bounds::exact(ONE.wrapping_shr(1));
            let v = if small {
                center.minus(shift)
            } else {
                center.plus(shift)
            };
            return self.normal_round(v, 0, r);
        }
        let tail = density.times(mills(a));
        if small {
            self.normal_round(tail, -k, r)
        } else {
            self.normal_round(UNIT.minus(tail.shift(-k)), 0, r)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Bounds, Int, Math, ONE, Rounding, Status, UNIT};
    use crate::{elementary::ten, interchange::kernel::K32};

    #[test]
    fn matching_rounded_results_alone_do_not_prove_inexactness() {
        let f = Math::<K32, _>::NEW;
        for bounds in [UNIT, Bounds::constant(ONE), Bounds::around(ONE, Int::ONE)] {
            let (x, flags) = f.normal_round(bounds, 0, Rounding::HalfEven);
            assert!(matches!(x.kind, crate::Kind::Quiet));
            assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
        }
    }

    #[test]
    fn strict_inexactness_does_not_settle_a_midpoint() {
        // 0.50000005 lies halfway between two decimal32 values.
        let mid = ONE.wrapping_shr(1).wrapping_add(ten(121).wrapping_shr(1));
        let v = Bounds::around(mid, Int::ONE);
        let f = Math::<K32, _>::NEW;
        let (_, flags) = f.normal_round(v, 0, Rounding::HalfEven);
        assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
        let (_, flags) = f.normal_round(v, 0, Rounding::Floor);
        assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
    }
}
