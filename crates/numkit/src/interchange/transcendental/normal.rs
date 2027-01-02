//! Standard normal and error functions. Keep the exponential scale
//! separate for very small positive tails. See docs/math/normal.md.

use super::{
    Answer, Bounds, Int, Kind, Layout, Math, ONE, PI, Rounding, Status, UNCERTAIN, UNIT, Value,
    Wide, Word, ceil, integer, lt, narrow, order, product, quiet, quotient, same, word,
};

mod inverse;
pub(super) use inverse::Quantile;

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

/// Directed scale between the normal distribution and the error functions.
const ROOT_TWO: Bounds = UNIT.plus(UNIT).sqrt();

/// Return the density as a mantissa and a divisor exponent k, so that
/// the value is the mantissa times 10^(-k).
const fn density(square: Bounds) -> (Bounds, i64) {
    let (exp, k) = square.divide(word(2)).exp();
    (PEAK.ratio(exp), k)
}

/// For 0 <= a <= 8 the integral from 0 to a is a φ(a) times this series.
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

/// For positive a use Laplace's fraction for Φ(-a) / φ(a). Start with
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
    const fn gaussian_round(self, neg: bool, v: Bounds, e: i64, r: Rounding) -> Answer {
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
                self.gaussian_round(false, PEAK, 0, r)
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
        let (density, k) = density(square);
        if pdf {
            return self.gaussian_round(false, density, -k, r);
        }
        if lt(a.lo, ONE.wrapping_shl(3)) {
            let shift = a.times(series(square)).times(density).shift(-k);
            let center = Bounds::exact(ONE.wrapping_shr(1));
            let v = if small {
                center.minus(shift)
            } else {
                center.plus(shift)
            };
            return self.gaussian_round(false, v, 0, r);
        }
        let tail = density.times(mills(a));
        if small {
            self.gaussian_round(false, tail, -k, r)
        } else {
            self.gaussian_round(false, UNIT.minus(tail.shift(-k)), 0, r)
        }
    }

    /// Error functions use the normal distribution at √2 times the input.
    pub(super) const fn error_function(self, x: Word, complement: bool, r: Rounding) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let neg = !complement && x.neg;
        if matches!(x.kind, Kind::Infinite) {
            return integer(neg, if complement { 2 * x.neg as u128 } else { 1 });
        }
        if x.coeff.const_is_zero() {
            return if complement {
                integer(false, 1)
            } else {
                (x, Status::EMPTY)
            };
        }
        let direct = complement && !x.neg;
        let adj = order(x);
        // 0 < erf(|x|) < 2|x|, strictly below half either spacing at 1.
        if complement && adj < -(T::P as i64) - 1 {
            return self.beside(Word::finite(false, 1, 0), x.neg, r);
        }
        // Beyond 15 the positive erfc tail is below exp(-225). Beyond
        // 2200 even that direct tail lies below half the least subnormal.
        if !direct && x.magnitude(Word::finite(false, 15, 0)).is_ge() {
            return self.beside(
                Word::finite(neg, if complement { 2 } else { 1 }, 0),
                false,
                r,
            );
        }
        if x.magnitude(Word::finite(false, 2200, 0)).is_ge() {
            return self.round(&Value::new(false, Wide::ONE, -2_000_000), r);
        }

        // Keep the linear factor normalized even for a subnormal x.
        // Only the square and higher corrections need the small argument.
        let e = if adj < 0 { adj } else { 0 };
        let scaled = Bounds::decimal(x, -e).times(ROOT_TWO);
        let a = scaled.shift(e);
        let square = a.times(a);
        let (phi, k) = density(square);
        let twice = phi.plus(phi);
        if !lt(ONE.wrapping_shl(3), a.hi) {
            let shift = scaled.times(series(square)).times(twice);
            if !complement {
                return self.gaussian_round(neg, shift, e - k, r);
            }
            let shift = shift.shift(e - k);
            let v = if x.neg {
                UNIT.plus(shift)
            } else {
                UNIT.minus(shift)
            };
            return self.gaussian_round(false, v, 0, r);
        }
        let tail = twice.times(mills(a));
        if direct {
            self.gaussian_round(false, tail, -k, r)
        } else {
            let limit = if complement { UNIT.plus(UNIT) } else { UNIT };
            self.gaussian_round(neg, limit.minus(tail.shift(-k)), 0, r)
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
            let (x, flags) = f.gaussian_round(false, bounds, 0, Rounding::HalfEven);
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
        let (_, flags) = f.gaussian_round(false, v, 0, Rounding::HalfEven);
        assert_eq!(flags, Status::INSUFFICIENT_STORAGE);
        let (_, flags) = f.gaussian_round(false, v, 0, Rounding::Floor);
        assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
    }
}
