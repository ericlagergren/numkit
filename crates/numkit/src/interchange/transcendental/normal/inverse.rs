//! Bracket Gaussian quantiles using the directed forward kernels.
//! Candidate accuracy and convergence do not enter the certificate.

use super::{
    super::{INVALID, infinity, logarithm},
    Answer, Bounds, Int, Kind, Layout, Math, ONE, PEAK, ROOT_TWO, Rounding, Status, UNCERTAIN,
    UNIT, Word, density, integer, lt, mills, order, product, quiet, series, word,
};
use crate::elementary::{kernel::some, ten};

/// Inverse functions with different domains and orientations.
#[derive(Clone, Copy)]
pub(in crate::interchange::transcendental) enum Quantile {
    /// Standard normal quantile.
    Normal,
    /// Inverse Gaussian error function.
    Erf,
    /// Inverse complementary error function.
    Erfc,
}

/// Solve an increasing equation on the positive normal axis.
struct Target {
    /// Normalized center distance or negative logarithm of the direct tail.
    value: Bounds,
    /// Separate exponent of a small center distance, zero in the tail.
    scale: i64,
    /// Use −ln(2Φ(−a)) in the tail, otherwise use 2Φ(a)−1.
    tail: bool,
    /// Sign to restore after verification.
    neg: bool,
}

impl Target {
    /// The input is strictly interior and distinct from the center.
    const fn reduce(x: Word, op: Quantile) -> Self {
        let normal = matches!(op, Quantile::Normal);
        let erf = matches!(op, Quantile::Erf);
        // Double a normal probability first to give the same center (1)
        // and upper endpoint (2) as erfc. Tiny inputs need no subtraction.
        let e = order(x);
        let mut scale = if e < -1 { e } else { 0 };
        let mut q = Bounds::decimal(x, -scale).lo;
        if normal {
            q = q.wrapping_shl(1);
        }
        let (tail, neg) = if scale != 0 {
            (!erf, x.neg || normal)
        } else {
            let reflected = lt(ONE, q);
            if reflected {
                q = ONE.wrapping_shl(1).wrapping_sub(q);
            }
            let far = lt(ONE.wrapping_shr(1), q);
            if far {
                q = ONE.wrapping_sub(q);
            }
            (far == erf, if erf { x.neg } else { reflected ^ normal })
        };
        // The exact subtractions above use at most 70 places. Any tiny
        // input already has a separate exponent and a mantissa in [1,20).
        debug_assert!(!q.const_is_zero());
        while lt(q, ONE) {
            q = product(q, word(10));
            scale -= 1;
        }
        let q = Bounds::exact(q);
        let (value, scale) = if tail {
            (logarithm(q, scale).1, 0)
        } else {
            (q, scale)
        };
        Self {
            value,
            scale,
            tail,
            neg,
        }
    }

    /// Return an enclosure for the increasing function and an approximation
    /// to its inverse derivative. Guard even a poor trial before arithmetic.
    const fn evaluate(&self, z: Int) -> Option<(Bounds, Int)> {
        let maximum = if self.tail { 3000 } else { 16 };
        if lt(z, ONE.wrapping_shr(2)) || lt(product(ONE, word(maximum)), z) {
            return None;
        }
        let scaled = Bounds::exact(z);
        let a = scaled.shift(self.scale);
        let square = a.times(a);
        let (phi, k) = density(square);
        let twice = phi.plus(phi);
        let (mut q, mut e, slope) = if lt(a.lo, ONE.wrapping_shl(3)) {
            // In the center both argument and output are scaled by 10^scale.
            let p = twice.shift(-k);
            let d = scaled.times(series(square)).times(p);
            if !self.tail {
                return Some((d, UNIT.ratio(p).lo));
            }
            let q = UNIT.minus(d);
            (q, 0, q.ratio(p).lo)
        } else {
            // 2Φ(−a) = 2φ(a) M(a), with inverse log derivative M(a).
            let m = mills(a);
            (twice.times(m), -k, m.lo)
        };
        // Normalize the positive mantissa for the directed logarithm.
        // Require 1 <= mantissa <= 100 and a negative decade.
        if lt(q.lo, ten(108)) {
            return None;
        }
        while lt(q.lo, ONE) {
            q = q.shift(1);
            e -= 1;
        }
        if e >= 0 || lt(product(ONE, word(100)), q.hi) {
            return None;
        }
        Some((logarithm(q, e).1, slope))
    }

    /// Verify strict opposite inequalities using two fresh forward bounds.
    const fn verify(&self, candidate: Int) -> Option<Bounds> {
        let bracket = Bounds::around(candidate, ten(38)); // ±10^-90
        let left = some!(self.evaluate(bracket.lo)).0;
        let right = some!(self.evaluate(bracket.hi)).0;
        if lt(left.hi, self.value.lo) && lt(self.value.hi, right.lo) {
            Some(bracket)
        } else {
            None
        }
    }

    /// Newton steps only suggest a center for verification. The tail seed
    /// comes from the exponential part of the probability.
    const fn solve(&self) -> Option<Bounds> {
        let mut z = if self.tail {
            self.value.plus(self.value).sqrt().lo
        } else {
            self.value.ratio(PEAK.plus(PEAK)).lo
        };
        let mut i = 0;
        while i < 12 {
            let (f, slope) = some!(self.evaluate(z));
            let up = lt(f.lo, self.value.lo);
            let distance = if up {
                self.value.lo.wrapping_sub(f.lo)
            } else {
                f.lo.wrapping_sub(self.value.lo)
            };
            let step = Bounds::exact(distance).times(Bounds::exact(slope)).lo;
            if lt(step, ten(32)) {
                break;
            }
            z = if up {
                z.wrapping_add(step)
            } else {
                z.saturating_sub(step)
            };
            i += 1;
        }
        self.verify(z)
    }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Check poles, invalid inputs and exact centers before inversion.
    pub(in crate::interchange::transcendental) const fn quantile(
        self,
        x: Word,
        op: Quantile,
        r: Rounding,
    ) -> Answer {
        if matches!(x.kind, Kind::Quiet | Kind::Signaling) {
            return quiet(x);
        }
        let normal = matches!(op, Quantile::Normal);
        let erf = matches!(op, Quantile::Erf);
        if matches!(x.kind, Kind::Infinite) {
            return INVALID;
        }
        if x.coeff.const_is_zero() {
            return if erf {
                (x, Status::EMPTY)
            } else {
                infinity(normal, Status::DIVISION_BY_ZERO)
            };
        }
        let end = if matches!(op, Quantile::Erfc) { 2 } else { 1 };
        let side = x.magnitude(Word::finite(false, end, 0));
        if side.is_gt() || (!erf && x.neg) {
            return INVALID;
        }
        if side.is_eq() {
            return infinity(if erf { x.neg } else { !normal }, Status::DIVISION_BY_ZERO);
        }
        let center = if normal {
            Word::finite(false, 5, -1)
        } else {
            Word::finite(false, 1, 0)
        };
        if !erf && x.magnitude(center).is_eq() {
            return integer(false, 0);
        }
        let target = Target::reduce(x, op);
        let Some(a) = target.solve() else {
            return UNCERTAIN;
        };
        let v = if normal { a } else { a.ratio(ROOT_TWO) };
        self.gaussian_round(target.neg, v, target.scale, r)
    }
}

#[cfg(test)]
mod tests {
    use super::{ONE, Quantile, Target, Word, product, word};

    #[test]
    fn poor_candidates_cannot_pass_verification() {
        // Both forward values at a neighborhood of 1 lie strictly
        // on the same side of each target below.
        let center = Target::reduce(Word::finite(false, 5, -1), Quantile::Erf);
        assert!(center.verify(ONE).is_none());
        let tail = Target::reduce(Word::finite(false, 1, -2), Quantile::Normal);
        assert!(tail.verify(ONE).is_none());
        assert!(tail.verify(product(word(3001), ONE)).is_none());
    }
}
