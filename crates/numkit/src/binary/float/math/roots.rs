//! Cube roots and Euclidean norms with integer remainders.
mod rational;

use super::{Context, Float};

impl Context {
    /// Real cube root, preserving signed zero.
    pub fn cbrt(&mut self, x: &Float) -> Float {
        if !x.is_finite() || x.is_zero() {
            return self.round(x);
        }
        let mut e = x.exp.div_euclid(3);
        if self.exact {
            if x.exp % 3 != 0 {
                return self.invalid();
            }
        } else {
            let adjusted = x.adjusted().div_euclid(3);
            if adjusted > self.exponents().1 {
                return self.overflow(x.neg);
            }
            e = e.min(adjusted - self.precision() as i64);
        }
        let shift = x.exp - 3 * e;
        if shift >= Self::PROBE_BITS && x.exp % 3 == 0 {
            let q = x.sig.cbrt();
            if q.pow(3) == x.sig {
                return self.finish(x.neg, q, x.exp / 3, false);
            }
        }
        if !Self::fits_shift(x.sig.bits(), shift) {
            return self.storage();
        }
        let n = &x.sig << shift;
        let q = n.cbrt();
        let tail = q.pow(3) != n;
        if tail && self.exact {
            return self.invalid();
        }
        self.finish(x.neg, q, e, tail)
    }

    /// Euclidean length with one final rounding.
    pub fn hypot(&mut self, x: &Float, y: &Float) -> Float {
        self.length([x, y])
    }

    /// Three-dimensional Euclidean length with one final rounding.
    pub fn hypot3(&mut self, x: &Float, y: &Float, z: &Float) -> Float {
        self.length([x, y, z])
    }

    /// Accumulate exact squares in decreasing order. Once the remaining
    /// squares together are below both the accumulator's unit and the
    /// squared guard bit, they can only make an exact root inexact.
    fn length<const N: usize>(&mut self, mut xs: [&Float; N]) -> Float {
        if let Some(x) = xs.iter().find(|x| x.is_signaling()) {
            return self.invalid().with_sign(x.neg);
        }
        if xs.iter().any(|x| x.is_infinite()) {
            return Float::INFINITY;
        }
        if let Some(z) = self.nan(&xs) {
            return z;
        }
        xs.sort_unstable_by(|a, b| b.cmp_abs(a));
        let Some((a, rest)) = xs.split_first() else {
            return Float::ZERO;
        };
        if a.is_zero() {
            return Float::ZERO;
        }
        if !self.exact && a.adjusted() > self.exponents().1 {
            return self.overflow(false);
        }
        let mut sum = &a.sig * &a.sig;
        let mut e = a.exp;
        let guard = a.adjusted() - self.precision() as i64;
        for x in rest {
            if x.is_zero() {
                break;
            }
            if x.adjusted() < e.min(guard) - 1 {
                if self.exact {
                    return self.storage();
                }
                let scale = e.min(guard);
                let shift = 2 * (e - scale);
                if shift >= Self::PROBE_BITS {
                    let q = sum.sqrt();
                    if &q * &q == sum {
                        // The omitted squares increase this exact root by
                        // less than one quarter of the guard unit.
                        return self.near(&Float::finite(false, q, e), false);
                    }
                }
                if !Self::fits_shift(sum.bits(), shift) {
                    return self.storage();
                }
                let root = (sum << shift).sqrt();
                return self.finish(false, root, scale, true);
            }
            let low = e.min(x.exp);
            let shift = 2 * (e - low);
            let width = 2 * (x.exp - low) + 2 * x.precision() as i64;
            let bits = (sum.bits() as i64 + shift).max(width) + 1;
            if !usize::try_from(bits).is_ok_and(Self::fits_bits) {
                return self.storage();
            }
            sum <<= shift;
            sum += (&x.sig * &x.sig) << (2 * (x.exp - low));
            e = low;
        }
        self.sqrt(&Float::finite(false, sum, 2 * e))
    }
}
