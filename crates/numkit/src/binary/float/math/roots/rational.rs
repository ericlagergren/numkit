//! Real rational powers with one final binary rounding.

use num_integer::Integer;

use super::{Context, Float};
use crate::{BigUint, MAX_EXPONENT, Rounding};

/// Reduce the exponent before applying domain and sign rules.
struct Power {
    /// Positive reduced numerator magnitude.
    m: u32,
    /// Positive reduced denominator.
    n: u32,
    /// Take the reciprocal.
    inverse: bool,
    /// Sign of the answer.
    negative: bool,
}

/// Clamp only the final exponent. At twice the global bound, even
/// a full significand cannot bring the result back into range.
fn bounded(e: i128) -> i64 {
    let limit = 2 * i128::from(MAX_EXPONENT);
    e.clamp(-limit, limit) as i64
}

/// Largest integer y with y^n ≤ x. For degrees exceeding the root's
/// bit count, avoid Newton's potentially long initial descent.
fn root(x: &BigUint, n: u32) -> BigUint {
    let bits = x.bits().div_ceil(u64::from(n));
    if bits == 1 {
        return BigUint::ONE;
    }
    if u64::from(n) <= bits {
        return x.nth_root(n);
    }
    let mut y = BigUint::ONE << (bits - 1);
    for bit in (0..bits - 1).rev() {
        y.set_bit(bit, true);
        if y.pow(n) > *x {
            y.set_bit(bit, false);
        }
    }
    y
}

/// Positive integer power in a single rounding direction.
fn raise(c: &mut Context, x: &Float, mut n: u32) -> Float {
    let mut base = c.round(x);
    let mut result = Float::ONE;
    while n != 0 {
        if n & 1 != 0 {
            result = c.mul(&result, &base);
        }
        n >>= 1;
        if n != 0 {
            base = c.mul(&base, &base);
        }
    }
    result
}

impl Power {
    /// Split the binary exponent as m·e = n·q + r, 0 ≤ r < n.
    fn split(&self, e: i64) -> (i128, usize) {
        let product = i128::from(e) * i128::from(self.m);
        let n = i128::from(self.n);
        (product.div_euclid(n), product.rem_euclid(n) as usize)
    }

    /// Work from the odd significand first. Coprimality means x^(m/n)
    /// is rational only when n divides the exponent and the significand
    /// itself is an nth power. A dyadic reciprocal also needs unit root.
    fn evaluate(&self, x: &Float, c: &mut Context) -> Float {
        let (e, pad) = self.split(x.exp);
        if pad == 0 {
            if x.sig == BigUint::ONE {
                return c.finish(
                    self.negative,
                    BigUint::ONE,
                    bounded(if self.inverse { -e } else { e }),
                    false,
                );
            }
            if c.exact && self.inverse {
                return c.invalid();
            }
            if x.sig.bits() > u64::from(self.n) {
                let y = root(&x.sig, self.n);
                if y.pow(self.n) == x.sig {
                    // y^m has at least 1 + m floor(log2 y) bits. Switch to
                    // comparisons for much larger powers so a small
                    // precision never needs storage proportional to m.
                    let lower = (y.bits() - 1).saturating_mul(u64::from(self.m));
                    let direct = (4 * c.precision()).min(Context::MAX_PRECISION);
                    if lower >= direct as u64 {
                        return self.refine(x, c);
                    }
                    // The lower bound above also ensures this upper bound
                    // is at most twice the direct threshold (y ≥ 3).
                    let upper = y.bits() as usize * self.m as usize;
                    if !Context::fits_bits(upper) {
                        return self.refine(x, c);
                    }
                    let sig = y.pow(self.m);
                    return if self.inverse {
                        c.div(&Float::ONE, &Float::finite(self.negative, sig, bounded(e)))
                    } else {
                        c.finish(self.negative, sig, bounded(e), false)
                    };
                }
            }
        }
        if c.exact {
            return c.invalid();
        }
        // For large degrees and wide powers, comparing trial bits avoids
        // materializing a radicand proportional to either exponent.
        let p = c.precision();
        let n = self.n as usize;
        let size = x
            .precision()
            .saturating_mul(self.m as usize)
            .saturating_add(pad);
        // Keep integer workspace proportional to the requested precision.
        // This only selects an algorithm: both paths certify the rounding.
        let direct = (p + 1).saturating_mul(32).min(Context::MAX_PRECISION);
        let workspace = size.saturating_add(n.saturating_mul(p + 1));
        if n > p + 1 || workspace > direct || !Context::fits_bits(workspace + 1) {
            return self.refine(x, c);
        }
        let a = x.sig.pow(self.m) << pad;
        let width = (a.bits() as usize).div_ceil(n);
        // The answer is irrational. Keep at least p+1 bits plus a
        // nonzero sticky tail, even when the result is subnormal.
        let (sig, exp) = if self.inverse {
            let shift = p + width;
            let ratio = (BigUint::ONE << (shift * n)) / a;
            (root(&ratio, self.n), -e - shift as i128)
        } else {
            let shift = (p + 1).saturating_sub(width);
            (root(&(a << (shift * n)), self.n), e - shift as i128)
        };
        c.finish(self.negative, sig, bounded(exp), true)
    }

    /// Normalize before powering so neither a huge exponent nor its
    /// remainder requires a large shift. Retry overlapping comparisons.
    fn refine(&self, x: &Float, c: &mut Context) -> Float {
        let p = c.precision();
        // Each trial significand holds p bits and one guard bit.
        if c.exact || !Context::fits_bits(p + 1) {
            return c.storage();
        }
        let (e, pad) = self.split(x.adjusted());
        let a = Float::finite(false, x.sig.clone(), x.exp - x.adjusted());
        for bits in c.refinement_bits() {
            // Directed products and scaled quotients can use twice the
            // working precision before rounding back to the context.
            if !Context::fits_bits(2 * bits + 1) {
                return c.storage();
            }
            let Ok(work) = Context::new(bits) else {
                return c.storage();
            };
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let mut lo = raise(&mut down, &a, self.m);
            let mut hi = raise(&mut up, &a, self.m);
            lo.exp += pad as i64;
            hi.exp += pad as i64;
            if self.inverse {
                (lo, hi) = (down.div(&Float::ONE, &hi), up.div(&Float::ONE, &lo));
            }
            if let Some((q, shift, tail)) = self.compare(&lo, &hi, p, down, up) {
                let scale = if self.inverse { -e } else { e };
                return c.finish(self.negative, q, bounded(scale + i128::from(shift)), tail);
            }
        }
        c.storage()
    }

    /// Find the leading bit and then p further bits, including the
    /// guard. The exact power-of-two case was handled before refinement.
    fn compare(
        &self,
        lo: &Float,
        hi: &Float,
        p: usize,
        mut down: Context,
        mut up: Context,
    ) -> Option<(BigUint, i64, bool)> {
        if !lo.is_finite() || !hi.is_finite() {
            return None;
        }
        let degree = i64::from(self.n);
        let k = lo.adjusted().div_euclid(degree);
        if k != hi.adjusted().div_euclid(degree) {
            return None;
        }
        let shift = k - p as i64;
        let mut q = BigUint::ONE << p;
        for bit in (0..p as u64).rev() {
            q.set_bit(bit, true);
            let trial = Float::finite(false, q.clone(), shift);
            let lower = raise(&mut down, &trial, self.n);
            if lower > *hi {
                q.set_bit(bit, false);
                continue;
            }
            let upper = raise(&mut up, &trial, self.n);
            if upper < *lo {
                continue;
            }
            if lower == *hi && upper == *lo {
                return Some((q, shift, false));
            }
            return None;
        }
        Some((q, shift, true))
    }
}

impl Context {
    /// Round the real nth root once. Preserve signed zero. A zero degree,
    /// an even root of a negative nonzero value or an irrational result in
    /// an exact context signals [`crate::Status::INVALID_OPERATION`].
    /// See [`Self::pow_ratio`] for work limits.
    pub fn nth_root(&mut self, x: &Float, n: u32) -> Float {
        self.pow_ratio(x, 1, n)
    }

    /// Round the reciprocal nth root once. Signed zeros give signed
    /// infinities with [`crate::Status::DIVISION_BY_ZERO`]. Valid infinite
    /// inputs give signed zeros. See [`Self::nth_root`] for domain rules.
    pub fn recip_nth_root(&mut self, x: &Float, n: u32) -> Float {
        self.pow_ratio(x, -1, n)
    }

    /// Round x raised to a rational exponent. Reduce the fraction before
    /// checking signs. Negative nonzero bases require an odd reduced
    /// denominator. An odd reduced numerator preserves the input sign.
    /// A zero denominator or zero to the zeroth power is invalid.
    ///
    /// If the binary precision limit or available storage prevents certifying
    /// the result, return a quiet NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut cx = Context::new(12)?;
    /// assert_eq!(cx.pow_ratio(&Float::from(-8), 4, 6), Float::from(4));
    /// assert_eq!(cx.recip_nth_root(&Float::from(-8), 3), Float::from(-0.5));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn pow_ratio(&mut self, x: &Float, numerator: i32, denominator: u32) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if denominator == 0 || (numerator == 0 && x.is_zero()) {
            return self.invalid();
        }
        if numerator == 0 {
            return Float::ONE;
        }
        let magnitude = numerator.unsigned_abs();
        let gcd = magnitude.gcd(&denominator);
        let m = magnitude / gcd;
        let n = denominator / gcd;
        if x.neg && !x.is_zero() && n.is_multiple_of(2) {
            return self.invalid();
        }
        let power = Power {
            m,
            n,
            inverse: numerator < 0,
            negative: x.neg && !m.is_multiple_of(2),
        };
        if x.is_zero() || x.is_infinite() {
            let value = x.clone().with_sign(power.negative);
            return if power.inverse {
                self.div(&Float::ONE, &value)
            } else {
                value
            };
        }
        power.evaluate(x, self)
    }
}
