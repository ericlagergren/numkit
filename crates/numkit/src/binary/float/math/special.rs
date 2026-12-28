//! Gaussian error functions and real gamma.

use num_traits::ToPrimitive;

use super::{Context, Float, Status};
use crate::math::factorial;

impl Context {
    /// Gaussian error function.
    pub fn erf(&mut self, x: &Float) -> Float {
        self.gaussian(x, false)
    }

    /// Complementary error function with direct evaluation of positive tails.
    pub fn erfc(&mut self, x: &Float) -> Float {
        self.gaussian(x, true)
    }

    /// Use the continued fraction beyond the power series' useful range.
    fn gaussian(&mut self, x: &Float, complement: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_zero() {
            return if complement { Float::ONE } else { x.clone() };
        }
        let tail = complement && !x.neg;
        let limit = if complement {
            Float::from(if x.neg { 2 } else { 0 })
        } else {
            Float::ONE.with_sign(x.neg)
        };
        if x.is_infinite() {
            return self.round(&limit);
        }
        if complement && x.tiny(self) {
            return self.near(&Float::ONE, !x.neg);
        }
        if x.adjusted() >= 30 {
            return if tail {
                self.extreme(false, false)
            } else {
                self.near(&limit, !limit.neg)
            };
        }
        let Some(mut w) = self.work(0) else {
            return Float::NAN;
        };
        let mut a = w.scaled(x, 0);
        let mut square = w.mul(&a, &a);
        let n = (&square >> w.bits()).to_u64().unwrap_or(u64::MAX);
        if !tail && n > self.precision() as u64 + 8 {
            return self.near(&limit, !limit.neg);
        }
        if n >= w.places as u64 {
            let scale = w.value(w.tail_scale(&a, n), 0);
            let exp = w.exponential(&-square);
            let y = Float::finite(false, exp.sig * scale.sig, exp.exp + scale.exp);
            if tail {
                return self.approximate(&y);
            }
            self.flags |= Status::ROUNDED | Status::INEXACT;
            return self.add(&limit, &y.with_sign(!limit.neg));
        }
        if tail {
            let Some(wide) = self.work(2 * n as i64) else {
                return Float::NAN;
            };
            w = wide;
            a = w.scaled(x, 0);
            square = w.mul(&a, &a);
        }
        let factor = w.erf_factor(&square);
        let y = if complement {
            w.value(w.one() - w.mul(&w.input(x), &factor), 0)
        } else {
            w.value(factor * crate::BigInt::from(x.sig.clone()), x.exp)
                .with_sign(x.neg)
        };
        self.approximate(&y)
    }

    /// Real gamma. Negative integer poles are invalid. Signed zero raises
    /// division by zero. The Stirling series uses a bounded workspace.
    pub fn gamma(&mut self, x: &Float) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_zero() {
            self.flags |= Status::DIVISION_BY_ZERO;
            return Float::INFINITY.with_sign(x.neg);
        }
        if x.neg && (x.is_integer() || x.is_infinite()) {
            return self.invalid();
        }
        if x.is_infinite() {
            return Float::INFINITY;
        }
        if let Some(n) = x.integer()
            && n <= (self.precision() + 128).min(100_000) as i64
        {
            return self.round(&Float::from(factorial(1, n as u32)));
        }
        if x.adjusted() >= 60 {
            let neg = x.neg && !x.sig.bit((-x.exp) as u64);
            return self.extreme(neg, !x.neg);
        }
        // Γ(x) = 1/x - Euler's constant + O(x). For a tiny power
        // of two the leading term lies exactly on a rounding boundary.
        if x.tiny(self) && x.sig == crate::BigUint::ONE {
            return self.near(&Float::finite(x.neg, crate::BigUint::ONE, -x.exp), true);
        }
        let mut extra = 0;
        if let Some((n, delta)) = x.near_integer(self.precision() + 8) {
            // The derivative at 1 is negative and at later positive
            // integers it is positive. At the first two negative poles
            // the Laurent series has an exactly dyadic leading term
            // when the displacement is a power of two.
            if n > 0 && n <= (self.precision() + 128).min(100_000) as i64 {
                let f = Float::from(factorial(1, n as u32));
                if delta.adjusted() < -(f.precision() as i64 + 16) {
                    return self.near(&f, delta.neg ^ (n == 1));
                }
            }
            if matches!(n, -1 | -2) && delta.sig == crate::BigUint::ONE {
                let neg = delta.neg ^ (n == -1);
                let e = -delta.exp - i64::from(n == -2);
                return self.near(&Float::finite(neg, crate::BigUint::ONE, e), n == -1);
            }
            extra = -delta.adjusted();
        }
        if self.precision() as i64 + extra > 13_000 {
            return self.storage();
        }
        let Some(w) = self.work(extra) else {
            return Float::NAN;
        };
        let pi = w.pi();
        let g = w.log_gamma_one_plus(w.scaled(x, 0), &pi, &w.ln10());
        let (log, neg) = if x.neg {
            let mut c = Self::new(w.bits()).unwrap_or_default();
            let sine = c.sin_pi(x);
            if !sine.is_finite() || sine.is_zero() {
                return self.storage();
            }
            (w.ln_mantissa(&pi) - w.log_abs(&sine) - g, sine.neg)
        } else {
            (g - w.log_abs(x), false)
        };
        self.approximate(&w.exponential(&log).with_sign(neg))
    }
}
