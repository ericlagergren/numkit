//! Gaussian error functions and real gamma.

use crate::{Context as DecimalContext, Decimal, Interval, Rounding};

use super::{BinaryReal, Context, Float, Status};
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
        if !tail && x.adjusted() >= 0 {
            let bound = Float::from(self.precision() + 4);
            // erfc(t) < exp(-t²) for t >= 1, and exp(-t²) < 2^(-t²).
            if x.abs() > bound || 2 * x.adjusted() > bound.adjusted() {
                return self.near(&limit, !limit.neg);
            }
        }
        self.unary(
            x,
            if complement {
                BinaryReal::erfc
            } else {
                BinaryReal::erf
            },
        )
    }

    /// Real gamma. Negative integer poles are invalid. Signed zero raises
    /// division by zero. Nonintegral arguments use directed log-gamma bounds.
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
            && n <= (self.precision() + 128).min(u32::MAX as usize) as i64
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

        // For |x| < 1/4, |Γ(x) - 1/x| < 4 by the recurrence
        // and the bounded derivative on [3/4,5/4]. With an odd
        // nonunit significand m the reciprocal cannot be dyadic.
        // Its distance from any adjacent p-bit midpoint is at least
        // half a local ulp divided by m. In this range that exceeds 4.
        if x.sig != crate::BigUint::ONE
            && x.adjusted() < -((x.precision() + self.precision() + 8) as i64)
        {
            return self.div(&Float::ONE, x);
        }

        if let Some((n, delta)) = x.near_integer(self.precision() + 8) {
            // The derivative at 1 is negative and at later positive
            // integers it is positive. At the first two negative poles
            // the Laurent series has an exactly dyadic leading term
            // when the displacement is a power of two.
            if n > 0 && n <= (self.precision() + 128).min(u32::MAX as usize) as i64 {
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
        }
        if self.exact {
            return self.storage();
        }
        let Ok(arg) = x.to_decimal_exact() else {
            return self.storage();
        };
        let mut bits = self.precision() + 32;
        while let Ok(work) = Self::new(bits) {
            let Ok(mut c) = DecimalContext::new(bits.div_ceil(3) + 24) else {
                break;
            };
            let mut down = c.with_rounding(Rounding::Floor);
            let mut up = c.with_rounding(Rounding::Ceiling);
            let (lo, sign) = down.log_gamma(&arg);
            let (hi, s) = up.log_gamma(&arg);
            if sign == 0 || sign != s {
                break;
            }
            let Ok(log) = Interval::new(lo, hi) else {
                break;
            };
            let Ok(two) = Interval::new(down.ln_2(), up.ln_2()) else {
                break;
            };
            // Any integer shift is valid. Cancel it with the full
            // interval for ln(2) before expanding the small exponential.
            let k = c.div(log.as_bounds().0, two.as_bounds().0);
            let integer = c.quantize(&k, 0);
            let Ok(shift) = i64::try_from(&integer) else {
                return self.extreme(sign < 0, !k.is_sign_negative());
            };
            if shift.unsigned_abs() > 2 * crate::MAX_EXPONENT as u64 {
                return self.extreme(sign < 0, shift > 0);
            }
            let Ok(scaled) = Interval::singleton(-Decimal::from(shift))
                .and_then(|n| n.mul_add_with(&two, &log, &mut c))
                .and_then(|r| r.exp_with(&mut c))
            else {
                break;
            };
            let (a, b) = scaled.as_bounds();
            let mut a = work.with_rounding(Rounding::Floor).from_decimal(a);
            let mut b = work.with_rounding(Rounding::Ceiling).from_decimal(b);
            if !a.is_finite() || !b.is_finite() {
                break;
            }
            a.exp += shift;
            b.exp += shift;
            if sign < 0 {
                (a, b) = (-b, -a);
            }
            if let Some(y) = self.agreed(&a, &b) {
                return y;
            }
            bits *= 2;
        }
        self.storage()
    }
}
