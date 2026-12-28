//! Exponentials, logarithms and powers.

use num_traits::ToPrimitive;

use super::{BigUint, Context, Float, MAX_EXPONENT, Status};
use crate::MAX_PRECISION;

impl Float {
    /// Whether this value is a finite integer.
    pub const fn is_integer(&self) -> bool {
        self.is_finite() && self.exp >= 0
    }

    /// Find an exact 2^k-th root of a positive value other than one.
    /// Each step halves both the exponent and the significand bit length.
    fn dyadic_root(&self, k: i64) -> Option<Self> {
        if k > i64::from(self.exp.trailing_zeros()) || k >= 63 {
            return None;
        }
        let mut n = self.sig.clone();
        if n != BigUint::ONE {
            if n.bits() <= 1 << k {
                return None;
            }
            for _ in 0..k {
                let r = n.sqrt();
                if &r * &r != n {
                    return None;
                }
                n = r;
            }
        }
        Some(Self::finite(false, n, self.exp >> k))
    }

    /// Extract an integer exponent without allocating for a large shift.
    pub(super) fn integer(&self) -> Option<i64> {
        if !self.is_integer() || self.adjusted() >= 63 {
            return None;
        }
        let n = self.sig.to_i64()? << self.exp;
        Some(if self.neg { -n } else { n })
    }
}

impl Context {
    /// Natural exponential.
    pub fn exp(&mut self, x: &Float) -> Float {
        self.exponential(x, false)
    }

    /// Exponential minus one, retaining small differences.
    pub fn exp_m1(&mut self, x: &Float) -> Float {
        self.exponential(x, true)
    }

    /// Evaluate before subtraction so cancellation costs only working bits.
    fn exponential(&mut self, x: &Float, minus_one: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return if !x.neg {
                Float::INFINITY
            } else if minus_one {
                -Float::ONE
            } else {
                Float::ZERO
            };
        }
        if x.is_zero() {
            return if minus_one { x.clone() } else { Float::ONE };
        }
        if x.tiny(self) {
            return if minus_one {
                self.near(x, false)
            } else {
                self.near(&Float::ONE, x.neg)
            };
        }
        if minus_one && x.neg && x.abs() > Float::from(self.precision() + 8) {
            return self.near(&-Float::ONE, false);
        }
        if x.adjusted() >= 60 {
            return self.extreme(false, !x.neg);
        }
        let Some(w) = self.work(-x.adjusted()) else {
            return Float::NAN;
        };
        let y = w.exponential(&w.input(x));
        if minus_one {
            self.flags |= Status::INEXACT | Status::ROUNDED;
            self.sub(&y, &Float::ONE)
        } else {
            self.approximate(&y)
        }
    }

    /// Two raised to a real power, exact for representable integer powers.
    pub fn exp2(&mut self, x: &Float) -> Float {
        self.pow(&Float::from(2), x)
    }

    /// Natural logarithm.
    pub fn ln(&mut self, x: &Float) -> Float {
        self.logarithm(x, None)
    }

    /// Base-two logarithm, exact for powers of two within precision.
    pub fn log2(&mut self, x: &Float) -> Float {
        self.logarithm(x, Some(&Float::from(2)))
    }

    /// Base-ten logarithm.
    pub fn log10(&mut self, x: &Float) -> Float {
        self.logarithm(x, Some(&Float::from(10)))
    }

    /// Logarithm in a finite positive base other than one.
    pub fn log_base(&mut self, x: &Float, base: &Float) -> Float {
        self.logarithm(x, Some(base))
    }

    /// Keep exact logarithms of powers separate from the series path.
    fn logarithm(&mut self, x: &Float, base: Option<&Float>) -> Float {
        let mut reverse = false;
        if let Some(b) = base {
            if let Some(z) = self.nan(&[x, b]) {
                return z;
            }
            if !b.is_finite() || b.neg || b.is_zero() || *b == Float::ONE {
                return self.invalid();
            }
            reverse = *b < Float::ONE;
        }
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_zero() {
            return Float::INFINITY.with_sign(!reverse);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return Float::INFINITY.with_sign(reverse);
        }
        if *x == Float::ONE {
            return Float::ZERO.with_sign(reverse);
        }
        if base.is_none() && (-1..=0).contains(&x.adjusted()) {
            let delta = x - Float::ONE;
            if delta.tiny(self) {
                return self.near(&delta, true);
            }
        }
        if let Some(b) = base {
            if x == b {
                return Float::ONE;
            }
            if x.sig == BigUint::ONE && b.sig == BigUint::ONE {
                return self.div(&Float::from(x.exp), &Float::from(b.exp));
            }
            // log2 just above or below an exact power of two can round
            // differently even when the mantissa rounds to the power.
            if *b == Float::from(2) && x.precision() > self.precision() + 8 {
                let mut m = x.clone();
                m.exp -= x.adjusted();
                if let Some((n, delta)) = m.near_integer(self.precision()) {
                    let k = x.adjusted() + n - 1;
                    if k != 0 {
                        return self.near(&Float::from(k), delta.neg);
                    }
                }
            }
            // For odd integers the bit lengths bound the exponent.
            if b.exp == 0 && x.exp == 0 && x > b {
                let mut lo = 2;
                let mut hi = (x.precision() - 1) / (b.precision() - 1);
                while lo <= hi {
                    let n = lo + (hi - lo) / 2;
                    match b.sig.pow(n as u32).cmp(&x.sig) {
                        core::cmp::Ordering::Less => lo = n + 1,
                        core::cmp::Ordering::Greater => hi = n - 1,
                        core::cmp::Ordering::Equal => return self.round(&Float::from(n)),
                    }
                }
            }
            // If b^n = x, the powers of two determine n whenever b.exp != 0.
            if b.exp != 0 && x.exp % b.exp == 0 {
                let n = x.exp / b.exp;
                if n > 0
                    && n <= x.precision() as i64
                    && b.precision().saturating_sub(1) <= x.precision() / n as usize
                    && b.sig.pow(n as u32) == x.sig
                {
                    return self.round(&Float::from(n));
                }
            }
        }
        let extra = x.near_one().max(base.map_or(0, Float::near_one));
        self.evaluate(extra, |w| {
            let a = w.log_abs(x);
            if let Some(b) = base {
                let d = if *b == Float::from(10) {
                    w.ln10()
                } else {
                    w.log_abs(b)
                };
                w.div(&a, &d)
            } else {
                a
            }
        })
    }

    /// Natural logarithm of one plus x, preserving signed zero.
    pub fn ln_1p(&mut self, x: &Float) -> Float {
        if !x.is_finite() {
            return self.ln(x);
        }
        if x.is_zero() {
            return x.clone();
        }
        if *x == -Float::ONE {
            self.flags |= Status::DIVISION_BY_ZERO;
            return -Float::INFINITY;
        }
        if *x < -Float::ONE {
            return self.invalid();
        }
        if x.tiny(self) {
            return self.near(x, true);
        }
        if x.adjusted() > self.precision() as i64 + 128 {
            return self.ln(x);
        }
        self.ln(&(x + Float::ONE))
    }

    /// Power with a signed integer exponent.
    pub fn powi(&mut self, x: &Float, n: i32) -> Float {
        self.pow(x, &Float::from(n))
    }

    /// Real power. Zero to zero and negative bases with nonintegral
    /// exponents signal invalid operation.
    pub fn pow(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(z) = self.nan(&[x, y]) {
            return z;
        }
        if y.is_zero() {
            return if x.is_zero() {
                self.invalid()
            } else {
                Float::ONE
            };
        }
        if x.neg && !x.is_zero() && !y.is_integer() {
            return self.invalid();
        }
        let neg = x.neg && y.exp == 0 && y.is_finite();
        if x.is_zero() || x.is_infinite() {
            return if x.is_zero() == y.neg {
                Float::INFINITY
            } else {
                Float::ZERO
            }
            .with_sign(neg);
        }
        let a = x.abs();
        if a == Float::ONE {
            return Float::ONE.with_sign(neg);
        }
        let grows = (a > Float::ONE) ^ y.neg;
        if y.is_infinite() {
            return if grows { Float::INFINITY } else { Float::ZERO };
        }
        if *y == Float::ONE {
            return self.round(x);
        }
        if y.is_integer() {
            if let Some(n) = y.integer() {
                let exponent = (i128::from(x.exp) * i128::from(n))
                    .clamp(-2 * i128::from(MAX_EXPONENT), 2 * i128::from(MAX_EXPONENT))
                    as i64;
                if x.sig == BigUint::ONE {
                    return self.finish(neg, BigUint::ONE, exponent, false);
                }
                let limit = (self.precision() * 4).clamp(50_000, MAX_PRECISION);
                if n.unsigned_abs() <= (limit / x.precision()) as u64 {
                    let sig = x.sig.pow(n.unsigned_abs() as u32);
                    return if n < 0 {
                        self.div(&Float::ONE, &Float::finite(neg, sig, -exponent))
                    } else {
                        self.finish(neg, sig, exponent, false)
                    };
                }
            }
        } else if *y == Float::from(0.5) {
            return self.sqrt(x);
        } else if let Some(root) = a.dyadic_root(-y.exp) {
            return self.pow(&root, &Float::finite(y.neg, y.sig.clone(), 0));
        }
        if a.sig == BigUint::ONE && !y.is_integer() {
            let power = self.product(&Float::from(a.exp), y);
            if let Some((n, delta)) = power.near_integer(self.precision()) {
                return self.near(&Float::finite(false, BigUint::ONE, n), delta.neg);
            }
        }
        let loss = a.near_one();
        if y.adjusted() - loss > 64 {
            return self.extreme(neg, grows);
        }
        if y.adjusted() - loss < -(self.precision() as i64 + 72) {
            return self.near(&Float::ONE.with_sign(neg), !grows ^ neg);
        }
        let Some(w) = self.work(loss.max(-y.adjusted())) else {
            return Float::NAN;
        };
        let t = w.mul(&w.log_abs(&a), &w.input(y));
        self.approximate(&w.exponential(&t).with_sign(neg))
    }
}
