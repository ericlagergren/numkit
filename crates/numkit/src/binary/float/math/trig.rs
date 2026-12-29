//! Circular and hyperbolic functions and their inverses.
mod sinc;
mod tangent;

use super::{BigInt, BigUint, Context, Float, Status};

impl Context {
    /// Sine in radians.
    pub fn sin(&mut self, x: &Float) -> Float {
        self.angle(x, true, false, false).0
    }
    /// Cosine in radians.
    pub fn cos(&mut self, x: &Float) -> Float {
        self.angle(x, false, true, false).1
    }
    /// Sine and cosine after a single argument reduction.
    pub fn sin_cos(&mut self, x: &Float) -> (Float, Float) {
        self.angle(x, true, true, false)
    }
    /// Tangent in radians.
    pub fn tan(&mut self, x: &Float) -> Float {
        self.angle(x, true, false, true).0
    }

    /// Use only the requested components for final rounding and flags.
    fn angle(&mut self, x: &Float, sine: bool, cosine: bool, tangent: bool) -> (Float, Float) {
        if !x.is_finite() {
            let z = if x.is_nan() {
                self.round(x)
            } else {
                self.invalid()
            };
            return (z.clone(), z);
        }
        if x.is_zero() {
            return (x.clone(), Float::ONE);
        }
        if x.tiny(self) {
            let s = if sine {
                self.near(x, x.neg == tangent)
            } else {
                Float::ZERO
            };
            let c = if cosine {
                self.near(&Float::ONE, true)
            } else {
                Float::ZERO
            };
            return (s, c);
        }
        // Large arguments lose integer bits during reduction. Tiny ones
        // need enough fractional bits to keep the cubic correction.
        let e = x.adjusted();
        let mut extra = e.max(-3 * e);
        loop {
            let Some(w) = self.work(extra) else {
                return (Float::NAN, Float::NAN);
            };
            let (s, c) = w.sin_cos(&w.input(x));
            let lost = w.bits() as i64 - s.bits().min(c.bits()) as i64;
            if w.bits() as i64 - e.max(0) - lost < self.precision() as i64 + 32 {
                extra += lost.max(64);
                continue;
            }
            if tangent {
                let t = self.div(&w.value(s, 0), &w.value(c, 0));
                if t.is_finite() {
                    self.flags |= Status::INEXACT | Status::ROUNDED;
                }
                return (t, Float::ZERO);
            }
            return (
                if sine {
                    self.approximate(&w.value(s, 0))
                } else {
                    Float::ZERO
                },
                if cosine {
                    self.approximate(&w.value(c, 0))
                } else {
                    Float::ZERO
                },
            );
        }
    }

    /// Sine of π times the operand, with exact half-turn reduction.
    pub fn sin_pi(&mut self, x: &Float) -> Float {
        self.half_turn(x, false)
    }
    /// Cosine of π times the operand, with exact half-turn reduction.
    pub fn cos_pi(&mut self, x: &Float) -> Float {
        self.half_turn(x, true)
    }

    /// Remove integral turns before multiplying by π. Reflect the remaining
    /// angle to [0, π/4], where the small component is always a sine.
    fn half_turn(&mut self, x: &Float, cosine: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return self.invalid();
        }
        if x.is_integer() {
            return if cosine {
                Float::ONE.with_sign(x.exp == 0 && !x.is_zero())
            } else {
                Float::ZERO.with_sign(x.neg)
            };
        }
        let mut neg = x.sig.bit((-x.exp) as u64) ^ (x.neg && !cosine);
        let mut f = Self::reduced_fraction(x);
        let half = Float::from(0.5);
        if f > half {
            f = Float::ONE - f;
            neg ^= cosine;
        }
        if f == half {
            return if cosine {
                Float::ZERO
            } else {
                Float::ONE.with_sign(neg)
            };
        }
        let reflected = f > Float::from(0.25);
        if reflected {
            f = half - f;
        }
        let cos = cosine ^ reflected;
        if f.adjusted() < -(self.precision() as i64 + 8) {
            if cos {
                return self.near(&Float::ONE.with_sign(neg), !neg);
            }
            let Some(w) = self.work(0) else {
                return Float::NAN;
            };
            let z = w.value(w.pi() * BigInt::from(f.sig), f.exp);
            return self.approximate(&z.with_sign(neg));
        }
        self.evaluate(-f.adjusted(), |w| {
            let (s, c) = w.quadrant(&w.mul(&w.pi(), &w.input(&f)), 0);
            let z = if cos { c } else { s };
            if neg { -z } else { z }
        })
    }

    /// Fractional part of a noninteger magnitude.
    fn reduced_fraction(x: &Float) -> Float {
        if x.adjusted() < 0 {
            return x.abs();
        }
        Float::finite(false, &x.sig % (BigUint::ONE << -x.exp), x.exp)
    }

    /// Inverse sine in radians.
    pub fn asin(&mut self, x: &Float) -> Float {
        self.arc(x, false)
    }
    /// Inverse cosine in radians.
    pub fn acos(&mut self, x: &Float) -> Float {
        self.arc(x, true)
    }

    /// Evaluate the angle from the two legs x and sqrt((1-x)(1+x)).
    fn arc(&mut self, x: &Float, cosine: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        let a = x.abs();
        if a > Float::ONE {
            return self.invalid();
        }
        if a == Float::ONE || x.is_zero() {
            if cosine && *x == Float::ONE {
                return Float::ZERO;
            }
            if !cosine && x.is_zero() {
                return x.clone();
            }
            return self.evaluate(0, |w| {
                if cosine && x.neg && !x.is_zero() {
                    w.pi()
                } else if !cosine && x.neg {
                    -w.pi() / 2
                } else {
                    w.pi() / 2
                }
            });
        }
        if !cosine && x.tiny(self) {
            return self.near(x, x.neg);
        }
        let loss = if cosine { 0 } else { -3 * x.adjusted() };
        self.evaluate(a.near_one().max(loss), |w| {
            let v = w.scaled(&a, 0);
            let b = w.sqrt(&w.mul(&(w.one() - &v), &(w.one() + &v)));
            if cosine && v == BigInt::ZERO {
                return w.pi() / 2;
            }
            let t = if cosine {
                w.atan_pos(&w.div(&b, &v))
            } else {
                w.atan_pos(&w.div(&v, &b))
            };
            if !x.neg {
                t
            } else if cosine {
                w.pi() - t
            } else {
                -t
            }
        })
    }

    /// Inverse tangent in radians.
    pub fn atan(&mut self, x: &Float) -> Float {
        self.atan2(x, &Float::ONE)
    }

    /// Polar angle in radians, including signed axes and infinite arguments.
    pub fn atan2(&mut self, y: &Float, x: &Float) -> Float {
        if let Some(z) = self.nan(&[y, x]) {
            return z;
        }
        let axis = y.is_zero() || (x.is_infinite() && !y.is_infinite());
        if axis && !x.neg {
            return Float::ZERO.with_sign(y.neg);
        }
        let gap = x.adjusted() - y.adjusted();
        let special = axis || x.is_zero() || y.is_infinite();
        // The quotient differs from a rounding boundary by a relative
        // 2^-max(p_y, p_x+p+2) or more, unless it lies on one. The first
        // correction is below 2^(-2 gap), so it cannot cross a boundary.
        let p = self.precision() as i64;
        let near = (y.precision() as i64).max(x.precision() as i64 + p) + 4;
        if !special && !x.neg && gap > p + 10 && 2 * gap > near {
            let mut c = *self;
            c.clear_status();
            let ratio = c.div(y, x);
            if c.status().contains(Status::INEXACT) {
                // A quotient exactly on a midpoint is approached from below.
                let mut probe = Self::UNLIMITED;
                let z = probe.div(y, x);
                if z.is_finite() {
                    return self.near(&z, !y.neg);
                }
                self.flags |= c.flags;
                return ratio;
            }
            return self.near(&ratio, !y.neg);
        }
        let loss = if special || x.neg { 0 } else { 3 * gap };
        self.evaluate(loss, |w| {
            let z = if axis {
                w.pi()
            } else if x.is_zero() || (y.is_infinite() && !x.is_infinite()) {
                w.pi() / 2
            } else {
                let t = if x.is_infinite() {
                    w.pi() / 4
                } else if gap < -(w.bits() as i64) {
                    w.pi() / 2
                } else {
                    let e = x.adjusted();
                    w.atan_pos(&w.div(&w.scaled(y, e), &w.scaled(x, e)))
                };
                if x.neg { w.pi() - t } else { t }
            };
            if y.neg { -z } else { z }
        })
    }

    /// Hyperbolic sine.
    pub fn sinh(&mut self, x: &Float) -> Float {
        self.hyperbolic(x, false)
    }
    /// Hyperbolic cosine.
    pub fn cosh(&mut self, x: &Float) -> Float {
        self.hyperbolic(x, true)
    }

    /// Combine scaled exponentials without imposing intermediate bounds.
    fn hyperbolic(&mut self, x: &Float, cosine: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        let neg = !cosine && x.neg;
        if x.is_infinite() {
            return Float::INFINITY.with_sign(neg);
        }
        if x.is_zero() {
            return if cosine { Float::ONE } else { x.clone() };
        }
        if x.tiny(self) {
            return if cosine {
                self.near(&Float::ONE, false)
            } else {
                self.near(x, x.neg)
            };
        }
        if x.adjusted() >= 60 {
            return self.extreme(neg, true);
        }
        let Some(w) = self.work(-3 * x.adjusted()) else {
            return Float::NAN;
        };
        let a = w.scaled(x, 0);
        let mut p = w.exponential(&a).with_sign(neg);
        p.exp -= 1;
        if p.adjusted() > w.bits() as i64 {
            return self.approximate(&p);
        }
        let mut q = w.exponential(&-a).with_sign(!cosine && !neg);
        q.exp -= 1;
        self.flags |= Status::ROUNDED | Status::INEXACT;
        self.add(&p, &q)
    }

    /// Hyperbolic tangent.
    pub fn tanh(&mut self, x: &Float) -> Float {
        if x.is_nan() || x.is_zero() {
            return self.round(x);
        }
        let unit = Float::ONE.with_sign(x.neg);
        if x.is_infinite() {
            return unit;
        }
        if x.abs() > Float::finite(false, (self.precision() + 8).into(), -1) {
            return self.near(&unit, !x.neg);
        }
        if x.tiny(self) {
            return self.near(x, !x.neg);
        }
        self.evaluate(-3 * x.adjusted(), |w| {
            let v = w.scaled(&w.exponential(&(-w.scaled(x, 0) * 2)), 0);
            let t = w.div(&(w.one() - &v), &(w.one() + v));
            if x.neg { -t } else { t }
        })
    }

    /// Inverse hyperbolic sine.
    pub fn asinh(&mut self, x: &Float) -> Float {
        self.inverse_hyperbolic(x, false)
    }
    /// Inverse hyperbolic cosine.
    pub fn acosh(&mut self, x: &Float) -> Float {
        self.inverse_hyperbolic(x, true)
    }

    /// Use log(2|x|) when squaring would exceed the workspace.
    fn inverse_hyperbolic(&mut self, x: &Float, cosine: bool) -> Float {
        if cosine && *x < Float::ONE {
            return self.invalid();
        }
        if cosine && *x == Float::ONE {
            return Float::ZERO;
        }
        if !x.is_finite() || x.is_zero() {
            return self.round(x);
        }
        if x.tiny(self) {
            return self.near(x, !x.neg);
        }
        self.evaluate(x.near_one().max(-3 * x.adjusted()), |w| {
            let z = if x.adjusted() > w.bits() as i64 {
                w.log_abs(x) + w.ln2()
            } else {
                let a = w.scaled(x, 0);
                let square = w.mul(&a, &a);
                let root = w.sqrt(&if cosine {
                    square - w.one()
                } else {
                    square + w.one()
                });
                w.log_abs(&w.value(a + root, 0))
            };
            if x.neg { -z } else { z }
        })
    }

    /// Inverse hyperbolic tangent with poles at ±1.
    pub fn atanh(&mut self, x: &Float) -> Float {
        if x.is_nan() || x.is_zero() {
            return self.round(x);
        }
        let a = x.abs();
        if a > Float::ONE {
            return self.invalid();
        }
        if a == Float::ONE {
            self.flags |= Status::DIVISION_BY_ZERO;
            return Float::INFINITY.with_sign(x.neg);
        }
        if x.tiny(self) {
            return self.near(x, x.neg);
        }
        self.evaluate(a.near_one().max(-3 * x.adjusted()), |w| {
            let t = w.input(x);
            (w.log_abs(&w.value(w.one() + &t, 0)) - w.log_abs(&w.value(w.one() - t, 0))) / 2
        })
    }
}
