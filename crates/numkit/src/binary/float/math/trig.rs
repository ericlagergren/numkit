//! Circular and hyperbolic functions and their inverses.
mod sinc;
mod tangent;

use super::{BigUint, BinaryReal, Context, Float, Status};

impl Context {
    /// Sine in radians.
    pub fn sin(&mut self, x: &Float) -> Float {
        self.angle(x, true, false, false).0
    }
    /// Cosine in radians.
    pub fn cos(&mut self, x: &Float) -> Float {
        self.angle(x, false, true, false).1
    }
    /// Sine and cosine with separately verified final rounding.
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
            // For |x| < 2^-(p+8): |sin(x) - x| < |x|^3/6 < x^2,
            // |tan(x) - x| < |x|^3/2 < x^2, and 0 < 1 - cos(x) < x^2/2 < 2^-(p+1).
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
        if x.adjusted() >= Self::MAX_PRECISION as i64 {
            let z = self.storage();
            return (z.clone(), z);
        }
        let s = if !sine {
            Float::ZERO
        } else if tangent {
            self.unary(x, BinaryReal::tan)
        } else {
            self.unary(x, BinaryReal::sin)
        };
        let c = if cosine {
            self.unary(x, BinaryReal::cos)
        } else {
            Float::ZERO
        };
        (s, c)
    }

    /// Sine of π times the operand, rounded in the context.
    /// At integers the zero has the sign of the operand.
    /// An exact context for an irrational result or exhausted refinement
    /// gives a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    pub fn sin_pi(&mut self, x: &Float) -> Float {
        self.half_turn(x, false)
    }
    /// Cosine of π times the operand, rounded in the context.
    /// At half-integers the zero is positive.
    /// An exact context for an irrational result or exhausted refinement
    /// gives a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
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
        if self.exact {
            return self.storage();
        }
        let cos = cosine ^ reflected;
        // For t = pi*f with 0 < f < 1/4, t < 2^(f.adjusted() + 3), so
        // 0 < 1 - cos(t) < t^2/2 < 2^(2*f.adjusted() + 5) <= 2^(-(p + 1)),
        // strictly inside the half-ULP spacing on the low side of +/-1.
        if cos && 2 * f.adjusted() + 6 <= -(self.precision() as i64) {
            return self.near(&Float::ONE.with_sign(neg), !neg);
        }
        self.refine_turn(neg, |bits, pi| sinc::component(&f, cos, bits, pi))
    }

    /// Exact fractional part of the magnitude.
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
            let angle = if cosine && x.neg && !x.is_zero() {
                BinaryReal::pi()
            } else {
                BinaryReal::pi() / BinaryReal::from(2)
            };
            return self.certified(if !cosine && x.neg { -angle } else { angle });
        }
        // For |x| < 2^-(p+8), 0 < |asin(x) - x| < |x|^3/3 < x^2 < 2^(2(a+1)).
        if !cosine && x.tiny(self) {
            return self.near(x, x.neg);
        }
        self.unary(
            x,
            if cosine {
                BinaryReal::acos
            } else {
                BinaryReal::asin
            },
        )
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
        // Every rounding boundary b (normal, binade transition, or subnormal) writes
        // b = M * 2^b.exp with 1 <= M < 2^(p+1), so 2^b.exp > b / 2^(p+1) (even
        // below 2^k where b = (2^(p+1)-1) * 2^(k-p-1)). Hence r = |y|/x != b gives
        // |r - b|/r > 2^-max(p_y, p_x + p + 1). Meanwhile (r - atan(r))/r < r^2/3 < 2^(1 - 2*gap),
        // so 2*gap > max(p_y, p_x + p) + 4 prevents crossing a boundary; gap > p + 10
        // also keeps r - atan(r) < 2^(r.adjusted()-p-3).
        let p = self.precision() as i64;
        let near = (y.precision() as i64).max(x.precision() as i64 + p) + 4;
        if !special && !x.neg && gap > p + 10 && 2 * gap > near {
            if self.exact {
                return self.storage();
            }
            let mut c = *self;
            c.clear_status();
            let ratio = c.div(y, x);
            if !ratio.is_finite() {
                self.flags |= c.flags;
                return ratio;
            }
            let z = if c.status().contains(Status::INEXACT) {
                // Probe with ACCUMULATOR (emin = -3*MAX_EXPONENT, emax = 3*MAX_EXPONENT)
                // so exact subnormal midpoints at MAX_PRECISION (etiny - 1) fit in range.
                let mut probe = Self::ACCUMULATOR;
                let z = probe.div(y, x);
                if !z.is_finite() {
                    if probe.status().contains(Status::INVALID_OPERATION) {
                        self.flags |= c.flags;
                        return ratio;
                    }
                    return self.storage();
                }
                z
            } else {
                ratio
            };
            // Since 2*gap > y.precision() + 4 and z.precision() <= y.precision(),
            // 0 < |z| - |atan(z)| < 2^(z.exp - 4) < 2^(z.exp - 1). When z lies on or
            // below etiny in the subnormal grid, subtract 2^(z.exp - 1) directly
            // with a sticky tail so MAX_PRECISION never shifts by p guard bits.
            if z.exp < self.etiny() || (z.exp == self.etiny() && z.adjusted() < self.exponents().0)
            {
                if !Self::fits_bits(z.precision().saturating_add(1)) {
                    return self.storage();
                }
                let Some(exp) = z.exp.checked_sub(1) else {
                    return self.storage();
                };
                return self.finish(y.neg, (&z.sig << 1) - 1u8, exp, true);
            }
            return self.near(&z, !y.neg);
        }
        if special {
            let angle = if axis {
                BinaryReal::pi()
            } else if y.is_infinite() && x.is_infinite() {
                BinaryReal::pi() * BinaryReal::from(if x.neg { 3 } else { 1 }) / BinaryReal::from(4)
            } else {
                BinaryReal::pi() / BinaryReal::from(2)
            };
            return self.certified(if y.neg { -angle } else { angle });
        }
        let Ok(base) = BinaryReal::from_exact(x.clone()) else {
            return self.invalid();
        };
        self.unary(y, |v| v.atan2(base))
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
            // For |x| < 2^-(p+8): 0 < cosh(x) - 1 < x^2 < 2^-(p+1) and
            // |sinh(x) - x| < |x|^3/5 < x^2 < 2^(2(a+1)).
            return if cosine {
                self.near(&Float::ONE, false)
            } else {
                self.near(x, x.neg)
            };
        }
        // For t > 0, cosh(t) > exp(t)/2 and sinh(t) > (exp(t) - 1)/2.
        if self.exp_outside_range(x, true, 1, !cosine) {
            return self.extreme(neg, true);
        }
        self.unary(
            x,
            if cosine {
                BinaryReal::cosh
            } else {
                BinaryReal::sinh
            },
        )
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
        // For |x| > (p + 8)/2, 0 < 1 - tanh(|x|) = 2/(e^(2|x|) + 1) < 2*e^-(p+8) < 2^-(p+7) < 2^-(p+1).
        if x.abs() > Float::finite(false, (self.precision() + 8).into(), -1) {
            return self.near(&unit, !x.neg);
        }
        // For |x| < 2^-(p+8), |x - tanh(x)| < |x|^3/3 < x^2 < 2^(2(a+1)).
        if x.tiny(self) {
            return self.near(x, !x.neg);
        }
        self.unary(x, BinaryReal::tanh)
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
        // For |x| < 2^-(p+8), |x - asinh(x)| < |x|^3/6 < x^2 < 2^(2(a+1)).
        if x.tiny(self) {
            return self.near(x, !x.neg);
        }
        self.unary(
            x,
            if cosine {
                BinaryReal::acosh
            } else {
                BinaryReal::asinh
            },
        )
    }

    /// Inverse hyperbolic tangent.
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
        // For |x| < 2^-(p+8), |atanh(x) - x| < |x|^3/2 < x^2 < 2^(2(a+1)).
        if x.tiny(self) {
            return self.near(x, x.neg);
        }
        self.unary(x, BinaryReal::atanh)
    }
}
