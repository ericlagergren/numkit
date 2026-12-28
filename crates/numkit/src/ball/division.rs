//! Direct quotients and square roots of finite decimal balls.
//!
//! Bound the residual at the actual rounded center with one fused
//! operation rounded away from zero. Near a singularity the derivative
//! changes quickly. Recenter those results from the two limiting values.

use super::{Ball, Ceiling, Context, ConversionError, Decimal, Floor, Rounding, directed};
use crate::{MAX_PRECISION, Status};

/// Temporary exponents use the full working range, so a small residual
/// survives even when its unscaled value would underflow in the destination.
/// Guard digits reduce excess width only. Directed rounding proves the bounds.
pub(super) fn guarded<T, C: crate::FloatContext>(
    cx: &mut C,
    f: impl FnOnce(&mut C, &mut C) -> Result<T, ConversionError>,
) -> Result<T, ConversionError> {
    let mut work = if cx.is_unlimited() {
        C::UNLIMITED
    } else {
        C::new((cx.precision() + 4).min(MAX_PRECISION)).map_err(|_| ConversionError::Range)?
    };
    let result = f(cx, &mut work);
    cx.raise(work.status());
    result
}

/// Recenter when the radius is within one decade of the center's
/// leading position. Both proofs remain valid on either side of this cutoff.
pub(super) const fn broad(center: &Decimal, radius: &Decimal) -> bool {
    !radius.is_zero() && radius.adjusted() >= center.adjusted() - 1
}

/// Enclose [lo,hi] without rounding their sum before halving it. The
/// larger distance to the rounded midpoint includes its rounding error.
fn recenter(
    cx: &mut Context,
    lo: &Decimal,
    hi: &Decimal,
) -> Result<Ball<Decimal>, ConversionError> {
    const HALF: Decimal = Decimal::new(5, 1);
    let m = directed(cx, Rounding::HalfEven, |c| {
        c.mul_add_mul(lo, &HALF, hi, &HALF)
    })?;
    let left = directed(cx, Ceiling, |c| c.sub(&m, lo))?;
    let right = directed(cx, Ceiling, |c| c.sub(hi, &m))?;
    Ball::cover(m, left, right)
}

/// An upper bound on |a−mb|, including cancellation and either sign
/// of a residual below the smallest positive subnormal.
fn residual(
    work: &mut Context,
    a: &Decimal,
    m: &Decimal,
    b: &Decimal,
) -> Result<Decimal, ConversionError> {
    Ok(directed(work, Rounding::Up, |c| c.fma(&-m, b, a))?.abs())
}

impl Ball<Decimal> {
    /// Enclose the reciprocal by [`Self::div_direct`] with numerator one.
    /// The divisor must lie strictly to one side of zero.
    ///
    /// # Errors
    ///
    /// See [`Self::div_direct`] for domain, arithmetic and precision limits.
    pub fn recip_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(Decimal::ONE, Decimal::ZERO)?.div_direct(self, cx)
    }

    /// Enclose a quotient of independent values in two decimal balls.
    ///
    /// With inputs `a ± r`, `b ± s` and rounded center `m`, every quotient
    /// differs from `m` by at most `(|a−mb| + r + |m|s) / (|b|−s)`.
    /// The denominator bound rounds down and must be strictly positive.
    /// Near zero the quotient can be asymmetric, so a broad divisor uses
    /// its two extreme magnitudes to bound and recenter the result.
    ///
    /// Center and radius use the caller's precision and exponent bounds.
    /// Temporary bounds use the full decimal exponent range and up to
    /// four extra digits, capped at [`MAX_PRECISION`]. Exact contexts
    /// continue to require exact arithmetic. All arithmetic flags merge
    /// into `cx`, without changing its traps or rounding direction.
    ///
    /// # Errors
    ///
    /// A divisor containing zero raises [`Status::DIVISION_BY_ZERO`] and
    /// returns [`ConversionError::DivisionByZero`]. A positive lower bound
    /// that rounds down to zero returns [`ConversionError::Range`].
    /// Unrepresentable bounds and failed arithmetic also return errors.
    pub fn div_direct(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        let (a, r) = (&self.center, &self.radius);
        let (b, s) = (&other.center, &other.radius);
        let magnitude = b.abs();
        if &magnitude <= s {
            cx.raise(Status::DIVISION_BY_ZERO);
            return Err(ConversionError::DivisionByZero);
        }
        guarded(cx, |cx, work| {
            // For a singleton the magnitude itself is an exact lower bound.
            // Subtracting zero at a distant quantum could force an exact
            // context to pad the coefficient by trillions of places.
            let near = if s.is_zero() {
                magnitude.clone()
            } else {
                directed(work, Floor, |c| c.sub(&magnitude, s))?
            };
            if near.is_zero() {
                return Err(ConversionError::Range);
            }
            if broad(b, s) {
                // Orient the divisor positively. For a nonnegative numerator
                // the minimum uses the far end. For a negative numerator
                // the maximum does. A numerator spanning zero uses neither.
                let a = if b.is_sign_negative() { -a } else { a.clone() };
                // A singleton needs no alignment with the zero radius,
                // whose exponent can be far below the numerator's.
                let (lo, hi) = if r.is_zero() {
                    (a.clone(), a)
                } else {
                    (
                        directed(work, Floor, |c| c.sub(&a, r))?,
                        directed(work, Ceiling, |c| c.add(&a, r))?,
                    )
                };
                let far = if lo > Decimal::ZERO || hi < Decimal::ZERO {
                    directed(work, Ceiling, |c| c.add(&magnitude, s))?
                } else {
                    near.clone()
                };
                let lower = if lo > Decimal::ZERO { &far } else { &near };
                let upper = if hi < Decimal::ZERO { &far } else { &near };
                let left = directed(work, Floor, |c| c.div(&lo, lower))?;
                let right = directed(work, Ceiling, |c| c.div(&hi, upper))?;
                return recenter(cx, &left, &right);
            }
            let m = directed(cx, Rounding::HalfEven, |c| c.div(a, b))?;
            let error = residual(work, a, &m, b)?;
            if error.is_zero() && r.is_zero() && s.is_zero() {
                return Self::new(m, Decimal::ZERO);
            }
            let spread = directed(work, Ceiling, |c| c.fma(&m.abs(), s, r))?;
            let top = directed(work, Ceiling, |c| c.add(&error, &spread))?;
            let radius = directed(cx, Ceiling, |c| c.div(&top, &near))?;
            Self::new(m, radius)
        })
    }

    /// Enclose nonnegative square roots, using the same temporary precision
    /// and status policy as [`Self::div_direct`].
    ///
    /// For a rounded root `m` and any `x` in `a ± r`, the identity
    /// `|√x − m| = |x − m²| / (√x + m)` gives an upper bound
    /// `(|a − m²| + r) / (√(a−r) + m)` when the denominator is positive.
    /// Wide inputs use the two extreme roots. At a zero lower endpoint
    /// the upward-rounded half of the upper root serves as both center
    /// and radius, keeping the lower endpoint exactly zero.
    ///
    /// # Errors
    ///
    /// A negative lower endpoint raises [`Status::INVALID_OPERATION`] and
    /// returns [`ConversionError::Invalid`]. Unrepresentable bounds and
    /// failed arithmetic also return errors.
    pub fn sqrt_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let (a, r) = (&self.center, &self.radius);
        if a < r {
            cx.raise(Status::INVALID_OPERATION);
            return Err(ConversionError::Invalid);
        }
        guarded(cx, |cx, work| {
            if broad(a, r) {
                let hi = directed(work, Ceiling, |c| c.add(a, r))?;
                let upper = directed(work, Ceiling, |c| c.sqrt_round(&hi, Ceiling))?;
                let lo = directed(work, Floor, |c| c.sub(a, r))?;
                if lo.is_zero() {
                    let half = directed(cx, Ceiling, |c| c.mul(&upper, &Decimal::new(5, 1)))?;
                    return Self::new(half.clone(), half);
                }
                let lower = directed(work, Floor, |c| c.sqrt_round(&lo, Floor))?;
                return recenter(cx, &lower, &upper);
            }
            let m = directed(cx, Rounding::HalfEven, |c| c.sqrt(a))?;
            if m.is_zero() {
                // A nonzero radicand can have a rounded root of zero.
                let hi = directed(work, Ceiling, |c| c.add(a, r))?;
                let radius = directed(cx, Ceiling, |c| c.sqrt_round(&hi, Ceiling))?;
                return Self::new(m, radius);
            }
            let error = residual(work, a, &m, &m)?;
            if error.is_zero() && r.is_zero() {
                return Self::new(m, Decimal::ZERO);
            }
            let top = directed(work, Ceiling, |c| c.add(&error, r))?;
            let lo = directed(work, Floor, |c| c.sub(a, r))?;
            let lower = directed(work, Floor, |c| c.sqrt_round(&lo, Floor))?;
            let bottom = directed(work, Floor, |c| c.add(&lower, &m))?;
            let radius = directed(cx, Ceiling, |c| c.div(&top, &bottom))?;
            Self::new(m, radius)
        })
    }
}
