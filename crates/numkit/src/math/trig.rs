//! Trigonometric functions and argument reduction in radians.

use num_integer::Integer;
use num_traits::Signed;

use super::{Work, constants::circle};
use crate::{
    BigInt, BigUint, Context, Decimal, Operand, coeff::ten, elementary::Trig as Component,
};

mod certified;
mod half_turn;
mod units;

/// A large radian argument reduced once for all three functions.
pub(crate) struct Reduced {
    /// Fractional digits, independent of the argument's exponent.
    places: usize,
    /// Signed sine in units of 10^-places.
    sin: BigInt,
    /// Signed cosine in units of 10^-places.
    cos: BigInt,
}

impl Reduced {
    /// Fractional digits of the workspace for a target precision.
    pub(super) fn places(precision: usize) -> Option<usize> {
        Some(precision.checked_add(160)?.max(256))
    }

    /// Preserve ample relative precision even after cancellation near an axis.
    pub(crate) fn new(neg: bool, coeff: &BigUint, exp: i64, precision: usize) -> Option<Self> {
        let places = Self::places(precision)?;
        let (q, offset) = super::phase::reduce(coeff, exp, places)?;
        let work = Work::new(places);
        let r = work.mul(&work.rescaled(&offset, places), &(work.pi() >> 1usize));
        let (sin, cos) = work.quadrant(&r, q);
        let sin = work.integer(&sin, places);
        Some(Self {
            places,
            sin: if neg { -sin } else { sin },
            cos: work.integer(&cos, places),
        })
    }

    /// Bound both components in absolute working units. The reduced phase
    /// loses <2 units including any input truncation, and pi is accurate
    /// to a few units. On |r| < 0.8 the Taylor recurrences contract by <1/2 and
    /// cost <8 units per term including
    /// truncating r^2. Each series stops in <= places+2 steps (after
    /// the first two terms each ratio is <1/10). Sine and cosine are
    /// 1-Lipschitz. The bound of 200 units per place covers all of them.
    fn bounds(&self, op: Component) -> Option<(BigInt, BigInt)> {
        let e = 10_000_000_000u64.max(200 * (self.places as u64 + 2));
        match op {
            Component::Sin => Some((&self.sin - e, &self.sin + e)),
            Component::Cos => Some((&self.cos - e, &self.cos + e)),
            Component::Tan => {
                let s = self.sin.abs();
                let c = self.cos.abs();
                if s <= e.into() || c <= e.into() {
                    return None;
                }
                let unit = BigInt::from(ten(self.places));
                let lo = ((&s - e) * &unit).div_floor(&(&c + e));
                let hi = ((s + e) * unit).div_ceil(&(c - e));
                Some(if self.sin.sign() == self.cos.sign() {
                    (lo, hi)
                } else {
                    (-hi, -lo)
                })
            }
        }
    }

    /// Round as `decide` for fixed-width formats. Uncertainty raises
    /// [`crate::Status::INSUFFICIENT_STORAGE`].
    pub(crate) fn round(&self, ctx: &mut Context, op: Component) -> Decimal {
        self.decide(ctx, op).unwrap_or_else(|| ctx.limit())
    }

    /// Round both endpoints with fresh flags. Reject any uncertainty in
    /// sign, last digit, quantum or status. Never leak speculative flags.
    pub(super) fn decide(&self, ctx: &mut Context, op: Component) -> Option<Decimal> {
        let (lo, hi) = self.bounds(op)?;
        let decimal = |v: BigInt| {
            let mut z = Decimal::from(v);
            z.exp = -(self.places as i64);
            z
        };
        ctx.enclosed(decimal(lo), decimal(hi), false)
    }
}

impl Context {
    /// Pi rounded to the current context.
    ///
    /// The general path starts with 16 guard places. An exact context or
    /// unresolved rounding within working precision and storage capacity
    /// signals [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn pi(&mut self) -> Decimal {
        self.constant(|p| circle(p, 1, 1))
    }

    /// Sine of an angle in radians. See [`Self::sin_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn sin(&mut self, x: &impl Operand) -> Decimal {
        self.sin_certified(&x.as_decimal())
    }

    /// Cosine of an angle in radians. See [`Self::cos_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn cos(&mut self, x: &impl Operand) -> Decimal {
        self.cos_certified(&x.as_decimal())
    }

    /// Tangent of an angle in radians. See [`Self::tan_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn tan(&mut self, x: &impl Operand) -> Decimal {
        self.tan_certified(&x.as_decimal())
    }

    /// Sine and cosine in radians with the conditions of both calls.
    /// See [`Self::sin_cos_certified`] for joint certification.
    pub fn sin_cos(&mut self, x: &impl Operand) -> (Decimal, Decimal) {
        self.sin_cos_certified(&x.as_decimal())
    }

    /// Inverse sine in radians. See [`Self::asin_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn asin(&mut self, x: &impl Operand) -> Decimal {
        self.asin_certified(&x.as_decimal())
    }

    /// Inverse cosine in radians. See [`Self::acos_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn acos(&mut self, x: &impl Operand) -> Decimal {
        self.acos_certified(&x.as_decimal())
    }

    /// Inverse tangent in radians. See [`Self::atan_certified`] for a
    /// directed enclosure check in the destination rounding mode.
    pub fn atan(&mut self, x: &impl Operand) -> Decimal {
        self.atan_certified(&x.as_decimal())
    }

    /// Returns the angle of the point `(x, y)` in radians.
    ///
    /// The arguments follow the `atan2(y, x)` convention. The sign
    /// of `y` distinguishes the two sides of the negative real
    /// axis, even when `y` is zero. See [`Self::atan2_certified`] for
    /// a directed check in the destination rounding mode.
    pub fn atan2(&mut self, y: &impl Operand, x: &impl Operand) -> Decimal {
        self.atan2_certified(&y.as_decimal(), &x.as_decimal())
    }
}
