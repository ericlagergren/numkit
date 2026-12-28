//! A quotient encloses every pair of independent numerator and
//! denominator values. Only a denominator separated from zero is valid.

use num_bigint::BigUint;
use num_traits::ToPrimitive;

use super::{Ball, Binary, Context, Error, Mag};

impl Mag {
    // Positive lower bound on |y| - r. The radius exponent range
    // includes every possible low bit of a nonzero midpoint.
    pub(super) fn gap(self, y: &Binary) -> Result<Self, Error> {
        let m = Self::floor_abs(y);
        if m.is_zero() {
            return Err(Error::DivisionByZero);
        }
        let units = m.difference_units(self).ok_or(Error::DivisionByZero)?;
        if units > 0 {
            // At most 30 bits, so normalizing this integer is exact.
            return Self::from_parts(u64::from(units), m.exponent);
        }
        // The compact subtraction lost the gap, or the ball touches
        // zero. The leading exponents now differ by at most one, so
        // aligning an 8192-bit midpoint and a 30-bit radius takes at
        // most 8192 bits. The difference can be below Binary's range.
        let e = y.exponent.min(self.exponent);
        let a = &y.significand << (y.exponent - e) as u32;
        let b = BigUint::from(self.mantissa) << (self.exponent - e) as u32;
        if a <= b {
            return Err(Error::DivisionByZero);
        }
        let difference = a - b;
        let drop = difference.bits().saturating_sub(30);
        let n = (difference >> drop).to_u64().ok_or(Error::Range)?;
        Self::from_parts(n, e + drop as i32)
    }

    // Upper bound on a × b / d for d > 0, without rounding or range
    // checking an intermediate product. The shifted numerator fits in
    // 61 bits and a nonzero quotient has at least 30 significant bits.
    pub(super) fn product_over(self, b: Self, d: Self) -> Result<Self, Error> {
        let n = (u64::from(self.mantissa) * u64::from(b.mantissa)) << 1;
        let q = n.div_ceil(u64::from(d.mantissa));
        Self::from_parts(q, self.exponent + b.exponent - d.exponent - 1)
    }
}

impl Ball {
    /// Enclose the quotient of two independent balls. An exact
    /// subtraction resolves a positive divisor gap hidden by radius
    /// rounding, even below the midpoint exponent range.
    ///
    /// # Errors
    ///
    /// A divisor containing zero returns [`Error::DivisionByZero`].
    /// An out-of-range rounded midpoint or an overflowing radius
    /// bound returns [`Error::Range`].
    pub fn div(&self, y: &Self, cx: Context) -> Result<Self, Error> {
        let gap = y.radius.gap(&y.midpoint)?;
        let rounded = cx.div(&self.midpoint, &y.midpoint)?;
        let mut result = Self::finish(cx, rounded, Mag::ZERO)?;
        // At this point result.radius is the local midpoint error E.
        // Bound the exact midpoint quotient by Q = |rounded| + E.
        // The final radius is E + rx/gap + Q × ry/gap.
        let q = Mag::from_abs(&result.midpoint).checked_add(result.radius)?;
        let a = self.radius.product_over(Mag::from_parts(1, 0)?, gap)?;
        let b = q.product_over(y.radius, gap)?;
        result.radius = result.radius.checked_add(a.checked_add(b)?)?;
        Ok(result)
    }

    /// Enclose the reciprocal of every point in this ball.
    ///
    /// # Errors
    ///
    /// Returns [`Error::DivisionByZero`] if the ball contains zero,
    /// or [`Error::Range`] on a midpoint range or radius overflow.
    pub fn recip(&self, cx: Context) -> Result<Self, Error> {
        let one = cx.from_parts(&1.into(), 0)?.value;
        Self::point(one).div(self, cx)
    }
}
