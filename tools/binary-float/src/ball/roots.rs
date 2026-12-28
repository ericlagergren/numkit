//! Norms, nonnegative square roots and fused products of compact balls.

use super::{Ball, Binary, ComplexBox, Context, Error, Mag, TOP};

impl Mag {
    // Smallest compact upper bound on √(x² + y²). Both squares fit
    // in 60 bits. Ceiling the aligned sum before taking the ceiling
    // square root is exact for this purpose, since every integer
    // candidate has an integer square.
    fn norm(self, rhs: Self) -> Result<Self, Error> {
        if self.is_zero() {
            return Ok(rhs);
        }
        if rhs.is_zero() {
            return Ok(self);
        }
        let (x, y) = if self.exponent >= rhs.exponent {
            (self, rhs)
        } else {
            (rhs, self)
        };
        let shift = (2 * (x.exponent - y.exponent)).min(60);
        let a = u64::from(x.mantissa);
        let b = u64::from(y.mantissa);
        let n = a * a + (b * b).div_ceil(1u64 << shift);
        let g = n.isqrt();
        Self::from_parts(g + u64::from(g * g != n), x.exponent)
    }

    // A nonzero midpoint has an odd significand, so conversion to
    // Mag was exact precisely when it had at most 30 bits. Otherwise
    // use the predecessor of the upward bound, allowing for a carry.
    fn floor_abs(x: &Binary) -> Self {
        let mut m = Self::from_abs(x);
        if x.significand.bits() > 30 {
            if m.mantissa == TOP {
                m.mantissa *= 2;
                m.exponent -= 1;
            }
            m.mantissa -= 1;
        }
        m
    }

    // Bound √m − √(m−r) = r / (√m + √(m−r)), which dominates the
    // distance on the other side by concavity. The two integer roots
    // in the denominator are rounded down on the same grid.
    fn sqrt_radius(self, midpoint: &Binary) -> Result<Self, Error> {
        if midpoint.negative {
            return Err(Error::Domain);
        }
        if self.is_zero() {
            return Ok(self);
        }
        let m = Self::floor_abs(midpoint);
        if m.is_zero() || (self.exponent, self.mantissa) > (m.exponent, m.mantissa) {
            return Err(Error::Domain);
        }
        let gap = (m.exponent - self.exponent).min(30);
        let lo = m.mantissa - self.mantissa.div_ceil(1u32 << gap);
        let shift = 29 + (m.exponent - 29).rem_euclid(2);
        let root = |n| (u64::from(n) << shift).isqrt();
        let denominator = root(m.mantissa) + root(lo); // [2^29, 2^31)
        let exponent = (m.exponent - shift) / 2;
        // Keep at least 30 bits before rounding upward to the Mag grid.
        let q = (u64::from(self.mantissa) << 31).div_ceil(denominator);
        Self::from_parts(q, self.exponent - exponent - 31)
    }
}

impl Ball {
    /// Enclose x × y + z with one midpoint rounding. Treat all three
    /// balls as independent, including when an input is repeated.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Range`] on a final midpoint or radius bound
    /// outside the supported range. The exact midpoint product may
    /// exceed the range before cancellation.
    pub fn mul_add(&self, y: &Self, z: &Self, cx: Context) -> Result<Self, Error> {
        let center = cx.mul_add(&self.midpoint, &y.midpoint, &z.midpoint)?;
        let variation = Mag::product_radius(&self.midpoint, self.radius, &y.midpoint, y.radius)?;
        Self::finish(cx, center, variation.checked_add(z.radius)?)
    }

    /// Enclose square roots of the whole input ball, including a lower
    /// endpoint equal to zero.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Domain`] if any part of the ball is negative,
    /// or [`Error::Range`] if a bound overflows.
    pub fn sqrt(&self, cx: Context) -> Result<Self, Error> {
        let radius = self.radius.sqrt_radius(&self.midpoint)?;
        Self::finish(cx, cx.sqrt(&self.midpoint)?, radius)
    }

    /// Enclose √(x² + y²) over the product of two independent balls.
    /// The reverse triangle inequality bounds variation by the
    /// Euclidean norm of their radii.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Range`] on a midpoint or radius overflow.
    pub fn hypot(&self, y: &Self, cx: Context) -> Result<Self, Error> {
        let center = cx.hypot(&self.midpoint, &y.midpoint)?;
        Self::finish(cx, center, self.radius.norm(y.radius)?)
    }
}

impl ComplexBox {
    /// Enclose the absolute values of all points in the rectangle.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Range`] on a midpoint or radius overflow.
    pub fn abs(&self, cx: Context) -> Result<Ball, Error> {
        self.re.hypot(&self.im, cx)
    }
}
