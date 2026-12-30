//! Compact nonnegative bounds for finite binary balls and complex boxes.
//! The midpoint uses the requested context. The radius rounds upward.
//!
//! ```
//! use binary_float_lab::{Context, Round, ball::Ball};
//! let cx = Context::new(53, Round::NearestEven)?;
//! let third = Ball::from_ratio(cx, &1.into(), &3u32.into())?;
//! let three = Ball::point(cx.from_parts(&3.into(), 0)?.value);
//! let product = third.mul(&three, cx)?;
//! assert!(!product.radius.is_zero());
//! # Ok::<(), binary_float_lab::Error>(())
//! ```

mod division;
mod roots;
mod transcendental;

use num_bigint::{BigInt, BigUint};

use super::{Binary, Context, Error, MAX_EXPONENT, Round, Rounded};

/// Inclusive limit on the absolute leading exponent of a nonzero radius.
pub const MAX_MAG_EXPONENT: i32 = 2 * MAX_EXPONENT;

const TOP: u32 = 1 << 29;

/// A nonnegative bound with 30 significant bits. Its value is
/// `significand() * 2^exponent()`. A positive value below the minimum
/// rounds up to that minimum. Overflow returns [`Error::Range`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mag {
    mantissa: u32,
    exponent: i32,
}

impl Mag {
    /// Exact zero, distinct from every positive bound.
    pub const ZERO: Self = Self {
        mantissa: 0,
        exponent: 0,
    };

    /// True exactly for zero.
    pub const fn is_zero(self) -> bool {
        self.mantissa == 0
    }

    /// Zero or a 30-bit positive integer.
    pub const fn significand(self) -> u32 {
        self.mantissa
    }

    /// Scale exponent of the integer significand.
    pub const fn exponent(self) -> i32 {
        self.exponent
    }

    /// Round `n * 2^exponent` upward, including a possible carry.
    pub fn from_parts(n: u64, exponent: i32) -> Result<Self, Error> {
        if n == 0 {
            return Ok(Self::ZERO);
        }
        let shift = 64 - n.leading_zeros() as i32 - 30;
        let mut e = i64::from(exponent) + i64::from(shift);
        let mut m = if shift > 0 {
            n.div_ceil(1u64 << shift)
        } else {
            n << -shift
        } as u32;
        if m == 2 * TOP {
            m = TOP;
            e += 1;
        }
        if e + 29 > i64::from(MAX_MAG_EXPONENT) {
            return Err(Error::Range);
        }
        if e + 29 < -i64::from(MAX_MAG_EXPONENT) {
            return Ok(Self {
                mantissa: TOP,
                exponent: -MAX_MAG_EXPONENT - 29,
            });
        }
        Ok(Self {
            mantissa: m,
            exponent: e as i32,
        })
    }

    /// Upper bound on a midpoint magnitude. Inspect at most the two
    /// most significant 32-bit words. Every nonzero [`Binary`] has an
    /// odd significand, so any words omitted contain a set bit.
    pub fn from_abs(x: &Binary) -> Self {
        let mut words = x.significand.iter_u32_digits().rev();
        let Some(top) = words.next() else {
            return Self::ZERO;
        };
        let mut n = u64::from(top);
        if let Some(next) = words.next() {
            n = (n << 32) | u64::from(next);
        }
        let omitted = words.len() as i32;
        n |= u64::from(omitted != 0);
        // A carry can increase the leading exponent by one. Even then
        // the result fits in the wider radius range.
        Self::from_parts(n, x.exponent + 32 * omitted).unwrap()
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

    // A nonnegative difference rounded down in units of the larger
    // operand. None means the subtraction would be negative.
    fn difference_units(self, rhs: Self) -> Option<u32> {
        if rhs.is_zero() {
            return Some(self.mantissa);
        }
        if self.is_zero() || (self.exponent, self.mantissa) < (rhs.exponent, rhs.mantissa) {
            return None;
        }
        let gap = (self.exponent - rhs.exponent).min(30);
        Some(self.mantissa - rhs.mantissa.div_ceil(1u32 << gap))
    }

    /// Add with upward rounding and bounded alignment.
    pub fn checked_add(self, rhs: Self) -> Result<Self, Error> {
        if self.is_zero() {
            return Ok(rhs);
        }
        if rhs.is_zero() {
            return Ok(self);
        }
        let (a, b) = if self.exponent >= rhs.exponent {
            (self, rhs)
        } else {
            (rhs, self)
        };
        // Beyond 30 places, any nonzero smaller operand contributes
        // exactly one unit when rounded up at the scale of a.
        let shift = (a.exponent - b.exponent).min(30);
        let aligned = b.mantissa.div_ceil(1u32 << shift);
        Self::from_parts(u64::from(a.mantissa + aligned), a.exponent)
    }

    /// Multiply with one exact 60-bit product and upward rounding.
    pub fn checked_mul(self, rhs: Self) -> Result<Self, Error> {
        Self::from_parts(
            u64::from(self.mantissa) * u64::from(rhs.mantissa),
            self.exponent + rhs.exponent,
        )
    }

    /// Bound variation around the exact product of the midpoints.
    /// Add the rounding error of that product separately, as in [`Ball::mul`].
    pub fn product_radius(x: &Binary, rx: Self, y: &Binary, ry: Self) -> Result<Self, Error> {
        let a = Self::from_abs(x).checked_mul(ry)?;
        let b = Self::from_abs(y).checked_mul(rx)?;
        a.checked_add(b)?.checked_add(rx.checked_mul(ry)?)
    }
}

/// Closed interval from `midpoint − radius` to `midpoint + radius`.
/// All operations fail on a midpoint or radius overflow or a nonzero
/// midpoint below the finite binary range.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ball {
    /// Center of the interval.
    pub midpoint: Binary,
    /// Upward bound on the distance to the center.
    pub radius: Mag,
}

impl Ball {
    /// Exact singleton for a value already represented in binary.
    pub const fn point(midpoint: Binary) -> Self {
        Self {
            midpoint,
            radius: Mag::ZERO,
        }
    }

    /// Enclose an exact signed ratio, including conversion error.
    pub fn from_ratio(cx: Context, n: &BigInt, d: &BigUint) -> Result<Self, Error> {
        Self::finish(cx, cx.from_ratio(n, d)?, Mag::ZERO)
    }

    // There are no subnormals in the lab. When inexact the rounded value
    // is nonzero. Its binade gives a spacing bound on both sides, even
    // after a carry across a power of two.
    fn finish(cx: Context, rounded: Rounded, mut radius: Mag) -> Result<Self, Error> {
        let midpoint = rounded.value;
        if !rounded.relation.is_eq() {
            let leading = midpoint.exponent + midpoint.significand.bits() as i32 - 1;
            let unit = leading + 1 - cx.bits as i32;
            let half = i32::from(cx.mode == Round::NearestEven);
            radius = radius.checked_add(Mag::from_parts(1, unit - half)?)?;
        }
        Ok(Self { midpoint, radius })
    }

    /// Enclose a sum, accounting for the rounded midpoint.
    pub fn add(&self, rhs: &Self, cx: Context) -> Result<Self, Error> {
        let center = cx.add(&self.midpoint, &rhs.midpoint)?;
        Self::finish(cx, center, self.radius.checked_add(rhs.radius)?)
    }

    /// Enclose a difference, treating the arguments as independent.
    pub fn sub(&self, rhs: &Self, cx: Context) -> Result<Self, Error> {
        let center = cx.sub(&self.midpoint, &rhs.midpoint)?;
        Self::finish(cx, center, self.radius.checked_add(rhs.radius)?)
    }

    /// Enclose a product, including the cross term of the two radii.
    pub fn mul(&self, rhs: &Self, cx: Context) -> Result<Self, Error> {
        let center = cx.mul(&self.midpoint, &rhs.midpoint)?;
        let radius = Mag::product_radius(&self.midpoint, self.radius, &rhs.midpoint, rhs.radius)?;
        Self::finish(cx, center, radius)
    }
}

/// Cartesian product of two independent real enclosures.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComplexBox {
    /// Interval of real coordinates.
    pub re: Ball,
    /// Interval of imaginary coordinates.
    pub im: Ball,
}

impl ComplexBox {
    /// Enclose the complex product using four real ball products.
    pub fn mul(&self, rhs: &Self, cx: Context) -> Result<Self, Error> {
        let ac = self.re.mul(&rhs.re, cx)?;
        let bd = self.im.mul(&rhs.im, cx)?;
        let ad = self.re.mul(&rhs.im, cx)?;
        let bc = self.im.mul(&rhs.re, cx)?;
        Ok(Self {
            re: ac.sub(&bd, cx)?,
            im: ad.add(&bc, cx)?,
        })
    }
}
