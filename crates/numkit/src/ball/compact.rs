//! Direct ball arithmetic with a fixed-size upward decimal radius.

use super::{Ball, Context, ConversionError, Decimal, contains, products};
use crate::{
    DecimalUint, MAX_EXPONENT, MAX_PRECISION, Small,
    bounded::compact::{POW10, compact_digits},
    limbs::TEN,
};

/// Smallest raw exponent accepted by Decimal constructors.
const MIN: i64 = -MAX_EXPONENT - MAX_PRECISION as i64;

/// Precision of the stored coefficient. Two coefficients add in a u64
/// and multiply in a u128 without overflow.
const DIGITS: i64 = 18;

/// Nonnegative upper bound c × 10^e. Every nonzero coefficient has 18
/// digits unless the exponent has already reached the raw Decimal floor.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Radius {
    /// Unsigned significand.
    c: u64,
    /// Raw exponent, within [MIN, −MIN].
    e: i64,
}

impl Radius {
    /// The unique exact zero.
    const ZERO: Self = Self { c: 0, e: 0 };

    /// Normalize a coefficient, rounding upward once. The input exponent
    /// can be the sum of two raw exponents, well inside i64.
    fn round(c: u128, e: i64) -> Result<Self, ConversionError> {
        if c == 0 {
            return Ok(Self::ZERO);
        }
        let digits = compact_digits(c) as i64;
        let shift = (digits - DIGITS).max(MIN - e);
        let coefficient = if shift >= digits {
            // Even an arbitrarily small positive contribution must survive.
            1
        } else {
            let factor = *POW10
                .get(shift.unsigned_abs() as usize)
                .ok_or(ConversionError::Range)?;
            if shift < 0 {
                c * factor
            } else {
                c.div_ceil(factor)
            }
        };
        Self::finish(coefficient as u64, e + shift)
    }

    /// At most one digit remains to discard. The largest intermediate,
    /// ceil((10^18 - 1)^2 / 10^17), is 10^19 - 19, so rounding this
    /// last digit up cannot cause another carry.
    fn finish(c: u64, e: i64) -> Result<Self, ConversionError> {
        let (c, e) = if c >= 10_u64.pow(18) {
            (c.div_ceil(10), e + 1)
        } else {
            (c, e)
        };
        Decimal::check_exponent(e)?;
        Ok(Self { c, e })
    }

    /// Bound the absolute value of a finite decimal in constant work.
    /// The unseen low words represent strictly less than one unit of
    /// the two-word prefix. Charge the full unit even for zero padding.
    fn upper(x: &Decimal) -> Result<Self, ConversionError> {
        if let Some(n) = x.mantissa() {
            return Self::round(n, x.exponent());
        }
        let words = x.coefficient_limbs();
        let [low @ .., next, hi] = words.as_slice() else {
            return Err(ConversionError::Invalid);
        };
        let prefix = u128::from(*hi) * u128::from(DecimalUint::RADIX) + u128::from(*next);
        Self::round(prefix + 1, x.exponent() + 19 * low.len() as i64)
    }

    /// Recover the stored upper bound exactly using inline storage.
    const fn decimal(self) -> Decimal {
        Decimal::raw(false, Small(self.c as u128), self.e)
    }

    /// Align upward at the coarser quantum. A positive contribution
    /// smaller than this quantum adds one unit, even across enormous gaps.
    fn add(self, other: Self) -> Result<Self, ConversionError> {
        if self.c == 0 {
            return Ok(other);
        }
        if other.c == 0 {
            return Ok(self);
        }
        let (a, b) = if self.e >= other.e {
            (self, other)
        } else {
            (other, self)
        };
        let gap = a.e - b.e;
        let increment = if gap >= DIGITS {
            1
        } else {
            b.c.div_ceil(*TEN.get(gap as usize).ok_or(ConversionError::Range)?)
        };
        // At a common exponent only a carry can change the quantum.
        Self::finish(a.c + increment, a.e)
    }

    /// The full product has at most 36 digits.
    fn mul(self, other: Self) -> Result<Self, ConversionError> {
        let c = u128::from(self.c) * u128::from(other.c);
        let e = self.e + other.e;
        // Normal inputs give 35 or 36 digits. Cut 17 with a fixed
        // divisor, then handle a possible final digit as for addition.
        // Short coefficients and gradual underflow need the general cut.
        if c < 10_u128.pow(34) || e + 17 < MIN {
            return Self::round(c, e);
        }
        Self::finish(c.div_ceil(10_u128.pow(17)) as u64, e + 17)
    }

    /// Zero spread needs no bound on the center magnitude.
    fn scale(self, center: &Decimal) -> Result<Self, ConversionError> {
        if self.c == 0 {
            Ok(self)
        } else {
            self.mul(Self::upper(center)?)
        }
    }
}

/// A finite decimal center with an upward radius of at most 18 digits.
///
/// Use this opt-in alternative to [`Ball<Decimal>`] when carrying a
/// full-precision radius is expensive. Radius arithmetic uses fixed-size
/// integers and examines at most two leading limbs of a large coefficient.
/// It can widen even an exact decimal written with many trailing zeros.
///
/// The context supplied to arithmetic governs only the center, rounded
/// half-even with its rounding error included in the radius. Its flags
/// track center arithmetic only. Radius updates always round upward with
/// their own wide exponent range, including for an unlimited context.
///
/// ```
/// use numkit::{CompactBall, Context, Decimal};
/// let x = CompactBall::new(Decimal::from(2), Decimal::new(1, 500))?;
/// let y = x.mul_direct(&x, &mut Context::new(50)?)?;
/// assert_eq!(y.center(), &Decimal::from(4));
/// assert!(y.radius() > Decimal::new(4, 500));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct CompactBall {
    /// Midpoint, at the caller's working precision.
    center: Decimal,
    /// Bound on the absolute error.
    radius: Radius,
}

impl TryFrom<Ball<Decimal>> for CompactBall {
    type Error = ConversionError;

    fn try_from(ball: Ball<Decimal>) -> Result<Self, ConversionError> {
        Ok(Self {
            center: ball.center,
            radius: Radius::upper(&ball.radius)?,
        })
    }
}

impl From<CompactBall> for Ball<Decimal> {
    fn from(ball: CompactBall) -> Self {
        Self {
            center: ball.center,
            radius: ball.radius.decimal(),
        }
    }
}

impl CompactBall {
    /// Preserve the center and round the nonnegative radius upward.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, strictly negative radii and radii that
    /// overflow the 18-digit format at the largest raw decimal exponent.
    pub fn new(center: Decimal, radius: Decimal) -> Result<Self, ConversionError> {
        Ball::new(center, radius)?.try_into()
    }

    /// Stored decimal center.
    pub const fn center(&self) -> &Decimal {
        &self.center
    }

    /// Exact value of the stored radius, without allocation.
    pub const fn radius(&self) -> Decimal {
        self.radius.decimal()
    }

    /// Exact membership, including both endpoints. Nonfinite points lie outside.
    pub fn contains(&self, point: &Decimal) -> bool {
        contains(&self.center, &self.radius(), point)
    }

    /// A rounded nominal result contributes a separate center error.
    fn enclose(
        cx: &mut Context,
        nominal: impl FnOnce(&mut Context) -> Decimal,
        spread: Radius,
    ) -> Result<Self, ConversionError> {
        let (center, error) = products::center(cx, nominal)?;
        Ok(Self {
            center,
            radius: spread.add(Radius::upper(&error)?)?,
        })
    }

    /// Sum two independent inputs, adding both radii and center error.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers or radius bounds.
    pub fn add_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::enclose(
            cx,
            |c| c.add(&self.center, &b.center),
            self.radius.add(b.radius)?,
        )
    }

    /// Subtract centers, adding both radii and center error.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers or radius bounds.
    pub fn sub_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::enclose(
            cx,
            |c| c.sub(&self.center, &b.center),
            self.radius.add(b.radius)?,
        )
    }

    /// Perturbation of a product around its exact nominal value.
    fn spread(&self, b: &Self) -> Result<Radius, ConversionError> {
        b.radius
            .scale(&self.center)?
            .add(self.radius.scale(&b.center)?)?
            .add(self.radius.mul(b.radius)?)
    }

    /// Multiply independent inputs a ± r and b ± s. The radius covers
    /// |a|s + |b|r + rs and the error of the rounded center product.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers, magnitudes or radius bounds.
    pub fn mul_direct(&self, b: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::enclose(cx, |c| c.mul(&self.center, &b.center), self.spread(b)?)
    }

    /// Enclose `self * b + z` with one final center rounding.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers, magnitudes or radius bounds.
    pub fn fma_direct(
        &self,
        b: &Self,
        z: &Self,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        Self::enclose(
            cx,
            |c| c.fma(&self.center, &b.center, &z.center),
            self.spread(b)?.add(z.radius)?,
        )
    }
}
