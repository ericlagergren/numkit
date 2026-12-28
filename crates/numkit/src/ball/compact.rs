//! Direct ball arithmetic with a fixed-size upward decimal radius.

mod roots;

use super::{Ball, Context, ConversionError, Decimal, contains, division::broad, products};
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

    /// Leading magnitude, its exponent and whether to allow for an
    /// unread tail. Dropping any tail gives a lower bound on |x|.
    fn prefix(x: &Decimal) -> Result<(u128, i64, bool), ConversionError> {
        if let Some(n) = x.mantissa() {
            return Ok((n, x.exponent(), false));
        }
        let words = x.coefficient_limbs();
        let [low @ .., next, hi] = words.as_slice() else {
            return Err(ConversionError::Invalid);
        };
        let prefix = u128::from(*hi) * u128::from(DecimalUint::RADIX) + u128::from(*next);
        Ok((prefix, x.exponent() + 19 * low.len() as i64, true))
    }

    /// Bound the absolute value of a finite decimal in constant work.
    /// The unseen low words represent strictly less than one unit of
    /// the two-word prefix. Charge the full unit even for zero padding.
    fn upper(x: &Decimal) -> Result<Self, ConversionError> {
        let (prefix, e, tail) = Self::prefix(x)?;
        Self::round(prefix + u128::from(tail), e)
    }

    /// Recover the stored upper bound exactly using inline storage.
    const fn decimal(self) -> Decimal {
        Decimal::raw(false, Small(self.c as u128), self.e)
    }

    /// Ceiling in units of a coarser quantum. A positive contribution
    /// smaller than this quantum costs one unit, even across enormous gaps.
    fn units(self, exponent: i64) -> Result<u64, ConversionError> {
        if self.c == 0 {
            return Ok(0);
        }
        let gap = exponent - self.e;
        debug_assert!(gap >= 0);
        if gap >= DIGITS {
            return Ok(1);
        }
        Ok(self
            .c
            .div_ceil(*TEN.get(gap as usize).ok_or(ConversionError::Range)?))
    }

    /// Align upward at the coarser quantum before adding.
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
        // At a common exponent only a carry can change the quantum.
        Self::finish(a.c + b.units(a.e)?, a.e)
    }

    /// Bound self / (|b| − s) from above for a narrow, nonzero divisor.
    /// Floor the magnitude and subtract the radius rounded up in the
    /// same units. The denominator is a lower bound, never a stored radius.
    fn quotient(self, b: &Decimal, s: Self) -> Result<Self, ConversionError> {
        if self.c == 0 {
            return Ok(self);
        }
        let (prefix, e, _) = Self::prefix(b)?;
        let shift = (compact_digits(prefix) as i64 - DIGITS).max(MIN - e);
        let factor = *POW10
            .get(shift.unsigned_abs() as usize)
            .ok_or(ConversionError::Range)?;
        let head = if shift < 0 {
            prefix * factor
        } else {
            prefix / factor
        };
        // The aligned exponent is max(MIN, adjusted(b) − 17). A nonzero
        // narrow s has adjusted(s) ≤ adjusted(b) − 2, hence s.e ≤ aligned.
        let aligned = e + shift;
        let lower = head
            .checked_sub(u128::from(s.units(aligned)?))
            .filter(|&v| v != 0)
            .ok_or(ConversionError::Range)?;

        // Produce at least 18 quotient digits before upward normalization.
        // The scaled numerator has 18 + digits(lower) ≤ 36 digits.
        let n = u128::from(self.c);
        let places = DIGITS as usize + compact_digits(lower) - compact_digits(n);
        let scaled = n * POW10.get(places).ok_or(ConversionError::Range)?;
        Self::round(scaled.div_ceil(lower), self.e - aligned - places as i64)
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
/// full-precision radius is expensive. Except for the full decimal
/// fallbacks, radius arithmetic uses fixed-size integers and examines at
/// most two leading limbs of a large coefficient.
/// It can widen even an exact decimal written with many trailing zeros.
///
/// The context normally governs only the center, rounded half-even with
/// its rounding error included in the radius. Its flags then track center
/// arithmetic only. Compact radius updates round upward with their own wide
/// exponent range, including for an unlimited context. [`Self::div_direct`],
/// [`Self::square_direct`] and [`Self::sqrt_direct`] document when full
/// decimal bounds and flags apply instead.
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

    /// Enclose the reciprocal of a ball strictly to one side of zero.
    ///
    /// # Errors
    ///
    /// Uses [`Self::div_direct`] with numerator one, including its
    /// broad-divisor fallback, domain checks and arithmetic limits.
    pub fn recip_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self {
            center: Decimal::ONE,
            radius: Radius::ZERO,
        }
        .div_direct(self, cx)
    }

    /// Divide independent balls a ± r and b ± s. For narrow divisors,
    /// let m be the half-even center a/b with rounding error at most e.
    /// The radius bounds e + (r + (|m| + e)s) / (|b| − s) from above.
    /// Only the center calculation contributes context flags.
    ///
    /// If s is nonzero and its adjusted exponent is at least that of b
    /// minus one, use [`Ball::div_direct`] on the stored inputs, then round
    /// its radius upward to compact precision. This avoids cancellation
    /// near zero and recenters broad results. The fallback uses full
    /// decimal bounds and their context limits, flags and traps.
    ///
    /// ```
    /// use numkit::{CompactBall, Context, Decimal};
    ///
    /// let b = CompactBall::new(Decimal::from(2), Decimal::new(1, 30))?;
    /// let r = b.recip_direct(&mut Context::new(40)?)?;
    /// assert_eq!(r.center(), &Decimal::new(5, 1));
    /// assert!(r.radius() > Decimal::new(25, 32));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A divisor containing zero raises [`crate::Status::DIVISION_BY_ZERO`]
    /// and returns [`ConversionError::DivisionByZero`]. Unrepresentable
    /// centers, intermediate radius bounds or directed endpoints also fail.
    pub fn div_direct(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if other.center.is_zero() || broad(&other.center, &other.radius()) {
            let a = Ball::from(self.clone());
            let b = Ball::from(other.clone());
            return a.div_direct(&b, cx)?.try_into();
        }
        let (center, error) = products::center(cx, |c| c.div(&self.center, &other.center))?;
        let e = Radius::upper(&error)?;
        let s = other.radius;
        let top = if s.c == 0 {
            self.radius
        } else {
            self.radius.add(Radius::upper(&center)?.add(e)?.mul(s)?)?
        };
        Ok(Self {
            center,
            radius: top.quotient(&other.center, s)?.add(e)?,
        })
    }
}
