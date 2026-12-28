//! Direct compact squares and nonnegative square roots.

use super::{Ball, CompactBall, Context, ConversionError, Decimal, Radius, broad, products};
use crate::{Rounding::Ceiling, Status, interval::directed};

impl Radius {
    /// Divide by two with ceiling at the compact precision and raw floor.
    fn half(self) -> Result<Self, ConversionError> {
        Self::round(5 * u128::from(self.c), self.e - 1)
    }
}

impl CompactBall {
    /// A full decimal enclosure h ± h starts at zero. If compacting h
    /// increases the radius, move the center up to match. The new upper
    /// endpoint is at least 2h. Reject any loss of equality due to limits.
    fn from_zero(ball: Ball<Decimal>, cx: &mut Context) -> Result<Self, ConversionError> {
        debug_assert_eq!(ball.center(), ball.radius());
        let mut out = Self::try_from(ball)?;
        let bound = out.radius();
        if out.center != bound {
            out.center = directed(cx, Ceiling, |c| c.round(&bound))?;
            if out.center != bound {
                return Err(ConversionError::Range);
            }
        }
        Ok(out)
    }

    /// Enclose the square of a single variable. For a nonsingleton
    /// containing zero use [`Ball::square_direct`] with full decimal
    /// bounds and flags, then round its half-width up to a compact value
    /// h and return h ± h. This preserves the exact lower bound zero.
    /// Otherwise use [`Self::mul_direct`] with the same ball twice.
    ///
    /// ```
    /// use numkit::{CompactBall, Context, Decimal};
    ///
    /// let a = CompactBall::new(Decimal::ONE, Decimal::from(3))?;
    /// let y = a.square_direct(&mut Context::new(20)?)?;
    /// assert_eq!(y.center(), &Decimal::from(8));
    /// assert_eq!(y.radius(), Decimal::from(8));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns an error for unrepresentable centers or bounds, including
    /// overflow when raising the center to the compact half-width.
    pub fn square_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.radius.c == 0 || !self.contains(&Decimal::ZERO) {
            return self.mul_direct(self, cx);
        }
        Self::from_zero(Ball::from(self.clone()).square_direct(cx)?, cx)
    }

    /// Retain any recentering from the full decimal kernel. At the
    /// domain boundary both the lower endpoint and its image equal zero.
    fn full_sqrt(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let full = Ball::from(self.clone()).sqrt_direct(cx)?;
        if self.center == self.radius() {
            Self::from_zero(full, cx)
        } else {
            full.try_into()
        }
    }

    /// Enclose the square root of a nonnegative ball a ± r. Use a
    /// half-even center m with error at most e. For a narrow input,
    /// first bound q = r / (m − e) from above. Then √(a − r) ≥ √a − q
    /// and the output radius need only cover
    /// e + r / (2(m − e − q/2)). Both divisions use compact bounds.
    /// A singleton needs only the center error. On these paths only the
    /// center calculation contributes context flags.
    ///
    /// Use [`Ball::sqrt_direct`] with full decimal bounds and flags
    /// for broad inputs or insufficient clearance in the compact proof.
    /// Each required subtraction x − y is broad if y is positive and
    /// its adjusted exponent is at least that of x minus one. A rounded
    /// zero center also selects the fallback for a nonsingleton. When the
    /// input starts at zero, raise both center and radius to the same
    /// compact half-width to keep the output lower endpoint at zero.
    ///
    /// ```
    /// use numkit::{CompactBall, Context, Decimal};
    ///
    /// let a = CompactBall::new(Decimal::from(4), Decimal::new(1, 80))?;
    /// let y = a.sqrt_direct(&mut Context::new(50)?)?;
    /// assert_eq!(y.center(), &Decimal::from(2));
    /// assert!(y.radius() > Decimal::new(25, 82));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A negative lower endpoint raises [`Status::INVALID_OPERATION`] and
    /// returns [`ConversionError::Invalid`]. Unrepresentable centers or
    /// bounds and inexact operations in an unlimited context also fail.
    pub fn sqrt_direct(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.center < self.radius() {
            cx.raise(Status::INVALID_OPERATION);
            return Err(ConversionError::Invalid);
        }
        if broad(&self.center, &self.radius()) {
            return self.full_sqrt(cx);
        }
        let (center, error) = products::center(cx, |c| c.sqrt(&self.center))?;
        let e = Radius::upper(&error)?;
        if self.radius.c == 0 {
            return Ok(Self { center, radius: e });
        }
        // Each test establishes a positive denominator and a nonnegative
        // alignment gap in Radius::units, including at the exponent floor.
        if center.is_zero() || broad(&center, &e.decimal()) {
            return self.full_sqrt(cx);
        }
        let half_q = self.radius.quotient(&center, e)?.half()?;
        let reduction = e.add(half_q)?;
        if broad(&center, &reduction.decimal()) {
            return self.full_sqrt(cx);
        }
        // |√x − √a| = |x − a|/(√x + √a) ≤ r/(2√a − q).
        let spread = self.radius.quotient(&center, reduction)?.half()?;
        Ok(Self {
            center,
            radius: e.add(spread)?,
        })
    }
}

/// A positive spread below the compact floor must round up to one quantum.
#[cfg(test)]
#[test]
fn raw_radius_floor() -> Result<(), ConversionError> {
    let mut cx = Context::new(34).map_err(|_| ConversionError::Invalid)?;
    let quantum = Decimal::from_parts(false, 1u8.into(), super::MIN)?;
    let x = CompactBall::new(Decimal::from(4), quantum.clone())?;
    assert_eq!(x.sqrt_direct(&mut cx)?.radius(), quantum);
    Ok(())
}
