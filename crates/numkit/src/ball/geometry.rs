//! Exact set comparisons and outward interval results for balls.
use core::cmp::Ordering;

use Edge::{Lower, Upper};

use super::{Ball, Ceiling, ConversionError, FloatContext, Floor, Interval, directed, sum_sign};
use crate::{Arithmetic, Inspect};

/// Coefficient of the radius in an endpoint.
enum Edge {
    Lower = -1,
    Upper = 1,
}

/// Compare two exact endpoints without constructing either sum,
/// even when centers and radii have widely separated exponents.
fn compare<T: Arithmetic + Inspect>(a: &Ball<T>, x: Edge, b: &Ball<T>, y: Edge) -> Ordering {
    sum_sign([
        (&a.center, 1),
        (&a.radius, x as i32),
        (&b.center, -1),
        (&b.radius, -(y as i32)),
    ])
}

/// A zero operand carries no geometric uncertainty. Round its partner
/// directly so a distant zero exponent cannot force an exact operation
/// to allocate an enormous coefficient just to preserve trailing zeros.
fn endpoint<T: Arithmetic>(
    ball: &Ball<T>,
    edge: Edge,
    cx: &mut impl FloatContext<Value = T>,
) -> Result<T, ConversionError> {
    let mode = match edge {
        Lower => Floor,
        Upper => Ceiling,
    };
    directed(cx, mode, |c| {
        if ball.is_singleton() {
            return c.round(&ball.center);
        }
        match edge {
            Lower if ball.center.is_zero() => c.minus(&ball.radius),
            Upper if ball.center.is_zero() => c.round(&ball.radius),
            Lower => c.sub(&ball.center, &ball.radius),
            Upper => c.add(&ball.center, &ball.radius),
        }
    })
}

/// Round only the selected endpoints. An unselected endpoint might
/// overflow or require an exact sum beyond the caller's storage limit.
fn enclose<T: Arithmetic + crate::Convert>(
    left: &Ball<T>,
    right: &Ball<T>,
    cx: &mut impl FloatContext<Value = T>,
) -> Result<Interval<T>, ConversionError> {
    Interval::new(endpoint(left, Lower, cx)?, endpoint(right, Upper, cx)?)
}

impl<T: Arithmetic + Inspect + crate::Convert> Ball<T> {
    /// Whether every point of `other` belongs to this closed ball.
    /// A shared boundary is included. The comparison is exact and
    /// requires no allocation or rounding context.
    pub fn contains_ball(&self, other: &Self) -> bool {
        // Test the farthest edge of other. For a center to our left,
        // covering that edge means r >= (center - other.center) + other.radius.
        if self.center >= other.center {
            compare(self, Lower, other, Lower).is_le()
        } else {
            compare(self, Upper, other, Upper).is_ge()
        }
    }

    /// Whether the balls have at least one common point. Touching counts
    /// as overlap. The comparison is exact and requires no allocation.
    pub fn overlaps(&self, other: &Self) -> bool {
        // Only the two facing endpoints can separate the balls.
        if self.center <= other.center {
            compare(self, Upper, other, Lower).is_ge()
        } else {
            compare(self, Lower, other, Upper).is_le()
        }
    }

    /// Enclose the smallest closed interval containing both balls.
    /// Select the exact outer endpoints, then round the lower endpoint
    /// down and the upper endpoint up. Accumulate their flags in `cx`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if a selected endpoint overflows
    /// or exceeds available arithmetic storage.
    pub fn hull_with(
        &self,
        other: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Interval<T>, ConversionError> {
        let left = if compare(self, Lower, other, Lower).is_le() {
            self
        } else {
            other
        };
        let right = if compare(self, Upper, other, Upper).is_ge() {
            self
        } else {
            other
        };
        enclose(left, right, cx)
    }

    /// Enclose all points common to both balls. Return `None` without
    /// changing `cx` exactly when the balls are disjoint, even if their
    /// outward-rounded intervals would overlap. For a nonempty result
    /// only the two selected endpoints contribute flags. Outward rounding
    /// may widen even a single shared point.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal, Interval};
    /// let a = Ball::new(Decimal::from(1), Decimal::ONE)?;
    /// let b = Ball::new(Decimal::from(3), Decimal::ONE)?;
    /// let mut cx = Context::new(8)?;
    /// assert!(a.overlaps(&b));
    /// assert!(!a.contains_ball(&b));
    /// assert_eq!(a.intersection_with(&b, &mut cx)?, Some(Interval::singleton(Decimal::from(2))?));
    /// assert_eq!(a.hull_with(&b, &mut cx)?, Interval::new(Decimal::ZERO, Decimal::from(4))?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if a selected endpoint overflows
    /// or exceeds available arithmetic storage.
    pub fn intersection_with(
        &self,
        other: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Option<Interval<T>>, ConversionError> {
        if !self.overlaps(other) {
            return Ok(None);
        }
        let left = if compare(self, Lower, other, Lower).is_ge() {
            self
        } else {
            other
        };
        let right = if compare(self, Upper, other, Upper).is_le() {
            self
        } else {
            other
        };
        enclose(left, right, cx).map(Some)
    }
}
