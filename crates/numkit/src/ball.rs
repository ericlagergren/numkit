//! Symmetric bounds in center-radius form.
//!
//! Operators pass through closed intervals. Decimal balls also provide
//! direct arithmetic with explicit contexts. In either case the radius
//! must include the error of the rounded center.

use core::fmt;

#[cfg(feature = "apd")]
mod compact;
#[cfg(feature = "apd")]
pub use compact::CompactBall;
mod functions;
#[cfg(feature = "apd")]
mod geometry;

#[cfg(feature = "apd")]
use crate::interval::directed;
use crate::{
    Arithmetic, ConversionError, DecimalExpRound, Interval, IntervalEndpoint, Mean,
    Rounding::{Ceiling, Floor},
    operators::{accumulate, check, negate, one, operators},
};
#[cfg(feature = "apd")]
use crate::{Context, Decimal, Rounding};
#[cfg(feature = "apd")]
use crate::{Convert, FloatContext, Status};

/// The closed interval from `center - radius` to `center + radius`.
///
/// The center and radius are finite and the radius is nonnegative.
/// Operators enclose operands with outward-rounded intervals, then round
/// the midpoint and widen the radius to cover both endpoints. Recentering
/// can give a wider range than carrying an [`Interval`] directly.
/// With `alloc`, the `*_direct` methods on decimal balls can retain small
/// uncertainties that would be lost when forming endpoints.
///
/// ```
/// use numkit::{Ball, Fixed64};
/// type Cents = Fixed64<2>;
/// let price = Ball::new(Cents::from_raw(500), Cents::from_raw(2))?;
/// let count = Ball::new(Cents::from_raw(300), Cents::ZERO)?;
/// let cost = price.try_mul(count)?;
/// assert_eq!(cost.into_parts(), (Cents::from_raw(1500), Cents::from_raw(6)));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[must_use]
pub struct Ball<T> {
    /// Center of the enclosure.
    center: T,
    /// Maximum distance from the center.
    radius: T,
}

// Enclose every result, rounding outward. Overflow and a divisor enclosure
// that contains zero panic.
operators! {
    [T: IntervalEndpoint + Mean] Ball<T>, [];
    + |a, b| check(a.try_add(*b));
    - |a, b| check(a.try_sub(*b));
    * |a, b| check(a.try_mul(*b));
    / |a, b| check(a.try_div(*b));
}
negate!([T: Arithmetic] Ball<T>, []; |a| check(Ball::new(check(a.center.try_neg()), a.radius.clone())));
accumulate!([T: IntervalEndpoint + Mean] Ball<T>, []; check(Self::new(T::ORIGIN, T::ORIGIN)), check(Self::new(one(), T::ORIGIN)));

// Sums and products are exact. Quotients use the default precision.
#[cfg(feature = "apd")]
operators! {
    [] Ball<Decimal>, [];
    + |a, b| check(a.add_with(b, &mut { Context::UNLIMITED }));
    - |a, b| check(a.sub_with(b, &mut { Context::UNLIMITED }));
    * |a, b| check(a.mul_with(b, &mut { Context::UNLIMITED }));
    / |a, b| check(a.div_with(b, &mut { Context::DEFAULT }));
}
#[cfg(feature = "apd")]
accumulate!([] Ball<Decimal>, []; check(Self::new(Decimal::ZERO, Decimal::ZERO)), check(Self::new(Decimal::ONE, Decimal::ZERO)));

impl<T: Arithmetic> Ball<T> {
    /// Create a symmetric enclosure. Even if both inputs fit, its endpoints
    /// may exceed the finite range when converted to an interval.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values and strictly negative radii.
    pub fn new(center: T, radius: T) -> Result<Self, ConversionError> {
        if !center.is_finite() || !radius.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if radius.is_sign_negative() && !radius.is_zero() {
            return Err(ConversionError::Invalid);
        }
        Ok(Self { center, radius })
    }

    /// Center of the enclosure.
    pub const fn center(&self) -> &T {
        &self.center
    }

    /// Maximum absolute distance from the center.
    pub const fn radius(&self) -> &T {
        &self.radius
    }

    /// Take the center and radius without cloning.
    pub fn into_parts(self) -> (T, T) {
        (self.center, self.radius)
    }

    /// Whether the enclosure represents exactly one value.
    pub fn is_singleton(&self) -> bool {
        self.radius.is_zero()
    }

    /// Cover both distances, including any error in the rounded center.
    fn cover(center: T, left: T, right: T) -> Result<Self, ConversionError> {
        Self::new(center, if left > right { left } else { right })
    }
}

/// Compare a sum of signed finite terms with zero. Each sign is ±1.
/// After processing a position, every remaining suffix has magnitude
/// strictly less than one unit there. Thus a prefix of magnitude N settles
/// the sign. Advance through empty places only until the prefix dominates
/// the remaining digits. In binary one empty place may be insufficient.
pub(crate) fn sum_sign<T: Arithmetic + crate::Inspect, const N: usize>(
    terms: [(&T, i32); N],
) -> core::cmp::Ordering {
    const { assert!(N > 0 && N <= 10) };
    let mut terms = terms.map(|(x, sign)| {
        let sign = if x.is_sign_negative() { -sign } else { sign };
        (x.adjusted(), T::iter_digits(x), sign)
    });
    let mut prefix = 0i32;
    let mut previous: Option<i64> = None;
    while let Some(pos) = terms
        .iter()
        .filter(|(_, digits, _)| digits.len() != 0)
        .map(|(pos, _, _)| *pos)
        .max()
    {
        if prefix != 0
            && let Some(prev) = previous
        {
            for _ in pos..prev {
                prefix *= i32::from(T::RADIX);
                if prefix.abs() >= N as i32 * i32::from(T::RADIX) {
                    return prefix.cmp(&0);
                }
            }
        }
        for (place, digits, sign) in &mut terms {
            if *place == pos
                && let Some(digit) = digits.next()
            {
                prefix += i32::from(digit) * *sign;
                *place -= 1;
            }
        }
        if prefix.abs() >= N as i32 {
            break;
        }
        previous = Some(pos);
    }
    prefix.cmp(&0)
}

/// Exact membership for a full or compact radius.
fn contains<T: Arithmetic + crate::Inspect>(center: &T, radius: &T, point: &T) -> bool {
    if !point.is_finite() {
        return false;
    }
    let (large, small) = if point >= center {
        (point, center)
    } else {
        (center, point)
    };
    sum_sign([(large, 1), (small, -1), (radius, -1)]).is_le()
}

impl<T: Arithmetic + crate::Inspect> Ball<T> {
    /// Whether the point lies in the closed ball. The comparison is exact
    /// even when a rounded endpoint would overflow or widen the ball.
    /// Infinities and NaNs are outside every finite ball.
    pub fn contains(&self, point: &T) -> bool {
        contains(&self.center, &self.radius, point)
    }

    /// Number of full radix orders by which the magnitude of the center
    /// exceeds the radius, or `None` for an exact point (even exact zero).
    ///
    /// For a positive radius this is the largest positive integer `k` with
    /// `radius * radix^k <= |center|`, or zero if no such integer exists.
    /// It measures relative radius, not the common digits of the endpoints.
    pub fn relative_accuracy_digits(&self) -> Option<u64> {
        if self.is_singleton() {
            return None;
        }
        let gap = self.center.adjusted() - self.radius.adjusted();
        if self.center.is_zero() || gap <= 0 {
            return Some(0);
        }
        // Compare normalized significands, ignoring redundant trailing zeros.
        let a = self
            .center
            .iter_digits()
            .take(self.center.significant_digits());
        let b = self
            .radius
            .iter_digits()
            .take(self.radius.significant_digits());
        Some(gap as u64 - u64::from(a.cmp(b).is_lt()))
    }
}

impl<T: IntervalEndpoint> Ball<T> {
    /// Enclose the ball in a closed interval.
    ///
    /// # Errors
    ///
    /// Both endpoints must fit the format.
    pub fn try_interval(self) -> Result<Interval<T>, ConversionError> {
        Interval::new(
            self.center.sum_bound(self.radius, true, Floor)?,
            self.center.sum_bound(self.radius, false, Ceiling)?,
        )
    }
}

impl<T: IntervalEndpoint + Mean> Ball<T> {
    /// Round the midpoint to nearest even and round the radius upward.
    ///
    /// # Errors
    ///
    /// The midpoint and radius must fit the format.
    pub fn try_from_interval(interval: Interval<T>) -> Result<Self, ConversionError> {
        let (lo, hi) = interval.bounds();
        let center = T::try_mean(&[lo, hi])?;
        Self::cover(
            center,
            center.sum_bound(lo, true, Ceiling)?,
            hi.sum_bound(center, true, Ceiling)?,
        )
    }

    /// Enclose sums of two independent values.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn try_add(self, b: Self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_add(b.try_interval()?)?)
    }

    /// Enclose differences of two independent values.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn try_sub(self, b: Self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_sub(b.try_interval()?)?)
    }

    /// Enclose products of two independent values.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn try_mul(self, b: Self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_mul(b.try_interval()?)?)
    }

    /// Enclose quotients over a strictly positive or negative divisor.
    ///
    /// # Errors
    ///
    /// Rejects a divisor enclosure containing zero or unrepresentable values.
    pub fn try_div(self, b: Self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_div(b.try_interval()?)?)
    }

    /// Enclose nonnegative square roots.
    ///
    /// # Errors
    ///
    /// Rejects a negative lower endpoint or unrepresentable values.
    pub fn try_sqrt(self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_sqrt()?)
    }
}

impl<T: IntervalEndpoint + Mean + DecimalExpRound> Ball<T> {
    /// Enclose the natural exponential of every value in this ball.
    /// The radius includes the spread across the input interval and
    /// any rounding error in the output midpoint. Near underflow this
    /// symmetric enclosure can extend below zero.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable endpoint rounding.
    ///
    /// ```
    /// use numkit::{Ball, Bid32};
    /// let one = Ball::new(Bid32::ONE, Bid32::ZERO)?;
    /// let e = one.try_exp()?;
    /// assert_eq!(e.center().to_string(), "2.718282");
    /// assert_eq!(e.radius(), &Bid32::EPSILON);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_exp(self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_exp()?)
    }

    /// Enclose the natural logarithm of every value in this ball.
    /// The entire outward-rounded input interval must be positive.
    ///
    /// # Errors
    ///
    /// Rejects a nonpositive lower endpoint, overflow and undecidable
    /// endpoint rounding.
    ///
    /// ```
    /// use numkit::{Ball, ConversionError, Dpd64};
    /// let x = Ball::new(Dpd64::ONE, Dpd64::ONE)?;
    /// assert_eq!(x.try_ln(), Err(ConversionError::Invalid));
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn try_ln(self) -> Result<Self, ConversionError> {
        Self::try_from_interval(self.try_interval()?.try_ln()?)
    }
}

#[cfg(feature = "apd")]
mod complex;
#[cfg(feature = "apd")]
mod products;

/// Preserve the outward endpoint calculation, including its range checks
/// and flags. A binary radius much smaller than the center can disappear
/// between adjacent endpoints at the requested precision.
#[cfg(feature = "apd")]
fn linear<C: FloatContext>(
    a: &Ball<C::Value>,
    b: &Ball<C::Value>,
    cx: &mut C,
    subtract: bool,
) -> Result<Ball<C::Value>, ConversionError> {
    let project = |work: &mut C| {
        let x = a.interval_with(work)?;
        let y = b.interval_with(work)?;
        let interval = if subtract {
            x.sub_with(&y, work)?
        } else {
            x.add_with(&y, work)?
        };
        Ball::from_interval_with(interval, work)
    };
    if <C::Value as crate::Inspect>::RADIX != 2 || cx.is_unlimited() {
        return project(cx);
    }

    // Isolate this operation's flags from sticky flags on entry.
    let mut work = *cx;
    work.clear_status();
    let result = project(&mut work);
    let flags = work.clear_status();
    cx.raise(flags);
    let projected = result?;
    if flags != (Status::INEXACT | Status::ROUNDED) || projected.is_singleton() {
        return Ok(projected);
    }

    // The exact range of (a ± r) + (b ± s) or (a ± r) - (b ± s)
    // has center a + b or a - b and radius r + s. Accept only a
    // strictly tighter exact result. A subnormal or rounded intermediate
    // keeps the original enclosure without changing the caller's flags.
    let mut nearest = work.with_rounding(Rounding::HalfEven);
    let center = if subtract {
        nearest.sub(&a.center, &b.center)
    } else {
        nearest.add(&a.center, &b.center)
    };
    if !nearest.status().is_empty() {
        return Ok(projected);
    }
    let mut up = work.with_rounding(Ceiling);
    let radius = up.add(&a.radius, &b.radius);
    if up.status().is_empty() && radius < projected.radius {
        Ball::new(center, radius)
    } else {
        Ok(projected)
    }
}

/// Arbitrary-precision balls accumulate arithmetic flags in the supplied
/// context. The midpoint rounds to nearest even and bounds round outward.
/// Binary addition and subtraction also check for a narrower exact
/// center and radius. The context retains flags from forming the
/// outward endpoint bounds even when the final ball is exact.
#[cfg(feature = "apd")]
impl<T: Arithmetic + Convert> Ball<T> {
    /// Enclose the ball at the given precision and exponent limits.
    ///
    /// # Errors
    ///
    /// Both endpoints must fit the context.
    pub fn interval_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Interval<T>, ConversionError> {
        Interval::new(
            directed(cx, Floor, |c| c.sub(&self.center, &self.radius))?,
            directed(cx, Ceiling, |c| c.add(&self.center, &self.radius))?,
        )
    }

    /// Enclose both endpoints, including any midpoint rounding error.
    ///
    /// # Errors
    ///
    /// Rejects a midpoint or radius outside arithmetic limits.
    pub fn from_interval_with(
        interval: Interval<T>,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        let (lo, hi) = interval.into_bounds();
        let endpoints = [lo, hi];
        let mut work = cx.with_rounding(Rounding::HalfEven);
        work.clear_status();
        let center = work.midpoint(&endpoints);
        cx.raise(work.status());
        let center = center?;
        if !center.is_finite() {
            return Err(ConversionError::Range);
        }
        let [lo, hi] = &endpoints;
        let left = directed(cx, Ceiling, |c| c.sub(&center, lo))?;
        let right = directed(cx, Ceiling, |c| c.sub(hi, &center))?;
        Self::cover(center, left, right)
    }

    /// Enclose sums at the given precision and exponent limits.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn add_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        linear(self, b, cx, false)
    }

    /// Enclose differences at the given precision and exponent limits.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn sub_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        linear(self, b, cx, true)
    }

    /// Enclose products at the given precision and exponent limits.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate or final values.
    pub fn mul_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::from_interval_with(
            self.interval_with(cx)?
                .mul_with(&b.interval_with(cx)?, cx)?,
            cx,
        )
    }

    /// Enclose quotients over a strictly positive or negative divisor.
    ///
    /// # Errors
    ///
    /// Rejects a divisor enclosure containing zero or unrepresentable values.
    pub fn div_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::from_interval_with(
            self.interval_with(cx)?
                .div_with(&b.interval_with(cx)?, cx)?,
            cx,
        )
    }

    /// Enclose nonnegative square roots.
    ///
    /// # Errors
    ///
    /// Rejects a negative lower endpoint or unrepresentable values.
    pub fn sqrt_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.sqrt_with(cx)?, cx)
    }
}

impl<T: fmt::Display> fmt::Display for Ball<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} ± {}", self.center, self.radius)
    }
}

#[cfg(feature = "apd")]
mod division;
#[cfg(feature = "apd")]
mod roots;

#[cfg(feature = "apd")]
impl Ball<Decimal> {
    /// Enclose the natural logarithm of every value in the ball.
    /// The radius covers the directed [`Interval::ln_with`] bounds,
    /// including any rounding error in the new midpoint.
    ///
    /// # Errors
    ///
    /// Rejects a nonpositive lower bound after outward rounding of
    /// the input ball, unrepresentable values or uncertified bounds.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// let two = Ball::new(Decimal::from(2), Decimal::ZERO)?;
    /// let log = two.ln_with(&mut cx)?;
    /// assert_eq!(log.into_parts(), (Decimal::new(694, 3), Decimal::new(1, 3)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn ln_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.ln_with(cx)?, cx)
    }

    /// Enclose the natural exponential of every value in the ball.
    /// The radius covers the directed [`Interval::exp_with`] bounds,
    /// including any rounding error in the new midpoint.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable values or uncertified bounds.
    ///
    /// ```
    /// use numkit::{Ball, Context, Decimal};
    /// let mut cx = Context::new(3)?;
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let e = one.exp_with(&mut cx)?;
    /// assert_eq!(e.into_parts(), (Decimal::new(272, 2), Decimal::new(1, 2)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn exp_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.exp_with(cx)?, cx)
    }

    /// Enclose two raised to every value in the outward input interval.
    /// The radius covers the rounding of the output midpoint.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::exp2_with`] and ball conversion errors.
    pub fn exp2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.exp2_with(cx)?, cx)
    }

    /// Enclose ten raised to every value in the outward input interval.
    /// The radius covers the rounding of the output midpoint.
    ///
    /// # Errors
    ///
    /// Propagates [`Interval::exp10_with`] and ball conversion errors.
    pub fn exp10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::from_interval_with(self.interval_with(cx)?.exp10_with(cx)?, cx)
    }
}
