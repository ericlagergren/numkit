//! Outward arithmetic for closed Cartesian products of two real balls.

#[cfg(feature = "apb")]
mod binary;
mod sqrt;

use super::{Ball, Context, ConversionError, Decimal, Interval, division::guarded};
use crate::{Complex, FloatContext, Math, Status};

/// An exact point needs no endpoint arithmetic. In particular, the
/// radius's exponent should not force zero padding in an exact context.
fn bounds<T: Math>(
    x: &Ball<T>,
    work: &mut impl FloatContext<Value = T>,
) -> Result<Interval<T>, ConversionError> {
    if x.is_singleton() {
        Interval::singleton(x.center.clone())
    } else {
        x.interval_with(work)
    }
}

/// Recenter a nonnegative interval. If rounding would introduce negative
/// values, moving the center to the radius preserves the entire image.
fn nonnegative<T: Math>(
    image: Interval<T>,
    cx: &mut impl FloatContext<Value = T>,
) -> Result<Ball<T>, ConversionError> {
    let mut ball = Ball::from_interval_with(image, cx)?;
    if ball.center < ball.radius {
        ball.center = ball.radius.clone();
    }
    Ok(ball)
}

/// A Cartesian box represents all combinations of the real and imaginary
/// balls. Arithmetic encloses all results for independent operands, even
/// when the same box is supplied twice. Rounding and intermediate flags
/// accumulate in the context without changing its rounding mode or traps.
///
/// ```
/// use numkit::{Ball, Complex, Context, Decimal};
/// let z = Complex::new(
///     Ball::new(Decimal::from(3), Decimal::ONE)?,
///     Ball::new(Decimal::from(4), Decimal::ZERO)?,
/// );
/// let mut cx = Context::new(12)?;
/// assert!(z.abs_with(&mut cx)?.contains(&Decimal::from(5)));
/// assert!(z.div_with(&z, &mut cx)?.contains(&Complex::new(Decimal::ONE, Decimal::ZERO)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
impl<T: Math + From<i32>> Complex<Ball<T>> {
    /// Exact point membership, including both component boundaries.
    /// A nonfinite component is outside every box.
    pub fn contains(&self, point: &Complex<T>) -> bool {
        self.re.contains(&point.re) && self.im.contains(&point.im)
    }

    /// Whether this box contains the origin, including on its boundary.
    pub fn contains_zero(&self) -> bool {
        self.re.contains(&T::from(0)) && self.im.contains(&T::from(0))
    }

    /// Exact componentwise inclusion of a closed box.
    pub fn contains_box(&self, other: &Self) -> bool {
        self.re.contains_ball(&other.re) && self.im.contains_ball(&other.im)
    }

    /// Whether the boxes share any point. Touching counts as overlap.
    pub fn overlaps(&self, other: &Self) -> bool {
        self.re.overlaps(&other.re) && self.im.overlaps(&other.im)
    }
}

impl Complex<Ball<Decimal>> {
    /// Enclose the componentwise sum, including both center rounding errors.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers or radii.
    pub fn add_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.add_direct(&other.re, cx)?,
            self.im.add_direct(&other.im, cx)?,
        ))
    }

    /// Enclose the componentwise difference.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers or radii.
    pub fn sub_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.sub_direct(&other.re, cx)?,
            self.im.sub_direct(&other.im, cx)?,
        ))
    }

    /// Enclose the complex product. Each center uses one fused sum or
    /// difference of products. The radius includes both product spreads.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable centers or radii and exhausted storage.
    pub fn mul_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        self.product(other, false, cx)
    }

    /// Multiply by the other box or by its conjugate without cloning it.
    fn product(
        &self,
        other: &Self,
        conjugate: bool,
        cx: &mut Context,
    ) -> Result<Self, ConversionError> {
        let (a, b, c, d) = (&self.re, &self.im, &other.re, &other.im);
        Ok(Self::new(
            Ball::product_pair(a, c, b, d, !conjugate, cx)?,
            Ball::product_pair(b, c, a, d, conjugate, cx)?,
        ))
    }
}
impl<T: Math> Complex<Ball<T>> {
    /// Keep directed endpoints through division and square root.
    fn squared(
        &self,
        work: &mut impl FloatContext<Value = T>,
    ) -> Result<Interval<T>, ConversionError> {
        let re = bounds(&self.re, work)?.square_with(work)?;
        let im = bounds(&self.im, work)?.square_with(work)?;
        re.add_with(&im, work)
    }

    /// Enclose the squared modulus in a nonnegative real ball.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable intermediate bounds, centers or radii.
    pub fn norm_sqr_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Ball<T>, ConversionError> {
        guarded(cx, |cx, work| nonnegative(self.squared(work)?, cx))
    }

    /// Enclose the modulus in a nonnegative real ball. Temporary squares
    /// use the full working exponent range and up to four extra digits.
    ///
    /// # Errors
    ///
    /// Rejects unrepresentable bounds. An unlimited context requires
    /// exact endpoint square roots.
    pub fn abs_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Ball<T>, ConversionError> {
        guarded(cx, |cx, work| {
            nonnegative(self.squared(work)?.sqrt_with(work)?, cx)
        })
    }
}

impl Complex<Ball<Decimal>> {
    /// Enclose the quotient by multiplying by the conjugate and dividing
    /// each component by an interval for the squared modulus. Crossing one
    /// axis is allowed. The numerator and denominator are bounded separately,
    /// so the result can be wide near zero.
    ///
    /// # Errors
    ///
    /// A divisor containing the origin raises [`Status::DIVISION_BY_ZERO`]
    /// and returns [`ConversionError::DivisionByZero`]. Losing a positive
    /// lower bound to underflow returns [`ConversionError::Range`].
    /// Intermediate bounds must fit the full working exponent range.
    /// An unlimited context requires terminating endpoint quotients.
    pub fn div_with(&self, other: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if other.contains_zero() {
            cx.raise(Status::DIVISION_BY_ZERO);
            return Err(ConversionError::DivisionByZero);
        }
        guarded(cx, |cx, work| {
            let denominator = other.squared(work)?;
            if denominator.contains_zero() {
                return Err(ConversionError::Range);
            }
            let numerator = self.product(other, true, work)?;
            let mut divide = |x| {
                let quotient = bounds(x, work)?.div_with(&denominator, work)?;
                Ball::from_interval_with(quotient, cx)
            };
            Ok(Self::new(divide(&numerator.re)?, divide(&numerator.im)?))
        })
    }
}
