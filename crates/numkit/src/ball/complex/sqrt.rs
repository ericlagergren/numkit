//! Principal roots, including one-sided limits at the negative real axis.
use super::{
    Ball, Complex, ConversionError, FloatContext, Interval, Math, bounds, guarded, nonnegative,
};
use crate::MAX_EXPONENT;

/// One Cartesian component before conversion back to a ball.
type Axis<T> = Interval<T>;

/// Enclose (u, v) = sqrt(x + i t) for t >= 0, taking the upper value
/// on the cut. Compute the larger component directly and use 2uv = t
/// for the smaller one to avoid cancellation next to either real ray.
fn root<T: Math + From<i32> + core::ops::Neg<Output = T>>(
    x: &T,
    t: &T,
    work: &mut impl FloatContext<Value = T>,
) -> Result<(Axis<T>, Axis<T>), ConversionError> {
    let a = x.try_abs()?;
    let large;
    let small;
    if t.is_zero() {
        large = Axis::singleton(a)?.sqrt_with(work)?;
        small = Axis::singleton(T::from(0))?;
    } else {
        let two = Axis::singleton(T::from(2))?;
        let largest = if &a > t { &a } else { t };
        let y = Axis::singleton(t.clone())?;
        // Use direct squares in the ordinary range, preserving exact
        // Pythagorean triples without a nonterminating ratio.
        if largest.adjusted().abs() < MAX_EXPONENT / 2 - 1 {
            let b = Axis::singleton(a)?;
            let norm = b
                .square_with(work)?
                .add_with(&y.square_with(work)?, work)?
                .sqrt_with(work)?;
            large = norm
                .add_with(&b, work)?
                .div_with(&two, work)?
                .sqrt_with(work)?;
        } else {
            // Squaring the larger argument would approach an exponent
            // limit. Factor its square root out of the whole expression.
            let scale = Axis::singleton(largest.clone())?;
            let one = Axis::singleton(T::from(1))?;
            let smaller = if &a > t { t } else { &a };
            let ratio = Axis::singleton(smaller.clone())?.div_with(&scale, work)?;
            let norm = one
                .add_with(&ratio.square_with(work)?, work)?
                .sqrt_with(work)?;
            let projection = if &a > t { one } else { ratio };
            let factor = norm.add_with(&projection, work)?.div_with(&two, work)?;
            large = scale
                .sqrt_with(work)?
                .mul_with(&factor.sqrt_with(work)?, work)?;
        }
        small = y.div_with(&two.mul_with(&large, work)?, work)?;
    }
    Ok(if x < &T::from(0) {
        (small, large)
    } else {
        (large, small)
    })
}

/// For fixed nonnegative t, u increases with x and v decreases.
/// For fixed x both increase with t. Here "increase" allows equality.
fn ranges<T: Math + From<i32> + core::ops::Neg<Output = T>>(
    z: &Complex<Ball<T>>,
    work: &mut impl FloatContext<Value = T>,
) -> Result<(Axis<T>, Axis<T>), ConversionError> {
    let (a, b) = bounds(&z.re, work)?.into_bounds();
    let (c, d) = bounds(&z.im, work)?.into_bounds();
    // Test the original ball, since a rounded endpoint can reach zero.
    let below = z.im.center < -z.im.radius.clone();
    let above = z.im.center >= z.im.radius;
    if a == b && c == d {
        let (u, v) = root(&a, &c.try_abs()?, work)?;
        return Ok((u, if below { v.try_neg()? } else { v }));
    }
    if above || below {
        let (near, far) = if below { (-d, -c) } else { (c, d) };
        let lo = root(&a, &near, work)?.0.into_bounds().0;
        let hi = root(&b, &far, work)?.0.into_bounds().1;
        let lower = root(&b, &near, work)?.1.into_bounds().0;
        let upper = root(&a, &far, work)?.1.into_bounds().1;
        let v = Axis::new(lower, upper)?;
        Ok((Axis::new(lo, hi)?, if below { v.try_neg()? } else { v }))
    } else {
        // c < 0 <= d. Include the upper value on the cut even when d = 0.
        // For the real part the minimum occurs on the axis. For the
        // signed imaginary part both extrema use the leftmost x.
        let c = -c;
        let left = root(&a, &c, work)?.1.into_bounds().1;
        let right = root(&a, &d, work)?.1.into_bounds().1;
        let far = if c > d { c } else { d };
        let lo = root(&a, &T::from(0), work)?.0.into_bounds().0;
        let hi = root(&b, &far, work)?.0.into_bounds().1;
        Ok((Axis::new(lo, hi)?, Axis::new(-left, right)?))
    }
}

impl<T: Math + From<i32> + core::ops::Neg<Output = T>> Complex<Ball<T>> {
    /// Enclose the principal square root, with nonnegative real part.
    /// On the negative real axis take the positive imaginary value.
    /// Both signs of zero denote the same geometric point in a box.
    /// A box touching the cut from below or crossing it includes both
    /// sides in one Cartesian hull. The origin is allowed.
    ///
    /// For the opposite choice on the cut use [`Self::sqrt_lower_with`].
    ///
    /// # Errors
    ///
    /// Propagates arithmetic limits, including unrepresentable centers or
    /// radii. An unlimited context requires exact intermediate operations.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Context, Decimal};
    /// let z = Complex::new(
    ///     Ball::new(Decimal::from(-4), Decimal::ZERO)?,
    ///     Ball::new(-Decimal::ZERO, Decimal::ZERO)?,
    /// );
    /// let mut cx = Context::new(16)?;
    /// assert_eq!(z.sqrt_with(&mut cx)?.im.center(), &Decimal::from(2));
    /// assert_eq!(z.sqrt_lower_with(&mut cx)?.im.center(), &Decimal::from(-2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn sqrt_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        guarded(cx, |cx, work| {
            let (u, v) = ranges(self, work)?;
            let re = nonnegative(u, cx)?;
            let im = if v.as_bounds().0 >= &T::from(0) {
                nonnegative(v, cx)?
            } else if v.as_bounds().1 <= &T::from(0) {
                -nonnegative(v.try_neg()?, cx)?
            } else {
                Ball::from_interval_with(v, cx)?
            };
            Ok(Self::new(re, im))
        })
    }

    /// Enclose the square root with the lower-side value on the negative
    /// real axis. This is the conjugate of the principal root of the
    /// conjugated input. A box touching the cut from above includes both
    /// sides. Away from the cut the value agrees with [`Self::sqrt_with`].
    ///
    /// # Errors
    ///
    /// The arithmetic requirements are the same as for [`Self::sqrt_with`].
    pub fn sqrt_lower_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Ok(self.clone().conj().sqrt_with(cx)?.conj())
    }
}
