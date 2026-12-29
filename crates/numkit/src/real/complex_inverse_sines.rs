//! Complex inverse sine and cosine families via distances to ±1.
use crate::{
    Ball, Complex, FloatContext,
    real::{Bounds, RealEndpoint, RealError, RealSet, SetImage, endpoint::ElementaryBounds},
};

/// A complex box with a ball for each component.
type BoxValue<T> = Complex<Ball<T>>;

/// Enclose inverse sines and cosines in radians on Cartesian boxes.
/// The methods take 1 through 4096 significant digits. Values on a cut
/// use the same side for both signs of zero. A single result box may
/// fill gaps between the limits on opposite sides.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ComplexBoxInverseSines, RealError};
///
/// let z = Complex::new(
///     Ball::new(Decimal::from(2), Decimal::ZERO)?,
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
/// );
/// // On the real cut, asin(2) has positive imaginary part.
/// let value = z.asin_at(16)?;
/// assert!(value.im.center() > value.im.radius());
/// # Ok::<(), RealError>(())
/// ```
pub trait ComplexBoxInverseSines: Sized {
    /// Enclose the inverse sine with real part in [−π/2, π/2]. Select
    /// the upper limit on both real cuts beyond ±1.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision. Arithmetic
    /// limits, failed certification and unresolved real bounds propagate.
    fn asin_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the inverse cosine with real part in [0, π]. Select
    /// the upper limit on both real cuts, giving π/2 − asin(z).
    ///
    /// # Errors
    ///
    /// The same failures as [`Self::asin_at`] apply.
    fn acos_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the inverse hyperbolic sine with imaginary part in
    /// [−π/2, π/2]. Select the right limit beyond ±i on the imaginary axis.
    ///
    /// # Errors
    ///
    /// The same failures as [`Self::asin_at`] apply.
    fn asinh_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the inverse hyperbolic cosine with nonnegative real part.
    /// Select the upper limit along the real axis to the left of 1.
    ///
    /// # Errors
    ///
    /// The same failures as [`Self::asin_at`] apply.
    fn acosh_at(&self, precision: usize) -> Result<Self, RealError>;
}

impl<T: RealEndpoint> ComplexBoxInverseSines for BoxValue<T> {
    fn asin_at(&self, precision: usize) -> Result<Self, RealError> {
        inverse(self, precision, Function::Asin)
    }

    fn acos_at(&self, precision: usize) -> Result<Self, RealError> {
        inverse(self, precision, Function::Acos)
    }

    fn asinh_at(&self, precision: usize) -> Result<Self, RealError> {
        // Multiplication by i maps the right side to the upper side.
        let rotated = Self::new(-self.im.clone(), self.re.clone());
        let value = rotated.asin_at(precision)?;
        Ok(Self::new(value.im, -value.re))
    }

    fn acosh_at(&self, precision: usize) -> Result<Self, RealError> {
        inverse(self, precision, Function::Acosh)
    }
}

/// The functions evaluated from the same two coordinates.
enum Function {
    /// Inverse sine.
    Asin,
    /// Inverse cosine.
    Acos,
    /// Inverse hyperbolic cosine.
    Acosh,
}

/// Enclose the principal value of `f` over the box.
fn inverse<T: RealEndpoint>(
    z: &BoxValue<T>,
    precision: usize,
    f: Function,
) -> Result<BoxValue<T>, RealError> {
    if !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    let digits = (precision + 24).min(4096);
    let mut work = T::Context::new(digits).map_err(|_| RealError::Limit)?;
    let (a, b) = coordinates(z, &mut work)?;
    let image = match f {
        Function::Asin => RealSet::from(b).asin_at(digits)?,
        Function::Acos | Function::Acosh => RealSet::from(b).acos_at(digits)?,
    };
    let SetImage::Defined(angle) = image else {
        return Err(RealError::Unresolved);
    };
    let height = acosh(&a, &mut work)?;
    let (re, upper) = match f {
        Function::Asin => (angle, height),
        Function::Acos => (angle, height.try_neg()?),
        Function::Acosh => (height, angle),
    };
    // The selected value is the upper limit, even for a box touching
    // from below. Use the original measurement to classify contact.
    let im = if z.im.center() >= z.im.radius() {
        upper
    } else if z.im.center() < &-z.im.radius().clone() {
        upper.try_neg()?
    } else {
        upper.clone().hull(upper.try_neg()?)
    };
    let mut out = T::Context::new(precision).map_err(|_| RealError::Limit)?;
    Ok(Complex::new(
        Ball::from_interval_with(re, &mut out)?,
        Ball::from_interval_with(im, &mut out)?,
    ))
}

/// The larger of `x` and 1.
fn at_least_one<T: RealEndpoint>(x: T) -> T {
    if x < T::ONE { T::ONE } else { x }
}

/// The coordinates (A, B) of a box.
/// A = (|z + 1| + |z − 1|)/2 ≥ 1 and B = Re(z)/A lies in [−1, 1].
fn coordinates<T: RealEndpoint>(
    z: &BoxValue<T>,
    cx: &mut T::Context,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    let one = Bounds::singleton(T::ONE)?;
    let unit = Bounds::new(-T::ONE, T::ONE)?;
    let x = z.re.interval_with(cx)?;
    if z.im.is_singleton() && z.im.contains(&T::ZERO) {
        // On the real axis A = max(1, |x|) and B is x clamped to
        // [−1, 1]. This keeps an interior segment exactly real.
        let (lo, hi) = x.as_bounds();
        if lo >= &T::ONE {
            return Ok((x, one));
        }
        if hi <= &-T::ONE {
            return Ok((x.try_neg()?, one.try_neg()?));
        }
        let left_farther = lo.total_cmp_abs(hi).is_gt();
        let far = if left_farther { lo } else { hi };
        let a = Bounds::new(T::ONE, at_least_one(far.abs()))?;
        return Ok((a, x.intersection(unit).ok_or(RealError::Unresolved)?));
    }

    let y2 = z.im.interval_with(cx)?.square_with(cx)?;
    let plus = distance(&x.add_with(&one, cx)?, &y2, cx)?;
    let minus = distance(&x.sub_with(&one, cx)?, &y2, cx)?;
    let two = Bounds::singleton(T::from(2))?;
    let sum = plus.add_with(&minus, cx)?;
    let (lo, hi) = sum.div_with(&two, cx)?.into_bounds();
    let a = Bounds::new(at_least_one(lo), hi)?;
    let ratio = x.div_with(&a, cx)?;
    let b = ratio.intersection(unit).ok_or(RealError::Unresolved)?;
    Ok((a, b))
}

/// Hypotenuse for one leg `x` and the square `y2` of the other.
fn distance<T: RealEndpoint>(
    x: &Bounds<T>,
    y2: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    Ok(x.square_with(cx)?.add_with(y2, cx)?.sqrt_with(cx)?)
}

/// ln(a + √(a − 1) √(a + 1)) for a ≥ 1.
fn acosh<T: RealEndpoint>(a: &Bounds<T>, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    let one = Bounds::singleton(T::ONE)?;
    let low = a.sub_with(&one, cx)?.sqrt_with(cx)?;
    let high = a.add_with(&one, cx)?.sqrt_with(cx)?;
    let radical = low.mul_with(&high, cx)?;
    a.add_with(&radical, cx)?.ln_bounds(cx)
}
