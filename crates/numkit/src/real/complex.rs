//! Complex elementary functions on Cartesian products of real balls.

use crate::{
    Ball, Complex, FloatContext,
    real::{
        Bounds, Limits, RealEndpoint, RealError, RealSet, SetImage, adaptive::Meter,
        endpoint::ElementaryBounds, series,
    },
};

/// A complex box with a ball for each component.
type BoxValue<T> = Complex<Ball<T>>;

/// Outward enclosures of entire functions on finite Cartesian boxes.
///
/// The components vary independently throughout their balls. Each output
/// component is a ball rounded outward at the requested radix precision.
/// The image radius also depends on the input width and sensitivity. Retain the original input for a higher-precision retry.
///
/// A circular input may use the full range [−1, 1] when the working
/// precision cannot locate its reduced argument.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::ComplexBoxFunctions;
///
/// let z = Complex::new(
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
///     Ball::new(Decimal::ZERO, Decimal::ONE)?,
/// );
/// let image = z.exp_at(24)?;
/// assert!(image.contains(&Complex::new(Decimal::ONE, Decimal::ZERO)));
/// assert!(!image.contains_zero());
/// # Ok::<(), numkit::real::RealError>(())
/// ```
pub trait ComplexBoxFunctions: Sized {
    /// Enclose the exponential on the whole input box.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, exhausted argument reduction, uncertified
    /// exponential endpoints and unrepresentable intermediate or final values.
    fn exp_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the sine in radians on the whole input box.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, exhausted argument reduction and
    /// unrepresentable intermediate or final values.
    fn sin_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the cosine in radians on the whole input box.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, exhausted argument reduction and
    /// unrepresentable intermediate or final values.
    fn cos_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose both sine and cosine in radians, sharing the real ranges.
    ///
    /// # Errors
    ///
    /// Fails if either [`Self::sin_at`] or [`Self::cos_at`] would fail.
    fn sin_cos_at(&self, precision: usize) -> Result<(Self, Self), RealError>;
}

impl<T: RealEndpoint> ComplexBoxFunctions for BoxValue<T> {
    fn exp_at(&self, precision: usize) -> Result<Self, RealError> {
        let mut work = context::<T>(precision)?;
        let (sin, cos) = factors(&self.im, true, &mut work)?;
        let scale = self.re.interval_with(&mut work)?.exp_bounds(&mut work)?;
        enclose(
            cos.mul_with(&scale, &mut work)?,
            sin.mul_with(&scale, &mut work)?,
            precision,
        )
    }

    fn sin_at(&self, precision: usize) -> Result<Self, RealError> {
        Trig::new(self, precision)?.sin()
    }

    fn cos_at(&self, precision: usize) -> Result<Self, RealError> {
        Trig::new(self, precision)?.cos()
    }

    fn sin_cos_at(&self, precision: usize) -> Result<(Self, Self), RealError> {
        let mut pair = Trig::new(self, precision)?;
        Ok((pair.sin()?, pair.cos()?))
    }
}

/// Outward tangent enclosures on finite Cartesian boxes.
///
/// The context determines the supported precision per component. A successful
/// result covers every point of the original box. Near poles, try increasing
/// precision to distinguish a small divisor from zero.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ComplexBoxTangents, RealError};
///
/// let z = Complex::new(
///     Ball::new(Decimal::ZERO, Decimal::from(2))?,
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
/// );
/// assert_eq!(z.tan_at(16), Err(RealError::Domain));
/// assert!(z.tanh_at(16)?.contains_zero());
/// # Ok::<(), RealError>(())
/// ```
pub trait ComplexBoxTangents: Sized {
    /// Enclose the tangent in radians. Poles are at odd multiples of π/2.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for a certified pole in the input and
    /// [`RealError::Unresolved`] when a pole cannot be excluded. Invalid
    /// precision, exhausted argument reduction and arithmetic limits propagate.
    fn tan_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the hyperbolic tangent. Poles are at odd multiples of iπ/2.
    ///
    /// # Errors
    ///
    /// The same errors as [`Self::tan_at`] apply with the two axes exchanged.
    fn tanh_at(&self, precision: usize) -> Result<Self, RealError>;
}

impl<T: RealEndpoint> ComplexBoxTangents for BoxValue<T> {
    fn tan_at(&self, precision: usize) -> Result<Self, RealError> {
        tangent(&self.re, &self.im, precision)
    }

    fn tanh_at(&self, precision: usize) -> Result<Self, RealError> {
        // If tan(y + ix) = u + iv then tanh(x + iy) = v + iu.
        let z = tangent(&self.im, &self.re, precision)?;
        Ok(Complex::new(z.im, z.re))
    }
}

/// Enclose tan(x + iy).
fn tangent<T: RealEndpoint>(
    x: &Ball<T>,
    y: &Ball<T>,
    precision: usize,
) -> Result<BoxValue<T>, RealError> {
    let mut work = context::<T>(precision)?;
    let p = work.precision();
    if y.is_singleton() && y.contains(&T::ZERO) {
        // Take advantage of monotonicity on each real branch.
        return match RealSet::from(x.clone()).tan_at(p)? {
            SetImage::Defined(re) => enclose(re, Bounds::singleton(T::ZERO)?, precision),
            SetImage::Partial(_) => Err(RealError::Domain),
            _ => Err(RealError::Unresolved),
        };
    }

    let (sin, cos) = factors(x, true, &mut work)?;
    let vertical = RealSet::from(y.clone());
    let (SetImage::Defined(sinh), SetImage::Defined(tanh)) =
        (vertical.sinh_at(p)?, vertical.tanh_at(p)?)
    else {
        return Err(RealError::Unresolved);
    };

    // |cos(x + iy)|² = cos² x + sinh² y. This avoids the cancellation in
    // (cos(2x) + cosh(2y))/2 and accounts for minima inside the box.
    let denominator = cos
        .square_with(&mut work)?
        .add_with(&sinh.square_with(&mut work)?, &mut work)?;
    if denominator.contains_zero() {
        // Classify a pole only from the original balls. The rounded
        // component ranges alone may spuriously include zero.
        if y.contains(&T::ZERO)
            && matches!(RealSet::from(x.clone()).tan_at(p)?, SetImage::Partial(_))
        {
            return Err(RealError::Domain);
        }
        return Err(RealError::Unresolved);
    }
    // cosh² y = denominator + sin² x. Using tanh y keeps the imaginary
    // component bounded on long vertical segments away from poles.
    let correction = sin
        .square_with(&mut work)?
        .div_with(&denominator, &mut work)?;
    let scale = Bounds::singleton(T::ONE)?.add_with(&correction, &mut work)?;
    enclose(
        sin.mul_with(&cos, &mut work)?
            .div_with(&denominator, &mut work)?,
        tanh.mul_with(&scale, &mut work)?,
        precision,
    )
}

/// Working context for `precision` output digits.
fn context<T: RealEndpoint>(precision: usize) -> Result<T::Context, RealError> {
    // Guard digits reduce widening through repeated doubling. The bounds
    // include their own rounding and truncation errors.
    guarded_context(precision, 24)
}

/// Build a working context with room for cancellation or composition.
pub(super) fn guarded_context<C: FloatContext>(
    precision: usize,
    guard: usize,
) -> Result<C, RealError> {
    if precision == 0 {
        return Err(RealError::Limit);
    }
    let work = precision.checked_add(guard).ok_or(RealError::Limit)?;
    C::new(work).map_err(|_| RealError::Limit)
}

/// Round two components outward to `precision` digits.
fn enclose<T: RealEndpoint>(
    re: Bounds<T>,
    im: Bounds<T>,
    precision: usize,
) -> Result<BoxValue<T>, RealError> {
    let mut output = T::Context::new(precision).map_err(|_| RealError::Limit)?;
    Ok(Complex::new(
        Ball::from_interval_with(re, &mut output)?,
        Ball::from_interval_with(im, &mut output)?,
    ))
}

/// Sine and cosine over a real ball, or sinh and cosh if not `circular`.
fn factors<T: RealEndpoint>(
    x: &Ball<T>,
    circular: bool,
    cx: &mut T::Context,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    let bounds = x.interval_with(cx)?;
    let p = cx.precision();
    if bounds.is_singleton() {
        return series::pair(&bounds, circular, cx, &mut Meter::new(Limits::new(p)));
    }
    // The measurement kernels include interior extrema. Both functions
    // are defined everywhere on these nonempty finite real intervals.
    let set = RealSet::from(bounds);
    let (odd, even) = if circular {
        (set.sin_at(p)?, set.cos_at(p)?)
    } else {
        (set.sinh_at(p)?, set.cosh_at(p)?)
    };
    match (odd, even) {
        (SetImage::Defined(s), SetImage::Defined(c)) => Ok((s, c)),
        _ => Err(RealError::Unresolved),
    }
}

/// The four real factors of the complex sine and cosine.
struct Trig<T: RealEndpoint> {
    /// Sine of the real part.
    sin: Bounds<T>,
    /// Cosine of the real part.
    cos: Bounds<T>,
    /// Hyperbolic sine of the imaginary part.
    sinh: Bounds<T>,
    /// Hyperbolic cosine of the imaginary part.
    cosh: Bounds<T>,
    /// Context for the products.
    work: T::Context,
    /// Digits kept in each result.
    precision: usize,
}

impl<T: RealEndpoint> Trig<T> {
    /// Evaluate the four factors for `z`.
    fn new(z: &BoxValue<T>, precision: usize) -> Result<Self, RealError> {
        let mut work = context::<T>(precision)?;
        let (sin, cos) = factors(&z.re, true, &mut work)?;
        let (sinh, cosh) = factors(&z.im, false, &mut work)?;
        Ok(Self {
            sin,
            cos,
            sinh,
            cosh,
            work,
            precision,
        })
    }

    /// sin(x + iy) = sin(x) cosh(y) + i cos(x) sinh(y).
    fn sin(&mut self) -> Result<BoxValue<T>, RealError> {
        enclose(
            self.sin.mul_with(&self.cosh, &mut self.work)?,
            self.cos.mul_with(&self.sinh, &mut self.work)?,
            self.precision,
        )
    }

    /// cos(x + iy) = cos(x) cosh(y) − i sin(x) sinh(y).
    fn cos(&mut self) -> Result<BoxValue<T>, RealError> {
        enclose(
            self.cos.mul_with(&self.cosh, &mut self.work)?,
            self.sin.mul_with(&self.sinh, &mut self.work)?.try_neg()?,
            self.precision,
        )
    }
}
