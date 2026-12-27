//! Entire complex functions on Cartesian products of real balls.

use numkit::{Ball, Complex, Context, Decimal};

use crate::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series};

type BoxValue = Complex<Ball<Decimal>>;

/// Outward enclosures of entire functions on finite Cartesian boxes.
///
/// The components vary independently throughout their balls. Each output
/// component is a ball rounded outward at `precision` significant digits
/// (1 through 4096). The image radius also depends on the input width and
/// sensitivity. Retain the original input for a higher-precision retry.
///
/// The circular and hyperbolic kernels allow up to 32 halvings. A wide
/// circular input may use the full range [−1, 1] without reduction.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit_real::ComplexBoxFunctions;
///
/// let z = Complex::new(
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
///     Ball::new(Decimal::ZERO, Decimal::ONE)?,
/// );
/// let image = z.exp_at(24)?;
/// assert!(image.contains(&Complex::new(Decimal::ONE, Decimal::ZERO)));
/// assert!(!image.contains_zero());
/// # Ok::<(), numkit_real::RealError>(())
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

impl ComplexBoxFunctions for BoxValue {
    fn exp_at(&self, precision: usize) -> Result<Self, RealError> {
        let mut work = context(precision)?;
        let (sin, cos) = factors(&self.im, true, &mut work)?;
        let scale = self.re.interval_with(&mut work)?.exp_with(&mut work)?;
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

fn context(precision: usize) -> Result<Context, RealError> {
    if !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    // Guard digits reduce widening through repeated doubling. All bounds
    // include their own rounding and truncation errors regardless of this choice.
    Context::new(precision + 24).map_err(|_| RealError::Limit)
}

fn enclose(re: Bounds, im: Bounds, precision: usize) -> Result<BoxValue, RealError> {
    let mut output = Context::new(precision).map_err(|_| RealError::Limit)?;
    Ok(Complex::new(
        Ball::from_interval_with(re, &mut output)?,
        Ball::from_interval_with(im, &mut output)?,
    ))
}

fn factors(
    x: &Ball<Decimal>,
    circular: bool,
    cx: &mut Context,
) -> Result<(Bounds, Bounds), RealError> {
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

struct Trig {
    sin: Bounds,
    cos: Bounds,
    sinh: Bounds,
    cosh: Bounds,
    work: Context,
    precision: usize,
}

impl Trig {
    fn new(z: &BoxValue, precision: usize) -> Result<Self, RealError> {
        let mut work = context(precision)?;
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

    fn sin(&mut self) -> Result<BoxValue, RealError> {
        enclose(
            self.sin.mul_with(&self.cosh, &mut self.work)?,
            self.cos.mul_with(&self.sinh, &mut self.work)?,
            self.precision,
        )
    }

    fn cos(&mut self) -> Result<BoxValue, RealError> {
        enclose(
            self.cos.mul_with(&self.cosh, &mut self.work)?,
            self.sin.mul_with(&self.sinh, &mut self.work)?.try_neg()?,
            self.precision,
        )
    }
}
