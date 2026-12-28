//! Principal complex powers of independent Cartesian boxes.
use crate::{
    Ball, Complex, Decimal, FloatContext,
    real::{
        Bounds, ComplexBoxFunctions, ComplexBoxLog, Limits, LogRange, RealEndpoint, RealError,
        adaptive::Meter, complex_log::max_log_modulus, endpoint::ElementaryBounds, series,
    },
};

/// A complex box with a ball for each component.
type BoxValue<T> = Complex<Ball<T>>;

/// Outward Cartesian rectangles for complex powers.
///
/// A split identifies the logarithm branch used for each rectangle.
/// The resulting power images may overlap or reverse their vertical order.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub enum PowerRange<T = Decimal> {
    /// One rectangle enclosing the entire image.
    Single(Complex<Bounds<T>>),
    /// The base meets both sides of the logarithm cut.
    Split {
        /// Image of the side with negative angles, closed at −π.
        lower: Complex<Bounds<T>>,
        /// Image of the side with positive angles, closed at π.
        upper: Complex<Bounds<T>>,
    },
}

impl<T: RealEndpoint> PowerRange<T> {
    /// Enclose the union in one rectangle, filling any gap between branches.
    pub fn hull(self) -> Complex<Bounds<T>> {
        match self {
            Self::Single(z) => z,
            Self::Split { lower, upper } => {
                Complex::new(lower.re.hull(upper.re), lower.im.hull(upper.im))
            }
        }
    }
}

/// Powers of Cartesian boxes with independent complex exponents.
///
/// The principal convention uses π on the negative real axis. The
/// lower convention uses −π there. Both treat the two signs of zero
/// identically. For a zero base use the continuous extension 0ʷ = 0
/// when Re(w) > 0, including nonreal exponents.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::ComplexBoxPower;
///
/// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
/// let z = Complex::new(Ball::new(-Decimal::ONE, Decimal::ZERO)?, zero.clone());
/// let w = Complex::new(Ball::new(Decimal::new(5, 1), Decimal::ZERO)?, zero);
/// assert!(z.pow_at(&w, 24)?.hull().im.contains(Decimal::ONE));
/// assert!(z.pow_lower_at(&w, 24)?.hull().im.contains(-Decimal::ONE));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
pub trait ComplexBoxPower<T = Decimal> {
    /// Enclose exp(w ln z) at 1 through 4096 significant digits, using
    /// the principal logarithm. Boxes containing zero use a single
    /// modulus bound when every possible exponent has positive real part.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if the base contains zero and any
    /// exponent has nonpositive real part. Precision and arithmetic limits
    /// and failures of [`ComplexBoxLog::ln_at`] or
    /// [`ComplexBoxFunctions::exp_at`] propagate.
    fn pow_at(&self, w: &Self, precision: usize) -> Result<PowerRange<T>, RealError>;

    /// Use the lower logarithm convention on the negative real axis.
    ///
    /// # Errors
    ///
    /// Same domain, precision and arithmetic limits as [`Self::pow_at`].
    fn pow_lower_at(&self, w: &Self, precision: usize) -> Result<PowerRange<T>, RealError>;
}

impl<T: RealEndpoint> ComplexBoxPower<T> for BoxValue<T> {
    fn pow_at(&self, w: &Self, precision: usize) -> Result<PowerRange<T>, RealError> {
        power(self, w, precision, false)
    }

    fn pow_lower_at(&self, w: &Self, precision: usize) -> Result<PowerRange<T>, RealError> {
        power(self, w, precision, true)
    }
}

/// Whether `z` is exactly the real number `x`.
fn real_point<T: RealEndpoint>(z: &BoxValue<T>, x: &T) -> bool {
    z.re.is_singleton() && z.im.is_singleton() && z.re.center() == x && z.im.center().is_zero()
}

/// Convert both components to intervals.
fn rectangle<T: RealEndpoint>(
    z: &BoxValue<T>,
    cx: &mut T::Context,
) -> Result<Complex<Bounds<T>>, RealError> {
    Ok(Complex::new(
        z.re.interval_with(cx)?,
        z.im.interval_with(cx)?,
    ))
}

/// Enclose z^w, taking the lower side of the logarithm's cut if `lower`.
fn power<T: RealEndpoint>(
    z: &BoxValue<T>,
    w: &BoxValue<T>,
    precision: usize,
    lower: bool,
) -> Result<PowerRange<T>, RealError> {
    if !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    let mut out = T::Context::new(precision).map_err(|_| RealError::Limit)?;
    if z.contains_zero() && w.re.center() <= w.re.radius() {
        return Err(RealError::Domain);
    }
    if real_point(w, &T::ZERO) || real_point(z, &T::ONE) {
        return Ok(PowerRange::Single(Complex::new(
            Bounds::singleton(T::ONE)?,
            Bounds::singleton(T::ZERO)?,
        )));
    }
    if real_point(w, &T::ONE) || real_point(z, &T::ZERO) {
        return Ok(PowerRange::Single(rectangle(z, &mut out)?));
    }

    // Leave room for the intermediate product without exceeding the
    // precision cap of either public enclosure operation.
    let p = (precision + 16).min(4096);
    let mut work = T::Context::new(p).map_err(|_| RealError::Limit)?;
    if z.contains_zero() {
        return around_zero(z, w, &mut work, &mut out);
    }
    let log = if lower {
        z.ln_lower_at(p)?
    } else {
        z.ln_at(p)?
    };
    let mut image = |value: Complex<Bounds<T>>| -> Result<_, RealError> {
        let l = Complex::new(
            Ball::from_interval_with(value.re, &mut work)?,
            Ball::from_interval_with(value.im, &mut work)?,
        );
        rectangle(&T::box_product(w, &l, &mut work)?.exp_at(p)?, &mut out)
    };
    Ok(match log {
        LogRange::Single(l) => PowerRange::Single(image(l)?),
        LogRange::Split { lower, upper } => PowerRange::Split {
            lower: image(lower)?,
            upper: image(upper)?,
        },
    })
}

/// Enclose z^w for a base box that contains zero.
fn around_zero<T: RealEndpoint>(
    z: &BoxValue<T>,
    w: &BoxValue<T>,
    work: &mut T::Context,
    out: &mut T::Context,
) -> Result<PowerRange<T>, RealError> {
    // For w = a + ib and any nonzero base, log |z^w| ≤ a log R + π|b|,
    // where R bounds the largest modulus. This also bounds the limiting
    // value zero. Use both endpoints of a since log R can be negative.
    let mut meter = Meter::new(Limits::new(work.precision()));
    let log_r = max_log_modulus(z, work, &mut meter)?;
    let mut bound = w.re.interval_with(work)?.mul_with(&log_r, work)?;
    if !w.im.is_singleton() || !w.im.center().is_zero() {
        let pi = series::pi(work, &mut meter)?.into_bounds().1;
        let angles = Bounds::new(-pi.clone(), pi)?;
        let tilt = angles.mul_with(&w.im.interval_with(work)?, work)?;
        bound = bound.add_with(&tilt, work)?;
    }
    let radius = Bounds::singleton(bound.into_bounds().1)?
        .exp_bounds(out)?
        .into_bounds()
        .1;
    let axis = Bounds::new(-radius.clone(), radius)?;
    Ok(PowerRange::Single(Complex::new(axis.clone(), axis)))
}
