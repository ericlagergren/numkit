//! Natural logarithms of Cartesian boxes, preserving gaps in the argument.
use crate::{
    Ball, Complex, Decimal, FloatContext,
    real::{
        ArgumentRange, Bounds, ComplexBoxArgument, Limits, RealEndpoint, RealError,
        adaptive::Meter, endpoint::ElementaryBounds, series,
    },
};

/// Outward Cartesian rectangles for natural logarithms. Directed endpoints
/// preserve the angular gap even at low output precision. Each component
/// can be converted to a ball with [`Ball::from_interval_with`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub enum LogRange<T = Decimal> {
    /// One rectangle enclosing the logarithms.
    Single(Complex<Bounds<T>>),
    /// Separate rectangles on opposite sides of the negative real axis.
    /// Each real range uses just the part of the input on its side.
    Split {
        /// Image below the real axis, including the limiting angle −π.
        lower: Complex<Bounds<T>>,
        /// Image above the real axis, including the limiting angle π.
        upper: Complex<Bounds<T>>,
    },
}

impl<T: RealEndpoint> LogRange<T> {
    /// A single Cartesian enclosure, losing the gap between branches.
    pub fn hull(self) -> Complex<Bounds<T>> {
        match self {
            Self::Single(z) => z,
            Self::Split { lower, upper } => {
                Complex::new(lower.re.hull(upper.re), lower.im.hull(upper.im))
            }
        }
    }
}

/// Natural logarithms of Cartesian boxes excluding zero.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ComplexBoxLog, LogRange};
///
/// // The top edge touches the cut. Only the edge takes the upper value.
/// let z = Complex::new(
///     Ball::new(-Decimal::ONE, Decimal::ZERO)?,
///     Ball::new(-Decimal::ONE, Decimal::ONE)?,
/// );
/// let LogRange::Split { lower, upper } = z.ln_at(24)? else {
///     return Err(numkit::real::RealError::Unresolved);
/// };
/// assert!(upper.re.is_singleton() && upper.re.contains_zero());
/// assert!(lower.re.as_bounds().1 > &Decimal::new(8, 1));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
pub trait ComplexBoxLog<T = Decimal> {
    /// Enclose the principal natural logarithm in radians, with imaginary
    /// part π on the negative axis for either sign of an imaginary zero.
    /// Supply 1 to 4096 significant digits. A box meeting the cut from
    /// below includes both sides, even at contact along a single edge.
    ///
    /// # Errors
    ///
    /// As for [`ComplexBoxArgument::arg_at`], including [`RealError::Domain`]
    /// for a box containing the origin. Failures of certified logarithm
    /// evaluation and outward arithmetic propagate.
    fn ln_at(&self, precision: usize) -> Result<LogRange<T>, RealError>;

    /// Enclose the natural logarithm with imaginary part −π on the
    /// negative axis. This conjugates both input and output.
    ///
    /// # Errors
    ///
    /// The domain, precision and arithmetic limits are those of [`Self::ln_at`].
    fn ln_lower_at(&self, precision: usize) -> Result<LogRange<T>, RealError>;
}

impl<T: RealEndpoint> ComplexBoxLog<T> for Complex<Ball<T>> {
    fn ln_at(&self, precision: usize) -> Result<LogRange<T>, RealError> {
        // arg_at checks precision, the original box and the rounded domain.
        let angles = self.arg_at(precision)?;
        let p = precision + 16;
        let mut work = T::Context::new(p).map_err(|_| RealError::Limit)?;
        let mut meter = Meter::new(Limits::new(p));
        let mut out = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let x = self.re.interval_with(&mut work)?;
        let y = self.im.interval_with(&mut work)?;
        let (a, b) = magnitudes(&x);
        let mut rectangle =
            |vertical: &Bounds<T>, angle| -> Result<Complex<Bounds<T>>, RealError> {
                let (c, d) = magnitudes(vertical);
                // The modulus increases in both coordinate magnitudes.
                let least = log_modulus(&a, &c, &mut work, &mut meter)?;
                let range = if a == b && c == d {
                    least
                } else {
                    let greatest = log_modulus(&b, &d, &mut work, &mut meter)?;
                    Bounds::new(least.into_bounds().0, greatest.into_bounds().1)?
                };
                Ok(Complex::new(range.round_with(&mut out)?, angle))
            };
        Ok(match angles {
            ArgumentRange::Single(angle) => LogRange::Single(rectangle(&y, angle)?),
            ArgumentRange::Split { lower, upper } => {
                let (lo, hi) = y.into_bounds();
                // The negative side closes at zero. The positive side can
                // be just the cut itself when the upper endpoint is zero.
                LogRange::Split {
                    lower: rectangle(&Bounds::new(lo, T::ZERO)?, lower)?,
                    upper: rectangle(&Bounds::new(T::ZERO, hi)?, upper)?,
                }
            }
        })
    }

    fn ln_lower_at(&self, precision: usize) -> Result<LogRange<T>, RealError> {
        let reflect = |z: Complex<Bounds<T>>| -> Result<_, RealError> {
            Ok(Complex::new(z.re, z.im.try_neg()?))
        };
        Ok(match self.clone().conj().ln_at(precision)? {
            LogRange::Single(z) => LogRange::Single(reflect(z)?),
            LogRange::Split { lower, upper } => LogRange::Split {
                lower: reflect(upper)?,
                upper: reflect(lower)?,
            },
        })
    }
}

/// Least and greatest absolute value in `x`.
fn magnitudes<T: RealEndpoint>(x: &Bounds<T>) -> (T, T) {
    let (lo, hi) = x.as_bounds();
    let (near, far) = if lo.total_cmp_abs(hi).is_gt() {
        (hi, lo)
    } else {
        (lo, hi)
    };
    (
        if x.contains_zero() {
            T::ZERO
        } else {
            near.abs()
        },
        far.abs(),
    )
}

/// Bounds on the largest ln |w| over the box.
/// The logarithm itself is undefined at the origin. Its maximum over the
/// nonzero part of a nontrivial box still occurs at a farthest corner.
pub(super) fn max_log_modulus<T: RealEndpoint>(
    z: &Complex<Ball<T>>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let (_, x) = magnitudes(&z.re.interval_with(cx)?);
    let (_, y) = magnitudes(&z.im.interval_with(cx)?);
    log_modulus(&x, &y, cx, meter)
}

/// Bounds on ln √(a² + b²).
/// a and b are nonnegative. Scale by the larger one so neither square
/// needs to overflow even when both components approach an exponent limit.
fn log_modulus<T: RealEndpoint>(
    a: &T,
    b: &T,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    if b.is_zero() {
        return Err(RealError::Unresolved);
    }
    let scale = Bounds::singleton(b.clone())?;
    if a.is_zero() {
        return scale.ln_bounds(cx);
    }
    let small = Bounds::singleton(a.clone())?;
    let two = Bounds::singleton(T::from(2))?;
    if *b >= T::from(0.5) && *b < T::ONE {
        // Around the unit circle the logarithms of the scale and the
        // correction can cancel. This path preserves exact unit norms.
        let norm = scale
            .square_with(cx)?
            .add_with(&small.square_with(cx)?, cx)?;
        return Ok(norm.ln_bounds(cx)?.div_with(&two, cx)?);
    }
    // t = (a/b)² in [0, 1]. Half of ln(1+t) is atanh(t/(2+t)).
    // Keep t separate from one, especially for inputs like 1 + 10^-250 i.
    let t = small.div_with(&scale, cx)?.square_with(cx)?;
    let reduced = t.div_with(&two.add_with(&t, cx)?, cx)?;
    // Positivity of the remaining terms gives the lower bound. The
    // upper bound follows from ln(1+t) <= t for t >= 0.
    let cap = Bounds::new(
        reduced.as_bounds().0.clone(),
        t.div_with(&two, cx)?.into_bounds().1,
    )?;
    let correction = series::odd_series(&reduced, false, cx, meter)?
        .intersection(cap)
        .ok_or(RealError::Unresolved)?;
    Ok(scale.ln_bounds(cx)?.add_with(&correction, cx)?)
}
