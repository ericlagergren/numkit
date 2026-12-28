//! Eager operations on measured sets. Keep the original input for each retry.

use crate::{
    Ball, Complex, Context, Decimal,
    real::{Bounds, RealError},
};

mod bessel_second;
mod beta;
mod fresnel;
mod polynomial;

mod elliptic;
mod trig;
mod trig_integrals;

mod exp_integrals;
mod gamma;
mod hurwitz;
mod powers;
mod zeta;

mod airy;
mod cauchy;
mod polylog;

/// A fixed set of possible values, including every point of an interval or ball.
///
/// [`crate::real::Real`] and trusted [`crate::real::ComputableReal`] sources describe one
/// point. Each successful source call must enclose the same point at the
/// promised width, even if successive enclosures are not nested. An enclosing
/// interval from such a source can be used here, but then every point in it
/// is treated as possible. The set cannot be refined back to the original point.
///
/// All operations start from the original endpoints or center and radius.
/// Use a trusted working precision in `1..=numkit::MAX_PRECISION` significant
/// digits. Increasing it can reduce arithmetic error without reducing the
/// input uncertainty. Binary operations use independent values even when
/// passed the same set twice. Use [`Self::square_at`] for a repeated variable.
///
/// ```
/// use numkit::Decimal;
/// use numkit::real::{Bounds, RealSet, SetImage};
/// let x = RealSet::from(Bounds::new(Decimal::from(-2), Decimal::from(3))?);
/// let nine = Decimal::from(9);
/// assert_eq!(x.square_at(8)?, SetImage::Defined(Bounds::new(Decimal::ZERO, nine.clone())?));
/// assert_eq!(x.product_at(&x, 8)?, SetImage::Defined(Bounds::new(Decimal::from(-6), nine)?));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub enum RealSet {
    /// No input values.
    Empty,
    /// A nonempty closed interval.
    Interval(Bounds),
    /// All points within an absolute radius of the center.
    Ball(Ball<Decimal>),
}

impl From<Bounds> for RealSet {
    fn from(x: Bounds) -> Self {
        Self::Interval(x)
    }
}

impl From<Ball<Decimal>> for RealSet {
    fn from(x: Ball<Decimal>) -> Self {
        Self::Ball(x)
    }
}

mod digamma;
mod distributions;
mod lambert;

/// Enclosure and domain coverage for an operation on measured inputs.
/// A precision or arithmetic failure is reported separately as [`RealError`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub enum SetImage {
    /// At least one input was empty.
    Empty,
    /// The input was nonempty and no choice of values was in the domain.
    Undefined,
    /// Every input was in the domain. The bounds contain all outputs.
    Defined(Bounds),
    /// Some inputs were outside the domain. The range covers all valid outputs.
    Partial(PartialRange),
}

/// Domain coverage and a Cartesian enclosure of a complex-valued
/// function on measured inputs. The real and imaginary bounds apply
/// simultaneously, but their product can include points that cannot
/// occur together. Keep the original measurement for refinement.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub enum ComplexSetImage {
    /// At least one input was empty.
    Empty,
    /// No choice of values lay in the domain.
    Undefined,
    /// Every input was valid. The rectangle encloses all outputs.
    Defined(Complex<Bounds>),
    /// Some inputs were invalid. Both component ranges enclose the
    /// outputs for every valid input and may have unbounded ends.
    Partial(Complex<PartialRange>),
}

/// Closed enclosure of the defined portion of a partial operation.
/// Unbounded ends do not include infinite values.
#[derive(Clone, Debug, PartialEq)]
pub enum PartialRange {
    /// A finite interval, possibly a singleton.
    Bounded(Bounds),
    /// All real numbers less than or equal to this bound.
    AtMost(Decimal),
    /// All real numbers greater than or equal to this bound.
    AtLeast(Decimal),
    /// Two disjoint rays with an open gap.
    Split {
        /// Largest value of the left ray.
        left_upper: Decimal,
        /// Smallest value of the right ray.
        right_lower: Decimal,
    },
    /// No finite restriction, including when two rounded rays meet.
    Entire,
}

mod dirichlet;

impl RealSet {
    /// Round the original measurement outward at this precision.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable bounds.
    pub fn bounds_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        Ok(self
            .bounds(&mut cx)?
            .map_or(SetImage::Empty, SetImage::Defined))
    }

    /// Square a single variable, retaining its dependence on both factors.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable bounds.
    pub fn square_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        Ok(SetImage::Defined(x.square_with(&mut cx)?))
    }

    /// Enclose the product of two independent measurements.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable bounds.
    pub fn product_at(&self, other: &Self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some((x, y)) = self.pair(other, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        Ok(SetImage::Defined(x.mul_with(&y, &mut cx)?))
    }

    /// Take square roots of the nonnegative part, including zero.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or unrepresentable bounds.
    pub fn sqrt_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if lo >= &Decimal::ZERO {
            return Ok(SetImage::Defined(x.sqrt_with(&mut cx)?));
        }
        if hi < &Decimal::ZERO || !self.contains_zero() {
            return Ok(SetImage::Undefined);
        }
        let valid = Bounds::new(Decimal::ZERO, hi.clone())?;
        Ok(SetImage::Partial(PartialRange::Bounded(
            valid.sqrt_with(&mut cx)?,
        )))
    }

    /// Divide independent measurements over the nonzero part of the divisor.
    /// A divisor crossing zero can produce two unbounded components.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if rounding introduced zero into a
    /// divisor that excludes it. Also rejects invalid precision and
    /// unrepresentable bounds.
    pub fn quotient_at(&self, divisor: &Self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some((x, y)) = self.pair(divisor, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        if !y.contains_zero() {
            return Ok(SetImage::Defined(x.div_with(&y, &mut cx)?));
        }
        if !divisor.contains_zero() {
            return Err(RealError::Unresolved);
        }
        if y.is_singleton() {
            return Ok(SetImage::Undefined);
        }
        Ok(SetImage::Partial(split(&x, &y, &mut cx)?))
    }

    /// Never decide original membership from rounded endpoints.
    fn contains_zero(&self) -> bool {
        match self {
            Self::Empty => false,
            Self::Interval(x) => x.contains_zero(),
            Self::Ball(x) => x.contains(&Decimal::ZERO),
        }
    }

    /// Outward bounds, or `None` for the empty set.
    pub(crate) fn bounds(&self, cx: &mut Context) -> Result<Option<Bounds>, RealError> {
        Ok(Some(match self {
            Self::Empty => return Ok(None),
            Self::Interval(x) => x.round_with(cx)?,
            Self::Ball(x) => x.interval_with(cx)?,
        }))
    }

    /// An empty Cartesian product needs no endpoint computations.
    fn pair(&self, other: &Self, cx: &mut Context) -> Result<Option<(Bounds, Bounds)>, RealError> {
        if matches!(other, Self::Empty) {
            return Ok(None);
        }
        let Some(x) = self.bounds(cx)? else {
            return Ok(None);
        };
        Ok(other.bounds(cx)?.map(|y| (x, y)))
    }
}

mod jacobi;

/// Make a context for the given precision.
fn context(precision: usize) -> Result<Context, RealError> {
    Context::new(precision).map_err(|_| RealError::Limit)
}

/// The divisor contains zero and at least one other value. On either
/// nonempty side, quotients extend to infinity unless the numerator is
/// identically zero. The finite bound uses the numerator closest to zero
/// and the denominator farthest from zero on that side.
fn split(x: &Bounds, y: &Bounds, cx: &mut Context) -> Result<PartialRange, RealError> {
    let (lo, hi) = x.as_bounds();
    let (a, b) = y.as_bounds();
    let zero = &Decimal::ZERO;
    if lo == zero && hi == zero {
        return Ok(PartialRange::Bounded(x.clone()));
    }
    if lo < zero && hi > zero {
        return Ok(PartialRange::Entire);
    }
    let negative = (a < zero).then_some(a);
    let positive = (b > zero).then_some(b);
    let (near, left, right) = if hi <= zero {
        (hi, positive, negative)
    } else {
        (lo, negative, positive)
    };
    let numerator = Bounds::singleton(near.clone())?;
    let mut endpoint = |d: &Decimal| numerator.div_with(&Bounds::singleton(d.clone())?, cx);
    let upper = left
        .map(&mut endpoint)
        .transpose()?
        .map(|x| x.into_bounds().1);
    let lower = right.map(endpoint).transpose()?.map(|x| x.into_bounds().0);
    Ok(match (upper, lower) {
        (Some(left_upper), Some(right_lower)) if left_upper < right_lower => PartialRange::Split {
            left_upper,
            right_lower,
        },
        (Some(x), None) => PartialRange::AtMost(x),
        (None, Some(x)) => PartialRange::AtLeast(x),
        _ => PartialRange::Entire,
    })
}

mod weierstrass;
