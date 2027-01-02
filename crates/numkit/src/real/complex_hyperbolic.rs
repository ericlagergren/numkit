//! Hyperbolic sine and cosine from exact quarter turns.
use crate::{
    Ball, Complex,
    real::{ComplexBoxFunctions, RealEndpoint, RealError},
};

/// A complex box with a ball for each component.
type BoxValue<T> = Complex<Ball<T>>;

/// Enclose the hyperbolic sine and cosine on an entire Cartesian box.
/// Use 1 through 4096 significant digits. The methods inherit the
/// reduction and arithmetic limits of [`ComplexBoxFunctions`].
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ComplexBoxHyperbolic, RealError};
///
/// let z = Complex::new(
///     Ball::new(Decimal::ZERO, Decimal::ONE)?,
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
/// );
/// let (s, c) = z.sinh_cosh_at(16)?;
/// assert!(s.contains_zero());
/// assert!(c.re.contains(&Decimal::ONE));
/// assert!(!c.contains_zero());
/// # Ok::<(), RealError>(())
/// ```
pub trait ComplexBoxHyperbolic: Sized {
    /// Enclose the hyperbolic sine.
    ///
    /// # Errors
    ///
    /// Propagates invalid precision, exhausted argument reduction and
    /// arithmetic errors from [`ComplexBoxFunctions::sin_at`].
    fn sinh_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the hyperbolic cosine.
    ///
    /// # Errors
    ///
    /// Propagates invalid precision, exhausted argument reduction and
    /// arithmetic errors from [`ComplexBoxFunctions::cos_at`].
    fn cosh_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose both functions, sine first, sharing the real ranges.
    ///
    /// # Errors
    ///
    /// Fails if either [`Self::sinh_at`] or [`Self::cosh_at`] would fail.
    fn sinh_cosh_at(&self, precision: usize) -> Result<(Self, Self), RealError>;
}

impl<T: RealEndpoint> ComplexBoxHyperbolic for BoxValue<T> {
    fn sinh_at(&self, precision: usize) -> Result<Self, RealError> {
        Ok(clockwise(counterclockwise(self).sin_at(precision)?))
    }

    fn cosh_at(&self, precision: usize) -> Result<Self, RealError> {
        counterclockwise(self).cos_at(precision)
    }

    fn sinh_cosh_at(&self, precision: usize) -> Result<(Self, Self), RealError> {
        let (sin, cos) = counterclockwise(self).sin_cos_at(precision)?;
        Ok((clockwise(sin), cos))
    }
}

/// Multiply by i exactly, exchanging axes and negating one ball center.
pub(super) fn counterclockwise<T: RealEndpoint>(z: &BoxValue<T>) -> BoxValue<T> {
    Complex::new(-z.im.clone(), z.re.clone())
}

/// Multiply by −i exactly.
pub(super) fn clockwise<T: RealEndpoint>(z: BoxValue<T>) -> BoxValue<T> {
    Complex::new(z.im, -z.re)
}
