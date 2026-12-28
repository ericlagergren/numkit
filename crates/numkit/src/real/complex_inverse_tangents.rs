//! Inverse tangents with an explicit side on each cut.
use crate::{
    Ball, Complex, Context, Decimal,
    real::{Bounds, ComplexBoxLog, RealError},
};

/// Inverse tangent enclosures in radians for Cartesian boxes. Both
/// methods return a single enclosure for the entire input. Crossing
/// a cut can fill the gap between the two limiting values.
///
/// ```
/// use numkit::{Ball, Complex, Decimal};
/// use numkit::real::{ComplexBoxInverseTangents, RealError};
///
/// let z = Complex::new(
///     Ball::new(Decimal::from(2), Decimal::ZERO)?,
///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
/// );
/// let value = z.atanh_at(16)?;
/// // On the real cut the imaginary part is π/2.
/// assert!(value.im.center() > &Decimal::ONE);
/// # Ok::<(), RealError>(())
/// ```
pub trait ComplexBoxInverseTangents: Sized {
    /// Enclose the inverse hyperbolic tangent. On both real rays
    /// outside [−1, 1], take the upper limit with imaginary part π/2
    /// for either sign of the imaginary zero.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if either point ±1 belongs to the
    /// original box, [`RealError::Unresolved`] if rounding alone admits
    /// a singularity, and [`RealError::Limit`] for precision outside 1 through
    /// 4096 digits. Logarithm and arithmetic failures propagate.
    fn atanh_at(&self, precision: usize) -> Result<Self, RealError>;

    /// Enclose the inverse tangent. On both imaginary rays beyond ±i,
    /// take the right limit with real part π/2 for either sign of the
    /// real zero.
    ///
    /// # Errors
    ///
    /// As for [`Self::atanh_at`], with singularities at ±i.
    fn atan_at(&self, precision: usize) -> Result<Self, RealError>;
}

impl ComplexBoxInverseTangents for Complex<Ball<Decimal>> {
    fn atanh_at(&self, precision: usize) -> Result<Self, RealError> {
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        // Test the exact centers and radii before rounding either shift.
        if self.im.contains(&Decimal::ZERO)
            && (self.re.contains(&Decimal::ONE) || self.re.contains(&-Decimal::ONE))
        {
            return Err(RealError::Domain);
        }
        let digits = (precision + 24).min(4096);
        let mut work = Context::new(digits).map_err(|_| RealError::Limit)?;
        let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
        let plus = Self::new(one.add_with(&self.re, &mut work)?, self.im.clone());
        let minus = Self::new(one.sub_with(&self.re, &mut work)?, -self.im.clone());
        if plus.contains_zero() || minus.contains_zero() {
            return Err(RealError::Unresolved);
        }

        // Approach from above in z, hence from below in 1 − z.
        let a = plus.ln_at(digits)?.hull();
        let b = minus.ln_lower_at(digits)?.hull();
        let two = Bounds::singleton(Decimal::from(2))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut half = |x: Bounds, y: Bounds| -> Result<_, RealError> {
            let diff = x.sub_with(&y, &mut work)?;
            let value = diff.div_with(&two, &mut work)?;
            Ok(Ball::from_interval_with(value, &mut out)?)
        };
        Ok(Self::new(half(a.re, b.re)?, half(a.im, b.im)?))
    }

    fn atan_at(&self, precision: usize) -> Result<Self, RealError> {
        // Multiplication by i maps the right side to the upper side.
        let rotated = Self::new(-self.im.clone(), self.re.clone());
        let value = rotated.atanh_at(precision)?;
        Ok(Self::new(value.im, -value.re))
    }
}
