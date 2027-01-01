//! Exact rational third and fourth moments and shape statistics.

use super::{ConversionError, Population, QuadraticSurd, Rational, RationalVariance};
#[cfg(feature = "apd")]
use super::{Decimal, preflight};

/// Mergeable higher moments of rational or finite decimal observations.
///
/// The state keeps sums of the first four powers. Normalize only on
/// request. Skewness can be irrational and returns a [`QuadraticSurd`].
/// To query mean, variance or standard deviation use [`Self::lower`].
///
/// ```
/// # #[cfg(feature = "apd")] {
/// use numkit::{Decimal, Population, Rational, RationalHigherMoments};
/// let mut s=RationalHigherMoments::new();
/// s.push_decimal(&Decimal::new(-5,1))?;
/// s.push(&Rational::new(1,2)?)?;
/// assert_eq!(s.third()?,Rational::ZERO);
/// assert_eq!(s.fourth()?,Rational::new(1,16)?);
/// assert_eq!(s.excess_kurtosis(Population::Entire)?,Rational::from_integer(-2));
/// # }
/// # Ok::<(),numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalHigherMoments {
    /// Count, component limit and first two power sums.
    lower: RationalVariance,
    /// Sum of cubed observations.
    cubes: Rational,
    /// Sum of fourth powers.
    fourths: Rational,
}

impl Default for RationalHigherMoments {
    fn default() -> Self {
        Self::new()
    }
}

impl RationalHigherMoments {
    /// Empty state without a bit limit.
    pub const fn new() -> Self {
        Self::empty(RationalVariance::new())
    }

    /// Limit each reduced numerator magnitude and denominator in the
    /// observations and stored sums. Intermediates and final answers can
    /// be larger. Grouping can affect whether a reduction fits.
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for a zero limit.
    pub const fn with_max_bits(limit: u64) -> Result<Self, ConversionError> {
        if limit == 0 {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::empty(RationalVariance::empty(limit)))
    }

    /// Start from an empty state with a validated limit.
    const fn empty(lower: RationalVariance) -> Self {
        Self {
            lower,
            cubes: Rational::ZERO,
            fourths: Rational::ZERO,
        }
    }

    /// Number of observations, including zeros.
    pub const fn len(&self) -> u64 {
        self.lower.len()
    }

    /// Whether no observations have been recorded.
    pub const fn is_empty(&self) -> bool {
        self.lower.is_empty()
    }

    /// Borrow the statistics through second order.
    pub const fn lower(&self) -> &RationalVariance {
        &self.lower
    }

    /// Remove all observations and retain the component limit.
    pub fn clear(&mut self) {
        *self = Self::empty(RationalVariance::empty(self.lower.limit));
    }

    /// Check the remaining two sums before changing any component.
    fn commit(
        &mut self,
        lower: RationalVariance,
        cubes: Rational,
        fourths: Rational,
    ) -> Result<(), ConversionError> {
        lower.check(&cubes)?;
        lower.check(&fourths)?;
        *self = Self {
            lower,
            cubes,
            fourths,
        };
        Ok(())
    }

    /// Append an exact rational.
    ///
    /// # Errors
    ///
    /// Count overflow and oversized components give `Range` without mutation.
    pub fn push(&mut self, x: &Rational) -> Result<(), ConversionError> {
        self.lower.check(x)?;
        let square = x * x;
        let lower = self.lower.combined(1, x, &square)?;
        let cubes = &self.cubes + &square * x;
        let fourths = &self.fourths + &square * &square;
        self.commit(lower, cubes, fourths)
    }

    /// Append a finite decimal as its exact ratio.
    ///
    /// # Errors
    ///
    /// As for [`Self::push`]. Rejects nonfinite operands and decimal
    /// expansions beyond the limits of [`RationalVariance::push_decimal`].
    #[cfg(feature = "apd")]
    pub fn push_decimal(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        preflight(x, self.lower.limit)?;
        self.push(&x.to_rational()?)
    }

    /// Merge a partition under the receiver's limit.
    ///
    /// # Errors
    ///
    /// Count overflow and oversized sums give `Range` without mutation.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        let lower = self
            .lower
            .combined(other.len(), &other.lower.sum, &other.lower.squares)?;
        self.commit(
            lower,
            &self.cubes + &other.cubes,
            &self.fourths + &other.fourths,
        )
    }

    /// Population third central moment E[(X − μ)³].
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for an empty stream.
    pub fn third(&self) -> Result<Rational, ConversionError> {
        let n = self.lower.count()?;
        let m = self.lower.mean()?;
        let r = Rational::from_integer;
        Ok((&self.cubes - r(3) * &m * &self.lower.squares) / n + r(2) * &m * &m * m)
    }

    /// Population fourth central moment E[(X − μ)⁴].
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for an empty stream.
    pub fn fourth(&self) -> Result<Rational, ConversionError> {
        let n = self.lower.count()?;
        let m = self.lower.mean()?;
        let m2 = &m * &m;
        let r = Rational::from_integer;
        Ok(
            (&self.fourths - r(4) * &m * &self.cubes + r(6) * &m2 * &self.lower.squares) / n
                - r(3) * &m2 * &m2,
        )
    }

    /// Standardized third central moment. The sample version multiplies
    /// population skewness by √(n(n−1))/(n−2).
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for an empty stream or fewer than three sample
    /// values and `DivisionByZero` for zero variance.
    pub fn skewness(&self, population: Population) -> Result<QuadraticSurd, ConversionError> {
        if matches!(population, Population::Sample) && self.len() < 3 {
            return Err(ConversionError::Invalid);
        }
        let variance = self.lower.variance(Population::Entire)?;
        let mut factor = self.third()?.checked_div(&variance)?;
        let mut radical = variance.checked_recip()?;
        if matches!(population, Population::Sample) {
            let n = self.lower.count()?;
            factor = factor.checked_div(&(&n - Rational::from_integer(2)))?;
            radical *= &n * (&n - Rational::ONE);
        }
        QuadraticSurd::new(Rational::ZERO, factor, radical)
    }

    /// Standardized fourth central moment minus three. Apply the usual
    /// finite-sample bias correction for [`Population::Sample`].
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for an empty stream or fewer than four sample
    /// values and `DivisionByZero` for zero variance.
    pub fn excess_kurtosis(&self, population: Population) -> Result<Rational, ConversionError> {
        if matches!(population, Population::Sample) && self.len() < 4 {
            return Err(ConversionError::Invalid);
        }
        let r = Rational::from_integer;
        let v = self.lower.variance(Population::Entire)?;
        let g = self.fourth()?.checked_div(&(&v * &v))? - r(3);
        if matches!(population, Population::Entire) {
            return Ok(g);
        }
        let n = self.lower.count()?;
        Ok((&n - Rational::ONE) * ((&n + Rational::ONE) * g + r(6)) / ((&n - r(2)) * (&n - r(3))))
    }
}
