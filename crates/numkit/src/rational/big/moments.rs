//! Exact, mergeable raw sums. Center and normalize only when queried.

mod higher;
pub use higher::RationalHigherMoments;

use super::Rational;
use crate::{ConversionError, Decimal, MAX_PRECISION, Population, QuadraticSurd};

/// Bound power-of-ten expansion before converting an observation. When
/// each reduced component has at most b bits, the magnitude of a nonzero
/// ratio lies between 2^-b and 2^b. Its adjusted decimal exponent therefore
/// cannot lie outside [-b, b]. This test allows cancellation of trailing zeros.
const fn preflight(x: &Decimal, limit: u64) -> Result<(), ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if !x.is_zero()
        && (x.adjusted() >= MAX_PRECISION as i64
            || x.scale() > MAX_PRECISION as i64
            || (limit != 0 && x.adjusted().unsigned_abs() > limit))
    {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Divide an exact determinant by n² or n(n−1). Both products fit u128,
/// including at the maximum supported observation count.
fn moment(
    n: u64,
    population: Population,
    determinant: impl FnOnce(&Rational) -> Rational,
) -> Result<Rational, ConversionError> {
    let divisor = match population {
        Population::Entire if n > 0 => n,
        Population::Sample if n > 1 => n - 1,
        _ => return Err(ConversionError::Invalid),
    };
    let d = determinant(&Rational::from_integer(i128::from(n)));
    Ok(d * Rational::new(1, u128::from(n) * u128::from(divisor))?)
}

/// Exact mean, variance and standard deviation of decimal and rational
/// observations. The state stores a count, a sum and a sum of squares.
/// Rational components can grow with the number of observations. Use
/// [`Self::with_max_bits`] to limit their size.
///
/// ```
/// use numkit::{Decimal, Population, Rational, RationalVariance};
/// let mut v = RationalVariance::new();
/// v.push_decimal(&Decimal::new(15, 1))?;
/// v.push(&Rational::new(1, 2)?)?;
/// assert_eq!(v.mean()?, Rational::ONE);
/// assert_eq!(v.variance(Population::Sample)?, Rational::new(1, 2)?);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalVariance {
    /// Number of accepted observations, including zeros.
    len: u64,
    /// Maximum bit length per reduced component, or zero for unlimited.
    limit: u64,
    /// Sum of the observations.
    sum: Rational,
    /// Sum of their squares.
    squares: Rational,
}

impl Default for RationalVariance {
    fn default() -> Self {
        Self::new()
    }
}

impl RationalVariance {
    /// Empty state without a rational component cap.
    pub const fn new() -> Self {
        Self::empty(0)
    }

    /// Set a limit on each reduced numerator magnitude and denominator
    /// of observations and stored sums. Temporary values and final
    /// answers can exceed this limit. Different groupings may hit the
    /// cap at different times. All successful reductions agree.
    ///
    /// # Errors
    ///
    /// Rejects a zero bit limit.
    pub const fn with_max_bits(limit: u64) -> Result<Self, ConversionError> {
        if limit == 0 {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::empty(limit))
    }

    /// Construct with an already validated limit.
    const fn empty(limit: u64) -> Self {
        Self {
            len: 0,
            limit,
            sum: Rational::ZERO,
            squares: Rational::ZERO,
        }
    }

    /// Number of observations accepted so far.
    pub const fn len(&self) -> u64 {
        self.len
    }

    /// Whether the accumulator has no observations.
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Remove all observations, preserving the bit limit.
    pub fn clear(&mut self) {
        *self = Self::empty(self.limit);
    }

    /// Enforce the configured limit only after each reduction.
    fn check(&self, value: &Rational) -> Result<(), ConversionError> {
        if self.limit != 0 {
            value.check_bits(self.limit)?;
        }
        Ok(())
    }

    /// Add one row or a partial stream. Validate all sums before commit.
    fn combined(
        &self,
        count: u64,
        sum: &Rational,
        squares: &Rational,
    ) -> Result<Self, ConversionError> {
        let len = self.len.checked_add(count).ok_or(ConversionError::Range)?;
        let sum = &self.sum + sum;
        self.check(&sum)?;
        let squares = &self.squares + squares;
        self.check(&squares)?;
        Ok(Self {
            len,
            sum,
            squares,
            limit: self.limit,
        })
    }

    /// Append an exact fraction.
    ///
    /// # Errors
    ///
    /// Count overflow or exceeding the bit limit returns [`ConversionError::Range`]
    /// without changing the state.
    pub fn push(&mut self, x: &Rational) -> Result<(), ConversionError> {
        self.check(x)?;
        *self = self.combined(1, x, &(x * x))?;
        Ok(())
    }

    /// Append a decimal exactly. Equal values with different scales or
    /// zero signs make the same contribution.
    ///
    /// # Errors
    ///
    /// As for [`Self::push`]. Rejects nonfinite inputs with
    /// [`ConversionError::NonFinite`]. For a nonzero value the number of
    /// integral digits and the positive scale must each fit [`MAX_PRECISION`].
    /// Expansion beyond either limit returns [`ConversionError::Range`].
    pub fn push_decimal(&mut self, x: &Decimal) -> Result<(), ConversionError> {
        preflight(x, self.limit)?;
        self.push(&x.to_rational()?)
    }

    /// Combine two states under the receiver's bit limit.
    ///
    /// # Errors
    ///
    /// Count overflow or an oversized reduced sum gives [`ConversionError::Range`]
    /// without changing the receiver.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        *self = self.combined(other.len, &other.sum, &other.squares)?;
        Ok(())
    }

    /// Convert the nonzero count to an exact factor.
    fn count(&self) -> Result<Rational, ConversionError> {
        if self.is_empty() {
            return Err(ConversionError::Invalid);
        }
        Ok(Rational::from_integer(i128::from(self.len)))
    }

    /// The exact arithmetic mean.
    ///
    /// # Errors
    ///
    /// Rejects an empty stream.
    pub fn mean(&self) -> Result<Rational, ConversionError> {
        self.sum.checked_div(&self.count()?)
    }

    /// n Σx² − (Σx)².
    fn determinant(&self, n: &Rational) -> Rational {
        n.mul_sub_mul(&self.squares, &self.sum, &self.sum)
    }

    /// Population variance or sample variance with Bessel's correction.
    ///
    /// # Errors
    ///
    /// [`ConversionError::Invalid`] for an empty stream or a sample of one.
    pub fn variance(&self, population: Population) -> Result<Rational, ConversionError> {
        moment(self.len, population, |n| self.determinant(n))
    }

    /// Exact square root of the variance, folding rational roots.
    ///
    /// # Errors
    ///
    /// As for [`Self::variance`].
    pub fn std_dev(&self, population: Population) -> Result<QuadraticSurd, ConversionError> {
        QuadraticSurd::sqrt(self.variance(population)?)
    }
}

/// Exact covariance, Pearson correlation and least-squares fit of
/// y = slope × x + intercept. The two marginal [`RationalVariance`]
/// states share a row count and bit policy. One extra sum stores Σxy.
///
/// ```
/// use numkit::{Population, Rational, RationalRegression};
/// let mut fit = RationalRegression::new();
/// for x in [1, 2, 3] {
///     fit.push(&Rational::from_integer(x), &Rational::from_integer(2*x + 3))?;
/// }
/// assert_eq!(fit.x().variance(Population::Sample)?, Rational::ONE);
/// assert_eq!(fit.covariance(Population::Sample)?, Rational::from_integer(2));
/// assert_eq!(fit.slope()?, Rational::from_integer(2));
/// assert_eq!(fit.intercept()?, Rational::from_integer(3));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalRegression {
    /// Independent variable.
    x: RationalVariance,
    /// Dependent variable.
    y: RationalVariance,
    /// Sum of paired products.
    xy: Rational,
}

impl Default for RationalRegression {
    fn default() -> Self {
        Self::new()
    }
}

impl RationalRegression {
    /// Empty state without a rational component cap.
    pub const fn new() -> Self {
        Self::empty(0)
    }

    /// Limit observations and all five stored sums as for
    /// [`RationalVariance::with_max_bits`].
    ///
    /// # Errors
    ///
    /// Rejects a zero bit limit.
    pub const fn with_max_bits(limit: u64) -> Result<Self, ConversionError> {
        if limit == 0 {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::empty(limit))
    }

    /// Construct empty columns with identical bit limits.
    const fn empty(limit: u64) -> Self {
        Self {
            x: RationalVariance::empty(limit),
            y: RationalVariance::empty(limit),
            xy: Rational::ZERO,
        }
    }

    /// Number of complete pairs accepted so far.
    pub const fn len(&self) -> u64 {
        self.x.len()
    }

    /// Whether the accumulator has no pairs.
    pub const fn is_empty(&self) -> bool {
        self.x.is_empty()
    }

    /// Statistics of the independent variable.
    pub const fn x(&self) -> &RationalVariance {
        &self.x
    }

    /// Statistics of the dependent variable.
    pub const fn y(&self) -> &RationalVariance {
        &self.y
    }

    /// Remove all pairs, preserving the bit limit.
    pub fn clear(&mut self) {
        *self = Self::empty(self.x.limit);
    }

    /// Add a rational pair. Both input sizes are checked before multiplication.
    ///
    /// # Errors
    ///
    /// Count overflow or exceeding the bit limit returns [`ConversionError::Range`]
    /// without changing either column.
    pub fn push(&mut self, x: &Rational, y: &Rational) -> Result<(), ConversionError> {
        self.x.check(x)?;
        self.y.check(y)?;
        let left = self.x.combined(1, x, &(x * x))?;
        let right = self.y.combined(1, y, &(y * y))?;
        self.commit(left, right, x.mul_add(y, &self.xy))
    }

    /// Add two decimal observations with exact conversion.
    ///
    /// # Errors
    ///
    /// As for [`RationalVariance::push_decimal`]. Neither column changes
    /// if conversion or arithmetic fails.
    pub fn push_decimal(&mut self, x: &Decimal, y: &Decimal) -> Result<(), ConversionError> {
        preflight(x, self.x.limit)?;
        preflight(y, self.y.limit)?;
        self.push(&x.to_rational()?, &y.to_rational()?)
    }

    /// Combine partial streams before centering under the receiver's limit.
    ///
    /// # Errors
    ///
    /// Count overflow or an oversized reduced sum gives [`ConversionError::Range`]
    /// without changing the receiver.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        let x = self
            .x
            .combined(other.len(), &other.x.sum, &other.x.squares)?;
        let y = self
            .y
            .combined(other.len(), &other.y.sum, &other.y.squares)?;
        self.commit(x, y, &self.xy + &other.xy)
    }

    /// Publish both columns only when the cross sum fits too.
    fn commit(
        &mut self,
        x: RationalVariance,
        y: RationalVariance,
        xy: Rational,
    ) -> Result<(), ConversionError> {
        self.x.check(&xy)?;
        *self = Self { x, y, xy };
        Ok(())
    }

    /// n Σxy − Σx Σy.
    fn cross(&self, n: &Rational) -> Rational {
        n.mul_sub_mul(&self.xy, &self.x.sum, &self.y.sum)
    }

    /// Exact covariance, using n or n − 1 for the centered mean.
    ///
    /// # Errors
    ///
    /// [`ConversionError::Invalid`] for an empty stream or a sample of one.
    pub fn covariance(&self, population: Population) -> Result<Rational, ConversionError> {
        moment(self.len(), population, |n| self.cross(n))
    }

    /// Exact least-squares slope.
    ///
    /// # Errors
    ///
    /// Empty input gives [`ConversionError::Invalid`]. Constant x gives
    /// [`ConversionError::DivisionByZero`].
    pub fn slope(&self) -> Result<Rational, ConversionError> {
        let n = self.x.count()?;
        self.cross(&n).checked_div(&self.x.determinant(&n))
    }

    /// Exact fitted value at x = 0.
    ///
    /// # Errors
    ///
    /// As for [`Self::slope`].
    pub fn intercept(&self) -> Result<Rational, ConversionError> {
        let n = self.x.count()?;
        self.x
            .squares
            .mul_sub_mul(&self.y.sum, &self.x.sum, &self.xy)
            .checked_div(&self.x.determinant(&n))
    }

    /// Exact Pearson correlation, retaining an irrational square root.
    ///
    /// # Errors
    ///
    /// Empty input gives [`ConversionError::Invalid`]. A constant column
    /// gives [`ConversionError::DivisionByZero`].
    pub fn correlation(&self) -> Result<QuadraticSurd, ConversionError> {
        let n = self.x.count()?;
        let xy = self.cross(&n);
        let square =
            xy.checked_div(&self.x.determinant(&n))? * xy.checked_div(&self.y.determinant(&n))?;
        let root = QuadraticSurd::sqrt(square)?;
        Ok(if xy.is_sign_negative() { -root } else { root })
    }
}

mod weighted;
pub use weighted::RationalWeightedMoments;
