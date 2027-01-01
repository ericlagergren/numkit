//! Exact weighted moments with explicit sample conventions.

use super::{ConversionError, Rational, RationalVariance};
#[cfg(feature = "apd")]
use super::{Decimal, preflight};

/// Mergeable weighted mean and central moments through order four.
///
/// Nonnegative weights may be fractional. A zero weight still validates
/// the input and counts as a row. Only positive weights affect the answers.
/// Use [`Self::frequency_variance`] for repetition counts or
/// [`Self::reliability_variance`] for fixed relative weights.
///
/// ```
/// use numkit::{Rational as R, RationalWeightedMoments};
/// let mut s = RationalWeightedMoments::new();
/// s.push(&R::from_integer(2), &R::from_integer(3))?;
/// s.push(&R::from_integer(6), &R::ONE)?;
/// assert_eq!(s.mean()?, R::from_integer(3));
/// assert_eq!(s.variance()?, R::from_integer(3));
/// assert_eq!(s.frequency_variance()?, R::from_integer(4));
/// assert_eq!(s.reliability_variance()?, R::from_integer(8));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RationalWeightedMoments {
    /// Count, bit limit, W = Σw and Q = Σw².
    weights: RationalVariance,
    /// Σwx, Σwx², Σwx³ and Σwx⁴.
    powers: [Rational; 4],
    /// True iff every individual weight is a repetition count.
    integral: bool,
}

impl Default for RationalWeightedMoments {
    fn default() -> Self {
        Self::new()
    }
}

impl RationalWeightedMoments {
    /// Empty stream with no component limit.
    pub const fn new() -> Self {
        Self::empty(RationalVariance::new())
    }

    /// Limit reduced components of inputs and stored sums, as for
    /// [`RationalVariance::with_max_bits`]. Intermediates and answers
    /// may exceed the cap. Grouping can affect whether the sums fit.
    ///
    /// # Errors
    ///
    /// A zero limit gives `Invalid`.
    pub const fn with_max_bits(limit: u64) -> Result<Self, ConversionError> {
        if limit == 0 {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::empty(RationalVariance::empty(limit)))
    }

    /// Initialize with the chosen weight limits.
    const fn empty(weights: RationalVariance) -> Self {
        Self {
            weights,
            powers: [const { Rational::ZERO }; 4],
            integral: true,
        }
    }

    /// Number of accepted rows, including zero weights.
    pub const fn len(&self) -> u64 {
        self.weights.len()
    }

    /// Whether no rows have been accepted.
    pub const fn is_empty(&self) -> bool {
        self.weights.is_empty()
    }

    /// Discard all rows and retain the component limit.
    pub fn clear(&mut self) {
        *self = Self::empty(RationalVariance::empty(self.weights.limit));
    }

    /// Total weight W of all accepted rows.
    pub const fn total_weight(&self) -> &Rational {
        &self.weights.sum
    }

    /// Combine all sums before publishing the new state.
    fn add(
        &mut self,
        weights: RationalVariance,
        integral: bool,
        mut terms: [Rational; 4],
    ) -> Result<(), ConversionError> {
        for (term, sum) in terms.iter_mut().zip(&self.powers) {
            *term += sum;
            weights.check(term)?;
        }
        *self = Self {
            weights,
            integral: self.integral && integral,
            powers: terms,
        };
        Ok(())
    }

    /// Append an observation and its weight.
    ///
    /// # Errors
    ///
    /// A negative weight gives `Invalid`. Count overflow or a component
    /// exceeding the bit limit gives `Range`. Failure preserves the state.
    pub fn push(&mut self, x: &Rational, weight: &Rational) -> Result<(), ConversionError> {
        if weight.is_sign_negative() {
            return Err(ConversionError::Invalid);
        }
        self.weights.check(x)?;
        self.weights.check(weight)?;
        let weights = self.weights.combined(1, weight, &(weight * weight))?;
        let wx = weight * x;
        let wx2 = &wx * x;
        let wx3 = &wx2 * x;
        let wx4 = &wx3 * x;
        self.add(weights, weight.is_integer(), [wx, wx2, wx3, wx4])
    }

    /// Append a decimal observation and weight exactly.
    ///
    /// # Errors
    ///
    /// As for [`Self::push`]. Both decimals must also meet the finiteness
    /// and expansion limits of [`RationalVariance::push_decimal`].
    #[cfg(feature = "apd")]
    pub fn push_decimal(&mut self, x: &Decimal, weight: &Decimal) -> Result<(), ConversionError> {
        preflight(x, self.weights.limit)?;
        preflight(weight, self.weights.limit)?;
        self.push(&x.to_rational()?, &weight.to_rational()?)
    }

    /// Merge a partition, applying the receiver's limit to the new sums.
    ///
    /// # Errors
    ///
    /// Count overflow or an oversized sum gives `Range` without mutation.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        let weights =
            self.weights
                .combined(other.len(), other.total_weight(), &other.weights.squares)?;
        self.add(weights, other.integral, other.powers.clone())
    }

    /// Ensure that the common normalizer is positive.
    fn positive_weight(&self) -> Result<&Rational, ConversionError> {
        if self.total_weight() == &Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        Ok(self.total_weight())
    }

    /// Weighted arithmetic mean Σwx / W.
    ///
    /// # Errors
    ///
    /// Zero total weight gives `Invalid`.
    pub fn mean(&self) -> Result<Rational, ConversionError> {
        self.powers[0].checked_div(self.positive_weight()?)
    }

    /// Kish effective sample size W² / Σw². Equal positive weights give
    /// the number of positive-weight rows, regardless of their scale.
    ///
    /// # Errors
    ///
    /// Zero total weight gives `Invalid`.
    pub fn effective_sample_size(&self) -> Result<Rational, ConversionError> {
        let w = self.positive_weight()?;
        (w * w).checked_div(&self.weights.squares)
    }

    /// Divide W Σwx² − (Σwx)² by the selected denominator.
    fn normalized(&self, divisor: Rational) -> Result<Rational, ConversionError> {
        if divisor == Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        self.total_weight()
            .mul_sub_mul(&self.powers[1], &self.powers[0], &self.powers[0])
            .checked_div(&divisor)
    }

    /// Population variance Σw(x − μ)² / W.
    ///
    /// # Errors
    ///
    /// Zero total weight gives `Invalid`.
    pub fn variance(&self) -> Result<Rational, ConversionError> {
        let w = self.total_weight();
        self.normalized(w * w)
    }

    /// Sample variance of the expanded observations, Σw(x − μ)² / (W − 1).
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for any fractional weight or fewer than two
    /// observations after expansion.
    pub fn frequency_variance(&self) -> Result<Rational, ConversionError> {
        if !self.integral {
            return Err(ConversionError::Invalid);
        }
        let w = self.total_weight();
        self.normalized(w * (w - Rational::ONE))
    }

    /// Sample variance for independent, identically distributed observations
    /// with fixed relative weights. Divide Σw(x − μ)² by W − Σw²/W.
    /// Multiplying all weights by a positive constant preserves this result.
    ///
    /// # Errors
    ///
    /// Fewer than two positive weights gives `Invalid`.
    pub fn reliability_variance(&self) -> Result<Rational, ConversionError> {
        let w = self.total_weight();
        self.normalized(w * w - &self.weights.squares)
    }

    /// Population third central moment Σw(x − μ)³ / W.
    ///
    /// # Errors
    ///
    /// Zero total weight gives `Invalid`.
    pub fn third(&self) -> Result<Rational, ConversionError> {
        let m = self.mean()?;
        let r = Rational::from_integer;
        Ok(
            (&self.powers[2] - r(3) * &m * &self.powers[1]) / self.total_weight()
                + r(2) * &m * &m * m,
        )
    }

    /// Population fourth central moment Σw(x − μ)⁴ / W.
    ///
    /// # Errors
    ///
    /// Zero total weight gives `Invalid`.
    pub fn fourth(&self) -> Result<Rational, ConversionError> {
        let m = self.mean()?;
        let square = &m * &m;
        let r = Rational::from_integer;
        Ok(
            (&self.powers[3] - r(4) * &m * &self.powers[2] + r(6) * &square * &self.powers[1])
                / self.total_weight()
                - r(3) * &square * square,
        )
    }
}
